#!/usr/bin/env python3
"""Recorded 25-km climatic distributions of morphology-selected backup species."""
import argparse,collections,functools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance
from external_macro_climate_distribution_intake import acquire,csv,dbf
from external_macro_climatic_backup import roster_census,nearest_weights,support,load_traits,corrected_traits,scope,components,prepare_network,BASE,SOURCES,PLANT,download,assign_genus,means,cluster_infer,ROOT
from external_floral_replication_intake import name
SCHEMA=ROOT/"results/20261202_external_macro_trait_loss/climate_grid_schema_from_verified_job_log.json"
PARENT=ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json"
MIN_CELLS=30
MIN_COVERAGE=.90
EPS=1e-12

def distributions(data):
    a=csv(data["Aggregated_Data.csv"]);e=csv(data["Diversity_Env_All.csv"])
    grid=dbf(data["Grid.dbf"])
    assert a.shape==(8809,1516) and len(e)==8809 and len(grid)==8983
    assert a.layer.is_unique and e.layer.is_unique and grid.layer.is_unique
    assert set(a.layer)==set(e.layer) and set(a.layer)<=set(grid.layer)
    e=e.set_index("layer").loc[a.layer]
    # The combined published wide matrix contains all-period counts,
    # not dated rows. NYears is a cell-level effort summary.
    cols=list(a.columns.drop("layer"))
    names=[name(k) for k in cols]
    assert all(x is not None for x in names) and len(set(names))==1515
    values=a[cols].to_numpy(float)
    assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
    temp=pd.to_numeric(e.Bio1_ME,errors="coerce").to_numpy(float)
    rain=pd.to_numeric(e.Bi12_ME,errors="coerce").to_numpy(float)
    ok=np.isfinite(temp)&(temp>=-40)&(temp<=45)&np.isfinite(rain)&(rain>=0)&(rain<=20000)
    occupied=values>0
    count=occupied.sum(axis=0);nvalid=occupied[ok].sum(axis=0)
    assert count.min()>0
    supported=(nvalid>=MIN_CELLS)&(nvalid/count>=MIN_COVERAGE)
    dist={}
    for j,n in enumerate(names):
        if not supported[j]:continue
        x=np.sort(temp[occupied[:,j]&ok]);y=np.sort(rain[occupied[:,j]&ok])
        assert len(x)==len(y)==nvalid[j]
        lo,hi=np.quantile(x,[.05,.95])
        dist[n]={"temp":x,"rain":y,"center":float(x.mean()),"lo":float(lo),"hi":float(hi),
                 "width":float(hi-lo),"cells":int(nvalid[j])}
    width=np.array([v["width"] for v in dist.values()])
    flow={"matrix_rows":len(a),"species_columns":len(names),"grid_cells":len(grid),
          "positive_species_cell_pairs":int(occupied.sum()),"total_reported_counts":int(values.sum()),
          "rows_with_equal_matrix_sum_and_source_abun":int(np.isclose(values.sum(axis=1),e.Abun.to_numpy(float)).sum()),
          "joint_climate_valid_cells":int(ok.sum()),"species_with_ge30_occupied_cells":int((count>=MIN_CELLS).sum()),
          "species_passing_joint_climate_support":len(dist),
          "valid_cell_count_quantiles":np.quantile(nvalid[supported],[0,.25,.5,.75,1]).tolist() if supported.any() else None,
          "central90_temperature_width_quantiles":np.quantile(width,[0,.25,.5,.75,1]).tolist() if len(width) else None,
          "period":"all-period published matrix; no species-by-year rows in source"}
    return dist,flow

def overlap(a,b):
    u=max(a["hi"],b["hi"])-min(a["lo"],b["lo"])
    i=max(0.,min(a["hi"],b["hi"])-max(a["lo"],b["lo"]))
    return i/u if u>EPS else 1.

def pair_fn(dist):
    @functools.lru_cache(maxsize=None)
    def pair(a,b):
        assert a<b
        x,y=dist[a],dist[b]
        w=float(wasserstein_distance(x["temp"],y["temp"]))
        loc=abs(x["center"]-y["center"])
        assert w+1e-10>=loc
        return np.array([w,loc,abs(x["width"]-y["width"]),overlap(x,y),
                         float(wasserstein_distance(x["rain"],y["rain"]))])
    return pair

def metrics(roster,itd,dist,pair,other_genus=False):
    ns=sorted(roster)
    t=np.array([itd[x] for x in ns]);g=[x.split()[0] for x in ns]
    out=[]
    for i,n in enumerate(ns):
        js=[j for j in range(len(ns)) if j!=i and (not other_genus or g[i]!=g[j])]
        assert len(js)>=2
        a=np.abs(t[js]-t[i]);w=nearest_weights(a)
        z=np.stack([pair(*sorted((n,ns[j]))) for j in js])
        close=w@z;uniform=z.mean(axis=0)
        out.append(np.r_[close,uniform,w@a,a.mean()])
    v=np.mean(out,axis=0)
    keys=["thermal_w1","thermal_mean","thermal_width_diff","interval_overlap","precip_w1"]
    ans={}
    for j,k in enumerate(keys):
        ans[k+"_nearest"]=float(v[j]);ans[k+"_uniform"]=float(v[j+5])
        ans[k+"_gain"]=float(v[j+5]-v[j]) if k!="interval_overlap" else float(v[j]-v[j+5])
    ans["itd_nearest"]=float(v[-2]);ans["itd_uniform"]=float(v[-1])
    ans["roster_mean_width"]=float(np.mean([dist[n]["width"] for n in ns]))
    return ans

def panel(r,itd,dist,pair,mp,other=False,infer=True):
    if other:
        r=r.loc[r.roster.map(lambda a:len(a)-max(collections.Counter(n.split()[0] for n in a).values())>=2)]
    sup=support(r,mp)
    gate=sup["groups"]>=10 and sup["plants"]>=50 and sup["genera"]>=20 and sup["sites"]>=30
    out={"support":sup,"gate":bool(gate),"supported":False,"status":"support_gate_failed_no_effect"}
    if not gate:return out
    rec=[metrics(a,itd,dist,pair,other) for a in r.roster]
    t=r.reset_index(drop=True).join(pd.DataFrame(rec))
    z=means(t,list(rec[0]))
    assert abs(z["thermal_w1_gain"]-(z["thermal_w1_uniform"]-z["thermal_w1_nearest"]))<1e-10
    out.update(status="estimated",means=z)
    if infer:
        t=t.assign(size_obs=t.thermal_w1_nearest,size_null=t.thermal_w1_uniform,size_gain=t.thermal_w1_gain)
        i=cluster_infer(t,mp,site_columns=("study","year","site"))
        assert abs(i["estimate"]-z["thermal_w1_gain"])<1e-10
        out.update(inference=i,supported=bool(i["supported"]))
    return out

def self_test():
    # Same mean, different spread; W1 >0 even when centroid gap zero.
    def d(x):
        a=np.array(x,float);lo,hi=np.quantile(a,[.05,.95])
        return {"temp":a,"rain":a+100,"center":float(a.mean()),"lo":lo,"hi":hi,"width":hi-lo,"cells":len(a)}
    z={"a x":d([-1,1]),"b x":d([0,0]),"c x":d([3,5])};p=pair_fn(z)
    assert np.allclose(p("a x","b x")[:2],[1,0])
    assert overlap(z["a x"],z["c x"])==0 and overlap(z["b x"],z["b x"])==1
    r=metrics(set(z),{"a x":0.,"b x":.1,"c x":3.},z,p)
    assert r["thermal_w1_gain"]>0 and r["itd_nearest"]<=r["itd_uniform"]
    print("FD_MACRO_CLIMATE_DISTRIBUTION_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    schema=json.loads(SCHEMA.read_text())["result"]["source"]
    data,receipt=acquire()
    assert receipt["version_id"]==schema["version_id"]=="229629" and receipt["member_pins"]==schema["member_pins"]
    dist,df=distributions(data);del data
    print("FD_MACRO_CLIMATE_DISTRIBUTION_SUPPORT",json.dumps(df,allow_nan=False),flush=True)
    pair=pair_fn(dist)
    old=json.loads(PARENT.read_text())["result"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["source_pins"] and npins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    # roster_census uses only membership keys in its two climate dictionaries.
    # Both are identical here: the retained species have both distributions.
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,{"STI":dist,"SCI":dist})
        r,na=assign_genus(r);parent=old["panels"][label]
        assert len(r)==parent["degree_ge3"]["support"]["records"]
        assert flow["annual_eligible_sites"]==parent["network"]["eligible_sites"]
        for k in ("linked_visits","linked_species"):assert flow[k]==parent["network"][k]
        eligible=r.loc[r.site_coverage&r.sti_complete].copy()
        out={"network":flow,"name_audit":na,"parent_records":len(r),
             "complete_original_rosters":int(r.sti_complete.sum()),"site_coverage_records":int(r.site_coverage.sum()),
             "eligible_records":len(eligible),"primary":panel(eligible,itd,dist,pair,mp),
             "other_genus_descriptive":panel(eligible,itd,dist,pair,mp,True,False)}
        if label=="validation":out["exclude_discovery_linked_descriptive"]=panel(eligible.loc[~eligible.study.map(mp).isin(disc)],itd,dist,pair,mp)
        panels[label]=out
        print("FD_MACRO_CLIMATE_DISTRIBUTION_PANEL",label,json.dumps(out,allow_nan=False),flush=True)
    info=pair.cache_info()
    out={"source_receipt":receipt,"trait_pins":pins,"network_pins":npins,"distribution_census":df,
         "unique_pair_distances":info.currsize,"panels":panels,"primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Recorded equal-cell climatic distributions, exact temperature Wasserstein-1 nearest-size versus uniform survivor comparison; native precipitation distance and central90 overlap descriptive. No physiological/response/causal/extinction claim."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_CLIMATE_DISTRIBUTION_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
