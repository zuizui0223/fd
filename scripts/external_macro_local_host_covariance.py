"""Same-window, leave-focal-plant-out background record complementarity.
Exploratory scale contrast and recurrence-weight sensitivity; no function or causal claim.
"""
import argparse,collections,itertools,json,time,urllib.error
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from external_macro_trait_loss_buffering import scope,components,prepare_network,BASE,SOURCES,PLANT,download
from external_floral_replication_intake import name
ROOT=Path(__file__).resolve().parents[1]
PRED=("rank_gap","rank_mid","rank_gap_sq","rank_mid_sq","same_genus","same_family",
      "visit_q_min","visit_q_max","visit_q_min_sq","visit_q_max_sq","visit_q_product",
      "geo_q_min","geo_q_max","geo_q_min_sq","geo_q_max_sq","geo_q_product",
      "geo_complementarity")
BASE_PRED=PRED
PRED=BASE_PRED+("bg_q_min","bg_q_max","bg_q_min_sq","bg_q_max_sq","bg_q_product","bg_complementarity")
MIN_GROUPS=10
MIN_PLANTS=50
MIN_GENERA=20
MIN_CELLS=60
MIN_PAIRS=100
MIN_WINDOWS=4
MIN_CARRIERS=3
EPS=1e-12
def load_pinned():
    for k in range(3):
        try:return load_traits()
        except urllib.error.URLError as e:
            if isinstance(e,urllib.error.HTTPError) and e.code not in (429,500,502,503,504):raise
            if k==2:raise
            print("Transient pinned-source error",str(e),flush=True);time.sleep(5*(k+1))
def complementarity(a):
    # Input columns are observed occurrence or observed host visit record.
    # Pearson correlation of nonrecording equals correlation of recording.
    # Positive complementarity = negative covariance standardized by
    # marginal standard deviations; never compute for constant columns.
    a=np.asarray(a,float);q=1-a.mean(0);s=np.sqrt(q*(1-q))
    assert np.all(s>EPS)
    c=a-a.mean(0);cov=c.T@c/len(a)
    phi=-cov/(s[:,None]*s[None,:])
    assert np.max(np.abs(phi))<=1+1e-10
    return q,cov,phi
def predictors(i,j,t,g,f,qv,qg,phi):
    gap=abs(t[i]-t[j]);mid=(t[i]+t[j])/2
    a,b=sorted([qv[i],qv[j]]);c,d=sorted([qg[i],qg[j]])
    return [gap,mid,gap*gap,mid*mid,float(g[i]==g[j]),float(f[i]==f[j]),
            a,b,a*a,b*b,a*b,c,d,c*c,d*d,c*d,phi[i,j]]
def build(net,itd,tax,geo,mp,allowed_studies=None,background=False):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(itd)&net.name.map(fm).eq(net.family)].copy()
    flow=collections.Counter(linked_visits=len(q),linked_species=int(q.name.nunique()))
    if allowed_studies is not None:q=q[q.Study_id.isin(allowed_studies)].copy()
    # Exact plant normalization with collision quarantine over the whole panel.
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    flow["colliding_plant_names"]=len(bad)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)].copy()
    names,rank,G,F,mat=geo
    index={s:i for i,s in enumerate(names)}
    qg=1-mat.mean(0)
    variable=(qg>EPS)&(qg<1-EPS)
    # Geo-constant columns are never scored. All other columns share the
    # same fixed 35 blocks. Compute matrix once.
    vix=np.flatnonzero(variable);_,gcov,gphi=complementarity(mat[:,vix])
    fullphi=np.full((len(names),len(names)),np.nan);fullphi[np.ix_(vix,vix)]=gphi
    rosters=collections.defaultdict(dict)
    local=collections.defaultdict(dict)
    for (study,year,lat,lon),h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=h[["plant","name"]].drop_duplicates()
        if e.plant.nunique()<5 or e.name.nunique()<5:continue
        flow["eligible_sites_original_trait_scope"]+=1
        if background:
            local[(study,int(year),float(lat),float(lon))]=e.groupby("name").plant.agg(frozenset).to_dict()
        for plant,v in e.groupby("plant",sort=True):
            roster=set(v.name)
            # Use every recorded plant window, even if none of the
            # geography-covered bees visited it. The denominator is
            # defined on the original ITD-covered plant records.
            rosters[(study,plant)][(int(year),float(lat),float(lon))]=roster
    flow["plant_study_cells"]=len(rosters)
    cells=[];species=set();pairs=set();windows=set();plant_genera=set()
    for (study,plant),rs in sorted(rosters.items()):
        if len(rs)<MIN_WINDOWS:flow["fewer_than_four_windows"]+=1;continue
        roster=set().union(*rs.values());covered=roster&set(index)
        if len(covered)/len(roster)<.8:flow["below_80pct_species_geo_coverage"]+=1;continue
        n=len(rs)
        # Keep carriers recorded in at least two and fewer than all
        # windows, also variable in geography. No pair outcome used for
        # admission beyond marginal counts and source coverage.
        counts=collections.Counter(s for a in rs.values() for s in a)
        ns=sorted(s for s in covered if 2<=counts[s]<n and variable[index[s]])
        if len(ns)<MIN_CARRIERS:flow["fewer_than_three_variable_carriers"]+=1;continue
        if background:
            # Presence means at least one link to a DIFFERENT plant in the
            # identical study/site/year. Own focal links never enter predictor.
            ba=np.array([[bool(local[(study,*k)].get(s,frozenset())-{plant}) for s in ns] for k in rs],bool)
            nonconstant=(ba.sum(0)>0)&(ba.sum(0)<n)
            ns=[s for s,keep in zip(ns,nonconstant) if keep]
            if len(ns)<MIN_CARRIERS:flow["fewer_than_three_variable_background_carriers"]+=1;continue
            ba=ba[:,nonconstant]
            qb,bcov,bphi=complementarity(ba)
        arr=np.array([[s in a for s in ns] for a in rs.values()],float)
        qv,vcov,vphi=complementarity(arr)
        ids=np.array([index[s] for s in ns],int)
        gg=G[ids];ff=F[ids];tt=rank[ids];qgeo=qg[ids];gph=fullphi[np.ix_(ids,ids)]
        X=[];Y=[];raw=[];pair_ids=[]
        for i,j in itertools.combinations(range(len(ns)),2):
            X.append(predictors(i,j,tt,gg,ff,qv,qgeo,gph))
            if background:
                c0,d0=sorted([qb[i],qb[j]])
                X[-1].extend([c0,d0,c0*c0,d0*d0,c0*d0,bphi[i,j]])
            Y.append(vphi[i,j])
            # Exact pair coverage decomposition; preserve observed and
            # independent reference as separate descriptive quantities.
            c=1-qv[i]*qv[j]-vcov[i,j]
            raw.append([c,1-qv[i]*qv[j],-vcov[i,j],gph[i,j],vphi[i,j]])
            if background:raw[-1].append(bphi[i,j])
            pair_ids.append((ns[i],ns[j]));pairs.add(pair_ids[-1])
        X=np.array(X,float);Y=np.array(Y,float);raw=np.array(raw,float)
        assert np.isfinite(X).all() and np.isfinite(Y).all()
        assert np.allclose(raw[:,0]-raw[:,1],raw[:,2],atol=1e-12)
        # A plant-study fixed intercept is removed exactly by centering.
        cells.append({"study":study,"group":mp[study],"plant":plant,
          "X":X,"Y":Y,"raw":raw.mean(0),"pairs":len(Y),"pair_ids":pair_ids,
          "same_genus":int(X[:,4].sum()),"same_family":int(X[:,5].sum())})
        species.update(ns);plant_genera.add(plant.split()[0]);windows.update((study,*k) for k in rs)
    support={"cells":len(cells),"studies":len({r["study"] for r in cells}),
       "groups":len({r["group"] for r in cells}),"plants":len({r["plant"] for r in cells}),
       "plant_genera":len(plant_genera),"visitor_species":len(species),
       "visitor_genera":len({s.split()[0] for s in species}),"unique_pairs":len(pairs),
       "pair_rows":sum(r["pairs"] for r in cells),"same_genus_pair_rows":sum(r["same_genus"] for r in cells),
       "same_family_pair_rows":sum(r["same_family"] for r in cells),"site_year_windows":len(windows)}
    return cells,dict(flow),support
def weights(cells):
    # Equal provenance components, studies in component, plants in study,
    # and pair rows within plant-study. Same pair may recur; not IID rows.
    by=collections.defaultdict(collections.Counter)
    for r in cells:by[r["group"]][r["study"]]+=1
    return np.array([1/(len(by)*len(by[r["group"]])*by[r["group"]][r["study"]]) for r in cells])
def rowweights(cells,repeat_downweight=False):
    counts=collections.Counter(k for r in cells for k in r["pair_ids"]) if repeat_downweight else {}
    ans=[]
    for r in cells:
        w=np.array([1/counts[k] for k in r["pair_ids"]],float) if repeat_downweight else np.ones(r["pairs"])
        ans.append(w/w.sum())
    return ans
def design(cells,columns,repeat_downweight=False):
    ww=weights(cells);rr=rowweights(cells,repeat_downweight)
    xx=[];yy=[]
    for r,w,v in zip(cells,ww,rr):
        x=r["X"][:,columns];y=r["Y"];a=np.sqrt(w*v)
        xx.append((x-v@x)*a[:,None]);yy.append((y-v@y)*a)
    return np.concatenate(xx),np.concatenate(yy)
def fit(cells,columns,repeat_downweight=False):
    if not cells:return None
    X,y=design(cells,columns,repeat_downweight)
    scale=np.sqrt((X*X).sum(0));active=scale>1e-10
    # Do not drop a requested complementarity predictor as uninformative.
    if any(not active[j] and PRED[k].endswith("complementarity") for j,k in enumerate(columns)):return None
    xx=X[:,active]/scale[active]
    if not xx.shape[1]:return None
    b,_,rank,sv=np.linalg.lstsq(xx,y,rcond=1e-10)
    if rank!=int(active.sum()) or sv[-1]/sv[0]<1e-8:return None
    coef=np.zeros(len(columns));coef[active]=b/scale[active]
    return coef,float(np.sum((y-X@coef)**2)),[PRED[k] for j,k in enumerate(columns) if not active[j]]
def error(cells,columns,b,repeat_downweight=False):
    X,y=design(cells,columns,repeat_downweight)
    return float(np.sum((y-X@b)**2))
def gate(s):
    return (s["groups"]>=MIN_GROUPS and s["plants"]>=MIN_PLANTS and s["visitor_genera"]>=MIN_GENERA
          and s["cells"]>=MIN_CELLS and s["unique_pairs"]>=MIN_PAIRS)
def run_models(cells,sup,background,repeat_downweight):
    out={"status":"insufficient_support","inverse_pair_recurrence_within_cell":repeat_downweight}
    if not gate(sup):return out
    geo=BASE_PRED.index("geo_complementarity")
    if background:
        bg=PRED.index("bg_complementarity")
        full=list(range(len(PRED)))
        specs={"base":[k for k in full if k not in (geo,bg)],
               "geo":[k for k in full if k!=bg],"background":[k for k in full if k!=geo],"full":full}
    else:
        specs={"base":list(range(geo)),"full":list(range(len(BASE_PRED)))}
    fitted={k:fit(cells,v,repeat_downweight) for k,v in specs.items()}
    if any(z is None for z in fitted.values()):return out|{"status":"model_rank_failure"}
    out["models"]={k:{"coefficients":{PRED[i]:float(x) for i,x in zip(specs[k],z[0])},"mse":z[1],"inactive":z[2]} for k,z in fitted.items()}
    f=out["models"]["full"]["mse"]
    assert all(z["mse"]>=f-1e-10 for z in out["models"].values())
    groups=sorted({r["group"] for r in cells});rows=[];errors=[]
    for g in groups:
        tr=[r for r in cells if r["group"]!=g];te=[r for r in cells if r["group"]==g]
        a={k:fit(tr,v,repeat_downweight) for k,v in specs.items()}
        if any(z is None for z in a.values()):continue
        rows.append([a["full"][0][specs["full"].index(j)] for j in (geo,bg) if background or j==geo] if background else [a["full"][0][specs["full"].index(geo)]])
        errors.append([error(te,specs[k],a[k][0],repeat_downweight) for k in specs])
    out.update(status="descriptive",leave_group_valid=len(rows),leave_group_total=len(groups))
    if len(rows)==len(groups):
        v=np.array(rows);out["leave_group_slope_range"]={k:[float(z.min()),float(z.max())] for k,z in zip(["geo_complementarity","bg_complementarity"] if background else ["geo_complementarity"],v.T)}
        e=np.array(errors);m=e.mean(0)
        out["heldout_centered_mse"]=dict(zip(specs,map(float,m)))
        out["heldout_positive_groups_full_vs_base"]=int((e[:,0]>e[:,-1]).sum())
        if background:
            out["heldout_positive_groups_full_vs_geo"]=int((e[:,1]>e[:,-1]).sum())
            out["heldout_positive_groups_full_vs_background"]=int((e[:,2]>e[:,-1]).sum())
    return out
def panel(cells,flow,sup,background):
    c=collections.Counter(k for r in cells for k in r["pair_ids"])
    return {"flow":flow,"support":sup,
            "pair_recurrence":{"unique":len(c),"max_cells":max(c.values(),default=0),
                 "pairs_repeated":sum(n>1 for n in c.values()),"rows_repeated_pairs":sum(n for n in c.values() if n>1)},
            "equal_cell_pair_weights":run_models(cells,sup,background,False),
            "inverse_pair_recurrence_sensitivity":run_models(cells,sup,background,True)}
def self_test():
    a=np.array([[1,1,0],[1,1,0],[0,0,1],[0,0,1]])
    q,c,p=complementarity(a);assert np.isclose(p[0,1],-1) and np.isclose(p[0,2],1)
    # Other-plant membership must not count the focal link.
    d={"a":{"target"},"b":{"target","other"}}
    assert not (d["a"]-{"target"}) and d["b"]-{"target"}=={"other"}
    rng=np.random.default_rng(51);cells=[]
    for i in range(4):
        X=rng.normal(size=(60,len(PRED)));y=2*X[:,-1]+.2*X[:,0]+i
        cells.append({"X":X,"Y":y,"pairs":len(y),"study":str(i),"group":str(i),"pair_ids":[("a",str(j)) for j in range(len(y))]})
    cols=list(range(len(PRED)))
    for mode in (False,True):
        b,e,d=fit(cells,cols,mode);assert np.isclose(b[-1],2) and e<1e-20
        assert error(cells,cols,b,mode)<1e-20
    print("LOCAL_HOST_COVARIANCE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if a.self_test:return
    old=json.loads(LEDGER.read_text())["result"]
    netold=json.loads((ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json").read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_pinned();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]==netold["source_pins"]
    families,genus,fc,sup=select(tax,itd,dist);assert sup==old["support"] and fc==old["family_support"]
    ns,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    mat=np.array([pres[ids].any(0) for b,ids in sorted(active.items())],bool)
    fm={s:f for f,ss in families.items() for s in ss}
    rank=(rankdata([itd[s] for s in ns],method="average")-.5)/len(ns)
    geo=(ns,rank,np.array([genus[s] for s in ns]),np.array([fm[s] for s in ns]),mat)
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and npins==netold["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    disc={mp[s] for s in sa["discovery_study_ids"]}
    assert set(val.Study_id).isdisjoint(set(dis.Study_id))
    parent=json.loads((ROOT/"results/20261203_regional_lineage_shock/host_covariance_transfer_verified_job_log.json").read_text())["result"]["panels"]
    panels={}
    for label,net,allowed in [("validation",val,None),("validation_excluding_discovery_linked",val,{s for s in set(val.Study_id) if mp[s] not in disc}),("discovery",dis,None)]:
        c0,f0,s0=build(net,itd,tax,geo,mp,allowed,False)
        assert s0==parent[label]["support"] and f0==parent[label]["flow"]
        p0=panel(c0,f0,s0,False)
        if parent[label]["status"]=="descriptive":
            z=p0["equal_cell_pair_weights"]["models"]["full"]
            assert abs(z["coefficients"]["geo_complementarity"]-parent[label]["coefficients"]["geo_complementarity"])<1e-10
            assert abs(z["mse"]-parent[label]["weighted_within_cell_mse_full"])<1e-10
        c1,f1,s1=build(net,itd,tax,geo,mp,allowed,True)
        assert s1["pair_rows"]<=s0["pair_rows"] and s1["cells"]<=s0["cells"]
        panels[label]={"original_pair_frame_replay":p0,"common_background_frame":panel(c1,f1,s1,True)}
    out={"source_receipt":receipt,"trait_pins":pins,"network_source_pins":npins,
      "geo_blocks":35,"geo_species":770,"geo_variable_species":int(((mat.sum(0)>0)&(mat.sum(0)<len(mat))).sum()),
      "panels":panels,"support_gates":{"groups":MIN_GROUPS,"plants":MIN_PLANTS,"visitor_genera":MIN_GENERA,"cells":MIN_CELLS,"unique_pairs":MIN_PAIRS},
      "no_effective_pollination_or_causal_transfer_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_LOCAL_HOST_COVARIANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
