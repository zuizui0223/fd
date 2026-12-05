"""Continuous pair-level link between documented geographic and host-visit covariance.
Distinct estimand; conditional on plant recorded in a study's eligible site-years.
No functional performance, true absence, causal response, or independent source claim.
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
def build(net,itd,tax,geo,mp,allowed_studies=None):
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
    for (study,year,lat,lon),h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=h[["plant","name"]].drop_duplicates()
        if e.plant.nunique()<5 or e.name.nunique()<5:continue
        flow["eligible_sites_original_trait_scope"]+=1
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
        arr=np.array([[s in a for s in ns] for a in rs.values()],float)
        qv,vcov,vphi=complementarity(arr)
        ids=np.array([index[s] for s in ns],int)
        gg=G[ids];ff=F[ids];tt=rank[ids];qgeo=qg[ids];gph=fullphi[np.ix_(ids,ids)]
        X=[];Y=[];raw=[]
        for i,j in itertools.combinations(range(len(ns)),2):
            X.append(predictors(i,j,tt,gg,ff,qv,qgeo,gph))
            Y.append(vphi[i,j])
            # Exact pair coverage decomposition; preserve observed and
            # independent reference as separate descriptive quantities.
            c=1-qv[i]*qv[j]-vcov[i,j]
            raw.append([c,1-qv[i]*qv[j],-vcov[i,j],gph[i,j],vphi[i,j]])
            pairs.add((ns[i],ns[j]))
        X=np.array(X,float);Y=np.array(Y,float);raw=np.array(raw,float)
        assert np.isfinite(X).all() and np.isfinite(Y).all()
        assert np.allclose(raw[:,0]-raw[:,1],raw[:,2],atol=1e-12)
        # A plant-study fixed intercept is removed exactly by centering.
        cells.append({"study":study,"group":mp[study],"plant":plant,
          "X":X-X.mean(0),"Y":Y-Y.mean(),"raw":raw.mean(0),"pairs":len(Y),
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
def fit(cells,full=True):
    if not cells:return None
    w=weights(cells);m=len(PRED) if full else len(PRED)-1
    X=np.concatenate([r["X"][:,:m]*np.sqrt(z/r["pairs"]) for r,z in zip(cells,w)])
    y=np.concatenate([r["Y"]*np.sqrt(z/r["pairs"]) for r,z in zip(cells,w)])
    # Standardize columns for numeric rank checks, not for the estimand.
    scale=np.sqrt((X*X).sum(0));active=scale>1e-10
    if full and not active[-1]:return None
    xx=X[:,active]/scale[active]
    b,_,rank,sv=np.linalg.lstsq(xx,y,rcond=1e-10)
    if rank!=int(active.sum()) or (len(sv) and sv[-1]/sv[0]<1e-8):return None
    coef=np.zeros(m);coef[active]=b/scale[active]
    return coef,float(np.sum((y-X@coef)**2)),[PRED[i] for i in np.flatnonzero(~active)]
def error(cells,b):
    w=weights(cells);return float(sum(z*np.mean((r["Y"]-r["X"][:,:len(b)]@b)**2) for r,z in zip(cells,w)))
def panel(cells,flow,sup):
    out={"flow":flow,"support":sup,"status":"insufficient_support"}
    gate=(sup["groups"]>=MIN_GROUPS and sup["plants"]>=MIN_PLANTS and sup["visitor_genera"]>=MIN_GENERA
          and sup["cells"]>=MIN_CELLS and sup["unique_pairs"]>=MIN_PAIRS)
    if not gate:return out
    f=fit(cells);r=fit(cells,False)
    if f is None or r is None:return out|{"status":"model_rank_failure"}
    b,e,drop=f;b0,e0,drop0=r
    assert e<=e0+1e-10
    groups=sorted({r["group"] for r in cells});loo=[];test=[]
    for g in groups:
        tr=[r for r in cells if r["group"]!=g];te=[r for r in cells if r["group"]==g]
        a=fit(tr);z=fit(tr,False)
        if a is None or z is None:continue
        loo.append(float(a[0][-1]));test.append([error(te,z[0]),error(te,a[0])])
    w=weights(cells);raw=np.average(np.array([r["raw"] for r in cells]),axis=0,weights=w)
    out.update(status="descriptive",coefficients=dict(zip(PRED,map(float,b))),
      inactive_columns=drop,inactive_reduced_columns=drop0,
      geography_slope_per_point1=float(.1*b[-1]),weighted_within_cell_mse_full=e,weighted_within_cell_mse_baseline=e0,
      incremental_fraction_of_within_cell_error=float((e0-e)/e0) if e0>EPS else None,
      descriptive_means=dict(zip(["visit_pair_coverage","visit_independent_coverage","visit_covariance_gain","geo_complementarity","visit_complementarity"],map(float,raw))),
      leave_group_valid=len(loo),leave_group_total=len(groups),
      leave_group_geo_slope_range=[float(min(loo)),float(max(loo))] if len(loo)==len(groups) else None,
      positive_leave_group_slopes=int(sum(z>0 for z in loo)))
    if len(test)==len(groups):
        a=np.array(test);m=a.mean(0)
        out["heldout_within_cell_error"]={"baseline":float(m[0]),"full":float(m[1]),"gain":float(m[0]-m[1]),
          "positive_groups":int((a[:,0]>a[:,1]).sum()),"test_outcome_centering":True,
          "not_absolute_prediction_or_external_validation":True}
    return out
def self_test():
    a=np.array([[1,1,0],[1,1,0],[0,0,1],[0,0,1]])
    q,c,p=complementarity(a);assert np.allclose(q,.5) and np.isclose(p[0,1],-1) and np.isclose(p[0,2],1)
    # Exact covariance identity under identical marginals.
    assert np.isclose((1-q[0]*q[2]-c[0,2])-(1-q[0]*q[1]-c[0,1]),.5)
    rng=np.random.default_rng(51);cells=[]
    for i in range(4):
        X=rng.normal(size=(60,len(PRED)));X-=X.mean(0);y=2*X[:,-1]+.2*X[:,0]
        cells.append({"X":X,"Y":y,"pairs":len(y),"study":str(i),"group":str(i)})
    b,e,d=fit(cells);assert np.isclose(b[-1],2) and e<1e-20
    assert error(cells,b)<1e-20
    print("HOST_COVARIANCE_TRANSFER_SELF_TEST_PASS",flush=True)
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
    panels={}
    for label,net in [("validation",val),("discovery",dis)]:
        cells,flow,support=build(net,itd,tax,geo,mp)
        for k in ("linked_visits","linked_species"):assert flow[k]==netold["panels"][label]["network"][k]
        panels[label]=panel(cells,flow,support)
        if label=="validation":
            # Fixed strict exclusion of all provenance components linked to
            # discovery; same gate, no support rescue.
            c2,f2,s2=build(net,itd,tax,geo,mp,{s for s in set(net.Study_id) if mp[s] not in disc})
            panels["validation_excluding_discovery_linked"]=panel(c2,f2,s2)
    out={"source_receipt":receipt,"trait_pins":pins,"network_source_pins":npins,
      "geo_blocks":35,"geo_species":770,"geo_variable_species":int(((mat.sum(0)>0)&(mat.sum(0)<len(mat))).sum()),
      "panels":panels,"support_gates":{"groups":MIN_GROUPS,"plants":MIN_PLANTS,"visitor_genera":MIN_GENERA,"cells":MIN_CELLS,"unique_pairs":MIN_PAIRS},
      "no_effective_pollination_or_causal_transfer_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HOST_COVARIANCE_TRANSFER_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
