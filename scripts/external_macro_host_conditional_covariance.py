"""Exact conditional randomization accounting of host-link covariance.
Fix each species focal count by own other-plant record status, optionally richness.
Contemporaneous descriptive null; no causal, occupancy, or function claim.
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
def probabilities(f,strata):
    # Uniform fixed-count allocation independently within each category.
    # Return exact expected focal record and fraction of movable windows.
    f=np.asarray(f,float);strata=np.asarray(strata)
    out=np.zeros(len(f));mov=0
    for z in np.unique(strata):
        take=strata==z;k=f[take].sum();n=take.sum()
        out[take]=k/n
        if 0<k<n:mov+=n
    assert abs(out.mean()-f.mean())<1e-12
    return out,mov/len(f)
def conditional_pair(fi,fj,bi,bj,richness=None):
    # Independently randomize each focal-record vector within its own
    # observed background status (and shared richness class, if supplied).
    # Different species have independent random allocations; fixed margins.
    si=np.asarray(bi,int);sj=np.asarray(bj,int)
    if richness is not None:
        hi=np.asarray(richness)>np.median(richness)
        si=2*si+hi.astype(int);sj=2*sj+hi.astype(int)
    pi,mi=probabilities(fi,si);pj,mj=probabilities(fj,sj)
    ai,aj=float(np.mean(fi)),float(np.mean(fj))
    den=np.sqrt(ai*(1-ai)*aj*(1-aj));assert den>EPS
    c=float(np.mean(pi*pj)-ai*aj)
    e=-c/den
    # E[P(at least one recorded)] = E[Fi]+E[Fj]-E[Fi Fj].
    coverage=float(ai+aj-np.mean(pi*pj))
    return e,coverage,mi,mj
def build(net,itd,tax,geo,mp,allowed_studies=None,background=False,retain_matrices=False):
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
            all_bg_counts=np.array([sum(bool(a-{plant}) for a in local[(study,*k)].values()) for k in rs],int)
        arr=np.array([[s in a for s in ns] for a in rs.values()],float)
        qv,vcov,vphi=complementarity(arr)
        ids=np.array([index[s] for s in ns],int)
        gg=G[ids];ff=F[ids];tt=rank[ids];qgeo=qg[ids];gph=fullphi[np.ix_(ids,ids)]
        X=[];Y=[];raw=[];pair_ids=[];cond=[]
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
            if background:
                raw[-1].append(bphi[i,j])
                a0=conditional_pair(arr[:,i],arr[:,j],ba[:,i],ba[:,j])
                richness=all_bg_counts-ba[:,i].astype(int)-ba[:,j].astype(int)
                assert np.all(richness>=0)
                a1=conditional_pair(arr[:,i],arr[:,j],ba[:,i],ba[:,j],richness)
                cond.append([*a0,*a1,c,vphi[i,j]])
            pair_ids.append((ns[i],ns[j]));pairs.add(pair_ids[-1])
        X=np.array(X,float);Y=np.array(Y,float);raw=np.array(raw,float)
        assert np.isfinite(X).all() and np.isfinite(Y).all()
        assert np.allclose(raw[:,0]-raw[:,1],raw[:,2],atol=1e-12)
        # A plant-study fixed intercept is removed exactly by centering.
        cells.append({"study":study,"group":mp[study],"plant":plant,
          "X":X,"Y":Y,"raw":raw.mean(0),"pairs":len(Y),"pair_ids":pair_ids,
          "conditional":np.array(cond,float) if background else None,
          "same_genus":int(X[:,4].sum()),"same_family":int(X[:,5].sum())})
        if retain_matrices and background:
            cells[-1].update(focal_matrix=arr.astype(np.int64),background_matrix=ba.astype(bool))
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
def decompose(cells,repeat_downweight,mode):
    cols=list(range(len(PRED)));off=0 if mode=="background_only" else 4
    a=fit(cells,cols,repeat_downweight)
    expected=[r|{"Y":r["conditional"][:,off]} for r in cells]
    residual=[r|{"Y":r["Y"]-r["conditional"][:,off]} for r in cells]
    b=fit(expected,cols,repeat_downweight);c=fit(residual,cols,repeat_downweight)
    if any(x is None for x in (a,b,c)):return None
    assert a[2]==b[2]==c[2] and np.max(np.abs(a[0]-b[0]-c[0]))<1e-9
    return np.stack([a[0],b[0],c[0]])
def mode_panel(cells,repeat_downweight,mode,parent):
    z=decompose(cells,repeat_downweight,mode)
    if z is None:return {"status":"model_rank_failure"}
    names=("observed","conditional_expectation","residual")
    co={k:{n:float(x) for n,x in zip(PRED,r)} for k,r in zip(names,z)}
    for n in PRED:
        assert abs(co["observed"][n]-parent["models"]["full"]["coefficients"][n])<1e-9
    group=sorted({r["group"] for r in cells});loo=[]
    for g in group:
        a=decompose([r for r in cells if r["group"]!=g],repeat_downweight,mode)
        if a is not None:loo.append(a)
    off=0 if mode=="background_only" else 4
    ww=weights(cells);rr=rowweights(cells,repeat_downweight);v=[]
    count=collections.Counter()
    for r,w,q in zip(cells,ww,rr):
        a=r["conditional"];x=a[:,off:off+4]
        # Per-row exact coverage expectation and residual; mobility is
        # based on fixed-count allocation support, not effect direction.
        mov=(x[:,2]>0)|(x[:,3]>0);both=(x[:,2]>0)&(x[:,3]>0)
        count["pair_rows"]=count.get("pair_rows",0)+len(x)
        count["at_least_one_movable_rows"]+=int(mov.sum())
        count["both_movable_rows"]+=int(both.sum())
        v.append(w*(q@np.column_stack([a[:,8],x[:,1],a[:,8]-x[:,1],
          a[:,9],x[:,0],a[:,9]-x[:,0],mov,both,(x[:,2]+x[:,3])/2])))
    vals=np.sum(v,axis=0);assert abs(vals[0]-vals[1]-vals[2])<1e-12 and abs(vals[3]-vals[4]-vals[5])<1e-12
    out={"status":"descriptive","coefficients":co,"raw_pair_support":dict(count),
        "weighted_means":dict(zip(["observed_coverage","conditional_expected_coverage","coverage_residual",
          "observed_complementarity","conditional_expected_complementarity","complementarity_residual",
          "at_least_one_movable_weight","both_movable_weight","mean_movable_window_fraction"],map(float,vals))),
        "leave_group_valid":len(loo),"leave_group_total":len(group)}
    if len(loo)==len(group):
        a=np.stack(loo)
        out["leave_group_ranges"]={k:{n:[float(a[:,i,j].min()),float(a[:,i,j].max())] for j,n in enumerate(PRED) if n.endswith("complementarity")} for i,k in enumerate(names)}
    return out
def panel(cells,flow,sup,parent):
    assert sup==parent["support"] and flow==parent["flow"]
    if not gate(sup):return {"status":"insufficient_support","support":sup,"flow":flow}
    out={"status":"descriptive","support":sup,"flow":flow,"panels":{}}
    for key,repeat in [("equal_cell_pair_weights",False),("inverse_pair_recurrence_sensitivity",True)]:
        a=parent[key];assert a["status"]=="descriptive"
        out["panels"][key]={m:mode_panel(cells,repeat,m,a) for m in ("background_only","background_and_other_bee_richness")}
    return out
def self_test():
    # Enumerate independent uniform fixed-count allocations in four
    # windows. This tests exact expectation, including nonconstant rates.
    fi=np.array([1,0,1,0]);fj=np.array([1,0,0,1])
    bi=np.array([1,1,0,0]);bj=np.array([1,0,1,0])
    for rich in (None,np.array([0,0,1,1])):
        e,c,mi,mj=conditional_pair(fi,fj,bi,bj,rich)
        def enumerate_f(f,b):
            s=b.copy()
            if rich is not None:s=2*s+(rich>np.median(rich))
            ans=[]
            for x in itertools.product((0,1),repeat=len(f)):
                x=np.array(x)
                if all(x[s==k].sum()==f[s==k].sum() for k in np.unique(s)):ans.append(x)
            return ans
        a,b=enumerate_f(fi,bi),enumerate_f(fj,bj)
        obs=[(-np.corrcoef(x,y)[0,1],np.mean((x+y)>0)) for x in a for y in b]
        assert np.allclose(np.mean(obs,axis=0),[e,c])
    rng=np.random.default_rng(52);cells=[]
    for i in range(4):
        X=rng.normal(size=(60,len(PRED)));y=2*X[:,-1]+.2*X[:,0]+i
        z=np.zeros((60,10));z[:,0]=.4*y;z[:,4]=.6*y
        cells.append({"X":X,"Y":y,"conditional":z,"pairs":len(y),"study":str(i),"group":str(i),"pair_ids":[("a",str(j)) for j in range(len(y))]})
    for repeat in (False,True):
        z=decompose(cells,repeat,"background_only")
        assert np.allclose(z[:,-1],[2,.8,1.2])
    print("HOST_CONDITIONAL_COVARIANCE_SELF_TEST_PASS",flush=True)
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
    parent=json.loads((ROOT/"results/20261203_regional_lineage_shock/local_host_covariance_verified_job_log.json").read_text())["result"]["panels"]
    panels={}
    for label,net,allowed in [("validation",val,None),("validation_excluding_discovery_linked",val,{s for s in set(val.Study_id) if mp[s] not in disc}),("discovery",dis,None)]:
        cells,flow,sup=build(net,itd,tax,geo,mp,allowed,True)
        panels[label]=panel(cells,flow,sup,parent[label]["common_background_frame"])
    out={"source_receipt":receipt,"trait_pins":pins,"network_source_pins":npins,
      "geo_blocks":35,"geo_species":770,"geo_variable_species":int(((mat.sum(0)>0)&(mat.sum(0)<len(mat))).sum()),
      "panels":panels,"support_gates":{"groups":MIN_GROUPS,"plants":MIN_PLANTS,"visitor_genera":MIN_GENERA,"cells":MIN_CELLS,"unique_pairs":MIN_PAIRS},
      "no_effective_pollination_or_causal_transfer_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HOST_CONDITIONAL_COVARIANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
