#!/usr/bin/env python3
"""Macroecological virtual visitor loss on recorded local networks."""
import argparse, collections, itertools, json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_eupolltrait_local_dispersion import (
    load_traits,corrected_traits,scope,components,cluster_infer,prepare_network,
    BASE,SOURCES,PLANT,download,simulate,DRAWS,SEED,assign_genus,fixed_weights,
)
ROOT=Path(__file__).resolve().parents[1]
LOSS=(.25,.50,.75)
LABELS=("25","50","75")

def metrics(rosters,T):
    """Mean distinct-pair distance and exact conditional nearest-survivor gaps.

    Condition on a uniformly selected original focal species being lost and
    at least one other partner surviving. Each other species is independently
    removed with probability p. No new links or taxa are introduced.
    """
    n=len(rosters);k=len(rosters[0]);assert k>=2 and all(len(z)==k for z in rosters)
    out=[]
    chunk=max(1,min(64,1000000//(k*k)))
    for start in range(0,n,chunk):
        idx=np.array([sorted(z) for z in rosters[start:start+chunk]],dtype=int)
        v=T[idx]
        d=np.abs(v[:,:,None]-v[:,None,:])
        avg=d.sum(axis=(1,2))/(k*(k-1))
        # Remove self by diagonal index, not by dropping zero trait distances.
        d[:,np.arange(k),np.arange(k)]=np.inf
        ordered=np.sort(d,axis=2)[:,:,:k-1]
        assert np.isfinite(ordered).all()
        nearest=[]
        for p in LOSS:
            w=(1-p)*p**np.arange(k-1)/(1-p**(k-1))
            assert abs(w.sum()-1)<1e-12
            z=(ordered@w).mean(axis=1)
            assert np.all(z<=avg+1e-10) and np.all(z>=0)
            nearest.append(z)
        assert np.all(nearest[0]<=nearest[1]+1e-10) and np.all(nearest[1]<=nearest[2]+1e-10)
        out.extend(np.column_stack([avg,*nearest]).tolist())
    return np.asarray(out)

def collect(d,tab,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(tab)&d.name.map(fm).eq(d.family)].copy()
    names=sorted(q.name.unique());ix={x:i for i,x in enumerate(names)}
    T=np.array([tab[k] for k in names])
    rng=np.random.default_rng(SEED);rows=[];allplants=[];diag=collections.Counter();half=[]
    # The original local-dispersion traversal, source scope and draw bank.
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for site,s in g.groupby(["Latitude","Longitude"],sort=True):
            edge=s[[PLANT,"name"]].drop_duplicates()
            diag["candidate_sites"]+=1
            if edge[PLANT].nunique()<5 or edge.name.nunique()<5:continue
            pp=edge.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[x] for x in pp[p]} for p in plants]
            sims,info=simulate(rr,DRAWS,rng)
            diag["eligible_sites"]+=1
            diag["frozen_sites"]+=int(info["sample_changes"]==0)
            for plant,a,draws in zip(plants,rr,zip(*sims)):
                base=dict(study=study,year=int(year),site=site,plant=plant,degree=len(a))
                allplants.append(base)
                if len(a)<2:continue
                obs=metrics([a],T)[0]
                null=metrics(draws,T)
                assert null.shape==(DRAWS,4)
                expected=null.mean(0)
                half.append(abs(null[:DRAWS//2,2].mean()-null[DRAWS//2:,2].mean()))
                row=dict(base)
                for k,o,e in zip(("pair",*LABELS),obs,expected):
                    row.update({k+"_obs":float(o),k+"_null":float(e),k+"_gain":float(e-o)})
                rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(allplants),dict(diag,linked_visits=len(q),linked_species=len(names),
        all_plant_records=len(allplants),multi_visitor_records=len(rows),median_null_split_half_gap=float(np.median(half)))

def means(r,cols):
    q=r.groupby(["study","year","plant","genus"],as_index=False)[cols].mean()
    w=fixed_weights(q)
    return {k:float(np.average(q[k],weights=w)) for k in cols} if len(q) else None

def panel(r,mp,interval=True):
    if r.empty:return {"support":{"records":0},"supported":False}
    cols=[k+s for k in ("pair",*LABELS) for s in ("_obs","_null","_gain")]
    z=means(r,cols)
    support={"records":len(r),"sites":len(r[["study","year","site"]].drop_duplicates()),
        "studies":int(r.study.nunique()),"groups":len(set(r.study.map(mp))),
        "plants":int(r.plant.nunique()),"genera":int(r.genus.nunique())}
    curve=[]
    for p,k in zip(LOSS,LABELS):
        a,b=z[k+"_obs"],z[k+"_null"]
        curve.append({"loss_probability":p,"observed":a,"null":b,"gain":b-a,
                       "percent_reduction":100*(b-a)/b if b>0 else None})
    for k in ("pair",*LABELS):assert abs(z[k+"_null"]-z[k+"_obs"]-z[k+"_gain"])<1e-10
    result={"support":support,"means":z,"loss_curve":curve,"supported":False}
    if interval:
        a=r.assign(size_obs=r["50_obs"],size_null=r["50_null"],size_gain=r["50_gain"])
        f=cluster_infer(a,mp,site_columns=("study","year","site"))
        assert abs(f["estimate"]-z["50_gain"])<1e-10
        result.update(inference=f,supported=bool(f["supported"]))
    return result

def structural(r):
    # Conditional on a focal species being lost, P(no partner remains)
    # depends on degree alone. Keep singleton records rather than hiding
    # them by conditioning the morphological endpoint on survival.
    q,a=assign_genus(r)
    assert len(q)>0
    for p,k in zip(LOSS,LABELS):
        q["none_"+k]=p**(q.degree-1)
    q["singleton"]=q.degree.eq(1).astype(float)
    return {"name_audit":a,"records":len(q),
            "means":means(q,["singleton",*["none_"+k for k in LABELS]])}

def self_test():
    T=np.array([0.,0.,2.,4.])
    vals=metrics([{0,1,2,3}],T)[0]
    k=4
    for p,v in zip(LOSS,vals[1:]):
        target=[]
        for i in range(k):
            other=[j for j in range(k) if i!=j];num=0.;den=0.
            for state in itertools.product((0,1),repeat=k-1):
                retained=[j for j,s in zip(other,state) if s]
                pr=(1-p)**sum(state)*p**(k-1-sum(state))
                if retained:
                    num+=pr*min(abs(T[i]-T[j]) for j in retained);den+=pr
            target.append(num/den)
        assert abs(np.mean(target)-v)<1e-12
    assert np.allclose(metrics([{0,2}],T),2)
    assert np.allclose(metrics([{0,1}],T),0)
    print("FD_MACRO_TRAIT_LOSS_BUFFERING_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    ledger=json.loads((ROOT/"results/20261128_external_euppollnet/eupolltrait_local_dispersion_verified.json").read_text())["result"]
    tax,m,_,pins=load_traits();traits,selection=corrected_traits(m,"bee")
    with TemporaryDirectory() as tmp:
        w=Path(tmp);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,ma=components(md)
    disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    assert set(val.Study_id).isdisjoint(set(dis.Study_id))
    panels={}
    for label,net,prior,panelkey in (("validation",val,"validation_network","primary_validation"),
                                    ("discovery",dis,"discovery_network","discovery_descriptive")):
        r,allplants,diag=collect(net,traits,tax)
        for k in ("linked_visits","linked_species","eligible_sites"):
            assert diag[k]==ledger[prior][k],k
        r,na=assign_genus(r)
        old=ledger[panelkey]
        assert len(r)==old["focal_plant_site_records"]
        prev=means(r,["pair_obs","pair_null","pair_gain"])
        for k in ("obs","null","gain"):assert abs(prev["pair_"+k]-old["study_equal"]["size_"+k])<1e-10
        core=r.loc[r.degree.ge(3)]
        out={"network":diag,"name_audit":na,"parent_pair_distance_replay":prev,
             "degree_ge3":panel(core,mp),"all_degree_ge2_descriptive":panel(r,mp),
             "degree_ge4_descriptive":panel(r.loc[r.degree.ge(4)],mp),
             "structural_no_survivor_all_plant_records":structural(allplants)}
        if label=="validation":
            out["exclude_discovery_linked_groups_descriptive"]=panel(core.loc[~core.study.map(mp).isin(disc)],mp)
            out["degree_strata_descriptive"]={k:panel(r.loc[sel],mp,False) for k,sel in
                (("2",r.degree.eq(2)),("3",r.degree.eq(3)),("4_to_5",r.degree.between(4,5)),("6_plus",r.degree.ge(6)))}
        panels[label]=out
        print("FD_MACRO_TRAIT_LOSS_PANEL",label,json.dumps(out,allow_nan=False),flush=True)
    result={"source_pins":pins,"network_source_pins":npins,"selection":selection,"panels":panels,
            "primary_supported":panels["validation"]["degree_ge3"]["supported"],
            "scope":"New post-result macroecological virtual uniform visitor loss; recorded partners only, conditional nearest morphology gap, no observed extinction, rewiring, pollination effectiveness, independent source or island effect."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_TRAIT_LOSS_BUFFERING_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
