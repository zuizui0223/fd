#!/usr/bin/env python3
"""Macro stress test: identical marginal species loss, correlated genus loss."""
import argparse,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import (
    ROOT,metrics,means,load_traits,corrected_traits,scope,components,cluster_infer,
    prepare_network,BASE,SOURCES,PLANT,download,simulate,DRAWS,SEED,assign_genus
)
P=(.25,.5,.75)
TAU=float(np.log2(1.2))
KEYS=["genera","risk25_iid","risk25_genus","risk50_iid","risk50_mixed","risk50_genus",
      "risk75_iid","risk75_genus","close50_iid","close50_genus"]
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json"

def stress(rosters,T,genus):
    n=len(rosters);k=len(rosters[0]);assert k>=1 and all(len(z)==k for z in rosters)
    ans=[]
    for start in range(0,n,max(1,min(64,1000000//(k*k)))):
        chunk=max(1,min(64,1000000//(k*k)))
        idx=np.array([sorted(x) for x in rosters[start:start+chunk]],int)
        gg=genus[idx];tt=T[idx]
        gsort=np.sort(gg,axis=1)
        ng=1+(gsort[:,1:]!=gsort[:,:-1]).sum(axis=1)
        gs=(gg[:,:,None]==gg[:,None,:]).sum(axis=2)
        # Each genus independently experiences a common shock with
        # probability rho, otherwise its species have iid deletions.
        # Product over species of group term raised to reciprocal group size.
        mix=np.prod((.5*.5+.5*.5**gs)**(1/gs),axis=1)
        iid=[np.full(len(idx),p**k) for p in P]
        corr=[p**ng for p in P]
        near=np.abs(tt[:,:,None]-tt[:,None,:])<=TAU+1e-12
        near[:,np.arange(k),np.arange(k)]=False
        # Given target lost, every other member of its genus is lost
        # under the perfectly synchronous scenario. Count OTHER close genera.
        ni=near.sum(axis=2)
        eligible=near&(gg[:,:,None]!=gg[:,None,:])
        ss=np.sort(np.where(eligible,gg[:,None,:],-1),axis=2)
        ngclose=(ss[:,:,0]>=0).astype(int)+((ss[:,:,1:]>=0)&(ss[:,:,1:]!=ss[:,:,:-1])).sum(axis=2)
        ci=(1-.5**ni).mean(axis=1);cg=(1-.5**ngclose).mean(axis=1)
        assert np.all(cg<=ci+1e-12)
        assert np.all(iid[1]<=mix+1e-12) and np.all(mix<=corr[1]+1e-12)
        z=np.column_stack([ng,iid[0],corr[0],iid[1],mix,corr[1],iid[2],corr[2],ci,cg])
        ans.extend(z.tolist())
    return np.asarray(ans)

def collect(d,traits,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(traits)&d.name.map(fm).eq(d.family)]
    names=sorted(q.name.unique());ix={s:i for i,s in enumerate(names)}
    T=np.array([traits[n] for n in names]);_,genus=np.unique([n.split()[0] for n in names],return_inverse=True)
    rng=np.random.default_rng(SEED);rows=[];sites=0;halfgap=[]
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for site,s in g.groupby(["Latitude","Longitude"],sort=True):
            e=s[[PLANT,"name"]].drop_duplicates()
            if e[PLANT].nunique()<5 or e.name.nunique()<5:continue
            pp=e.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[n] for n in pp[p]} for p in plants]
            sims,_=simulate(rr,DRAWS,rng);sites+=1
            for p,a,b in zip(plants,rr,zip(*sims)):
                o=stress([a],T,genus)[0];n=stress(b,T,genus)
                row=dict(study=study,year=int(year),site=site,plant=p,degree=len(a))
                for j,key in enumerate(KEYS):
                    row[key+"_obs"]=float(o[j]);row[key+"_ref"]=float(n[:,j].mean())
                if len(a)>=2:
                    old=metrics([a],T)[0];nv=metrics(b,T)
                    for j,key in ((0,"pair"),(2,"50")):
                        row[key+"_obs"]=float(old[j]);row[key+"_null"]=float(nv[:,j].mean())
                        row[key+"_gain"]=row[key+"_null"]-row[key+"_obs"]
                    halfgap.append(abs(n[:DRAWS//2,5].mean()-n[DRAWS//2:,5].mean()))
                for key in ("risk25_iid","risk50_iid","risk75_iid"):
                    assert abs(row[key+"_obs"]-row[key+"_ref"])<1e-12
                row["excess_risk"]=row["risk50_genus_obs"]-row["risk50_genus_ref"]
                # Distinguish the within-web stress increase from the
                # observed-minus-reference excess; iid baselines identical.
                row["stress_increase_obs"]=row["risk50_genus_obs"]-row["risk50_iid_obs"]
                row["stress_increase_ref"]=row["risk50_genus_ref"]-row["risk50_iid_ref"]
                assert abs(row["excess_risk"]-(row["stress_increase_obs"]-row["stress_increase_ref"]))<1e-12
                rows.append(row)
    return pd.DataFrame(rows),{"sites":sites,"linked_visits":len(q),"linked_species":len(names),
           "median_null_split_half_risk_gap":float(np.median(halfgap))}

def panel(r,mp,infer=True):
    if r.empty:return {"status":"no_rows","supported":False}
    cols=[k+s for k in KEYS for s in ("_obs","_ref")]+["excess_risk","stress_increase_obs","stress_increase_ref"]
    z=means(r,cols)
    assert abs(z["excess_risk"]-(z["risk50_genus_obs"]-z["risk50_genus_ref"]))<1e-10
    sup={"records":len(r),"sites":len(r[["study","year","site"]].drop_duplicates()),
         "studies":int(r.study.nunique()),"groups":len(set(r.study.map(mp))),
         "plants":int(r.plant.nunique()),"genera":int(r.genus.nunique())}
    ans={"support":sup,"means":z,"supported":False}
    if infer:
        # Existing inference helper expects null-minus-observed. Map its
        # two generic arguments in reverse to infer risk_obs - risk_ref.
        a=r.assign(size_obs=r.risk50_genus_ref,size_null=r.risk50_genus_obs,size_gain=r.excess_risk)
        f=cluster_infer(a,mp,site_columns=("study","year","site"))
        assert abs(f["estimate"]-z["excess_risk"])<1e-10
        ans.update(inference_observed_minus_reference=f,supported=bool(f["supported"]))
    return ans

def self_test():
    T=np.array([0.,.1,.2,1.]);g=np.array([0,0,1,2])
    r={0,1,2};z=dict(zip(KEYS,stress([r],T,g)[0]))
    assert np.isclose(z["risk50_iid"],.125) and np.isclose(z["risk50_genus"],.25)
    assert np.isclose(z["risk50_mixed"],.1875)
    # Two close species in the same genus are not independent backups.
    a=dict(zip(KEYS,stress([{0,1}],T,g)[0]))
    assert np.isclose(a["close50_iid"],.5) and a["close50_genus"]==0
    b=dict(zip(KEYS,stress([{0,2}],T,g)[0]))
    assert np.isclose(b["close50_iid"],.5) and np.isclose(b["close50_genus"],.5)
    s=dict(zip(KEYS,stress([{0}],T,g)[0]))
    assert s["risk50_genus"]==s["risk50_iid"]==.5 and s["close50_genus"]==0
    # Exhaustive independent genus shocks reproduce conditional target coverage.
    m=[];groups=sorted(set(g[list(r)]))
    for i in sorted(r):
        states=list(itertools.product((0,1),repeat=len(groups)-1));other=[j for j in groups if j!=g[i]]
        m.append(np.mean([any(j!=i and g[j] in {x for x,b in zip(other,s) if b} and abs(T[i]-T[j])<=TAU for j in r) for s in states]))
    assert np.isclose(z["close50_genus"],np.mean(m))
    print("FD_MACRO_GENUS_COLOSS_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    tax,m,_,pins=load_traits();traits,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    assert pins==old["source_pins"] and npins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,diag=collect(net,traits,tax);prev=old["panels"][label]
        assert diag["sites"]==prev["network"]["eligible_sites"]
        assert diag["linked_visits"]==prev["network"]["linked_visits"] and diag["linked_species"]==prev["network"]["linked_species"]
        # Reproduce separately defined original full and multi-visitor name screens.
        allr,na=assign_genus(r);multi,nb=assign_genus(r.loc[r.degree.ge(2)])
        assert len(allr)==prev["structural_no_survivor_all_plant_records"]["records"]
        assert len(multi)==prev["all_degree_ge2_descriptive"]["support"]["records"]
        core=multi.loc[multi.degree.ge(3)]
        assert len(core)==prev["degree_ge3"]["support"]["records"]
        for z,k in ((multi,"all_degree_ge2_descriptive"),(core,"degree_ge3")):
            replay=means(z,["pair_obs","pair_null","pair_gain","50_obs","50_null","50_gain"])
            assert all(abs(x-prev[k]["means"][j])<1e-10 for j,x in replay.items())
        structural=panel(allr,mp,False)
        for p,k in zip(P,("25","50","75")):
            assert abs(structural["means"]["risk"+k+"_iid_obs"]-p*prev["structural_no_survivor_all_plant_records"]["means"]["none_"+k])<1e-10
        ans={"network":diag,"all_name_audit":na,"multi_name_audit":nb,
             "all_records_descriptive":structural,"degree_ge2":panel(multi,mp),
             "degree_ge3_descriptive":panel(core,mp),
             "degree_ge4_descriptive":panel(multi.loc[multi.degree.ge(4)],mp)}
        if label=="validation":ans["exclude_discovery_linked_descriptive"]=panel(multi.loc[~multi.study.map(mp).isin(disc)],mp)
        panels[label]=ans
        print("FD_MACRO_GENUS_COLOSS_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    out={"source_pins":pins,"network_source_pins":npins,"close_trait_window_log2":TAU,"panels":panels,
         "primary_supported":panels["validation"]["degree_ge2"]["supported"],
         "scope":"Hypothetical synchronized within-genus loss at fixed marginal species probability, no observed decline, genus vulnerability model, rewiring, pollination or independent field claim."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_GENUS_COLOSS_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
