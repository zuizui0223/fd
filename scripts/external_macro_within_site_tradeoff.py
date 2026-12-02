#!/usr/bin/env python3
"""Same site and exact-degree coupling of conditional morphology and loss risk."""
import argparse,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import (
    ROOT,metrics,means,load_traits,corrected_traits,scope,components,cluster_infer,
    prepare_network,BASE,SOURCES,PLANT,download,simulate,DRAWS,SEED,assign_genus
)
from external_macro_genus_conditioned_buffering import genus_risk
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/genus_conditioned_from_verified_job_log.json"
EPS=1e-12

def signs(a):
    return np.where(a>EPS,1.,np.where(a<-EPS,-1.,0.))

def coupling(gap,risk):
    """Draw-by-plant arrays; all unordered pairs contribute, ties zero.
    Positive score means smaller gap co-occurs with larger risk.
    Row contributions average over all other plants of the same degree/site.
    """
    assert gap.shape==risk.shape and gap.ndim==2 and gap.shape[1]>=2
    n,k=gap.shape
    scores=np.zeros_like(gap)
    chunk=max(1,min(32,1000000//(k*k)))
    for a in range(0,n,chunk):
        x=gap[a:a+chunk];y=risk[a:a+chunk]
        z=-signs(x[:,:,None]-x[:,None,:])*signs(y[:,:,None]-y[:,None,:])
        assert np.allclose(z,z.transpose(0,2,1))
        scores[a:a+chunk]=z.sum(axis=2)/(k-1)
    assert np.all(np.abs(scores)<=1+EPS)
    return scores

def collect(d,traits,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(traits)&d.name.map(fm).eq(d.family)]
    names=sorted(q.name.unique());ix={s:i for i,s in enumerate(names)}
    T=np.array([traits[n] for n in names])
    _,genus=np.unique([n.split()[0] for n in names],return_inverse=True)
    rng=np.random.default_rng(SEED);rows=[];banks=[];sites=0
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for site,s in g.groupby(["Latitude","Longitude"],sort=True):
            e=s[[PLANT,"name"]].drop_duplicates()
            if e[PLANT].nunique()<5 or e.name.nunique()<5:continue
            pp=e.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[n] for n in pp[p]} for p in plants]
            sim,_=simulate(rr,DRAWS,rng);sites+=1
            for p,a,b in zip(plants,rr,zip(*sim)):
                if len(a)<3:continue
                o=metrics([a],T)[0];n=metrics(b,T)
                r0=float(genus_risk([a],genus)[0]);r1=genus_risk(b,genus)
                rows.append(dict(study=study,year=int(year),site=site,plant=p,degree=len(a),bank=len(banks),
                    pair_obs=float(o[0]),pair_null=float(n[:,0].mean()),
                    gap_obs=float(o[2]),gap_full=float(n[:,2].mean()),
                    total_gain=float(n[:,2].mean()-o[2]),risk_obs=r0,
                    risk_full=float(r1.mean()),risk_excess=float(r0-r1.mean())))
                banks.append((n[:,2],r1))
    return pd.DataFrame(rows),banks,{"eligible_sites":sites,"linked_species":len(names),"linked_visits":len(q)}

def matched(r,banks):
    out=[];strata=0;potential_pairs=0;all_tied=0
    for _,s in r.groupby(["study","year","site","degree"],sort=True):
        if len(s)<2:continue
        strata+=1;potential_pairs+=len(s)*(len(s)-1)//2
        x=s.gap_obs.to_numpy()[None,:];y=s.risk_obs.to_numpy()[None,:]
        obs=coupling(x,y)[0]
        n=np.column_stack([banks[i][0] for i in s.bank])
        nr=np.column_stack([banks[i][1] for i in s.bank])
        z=coupling(n,nr)
        t=s.copy();t["coupling_obs"]=obs;t["coupling_ref"]=z.mean(axis=0)
        t["coupling_gain"]=t.coupling_obs-t.coupling_ref
        t["null_half_gap"]=np.abs(z[:DRAWS//2].mean(axis=0)-z[DRAWS//2:].mean(axis=0))
        all_tied+=int(np.ptp(y)<=EPS)
        out.append(t)
    d=pd.concat(out,ignore_index=True) if out else r.iloc[0:0].copy()
    return d,{"matched_strata":strata,"unordered_plant_pairs":potential_pairs,"all_observed_risk_tied_strata":all_tied,
              "matched_records":len(d),"unmatched_records":len(r)-len(d)}

def panel(r,mp):
    if r.empty:return {"status":"no_rows","supported":False}
    cols=["coupling_obs","coupling_ref","coupling_gain","gap_obs","gap_full","total_gain","risk_obs","risk_full","risk_excess"]
    z=means(r,cols)
    assert abs(z["coupling_gain"]-z["coupling_obs"]+z["coupling_ref"])<1e-10
    # Reuse the original helper's generic null-minus-observed convention
    # with reversed names to obtain the registered observed-minus-reference.
    a=r.assign(size_obs=r.coupling_ref,size_null=r.coupling_obs,size_gain=r.coupling_gain)
    i=cluster_infer(a,mp,site_columns=("study","year","site"))
    assert abs(i["estimate"]-z["coupling_gain"])<1e-10
    return {"means":z,"inference_observed_minus_reference":i,"supported":bool(i["supported"]),
            "median_null_split_half_gap":float(r.null_half_gap.median())}

def self_test():
    # Perfectly smaller gap with larger risk: +1; opposite: -1.
    x=np.array([[1.,2.,3.],[1.,2.,3.],[1.,1.,1.]])
    y=np.array([[.5,.25,.125],[.125,.25,.5],[.5,.25,.125]])
    a=coupling(x,y);assert np.allclose(a,[[1,1,1],[-1,-1,-1],[0,0,0]])
    b=coupling(np.array([[1.,2.,3.]]),np.array([[.5,.5,.125]]))
    assert np.allclose(b,[[.5,.5,1.]])
    print("FD_MACRO_WITHIN_SITE_TRADEOFF_SELF_TEST_PASS",flush=True)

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
    assert len(raw)==623476 and pins==old["source_pins"] and npins==old["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        rows,banks,diag=collect(net,traits,tax);r,na=assign_genus(rows)
        par=old["panels"][label]
        assert len(r)==par["primary"]["allocation_inference"]["comparisons"]
        for k in diag:assert diag[k]==par["network"][k]
        replay=means(r,["pair_obs","pair_null","gap_obs","gap_full","total_gain","risk_obs","risk_full","risk_excess"])
        assert all(abs(v-par["parent_replay"][k])<1e-10 for k,v in replay.items())
        d,flow=matched(r,banks)
        ans={"network":diag,"name_audit":na,"parent_replay":replay,"matching_flow":flow,
             "primary":panel(d,mp),"degree_ge4_descriptive":panel(d.loc[d.degree.ge(4)],mp)}
        if label=="validation":ans["exclude_discovery_linked_descriptive"]=panel(d.loc[~d.study.map(mp).isin(disc)],mp)
        panels[label]=ans
        print("FD_MACRO_WITHIN_SITE_TRADEOFF_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    out={"source_pins":pins,"network_source_pins":npins,"panels":panels,"primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Original degree/site-matched rank concordance contrast, ties zero, conditional on recorded rosters and specified loss scenarios. No actual response, causal tradeoff or independent field replication."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_WITHIN_SITE_TRADEOFF_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
