#!/usr/bin/env python3
"""Scale-normalized shape diagnostic on original virtual-loss rosters."""
import argparse,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import (
    ROOT,metrics,means,load_traits,corrected_traits,scope,components,
    cluster_infer,prepare_network,BASE,SOURCES,PLANT,download,simulate,DRAWS,
    SEED,assign_genus
)
EPS=1e-12
MIN_VALID=.95
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json"

def shape(v):
    # Column order mean pair, nearest p=.25,.50,.75.
    ok=v[:,0]>EPS
    q=v[ok,2]/v[ok,0]
    assert np.all(q>=-EPS) and np.all(q<=1+EPS)
    return q,ok

def collect(d,traits,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(traits)&d.name.map(fm).eq(d.family)]
    names=sorted(q.name.unique());ix={s:i for i,s in enumerate(names)}
    T=np.array([traits[n] for n in names]);rng=np.random.default_rng(SEED)
    rows=[];sites=0
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for site,s in g.groupby(["Latitude","Longitude"],sort=True):
            e=s[[PLANT,"name"]].drop_duplicates()
            if e[PLANT].nunique()<5 or e.name.nunique()<5:continue
            pp=e.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[n] for n in pp[p]} for p in plants]
            sims,_=simulate(rr,DRAWS,rng);sites+=1
            for p,a,b in zip(plants,rr,zip(*sims)):
                if len(a)<3:continue
                o=metrics([a],T);n=metrics(b,T)
                ro,mo=shape(o);rn,mn=shape(n)
                row={"study":study,"year":int(year),"site":site,"plant":p,"degree":len(a),
                    "pair_obs":float(o[0,0]),"pair_null":float(n[:,0].mean()),
                    "50_obs":float(o[0,2]),"50_null":float(n[:,2].mean()),
                    "observed_nonzero":bool(mo[0]),"valid_null_draws":int(mn.sum())}
                row["50_gain"]=row["50_null"]-row["50_obs"]
                if mo[0] and mn.sum()>=MIN_VALID*DRAWS:
                    row.update(shape_obs=float(ro[0]),shape_null=float(rn.mean()),shape_gain=float(rn.mean()-ro[0]))
                rows.append(row)
    return pd.DataFrame(rows),sites

def panel(r,mp):
    if r.empty:return {"status":"no_rows","supported":False}
    z=r.assign(size_obs=r.shape_obs,size_null=r.shape_null,size_gain=r.shape_gain)
    i=cluster_infer(z,mp,site_columns=("study","year","site"))
    m=means(r,["shape_obs","shape_null","shape_gain","pair_obs","pair_null","50_obs","50_null","50_gain"])
    assert abs(i["estimate"]-m["shape_gain"])<1e-10
    return {"means":m,"inference":i,"supported":bool(i["supported"])}

def self_test():
    t=np.array([0.,1.,3.,7.]);a=metrics([{0,1,2,3}],t);b=metrics([{0,1,2,3}],11*t+17)
    assert np.allclose(shape(a)[0],shape(b)[0])
    assert np.allclose(shape(metrics([{0,2}],t))[0],1)
    z,ok=shape(np.zeros((1,4)));assert len(z)==0 and not ok[0]
    print("FD_MACRO_TRAIT_LOSS_SHAPE_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--out",type=Path);ap.add_argument("--self-test",action="store_true");args=ap.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:ap.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    tax,m,_,pins=load_traits();traits,selection=corrected_traits(m,"bee")
    with TemporaryDirectory() as tmp:
        w=Path(tmp);npins={f:download(BASE+f,w/f,sha,5_000_000,b) for f,(sha,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md)
    disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        rows,sites=collect(net,traits,tax);r,na=assign_genus(rows)
        parent=old["panels"][label]["degree_ge3"]
        assert sites==old["panels"][label]["network"]["eligible_sites"] and len(r)==parent["support"]["records"]
        cols=["pair_obs","pair_null","50_obs","50_null","50_gain"]
        replay=means(r,cols)
        assert all(abs(v-parent["means"][k])<1e-10 for k,v in replay.items())
        valid=r.loc[r.observed_nonzero & r.valid_null_draws.ge(MIN_VALID*DRAWS)].copy()
        assert valid.shape_gain.notna().all()
        p={"parent_replay":replay,"name_audit":na,"parent_records":len(r),"zero_observed_dispersion":int((~r.observed_nonzero).sum()),
           "insufficient_nonzero_null":int((r.observed_nonzero & r.valid_null_draws.lt(MIN_VALID*DRAWS)).sum()),
           "eligible_records":len(valid),"primary":panel(valid,mp),"degree_ge4_descriptive":panel(valid.loc[valid.degree.ge(4)],mp)}
        if label=="validation":p["exclude_discovery_linked_descriptive"]=panel(valid.loc[~valid.study.map(mp).isin(disc)],mp)
        panels[label]=p
        print("FD_MACRO_TRAIT_LOSS_SHAPE_PANEL",label,json.dumps(p,allow_nan=False),flush=True)
    out={"source_pins":pins,"network_source_pins":npins,"panels":panels,
         "primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Post-result scale-free conditional nearest gap divided by each roster mean pair distance; nonzero observed/conditional nonzero null support. Not independent field data, causal mechanism, or functional substitution."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_TRAIT_LOSS_SHAPE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
