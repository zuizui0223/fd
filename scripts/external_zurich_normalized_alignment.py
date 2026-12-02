#!/usr/bin/env python3
"""Post-result normalized energy alignment on the unchanged Zurich measured quartets."""
import argparse
import io
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha
from external_zurich_joint_reproduction import ARCHIVE_SHA, TRAITS, captured, read_member, effort_table, distributions, distance
from external_zurich_measured_plant_identity import EFFORT_SHA, SEED, DRAWS, PAIR_KEYS, KEYS, AXES, roster, weighted, collect, gate, analyze

ROOT=Path(__file__).resolve().parents[1]
EPS=1e-12

def geometry(rosters):
    shared=(set(rosters[0])|set(rosters[1]))&(set(rosters[2])|set(rosters[3]))
    filtered=[{k:v for k,v in r.items() if k not in shared} for r in rosters]
    assert all(filtered)
    p=[weighted(r) for r in filtered]
    D=np.zeros((4,4,3))
    for j in range(4):
        for k in range(j,4):
            D[j,k]=D[k,j]=distance(p[j],p[k])
    h1=D[0,1]-(D[0,0]+D[1,1])/2
    h2=D[2,3]-(D[2,2]+D[3,3])/2
    assert min(h1.min(),h2.min())>=-1e-10
    h1=np.maximum(h1,0);h2=np.maximum(h2,0)
    g=(D[0,3]+D[1,2]-D[0,2]-D[1,3])/2
    mag=np.sqrt(h1*h2)
    assert np.all(np.abs(g)<=mag+1e-10)
    valid=(h1>EPS)&(h2>EPS)
    C=np.clip(np.divide(g,mag,out=np.zeros_like(g),where=valid),-1,1)
    assert np.allclose(g[valid],(mag*C)[valid],atol=1e-10,rtol=0)
    return h1,h2,g,mag,C,valid

def summary(rows,axis,required_pairs):
    col="cosine_"+axis
    sup=gate(rows)
    pair_stats=[]
    current=set()
    for pair,z in rows.groupby(list(PAIR_KEYS),sort=True):
        current.add(pair)
        pair_stats.append({"plant_pair":list(pair),**gate(z),"mean":float(z[col].mean())})
    pair_gate=(current==required_pairs and all(x["gardens"]>=10 and x["garden_pairs"]>=20 for x in pair_stats))
    out={"support":sup,"pair_support":pair_stats,"fixed_pair_support":pair_gate,
         "mean":None,"conditional_ci95":None,"deletion_range":None,"supported_descriptive":False}
    if rows.empty or current!=required_pairs:return out
    out["mean"]=float(rows.groupby(list(PAIR_KEYS))[col].mean().mean())
    out["positive_negative_tied_raw"]=[int((rows[col]>EPS).sum()),int((rows[col]<-EPS).sum()),int((rows[col].abs()<=EPS).sum())]
    out["mean_H1"]=float(rows.groupby(list(PAIR_KEYS))["h1_"+axis].mean().mean())
    out["mean_H2"]=float(rows.groupby(list(PAIR_KEYS))["h2_"+axis].mean().mean())
    gardens=sorted(set(rows.garden_a)|set(rows.garden_b));N=len(gardens)
    ids={g:i for i,g in enumerate(gardens)}
    mult=np.random.default_rng(SEED).multinomial(N,np.full(N,1/N),size=DRAWS)
    valid=np.ones(DRAWS,dtype=bool);sums=np.zeros(DRAWS)
    deletions=np.zeros(N);del_valid=np.ones(N,dtype=bool);K=len(required_pairs)
    for _,z in rows.groupby(list(PAIR_KEYS),sort=True):
        i=z.garden_a.map(ids).to_numpy();j=z.garden_b.map(ids).to_numpy();v=z[col].to_numpy()
        w=mult[:,i]*mult[:,j];den=w.sum(axis=1);valid &= den>0
        sums+=np.divide(w@v,den,out=np.zeros(DRAWS),where=den>0)
        for t in range(N):
            keep=(i!=t)&(j!=t)
            if not keep.any():del_valid[t]=False
            else:deletions[t]+=v[keep].mean()
    draws=sums[valid]/K;deletions=deletions[del_valid]/K
    ci=np.quantile(draws,[.025,.975]).tolist() if len(draws)>=.95*DRAWS else None
    dr=[float(deletions.min()),float(deletions.max())] if len(deletions) else None
    out.update(conditional_ci95=ci,valid_draws=len(draws),deletions_attempted=N,deletions_estimable=len(deletions),deletion_range=dr)
    out["supported_descriptive"]=bool(sup["sample_gate"] and pair_gate and out["mean"]>0 and ci is not None and ci[0]>0 and len(deletions)==N and dr[0]>0)
    return out

def self_test():
    def one(t,x):return {t:np.array([x],float)}
    a,b,c,d=[one(str(i),x) for i,x in enumerate(([0,0],[2,2],[0,0],[2,2]))]
    assert np.allclose(geometry([a,b,c,d])[4],1)
    assert np.allclose(geometry([a,b,d,c])[4],-1)
    assert not geometry([a,a,c,d])[-1].any()
    rng=np.random.default_rng(20261201)
    for _ in range(100):
        r=[{str(j):rng.normal(size=(3,2))} for j in range(4)]
        h1,h2,g,mag,C,valid=geometry(r)
        assert np.allclose(C,geometry([r[2],r[3],r[0],r[1]])[4])
        assert np.allclose(C,-geometry([r[0],r[1],r[3],r[2]])[4])
    print("FD_ZURICH_NORMALIZED_ALIGNMENT_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads((ROOT/"results/20261201_external_zurich/measured_plant_identity_from_verified_job_log.json").read_text())["result"]
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        effort,er=effort_table(z);assert er["sha256"]==EFFORT_SHA
        q,ca=captured(read_member(z,"individual_traits.csv"),read_member(z,"taxa_checklist.csv"))
        eligible,da=distributions(q,effort)
    assert [ca[k] for k in ("bee_captures","adult_legitimate_bees","joint_valid_bees")]==[3825,3615,3340]
    rows,flow=collect(q,eligible);parent=analyze(rows)
    assert flow==old["flow"]
    assert parent["primary"]["quartets"]==329 and parent["primary"]["gardens"]==22
    for key,val in old["primary"]["estimate"].items():
        assert abs(parent["primary"]["estimate"][key]-val)<1e-10
    pairs={tuple(x["plant_pair"]) for x in parent["plant_pair_support"] if x["included"]}
    assert pairs=={tuple(x["plant_pair"]) for x in old["plant_pair_support"] if x["included"]}
    main=rows.loc[[tuple(x) in pairs for x in rows[list(PAIR_KEYS)].itertuples(index=False,name=None)]].reset_index(drop=True)
    assert len(main)==329
    rosters={(g,p):roster(t) for (g,p),t in q.groupby(["garden","plant"],sort=True) if g in eligible[p]}
    vals=[]
    for r in main.itertuples(index=False):
        g,h,a,b=r.garden_a,r.garden_b,r.plant_a,r.plant_b
        out=geometry([rosters[k] for k in ((g,a),(g,b),(h,a),(h,b))])
        assert np.allclose(out[2],[r.gain_joint,r.gain_itd,r.gain_proboscis],atol=1e-10,rtol=0)
        vals.append(out)
    for k,axis in enumerate(AXES):
        for j,n in enumerate(("h1","h2","inner","magnitude","cosine","informative")):
            main[n+"_"+axis]=[v[j][k] for v in vals]
    panels={}
    for axis in AXES:
        z=main.loc[main["informative_"+axis]]
        panels[axis]={"undefined":len(main)-len(z),
            "conditional":summary(z,axis,pairs),"neutral_descriptive":summary(main,axis,pairs),
            "strict_descriptive":summary(z.loc[z.strict],axis,pairs)}
    out={"archive_sha256":ARCHIVE_SHA,"parent_replay":parent["primary"],"fixed_pair_types":[list(x) for x in sorted(pairs)],
         "panels":panels,"primary_supported_descriptive":panels["joint"]["conditional"]["supported_descriptive"],
         "scope":"Post-result joint normalized energy contrast, three fixed plant-pair types, single-city measured case; marginals and strict roster descriptive. No independent regional, causal or reproductive inference."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_NORMALIZED_ALIGNMENT_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
