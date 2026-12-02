#!/usr/bin/env python3
"""Normalize the original cross-fitted proboscis residual quartet contrast."""
import argparse
import io
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd
from external_zurich_envidat_intake import URL,MAX_ARCHIVE,fetch,sha
from external_zurich_joint_reproduction import ARCHIVE_SHA,TRAITS,captured,read_member,effort_table,distributions
from external_zurich_measured_plant_identity import EFFORT_SHA,KEYS,PAIR_KEYS,roster,collect,analyze,gate
from external_zurich_proboscis_allometry import fit_allometry,residual_roster,residual_rows,residual_contrast,summary as old_summary
from external_zurich_normalized_alignment import EPS,summary as normalized_summary
from external_nz_seed_alignment import dist

ROOT=Path(__file__).resolve().parents[1]

def geom(rosters,beta):
    shared=(set(rosters[0])|set(rosters[1]))&(set(rosters[2])|set(rosters[3]))
    rr=[{t:x for t,x in r.items() if t not in shared} for r in rosters]
    assert all(rr)
    p=[residual_roster(r,beta) for r in rr]
    D=np.zeros((4,4))
    for i in range(4):
        for j in range(i,4):
            x,w=p[i];y,v=p[j]
            D[i,j]=D[j,i]=dist(x,w,y,v)
    h1=D[0,1]-(D[0,0]+D[1,1])/2
    h2=D[2,3]-(D[2,2]+D[3,3])/2
    assert min(h1,h2)>=-1e-10
    h1,h2=max(0.,h1),max(0.,h2)
    g=(D[0,3]+D[1,2]-D[0,2]-D[1,3])/2
    mag=float(np.sqrt(h1*h2))
    assert abs(g)<=mag+1e-10
    ok=h1>EPS and h2>EPS
    cosine=float(np.clip(g/mag,-1,1)) if ok else 0.
    if ok:assert abs(g-mag*cosine)<1e-10
    within=np.trace(D)/4
    same=max(0.,(D[0,2]+D[1,3])/2-within)
    swap=max(0.,(D[0,3]+D[1,2])/2-within)
    assert np.allclose([same,swap,g],residual_contrast(rosters,beta),rtol=0,atol=1e-10)
    return same,swap,g,h1,h2,mag,cosine,ok

def build(parent,rosters,train,omit=None):
    base=train if omit is None else train.loc[train.garden.ne(omit)]
    selected=parent if omit is None else parent.loc[parent.garden_a.ne(omit)&parent.garden_b.ne(omit)]
    rows=[];fits={}
    for g,h,a,b,strict in selected[list(KEYS)+["strict"]].itertuples(index=False,name=None):
        if (g,h) not in fits:
            fit=fit_allometry(base.loc[~base.garden.isin([g,h])])
            if fit is None:return None,None
            fits[g,h]=fit
        beta,_=fits[g,h]
        v=geom([rosters[k] for k in ((g,a),(g,b),(h,a),(h,b))],beta)
        rows.append((g,h,a,b,strict,*v))
    cols=list(KEYS)+["strict","same","swapped","gain","h1_residual","h2_residual","magnitude","cosine_residual","informative"]
    z=pd.DataFrame(rows,columns=cols)
    assert z[list(KEYS)].reset_index(drop=True).equals(selected[list(KEYS)].reset_index(drop=True))
    slopes=[float(v[0][1]) for v in fits.values()]
    return z,{"models":len(fits),"slope_range":[min(slopes),max(slopes)] if slopes else None}

def point(z,pairs):
    if z is None or z.empty or set(z[list(PAIR_KEYS)].itertuples(index=False,name=None))!=pairs:return None
    return float(z.groupby(list(PAIR_KEYS)).cosine_residual.mean().mean())

def evaluate(parent,rosters,train,pairs):
    rows,fit=build(parent,rosters,train)
    if rows is None:return {"status":"training_support_failure","supported_descriptive":False}
    valid=rows.loc[rows.informative]
    main=normalized_summary(valid,"residual",pairs)
    neutral=normalized_summary(rows,"residual",pairs)
    strict=normalized_summary(valid.loc[valid.strict],"residual",pairs)
    gardens=sorted(set(parent.garden_a)|set(parent.garden_b))
    deletions=[];neutral_deletions=[]
    for h in gardens:
        d,_=build(parent,rosters,train,h)
        if d is None:continue
        x=point(d.loc[d.informative],pairs)
        y=point(d,pairs)
        if x is not None:deletions.append(x)
        if y is not None:neutral_deletions.append(y)
    def audit(v):return {"attempted":len(gardens),"estimable":len(v),"range":[min(v),max(v)] if v else None}
    refit=audit(deletions)
    # Inherited summary conditions on fixed original fits. The additional
    # refitted leave-garden gate is required, not a substitute for uncertainty.
    supported=bool(main["supported_descriptive"] and refit["estimable"]==len(gardens) and refit["range"][0]>0)
    return {"status":"estimated","supported_descriptive":supported,
            "fit_audit":fit,"parent_estimate":old_summary(rows),
            "undefined":len(rows)-len(valid),"conditional":main,
            "neutral_descriptive":neutral,"strict_descriptive":strict,
            "refitted_deletions":refit,"neutral_refitted_deletions":audit(neutral_deletions)}

def self_test():
    def one(n,size,res):return {n:np.array([[size,1+2*size+res]],float)}
    r=[one("a",0,0),one("b",2,2),one("c",4,0),one("d",5,2)]
    beta=np.array([1.,2.])
    z=geom(r,beta);assert np.allclose(z[3:7],[2,2,2,1]) and z[-1]
    assert np.isclose(geom([r[0],r[1],r[3],r[2]],beta)[6],-1)
    zero=[one("a",0,0),one("b",2,0),one("c",4,0),one("d",5,2)]
    assert not geom(zero,beta)[-1]
    rng=np.random.default_rng(17)
    for _ in range(100):
        r=[{str(j):rng.normal(size=(3,2))} for j in range(4)]
        z=geom(r,beta)
        assert np.isclose(z[6],geom([r[2],r[3],r[0],r[1]],beta)[6])
        assert np.isclose(z[6],-geom([r[0],r[1],r[3],r[2]],beta)[6])
    print("FD_ZURICH_NORMALIZED_ALLOMETRY_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads((ROOT/"results/20261201_external_zurich/proboscis_allometry_from_verified_job_log.json").read_text())["result"]
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        effort,er=effort_table(z);assert er["sha256"]==EFFORT_SHA
        q,ca=captured(read_member(z,"individual_traits.csv"),read_member(z,"taxa_checklist.csv"))
        eligible,_=distributions(q,effort)
    assert ca["joint_valid_bees"]==3340
    rows,flow=collect(q,eligible);parent=analyze(rows)
    assert parent["primary"]["quartets"]==329 and parent["primary"]["gardens"]==22
    for key,v in old["parent_primary"]["estimate"].items():
        assert abs(parent["primary"]["estimate"][key]-v)<1e-10
    pairs={tuple(x["plant_pair"]) for x in parent["plant_pair_support"] if x["included"]}
    main=rows.loc[[tuple(x) in pairs for x in rows[list(PAIR_KEYS)].itertuples(index=False,name=None)]].reset_index(drop=True)
    assert len(main)==329
    rosters={(g,p):roster(t) for (g,p),t in q.groupby(["garden","plant"],sort=True) if g in eligible[p]}
    train=q.loc[[g in eligible[p] for g,p in q[["garden","plant"]].itertuples(index=False,name=None)]].dropna(subset=TRAITS).copy()
    train["log_itd"]=np.log2(train[TRAITS[0]]);train["log_prob"]=np.log2(train[TRAITS[1]])
    assert len(train)==old["training_individuals"] and train.taxon.nunique()==old["training_taxa"]
    original,_=residual_rows(main,rosters,train);assert original is not None
    check,_=build(main,rosters,train);assert check is not None
    assert original[list(KEYS)].equals(check[list(KEYS)])
    assert np.allclose(original[["same","swapped","gain"]],check[["same","swapped","gain"]],rtol=0,atol=1e-10)
    for k,v in old["estimate"].items():assert abs(old_summary(check)[k]-v)<1e-10
    result=evaluate(main,rosters,train,pairs)
    out={"archive_sha256":ARCHIVE_SHA,"training_individuals":len(train),"training_taxa":int(train.taxon.nunique()),
         "parent_primary":parent["primary"],"fixed_pair_types":[list(x) for x in sorted(pairs)],
         "parent_residual_replay":old_summary(check),"result":result,
         "scope":"Post-result normalized cross-fitted residual energy alignment, fixed three plant pairs and one city; no causal independence, independent regional replication or reproductive inference."}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_NORMALIZED_ALLOMETRY_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
