#!/usr/bin/env python3
"""Cross-fitted proboscis residual alignment on the unchanged measured plant quartets."""
import argparse
import io
import json
from pathlib import Path
import zipfile
import numpy as np
import pandas as pd

from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha
from external_zurich_joint_reproduction import ARCHIVE_SHA, TRAITS, captured, read_member, effort_table, distributions
from external_zurich_measured_plant_identity import EFFORT_SHA, SEED, DRAWS, PAIR_KEYS, KEYS, roster, weighted, collect, gate, analyze
from external_nz_seed_alignment import dist


def fit_allometry(training):
    if training.garden.nunique()<10:return None
    means=training.groupby("taxon")[["log_itd","log_prob"]].mean()
    if len(means)<10:return None
    X=np.column_stack([np.ones(len(means)),means.log_itd.to_numpy()])
    b,_,rank,_=np.linalg.lstsq(X,means.log_prob.to_numpy(),rcond=None)
    if rank!=2 or not np.isfinite(b).all():return None
    return b,{"gardens":int(training.garden.nunique()),"taxa":len(means),"individuals":len(training)}


def residual_roster(r,b):
    v=weighted(r)
    return v["x"][:,1]-b[0]-b[1]*v["x"][:,0],v["w"]


def residual_contrast(rosters,b):
    a,c,d,e=rosters
    shared=(set(a)|set(c))&(set(d)|set(e))
    r=[{t:x for t,x in z.items() if t not in shared} for z in rosters]
    assert all(r)
    p=[residual_roster(z,b) for z in r]
    def D(i,j):
        x,w=p[i];y,v=p[j]
        return dist(x,w,y,v)
    within=sum(D(i,i) for i in range(4))/4
    same=(D(0,2)+D(1,3))/2-within
    swapped=(D(0,3)+D(1,2))/2-within
    assert min(same,swapped)>=-1e-9
    return max(0.,same),max(0.,swapped),swapped-same


def residual_rows(parent,rosters,training,omit=None):
    base=training if omit is None else training.loc[training.garden.ne(omit)]
    selected=parent if omit is None else parent.loc[parent.garden_a.ne(omit)&parent.garden_b.ne(omit)]
    out=[];fits={}
    for g,h,a,b in selected[list(KEYS)].itertuples(index=False,name=None):
        if (g,h) not in fits:
            fit=fit_allometry(base.loc[~base.garden.isin([g,h])])
            if fit is None:return None,None
            fits[g,h]=fit
        beta,_=fits[g,h]
        vals=residual_contrast([rosters[k] for k in ((g,a),(g,b),(h,a),(h,b))],beta)
        out.append((g,h,a,b,*vals))
    r=pd.DataFrame(out,columns=list(KEYS)+["same","swapped","gain"])
    assert len(r)==len(selected) and r[list(KEYS)].reset_index(drop=True).equals(selected[list(KEYS)].reset_index(drop=True))
    slopes=[float(b[1]) for b,_ in fits.values()]
    support=[d for _,d in fits.values()]
    return r,{"models":len(fits),"slope_range":[min(slopes),max(slopes)] if slopes else None,
              "training_gardens_range":[min(d["gardens"] for d in support),max(d["gardens"] for d in support)] if support else None,
              "training_taxa_range":[min(d["taxa"] for d in support),max(d["taxa"] for d in support)] if support else None}


def summary(r):
    cols=["same","swapped","gain"]
    v=r.groupby(list(PAIR_KEYS))[cols].mean().mean()
    return {k:float(v[k]) for k in cols}


def interval(r):
    gardens=sorted(set(r.garden_a)|set(r.garden_b));n=len(gardens)
    ids={g:i for i,g in enumerate(gardens)}
    mult=np.random.default_rng(SEED).multinomial(n,np.full(n,1/n),size=DRAWS)
    valid=np.ones(DRAWS,dtype=bool);sums=np.zeros(DRAWS)
    groups=list(r.groupby(list(PAIR_KEYS),sort=True))
    for _,z in groups:
        w=mult[:,z.garden_a.map(ids).to_numpy()]*mult[:,z.garden_b.map(ids).to_numpy()]
        den=w.sum(axis=1);valid &= den>0
        sums+=np.divide(w@z.gain.to_numpy(),den,out=np.zeros(DRAWS),where=den>0)
    draws=sums[valid]/len(groups)
    return {"valid_draws":len(draws),"conditional_ci95":np.quantile(draws,[.025,.975]).tolist() if len(draws)>=.95*DRAWS else None}


def self_test():
    rows=[]
    for g in range(12):
        for t in range(12):
            rows.append((str(g),str(t),float(t),1+2*t))
    d=pd.DataFrame(rows,columns=["garden","taxon","log_itd","log_prob"])
    b,s=fit_allometry(d)
    assert np.allclose(b,[1,2]) and s["taxa"]==12
    r=[{"a":np.array([[0.,1.]])},{"b":np.array([[2.,6.]])},
       {"c":np.array([[1.,3.]])},{"d":np.array([[3.,8.]])}]
    assert np.allclose(residual_contrast(r,b),[0.,1.,1.])
    assert fit_allometry(d.loc[d.garden.eq("0")]) is None
    print("FD_ZURICH_PROBOSCIS_ALLOMETRY_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        effort,er=effort_table(z);assert er["sha256"]==EFFORT_SHA
        q,ca=captured(read_member(z,"individual_traits.csv"),read_member(z,"taxa_checklist.csv"))
        eligible,da=distributions(q,effort)
    assert ca["joint_valid_bees"]==3340
    rows,flow=collect(q,eligible);parent=analyze(rows)
    assert parent["primary"]["quartets"]==329 and parent["primary"]["gardens"]==22
    for key,v in (("gain_joint",1.2690623788129909),("gain_itd",.6790087698476542),("gain_proboscis",1.0869613972145944)):
        assert abs(parent["primary"]["estimate"][key]-v)<1e-10
    pair_types={tuple(x["plant_pair"]) for x in parent["plant_pair_support"] if x["included"]}
    main=rows.loc[[tuple(x) in pair_types for x in rows[list(PAIR_KEYS)].itertuples(index=False,name=None)]].reset_index(drop=True)
    assert len(main)==329
    rosters={(g,p):roster(t) for (g,p),t in q.groupby(["garden","plant"],sort=True) if g in eligible[p]}
    train=q.loc[[g in eligible[p] for g,p in q[["garden","plant"]].itertuples(index=False,name=None)]].dropna(subset=TRAITS).copy()
    train["log_itd"]=np.log2(train[TRAITS[0]]);train["log_prob"]=np.log2(train[TRAITS[1]])
    r,fa=residual_rows(main,rosters,train)
    out={"source_archive_sha256":ARCHIVE_SHA,"effort":er,"parent_primary":parent["primary"],
         "training_individuals":len(train),"training_taxa":int(train.taxon.nunique()),
         "primary_supported_descriptive":False,"status":"training_support_failure"}
    if r is not None:
        est=summary(r);ci=interval(r);g=gate(r)
        strict=r.loc[main.strict.to_numpy()]
        pair_stats=[{"plant_pair":list(k),"quartets":len(z),**summary(z)} for k,z in r.groupby(list(PAIR_KEYS),sort=True)]
        gardens=sorted(set(r.garden_a)|set(r.garden_b));deletions=[]
        for h in gardens:
            d,_=residual_rows(main,rosters,train,omit=h)
            if d is None or len(d[list(PAIR_KEYS)].drop_duplicates())!=len(pair_types):continue
            deletions.append(summary(d)["gain"])
        lo=min(deletions) if deletions else None
        ok=bool(g["sample_gate"] and est["gain"]>0 and ci["conditional_ci95"] is not None and ci["conditional_ci95"][0]>0 and len(deletions)==len(gardens) and lo>0)
        out.update(status="descriptive",primary_supported_descriptive=ok,support=g,fit_audit=fa,
                   estimate=est,bootstrap=ci,plant_pair_estimates=pair_stats,
                   strict_descriptive={"quartets":len(strict),**summary(strict)} if len(strict) else {"quartets":0},
                   refitted_garden_deletions={"attempted":len(gardens),"estimable":len(deletions),"range":[lo,max(deletions)] if deletions else None})
    out["scope"]="Post-result measured morphology diagnostic on fixed plant quartets. Conditional linear allometric residual, not causal independence, reproductive or population-level inference."
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_PROBOSCIS_ALLOMETRY_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
