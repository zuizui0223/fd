#!/usr/bin/env python3
"""Reciprocal matching of measured two-axis bee morphology in four fixed phytometer plants."""
import argparse
import io
import itertools
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd

from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha
from external_zurich_joint_reproduction import (
    ARCHIVE_SHA, TRAITS, SPECS, captured, read_member, effort_table, distributions, distance,
)

SEED = 20261201
DRAWS = 9999
AXES = ("joint", "itd", "proboscis")
PAIR_KEYS = ("plant_a", "plant_b")
KEYS = ("garden_a", "garden_b", *PAIR_KEYS)
EFFORT_SHA = "e6498d739d255a39a0d2c9d4a6ab6ef3783bd406c16ff58ed54c185e83868370"


def roster(q):
    q=q.dropna(subset=TRAITS)
    return {str(t): np.log2(g[TRAITS].to_numpy(float))
            for t,g in q.groupby("taxon",sort=True)}


def weighted(r):
    arrays=list(r.values())
    n=len(arrays)
    w=np.concatenate([np.full(len(x),1/(n*len(x))) for x in arrays])
    assert np.isclose(w.sum(),1.)
    return {"x":np.concatenate(arrays,axis=0),"w":w}


def contrast(r):
    a,b,c,d=r
    shared=(set(a)|set(b))&(set(c)|set(d))
    rr=[{t:x for t,x in z.items() if t not in shared} for z in r]
    if any(not z for z in rr):
        return None
    strict=all(len(z)>=2 and sum(map(len,z.values()))>=5 for z in rr)
    p=[weighted(z) for z in rr]
    within=np.array([distance(z,z) for z in p]).sum(axis=0)/4
    same=(distance(p[0],p[2])+distance(p[1],p[3]))/2
    swapped=(distance(p[0],p[3])+distance(p[1],p[2]))/2
    gain=swapped-same
    se,xe=same-within,swapped-within
    assert (se>=-1e-9).all() and (xe>=-1e-9).all()
    assert np.allclose(gain,xe-se,atol=1e-10)
    return np.r_[np.maximum(se,0.),np.maximum(xe,0.),gain],strict


def collect(q,eligible):
    rosters={(g,p):roster(t) for (g,p),t in q.groupby(["garden","plant"],sort=True)
             if g in eligible[p]}
    gardens=sorted({g for g,p in rosters})
    rows=[];flow={}
    for a,b in itertools.combinations(sorted(SPECS),2):
        n=0;empty=0
        for g,h in itertools.combinations(gardens,2):
            keys=((g,a),(g,b),(h,a),(h,b))
            if not all(k in rosters for k in keys):continue
            n+=1;z=contrast([rosters[k] for k in keys])
            if z is None:empty+=1;continue
            vals,strict=z
            rows.append((g,h,a,b,*vals,bool(strict)))
        flow[a+"|"+b]={"original_cell_eligible_quartets":n,"empty_after_turnover_exclusion":empty,
                       "retained_quartets":n-empty}
    cols=list(KEYS)+[f"{k}_{ax}" for k in ("same","swapped","gain") for ax in AXES]+["strict"]
    return pd.DataFrame(rows,columns=cols),flow


def gate(rows):
    g=set(rows.garden_a)|set(rows.garden_b)
    p=set(rows.plant_a)|set(rows.plant_b)
    n=len(rows[["garden_a","garden_b"]].drop_duplicates())
    m=len(rows[list(PAIR_KEYS)].drop_duplicates())
    return {"gardens":len(g),"plants":len(p),"garden_pairs":n,"plant_pairs":m,
            "quartets":len(rows),"sample_gate":len(g)>=15 and len(p)>=3 and n>=30 and m>=2}


def stats(rows,bootstrap=True):
    out=gate(rows)
    out["robust_descriptive"]=False
    if rows.empty:return out|{"status":"no_rows"}
    cols=[f"{k}_{ax}" for k in ("same","swapped","gain") for ax in AXES]
    means=rows.groupby(list(PAIR_KEYS))[cols].mean().mean()
    out["estimate"]={k:float(v) for k,v in means.items()}
    out["status"]="descriptive"
    for ax in AXES:
        assert abs(means[f"swapped_{ax}"]-means[f"same_{ax}"]-means[f"gain_{ax}"])<1e-9
    if not bootstrap:return out
    gardens=sorted(set(rows.garden_a)|set(rows.garden_b));N=len(gardens)
    ids={g:i for i,g in enumerate(gardens)}
    rng=np.random.default_rng(SEED)
    mult=rng.multinomial(N,np.full(N,1/N),size=DRAWS)
    valid=np.ones(DRAWS,dtype=bool);sums=np.zeros((DRAWS,3))
    deletions=np.zeros((N,3));del_valid=np.ones(N,dtype=bool)
    K=0
    for _,r in rows.groupby(list(PAIR_KEYS),sort=True):
        K+=1
        i=r.garden_a.map(ids).to_numpy();j=r.garden_b.map(ids).to_numpy()
        x=r[[f"gain_{ax}" for ax in AXES]].to_numpy(float)
        weights=mult[:,i]*mult[:,j]
        den=weights.sum(axis=1)
        valid &= den>0
        sums += np.divide(weights@x,den[:,None],out=np.zeros((DRAWS,3)),where=den[:,None]>0)
        for h in range(N):
            keep=(i!=h)&(j!=h)
            if not keep.any():del_valid[h]=False
            else:deletions[h]+=x[keep].mean(axis=0)
    draws=sums[valid]/K
    dv=deletions[del_valid]/K
    interval=np.quantile(draws,[.025,.975],axis=0).T if len(draws)>=.95*DRAWS else None
    dr=np.stack([dv.min(axis=0),dv.max(axis=0)],axis=1) if len(dv) else None
    out.update(bootstrap_draws=DRAWS,valid_bootstrap_draws=len(draws),
               conditional_ci={ax:interval[k].tolist() for k,ax in enumerate(AXES)} if interval is not None else None,
               garden_deletions_attempted=N,garden_deletions_estimable=len(dv),
               garden_deletion_ranges={ax:dr[k].tolist() for k,ax in enumerate(AXES)} if dr is not None else None)
    out["robust_descriptive"]=bool(out["sample_gate"] and means["gain_joint"]>0
        and interval is not None and interval[0,0]>0 and len(dv)==N and dr[0,0]>0)
    return out


def analyze(rows):
    pair_support=[];included=[]
    for key,r in rows.groupby(list(PAIR_KEYS),sort=True):
        g=gate(r);keep=g["gardens"]>=10 and g["garden_pairs"]>=20
        pair_support.append({"plant_pair":list(key),"included":bool(keep),**g,
                             "estimate":stats(r,False)["estimate"]})
        if keep:included.append(r)
    primary=pd.concat(included,ignore_index=True) if included else rows.iloc[:0].copy()
    results={"plant_pair_support":pair_support,"primary":stats(primary),
             "all_eligible_descriptive":stats(rows,False),
             "strict_post_exclusion_descriptive":stats(primary.loc[primary.strict],False),
             "plant_deletions_descriptive":[]}
    for p in sorted(set(primary.plant_a)|set(primary.plant_b)):
        z=primary.loc[primary.plant_a.ne(p)&primary.plant_b.ne(p)]
        results["plant_deletions_descriptive"].append({"omitted_plant":p,**stats(z,False)})
    return results


def self_test():
    def one(name,x):return {name:np.array([x],float)}
    r=[one("a",[0,0]),one("b",[2,2]),one("c",[0,0]),one("d",[2,2])]
    z,strict=contrast(r)
    assert not strict and np.allclose(z[:3],0) and np.allclose(z[6:],[2*np.sqrt(2),2,2])
    r[2]=one("a",[0,0]);assert contrast(r) is None
    rr=[]
    for g,h in itertools.combinations([str(i) for i in range(16)],2):
        for a,b in (("carrot","radish"),("carrot","comfrey")):
            rr.append((g,h,a,b,0.,0.,0.,1.,1.,1.,1.,1.,1.,True))
    cols=list(KEYS)+[f"{k}_{ax}" for k in ("same","swapped","gain") for ax in AXES]+["strict"]
    out=analyze(pd.DataFrame(rr,columns=cols))
    assert out["primary"]["robust_descriptive"]
    assert np.allclose(out["primary"]["conditional_ci"]["joint"],[1.,1.])
    assert analyze(pd.DataFrame([],columns=cols))["primary"]["status"]=="no_rows"
    print("FD_ZURICH_MEASURED_IDENTITY_SELF_TEST_PASS",flush=True)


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
    assert [ca[k] for k in ("bee_captures","adult_legitimate_bees","joint_valid_bees")]==[3825,3615,3340]
    assert {p:len(g) for p,g in eligible.items()}=={"carrot":23,"radish":23,"sainfoin":7,"comfrey":20}
    rows,flow=collect(q,eligible)
    out={"archive_sha256":ARCHIVE_SHA,"effort":er,"captures":ca,"local_support":da,
         "flow":flow,**analyze(rows),
         "scope":"Measured individual joint morphology, four fixed plants, single city. No reproductive outcomes read, causal/independent population inference or island claim."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_MEASURED_IDENTITY_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
