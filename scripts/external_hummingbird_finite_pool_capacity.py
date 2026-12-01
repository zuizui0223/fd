#!/usr/bin/env python3
"""Finite-web morphology accounting; exact fixed-margin support for <=4 carriers."""
import argparse
import collections
from functools import lru_cache
import io
import itertools
import json
from pathlib import Path, PurePosixPath
import re
import zipfile

import numpy as np
import pandas as pd

from external_hummingbird_v2_intake import get, table, matrix
from external_hummingbird_local_bill_dispersion import PINS, source_metadata, measured_traits

TOL=1e-10
MAX_STATES=500000

def nonnegative(x):
    if x < -TOL:raise ValueError("Negative energy partition")
    return max(0.,float(x))

def distances(q,D):
    d=q.sum(axis=1).astype(int);c=q.sum(axis=0).astype(int);L=int(d.sum())
    assert L>0 and (d>0).all() and (c>0).all()
    T=float(c@D@c)/(L*L)
    W=sum(float(row@D@row)/(L*int(k)) for row,k in zip(q.astype(float),d))
    return {"total":T,"within":W,"between":nonnegative(T-W),
            "between_share":nonnegative(T-W)/T if T>TOL else None}

def exact_capacity(d,c,D,max_states=MAX_STATES):
    d=tuple(sorted(map(int,d),reverse=True));c=tuple(map(int,c));L=sum(d)
    n=len(d);m=len(c)
    assert 1<=m<=4 and L==sum(c) and L>0 and all(1<=v<=m for v in d)
    rem=[sum(d[i:]) for i in range(n+1)]
    choices={}
    for k in set(d):
        choices[k]=[(S,float(D[np.ix_(S,S)].sum())/(L*k))
                    for S in itertools.combinations(range(m),k)]
    visited=0
    @lru_cache(None)
    def dp(i,left):
        nonlocal visited
        visited+=1
        if visited>max_states:raise OverflowError("Exact state cap")
        if sum(left)!=rem[i] or any(x<0 or x>n-i for x in left):
            return 0,0.,0.,0.
        if i==n:return 1,0.,0.,0.
        opts=[]
        for S,cost in choices[d[i]]:
            if any(left[j]==0 for j in S):continue
            r=list(left)
            for j in S:r[j]-=1
            count,lo,hi,mean=dp(i+1,tuple(r))
            if count:opts.append((count,lo+cost,hi+cost,mean+cost))
        if not opts:return 0,0.,0.,0.
        count=sum(v[0] for v in opts)
        return count,min(v[1] for v in opts),max(v[2] for v in opts),sum((v[0]/count)*v[3] for v in opts)
    try:
        count,lo,hi,mean=dp(0,c)
    except OverflowError:
        return {"status":"state_cap","states":visited}
    finally:dp.cache_clear()
    assert count>0
    return {"status":"exact","matrices":str(count),"states":visited,
            "within_min":lo,"within_max":hi,"within_expected":mean}

def partition(q,D):
    out=distances(q,D);m=q.shape[1]
    if m>4:return out|{"capacity":{"status":"more_than_four_carriers"}}
    c=exact_capacity(q.sum(1),q.sum(0),D)
    if c["status"]!="exact":return out|{"capacity":c}
    T=out["total"];B=out["between"]
    lo=nonnegative(T-c["within_max"]);hi=nonnegative(T-c["within_min"])
    mean=nonnegative(T-c["within_expected"]);width=hi-lo
    assert width>=-TOL and lo-TOL<=B<=hi+TOL and lo-TOL<=mean<=hi+TOL
    fixed=width<=TOL
    if m<=2:assert fixed,"Two-bird capacity must be invariant"
    c.update(between_min=lo,between_max=hi,between_expected=mean,
             between_range=max(0.,width),allocation_invariant=bool(fixed),
             gain=B-mean,position=None if fixed else float(np.clip((B-lo)/width,0,1)))
    return out|{"capacity":c}

def brute(d,c,D):
    m=len(c);options=[list(itertools.combinations(range(m),int(k))) for k in d]
    W=[];L=sum(d)
    for rows in itertools.product(*options):
        counts=collections.Counter(j for r in rows for j in r)
        if tuple(counts[j] for j in range(m))!=tuple(c):continue
        W.append(sum(float(D[np.ix_(r,r)].sum())/(L*len(r)) for r in rows))
    return W

def self_test():
    for q in (np.array([[1,0],[0,1],[1,1]],bool),
              np.array([[1,1,0],[1,0,1],[0,1,0],[0,0,1]],bool),
              np.array([[1,1,0,0],[0,1,1,0],[0,0,1,1],[1,0,0,0]],bool)):
        x=np.arange(q.shape[1],dtype=float)**2;D=np.abs(x[:,None]-x[None,:])
        p=partition(q,D);c=p["capacity"]
        W=brute(q.sum(1),q.sum(0),D)
        assert int(c["matrices"])==len(W)
        assert np.allclose([c["within_min"],c["within_expected"],c["within_max"]],[min(W),np.mean(W),max(W)])
        d=q.sum(1);w=d/d.sum();P=q/d[:,None]
        cross=P@D@P.T;local=np.diag(cross)
        E=cross-.5*local[:,None]-.5*local[None,:]
        assert abs(w@E@w-p["between"])<TOL
        if q.shape[1]==2:assert c["allocation_invariant"] and p["between"]>0
        if q.shape[1]==3:assert not c["allocation_invariant"]
    q=np.ones((3,1),bool);p=partition(q,np.zeros((1,1)))
    assert p["between_share"] is None and p["capacity"]["allocation_invariant"]
    print("FD_HUMMINGBIRD_CAPACITY_SELF_TEST_PASS",flush=True)

def census(raw,meta,tab):
    out=[];seen=set();md=meta.set_index("id")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=sorted(n for n in z.namelist() if PurePosixPath(n).suffix.lower()==".csv" and
            "__MACOSX" not in PurePosixPath(n).parts and not PurePosixPath(n).name.startswith("."))
        assert len(names)==103
        for n in names:
            mt=re.match(r"^(\d+)_",PurePosixPath(n).name);assert mt
            nid=int(mt.group(1));assert nid not in seen and nid in md.index
            seen.add(nid);m=md.loc[nid]
            parsed,k=matrix(z.read(n));assert k==1 and parsed is not None
            plants,birds,x,_,_=parsed
            active=x>0;keep=np.array([b in tab for b in birds],bool)
            q=active[:,keep];bb=np.array(birds,dtype=object)[keep]
            cp=q.any(0);rp=q.any(1);q=q[rp][:,cp];bb=bb[cp]
            r={"network_id":nid,"region":m.region,"plants":int(q.shape[0]),"birds":int(q.shape[1]),
               "carrier_links":int(q.sum()),"original_links":int(active.sum())}
            if not q.size or not q.any():
                r.update(status="empty_carrier_web")
            else:
                x=np.array([tab[b] for b in bb]);D=np.abs(x[:,None]-x[None,:])
                r.update(status="nonempty",**partition(q,D))
            out.append(r)
    return out

def summarize(rows):
    z=[r for r in rows if r["status"]=="nonempty"]
    exact=[r for r in z if r["capacity"]["status"]=="exact"]
    inv=[r for r in exact if r["capacity"]["allocation_invariant"]]
    var=[r for r in exact if not r["capacity"]["allocation_invariant"]]
    def median(v):return float(np.median(v)) if len(v) else None
    return {"matrices":len(rows),"nonempty":len(z),"bird_count_distribution":dict(collections.Counter(str(r["birds"]) for r in z)),
            "carrier_links":sum(r["carrier_links"] for r in rows),"original_links":sum(r["original_links"] for r in rows),
            "median_total":median([r["total"] for r in z]),"median_between":median([r["between"] for r in z]),
            "median_between_share":median([r["between_share"] for r in z if r["between_share"] is not None]),
            "zero_total_webs":sum(r["total"]<=TOL for r in z),
            "exact_small_webs":len(exact),"exact_state_cap":sum(r["capacity"]["status"]=="state_cap" for r in z),
            "invariant_small_webs":len(inv),"invariant_positive_between":sum(r["between"]>TOL for r in inv),
            "variable_small_webs":len(var),"median_exact_capacity_range":median([r["capacity"]["between_range"] for r in exact]),
            "median_variable_capacity_range":median([r["capacity"]["between_range"] for r in var]),
            "median_variable_gain":median([r["capacity"]["gain"] for r in var]),
            "median_variable_position":median([r["capacity"]["position"] for r in var])}

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw={};receipts={}
    for name,h in PINS.items():
        b,r=get(name);assert r["sha256"]==h;raw[name]=b;receipts[name]=r
    meta=source_metadata(table(raw["networkMetadata.csv"])[0])
    tab,ta=measured_traits(table(raw["hummingbirdTraits.csv"])[0])
    rows=census(raw["1_networks.zip"],meta,tab)
    assert len(rows)==103 and sum(r["carrier_links"] for r in rows)==4784 and sum(r["original_links"] for r in rows)==4797
    regions={k:summarize([r for r in rows if r["region"]==k]) for k in sorted({r["region"] for r in rows})}
    assert regions["Caribbean islands"]["matrices"]==19
    out={"source_doi":"10.5281/zenodo.16760450","receipts":receipts,"trait_audit":ta,
         "all":summarize(rows),"region_descriptive":regions,
         "richness_le4_descriptive":{str(k):summarize([r for r in rows if r["birds"]==k]) for k in range(1,5)},
         "networks":rows,"scope":"Post-result finite-web geometry and exact uniform fixed-margin capacity; no regional or population inference. Not the prior distinct-pair primary or a relaxed support gate. Link-degree weighting; no raw biological labels or coordinates."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HUMMINGBIRD_CAPACITY_RESULT",json.dumps({k:v for k,v in out.items() if k!="networks"},allow_nan=False),flush=True)
    for r in rows:print("FD_HUMMINGBIRD_CAPACITY_WEB",json.dumps(r,allow_nan=False),flush=True)

if __name__=="__main__":main()
