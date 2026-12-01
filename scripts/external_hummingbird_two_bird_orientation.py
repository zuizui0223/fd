#!/usr/bin/env python3
"""Exact two-bird corolla orientation on external pinned observed webs."""
import argparse
import collections
import io
import itertools
import json
import math
from pathlib import Path, PurePosixPath
import re
import zipfile

import numpy as np
import pandas as pd
from external_hummingbird_v2_intake import get, table, matrix, norm
from external_hummingbird_local_bill_dispersion import PINS, source_metadata, measured_traits, valid_binomial
from external_hummingbird_finite_pool_capacity import partition

def plant_traits(f):
    assert len(f)==1031 and {"species","corolla"}<=set(f)
    s=f.species.map(norm)
    val=pd.to_numeric(f.corolla,errors="coerce")
    exact=s.map(valid_binomial).notna()
    dup=s.duplicated(keep=False)
    good=exact&~dup&val.notna()&np.isfinite(val)&val.gt(0)
    tab={x:float(y) for x,y in zip(s[good],val[good])}
    return tab,{"source_rows":len(f),"positive_finite":int((val.notna()&np.isfinite(val)&val.gt(0)).sum()),
                "ambiguous_duplicate_rows":int(dup.sum()),"exact_unique_positive_carriers":len(tab)}

def midranks2(v):
    order=np.argsort(v,kind="stable")
    r=np.zeros(len(v),dtype=int);i=0
    while i<len(v):
        j=i+1
        while j<len(v) and v[order[j]]==v[order[i]]:j+=1
        # Ranks are 1-based; twice mean rank = (i+1)+j.
        r[order[i:j]]=i+1+j;i=j
    return r

def rank_distribution(r,k):
    a=[collections.Counter() for _ in range(k+1)];a[0][0]=1
    for i,v in enumerate(r):
        for j in range(min(k,i+1),0,-1):
            for s,c in a[j-1].items():a[j][s+int(v)]+=c
    assert sum(a[k].values())==math.comb(len(r),k)
    return a[k]

def orient(v,long):
    v=np.asarray(v,float);long=np.asarray(long,bool)
    n=len(v);k=int(long.sum());s=n-k
    out={"measured_singletons":n,"long_bird_plants":k,"short_bird_plants":s}
    if min(k,s)<2:return out|{"status":"insufficient_two_each"}
    if np.ptp(v)==0:return out|{"status":"constant_corolla"}
    r=midranks2(v);obs=int(r[long].sum());d=rank_distribution(r,k)
    den=2*k*s;offset=k*(k+1)
    auc=lambda x:(x-offset)/den
    N=sum(d.values());A=auc(obs)
    direct=float(((v[long,None]>v[~long][None,:])+.5*(v[long,None]==v[~long][None,:])).mean())
    assert abs(A-direct)<1e-12 and obs in d
    expected=sum((c/N)*auc(x) for x,c in d.items())
    assert abs(expected-.5)<1e-12
    return out|{"status":"descriptive","auc":A,"expected":expected,
                "attainable_min":auc(min(d)),"attainable_max":auc(max(d)),
                "assignments":str(N),
                "inclusive_upper_tail":sum(c for x,c in d.items() if x>=obs)/N,
                "inclusive_lower_tail":sum(c for x,c in d.items() if x<=obs)/N}

def self_test():
    v=np.array([1.,1.,2.,4.,7.]);long=np.array([0,1,0,1,0],bool)
    r=midranks2(v);D=rank_distribution(r,2)
    assert D==collections.Counter(sum(int(r[i]) for i in p) for p in itertools.combinations(range(5),2))
    z=orient(v,long);assert z["status"]=="descriptive"
    assert orient(np.ones(4),[1,1,0,0])["status"]=="constant_corolla"
    assert orient([1,2,3],[1,0,0])["status"]=="insufficient_two_each"
    q=np.array([[1,0],[1,0],[0,1],[0,1],[1,1]],bool)
    a=partition(q,np.array([[0.,1.],[1.,0.]]));b=partition(q[:,::-1],np.array([[0.,1.],[1.,0.]]))
    assert a["capacity"]["allocation_invariant"] and abs(a["between"]-b["between"])<1e-12
    assert orient([1,2,3,4],[0,0,1,1])["auc"]==1 and orient([1,2,3,4],[1,1,0,0])["auc"]==0
    print("FD_HUMMINGBIRD_TWO_BIRD_ORIENTATION_SELF_TEST_PASS",flush=True)

def census(raw,meta,btab,ptab):
    md=meta.set_index("id");rows=[]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=sorted(n for n in z.namelist() if PurePosixPath(n).suffix.lower()==".csv" and
            "__MACOSX" not in PurePosixPath(n).parts and not PurePosixPath(n).name.startswith("."))
        assert len(names)==103
        for n in names:
            mt=re.match(r"^(\d+)_",PurePosixPath(n).name);assert mt
            nid=int(mt.group(1));m=md.loc[nid]
            parsed,k=matrix(z.read(n));assert k==1 and parsed is not None
            plants,birds,x,_,_=parsed;active=x>0
            keep=np.array([b in btab for b in birds],bool);q=active[:,keep]
            cp=q.any(0);bb=np.array(birds,dtype=object)[keep][cp];q=q[:,cp]
            if len(bb)!=2:continue
            p=np.asarray(plants,dtype=object)
            singles=q.sum(1)==1
            good=singles&np.array([v in ptab for v in p],bool)
            original_single=active.sum(1)==1
            vals=np.array([btab[v] for v in bb])
            row={"network_id":nid,"region":m.region,"reference_group":m.ref,
                 "carrier_singletons":int(singles.sum()),"matched_singletons":int(good.sum()),
                 "matched_with_additional_original_visitors":int((good&~original_single).sum())}
            if vals[0]==vals[1]:
                row["primary"]={"status":"equal_bill_lengths"};row["strict"]={"status":"equal_bill_lengths"}
            else:
                j=int(np.argmax(vals))
                def panel(sel):
                    return orient([ptab[v] for v in p[sel]],q[sel,j])
                row["primary"]=panel(good);row["strict"]=panel(good&original_single)
            rows.append(row)
    # Keep references in memory for counts, not public raw reference text.
    return rows

def summary(rows,key):
    eligible=[r for r in rows if r[key]["status"]=="descriptive"]
    v=[r[key]["auc"] for r in eligible]
    return {"webs":len(rows),"reference_labels":len(set(r["reference_group"] for r in rows)),
            "statuses":dict(collections.Counter(r[key]["status"] for r in rows)),
            "eligible_reference_labels":len(set(r["reference_group"] for r in eligible)),
            "eligible":len(v),"median_auc":float(np.median(v)) if v else None,
            "above_half":sum(x>.5 for x in v),"below_half":sum(x<.5 for x in v),"equal_half":sum(x==.5 for x in v),
            "median_matched_singletons":float(np.median([r["matched_singletons"] for r in rows])) if rows else None}

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw={};receipts={}
    for name,h in PINS.items():
        b,r=get(name);assert r["sha256"]==h;raw[name]=b;receipts[name]=r
    meta=source_metadata(table(raw["networkMetadata.csv"])[0])
    btab,ba=measured_traits(table(raw["hummingbirdTraits.csv"])[0])
    ptab,pa=plant_traits(table(raw["plantTraitsIntroduced.csv"])[0])
    rows=census(raw["1_networks.zip"],meta,btab,ptab)
    assert len(rows)==17 and sum(r["region"]=="Caribbean islands" for r in rows)==13
    panels={}
    for key in ("primary","strict"):
        panels[key]={"all":summary(rows,key),
            "regions":{r:summary([x for x in rows if x["region"]==r],key) for r in sorted({x["region"] for x in rows})}}
    out={"source_doi":"10.5281/zenodo.16760450","receipts":receipts,"bird_traits":ba,"plant_traits":pa,
         "panels":panels,"networks":[{k:v for k,v in r.items() if k!="reference_group"} for r in rows],
         "scope":"Post-result two-bird exact conditional rank orientation. Descriptive only; no ecological p-values, no island effect or independent replication. Source corolla species means and recorded carrier singleton assignments."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HUMMINGBIRD_TWO_BIRD_ORIENTATION_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
