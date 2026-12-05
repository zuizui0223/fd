#!/usr/bin/env python3
"""Continuous tube-distance analogue of the fixed-budget state coverage test.

Exact finite-sample expected minimum absolute log length mismatch. Botanical
description endpoints, not measurements of local flowers or pollination fitness.
"""
import argparse,collections,hashlib,itertools,json,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from numba import njit
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage143"))
from climate_analogs import sources,LAT,LON,WCVP
# Avoid shadowing the unrelated coverage package imported by numba.
import importlib.util
_spec=importlib.util.spec_from_file_location("stage145_floral_coverage",ROOT/"floral_macro_stage145"/"coverage.py")
_parent=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_parent)
read=_parent.read
NHM_SHA="efa944763aa5971f7642f063295436119c9cafae204325922e9979f3214d1d85"
M=20;REPS=999;SEED=20261204;EPS=1e-12
METRICS=("logmax","logmin","logmid","rank")
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tube_source(path,table):
    assert digest(path)==NHM_SHA
    with zipfile.ZipFile(path) as z:d=pd.read_csv(z.open("combined/original_NHM_text_traits_compact.csv"),low_memory=False)
    assert len(d)==59369
    def num(v):
        m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(v),re.I)
        return float(m[1]) if m and 0<float(m[1])<150 else np.nan
    d["plant"]=d.taxon.str.casefold().str.strip()
    d=d[d.plant.str.fullmatch(r"[a-z][a-z-]* [a-z][a-z-]*")].copy()
    for k,short in (("min","lo"),("max","hi")):d[short]=d[f"corolla tube {k}. length [cm]"].map(num)
    d=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy()
    assert len(d)==11252 and d.plant.is_unique
    d["rank"]=(rankdata(d.hi)-.5)/len(d)
    cuts=np.quantile(d.hi,[.25,.5,.75]);d["bin"]=np.digitize(d.hi,cuts)
    t=table[table.panel.eq("NHM_tube")].merge(d[["plant","lo","hi","rank","bin"]],on="plant",validate="1:1").set_index("plant")
    assert len(t)==10685 and (t.state==t.bin).all()
    t["logmax"]=np.log10(t.hi);t["logmin"]=np.log10(t.lo);t["logmid"]=(t.logmax+t.logmin)/2
    return t,cuts
def cdf_weights(n,m):
    # Probability the kth closest member (k=0,...) is the nearest of
    # a uniformly random m-subset. Ties can appear in any order.
    assert n>=m>=1
    p=np.zeros(n);p[0]=m/n
    for k in range(1,n-m+1):p[k]=p[k-1]*(n-k-m+1)/(n-k)
    assert abs(p.sum()-1)<EPS
    v=np.r_[0.,np.cumsum(p)];v[-1]=1.
    return v
@njit
def expected_minimum(focal,donor,cdf):
    # Compress repeated length values. Two-sided expansion in the sorted
    # donor distribution gives each ordered distance without a pair matrix.
    f=np.sort(focal);d=np.sort(donor)
    n=len(d);total=0.;a=0
    while a<len(f):
        x=f[a];b=a+1
        while b<len(f) and f[b]==x:b+=1
        j=np.searchsorted(d,x);left=j-1;right=j;rank=0;v=0.
        while rank<n:
            dl=x-d[left] if left>=0 else np.inf
            dr=d[right]-x if right<n else np.inf
            if dl<=dr:
                v+=dl*(cdf[rank+1]-cdf[rank]);left-=1
            else:
                v+=dr*(cdf[rank+1]-cdf[rank]);right+=1
            rank+=1
        total+=(b-a)*v;a=b
    return total/len(f)
@njit
def evaluate(values,F,N,D,ptr_f,ptr_n,ptr_d,CN,CD,ptr_cn,ptr_cd):
    n=len(ptr_f)-1;out=np.empty((n,2))
    for i in range(n):
        f=values[F[ptr_f[i]:ptr_f[i+1]]]
        a=values[N[ptr_n[i]:ptr_n[i+1]]]
        b=values[D[ptr_d[i]:ptr_d[i+1]]]
        out[i,0]=expected_minimum(f,a,CN[ptr_cn[i]:ptr_cn[i+1]])
        out[i,1]=expected_minimum(f,b,CD[ptr_cd[i]:ptr_cd[i+1]])
    return out
def pack(rows,pools,t):
    genus=dict(zip(t.index,t.family+"|"+t.index.str.split().str[0]))
    gg={r:{genus[s] for s in p} for r,p in pools.items()}
    ro=[]
    for x in rows.itertuples():
        f={s for s in pools[x.focal] if genus[s] not in gg[x.near]|gg[x.far]}
        n={s for s in pools[x.near] if genus[s] not in gg[x.focal]}
        d={s for s in pools[x.far] if genus[s] not in gg[x.focal]}
        assert (len(f),len(n),len(d))==(x.n_focal,x.n_near,x.n_far)
        assert not {genus[s] for s in f}&({genus[s] for s in n}|{genus[s] for s in d})
        p,q,v=[np.bincount(t.loc[sorted(z),"state"],minlength=4)/len(z) for z in (f,n,d)]
        assert abs(.5*((p-q)**2).sum()-x.near_D)<EPS and abs(.5*((p-v)**2).sum()-x.far_D)<EPS
        ro.append((f,n,d))
    names=sorted(set().union(*(s for q in ro for s in q)));idx={s:i for i,s in enumerate(names)}
    ff,nn,dd=[[np.array([idx[s] for s in sorted(x[j])],dtype=np.int64) for x in ro] for j in range(3)]
    def flat(x):return np.concatenate(x),np.r_[0,np.cumsum([len(v) for v in x])].astype(np.int64)
    F,pF=flat(ff);N,pN=flat(nn);D,pD=flat(dd)
    CN,pCN=flat([cdf_weights(len(z),M) for z in nn]);CD,pCD=flat([cdf_weights(len(z),M) for z in dd])
    args=(F,N,D,pF,pN,pD,CN,CD,pCN,pCD)
    breadth=collections.Counter(s for p in pools.values() for s in p)
    groups=collections.defaultdict(list)
    for i,s in enumerate(names):groups[(genus[s],int(np.searchsorted([1,5,20,50],breadth[s],side="left")))].append(i)
    t=t.loc[names]
    move=[np.array(v,dtype=np.int64) for v in groups.values() if len(set(t.logmax.to_numpy()[v]))>1]
    return t,args,move
def leverage(rows,c,gain):
    roles=rows[["focal","near","far"]].to_numpy()
    used=set(roles.ravel());out={}
    for key in ("region","block"):
        g={r:str(r if key=="region" else (int((c.loc[r,LAT]+90)//30),int((c.loc[r,LON]+180)//60))) for r in used}
        a=np.array([[g[r] for r in z] for z in roles]);vs=[]
        for v in sorted(set(g.values())):
            keep=~(a==v).any(1)
            if keep.sum()>=10:vs.append(float(gain[keep].mean()))
        out[key]={"groups":len(set(g.values())),"valid_deletions":len(vs),"range":[min(vs),max(vs)] if vs else None}
    return out
def self_test():
    f=np.array([2.,2.,5.]);d=np.array([0.,1.,4.,4.,6.])
    for m in (1,2,5):
        val=expected_minimum(f,d,cdf_weights(len(d),m))
        brute=np.mean([np.min(abs(f[:,None]-d[list(j)][None,:]),axis=1).mean() for j in itertools.combinations(range(len(d)),m)])
        assert abs(val-brute)<EPS
    print("STAGE146_SELF_TEST_PASS",flush=True)
def run(a):
    e,t,c=sources(a.archives);t,cuts=tube_source(a.archives/"github-actions-artifact-14313209081.zip",t)
    rows,_=read(a.archives,a.mode);rows=rows[rows.panel.eq("NHM_tube")].sort_values("focal").reset_index(drop=True)
    if a.mode=="native":
        assert len(rows)==256 and digest(a.wcvp)==WCVP
        sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
        from global_native_floral_signal_tdwg3 import wcvp_regions
        native,_=wcvp_regions(a.wcvp,set(t.index));pools={r:v&set(t.index) for r,v in native.items()}
    else:
        assert len(rows)==40
        q=e[e.direct&e.source.ne("")&e.plant.isin(t.index)&e.region.isin(c.index)]
        pools=q.groupby("region").plant.agg(set).to_dict()
    assert set(rows[["focal","near","far"]].to_numpy().ravel())<=set(c.index)
    t,args,move=pack(rows,pools,t)
    out={"triples":len(rows),"active_species":len(t),"source_numeric_species":11252,"matched_species":10685,"quartile_cuts_cm":cuts.tolist(),
         "fixed_parent_sizes_and_all_D_replayed":True,"results":{},"null":{"status":"insufficient_support","movable_groups":len(move),"movable_species":sum(map(len,move))}}
    for k in METRICS:
        v=evaluate(t[k].to_numpy(float),*args);g=v[:,1]-v[:,0]
        out["results"][k]={"near":float(v[:,0].mean()),"far":float(v[:,1].mean()),"gain":float(g.mean()),
            "positive_focals":int((g>EPS).sum()),"leverage":leverage(rows,c,g)}
        for n,x in (("near",v[:,0]),("far",v[:,1]),("gain",g)):rows[k+"_"+n]=x
        print("STAGE146_CONTINUOUS",a.mode,k,json.dumps(out["results"][k],allow_nan=False),flush=True)
    if a.mode=="recorded":
        expected=[-.0005304850394007545,-.0009646668040294348,-.0053210496354961665,-.0008617152750137353]
        assert np.allclose([out["results"][k]["gain"] for k in METRICS],expected,atol=EPS,rtol=0)
    # New continuous primary null differs from the prior binned-state null:
    # within strata that have identical bins but different real lengths,
    # numerical lengths are now exchangeable. No claim of parent null replay.
    if len(rows)>=30 and out["results"]["logmax"]["leverage"]["block"]["groups"]>=12 and len(move)>=10 and sum(map(len,move))>=30:
        rng=np.random.default_rng(SEED);v=t.logmax.to_numpy(float);sim=[]
        for i in range(REPS):
            p=np.arange(len(v))
            for q in move:p[q]=rng.permutation(q)
            z=evaluate(v[p],*args);sim.append(float((z[:,1]-z[:,0]).mean()))
        z=np.asarray(sim);mu=float(z.mean());obs=out["results"]["logmax"]["gain"]
        out["null"].update(status="estimated_exploratory",draws=REPS,endpoint="logmax",
            mean=mu,q95=np.quantile(z,[.025,.975]).tolist(),
            upper_tail=float((1+(z>=obs-EPS).sum())/(REPS+1)),
            centered_two_sided_tail=float((1+(abs(z-mu)>=abs(obs-mu)-EPS).sum())/(REPS+1)))
        print("STAGE146_NULL",json.dumps(out["null"],allow_nan=False),flush=True)
    out.update(exact_uniform_20_distinct_donor_species=True,post_result_continuous_resolution_diagnostic=True,
               no_observed_function_or_local_flower_measurements=True,prior_37_holdouts_excluded=True)
    a.outdir.mkdir(parents=True,exist_ok=True)
    rows.to_csv(a.outdir/f"stage146_{a.mode}_continuous.csv",index=False)
    (a.outdir/f"stage146_{a.mode}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path);p.add_argument("--outdir",type=Path);p.add_argument("--wcvp",type=Path)
    p.add_argument("--mode",choices=["native","recorded"],default="native");p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a)
