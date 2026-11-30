#!/usr/bin/env python3
"""External NZ single-landscape visitor-size/seed case study; no network fetch."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd

VIS_FIELDS = ("patch","plant","family","genus","species","itd")
SEED_FIELDS = ("patch","plant","individual","seeds")


def read_mapped(path, mapping, keys):
    if set(mapping) != set(keys) or len(set(mapping.values())) != len(keys):
        raise ValueError("Explicit one-to-one field mapping required")
    raw = path.read_bytes()
    frame = pd.read_csv(path, dtype=str, keep_default_na=False, encoding="utf-8-sig")
    if not set(mapping.values()) <= set(frame.columns):
        raise ValueError("Mapped fields absent; inspect publisher CSV headers")
    out = frame[list(mapping.values())].rename(columns={v:k for k,v in mapping.items()})
    return out, {"rows":len(frame),"sha256":hashlib.sha256(raw).hexdigest(),
                 "column_mapping":mapping}


def valid_text(x):
    return x.str.strip().ne("") & ~x.str.strip().str.casefold().isin(
        ["na","nan","none","null","n/a","unknown","not identified","vna"])


def clean(vis, seeds):
    v=vis.copy();s=seeds.copy()
    for f in VIS_FIELDS[:-1]:v[f]=v[f].str.strip()
    for f in SEED_FIELDS[:-1]:s[f]=s[f].str.strip()
    ok=np.logical_and.reduce([valid_text(v[f]) for f in VIS_FIELDS[:-1]])
    v=v.loc[ok].copy()
    v["taxon"]=list(zip(v.family,v.genus,v.species))
    v["itd"]=pd.to_numeric(v.itd,errors="coerce")
    good=np.isfinite(v.itd)&v.itd.gt(0)
    v["logitd"]=np.nan;v.loc[good,"logitd"]=np.log2(v.loc[good,"itd"])
    good_s=np.logical_and.reduce([valid_text(s[f]) for f in SEED_FIELDS[:-1]])
    s["seeds"]=pd.to_numeric(s.seeds,errors="coerce")
    good_s=good_s&np.isfinite(s.seeds)&s.seeds.ge(0)&s.seeds.eq(np.floor(s.seeds))
    s=s.loc[good_s].copy()
    return v,s,{"interaction_input":len(vis),"identified":len(v),"valid_itd":int(good.sum()),
                "seed_input":len(seeds),"valid_seed_rows":len(s),
                "visit_patches":int(v.patch.nunique()),"visit_plants":int(v.plant.nunique()),
                "visitor_taxa":int(v.taxon.nunique()),"seed_patches":int(s.patch.nunique()),
                "seed_plants":int(s.plant.nunique())}


def dist(values, weights, other, other_weights):
    # Weighted absolute distance using sorted support and prefix sums.
    order=np.argsort(other);z=other[order];w=other_weights[order]
    c=np.r_[0.,np.cumsum(w)];m=np.r_[0.,np.cumsum(w*z)]
    i=np.searchsorted(z,values,side="right")
    return float(weights @ (values*c[i]-m[i]+(m[-1]-m[i])-values*(c[-1]-c[i])))


def energy(x,w,y,z):
    e=dist(x,w,y,z)-.5*dist(x,w,x,w)-.5*dist(y,z,y,z)
    assert e>=-1e-10
    return max(0.,float(e))


def build_cells(v,s):
    distributions={};counts={}
    for key,g in v.groupby(["patch","plant"],sort=True):
        q=g.dropna(subset=["logitd"])
        n=len(g);rich=int(g.taxon.nunique());k=int(q.taxon.nunique())
        if len(q)<5 or k<2 or len(q)/n<.8:continue
        w=1./(k*q.groupby("taxon").logitd.transform("size").to_numpy())
        assert np.isclose(w.sum(),1.)
        x=q.logitd.to_numpy()
        distributions[key]=(x,w)
        counts[key]=(n,rich,float(x@w),len(q)/n)
    seed=s.groupby(["patch","plant","individual"]).seeds.mean().groupby(level=[0,1]).mean()
    records=[]
    for (patch,plant),(x,w) in distributions.items():
        peers=[z for (p,f),z in distributions.items() if f==plant and p!=patch]
        if len(peers)<3 or (patch,plant) not in seed.index:continue
        y=np.concatenate([z[0] for z in peers])
        z=np.concatenate([z[1]/len(peers) for z in peers])
        assert np.isclose(z.sum(),1.)
        n,rich,mu,cov=counts[(patch,plant)]
        records.append((patch,plant,np.log1p(seed.loc[(patch,plant)]),
                        np.log1p(n),np.log1p(rich),mu,energy(x,w,y,z),len(peers),cov))
    return pd.DataFrame(records,columns=["patch","plant","y","visits","richness","mean_itd",
                                        "mismatch","reference_patches","trait_coverage"])


def fit(frame, min_patches=8, min_plants=5, min_cells=40):
    n=len(frame);p=frame.patch.nunique();f=frame.plant.nunique()
    out={"cells":n,"patches":int(p),"plants":int(f),"status":"below_support"}
    if p<min_patches or f<min_plants or n<min_cells:return out
    fixed=pd.get_dummies(frame[["plant","patch"]],drop_first=True,dtype=float).to_numpy()
    x0=np.column_stack([np.ones(n),fixed,frame[["visits","richness","mean_itd"]].to_numpy()])
    x1=np.column_stack([x0,frame.mismatch.to_numpy()])
    y=frame.y.to_numpy()
    b0,_,r0,_=np.linalg.lstsq(x0,y,rcond=None);b1,_,r1,_=np.linalg.lstsq(x1,y,rcond=None)
    out.update(reduced_rank=int(r0),full_rank=int(r1),full_columns=x1.shape[1],residual_df=n-int(r1))
    if r0!=x0.shape[1] or r1!=x1.shape[1] or n<=r1:return out|{"status":"rank_or_df_failure"}
    e0=float(np.sum((y-x0@b0)**2));e1=float(np.sum((y-x1@b1)**2))
    if e0<=1e-12:return out|{"status":"zero_reduced_residual"}
    assert e1<=e0+1e-9
    return out|{"status":"descriptive_estimate","mismatch_coefficient":float(b1[-1]),
                "partial_r2":max(0.,1-e1/e0),"reduced_sse":e0,"full_sse":e1,
                "mean_mismatch":float(frame.mismatch.mean())}


def analyze(v,s):
    cells=build_cells(v,s);main=fit(cells)
    deletion={}
    for field in ("patch","plant"):
        keys=sorted(cells[field].unique())
        outcomes=[fit(build_cells(v.loc[v[field].ne(k)],s.loc[s[field].ne(k)])) for k in keys]
        vals=[z["mismatch_coefficient"] for z in outcomes if z["status"]=="descriptive_estimate"]
        deletion[field]={"attempted":len(keys),"estimable":len(vals),
                         "negative":sum(x<0 for x in vals),
                         "coefficient_range":[min(vals),max(vals)] if vals else None,
                         "outcomes":outcomes}
    return {"primary_descriptive":main,"deletions":deletion,
            "scope":"One landscape; measured visitor ITD distribution, not species turnover equivalence. Conditional association with seed production; no causal or population inference. No p-values."}


def self_test():
    x=np.array([0.,2.]);w=np.array([.5,.5])
    y=np.array([1.,3.]);z=np.array([.5,.5])
    assert np.isclose(dist(x,w,y,z),1.5)
    assert np.isclose(energy(x,w,y,z),.5)
    assert energy(x,w,x,w)==0.
    assert np.isclose(energy(y,z,x,w),.5)
    rows=[];seed=[]
    rng=np.random.default_rng(20261130)
    for p in range(10):
        for f in range(6):
            for k in range(2+(p+f)%3):
                for j in range(2+(p*f+k)%3):
                    rows.append((str(p),str(f),"F","G",str(k),str(2**rng.normal(0,.5))))
            for j in range(3):
                seed.append((str(p),str(f),str(j),str(int(rng.integers(0,20)))))
    v,s,a=clean(pd.DataFrame(rows,columns=VIS_FIELDS),pd.DataFrame(seed,columns=SEED_FIELDS))
    assert a["identified"]==len(rows) and a["valid_seed_rows"]==len(seed)
    result=analyze(v,s)
    assert result["primary_descriptive"]["status"]=="descriptive_estimate"
    assert result["deletions"]["patch"]["attempted"]==10
    assert fit(build_cells(v.loc[v.patch.eq("0")],s))["status"]=="below_support"
    assert json.dumps(result,allow_nan=False)
    print("FD_NZ_SEED_ALIGNMENT_SYNTHETIC_PASS")


def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--interactions",type=Path);p.add_argument("--seeds",type=Path)
    p.add_argument("--mapping",type=Path);p.add_argument("--out",type=Path)
    a=p.parse_args();self_test()
    if a.self_test:return
    if not all((a.interactions,a.seeds,a.mapping,a.out)):p.error("Original files, reviewed mapping and output required")
    mapping=json.loads(a.mapping.read_text())
    v,vr=read_mapped(a.interactions,mapping["interactions"],VIS_FIELDS)
    s,sr=read_mapped(a.seeds,mapping["seeds"],SEED_FIELDS)
    v,s,audit=clean(v,s)
    result={"source_doi":"10.5061/dryad.5qfttdz9q","source_version_claim":"2023-02-07 (user-supplied, verify README)",
            "input_receipts":{"interactions":vr,"seeds":sr},"intake":audit,**analyze(v,s)}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False))
    print("FD_NZ_SEED_ALIGNMENT_RESULT",json.dumps(result,allow_nan=False))


if __name__=="__main__":main()
