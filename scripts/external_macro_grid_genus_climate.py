#!/usr/bin/env python3
"""Spatially held-out species climate distributions and local genus coherence."""
import argparse,collections,json
from pathlib import Path
import numpy as np
import pandas as pd
import shapefile
from scipy.spatial.distance import pdist,squareform
from external_macro_climate_gradient import acquire_needed
from external_macro_climate_distribution import ROOT,csv,distributions,load_traits,corrected_traits
from external_macro_species_pool_genus_coherence import select,thermal_matrix,distinct_mean,partition
from external_floral_replication_intake import name

LEDGER=ROOT/"results/20261202_external_macro_trait_loss/species_pool_genus_coherence_from_verified_job_log.json"
SEED=20261202+8013
NBOOT=9999
BLOCK=500_000.
MIN_OUTSIDE=30
EPS=1e-12
MIN_FAMILIES=3
MIN_LOCAL_SPECIES=20
MIN_CELLS_PER_BLOCK=10

def grid_centers(data):
    src=shapefile.Reader(shp=__import__("io").BytesIO(data["Grid.shp"]),
                         shx=__import__("io").BytesIO(data["Grid.shx"]),
                         dbf=__import__("io").BytesIO(data["Grid.dbf"]),encoding="latin1")
    out=[]
    for r in src.iterShapeRecords():
        x0,y0,x1,y1=r.shape.bbox
        out.append((int(r.record.as_dict()["layer"]),(x0+x1)/2,(y0+y1)/2))
    z=pd.DataFrame(out,columns=["layer","x","y"])
    assert len(z)==8983 and z.layer.is_unique
    assert np.isfinite(z[["x","y"]]).all().all()
    return z.set_index("layer")

def grid_inputs(data,families):
    a=csv(data["Aggregated_Data.csv"]);e=csv(data["Diversity_Env_All.csv"])
    assert a.shape==(8809,1516) and a.layer.is_unique and e.layer.is_unique
    assert set(a.layer)==set(e.layer)
    e=e.set_index("layer").loc[a.layer]
    geo=grid_centers(data).loc[a.layer]
    temp=e.Bio1_ME.to_numpy(float);rain=e.Bi12_ME.to_numpy(float)
    assert np.isfinite(temp).all() and np.isfinite(rain).all() and np.all(rain>0)
    xy=geo[["x","y"]].to_numpy(float)
    block=np.floor(xy/BLOCK).astype(int)
    cols={name(k):k for k in a if k!="layer"}
    assert len(cols)==1515 and None not in cols
    ns=sorted(n for v in families.values() for n in v)
    assert len(ns)==len(set(ns))==770
    raw=a[[cols[n] for n in ns]].to_numpy(float)
    assert np.isfinite(raw).all() and np.all(raw>=0)
    pres=raw>0
    return ns,pres,temp,rain,xy,block

def heldout_mask(xy,b):
    # Exclude entire focal block and all eight touching blocks. The
    # nearest retained cell is at least one 500-km block away in x or y.
    q=np.floor(xy/BLOCK).astype(int)
    return (np.abs(q-np.asarray(b)).max(1)>1)

def coherence(M,C,genus):
    n=len(genus);assert len(M)==len(C)==n
    d=collections.defaultdict(list)
    for i,g in enumerate(genus):d[g].append(i)
    multi=[v for v in d.values() if len(v)>=2]
    if len(multi)<2:return None
    pm,pc=distinct_mean(M),distinct_mean(C)
    if min(pm,pc)<=EPS:return None
    i,j,w,_=partition(list(d.values()))
    a,b=float(M[i,j]@w/pm),float(C[i,j]@w/pc)
    assert np.isfinite([a,b]).all()
    return a,b,b-a

def analyze(data,families,genus,itd):
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    ix={n:i for i,n in enumerate(names)}
    family_idx={f:np.array([ix[n] for n in ns],int) for f,ns in families.items()}
    traits=np.array([itd[n] for n in names])
    fullM=np.abs(traits[:,None]-traits[None,:])
    gs=np.array([genus[n] for n in names])
    grouped=collections.defaultdict(list)
    for i,b in enumerate(blocks):grouped[tuple(map(int,b))].append(i)
    counts=collections.Counter();rows=[];retained=set()
    # All thresholds depend only on occurrence support and taxonomy.
    for b,ids in sorted(grouped.items()):
        counts["blocks_with_records"]+=1
        outside=heldout_mask(xy,b)
        outside_counts=pres[outside].sum(0)
        avail=outside_counts>=MIN_OUTSIDE
        # Focal cells have documented occurrences. Require 80% of the
        # original 770-species covered local pool after spatial holdout.
        candidates=[]
        for i in ids:
            a=pres[i];k=int(a.sum());h=a&avail
            if k<MIN_LOCAL_SPECIES:
                counts["below_local_species_min"]+=1;continue
            if h.sum()<MIN_LOCAL_SPECIES or h.sum()/k<.8:
                counts["below_holdout_coverage"]+=1;continue
            fa={}
            for f,jj in family_idx.items():
                js=jj[h[jj]]
                if len(js)<4:continue
                g=collections.Counter(gs[js])
                if sum(n>=2 for n in g.values())>=2:fa[f]=js
            if len(fa)<MIN_FAMILIES:
                counts["below_family_support"]+=1;continue
            candidates.append((i,k,h,fa))
        if len(candidates)<MIN_CELLS_PER_BLOCK:
            counts["blocks_below_cell_support"]+=1
            counts["cells_excluded_small_blocks"]+=len(candidates)
            continue
        # Compute exact W1 for each relevant family once per block, using
        # only occupied cells outside the focal block plus its buffer.
        matrices={}
        for f in sorted({f for _,_,_,fa in candidates for f in fa}):
            ids_f=sorted({int(j) for _,_,_,fa in candidates for j in fa.get(f,[])})
            q=pres[outside][:,ids_f]
            x=temp[outside]
            samples=[np.sort(x[q[:,j]]) for j in range(len(ids_f))]
            assert all(len(a)>=MIN_OUTSIDE for a in samples)
            C=thermal_matrix(samples)
            matrices[f]=(C,{j:k for k,j in enumerate(ids_f)})
        block_rows=[]
        for i,k,h,fa in candidates:
            scores=[]
            for f,js in sorted(fa.items()):
                C,jmap=matrices[f];j=np.array([jmap[int(x)] for x in js])
                M=fullM[np.ix_(js,js)]
                z=coherence(M,C[np.ix_(j,j)],gs[js])
                if z is not None:scores.append((f,*z))
            if len(scores)<MIN_FAMILIES:
                counts["degenerate_family_scale_cells"]+=1;continue
            a=np.array([z[1:] for z in scores])
            # Equal family weighting, just as in the prior species-pool
            # statistic. The number and identities of families can vary.
            v=a.mean(0);assert abs(v[2]-v[1]+v[0])<1e-10
            block_rows.append(dict(block=b,temperature=float(temp[i]),
                log2_precip=float(np.log2(rain[i])),itd=float(v[0]),thermal=float(v[1]),D=float(v[2]),
                richness=k,coverage=float(h.sum()/k),families=len(scores),
                **{f"has_{f}":int(f in {z[0] for z in scores}) for f in families}))
            retained.update(names[j] for f in fa for j in fa[f])
        if len(block_rows)<MIN_CELLS_PER_BLOCK:
            counts["blocks_below_cell_support_after_scale_check"]+=1
            counts["cells_excluded_after_scale_check"]+=len(block_rows)
            continue
        rows.extend(block_rows)
    r=pd.DataFrame(rows)
    counts["retained_cells"]=len(r)
    counts["retained_blocks"]=int(r.block.nunique()) if len(r) else 0
    counts["species_in_scored_family_candidates"]=len(retained)
    return r,dict(counts)

def block_table(r):
    cols=["temperature","log2_precip","itd","thermal","D","richness","coverage","families"]
    cols+=sorted(c for c in r if c.startswith("has_"))
    a=r.groupby("block",as_index=False)[cols].mean()
    n=r.groupby("block").size()
    a["cells"]=a.block.map(n)
    return a

def fit(r,axis):
    x=r[axis].to_numpy(float)
    if axis=="temperature":x=x/5
    y=r.D.to_numpy(float)
    # Equal 500-km blocks. Fit all axes separately; no covariate fishing.
    xc=x-x.mean();den=xc@xc
    if den<=EPS:return None
    b=float(xc@y/den)
    return b

def infer(r,axis,primary=True):
    n=len(r)
    out={"blocks":n,"status":"support_gate_failed_no_slope","supported":False}
    if n<12 or int(r.cells.sum())<300:return out
    x=r[axis].to_numpy(float)
    span=float(np.ptp(x));minimum=5. if axis=="temperature" else 1.
    out["block_mean_covariate_span"]=span
    if span<minimum:return out
    x=x/5 if axis=="temperature" else x
    y=r.D.to_numpy(float)
    est=fit(r,axis);assert est is not None
    rng=np.random.default_rng(SEED)
    j=rng.integers(0,n,size=(NBOOT,n))
    xx=x[j];yy=y[j];xc=xx-xx.mean(1,keepdims=True)
    den=np.sum(xc*xc,axis=1);ok=den>EPS
    z=np.sum(xc[ok]*yy[ok],axis=1)/den[ok]
    ci=np.quantile(z,[.025,.975]).tolist() if len(z)>=.95*NBOOT else None
    leave=np.array([fit(r.drop(r.index[i]),axis) for i in range(n)],float)
    assert np.isfinite(leave).all()
    good=bool(ci and ((ci[0]>0 and leave.min()>0) or (ci[1]<0 and leave.max()<0)))
    out.update(status="estimated",slope=est,block_bootstrap_sensitivity=ci,
        valid_draws=len(z),leave_block_range=[float(leave.min()),float(leave.max())],
        slope_units="per 5 C" if axis=="temperature" else "per doubling precipitation",
        supported=bool(primary and good),descriptive_interval_direction_stable=good)
    return out

def summarize(r,counts):
    if r.empty:return {"flow":counts,"status":"no_cells","primary_supported":False}
    a=block_table(r)
    desc={"block_equal_means":{k:float(a[k].mean()) for k in ("itd","thermal","D","temperature","log2_precip","richness","coverage","families")},
          "cells_per_block_quantiles":np.quantile(a.cells,[0,.25,.5,.75,1]).tolist(),
          "cell_D_quantiles":np.quantile(r.D,[0,.25,.5,.75,1]).tolist(),
          "temperature_block_range":[float(a.temperature.min()),float(a.temperature.max())],
          "family_block_equal_presence":{k[4:]:float(a[k].mean()) for k in a if k.startswith("has_")}}
    # Uncertainty for the geographic association is block-resampling
    # sensitivity, not independent observations or causal regression.
    t=infer(a,"temperature");p=infer(a,"log2_precip",False)
    bands={}
    for k,sel in (("below_8",r.temperature<8),("8_to_below_12",r.temperature.between(8,12,inclusive="left")),
                  ("at_least_12",r.temperature>=12)):
        z=r.loc[sel]
        bb=block_table(z) if len(z) else pd.DataFrame()
        bands[k]={"cells":len(z),"blocks":len(bb),"block_equal_D":float(bb.D.mean()) if len(bb)>=4 else None}
    return {"status":"summarized","flow":counts,"descriptive":desc,"temperature_primary":t,
            "precipitation_descriptive":p,"bands_descriptive":bands,"primary_supported":t["supported"]}

def self_test():
    xy=np.array([[1,1],[500001,1],[1000001,1],[-500001,1]],float)
    assert heldout_mask(xy,(0,0)).tolist()==[False,False,True,True]
    x=np.array([0.,1.,4.,5.]);y=np.array([0.,3.,1.,4.])
    M=np.abs(x[:,None]-x[None,:]);C=np.abs(y[:,None]-y[None,:])
    m,c,d=coherence(M,C,["a","a","b","b"])
    assert c>m and np.isclose(d,c-m)
    r=pd.DataFrame({"block":[(0,0),(1,0),(2,0)],"temperature":[5.,10.,15.],"D":[0.,1.,2.],
                    "log2_precip":[9.,9.,10.]})
    assert np.isclose(fit(r,"temperature"),1.)
    print("FD_MACRO_GRID_GENUS_CLIMATE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    data,receipt=acquire_needed()
    dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"] and len(itd)==1754
    families,genus,family_counts,sup=select(tax,itd,dist)
    assert sup==old["support"] and family_counts==old["family_support"]
    r,counts=analyze(data,families,genus,itd)
    result={"source_receipt":receipt,"trait_pins":pins,"distribution_census":census,
            "species_pool_support":sup,"spatial":summarize(r,counts),
            "scope":"Recorded regional species pool geometry only; block-plus-buffer held-out climatic distributions, no plant association, actual climate response, phylogeny or causal inference."}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_GRID_GENUS_CLIMATE_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
