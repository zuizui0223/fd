"""Trait-specificity contrast for matched geographic backup availability.
Negative control uses morphology-distant taxa; no causal trait-selection claim.
"""
import collections,hashlib
import numpy as np
from matched_geographic_backup import range_counts,MAX_TARGETS,MIN_TARGETS,MIN_DONORS
KEYS=("near_same","near_other","far_same","far_other","near_gain","far_gain",
      "near_minus_far_gain","near_same_gap","near_other_gap","far_same_gap","far_other_gap",
      "outside_breadth","matched_strata")
def contrast(s,n,o,f):
    # Order: near same, near other, far same, far other.
    return np.array([s,n,o,f,n-s,f-o,(n-s)-(f-o)])
def pair(a,b,t,ge,counts,key,full_b=None):
    if full_b is None:full_b=b
    assert b<=full_b
    names=sorted(a);x=np.array([t[s] for s in names],float)
    g=np.array([ge[s] for s in names]);obs=np.array([s in b for s in names],bool)
    breadth=np.array([counts[s]-1-int(s in full_b) for s in names],int)
    assert np.all(breadth>=0)
    missing=np.flatnonzero(~obs)
    # Exact same target hash as the original single-backup comparison.
    chosen=sorted(missing,key=lambda i:hashlib.sha256(f"20261203:backup:{key}:{names[i]}".encode()).digest())[:MAX_TARGETS]
    vals=[]
    for i in chosen:
        dist=np.abs(x-x[i])
        near=dist<=.10+1e-12;near[i]=False
        far=(dist>.10+1e-12)&(dist<=.20+1e-12)
        # Match outside-pair range count across all four groups, and the
        # relative .025 sub-band separately within near and far distance.
        # Endpoints use the same clipping convention as the parent.
        near_bin=np.minimum((np.floor(dist/.025+1e-10)).astype(int),3)
        far_bin=np.clip(np.floor((dist-.10)/.025+1e-10).astype(int),0,3)
        ns=4*breadth+near_bin;fs=4*breadth+far_bin
        groups=[]
        same=g==g[i]
        for mask,code in [(near&same,ns),(near&~same,ns),(far&same,fs),(far&~same,fs)]:
            d=collections.defaultdict(list)
            for j in np.flatnonzero(mask):d[int(code[j])].append(j)
            groups.append(d)
        common=set.intersection(*(set(d) for d in groups))
        if not common:continue
        rows=[]
        for k in sorted(common):
            ix=[d[k] for d in groups]
            p=[float(obs[j].mean()) for j in ix]
            gaps=[float(dist[j].mean()) for j in ix]
            rows.append(np.r_[contrast(*p),gaps,k//4])
        vals.append(np.r_[np.mean(rows,axis=0),len(rows)])
    return {"sampled":len(chosen),"eligible":len(vals),"v":np.mean(vals,axis=0) if len(vals)>=MIN_TARGETS else None}
def summarize(rows,min_focal):
    f=collections.defaultdict(list)
    for x,y,z in rows:
        if z["v"] is not None:f[x].append((y,z))
    keep={x:z for x,z in f.items() if len(z)>=MIN_DONORS}
    out={"parent_pairs":len(rows),"sampled_targets":sum(z["sampled"] for x,y,z in rows),
        "matched_targets":sum(z["eligible"] for x,y,z in rows),
        "pairs_with_min_targets":sum(z["v"] is not None for x,y,z in rows),
        "focal_units":len(keep),"retained_pairs":sum(map(len,keep.values())),
        "retained_matched_targets":sum(z["eligible"] for v in keep.values() for y,z in v),
        "status":"insufficient_support"}
    if len(keep)<min_focal:return out
    a=np.array([np.mean([z["v"] for y,z in v],axis=0) for x,v in sorted(keep.items())])
    v=a.mean(0)
    assert np.isclose(v[6],v[4]-v[5])
    out.update(status="descriptive",means=dict(zip(KEYS,map(float,v))))
    for j,k in [(4,"near_gain"),(5,"far_gain"),(6,"near_minus_far_gain")]:
        r=a[:,j];loo=(r.sum()-r)/(len(r)-1)
        out[k+"_positive_focals"]=int((r>1e-12).sum())
        out[k+"_leave_focal_range"]=[float(loo.min()),float(loo.max())]
    return out
def self_test():
    assert np.allclose(contrast(.3,.5,.2,.4),[.3,.5,.2,.4,.2,.2,0.])
    assert np.isclose(contrast(.3,.5,.2,.3)[-1],.1)
    # Five equivalent target taxa, each with the same near and far controls.
    a=set("abcdefghi");b=set("gi")
    t={s:.4 for s in "abcde"};t.update(f=.41,g=.41,h=.51,i=.51)
    ge={s:0 for s in "abcdefh"};ge.update(g=1,i=1)
    counts={s:3+int(s in b) for s in a}
    z=pair(a,b,t,ge,counts,"synthetic")
    assert z["eligible"]>=5 and np.isclose(z["v"][6],0.)
    assert summarize([(0,1,z)],1)["status"]=="insufficient_support"
    print("GEOGRAPHIC_BACKUP_TRAIT_SPECIFICITY_SELF_TEST_PASS",flush=True)
