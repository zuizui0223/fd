"""Matched geographic backup availability under recorded target non-occurrence.
One candidate per stratum; exact means, fixed hashed focal target subsample.
No true absence, temporal loss, functional equivalence or causal inference.
"""
import collections,hashlib
import numpy as np
MAX_TARGETS=32
MIN_TARGETS=5
MIN_DONORS=5
WIDTH=.025
CLOSE=.10
KEYS=("same_genus_documented","other_genus_documented","other_minus_same",
      "same_rank_gap","other_rank_gap","matched_outside_region_count",
      "matched_strata","same_candidate_count","other_candidate_count")
def range_counts(pools):
    return collections.Counter(s for pool in pools.values() for s in pool)
def pair(a,b,t,ge,counts,key,full_b=None):
    # A and B can be third-region filtered candidate pools. For breadth
    # use native B, not the filtered B, to exclude its entire contribution.
    if full_b is None:full_b=b
    assert b<=full_b
    names=sorted(a);x=np.array([t[s] for s in names],float)
    assert np.all((x>=0)&(x<=1))
    g=np.array([ge[s] for s in names]);obs=np.array([s in b for s in names],bool)
    breadth=np.array([counts[s]-1-int(s in full_b) for s in names],int)
    assert np.all(breadth>=0)
    missing=np.flatnonzero(~obs)
    # Outcomes define target nonrecording only; selection within that set
    # is independent of candidate traits and candidate donor presence.
    chosen=sorted(missing,key=lambda i:hashlib.sha256(f"20261203:backup:{key}:{names[i]}".encode()).digest())[:MAX_TARGETS]
    values=[]
    L=4*(int(breadth.max())+1)
    for i in chosen:
        dist=np.abs(x-x[i])
        near=(dist<=CLOSE+1e-12);near[i]=False
        bins=np.minimum(np.floor(dist/WIDTH+1e-10).astype(int),3)
        strata=4*breadth+bins
        s=near&(g==g[i]);d=near&(g!=g[i])
        if not s.any() or not d.any():continue
        ns=np.bincount(strata[s],minlength=L);nd=np.bincount(strata[d],minlength=L)
        j=np.flatnonzero((ns>0)&(nd>0))
        if not len(j):continue
        ps=np.bincount(strata[s],weights=obs[s].astype(float),minlength=L)[j]/ns[j]
        pd=np.bincount(strata[d],weights=obs[d].astype(float),minlength=L)[j]/nd[j]
        ds=np.bincount(strata[s],weights=dist[s],minlength=L)[j]/ns[j]
        dd=np.bincount(strata[d],weights=dist[d],minlength=L)[j]/nd[j]
        values.append([ps.mean(),pd.mean(),(pd-ps).mean(),ds.mean(),dd.mean(),
                       (j//4).mean(),len(j),ns[j].sum(),nd[j].sum()])
    return {"sampled":len(chosen),"eligible":len(values),"target_nonrecorded":len(missing),
        "v":np.mean(values,axis=0) if len(values)>=MIN_TARGETS else None}
def summarize(rows,min_focal):
    f=collections.defaultdict(list)
    for x,y,z in rows:
        if z["v"] is not None:f[x].append((y,z))
    keep={x:z for x,z in f.items() if len(z)>=MIN_DONORS}
    out={"parent_pairs":len(rows),"sampled_targets":sum(z["sampled"] for x,y,z in rows),
         "matched_targets":sum(z["eligible"] for x,y,z in rows),
         "pairs_with_min_targets":sum(z["v"] is not None for x,y,z in rows),
         "focal_units_with_min_donors":len(keep),"retained_pairs":sum(map(len,keep.values())),
         "retained_matched_targets":sum(z["eligible"] for v in keep.values() for y,z in v),
         "donor_units":len({y for v in keep.values() for y,z in v}),"status":"insufficient_support"}
    if len(keep)<min_focal:return out
    a=np.array([np.mean([z["v"] for y,z in v],axis=0) for x,v in sorted(keep.items())])
    v=a.mean(0);r=a[:,2];loo=(r.sum()-r)/(len(r)-1)
    assert np.isclose(v[1]-v[0],v[2])
    out.update(status="descriptive",means=dict(zip(KEYS,map(float,v))),
        positive_focal_units=int((r>1e-12).sum()),
        leave_focal_range=[float(loo.min()),float(loo.max())])
    return out
def self_test():
    # Repeated target examples: each target has same- and other-genus
    # candidates in exact matching strata. A genus mate is never in B;
    # the two other-genus candidates are in B.
    a=set("abcdefg");b=set("fg");t=dict.fromkeys(a,.5)
    ge={s:0 if s in "abcde" else 1 for s in a}
    counts={s:1+int(s in b)+2 for s in a}
    q=pair(a,b,t,ge,counts,"synthetic")
    assert q["eligible"]==q["sampled"]==5
    assert np.allclose(q["v"][:3],[0.,1.,1.])
    assert q["v"][5]==2.
    bad=pair(a,b,t,ge,{s:counts[s]+int(s in b) for s in a},"synthetic")
    assert bad["eligible"]==0 and bad["v"] is None
    assert summarize([(0,1,q)],1)["status"]=="insufficient_support"
    print("MATCHED_GEOGRAPHIC_BACKUP_SELF_TEST_PASS",flush=True)
