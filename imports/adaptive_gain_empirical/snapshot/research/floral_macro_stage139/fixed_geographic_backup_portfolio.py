"""Geographic backup portfolio coverage with fixed candidates across donors.
Exact finite-roster expectations; geographic nonrecords, not actual extinction.
"""
import collections,hashlib,itertools
import numpy as np
MAX_TARGETS=32
MIN_MISSING_DONORS=5
MIN_TARGETS=5
WIDTH=.025
CLOSE=.10
KEYS=("same_genus_pair_coverage","mixed_genus_pair_coverage","mixed_minus_same",
      "same_candidate_presence","other_candidate_presence","marginal_component",
      "joint_nonrecording_component","same_joint_excess","mixed_joint_excess",
      "matched_outside_count","same_gap","other_gap","matched_strata","target_nonrecorded_donors")
def range_counts(pools):
    return collections.Counter(s for pool in pools.values() for s in pool)
def portfolio(s,d):
    # Rows are identical target-nonrecorded donors, columns fixed candidates.
    s=np.asarray(s,bool);d=np.asarray(d,bool)
    assert s.ndim==d.ndim==2 and len(s)==len(d)>0 and s.shape[1]>=2 and d.shape[1]>=1
    n=s.shape[1];m=(~s).sum(1);q=m/n;r=(~d).mean(1)
    same=m*(m-1)/(n*(n-1));mixed=q*r
    qs=float(q.mean());qd=float(r.mean())
    a=float(same.mean());b=float(mixed.mean())
    marginal=qs*(qs-qd);es=a-qs*qs;em=b-qs*qd
    assert abs((a-b)-(marginal+es-em))<1e-12
    return np.array([1-a,1-b,a-b,1-qs,1-qd,marginal,es-em,es,em])
def focal(a,donors,t,ge,counts,key,full_donors=None):
    # Candidates fixed once, outside-range matching excludes ALL tested
    # regions, not only the donor where an outcome happens to be scored.
    if full_donors is None:full_donors=donors
    assert len(donors)==len(full_donors) and all(b<=c for b,c in zip(donors,full_donors))
    names=sorted(a);n=len(names)
    if not n:return {"pool_species":0,"targets_with_min_donors":0,"sampled":0,"matched":0,"v":None}
    x=np.array([t[s] for s in names],float);g=np.array([ge[s] for s in names])
    obs=np.array([[s in b for s in names] for b in donors],bool)
    breadth=np.array([counts[s]-1-sum(s in b for b in full_donors) for s in names],int)
    assert np.all(breadth>=0)
    targets=np.flatnonzero((~obs).sum(0)>=MIN_MISSING_DONORS)
    chosen=sorted(targets,key=lambda i:hashlib.sha256(f"20261203:portfolio:{key}:{names[i]}".encode()).digest())[:MAX_TARGETS]
    vals=[]
    for i in chosen:
        missing=~obs[:,i];gap=np.abs(x-x[i]);near=gap<=CLOSE+1e-12;near[i]=False
        bins=np.minimum(np.floor(gap/WIDTH+1e-10).astype(int),3)
        code=4*breadth+bins
        same=near&(g==g[i]);other=near&(g!=g[i])
        if same.sum()<2 or not other.any():continue
        ss=collections.defaultdict(list);dd=collections.defaultdict(list)
        for j in np.flatnonzero(same):ss[int(code[j])].append(int(j))
        for j in np.flatnonzero(other):dd[int(code[j])].append(int(j))
        rows=[]
        for k in sorted(ss.keys()&dd.keys()):
            s=ss[k];d=dd[k]
            if len(s)<2:continue
            v=portfolio(obs[missing][:,s],obs[missing][:,d])
            rows.append(np.r_[v,k//4,gap[s].mean(),gap[d].mean()])
        if rows:vals.append(np.r_[np.mean(rows,axis=0),len(rows),missing.sum()])
    return {"pool_species":n,"targets_with_min_donors":len(targets),"sampled":len(chosen),
        "matched":len(vals),"v":np.mean(vals,axis=0) if len(vals)>=MIN_TARGETS else None}
def summarize(rows,min_focal):
    keep=[z["v"] for k,z in rows if z["v"] is not None]
    out={"parent_focal_units":len(rows),"sampled_targets":sum(z["sampled"] for k,z in rows),
         "targets_with_min_donors":sum(z["targets_with_min_donors"] for k,z in rows),
         "matched_targets":sum(z["matched"] for k,z in rows),
         "retained_matched_targets":sum(z["matched"] for k,z in rows if z["v"] is not None),
         "focal_units":len(keep),"status":"insufficient_support"}
    if len(keep)<min_focal:return out
    a=np.array(keep);v=a.mean(0)
    assert abs(v[2]-v[5]-v[6])<1e-12
    out.update(status="descriptive",means=dict(zip(KEYS,map(float,v))))
    for j,k in [(2,"mixed_minus_same"),(5,"marginal_component"),(6,"joint_nonrecording_component")]:
        r=a[:,j];loo=(r.sum()-r)/(len(r)-1)
        out[k+"_positive_focal_units"]=int((r>1e-12).sum())
        out[k+"_leave_focal_range"]=[float(loo.min()),float(loo.max())]
    return out
def self_test():
    s=np.array([[0,0,1],[0,1,0],[1,1,1],[0,0,0]],bool)
    d=np.array([[0,1],[1,0],[0,0],[1,1]],bool)
    v=portfolio(s,d)
    ss=np.mean([np.mean(s[:,i]|s[:,j]) for i,j in itertools.combinations(range(s.shape[1]),2)])
    sd=np.mean([np.mean(s[:,i]|d[:,j]) for i in range(s.shape[1]) for j in range(d.shape[1])])
    assert np.allclose(v[:3],[ss,sd,sd-ss]) and np.isclose(v[2],v[5]+v[6])
    # Same marginal probabilities, but same-genus candidates are jointly
    # present/absent and the other-genus candidate is complementary.
    s=np.array([[0,0],[1,1]],bool);d=np.array([[1],[0]],bool);v=portfolio(s,d)
    assert np.allclose(v[[0,1,2,5,6]],[.5,1.,.5,0.,.5])
    # Target absent in five donors; two congeneric alternatives and one
    # noncongeneric are fixed across all donors with matched external counts.
    a=set("abcd");donors=[set("d")]*5;t=dict.fromkeys(a,.5);g=dict(zip("abcd",[0,0,0,1]))
    counts={s:1+sum(s in b for b in donors)+2 for s in a}
    z=focal(a,donors,t,g,counts,"synthetic")
    assert z["matched"]==3 and z["v"] is None
    print("FIXED_GEOGRAPHIC_BACKUP_PORTFOLIO_SELF_TEST_PASS",flush=True)
