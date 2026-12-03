"""Exact pair-marginal decomposition and equal-record-rate portfolio diagnostic.
Geographic records, not physiological response or temporal insurance.
"""
import collections,hashlib,itertools
import numpy as np
from fixed_geographic_backup_portfolio import (portfolio,range_counts,MAX_TARGETS,
 MIN_MISSING_DONORS,MIN_TARGETS,WIDTH,CLOSE,KEYS as PARENT_KEYS)
EXTRA=("pair_marginal_component","pair_covariance_component","finite_roster_correction",
       "same_pair_covariance","mixed_pair_covariance")
MATCH_KEYS=("same_coverage","mixed_coverage","mixed_minus_same",
            "anchor_absence","second_absence","matched_anchors")
def exact(s,d):
    s=np.asarray(s,bool);d=np.asarray(d,bool);p=portfolio(s,d)
    a=(~s).mean(0);b=(~d).mean(0);n=len(a)
    ss=(a.sum()**2-a@a)/(n*(n-1));sd=a.mean()*b.mean()
    m=ss-sd;cs=1-p[0]-ss;cd=1-p[1]-sd
    finite=float(np.var(a)/(n-1))
    assert abs(m+cs-cd-p[2])<1e-12
    assert abs(cs-cd-p[6]-finite)<1e-12
    return p,np.array([m,cs-cd,finite,cs,cd])
def rate_matched(s,d):
    # Same anchor across the two portfolios. Candidate second species are
    # matched on exact count of nonrecorded donors conditional on target.
    # Descriptive outcome-conditioned diagnostic, NOT prospective selection.
    s=np.asarray(s,bool);d=np.asarray(d,bool)
    a=(~s).sum(0);b=(~d).sum(0)
    z=[]
    for i in range(s.shape[1]):
        rows=[]
        for r in sorted(set(a)&set(b)):
            u=np.flatnonzero((a==r)&(np.arange(len(a))!=i));v=np.flatnonzero(b==r)
            if not len(u) or not len(v):continue
            q=float(np.mean(s[:,i,None]|s[:,u]));w=float(np.mean(s[:,i,None]|d[:,v]))
            # Identical anchor and second-candidate absence marginals.
            rows.append([q,w,w-q,a[i]/len(s),r/len(s)])
        if rows:z.append(np.mean(rows,axis=0))
    if not z:return None
    return np.r_[np.mean(z,axis=0),len(z)]
def focal(a,donors,t,ge,counts,key,full_donors=None):
    if full_donors is None:full_donors=donors
    assert len(donors)==len(full_donors) and all(b<=c for b,c in zip(donors,full_donors))
    names=sorted(a);n=len(names)
    if not n:return {"sampled":0,"matched":0,"rate_matched":0,"v":None,"r":None}
    x=np.array([t[s] for s in names],float);g=np.array([ge[s] for s in names])
    obs=np.array([[s in b for s in names] for b in donors],bool)
    breadth=np.array([counts[s]-1-sum(s in b for b in full_donors) for s in names],int)
    assert np.all(breadth>=0)
    targets=np.flatnonzero((~obs).sum(0)>=MIN_MISSING_DONORS)
    chosen=sorted(targets,key=lambda i:hashlib.sha256(f"20261203:portfolio:{key}:{names[i]}".encode()).digest())[:MAX_TARGETS]
    vals=[];rates=[]
    for i in chosen:
        missing=~obs[:,i];gap=np.abs(x-x[i]);near=gap<=CLOSE+1e-12;near[i]=False
        bins=np.minimum(np.floor(gap/WIDTH+1e-10).astype(int),3);code=4*breadth+bins
        same=near&(g==g[i]);other=near&(g!=g[i])
        if same.sum()<2 or not other.any():continue
        ss=collections.defaultdict(list);dd=collections.defaultdict(list)
        for j in np.flatnonzero(same):ss[int(code[j])].append(int(j))
        for j in np.flatnonzero(other):dd[int(code[j])].append(int(j))
        rows=[];ex=[];rr=[]
        for k in sorted(ss.keys()&dd.keys()):
            s=ss[k];d=dd[k]
            if len(s)<2:continue
            p,e=exact(obs[missing][:,s],obs[missing][:,d])
            rows.append(np.r_[p,k//4,gap[s].mean(),gap[d].mean()]);ex.append(e)
            r=rate_matched(obs[missing][:,s],obs[missing][:,d])
            if r is not None:rr.append(r)
        if rows:vals.append(np.r_[np.mean(rows,axis=0),len(rows),missing.sum(),np.mean(ex,axis=0)])
        if rr:rates.append(np.mean(rr,axis=0))
    return {"sampled":len(chosen),"matched":len(vals),"rate_matched":len(rates),
        "v":np.mean(vals,axis=0) if len(vals)>=MIN_TARGETS else None,
        "r":np.mean(rates,axis=0) if len(rates)>=MIN_TARGETS else None}
def summarize(rows,min_focal):
    result={"parent_focals":len(rows),"sampled_targets":sum(z["sampled"] for k,z in rows),
        "matched_targets":sum(z["matched"] for k,z in rows),"rate_matched_targets":sum(z["rate_matched"] for k,z in rows)}
    for name,field,count,keys,indices in (
        ("exact_decomposition","v","matched",PARENT_KEYS+EXTRA,[2,14,15,16]),
        ("equal_realized_rate","r","rate_matched",MATCH_KEYS,[2])):
        a=[z[field] for _,z in rows if z[field] is not None]
        out={"focal_units":len(a),"retained_targets":sum(z[count] for _,z in rows if z[field] is not None),
             "status":"insufficient_support"}
        if len(a)>=min_focal:
            a=np.array(a);v=a.mean(0);out.update(status="descriptive",means=dict(zip(keys,map(float,v))))
            for i in indices:
                r=a[:,i];loo=(r.sum()-r)/(len(r)-1)
                out[keys[i]+"_positive_focals"]=int((r>1e-12).sum())
                out[keys[i]+"_leave_focal_range"]=[float(loo.min()),float(loo.max())]
            if field=="v":assert abs(v[2]-v[14]-v[15])<1e-12
        result[name]=out
    return result
def self_test():
    s=np.array([[0,0,1],[0,1,0],[1,1,1],[0,0,0]],bool)
    d=np.array([[0,1],[1,0],[0,0],[1,1]],bool)
    p,e=exact(s,d);assert np.isclose(p[2],e[0]+e[1])
    a=(~s).astype(float);b=(~d).astype(float)
    c=lambda x,y:np.mean(x*y)-x.mean()*y.mean()
    cs=np.mean([c(a[:,i],a[:,j]) for i,j in itertools.combinations(range(a.shape[1]),2)])
    cd=np.mean([c(a[:,i],b[:,j]) for i in range(a.shape[1]) for j in range(b.shape[1])])
    assert np.allclose(e[3:],[cs,cd])
    s=np.array([[0,0],[1,1]],bool);d=np.array([[1],[0]],bool)
    p,e=exact(s,d);r=rate_matched(s,d)
    assert np.allclose(e[:3],[0,.5,0]) and np.allclose(r[:3],[.5,1,.5])
    assert rate_matched(s,np.ones((2,1),bool)) is None
    print("PAIR_MARGINAL_COVARIANCE_SELF_TEST_PASS",flush=True)
