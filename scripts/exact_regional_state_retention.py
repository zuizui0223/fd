"""Exact expected trait-state richness under rarefaction and correlated loss.
No stochastic species-loss sampling. No inference of actual extinction.
"""
import collections,itertools,math
from functools import lru_cache
import numpy as np
M=20
P=.5
RHOS=(0.,.5,1.)
KEYS=("initial","independent","partly_shared","genus_shared")
@lru_cache(maxsize=65536)
def polynomial(groups,p,rho,m):
    # For r selected members of one genus/state, independent loss gives
    # p**r; a common Bernoulli shock gives p (r>0).
    # Mix independently across genera, so every taxon has marginal p.
    a=np.array([1.])
    singles=groups.count(1)
    if singles:
        a=np.array([math.comb(singles,r)*p**r for r in range(min(singles,m)+1)],float)
    for n in groups:
        if n==1:continue
        b=np.array([1.]+[math.comb(n,r)*((1-rho)*p**r+rho*p) for r in range(1,min(n,m)+1)])
        a=np.convolve(a,b)[:m+1]
    return a
@lru_cache(maxsize=131072)
def presence(N,groups,p,rho,m=M):
    n=sum(groups);assert 0<=n<=N and 0<m<=N
    if n==0:return 0.
    if rho==0 or p==0:
        a=np.array([math.comb(n,r)*p**r for r in range(min(n,m)+1)],float)
    else:a=polynomial(groups,p,rho,m)
    b=np.array([math.comb(N-n,r) for r in range(min(N-n,m)+1)],float)
    z=np.convolve(a,b)
    q=float(z[m]/math.comb(N,m)) if len(z)>m else 0.
    assert -1e-10<=q<=1+1e-10
    return 1-min(max(q,0.),1.)
def pool_metrics(pool,states,genera,labels,m=M):
    N=len(pool);assert N>=m
    d=collections.defaultdict(collections.Counter)
    for s in pool:d[states[s]][genera[s]]+=1
    rows=[]
    for state in labels:
        g=tuple(sorted(d[state].values()))
        rows.append([presence(N,g,0.,0.,m),*[presence(N,g,P,r,m) for r in RHOS]])
    a=np.array(rows)
    assert np.all(np.diff(a,axis=1)<=1e-10)
    return a
def summary(a,labels):
    a=np.asarray(a)
    assert a.shape==(len(labels),4) and np.isfinite(a).all()
    d=a.sum(0);out={"absolute":dict(zip(KEYS,map(float,d))),
        "ratio_of_expected_breadth":dict(zip(KEYS,map(float,d/d[0]))),
        "absolute_shared_loss_penalty":float(d[1]-d[3]),
        "states":{str(s):dict(zip(KEYS,map(float,row))) for s,row in zip(labels,a)}}
    return out
def contrast(a,b,labels):
    d=b-a
    out={"absolute_gap":dict(zip(KEYS,map(float,d.sum(0)))),
         "change_in_loss_from_initial_to_genus":float((d[:,0]-d[:,3]).sum()),
         "change_in_shared_loss_penalty":float((d[:,1]-d[:,3]).sum()),
         "statewise":{str(s):dict(zip(KEYS,map(float,row))) for s,row in zip(labels,d)}}
    return out
def self_test():
    # Brute force uniform samples and marginal state-loss probabilities.
    labels=[0,1,2]
    for m in (1,2,3,4,5):
        names=list("abcde");st=dict(zip(names,[0,0,0,1,1]));ge=dict(zip(names,[0,0,1,1,2]))
        v=pool_metrics(names,st,ge,labels,m)
        brute=[]
        for ss in itertools.combinations(names,m):
            z=[]
            for s in labels:
                g=collections.Counter(ge[t] for t in ss if st[t]==s)
                z.append([float(bool(g)),*[1-math.prod((1-r)*P**k+r*P for k in g.values()) for r in RHOS]])
            brute.append(z)
        assert np.allclose(v,np.mean(brute,axis=0),atol=1e-12)
    assert np.isclose(presence(4,(2,2),.5,1.,4),.75)
    assert np.isclose(presence(4,(4,),.5,1.,4),.5)
    assert np.isclose(presence(4,(4,),.5,0.,4),.9375)
    print("EXACT_REGIONAL_STATE_RETENTION_SELF_TEST_PASS",flush=True)
