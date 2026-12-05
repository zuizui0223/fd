"""FD x adaptive-gain common regional rarefaction and lineage-shock core.
Frozen 2026-12-03. Exact conditional placement expectation per sampled roster.
The outer 20-species rarefaction uses Monte Carlo, not uncertainty about ecology.
"""
import collections,hashlib,itertools,math
from functools import lru_cache
import numpy as np
M=20
REPS=128
P=.5
KEYS=("initial_states","independent_retained_states","genus_retained_states",
      "placement_reference_retained_states","independent_retained_fraction",
      "genus_retained_fraction","placement_reference_fraction",
      "placement_excess_loss_fraction","genus_no_partner_probability")
@lru_cache(maxsize=16384)
def placement_loss(sizes,n):
    k=sum(sizes);assert 1<=n<=k
    a=[1.]+[0.]*n
    for g in sizes:
        b=[0.]*(n+1)
        for i,v in enumerate(a):
            if not v:continue
            for j in range(min(g,n-i)+1):
                b[i+j]+=v*math.comb(g,j)*(P if j else 1.)
        a=b
    return a[n]/math.comb(k,n)
def roster(genera,states):
    counts=collections.Counter(states);J=len(counts)
    groups=collections.Counter(genera);sizes=tuple(sorted(groups.values()))
    h=collections.Counter(s for g,s in set(zip(genera,states)))
    i=sum(1-P**n for n in counts.values())
    g=sum(1-P**n for n in h.values())
    r=sum(1-placement_loss(sizes,n) for n in counts.values())
    return np.array([J,i,g,r,i/J,g/J,r/J,(r-g)/J,P**len(groups)])
def sample_pool(pool,states,genera,key):
    names=sorted(pool);assert len(names)>=M and len(set(names))==len(names)
    st=[states[s] for s in names];ge=[genera[s] for s in names]
    seed=int.from_bytes(hashlib.sha256(("20261203:"+str(key)).encode()).digest()[:8],"big")
    rng=np.random.default_rng(seed)
    v=[]
    for _ in range(REPS):
        jj=rng.choice(len(names),size=M,replace=False)
        v.append(roster([ge[j] for j in jj],[st[j] for j in jj]))
    v=np.array(v);assert np.isfinite(v).all()
    return np.array([v.mean(0),v[:REPS//2].mean(0),v[REPS//2:].mean(0)])
def describe(v):
    assert v.shape==(3,len(KEYS))
    return {"means":dict(zip(KEYS,map(float,v[0]))),
        "absolute_MC_half_difference":dict(zip(KEYS,map(float,np.abs(v[1]-v[2]))))}
def self_test():
    for sizes in [(2,2),(1,2,3),(1,1,1,1),(5,)]:
        g=[j for j,n in enumerate(sizes) for _ in range(n)]
        for n in range(1,len(g)+1):
            a=np.mean([P**len({g[j] for j in s}) for s in itertools.combinations(range(len(g)),n)])
            assert np.isclose(placement_loss(sizes,n),a,atol=1e-12)
    a=roster([0,0,1,1],[0,0,1,1]);b=roster([0,0,1,1],[0,1,0,1])
    assert np.isclose(a[7],1/6) and np.isclose(b[7],-1/12)
    names=[f"x {i}" for i in range(20)]
    s={x:i%4 for i,x in enumerate(names)};g={x:i%5 for i,x in enumerate(names)}
    a=sample_pool(names,s,g,"test");assert np.allclose(a,a[0])
    print("REGIONAL_LINEAGE_SHOCK_CORE_SELF_TEST_PASS",flush=True)
