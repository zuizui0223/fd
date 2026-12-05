"""Exact 20-species trait continuity under observed geographic turnover.
Geographic incidence, not temporal survival or fitness; no independent-pair inference.
"""
import collections,hashlib,itertools,math
from functools import lru_cache
import numpy as np
M=20
KEYS=("initial","shared_identity","random_overlap","genus_matched_overlap",
      "donor_overlap","donor_shared_overlap","donor_exclusive_addition")
@lru_cache(maxsize=200000)
def absent(N,c,m=M):
    assert 0<=c<=N and 0<m<=N
    return math.comb(N-c,m)/math.comb(N,m) if N-c>=m else 0.
@lru_cache(maxsize=100000)
def null_presence(N,groups,m=M):
    # groups are disjoint (genus size, focal state count, shared count).
    # Sampling r focal state taxa from a group: probability none marked
    # as shared is choose(Ng-Lg,r)/choose(Ng,r).
    n=sum(c for g,c,l in groups);assert n<=N
    free=N-n
    poly=np.array([1.])
    for g,c,l in groups:
        assert 0<c<=g and 0<=l<=g
        if l==0:free+=c;continue
        if l==g:continue
        a=np.array([math.comb(c,r)*math.comb(g-l,r)/math.comb(g,r)
                    if r<=g-l else 0. for r in range(min(c,m)+1)])
        poly=np.convolve(poly,a)[:m+1]
    z=np.convolve(poly,np.array([math.comb(free,r) for r in range(min(free,m)+1)],float))
    q=float(z[m]/math.comb(N,m)) if len(z)>m else 0.
    assert -1e-10<=q<=1+1e-10
    return 1-min(max(q,0.),1.)
def eligible(a,b):
    n=len(a);l=len(a&b)
    return n>=M and len(b)>=M and l>=5 and n-l>=5 and .25<=l/n<=.75
def prepare(pool,states,genera):
    counts=collections.Counter(states[s] for s in pool)
    g=collections.Counter(genera[s] for s in pool)
    d=collections.defaultdict(collections.Counter)
    for s in pool:d[states[s]][genera[s]]+=1
    return counts,g,d
def pair(a,b,states,genera,labels,pre_a=None,pre_b=None,m=M):
    N=len(a);K=len(b);h=a&b;L=len(h)
    ca,ga,da=pre_a or prepare(a,states,genera)
    cb,_,_=pre_b or prepare(b,states,genera)
    cg=collections.Counter(genera[s] for s in h)
    sh=collections.Counter(states[s] for s in h)
    v=[]
    for j in labels:
        c=ca[j];d=cb[j];u=sh[j]
        pa=1-absent(N,c,m);s=1-absent(N,u,m)
        r=null_presence(N,((N,c,L),),m) if c else 0.
        groups=tuple(sorted((ga[g],v,cg[g]) for g,v in da[j].items()))
        g=null_presence(N,groups,m)
        # Independent draws from two regions. Expected state overlap;
        # donor-exclusive contribution means state present in donor draw
        # but no shared-identity member of that state in donor draw.
        y=pa*(1-absent(K,d,m));z=pa*(1-absent(K,u,m))
        v.append([pa,s,r,g,y,z,y-z])
    a=np.array(v)
    assert np.all(a[:,1:4]<=a[:,0,None]+1e-10) and np.all(a[:,6]>=-1e-10)
    return a
def fixed_pairs(pools,allow=None):
    # Trait-state values never enter pair selection, only pool membership.
    # At most 12 hashed donors per focal; at least five eligible donors.
    names=sorted(pools);out={};support={}
    for x in names:
        a=pools[x];can=[y for y in names if y!=x and (allow is None or allow(x,y)) and eligible(a,pools[y])]
        support[str(x)]=len(can)
        if len(can)<5:continue
        can.sort(key=lambda y:hashlib.sha256(f"20261203:{x}:{y}".encode()).digest())
        out[x]=can[:12]
    return out,support
def summarize(rows,labels,min_focal):
    # Rows are (focal,donor,value). First equal donor, then equal focal.
    f=collections.defaultdict(list)
    for x,y,v in rows:f[x].append(v)
    out={"pairs":len(rows),"focal_units":len(f),"donor_units":len({y for x,y,v in rows}),"status":"insufficient_support"}
    if len(f)<min_focal:return out
    a=np.array([np.mean(v,axis=0) for _,v in sorted(f.items())])
    v=a.mean(0);s=v.sum(0)
    # Shared-state retention residual under conditional geography controls.
    r=a[:,:,1].sum(1)-a[:,:,3].sum(1);d=r.mean()
    loo=(r.sum()-r)/(len(r)-1)
    out.update(status="descriptive",absolute=dict(zip(KEYS,map(float,s))),
        statewise={str(j):dict(zip(KEYS,map(float,z))) for j,z in zip(labels,v)},
        total_shared_minus_random=float(s[1]-s[2]),
        genus_composition_component=float(s[3]-s[2]),
        within_genus_residual=float(d),
        positive_focal_units=int((r>1e-12).sum()),
        leave_focal_range=[float(loo.min()),float(loo.max())],
        donor_exclusive_addition=float(s[6]))
    assert abs(out["total_shared_minus_random"]-out["genus_composition_component"]-d)<1e-10
    return out
def self_test():
    a=set("abcde");b=set("acxyz");st=dict(zip("abcdexyz",[0,0,1,1,0,0,1,2]))
    ge=dict(zip("abcdexyz",[0,0,1,1,1,2,2,3]))
    for m in (1,2,3,4,5):
        v=pair(a,b,st,ge,[0,1,2],m=m)
        null=[]
        for u0 in itertools.combinations(sorted(a),2):
            u=set(u0);row=[]
            for k in (0,1,2):
                row.append(1-absent(len(a),sum(st[s]==k for s in u),m))
            null.append(row)
        assert np.allclose(v[:,2],np.mean(null,axis=0))
        null=[]
        for u in [{x,y} for x in "ab" for y in "cde"]:
            null.append([1-absent(len(a),sum(st[s]==k for s in u),m) for k in (0,1,2)])
        assert np.allclose(v[:,3],np.mean(null,axis=0))
        brute=[]
        for x in itertools.combinations(sorted(a),m):
            for y in itertools.combinations(sorted(b),m):
                brute.append([[int(any(st[s]==k for s in x) and any(st[s]==k for s in y)),
                    int(any(st[s]==k for s in x) and any(st[s]==k for s in set(y)&a))]
                    for k in (0,1,2)])
        assert np.allclose(v[:,4:6],np.mean(brute,axis=0))
    print("EXACT_GEOGRAPHIC_TURNOVER_SELF_TEST_PASS",flush=True)
