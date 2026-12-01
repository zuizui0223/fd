#!/usr/bin/env python3
"""Synthetic audit of the scalar reciprocal contrast identity; no data access."""
import random
import math

def mass(x,w):
    total=sum(w)
    assert total>0
    return list(zip(x,[v/total for v in w]))

def d(p,q):
    return sum(w*v*abs(x-y) for x,w in p for y,v in q)

def cdf(p,t):
    return sum(w for x,w in p if x<=t)

def half_energy(p,q):
    return d(p,q)-.5*d(p,p)-.5*d(q,q)

def integral(a,b,c,e):
    cuts=sorted({x for p in (a,b,c,e) for x,_ in p})
    return sum((hi-lo)*(cdf(a,lo)-cdf(b,lo))*(cdf(c,lo)-cdf(e,lo))
               for lo,hi in zip(cuts,cuts[1:]))

def gain(a,b,c,e,metric=d):
    return .5*(metric(a,e)+metric(b,c)-metric(a,c)-metric(b,e))

def check(a,b,c,e):
    g=gain(a,b,c,e)
    assert math.isclose(g,integral(a,b,c,e),abs_tol=1e-10)
    assert math.isclose(g,gain(a,b,c,e,half_energy),abs_tol=1e-10)
    assert math.isclose(g,-gain(a,b,e,c),abs_tol=1e-10)
    h1=max(0.,half_energy(a,b));h2=max(0.,half_energy(c,e))
    assert abs(g)<=math.sqrt(h1*h2)+1e-10

def partition(rows, traits):
    """All nonempty rows, link weights, uniform within-plant mass."""
    degrees = [len(r) for r in rows]
    L = sum(degrees)
    ps = [mass([traits[j] for j in r], [1]*len(r)) for r in rows]
    w = [k/L for k in degrees]
    pool = [(x, p*wi) for P, wi in zip(ps,w) for x,p in P]
    T = d(pool,pool)
    W = sum(wi*d(P,P) for P,wi in zip(ps,w))
    B = T-W
    H = sum(wi*wj*half_energy(P,Q)
            for P,wi in zip(ps,w) for Q,wj in zip(ps,w))
    cuts = sorted({x for x,p in pool})
    v = 0.
    for lo,hi in zip(cuts,cuts[1:]):
        mean = sum(wi*cdf(P,lo) for P,wi in zip(ps,w))
        v += 2*(hi-lo)*sum(wi*(cdf(P,lo)-mean)**2 for P,wi in zip(ps,w))
    U = [sum(abs(traits[j]-traits[k]) for j in r for k in r if j!=k)
         /(len(r)*(len(r)-1)) if len(r)>1 else 0. for r in rows]
    assert math.isclose(B,H,abs_tol=1e-10)
    assert math.isclose(B,v,abs_tol=1e-10)
    assert math.isclose(W,sum((k-1)*u/L for k,u in zip(degrees,U)),abs_tol=1e-10)
    assert B>=-1e-10
    return T,W,B,U

def check_partition():
    # All networks here are synthetic. Unequal row degrees and singleton
    # contributions test the exact weights, rather than equal plant means.
    rng=random.Random(20261201+17)
    for _ in range(250):
        n=rng.randint(3,8); m=rng.randint(3,8)
        x=[rng.uniform(-3,3) for j in range(m)]
        rows=[set(rng.sample(range(m),rng.randint(1,m))) for i in range(n)]
        T,W,B,U=partition(rows,x)
        L=sum(map(len,rows))
        before=[r.copy() for r in rows]
        alternatives=[]
        # Degree-preserving trades; no need to approximate a uniform null
        # for the accounting identity, which holds for any ensemble.
        for j in range(15):
            a,b=rng.sample(range(n),2)
            A=rows[a]-rows[b]; C=rows[b]-rows[a]
            if A and C:
                u=rng.choice(sorted(A)); v=rng.choice(sorted(C))
                rows[a].remove(u);rows[b].remove(v)
                rows[a].add(v);rows[b].add(u)
            assert list(map(len,rows))==list(map(len,before))
            assert all(sum(j in r for r in rows)==sum(j in r for r in before) for j in range(m))
            t,w,b,u=partition(rows,x)
            assert math.isclose(t,T,abs_tol=1e-10)
            alternatives.append((b,u))
        E_B=sum(b for b,u in alternatives)/len(alternatives)
        E_U=[sum(u[i] for b,u in alternatives)/len(alternatives) for i in range(n)]
        assert math.isclose(B-E_B,sum((len(r)-1)*(v-u)/L for r,v,u in zip(before,E_U,U)),abs_tol=1e-10)
    a,b=[mass([v],[1]) for v in (0,2)]
    for x,y,want in ((0,2,2),(2,0,-2),(1,3,1)):
        c,e=[mass([v],[1]) for v in (x,y)]
        T,W,B,_=partition([{0},{1}],[x,y])
        assert math.isclose(T,1) and W==0 and math.isclose(B,1)
        assert math.isclose(gain(a,b,c,e),want,abs_tol=1e-10)
    print("FD_TRAIT_PARTITION_ALIGNMENT_PASS 250 synthetic fixed-margin ensembles; 3 explicit contrasts",flush=True)

def main():
    check_partition()
    rng=random.Random(20261201)
    for _ in range(1000):
        ps=[]
        for j in range(4):
            n=rng.randint(1,12)
            ps.append(mass([rng.randrange(-10,11)/3 for i in range(n)],[rng.random()+.1 for i in range(n)]))
        check(*ps)
    a,b,c,e=[mass([0,1],[1-p,p]) for p in (.8,.3,.7,.1)]
    check(a,b,c,e)
    assert math.isclose(gain(a,b,c,e),.5*.6,abs_tol=1e-12)
    check(a,a,c,e)
    # Large between-site shift, yet positive alignment: not absolute stability.
    a,b,c,e=[mass([x],[1]) for x in (0,3,1,4)]
    check(a,b,c,e)
    assert gain(a,b,c,e)>0 and half_energy(a,c)>0
    print("FD_RECIPROCAL_ALIGNMENT_IDENTITY_PASS 1000 random synthetic quartets")

if __name__=="__main__":main()
