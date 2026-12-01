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

def main():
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
