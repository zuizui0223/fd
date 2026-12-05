"""Continuous percentile-rank CDF distance for disjoint regional species.
Exact trait-label permutation expectation; no actual migration or causal inference.
"""
import collections,itertools
import numpy as np
KEYS=("observed_distance","uniform_label_expectation","genus_label_expectation",
      "uniform_minus_observed","genus_minus_observed","uniform_minus_genus")
def distance(a,b,t,g):
    names=sorted(a|b);x=np.array([t[s] for s in names],float)
    u=a-b;v=b-a
    assert len(u)>=5 and len(v)>=5
    w=np.array([1/len(u) if s in u else -1/len(v) if s in v else 0. for s in names])
    z,inv=np.unique(x,return_inverse=True)
    if len(z)<2:return np.zeros(6)
    dx=np.diff(z);obs=np.cumsum(np.bincount(inv,weights=w,minlength=len(z)))[:-1]
    observed=float(dx@(obs*obs))
    p=np.searchsorted(np.sort(x),z[:-1],side="right")/len(x)
    uniform=float(dx@(p*(1-p)*len(x)/(len(x)-1)*sum(w*w)))
    groups=collections.defaultdict(list)
    for i,s in enumerate(names):groups[g[s]].append(i)
    mu=np.zeros(len(dx));var=mu.copy()
    for ids in groups.values():
        ww=w[ids];s=float(ww.sum());q=float(ww@ww);n=len(ids)
        if q==0:continue
        p=np.searchsorted(np.sort(x[ids]),z[:-1],side="right")/n
        mu+=s*p
        if n>1:var+=p*(1-p)*max(0.,(n*q-s*s)/(n-1))
    expected=float(dx@(mu*mu+var))
    return np.array([observed,uniform,expected,uniform-observed,expected-observed,uniform-expected])
def summarize(rows,min_focal):
    f=collections.defaultdict(list)
    for a,b,v in rows:f[a].append(v)
    result={"pairs":len(rows),"focal_units":len(f),"donor_units":len({b for a,b,v in rows}),"status":"insufficient_support"}
    if len(f)<min_focal:return result
    a=np.array([np.mean(v,axis=0) for _,v in sorted(f.items())])
    z=a.mean(0);r=a[:,4];loo=(r.sum()-r)/(len(r)-1)
    assert abs(z[3]-z[4]-z[5])<1e-10
    result.update(status="descriptive",means=dict(zip(KEYS,map(float,z))),positive_focal_units=int((r>1e-12).sum()),
        leave_focal_range=[float(loo.min()),float(loo.max())],
        relative_genus_gain=float(z[4]/z[2]) if z[2]>1e-12 else None)
    return result
def self_test():
    a=set("abcdef");b=set("fghijk")
    names=sorted(a|b);t=dict(zip(names,np.arange(11)/11));g={s:int(s in "afg") for s in names}
    g.update({s:2+i for i,s in enumerate("bcdehijk")})
    v=distance(a,b,t,g)
    obs=[]
    for vals in itertools.permutations([t[s] for s in "afg"]):
        tt=t.copy();tt.update(zip("afg",vals));obs.append(distance(a,b,tt,g)[0])
    assert np.isclose(v[2],np.mean(obs))
    assert np.isclose(v[3],v[4]+v[5])
    assert np.isclose(distance(b,a,t,g),v).all()
    print("CONTINUOUS_EXCLUSIVE_TRAIT_DISTANCE_SELF_TEST_PASS",flush=True)
