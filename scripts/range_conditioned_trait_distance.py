"""Range-conditioned continuous trait geometry and exact candidate-subset reference.
All expectations are conditional on documented source species, not causal tests.
"""
import collections,itertools
import numpy as np
from continuous_exclusive_trait_distance import distance,self_test as parent_test
BINS=(1,5,20,50)
def range_groups(pools,genera):
    counts=collections.Counter(s for z in pools.values() for s in z)
    return {s:(g,int(np.searchsorted(BINS,counts[s],side="left"))) for s,g in genera.items()}
def move_count(a,b,t,groups):
    d=collections.defaultdict(list)
    for s in a|b:d[groups[s]].append(s)
    mov=[z for z in d.values() if len({t[s] for s in z})>1 and any(s in a^b for s in z)]
    return len(mov),sum(s in a^b for z in mov for s in z)
def range_metrics(a,b,t,ge,gr):
    v=distance(a,b,t,ge);r=distance(a,b,t,gr)
    assert abs(v[0]-r[0])<1e-12 and abs(v[1]-r[1])<1e-12
    m,n=move_count(a,b,t,gr)
    return np.r_[v[:3],r[2],v[2]-v[0],r[2]-v[0],r[2]-v[2],m,n]
RKEYS=("observed","uniform_expected","genus_expected","genus_range_expected",
       "genus_gain","genus_range_gain","range_increment","movable_strata","movable_exclusive_species")
SKEYS=("candidate_observed","uniform_subset_expected","genus_subset_expected","genus_range_subset_expected",
       "uniform_gain","genus_gain","genus_range_gain","movable_strata","movable_candidate_species")
def subset_expected(a,b,ca,cb,t,groups):
    # ca and cb must be subsets of the two mutually exclusive native pools.
    assert ca<=a and cb<=b and a.isdisjoint(b) and min(len(ca),len(cb))>0
    z=np.unique([t[s] for s in a|b])
    if len(z)<2:return 0.,0,0
    mu=np.zeros(len(z)-1);var=mu.copy();mov=0;active=0
    for pool,chosen,sign in ((a,ca,1),(b,cb,-1)):
        d=collections.defaultdict(list)
        for s in sorted(pool):d[groups[s]].append(s)
        need=collections.Counter(groups[s] for s in chosen)
        n=len(chosen)
        for key,k in need.items():
            ids=d[key];N=len(ids);assert 1<=k<=N
            x=np.sort([t[s] for s in ids])
            p=np.searchsorted(x,z[:-1],side="right")/N
            mu+=sign*k/n*p
            if N>1:var+=k*(N-k)/(N-1)*p*(1-p)/(n*n)
            if k<N and x[0]!=x[-1]:mov+=1;active+=k
    return float(np.diff(z)@(mu*mu+var)),mov,active
def candidate_metrics(a,b,ca,cb,t,ge,gr):
    # Common species are removed before candidate conditioning; the third-region
    # candidate filter is a single species-level set applied to both regions.
    aa,bb=a-b,b-a;u,v=ca-cb,cb-ca
    assert u<=aa and v<=bb
    observed=distance(ca,cb,t,ge)[0]
    uniform=subset_expected(aa,bb,u,v,t,dict.fromkeys(aa|bb,0))[0]
    genus=subset_expected(aa,bb,u,v,t,ge)[0]
    r,m,n=subset_expected(aa,bb,u,v,t,gr)
    return np.array([observed,uniform,genus,r,uniform-observed,genus-observed,r-observed,m,n])
def summarize(rows,keys,primary,min_focal):
    f=collections.defaultdict(list)
    for x,y,z in rows:f[x].append(z)
    out={"pairs":len(rows),"focal_units":len(f),"donor_units":len({y for x,y,z in rows}),"status":"insufficient_support"}
    if len(f)<min_focal:return out
    a=np.array([np.mean(v,axis=0) for _,v in sorted(f.items())]);z=a.mean(0);r=a[:,keys.index(primary)]
    loo=(r.sum()-r)/(len(r)-1)
    # Leave-one-focal is leverage only, not a confidence interval.
    out.update(status="descriptive",means=dict(zip(keys,map(float,z))),positive_focal_units=int((r>1e-12).sum()),
        leave_focal_range=[float(loo.min()),float(loo.max())])
    return out
def self_test():
    parent_test()
    a=set("abcd");b=set("efgh");ca=set("ac");cb=set("eg")
    t=dict(zip("abcdefgh",[0.,.1,.6,.8,.2,.3,.7,1.]))
    g=dict(zip("abcdefgh",[0,0,1,1,0,0,1,1]))
    z=np.unique(list(t.values()))
    def brute(u,v):
        x=np.array([t[s] for s in u]);y=np.array([t[s] for s in v])
        d=(x[:,None]<=z[:-1]).mean(0)-(y[:,None]<=z[:-1]).mean(0)
        return np.diff(z)@(d*d)
    vals=[brute({x,y},{v,w}) for x in "ab" for y in "cd" for v in "ef" for w in "gh"]
    e,m,n=subset_expected(a,b,ca,cb,t,g)
    assert np.isclose(e,np.mean(vals),atol=1e-12) and m==4 and n==4
    vals=[brute(u,v) for u in itertools.combinations(sorted(a),2) for v in itertools.combinations(sorted(b),2)]
    e,_,_=subset_expected(a,b,ca,cb,t,dict.fromkeys(a|b,0))
    assert np.isclose(e,np.mean(vals),atol=1e-12)
    assert np.isclose(subset_expected(a,b,a,b,t,g)[0],brute(a,b))
    print("RANGE_CONDITIONED_CANDIDATE_SUBSET_SELF_TEST_PASS",flush=True)
