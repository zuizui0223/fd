"""Exact subset union and intact-label exchange for two or three traits."""
import itertools, math
import numpy as np
EPS=1e-12

def absent(n,k,m):
    assert 0<=k<=n and 0<=m<=n
    return math.comb(n-k,m)/math.comb(n,m) if n-k>=m else 0.

def subset_unions(adj,m):
    adj=np.asarray(adj,bool);n,p=adj.shape
    assert 1<=m<=n and adj.any(0).all() and adj.any(1).all()
    i=np.asarray(list(itertools.combinations(range(n),m)),int)
    u=adj[i].any(1);u,count=np.unique(u,axis=0,return_counts=True)
    assert count.sum()==math.comb(n,m)
    return u,count/count.sum()

def observed(adj,s,target,m,u=None,w=None):
    h=s==target;j=h.all(1)
    if u is None:u,w=subset_unions(adj,m)
    match=adj.astype(int)@h.astype(int)>0
    same=match.all(1);J=adj.astype(int)@j.astype(int)>0
    n=len(adj);both=float(w@((u.astype(int)@h.astype(int)>0).all(1)))
    a=1-absent(n,int(same.sum()),m);b=1-absent(n,int(J.sum()),m)
    z=np.array([b,a-b,both-a,1-both]);assert (z>=-EPS).all() and abs(z.sum()-1)<EPS
    return z

def group_counts(u,groups):
    groups=np.asarray(groups);inds=[np.flatnonzero(groups==g) for g in sorted(set(groups))]
    return inds,np.column_stack([u[:,i].sum(1) for i in inds])

def reference(s,target,w,inds,d):
    h=s==target
    def nohit(event):
        a=np.ones(len(w))
        for k,ix in enumerate(inds):
            n=len(ix);c=int(event[ix].sum())
            if c:
                q=np.array([absent(n,c,v) for v in range(n+1)])
                a*=q[d[:,k]]
        return float(w@a)
    allm=1.
    for k in range(1,s.shape[1]+1):
        for v in itertools.combinations(range(s.shape[1]),k):
            allm+=(-1)**k*nohit(h[:,v].any(1))
    j=1-nohit(h.all(1));z=np.array([j,allm-j,1-allm]);assert (z>=-EPS).all() and abs(z.sum()-1)<EPS
    return z

def self_test():
    s=np.array([[0,0,0],[0,1,0],[1,0,1],[1,1,1]])
    a=np.array([[1,1,0,0],[0,0,1,0],[0,1,0,1]],bool);groups=['a','a','b','b']
    for D in (2,3):
        x=s[:,:D];target=x[0]
        for m in (1,2,3):
            u,w=subset_unions(a,m);z=observed(a,x,target,m,u,w);ix,d=group_counts(u,groups);r=reference(x,target,w,ix,d)
            obs=[]
            for v,q in itertools.product(itertools.permutations(x[:2]),itertools.permutations(x[2:])):
                zz=observed(a,np.array(v+q),target,m,u,w);obs.append([zz[0],zz[1]+zz[2],zz[3]])
            assert np.allclose(r,np.mean(obs,0),atol=EPS,rtol=0)
            if m==3:assert np.allclose(z,[1,0,0,0])
    print('STAGE166_SELF_TEST_PASS')
if __name__=='__main__':self_test()
