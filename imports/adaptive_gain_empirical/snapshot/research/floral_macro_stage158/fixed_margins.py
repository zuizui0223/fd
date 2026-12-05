"""Exact completion counts and uniform draws for masked binary tables."""
import itertools,functools,random,math
import numpy as np
class FixedMargins:
    def __init__(self,x):
        self.x=np.asarray(x,float); self.n,self.T=self.x.shape
        assert self.T<=6 and np.isin(self.x[np.isfinite(self.x)],[0,1]).all()
        order=sorted(range(self.n),key=lambda i:(np.isfinite(self.x[i]).all(),math.comb(int(np.isfinite(self.x[i]).sum()),int(np.nansum(self.x[i])))))
        self.x=self.x[order]; self.mask=np.isfinite(self.x); self.margins=tuple(np.nansum(self.x,axis=0).astype(int)); self.r=np.nansum(self.x,axis=1).astype(int)
        self.opts=[list(itertools.combinations(np.flatnonzero(m).tolist(),int(k))) for m,k in zip(self.mask,self.r)]
        self.groups=[]
        for i in range(self.n+1):
            g={}
            for j in range(self.T):g.setdefault(tuple(self.mask[i:,j]),[]).append(j)
            self.groups.append(list(g.values()))
        self.capacity=np.concatenate([np.cumsum(self.mask[::-1],axis=0)[::-1],np.zeros((1,self.T),int)])
        self.suffix=np.r_[np.cumsum(self.r[::-1])[::-1],0]
        self.count=functools.lru_cache(None)(self._count)
        self.total=self.count(0,self.canonical(0,self.margins)); assert self.total>0
    def canonical(self,i,rem):
        a=list(rem)
        for g in self.groups[i]:
            for j,v in zip(g,sorted(a[j] for j in g)):a[j]=v
        return tuple(a)
    def advance(self,rem,choice):
        a=list(rem)
        for j in choice:a[j]-=1
        return tuple(a)
    def _count(self,i,rem):
        if any(v<0 or v>c for v,c in zip(rem,self.capacity[i])) or sum(rem)!=self.suffix[i]:return 0
        if i==self.n:return 1
        return sum(self.count(i+1,self.canonical(i+1,self.advance(rem,ch))) for ch in self.opts[i] if all(rem[j]>0 for j in ch))
    def sample(self,rng):
        rem=self.margins;out=np.where(self.mask,0.,np.nan)
        for i,opts in enumerate(self.opts):
            v=rng.randrange(self.count(i,self.canonical(i,rem)))
            for ch in opts:
                if not all(rem[j]>0 for j in ch):continue
                nxt=self.advance(rem,ch);k=self.count(i+1,self.canonical(i+1,nxt))
                if v<k:out[i,list(ch)]=1;rem=nxt;break
                v-=k
            else:raise AssertionError('completion weights')
        assert sum(rem)==0
        return out
    def adj(self,x):return int(np.nansum(x[:,:-1]*x[:,1:]))
def self_test():
    rng=np.random.default_rng(19)
    for _ in range(35):
        a=rng.integers(0,2,(4,4)).astype(float);a[rng.random(a.shape)<.18]=np.nan
        m=FixedMargins(a);brute=0
        for choices in itertools.product(*m.opts):
            x=np.where(m.mask,0.,np.nan)
            for i,c in enumerate(choices):x[i,list(c)]=1
            brute+=tuple(np.nansum(x,axis=0).astype(int))==m.margins
        assert brute==m.total
        for _ in range(10):
            x=m.sample(random.Random(_));assert np.array_equal(np.nansum(x,axis=0),m.margins) and np.array_equal(np.nansum(x,axis=1),m.r) and np.array_equal(np.isnan(x),~m.mask)
    # Verify conditional probabilities against explicit enumeration.
    x=np.array([[1.,0,1,0],[0,1,0,1],[0,1,1,np.nan]])
    m=FixedMargins(x);vals=[]
    for chs in itertools.product(*m.opts):
        z=np.where(m.mask,0.,np.nan)
        for i,ch in enumerate(chs):z[i,list(ch)]=1
        if tuple(np.nansum(z,axis=0).astype(int))!=m.margins:continue
        rem=m.margins;prob=1.
        for i,ch in enumerate(chs):
            nxt=m.advance(rem,ch)
            prob*=m.count(i+1,m.canonical(i+1,nxt))/m.count(i,m.canonical(i,rem));rem=nxt
        vals.append(prob)
    assert len(vals)==m.total and np.allclose(vals,1/m.total,atol=1e-14,rtol=0)
    print('STAGE158_FIXED_MARGINS_SELF_TEST_PASS',flush=True)
