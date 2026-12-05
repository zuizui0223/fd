#!/usr/bin/env python3
"""Exact two-stage candidate membership reference; not actual floral availability."""
import argparse,collections,functools,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT/'floral_macro_stage148'),str(ROOT/'stage148')]
from joint_representation import source,verify,WCVP,M,EPS,q_absent
PARENT='59e8583596a4600de854bd0b39112059f55f68527e28104f28451446f69e8cb2'
KEYS=('hue_present','tube_present','both_marginals_present','joint_present','split_only','missing_marginal','joint_failure')
@functools.lru_cache(maxsize=100000)
def coeff(N,K,A,m):
    assert 0<=K<=N and 0<=A<=N
    v=np.zeros(min(K,m)+1);v[0]=1.;q=1.
    for r in range(1,len(v)):
        q*=max(0,N-A-r+1)/(N-r+1);v[r]=math.comb(K,r)*q
    return v

def nohit(n,k,a,m):
    n,k,a=map(lambda x:np.asarray(x,dtype=int),(n,k,a));assert ((k<=n)&(a<=n)&(a>=0)&(k>=0)).all()
    K=int(k.sum());assert K>=m;v=np.ones(1)
    for N,K0,A in zip(n,k,a):
        if K0:v=np.convolve(v,coeff(int(N),int(K0),int(A),m))[:m+1]
    assert len(v)==m+1
    z=float(v[m]/math.comb(K,m));assert -EPS<=z<=1+EPS
    return np.clip(z,0,1)

def from_absent(h,t,j,u):
    both=1-h-t+u;joint=1-j;split=both-joint
    z=np.array([1-h,1-t,both,joint,split,1-both,1-joint]);z[abs(z)<EPS]=0
    assert (z>=-EPS).all() and (z<=1+EPS).all() and abs(z[4]+z[5]-z[6])<EPS
    return z

def observed(mat,h,t,m):
    N=int(mat.sum());a=int(mat[h,:].sum());b=int(mat[:,t].sum());j=int(mat[h,t]);q=q_absent(N,m)
    return from_absent(q[a],q[b],q[j],q[a+b-j])

def expected(g,k,h,t,m):
    n=g.sum((1,2));a=g[:,h,:].sum(1);b=g[:,:,t].sum(1);j=g[:,h,t]
    return from_absent(*(nohit(n,k,x,m) for x in (a,b,j,a+b-j)))

def strata(meta,donor,group):
    labels=sorted(meta.loc[sorted(donor),group].unique());idx={v:i for i,v in enumerate(labels)}
    ix={s:idx[meta.at[s,group]] for s in donor};z=np.zeros((len(labels),11,4),dtype=int)
    for s in donor:z[ix[s],int(meta.at[s,'hue']),int(meta.at[s,'tube'])]+=1
    return z,ix

def one(meta,native,candidate,group_names,m=M):
    assert candidate<native and len(candidate)>=m
    target=native-candidate;a=meta.loc[sorted(native)];c=meta.loc[sorted(candidate)]
    mat=np.zeros((11,4),int);cmat=np.zeros_like(mat)
    np.add.at(mat,(a.hue.to_numpy(int),a.tube.to_numpy(int)),1);np.add.at(cmat,(c.hue.to_numpy(int),c.tube.to_numpy(int)),1)
    data={}
    for group in group_names:
        z,ix=strata(meta,native,group);k=np.bincount([ix[p] for p in candidate],minlength=len(z));data[group]=(z,ix,k,{})
    r=[];cache={}
    for p in sorted(target):
        h,t=map(int,meta.loc[p,['hue','tube']]);pair=(h,t)
        if pair not in cache:
            mat[h,t]-=1;cache[pair]=(observed(mat,h,t,m),observed(cmat,h,t,m))
            assert np.allclose(cache[pair][0],expected(mat[None,:,:],np.array([len(candidate)]),h,t,m),atol=1e-11,rtol=0)
            mat[h,t]+=1
        v={'hue':h,'tube':t,'native':cache[pair][0],'candidate':cache[pair][1]}
        for group,(z,ix,k,ca) in data.items():
            i=ix[p];key=(h,t,i)
            if key not in ca:
                z[i,h,t]-=1;ca[key]=expected(z,k,h,t,m);z[i,h,t]+=1
            v[group]=ca[key]
        r.append({'hue':h,'tube':t,**{prefix+'_'+k:float(val) for prefix in ('native','candidate',*group_names) for k,val in zip(KEYS,v[prefix])}})
    x=pd.DataFrame(r);cols=[k for k in x if k not in ('hue','tube')];combo=x.groupby(['hue','tube'])[cols].mean();counts=x.groupby(['hue','tube']).size()
    out={'native_species':len(native),'candidate_species':len(candidate),'target_species':len(target),'target_combinations':len(combo),'species_weighted':x[cols].mean().to_dict(),'class_balanced':combo.mean().to_dict()}
    for label in ('species_weighted','class_balanced'):
        w=out[label]
        for name in KEYS:
            w['candidate_minus_native_'+name]=w['candidate_'+name]-w['native_'+name];last='native'
            for g in group_names:w[g+'_increment_'+name]=w[g+'_'+name]-w[last+'_'+name];last=g
            w['candidate_residual_'+name]=w['candidate_'+name]-w[last+'_'+name]
            assert abs(w['candidate_minus_native_'+name]-sum(w[g+'_increment_'+name] for g in group_names)-w['candidate_residual_'+name])<1e-11
    for name in ('joint_present','split_only','missing_marginal'):
        out['weighting_difference_'+name]=out['species_weighted']['candidate_minus_native_'+name]-out['class_balanced']['candidate_minus_native_'+name]
    return out,combo.assign(n_target=counts).reset_index()

def self_test():
    h=np.array([0,0,1,1,0,1,1]);t=np.array([0,1,0,1,0,0,1]);z=np.zeros((2,11,4),int)
    for i in range(7):z[int(i>=4),h[i],t[i]]+=1
    a=expected(z,np.array([2,2]),0,0,2);v=[]
    for p,q in itertools.product(itertools.combinations(range(4),2),itertools.combinations(range(4,7),2)):
        for s in itertools.combinations(p+q,2):
            H=any(h[i]==0 for i in s);T=any(t[i]==0 for i in s);J=any(h[i]==0 and t[i]==0 for i in s)
            v.append([H,T,H and T,J,H and T and not J,not(H and T),not J])
    assert np.allclose(a,np.mean(v,0),atol=EPS,rtol=0)
    assert nohit([4,3],[2,2],[4,3],2)==0 and nohit([4,3],[2,2],[0,0],2)==1
    print('STAGE149_SELF_TEST_PASS',json.dumps(dict(zip(KEYS,a.tolist()))),flush=True)

def parent(root):
    p=root/'github-actions-artifact-15772232839.zip';verify(p,PARENT)
    with zipfile.ZipFile(p) as z:d=pd.read_csv(z.open('stage148_native.csv'))
    assert len(d)==98 and d.region.is_unique and int(d.n_target.sum())==6244
    return d.set_index('region')

def audit(root):
    d=parent(root);a=d.candidate_minus_native_joint_present;b=d.class_gap_joint_present
    assert abs(a.mean()+.050494158463438285)<EPS and abs(b.mean()-.0002923835989874354)<EPS
    def stats(x):
        loo=(x.sum()-x)/(len(x)-1)
        return {'mean':float(x.mean()),'median':float(x.median()),'negative_regions':int((x<-EPS).sum()),'positive_regions':int((x>EPS).sum()),'leave_region_range':[float(loo.min()),float(loo.max())]}
    assert int((a-b<-EPS).sum())==95
    return {'regions':len(d),'species_weighted':stats(a),'class_balanced':stats(b),'weighting_difference':stats(a-b),'regional_target_incidence':int(d.n_target.sum()),'not_independent_region_inference':True}

def native_run(root,e,meta,wcvp):
    old=parent(root);verify(wcvp,WCVP);sys.path.insert(0,str(ROOT/'floral_macro_stage87'))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    ns,wa=wcvp_regions(wcvp,set(meta.index));pools={r:p&set(meta.index) for r,p in ns.items()}
    rb=collections.Counter(s for p in pools.values() for s in p);j=meta.copy();j['genus_range']=j.genus+'|'+pd.Series(np.searchsorted([1,5,20,50],[rb[s] for s in j.index],side='left'),index=j.index).astype(str)
    q=e[e.direct&e.source.ne('')&e.plant.isin(j.index)][['region','plant']].drop_duplicates();by=q.groupby('region').plant.agg(set).to_dict();f=q.groupby('plant').region.nunique();multi=set(f[f>=2].index);single=set(f[f==1].index)
    rows=[];types=[]
    for r in sorted(old.index):
        a=pools[r];c=a&(multi|(single-by.get(r,set())))
        v,x=one(j,a,c,['genus','genus_range']);o=old.loc[r]
        assert (v['native_species'],v['candidate_species'],v['target_species'])==(o.n_native,o.n_candidate,o.n_target)
        for label,s in [('species_weighted',''),('class_balanced','_class')]:
            for p in ('native','candidate'):
                for k in KEYS:assert abs(v[label][p+'_'+k]-o[p+s+'_'+k])<1e-11,(r,label,p,k)
        rows.append({'region':r,**{k:a for k,a in v.items() if not isinstance(a,dict)},**{label+'_'+k:a for label in ('species_weighted','class_balanced') for k,a in v[label].items()}});types.append(x.assign(region=r))
        if len(rows)%10==0:print('STAGE149_PROGRESS',len(rows),flush=True)
    d=pd.DataFrame(rows);assert len(d)==98
    result={'regions':len(d),'native_audit':wa,'all_observed_stage148_replayed':True,'means':d.drop(columns='region').mean().to_dict(),'negative_candidate_residual_regions':{label:int((d[label+'_candidate_residual_joint_present']<-EPS).sum()) for label in ('species_weighted','class_balanced')},'conditional_reference_not_coherent_across_regions':True}
    return result,d,pd.concat(types,ignore_index=True)

def run():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--wcvp',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--mode',choices=['pooled','native'],default='pooled');p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    e,j=source(a.archives);a.outdir.mkdir(parents=True,exist_ok=True);r={'prior_audit':audit(a.archives),'mode':a.mode}
    if a.mode=='pooled':
        q=e[e.direct&e.source.ne('')&e.plant.isin(j.index)];c=set(q.plant);assert len(c)==202
        v,x=one(j,set(j.index),c,['genus']);r['pooled_genus_only']=v;x.to_csv(a.outdir/'pooled_types.csv',index=False)
        for label,exp in [('species_weighted',[.627430829257780,.583402726038963,.583346100677920]),('class_balanced',[.297247131861802,.259660493760887,.265978965380297])]:
            assert np.allclose([v[label][k+'_joint_present'] for k in ('native','candidate','genus')],exp,atol=EPS,rtol=0)
        r['pooled_native_breadth_not_available']=True;r['pooled_not_geographic_analysis']=True
    else:
        v,d,x=native_run(a.archives,e,j,a.wcvp);r['native']=v;d.to_csv(a.outdir/'stage149_regions.csv',index=False);x.to_csv(a.outdir/'stage149_types.csv',index=False)
    r.update(fixed_m=M,conditional_membership_not_trait_label_exchange=True,no_actual_availability_or_causal_selection=True,no_IID_pvalues=True)
    (a.outdir/f'stage149_{a.mode}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('STAGE149_RESULT',a.mode,json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':run()
