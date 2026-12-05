#!/usr/bin/env python3
"""Stage148: joint hue/tube-state representation, distinct from marginal coverage.
Exact finite subset and exact conditional label-coupling means; no IID inference.
No measured sensory equivalence, actual availability, or actual resource use.
"""
import argparse,collections,functools,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
M=20; EPS=1e-12
SRC='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
PARENT='dac2985602f8ab20112b000cb2b93aee4aa81f0fe812e7efecddc9aceb215b8c'
WCVP='d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa'
METRICS=('hue_present','tube_present','both_marginals_present','joint_present','split_only','missing_marginal','joint_failure','uniform_coupling_joint','uniform_coupling_split','conditional_coupling_joint','conditional_coupling_split','joint_minus_conditional','split_minus_conditional')
def verify(p,sha):
    h=hashlib.sha256(p.read_bytes()).hexdigest();assert h==sha,(str(p),h)
def source(root):
    p=root/'github-actions-artifact-15585893260.zip';verify(p,SRC)
    with zipfile.ZipFile(p) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
        t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
    assert len(e)==126659 and int(e.direct.sum())==56143 and len(t)==30670
    a=t[t.panel.eq('NHM_hue')].set_index('plant');b=t[t.panel.eq('NHM_tube')].set_index('plant')
    j=a[['family','state']].join(b[['family','state']],lsuffix='_hue',rsuffix='_tube',how='inner',validate='1:1')
    assert len(j)==3798 and j.family_hue.eq(j.family_tube).all() and j.index.is_unique
    j=j.rename(columns={'family_hue':'family','state_hue':'hue','state_tube':'tube'}).drop(columns='family_tube')
    j['genus']=j.family+'|'+j.index.str.split().str[0]
    assert j.hue.between(0,10).all() and j.tube.between(0,3).all()
    return e,j
@functools.lru_cache(maxsize=2048)
def q_absent(n,m):
    assert n>=m>=1
    k=np.arange(n+1,dtype=float);q=np.ones(n+1)
    for i in range(m):q*=np.maximum(n-k-i,0)/(n-i)
    q[0]=1.;q[n]=0.
    return q
@functools.lru_cache(maxsize=40000)
def hg(n,a,b):
    lo=max(0,a+b-n);hi=min(a,b)
    if lo==hi:return lo,np.ones(1)
    v=hypergeom.pmf(np.arange(lo,hi+1),n,a,b);v/=v.sum()
    assert np.isclose(v.sum(),1,atol=EPS)
    return lo,v
def joint_distribution(n,a,b):
    shift=0;mass=np.ones(1)
    for x,y,z in zip(n,a,b):
        lo,v=hg(int(x),int(y),int(z));shift+=lo
        if len(v)>1:mass=np.convolve(mass,v)
    assert np.isclose(mass.sum(),1,atol=1e-10)
    return np.arange(shift,shift+len(mass)),mass
def values(g,h,t,m=M):
    n=g.sum((1,2));a=g[:,h,:].sum(1);b=g[:,:,t].sum(1)
    N=int(n.sum());A=int(a.sum());B=int(b.sum());J=int(g[:,h,t].sum())
    q=q_absent(N,m);pH=1-q[A];pT=1-q[B];both=1-q[A]-q[B]+q[A+B-J];joint=1-q[J];split=both-joint
    assert -EPS<=split<=1+EPS and joint<=min(pH,pT)+EPS and both<=min(pH,pT)+EPS
    def reference(n,a,b):
        j,p=joint_distribution(n,a,b)
        u=1-float(p@q[j]);v=1-q[A]-q[B]+float(p@q[A+B-j])-u
        return u,v
    u,v=reference([N],[A],[B]);c,d=reference(n,a,b)
    assert min(u,v,c,d)>=-EPS
    z=np.array([pH,pT,both,joint,split,1-both,1-joint,u,v,c,d,joint-c,split-d]);z[np.abs(z)<EPS]=0
    assert abs(z[4]+z[5]-z[6])<EPS
    return z
def roster(meta,names):
    m=meta.loc[sorted(names)];g,labels=pd.factorize(m.stratum,sort=True)
    x=np.zeros((len(labels),11,4),dtype=int);np.add.at(x,(g,m.hue.to_numpy(int),m.tube.to_numpy(int)),1)
    idx=dict(zip(m.index,g));return x,idx
def compare(meta,targets,donor,remove_self):
    assert len(donor)-(1 if remove_self else 0)>=M and targets
    x,idx=roster(meta,donor);v=[];keys=[];cache={}
    for p in sorted(targets):
        h,t=map(int,meta.loc[p,['hue','tube']]);g=idx.get(p)
        k=(h,t,g if remove_self else None)
        if k not in cache:
            if remove_self:
                assert g is not None;x[g,h,t]-=1
            else:assert g is None
            cache[k]=values(x,h,t)
            if remove_self:x[g,h,t]+=1
        v.append(cache[k]);keys.append((h,t))
    v=np.array(v);z=pd.DataFrame(v,columns=METRICS);z['pair']=[str(k) for k in keys]
    return v.mean(0),z.groupby('pair')[list(METRICS)].mean().mean().to_numpy()
def pack(x):return dict(zip(METRICS,map(float,x)))
def self_test():
    x=np.zeros((1,11,4),int);x[0,:2,:2]=1
    z=values(x,0,0,m=2);assert np.allclose(z[[0,1,2,3,4,5,6]],[5/6,5/6,2/3,.5,1/6,1/3,.5])
    hs=[0,0,1,1];ts=[0,1,0,1];r=[]
    for tt in set(itertools.permutations(ts)):
        y=np.zeros_like(x)
        for h,t in zip(hs,tt):y[0,h,t]+=1
        r.append(values(y,0,0,m=2)[[3,4]])
    assert np.allclose(z[[7,8]],np.mean(r,0),atol=EPS,rtol=0)
    y=np.zeros((4,11,4),int)
    for i,(h,t) in enumerate(zip(hs,ts)):y[i,h,t]=1
    z=values(y,0,0,m=2);assert np.allclose(z[[3,4]],z[[9,10]],atol=EPS,rtol=0)
    h=[0,0,1,0,1,1];t=[0,1,0,1,0,1];x=np.zeros((2,11,4),int)
    for i,(a,b) in enumerate(zip(h,t)):x[i//3,a,b]+=1
    z=values(x,0,0,m=3);r=[]
    for a,b in itertools.product(set(itertools.permutations(t[:3])),set(itertools.permutations(t[3:]))):
        y=np.zeros_like(x)
        for i,(hh,tt) in enumerate(zip(h,a+b)):y[i//3,hh,tt]+=1
        r.append(values(y,0,0,m=3)[[3,4]])
    assert np.allclose(z[[9,10]],np.mean(r,0),atol=EPS,rtol=0)
    print('STAGE148_SELF_TEST_PASS',flush=True)
def recorded(e,meta):
    q=e[e.direct&e.source.ne('')&e.plant.isin(meta.index)]
    pools=q.groupby('region').plant.agg(set).to_dict();species=set(q.plant)
    rb=collections.Counter(s for p in pools.values() for s in p)
    j=meta.copy();j['stratum']=j.genus+'|'+pd.Series(np.searchsorted([1,5,20,50],[rb[s] for s in j.index],side='left'),index=j.index).astype(str)
    multi={s for s,n in rb.items() if n>=2}
    eligible=[r for r,p in pools.items() if len(p)>=M+1]
    matched=[r for r,p in pools.items() if len(p&multi)>=M and len(p-multi)>0]
    out={'joint_source_species':len(meta),'recorded_direct_rows':len(q),'recorded_plants':len(species),'recorded_bees':q.bee.nunique(),'recorded_regions':len(pools),'recorded_source_labels':q.source.nunique(),'leave_self_region_support':len(eligible),'regional_known_elsewhere_candidate_support':len(matched),'status':'insufficient_geographic_support','regional_self_diagnostics':{}}
    assert (len(q),len(species),q.bee.nunique(),len(pools),len(eligible),len(matched))==(3856,202,451,93,2,0)
    for r in sorted(eligible):
        a,b=compare(j,pools[r],pools[r],True)
        out['regional_self_diagnostics'][r]={'species':len(pools[r]),'known_elsewhere':len(pools[r]&multi),'species_weighted':pack(a),'class_balanced':pack(b)}
    for label,s in [('all_joint_documented',set(meta.index)),('recorded_joint',species)]:
        a,b=compare(j,s,s,True);out[label]={'species':len(s),'species_weighted':pack(a),'class_balanced':pack(b)}
    for label,expected in [('all_joint_documented',[.9244016840097287,.9967092204921145,.9213876340331542,.6302575704272193,.29113006360594634,.07861236596683667,.6295699444693652]),('recorded_joint',[.9168975931436435,.9951251153448745,.9128746051736182,.7022430105755657,.2106315945980544,.08712539482638071,.7014451512417653])]:
        z=out[label]['species_weighted']
        assert np.allclose([z[k] for k in METRICS[:6]+('conditional_coupling_joint',)],expected,atol=EPS,rtol=0)
    return out
def native_run(root,e,meta,wcvp):
    verify(wcvp,WCVP);p=root/'github-actions-artifact-15670966303.zip';verify(p,PARENT)
    with zipfile.ZipFile(p) as z:old=pd.read_csv(z.open('stage141_regions.csv'))
    old=old[old.panel.eq('NHM_joint')&old.scope.eq('all_direct')].set_index('region');assert len(old)==98
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_macro_stage87'))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    ns,audit=wcvp_regions(wcvp,set(meta.index));names=set(meta.index)
    pools={r:p&names for r,p in ns.items()};rb=collections.Counter(s for p in pools.values() for s in p)
    j=meta.copy();j['stratum']=j.genus+'|'+pd.Series(np.searchsorted([1,5,20,50],[rb[s] for s in j.index],side='left'),index=j.index).astype(str)
    q=e[e.direct&e.source.ne('')&e.plant.isin(names)][['region','plant']].drop_duplicates()
    by=q.groupby('region').plant.agg(set).to_dict();f=q.groupby('plant').region.nunique();multi=set(f[f>=2].index);single=set(f[f==1].index)
    rows=[]
    for r in sorted(pools):
        a=pools[r];c=a&(multi|(single-by.get(r,set())))
        if len(c)<M:continue
        assert r in old.index and len(a)==old.loc[r,'n_native'] and len(c)==old.loc[r,'n_candidate']
        target=a-c;assert target and len(a)>M
        row={'region':r,'n_native':len(a),'n_candidate':len(c),'n_target':len(target)}
        n,nc=compare(j,target,a,True);d,dc=compare(j,target,c,False)
        for prefix,v in [('native',n),('candidate',d),('candidate_minus_native',d-n),('native_class',nc),('candidate_class',dc),('class_gap',dc-nc)]:row.update({prefix+'_'+k:val for k,val in pack(v).items()})
        rows.append(row)
        if len(rows)%10==0:print('STAGE148_NATIVE_PROGRESS',len(rows),flush=True)
    df=pd.DataFrame(rows);assert set(df.region)==set(old.index) and len(df)==98
    result={'regions':len(df),'median_target_species':float(df.n_target.median()),'native_audit':audit,'status':'descriptive','means':{k:float(v) for k,v in df.drop(columns='region').mean().items()},'negative_candidate_joint_regions':int((df.candidate_minus_native_joint_present<-EPS).sum()),'positive_candidate_split_regions':int((df.candidate_minus_native_split_only>EPS).sum()),'conditional_reference_not_coherent_across_regions':True,'no_iid_pvalues':True}
    return result,df
def main():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--wcvp',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--mode',choices=['recorded','native'],default='recorded');p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    e,t=source(a.archives);a.outdir.mkdir(parents=True,exist_ok=True)
    if a.mode=='native':
        r,df=native_run(a.archives,e,t,a.wcvp);df.to_csv(a.outdir/'stage148_native.csv',index=False)
    else:r=recorded(e,t)
    r['fixed_m']=M;r['actual_local_availability_unknown']=True;r['coarse_joint_state_not_actual_function_or_sensory_equivalence']=True
    (a.outdir/f'stage148_{a.mode}.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print('STAGE148_RESULT',a.mode,json.dumps(r,allow_nan=False),flush=True)
if __name__=='__main__':main()
