"""Exact finite-budget confirmation on fixed Stage153 rosters, hypothetical errors."""
import argparse, functools, hashlib, itertools, json, zipfile
from pathlib import Path
import numpy as np,pandas as pd
from numba import njit
ID=15802346670; SHA='96628f4dce6ecdfae6005a613d6cf4f88b160f24775e174cb5248cb6d9326bde'
PARENT=15803302058; PSHA='625a13010d83acf0cea7d12b461ff5844818cb2ae0620d72045aceed6a2ef5fd'
B=20; EPS=1e-12
SCENARIOS=[(0.,0.,0.),(.05,.05,0.),(.1,.1,0.),(.2,.2,0.),(.05,.2,0.),(.2,.05,0.),(.1,.1,.5),(.1,.1,1.),(.2,.2,.5),(.2,.2,1.)]
MODES=('none','first','second','both')
def paths(eh,et,rho,first,mode):
    p=np.array([[eh,et],[1-eh,et],[eh,1-et],[1-eh,1-et]],float)
    order=[first,1-first];seq=order.copy()
    if mode=='first':seq.append(first)
    if mode=='second':seq.append(1-first)
    if mode=='both':seq.extend(order)
    L=len(seq);f=np.zeros((4,L+1));a=np.ones(4);seen=set()
    for k,c in enumerate(seq,1):
        q=p[:,c] if c not in seen else rho+(1-rho)*p[:,c]
        f[:,k]=a*(1-q);a*=q;seen.add(c)
    assert np.allclose(f.sum(1)+a,1,atol=EPS,rtol=0)
    return f,a,L
@njit
def exact(cnt,f,a,L,B):
    n=cnt.sum();cap=B-L;out=np.zeros(4)
    if cap<0:return out
    K=min(n-1,cap);den=np.ones(K+1)
    for k in range(1,K+1):den[k]=den[k-1]*(n-k)/k
    for target in range(4):
        if cnt[target]==0 or a[target]==0:continue
        v=np.zeros((K+1,cap+1));v[0,0]=1.;seen=0
        for t in range(4):
            for _ in range(cnt[t]-int(t==target)):
                seen+=1
                for k in range(min(K,seen),0,-1):
                    for cost in range(k,min(cap,k*L)+1):
                        for q in range(1,min(cost-k+1,L)+1):
                            v[k,cost]+=f[t,q]*v[k-1,cost-q]
        s=0.
        for k in range(K+1):s+=v[k,:].sum()/den[k]
        out[target]=cnt[target]/n*a[target]*s
    return out

def brute(cnt,f,a,L,B):
    seq=list(itertools.chain.from_iterable([i]*v for i,v in enumerate(cnt)));z=[]
    for p in set(itertools.permutations(seq)):
        mass={B:1.};r=np.zeros(4)
        for t in p:
            new={}
            for rem,w in mass.items():
                if rem>=L:r[t]+=w*a[t]
                for cost in range(1,min(rem,L)+1):new[rem-cost]=new.get(rem-cost,0)+w*f[t,cost]
            mass=new
        z.append(r)
    return np.mean(z,axis=0)

def self_test():
    for c in [(1,1,1,1),(2,0,1,0),(0,0,0,3),(3,1,1,2)]:
        for eh,et,rho in [(0.,0.,0.),(.1,.2,0.),(.1,.2,.5),(.1,.2,1.)]:
            for first in (0,1):
                for mode in MODES:
                    f,a,L=paths(eh,et,rho,first,mode)
                    for b in (2,3,5,8):assert np.allclose(exact(np.array(c),f,a,L,b),brute(c,f,a,L,b),atol=EPS,rtol=0)
    print('STAGE155_SELF_TEST_PASS',flush=True)
@functools.lru_cache(maxsize=200000)
def calc(n,A,T,J,eh,et,rho,first,mode):
    cnt=np.array([n-A-T+J,A-J,T-J,J],np.int64);assert (cnt>=0).all()
    f,a,L=paths(eh,et,rho,first,mode);v=exact(cnt,f,a,L,B)
    assert (v>=-EPS).all() and v.sum()<=1+EPS
    return np.array([v[3],v[:3].sum(),1-v.sum()])

def read(root,id,sha,member):
    p=root/f'github-actions-artifact-{id}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==sha
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member))

def run(root,out):
    self_test();d=read(root,ID,SHA,'stage153_genus_predictions.csv');a=read(root,ID,SHA,'stage153_predictions.csv')
    parent=read(root,PARENT,PSHA,'stage154_noisy_types.csv')
    a=a[a.scope.eq('(30, 60)')&a['mode'].eq('species_weighted')][['region','hue','tube','transfer_hue_weight','transfer_order']].rename(columns={'transfer_order':'unfiltered_replay'})
    d=d.merge(a,on=['region','hue','tube'],validate='1:1');assert len(d)==1225 and d.region.nunique()==81 and d.n_target.sum()==5110
    assert np.allclose(d.unfiltered_replay,d.transfer_hue_weight*d.hue_first_c+(1-d.transfer_hue_weight)*d.tube_first_c,atol=EPS,rtol=0)
    opts=np.array([0.,.5,1.]);possible=abs(d.hue_first_c.to_numpy()[:,None]*opts+d.tube_first_c.to_numpy()[:,None]*(1-opts)-d.transfer_order.to_numpy()[:,None])<=EPS
    assert possible.any(1).all() and (possible.sum(1)>1).sum()==571
    allrows=[];results={}
    for eh,et,rho in SCENARIOS:
        rows=[]
        for i,x in enumerate(d.itertuples()):
            args=tuple(map(int,(x.N_c,x.hue_count_c,x.tube_count_c,x.joint_count_c)));w=x.transfer_hue_weight
            r=dict(region=x.region,hue=x.hue,tube=x.tube,n_target=x.n_target,target_species=x.target_species,block=x.block,eh=eh,et=et,rho=rho,joint_absent=int(args[-1]==0))
            arr={}
            for mode in MODES:
                v=np.stack([calc(*args,eh,et,rho,k,mode) for k in (0,1)]);arr[mode]=v
                for label,z in [('hue_'+mode,v[0]),('tube_'+mode,v[1]),('transfer_'+mode,w*v[0]+(1-w)*v[1])]:
                    r.update({label+'_correct':float(z[0]),label+'_false':float(z[1]),label+'_utility':float(z[0]-z[1]),label+'_none':float(z[2])})
                q=v-arr['none'];u=q[:,0]-q[:,1];vv=opts[possible[i]]*u[0]+(1-opts[possible[i]])*u[1]
                r.update({'strict_'+mode+'_minus_none_lo':float(vv.min()),'strict_'+mode+'_minus_none_hi':float(vv.max())})
            if eh==et==0:assert np.allclose(arr['none'][:,0],[x.hue_first_c,x.tube_first_c],atol=EPS,rtol=0)
            rows.append(r)
        g=pd.DataFrame(rows);p=parent[(parent.eh==eh)&(parent.et==et)];assert len(p)==1225
        g=g.merge(p[['region','hue','tube','both_utility','transfer_correct','transfer_false','hue_correct','hue_false','tube_correct','tube_false']],on=['region','hue','tube'],validate='1:1')
        for k in ('hue','tube','transfer'):
            for e in ('correct','false'):assert np.allclose(g[k+'_none_'+e],g[k+'_'+e],atol=EPS,rtol=0)
        allrows.append(g);z={}
        for weight in ('species_weighted','class_balanced'):
            w=g.n_target/g.target_species if weight=='species_weighted' else 1/g.groupby('region').region.transform('size')
            assert np.allclose(w.groupby(g.region).sum(),1)
            cols=list(g.columns[10:]);v=g[cols].mul(w,axis=0).assign(region=g.region).groupby('region').sum();m=v.mean();q={}
            blocks=g[['region','block']].drop_duplicates().set_index('region').block
            for mode in MODES:
                dif=v['transfer_'+mode+'_utility']-v.transfer_none_utility
                loo=[float(dif.loc[blocks[blocks.ne(b)].index].mean()) for b in blocks.unique()]
                q[mode]={'correct':float(m['transfer_'+mode+'_correct']),'false':float(m['transfer_'+mode+'_false']),'utility':float(m['transfer_'+mode+'_utility']),'delta_vs_no_confirmation':float(dif.mean()),'positive_regions':int((dif>EPS).sum()),'block_delete_range':[min(loo),max(loo)],'strict_paired_bounds':[float(m['strict_'+mode+'_minus_none_lo']),float(m['strict_'+mode+'_minus_none_hi'])],'delta_vs_always':float(m['transfer_'+mode+'_utility']-m.both_utility),'delta_vs_best_fixed_same_confirmation':float(m['transfer_'+mode+'_utility']-max(m['hue_'+mode+'_utility'],m['tube_'+mode+'_utility']))}
            z[weight]={'always_utility':float(m.both_utility),'modes':q,'best_fixed_utility_including_abstain':max(0.,float(m.both_utility),*(float(m[f'{c}_{k}_utility']) for c in ('hue','tube') for k in MODES))}
        results[f'{eh}:{et}:{rho}']=z
        print('STAGE155_RESULT',eh,et,rho,json.dumps(z,allow_nan=False),flush=True)
    # Independent local execution anchors, not fitted or selected thresholds.
    anchors={'0.0:0.0:0.0':-.021082412694780242,'0.05:0.05:0.0':.17281479288348417,'0.1:0.1:0.0':.3040525416359182,'0.2:0.2:0.0':.4381345899941762,'0.05:0.2:0.0':.30276643832256667,'0.2:0.05:0.0':.2986216542020486,'0.1:0.1:0.5':.1553609264642546,'0.1:0.1:1.0':.003823161259159356,'0.2:0.2:0.5':.22374686066944266,'0.2:0.2:1.0':.012063176747798016}
    for k,v in anchors.items():assert abs(results[k]['species_weighted']['modes']['both']['delta_vs_no_confirmation']-v)<EPS
    out.mkdir(parents=True,exist_ok=True);pd.concat(allrows,ignore_index=True).to_csv(out/'stage155_types.csv',index=False)
    (out/'stage155.json').write_text(json.dumps({'regions':81,'type_rows':1225,'target_incidences':5110,'budget':B,'prior_holdout_excluded_by_parent':True,'strict_bounds_not_ci':True,'repeat_error_correlation_hypothetical':True,'actual_cognition_unmeasured':True,'results':results},indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);a=p.parse_args();run(a.archives,a.outdir)
