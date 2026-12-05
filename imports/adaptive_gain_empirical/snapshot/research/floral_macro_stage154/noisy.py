"""Exact noisy first-acceptance model on frozen Stage153 ledger.
Independent symmetric binary errors, no learning, equal unit costs, random
unrevisited encounters; no actual sensory calibration or functional claim.
"""
import argparse, functools, hashlib, itertools, json, zipfile
from pathlib import Path
import numpy as np,pandas as pd
from numba import njit
ID=15802346670; SHA='96628f4dce6ecdfae6005a613d6cf4f88b160f24775e174cb5248cb6d9326bde'
B=20;EPS=1e-12
SCENARIOS=[(0.,0.),(.05,.05),(.1,.1),(.2,.2),(.05,.2),(.2,.05)]
@njit
def acceptance(cnt,eh,et,policy,budget):
    # 00, 10, 01, 11. Exact polynomial in prefix length and extra check count.
    n=cnt.sum();eh=float(eh);et=float(et)
    ph=np.array([eh,1-eh,eh,1-eh]);pt=np.array([et,et,1-et,1-et]);pa=ph*pt
    if policy==0:
        f1=np.zeros(4);f2=1-pa
    elif policy==1:
        f1=1-ph;f2=ph*(1-pt)
    else:
        f1=1-pt;f2=pt*(1-ph)
    L=budget-2;K=min(n-1,L);out=np.zeros(4)
    if L<0:return out
    den=np.ones(K+1)
    for k in range(1,K+1):den[k]=den[k-1]*(n-k)/k
    for target in range(4):
        if cnt[target]==0 or pa[target]==0:continue
        v=np.zeros((K+1,L+1));v[0,0]=1.;seen=0
        for t in range(4):
            for _ in range(cnt[t]-int(t==target)):
                seen+=1
                for k in range(min(K,seen),0,-1):
                    for l in range(min(k,L-k)+1):
                        v[k,l]+=f1[t]*v[k-1,l]
                        if l>0:v[k,l]+=f2[t]*v[k-1,l-1]
        s=0.
        for k in range(K+1):
            s+=v[k,:min(k,L-k)+1].sum()/den[k]
        out[target]=cnt[target]/n*pa[target]*s
    return out

def brute(cnt,eh,et,policy,b):
    # Independent enumeration of true-class permutations and error paths.
    c=list(itertools.chain.from_iterable([i]*v for i,v in enumerate(cnt)))
    ph=[eh,1-eh,eh,1-eh];pt=[et,et,1-et,1-et];pa=np.array(ph)*pt
    vals=[]
    for perm in set(itertools.permutations(c)):
        mass={b:1.};z=np.zeros(4)
        for t in perm:
            new={};p1=0 if policy==0 else (1-ph[t] if policy==1 else 1-pt[t]);p2=1-pa[t]-p1
            for k,w in mass.items():
                if k<2:continue
                z[t]+=w*pa[t]
                for cost,p in [(1,p1),(2,p2)]:
                    if k>=cost:new[k-cost]=new.get(k-cost,0)+w*p
            mass=new
        vals.append(z)
    return np.mean(vals,0)

def self_test():
    for c in [(1,1,1,1),(2,0,1,0),(0,0,0,3),(3,1,1,2)]:
        for eh,et in [(0,0),(.1,.2)]:
            for p in range(3):
                for b in [2,3,5,8]:
                    assert np.allclose(acceptance(np.array(c),eh,et,p,b),brute(c,eh,et,p,b),atol=EPS,rtol=0)
    print('STAGE154_SELF_TEST_PASS',flush=True)

@functools.lru_cache(maxsize=200000)
def score(n,a,t,j,eh,et,p):
    c=np.array([n-a-t+j,a-j,t-j,j],dtype=np.int64);assert (c>=0).all()
    v=acceptance(c,eh,et,p,B);assert (v>=-EPS).all() and v.sum()<=1+EPS
    return np.array([v[3],v[:3].sum(),1-v.sum()])

def run(root,out):
    self_test();p=root/f'github-actions-artifact-{ID}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open('stage153_genus_predictions.csv'))
        a=pd.read_csv(z.open('stage153_predictions.csv'))
    assert len(d)==1225 and d.region.nunique()==81 and d.n_target.sum()==5110
    a=a[a.scope.eq('(30, 60)')&a['mode'].eq('species_weighted')][['region','hue','tube','transfer_hue_weight','transfer_order']].rename(columns={'transfer_order':'unfiltered_replay'})
    d=d.merge(a,on=['region','hue','tube'],validate='1:1')
    assert np.allclose(d.unfiltered_replay,d.transfer_hue_weight*d.hue_first_c+(1-d.transfer_hue_weight)*d.tube_first_c,atol=EPS,rtol=0)
    # Strict genus-disjoint parent exported scores but not the chosen order.
    # Retain every compatible weight, including ties; no arbitrary imputation.
    opts=np.array([0.,.5,1.]);v=d.hue_first_c.to_numpy()[:,None]*opts+d.tube_first_c.to_numpy()[:,None]*(1-opts)
    possible=abs(v-d.transfer_order.to_numpy()[:,None])<=EPS;assert possible.any(1).all()
    rows=[]
    for i,x in enumerate(d.itertuples()):
        for eh,et in SCENARIOS:
            n,A,T,J=map(int,(x.N_c,x.hue_count_c,x.tube_count_c,x.joint_count_c));v=np.stack([score(n,A,T,J,eh,et,k) for k in range(3)])
            if eh==et==0:
                assert np.allclose(v[:,0],[x.all_two_c,x.hue_first_c,x.tube_first_c],atol=EPS,rtol=0) and np.allclose(v[:,1],0,atol=EPS,rtol=0)
            w=x.transfer_hue_weight;unf=w*v[1]+(1-w)*v[2];q=opts[possible[i]][:,None]*v[1]+(1-opts[possible[i]][:,None])*v[2]
            m={'region':x.region,'hue':x.hue,'tube':x.tube,'n_target':x.n_target,'target_species':x.target_species,'block':x.block,'eh':eh,'et':et,'joint_absent':int(J==0),'strict_ambiguous_order':int(len(q)>1)}
            for key,t in [('both',v[0]),('hue',v[1]),('tube',v[2]),('transfer',unf)]:
                m.update({key+'_correct':t[0],key+'_false':t[1],key+'_none':t[2],key+'_utility':t[0]-t[1]})
            for key,t in [('correct',q[:,0]),('false',q[:,1]),('utility',q[:,0]-q[:,1])]:
                m['strict_'+key+'_lo']=t.min();m['strict_'+key+'_hi']=t.max()
            for key in ('both','hue','tube','transfer'):m[key+'_false_absent']=m[key+'_false']*m['joint_absent']
            rows.append(m)
    df=pd.DataFrame(rows);out.mkdir(parents=True,exist_ok=True);df.to_csv(out/'stage154_noisy_types.csv',index=False)
    cols=list(df.columns[10:]);res={}
    for (eh,et),g in df.groupby(['eh','et'],sort=False):
        z={}
        for mode in ('species_weighted','class_balanced'):
            w=g.n_target/g.target_species if mode=='species_weighted' else 1/g.groupby('region').region.transform('size')
            a=g[cols].mul(w,axis=0).assign(region=g.region).groupby('region').sum();m=a.mean()
            gain=a.transfer_utility-a.both_utility;err=a.transfer_false-a.both_false
            blocks=g[['region','block']].drop_duplicates().set_index('region').block
            loo=[float(gain.loc[blocks[blocks.ne(k)].index].mean()) for k in blocks.unique()]
            z[mode]={'means':m.to_dict(),'transfer_correct_gain':float(m.transfer_correct-m.both_correct),'transfer_false_gain':float(err.mean()),'transfer_utility_gain':float(gain.mean()),'transfer_minus_best_fixed_utility':float(m.transfer_utility-max(m.hue_utility,m.tube_utility)),'strict_utility_gain_bounds':[float(m.strict_utility_lo-m.both_utility),float(m.strict_utility_hi-m.both_utility)],'positive_utility_regions':int((gain>EPS).sum()),'leave_block_utility_gain_range':[min(loo),max(loo)],'break_even_false_penalty':float((m.transfer_correct-m.both_correct)/err.mean()) if err.mean()>EPS else None}
        res[f'{eh}:{et}']=z
    assert abs(res['0.0:0.0']['species_weighted']['means']['strict_correct_lo']-.6286042833159797)<EPS
    summary={'regions':81,'type_rows':1225,'target_incidences':5110,'budget':B,'strict_ambiguous_rows':int((possible.sum(1)>1).sum()),'strict_ambiguous_joint_absent_rows':int(((possible.sum(1)>1)&d.joint_count_c.eq(0)).sum()),'bounds_not_confidence_intervals':True,'hypothetical_independent_errors':True,'utility_false_penalty_one_not_measured':True,'no_actual_cognition_or_fitness_claim':True,'results':res}
    assert summary['strict_ambiguous_rows']==571 and summary['strict_ambiguous_joint_absent_rows']==542
    # Independently executed source-backed anchors. Tolerance is rounding of
    # printed local figures, not threshold for selecting any scenario.
    anchors={'0.0:0.0':.106854,'0.05:0.05':.034444,'0.1:0.1':-.012136,'0.2:0.2':-.054475,'0.05:0.2':-.015350,'0.2:0.05':-.022373}
    for k,v in anchors.items():assert abs(res[k]['species_weighted']['transfer_utility_gain']-v)<1e-6
    (out/'stage154.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print('STAGE154_RESULT',json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);a=p.parse_args();run(a.archives,a.outdir)
