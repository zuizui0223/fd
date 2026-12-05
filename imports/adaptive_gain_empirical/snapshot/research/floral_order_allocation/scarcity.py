#!/usr/bin/env python3
"""Fixed-marginal joint-count counterfactuals in Stage153 structural screening.
No refit; perfect binary checks, unit costs and known target. Exact finite permutation expectation.
"""
import argparse,functools,hashlib,itertools,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
SHA='96628f4dce6ecdfae6005a613d6cf4f88b160f24775e174cb5248cb6d9326bde'
EPS=1e-12; B=20
@functools.lru_cache(maxsize=None)
def screen(n,a,j,b=B):
    assert 0<=j<=a<=n
    if j==0 or b<2:return 0.
    k=np.arange(min(n-j,b-2)+1);surv=np.ones(len(k))
    for i in range(1,len(k)):surv[i]=surv[i-1]*(n-j-i+1)/(n-i+1)
    if j==n:return 1.
    return float((surv*j/(n-k))@hypergeom.cdf(b-2-k,n-j,a-j,k))
def exact(n,a,c):
    js=np.arange(max(0,a+c-n),min(a,c)+1,dtype=int)
    p=hypergeom.pmf(js,n,a,c);assert abs(p.sum()-1)<EPS
    h=np.array([screen(n,a,int(j)) for j in js]);t=np.array([screen(n,c,int(j)) for j in js])
    assert np.all(h>=t-EPS) if a<=c else np.all(t>=h-EPS)
    return js,p,h,t

def self_test():
    for n in range(1,7):
      for a in range(n+1):
       for c in range(n+1):
        js,p,h,t=exact(n,a,c)
        for j in js:
         q=[(1,1)]*j+[(1,0)]*(a-j)+[(0,1)]*(c-j)+[(0,0)]*(n-a-c+j)
         for first,m in [(0,a),(1,c)]:
          b=4; hits=[]
          for order in set(itertools.permutations(q)):
           cost=0;hit=False
           for y in order:
            cost+=1+int(y[first])
            if cost>b:break
            if all(y):hit=True;break
           hits.append(hit)
          assert abs(screen(n,m,int(j),b)-np.mean(hits))<EPS
    for n in range(1,7):
     for a in range(n+1):
      for c in range(n+1):
       js,p,_,_=exact(n,a,c);q=np.array([sum(i<a for i in s) for s in itertools.combinations(range(n),c)])
       assert np.allclose(p,[(q==j).mean() for j in js],atol=EPS,rtol=0)

def run(src,out):
    self_test();assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(src) as z:
        d=pd.read_csv(z.open('stage153_genus_predictions.csv'));l=pd.read_csv(z.open('stage153_predictions.csv'))
    assert len(d)==1225 and d.n_target.sum()==5110 and d.region.nunique()==81 and d.block.nunique()==8
    assert not d.duplicated(['region','hue','tube']).any()
    q=l[l.scope.eq('(30, 60)')&l['mode'].eq('species_weighted')][['region','hue','tube','transfer_hue_weight']]
    d=d.merge(q,on=['region','hue','tube'],validate='1:1');assert len(d)==1225
    rows=[]
    for x in d.itertuples(index=False):
        n,a,c,j=map(int,[x.N_c,x.hue_count_c,x.tube_count_c,x.joint_count_c]);js,p,h,t=exact(n,a,c);i=int(np.flatnonzero(js==j)[0]);D=h-t;G=abs(D)/2
        assert abs(h[i]-x.hue_first_c)<EPS and abs(t[i]-x.tube_first_c)<EPS
        oracle=G[i];null=float(p@G);w=x.transfer_hue_weight
        assert w in (0,.5,1)
        signed=(w-.5)*D
        r=dict(region=x.region,block=x.block,hue=x.hue,tube=x.tube,n_target=x.n_target,N=n,a=a,c=c,j=j,lo=int(js[0]),hi=int(js[-1]),imbalance=abs(a-c)/n,oracle_headroom=float(oracle),coupling_headroom=null,residual=float(oracle-null),geographic_policy_gain=float(signed[i]),geographic_coupling_gain=float(p@signed),maximum_feasible_headroom=float(G.max()),max_at_one=bool(1 in js and G[js==1][0]>=G.max()-EPS),max_at_two_plus=bool(np.any((js>=2)&(G>=G.max()-EPS))),nonzero_potential=bool(G.max()>EPS),one_two_feasible=bool(1 in js and 2 in js))
        r['G1']=float(G[js==1][0]) if 1 in js else np.nan;r['G2']=float(G[js==2][0]) if 2 in js else np.nan
        for label,mask in [('zero',js==0),('one',js==1),('two_plus',js>=2)]:
            r['mass_'+label]=float(p[mask].sum());r['headroom_'+label]=float(p[mask]@G[mask]);r['actual_mass_'+label]=float(mask[i]);r['actual_headroom_'+label]=float(G[i]*mask[i])
        rows.append(r)
    d=pd.DataFrame(rows);assert np.allclose(d[['mass_zero','mass_one','mass_two_plus']].sum(axis=1),1,atol=EPS,rtol=0)
    out.mkdir(parents=True,exist_ok=True);d.to_csv(out/'target_counterfactuals.csv',index=False)
    res={};rr=[]
    for mode in ('species','class'):
        x=d.copy();x['weight']=x.n_target if mode=='species' else 1.;x.weight/=x.groupby('region').weight.transform('sum')
        cols=['oracle_headroom','coupling_headroom','residual','geographic_policy_gain','geographic_coupling_gain','maximum_feasible_headroom']+[c for c in x if c.startswith(('mass_','headroom_','actual_mass_','actual_headroom_'))]
        r=x[cols].mul(x.weight,axis=0).assign(region=x.region).groupby('region').sum();r['block']=x.groupby('region').block.first()
        m=r[cols].mean();assert abs(m.oracle_headroom-m.coupling_headroom-m.residual)<EPS
        u=x[x.one_two_feasible&x.nonzero_potential].copy();assert len(u)>0
        u['delta']=u.G1-u.G2;u['weighted_delta']=u.weight*u.delta;u['positive_weight']=u.weight*(u.delta>EPS);u['negative_weight']=u.weight*(u.delta<-EPS)
        v=u.groupby('region').agg(mass=('weight','sum'),delta=('weighted_delta','sum'),positive=('positive_weight','sum'),negative=('negative_weight','sum'));v['conditional_delta']=v.delta/v.mass;v['conditional_positive']=v.positive/v.mass;v['conditional_negative']=v.negative/v.mass
        y=x[x.nonzero_potential].copy();peak=y.groupby('region').apply(lambda g:pd.Series({'mass':g.weight.sum(),'max_at_one':g.weight@g.max_at_one,'max_at_two_plus':g.weight@g.max_at_two_plus}),include_groups=False)
        for c in ('max_at_one','max_at_two_plus'):peak[c+'_conditional']=peak[c]/peak.mass
        res[mode]={'means':m.to_dict(),'regions':len(r),'blocks':r.block.nunique(),'positive_residual_regions':int((r.residual>EPS).sum()),'negative_residual_regions':int((r.residual<-EPS).sum()),'leave_block_residual_range':[float(min(r[r.block.ne(k)].residual.mean() for k in r.block.unique())),float(max(r[r.block.ne(k)].residual.mean() for k in r.block.unique()))],'one_to_two_fixed_margins':{'rows':len(u),'regions':len(v),'target_incidences':int(u.n_target.sum()),'unconditional_eligible_mass':float(u.weight.sum()/len(r)),'conditional_equal_region_mean_G1_minus_G2':float(v.conditional_delta.mean()),'conditional_positive_fraction':float(v.conditional_positive.mean()),'conditional_negative_fraction':float(v.conditional_negative.mean())},'peak':{'rows':len(y),'regions':len(peak),'unconditional_nonzero_potential_mass':float(y.weight.sum()/len(r)),'conditional_equal_region_fraction_max_at_one':float(peak.max_at_one_conditional.mean()),'conditional_equal_region_fraction_max_at_two_plus':float(peak.max_at_two_plus_conditional.mean())}}
        rr.append(r.reset_index().assign(mode=mode))
    pd.concat(rr).to_csv(out/'regional_counterfactuals.csv',index=False)
    outdata={'source_sha256':SHA,'n_rows':len(d),'target_incidences':int(d.n_target.sum()),'results':res,'null':'exact expectation of coherent within-roster hue/tube pairing with fixed regional marginals; not biological randomization test','headroom':'oracle target-specific order minus fair independent random first order; not prior matched-priority transfer gain','counterfactual_changes_joint_count_at_fixed_N_and_both_marginals':True,'no_causal_or_actual_cognitive_claim':True,'perfect_unit_cost_checks_known_target':True}
    (out/'results.json').write_text(json.dumps(outdata,indent=2,allow_nan=False)+'\n');return outdata
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();print(json.dumps(run(a.source,a.out),indent=2,allow_nan=False))
