#!/usr/bin/env python3
"""Exact count-spectrum-preserving local switches on frozen target cells."""
import argparse, collections, functools, hashlib, itertools, json, zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
SHA='96628f4dce6ecdfae6005a613d6cf4f88b160f24775e174cb5248cb6d9326bde'
EPS=1e-12
@functools.lru_cache(None)
def screen(n,a,j,b=20):
    assert 0<=j<=a<=n
    if j==0 or b<2:return 0.
    k=np.arange(min(n-j,b-2)+1);s=np.ones(len(k))
    for i in range(1,len(k)):s[i]=s[i-1]*(n-j-i+1)/(n-i+1)
    return float((s*j/(n-k))@hypergeom.cdf(b-2-k,n-j,a-j,k)) if n>j else 1.
@functools.lru_cache(None)
def score(n,a,c,j):
    h=screen(n,a,j);t=screen(n,c,j);both=float(1-hypergeom.pmf(0,n,j,min(n,10)))
    return np.array([abs(h-t)/2,max(h,t),both,float(j>0)])
KEYS=['headroom','oracle','always_both','joint_ceiling']

def switches(d):
    rows=[];aud=[]
    for region,g in d.groupby('region',sort=True):
        n=int(g.N_c.iloc[0]);assert g.N_c.nunique()==1
        h=g.groupby('hue').hue_count_c.agg(set);c=g.groupby('tube').tube_count_c.agg(set);assert all(len(x)==1 for x in h) and all(len(x)==1 for x in c)
        z={(int(x.hue),int(x.tube)):x for x in g.itertuples()};den=int(g.n_target.sum());cnt=len(g)
        possible=0
        for hs in itertools.combinations(sorted(h.index),2):
          for ts in itertools.combinations(sorted(c.index),2):
            ks=list(itertools.product(hs,ts))
            if not all(k in z for k in ks):continue
            x=[z[k] for k in ks];j=np.array([r.joint_count_c for r in x],int);a=np.array([r.hue_count_c for r in x],int);b=np.array([r.tube_count_c for r in x],int);v=np.array([r.n_target for r in x],int)
            direction=np.array([1,-1,-1,1]);lo=max(-j[0],-j[3],j[1]-min(a[1],b[1]),j[2]-min(a[2],b[2]));hi=min(j[1],j[2],min(a[0],b[0])-j[0],min(a[3],b[3])-j[3]);possible+=1
            old=np.stack([score(n,int(A),int(B),int(J)) for A,B,J in zip(a,b,j)])
            for k in range(int(lo),int(hi)+1):
                if not k:continue
                jj=j+k*direction
                if sorted(jj)!=sorted(j):continue
                assert np.array_equal(j.reshape(2,2).sum(0),jj.reshape(2,2).sum(0)) and np.array_equal(j.reshape(2,2).sum(1),jj.reshape(2,2).sum(1))
                assert np.all(jj>=np.maximum(0,a+b-n)) and np.all(jj<=np.minimum(a,b))
                same=all(v[j==u].sum()==v[jj==u].sum() for u in set(j))
                new=np.stack([score(n,int(A),int(B),int(J)) for A,B,J in zip(a,b,jj)])
                delta=new-old
                r=dict(region=region,block=g.block.iloc[0],h0=hs[0],h1=hs[1],t0=ts[0],t1=ts[1],shift=k,strict_species_weighted_spectrum=bool(same),before='|'.join(map(str,j)),after='|'.join(map(str,jj)))
                for mode,w in [('class',np.ones(4)/cnt),('species',v/den)]:
                    for label,value in zip(KEYS,w@delta):r[mode+'_'+label]=float(value)
                assert abs(r['class_always_both'])<EPS and abs(r['class_joint_ceiling'])<EPS
                if same:assert abs(r['species_always_both'])<EPS and abs(r['species_joint_ceiling'])<EPS
                rows.append(r)
        aud.append(dict(region=region,block=g.block.iloc[0],complete_target_rectangles=possible))
    return pd.DataFrame(rows),pd.DataFrame(aud)

def summarize(m,a,mode,strict):
    x=m[m.strict_species_weighted_spectrum] if strict else m
    if x.empty:return dict(switches=0,regions=0)
    col=mode+'_headroom';z=x.groupby('region')[col].agg(['mean','min','max']);z['mean_abs']=x.assign(abs_gain=x[col].abs()).groupby('region').abs_gain.mean()
    z['nonzero_fraction']=x.assign(nonzero=x[col].abs()>EPS).groupby('region').nonzero.mean()
    return dict(switches=len(x),regions=len(z),blocks=x.block.nunique(),nonzero_switches=int((x[col].abs()>EPS).sum()),regions_nonzero=int((z.mean_abs>EPS).sum()),positive_switches=int((x[col]>EPS).sum()),negative_switches=int((x[col]<-EPS).sum()),equal_eligible_region_mean_signed=float(z['mean'].mean()),equal_eligible_region_mean_absolute=float(z.mean_abs.mean()),equal_all_81_region_mean_absolute=float(z.mean_abs.sum()/len(a)),equal_eligible_region_mean_nonzero_fraction=float(z.nonzero_fraction.mean()),max_abs_regional_change=float(x[col].abs().max()),mean_region_min=float(z['min'].mean()),mean_region_max=float(z['max'].mean()),max_abs_oracle_change=float(x[mode+'_oracle'].abs().max()),max_abs_always_both_change=float(x[mode+'_always_both'].abs().max()),max_abs_joint_ceiling_change=float(x[mode+'_joint_ceiling'].abs().max()))

def run(src,out):
    assert hashlib.sha256(src.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(src) as z:d=pd.read_csv(z.open('stage153_genus_predictions.csv'))
    assert len(d)==1225 and d.region.nunique()==81 and d.n_target.sum()==5110
    for x in d.itertuples():
        v=score(int(x.N_c),int(x.hue_count_c),int(x.tube_count_c),int(x.joint_count_c));assert np.allclose(v,[abs(x.hue_first_c-x.tube_first_c)/2,x.oracle_fixed_order_c,x.all_two_c,x.structural_ceiling_c],atol=EPS,rtol=0)
    m,a=switches(d);out.mkdir(parents=True,exist_ok=True);m.to_csv(out/'switches.csv',index=False);a.to_csv(out/'coverage.csv',index=False)
    r={'source_sha256':SHA,'regions':len(a),'complete_target_rectangles':int(a.complete_target_rectangles.sum()),'regions_with_rectangles':int((a.complete_target_rectangles>0).sum()),'results':{'class_all':summarize(m,a,'class',False),'species_all':summarize(m,a,'species',False),'species_strict':summarize(m,a,'species',True),'class_strict':summarize(m,a,'class',True)},'local_switch_not_uniform_fixed_margin_spectrum_null':True,'counterfactual_not_evolutionary_test':True,'only_four_cells_all_observed_target_types':True,'joint_count_spectrum_and_both_marginals_fixed':True,'joint_spectrum_preserves_richness_entropy_simpson_not_all_FD_metrics':True}
    (out/'results.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');return r
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();print(json.dumps(run(a.source,a.out),indent=2,allow_nan=False))
