#!/usr/bin/env python3
"""Stage153 equal-budget order allocation, frozen score ledger, no refitting."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
SHA='96628f4dce6ecdfae6005a613d6cf4f88b160f24775e174cb5248cb6d9326bde'
EPS=1e-12

def analyze(d,mode,known_order=False):
    rows=[];parts=[]
    for r,g in d.groupby('region',sort=True):
        g=g.copy(); v=g.n_target.to_numpy(float) if mode=='species' else np.ones(len(g)); v/=v.sum()
        H=g.hue_first_c.to_numpy(); T=g.tube_first_c.to_numpy(); S=g.transfer_order.to_numpy(); D=H-T
        j=g.joint_count_c.to_numpy(); a=abs(D)>EPS; mass=float(v@a)
        assert np.max(abs(np.maximum(H,T)-g.oracle_fixed_order_c))<EPS
        assert np.max(abs(D[j==0]),initial=0)<EPS
        if known_order:
            w=g.transfer_hue_weight.to_numpy();assert np.max(abs(T+w*D-S))<EPS
        else:
            w=np.zeros(len(g));w[a]=np.rint(2*(S[a]-T[a])/D[a])/2
            assert np.isin(w[a],[0,.5,1]).all() and np.max(abs(T+w*D-S))<EPS
        q=float(v[a]@w[a]/mass) if mass>0 else .5
        R=T.copy();R[a]+=q*D[a];R[~a]=S[~a]
        cov=float(v@(S-R)); oracle=float(v@np.maximum(H,T)); h=float(v@H);t=float(v@T);s=float(v@S)
        local=max(h,t)
        active_oracle=float(v@(np.maximum(H,T)-R)); assert abs(oracle-s-(active_oracle-cov))<EPS
        qlo=q*mass;qhi=qlo+1-mass
        if known_order:qlo=qhi=float(v@w)
        f1=float(v@(T+qlo*D));f2=float(v@(T+qhi*D))
        whole_lo=s-max(f1,f2);whole_hi=s-min(f1,f2)
        assert whole_lo<=whole_hi+EPS
        row=dict(region=r,block=g.block.iloc[0],H=h,T=t,always_both=float(v@g.all_two_c),transfer=s,oracle=oracle,local_fixed=local,active_matched_random=float(v@R),target_allocation_gain=cov,transfer_minus_local_fixed=s-local,active_mass=mass,no_joint_mass=float(v@(j==0)),joint_no_order_difference_mass=float(v@((j>0)&~a)),active_hue_usage=q,full_matched_gain_lower=whole_lo,full_matched_gain_upper=whole_hi,oracle_regret=oracle-s,oracle_minus_active_random=active_oracle)
        rows.append(row)
        for label,mask in [('zero',j==0),('one',j==1),('two_plus',j>=2)]:
            parts.append(dict(region=r,category=label,mass=float(v@mask),allocation_gain=float(v@((S-R)*mask)),oracle_regret=float(v@((np.maximum(H,T)-S)*mask)),gain_vs_global_hue=float(v@((S-H)*mask)),gain_vs_global_tube=float(v@((S-T)*mask))))
    R=pd.DataFrame(rows);P=pd.DataFrame(parts);n=len(R);assert n==81
    cols=[c for c in R if c not in ('region','block')];m=R[cols].mean();best='H' if m['H']>=m['T'] else 'T';
    m['global_fixed']=max(m['H'],m['T']);m['transfer_minus_global_fixed']=m.transfer-m.global_fixed;m['local_fixed_minus_global_fixed']=m.local_fixed-m.global_fixed
    assert abs(m.transfer_minus_global_fixed-m.local_fixed_minus_global_fixed-m.transfer_minus_local_fixed)<EPS
    assert abs(m.transfer-m.active_matched_random-m.target_allocation_gain)<EPS
    loo=[R[R.block.ne(k)].target_allocation_gain.mean() for k in R.block.unique()]
    loo2=[R[R.block.ne(k)].transfer_minus_local_fixed.mean() for k in R.block.unique()]
    cats=P.groupby('category').mean(numeric_only=True);assert abs(cats.mass.sum()-1)<EPS and abs(cats.allocation_gain.sum()-m.target_allocation_gain)<EPS
    return dict(regions=n,blocks=int(R.block.nunique()),means=m.to_dict(),best_global_fixed=best,positive_allocation_regions=int((R.target_allocation_gain>EPS).sum()),negative_allocation_regions=int((R.target_allocation_gain< -EPS).sum()),positive_vs_local_fixed=int((R.transfer_minus_local_fixed>EPS).sum()),negative_vs_local_fixed=int((R.transfer_minus_local_fixed< -EPS).sum()),zero_active_regions=int((R.active_mass<EPS).sum()),delete_block_allocation_range=[float(min(loo)),float(max(loo))],delete_block_vs_local_fixed_range=[float(min(loo2)),float(max(loo2))],joint_count_contributions=cats.to_dict('index')),R

def run(source,out):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(source) as z:
        d=pd.read_csv(z.open('stage153_genus_predictions.csv')); ledger=pd.read_csv(z.open('stage153_predictions.csv'))
    assert len(d)==1225 and d.n_target.sum()==5110 and d.region.nunique()==81 and d.block.nunique()==8
    k=['region','hue','tube'];assert not d.duplicated(k).any()
    res={};allrows=[]
    for mode,expect in [('species',.6286042833159797),('class',.4658652223711956)]:
        v,r=analyze(d,mode);assert abs(v['means']['transfer']-expect)<EPS;res['genus_disjoint_'+mode]=v;allrows.append(r.assign(mode=mode,scope='genus_disjoint'))
        q=ledger[ledger.scope.eq('(30, 60)')&ledger['mode'].eq('species_weighted' if mode=='species' else 'class_balanced')][k+['transfer_order','transfer_hue_weight']]
        x=d.drop(columns='transfer_order').merge(q,on=k,validate='1:1');assert len(x)==len(d)
        v,r=analyze(x,mode,True);assert abs(v['means']['transfer']-(.630988284650392 if mode=='species' else .46658817693815563))<EPS;res['geographic_only_'+mode]=v;allrows.append(r.assign(mode=mode,scope='geographic_only'))
    out.mkdir(parents=True,exist_ok=True);pd.concat(allrows).to_csv(out/'regional_decomposition.csv',index=False)
    result={'source_sha256':SHA,'results':res,'conditional_randomization_expected_value_not_biological_null':True,'genus_disjoint_inactive_order_unknown_full_usage_bounded':True,'target_known_before_order_choice':True,'not_actual_animal_behavior_or_costs':True,'no_new_tuning':True}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();print(json.dumps(run(a.source,a.out),indent=2,allow_nan=False))
