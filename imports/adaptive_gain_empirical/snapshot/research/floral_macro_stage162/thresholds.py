#!/usr/bin/env python3
"""Control-rank threshold retention and held-out score prediction.
A score quantile is not a calibrated floral competence or visitation threshold.
"""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage160'))
from stress_tail import acquire,table,metrics,CONTEXT,ARM,MISSING,PIN,README_PIN
PINS={15823589589:'81b93ad798166140d02e6662510b774897c29cf9e4a39ef39a70485e9f9e8c4e',15826416919:'0e24a466c62c2b96784319df008bce9d1fcef68677606ba9ee61b7adf24d7da0'}
Q=np.array([.1,.25,.5,.75,.9]);EPS=1e-12;REPS=100;SEED=20261204
def read(root,id,member):
    p=root/f'github-actions-artifact-{id}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==PINS[id]
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member),dtype={k:str for k in CONTEXT+ARM})
def study(d,cols):
    return d.groupby(CONTEXT)[cols].mean().groupby(level='study_code').mean()
def audit(root):
    d=read(root,15823589589,'stage160_arms.csv');q=read(root,15826416919,'stage161_arms.csv')
    assert len(d)==len(q)==66 and d.study_code.nunique()==21
    x=d.merge(q,on=CONTEXT+ARM,validate='1:1');assert len(x)==66 and np.allclose(x.upper,x.observed_upper,atol=EPS,rtol=0)
    d['loss_at_q25']=(d.lower-.25)/.75;d['loss_at_q75']=(.25-d.upper)/.25;d['loss_high_minus_low']=d.loss_at_q75-d.loss_at_q25
    d['upper_from_lower']=.25*(1-d.loss_at_q25);d['upper_minus_pred']=d.upper-d.upper_from_lower
    d['win_residual']=d.probability_treated_below_control-(.5+.5*d.loss_at_q25)
    cols=['lower','upper','loss_at_q25','loss_at_q75','loss_high_minus_low','upper_from_lower','upper_minus_pred','win_residual']
    s=study(d,cols);s['upper_other_study_mean']=(s.upper.sum()-s.upper)/(len(s)-1)
    for label,v in [('proportional','upper_from_lower'),('no_change',None),('other_study_mean','upper_other_study_mean')]:
        e=s.upper-(s[v] if v else .25);s[label+'_abs_error']=abs(e);s[label+'_squared_error']=e*e
    loo=(s.sum()-s)/(len(s)-1)
    z={'arms':len(d),'studies':len(s),'contexts':len(d.groupby(CONTEXT)),'means':s.mean().to_dict(),
       'loss_difference_leave_study_range':[float(loo.loss_high_minus_low.min()),float(loo.loss_high_minus_low.max())],
       'absolute_study_loss_difference_mean':float(s.loss_high_minus_low.abs().mean()),
       'study_loss_correlation':float(s[['loss_at_q25','loss_at_q75']].corr().iloc[0,1]),
       'loss_difference_positive_studies':int((s.loss_high_minus_low>EPS).sum()),'loss_difference_negative_studies':int((s.loss_high_minus_low<-EPS).sum()),
       'negative_low_loss_arms':int((d.loss_at_q25<0).sum()),'negative_high_loss_arms':int((d.loss_at_q75<0).sum()),
       'positive_abs_error_gain_vs_other_study_mean':int((s.proportional_abs_error<s.other_study_mean_abs_error).sum()),
       'arm_equal_mae':float(d.upper_minus_pred.abs().mean()),'not_independent_prediction':True}
    assert abs(z['means']['loss_at_q25']-.2263568065848775)<EPS and abs(z['means']['loss_at_q75']-.22436816586759636)<EPS
    assert abs(z['absolute_study_loss_difference_mean']-.2335273935233365)<EPS
    return z,s,d
def survival(x,c):
    c=np.sort(np.asarray(c,float));x=np.asarray(x,float)
    assert len(c)>0 and len(x)>0 and np.isfinite(c).all() and np.isfinite(x).all()
    lo=np.searchsorted(c,x,side='left')/len(c);hi=np.searchsorted(c,x,side='right')/len(c)
    width=hi-lo;delta=Q[None,:]-lo[:,None];gap=np.where(delta>EPS,1.,np.where(delta<-EPS,0.,.5))
    z=np.where(width[:,None]>0,np.clip(delta/np.where(width[:,None]>0,width[:,None],1),0,1),gap)
    v=1-z.mean(0);assert (np.diff(v)<=EPS).all()
    return v
def fold(ca,ta,ce,te):
    a=survival(ta,ca);b=survival(te,ca);c=survival(ce,ca)
    assert np.allclose(survival(ca,ca),1-Q,atol=EPS,rtol=0)
    raw=2*a[2]*(1-Q);pred=np.clip(raw,0,1)
    return a,b,c,pred,raw
def split(nc,groups,rng):
    uc=sorted({x for g in groups for x in g});n=len(uc);c=rng.permutation(nc);ids=np.asarray(uc,dtype=object)
    for _ in range(1000):
        train=set(rng.permutation(ids)[:n//2]);k=[sum(x in train for x in g) for g in groups]
        if all(2<=i<=len(g)-2 for i,g in zip(k,groups)):return c[:nc//2],c[nc//2:],train
    raise AssertionError('no ID split support')
def self_test():
    for c in [np.array([0,0,1,1,1,2]),np.ones(5),np.arange(10)]:
        assert np.allclose(survival(c,c),1-Q,atol=EPS,rtol=0)
    ca=np.arange(100.);ta=np.r_[ca,-np.ones(100)];a,b,c,p,raw=fold(ca,ta,ca,ta)
    assert np.allclose(a,.5*(1-Q),atol=EPS,rtol=0) and np.allclose(p,a,atol=EPS,rtol=0)
    groups=[list('abcdefghij'),list('abcdefklmn')];rng=np.random.default_rng(SEED)
    for i in range(100):
        a,b,t=split(10,groups,rng)
        assert len(set(a)&set(b))==0 and len(a)+len(b)==10 and all(2<=sum(v in t for v in g)<=len(g)-2 for g in groups)
    # Test treatment outcomes never enter either calibration predictor.
    a,b,c,p,r=fold(ca,ta,ca,ta);aa,bb,cc,pp,rr=fold(ca,ta,ca,ta+100)
    assert np.array_equal(a,aa) and np.array_equal(p,pp) and not np.array_equal(b,bb)
    print('STAGE162_SELF_TEST_PASS',flush=True)
def original(old):
    receipt={};f=acquire('stress',receipt)
    assert hashlib.sha256(f['Raw_data.csv']).hexdigest()==PIN and hashlib.sha256(f['README.md']).hexdigest()==README_PIN
    d=table(f['Raw_data.csv']);assert len(d)==5738 and d.study_code.nunique()==23
    for k in CONTEXT+ARM+['treatment','bee_id']:d[k]=d[k].astype(str).str.strip()
    d['treatment']=d.treatment.str.casefold();score=d.score.astype(str).str.strip();miss=score.str.casefold().isin(MISSING)
    d['value']=pd.to_numeric(score.where(~miss),errors='coerce')
    assert int(d.value.notna().sum())==5618 and (d.value.notna()|miss).all()
    full=[];cvrows=[];rng=np.random.default_rng(SEED)
    for key,oo in old.groupby(CONTEXT,sort=True):
        g=d[np.logical_and.reduce([d[k].eq(v) for k,v in zip(CONTEXT,key)])]
        c=g[g.treatment.eq('control')].dropna(subset=['value'])
        assert c.treatment_id.nunique()==1 and c.bee_id.is_unique
        ca=c.value.to_numpy(float);arms=[];meta=[]
        for _,o in oo.iterrows():
            t=g[g.treatment.eq('stressed')&np.logical_and.reduce([g[k].eq(o[k]) for k in ARM])].dropna(subset=['value'])
            assert t.bee_id.is_unique and not set(c.bee_id)&set(t.bee_id)
            ta=t.value.to_numpy(float);z=metrics(ca,ta)
            assert (len(ca),len(ta))==(o.control_n,o.treated_n)
            for k in ('lower','upper','middle','upper_location_scale','lower_location_scale','control_mean','treated_mean','control_sd','treated_sd'):
                assert abs(z[k]-o[k])<=1e-10*(1+abs(z[k]))
            s=survival(ta,ca);assert abs(s[1]-(1-o.lower))<EPS and abs(s[3]-o.upper)<EPS
            p=np.clip(2*s[2]*(1-Q),0,1);m={k:o[k] for k in CONTEXT+ARM};meta.append(m)
            for j,q in enumerate(Q):
                full.append({**m,'threshold':float(q),'observed_survival':float(s[j]),'control_survival':float(1-q),'relative_loss':float(1-s[j]/(1-q)),
                    'median_anchor_prediction':float(p[j]),'observed_minus_median_prediction':float(s[j]-p[j])})
            arms.append(t)
        # All arms sharing a control receive the same fold. The same source
        # bee ID, if reused across stressed arms of this context, stays in
        # one side; no arbitrary independence assumption across arms.
        groups=[t.bee_id.tolist() for t in arms]
        sums=np.zeros((len(arms),len(Q),10));sizes=np.zeros((len(arms),2))
        for i in range(REPS):
            c0,c1,ids=split(len(ca),groups,rng)
            for a,t in enumerate(arms):
                sel=t.bee_id.isin(ids).to_numpy();tv=t.value.to_numpy(float)
                for cc,ce,tt,te in [(ca[c0],ca[c1],tv[sel],tv[~sel]),(ca[c1],ca[c0],tv[~sel],tv[sel])]:
                    train,test,control,pred,raw=fold(cc,tt,ce,te)
                    base=1-Q
                    sums[a]+=np.stack([test,control,pred,train,abs(pred-test),abs(train-test),abs(base-test),(pred-test)**2,(train-test)**2,(raw>1+EPS).astype(float)],axis=1)
                    sizes[a]+=[len(tt),len(te)]
        cols=['heldout_treated','heldout_control','proportional_prediction','direct_prediction','proportional_mae','direct_mae','no_change_mae','proportional_mse','direct_mse','clipped_fraction']
        for a,m in enumerate(meta):
            for j,q in enumerate(Q):
                row=dict(zip(cols,(sums[a,j]/(2*REPS)).tolist()))
                row['mae_gain_vs_direct']=row['direct_mae']-row['proportional_mae']
                row['mse_gain_vs_direct']=row['direct_mse']-row['proportional_mse']
                cvrows.append({**m,'threshold':float(q),'mean_train_treated_n':float(sizes[a,0]/(2*REPS)),'mean_test_treated_n':float(sizes[a,1]/(2*REPS)),**row})
    a=pd.DataFrame(full);b=pd.DataFrame(cvrows);assert len(a)==len(b)==66*len(Q)
    def summarize(d,keys):
        out={}
        for q,g in d.groupby('threshold'):
            s=study(g,keys);assert len(s)==21
            loo=(s.sum()-s)/(len(s)-1)
            out[str(q)]={'studies':len(s),'arms':len(g),'means':s.mean().to_dict(),'leave_study_ranges':{k:[float(loo[k].min()),float(loo[k].max())] for k in keys},
                'positive_mae_gain_studies':int((s.mae_gain_vs_direct>EPS).sum()) if 'mae_gain_vs_direct' in s else None}
        return out
    return {'source_receipt':receipt,'full_curve':summarize(a,['observed_survival','relative_loss','median_anchor_prediction','observed_minus_median_prediction']),
       'split_validation':summarize(b,cols+['mae_gain_vs_direct','mse_gain_vs_direct']),
       'primary_threshold':.75,'anchor_threshold':.5,'splits_per_context':REPS,'both_split_directions':True,
       'calibration_control_used_for_heldout_rank':True,'heldout_control_not_used_in_prediction':True,'same_source_standardized_scores':True,
       'repeated_splits_not_independent_replicates':True,'no_external_study_validation':True},a,b
def main():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--mode',choices=['audit','source'],default='audit');p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    z,s,d=audit(a.archives);a.outdir.mkdir(parents=True,exist_ok=True);s.to_csv(a.outdir/'stage162_study_audit.csv')
    out={'audit':z,'fixed_original_66_arms':True,'thresholds_not_measured_floral_function':True,'no_individual_resilience_or_causal_claim':True}
    if a.mode=='source':
        v,x,y=original(d);out['source']=v;x.to_csv(a.outdir/'stage162_full_curve.csv',index=False);y.to_csv(a.outdir/'stage162_split_scores.csv',index=False)
    (a.outdir/f'stage162_{a.mode}.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
    print('STAGE162_RESULT',a.mode,json.dumps(out,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x)),flush=True)
if __name__=='__main__':main()
