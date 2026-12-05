#!/usr/bin/env python3
"""Score-support-preserving moment diagnostics for the fixed Stage160 cohort.
No new arm selection, causal resilience inference, or sensory calibration."""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import linprog,minimize
from scipy.special import logsumexp
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage160'))
from stress_tail import acquire,table,metrics,below,tail,CONTEXT,ARM,MISSING,PIN,README_PIN
ID=15823589589;SHA='81b93ad798166140d02e6662510b774897c29cf9e4a39ef39a70485e9f9e8c4e'
EPS=1e-12;TOL=1e-7

def mean_study(d,cols):
    return d.groupby(CONTEXT,dropna=False)[cols].mean().groupby(level='study_code').mean()

def audit(d):
    z={}
    for label,x in [('all',d),('nonzero_upper_affine',d[d.upper_location_scale>EPS]),('zero_upper_affine',d[d.upper_location_scale<=EPS]),('negative_mean_change',d[d.mean_change_control_sd<0]),('nonzero_upper_affine_negative_mean',d[(d.upper_location_scale>EPS)&(d.mean_change_control_sd<0)])]:
        cols=['lower','upper','upper_shift','upper_location_scale','upper_shape_residual','lower_shape_residual']
        s=mean_study(x,cols);loo=(s.sum()-s)/(len(s)-1)
        z[label]={'arms':len(x),'studies':len(s),'means':s.mean().to_dict(),'positive_upper_residual_studies':int((s.upper_shape_residual>EPS).sum()),'leave_study_upper_residual_range':[float(loo.upper_shape_residual.min()),float(loo.upper_shape_residual.max())]}
    assert (z['all']['arms'],z['all']['studies'],z['nonzero_upper_affine']['arms'],z['nonzero_upper_affine']['studies'])==(66,21,38,15)
    assert abs(z['all']['means']['upper_shape_residual']-.06411014229984209)<EPS
    assert abs(z['nonzero_upper_affine']['means']['upper_shape_residual']-.025988232)<1e-8
    return z

def setup(s,mu,sd):
    s=np.asarray(s,float);assert len(s)>1 and np.all(np.diff(s)>0)
    center=s.mean();scale=s.std();z=(s-center)/scale
    F=np.array([z,z*z]).T;target=np.array([(mu-center)/scale,((mu-center)/scale)**2+(sd/scale)**2])
    A=np.vstack([np.ones(len(s)),F.T]);b=np.r_[1.,target]
    return F,target,A,b

def support_reference(s,prior,mu,sd,c):
    F,target,A,b=setup(s,mu,sd)
    prior=np.asarray(prior,float);assert (prior>0).all() and len(prior)==len(s)
    lp=linprog(np.zeros(len(s)),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    if not lp.success:
        return {'status':'moments_infeasible_on_support','lp_status':int(lp.status)}
    lo=below(s,c,.25);hi=1-below(s,c,.75)
    out={'status':'moment_bounds','support_size':len(s)}
    for k,g in [('lower',lo),('upper',hi)]:
        v=linprog(g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        w=linprog(-g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        assert v.success and w.success
        assert max(np.max(abs(A@v.x-b)),np.max(abs(A@w.x-b)))<TOL
        out[k+'_min']=float(np.clip(v.fun,0,1));out[k+'_max']=float(np.clip(-w.fun,0,1))
    q=np.log(prior/prior.sum())
    def fg(w):
        v=q+F@w;l=logsumexp(v);p=np.exp(v-l)
        return float(l-w@target),F.T@p-target
    v=minimize(fg,np.zeros(2),jac=True,method='BFGS',options={'gtol':1e-10,'maxiter':1000})
    p=np.exp(q+F@v.x-logsumexp(q+F@v.x));err=float(np.max(abs(A@p-b)))
    out['moment_constraint_error']=err
    # Boundary solutions may not have a finite dual optimum. Do not
    # silently substitute an arbitrary feasible LP extremizer.
    if not np.isfinite(err) or err>TOL:
        out['status']='entropy_not_converged';return out
    out.update(status='entropy_matched',lower=float(lo@p),upper=float(hi@p))
    for k in ('lower','upper'):
        assert out[k+'_min']-TOL<=out[k]<=out[k+'_max']+TOL
    return out

def self_test():
    c=np.repeat([0.,1.,2.,3.],5);s,n=np.unique(c,return_counts=True)
    v=support_reference(s,n,c.mean(),c.std(),c)
    assert v['status']=='entropy_matched' and abs(v['lower']-.25)<EPS and abs(v['upper']-.25)<EPS
    t=np.repeat([0.,3.],10);v=support_reference(s,n,t.mean(),t.std(),c)
    assert v['status']=='entropy_matched' and abs(v['upper']-.5)<TOL
    assert support_reference(s,n,5.,0.,c)['status']=='moments_infeasible_on_support'
    z=np.arange(-2.,3.);F,target,A,b=setup(z,0.,1.);g=(z>=1).astype(float)
    l=linprog(g,A_eq=A,b_eq=b,bounds=(0,None),method='highs');h=linprog(-g,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    assert l.success and h.success and np.allclose([l.fun,-h.fun],[.125,.5],atol=EPS,rtol=0)
    print('STAGE161_SELF_TEST_PASS',flush=True)

def load(root):
    p=root/f'github-actions-artifact-{ID}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(p) as z:d=pd.read_csv(z.open('stage160_arms.csv'),dtype={k:str for k in CONTEXT+ARM})
    assert len(d)==66 and d.study_code.nunique()==21 and not d.duplicated(CONTEXT+ARM).any()
    return d

def exact(root,outdir,old):
    receipt={};f=acquire('stress',receipt)
    assert hashlib.sha256(f['Raw_data.csv']).hexdigest()==PIN and hashlib.sha256(f['README.md']).hexdigest()==README_PIN
    d=table(f['Raw_data.csv']);assert len(d)==5738 and d.study_code.nunique()==23
    for k in CONTEXT+ARM+['treatment','bee_id']:d[k]=d[k].astype(str).str.strip()
    d['treatment']=d.treatment.str.casefold();score=d.score.astype(str).str.strip();miss=score.str.casefold().isin(MISSING)
    d['value']=pd.to_numeric(score.where(~miss),errors='coerce')
    assert int(d.value.notna().sum())==5618 and (d.value.notna()|miss).all()
    rows=[]
    for _,o in old.iterrows():
        g=d[np.logical_and.reduce([d[k].eq(o[k]) for k in CONTEXT])]
        c=g[g.treatment.eq('control')];t=g[g.treatment.eq('stressed')&np.logical_and.reduce([g[k].eq(o[k]) for k in ARM])]
        assert len(c) and len(t) and c.treatment_id.nunique()==1
        assert not c.bee_id.duplicated().any() and not t.bee_id.duplicated().any() and not set(c.bee_id)&set(t.bee_id)
        cv=c.value.dropna().to_numpy(float);tv=t.value.dropna().to_numpy(float)
        v=metrics(cv,tv);assert (len(cv),len(tv))==(o.control_n,o.treated_n)
        for k,x in v.items():
            assert k in o.index
            if isinstance(x,bool):assert x==bool(o[k])
            else:assert abs(x-float(o[k]))<=1e-10*(1+abs(x)),(o.experiment_id,k,x,o[k])
        s,n=np.unique(cv,return_counts=True);u=np.union1d(cv,tv);counts=np.bincount(np.searchsorted(u,cv),minlength=len(u))
        q={k:o[k] for k in CONTEXT+ARM}
        q.update(control_n=len(cv),treated_n=len(tv),observed_lower=v['lower'],observed_upper=v['upper'],affine_lower=v['lower_location_scale'],affine_upper=v['upper_location_scale'],
                 control_unique=len(s),treated_unique=len(np.unique(tv)),union_unique=len(u),outside_control_support_fraction=float((~np.isin(tv,s)).mean()))
        # Primary: use only observed control score levels and control frequencies.
        # Union sensitivity permits newly observed treated score levels with
        # strictly positive pseudocounts; this is not independent prediction.
        configs=[('control',s,n),('union_a05',u,counts+.5),('union_a01',u,counts+.1),('union_a1',u,counts+1.)]
        for label,support,prior in configs:
            w=support_reference(support,prior,tv.mean(),tv.std(),cv)
            for k,x in w.items():q[label+'_'+k]=x
            if label.startswith('union'):
                assert w['status']!='moments_infeasible_on_support'
                for k in ('lower','upper'):
                    assert w[k+'_min']-TOL<=v[k]<=w[k+'_max']+TOL
            if w['status']=='entropy_matched':
                for k in ('lower','upper'):q[label+'_'+k+'_residual']=v[k]-w[k]
        rows.append(q)
    x=pd.DataFrame(rows);assert len(x)==66
    x.to_csv(outdir/'stage161_arms.csv',index=False)
    results={}
    for label in ('control','union_a05','union_a01','union_a1'):
        status=x[label+'_status'].value_counts().to_dict()
        ans={'status_counts':status,'arms':len(x)}
        feasible=x[x[label+'_status'].ne('moments_infeasible_on_support')].copy()
        if len(feasible):
            for k in ('lower','upper'):feasible[k+'_moment_width']=feasible[label+'_'+k+'_max']-feasible[label+'_'+k+'_min']
            cols=['observed_lower','observed_upper',*[label+'_'+k+'_'+v for k in ('lower','upper') for v in ('min','max')],'lower_moment_width','upper_moment_width']
            m=mean_study(feasible,cols);ans['moment_bounds']={'arms':len(feasible),'studies':len(m),'means':m.mean().to_dict()}
        q=x[x[label+'_status'].eq('entropy_matched')].copy()
        if len(q):
            q['affine_upper_residual']=q.observed_upper-q.affine_upper
            q['affine_lower_residual']=q.observed_lower-q.affine_lower
            cols=['observed_lower','observed_upper','affine_lower','affine_upper','affine_lower_residual','affine_upper_residual',label+'_lower',label+'_upper',label+'_lower_residual',label+'_upper_residual']
            m=mean_study(q,cols);loo=(m.sum()-m)/(len(m)-1)
            ans['entropy_matched']={'arms':len(q),'studies':len(m),'means':m.mean().to_dict(),
                'positive_upper_residual_studies':int((m[label+'_upper_residual']>EPS).sum()),
                'leave_study_upper_residual_range':[float(loo[label+'_upper_residual'].min()),float(loo[label+'_upper_residual'].max())] if len(m)>1 else None}
        results[label]=ans
    return {'source_receipt':receipt,'all_66_stage160_observed_and_affine_endpoints_replayed':True,'results':results,
            'support_diagnostics':{'control_unique_min_median_max':np.quantile(x.control_unique,[0,.5,1]).tolist(),'arms_with_treated_scores_outside_control_support':int((x.outside_control_support_fraction>EPS).sum()),'mean_outside_control_support_fraction':float(mean_study(x,['outside_control_support_fraction']).iloc[:,0].mean())}}

def main():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--mode',choices=['audit','source'],default='audit');p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    old=load(a.archives);a.outdir.mkdir(parents=True,exist_ok=True);z={'audit':audit(old),'same_fixed_66_arms':True,'observed_support_not_known_complete_task_scale':True,'entropy_reference_fitted_to_moments_not_sampling_null':True,'no_individual_resilience_or_binary_error_claim':True}
    print('STAGE161_AUDIT',json.dumps(z,allow_nan=False),flush=True)
    if a.mode=='source':z['source']=exact(a.archives,a.outdir,old)
    (a.outdir/f'stage161_{a.mode}.json').write_text(json.dumps(z,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
    print('STAGE161_RESULT',a.mode,json.dumps(z,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x)),flush=True)
if __name__=='__main__':main()
