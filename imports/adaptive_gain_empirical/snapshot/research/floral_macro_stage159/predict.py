#!/usr/bin/env python3
"""Forward prediction of recorded choice errors, held-out individuals."""
import argparse,io,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage157'))
from heterogeneity import archive
from behavior import table,binary,integer,clean_id,norm
EPS=1e-12;L2=2.;SEED=20261204
def histories(d):
    rows=[]
    assert not d.duplicated(['id','trial']).any()
    for _,g in d.groupby('id',sort=True):
        seen={}
        for r in g.sort_values('trial').to_dict('records'):
            t=int(r['trial']);e=r['error']
            if t>=3 and np.isfinite(e) and len(seen)>=2 and t-1 in seen:
                avg=float(np.mean(list(seen.values())))
                rows.append({**r,'history_rate':avg,'history_n':len(seen),'recency':seen[t-1]-avg})
            if np.isfinite(e):seen[t]=float(e)
    return pd.DataFrame(rows)
def design(d,context):
    cat=pd.DataFrame({'type':d.type.astype(str),'trial':d.trial.astype(str),'type_trial':d.type.astype(str)+'|'+d.trial.astype(str)})
    for k in context:
        cat[k]=d[k].astype(str);cat['type_'+k]=d.type.astype(str)+'|'+d[k].astype(str)
    base=np.column_stack([np.ones(len(d)),pd.get_dummies(cat,dtype=float).to_numpy()]);worker=d.type.eq('worker').to_numpy(float)
    h=d.history_rate.to_numpy(float);n=d.history_n.to_numpy(float)/5.;r=d.recency.to_numpy(float)
    X1=np.column_stack([base,h,n,h*worker,n*worker]);X2=np.column_stack([X1,r]);X3=np.column_stack([X2,r*worker])
    return [base,X1,X2,X3]
def fit(X,y,x):
    pen=np.ones(X.shape[1])*L2;pen[0]=1e-6
    def fg(w):
        z=X@w;p=expit(z);return float(np.logaddexp(0,z).sum()-y@z+.5*np.dot(pen,w*w)),X.T@(p-y)+pen*w
    v=minimize(fg,np.zeros(X.shape[1]),jac=True,method='L-BFGS-B',options={'gtol':1e-7,'ftol':1e-12,'maxiter':500})
    assert v.success or np.linalg.norm(fg(v.x)[1],ord=np.inf)<1e-5,v.message
    return np.clip(expit(x@v.x),1e-9,1-1e-9)
def predict(d,context):
    a=histories(d);assert len(a)>0
    X=design(a,context);y=a.error.to_numpy(float);ids=a.id.to_numpy();p=np.full((len(a),4),np.nan)
    for subject in sorted(set(ids)):
        test=ids==subject;train=~test
        assert train.any() and not set(ids[train])&set(ids[test])
        for j,x in enumerate(X):p[test,j]=fit(x[train],y[train],x[test])
    assert np.isfinite(p).all()
    for j in range(4):
        a[f'loss{j}']=-y*np.log(p[:,j])-(1-y)*np.log1p(-p[:,j]);a[f'brier{j}']=(p[:,j]-y)**2
    return a
def summarize(a):
    cols=[f'{k}{j}' for k in ('loss','brier') for j in range(4)];rows=a.groupby('id')[cols].mean();m=rows.mean();rng=np.random.default_rng(SEED)
    z={'individuals':len(rows),'predictions':len(a),'errors':int(a.error.sum()),'individual_equal':m.to_dict(),'row_equal':a[cols].mean().to_dict(),'nonzero_recency_rows':int(a.recency.abs().gt(EPS).sum())}
    for i,j in ((0,1),(1,2),(1,3),(2,3)):
        x=(rows[f'loss{i}']-rows[f'loss{j}']).to_numpy();s=x[rng.integers(0,len(x),(1999,len(x)))].mean(1);loo=(x.sum()-x)/(len(x)-1) if len(x)>1 else x
        z[f'gain_{i}_to_{j}']={'mean':float(x.mean()),'fixed_score_individual_resample_95':np.quantile(s,[.025,.975]).tolist(),'positive_individuals':int((x>EPS).sum()),'leave_individual_range':[float(loo.min()),float(loo.max())]}
    return z
def self_test():
    d=pd.DataFrame({'id':['a']*6,'trial':range(1,7),'error':[0.,1.,np.nan,1.,0.,1.],'type':'worker','site':'x'})
    a=histories(d);assert a.trial.tolist()==[5,6] and np.allclose(a.history_rate,[2/3,1/2]) and np.allclose(a.recency,[1/3,-1/2])
    q=d.copy();q.loc[q.trial>=6,'error']=0;assert histories(q).iloc[0].equals(a.iloc[0])
    rng=np.random.default_rng(8);r=[]
    for i in range(60):
        e=int(rng.random()<.3)
        for t in range(1,7):
            e=e if rng.random()<.75 else int(rng.random()<.3)
            r.append(dict(id=str(i),trial=t,error=float(e),type='worker' if i%2 else 'queen',site='x' if i%3 else 'y'))
    a=predict(pd.DataFrame(r),['site']);z=summarize(a);assert len(a)==240 and z['individuals']==60
    assert z['gain_1_to_3']['mean']>0,z['gain_1_to_3']
    print('STAGE159_SELF_TEST_PASS',z['gain_1_to_3']['mean'],flush=True)
def evaluate(d,context):
    a=predict(d,context)
    assert set(a.type)=={'queen','worker'} and len(a)>0
    z={'source_individuals':int(d.id.nunique()),'source_rows':len(d),'source_responded':int(d.error.notna().sum()),'eligible_prediction_individuals':int(a.id.nunique()),
       'primary':summarize(a),'caste':{k:summarize(g) for k,g in a.groupby('type')},
       'trial':{str(k):summarize(g) for k,g in a.groupby('trial')},'primary_gain':'1_to_2','caste_specific_sensitivity':'1_to_3'}
    return z
def olf(f):
    d=table(f['Fieldwork_learning_trials_manuscript_data.csv'])
    d['id']=clean_id(d,['date','bee_no']);d['trial']=integer(d.test);d['error']=1-binary(d.response)
    assert (d.id.nunique(),len(d),int(d.error.notna().sum()))==(97,582,557)
    d=d[d.species.eq('B. vosnesenskii')].copy();assert d.groupby('type').id.nunique().to_dict()=={'queen':48,'worker':44}
    # No selection on future number of responses in primary cohort.
    context=['site_type','scent'];res={'target_species_all':evaluate(d,context)}
    n=d.groupby('id').error.count()
    q=d[d.id.isin(n[n>4].index)];assert q.groupby('type').id.nunique().to_dict()=={'queen':44,'worker':41}
    res['published_gt4_future_selected_sensitivity']=evaluate(q,context)
    return res
def vision(f):
    w=pd.ExcelFile(io.BytesIO(f['alldata_for_submission.xlsx']),engine='openpyxl')
    d=pd.read_excel(w,sheet_name='R_test',dtype=str,keep_default_na=False);d.columns=[norm(k) for k in d.columns]
    assert len(d)==2056 and set(d.test_response_type)=={'all_responses','PER_only'}
    d['id']=clean_id(d,['date_numeric','beeid']);d['trial']=integer(d.test_choice_no);d['error']=1-binary(d.response);d['type']=d.bee_type
    res={}
    for label,counts in [('all_responses',{'queen':56,'worker':45}),('PER_only',{'queen':56,'worker':43})]:
        q=d[d.bee_species.eq('vos')&d.test_response_type.eq(label)&d.trial.between(1,6)].copy()
        assert q.groupby('type').id.nunique().to_dict()==counts and q.error.notna().all()
        res[label]=evaluate(q,['location','color_trained_to'])
    return res
def run():
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['olfaction','visual_caste']);p.add_argument('--outdir',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    f,receipt=archive(a.mode);z=olf(f) if a.mode=='olfaction' else vision(f)
    out={'source_receipt':receipt,'model_penalty_fixed':L2,'conditional_on_current_recorded_response_and_available_history':True,
         'heldout_entire_individual':True,'no_future_heldout_outcomes_in_features':True,'not_prospective_external_source_validation':True,
         'no_crossmodal_or_same_encounter_error_calibration':True,'fixed_prediction_resample_not_model_refit_uncertainty':True,'no_raw_individual_data_exported':True,'results':z}
    a.outdir.mkdir(parents=True,exist_ok=True);(a.outdir/f'stage159_{a.mode}.json').write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda v:v.item() if hasattr(v,'item') else str(v))+'\n')
    print('STAGE159_RESULT',a.mode,json.dumps(out,allow_nan=False,default=lambda v:v.item() if hasattr(v,'item') else str(v)),flush=True)
if __name__=='__main__':run()
