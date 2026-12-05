#!/usr/bin/env python3
"""Control-referenced cognitive-score distribution tails, not sensory error rates.
No individual resilience trajectories can be identified from separate arms.
"""
import argparse,collections,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage156'))
from behavior import acquire,table
EPS=1e-12
PIN="a1c58884ae5984fe96df828d1d37f4139d6c458ff8692083fe00efaa4b048929"
README_PIN="56051843780da55a533809a514d5113bfaf74075357f6964bc71fc5221b2ae23"
CONTEXT=["study_code","experiment_id","genus","species","task","exposure"]
ARM=["stressor","treatment_id"]
MISSING={"","na","nan","n/a"}
MIN_N=10
def below(x,c,q):
    # Integrate randomized ranks in a tied control empirical CDF interval.
    # At an exact threshold in a gap use half weight to avoid directional
    # conventions for atoms. Control baseline is exactly q.
    c=np.sort(np.asarray(c,float));x=np.asarray(x,float)
    assert len(c)>0 and np.isfinite(c).all() and np.isfinite(x).all()
    lo=np.searchsorted(c,x,side='left')/len(c)
    hi=np.searchsorted(c,x,side='right')/len(c)
    width=hi-lo
    gap=np.where(lo<q-EPS,1.,np.where(lo>q+EPS,0.,.5))
    return np.where(width>0,np.clip((q-lo)/np.where(width>0,width,1.),0.,1.),gap)
def tail(x,c):
    a=below(x,c,.25);b=1-below(x,c,.75)
    z=np.array([a.mean(),1-a.mean()-b.mean(),b.mean()])
    assert (z>=-EPS).all() and abs(z.sum()-1)<EPS
    return z
def metrics(c,t):
    c,t=np.asarray(c,float),np.asarray(t,float)
    assert min(len(c),len(t))>=MIN_N and np.isfinite(c).all() and np.isfinite(t).all()
    assert np.allclose(tail(c,c),[.25,.5,.25],atol=EPS,rtol=0)
    obs=tail(t,c);sc=c.std();st=t.std()
    d=t.mean()-c.mean()
    shift=tail(c+d,c)
    row={"control_n":len(c),"treated_n":len(t),"control_mean":float(c.mean()),"treated_mean":float(t.mean()),
        "control_sd":float(sc),"treated_sd":float(st),"lower":float(obs[0]),"middle":float(obs[1]),"upper":float(obs[2]),
        "lower_excess":float(obs[0]-.25),"upper_excess":float(obs[2]-.25),"lower_minus_upper":float(obs[0]-obs[2]),
        "lower_shift":float(shift[0]),"upper_shift":float(shift[2]),
        "probability_treated_below_control":float((np.searchsorted(np.sort(c),t,side='left')*.0 + len(c)-np.searchsorted(np.sort(c),t,side='right')+.5*(np.searchsorted(np.sort(c),t,side='right')-np.searchsorted(np.sort(c),t,side='left'))).mean()/len(c)),
        "moment_reference_supported":bool(sc>0)}
    # Location-scale transported empirical control distribution. This is
    # an illustrative real-valued counterfactual, not a sample null or a
    # claim that transformed values are allowed observed task scores.
    if sc>0:
        x=(c-c.mean())*(st/sc)+t.mean()
        assert np.isclose(x.mean(),t.mean(),atol=1e-10,rtol=1e-10) and np.isclose(x.std(),st,atol=1e-10,rtol=1e-10)
        ref=tail(x,c)
        row.update(mean_change_control_sd=float(d/sc),sd_ratio=float(st/sc),
                   lower_location_scale=float(ref[0]),upper_location_scale=float(ref[2]),
                   lower_shape_residual=float(obs[0]-ref[0]),upper_shape_residual=float(obs[2]-ref[2]))
    return row
def self_test():
    for c in [np.array([0,0,1,2,2,2]),np.ones(5),np.arange(10),np.array([0,0,0,1])]:
        assert np.allclose(tail(c,c),[.25,.5,.25],atol=EPS,rtol=0)
        assert np.allclose(tail(c,c),tail(c*3+7,c*3+7),atol=EPS,rtol=0)
    c=np.repeat(np.arange(4),5).astype(float)
    q=metrics(c,c.copy());assert abs(q['lower_shape_residual'])<EPS and abs(q['upper_shape_residual'])<EPS
    assert abs(q['probability_treated_below_control']-.5)<EPS
    assert metrics(c,c-100)['lower']==1 and metrics(c,c+100)['upper']==1
    a=np.repeat([-1.,1.],8);b=np.array([-2.]*2+[0.]*12+[2.]*2)
    assert a.mean()==b.mean()==0 and a.var()==b.var()==1
    assert (a<-.5).mean()==.5 and (b<-.5).mean()==.125
    print('STAGE160_SELF_TEST_PASS',flush=True)
def summarize(d):
    # Equal treatment arms within context, equal contexts within study,
    # equal studies across the finite admitted literature compilation.
    if not len(d):return {"status":"insufficient_support"}
    cols=["lower","middle","upper","lower_excess","upper_excess","lower_minus_upper","probability_treated_below_control",
          "lower_shift","upper_shift"]
    context=d.groupby(CONTEXT,dropna=False)[cols].mean()
    studies=context.groupby(level="study_code").mean()
    m=studies.mean()
    ans={"studies":len(studies),"contexts":len(context),"arms":len(d),"study_equal":m.to_dict(),
         "positive_lower_excess_studies":int((studies.lower_excess>EPS).sum()),
         "negative_upper_excess_studies":int((studies.upper_excess<-EPS).sum()),
         "both_lower_and_upper_excess_studies":int(((studies.lower_excess>EPS)&(studies.upper_excess>EPS)).sum()),
         "both_lower_and_upper_excess_arms":int(((d.lower_excess>EPS)&(d.upper_excess>EPS)).sum()),
         "both_lower_and_upper_excess_not_individual_resilience":True}
    if len(studies)>1:
        loo=(studies.sum()-studies)/(len(studies)-1)
        ans["leave_study_range"]={k:[float(loo[k].min()),float(loo[k].max())] for k in cols}
    q=d[d.moment_reference_supported]
    if len(q):
        keys=["lower","upper","lower_shift","upper_shift","lower_location_scale","upper_location_scale",
              "lower_shape_residual","upper_shape_residual","mean_change_control_sd","sd_ratio"]
        v=q.groupby(CONTEXT,dropna=False)[keys].mean().groupby(level="study_code").mean()
        ans["moment_matched_subset"]={"arms":len(q),"studies":len(v),"study_equal":v.mean().to_dict(),
             "lower_residual_positive_studies":int((v.lower_shape_residual>EPS).sum()),
             "upper_residual_positive_studies":int((v.upper_shape_residual>EPS).sum())}
        if len(v)>1:
            loo=(v.sum()-v)/(len(v)-1)
            ans["moment_matched_subset"]["leave_study_range"]={k:[float(loo[k].min()),float(loo[k].max())] for k in keys}
    ans["status"]="descriptive" if len(studies)>=10 else "limited_study_support"
    return ans
def run(outdir):
    self_test();out={"source":"stress"};f=acquire("stress",out)
    assert hashlib.sha256(f["Raw_data.csv"]).hexdigest()==PIN and hashlib.sha256(f["README.md"]).hexdigest()==README_PIN
    d=table(f["Raw_data.csv"])
    assert len(d)==5738 and d.study_code.nunique()==23
    need=set(CONTEXT+ARM+["study","treatment","bee_id","ld50","duration_hours","score"]);assert need<=set(d)
    for k in CONTEXT+ARM+["treatment","bee_id"]:d[k]=d[k].astype(str).str.strip()
    d["treatment"]=d.treatment.str.casefold()
    assert set(d.treatment)=={"control","stressed"}
    score=d.score.astype(str).str.strip();miss=score.str.casefold().isin(MISSING)
    d["value"]=pd.to_numeric(score.where(~miss),errors="coerce")
    assert (d.value.notna()|miss).all() and np.isfinite(d.value.dropna()).all()
    assert int(miss.sum())==120 and int(d.value.notna().sum())==5618
    ok=~d[CONTEXT+["bee_id"]].apply(lambda s:s.str.casefold().isin(MISSING)).any(axis=1)
    src={"source_rows":len(d),"missing_score_rows":int(miss.sum()),"valid_score_rows":int(d.value.notna().sum()),"source_studies":d.study_code.nunique(),
         "invalid_context_or_id_rows":int((~ok).sum()),"source_genus_labels":d.genus.value_counts().to_dict(),"source_task_labels":d.task.value_counts().to_dict(),
         "source_exposure_labels":d.exposure.value_counts().to_dict(),"source_stressor_labels":d.stressor.value_counts().to_dict()}
    # Use source-defined experiment/species/task/exposure strata.
    # Do not silently match controls across exposure or task contexts.
    d=d[ok].copy();rows=[];attr=collections.Counter();audit=[]
    for key,g in d.groupby(CONTEXT,sort=True,dropna=False):
        attr["contexts"]+=1;c=g[g.treatment.eq("control")];t=g[g.treatment.eq("stressed")]
        for arm,a in t.groupby(ARM,sort=True,dropna=False):
            attr["source_stressed_arms"]+=1
            z=dict(zip(CONTEXT,key));z.update(dict(zip(ARM,arm)))
            reason=None
            if not len(c):reason="no_exact_context_control"
            elif c.treatment_id.nunique()!=1:reason="multiple_control_treatment_ids"
            elif any(str(v).casefold() in MISSING for v in arm):reason="missing_treatment_arm_label"
            elif c.bee_id.duplicated().any() or a.bee_id.duplicated().any():reason="duplicate_id_within_arm"
            elif set(c.bee_id)&set(a.bee_id):reason="overlapping_control_stressed_id"
            elif a.ld50.nunique()>1 or a.duration_hours.nunique()>1:reason="ambiguous_dose_or_duration_within_treatment_id"
            else:
                cv=c.value.dropna().to_numpy(float);tv=a.value.dropna().to_numpy(float)
                if min(len(cv),len(tv))<MIN_N:reason="fewer_than_10_valid_scores_in_arm"
            if reason:
                attr[reason]+=1;audit.append({**z,"status":reason,"control_rows":len(c),"stressed_rows":len(a),"control_valid":int(c.value.notna().sum()),"stressed_valid":int(a.value.notna().sum())});continue
            attr["admitted_arms"]+=1
            rows.append({**z,**metrics(cv,tv)})
            audit.append({**z,"status":"admitted","control_rows":len(c),"stressed_rows":len(a),"control_valid":len(cv),"stressed_valid":len(tv)})
    q=pd.DataFrame(rows);outdir.mkdir(parents=True,exist_ok=True);q.to_csv(outdir/"stage160_arms.csv",index=False)
    pd.DataFrame(audit).to_csv(outdir/"stage160_support.csv",index=False)
    res={"source_receipt":out,"source_audit":src,"attrition":dict(attr),"original_article_73_effect_sizes_not_forced":True,"minimum_valid_scores_per_arm":MIN_N,
         "exact_context_keys":CONTEXT,"observed_score_direction_higher_better":True,"control_tie_randomized_rank":True,"main":summarize(q),
         "by_genus":{str(k):summarize(v) for k,v in q.groupby("genus")} if len(q) else {},
         "by_task":{str(k):summarize(v) for k,v in q.groupby("task")} if len(q) else {},
         "by_exposure":{str(k):summarize(v) for k,v in q.groupby("exposure")} if len(q) else {},
         "location_scale_reference_not_sampling_null":True,"not_longitudinal_individual_resilience":True,
         "not_binary_error_or_cross_cue_correlation_calibration":True,"no_real_fitness_claim":True}
    (outdir/"stage160.json").write_text(json.dumps(res,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
    print("STAGE160_RESULT",json.dumps(res,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--outdir",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    if a.self_test:self_test()
    else:run(a.outdir)
