#!/usr/bin/env python3
"""Stage158: separate individual heterogeneity from trial difficulty and serial
clustering. Cross-study/caste contrasts remain descriptive.
"""
import argparse,collections,hashlib,io,json,math,random,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage157"))
from heterogeneity import archive,individual_reference,series_summary,exact_pair,EPS
from behavior import table,binary,integer,clean_id,norm
from fixed_margins import FixedMargins,self_test
REPS=4999;SEED=20261204
def stats(obs,s):
    s=np.asarray(s,float);mu=float(s.mean())
    return {"observed":float(obs),"reference_mean":mu,"reference_95":np.quantile(s,[.025,.975]).tolist(),
        "excess":float(obs-mu),"upper_tail_inclusive":float((1+(s>=obs-EPS).sum())/(len(s)+1)),
        "lower_tail_inclusive":float((1+(s<=obs+EPS).sum())/(len(s)+1)),
        "centered_two_sided_tail":float((1+(abs(s-mu)>=abs(obs-mu)-EPS).sum())/(len(s)+1)),
        "draws":len(s)}
def matrices(d,keys):
    out=[]
    for k,g in d.groupby(keys,sort=True):
        x=g.pivot(index="id",columns="trial",values="error").reindex(columns=range(1,7)).to_numpy(float)
        assert len(x)>0
        m=FixedMargins(x)
        opportunities=int((m.mask[:,:-1]&m.mask[:,1:]).sum())
        out.append((str(g.type.iloc[0]),m,opportunities))
    return out
def dual(d,keys):
    assert not d.duplicated(["id","trial"]).any()
    assert set(d.type)=={"queen","worker"}
    for k in keys:assert d.groupby("id")[k].nunique(dropna=False).le(1).all()
    groups=matrices(d,keys);rng=random.Random(SEED)
    sim={k:np.zeros(REPS) for k in ("queen","worker")}
    obs=collections.Counter();n=collections.Counter();units=collections.Counter();movable=collections.Counter();logsupport=collections.Counter()
    for c,m,nopp in groups:
        obs[c]+=m.adj(m.x);n[c]+=nopp;units[c]+=1;movable[c]+=int(m.total>1);logsupport[c]+=math.log10(m.total)
        if m.total==1:
            sim[c]+=m.adj(m.x);continue
        for i in range(REPS):
            q=m.sample(rng)
            if i==0 or i==REPS-1:
                assert np.array_equal(np.nansum(q,axis=0),m.margins) and np.array_equal(np.nansum(q,axis=1),m.r)
                assert np.array_equal(np.isfinite(q),m.mask)
            sim[c][i]+=m.adj(q)
    out={"conditioning_keys":keys,"strata":len(groups),"sampling":"independent uniform exact integer completion weights; Monte Carlo tail",
        "preserved_individual_error_count":True,"preserved_trial_error_count_in_stratum":True,"preserved_response_mask":True,"caste":{}}
    for c in ("queen","worker"):
        assert n[c]>0
        z=stats(obs[c],sim[c]);z.update(opportunities=n[c],observed_rate=obs[c]/n[c],
            reference_rate=z["reference_mean"]/n[c],excess_rate=z["excess"]/n[c],strata=units[c],nontrivial_table_strata=movable[c],
            log10_completion_count=logsupport[c])
        out["caste"][c]=z
    o=obs["queen"]+obs["worker"];s=sim["queen"]+sim["worker"]
    out["all"]=stats(o,s);out["all"]["opportunities"]=sum(n.values())
    # Direct contrast, not comparing separate within-caste p values.
    out["worker_minus_queen_rate"]=stats(obs["worker"]/n["worker"]-obs["queen"]/n["queen"],sim["worker"]/n["worker"]-sim["queen"]/n["queen"])
    return out
def analyze(d,keys):
    assert not d.duplicated(["id","trial"]).any() and d.trial.between(1,6).all()
    return {"individuals":int(d.id.nunique()),"caste_counts":d.groupby("type").id.nunique().to_dict(),
        "rows":len(d),"responded":int(d.error.notna().sum()),"errors":int(d.error.sum()),
        "by_caste_row_only":{k:individual_reference(v,[(1,6)]) for k,v in d.groupby("type")},
        "dual_margin_caste":dual(d,["type"]),"dual_margin_documented_strata":dual(d,keys)}
def olf(f):
    d=table(f["Fieldwork_learning_trials_manuscript_data.csv"])
    d["id"]=clean_id(d,["date","bee_no"]);d["trial"]=integer(d.test);d["error"]=1-binary(d.response)
    assert (d.id.nunique(),len(d),int(d.error.notna().sum()))==(97,582,557)
    assert not d.duplicated(["id","trial"]).any()
    q=d[d.species.eq("B. vosnesenskii")].copy();assert q.groupby("type").id.nunique().to_dict()=={"queen":48,"worker":44}
    by=q.groupby("id").error.count()
    author=pd.to_numeric(q.total_choices,errors="coerce");assert author.notna().all()
    assert np.array_equal(q.id.map(by).to_numpy(),author.to_numpy())
    keys=["type","site_type","scent"]
    out={"raw_source":analyze(d,keys),"target_species_unfiltered_counts":q.groupby("type").id.nunique().to_dict(),
         "paper_reported_counts":{"queen":44,"worker":41},"paper_text_condition":"at least four responses","public_R_code_condition":"total_choices>4",
         "cohorts":{}}
    assert "vos_firstsix <- subset (learn_vos,total_choices>4)" in f["Analyses_and_figures_dryad.R"].decode("utf-8-sig",errors="replace")
    for name,mask in [("text_ge4",by>=4),("code_gt4",by>4)]:
        x=q[q.id.isin(by[mask].index)]
        z=analyze(x,keys);z["paper_reported_counts_matched"]=z["caste_counts"]==out["paper_reported_counts"]
        out["cohorts"][name]=z
        print("STAGE158_OLF_COHORT",name,json.dumps(z,allow_nan=False,default=convert),flush=True)
    assert out["cohorts"]["text_ge4"]["caste_counts"]=={"queen":47,"worker":41}
    return out
def vision(f):
    w=pd.ExcelFile(io.BytesIO(f["alldata_for_submission.xlsx"]),engine="openpyxl")
    d=pd.read_excel(w,sheet_name="R_test",dtype=str,keep_default_na=False);d.columns=[norm(k) for k in d.columns]
    assert len(d)==2056 and set(d.test_response_type)=={"all_responses","PER_only"}
    d["trial"]=integer(d.test_choice_no);d["id"]=clean_id(d,["date_numeric","beeid"]);d["error"]=1-binary(d.response);d["type"]=d.bee_type
    assert d.error.notna().all()
    out={"status":"source_defined_response_sequences","paper_reported_field_counts":{"queen":56,"worker":45},
         "source_labels_not_same_trial_grain":["all_responses","PER_only"],"raw_wide_TC_mismatches_prior":{"all_responses":5,"PER_only":9},
         "missing_response_index_not_observed_time":"first six recorded choices, not six scheduled attempts",
         "not_exact_published_model_replay":True,"cohorts":{}}
    for label in ("all_responses","PER_only"):
        q=d[d.test_response_type.eq(label)&d.bee_species.eq("vos")&d.trial.between(1,6)].copy()
        assert not q.duplicated(["id","trial"]).any() and set(q.type)=={"queen","worker"}
        z=analyze(q,["type","location","color_trained_to"])
        z["paper_reported_counts_matched"]=z["caste_counts"]==out["paper_reported_field_counts"]
        out["cohorts"][label]=z
        print("STAGE158_VISUAL_COHORT",label,json.dumps(z,allow_nan=False,default=convert),flush=True)
    return out
def convert(x):return x.item() if hasattr(x,"item") else str(x)
def main():
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["olfaction","visual_caste"]);p.add_argument("--outdir",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    f,receipt=archive(a.mode);out=olf(f) if a.mode=="olfaction" else vision(f)
    a.outdir.mkdir(parents=True,exist_ok=True)
    z={"source_receipt":receipt,"analysis":out,"no_actual_same_encounter_rho":True,"no_cross_modal_matched_individuals":True,"no_raw_bee_ids_or_trials_exported":True,
       "exploratory_protocol_sensitivity":True,"no_causal_caste_or_modality_effect":True}
    (a.outdir/f"stage158_{a.mode}.json").write_text(json.dumps(z,indent=2,allow_nan=False,default=convert)+"\n")
    print("STAGE158_RESULT",a.mode,json.dumps(z,allow_nan=False,default=convert),flush=True)
if __name__=="__main__":main()
