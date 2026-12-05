#!/usr/bin/env python3
"""Separate error heterogeneity, serial clustering and nonresponse in original bee trials.
Not same-encounter repeated percepts, cross-modal error correlations or sensory costs.
"""
import argparse,collections,hashlib,io,itertools,json,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage156"))
from behavior import fetch,table,binary,integer,clean_id,norm,paired_trials,pair_stats,sha
PINS={
"olfaction":(432549,{"Fieldwork_learning_trials_manuscript_data.csv":"342880a52520664ffa482c79c2da77ce4b2b2f1f6ff40d83386bbfbdb64cd93e","Fieldwork_discrimination_trials_manuscript_data.csv":"cd4874a39881d7041f207baedafc358d35120ed06af222f3fb4d5bd45836bbaf","Y-maze_manuscript_data.csv":"3aee72ac5758d16791fb7ccc7a1f15c81307f7016015e179863025bc841cdfc9","README.md":"4044bb9e3cad69114f8dbf59ce0abb9896e4ba3ad39a6387fd926f3ae01255d2","Analyses_and_figures_dryad.R":"991e14f7248c0e2033108a6129fb509995c6a5da89d41576c848d756f2569505"}),
"visual_gloss":(404897,{"raw_data_plot_panel_A.csv":"0df9745e770c940c93ebf2e75afb0ca4b4e8b8f7169c4f517581f1c2d9a49c51","raw_data_plot_panel_B.csv":"03fbf85f68b814e97e0f4876363f5976bf9f091dcb78a2cee1b810ebddb9d0fe","raw_data_plot_panel_C.csv":"2f9d6bf3263a4ad7bc61f73c48f66a3b9e88af817e7fab86247bbd9a0c449466","README.md":"4f4405584a114130f079c1e8d0f134519331ba7822b7e00ee8c28060e8d3eb6f"}),
"visual_caste":(131148,{"alldata_for_submission.xlsx":"b8ae9a0460c18e3f53e25a3ea4d6c25706001b85a0545777c0318eef0dcfe73a"})
}
RECEIPT=15812313073
RECEIPT_SHA="7dddeac1b1be57775ce5fcba1b796890d2e30156efdc47e3d7dc199f044ee931"
EPS=1e-12
def archive(key):
    version,pins=PINS[key];b=fetch(f"https://datadryad.org/api/v2/versions/{version}/download")
    files={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for name,h in pins.items():
            members=[v for v in z.infolist() if not v.is_dir() and Path(v.filename).name==name]
            assert len(members)==1 and members[0].file_size<20_000_000
            x=z.read(members[0]);assert sha(x)==h,(key,name);files[name]=x
    return files,{"version_id":version,"archive_sha256":sha(b),"exact_member_sha256":pins}
def binary_count(x,n):
    v=int(round(x*n));assert abs(v/n-x)<EPS
    return v
def exact_margin(groups,observed):
    # Distribution of joint errors under random assignment of second-trial
    # labels within the fixed first/second-error margins of every stratum.
    p=np.ones(1)
    for n,a,b in groups:
        v=hypergeom.pmf(np.arange(min(a,b)+1),n,a,b)
        assert abs(v.sum()-1)<EPS;p=np.convolve(p,v)
    assert abs(p.sum()-1)<1e-10
    k=np.arange(len(p));mu=float(k@p)
    return {"observed_joint_errors":observed,"expected_joint_errors":mu,
            "upper_tail_inclusive":float(p[k>=observed].sum()),
            "centered_two_sided_tail":float(p[abs(k-mu)>=abs(observed-mu)-EPS].sum())}
def receipt_audit(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==RECEIPT_SHA
    with zipfile.ZipFile(path) as z:r=json.loads(z.read("olfaction.json"))
    a=r["learning"];out=[]
    for p in [a["primary_first_two_unrewarded_probes"],*a["remaining_adjacent_pair_diagnostics"]]:
        q=p["pooled"];n=q["complete_pairs"];g=p["by_caste"]
        assert sum(v["complete_pairs"] for v in g.values())==n
        w=sum(v["complete_pairs"]/n*v["excess_both_error"] for v in g.values())
        counts=[(v["complete_pairs"],binary_count(v["first_error"],v["complete_pairs"]),binary_count(v["second_error"],v["complete_pairs"])) for v in g.values()]
        observed=binary_count(q["both_error"],n)
        out.append({"pair":p["trial_pair"],"complete_pairs":n,"total_excess":q["excess_both_error"],
                    "within_caste_excess":w,"between_caste_excess":q["excess_both_error"]-w,
                    "caste_exact_reference":exact_margin(counts,observed)})
    assert np.allclose([v["caste_exact_reference"]["upper_tail_inclusive"] for v in out],[.0907138363235832,.10534276931417777,.23561785911830982,.3154378482195185,.5823741312698375],atol=EPS,rtol=0)
    # Unconditional outcomes, not inferred deliberate abstention. The raw
    # ledger's conditional accuracy and known denominator identify counts.
    concentrations={}
    for key in ("field_concentration_response","maze_sensitivity"):
        rows=[]
        for v in r[key]:
            n=v["rows"];missing=v["no_response"];responded=n-missing
            err=binary_count(v["error_among_responded"],responded)
            rows.append({"caste":v["caste"],"concentration":float(v["concentration_label"]),"n":n,"correct":(responded-err)/n,"incorrect":err/n,"nonresponse":missing/n,"conditional_error":v["error_among_responded"],"median_choice_latency":v.get("choice_latency_median_seconds")})
        concentrations[key]=rows
    # 2 missing second responses; first error known for one of them.
    # Logical sensitivity only, no imputation of nonparticipation.
    b=[]
    for x,y in itertools.product((0,1),repeat=2):
        b.append((6+x)/97-16*(17+x+y)/97**2)
    return {"pairs":out,"first_pair_missing_second_error_sensitivity_bounds":[min(b),max(b)],"concentration_outcomes":concentrations,"published_cohort_not_replayed":True}
def exact_pair(d,first,second,groups):
    a=d[d.trial.eq(first)].set_index("id");b=d[d.trial.eq(second)].set_index("id")
    assert a.index.is_unique and b.index.is_unique
    q=a[["error",*groups]].join(b[["error",*groups]],how="inner",lsuffix="_1",rsuffix="_2")
    for g in groups:assert q[g+"_1"].eq(q[g+"_2"]).all()
    x=q.dropna(subset=["error_1","error_2"]);z={"both_trial_rows":len(q),"complete_pairs":len(x),"nonresponse_rows":len(q)-len(x)}
    if not len(x):return z
    z["pooled"]=pair_stats(x.error_1,x.error_2)
    for label,keys in [("caste",["type_1"]),("all_documented_strata",[v+"_1" for v in groups])]:
        if not set(keys)<=set(x):continue
        counts=[]
        for _,v in x.groupby(keys,dropna=False):
            counts.append((len(v),int(v.error_1.sum()),int(v.error_2.sum())))
        z[label+"_conditional"]=exact_margin(counts,int((x.error_1*x.error_2).sum()))
        z[label+"_conditional"]["strata"]=len(counts)
        z[label+"_conditional"]["excess_probability"]=(z[label+"_conditional"]["observed_joint_errors"]-z[label+"_conditional"]["expected_joint_errors"])/len(x)
    return z
def individual_reference(d,blocks):
    # Conditional on each individual's observed response positions and
    # error count within a fixed trial block, all placements are uniform.
    # Sum true adjacent-error counts. Exact finite reference via convolution;
    # no independent treatment of multiple trial pairs from the same bee.
    dist=np.ones(1);obs=0;opportunities=0;units=0;movable=0;ids=set()
    for name,q in d.groupby("id",sort=True):
        for lo,hi in blocks:
            v=q[q.trial.between(lo,hi)&q.error.notna()].sort_values("trial")
            t=v.trial.to_numpy(int);y=v.error.to_numpy(int)
            n=len(t);f=int(y.sum())
            if n<2:continue
            adj=np.flatnonzero(np.diff(t)==1);k=len(adj)
            if k==0:continue
            hit=int((y[adj]*y[adj+1]).sum());obs+=hit;opportunities+=k
            units+=1;ids.add(name)
            mass=np.zeros(k+1);w=0
            for pick in itertools.combinations(range(n),f):
                a=np.zeros(n,int);a[list(pick)]=1
                mass[int((a[adj]*a[adj+1]).sum())]+=1;w+=1
            mass/=w;assert abs(mass.sum()-1)<EPS
            if np.count_nonzero(mass>EPS)>1:movable+=1
            dist=np.convolve(dist,mass)
    if opportunities==0:return {"status":"no_support"}
    k=np.arange(len(dist));mu=float(k@dist);assert abs(dist.sum()-1)<1e-10
    return {"status":"descriptive_conditional","individuals":len(ids),"individual_blocks":units,"movable_individual_blocks":movable,
            "adjacent_complete_opportunities":opportunities,"observed_adjacent_double_errors":obs,"expected_adjacent_double_errors":mu,
            "excess_per_complete_adjacent_opportunity":(obs-mu)/opportunities,
            "upper_tail_inclusive":float(dist[k>=obs].sum()),
            "centered_two_sided_tail":float(dist[abs(k-mu)>=abs(obs-mu)-EPS].sum()),
            "conditioned_on_individual_errors_and_response_mask":True,"trial_margins_not_fixed":True,
            "exchangeability_within_blocks_assumed":True}
def series_summary(d,blocks,condition):
    assert not d.duplicated(["id","trial"]).any()
    out={"individuals":d.id.nunique(),"rows":len(d),"responded":int(d.error.notna().sum()),
         "nonresponse":int(d.error.isna().sum()),"individuals_by_caste":d.groupby("type").id.nunique().to_dict(),
         "trial_specific_error":{str(k):{"responded":int(v.error.notna().sum()),"error":float(v.error.mean()) if v.error.notna().any() else None} for k,v in d.groupby("trial")},
         "adjacency_given_individual_error_totals":individual_reference(d,blocks),
         "by_caste_adjacency":{str(k):individual_reference(v,blocks) for k,v in d.groupby("type")},
         "first_pair":exact_pair(d,1,2,condition)}
    return out
def olfaction(files):
    d=table(files["Fieldwork_learning_trials_manuscript_data.csv"])
    d["id"]=clean_id(d,["date","bee_no"]);d["trial"]=integer(d.test);d["error"]=1-binary(d.response)
    assert (d.id.nunique(),len(d),int(d.error.notna().sum()))==(97,582,557)
    assert not d.duplicated(["id","trial"]).any() and d.trial.between(1,6).all()
    for k in ("species","type","site_type","scent"):
        assert d.groupby("id")[k].nunique().le(1).all()
    for k in ("no_correct","no_incorrect","total_choices"):
        v=pd.to_numeric(d[k],errors="coerce");assert v.notna().all()
        assert d.groupby("id")[k].nunique().le(1).all()
        # Source aggregate agreement is audited rather than forced:
        # published/recorded rows can differ in analysis eligibility.
    first=d.groupby("id").first();c=d.groupby("id").error
    report={"correct_aggregate_mismatches":int((pd.to_numeric(first.no_correct)-(c.count()-c.sum())).ne(0).sum()),
            "incorrect_aggregate_mismatches":int((pd.to_numeric(first.no_incorrect)-c.sum()).ne(0).sum()),
            "choice_aggregate_mismatches":int((pd.to_numeric(first.total_choices)-c.count()).ne(0).sum())}
    out={"raw_species_caste_counts":d.groupby(["species","type"]).id.nunique().reset_index(name="individuals").to_dict("records"),"aggregate_audit":report,
         "raw":series_summary(d,[(1,6)],["type","site_type","scent"])}
    accepted={"bombus_vosnesenskii","b_vosnesenskii","vosnesenskii"}
    q=d[d.species.map(norm).isin(accepted)].copy()
    out["target_species_counts"]=q.groupby("type").id.nunique().to_dict()
    # Article reports 48 queens,44 workers, and excludes 4/3 with fewer
    # than 4 responses. Never drop unidentified extras to force counts.
    if out["target_species_counts"]=={"queen":48,"worker":44}:
        keep=q.groupby("id").error.count();q=q[q.id.isin(keep[keep>=4].index)]
        out["published_protocol_counts"]=q.groupby("type").id.nunique().to_dict()
        out["published_counts_replayed"]=out["published_protocol_counts"]=={"queen":44,"worker":41}
        out["target_species_ge4_response"]=series_summary(q,[(1,6)],["type","site_type","scent"])
    else:
        out["published_counts_replayed"]=False
        out["species_selection_status"]="unresolved_exact_species_labels_or_cohort_counts"
    # Print only filter-related lines of public code for diagnosis, not
    # any data rows, path containing private user details, or IDs.
    src=files["Analyses_and_figures_dryad.R"].decode("utf-8-sig",errors="replace")
    out["author_filter_snippets"]=[x.strip()[:240] for x in src.splitlines() if re.search(r"filter|subset",x,re.I) and re.search(r"species|vosnesenskii|total_choices|bee_type|sensitivity",x,re.I)][:40]
    return out
def visual_gloss(files):
    out={}
    for name in ("B","C"):
        d=table(files[f"raw_data_plot_panel_{name}.csv"]);assert len(d)==25
        d["id"]=clean_id(d,["colony_id","date","bee_id"]);assert d.id.is_unique
        cols=[f"individual_training_visit{i}" for i in range(1,81)]
        x=np.column_stack([binary(d[k]).to_numpy(float) for k in cols])
        # Blanks after reaching criterion are structural censoring.
        for y in x:
            good=np.flatnonzero(np.isfinite(y));assert np.array_equal(good,np.arange(len(good)))
        n=np.isfinite(x).sum(1);reward=np.nansum(x,axis=1)
        assert (n>=40).all()
        a=pd.DataFrame({"id":np.repeat(d.id.to_numpy(),40),"type":name,
                        "trial":np.tile(np.arange(1,41),len(d)),"error":1-x[:,:40].ravel()})
        assert a.error.notna().all()
        out[name]={"individuals":len(d),"colonies":int(d.colony_id.nunique()),
                   "training_visits_min_median_max":[float(v) for v in np.quantile(n,[0,.5,1])],
                   "rewarded_visits_counts":collections.Counter(int(v) for v in reward),
                   "all_40_visit_window":True,
                   "first_40_error":float(a.error.mean()),
                   "block_specific_error":{str(i):float(a.loc[a.trial.between(i,i+9),"error"].mean()) for i in (1,11,21,31)},
                   "individual_conditioned_adjacency":individual_reference(a,[(i,i+9) for i in (1,11,21,31)]),
                   "reinforced_training_not_unrewarded_probe":True,
                   "not_fine_color_discrimination_or_detection_panel":True}
    return out
def visual_caste(files):
    # Source workbook lacks a README specifying Test_response_type codes.
    # Do not guess whether arbitrary values are first choices or approach
    # types. Audit exact mapping to raw TC columns and original 0/1 tests.
    w=pd.ExcelFile(io.BytesIO(files["alldata_for_submission.xlsx"]),engine="openpyxl")
    out={}
    for key in ("allrawdata","R_test","R_lab data"):
        d=pd.read_excel(w,sheet_name=key,dtype=str,keep_default_na=False)
        d.columns=[norm(k) for k in d.columns];assert len(d.columns)==len(set(d.columns))
        a={"rows":len(d),"columns":list(d.columns)}
        for k in ("bee_species","bee_type","test_response_type","response","test_choice_no","kept","trial_type","correct","bee","tc_1","tc_2","test_1","test_2"):
            if k in d:a[k+"_labels"]={str(v):int(n) for v,n in d[k].str.strip().value_counts().head(25).items()}
        out[key]=a
    d=pd.read_excel(w,sheet_name="R_test",dtype=str,keep_default_na=False);d.columns=[norm(k) for k in d.columns]
    req={"date_numeric","beeid","bee_species","bee_type","location","color_trained_to","test_choice_no","test_response_type","response"}
    assert req<=set(d)
    # Explicit response type "correct", "correct_incorrect" or "tc"
    # must be corroborated by the original wide TC trial columns before
    # any biological comparison. Report actual mapping candidates only.
    out["status"]="schema_semantics_pending"
    raw=pd.read_excel(w,sheet_name="allrawdata",dtype=str,keep_default_na=False);raw.columns=[norm(k) for k in raw.columns]
    candidates=[]
    for label,g in d.groupby("test_response_type"):
        try:
            v=binary(g.response);t=integer(g.test_choice_no)
        except (ValueError,AssertionError):continue
        q=g.assign(trial=t,correct=v)
        if not q.trial.between(1,10).all() or q.duplicated(["date_numeric","beeid","trial"]).any():continue
        k=q[q.trial.between(1,6)].copy()
        a=raw[["date_numeric","beeid",*[f"tc_{i}" for i in range(1,7)]]].copy()
        if a.duplicated(["date_numeric","beeid"]).any():
            # Blank rows in raw table are not subjects.
            a=a[a.date_numeric.str.strip().ne("")&a.beeid.str.strip().ne("")]
        if a.duplicated(["date_numeric","beeid"]).any():continue
        a=a.melt(id_vars=["date_numeric","beeid"],var_name="col",value_name="wide")
        a["trial"]=a.col.str.extract(r"(\d+)$").astype(int)
        try:a["wide_correct"]=binary(a.wide)
        except (ValueError,AssertionError):continue
        z=k.merge(a[["date_numeric","beeid","trial","wide_correct"]],on=["date_numeric","beeid","trial"],how="left",validate="1:1")
        n=int((z.correct.notna()&z.wide_correct.notna()).sum())
        mismatch=int((z.correct.notna()&z.wide_correct.notna()&z.correct.ne(z.wide_correct)).sum())
        candidates.append({"response_type":str(label),"rows_first6":len(z),"binary_nonmissing":int(z.correct.notna().sum()),"wide_complete_matches":n,"wide_mismatches":mismatch})
    out["wide_TC_crosscheck"]=candidates
    # No effect claimed until the controlled response-type semantics have
    # been explicitly audited; report only source labels and crosschecks.
    return out
def self_test():
    p=exact_margin([(4,2,2)],2);assert abs(p["upper_tail_inclusive"]-1/6)<EPS
    d=pd.DataFrame({"id":["x"]*4,"trial":[1,2,3,4],"error":[1,1,0,0]})
    o=individual_reference(d,[(1,4)])
    assert o["observed_adjacent_double_errors"]==1 and abs(o["expected_adjacent_double_errors"]-.5)<EPS
    assert abs(o["upper_tail_inclusive"]-.5)<EPS
    # Missing trial cannot be bridged as an adjacent choice.
    q=d.copy();q.loc[1,"error"]=np.nan
    assert individual_reference(q,[(1,4)])["adjacent_complete_opportunities"]==1
    print("STAGE157_SELF_TEST_PASS",flush=True)
def run():
    p=argparse.ArgumentParser();p.add_argument("--mode",choices=["receipt",*PINS],required=True);p.add_argument("--receipt",type=Path);p.add_argument("--outdir",type=Path,required=True);a=p.parse_args();self_test()
    a.outdir.mkdir(parents=True,exist_ok=True)
    if a.mode=="receipt":r=receipt_audit(a.receipt)
    else:
        f,receipt=archive(a.mode);r={"source_receipt":receipt,"analysis":globals()[a.mode](f)}
    r.update(no_raw_individual_data_exported=True,no_same_encounter_or_cross_modal_error_calibration=True,no_actual_fitness_or_isolated_query_cost_claim=True)
    (a.outdir/f"stage157_{a.mode}.json").write_text(json.dumps(r,indent=2,allow_nan=False,default=lambda v:v.item() if hasattr(v,"item") else str(v))+"\n")
    print("STAGE157_RESULT",a.mode,json.dumps(r,allow_nan=False,default=lambda v:v.item() if hasattr(v,"item") else str(v)),flush=True)
if __name__=="__main__":run()
