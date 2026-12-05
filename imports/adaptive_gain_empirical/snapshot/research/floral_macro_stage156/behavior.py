#!/usr/bin/env python3
"""Admit original behavioral discrimination sources and estimate actual paired
choice-error persistence where the trial semantics are documented.
Not a calibration of same-flower repeated percepts or cross-cue covariance.
"""
import argparse,collections,csv,hashlib,io,itertools,json,re,sys,traceback,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError
import numpy as np,pandas as pd
API="https://datadryad.org/api/v2/"
EPS=1e-12;SEED=20261204;REPS=999
SOURCES={
 "olfaction":{"doi":"10.5061/dryad.wdbrv1649","date":"2026-03-23","title":"Bumblebee queens are better at olfactory learning and more sensitive to scents than workers",
 "files":["Fieldwork_learning_trials_manuscript_data.csv","Fieldwork_discrimination_trials_manuscript_data.csv","Y-maze_manuscript_data.csv","README.md","Analyses_and_figures_dryad.R"]},
 "visual_gloss":{"doi":"10.5061/dryad.5tb2rbph3","date":"2025-10-30","title":"Dynamic visual effects enhance flower conspicuousness but compromise colour perception",
 "files":["raw_data_plot_panel_A.csv","raw_data_plot_panel_B.csv","raw_data_plot_panel_C.csv","README.md"]},
 "visual_caste":{"doi":"10.5061/dryad.dfn2z3528","date":"2021-07-21","title":"Bumblebee queens learn better than workers",
 "files":["alldata_for_submission.xlsx"]},
 "stress":{"doi":"10.5281/zenodo.7807747","record":7807747,"title":"Cognitive scores of bees exposed to various environmental stressors",
 "files":{"Raw_data.csv":"f80f6d1145a4bf2c2260a2a5730255dc","README.md":"ad9373340837fd062b59bcd016b9fb52"}}
}
def sha(b):return hashlib.sha256(b).hexdigest()
def fetch(u,limit=20_000_000):
    with urlopen(Request(u,headers={"User-Agent":"adaptive-gain public behavioral-data audit"}),timeout=90) as f:
        b=f.read(limit+1)
    if not b or len(b)>limit:raise ValueError("empty or oversized public source")
    return b
def meta(u):
    b=fetch(u,5_000_000);return json.loads(b),sha(b)
def api(h):
    u=urljoin("https://datadryad.org",h)
    assert u.startswith(API)
    return u
def norm(s):return re.sub(r"[^a-z0-9]+","_",str(s).strip().casefold()).strip("_")
def acquire(key,out):
    s=SOURCES[key];out.update(doi=s["doi"],public_source_title=s["title"])
    if key=="stress":
        z,h=meta("https://zenodo.org/api/records/"+str(s["record"]))
        assert int(z["id"])==s["record"] and s["title"].casefold() in z["metadata"]["title"].casefold()
        out.update(record_id=s["record"],record_metadata_sha256=h,license=z["metadata"].get("license"),record_doi=z.get("doi"),source_file_metadata=[])
        listed={x["key"]:x for x in z["files"]};assert set(listed)==set(s["files"])
        files={}
        for k,pin in s["files"].items():
            x=listed[k];assert x["checksum"].lower()=="md5:"+pin
            out["source_file_metadata"].append({"name":k,"publisher_checksum":x["checksum"],"size":x.get("size")})
            u=x["links"]["self"];assert u.startswith("https://zenodo.org/")
            b=fetch(u);assert hashlib.md5(b).hexdigest()==pin and len(b)==x["size"]
            files[k]=b
    else:
        u=API+"datasets/"+quote("doi:"+s["doi"],safe="")
        m,h=meta(u)
        assert s["doi"].casefold() in str(m.get("identifier","")).casefold()
        # Source title and published release, not an anonymous mutable URL.
        assert norm(s["title"]) in norm(m["title"]) or norm(s["title"]).replace("colour","color") in norm(m["title"]).replace("colour","color")
        out.update(dataset_metadata_sha256=h,publisher_title=m.get("title"),publication_date=m.get("publicationDate"),license=m.get("license"),source_file_metadata=[])
        v=m.get("_links",{}).get("stash:version",{}).get("href","")
        if not re.search(r"/api/v2/versions/\d+$",v):
            vs,_=meta(u+"/versions");items=vs["_embedded"]["stash:versions"]
            v=max(items,key=lambda x:int(x.get("versionNumber",0)))["_links"]["self"]["href"]
        vu=api(v);vid=vu.rsplit("/",1)[-1];assert vid.isdigit()
        vm,vhash=meta(vu)
        out.update(version_id=vid,version_metadata_sha256=vhash,version_number=vm.get("versionNumber"),version_publication_date=vm.get("publicationDate"))
        dates={str(x)[:10] for x in (vm.get("publicationDate"),m.get("publicationDate")) if x}
        assert s["date"] in dates,("public release date drift",dates)
        f,fh=meta(vu+"/files");out["files_metadata_sha256"]=fh
        fs=f["_embedded"]["stash:files"];assert not f.get("_links",{}).get("next")
        listed={Path(str(x["path"])).name:x for x in fs};assert len(listed)==len(fs) and set(s["files"])<=set(listed)
        for k in s["files"]:
            x=listed[k];out["source_file_metadata"].append({"name":k,"digest_type":x["digestType"],"digest":x["digest"],"size":x.get("size"),"file_id":str(x.get("_links",{}).get("self",{}).get("href",""))})
        # Log metadata BEFORE fetching bytes so a restricted archive is
        # distinguishable from an absent dataset.
        print("STAGE156_METADATA",key,json.dumps(out,allow_nan=False),flush=True)
        b=fetch(vu+"/download");out["archive_sha256"]=sha(b);files={}
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for k in s["files"]:
                a=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==k]
                assert len(a)==1 and a[0].file_size<20_000_000
                raw=z.read(a[0]);x=listed[k];typ=str(x["digestType"]).lower().replace("-","")
                assert typ in ("md5","sha1","sha256","sha512") and hashlib.new(typ,raw).hexdigest().lower()==str(x["digest"]).lower()
                files[k]=raw
    out["member_pins"]={k:{"sha256":sha(v),"bytes":len(v),"publisher_digest_verified":True} for k,v in files.items()}
    out["status"]="source_verified"
    return files
def table(raw):
    txt=None
    for enc in ("utf-8-sig","cp1252"):
        try:txt=raw.decode(enc);break
        except UnicodeDecodeError:pass
    assert txt is not None
    opts=[]
    for sep in (",",";","\t"):
        try:rows=list(csv.reader(io.StringIO(txt),delimiter=sep,strict=True))
        except csv.Error:continue
        rows=[x for x in rows if any(v.strip() for v in x)]
        if len(rows)<2 or len(rows[0])<2 or any(len(x)!=len(rows[0]) for x in rows):continue
        h=[norm(v) or "unnamed_"+str(i) for i,v in enumerate(rows[0])]
        if len(h)!=len(set(h)):continue
        opts.append(pd.DataFrame(rows[1:],columns=h))
    assert len(opts)==1,("documented rectangular table parser",len(opts))
    return opts[0]
def info(d):
    return {"rows":len(d),"columns":list(d.columns),"missing_cells_by_column":{k:int(d[k].astype(str).str.strip().str.casefold().isin(["","na","nan","n/a"]).sum()) for k in d}}
def binary(x):
    y=x.astype(str).str.strip().str.casefold()
    missing=y.isin(["","na","nan","n/a"])
    v=pd.to_numeric(y.where(~missing),errors="coerce")
    assert (v.notna()|missing).all() and v.dropna().isin([0,1]).all(),("unknown response code",y[~(v.notna()|missing)].unique().tolist())
    return v
def integer(x):
    v=pd.to_numeric(x,errors="coerce")
    assert v.notna().all() and (v==np.floor(v)).all()
    return v.astype(int)
def clean_id(d,cols):
    for k in cols:assert d[k].astype(str).str.strip().str.casefold().isin(["","na","nan","n/a"]).sum()==0
    return d[cols].astype(str).agg("|".join,axis=1)
def pair_stats(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float);assert len(x)==len(y)>0
    a=float(x.mean());b=float(y.mean());j=float((x*y).mean());v=a*(1-a)*b*(1-b)
    return {"complete_pairs":len(x),"first_error":a,"second_error":b,"both_error":j,"independent_margin_reference":a*b,"excess_both_error":j-a*b,
            "error_phi":float((j-a*b)/np.sqrt(v)) if v>EPS else None,"second_error_given_first_error":float(j/a) if a>EPS else None,
            "second_error_given_first_correct":float((b-j)/(1-a)) if a<1-EPS else None}
def paired_trials(d,first,second):
    a=d[d.trial.eq(first)].set_index("id");b=d[d.trial.eq(second)].set_index("id")
    assert a.index.is_unique and b.index.is_unique
    z=a[["error","type","site_type","scent"]].join(b[["error","type","site_type","scent"]],how="inner",lsuffix="_1",rsuffix="_2")
    for k in ("type","site_type","scent"):assert z[k+"_1"].eq(z[k+"_2"]).all()
    p=z.dropna(subset=["error_1","error_2"]).copy()
    out={"trial_pair":[first,second],"both_trial_rows":len(z),"first_only_recorded":len(a.index.difference(b.index)),"second_only_recorded":len(b.index.difference(a.index)),
         "both_responded":len(p),"both_rows_with_any_no_response":len(z)-len(p),"first_no_response_in_pair":int(z.error_1.isna().sum()),"second_no_response_in_pair":int(z.error_2.isna().sum())}
    if not len(p):return out
    out["pooled"]=pair_stats(p.error_1,p.error_2);out["by_caste"]={str(k):pair_stats(v.error_1,v.error_2) for k,v in p.groupby("type_1")}
    groups=[v[["error_1","error_2"]].to_numpy(float) for _,v in p.groupby(["type_1","site_type_1","scent_1"]) if len(v)>=5]
    n=sum(map(len,groups));out["stratum_minimum_pairs"]=5;out["conditioned_pairs"]=n;out["conditioned_strata"]=len(groups)
    if n>=20 and len(groups)>=2:
        def cond(g):
            vals=[pair_stats(v[:,0],v[:,1]) for v in g]
            return float(sum(len(v)*o["excess_both_error"] for v,o in zip(g,vals))/sum(map(len,g)))
        obs=cond(groups);rng=np.random.default_rng(SEED)
        sim=[cond([v[rng.integers(0,len(v),len(v))] for v in groups]) for _ in range(REPS)]
        perm=[cond([np.column_stack([v[:,0],rng.permutation(v[:,1])]) for v in groups]) for _ in range(REPS)]
        out["conditioned_excess_both_error"]=obs;out["individual_pair_bootstrap_95"]=np.quantile(sim,[.025,.975]).tolist()
        out["fixed_margin_permutation_95"]=np.quantile(perm,[.025,.975]).tolist()
        out["conditional_association_not_mechanism"]=True
    return out
def olfaction(files,out):
    tables={}
    for k in [x for x in files if x.endswith(".csv")]:
        d=table(files[k]);tables[k]=d;out.setdefault("schema",{})[k]=info(d)
    d=tables["Fieldwork_learning_trials_manuscript_data.csv"].copy()
    req={"bee_no","date","species","type","site_type","scent","test","response"}
    assert req<=set(d)
    d["id"]=clean_id(d,["date","bee_no"]);d["trial"]=integer(d.test)
    out["field_learning_trial_labels"]=sorted(d.trial.unique().tolist())
    assert d.trial.between(1,6).all() and not d.duplicated(["id","trial"]).any()
    for k in ("species","type","site_type","scent"):
        assert d.groupby("id")[k].nunique().le(1).all()
    d["error"]=1-binary(d.response)
    out["learning"]={"individuals":int(d.id.nunique()),"trial_rows":len(d),"responded":int(d.error.notna().sum()),
        "no_response":int(d.error.isna().sum()),"individuals_by_caste":{str(k):int(v.id.nunique()) for k,v in d.groupby("type")},
        "source_trial_counts":{str(k):{"rows":len(v),"responded":int(v.error.notna().sum()),"error_among_responded":float(v.error.mean()) if v.error.notna().any() else None} for k,v in d.groupby("trial")},
        "primary_first_two_unrewarded_probes":paired_trials(d,1,2),
        "remaining_adjacent_pair_diagnostics":[paired_trials(d,i,i+1) for i in range(2,6)],
        "different_choices_not_same_encounter_retest":True}
    f=tables["Fieldwork_discrimination_trials_manuscript_data.csv"].copy()
    assert {"bee_no","date","type","disc_test","concentration","response"}<=set(f)
    f["id"]=clean_id(f,["date","bee_no"]);f["error"]=1-binary(f.response)
    out["field_concentration_response"]=[{"caste":str(k[0]),"concentration_label":str(k[1]),"individuals":int(v.id.nunique()),"rows":len(v),
        "no_response":int(v.error.isna().sum()),"error_among_responded":float(v.error.mean()) if v.error.notna().any() else None} for k,v in f.groupby(["type","concentration"])]
    y=tables["Y-maze_manuscript_data.csv"].copy()
    assert {"bee_id","bee_type","date","colony","trial_type","trial_number","linalool_concentration","correct","head_turns","choice_latency"}<=set(y)
    y["id"]=clean_id(y,["colony","date","bee_id"]);y["error"]=1-binary(y.correct)
    out["maze_trial_types"]=y.trial_type.value_counts().to_dict()
    # Only the documented sensitivity phase, not training or no-choice timeouts.
    s=y[y.trial_type.str.strip().str.casefold().isin(["sensitivity","sensitivity trials","sensitivity trial"])].copy()
    if len(s)==0:
        out["maze_status"]="unresolved_sensitivity_label";return
    s["latency"]=pd.to_numeric(s.choice_latency,errors="coerce")
    out["maze_sensitivity"]=[]
    for k,v in s.groupby(["bee_type","linalool_concentration"]):
        q=v[v.error.notna()&v.latency.notna()&v.latency.ge(0)&np.isfinite(v.latency)]
        out["maze_sensitivity"].append({"caste":str(k[0]),"concentration_label":str(k[1]),"individuals":int(v.id.nunique()),"rows":len(v),"no_response":int(v.error.isna().sum()),
            "error_among_responded":float(v.error.mean()) if v.error.notna().any() else None,"observed_choice_latency_n":len(q),"choice_latency_median_seconds":float(q.latency.median()) if len(q) else None,
            "correct_latency_median":float(q.loc[q.error.eq(0),"latency"].median()) if q.error.eq(0).any() else None,
            "incorrect_latency_median":float(q.loc[q.error.eq(1),"latency"].median()) if q.error.eq(1).any() else None})
    out["maze_status"]="descriptive";out["latency_not_isolated_cue_cost"]=True
    out["status"]="source_verified_trial_diagnostic"
def other(key,files,out):
    if key=="visual_caste":
        import openpyxl
        w=openpyxl.load_workbook(io.BytesIO(files["alldata_for_submission.xlsx"]),read_only=True,data_only=True)
        out["workbook_schema"]=[]
        for s in w:
            # Column/header audit only; do not interpret blank/criterion rows.
            head=list(next(s.iter_rows(min_row=1,max_row=1,values_only=True),()))
            out["workbook_schema"].append({"sheet":s.title,"max_row":s.max_row,"max_column":s.max_column,"first_row_header":[str(v)[:100] if v is not None else None for v in head[:120]]})
    else:
        for k,v in files.items():
            if k.endswith(".csv"):
                d=table(v);out.setdefault("schema",{})[k]=info(d)
        if key=="stress":
            # Only the author-provided README defines whether a score has
            # an exact trial denominator. Do not infer trial counts from maxima.
            out["readme"]=files["README.md"].decode("utf-8-sig",errors="replace")[:5000]
            out["known_trial_denominator_not_assumed"]=True
        else:
            out["criterion_censoring_must_be_preserved"]=True
    out["status"]="source_verified_schema_only"
def self_test():
    x=np.array([1.,1.,0.,0.]);y=x.copy();s=pair_stats(x,y)
    assert abs(s["both_error"]-.5)<EPS and abs(s["excess_both_error"]-.25)<EPS and abs(s["error_phi"]-1)<EPS
    ref=np.mean([np.mean(x*np.array(v)) for v in set(itertools.permutations(y))])
    assert abs(ref-s["independent_margin_reference"])<EPS
    # Aggregate scores alone identify a random pair only if the number
    # of completed opportunities is known, never temporal ordering.
    x=np.array([1,0,1,1]);assert abs(np.mean([x[i]*x[j] for i,j in itertools.combinations(range(4),2)])-int(x.sum())*(int(x.sum())-1)/(4*3))<EPS
    print("STAGE156_SELF_TEST_PASS",flush=True)
def run(key,outdir):
    self_test();outdir.mkdir(parents=True,exist_ok=True)
    out={"source":key,"status":"not_started","no_raw_individual_data_exported":True,"no_cross_modal_error_correlation_identified":True,"no_fitness_or_actual_cue_cost_claim":True}
    try:
        files=acquire(key,out)
        if key=="olfaction":olfaction(files,out)
        else:other(key,files,out)
    except Exception as e:
        out["status"]="source_or_schema_blocked";out["error_type"]=type(e).__name__;out["error"]=str(e)[:1000]
        traceback.print_exc()
    (outdir/(key+".json")).write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x))+"\n")
    print("STAGE156_RECEIPT",key,json.dumps(out,allow_nan=False,default=lambda x:x.item() if hasattr(x,"item") else str(x)),flush=True)
    # Admission failure is a recorded negative source outcome, never a
    # successful empirical estimate. Fail CI explicitly if source blocked.
    if out["status"]=="source_or_schema_blocked":raise SystemExit(2)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--source",choices=SOURCES);p.add_argument("--outdir",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    if a.self_test:self_test()
    else:run(a.source,a.outdir)
