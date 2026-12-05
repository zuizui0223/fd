"""One measured case: train-only complementarity of recorded plant visitors.
Not a cross-genus test, flower availability model, or effective pollination.
"""
import argparse,collections,hashlib,io,json,zipfile,re
from pathlib import Path
import numpy as np
import pandas as pd
from external_north_american_measured_intake import get,API
from external_hiraiwa_link_provenance import H24,sha
PINS={
"Working_spreadsheet_ITV_1819212223_v2.xlsx":"a4135ea45aaea25900b2311a4719c383c5bf9b854f2e8add9af403e3d7934093",
"Different_phenology_ranges_using_phenology_data.csv":"30622687d7225b0631ab2f6d2c20a082b14cdefdb8f2cafabe12ee9eef89da1b",
"Different_elevation_ranges_using_phenology_data.csv":"255fa8d82b2bd84b46a22025ea27948a2419bc3b77970785459df938399c7d09"}
MIN_TRAIN_WINDOWS=8
MIN_TEST_WINDOWS=3
MIN_PLANT_STRATA=3
MIN_PLANTS=5
MIN_YEARS=4
MIN_PLANTS_PER_YEAR=3
MIN_PLANT_YEAR=20
CLOSE=.50
BAND=.25
KEYS=("train_gain","test_coverage_high","test_coverage_low","test_gain",
      "test_marginal","test_covariance","train_distance_high","train_distance_low")
def norm(x):
    # Formatting only; no fuzzy mapping, synonym resolution or genus assignment.
    return " ".join(str(x).strip().replace("_"," ").split())
def source():
    raw=get(API+"versions/374609/download",15_000_000)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        f={Path(i.filename).name:z.read(i) for i in z.infolist() if not i.is_dir()}
    for k,v in PINS.items():assert sha(f[k])==v
    q=pd.read_excel(io.BytesIO(f[next(k for k in PINS if k.endswith(".xlsx"))]),engine="openpyxl",dtype=object)
    a=pd.read_csv(io.BytesIO(f["Different_phenology_ranges_using_phenology_data.csv"]),dtype=str)
    b=pd.read_csv(io.BytesIO(f["Different_elevation_ranges_using_phenology_data.csv"]),dtype=str)
    assert len(q)==1246 and q.Sample_No.notna().all() and q.Sample_No.is_unique
    def keys(t):
        x=[(int(y),norm(s)) for y,s in zip(t.Year,t.Species)]
        assert len(x)==len(set(x))==50
        return set(x)
    k=keys(a);assert k==keys(b)
    q["plant"]=q.Corrected_Flower_Species_ID2.map(norm)
    q["bee"]=q.Bombus_Species.astype(str).str.strip()
    q["caste"]=q.Caste_Assigned_CT.astype(str).str.strip()
    q["year"]=pd.to_numeric(q.Year,errors="raise").astype(int)
    day=pd.to_numeric(q.DOY,errors="raise")
    assert np.isfinite(day).all() and day.between(1,366).all() and np.equal(day,np.floor(day)).all()
    q["window"]=(day//14).astype(int)
    q["plot"]=q.Sub_Transect.astype(str).str.strip()
    assert q["plot"].ne("").all() and q.bee.ne("").all() and q.caste.isin(["W","Q","D"]).all()
    for c in ("ITD_mm","Head_width_mm","Wing_length_mm"):
        q[c]=pd.to_numeric(q[c],errors="raise")
        assert np.isfinite(q[c]).all() and q[c].gt(0).all()
    assert q.Activity_Flying_Foraging.eq("Foraging").all() and q.Catch_Y_N.eq("Y").all()
    assert pd.to_numeric(q.Bombus_Species_Certainty,errors="raise").ge(2).all()
    assert q.SD3_outliers.eq("N").all()
    # Published Methods 2.3 states a minimum sample size of 20 per
    # species. Apply it to the full published workbook, before restriction
    # to the ten focal plant labels. Also report the alternative focal-only
    # count rule's agreement; do not choose a rule based on effect.
    full_counts=q.bee.value_counts()
    eligible_full=set(full_counts[full_counts>=20].index)
    q=q.loc[[(y,s) in k for y,s in zip(q.year,q.plant)]].copy()
    # Published Methods 2.3 requires completeness on all four original
    # traits; the prementum is estimated, not directly measured. Use only
    # its completeness for cohort admission, never for the new predictor.
    # Do not infer that social parasites must be excluded to match 1150.
    n_before=len(q)
    plant_counts_before={str(k):int(v) for k,v in q.plant.value_counts().items()}
    bee_counts_before={str(k):int(v) for k,v in q.bee.value_counts().items()}
    p4=pd.to_numeric(q.Estimated_prementum_length_mm,errors="coerce")
    complete=np.isfinite(p4)&p4.gt(0)
    excluded=q.loc[~complete]
    q=q.loc[complete].copy()
    before_min=len(q)
    focal_counts=q.bee.value_counts()
    eligible_focal=set(focal_counts[focal_counts>=20].index)
    excluded_low=q.loc[~q.bee.isin(eligible_full)]
    rules_agree=bool((q.bee.isin(eligible_full)==q.bee.isin(eligible_focal)).all())
    q=q.loc[q.bee.isin(eligible_full)].copy()
    audit={"original_rows":1246,"focal_rows_before_four_trait_gate":n_before,
           "plant_counts_before":plant_counts_before,"bee_counts_before":bee_counts_before,
           "excluded_missing_or_nonpositive_estimated_prementum":int((~complete).sum()),
           "excluded_visitor_label_counts":{str(k):int(v) for k,v in excluded.bee.value_counts().items()},
           "excluded_social_category_counts":{str(k):int(v) for k,v in excluded.Social_parasitic.value_counts().items()},
           "full_workbook_bee_counts":{str(k):int(v) for k,v in full_counts.items()},
           "focal_rows_before_min_species_count":before_min,
           "excluded_low_sample_bee_labels":{str(k):int(v) for k,v in excluded_low.bee.value_counts().items()},
           "min_species_count":20,"full_and_focal_count_rules_agree_on_focal_rows":rules_agree,
           "focal_rows":len(q),"focal_plant_labels":q.plant.nunique(),"years":q.year.nunique(),
           "bee_labels":q.bee.nunique(),"plant_counts_after":{str(k):int(v) for k,v in q.plant.value_counts().items()},
           "bee_counts_after":{str(k):int(v) for k,v in q.bee.value_counts().items()},
           "literal_format_only":True,"all_published_10_plant_years":len(k),"member_pins":PINS,
           "replays_published_1150":bool(rules_agree and len(q)==1150 and q.plant.nunique()==10 and q.bee.nunique()==8 and q.year.nunique()==5 and q.plant.value_counts().min()>=20),
           "measured_ITD_only_primary":True,"estimated_prementum_not_used_as_predictor":True}
    return q,audit
def traits(train):
    # Remove training caste medians from log ITD; one species-label proxy.
    # Caste composition is not assumed invariant or physiological function.
    z=np.log(train.ITD_mm.to_numpy(float))
    r=z-pd.Series(z,index=train.index).groupby(train.caste).transform("median").to_numpy()
    sd=float(np.std(r))
    if sd<=1e-12:return {}
    t=train.assign(residual=r/sd)
    n=t.groupby("bee").agg(n=("residual","size"),years=("year","nunique"),trait=("residual","mean"))
    return n.loc[(n.n>=5)&(n.years>=2),"trait"].to_dict()
def window_sets(q):
    return [set(g.bee) for _,g in q.groupby(["year","plot","window"],sort=True)]
def train_strata(train,trait):
    windows=window_sets(train)
    if len(windows)<MIN_TRAIN_WINDOWS:return [],len(windows)
    counts=train.groupby("bee").size()
    names=sorted(s for s,n in counts.items() if n>=3 and s in trait)
    if len(names)<3:return [],len(windows)
    obs={s:np.array([s in w for w in windows],bool) for s in names}
    strata=[]
    for a in names:
        groups=collections.defaultdict(list)
        for s in names:
            if s==a:continue
            d=abs(trait[s]-trait[a])
            if d>CLOSE+1e-12:continue
            k=(int(obs[s].sum()),min(int(np.floor(d/BAND+1e-10)),1))
            groups[k].append(s)
        for group in groups.values():
            if len(group)<2:continue
            cover={s:int((obs[a]|obs[s]).sum()) for s in group}
            lo=min(cover.values());hi=max(cover.values())
            if lo==hi:continue
            high=tuple(s for s in group if cover[s]==hi);low=tuple(s for s in group if cover[s]==lo)
            # Equal second-candidate training marginal record count; common anchor.
            assert len({int(obs[s].sum()) for s in high+low})==1
            strata.append((a,high,low,(hi-lo)/len(windows),
                float(np.mean([abs(trait[s]-trait[a]) for s in high])),
                float(np.mean([abs(trait[s]-trait[a]) for s in low]))))
    return strata,len(windows)
def coverage(anchor,group,windows):
    a=np.array([anchor not in w for w in windows],float)
    vals=[]
    for s in group:
        b=np.array([s not in w for w in windows],float)
        joint=float((a*b).mean());marg=float(a.mean()*b.mean());cov=joint-marg
        vals.append([1-joint,marg,cov])
    return np.mean(vals,axis=0)
def test_strata(strata,test):
    windows=window_sets(test)
    if len(windows)<MIN_TEST_WINDOWS:return None,len(windows)
    vals=[]
    for a,hi,lo,train_gain,dh,dl in strata:
        h=coverage(a,hi,windows);l=coverage(a,lo,windows)
        g=h[0]-l[0];m=l[1]-h[1];c=l[2]-h[2]
        assert abs(g-m-c)<1e-12
        vals.append([train_gain,h[0],l[0],g,m,c,dh,dl])
    if len(vals)<MIN_PLANT_STRATA:return None,len(windows)
    return np.mean(vals,axis=0),len(windows)
def run(q):
    rows=[];flow=[]
    for y in sorted(q.year.unique()):
        train=q[q.year!=y];test=q[q.year==y];t=traits(train)
        counts={"year":int(y),"train_trait_labels":len(t),"plant_labels":int(q.plant.nunique()),
                "training_supported_plants":0,"training_strata":0,"scored_plant_years":0,"scored_strata":0,"test_windows":0}
        for p in sorted(q.plant.unique()):
            s,n=train_strata(train[train.plant==p],t)
            if len(s)<MIN_PLANT_STRATA:continue
            counts["training_supported_plants"]+=1;counts["training_strata"]+=len(s)
            v,k=test_strata(s,test[test.plant==p])
            if v is None:continue
            rows.append((p,int(y),v));counts["scored_plant_years"]+=1;counts["scored_strata"]+=len(s);counts["test_windows"]+=k
        flow.append(counts)
    by=collections.defaultdict(list)
    for p,y,v in rows:by[p].append(v)
    qual=[r for r in flow if r["scored_plant_years"]>=MIN_PLANTS_PER_YEAR]
    out={"status":"insufficient_support","flows":flow,"distinct_plants":len(by),"plant_year_units":len(rows),
         "qualifying_years":len(qual),"minimum_plants":MIN_PLANTS,"minimum_years":MIN_YEARS,
         "minimum_plant_year_units":MIN_PLANT_YEAR,"no_independent_replicate_or_actual_function_claim":True}
    if len(by)<MIN_PLANTS or len(qual)<MIN_YEARS or len(rows)<MIN_PLANT_YEAR:return out
    a=np.array([np.mean(v,axis=0) for p,v in sorted(by.items())]);v=a.mean(0)
    assert abs(v[3]-v[4]-v[5])<1e-12
    out.update(status="descriptive",means=dict(zip(KEYS,map(float,v))),
      positive_plants=int((a[:,3]>1e-12).sum()),
      leave_plant_range=[float(((a[:,3].sum()-a[:,3])/(len(a)-1)).min()),float(((a[:,3].sum()-a[:,3])/(len(a)-1)).max())],
      year_means={str(y):dict(zip(KEYS,map(float,np.mean([v for p,z,v in rows if z==y],axis=0)))) for y in sorted({y for _,y,_ in rows})})
    return out
def hiraiwa_headers():
    # Pinned original public workbook and code; headers and explicit mapping
    # statements only, no original measurements or outcome values.
    b=get(API+"versions/11003/download",15_000_000)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=[x for x in z.namelist() if Path(x).name=="primary_data.xlsx"];assert len(names)==1
        wb=z.read(names[0])
    assert sha(wb)=="3c763e295484d440c3cc80bea55b303a592e440365b1f32d898cc9422c2a8126"
    x=pd.ExcelFile(io.BytesIO(wb),engine="openpyxl")
    known={"Fig.2, Fig.3, Fig.S2":3,"Fig.4":2,"Fig.5":2}
    assert set(x.sheet_names)==set(known)
    headers={s:{"header_row_zero_based":i,"headers":[str(v) if pd.notna(v) else "" for v in x.parse(s,header=None,dtype=object).iloc[i]]} for s,i in known.items()}
    raw=get("https://ndownloader.figshare.com/files/44120978",100000)
    assert hashlib.md5(raw).hexdigest()=="de20726bd7899b2c1a0bcc66f1543a71"
    # Only lines potentially documenting site aliases; no execution.
    pat=re.compile(r"hachijo|hitachi|hitachinaka|kozu|miyake|niijima|oshima|tateyama|ishihama|ibaraki|chiba",re.I)
    mapping=[l.strip()[:400] for l in raw.decode("utf-8-sig",errors="replace").splitlines() if pat.search(l) and "@" not in l][:40]
    return {"workbook_headers":headers,"source_code_site_alias_statements":mapping,"no_cross_study_join_inferred":True}
def self_test():
    assert norm("Vaccinium_myrtillus")=="Vaccinium myrtillus" and norm("Salix")=="Salix"
    w=[{"a","b"},{"a","b"},{"c"},{"c"}]
    h=coverage("a",["c"],w);l=coverage("a",["b"],w)
    assert np.allclose([h[0],l[0],l[1]-h[1],l[2]-h[2]],[1,.5,0,.5])
    # Choice made without test records; reversing test co-occurrence reverses gain.
    q=pd.DataFrame([{"year":2018,"plot":"p","window":i,"bee":s} for i,ss in enumerate(w*2) for s in ss])
    tr,n=train_strata(q,{"a":0.,"b":.1,"c":.1})
    a=[z for z in tr if z[0]=="a"];assert len(a)==1 and a[0][1]==("c",) and a[0][2]==("b",)
    assert np.isclose(coverage("a",["c"],[{"a","c"},{"a","c"},{"b"},{"b"}])[0]-
                      coverage("a",["b"],[{"a","c"},{"a","c"},{"b"},{"b"}])[0],-.5)
    assert json.loads(json.dumps({"gate":bool(np.bool_(True))},allow_nan=False))["gate"] is True
    print("CANTWELL_TEMPORAL_BACKUP_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if not a.self_test:
        q,audit=source()
        out={"cantwell_source":audit,"primary":run(q) if audit["replays_published_1150"] else {"status":"source_cohort_not_reproduced"}}
        try:out["hiraiwa_header_audit"]=hiraiwa_headers()
        except Exception as e:out["hiraiwa_header_audit"]={"status":"unresolved","error_type":type(e).__name__,"detail":str(e)[:300]}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_CANTWELL_TEMPORAL_BACKUP_RESULT",json.dumps(out,allow_nan=False),flush=True)
