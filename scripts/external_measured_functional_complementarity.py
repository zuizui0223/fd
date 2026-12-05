"""Measured functional bridge: two separate, descriptive source estimands.

Foldesi: similarity of published bias-corrected SVD log response ratios,
not raw pollen counts or certified common-reference pairwise effect sizes.
Zhao: retrospective exact visit-window marginal matching of candidate pairs,
not actual temporal prediction, pollination efficacy or independent landscapes.
"""
import argparse,collections,hashlib,io,itertools,json,re,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from external_north_american_measured_intake import get,API
ROOT=Path(__file__).resolve().parents[1]
RECEIPT=ROOT/"results/20261203_regional_lineage_shock/functional_bridge_multisource_intake_verified_job_log.json"
F_KEYS=("near_size_gap","far_size_gap","near_response_gap","far_response_gap",
        "far_minus_near_response_gap","near_candidate_variance","far_candidate_variance")
Z_KEYS=("same_coverage","mixed_coverage","mixed_minus_same","same_pair_covariance","mixed_pair_covariance",
        "same_rank_gap","mixed_rank_gap","same_midrank","mixed_midrank",
        "same_mean_proboscis_mm","mixed_mean_proboscis_mm",
        "same_tube_mismatch_mm","mixed_tube_mismatch_mm","first_record_fraction","second_record_fraction",
        "matched_strata","same_pairs","mixed_pairs")
def fmt(s):
    return " ".join(str(s).strip().replace("_"," ").split())
def genus(s):
    # Exact unqualified binomial syntax only; no guessed genera from
    # abbreviated, numbered, family or unnamed morphospecies labels.
    s=fmt(s)
    m=re.fullmatch(r"([A-Z][a-zA-Z-]+) ([a-z][a-z-]+)",s)
    if not m or m[2].casefold() in {"sp","spp","cf","aff","unknown","unidentified","indet","species","morphospecies"}:return None
    return m[1]
def numeric(s):
    return pd.to_numeric(s,errors="coerce")
def source(label):
    old=json.loads(RECEIPT.read_text())["result"]["sources"][label]
    assert old["status"]=="publisher_files_audited"
    vid=old["version_id"]
    raw=get(API+"versions/"+vid+"/download",15000000)
    d={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for x in z.infolist():
            if x.is_dir():continue
            k=Path(x.filename).name
            assert k not in d and x.file_size<=15000000
            d[k]=z.read(x)
    pins={Path(f["path"]).name:f["digest"] for f in old["files"]}
    assert set(d)==set(pins)
    assert all(hashlib.sha256(d[k]).hexdigest()==v for k,v in pins.items())
    tables={};encodings={};schema={x["name"]:x["table"] for x in old["inventory"] if "table" in x}
    for k,v in d.items():
        if not k.endswith(".csv"):continue
        # Original intake decoded strictly as utf-8-sig or cp932 before
        # schema checking. European Foldesi table also contains legacy
        # 0xa0 (nonbreaking space in Windows-1252). Use strict cp1252
        # for that source if UTF-8 fails, record decoder and verify schema.
        try:txt=v.decode("utf-8-sig");enc="utf-8-sig"
        except UnicodeDecodeError:
            enc="cp1252" if label=="foldesi_svd" else "cp932"
            txt=v.decode(enc,errors="strict")
        q=pd.read_csv(io.StringIO(txt),sep=None,engine="python",dtype=str,keep_default_na=False)
        assert list(q.columns)==schema[k]["headers"] and len(q)==schema[k]["rows"], "publisher inventory replay failed"
        tables[k]=q;encodings[k]=enc
    return tables,{"version_id":vid,"member_sha256":pins,"strict_csv_decoder":encodings,"original_inventory_replayed":True}
def fblock(q):
    # Other-genus alternatives only, matched within source, plant,
    # measurement approach and visitor order. Anchor is held fixed.
    a=q[["taxon","genus","size","response","variance"]].to_dict("records");rows=[]
    for x in a:
        cand=[y for y in a if y["genus"]!=x["genus"]]
        if len(cand)<2:continue
        gap=np.array([abs(x["size"]-y["size"]) for y in cand])
        if gap.max()-gap.min()<=1e-12:continue
        resp=np.array([abs(x["response"]-y["response"]) for y in cand])
        var=np.array([y["variance"] for y in cand])
        near=np.isclose(gap,gap.min(),rtol=0,atol=1e-12)
        far=np.isclose(gap,gap.max(),rtol=0,atol=1e-12)
        rows.append([gap[near].mean(),gap[far].mean(),resp[near].mean(),resp[far].mean(),
                     resp[far].mean()-resp[near].mean(),var[near].mean(),var[far].mean()])
    return rows
def foldesi(q):
    cols=["studyID","Location","Approach","Plant_sp","Poll_order"]
    assert len(q)==111 and set(cols+["Pollinator","type","BLratio","lnRdelta","Var_lnRdelta"])<=set(q)
    x=q.copy()
    for c in cols+["Pollinator","type"]:x[c]=x[c].map(fmt)
    x["taxon"]=x.Pollinator
    x["genus"]=x.taxon.map(genus)
    # Exclude source explicitly genus-aggregate labels even if formatting
    # could otherwise resemble a binomial.
    aggregate=x["type"].str.contains(r"\bgenus\b|\bspp\b|\bgen\b",case=False,regex=True,na=False)
    size=numeric(x.BLratio);response=numeric(x.lnRdelta);var=numeric(x.Var_lnRdelta)
    valid=x[cols+["taxon"]].ne("").all(axis=1)&x.genus.notna()&~aggregate
    ok=valid&np.isfinite(size)&size.gt(0)&np.isfinite(response)&np.isfinite(var)&var.gt(0)
    x=x.loc[ok].copy();x["size"]=np.log(size.loc[x.index].to_numpy(float));x["response"]=response.loc[x.index];x["variance"]=var.loc[x.index]
    # Quarantine all records of duplicated exact source comparison keys.
    dup=x.duplicated(cols+["taxon"],keep=False);x=x.loc[~dup].copy()
    by=collections.defaultdict(list);blocks=0;anchors=0;support=[]
    for k,g in x.groupby(cols,sort=True):
        if len(g)<3:continue
        rows=fblock(g)
        if not rows:continue
        by[k[0]].append(np.mean(rows,axis=0));blocks+=1;anchors+=len(rows)
        support.append({"n_taxa":len(g),"n_anchors":len(rows)})
    out={"released_rows":len(q),"published_rows":127,"released_subset_not_full_article":True,
         "released_study_labels":int(q.studyID.nunique()),"source_type_counts":{str(k):int(v) for k,v in q["type"].value_counts().items()},
         "exact_binomial_rows":int(q.Pollinator.map(genus).notna().sum()),
         "valid_species_trait_response_rows_before_duplicates":int(ok.sum()),"quarantined_duplicate_key_rows":int(dup.sum()),
         "retained_rows":len(x),"eligible_study_labels":len(by),"eligible_blocks":blocks,"eligible_anchors":anchors,
         "minimum_study_labels":10,"minimum_blocks":10,"minimum_anchors":20,"status":"insufficient_support",
         "shared_honeybee_reference_identity_and_sampling_covariance_not_certified":True,
         "body_length_ratios_include_literature_traits_not_individual_measurement":True,
         "response_metric":"absolute difference of published lnRdelta estimates, not raw SVD or equivalence",
         "support_block_taxon_counts":dict(collections.Counter(str(z["n_taxa"]) for z in support))}
    if len(by)<10 or blocks<10 or anchors<20:return out
    a=np.array([np.mean(by[k],axis=0) for k in sorted(by)]);v=a.mean(0);r=a[:,4]
    loo=(r.sum()-r)/(len(r)-1)
    out.update(status="descriptive",means=dict(zip(F_KEYS,map(float,v))),
        positive_study_labels=int((r>1e-12).sum()),
        leave_study_range=[float(loo.min()),float(loo.max())])
    return out
def zpair(a,b,windows):
    x=np.array([a not in w for w in windows],float)
    y=np.array([b not in w for w in windows],float)
    joint=float((x*y).mean());cov=joint-float(x.mean()*y.mean())
    counts=tuple(sorted([int((1-x).sum()),int((1-y).sum())]))
    return 1-joint,cov,counts
def zplant(windows,names,ranks,lengths,genera,tube):
    # One plant, site and visitor order. Compare actual recorded visitor
    # pairs; no focal-species removal or candidate selection in held-out data.
    groups=collections.defaultdict(lambda:[[],[]])
    n=len(windows)
    for a,b in itertools.combinations(sorted(names),2):
        gap=abs(ranks[a]-ranks[b])
        if gap>.10+1e-12:continue
        mid=(ranks[a]+ranks[b])/2
        gapband=min(int(np.floor(gap/.025+1e-10)),3)
        midband=min(int(np.floor(mid/.20+1e-10)),4)
        cover,cov,counts=zpair(a,b,windows)
        key=(counts,gapband,midband)
        mean_length=(lengths[a]+lengths[b])/2
        groups[key][int(genera[a]!=genera[b])].append([cover,cov,gap,mid,mean_length,abs(mean_length-tube)])
    rows=[];ns=nd=0
    for k,(same,mixed) in groups.items():
        if not same or not mixed:continue
        a,b=np.mean(same,axis=0),np.mean(mixed,axis=0)
        # Matching the two sorted realized marginal counts exactly makes
        # their product equal, so coverage contrast = covariance contrast.
        assert abs((b[0]-a[0])-(a[1]-b[1]))<1e-12
        rows.append([a[0],b[0],b[0]-a[0],a[1],b[1],a[2],b[2],a[3],b[3],a[4],b[4],a[5],b[5],k[0][0]/n,k[0][1]/n])
        ns+=len(same);nd+=len(mixed)
    return np.r_[np.mean(rows,axis=0),len(rows),ns,nd] if rows else None
def zhao(tables):
    e=tables["01-species_interactions.csv"].copy()
    p=tables["02-plant_characteristics.csv"].copy()
    a=tables["03-insect_characteristics.csv"].copy()
    assert (len(e),len(p),len(a))==(4461,121,379)
    for x,cols in ((e,["Site","Census","Order","Insect","Plant"]),(p,["Site","Plant"]),(a,["Site","Order","Insect"])):
        for c in cols:x[c]=x[c].map(fmt)
    sites=sorted(set(e.Site));assert len(sites)==4
    ec=set("C"+str(i) for i in range(1,10))
    assert set(e.Census)<=ec and set(e.Order)=={"Diptera","Hymenoptera"}
    pc=["Site","Plant"];ac=["Site","Order","Insect"]
    pdp=p.duplicated(pc,keep=False);ada=a.duplicated(ac,keep=False)
    p=p.loc[~pdp].copy();a=a.loc[~ada].copy()
    p["tube"]=numeric(p.Tube_depth)
    cc=["Abundance_C"+str(i) for i in range(1,10)]
    for c in cc:p[c]=numeric(p[c])
    goodp=p[pc].ne("").all(axis=1)&np.isfinite(p["tube"])&p["tube"].ge(0)&np.isfinite(p[cc]).all(axis=1)&p[cc].ge(0).all(axis=1)
    p=p.loc[goodp].copy()
    a["length"]=numeric(a.Proboscis_length);a["genus"]=a.Insect.map(genus)
    gooda=a[ac].ne("").all(axis=1)&np.isfinite(a.length)&a.length.gt(0)&a.genus.notna()
    a=a.loc[gooda].copy()
    # Ranks within documented site x order morphometric pool, no
    # interaction outcomes used. Same-season trait summaries, retrospective.
    a["rank"]=a.groupby(["Site","Order"]).length.transform(lambda x:(rankdata(x,method="average")-.5)/len(x))
    ep=e.merge(p[pc+["tube"]+cc],on=pc,how="left",validate="many_to_one",indicator="_plant")
    ea=ep.merge(a[ac+["genus","length","rank"]],on=ac,how="left",validate="many_to_one",indicator="_insect")
    valid=(ea._plant=="both")&(ea._insect=="both")
    x=ea.loc[valid].copy()
    abundance=np.array([float(r["Abundance_"+r["Census"]]) for _,r in x.iterrows()])
    bad=int((abundance<=0).sum())
    x=x.loc[abundance>0].copy()
    rows=[];flows=collections.defaultdict(collections.Counter)
    for (s,plant,order),g in x.groupby(["Site","Plant","Order"],sort=True):
        f=flows[s];f["plant_order_units"]+=1
        k=g.iloc[0]
        windows=[set(g.loc[g.Census.eq(c),"Insect"]) for c in sorted(ec) if k["Abundance_"+c]>0]
        if len(windows)<4:f["fewer_than_four_positive_flower_censuses"]+=1;continue
        names=set(g.Insect)
        if len(names)<5:f["fewer_than_five_recorded_visitors"]+=1;continue
        f["eligible_before_pair_match"]+=1
        q=g.drop_duplicates("Insect")
        v=zplant(windows,names,dict(zip(q.Insect,q["rank"])),dict(zip(q.Insect,q.length)),dict(zip(q.Insect,q.genus)),float(k.tube))
        if v is None:f["no_matched_pair_strata"]+=1;continue
        f["matched_plant_order_units"]+=1;rows.append((s,plant,order,v))
    valid_sites={s for s,f in flows.items() if f["matched_plant_order_units"]>=5}
    kept=[(s,p,o,v) for s,p,o,v in rows if s in valid_sites]
    # Equal visitor orders within a plant, then plants within site, sites equally.
    by=collections.defaultdict(lambda:collections.defaultdict(list))
    for s,p,o,v in kept:by[s][p].append(v)
    out={"source_interaction_rows":len(e),"source_plant_rows":121,"source_insect_rows":379,
         "site_count":len(sites),"quarantined_plant_key_rows":int(pdp.sum()),"quarantined_insect_key_rows":int(ada.sum()),
         "eligible_measured_plant_rows":len(p),"eligible_exact_binomial_positive_proboscis_rows":len(a),
         "unmatched_plant_interaction_rows":int((ea._plant!="both").sum()),"unmatched_insect_interaction_rows":int((ea._insect!="both").sum()),
         "fully_matched_interaction_rows":int(valid.sum()),"matched_rows_outside_positive_flower_abundance":bad,
         "retained_interaction_rows":len(x),"support_by_site":{str(k):dict(v) for k,v in sorted(flows.items())},
         "matched_units_before_site_gate":len(rows),"qualifying_sites":len(by),
         "retained_plant_order_units":len(kept),"distinct_plant_labels":len({p for _,p,_,_ in kept}),
         "minimum_sites":3,"minimum_units_per_site":5,"minimum_total_units":20,"minimum_distinct_plants":10,
         "status":"insufficient_support","retrospective_outcome_matched":True,
         "not_independent_landscapes_or_effective_pollination":True}
    if len(by)<3 or len(kept)<20 or out["distinct_plant_labels"]<10:return out
    ss={s:np.mean([np.mean(v,axis=0) for p,v in sorted(z.items())],axis=0) for s,z in sorted(by.items())}
    a=np.array(list(ss.values()));v=a.mean(0);r=a[:,2]
    assert abs(v[2]-(v[3]-v[4]))<1e-12
    loo=(r.sum()-r)/(len(r)-1)
    out.update(status="descriptive",means=dict(zip(Z_KEYS,map(float,v))),
        positive_sites=int((r>1e-12).sum()),
        site_means={s:dict(zip(Z_KEYS,map(float,z))) for s,z in ss.items()},
        leave_site_range=[float(loo.min()),float(loo.max())])
    return out
def self_test():
    assert genus("Bombus_terrestris")=="Bombus" and genus("Bombus sp1") is None and genus("B. terrestris") is None
    q=pd.DataFrame([["a","A",0.,0.,1.],["b","B",1.,.1,1.],["c","C",3.,2.,1.]],columns=["taxon","genus","size","response","variance"])
    r=fblock(q);assert len(r)==3 and r[0][4]>0
    w=[{"a","b"},{"a","b"},{"c"},{"c"}]
    v=zplant(w,{"a","b","c"},{"a":.2,"b":.21,"c":.21},{"a":2.,"b":2.1,"c":2.1},{"a":"G","b":"G","c":"H"},2.)
    # Same and mixed pairs have identical marginals; mixed covers all windows.
    assert np.allclose(v[:5],[.5,1.,.5,.25,-.25])
    print("MEASURED_FUNCTIONAL_COMPLEMENTARITY_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if not a.self_test:
        out={"raw_rows_exported":False,"new_endpoints_exploratory":True}
        for name in ("foldesi_svd","zhao_elevation"):
            try:
                tables,receipt=source(name)
                v=foldesi(tables["Metadata.csv"]) if name=="foldesi_svd" else zhao(tables)
                out[name]={"source":receipt,"result":v}
            except Exception as e:
                out[name]={"result":{"status":"technical_failure","error_type":type(e).__name__,"detail":str(e)[:400]}}
            print("MEASURED_PANEL_STATUS",name,out[name]["result"]["status"],flush=True)
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_MEASURED_FUNCTIONAL_COMPLEMENTARITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
