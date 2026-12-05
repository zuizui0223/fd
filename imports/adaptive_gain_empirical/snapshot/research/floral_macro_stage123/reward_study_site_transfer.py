#!/usr/bin/env python3
"""Filipiak 2022: reported per-flower rewards, source/study-local comparisons.
Source data CC-BY-NC-SA; archive aggregate diagnostics only. Exact names,
no hybrid/synonym repair, no claims of local coflowering or cognition.
"""
import argparse, hashlib, json, re, sys, unicodedata
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from scipy.stats import kendalltau
BASE=Path(__file__).resolve().parents[1]
for folder in ("floral_macro_stage119","floral_macro_stage120"):
    sys.path.insert(0,str(BASE/folder))
from budgeted_reward import members,read_table,HASHES,species,cat,predict
from paired_reward_transfer import nectar_rows

FIL_SHA="c3313482d844ae02807727ac3b818c840a3346af54ae73b752b01a41477e7db4"
FIELDS={"nectar":"sugar in µg/flower/day","pollen":"total pollen per flower (the number of grains)","pollen_mass":"total pollen in µg/flower","sugar_total":"total sugar in µg per flower"}
MIN_N=10
MIN_G=5

def citation_key(s):
    """Conservative first author + first 4-digit publication year screen.
    Not a complete citation disambiguation, missing or unparseable stays unknown.
    """
    if pd.isna(s):return None
    s=unicodedata.normalize("NFKD",str(s)).encode("ascii","ignore").decode().lower().strip()
    a=re.match(r"([a-z][a-z'-]+)",s)
    y=re.search(r"\b(?:18|19|20)\d{2}",s)
    return (a.group(1),y.group()) if a and y else None

def read_sources(path,author):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=FIL_SHA:raise ValueError("Filipiak original SHA drift")
    d=pd.read_csv(path,encoding="cp1252",sep=";",dtype=str,low_memory=False)
    if d.shape!=(6714,103) or d["plant species"].nunique()!=1612:raise ValueError("source scope drift")
    orig=members(author)
    if any(hashlib.sha256(orig[k]).hexdigest()!=HASHES[k] for k in HASHES):raise ValueError("original author appendix SHA drift")
    old={k:read_table(v,k)[0] for k,v in orig.items()}
    # All old names, including zero-only rewards and rows excluded by numeric
    # or taxonomy rules, to avoid advertising them as external new species.
    from budgeted_reward import tables
    raw_old={}
    for k in ("nectar","pollen"):
        _,rows,_=tables(orig[k],k)[0]
        ix=[str(v or "").strip() for v in rows[3]].index("Species")
        raw_old[k]={sp for r in rows[4:] if len(r)>ix and (sp:=species(r[ix])) is not None}
    oldrefs=nectar_rows(orig["nectar"]).source
    keys={k for v in oldrefs if (k:=citation_key(v)) is not None}
    d["species"]=d["plant species"].map(species)
    d["genus"]=d["plant genus"].map(cat);d["family"]=d["plant family"].map(cat)
    valid=d.species.notna()&d.genus.notna()&d.family.notna()&d.species.str.split().str[0].eq(d.genus)
    d=d[valid].copy()
    d["source"]=d["literature source 1"].map(cat)
    d["sourcekey"]=d["source"].map(citation_key)
    d["single_source"]=d.source.notna()&d["literature source 2"].map(cat).isna()&d["literature source 3"].map(cat).isna()
    # Distinguish unknown citation identity from no match. Screen every
    # supplied reference label, not just the first.
    d["known_old_nectar_reference"]=False
    for k in (1,2,3):
        d["known_old_nectar_reference"] |= d[f"literature source {k}"].map(citation_key).isin(keys)
    for reward,col in FIELDS.items():
        d[reward]=pd.to_numeric(d[col],errors="coerce")
    d["lat"]=pd.to_numeric(d["decimal latitude"],errors="coerce")
    d["lon"]=pd.to_numeric(d["decimal longitude"],errors="coerce")
    d["location"]=d["location name"].map(cat)
    d["year"]=d["year of the  data collection"].map(cat)
    d["community_label"]=d["community studied"].map(cat)
    d["site_ok"]=d.lat.between(-90,90)&d.lon.between(-180,180)&d.location.notna()&d.year.notna()&d.community_label.notna()&~d.community_label.eq("unknown")
    d["site_key"]=list(zip(d.source,d.location,d.lat,d.lon,d.year,d.community_label))
    # Match original morphology by name plus original genus/family agreement.
    m=old["morphology"][["species","genus","family","tube","symmetry"]]
    z=d.merge(m,on="species",suffixes=("","_m"),validate="m:1")
    bad=~(z.genus.eq(z.genus_m)&z.family.eq(z.family_m))
    z=z[~bad].copy()
    audit={"strict_taxonomy_rows":len(d),"strict_taxonomy_species":int(d.species.nunique()),"morphology_match_rows_before_taxonomy":len(z)+int(bad.sum()),"morphology_taxonomy_conflicts":int(bad.sum()),"morphology_match_species":int(z.species.nunique()),"old_nectar_known_author_year_keys":len(keys),"old_nectar_missing_reference_rows":int(oldrefs.isna().sum()),"old_reward_raw_species":{k:len(v) for k,v in raw_old.items()}}
    return d,z,old,raw_old,audit

def usable(z,reward):
    return z[z[reward].notna()&np.isfinite(z[reward])&z[reward].gt(0)&z.tube.notna()].copy()

def aggregate(z,rewards,keys):
    # Median of log observations; repeated rows within study/site/species
    # cannot inflate species counts. Same row positivity for paired targets.
    z=z.copy()
    for k in rewards:z[k]=np.log10(z[k])
    agg={k:(k,"median") for k in rewards}
    agg.update(tube=("tube","first"),genus=("genus","first"),family=("family","first"))
    return z.groupby(keys,sort=True,dropna=False).agg(**agg).reset_index()

def tau(x,y):
    t=kendalltau(x,y).statistic
    return float(t) if np.isfinite(t) else None

def fixed_skill(y,p,b):
    den=float(np.sum((y-b)**2))
    return 1-float(np.sum((y-p)**2))/den if den>1e-12 else None

def contrast_skill(y,p):
    return fixed_skill(y,p-p.mean()+y.mean(),np.repeat(y.mean(),len(y)))

def by_study(z,reward,site=False):
    gkeys=["source","site_key"] if site else ["source"]
    if site:z=z[z.site_ok]
    d=aggregate(z,[reward],gkeys+["species"])
    out=[]
    for key,q in d.groupby(gkeys[0] if len(gkeys)==1 else gkeys,sort=True):
        if len(q)<MIN_N or q.genus.nunique()<MIN_G:continue
        t=tau(q.tube,q[reward])
        if t is not None:out.append({"source":key if isinstance(key,str) else key[0],"n":len(q),"tau":t})
    if not out:return {"n_groups":0}
    v=pd.DataFrame(out);s=v.groupby("source").tau.mean()
    return {"n_groups":len(v),"n_sources":len(s),"species_group_incidences":int(v.n.sum()),"positive_groups":int((v.tau>0).sum()),"median_tau":float(v.tau.median()),"source_equal_median_tau":float(s.median()),"source_equal_positive":int((s>0).sum()),"source_equal_tau_minmax":[float(s.min()),float(s.max())]}

def paired_study(z,site=False):
    # True same database row with both directly reported quantities.
    # Even this does not guarantee same flower or contemporaneous sampling.
    keys=["source","site_key"] if site else ["source"]
    if site:z=z[z.site_ok]
    d=aggregate(z,["nectar","pollen"],keys+["species"])
    out=[]
    for k,q in d.groupby(keys[0] if len(keys)==1 else keys,sort=True):
        if len(q)<MIN_N or q.genus.nunique()<MIN_G:continue
        a,b=tau(q.tube,q.nectar),tau(q.tube,q.pollen)
        if a is not None and b is not None:out.append({"source":k if isinstance(k,str) else k[0],"delta":a-b,"nectar_tau":a,"pollen_tau":b,"n":len(q)})
    if not out:return {"n_groups":0,"paired_species":int(d.species.nunique())}
    v=pd.DataFrame(out);s=v.groupby("source").delta.mean()
    return {"n_groups":len(v),"n_sources":len(s),"paired_species":int(d.species.nunique()),"species_group_incidences":int(v.n.sum()),"positive_differences":int((v.delta>0).sum()),"median_nectar_tau":float(v.nectar_tau.median()),"median_pollen_tau":float(v.pollen_tau.median()),"median_paired_delta":float(v.delta.median()),"source_equal_positive":int((s>0).sum())}

def transfer_new(z,old,raw_old,reward,strict_both=False):
    # Held-out new-source test species absent from old raw reward table(s).
    # Nectar also excludes known matching old author-year refs. Old missing
    # references and old pollen provenance prevent full publication disjointness.
    exclude=raw_old["nectar"]|raw_old["pollen"] if strict_both else raw_old[reward]
    q=z[~z.species.isin(exclude)&z.sourcekey.notna()]
    if reward=="nectar":q=q[~q.known_old_nectar_reference]
    d=aggregate(q,[reward],["species"])
    m=old["morphology"][["species","genus","family","tube"]].dropna()
    tr=m.merge(old[reward][["species","genus","family","target"]],on="species",suffixes=("","_r"))
    tr=tr[tr.genus.eq(tr.genus_r)&tr.family.eq(tr.family_r)]
    # Preserve exact old compiled target scale. For pollen compare rank only,
    # because the old source log base is not verified.
    out={"n_new_species":len(d),"new_genera":int(d.genus.nunique()),"new_families":int(d.family.nunique()),"new_source_labels":int(q.source.nunique()),"results":{}}
    for group in ("genus","family"):
        train=tr[~tr[group].isin(d[group])].copy()
        if len(d)<MIN_N or d.genus.nunique()<MIN_G or len(train)<30 or train[group].nunique()<10:
            out["results"][group]={"status":"insufficient_disjoint_support","n_train":len(train)};continue
        assert not set(train[group])&set(d[group]) and not set(train.species)&set(d.species)
        pred=predict(train,d,["tube"])
        v={"status":"estimated_exploratory","n_train":len(train),"n_test":len(d),"kendall_tau_b":tau(pred,d[reward]),"raw_tube_tau_b":tau(d.tube,d[reward])}
        if reward=="nectar":
            y=d[reward].to_numpy();b=np.repeat(train.target.mean(),len(d))
            v.update(skill_vs_training_mean=fixed_skill(y,pred,b),pair_contrast_skill=contrast_skill(y,pred))
        out["results"][group]=v
    return out

def source_disjoint_internal(z,reward):
    # Train on other literal study labels and exclude all test genera.
    d=aggregate(z,[reward],["source","species"])
    out=[]
    for s,q in d.groupby("source",sort=True):
        if len(q)<MIN_N or q.genus.nunique()<MIN_G:continue
        tr=d[d.source.ne(s)&~d.genus.isin(q.genus)]
        # Avoid source rows masquerading as independent plant training rows.
        tr=tr.groupby("species").agg(target=(reward,"median"),tube=("tube","first"),genus=("genus","first")).reset_index()
        if len(tr)<30 or tr.genus.nunique()<10:continue
        assert not set(tr.genus)&set(q.genus)
        pred=predict(tr,q,["tube"]);y=q[reward].to_numpy();b=np.repeat(tr.target.mean(),len(q))
        out.append({"n_test":len(q),"n_train":len(tr),"tau":tau(y,pred),"pair_skill":contrast_skill(y,pred),"skill":fixed_skill(y,pred,b)})
    if not out:return {"n_source_labels":0}
    o={"n_source_labels":len(out)}
    for key in ("tau","pair_skill","skill"):
        v=[r[key] for r in out if r[key] is not None]
        o[key]={"n":len(v),"positive":sum(x>0 for x in v),"median":float(np.median(v)) if v else None,"minmax":[min(v),max(v)] if v else None}
    return o

def run(path,author):
    raw,z,old,raw_old,audit=read_sources(path,author)
    result={}
    for reward in FIELDS:
        rr=raw[raw[reward].notna()&np.isfinite(raw[reward])];m=usable(z,reward)
        q=m[m.single_source].copy()
        a={"raw_numeric_rows":len(rr),"raw_zero_rows":int(rr[reward].eq(0).sum()),"raw_negative_rows":int(rr[reward].lt(0).sum()),"matched_tube_positive_rows":len(m),"matched_tube_positive_species":int(m.species.nunique()),"single_source_rows":len(q),"single_source_species":int(q.species.nunique()),"single_source_labels":int(q.source.nunique()),"single_source_site_rows":int(q.site_ok.sum()),"study":by_study(q,reward),"study_location_year_community":by_study(q,reward,True),"internal_study_and_genus_disjoint":source_disjoint_internal(q,reward)}
        if reward in ("nectar","pollen"):
            a["external_target_new_species"]=transfer_new(q,old,raw_old,reward)
            a["external_both_targets_new_species"]=transfer_new(q,old,raw_old,reward,True)
        result[reward]=a
    paired=z[z.single_source&z.tube.notna()&z.nectar.gt(0)&z.pollen.gt(0)&np.isfinite(z.nectar)&np.isfinite(z.pollen)].copy()
    return {"source_DOI":"10.5281/zenodo.5862277","source_SHA256":FIL_SHA,"original_morphology_reward_member_SHA256":HASHES,"source_audit":audit,"separate_targets":result,"paired_same_original_row":{"rows":len(paired),"species":int(paired.species.nunique()),"sources":int(paired.source.nunique()),"study":paired_study(paired),"study_location_year_community":paired_study(paired,True)},"no_geographic_holdout_outcomes":True,"no_local_coflowering_or_actual_reward_inference":True,"citation_overlap_screen_not_full_publication_independence":True,"source_coordinates_and_phenology_not_independently_audited":True}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","author","out"):p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args();r=run(a.source,a.author);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+"\n");print("STAGE123_REWARD_STUDY_SITE_TRANSFER",json.dumps(r,sort_keys=True,allow_nan=False))
