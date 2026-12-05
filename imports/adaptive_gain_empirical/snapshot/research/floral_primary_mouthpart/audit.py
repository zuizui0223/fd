#!/usr/bin/env python3
"""Audit the actual versioned Ostwald primary morphology table against Keasar.
No inference from unspecified units, sex, names, or measurement definitions.
"""
import argparse,hashlib,io,json,re,urllib.request,zipfile
from pathlib import Path
import numpy as np,pandas as pd
URL="https://zenodo.org/records/13366989/files/Sup%20Table%204%20Morphological%20Dataset%20Revised.csv?download=1"
MD5="269dd1691695068817b218e395807c9d"
KEASAR="3bf20af9ca59e59d09ec3a4094dcf30743cc50e253dc3888a36033516b1879f1"
def get():
    with urllib.request.urlopen(urllib.request.Request(URL,headers={"User-Agent":"Research source audit"}),timeout=90) as r:
        b=r.read(20_000_001)
    assert len(b)<20_000_001 and hashlib.md5(b).hexdigest()==MD5
    return b
def name(s):
    s=" ".join(str(s).casefold().split())
    return s if re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s) else None
def read(b):
    for enc in ("utf-8-sig","cp1252","latin-1"):
        try:return pd.read_csv(io.StringIO(b.decode(enc)),dtype=str,keep_default_na=False,low_memory=False),enc
        except UnicodeDecodeError:continue
    raise ValueError("encoding")
def counts(q,cols):
    return q.groupby(cols,dropna=False).size().rename("rows").reset_index().to_dict("records")
def run(raw,k):
    d,enc=read(raw)
    required={"verbatimAcceptedNameUsage","acceptedNameUsageID","traitName","measurementType","measurementTypeID","measurementValue","measurementUnit","measurementMethod","recordLevel","valueSummary","sex","lifeStage","associatedReferences","associatedReferencesID"}
    print("PRIMARY_RAW_SCHEMA",json.dumps({"columns":list(d.columns),"rows":len(d),"encoding":enc},ensure_ascii=True),flush=True)
    assert required<=set(d),sorted(set(required)-set(d))
    d["sp"]=d.verbatimAcceptedNameUsage.where(d.verbatimAcceptedNameUsage.str.fullmatch(r"[\x00-\x7f]*")).map(name)
    d["val"]=pd.to_numeric(d.measurementValue,errors="coerce")
    d["positive"]=d.val.gt(0)&np.isfinite(d.val)
    d["traitnorm"]=d.traitName.str.casefold().str.strip()
    with zipfile.ZipFile(k) as z:
        b=z.read("Appendix S3.csv");assert hashlib.sha256(b).hexdigest()==KEASAR
        q=pd.read_csv(io.BytesIO(b),encoding="cp1252",low_memory=False)
    assert len(q)==4838
    q=q[q.Ref.eq("Ostwald et al. 2024")].copy();q["sp"]=q.Bee.map(name)
    q=q[q.sp.notna()&q.sp.str.split().str[0].eq(q.Genus.str.casefold())]
    q=q[~q.sp.isin(q.groupby("sp").Family.nunique().loc[lambda x:x>1].index)]
    # Broad lexical candidates for diagnostic ONLY. Neither a type word nor
    # coincident numeric value establishes a matching measurement protocol.
    out={"source":{"version_doi":"10.5281/zenodo.13366989","member":"Sup Table 4 Morphological Dataset Revised.csv","md5":MD5,"sha256":hashlib.sha256(raw).hexdigest(),"rows":len(d),"encoding":enc,"latin1_is_reversible_byte_mapping_not_language_claim":enc=="latin-1","nonascii_cells":{str(k):int(d[k].astype(str).str.contains(r"[^\x00-\x7f]",regex=True).sum()) for k in required},"columns":list(d),"name_field":"verbatimAcceptedNameUsage (literal source name, not accepted-name resolution)","exact_binomial_rows":int(d.sp.notna().sum()),"exact_binomial_species":int(d.sp.nunique()),"taxonomic_ids":int(d.acceptedNameUsageID.replace("",np.nan).nunique())},
      "trait_types":counts(d,["traitName","measurementType","measurementTypeID","measurementUnit"]),"keasar":{},"no_semantic_admission":True}
    for label,field,pat in [("itd","ITD",r"intertegular|(^|[^a-z])itd([^a-z]|$)"),("mouthpart","Proboscis.length",r"tongue|proboscis|glossa|prementum")]:
        t=d[d.measurementType.str.contains(pat,case=False,regex=True)|d.measurementTypeID.str.contains("HAO_0002606",regex=False) if label=="mouthpart" else d.measurementType.str.contains(pat,case=False,regex=True)].copy()
        a=q.assign(v=pd.to_numeric(q[field],errors="coerce"));a=a[a.v.gt(0)&np.isfinite(a.v)]
        active=t[t.positive&t.sp.isin(a.sp)]
        # Exact source value match at original numerical scale; no guessed conversions.
        j=a[["sp","v"]].drop_duplicates().merge(active[["sp","val","measurementType","measurementTypeID","measurementUnit","recordLevel","valueSummary","sex","lifeStage"]],on="sp",how="inner")
        j=j[np.isclose(j.v,j.val,rtol=0,atol=1e-9)]
        out["keasar"][label]={"keasar_rows":len(a),"keasar_species":int(a.sp.nunique()),"original_candidate_rows":len(t),"original_positive_rows":int(t.positive.sum()),"original_exact_named_species":int(t.loc[t.positive,"sp"].nunique()),"overlap_species":int(active.sp.nunique()),"original_type_unit":counts(t,["measurementType","measurementTypeID","measurementUnit"]),"record_level_summary":counts(t,["recordLevel","valueSummary"]),"sex_stage":counts(t,["sex","lifeStage"]),"references":int(t.associatedReferencesID.replace("",np.nan).nunique()),"exact_value_pairs":int(j[["sp","v"]].drop_duplicates().shape[0]),"exact_value_species":int(j.sp.nunique()),"matched_type_unit":counts(j,["measurementType","measurementTypeID","measurementUnit"]),"matched_sex_stage":counts(j,["sex","lifeStage"])}
    # Compact source audit: no original specimen rows or names are exported.
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("keasar",type=Path);p.add_argument("out",type=Path);a=p.parse_args();raw=get();r=run(raw,a.keasar)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
    print("PRIMARY_MOUTHPART_AUDIT",json.dumps(r,allow_nan=False),flush=True)
if __name__=="__main__":main()
