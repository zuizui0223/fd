#!/usr/bin/env python3
"""Audit original measurement sources and test a new primary specimen ITD table."""
import argparse, collections, hashlib, json, pathlib, re, subprocess, tempfile
import numpy as np
import pandas as pd
from external_global_bee_replication_intake import get,checks
from external_global_bee_local_dispersion import FILES,read,key,norm,source_networks,run_panel

KROOT="https://raw.githubusercontent.com/liamkendall/pollimetry/5234bba4373342c907d393e78768e929d98617b8/data/pollimetry_dataset.rdata"
KBLOB="51ae9e1467ab033043588166fcfc8d42d49b5462"
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}

def original_refs(raw):
    d,enc=read(raw)
    q=d.loc[d.traitName.str.strip().str.casefold().eq("body size")&d.measurementType.str.strip().str.casefold().eq("itd")].copy()
    q["species"]=q.verbatimAcceptedNameUsage.map(key)
    q["v"]=pd.to_numeric(q.measurementValue,errors="coerce")
    q["sx"]=q.sex.str.strip().str.casefold()
    q=q.loc[q.species.notna()&q.v.between(.3,15)&q.measurementUnit.str.strip().str.casefold().eq("mm")&q.lifeStage.str.strip().str.casefold().eq("adult")&q.sx.isin(["f","female","worker"])&q.acceptedNameUsageID.ne("")]
    q=q.loc[~q.species.str.split().str[0].isin(["apis","bombus"])|q.sx.eq("worker")].copy()
    i=q.groupby("species").acceptedNameUsageID.nunique();j=q.groupby("acceptedNameUsageID").species.nunique()
    q=q.loc[~q.species.isin(i[i>1].index)&~q.acceptedNameUsageID.isin(j[j>1].index)].copy()
    q["ref"]=q.associatedReferencesID.str.strip()
    q.loc[q.ref.eq(""),"ref"]=q.loc[q.ref.eq(""),"associatedReferences"].map(norm)
    q=q.loc[q.ref.ne("")]
    out=[]
    for ref,g in q.groupby("ref",sort=True):
        def freq(c):return {str(k):int(v) for k,v in g[c].value_counts().items()}
        mean=g.recordLevel.str.strip().str.casefold().isin(["species","mean"])&g.valueSummary.str.strip().str.casefold().isin(["mean","average","arithmetic mean"])
        # Public bibliographic citation only; no specimens or individual names.
        out.append({"reference_id":ref,"citation":str(g.associatedReferences.iloc[0])[:500],
            "rows":len(g),"species":int(g.species.nunique()),"reported_mean_rows":int(mean.sum()),
            "reported_mean_species":int(g.loc[mean,"species"].nunique()),
            "method_labels":freq("measurementMethod"),"record_levels":freq("recordLevel"),"value_summaries":freq("valueSummary"),
            "sex":freq("sex")})
    return {"encoding":enc,"eligible_rows":len(q),"eligible_species":q.species.nunique(),
        "reference_count":len(out),"references":sorted(out,key=lambda x:(-x["rows"],x["reference_id"]))}

def export_rdata(raw):
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);p=w/"source.rdata";p.write_bytes(raw);o=w/"data.csv"
        expression=('a<-commandArgs(TRUE);e<-new.env();n<-load(a[1],envir=e);'
                    'stopifnot(length(n)==1,is.data.frame(e[[n]]));write.csv(e[[n]],a[2],row.names=FALSE,na="")')
        subprocess.run(["Rscript","--vanilla","-e",expression,str(p),str(o)],check=True)
        return pd.read_csv(o,dtype=str,keep_default_na=False)

def kendall_audit(d):
    assert len(d)==4434
    required={"Family","Genus","Species","Sex","IT","Tag","Region","Measurement"}
    assert required.issubset(d.columns),list(d.columns)
    def freq(c):return {str(k):int(v) for k,v in d[c].value_counts().items()}
    bee=d.loc[d.Family.str.strip().str.casefold().isin(FAMILIES)].copy()
    # Species column may contain full binomials or an epithet. Accept full
    # binomial only when it agrees with the source genus. Never truncate.
    def name(row):
        s=str(row.Species).strip();g=str(row.Genus).strip()
        k=key(s)
        if k is None and re.fullmatch(r"[a-zA-Z][a-zA-Z-]*",s):k=key(g+" "+s)
        return k if k and k.split()[0]==g.casefold() else None
    bee["name"]=[name(r) for r in bee.itertuples()]
    bee["v"]=pd.to_numeric(bee.IT,errors="coerce")
    sx=bee.Sex.str.strip().str.casefold()
    measurement=bee.Measurement.str.strip().str.casefold()
    # Original methods state microscope measurements; Cane's digitized Alabama
    # observations are not new physical measurements. Exclude US Alabama labels
    # or digitized/citation-labeled rows; do not assume absence of digitization.
    loc=bee[[c for c in ("Locality","Location","Region","Measurement") if c in bee]].astype(str).agg(" ".join,axis=1)
    digitized=loc.str.contains(r"\balabama\b|digitiz|digitis|engauge|\bcane\b",case=False,regex=True)
    valid=bee.name.notna()&bee.v.between(.3,15)&sx.isin(["f","female","♀","worker"])&~digitized
    # No caste inference from sex in Apis/Bombus.
    valid &= (~bee.name.str.split().str[0].isin(["apis","bombus"])|sx.eq("worker"))
    q=bee.loc[valid].copy()
    # Require actual nonempty specimen tag and two distinct tags per species;
    # ambiguous repeated tags discarded. No predicted mass or size.
    q=q.loc[q.Tag.str.strip().ne("")]
    counts=q.groupby("Tag").agg(n=("name","nunique"),v=("v","nunique"))
    bad=counts.index[(counts.n>1)|(counts.v>1)]
    q=q.loc[~q.Tag.isin(bad)].drop_duplicates("Tag")
    s=q.groupby("name").v.agg(["size","mean"])
    tab=s.loc[s["size"].ge(2),"mean"].map(np.log2).to_dict()
    audit={"rows":len(d),"bee_rows":len(bee),"columns":list(d.columns),
        "sex_counts":freq("Sex"),"measurement_counts":freq("Measurement"),
        "bee_measurement_counts":{str(k):int(v) for k,v in bee.Measurement.value_counts().items()},
        "excluded_digitized_or_alabama_rows":int(digitized.sum()),"candidate_female_rows":int(valid.sum()),
        "unique_specimens":len(q),"species_one_or_more":len(s),"species_two_or_more":len(tab),
        "eligible_measurement_counts":{str(k):int(v) for k,v in q.Measurement.value_counts().items()},
        "eligible_regions":{str(k):int(v) for k,v in q.Region.value_counts().items()},
        "invalid_repeated_tags":len(bad),"note":"New primary-study table; original measurement protocol microscope, exclude digitized or Alabama rows and unmarked social castes. Method labels and provenance still require review before claim."}
    return tab,audit

def self_test():
    assert key("Bombus_terrestris")=="bombus terrestris"
    assert len(FAMILIES)==7
    print("FD_PRIMARY_SOURCE_AUDIT_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    raw={};pins={}
    for k,(url,sha) in FILES.items():
        raw[k],_=get(url);pins[k]=checks(raw[k]);assert pins[k]["sha256"]==sha
    out={"network_and_review_pins":pins,"review_original_references":original_refs(raw["traits"])}
    print("FD_PRIMARY_SOURCE_AUDIT",json.dumps({"review_original_references":out["review_original_references"]},allow_nan=False,default=int),flush=True)
    kraw,_=get(KROOT);assert hashlib.sha1(b"blob "+str(len(kraw)).encode()+b"\0"+kraw).hexdigest()==KBLOB
    out["kendall_pin"]={**checks(kraw),"git_blob":KBLOB,"commit":"5234bba4373342c907d393e78768e929d98617b8"}
    kd=export_rdata(kraw);tab,ka=kendall_audit(kd)
    out["kendall_trait_audit"]=ka
    print("FD_PRIMARY_SOURCE_AUDIT",json.dumps({"kendall_pin":out["kendall_pin"],"kendall_trait_audit":ka},allow_nan=False,default=int),flush=True)
    nets,na=source_networks(raw["networks"],raw["studies"],raw["sites"]);out["network_audit"]=na
    # This is a new table and separately predeclared sensitivity, not rescue
    # of the previous strict zero-carrier endpoint.
    out["kendall_local"]=run_panel(nets,tab)
    print("FD_PRIMARY_SOURCE_AUDIT",json.dumps({"network_audit":na,"kendall_local":out["kendall_local"]},allow_nan=False,default=int),flush=True)
    out["scope"]="Outcome-blind reference audit of review table, plus separately registered primary specimen source local test; no pooling, no confirmed field independence or cross-site comparison."
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False,default=int)+"\n")
if __name__=="__main__":main()
