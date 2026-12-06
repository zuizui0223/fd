#!/usr/bin/env python3
"""Outcome-blind audit: independently surveyed resource opportunity and recorded use.
Never equate estimated energy availability, positive visits or DNA reads to ingestion.
"""
import argparse,collections,io,itertools,json,re
from pathlib import Path
import numpy as np
import pandas as pd
from urllib.error import HTTPError,URLError
from external_measured_resource_network_intake import acquire,csv_table,inventory
SPECS={
 "woodland":{"doi":"10.5061/dryad.1zcrjdfwr","published_version_date":"2023-12-24",
             "files":["beenet.csv","beeBL.csv","flower.density.visited.plants.csv",
                      "flowerenergy.csv","nectar.csv","pollen.flower.csv","sites.area.csv",
                      "README.md","README_beenet.csv.txt","README_beeBL.csv.txt",
                      "README_flower.density.visited.plants.csv.txt","README_flowerenergy.csv.txt",
                      "README_nectar.csv.txt","README_pollen.flower.csv.txt","README_sites.area.csv.txt"]},
 "pollen_loads":{"doi":"10.5061/dryad.3ffbg79s7","published_version_date":"2024-06-19",
                 "files":["All_farms_floral_abundance_data.xlsx","Barcoding_data_all_specimens_RRA.xlsx","README.md"]}}
def literal(v):
    if pd.isna(v):return None
    s=str(v).strip()
    return s or None
def tokens(s):
    return {x for x in (literal(v) for v in s) if x is not None}
def numeric_profile(s):
    v=pd.to_numeric(s,errors="coerce").to_numpy(float,na_value=np.nan)
    finite=np.isfinite(v);n=int(finite.sum())
    return {"finite":n,"positive":int((finite&(v>0)).sum()),"zero":int((finite&(v==0)).sum()),
            "negative":int((finite&(v<0)).sum()),"integer_nonnegative":int((finite&(v>=0)&(v==np.floor(v))).sum())}
def column_audit(d):
    # Numeric completeness only, no biological summary or inferred units.
    out=inventory(d);out["candidate_columns"]=[]
    for i,c in enumerate(d.columns):
        s=d.iloc[:,i];u=tokens(s)
        if i<12 or len(d.columns)<=30:
            out["candidate_columns"].append({"index":i,"header":str(c),"distinct_nonempty":len(u),
                                             "numeric":numeric_profile(s)})
    # Very wide matrix axis labels are biological names/day keys, not schema fields.
    if len(d.columns)>40:
        out.pop("headers",None);out.pop("nonempty",None)
        out["columns"]=len(d.columns)
        out["nonempty_column_count"]=int(sum(bool(tokens(d.iloc[:,i])) for i in range(len(d.columns))))
        out["first_12_headers"]=[str(c) for c in d.columns[:12]]
        out["numeric_header_count"]=sum(bool(re.fullmatch(r"\d+(?:\.0)?",str(c))) for c in d.columns)
    return out
def keysets(d):
    # Only candidate source-literal key columns, no fuzzy, genus, synonym
    # or delimiter mapping. A column pair overlap is not a semantic join.
    out={}
    for i,c in enumerate(d.columns[:12]):
        s=d.iloc[:,i];u=tokens(s)
        if 5<=len(u)<=max(300,len(d)) and numeric_profile(s)["finite"]<.8*max(1,len(s)):
            out[(i,str(c))]=u
    return out
def crosswalk(tables):
    out=[]
    for (a,x),(b,y) in itertools.combinations(tables.items(),2):
        for (i,ca),u in keysets(x).items():
            for (j,cb),v in keysets(y).items():
                n=len(u&v)
                if n>=5:
                    out.append({"a":a,"a_column":ca,"a_index":i,"a_unique":len(u),
                                "b":b,"b_column":cb,"b_index":j,"b_unique":len(v),
                                "exact_overlap":n})
    return out
def readme_summary(members):
    out={}
    pattern=re.compile(r"column|species|plant|bee|site|transect|density|pollen|nectar|floral|flower|energy|abundance|farm|date|season|sample|unit|count|code|imput|estimat|mean|missing|RRA|calori|mass|cover|area|genus|family|zero",re.I)
    for name,b in members.items():
        if not name.startswith("README"):continue
        # Inspect short variable-definition snippets only; do not emit
        # researcher contacts or whole original texts.
        t=b.decode("utf-8-sig",errors="replace")
        lines=[]
        for l in t.splitlines():
            l=l.strip()
            if 0<len(l)<=350 and pattern.search(l) and not re.search(r"@|https?://|e-mail|email",l,re.I):
                lines.append(l)
        out[name]={"definition_lines":lines[:35]}
    return out
def woodland(members):
    tables={n:csv_table(b) for n,b in members.items() if n.endswith(".csv")}
    # Count schema and exact key overlap of the raw HPLC, pollen mass,
    # published derived energy and visit tables before deciding provenance.
    # Derived energy tables may include author imputation. Flower density
    # source describes only recorded partner plants, not a full local flora.
    return {"status":"schema_and_candidate_literal_keys_only",
            "tables":{n:column_audit(d) for n,d in tables.items()},
            "candidate_exact_key_overlaps":crosswalk(tables),
            "published_scope":{"network_sites":23,"bee_species":53,"partner_plants":56,
                               "nectar_raw_all_species_claim":60,"pollen_raw_species_claim":43,
                               "energy_partner_species_claim":54,
                               "nectar_measured_network_species_paper":33,
                               "imputed_partner_density_species_paper":13},
            "note":"Strict directly sampled nectar and pollen carriers must be distinguished from derived/filled energy values; local transect grain and availability frame unresolved."}
def pollen_loads(members):
    tabs={}
    for f,b in members.items():
        if not f.endswith(".xlsx"):continue
        w=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
        for s in w.sheet_names:
            d=w.parse(s,dtype=object)
            # Keep original sheet header strings. No auto-header search or
            # mapping DNA taxonomic groups to species.
            tabs[f+"::"+s]=d
    return {"status":"schema_and_candidate_literal_keys_only",
            "tables":{n:column_audit(d) for n,d in tabs.items()},
            "candidate_exact_key_overlaps":crosswalk(tabs),
            "published_scope":{"farms":3,"sampling_periods":3,"individual_bees":187,"year":2017},
            "note":"GAM-derived daily floral abundance and compiled floral-unit nectar/pollen values; DNA RRA not pollen mass. Require specimen/farm/date or documented period keys and auditable plant-taxonomic aggregation before any use/availability comparison."}
def self_test():
    a=pd.DataFrame({"plant":["a","b","c","d","e"],"count":[0,1,2,3,4]})
    b=pd.DataFrame({"species":["a","b","c","d","e"],"value":[2,3,4,5,6]})
    x=crosswalk({"a":a,"b":b})
    assert len(x)==1 and x[0]["exact_overlap"]==5
    assert numeric_profile(pd.Series([0,1,-1,"x"]))["finite"]==3
    print("FD_AVAILABLE_RESOURCE_INTAKE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--source",choices=list(SPECS));p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    out={"source":a.source,"requested":SPECS[a.source],
         "scope":"Source-only survey resource availability and use readiness. No candidate host ranking, effect, biological key admission, raw data export or functional compensation claim."}
    try:
        members,pins=acquire(SPECS[a.source]);out["pins"]=pins
        out["audit"]=woodland(members) if a.source=="woodland" else pollen_loads(members)
        out["readme"]=readme_summary(members)
    except HTTPError as e:out["audit"]={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:out["audit"]={"status":"transport_error","error_type":type(e).__name__}
    except Exception as e:out["audit"]={"status":"schema_or_integrity_unresolved","error_type":type(e).__name__,"detail":str(e)[:300]}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_AVAILABLE_RESOURCE_INTAKE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
