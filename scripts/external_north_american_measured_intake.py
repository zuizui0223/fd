#!/usr/bin/env python3
"""Outcome-blind source intake for North American measured flower visitors."""
import argparse, collections, hashlib, io, json, re, zipfile
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError
from urllib.parse import quote
from pathlib import Path
from itertools import combinations
import pandas as pd
import numpy as np

DOIS={"alberta":"10.5061/dryad.1vhhmgqzg","colorado":"10.5061/dryad.rfj6q579h","montana":"10.5061/dryad.stqjq2c4m"}
API="https://datadryad.org/api/v2/"
MAX=25_000_000

def get(url,maximum=MAX):
    with urlopen(Request(url,headers={"User-Agent":"fd-public-research-intake/1.0"}),timeout=45) as f:
        b=f.read(maximum+1)
    if len(b)>maximum:raise ValueError("Source exceeds bounded intake size")
    return b

def metadata(url):
    b=get(url);return json.loads(b),hashlib.sha256(b).hexdigest()

def public_file_list(obj):
    # Return published file metadata only, not author/contact information.
    return [{k:f.get(k) for k in ("path","size","digest","digestType","status")} for f in obj.get("_embedded",{}).get("stash:files",[])]

def dryad(label,doi):
    url=API+"datasets/"+quote("doi:"+doi,safe="")
    ans={"doi":doi,"metadata_endpoint":url,"status":"pending"}
    try:
        obj,digest=metadata(url)
        ans.update(metadata_sha256=digest,title=obj.get("title"),identifier=obj.get("identifier"),
                   version=obj.get("versionNumber"),publication_date=obj.get("publicationDate"),license=obj.get("license"))
        ver=obj.get("_links",{}).get("stash:version",{}).get("href")
        if isinstance(ver,str) and re.fullmatch(r"/api/v2/versions/\d+",ver):
            version=ver.rsplit("/",1)[1]
        else:
            # Official version listing, no inference from file IDs.
            vv,vsha=metadata(url+"/versions");ans["versions_metadata_sha256"]=vsha
            versions=vv.get("_embedded",{}).get("stash:versions",[])
            if not versions:
                ans["status"]="metadata_no_version_schema";return ans
            v=max(versions,key=lambda z:int(z.get("versionNumber",0)))
            href=v.get("_links",{}).get("self",{}).get("href","")
            if not re.fullmatch(r"/api/v2/versions/\d+",href):
                ans["status"]="metadata_no_version_id";return ans
            version=href.rsplit("/",1)[1]
        ans["version_id"]=version
        f,fs=metadata(API+"versions/"+version+"/files");ans["files_metadata_sha256"]=fs;ans["files"]=public_file_list(f)
        ans["status"]="metadata_only"
        if label!="alberta":return ans
        # Only Alberta has individual morphology and local annual interaction
        # rows in the same published workbook. Use one official version
        # download attempt; no alternate route following an access denial.
        ans["archive_endpoint"]=API+"versions/"+version+"/download"
        b=get(ans["archive_endpoint"])
        ans["archive_sha256"]=hashlib.sha256(b).hexdigest();ans["archive_bytes"]=len(b)
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            ans["members"]=[{"name":x.filename,"bytes":x.file_size} for x in z.infolist() if not x.is_dir()]
            books=[x for x in z.infolist() if Path(x.filename).name=="Dryad_Worthy.xlsx" and not x.is_dir()]
            if len(books)!=1 or books[0].file_size>MAX:
                ans["status"]="unexpected_workbook";return ans
            data=z.read(books[0])
        ans["workbook_sha256"]=hashlib.sha256(data).hexdigest()
        assert version=="362263" and ans["workbook_sha256"]=="398e5997c573e83365ca07b3c9ae5449ec72d8567edb969a0bcf5455c12858aa"
        # Check published byte digest if supplied.
        candidates=[x for x in ans["files"] if Path(str(x["path"])).name=="Dryad_Worthy.xlsx"]
        if len(candidates)==1 and candidates[0].get("digest") and candidates[0].get("digestType"):
            kind=str(candidates[0]["digestType"]).lower().replace("-","")
            if kind not in ("md5","sha1","sha256","sha512"):raise ValueError("Unsupported publisher digest")
            assert hashlib.new(kind,data).hexdigest().lower()==str(candidates[0]["digest"]).lower()
            ans["publisher_workbook_digest_verified"]=True
        else:ans["publisher_workbook_digest_verified"]=False
        ans["workbook"]=workbook(data);ans["status"]="workbook_audited"
    except HTTPError as e:
        ans.update(status="http_error",http_status=int(e.code))
    except (URLError,TimeoutError) as e:
        ans.update(status="transport_error",error_type=type(e).__name__)
    except Exception as e:
        ans.update(status="schema_or_integrity_failure",error_type=type(e).__name__)
    return ans

def clean(x):
    return x.astype("string").str.strip()

def exact_binomial(x):
    return x.str.fullmatch(r"[A-Z][a-z]+ [a-z][a-z-]+",na=False)

def support(vis,site="Transect_ID"):
    # Count eligible geometry only; never calculate trait distances or effects.
    groups={}
    for s,z in vis.groupby(site):
        plants=z.groupby("Plant_ID")["Species_ID"].agg(set).to_dict()
        if len(plants)>=5 and len(set.union(*plants.values()))>=5:groups[s]=plants
    n=0;types=collections.defaultdict(list)
    for (s,a),(t,b) in combinations(groups.items(),2):
        for p,q in combinations(sorted(set(a)&set(b)),2):
            shared=(a[p]|a[q])&(b[p]|b[q])
            if all(x-shared for x in (a[p],a[q],b[p],b[q])):
                n+=1;types[(p,q)].append((s,t))
    qualified=[v for v in types.values() if len(set(x for a in v for x in a))>=10 and len(v)>=20]
    pairs=set(x for v in qualified for x in v);sites=set(x for a in pairs for x in a)
    plants=set(x for k,v in types.items() if len(set(x for a in v for x in a))>=10 and len(v)>=20 for x in k)
    return {"carrier_site_networks":len(groups),"quartets_before_pair_gate":n,
            "plant_pair_types_before_gate":len(types),"qualified_pair_types":len(qualified),
            "qualified_quartets":sum(map(len,qualified)),"qualified_sites":len(sites),"qualified_site_pairs":len(pairs),
            "qualified_plants":len(plants),"case_gate":len(sites)>=15 and len(pairs)>=30 and len(qualified)>=2 and len(plants)>=3}

def audit_tables(v,m):
    reqv={"Insect_ID","Species_ID","Plant_ID","Transect_ID","Order.group","Date_DMY"}
    reqm={"Insect_ID","Species_ID","Included in Peralta et al 2024","Thorax Width (mm)"}
    if not reqv.issubset(v) or not reqm.issubset(m):return {"status":"documented_headers_unmatched"}
    v=v.copy();m=m.copy()
    key=["Insect_ID","Species_ID"]
    for c in reqv:v[c]=clean(v[c])
    for c in reqm:m[c]=clean(m[c])
    # Insect_ID is documented as unique only within transect. Measurement
    # sheet may omit transect. Exclude every duplicate composite key,
    # even if a convenient first match would be available.
    def valid_key(x):return x[key].notna().all(axis=1)&x[key].ne("").all(axis=1)
    v=v.loc[valid_key(v)];m=m.loc[valid_key(m)]
    vd=v.duplicated(key,keep=False);md=m.duplicated(key,keep=False)
    q=m.loc[~md].merge(v.loc[~vd],on=key,how="inner",validate="one_to_one",suffixes=("_measurement",""))
    value=pd.to_numeric(q["Thorax Width (mm)"],errors="coerce")
    yes=q["Included in Peralta et al 2024"].str.casefold().eq("yes")
    valid=np.isfinite(value)&value.gt(0)
    exact=exact_binomial(q.Species_ID)&exact_binomial(q.Plant_ID)
    dated=pd.to_datetime(q.Date_DMY,errors="coerce",dayfirst=True).dt.year.eq(2019)
    # Yes is the documented original Peralta bee-analysis inclusion flag;
    # report source group counts to review its taxonomic scope. No inferred bee IDs.
    carrier=q.loc[yes&valid&exact&dated&q.Transect_ID.notna()&q.Transect_ID.ne("")]
    counts={"status":"counts_only","interaction_key_valid":len(v),"measurement_key_valid":len(m),
            "interaction_duplicate_key_rows":int(vd.sum()),"measurement_duplicate_key_rows":int(md.sum()),
            "unique_joined":len(q),"included_flag_counts":{str(k):int(n) for k,n in q["Included in Peralta et al 2024"].value_counts(dropna=False).items()},
            "yes_with_positive_measurement":int((yes&valid).sum()),"yes_positive_exact_2019":len(carrier),
            "yes_positive_group_counts":{str(k):int(n) for k,n in q.loc[yes&valid,"Order.group"].value_counts(dropna=False).items()},
            "carrier_sites":int(carrier.Transect_ID.nunique()),"carrier_plants":int(carrier.Plant_ID.nunique()),
            "carrier_visitor_species":int(carrier.Species_ID.nunique())}
    # Diagnostic only: preserve the originally registered exact/date filter,
    # while isolating which prerequisite caused zero eligible rows. No
    # replacement dates, names, or newly eligible empirical comparisons.
    positive=yes&valid
    bee=exact_binomial(q.Species_ID);plant=exact_binomial(q.Plant_ID)
    nonempty=q.Transect_ID.notna()&q.Transect_ID.ne("")
    def n(mask):return int((positive&mask).sum())
    dates=pd.to_datetime(q.Date_DMY,errors="coerce",dayfirst=True)
    def shapes(x):
        return {str(k):int(v) for k,v in x.fillna("").str.replace(r"[A-Z]","A",regex=True).str.replace(r"[a-z]","a",regex=True).str.replace(r"[0-9]","0",regex=True).value_counts().head(10).items()}
    counts["predicate_diagnostics"]={"positive_yes":int(positive.sum()),
          "exact_visitor":n(bee),"exact_plant":n(plant),"both_exact":n(bee&plant),
          "date_parseable":n(dates.notna()),"year_2019":n(dated),"site_nonempty":n(nonempty),
          "parsed_year_counts":{str(k):int(v) for k,v in dates.loc[positive].dt.year.value_counts(dropna=False).items()},
          "date_shapes":shapes(q.loc[positive,"Date_DMY"]),
          "visitor_name_shapes":shapes(q.loc[positive,"Species_ID"]),
          "plant_name_shapes":shapes(q.loc[positive,"Plant_ID"])}
    # Necessary upper-bound screen on all unambiguous measured Yes records,
    # with source labels unchanged, ignoring name/date gates for diagnostics
    # only. Source label identity is not certified species identity here.
    optimistic=q.loc[positive&nonempty&q.Species_ID.notna()&q.Plant_ID.notna()&q.Plant_ID.ne("")]
    counts["optimistic_original_label_geometry_not_an_eligible_analysis"]=support(optimistic)
    counts["binary_geometry_support_upper_bound"]=support(carrier)
    # This is a necessary support screen only, not a final cell-level
    # measured-coverage gate. No ecological test is permitted here.
    return counts

def workbook(data):
    excel=pd.ExcelFile(io.BytesIO(data),engine="openpyxl")
    result={"sheets":[]}
    tables={}
    for n in excel.sheet_names:
        q=pd.read_excel(excel,sheet_name=n,dtype=object)
        q.columns=[str(x).strip() for x in q.columns]
        result["sheets"].append({"sheet":n,"rows":len(q),"headers":list(q.columns)})
        tables[n]=q
    if "Interaction Data 2019" in tables and "Measurements" in tables:
        result["join_audit"]=audit_tables(tables["Interaction Data 2019"],tables["Measurements"])
    else:result["join_audit"]={"status":"documented_sheets_unmatched"}
    return result

def figshare():
    url="https://api.figshare.com/v2/articles/25008425/versions/1"
    out={"endpoint":url,"status":"pending"}
    try:
        j,d=metadata(url);out.update(status="metadata_only",metadata_sha256=d,title=j.get("title"),
            version=j.get("version"),doi=j.get("doi"),license=(j.get("license") or {}).get("name"),
            files=[{k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5")} for f in j.get("files",[])])
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except Exception as e:out.update(status="transport_or_schema_failure",error_type=type(e).__name__)
    return out

def self_test():
    v=pd.DataFrame([("i1","Apis mellifera","Rosa alba","a","bee","2019-06-01"),
                    ("i2","Apis mellifera","Rosa alba","a","bee","2019-06-01"),
                    ("i2","Apis mellifera","Rosa alba","b","bee","2019-06-01")],
        columns=["Insect_ID","Species_ID","Plant_ID","Transect_ID","Order.group","Date_DMY"])
    m=pd.DataFrame([("i1","Apis mellifera","Yes",2),("i2","Apis mellifera","Yes",3)],
        columns=["Insect_ID","Species_ID","Included in Peralta et al 2024","Thorax Width (mm)"])
    z=audit_tables(v,m);assert z["unique_joined"]==1 and z["interaction_duplicate_key_rows"]==2
    assert z["yes_positive_exact_2019"]==1 and not z["binary_geometry_support_upper_bound"]["case_gate"]
    print("FD_NORTH_AMERICAN_MEASURED_INTAKE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    ans={}
    for label,doi in DOIS.items():
        ans[label]=dryad(label,doi)
        print("FD_NA_SOURCE",label,json.dumps(ans[label],allow_nan=False),flush=True)
    ans["montana_traits"]=figshare()
    result={"sources":ans,"scope":"Outcome-blind public source, identifier and necessary support intake only. No morphology effect, independent replication or threshold change."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_NORTH_AMERICAN_MEASURED_INTAKE_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
