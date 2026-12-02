#!/usr/bin/env python3
"""Public 25-km bee occurrence and climate grid intake, no effects."""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import quote
from urllib.error import HTTPError, URLError
import pandas as pd
import numpy as np
import shapefile
from external_north_american_measured_intake import API, metadata, public_file_list, get
DOI="10.5061/dryad.5tb2rbp8n"
WANTED=["Aggregated_Data.csv","Aggregated_Data_GBIF.csv","Aggregated_Data_STEP.csv",
        "Grid.dbf","Grid.prj","centroid.dbf","centroid.shp","centroid.shx","centroid.prj",
        "Diversity_Env_All.csv","Diversity_Env_All_pred.csv","README.md","Data_Aggregation_Cleaning.R","Modelling_Script.R"]
MAX=135_000_000

def acquire():
    u=API+"datasets/"+quote("doi:"+DOI,safe="")
    obj,mh=metadata(u)
    assert obj["identifier"].casefold()=="doi:"+DOI
    ver=obj.get("_links",{}).get("stash:version",{}).get("href","")
    if not re.fullmatch(r"/api/v2/versions/\d+",ver):
        vv,_=metadata(u+"/versions")
        v=max(vv["_embedded"]["stash:versions"],key=lambda x:int(x.get("versionNumber",0)))
        ver=v["_links"]["self"]["href"]
    assert re.fullmatch(r"/api/v2/versions/\d+",ver)
    version=ver.rsplit("/",1)[-1]
    f,fh=metadata(API+"versions/"+version+"/files?per_page=100")
    files=public_file_list(f)
    page_hashes=[fh]
    # Follow only publisher pagination within the exact version file endpoint.
    seen=set()
    while f.get("_links",{}).get("next",{}).get("href"):
        href=f["_links"]["next"]["href"]
        assert re.fullmatch(r"(?:https://datadryad\.org)?/api/v2/versions/"+version+r"/files\?[^\s#]+",href) and href not in seen
        seen.add(href)
        f,h=metadata(href if href.startswith("https://") else "https://datadryad.org"+href)
        page_hashes.append(h);files.extend(public_file_list(f))
        assert len(seen)<10
    print("FD_CLIMATE_GRID_PUBLISHER_FILES",json.dumps({"version_id":version,"files":files,"page_hashes":page_hashes},allow_nan=False),flush=True)
    # Publisher lists 101.46 MB. Download official version archive once.
    b=get(API+"versions/"+version+"/download",MAX)
    data={};pins={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        print("FD_CLIMATE_GRID_ARCHIVE_FILES",json.dumps([{"name":x.filename,"bytes":x.file_size} for x in z.infolist() if not x.is_dir()]),flush=True)
        for name in WANTED:
            matches=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==name]
            pub=[x for x in files if Path(str(x["path"])).name==name]
            if len(matches)!=1 or len(pub)!=1 or matches[0].file_size>60_000_000:
                raise ValueError(f"File identity or bounded size mismatch: {name}: archive={len(matches)} publisher={len(pub)}")
            raw=z.read(matches[0]);f=pub[0]
            kind=str(f.get("digestType","")).lower().replace("-","")
            assert kind in ("md5","sha1","sha256","sha512") and hashlib.new(kind,raw).hexdigest().lower()==str(f["digest"]).lower()
            pins[name]={"sha256":hashlib.sha256(raw).hexdigest(),"bytes":len(raw),"publisher_digest_verified":True}
            data[name]=raw
    return data,{"doi":DOI,"version_id":version,"version":obj.get("versionNumber"),"publication_date":obj.get("publicationDate"),
                 "license":obj.get("license"),"metadata_sha256":mh,"files_metadata_sha256":fh,"files_metadata_page_sha256":page_hashes,
                 "archive_bytes":len(b),"member_pins":pins}

def csv(raw):
    for enc in ("utf-8-sig","cp1252"):
        try:return pd.read_csv(io.BytesIO(raw),encoding=enc,low_memory=False)
        except UnicodeDecodeError:continue
    raise ValueError("encoding unresolved")

def dbf(raw):
    r=shapefile.Reader(dbf=io.BytesIO(raw),encoding="latin1")
    cols=[x[0] for x in r.fields[1:]]
    return pd.DataFrame(list(r.records()),columns=cols)

def inventory(d):
    cols={}
    for c in d:
        s=d[c];x=pd.to_numeric(s,errors="coerce");n=x.notna()
        cols[str(c)]={"nonmissing":int(s.notna().sum()),"distinct":int(s.nunique()),
            "numeric_finite":int(np.isfinite(x).sum()),"numeric_range":[float(x[n].min()),float(x[n].max())] if n.any() and np.isfinite(x[n]).all() else None}
    return {"rows":len(d),"columns":cols}

def source_doc(raw,pattern):
    s=raw.decode("utf-8-sig",errors="replace")
    lines=[re.sub(r"\S+@\S+","[redacted]",x.strip())[:450] for x in s.splitlines() if re.search(pattern,x,re.I) and "@" not in x]
    return lines[:45]

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);args=p.parse_args()
    try:
        data,pins=acquire()
        inv={k:inventory(csv(v) if k.endswith(".csv") else dbf(v)) for k,v in data.items() if k.endswith((".csv",".dbf"))}
        out={"status":"schema_audited","receipt":pins,"inventory":inv,
            "grid_projection":data["Grid.prj"].decode("ascii",errors="replace"),
            "centroid_projection":data["centroid.prj"].decode("ascii",errors="replace"),
            "readme_excerpt":source_doc(data["README.md"],r"aggregated|grid|species|year|climat|temp|precip|bioclim|worldclim|centroid|column|record|ID"),
            "aggregation_code_excerpt":source_doc(data["Data_Aggregation_Cleaning.R"],r"Aggregated_Data|aggregate\(|group_by\(|Grid\$|colnames\(|names\("),
            "model_code_excerpt":source_doc(data["Modelling_Script.R"],r"Tavg|Tmean|Temp|bio_?1\b|bio_?12\b|WorldClim|precip|Prcp|Grid\$|centroid")}
    except HTTPError as e:out={"status":"http_error","http_status":int(e.code)}
    except (TimeoutError,URLError) as e:out={"status":"transport_error","error_type":type(e).__name__}
    out["scope"]="Public publisher file/schema and climate grid intake only; no niche distances, network effects, protected raw rows or coordinate export."
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_CLIMATE_DISTRIBUTION_INTAKE",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
