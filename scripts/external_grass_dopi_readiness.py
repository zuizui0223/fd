#!/usr/bin/env python3
"""External-source intake only; no ecological outcome or trait distance."""
import argparse, collections, hashlib, io, json, re, zipfile
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from external_north_american_measured_intake import get, metadata, public_file_list, API
from external_euppollnet_bee_loss import BASE, SOURCES, download
from external_emln_spatial_audit import doi_set
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_floral_replication_intake import name

DOPI_URL="https://zenodo.org/records/22876365/files/DoPI_dataset_2.0.csv?download=1"
DOPI_MD5="d1c76fc0fd4df6a6828550c5866e4af1"
GRASS_DOI="10.5061/dryad.fb96h"
DOPI_COLS=["publication","doi","article_url","methodology","pollinator_survey","plant_survey",
           "pollinator_species","pollinator_family","pollinator_order","plant_species","year","latitude","longitude","interactions","pollination"]
MAX_SITES=250
SITE=["year","latitude","longitude"]

def download_dopi(path):
    h=hashlib.sha256();m=hashlib.md5();n=0
    with urlopen(Request(DOPI_URL,headers={"User-Agent":"FD public data source intake"}),timeout=120) as f,path.open("wb") as out:
        for b in iter(lambda:f.read(1024*1024),b""):
            n+=len(b)
            if n>410_000_000:raise ValueError("DoPI source exceeds declared bound")
            h.update(b);m.update(b);out.write(b)
    if m.hexdigest()!=DOPI_MD5:raise ValueError("DoPI MD5 mismatch")
    return {"url":DOPI_URL,"md5":m.hexdigest(),"sha256":h.hexdigest(),"bytes":n}

def canonical_doi(a,b):
    # Same canonical DOI rule as previous EuPPollNet metadata audit.
    x=doi_set([a,b])
    return next(iter(x)) if len(x)==1 else None

def label_counts(s,limit=25):
    # Only controlled/short categories; suppress free-text and emails.
    v=s.fillna("").astype(str).str.strip()
    v=v.where(v.str.len().le(100)&~v.str.contains(r"@|https?://",regex=True),"<long_or_link>")
    d=v.value_counts()
    out={str(k):int(n) for k,n in d.head(limit).items()}
    return {"distinct":len(d),"counts":out,"other_rows":int(d.iloc[limit:].sum())}

def coords(d):
    d=d.copy()
    for c in SITE:d[c]=pd.to_numeric(d[c],errors="coerce")
    return d.loc[d.year.between(1800,2026)&d.year.mod(1).eq(0)&d.latitude.between(-90,90)&d.longitude.between(-180,180)].copy()

def xyz(d):
    la,lo=np.radians(d[["latitude","longitude"]].to_numpy(float)).T
    return np.column_stack([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])

def near_sources(source,parent):
    # Exclude entire DOI if any recorded coordinate-year is <=2 km from
    # any original EuPPollNet coordinate-year. Proximity is only a risk screen.
    s=source[["source",*SITE]].drop_duplicates()
    hits=set();rows=0;cut=2*np.sin(2/(2*6371.0088))
    for y,g in s.groupby("year"):
        p=parent.loc[parent.year.eq(y)]
        if p.empty:continue
        dist,_=cKDTree(xyz(p)).query(xyz(g),k=1)
        ok=dist<=cut
        hits.update(g.loc[ok,"source"]);rows+=int(ok.sum())
    return hits,rows

def support(d):
    # Counts only. No ITD values used. Coordinate equality identifies a
    # provisional carrier site; original survey methods remain to be audited.
    sites=0;units=0;quartets=0;pair_count=0;candidate_sources=set();plants=set()
    skipped=0;skip_sites=0;two_sided=0
    source_rows=collections.Counter()
    for (src,yr),q in d.groupby(["source","year"],sort=True):
        loc=[]
        for co,z in q.groupby(["latitude","longitude"],sort=True):
            e=z[["plant","visitor"]].drop_duplicates()
            if e.plant.nunique()>=5 and e.visitor.nunique()>=5:
                loc.append((co,e.groupby("plant").visitor.agg(set).to_dict()))
        sites+=len(loc)
        if len(loc)>MAX_SITES:
            skipped+=1;skip_sites+=len(loc);continue
        if len(loc)>=2:units+=1
        for (ca,a),(cb,b) in combinations(loc,2):
            common=sorted(set(a)&set(b));n=0
            two_sided+=sum(bool(a[p]-b[p]) and bool(b[p]-a[p]) for p in common)
            for p,q in combinations(common,2):
                shared=(a[p]|a[q])&(b[p]|b[q])
                if all(x-shared for x in (a[p],a[q],b[p],b[q])):
                    n+=1;plants.update((p,q))
            if n:
                quartets+=n;pair_count+=1;candidate_sources.add(src);source_rows[src]+=n
    return {"carrier_coordinate_years":sites,"source_years_with_at_least_two_carrier_sites":units,
            "same_plant_two_sided_candidates":two_sided,"reciprocal_quartets":quartets,
            "reciprocal_source_year_site_pairs":pair_count,"reciprocal_doi_sources":len(candidate_sources),
            "reciprocal_plant_species":len(plants),"reciprocal_plant_genera":len({p.split()[0] for p in plants}),
            "skipped_source_years_over_site_cap":skipped,"skipped_carrier_sites":skip_sites,
            "largest_source_quartets":max(source_rows.values(),default=0),
            "necessary_doi_count_gate":len(candidate_sources)>=10 and len(plants)>=50 and len({p.split()[0] for p in plants})>=20 and pair_count>=30,
            "interpretation":"Necessary geometry only; DOI count is not independent group count, coordinates are not certified sampled sites."}

def dopi(work):
    path=work/"dopi.csv";receipt=download_dopi(path)
    h=pd.read_csv(path,nrows=0,encoding="utf-8-sig")
    if not set(DOPI_COLS).issubset(h.columns):
        return {"status":"schema_unmatched","source":receipt,"headers":list(h.columns)}
    # Original parent source pinned by both hash and Git object.
    pins={f:download(BASE+f,work/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
    md=pd.read_csv(work/"Metadata.csv",dtype=str)
    original_dois=doi_set(md.DOI)
    par=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,usecols=["Date","Latitude","Longitude"],encoding_errors="replace")
    assert len(par)==623476
    par=par.rename(columns={"Latitude":"latitude","Longitude":"longitude"})
    par["year"]=par.Date.str.extract(r"^(\d{4})-",expand=False)
    par=coords(par)[SITE].drop_duplicates()
    tax,m,_,trait_pins=load_traits();traits,_=corrected_traits(m,"bee")
    families=tax.set_index("name").family.to_dict()
    parts=[]
    for d in pd.read_csv(path,usecols=DOPI_COLS,dtype=str,encoding="utf-8-sig",chunksize=50000,keep_default_na=False):
        d["source"]=[canonical_doi(a,b) for a,b in zip(d.doi,d.article_url)]
        parts.append(d.drop(columns=["doi","article_url"]))
    d=pd.concat(parts,ignore_index=True);del parts
    counts={"all_rows":len(d),"publication_labels":int(d.publication.nunique()),
            "single_doi_rows":int(d.source.notna().sum()),"single_doi_sources":int(d.source.nunique()),
            "methodology":label_counts(d.methodology),"pollinator_survey":label_counts(d.pollinator_survey),
            "plant_survey":label_counts(d.plant_survey),"pollination":label_counts(d.pollination),
            "parent_metadata_studies":int(md.Study_id.nunique()),"parent_metadata_dois":len(original_dois)}
    single=d.loc[d.source.notna()].copy()
    matched=set(single.source)&original_dois
    counts["exact_parent_doi_sources"]=len(matched);counts["exact_parent_doi_rows"]=int(single.source.isin(matched).sum())
    fresh=coords(single.loc[~single.source.isin(matched)])
    near,near_n=near_sources(fresh,par)
    counts["doi_disjoint_with_valid_year_coordinates"]=len(fresh)
    counts["doi_disjoint_coordinate_year_sources"]=int(fresh.source.nunique())
    counts["near_parent_same_year_doi_sources"]=len(near);counts["near_parent_coordinate_year_keys"]=near_n
    fresh=fresh.loc[~fresh.source.isin(near)].copy()
    counts["after_doi_and_proximity_exclusion_rows"]=len(fresh)
    counts["after_doi_and_proximity_exclusion_sources"]=int(fresh.source.nunique())
    counts["remaining_methodology"]=label_counts(fresh.methodology)
    counts["remaining_survey_scope"]=label_counts(fresh.pollinator_survey)
    fresh["visitor"]=fresh.pollinator_species.map(name);fresh["plant"]=fresh.plant_species.map(name)
    fam=fresh.pollinator_family.str.strip().str.casefold()
    # Count only explicit positive interaction records; missing counts not
    # imputed even if the row may signify an interaction.
    n=pd.to_numeric(fresh.interactions,errors="coerce")
    car=fresh.loc[fresh.visitor.isin(traits)&fresh.visitor.map(families).eq(fam)&
                  fresh.pollinator_order.str.strip().str.casefold().eq("hymenoptera")&
                  fresh.plant.notna()&n.gt(0)&np.isfinite(n)].copy()
    counts["positive_exact_measured_trait_carrier_rows"]=len(car)
    counts["carrier_visitor_species"]=int(car.visitor.nunique());counts["carrier_plant_species"]=int(car.plant.nunique())
    counts["carrier_sources"]=int(car.source.nunique())
    counts["carrier_methodology"]=label_counts(car.methodology)
    counts["carrier_pollinator_survey"]=label_counts(car.pollinator_survey)
    counts["carrier_plant_survey"]=label_counts(car.plant_survey)
    cols=["source",*SITE,"plant","visitor"]
    allrows=car[cols].drop_duplicates()
    # The all-method/all-scope upper support screen is NOT the strict
    # direct-visit analysis. All/all scope is still method-unverified.
    both=car.pollinator_survey.str.strip().str.casefold().eq("all")&car.plant_survey.str.strip().str.casefold().eq("all")
    counts["all_methods_all_scopes_optimistic"]=support(allrows)
    counts["all_all_survey_scope_method_unverified"]=support(car.loc[both,cols].drop_duplicates())
    return {"status":"counts_only","source":receipt,"headers":list(h.columns),
            "parent_pins":pins,"trait_pins":trait_pins,"counts":counts}

def csv_inventory(b):
    for enc in ("utf-8-sig","cp1252"):
        try:t=b.decode(enc);break
        except UnicodeDecodeError:continue
    else:return {"status":"encoding_unresolved"}
    try:
        q=pd.read_csv(io.StringIO(t),sep=None,engine="python",dtype=str,keep_default_na=False)
        return {"status":"table_schema","rows":len(q),"columns_count":len(q.columns),
                "headers":[str(k)[:100] for k in q.columns[:40]],"encoding":enc}
    except (ValueError,pd.errors.ParserError):
        return {"status":"table_schema_unresolved"}

def grass():
    u=API+"datasets/"+quote("doi:"+GRASS_DOI,safe="")
    obj,ms=metadata(u)
    out={"doi":GRASS_DOI,"metadata_sha256":ms,"title":obj.get("title"),"identifier":obj.get("identifier"),
         "version":obj.get("versionNumber"),"publication_date":obj.get("publicationDate"),"license":obj.get("license")}
    ver=obj.get("_links",{}).get("stash:version",{}).get("href","")
    if not re.fullmatch(r"/api/v2/versions/\d+",ver):
        vv,vs=metadata(u+"/versions");out["versions_metadata_sha256"]=vs
        v=max(vv["_embedded"]["stash:versions"],key=lambda x:int(x.get("versionNumber",0)))
        ver=v["_links"]["self"]["href"]
    assert re.fullmatch(r"/api/v2/versions/\d+",ver)
    version=ver.rsplit("/",1)[-1];out["version_id"]=version
    f,fs=metadata(API+"versions/"+version+"/files");out["files_metadata_sha256"]=fs;out["files"]=public_file_list(f)
    # Standard publisher dataset archive, one attempt, not a retry of the
    # separately failed web-preview individual README request.
    b=get(API+"versions/"+version+"/download")
    out["archive_sha256"]=hashlib.sha256(b).hexdigest()
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        out["archive_members"]=[{"name":x.filename,"bytes":x.file_size} for x in z.infolist() if not x.is_dir()]
        table=[]
        for f in out["files"]:
            members=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==Path(str(f["path"])).name]
            if len(members)!=1:raise ValueError("Publisher file mismatch")
            raw=z.read(members[0])
            if f.get("digest") and f.get("digestType"):
                k=str(f["digestType"]).lower().replace("-","")
                if k not in ("md5","sha1","sha256","sha512"):raise ValueError("Unsupported checksum")
                assert hashlib.new(k,raw).hexdigest().lower()==str(f["digest"]).lower()
                f["verified_digest"]=True
            f["sha256"]=hashlib.sha256(raw).hexdigest()
            if f["path"].lower().endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(raw)) as nested:
                    for item in nested.infolist():
                        if item.is_dir():continue
                        q={"name":item.filename,"bytes":item.file_size}
                        if item.file_size>25_000_000:raise ValueError("Nested member too large")
                        v=nested.read(item);q["sha256"]=hashlib.sha256(v).hexdigest()
                        if Path(item.filename).suffix.lower() in (".csv",".tsv",".txt"):
                            q.update(csv_inventory(v))
                        elif Path(item.filename).suffix.lower() in (".xls",".xlsx"):
                            book=pd.ExcelFile(io.BytesIO(v),engine="xlrd" if Path(item.filename).suffix.lower()==".xls" else "openpyxl")
                            q["sheets"]=[]
                            for sh in book.sheet_names:
                                a=pd.read_excel(book,sheet_name=sh,dtype=object)
                                q["sheets"].append({"sheet":sh,"rows":len(a),"columns_count":len(a.columns),"headers":[str(k)[:100] for k in a.columns[:40]]})
                        table.append(q)
        out["nested_inventory"]=table
    out["status"]="archive_schema_audited"
    return out

def self_test():
    assert canonical_doi("https://doi.org/10.1234/ABC","")== "10.1234/abc"
    assert canonical_doi("10.1234/a","10.1234/b") is None
    p=pd.DataFrame([(2019,0.,0.)],columns=SITE)
    s=pd.DataFrame([("a",2019,0.,.005),("b",2019,0.,.05),("c",2020,0.,0.)],columns=["source",*SITE])
    assert near_sources(s,p)==({"a"},1)
    rows=[]
    for x in (1.,2.):
        for k in range(5):
            rows.append(("s",2019,x,0.,f"Plant p{k}",f"Bee {x} {k}"))
    q=pd.DataFrame(rows,columns=["source",*SITE,"plant","visitor"])
    v=support(q)
    assert v["reciprocal_quartets"]==10 and v["reciprocal_source_year_site_pairs"]==1 and not v["necessary_doi_count_gate"]
    print("FD_GRASS_DOPI_READINESS_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=["grass","dopi"]);p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None or args.source is None:p.error("--source and --out required")
    try:
        with TemporaryDirectory() as td:
            result=grass() if args.source=="grass" else dopi(Path(td))
    except HTTPError as e:
        result={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:
        result={"status":"transport_error","error_type":type(e).__name__}
    # Integrity/schema exceptions fail closed; never print source rows.
    out={"source":args.source,"result":result,"scope":"Outcome-blind public source inventory and necessary support only; no ecological effect or certification of independence."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_GRASS_DOPI_READINESS_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
