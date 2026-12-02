#!/usr/bin/env python3
"""Metadata-only recovery and original Olympus source schema check; no effect."""
import argparse, collections, hashlib, io, json, re, time, zipfile
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request,urlopen
import pandas as pd
from external_dopi_source_audit import norm,components,BASE,SOURCES,download,doi_set,ROOT
from external_eupolltrait_provenance import ORCID,valid_orcid
from external_north_american_measured_intake import API,metadata,public_file_list,get
LEDGER=ROOT/"results/20261202_external_dopi_source_audit/source_audit_from_verified_job_log.json"
OLYMPUS="10.5061/dryad.8pk0p2nq9"
CANDIDATE_DATASETS={"10.5281/zenodo.20513041","10.5519/0062900"}
MANUAL_PAIRS=[("10.1007/s11829-025-10179-5","10.3897/bdj.13.e144560"),
              ("10.1016/j.gecco.2024.e02808","10.1111/1365-2435.14718")]

def fetch_json(url):
    attempts=[]
    for i in range(2):
        try:
            with urlopen(Request(url,headers={"User-Agent":"fd-bibliographic-audit/1.0","Accept":"application/json"}),timeout=20) as f:
                b=f.read(5_000_001)
            if len(b)>5_000_000:raise ValueError("metadata exceeds bound")
            return json.loads(b),hashlib.sha256(b).hexdigest(),attempts+[{"status":"ok"}]
        except HTTPError as e:
            attempts.append({"status":"http_error","http_status":int(e.code)})
            if i==0 and e.code in (429,500,502,503,504):
                delay=e.headers.get("Retry-After","") if e.headers else ""
                if delay.isdigit() and int(delay)>30:break
                time.sleep(max(2,int(delay)) if delay.isdigit() else 3)
                continue
            break
        except (TimeoutError,URLError) as e:
            attempts.append({"status":"transport_error","error_type":type(e).__name__})
            if i==0:time.sleep(2);continue
            break
        except (ValueError,TypeError) as e:
            attempts.append({"status":"decode_error","error_type":type(e).__name__});break
    return None,None,attempts

def person(family,given,orc):
    f,g=norm(family),norm(given);n=f+"|"+g if f and len(g)>1 else None
    o=str(orc).rsplit("/",1)[-1].upper()
    return n,o if ORCID.fullmatch(o) and valid_orcid(o) else None

def resolve(doi):
    # Known dataset/archive DOI registrations go to DataCite; other items
    # use Crossref. A registry 404 permits a lookup in the other registry,
    # not a bypass of access denial (403/401 never retried elsewhere).
    initial="datacite" if doi in CANDIDATE_DATASETS or doi.startswith(("10.5061/","10.5281/")) else "crossref"
    audit=[]
    for registry in (initial,"crossref" if initial=="datacite" else "datacite"):
        url=("https://api.crossref.org/works/" if registry=="crossref" else "https://api.datacite.org/dois/")+quote(doi,safe="")
        obj,h,attempts=fetch_json(url);audit.append({"registry":registry,"attempts":attempts})
        if obj is None:
            if attempts[-1].get("http_status")==404 and len(audit)==1:continue
            break
        try:
            names=set();orcids=set();related=set()
            if registry=="crossref":
                m=obj["message"];assert m["DOI"].casefold()==doi
                title=str(m.get("title",[""])[0]);kind=m.get("type")
                year=m.get("published",{}).get("date-parts",[[None]])[0][0]
                for a in m.get("author",[]):
                    n,o=person(a.get("family",""),a.get("given",""),a.get("ORCID",""))
                    if n:names.add(n)
                    if o:orcids.add(o)
                for items in m.get("relation",{}).values():
                    for v in items:
                        if v.get("id-type")=="doi":related.update(doi_set([v.get("id","")]))
            else:
                m=obj["data"]["attributes"];assert m["doi"].casefold()==doi
                title=str(m.get("titles",[{}])[0].get("title",""));kind=m.get("types",{}).get("resourceTypeGeneral")
                year=m.get("publicationYear")
                for a in m.get("creators",[]):
                    n,o=person(a.get("familyName",""),a.get("givenName",""),"")
                    if n:names.add(n)
                    for ident in a.get("nameIdentifiers",[]):
                        _,o=person("","",ident.get("nameIdentifier",""))
                        if o:orcids.add(o)
                for v in m.get("relatedIdentifiers",[]):
                    if str(v.get("relatedIdentifierType","")).casefold()=="doi":
                        related.update(doi_set([v.get("relatedIdentifier","")]))
            ok=bool(norm(title) and (names or orcids))
            return {"status":"retrieved" if ok else "incomplete_metadata","registry":registry,"title":title,
                    "type":kind,"year":year,"names":names,"orcids":orcids,"related":related,"sha256":h,"attempt_log":audit}
        except (KeyError,IndexError,TypeError,ValueError,AssertionError) as e:
            audit[-1]["schema_error"]=type(e).__name__;break
    return {"status":"unresolved","attempt_log":audit}

def metadata_audit(parent,rows):
    candidate={x["doi"]:x for x in rows}
    assert len(candidate)==19 and sum(x["support"]["reciprocal_quartets"] for x in rows)==2446
    parent_dois=doi_set(parent.DOI);assert len(parent_dois)==36
    meta={}
    for d in sorted(parent_dois|set(candidate)):
        meta[d]=resolve(d)
        time.sleep(.35) # bounded sequential public registry access
    known=[meta[d] for d in parent_dois if meta[d]["status"]=="retrieved"]
    pn=set().union(*(x["names"] for x in known));po=set().union(*(x["orcids"] for x in known))
    # Original compiler's valid public ORCIDs supplement unresolved DOI
    # registry entries; no raw IDs or names exported.
    raw={o.upper() for s in parent.Orcids.fillna("") for o in ORCID.findall(s)}
    po|={o for o in raw if valid_orcid(o)}
    pt={norm(x["title"]) for x in known if norm(x["title"])}
    p_related=set().union(*(x["related"] for x in known))
    keep=set();shared=set();direct=set();unresolved=set()
    for doi in candidate:
        x=meta[doi]
        if x["status"]!="retrieved":unresolved.add(doi);continue
        if norm(x["title"]) in pt or x["related"]&parent_dois or doi in p_related:direct.add(doi)
        if x["names"]&pn or x["orcids"]&po:shared.add(doi)
        if doi not in direct:keep.add(doi)
    # The two documented project risks are conservative grouping edges,
    # not demonstrated exact duplicates. This stage has NO original site
    # table, so cannot reconstruct proximity links among candidate sources.
    pairs={tuple(sorted(x)) for x in MANUAL_PAIRS if set(x)<=keep}
    mp,reasons=components(keep,meta,pairs)
    # components() labels supplied pair edges near_same_year; relabel here:
    if "near_same_year" in reasons:reasons["manual_project_link"]=reasons.pop("near_same_year")
    def upper(ss):
        links={tuple(sorted(x)) for x in MANUAL_PAIRS if set(x)<=ss}
        cm,_=components(ss,meta,links)
        z=[candidate[x]["support"] for x in sorted(ss)]
        return {"doi_sources":len(ss),"max_bibliographic_groups_before_spatial_and_method_review":len(set(cm.values())),
                "quartet_sum_before_method_review":sum(x["reciprocal_quartets"] for x in z),
                "plant_union_upper_bound":sum(x["reciprocal_plant_species"] for x in z),
                "genus_union_upper_bound":sum(x["reciprocal_plant_genera"] for x in z),
                "site_pairs_sum":sum(x["reciprocal_source_year_site_pairs"] for x in z)}
    groups={x:f"C{i+1:02d}" for i,x in enumerate(sorted(set(mp.values())))}
    def public(d):
        x=meta[d]
        return {"doi":d,"status":x["status"],"registry":x.get("registry"),"title":x.get("title"),"type":x.get("type"),
                "publication_year":x.get("year"),"metadata_sha256":x.get("sha256"),"attempt_log":x["attempt_log"],
                "complete_author_tokens":len(x.get("names",set())),"valid_orcid_tokens":len(x.get("orcids",set())),
                "related_doi_count":len(x.get("related",set()))}
    return {"candidate_records":[dict(public(d),quartets=candidate[d]["support"]["reciprocal_quartets"],
                        title_related_parent_risk=d in direct,shared_parent_author_risk=d in shared,
                        provisional_component=groups.get(mp.get(d))) for d in sorted(candidate)],
            "parent_records":[public(d) for d in sorted(parent_dois)],
            "parent_resolved":len(known),"candidate_resolved":19-len(unresolved),
            "candidate_title_related_excluded":len(direct),"candidate_parent_author_risk":len(shared),
            "component_edges":reasons,"resolved_metadata_only_ceiling":upper(keep),
            "exclude_parent_author_ceiling":upper(keep-shared),
            "manual_project_pairs":[list(x) for x in MANUAL_PAIRS],
            "scope":"Bibliographic-only ceiling. No exact union support, within-DoPI proximity grouping, study-method admission, ecological effect or independence certification."}

def olympus():
    # Official original archive, version identified through public metadata.
    # Inspect schema only, not any biological outcomes or coordinates.
    out={"doi":OLYMPUS,"status":"pending"}
    try:
        u=API+"datasets/"+quote("doi:"+OLYMPUS,safe="")
        obj,h=metadata(u);out.update(title=obj.get("title"),metadata_sha256=h,version=obj.get("versionNumber"),license=obj.get("license"))
        ver=obj.get("_links",{}).get("stash:version",{}).get("href","")
        if not re.fullmatch(r"/api/v2/versions/\d+",ver):
            vv,vs=metadata(u+"/versions");out["versions_metadata_sha256"]=vs
            v=max(vv["_embedded"]["stash:versions"],key=lambda x:int(x.get("versionNumber",0)))
            ver=v["_links"]["self"]["href"]
        assert re.fullmatch(r"/api/v2/versions/\d+",ver)
        version=ver.rsplit("/",1)[-1];out["version_id"]=version
        f,fs=metadata(API+"versions/"+version+"/files");out["files_metadata_sha256"]=fs;out["files"]=public_file_list(f)
        b=get(API+"versions/"+version+"/download")
        out["archive_sha256"]=hashlib.sha256(b).hexdigest()
        tables=[];readme=[]
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            for f in out["files"]:
                a=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==Path(str(f["path"])).name]
                assert len(a)==1 and a[0].file_size<=25_000_000
                raw=z.read(a[0]);kind=str(f.get("digestType","")).lower().replace("-","")
                assert kind in ("md5","sha1","sha256","sha512") and hashlib.new(kind,raw).hexdigest().lower()==str(f["digest"]).lower()
                f["sha256"]=hashlib.sha256(raw).hexdigest();f["publisher_digest_verified"]=True
                if str(f["path"]).lower().endswith(".xlsx"):
                    book=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
                    for sh in book.sheet_names:
                        q=pd.read_excel(book,sheet_name=sh,dtype=object)
                        # Column labels only; no row identities, coordinates
                        # or individual biological measurements.
                        tables.append({"file":f["path"],"sheet":sh,"rows":len(q),"columns":len(q.columns),
                                       "headers":[str(k)[:100] for k in q.columns[:35]]})
                elif "readme" in str(f["path"]).lower():
                    for enc in ("utf-8-sig","cp1252","latin-1"):
                        try:t=raw.decode(enc);break
                        except UnicodeDecodeError:continue
                    # Short documentation excerpts, suppress emails and
                    # exact locations. No raw data row export.
                    readme=[re.sub(r"\S+@\S+","[redacted]",s.strip())[:300] for s in t.splitlines()
                            if re.search("sheet|column|raw_network|site code|year|species code|interaction|Apis",s,re.I) and "@" not in s][:25]
        out.update(status="archive_schema_audited",tables=tables,documentation_excerpt=readme)
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except (TimeoutError,URLError) as e:out.update(status="transport_error",error_type=type(e).__name__)
    except (ValueError,KeyError,IndexError,TypeError,AssertionError,zipfile.BadZipFile) as e:out.update(status="schema_or_integrity_failure",error_type=type(e).__name__)
    return out

def self_test():
    assert person("Example","Alice","0000-0002-1825-0097")==("example|alice","0000-0002-1825-0097")
    assert person("Example","A","0000-0002-1825-0098")== (None,None)
    print("FD_DOPI_REGISTRY_REPAIR_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]["audit"]
    # Do not download the 385 MB source again.
    with TemporaryDirectory() as tmp:
        w=Path(tmp);sha,blob=SOURCES["Metadata.csv"]
        pin=download(BASE+"Metadata.csv",w/"Metadata.csv",sha,5_000_000,blob)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    om=olympus()
    print("FD_OLYMPUS_ORIGINAL_SCHEMA",json.dumps(om,allow_nan=False),flush=True)
    audit=metadata_audit(md,old["candidate_sources"])
    out={"parent_metadata_pin":pin,"old_audit_sha256":hashlib.sha256(LEDGER.read_bytes()).hexdigest(),
         "olympus_original_schema":om,"registry_repair":audit}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_DOPI_REGISTRY_REPAIR_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
