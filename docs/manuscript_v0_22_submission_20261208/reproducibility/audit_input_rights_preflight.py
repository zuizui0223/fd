#!/usr/bin/env python3
"""Verify saved pins and query public record metadata only, never biological data."""
import argparse, hashlib, json, re, subprocess, urllib.request, urllib.parse
from pathlib import Path

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
PLAN=HERE/"AUTHOR_ONLY_INPUT_RIGHTS_PLAN.json"
MAX=4_000_000
HOSTS={"api.datacite.org","zenodo.org","www.envidat.ch","envidat.ch","data.nhm.ac.uk"}

def check(ok,msg):
    if not ok:raise ValueError(msg)
def read(ref,path):
    return json.loads(subprocess.check_output(["git","show",ref+":"+path],cwd=ROOT))
def pins(plan):
    inp=plan["inputs"]; rows=[]
    for r in plan["runs"]:
        o=read(r["ref"],r["path"])["result"]
        if "traits" in r["inputs"]:
            t=o[r["trait_key"]]
            check(t=={"archive_sha256":inp["traits"]["archive_sha256"],**inp["traits"]["members"]},r["name"]+" traits")
            check(o[r["network_key"]]==inp["networks"]["files"],r["name"]+" networks")
        if "geography" in r["inputs"]:
            g=o["geo_source_receipt"]; x=inp["geography"]
            check(g["version_id"]==x["version_id"] and g["archive_bytes"]==x["archive_bytes"] and g["verified_member_sha256"]==x["members"],r["name"]+" geography")
        if "grass" in r["inputs"]:
            g=o["intake"];x=inp["grass"]
            check(g["archive_version"]==x["version_id"] and g["nested_zip_sha256"]==x["nested_sha256"] and g["member_sha256"]==x["members"],r["name"]+" grass")
        rows.append({"name":r["name"],"source_bundles":r["inputs"],"saved_pin_match":True})
    check(len(rows)==10,"run count")
    return rows

def permitted(url):
    p=urllib.parse.urlsplit(url)
    if p.scheme!="https" or p.hostname not in HOSTS or p.username or p.password:return False
    if p.hostname=="api.datacite.org":return p.path.startswith("/dois/") and not p.query
    if p.hostname=="zenodo.org":return re.fullmatch(r"/api/records/\d+",p.path) is not None and not p.query
    return p.path=="/api/3/action/package_show" and set(urllib.parse.parse_qs(p.query))=={"id"}

class MetadataRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self,req,fp,code,msg,headers,newurl):
        check(permitted(newurl),"nonmetadata redirect blocked")
        return super().redirect_request(req,fp,code,msg,headers,newurl)

def select_fields(q,obj):
    if q["kind"]=="datacite":
        a=obj["data"]["attributes"]
        check(a.get("doi","").casefold()==q["doi"].casefold(),"DOI identity")
        return {"identity_doi":a["doi"],"version":a.get("version"),"rightsList":a.get("rightsList")}
    if q["kind"]=="zenodo":
        a=obj["metadata"]
        check(int(obj["id"])==q["record"] and str(obj.get("doi",a.get("doi",""))).casefold()==q["doi"].casefold(),"record identity")
        return {"identity_doi":q["doi"],"record_id":obj["id"],"version":a.get("version"),"license":a.get("license"),"rights":a.get("rights"),"access_right":a.get("access_right")}
    check(obj.get("success") is True,"CKAN status")
    a=obj["result"]
    check(a.get("name")==q["slug"],"CKAN record identity")
    # Exact slug match; DOI linkage requires human review if absent.
    extras={x.get("key"):x.get("value") for x in a.get("extras",[]) if isinstance(x,dict) and str(x.get("key","")).lower() in {"doi","license","licence","license_id","license_title","license_url","rights"}}
    return {"identity_slug":a["name"],"doi_expected":q["doi"],"doi_reported":a.get("doi",extras.get("doi")),"license_id":a.get("license_id"),"license_title":a.get("license_title"),"license_url":a.get("license_url"),"rights_extras":extras,"resource_license_fields":[{k:r.get(k) for k in ("id","license_id","license_title","license_url")} for r in a.get("resources",[]) if any(r.get(k) for k in ("license_id","license_title","license_url"))]}

def probe(q):
    out={"id":q["id"],"record_url":q["url"],"doi_expected":q["doi"],"status":"not_verified"}
    try:
        check(permitted(q["url"]),"nonmetadata endpoint blocked")
        req=urllib.request.Request(q["url"],headers={"Accept":"application/json","User-Agent":"FD source metadata audit (no raw data requests)"})
        with urllib.request.build_opener(MetadataRedirect()).open(req,timeout=18) as r:
            check(permitted(r.geturl()),"final URL outside metadata scope")
            raw=r.read(MAX+1)
            check(len(raw)<=MAX,"metadata response size cap")
            out.update(response_sha256=hashlib.sha256(raw).hexdigest(),response_bytes=len(raw),final_url=r.geturl())
        fields=select_fields(q,json.loads(raw))
        out.update(status="metadata_identity_checked",rights_metadata=fields)
    except Exception as e:
        out.update(status="unresolved",error_type=type(e).__name__,error=str(e)[:300])
    return out

def main(out,metadata):
    plan=json.loads(PLAN.read_text())
    rows=pins(plan)
    report={"saved_pin_checks":rows,"source_bundles":4,"nine_runs_common_traits_networks":sum("traits" in r["source_bundles"] and "networks" in r["source_bundles"] for r in rows),"metadata_results":[probe(q) for q in plan["metadata_queries"]] if metadata else [],"raw_dataset_requests":0,"empirical_rerun":False,"rights_cleared":False,"anonymous_access":False,"full_runnable_reproduction":False}
    out.mkdir(parents=True,exist_ok=False)
    (out/"AUTHOR_ONLY_INPUT_RIGHTS_PREFLIGHT.json").write_text(json.dumps(report,indent=2,ensure_ascii=False)+"\n")
    print("FD_INPUT_RIGHTS_PREFLIGHT_RESULT "+json.dumps(report,ensure_ascii=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--metadata",action="store_true")
    a=p.parse_args();main(a.out,a.metadata)
