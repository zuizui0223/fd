#!/usr/bin/env python3
"""DOI-exact reference metadata audit; no biological data or manuscript inference."""
import argparse
import hashlib
import html
import json
import re
import time
import unicodedata
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError

ROOT=Path(__file__).resolve().parents[1]
MAN=ROOT/"docs/EXTERNAL_BEE_INTEGRATED_MANUSCRIPT_20261201.md"
DATA_DOIS=["10.5281/zenodo.15183272","10.5281/zenodo.18032357","10.16904/envidat.676","10.5281/zenodo.16760450","10.5061/dryad.5qfttdz9q","10.5061/dryad.fb96h","10.5061/dryad.5tb2rbp8n"]
DOI=re.compile(r"https://doi.org/(10\.\d{4,9}/[^\s;]+)")
def clean(x):
    return html.unescape(re.sub(r"<[^>]+>","",str(x))).strip()
def norm(x):
    x=unicodedata.normalize("NFKD",clean(x).casefold())
    return "".join(c for c in x if c.isalnum())
def read(url):
    req=Request(url,headers={"User-Agent":"fd-reference-metadata-audit/1.0 (public bibliographic records)","Accept":"application/json"})
    with urlopen(req,timeout=30) as f:
        b=f.read(5_000_001)
    if len(b)>5_000_000:raise ValueError("metadata response exceeds bound")
    return json.loads(b),hashlib.sha256(b).hexdigest()
def get_crossref(doi):
    raw,digest=read("https://api.crossref.org/works/"+quote(doi,safe=""))
    m=raw["message"]
    if m.get("DOI","").casefold()!=doi.casefold():raise ValueError("DOI identity mismatch")
    author=[{k:clean(a[k]) for k in ("family","given","name") if a.get(k)} for a in m.get("author",[])]
    return {"registry":"Crossref","response_sha256":digest,"doi":m["DOI"],"title":clean(m.get("title",[""])[0]),"authors":author,
        "container":clean(m.get("container-title",[""])[0]),"type":m.get("type"),
        "year":m.get("published",{}).get("date-parts",[[None]])[0][0],
        "volume":m.get("volume"),"issue":m.get("issue"),"page":m.get("page"),"article_number":m.get("article-number"),
        "relation":m.get("relation",{}),"license_urls":[x.get("URL") for x in m.get("license",[]) if x.get("URL")]}
def get_datacite(doi):
    raw,digest=read("https://api.datacite.org/dois/"+quote(doi,safe=""))
    a=raw["data"]["attributes"]
    if a.get("doi","").casefold()!=doi.casefold():raise ValueError("DOI identity mismatch")
    return {"registry":"DataCite","response_sha256":digest,"doi":a["doi"],
        "title":clean(a["titles"][0]["title"]),"authors":[{k:clean(x[k]) for k in ("name","familyName","givenName") if x.get(k)} for x in a.get("creators",[])],
        "year":a.get("publicationYear"),"publisher":a.get("publisher"),"version":a.get("version"),
        "rights":a.get("rightsList",[]),"url":a.get("url"),"related_identifiers":a.get("relatedIdentifiers",[])}
def parse_refs(text):
    a=text.split("## References",1)[1].split("## Data sources",1)[0]
    rows=[]
    for line in a.splitlines():
        if "https://doi.org/" not in line:continue
        m=DOI.search(line)
        if not m:raise ValueError("Reference DOI unresolved")
        doi=m.group(1).rstrip(".").lower()
        year=re.search(r"\((\d{4})[ab]?\)\.\s+",line)
        if not year:raise ValueError("Reference year unresolved")
        title=(line[:year.start()].rstrip(". ") if doi=="10.1111/geb.70054" else line[year.end():].split(" *",1)[0].rstrip(". "))
        rows.append({"doi":doi,"draft_year":int(year[1]),"draft_title":title,"draft_author_label":line[:year.start()].strip()})
    assert len(rows)==len({r["doi"] for r in rows})==26
    return rows
def self_test():
    assert norm("plant–pollinator") == norm("plant-pollinator")
    assert norm("A &amp; B")==norm("A & B")
    assert len(parse_refs(MAN.read_text()))==26
    print("FD_EDITORIAL_REFERENCE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    rows=[]
    for r in parse_refs(MAN.read_text()):
        try:
            m=get_crossref(r["doi"])
            r.update(metadata=m,status="retrieved",title_match=norm(r["draft_title"])==norm(m["title"]),year_match=r["draft_year"]==m["year"],
                author_metadata_present=bool(m["authors"]))
        except (OSError,ValueError,KeyError,IndexError,TypeError) as e:r.update(status="unresolved",error=type(e).__name__+": "+str(e)[:200])
        rows.append(r)
        print("FD_EDITORIAL_REFERENCE_ROW",json.dumps(r,ensure_ascii=True,allow_nan=False),flush=True)
        time.sleep(.2)
    datasets=[]
    for doi in DATA_DOIS:
        r={"doi":doi}
        try:r.update(status="retrieved",metadata=get_datacite(doi))
        except (OSError,ValueError,KeyError,IndexError,TypeError) as e:r.update(status="unresolved",error=type(e).__name__+": "+str(e)[:200])
        datasets.append(r);print("FD_EDITORIAL_DATA_ROW",json.dumps(r,ensure_ascii=True,allow_nan=False),flush=True)
        time.sleep(.2)
    out={"references":rows,"datasets":datasets,"scope":"Registry metadata identity, not verification of citation contexts, reuse permissions, or human approval. Preserve mismatches for manual review; no automatic manuscript citation replacement.",
         "summary":{"article_records":len(rows),"articles_retrieved":sum(r["status"]=="retrieved" for r in rows),
                    "article_title_mismatch":sum(r.get("title_match")==False for r in rows),"article_year_mismatch":sum(r.get("year_match")==False for r in rows),
                    "article_author_metadata_missing":sum(r.get("author_metadata_present")==False for r in rows),
                    "datasets_retrieved":sum(r["status"]=="retrieved" for r in datasets)}}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,ensure_ascii=False,indent=2,allow_nan=False)+"\n")
    print("FD_EDITORIAL_REFERENCE_SUMMARY",json.dumps(out["summary"]),flush=True)
if __name__=="__main__":main()
