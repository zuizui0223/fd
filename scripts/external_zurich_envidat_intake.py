#!/usr/bin/env python3
"""Audit publisher Zurich archive and schemas only; never export raw observations."""
import argparse
import csv
import hashlib
import io
import json
import re
import zipfile
from pathlib import Path, PurePosixPath
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError

import pandas as pd
import openpyxl

PACKAGE="d8e61f31-c2e5-4052-8784-b1624dfbfc40"
RESOURCE="cef4a88c-0ef6-4327-a4a0-fc7d33b468e5"
URL=f"https://www.envidat.ch/dataset/{PACKAGE}/resource/{RESOURCE}/download/rejichacko_etal_2025_envidat.zip"
API=f"https://www.envidat.ch/api/3/action/package_show?id={PACKAGE}"
MAX_ARCHIVE=50_000_000
MAX_MEMBER=30_000_000
CSV_NAMES=(
    "taxa_checklist.csv","individual_traits.csv","species_temporal_flower_visitation_matrix.csv",
    "daucus_carota_seed_set.csv","onobrychis_viciifolia_fruit_set.csv",
    "raphanus_sativus_fruit_set.csv","raphanus_sativus_seed_set.csv",
    "symphytum_officinale_fruit_set.csv","symphytum_officinale_seed_set.csv",
)
META="data_description.xlsx"

def fetch(url, limit):
    with urlopen(Request(url,headers={"User-Agent":"fd-public-research-source-audit/1.0"}),timeout=90) as f:
        data=f.read(limit+1)
    if len(data)>limit:raise ValueError("Publisher response exceeds fixed bound")
    return data

def sha(data):
    return hashlib.sha256(data).hexdigest()

def metadata_receipt():
    try:
        raw=fetch(API,2_000_000)
    except (HTTPError, URLError) as e:
        # Metadata failure is recorded; the archive URL was independently
        # advertised on the publisher landing page, not inferred from this API.
        return {"status":"api_unavailable","http_status":getattr(e,"code",None)}
    response=json.loads(raw)
    if not response.get("success"):
        raise ValueError("Package API returned unsuccessful response")
    pkg=response["result"]
    if pkg["id"]!=PACKAGE:raise ValueError("Publisher package identity mismatch")
    resources=[r for r in pkg["resources"] if r["id"]==RESOURCE]
    if len(resources)!=1:raise ValueError("Publisher resource identity mismatch")
    r=resources[0]
    return {"status":"verified_resource_id","api_sha256":sha(raw),
            "package_id":PACKAGE,"resource_id":RESOURCE,
            "resource_name":r.get("name"),"published_hash":r.get("hash"),
            "published_size":r.get("size"),"metadata_modified":pkg.get("metadata_modified")}

def check_archive_hash(data, rec):
    h=str(rec.get("published_hash") or "").strip().lower()
    for prefix,func in (("sha256:",hashlib.sha256),("md5:",hashlib.md5),("sha1:",hashlib.sha1)):
        if h.startswith(prefix):
            expected=h[len(prefix):]
            if func(data).hexdigest()!=expected:raise ValueError("Published archive digest mismatch")
            return prefix[:-1]
    if re.fullmatch(r"[0-9a-f]{64}",h):
        if sha(data)!=h:raise ValueError("Published SHA256 mismatch")
        return "sha256"
    if re.fullmatch(r"[0-9a-f]{32}",h):
        if hashlib.md5(data).hexdigest()!=h:raise ValueError("Published MD5 mismatch")
        return "md5"
    if re.fullmatch(r"[0-9a-f]{40}",h):
        if hashlib.sha1(data).hexdigest()!=h:raise ValueError("Published SHA1 mismatch")
        return "sha1"
    return "no_recognized_published_hash"

def csv_schema(raw):
    try:text=raw.decode("utf-8-sig");encoding="utf-8-sig"
    except UnicodeDecodeError:text=raw.decode("cp1252",errors="strict");encoding="cp1252"
    sample=text[:8192]
    delimiter=csv.Sniffer().sniff(sample,delimiters=",;\t").delimiter
    header=next(csv.reader(io.StringIO(text),delimiter=delimiter))
    if len(header)!=len(set(header)):raise ValueError("Duplicate original CSV column")
    # An empty leading header may be a source index. Preserve it in metadata.
    df=pd.read_csv(io.StringIO(text),sep=delimiter,dtype=str,keep_default_na=False)
    fields={}
    for c in df.columns:
        v=df[c].str.strip()
        missing=v.str.casefold().isin(["","na","nan","none","null","n/a"])
        q=v.loc[~missing]
        fields[str(c)]={"nonmissing":len(q),"distinct_nonmissing":int(q.nunique()),
                        "numeric_parseable":int(pd.to_numeric(q,errors="coerce").notna().sum())}
    return {"rows":len(df),"original_header":header,"parsed_columns":list(df.columns),
            "encoding":encoding,"delimiter":delimiter,"columns":fields}

def safe_text(v):
    if v is None:return ""
    s=str(v)
    return re.sub(r"[A-Za-z0-9_.+%-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}","[email redacted]",s)[:800]

def metadata_workbook(raw):
    w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
    out={}
    try:
        for s in w:
            # Only the publisher's explicitly named data-description workbook,
            # never the raw sampling workbook, is opened for dictionary text.
            rows=[]
            for row in s.iter_rows(min_row=1,max_row=min(s.max_row or 1,150),
                                   min_col=1,max_col=min(s.max_column or 1,16),values_only=True):
                rr=[safe_text(x) for x in row]
                if any(rr):rows.append(rr)
            out[s.title]={"rows":s.max_row,"columns":s.max_column,"dictionary_rows":rows,
                          "truncated":bool((s.max_row or 0)>150 or (s.max_column or 0)>16)}
    finally:w.close()
    return out

def inspect_archive(data):
    if not zipfile.is_zipfile(io.BytesIO(data)):raise ValueError("Not a ZIP archive")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        infos=[i for i in z.infolist() if not i.is_dir()]
        if len(infos)>150 or sum(i.file_size for i in infos)>120_000_000:
            raise ValueError("Archive exceeds inspection bounds")
        if any(i.file_size>MAX_MEMBER for i in infos):raise ValueError("Oversized member")
        names=[i.filename for i in infos]
        if len(names)!=len(set(names)):raise ValueError("Duplicate member paths")
        if any(PurePosixPath(n).is_absolute() or ".." in PurePosixPath(n).parts or "\\" in n for n in names):
            raise ValueError("Unsafe member path")
        inventory=[]
        for i in infos:
            if not i.filename.startswith("__MACOSX/"):
                inventory.append({"member":i.filename,"bytes":i.file_size})
        selected={}
        for target in (*CSV_NAMES,META):
            matches=[i for i in infos if not i.filename.startswith("__MACOSX/")
                     and PurePosixPath(i.filename).name.casefold()==target.casefold()]
            if len(matches)!=1:raise ValueError("Expected exactly one publisher member: "+target)
            member=matches[0];raw=z.read(member)
            entry={"member":member.filename,"bytes":len(raw),"sha256":sha(raw)}
            if target==META:entry["dictionary"]=metadata_workbook(raw)
            else:entry["schema"]=csv_schema(raw)
            selected[target]=entry
            # Schema counts and dictionary only; no source records or site coordinates.
            print("FD_ZURICH_MEMBER",target,json.dumps(entry,allow_nan=False),flush=True)
    return {"inventory":inventory,"selected_members":selected}

def self_test():
    q=csv_schema(b"garden,ITD\na,1.5\nb,NA\n")
    assert q["rows"]==2 and q["columns"]["ITD"]["numeric_parseable"]==1
    assert check_archive_hash(b"a",{"published_hash":sha(b"a")})=="sha256"
    try:check_archive_hash(b"a",{"published_hash":"0"*64})
    except ValueError:pass
    else:raise AssertionError("Digest mismatch accepted")
    b=io.BytesIO()
    with zipfile.ZipFile(b,"w") as z:z.writestr("../bad","x")
    try:inspect_archive(b.getvalue())
    except ValueError:pass
    else:raise AssertionError("Unsafe archive accepted")
    print("FD_ZURICH_INTAKE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    meta=metadata_receipt()
    print("FD_ZURICH_METADATA",json.dumps(meta,allow_nan=False),flush=True)
    raw=fetch(URL,MAX_ARCHIVE)
    receipt={"source_doi":"10.16904/envidat.676","package_id":PACKAGE,"resource_id":RESOURCE,
             "publisher_url":URL,"bytes":len(raw),"sha256":sha(raw),"md5":hashlib.md5(raw).hexdigest(),
             "publisher_hash_check":check_archive_hash(raw,meta),"metadata":meta}
    print("FD_ZURICH_ARCHIVE",json.dumps(receipt,allow_nan=False),flush=True)
    result={"receipt":receipt,**inspect_archive(raw),
            "scope":"Publisher source and schema audit only; no ecological model or raw observations exported."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_INTAKE_COMPLETE",json.dumps({"sha256":receipt["sha256"],"members":len(result["selected_members"])},allow_nan=False),flush=True)

if __name__=="__main__":main()
