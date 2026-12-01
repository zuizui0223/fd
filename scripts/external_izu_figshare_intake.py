#!/usr/bin/env python3
"""Public Izu source version and schema intake only; no model or publisher code execution."""
import argparse
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import re
import zipfile

import pandas as pd
from external_zurich_envidat_intake import fetch, sha, csv_schema

ARTICLE=25025000
DOI="10.6084/m9.figshare.25025000.v1"
API=f"https://api.figshare.com/v2/articles/{ARTICLE}/versions/1"
MAX_FILE=60_000_000
MAX_TOTAL=150_000_000
DATA={".csv",".tsv",".txt",".xlsx",".xls",".rds",".rda",".rdata",".zip"}

def validate_metadata(m):
    assert int(m["id"])==ARTICLE and int(m["version"])==1
    assert m.get("doi","").lower() in {DOI,DOI.removesuffix(".v1")}
    title=m["title"].casefold()
    assert "trait matching" in title and "pollination function" in title
    assert m.get("files"),"No advertised public files"

def verify(raw,f):
    expected=f.get("computed_md5") or f.get("supplied_md5")
    if not isinstance(expected,str) or not re.fullmatch("[0-9a-fA-F]{32}",expected):
        raise ValueError("No valid publisher MD5")
    actual=hashlib.md5(raw).hexdigest()
    if actual!=expected.lower() or len(raw)!=int(f["size"]):
        raise ValueError("Publisher size or MD5 mismatch")
    return {"bytes":len(raw),"md5":actual,"sha256":sha(raw),"publisher_md5":expected}

def frame_schema(f):
    cols=[str(c) for c in f.columns]
    d={}
    for c in f.columns:
        s=f[c].astype(str).str.strip()
        ok=~s.str.casefold().isin(["","na","nan","none","null","n/a"])
        t=s.loc[ok]
        d[str(c)]={"nonmissing":len(t),"distinct_nonmissing":int(t.nunique()),
                   "numeric_parseable":int(pd.to_numeric(t,errors="coerce").notna().sum())}
    return {"rows":len(f),"columns":cols,"coverage":d}

def inspect(name,raw,depth=0):
    suffix=PurePosixPath(name).suffix.lower()
    out={"bytes":len(raw),"sha256":sha(raw)}
    if suffix==".zip":
        if depth>=2: return out|{"status":"nested_archive_depth_limit"}
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            infos=[x for x in z.infolist() if not x.is_dir()]
            if len(infos)>300 or sum(x.file_size for x in infos)>MAX_TOTAL:
                raise ValueError("Archive exceeds inspection bounds")
            names=[x.filename for x in infos]
            if len(names)!=len(set(names)) or any(PurePosixPath(n).is_absolute() or ".." in PurePosixPath(n).parts or "\\" in n for n in names):
                raise ValueError("Unsafe or duplicate archive member")
            out["members"]=[{"member":x.filename,"bytes":x.file_size} for x in infos if not x.filename.startswith("__MACOSX/")]
            out["data_members"]={}
            for i in infos:
                if i.filename.startswith("__MACOSX/"):continue
                if PurePosixPath(i.filename).suffix.lower() not in DATA:continue
                if i.file_size>MAX_FILE:continue
                out["data_members"][i.filename]=inspect(i.filename,z.read(i),depth+1)
        return out|{"status":"archive_inventory"}
    try:
        if suffix in {".xlsx",".xls"}:
            with pd.ExcelFile(io.BytesIO(raw)) as book:
                if len(book.sheet_names)>100:raise ValueError("Too many sheets")
                out["sheets"]={s:frame_schema(book.parse(s,dtype=str,keep_default_na=False)) for s in book.sheet_names}
            return out|{"status":"tabular_schema"}
        if suffix in {".csv",".tsv"}:
            out["schema"]=csv_schema(raw)
            return out|{"status":"tabular_schema"}
        if suffix==".txt":
            # Documentation and plain text inventoried without printing raw text.
            return out|{"status":"text_inventory_only"}
    except Exception as e:
        return out|{"status":"schema_failed","error_type":type(e).__name__}
    return out|{"status":"inventory_only_no_execution"}

def self_test():
    b=b"site,plant,proboscis\n1,A,2.5\n1,B,NA\n"
    f={"size":len(b),"computed_md5":hashlib.md5(b).hexdigest()}
    assert verify(b,f)["bytes"]==len(b)
    assert inspect("t.csv",b)["schema"]["rows"]==2
    try:verify(b,{"size":len(b),"computed_md5":"0"*32})
    except ValueError:pass
    else:raise AssertionError("Bad checksum accepted")
    raw=io.BytesIO()
    with zipfile.ZipFile(raw,"w") as z:
        z.writestr("data.csv",b)
        z.writestr("script.R","stop('never execute')")
    d=inspect("a.zip",raw.getvalue())
    assert d["data_members"]["data.csv"]["status"]=="tabular_schema"
    assert "script.R" not in d["data_members"]
    print("FD_IZU_INTAKE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw=fetch(API,5_000_000)
    m=json.loads(raw);validate_metadata(m)
    receipt={"article_id":ARTICLE,"version":1,"doi":m["doi"],"title":m["title"],
             "metadata_sha256":sha(raw),"license":m.get("license"),"api":API}
    print("FD_IZU_METADATA",json.dumps(receipt,allow_nan=False),flush=True)
    rows=[];total=0
    for f in m["files"]:
        name=f["name"];url=f.get("download_url") or f.get("downloadUrl")
        row={"name":name,"file_id":f["id"],"size":f["size"],"download_url":url}
        if not url or not url.startswith("https://"):raise ValueError("No public HTTPS download URL")
        if int(f["size"])>MAX_FILE or total+int(f["size"])>MAX_TOTAL:
            row["status"]="size_bound"
        else:
            # Ordinary public file route only. Fail on access/checksum refusal.
            b=fetch(url,MAX_FILE);row["receipt"]=verify(b,f);total+=len(b)
            row["inventory"]=inspect(name,b);row["status"]="verified_bytes"
        rows.append(row)
        # Headers/counts only, never data rows or publisher code.
        print("FD_IZU_FILE",json.dumps(row,allow_nan=False),flush=True)
    out={"source":receipt,"files":rows,"verified_files":sum(r["status"]=="verified_bytes" for r in rows),
         "scope":"Source and schema intake only; no empirical ecological fit or independent island claim."}
    assert out["verified_files"]>0
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_IZU_INTAKE_COMPLETE",json.dumps({"verified_files":out["verified_files"],"bytes":total}),flush=True)

if __name__=="__main__":main()
