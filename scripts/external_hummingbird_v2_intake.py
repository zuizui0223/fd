#!/usr/bin/env python3
"""Verified v2 hummingbird publisher schema; no trait-distance fit or raw export."""
import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path, PurePosixPath
from urllib.parse import quote
import zipfile
import numpy as np
import pandas as pd
from external_zurich_envidat_intake import fetch, sha

BASE="https://zenodo.org/records/16760450/files/"
PINS={
 "1_networks.zip":"800e55de91b56938a9184af0a766e7b3",
 "hummingbirdTraits.csv":"a7f485c593447d69d2d334e0e5e1abe1",
 "networkMetadata.csv":"f89b94f202a5e2f3fbd1236998466b05",
 "plantTraitsIntroduced.csv":"d701edcb13956e51002efc3bc4e5706c"
}
MAX=5_000_000

def get(name):
    assert name in PINS
    url=BASE+quote(name,safe="")+"?download=1"
    b=fetch(url,MAX)
    md5=hashlib.md5(b).hexdigest()
    if md5!=PINS[name]:raise ValueError("Publisher digest mismatch: "+name)
    return b,{"url":url,"bytes":len(b),"md5":md5,"sha256":sha(b)}

def decode(b):
    for enc in ("utf-8-sig","cp1252"):
        try:return b.decode(enc,errors="strict"),enc
        except UnicodeDecodeError:continue
    raise ValueError("Unresolved encoding")

def norm(x):
    return " ".join(str(x).replace("_"," ").strip().casefold().split())

def table(b):
    s,enc=decode(b)
    candidates=[]
    for delim in (",",";","\t"):
        try:
            rows=list(csv.reader(io.StringIO(s),delimiter=delim,strict=True))
            rows=[r for r in rows if r and any(x.strip() for x in r)]
            if len(rows)<2 or len(rows[0])<2:continue
            if not all(len(r)==len(rows[0]) for r in rows):continue
            if len(set(rows[0]))!=len(rows[0]):continue
            f=pd.read_csv(io.StringIO(s),sep=delim,dtype=str,keep_default_na=False)
            if len(f)!=len(rows)-1:continue
            candidates.append((f,rows[0],delim,enc))
        except (ValueError,csv.Error,pd.errors.ParserError):continue
    if len(candidates)!=1:raise ValueError("Ambiguous or invalid CSV schema")
    return candidates[0]

def describe(f,h,delim,enc):
    out={}
    for c in f.columns:
        v=f[c].str.strip()
        q=v.loc[~v.str.casefold().isin(["","na","nan","none","null","n/a"])]
        out[str(c)]={"nonmissing":len(q),"distinct":int(q.nunique()),
                      "numeric":int(pd.to_numeric(q,errors="coerce").notna().sum())}
    return {"rows":len(f),"original_header":h,"parsed_columns":list(f.columns),
            "delimiter":delim,"encoding":enc,"columns":out}

def matrix(b):
    s,enc=decode(b);valid=[]
    for delim in (",",";","\t"):
        try:
            r=[x for x in csv.reader(io.StringIO(s),delimiter=delim,strict=True) if x and any(y.strip() for y in x)]
            if len(r)<2 or len(r[0])<2 or not all(len(x)==len(r[0]) for x in r):continue
            a=[norm(x[0]) for x in r[1:]];b=[norm(x) for x in r[0][1:]]
            if not all(a+b) or len(set(a))!=len(a) or len(set(b))!=len(b):continue
            x=np.array([[float(t.strip()) for t in row[1:]] for row in r[1:]],dtype=float)
            if not np.isfinite(x).all() or (x<0).any():continue
            if not (x>0).any():continue
            valid.append((a,b,x,enc,delim))
        except (ValueError,csv.Error):continue
    if len(valid)!=1:return None,len(valid)
    return valid[0],len(valid)

def audit_zip(raw,tables):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        infos=[i for i in z.infolist() if not i.is_dir()]
        names=[i.filename for i in infos]
        if len(infos)>500 or sum(i.file_size for i in infos)>20_000_000:
            raise ValueError("Archive exceeds fixed bound")
        if len(names)!=len(set(names)) or any(PurePosixPath(n).is_absolute() or ".." in PurePosixPath(n).parts or "\\" in n for n in names):
            raise ValueError("Unsafe or duplicate member")
        cols={}
        for n,f in tables.items():
            if n=="networkMetadata.csv":continue
            for c in f.columns:
                v={norm(x) for x in f[c] if norm(x) not in {"","na","nan","none","null","n/a"}}
                if v:cols[(n,str(c))]=v
        rows=[];all_a=set();all_b=set()
        for info in infos:
            path=PurePosixPath(info.filename)
            if "__MACOSX" in path.parts or path.name.startswith(".") or path.suffix.lower()!=".csv":continue
            raw_matrix=z.read(info)
            q={"member":info.filename,"bytes":len(raw_matrix),"sha256":sha(raw_matrix)}
            m,n=matrix(raw_matrix)
            if m is None:
                q.update(status="quarantine",valid_parsers=n)
                rows.append(q);continue
            a,b,x,enc,delim=m
            ar=x.any(axis=1);br=x.any(axis=0)
            aa={v for v,k in zip(a,ar) if k};bb={v for v,k in zip(b,br) if k}
            all_a.update(aa);all_b.update(bb)
            q.update(status="matrix_candidate",encoding=enc,delimiter=delim,
                     rows=len(a),columns=len(b),active_rows=len(aa),active_columns=len(bb),
                     positive_cells=int((x>0).sum()),
                     multi_link_rows=int(((x>0).sum(axis=1)>=2).sum()),
                     multi_link_columns=int(((x>0).sum(axis=0)>=2).sum()),
                     row_trait_matches={n+"::"+c:len(aa&v) for (n,c),v in cols.items() if aa&v},
                     column_trait_matches={n+"::"+c:len(bb&v) for (n,c),v in cols.items() if bb&v})
            rows.append(q)
        ids=[re.match(r"^(\d+)_",PurePosixPath(r["member"]).name) for r in rows]
        match_ids=[int(m.group(1)) for m in ids if m]
        if len(match_ids)!=len(set(match_ids)):raise ValueError("Repeated numbered file IDs")
        aggregate=[]
        for (n,c),v in cols.items():
            a=len(all_a&v);b=len(all_b&v)
            if a or b:aggregate.append({"table":n,"column":c,"row_labels_matched":a,"column_labels_matched":b})
        return {"csv_members":len(rows),"numbered_ids":len(match_ids),
                "matrix_candidates":sum(r["status"]=="matrix_candidate" for r in rows),
                "quarantined":sum(r["status"]=="quarantine" for r in rows),
                "active_row_label_union":len(all_a),"active_column_label_union":len(all_b),
                "candidate_orientation_matches":aggregate,"networks":rows}

def self_test():
    a=b",Bird_one,Bird_two\nPlant_one,1,0\nPlant_two,1,2\n"
    m,n=matrix(a)
    assert n==1 and m[2].shape==(2,2)
    assert matrix(b",A,A\nX,1,2\n")[0] is None
    assert matrix(b",A\nX,-1\n")[0] is None
    z=io.BytesIO()
    with zipfile.ZipFile(z,"w") as f:
        f.writestr("1_networks/1_sample.csv",a)
        f.writestr("__MACOSX/._1_sample.csv","ignore")
    t={"hummingbirdTraits.csv":pd.DataFrame({"taxon":["Bird one","Bird two"]}),
       "plantTraitsIntroduced.csv":pd.DataFrame({"taxon":["Plant one","Plant two"]})}
    q=audit_zip(z.getvalue(),t)
    assert q["csv_members"]==1 and q["matrix_candidates"]==1
    assert q["networks"][0]["column_trait_matches"]["hummingbirdTraits.csv::taxon"]==2
    print("FD_HUMMINGBIRD_V2_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    receipts={};tables={};schemas={}
    for name in PINS:
        b,rec=get(name);receipts[name]=rec
        print("FD_HUMMINGBIRD_V2_FILE",name,json.dumps(rec),flush=True)
        if name.endswith(".zip"):archive=b;continue
        f,h,d,e=table(b);tables[name]=f;schemas[name]=describe(f,h,d,e)
        print("FD_HUMMINGBIRD_V2_SCHEMA",name,json.dumps(schemas[name],allow_nan=False),flush=True)
    audit=audit_zip(archive,tables)
    out={"source_doi":"10.5281/zenodo.16760450","receipts":receipts,"schemas":schemas,"archive_audit":audit,
         "scope":"Publisher source readiness only. Axis labels not interpreted, no geographic or morphological effect fitted."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HUMMINGBIRD_V2_AUDIT",json.dumps(audit,allow_nan=False),flush=True)
    print("FD_HUMMINGBIRD_V2_COMPLETE",json.dumps({"verified_files":len(receipts),"matrix_candidates":audit["matrix_candidates"]}),flush=True)
if __name__=="__main__":main()
