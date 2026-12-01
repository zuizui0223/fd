#!/usr/bin/env python3
"""Verify the author's independently published Zenodo v1 distribution, schema only."""
import argparse
import csv
import hashlib
import io
import json
import re
from pathlib import Path
from urllib.request import urlopen, Request
import pandas as pd

BASE="https://zenodo.org/records/7618753/files/"
FILES={
    "Data_S1.csv":"ae6df5d3d1a5d6cac12aa509752c74a5",
    "Data_S2.csv":"7a5c3020cbd084470ed4fe5e6de45cd3",
    "README.md":"220ace78aa6a694909d07fa78b20cfc2",
}
MAX_BYTES=500_000

def verify(blob, expected):
    actual=hashlib.md5(blob).hexdigest()
    if actual != expected:
        raise ValueError("Publisher checksum mismatch: "+actual)
    return {"bytes":len(blob),"md5":actual,"sha256":hashlib.sha256(blob).hexdigest()}

def fetch(filename):
    if filename not in FILES:raise ValueError("Unregistered file")
    url=BASE+filename+"?download=1"
    # Use only the public author-published record and normal download endpoint.
    # No alternate endpoints, credentials, or retry on HTTP access refusal.
    with urlopen(Request(url,headers={"User-Agent":"fd-public-dataset-audit/1.0"}),timeout=60) as response:
        blob=response.read(MAX_BYTES+1)
    if len(blob)>MAX_BYTES:raise ValueError("Source exceeds registered size limit")
    return blob,verify(blob,FILES[filename])|{"url":url}

def schema(blob):
    text=blob.decode("utf-8-sig",errors="strict")
    header=next(csv.reader(io.StringIO(text)))
    if len(header)!=len(set(header)) or any(not v.strip() for v in header):
        raise ValueError("Empty or duplicate original header")
    df=pd.read_csv(io.StringIO(text),dtype=str,keep_default_na=False)
    if list(df.columns)!=header:raise ValueError("Header parsing changed labels")
    fields={}
    for c in header:
        v=df[c].str.strip()
        missing=v.str.casefold().isin(["","na","nan","none","null","n/a"])
        observed=v.loc[~missing]
        numeric=pd.to_numeric(observed,errors="coerce")
        fields[c]={"missing_like":int(missing.sum()),"nonmissing":len(observed),
                   "distinct_nonmissing":int(observed.nunique()),
                   "numeric_parseable":int(numeric.notna().sum())}
    return {"rows":len(df),"columns":header,"column_audit":fields,
            "note":"Counts only; no inferred field identities or data rows."}

def readme_excerpt(blob):
    # The public CC0 data dictionary is small; remove email addresses and
    # retain only nonempty lines. No raw biological data are emitted.
    text=blob.decode("utf-8-sig",errors="strict")
    text=re.sub(r"[A-Za-z0-9_.+%-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}","[email redacted]",text)
    return [line for line in text.splitlines() if line.strip()]

def self_test():
    b=b"Patch ID,ITD\nP1,1.5\nP2,NA\n"
    assert verify(b,hashlib.md5(b).hexdigest())["bytes"]==len(b)
    try:verify(b,"0"*32)
    except ValueError:pass
    else:raise AssertionError("Wrong digest accepted")
    t=schema(b)
    assert t["rows"]==2 and t["columns"]==["Patch ID","ITD"]
    assert t["column_audit"]["ITD"]=={"missing_like":1,"nonmissing":1,"distinct_nonmissing":1,"numeric_parseable":1}
    try:schema(b"A,A\n1,2\n")
    except ValueError:pass
    else:raise AssertionError("Duplicate column accepted")
    assert readme_excerpt(b"ITD: mm\ncontact test@example.org\n")[-1]=="contact [email redacted]"
    print("FD_NZ_ZENODO_INTAKE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    outputs={}
    for filename in FILES:
        blob,receipt=fetch(filename)
        result={"receipt":receipt}
        if filename.endswith(".csv"):result["schema"]=schema(blob)
        else:result["data_dictionary"]=readme_excerpt(blob)
        outputs[filename]=result
        print("FD_NZ_ZENODO_FILE",filename,json.dumps(result,allow_nan=False),flush=True)
    out={"record":"https://doi.org/10.5281/zenodo.7618753","record_version":"v1, 2023-02-07",
         "related_dryad":"10.5061/dryad.5qfttdz9q","files":outputs,
         "scope":"Publisher checksum verified, schema and data dictionary only. No biological model, no original observations exported."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_NZ_ZENODO_INTAKE_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
