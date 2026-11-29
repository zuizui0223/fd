#!/usr/bin/env python3
"""Publisher-only, outcome-blind intake of a global bee network and measured trait archive."""
import argparse, csv, hashlib, io, json, pathlib, re, urllib.request, urllib.error, zipfile, tarfile, collections, time
import pandas as pd

FIG="https://api.figshare.com/v2/articles/30629450"
ZEN="https://zenodo.org/api/records/10139286"
DOI="10.5281/zenodo.10139286"
MAX=100_000_000
def get(url,max_bytes=MAX):
    last=None
    for _ in range(3):
        try:
            req=urllib.request.Request(url,headers={"User-Agent":"fd research source audit (public archives)","Accept":"*/*"})
            with urllib.request.urlopen(req,timeout=45) as r:
                data=r.read(max_bytes+1)
                if len(data)>max_bytes:raise ValueError("byte bound")
                return data,r.geturl()
        except (OSError,ValueError) as exc:last=exc
    raise RuntimeError(type(last).__name__+": "+str(last)[:240])
def checks(raw,expected=None):
    md5=hashlib.md5(raw).hexdigest()
    sha=hashlib.sha256(raw).hexdigest()
    if expected and md5!=expected.removeprefix("md5:"):raise ValueError("publisher MD5 mismatch")
    return {"bytes":len(raw),"md5":md5,"sha256":sha,"publisher_md5":expected}
def table(raw,name):
    # Only schema and coarse cardinality, no biological row values or IDs.
    try:
        if name.lower().endswith((".xlsx",".xls")):
            book=pd.ExcelFile(io.BytesIO(raw))
            frames={s:pd.read_excel(book,s,dtype=str) for s in book.sheet_names[:60]}
        elif name.lower().endswith((".csv",".tsv",".txt")):
            txt=raw.decode("utf-8-sig",errors="replace")
            sep="\t" if name.lower().endswith(".tsv") else None
            try:
                d=pd.read_csv(io.StringIO(txt),sep=sep,engine="python",dtype=str)
            except Exception:
                d=pd.read_csv(io.StringIO(txt),sep=",",dtype=str)
            frames={"table":d}
        else:return None
        out={}
        for s,d in frames.items():
            columns=[str(c) for c in d.columns]
            summary={"rows":len(d),"columns_count":len(columns),"columns":columns[:100],
                     "column_names_truncated":len(columns)>100}
            named={}
            for c in columns:
                if re.search(r"species|scientific|acceptedname|recordlevel|traitname|measurement|method|sex|caste|life.?stage|unit|value.?measure|reference.?doi|study|network|site|country|continent|year|latitud|longitud|plant|pollinator|bee",c,re.I):
                    x=d[c].dropna().astype(str).str.strip()
                    a={"nonempty":int(x.ne("").sum()),"distinct":int(x[x.ne("")].nunique())}
                    # Controlled trait categories are safe; no raw biological record identities.
                    if re.search(r"^(traitName|recordLevel|sex|lifeStage|caste|traitDataType|traitUnit|measurementUnit|valueMeasure|methodName|measurementType|country|continent|basisOfRecord)$",c,re.I) and a["distinct"]<=100:
                        a["categories"]={k:int(v) for k,v in x[x.ne("")].value_counts().items()}
                    named[c]=a
            summary["named_column_coverage"]=named
            out[str(s)]=summary
        return out
    except Exception as exc:return {"parse_error":type(exc).__name__+": "+str(exc)[:180]}
def inventory(raw,name,depth=0):
    obj=checks(raw)
    suffix=pathlib.PurePosixPath(name).suffix.lower()
    if depth<2 and zipfile.is_zipfile(io.BytesIO(raw)) and suffix not in (".xlsx",".xlsm",".docx"):
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            members=[x for x in z.infolist() if not x.is_dir()]
            obj["archive_members"]=len(members)
            obj["member_manifest"]=[{"name":x.filename,"bytes":x.file_size,"crc32":f"{x.CRC:08x}"} for x in members]
            sub={}
            for x in members:
                if x.file_size>MAX or pathlib.PurePosixPath(x.filename).suffix.lower() not in (".csv",".tsv",".xlsx",".xls",".zip",".txt",".rds",".rdata"):continue
                sub[x.filename]=inventory(z.read(x),x.filename,depth+1)
            obj["inspected_members"]=sub
    elif suffix in (".csv",".tsv",".xlsx",".xls"):
        obj["tables"]=table(raw,name)
    return obj
def figshare():
    raw,url=get(FIG,5_000_000);j=json.loads(raw)
    assert int(j["id"])==30629450
    out={"metadata_sha256":hashlib.sha256(raw).hexdigest(),"id":j["id"],"version":j.get("version"),"doi":j.get("doi"),"title":j.get("title"),"files":[]}
    for f in j["files"]:
        q={"name":f["name"],"file_id":f["id"],"expected_md5":f.get("computed_md5") or f.get("supplied_md5"),"size":f.get("size"),"download_url":f["downloadUrl"]}
        try:
            data,_=get(q["download_url"]);q["verified"]=checks(data,q["expected_md5"]);q["inventory"]=inventory(data,f["name"])
        except Exception as e:q["error"]=str(e)[:300]
        out["files"].append(q)
    return out
def zenodo():
    # Concept DOI may resolve to a version other than the numeric concept ID.
    try:raw,url=get(ZEN,5_000_000);j=json.loads(raw)
    except Exception:
        _,url=get("https://doi.org/"+DOI,5_000_000)
        match=re.search(r"/records?/(\d+)",url)
        if not match:raise ValueError("unresolved Zenodo concept DOI")
        raw,url=get("https://zenodo.org/api/records/"+match.group(1),5_000_000);j=json.loads(raw)
    meta=j["metadata"]
    out={"metadata_sha256":hashlib.sha256(raw).hexdigest(),"id":j["id"],"conceptrecid":j.get("conceptrecid"),"doi":j.get("doi") or meta.get("doi"),"version":meta.get("version"),"title":meta["title"],"files":[]}
    for f in j["files"]:
        q={"name":f["key"],"expected_md5":f["checksum"],"size":f["size"],"download_url":f["links"]["self"]}
        try:
            data,_=get(q["download_url"]);q["verified"]=checks(data,q["expected_md5"]);q["inventory"]=inventory(data,f["key"])
        except Exception as e:q["error"]=str(e)[:300]
        out["files"].append(q)
    return out
def self_test():
    x=b"acceptedNameUsage,traitName,sex,study\nA b,body size,female,s1\nA b,body size,female,s1\n"
    q=table(x,"x.csv")["table"];assert q["rows"]==2 and q["named_column_coverage"]["acceptedNameUsage"]["distinct"]==1
    assert q["named_column_coverage"]["sex"]["categories"]=={"female":2}
    a=io.BytesIO()
    with zipfile.ZipFile(a,"w") as z:z.writestr("x.csv",x)
    assert inventory(a.getvalue(),"x.zip")["inspected_members"]["x.csv"]["tables"]["table"]["rows"]==2
    print("FD_GLOBAL_BEE_INTAKE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    out={"scope":"Outcome-blind source manifest and schema inventory; no effect estimates, no raw interaction or specimen rows exported."}
    for k,fn in [("global_networks",figshare),("global_traits",zenodo)]:
        try:out[k]=fn()
        except Exception as e:out[k]={"error":str(e)[:500]}
        print("FD_GLOBAL_BEE_INTAKE",json.dumps({k:out[k]},ensure_ascii=True,allow_nan=False),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
