#!/usr/bin/env python3
"""Publisher source admission. No endpoint fitting or presumed measured trait semantics."""
import argparse,hashlib,io,json,re,urllib.request,urllib.parse,zipfile
from pathlib import Path
import pandas as pd
MAX=100_000_000
def get(url):
    if urllib.parse.urlparse(url).scheme!="https":raise ValueError("non HTTPS source")
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"floral research source audit","Accept":"*/*"}),timeout=60) as r:
        b=r.read(MAX+1)
    if len(b)>MAX:raise ValueError("source too large")
    return b
def digest(b):return hashlib.sha256(b).hexdigest()
def table(b):
    for enc in ("utf-8-sig","cp1252"):
        try:return pd.read_csv(io.StringIO(b.decode(enc)),dtype=str,keep_default_na=False,low_memory=False)
        except UnicodeDecodeError:continue
    raise ValueError("unresolved encoding")
def audit(b):
    d=table(b)
    out={"rows":len(d),"columns":list(d),"fields":{}}
    for k in d:
        s=d[k].str.strip();v=s[~s.str.casefold().isin(["","na","nan","none","null","n/a"])]
        x=pd.to_numeric(v,errors="coerce")
        f={"nonmissing":len(v),"distinct":int(v.nunique()),"numeric":int(x.notna().sum())}
        if re.search(r"trait|measure|unit|sex|caste|stage|method|type|record.level|estimate|imput|source|reference|citation",k,re.I):
            # Limited schema/provenance categories, not raw records.
            f["top_categories"]={str(a)[:240]:int(n) for a,n in v.value_counts().head(20).items()}
        out["fields"][k]=f
    return out
def safe_name(s):
    if Path(s).name!=s or s in ("",".",".."):raise ValueError("unsafe member")
    return s
def mendeley(root):
    errors=[];records=None
    urls=["https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/files?folder_id=root&version=1",
          "https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/files?version=1"]
    for u in urls:
        try:
            x=json.loads(get(u))
            if isinstance(x,dict):x=x.get("files",x.get("results"))
            if not isinstance(x,list):raise ValueError("file list missing")
            if not all(any(r.get("filename")==n for r in x) for n in ["Appendix S1.csv","Appendix S2.csv","Appendix S3.csv"]):raise ValueError("expected v1 members missing")
            records=x;break
        except Exception as e:errors.append(type(e).__name__+": "+str(e)[:250])
    if records is None:raise RuntimeError(errors)
    expected={"Appendix S1.csv","Appendix S2.csv","Appendix S3.csv","Per-network analyses 191026.R"}
    out={"doi":"10.17632/3jv3h7c3bh.1","version":1,"license":"CC BY 4.0","members":{}}
    for r in records:
        n=r.get("filename")
        if n not in expected:continue
        safe_name(n);c=r["content_details"];sha=c.get("sha256_hash")
        if not isinstance(sha,str) or not re.fullmatch("[a-f0-9]{64}",sha):raise ValueError("publisher SHA256 absent")
        b=get(c["download_url"])
        if digest(b)!=sha:raise ValueError("publisher SHA256 mismatch "+n)
        if c.get("size") is not None and len(b)!=int(c["size"]):raise ValueError("publisher size mismatch")
        (root/n).write_bytes(b)
        out["members"][n]={"sha256":sha,"bytes":len(b),"schema":audit(b) if n.endswith(".csv") else {"lines":len(b.splitlines())}}
    assert set(out["members"])==expected
    return out
def zenodo(root):
    # Resolve the article's concept DOI to a publisher record; keep actual version.
    x=json.loads(get("https://zenodo.org/api/records/10139286"))
    md=x["metadata"]
    out={"requested_doi":"10.5281/zenodo.10139286","resolved_id":x["id"],"doi":x.get("doi",md.get("doi")),"conceptdoi":x.get("conceptdoi"),"title":md["title"],"version":md.get("version"),"license":md.get("license"),"members":{}}
    if "bee" not in md["title"].casefold():raise ValueError("unexpected source title")
    for r in x["files"]:
        n=safe_name(r["key"])
        if not n.lower().endswith((".csv",".tsv",".txt",".md",".docx",".xlsx")):continue
        c=r["checksum"];kind,expected=c.split(":",1);b=get(r["links"]["self"])
        if hashlib.new(kind,b).hexdigest()!=expected:raise ValueError("publisher checksum mismatch")
        if len(b)!=r["size"]:raise ValueError("publisher size mismatch")
        rec={"sha256":digest(b),"publisher_checksum":c,"bytes":len(b)}
        if n.lower().endswith(".csv"):rec["schema"]=audit(b)
        out["members"][n]=rec
        # Source files stay local to the job. Only summary output is published.
    assert any(n.lower().endswith(".csv") for n in out["members"])
    return out
def main():
    p=argparse.ArgumentParser();p.add_argument("mode",choices=["mendeley","zenodo"]);p.add_argument("out",type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True);root=a.out/"original";root.mkdir(exist_ok=True)
    out={"status":"source_schema_only","no_measured_or_estimated_trait_admission":True,"no_independent_network_claim":True}
    out["source"]={"mendeley":mendeley,"zenodo":zenodo}[a.mode](root)
    (a.out/"receipt.json").write_text(json.dumps(out,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("MEASURED_MORPHOLOGY_SOURCE",json.dumps(out,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
