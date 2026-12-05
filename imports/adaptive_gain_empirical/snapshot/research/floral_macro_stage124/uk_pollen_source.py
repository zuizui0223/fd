#!/usr/bin/env python3
"""Official EIDC UK pollen source admission. Inventory actual tables and explicit
taxon headers, compare two downloads' member bytes, report morphology matches.
No semantic assignment to numeric headers before supporting docs review.
"""
import argparse,csv,hashlib,io,json,re,sys,zipfile
from pathlib import Path
import pandas as pd
import openpyxl
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage119"))
from budgeted_reward import members,read_table,HASHES,species
DOI="10.5285/0b454d53-dfe7-48fd-9e18-b683d004b159"
HEADERS={"species","species name","plant species","taxon","taxon name","scientific name","plant species name","scientificname","binomial","accepted name","accepted species name","taxa"}
def norm(s):return " ".join(re.sub(r"[^a-z0-9]+"," ",str(s or "").lower()).split())
def sha(b):return hashlib.sha256(b).hexdigest()
def table_audit(rows,morph):
    candidates=[]
    for i,row in enumerate(rows[:16]):
        for j,v in enumerate(row):
            if norm(v) not in HEADERS:continue
            names={s for r in rows[i+1:] if len(r)>j and (s:=species(r[j])) is not None}
            if len(names)>=5:candidates.append({"row":i+1,"column":j+1,"header":str(v),"strict_unique_species":len(names),"morphology_overlap":len(names&set(morph.species)),"tube_overlap":len(names&set(morph.loc[morph.tube.notna(),"species"]))})
    return {"rows":len(rows),"first_rows":[[str(v or "")[:120] for v in r[:60]] for r in rows[:5]],"explicit_taxon_headers":candidates}
def audit(path,morph):
    with zipfile.ZipFile(path) as z:
        entries={}
        for info in z.infolist():
            if info.is_dir():continue
            raw=z.read(info);name=info.filename;suf=Path(name).suffix.lower()
            entry={"sha256":sha(raw),"bytes":len(raw)}
            if suf in (".csv",".tsv",".txt"):
                for enc in ("utf-8-sig","cp1252"):
                    try:t=raw.decode(enc);break
                    except UnicodeDecodeError:continue
                else:raise ValueError("undecodable text "+name)
                if suf in (".csv",".tsv"):
                    dialect=csv.Sniffer().sniff(t[:10000],delimiters=",;\t")
                    entry["table"]=table_audit(list(csv.reader(io.StringIO(t),dialect)),morph)
                    entry["delimiter"]=dialect.delimiter
                    entry["encoding"]=enc
                else:entry["supporting_text_first_1200_chars"]=t[:1200]
            elif suf==".xlsx":
                wb=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
                try:entry["sheets"]={s.title:table_audit(list(s.values),morph) for s in wb.worksheets}
                finally:wb.close()
            entries[name]=entry
        return entries
def run(first,second,author,support):
    a=members(author)
    if any(sha(a[k])!=HASHES[k] for k in HASHES):raise ValueError("prior morphology source SHA drift")
    m,_=read_table(a["morphology"],"morphology")
    one=audit(first,m);two=audit(second,m)
    if not one or {k:v["sha256"] for k,v in one.items()}!={k:v["sha256"] for k,v in two.items()}:
        raise ValueError("EIDC repeated downloads member identity drift")
    return {"DOI":DOI,"source_license":"Open Government Licence v3.0","outer_sha256":[sha(first.read_bytes()),sha(second.read_bytes())],"member_identity_reproduced":True,"source_members":one,"supporting_docs":audit(support,m),"no_assumed_numeric_schema":True,"no_observed_pollen_mechanism_fit_yet":True}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("first","second","author","support","out"):p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args();r=run(a.first,a.second,a.author,a.support);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,ensure_ascii=False)+"\n");print("STAGE124_UK_POLLEN_SOURCE_SCHEMA",json.dumps(r,sort_keys=True,ensure_ascii=False))
