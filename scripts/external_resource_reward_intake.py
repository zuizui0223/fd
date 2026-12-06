#!/usr/bin/env python3
"""Outcome-blind source/member and exact name-coverage audit of published resource traits."""
import argparse,hashlib,io,json,re,urllib.request,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from external_host_portfolio_fixed_marginals import ROOT,BASE,SOURCES,download,scope,components,prepare_network,roster

PREV=ROOT/"results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
API="https://www.ebi.ac.uk/europepmc/webservices/rest/"
SPECS={
 "Liu2024":{"pmc":"PMC11180116","doi":"10.1038/s41598-024-64755-5","files":["41598_2024_64755_MOESM2_ESM.xlsx"]},
 "KeasarBodner2025":{"pmc":"PMC12640470","doi":"10.1002/ajb2.70125","files":["AJB2-112-e70125-s001.csv","AJB2-112-e70125-s003.xlsx","AJB2-112-e70125-s002.xlsx"]}}
def get(url,limit):
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"FD public supplementary material verification"}),timeout=120) as r:
        b=r.read(limit+1)
    if len(b)>limit:raise ValueError("source exceeds limit")
    return b
def sha(b):return hashlib.sha256(b).hexdigest()
def binomial(v):
    if pd.isna(v):return None
    x=" ".join(str(v).strip().split()).casefold()
    if not re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",x):return None
    if x.split()[-1] in {"sp","spp","species","unknown","indet","hybrid"}:return None
    return x
def schema(d,plants):
    n,m=d.shape;out={"rows_including_headers":int(n),"columns":int(m),"candidate_name_columns":[]}
    for i in range(m):
        z=d.iloc[:,i];names=[binomial(v) for v in z]
        vals={x for x in names if x}
        if len(vals)<5:continue
        # Inspect header *candidates* without exporting arbitrary data rows.
        # No trait semantics or name-column selection inferred automatically.
        first=next(j for j,x in enumerate(names) if x is not None)
        headers=[str(v)[:180] for v in z.iloc[:min(first,6)] if pd.notna(v)]
        out["candidate_name_columns"].append({"column_index":i,"possible_header_cells":headers,
            "exact_binomial_rows":sum(x is not None for x in names),"distinct_binomials":len(vals),
            "duplicate_binomial_rows":sum(x is not None for x in names)-len(vals),
            "network_plant_overlap":len(vals&plants)})
    # Column labels from first three rows, only where the row is mostly
    # textual and not predominantly species names/numbers. Do not export
    # biological measurements or species identities.
    out["header_rows"]=[]
    for i in range(min(n,3)):
        z=d.iloc[i];cells=[v for v in z if pd.notna(v)]
        if not cells:continue
        txt=sum(isinstance(v,str) and binomial(v) is None and not re.fullmatch(r"[+-]?[\d.]+",v.strip()) for v in cells)
        if txt>=.75*len(cells):
            out["header_rows"].append({"row_index":i,"labels":[None if pd.isna(v) or binomial(v) else str(v)[:180] for v in z]})
    return out
def inspect_source(spec,plants):
    base=API+spec["pmc"]
    xml=get(base+"/fullTextXML",5000000)
    root=ET.fromstring(xml)
    doi=[(e.text or "").strip().lower() for e in root.iter() if e.tag.endswith("article-id") and e.attrib.get("pub-id-type")=="doi"]
    assert spec["doi"] in doi,"article DOI mismatch"
    archive=get(base+"/supplementaryFiles",30000000)
    out={"status":"source_schema_verified","article_doi":spec["doi"],"pmc":spec["pmc"],
         "article_xml_sha256":sha(xml),"download_sha256":sha(archive),"download_bytes":len(archive),"members":{}}
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        for target in spec["files"]:
            p=[i for i in z.infolist() if Path(i.filename).name==target and not i.is_dir()]
            if len(p)!=1:raise ValueError("expected unique supplement: "+target)
            assert p[0].file_size<=15000000
            b=z.read(p[0]);q={"sha256":sha(b),"bytes":len(b),"tables":{}}
            if target.endswith(".xlsx"):
                w=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
                for s in w.sheet_names:q["tables"][s]=schema(w.parse(s,header=None,dtype=object),plants)
            else:
                for enc in ("utf-8-sig","cp1252"):
                    try:t=b.decode(enc,errors="strict");break
                    except UnicodeDecodeError:continue
                else:raise ValueError("unresolved CSV encoding")
                q["encoding"]=enc;q["tables"]["csv"]=schema(pd.read_csv(io.StringIO(t),header=None,sep=None,engine="python",dtype=object),plants)
            out["members"][target]=q
    return out
def self_test():
    t=pd.DataFrame([["species","depth mm"],["Apis mellifera",1],["A b",1],["Campanula punctata",2],["Viola odorata",3],["Rosa canina",4],["Salvia pratensis",5]])
    z=schema(t,{"campanula punctata"});assert z["candidate_name_columns"][0]["network_plant_overlap"]==1
    assert binomial("Campanula punctata L.") is None
    print("FD_RESOURCE_REWARD_INTAKE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    prior=json.loads(PREV.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==prior["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,_=scope(md);mp,_=components(md);net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,_,flow=roster(net,mp);assert flow==prior["flow"]
    plants=set().union(*(s["plants"] for s in sites))
    out={"network_pins":pins,"eligible_web_resource_labels":len(plants),"source_results":{},
         "scope":"Schema and exact-label coverage only. No reward unit harmonization, trait selection, inferred nectar use, or biological outcome analysis."}
    for label,spec in SPECS.items():
        try:out["source_results"][label]=inspect_source(spec,plants)
        except Exception as e:out["source_results"][label]={"status":"source_or_schema_unresolved","error_type":type(e).__name__,"detail":str(e)[:250],"article_doi":spec["doi"]}
        print("FD_RESOURCE_REWARD_INTAKE_SOURCE",label,json.dumps(out["source_results"][label],allow_nan=False),flush=True)
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_RESOURCE_REWARD_INTAKE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
