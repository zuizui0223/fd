"""Original public source and schema audit; no effect fitting or raw-record export."""
import argparse,hashlib,io,json,re,zipfile
from pathlib import Path
from urllib.parse import quote
from external_north_american_measured_intake import get,metadata,API,public_file_list
from external_functional_backup_source_intake import inspect,verify_digest
SPECS={
 "foldesi_svd":{"doi":"10.5061/dryad.05qfttf1n","date":"2020-11-10","names":{"Metadata.csv"}},
 "zhao_elevation":{"doi":"10.5061/dryad.x3ffbg7kx","date":"2021-10-26","names":{"01-species_interactions.csv","02-plant_characteristics.csv","03-insect_characteristics.csv","README.txt.txt"}}}
MAX=15000000
def source(spec):
    out={"doi":spec["doi"],"published_date":spec["date"]}
    try:
        url=API+"datasets/"+quote("doi:"+spec["doi"],safe="")
        j,h=metadata(url);assert j["identifier"].casefold()=="doi:"+spec["doi"]
        v,vh=metadata(url+"/versions")
        c=[x for x in v["_embedded"]["stash:versions"] if str(x.get("publicationDate","")).startswith(spec["date"])]
        if len(c)!=1:raise ValueError("dated version not uniquely identified")
        v=c[0];href=v["_links"]["self"]["href"];assert re.fullmatch(r"/api/v2/versions/[0-9]+",href)
        vid=href.rsplit("/",1)[-1];f,fh=metadata(API+"versions/"+vid+"/files?per_page=100")
        fl=public_file_list(f)
        assert {Path(x["path"]).name for x in fl}==spec["names"] and len(fl)==len(spec["names"])
        out.update(title=j.get("title"),license=j.get("license"),version_id=vid,version=v.get("versionNumber"),metadata_sha256=h,version_metadata_sha256=vh,files_metadata_sha256=fh,files=fl)
        raw=get(API+"versions/"+vid+"/download",MAX)
        members={}
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            for x in z.infolist():
                if x.is_dir():continue
                n=Path(x.filename).name
                if n in members or x.file_size>MAX:raise ValueError("archive bounds or duplicate")
                members[n]=z.read(x)
        assert set(members)==spec["names"]
        for f in fl:
            n=Path(f["path"]).name;verify_digest(members[n],f["digest"],f["digestType"])
        inv=[]
        for n,b in sorted(members.items()):
            if n.startswith("README"):
                # Publisher variable definitions, not observation records.
                txt=b.decode("utf-8-sig",errors="replace")
                inv.append({"name":n,"sha256":hashlib.sha256(b).hexdigest(),"readme_lines":[l[:300] for l in txt.splitlines() if "@" not in l][:100]})
            else:inv.append(inspect(n,b))
        out.update(status="publisher_files_audited",archive_sha256=hashlib.sha256(raw).hexdigest(),inventory=inv)
    except Exception as e:out.update(status="unresolved",error_type=type(e).__name__,detail=str(e)[:260])
    return out
def self_test():
    b=b"study,plant,trait\na,p,1\nb,q,2\n";verify_digest(b,hashlib.sha256(b).hexdigest(),"sha256")
    assert inspect("x.csv",b)["table"]["rows"]==2
    print("FUNCTIONAL_BRIDGE_MULTISOURCE_INTAKE_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if not a.self_test:
        out={"scope":"original publisher source identity and schema only; no ecological effect","sources":{k:source(v) for k,v in SPECS.items()},"raw_rows_exported":False}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_FUNCTIONAL_BRIDGE_MULTISOURCE_INTAKE_RESULT",json.dumps(out,allow_nan=False),flush=True)
