#!/usr/bin/env python3
"""Author-only, read-only evidence staging; never execute empirical code."""
from pathlib import Path, PurePosixPath
import argparse, hashlib, json, math, re, subprocess, zipfile
ROOT=Path(__file__).resolve().parents[3]
PLAN=Path(__file__).with_name("AUTHOR_ONLY_EVIDENCE_STAGING_PLAN.json")
def git(*a):
    return subprocess.check_output(["git",*a],cwd=ROOT,stderr=subprocess.PIPE)
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()
def require(ok,msg):
    if not ok:raise ValueError(msg)
def put(path,data):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(data)
def main(out):
    out=out.resolve();out.mkdir(parents=True,exist_ok=False)
    folder=out/"AUTHOR_ONLY_NOT_FOR_REVIEW";folder.mkdir()
    plan=json.loads(PLAN.read_bytes())
    allowed=set(json.loads(git("show",plan["editorial_baseline"]+":config/external_db_ownership.json"))["allowed_paths"])
    require(len(plan["identifier_routes"])==109,"neutral identifiers")
    require(len(plan["core_numeric_checks"])==10,"core receipts")
    put(folder/"PLAN.json",PLAN.read_bytes())
    put(folder/"README.md",PLAN.with_name("AUTHOR_ONLY_README.md").read_bytes())
    staged={};records=[]
    for item in plan["files"]:
        pin,path=item["ref"],item["path"]
        require(re.fullmatch("[0-9a-f]{40}",pin),"invalid pin")
        p=PurePosixPath(path)
        require(not p.is_absolute() and ".." not in p.parts and p.parts[0] in ("docs","results","scripts",".github"),"unsafe path")
        require(p.suffix in (".md",".json",".csv",".svg",".py",".yml",".yaml"),"unexpected file type")
        spec=pin+":"+path
        rec=dict(item)
        require(item["stage_author_only"] == (path in allowed),"ownership plan mismatch "+path)
        if not item["stage_author_only"]:
            rec.update(status="withheld_ownership_review")
            records.append(rec);continue
        try:
            raw=git("show",spec)
            actual=git("rev-parse",spec).decode().strip()
        except subprocess.CalledProcessError:
            rec.update(status="unavailable_at_exact_pin")
            records.append(rec);continue
        require(blob(raw)==actual,"Git blob mismatch "+spec)
        require(item["expected_blob"] in (None,actual),"connector blob mismatch "+spec)
        # preserve immutable bytes and original relative path separately per pin.
        target=folder/"SNAPSHOTS"/pin/path
        put(target,raw);staged[item["id"]]=target
        rec.update(status="staged_author_only",git_blob=actual,sha256=sha(raw),bytes=len(raw),archive_path=target.relative_to(folder).as_posix())
        records.append(rec)
    checks=[]
    for claim in plan["core_numeric_checks"]:
        p=staged.get(claim["file"])
        for test in claim["checks"]:
            status="missing_core_receipt";val=None
            if p is not None:
                obj=json.loads(p.read_bytes())
                for k in test["json_path"]:obj=obj[k]
                val=obj
                status="match" if isinstance(val,(float,int)) and math.isclose(val,test["value"],rel_tol=0,abs_tol=1e-14) else "mismatch"
            checks.append({"claim":claim["name"],"file":claim["file"],"path":test["json_path"],"expected":test["value"],"observed_saved":val,"status":status})
    statuses={x["id"]:x["status"] for x in records}
    routes={}
    for k,v in plan["identifier_routes"].items():
        routes[k]=dict(v)
        if "file" in v:routes[k]["actual_status"]=statuses[v["file"]]
    report={"planned_files":len(records),"eligible_files":sum(x["stage_author_only"] for x in records),"staged_files":len(staged),"withheld_files":[x for x in records if x["status"]=="withheld_ownership_review"],"missing_files":[x for x in records if x["status"]=="unavailable_at_exact_pin"],"identifier_counts":plan["identifier_counts"],"numeric_checks":checks,"empirical_rerun":False,"anonymous_access":False,"ready_to_submit":False,"rights_cleared":False}
    put(folder/"STAGED_FILES.json",(json.dumps(records,indent=2)+"\n").encode())
    put(folder/"IDENTIFIER_ROUTES.json",(json.dumps(routes,indent=2)+"\n").encode())
    put(folder/"STAGING_REPORT.json",(json.dumps(report,indent=2)+"\n").encode())
    manifest={p.relative_to(folder).as_posix():sha(p.read_bytes()) for p in sorted(folder.rglob("*")) if p.is_file()}
    put(folder/"MANIFEST_SHA256.json",(json.dumps(manifest,indent=2)+"\n").encode())
    dest=out/"FD_V0221_AUTHOR_ONLY_EVIDENCE.zip"
    with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob("*")):
            if p.is_file():z.write(p,p.relative_to(folder).as_posix())
    with zipfile.ZipFile(dest) as z:
        require(z.testzip() is None,"ZIP CRC")
        require(all(sha(z.read(n))==h for n,h in manifest.items()),"archive manifest")
    print("FD_V0221_STAGING_RESULT "+json.dumps(report),flush=True)
    require(all(x["status"]=="match" for x in checks),"core saved value mismatch or missing receipt")
    require(not report["missing_files"],"missing exact pinned evidence; inspect report, no fallback")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.out)
