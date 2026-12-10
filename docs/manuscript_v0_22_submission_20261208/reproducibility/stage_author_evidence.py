#!/usr/bin/env python3
"""Author-only, read-only evidence staging; never execute empirical code."""
from pathlib import Path, PurePosixPath
import argparse, csv, hashlib, json, math, re, subprocess, zipfile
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
    allowed=set(json.loads(git("show",plan.get("ownership_policy_pin",plan["editorial_baseline"])+":config/external_db_ownership.json"))["allowed_paths"])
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
    require(all(x["status"]=="match" for x in checks),"core saved value mismatch or missing receipt")
    require(not report["missing_files"] and not report["withheld_files"],"incomplete pinned author evidence")
    boundary_rows,boundary_fields=check_boundaries(plan,staged)
    report["boundary_checks"]={"records":len(boundary_rows),"field_checks":boundary_fields,"all_match":True}
    report["neutral_aggregate_candidate"]=neutral_export(plan,checks,out,boundary_rows)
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
    require(all(x["status"]=="match" for x in checks),"core saved value mismatch or missing receipt")
    require(not report["missing_files"],"missing exact pinned evidence; inspect report, no fallback")
    print("FD_V0221_STAGING_RESULT "+json.dumps(report),flush=True)
    require(all(x["status"]=="match" for x in checks),"core saved value mismatch or missing receipt")
    require(not report["missing_files"],"missing exact pinned evidence; inspect report, no fallback")
def check_boundaries(plan,staged):
    rows=[]
    total=0
    for spec in plan["boundary_checks"]:
        obj=json.loads(staged[spec["file"]].read_bytes())
        fields={};withheld=[]
        for test in spec["tests"]:
            total+=1
            value=obj
            try:
                for k in test["json_path"]:value=value[k]
                exists=True
            except (KeyError,IndexError,TypeError):
                exists=False
            if test.get("absent"):
                require(not exists,"unexpected field for withheld effect: "+spec["name"])
                withheld.append(test["label"]);continue
            require(exists,"missing boundary field: "+spec["name"])
            expected=test["expected"]
            match=(type(value) is type(expected) and value==expected) if isinstance(expected,(bool,str)) else (not isinstance(value,bool) and isinstance(value,(float,int)) and math.isclose(value,expected,rel_tol=0,abs_tol=1e-14))
            require(match,"boundary field mismatch: "+spec["name"]+" / "+test["label"])
            fields[test["label"]]=value
        rows.append({"analysis":spec["name"],"disposition":spec["disposition"],"note":spec["note"],"saved_fields":fields,"verified_absent_fields":withheld})
    require(len(rows)==14,"boundary count")
    return rows,total

def neutral_export(plan,checks,out,boundary_rows):
    # Only previously saved scalar fields and explicit arithmetic leave the author-side receipts.
    # No Git references, raw source data, scripts, logs or identifying metadata are copied.
    folder=out/"NEUTRAL_AGGREGATE_CANDIDATE_NOT_FOR_SUBMISSION";folder.mkdir()
    rows=[];cursor=0
    for i,claim in enumerate(plan["core_numeric_checks"],1):
        for j,test in enumerate(claim["checks"],1):
            check=checks[cursor];cursor+=1
            require(check["claim"]==claim["name"] and check["path"]==test["json_path"] and check["status"]=="match","scalar export alignment")
            rows.append({"id":f"Core-{i:02d}-{j:02d}","claim":claim["name"],"quantity":".".join(test["json_path"]),"saved_value":check["observed_saved"]})
    require(cursor==len(checks)==16,"scalar count")
    values={r["id"]:r["saved_value"] for r in rows}
    arithmetic=[]
    for f in plan["neutral_aggregate_candidate"]["formulas"]:
        n=values[f["numerator"]];d=values[f["denominator"]] if f["denominator"] else 1
        value=n/d*f["scale"]
        require(round(value,f["decimals"])==f["display"],"headline rounding "+f["label"])
        arithmetic.append(dict(f,unrounded=value,check="match"))
    with (folder/"SAVED_AGGREGATES.csv").open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=["id","claim","quantity","saved_value"]);writer.writeheader();writer.writerows(rows)
    put(folder/"HEADLINE_ARITHMETIC.json",(json.dumps(arithmetic,indent=2)+"\n").encode())
    put(folder/"BOUNDARY_CHECKS.json",(json.dumps(boundary_rows,indent=2,ensure_ascii=False)+"\n").encode("utf-8"))
    put(folder/"README.txt",("AUTHOR-SIDE SCREENING COPY — NOT FOR SUBMISSION OR PUBLIC REDISTRIBUTION.\n"
        "These 16 scalar fields are extracted from ten existing aggregate result records; seven arithmetic conversions reproduce reported rounded values. No empirical models or resampling were run. This is not a complete reproduction archive, independent replication, or a permission clearance.\n"
        "Genus and Bombus shares are ratios of signed gains for different comparison sets, not variance explained or causal fractions. The resource contrasts use distinct F and U denominators; neither demonstrates compensatory pollination. The loss scenarios are hypothetical. See the manuscript for denominators, intervals, failed gates, and limitations.\n"
        "The boundary file preserves 14 unsupported, weakly identified, structural-zero or unestimated comparisons, including original saved status and available uncertainty fields. No effect is assigned to withheld cases. These fields were checked against the original aggregate records during staging; the standalone checker verifies the arithmetic and boundary-file structure, not the biological models.\n"
        "The original execution records and identifying provenance map remain author-only. Anonymous reviewer access and rights review remain pending.\n").encode())
    verifier='''import csv,json,math
from pathlib import Path
p=Path(__file__).resolve().parent
with (p/"SAVED_AGGREGATES.csv").open(newline="",encoding="utf-8") as f:
    rows=list(csv.DictReader(f))
values={r["id"]:float(r["saved_value"]) for r in rows}
assert len(rows)==len(values)==16
arithmetic=json.loads((p/"HEADLINE_ARITHMETIC.json").read_text())
for f in arithmetic:
    value=values[f["numerator"]]/(values[f["denominator"]] if f["denominator"] else 1)*f["scale"]
    assert math.isclose(value,f["unrounded"],rel_tol=0,abs_tol=1e-12)
    assert round(value,f["decimals"])==f["display"]
assert len(arithmetic)==7
boundary=json.loads((p/"BOUNDARY_CHECKS.json").read_text(encoding="utf-8"))
assert len(boundary)==14 and len({x["analysis"] for x in boundary})==14
assert all(x["disposition"] and x["saved_fields"] for x in boundary)
assert sum(x["disposition"]=="effect withheld: information gate failed" for x in boundary)==4
assert sum(x["disposition"]=="unestimated: source acquisition failed" for x in boundary)==1
print("16 saved scalar fields; 7 arithmetic checks; 14 boundary records. No model rerun.")
'''
    put(folder/"verify_arithmetic.py",verifier.encode())
    # Fail closed on known account, original Git pins, and run/revision identifiers.
    for p in folder.iterdir():
        content=p.read_text()
        require(not re.search(r"zuizui0223|github\.com|sandbox:|[a-f0-9]{40}|(?:Evidence|Execution|Revision)-\d{3}",content,re.I),"identifying source token in neutral candidate")
    subprocess.run(["python",str(folder/"verify_arithmetic.py")],check=True)
    manifest={p.name:sha(p.read_bytes()) for p in sorted(folder.iterdir()) if p.is_file()}
    put(folder/"MANIFEST_SHA256.json",(json.dumps(manifest,indent=2)+"\n").encode())
    dest=out/"FD_V0221_NEUTRAL_AGGREGATE_CANDIDATE.zip"
    with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.iterdir()):
            if p.is_file():z.write(p,p.name)
    with zipfile.ZipFile(dest) as z:
        require(z.testzip() is None,"neutral ZIP CRC")
        require(all(sha(z.read(n))==h for n,h in manifest.items()),"neutral archive manifest")
    return {"saved_scalar_fields":len(rows),"arithmetic_checks":len(arithmetic),"boundary_records":len(boundary_rows),"all_match":True,"anonymous_access":False,"released":False,"ready_to_submit":False}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();main(a.out)
