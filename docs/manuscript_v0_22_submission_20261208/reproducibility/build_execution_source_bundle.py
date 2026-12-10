#!/usr/bin/env python3
"""Build author-only exact historical code snapshots without executing them."""
import argparse, ast, hashlib, json, re, subprocess, sys, zipfile
from pathlib import Path, PurePosixPath

ROOT=Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent

def require(ok,msg):
    if not ok:raise ValueError(msg)
def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,stderr=subprocess.PIPE)
def read(pin,path):
    return git("show",pin+":"+path)
def blob(raw):
    return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
def digest(raw):return hashlib.sha256(raw).hexdigest()
def put(path,raw):
    path.parent.mkdir(parents=True,exist_ok=True);path.write_bytes(raw)
def jsonout(path,value):
    put(path,(json.dumps(value,indent=2)+"\n").encode())
def exists(pin,path):
    return subprocess.run(["git","cat-file","-e",pin+":"+path],cwd=ROOT,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0
def safe_path(path):
    p=PurePosixPath(path)
    require(not p.is_absolute() and ".." not in p.parts and len(p.parts)>1 and "\\" not in path,"unsafe relative path")
    return p
def exact(pin,path,expected,allowed):
    safe_path(path)
    require(path in allowed,"unadmitted "+path)
    raw=read(pin,path)
    h=blob(raw)
    require(h==git("rev-parse",pin+":"+path).decode().strip(),"Git object mismatch "+path)
    require(expected is None or h==expected,"frozen expected blob mismatch "+path)
    return raw,h
def scan(raw,path):
    tree=ast.parse(raw,filename=path)
    imports=set();dynamic=[];literals=set()
    for n in ast.walk(tree):
        if isinstance(n,ast.Import):
            imports.update(a.name.split(".")[0] for a in n.names)
        elif isinstance(n,ast.ImportFrom):
            require(n.level==0,"unexpected relative import "+path)
            if n.module:imports.add(n.module.split(".")[0])
        elif isinstance(n,ast.Call):
            f=n.func
            if isinstance(f,ast.Name) and f.id in ("__import__","eval","exec") or isinstance(f,ast.Attribute) and f.attr in ("import_module","spec_from_file_location","run_path"):
                require(isinstance(f,ast.Name) and f.id=="__import__" and n.args and isinstance(n.args[0],ast.Constant) and n.args[0].value=="io","unreviewed dynamic call "+path)
                imports.add("io");dynamic.append({"path":path,"line":n.lineno,"module":"io"})
        elif isinstance(n,ast.Constant) and isinstance(n.value,str):
            v=n.value
            if len(v)<512 and re.match(r"^(?:data|results|docs|scripts|config)/[^\\\n]+$",v) and ".." not in PurePosixPath(v).parts:
                literals.add(v)
    return imports,dynamic,literals
def build(out):
    plan=json.loads((HERE/"AUTHOR_ONLY_EXECUTION_SOURCE_PLAN.json").read_bytes())
    allowed=set(json.loads(read(plan["ownership_pin"],"config/external_db_ownership.json"))["allowed_paths"])
    versions={v["id"]:v for v in plan["versions"]}
    require(len(versions)==52 and len({v["path"] for v in versions.values()})==51,"source versions")
    require(len(plan["runs"])==10,"run count")
    admitted_json=set(plan["admitted_json_path_candidates"])
    members=set(plan["external_archive_member_candidates"])
    out.mkdir(parents=True,exist_ok=False)
    folder=out/"AUTHOR_ONLY_NOT_FOR_REVIEW";folder.mkdir()
    put(folder/"README.md",(HERE/"AUTHOR_ONLY_EXECUTION_SOURCE_README.md").read_bytes())
    jsonout(folder/"EXECUTION_PLAN.json",plan)
    records=[];seen_versions=set();seen_json=set();seen_member=set();dynamic_count=0
    for i,r in enumerate(plan["runs"],1):
        pin=r["head"];require(re.fullmatch("[a-f0-9]{40}",pin),"invalid pin")
        runfolder=folder/("Run-%02d"%i);runfolder.mkdir()
        chosen=[versions[j] for j in r["code_versions"]]
        local={PurePosixPath(v["path"]).stem for v in chosen}
        require(len(local)==len(chosen),"duplicate module name within run")
        original_scripts=set(git("ls-tree","-r","--name-only",pin,"--","scripts").decode().splitlines())
        original_local={PurePosixPath(p).stem for p in original_scripts if p.endswith(".py") and p.count("/")==1}
        script_paths={v["path"] for v in chosen}
        imports=set();dyn=[];literals=set();files=[]
        for v in chosen:
            path=v["path"]
            raw,h=exact(pin,path,v["blob"],allowed)
            im,dy,li=scan(raw,path);imports.update(im);dyn.extend(dy);literals.update(li)
            put(runfolder/path,raw);seen_versions.add((path,h))
            files.append({"path":path,"blob":h,"sha256":digest(raw),"kind":"historical static code"})
        require(r["entry"] in script_paths and blob((runfolder/r["entry"]).read_bytes())==r["entry_blob"],"entry mismatch")
        require(not ((imports&original_local)-local),"unbundled original local import")
        unresolved={m for m in imports if m.startswith(("external_","eupolltrait_")) and m not in local}
        require(not unresolved,"unresolved local import "+str(unresolved))
        # Explicitly distinguish installed package observations from static import names.
        external=sorted(imports-local-set(sys.stdlib_module_names))
        for path in sorted(literals):
            safe_path(path)
            if path in members:
                require(not exists(pin,path),"external member unexpectedly a tracked file")
                seen_member.add(path);continue
            require(path in admitted_json and path.endswith(".json"),"unreviewed repository path literal "+path)
            require(exists(pin,path),"JSON candidate missing at original pin "+path)
            raw,h=exact(pin,path,None,allowed)
            json.loads(raw);put(runfolder/path,raw);seen_json.add(path)
            files.append({"path":path,"blob":h,"sha256":digest(raw),"kind":"admitted JSON path-literal candidate, not certified required input"})
        wf=r["original_workflow"]
        raw,h=exact(pin,wf["path"],wf["blob"],allowed)
        put(runfolder/"ORIGINAL_WORKFLOW.yml.txt",raw)
        files.append({"path":"ORIGINAL_WORKFLOW.yml.txt","original_path":wf["path"],"blob":h,"sha256":digest(raw),"kind":"inert original workflow text"})
        dynamic_count+=len(dyn)
        record={"name":r["name"],"head":pin,"entry":r["entry"],"entry_blob":r["entry_blob"],"workflow_run":r["run"],"observed_environment":r["observed_environment"],"files":files,"static_nonstdlib_import_names":external,"dynamic_imports":dyn,"external_member_candidates_not_included":sorted(literals&members),"complete_runtime_reproduction":False}
        jsonout(runfolder/"SOURCE_RECORD.json",record)
        records.append(record)
    require(len(seen_versions)==52,"not all code versions staged")
    require(seen_json==admitted_json,"JSON candidate coverage")
    require(seen_member==members,"external member accounting")
    require(dynamic_count==3,"dynamic import accounting")
    summary={"runs":len(records),"unique_code_paths":len({p for p,h in seen_versions}),"unique_code_versions":len(seen_versions),"code_files_per_run_total":sum(sum(f["kind"]=="historical static code" for f in r["files"]) for r in records),"json_candidate_paths":len(seen_json),"inert_workflow_texts":10,"dynamic_stdlib_import_calls":dynamic_count,"external_members_not_included":len(seen_member),"raw_datasets_included":0,"empirical_code_executed":False,"full_runnable_reproduction":False,"anonymous_access":False,"rights_cleared":False}
    jsonout(folder/"BUILD_REPORT.json",summary)
    manifest={p.relative_to(folder).as_posix():digest(p.read_bytes()) for p in sorted(folder.rglob("*")) if p.is_file()}
    jsonout(folder/"MANIFEST_SHA256.json",manifest)
    dest=out/"FD_V0221_AUTHOR_ONLY_EXECUTION_SOURCE_BUNDLE.zip"
    with zipfile.ZipFile(dest,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob("*")):
            if p.is_file():z.write(p,p.relative_to(folder).as_posix())
    with zipfile.ZipFile(dest) as z:
        require(z.testzip() is None,"ZIP CRC")
        require(set(z.namelist())==set(manifest)|{"MANIFEST_SHA256.json"},"ZIP exact inventory")
        require(all(digest(z.read(p))==h for p,h in manifest.items()),"ZIP SHA mismatch")
    print("FD_EXECUTION_SOURCE_BUNDLE_RESULT "+json.dumps(summary),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);build(p.parse_args().out.resolve())
