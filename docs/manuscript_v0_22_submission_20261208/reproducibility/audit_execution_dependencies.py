#!/usr/bin/env python3
"""Static author-only audit; no empirical import, execution or data acquisition."""
import argparse
import ast
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path, PurePosixPath

ROOT=Path(__file__).resolve().parents[3]
HERE=Path(__file__).resolve().parent

def git(*args):
    return subprocess.check_output(["git",*args],cwd=ROOT,stderr=subprocess.PIPE)

def read(pin,path):
    return git("show",pin+":"+path)

def blob(raw):
    return hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()

def check(ok,message):
    if not ok:
        raise ValueError(message)

def tree_paths(pin,scope):
    return set(git("ls-tree","-r","--name-only",pin,"--",scope).decode().splitlines())

def ast_scan(raw,path):
    node=ast.parse(raw,filename=path)
    imports=set()
    dynamic=[]
    literals=set()
    for n in ast.walk(node):
        if isinstance(n,ast.Import):
            imports.update(a.name.split(".")[0] for a in n.names)
        elif isinstance(n,ast.ImportFrom):
            if n.level:
                dynamic.append({"line":n.lineno,"kind":"relative import","module":n.module})
            elif n.module:
                imports.add(n.module.split(".")[0])
        elif isinstance(n,ast.Call):
            fun=n.func
            if (isinstance(fun,ast.Name) and fun.id in ("__import__","eval","exec")) or (isinstance(fun,ast.Attribute) and fun.attr in ("import_module","spec_from_file_location","run_path")):
                dynamic.append({"line":n.lineno,"kind":"dynamic call","function":ast.unparse(fun)})
        elif isinstance(n,ast.Constant) and isinstance(n.value,str):
            v=n.value
            if len(v)<512 and re.match(r"^(?:data|results|docs|scripts|config)/[^\\\n]+$",v) and ".." not in PurePosixPath(v).parts:
                literals.add(v)
    return sorted(imports),dynamic,sorted(literals)

def audit(out):
    plan=json.loads((HERE/"AUTHOR_ONLY_EXECUTION_AUDIT.json").read_bytes())
    staged=json.loads((HERE/"AUTHOR_ONLY_EVIDENCE_STAGING_PLAN.json").read_bytes())
    science=plan["science_pin"]
    allowed=set(json.loads(read(staged["ownership_policy_pin"],"config/external_db_ownership.json"))["allowed_paths"])
    # Only compare tracked script content. Nothing is executed or redistributed.
    snapshots={}
    for f in staged["files"]:
        if f["stage_author_only"] and f["path"].endswith(".py"):
            snapshots.setdefault(f["path"],set()).add(blob(read(f["ref"],f["path"])))
    science_paths=tree_paths(science,"scripts")
    records=[]
    for run in plan["runs"]:
        head=run["head"]
        check(re.fullmatch("[a-f0-9]{40}",head),"invalid run head")
        paths=tree_paths(head,"scripts")
        local={PurePosixPath(p).stem:p for p in sorted(paths) if p.startswith("scripts/") and p.count("/")==1 and p.endswith(".py")}
        check(run["entry"] in paths,"entry missing")
        raw=read(head,run["entry"])
        check(blob(raw)==run["entry_blob"],"original entry hash mismatch")
        check(blob(read(science,run["entry"]))==run["entry_blob"],"science entry hash mismatch")
        todo=[run["entry"]]
        seen=set()
        modules=[]
        missing=set()
        outside=set()
        while todo:
            path=todo.pop()
            if path in seen: continue
            seen.add(path)
            raw=read(head,path)
            h=blob(raw)
            im,dyn,lits=ast_scan(raw,path)
            for m in im:
                if m in local: todo.append(local[m])
                elif m.startswith(("external_","eupolltrait_")): missing.add(m)
                elif m not in sys.stdlib_module_names: outside.add(m)
            current=blob(read(science,path)) if path in science_paths else None
            modules.append({"path":path,"execution_blob":h,"science_blob":current,"same_as_science":h==current,"exact_archive_copy":h in snapshots.get(path,set()),"ownership_path_admitted":path in allowed,"imports":im,"dynamic_syntax":dyn,"repository_path_literals":[{"path":v,"exists_at_original_pin":git_exists(head,v)} for v in lits]})
        workflows=[]
        for path in sorted(tree_paths(head,".github/workflows")):
            if not path.endswith((".yml",".yaml")):continue
            txt=read(head,path).decode("utf-8")
            commands=[line.strip() for line in txt.splitlines() if run["entry"] in line and "python" in line]
            if commands:workflows.append({"path":path,"blob":blob(txt.encode()),"entry_command_lines":commands})
        records.append({**run,"entry_exact_match":True,"static_modules":sorted(modules,key=lambda x:x["path"]),"unresolved_local_name_imports":sorted(missing),"nonstdlib_import_names":sorted(outside),"historical_workflow_candidates":workflows})
    all_mods={m["path"] for r in records for m in r["static_modules"]}
    gaps={m["path"] for r in records for m in r["static_modules"] if not m["exact_archive_copy"]}
    changes={m["path"] for r in records for m in r["static_modules"] if not m["same_as_science"]}
    unadmitted={m["path"] for r in records for m in r["static_modules"] if not m["ownership_path_admitted"]}
    summary={"runs":len(records),"entry_matches":sum(r["entry_exact_match"] for r in records),"unique_static_module_paths":len(all_mods),"execution_version_pairs":len({(m["path"],m["execution_blob"]) for r in records for m in r["static_modules"]}),"unique_module_paths_missing_exact_archive_version":sorted(gaps),"unique_paths_changed_since_execution":sorted(changes),"unadmitted_static_module_paths":sorted(unadmitted),"unresolved_local_name_imports":sorted({m for r in records for m in r["unresolved_local_name_imports"]}),"dynamic_syntax_locations":sum(len(m["dynamic_syntax"]) for r in records for m in r["static_modules"]),"complete_runnable_reproduction":False,"anonymous_access":False,"empirical_rerun":False}
    report={"scope":plan["scope"],"summary":summary,"records":records,"limitations":plan["known_limitations"]}
    out.mkdir(parents=True,exist_ok=False)
    (out/"AUTHOR_ONLY_STATIC_DEPENDENCY_AUDIT.json").write_text(json.dumps(report,indent=2)+"\n")
    print("FD_EXECUTION_AUDIT_RESULT "+json.dumps(summary),flush=True)
    check(summary["runs"]==summary["entry_matches"]==10,"entrypoint coverage")

def git_exists(pin,path):
    # A path literal is only a candidate, not an assertion of an input requirement.
    return subprocess.run(["git","cat-file","-e",pin+":"+path],cwd=ROOT,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode==0

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    audit(p.parse_args().out.resolve())
