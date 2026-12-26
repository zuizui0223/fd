#!/usr/bin/env python3
"""Post-result plant-family deletion of the frozen FD annual reciprocal quartets."""
import argparse, hashlib, json, subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_reciprocal_visitor_genus import (
    build, verify_parent, load_traits, corrected_traits, scope, components,
    prepare_network, focal_visits, BASE, SOURCES, PLANT, download, ROOT,
    cells_and_means, summary as genus_summary, permute)
from eupolltrait_plant_swap_summary import _estimate, _bootstrap, _support
from eupolltrait_matched_alternatives import matched_alternatives
from external_wang_nhm_trait_bridge import ROOT as WANG_ROOT, FILES, wang_keys, WANG_COLUMNS
from tropical_pollinator_source_preflight import get
from external_euppollnet_spatial_scaling import assign_genus

UNKNOWN = "unresolved"
FAMILY_ALIASES = {"leguminosae":"fabaceae","papilionaceae":"fabaceae",
                  "compositae":"asteraceae","labiatae":"lamiaceae",
                  "cruciferae":"brassicaceae","umbelliferae":"apiaceae",
                  "gramineae":"poaceae"}
def family(value):
    s=str(value).strip().casefold()
    if s in {"","na","nan","none","unknown","null"}: return None
    return FAMILY_ALIASES.get(s,s)
def unique_map(keys, values):
    d={}
    for k,v in zip(keys,values):
        if isinstance(k,str) and (f:=family(v)): d.setdefault(k,set()).add(f)
    return d
def combine_taxonomy(raw, wang, plants):
    w=unique_map(wang_keys(wang)[0],wang.Family_E)
    cols=[c for c in raw if c.casefold()=="plant_family"]
    n={}
    if len(cols)==1:
        names=raw[PLANT].dropna().unique()
        p,_=assign_genus(pd.DataFrame({"plant":names}))
        names=p.set_index("plant").exact_name.to_dict()
        n=unique_map(raw[PLANT].map(names),raw[cols[0]])
    g={}
    for k,v in w.items(): g.setdefault(k.split()[0],set()).update(v)
    direct={}; filled={}; audit={"network_family_field":cols,"conflicts":0,"exact":0,"genus_added":0,"suspected_fabaceae_unresolved":0}
    for p in plants:
        key=p.casefold()
        a=n.get(p,set())|n.get(key,set())|w.get(key,set())
        if len(a)==1:
            direct[p]=next(iter(a)); audit["exact"]+=1
        else:
            direct[p]=UNKNOWN
            if len(a)>1:
                audit["conflicts"]+=1
                audit["suspected_fabaceae_unresolved"]+=int("fabaceae" in a)
        b=g.get(key.split()[0],set())
        filled[p]=direct[p]
        if not a and len(b)==1:
            filled[p]=next(iter(b)); audit["genus_added"]+=1
    audit["plants"]=len(plants)
    return direct,filled,audit
def context_table(rows):
    keys=["study","year","site_a","site_b"]
    x=rows[keys+["plant_a","plant_b","gain"]].copy()
    x["kind"]=np.where(x.plant_a.str.split().str[0]==x.plant_b.str.split().str[0],"same","different")
    roles=pd.concat([x[keys+[p,"kind","gain"]].rename(columns={p:"focal"}) for p in ["plant_a","plant_b"]],ignore_index=True)
    return roles.groupby(keys+["focal","kind"]).gain.mean().unstack("kind").reindex(columns=["same","different"]).dropna()
def context_mean(x):
    if x.empty: return None
    return float((x["different"]-x["same"]).groupby(level=["study","year","focal"]).mean().groupby(level=["study","year"]).mean().groupby(level="study").mean().mean())
def stats(rows,mp):
    if rows.empty: return {"support":_support(rows,False),"estimate":_estimate([]),"bootstrap":None}
    _,m=cells_and_means(rows,["same","swapped","gain"],False)
    s=_support(rows,False)
    groups=[mp[x] for x in m.index];s["groups"]=len(set(groups))
    return {"support":s,"estimate":_estimate(m[["same","swapped"]]),"bootstrap":_bootstrap(m[["same","swapped"]],groups)}
def panel(rows,mp,baseline,basecontext):
    same=rows.plant_a.str.split().str[0]==rows.plant_b.str.split().str[0]
    m=matched_alternatives(rows,mp);m.pop("study_records",None)
    ct=context_table(rows); common=ct.index.intersection(basecontext.index)
    ss=set(rows.study)
    _,s=cells_and_means(rows,["observed","expected","residual"],False) if not rows.empty else (None,pd.DataFrame())
    ref=None
    if not s.empty:
        ref={k:float(v) for k,v in s.mean().items()}
        ref["expected_over_observed"]=ref["expected"]/ref["observed"] if abs(ref["observed"])>1e-12 else None
    # Cross-panel contrasts keep the same study set, while pairs are deliberately removed.
    b=stats(baseline.loc[baseline.study.isin(ss)],mp)
    return {"all":stats(rows,mp),"congeneric":stats(rows.loc[same],mp),
            "heterogeneric":stats(rows.loc[~same],mp),"matched":m,"bee_genus_reference":ref,
            "baseline_same_studies":b,"common_context":{"n":len(common),
            "before":context_mean(basecontext.loc[common]),"after":context_mean(ct.loc[common])}}
def mask(rows, mapping, omit=None, known=False):
    a=rows.plant_a.map(mapping);b=rows.plant_b.map(mapping)
    keep=pd.Series(True,index=rows.index)
    if omit is not None: keep &= a.ne(omit)&b.ne(omit)
    if known: keep &= a.ne(UNKNOWN)&b.ne(UNKNOWN)
    return rows.loc[keep]
def self_test():
    r=pd.DataFrame({"plant_a":["a a","b a","c a"],"plant_b":["b a","c a","d a"]})
    m={"a a":"fabaceae","b a":"rosaceae","c a":UNKNOWN,"d a":"asteraceae"}
    assert list(mask(r,m,"fabaceae").index)==[1,2]
    assert list(mask(r,m,"fabaceae",True).index)==[]
    assert family("Leguminosae")=="fabaceae"
    print("family filter tests passed",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    tax,m,_,pins=load_traits();traits,_=corrected_traits(m,"bee")
    families=tax.set_index("name").family.to_dict()
    with TemporaryDirectory() as td:
        path=Path(td);npins={f:download(BASE+f,path/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(path/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(path/"Metadata.csv",dtype=str)
        fn=next(iter(FILES));data=get(WANG_ROOT+fn+"?download=1",maxbytes=15_000_000)
        assert hashlib.md5(data).hexdigest()==FILES[fn]
        (path/fn).write_bytes(data)
        expr='a<-commandArgs(TRUE);e<-new.env(parent=emptyenv());nm<-load(a[1],envir=e);stopifnot(length(nm)==1,is.data.frame(e[[nm[1]]]));write.csv(e[[nm[1]]],a[2],row.names=FALSE,na="")'
        subprocess.run(["Rscript","--vanilla","-e",expr,str(path/fn),str(path/"wang.csv")],check=True)
        w=pd.read_csv(path/"wang.csv",dtype=str,keep_default_na=False)
        assert list(w.columns)==WANG_COLUMNS and len(w)==279877
    keys,_=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    visits,vi=focal_visits(val,traits,tax)
    assert len(raw)==623476 and vi["trait_linked_rows"]==438950
    rows,flow,design=build(visits,traits,families)
    parent=json.loads((ROOT/"results/20261128_external_euppollnet/eupolltrait_plant_identity_verified.json").read_text())["result"]["validation_annual"]
    replay=verify_parent(rows,flow,parent,False)
    ct=context_table(rows)
    baseline=panel(rows,mp,rows,ct)
    assert len(rows)==23633 and len(ct)==909
    assert abs(baseline["bee_genus_reference"]["expected"]-.127285)<1e-6
    assert abs(baseline["matched"]["estimate"]["difference"]-.09847112)<1e-7
    plants=set(rows.plant_a)|set(rows.plant_b)
    exact,filled,audit=combine_taxonomy(raw,w,plants)
    assert "fabaceae" in exact.values()
    out={"parent_replay":replay,"baseline":baseline,"taxonomy_audit":audit,"trait_pins":pins,"network_pins":npins,"wang_sha256":hashlib.sha256(data).hexdigest(),"panels":{}}
    print("BASELINE",json.dumps({"replay":replay,"taxonomy":audit}),flush=True)
    for mode, mapping in [("exact",exact),("genus_fill",filled)]:
        z={"family_counts":pd.Series(mapping).value_counts().to_dict(),
           "unknown_quartets":int(len(rows)-len(mask(rows,mapping,known=True))),"all_known":panel(mask(rows,mapping,known=True),mp,rows,ct),"deletions":{}}
        for f in sorted(set(mapping.values())-{UNKNOWN}):
            sub=mask(rows,mapping,f)
            z["deletions"][f]=panel(sub,mp,rows,ct)
            print(mode,f,len(sub),z["deletions"][f]["all"]["estimate"],flush=True)
        z["fabaceae_known_only"]=panel(mask(rows,mapping,"fabaceae",True),mp,rows,ct)
        # Full crossed residual and coherent permutation only on the central exact-name deletion.
        if mode=="exact":
            sub=mask(rows,mapping,"fabaceae")
            z["fabaceae_full_genus_reference"]={"summary":genus_summary(sub,mp),"permutation":permute(sub,design)}
        out["panels"][mode]=z
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item())+"\n")
    f=out["panels"]["exact"]["deletions"]["fabaceae"]
    print("FD_FABACEAE_EXCLUSION",json.dumps(f,allow_nan=False,default=lambda x:x.item()),flush=True)
if __name__=="__main__":main()
