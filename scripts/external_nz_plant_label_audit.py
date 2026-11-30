#!/usr/bin/env python3
"""Outcome-blind audit of NZ plant labels and exact support; no reproductive model."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unicodedata

import pandas as pd

from external_nz_zenodo_intake import fetch, FILES, schema
from external_nz_zenodo_seed_run import PINS, HEADERS, ROWS, VIS_MAP, SEED_MAP, support_census
from external_nz_seed_alignment import read_mapped, VIS_FIELDS, SEED_FIELDS, clean


def normalized_label(s):
    return " ".join(unicodedata.normalize("NFC", s).split()).casefold()


def labels(frame):
    result={}
    for label,g in frame.groupby("plant",sort=True):
        result[label]={"rows":len(g),"patches":int(g.patch.nunique()),
                       "normalized_label":normalized_label(label)}
    return result


def audit(v,s):
    vv,ss=labels(v),labels(s)
    vg={};sg={}
    for name in vv:vg.setdefault(normalized_label(name),[]).append(name)
    for name in ss:sg.setdefault(normalized_label(name),[]).append(name)
    unmatched_s=sorted(set(ss)-set(vv));unmatched_v=sorted(set(vv)-set(ss))
    normalized_candidates=[]
    for key in sorted(vg.keys()&sg.keys()):
        if len(vg[key])==len(sg[key])==1 and vg[key]!=sg[key]:
            normalized_candidates.append({"seed_label":sg[key][0],"visit_label":vg[key][0]})
    support_by_label={}
    eligible=set()
    for (p,f),g in v.groupby(["patch","plant"]):
        q=g.dropna(subset=["logitd"])
        if len(q)>=5 and q.taxon.nunique()>=2 and len(q)/len(g)>=.8:
            eligible.add((p,f))
    for f in sorted(vv):
        local={p for p,k in eligible if k==f}
        seed=set(s.loc[s.plant.eq(f),"patch"])
        support_by_label[f]={"local_eligible_patches":len(local),
                             "reference_eligible_patches":len(local) if len(local)>=4 else 0,
                             "exact_seed_matched_eligible_patches":len(local&seed) if len(local)>=4 else 0}
    return {"visit_plant_labels":vv,"seed_plant_labels":ss,"exact_overlap":sorted(vv.keys()&ss.keys()),
            "unmatched_seed_labels":unmatched_s,"unmatched_visit_labels":unmatched_v,
            "one_to_one_whitespace_case_candidates":normalized_candidates,
            "normalization_collisions":{"visits":{k:x for k,x in vg.items() if len(x)>1},
                                        "seeds":{k:x for k,x in sg.items() if len(x)>1}},
            "support_by_visit_plant_label":support_by_label,
            "scope":"Outcome-blind label and sample support audit only. No seed value comparisons, inferred synonym matching or biological model."}


def self_test():
    v=pd.DataFrame([("1","Genus species","F","G","a","1"),
                    ("1","Other species","F","G","b","1")],columns=VIS_FIELDS)
    s=pd.DataFrame([("1","genus  species","1","0"),
                    ("1","Other species","1","0")],columns=SEED_FIELDS)
    v,s,_=clean(v,s)
    z=audit(v,s)
    assert z["exact_overlap"]==["Other species"]
    assert z["one_to_one_whitespace_case_candidates"]==[{"seed_label":"genus  species","visit_label":"Genus species"}]
    print("FD_NZ_LABEL_AUDIT_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    with TemporaryDirectory() as td:
        w=Path(td);receipts={}
        for f in FILES:
            blob,rec=fetch(f)
            assert rec["sha256"]==PINS[f]
            if f in HEADERS:
                st=schema(blob);assert st["columns"]==HEADERS[f] and st["rows"]==ROWS[f]
            (w/f).write_bytes(blob);receipts[f]=rec
        v,_=read_mapped(w/"Data_S1.csv",VIS_MAP,VIS_FIELDS)
        s,_=read_mapped(w/"Data_S2.csv",SEED_MAP,SEED_FIELDS)
        v,s,intake=clean(v,s)
        support=support_census(v,s)
        assert support["matched_cells"]==26 and support["matched_plants"]==2
        out={"source_receipts":receipts,"intake":intake,"original_support":support,**audit(v,s)}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_NZ_LABEL_AUDIT_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
