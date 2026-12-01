#!/usr/bin/env python3
"""Pinned public NZ publisher data runner for the frozen seed-alignment case study."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from external_nz_zenodo_intake import fetch, schema, FILES
from external_nz_seed_alignment import (VIS_FIELDS, SEED_FIELDS, read_mapped,
                                       clean, build_cells, analyze, self_test as alignment_test)

PINS = {
    "Data_S1.csv":"733b1f151e9f1dfef90669f97cdacfd4a8b45f2619d19cdf26393e725ac7c087",
    "Data_S2.csv":"3e0832a52d935cc0ce8021950f2c5e657051164266271017e38feb259fdb5658",
    "README.md":"af1cea6144c51d576e1e9cc2fd75fb63394f900d5b77c0c5a4563e2edf8562df",
}
VIS_MAP = {"patch":"Patch","plant":"Plant","family":"Family","genus":"Genus","species":"Species","itd":"ITD"}
SEED_MAP = {"patch":"patch","plant":"plant","individual":"plant.number","seeds":"seeds"}
HEADERS = {"Data_S1.csv":["Patch","Plant","ITD","Family","Genus","Species"],
           "Data_S2.csv":["patch","plant","plant.number","seeds"]}
ROWS = {"Data_S1.csv":1470,"Data_S2.csv":3430}


def cell_keys(frame):
    return set(frame[["patch","plant"]].itertuples(index=False,name=None))


def support_census(v,s):
    visit_keys=cell_keys(v);seed_keys=cell_keys(s)
    eligible=set()
    losses={"fewer_than_five_itd":0,"fewer_than_two_taxa":0,"coverage_below_80pct":0}
    for key,g in v.groupby(["patch","plant"]):
        q=g.dropna(subset=["logitd"])
        # Mutually exclusive sequential attrition, same thresholds as original.
        if len(q)<5:losses["fewer_than_five_itd"]+=1
        elif q.taxon.nunique()<2:losses["fewer_than_two_taxa"]+=1
        elif len(q)/len(g)<.8:losses["coverage_below_80pct"]+=1
        else:eligible.add(key)
    peer_eligible={(p,f) for p,f in eligible if sum(x[1]==f for x in eligible)>=4}
    matched=peer_eligible & seed_keys
    cells=build_cells(v,s)
    assert matched==cell_keys(cells)
    flower_counts=s.groupby(["patch","plant","individual"]).size()
    taxon_counts=v.groupby("taxon").size()
    return {"visit_cells":len(visit_keys),"seed_cells":len(seed_keys),
            "exact_join_cells":len(visit_keys&seed_keys),
            "seed_plant_labels_present_in_visits":len(set(s.plant)&set(v.plant)),
            "seed_patch_labels_present_in_visits":len(set(s.patch)&set(v.patch)),
            "visit_cells_passing_local_support":len(eligible),
            "local_support_attrition":losses,
            "cells_passing_other_patch_reference":len(peer_eligible),
            "matched_cells":len(matched),"matched_plants":int(cells.plant.nunique()),
            "matched_patches":int(cells.patch.nunique()),
            "seed_individuals":len(flower_counts),
            "flower_records_per_individual_histogram":{str(k):int(n) for k,n in flower_counts.value_counts().sort_index().items()},
            "seed_zero_records":int(s.seeds.eq(0).sum()),
            "composite_visitor_labels":len(taxon_counts),
            "valid_itd_range_mm":[float(v.itd.loc[v.logitd.notna()].min()),float(v.itd.loc[v.logitd.notna()].max())] if v.logitd.notna().any() else None,
            "reference_patches_range":[int(cells.reference_patches.min()),int(cells.reference_patches.max())] if len(cells) else None}


def self_test():
    alignment_test()
    v=pd.DataFrame([(str(p),"A","F","G",str(i%2),"1") for p in range(4) for i in range(5)],columns=VIS_FIELDS)
    s=pd.DataFrame([(str(p),"A","1","0") for p in range(4) for i in range(5)],columns=SEED_FIELDS)
    v,s,_=clean(v,s)
    out=support_census(v,s)
    assert out["matched_cells"]==4 and out["flower_records_per_individual_histogram"]=={"5":4}
    assert out["seed_zero_records"]==20 and out["reference_patches_range"]==[3,3]
    assert support_census(v.loc[v.patch.ne("0")],s)["matched_cells"]==0
    print("FD_NZ_ZENODO_SEED_SELF_TEST_PASS",flush=True)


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
        v,vr=read_mapped(w/"Data_S1.csv",VIS_MAP,VIS_FIELDS)
        s,sr=read_mapped(w/"Data_S2.csv",SEED_MAP,SEED_FIELDS)
        v,s,intake=clean(v,s)
        support=support_census(v,s)
        print("FD_NZ_ZENODO_SEED_SUPPORT",json.dumps({"clean":intake,"support":support},allow_nan=False),flush=True)
        result={"source_doi":"10.5281/zenodo.7618753","related_dryad":"10.5061/dryad.5qfttdz9q",
                "source_receipts":receipts,"input_receipts":{"interactions":vr,"seeds":sr},
                "intake":intake,"support_census":support,**analyze(v,s)}
        assert result["primary_descriptive"]["cells"]==support["matched_cells"]
        a.out.parent.mkdir(parents=True,exist_ok=True)
        a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        print("FD_NZ_ZENODO_SEED_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
