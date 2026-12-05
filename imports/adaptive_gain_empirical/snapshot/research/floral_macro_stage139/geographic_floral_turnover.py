#!/usr/bin/env python3
"""Observed native-range turnover, with pair-excluded external host candidates."""
import argparse,collections,json,sys
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage132"))
from external_host_pool import load,digest,wcvp_regions,WCVP_SHA,direct_edges
from exact_geographic_turnover import fixed_pairs,eligible,prepare,pair,summarize,self_test
PARENT=BASE.parent/"results/20261203_regional_lineage_shock/verified_job_log.json"
def run(archive,wcvp,out):
    prev=json.loads(PARENT.read_text())["result"];e,t=load(archive);assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant));assert audit==prev["source_audit"]
    result={"source_audit":audit,"panels":{},"not_actual_local_abundance_temporal_loss_or_pollination":True}
    for panel in ("NHM_tube","NHM_hue","author_shape","author_symmetry"):
        q=t[t.panel.eq(panel)];st=dict(zip(q.plant,q.state));ge={s:s.split()[0] for s in st}
        names=dict(zip(q.state,q.state_label.astype(str)));labels=sorted(names);lab=[names[k] for k in labels]
        pools={r:z&set(st) for r,z in native.items() if len(z&set(st))>=20}
        assert len(pools)==prev["panels"][panel]["native_regions"]
        d=direct_edges(e,st);regions=d.groupby("plant").region.agg(frozenset).to_dict()
        prep={r:prepare(z,st,ge) for r,z in pools.items()}
        ps,flow=fixed_pairs(pools);rows=[];candidate=[];matched=[]
        for x,ys in ps.items():
            for y in ys:
                a,b=pools[x],pools[y]
                v=pair(a,b,st,ge,labels,prep[x],prep[y]);rows.append((x,y,v))
                # Candidate species must have documented direct associations
                # in a third region; neither focal nor donor records qualify.
                exclude={x,y}
                ca={s for s in a if regions.get(s,frozenset())-exclude}
                cb={s for s in b if regions.get(s,frozenset())-exclude}
                if eligible(ca,cb):
                    candidate.append((x,y,pair(ca,cb,st,ge,labels)));matched.append((x,y,v))
        result["panels"][panel]={"native_regions":len(pools),"eligible_focal_donor_counts":flow,
            "primary_native":summarize(rows,lab,30),
            "pair_excluded_candidate_sensitivity":summarize(candidate,lab,30),
            "native_on_same_candidate_supported_pairs":summarize(matched,lab,30)}
        print("AG_GEOGRAPHIC_TURNOVER_PANEL",panel,json.dumps(result["panels"][panel],allow_nan=False),flush=True)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("AG_GEOGRAPHIC_TURNOVER_DONE",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","wcvp","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.wcvp,a.out)
