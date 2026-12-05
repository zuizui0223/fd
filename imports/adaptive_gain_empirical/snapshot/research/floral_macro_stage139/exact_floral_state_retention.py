#!/usr/bin/env python3
"""Exact state-specific expected breadth in native and external host candidate pools."""
import argparse,json,sys
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage132"))
from external_host_pool import load,digest,wcvp_regions,WCVP_SHA,direct_edges
from exact_regional_state_retention import M,pool_metrics,summary,contrast,self_test
PARENT=BASE.parent/"results/20261203_regional_lineage_shock/verified_job_log.json"
def run(archive,wcvp,out):
    prev=json.loads(PARENT.read_text())["result"]
    e,t=load(archive);assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant));assert audit==prev["source_audit"]
    result={"source_audit":audit,"m":M,"marginal_loss":.5,"panels":{},"no_actual_local_availability_or_pollination_claim":True}
    for panel in ("NHM_tube","NHM_hue","author_shape","author_symmetry"):
        q=t[t.panel.eq(panel)];st=dict(zip(q.plant,q.state));genera={s:s.split()[0] for s in st}
        names=dict(zip(q.state,q.state_label.astype(str)));labels=sorted(names)
        d=direct_edges(e,st);by={k:g for k,g in d.groupby("region")}
        assert all(set(g.plant)<=native[r] for r,g in by.items())
        native_scores={};comparisons={m:[] for m in ("leave_region","leave_region_and_all_local_source_labels","recorded")}
        for r,n0 in sorted(native.items()):
            n=n0&set(st)
            if len(n)<M:continue
            nv=pool_metrics(n,st,genera,labels);native_scores[r]=nv
            local=by.get(r,d.iloc[:0]);other=d[d.region.ne(r)]
            for mode,c in [("leave_region",n&set(other.plant)),
                ("leave_region_and_all_local_source_labels",n&set(other[~other.source.isin(set(local.source))].plant)),
                ("recorded",set(local.plant))]:
                if len(c)<M or len({genera[s] for s in c})<5:continue
                comparisons[mode].append((nv,pool_metrics(c,st,genera,labels)))
        old=prev["panels"][panel]
        assert len(native_scores)==old["native_regions"]
        lab=[names[k] for k in labels];assert len(lab)==len(set(lab))
        res={"native_regions":len(native_scores),"states":len(lab),"comparisons":{}}
        if len(native_scores)>=30:res["native"]=summary(np.mean(list(native_scores.values()),axis=0),lab)
        for mode,rows in comparisons.items():
            assert len(rows)==old["comparisons"][mode]["regions"]
            a={"regions":len(rows),"status":"descriptive" if len(rows)>=30 else "insufficient_support"}
            if len(rows)>=30:
                x,y=np.array(rows).transpose(1,0,2,3);u=x.mean(0);v=y.mean(0)
                a.update(native=summary(u,lab),candidate=summary(v,lab),candidate_minus_native=contrast(u,v,lab))
                oldm=old["comparisons"][mode]
                for side in ("native","candidate"):
                    a[side]["exact_minus_previous_MC_absolute"]={k:a[side]["absolute"][k]-oldm[side]["means"][z] for k,z in [("initial","initial_states"),("independent","independent_retained_states"),("genus_shared","genus_retained_states")]}
            res["comparisons"][mode]=a
        result["panels"][panel]=res
        print("AG_EXACT_REGIONAL_STATE_RETENTION_PANEL",panel,json.dumps(res,allow_nan=False),flush=True)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("AG_EXACT_REGIONAL_STATE_RETENTION_DONE",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","wcvp","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.wcvp,a.out)
