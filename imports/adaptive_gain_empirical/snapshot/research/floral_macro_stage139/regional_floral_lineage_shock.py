#!/usr/bin/env python3
"""Regional native floral and externally documented host-candidate pools."""
import argparse,json,sys
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage132"))
from external_host_pool import load,digest,wcvp_regions,WCVP_SHA,direct_edges
from regional_lineage_shock_core import M,REPS,P,sample_pool,describe,self_test
def run(archive,wcvp,out):
    e,t=load(archive);assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant))
    result={"source_audit":audit,"m":M,"reps":REPS,"p":P,
        "no_actual_local_availability_or_pollination_claim":True,"panels":{}}
    for panel in ("NHM_tube","NHM_hue","author_shape","author_symmetry"):
        q=t[t.panel.eq(panel)];st=dict(zip(q.plant,q.state));genera={s:s.split()[0] for s in st}
        d=direct_edges(e,st);by={k:g for k,g in d.groupby("region")}
        assert all(set(g.plant)<=native[r] for r,g in by.items())
        native_scores={};comparisons={m:[] for m in ("leave_region","leave_region_and_all_local_source_labels","recorded")}
        for r,n0 in sorted(native.items()):
            n=n0&set(st)
            if len(n)<M:continue
            nv=sample_pool(n,st,genera,f"{panel}:{r}:native")
            native_scores[r]=nv
            local=by.get(r,d.iloc[:0]);other=d[d.region.ne(r)]
            for mode,c in [("leave_region",n&set(other.plant)),
                ("leave_region_and_all_local_source_labels",n&set(other[~other.source.isin(set(local.source))].plant)),
                ("recorded",set(local.plant))]:
                if len(c)<M or len({genera[s] for s in c})<5:continue
                cv=sample_pool(c,st,genera,f"{panel}:{r}:{mode}")
                comparisons[mode].append((nv,cv))
        res={"native_regions":len(native_scores),"states":int(q.state.nunique()),"comparisons":{}}
        if len(native_scores)>=30:res["native"]=describe(np.mean(list(native_scores.values()),axis=0))
        for mode,rows in comparisons.items():
            a={"regions":len(rows),"status":"descriptive" if len(rows)>=30 else "insufficient_support"}
            if len(rows)>=30:
                x,y=np.array(rows).transpose(1,0,2,3);v=y-x
                a.update(native=describe(x.mean(0)),candidate=describe(y.mean(0)),candidate_minus_native=describe(v.mean(0)),
                         positive_regions=int((v[:,0,7]>1e-12).sum()))
            res["comparisons"][mode]=a
        result["panels"][panel]=res
        print("AG_REGIONAL_LINEAGE_SHOCK_PANEL",panel,json.dumps(res,allow_nan=False),flush=True)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("AG_REGIONAL_LINEAGE_SHOCK_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","wcvp","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.wcvp,a.out)
