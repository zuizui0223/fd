#!/usr/bin/env python3
import argparse,json,sys
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage132"))
from external_host_pool import load,digest,wcvp_regions,WCVP_SHA,direct_edges
sys.path.insert(0,str(BASE/"floral_macro_stage125"))
from global_portfolios import read,num,species
from exact_geographic_turnover import fixed_pairs
from fixed_geographic_backup_portfolio import range_counts,focal,summarize,self_test
def run(archive,wcvp,archives,out):
    prev=json.loads((BASE.parent/"results/20261203_regional_lineage_shock/geographic_turnover_verified_job_log.json").read_text())["result"]["panels"]["NHM_tube"]
    verified=json.loads((BASE.parent/"results/20261203_regional_lineage_shock/matched_geographic_backup_verified_job_log.json").read_text())["result"]
    e,t=load(archive);assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant));assert audit==verified["source_audit"]
    q=t[t.panel.eq("NHM_tube")];st=dict(zip(q.plant,q.state));ge={s:s.split()[0] for s in st}
    d=read(archives,14313209081);d["species"]=d.taxon.map(species);d=d.dropna(subset=["species"]).copy()
    assert not d.species.duplicated().any()
    d["lo"]=d["corolla tube min. length [cm]"].map(num);d["hi"]=d["corolla tube max. length [cm]"].map(num)
    d=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy();assert len(d)==11252
    cuts=np.unique(np.quantile(d.hi,[.25,.5,.75]));assert len(cuts)==3
    d["state_label"]=np.digitize(d.hi,cuts).astype(str)
    q0=q.merge(d[["species","state_label","hi"]],left_on="plant",right_on="species",suffixes=("_prior","_original"),validate="1:1")
    assert len(q0)==len(q) and q0.state_label_prior.astype(str).eq(q0.state_label_original).all()
    tr=dict(zip(d.species,(rankdata(d.hi,method="average")-.5)/len(d)))
    pools={r:z&set(st) for r,z in native.items() if len(z&set(st))>=20};assert len(pools)==prev["native_regions"]
    counts=range_counts(native)
    dd=direct_edges(e,st);regions=dd.groupby("plant").region.agg(frozenset).to_dict()
    ps,flow=fixed_pairs(pools);assert flow==prev["eligible_focal_donor_counts"]
    assert sum(map(len,ps.values()))==prev["primary_native"]["pairs"]
    selected={x:[y for y in ys if min(len(pools[x]-pools[y]),len(pools[y]-pools[x]))>=5] for x,ys in ps.items()}
    assert sum(map(len,selected.values()))==verified["primary_native"]["parent_pairs"]==3747
    rows=[];candidate=[];matched=[]
    for x,ys in selected.items():
        a=pools[x];b=[pools[y] for y in ys]
        z=focal(a,b,tr,ge,counts,x);rows.append((x,z))
        # Single fixed candidate filter excludes every scored region and
        # focal region. Unlike the prior pair-specific filter, it cannot
        # vary across the donor outcomes.
        exclusion={x,*ys}
        keep={s for s in a if regions.get(s,frozenset())-exclusion}
        if len(keep)<20:continue
        bb=[pool&keep for pool in b]
        w=focal(keep,bb,tr,ge,counts,x,full_donors=b)
        candidate.append((x,w))
        if w["v"] is not None:matched.append((x,z))
    result={"source_audit":audit,"original_state_replay":len(q0),"parent_pairs":3747,
        "primary_native":summarize(rows,30),"candidate_fixed_external_filter":summarize(candidate,30),
        "native_on_candidate_supported_focals":summarize(matched,30),
        "candidate_and_native_target_support_not_identical":True,
        "no_actual_loss_absence_or_function_claim":True}
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("AG_FIXED_GEOGRAPHIC_PORTFOLIO_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","wcvp","archives","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.wcvp,a.archives,a.out)
