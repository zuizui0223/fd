#!/usr/bin/env python3
import argparse,collections,json,time,urllib.error
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from exact_geographic_turnover import fixed_pairs
from pair_marginal_covariance import range_counts,focal,summarize,self_test
ROOT=Path(__file__).resolve().parents[1]
def load_pinned_with_retry():
    for k in range(3):
        try:return load_traits()
        except urllib.error.URLError as e:
            if isinstance(e,urllib.error.HTTPError) and e.code not in (429,500,502,503,504):raise
            if k==2:raise
            print("Transient pinned-source error",str(e),flush=True);time.sleep(5*(k+1))
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    prev=json.loads((ROOT/"results/20261203_regional_lineage_shock/geographic_turnover_verified_job_log.json").read_text())["result"]
    verified=json.loads((ROOT/"results/20261203_regional_lineage_shock/matched_geographic_backup_verified_job_log.json").read_text())["result"]
    old=json.loads(LEDGER.read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_pinned_with_retry();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]
    families,genus,family_counts,sup=select(tax,itd,dist)
    assert sup==old["support"] and family_counts==old["family_support"]
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    t=dict(zip(names,(rankdata([itd[s] for s in names],method="average")-.5)/len(names)))
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    pools={b:{s for s,yes in zip(names,pres[ids].any(0)) if yes} for b,ids in active.items()}
    counts=range_counts(pools)
    ps,flow=fixed_pairs(pools,lambda x,y:max(abs(x[0]-y[0]),abs(x[1]-y[1]))>1)
    assert flow==prev["eligible_donor_counts"] and sum(map(len,ps.values()))==420
    selected={x:[y for y in ys if min(len(pools[x]-pools[y]),len(pools[y]-pools[x]))>=5] for x,ys in ps.items()}
    assert sum(map(len,selected.values()))==verified["primary"]["parent_pairs"]==415
    rows=[]
    for x,ys in selected.items():
        rows.append((x,focal(pools[x],[pools[y] for y in ys],t,genus,counts,x)))
    out={"source_receipt":receipt,"trait_pins":pins,"parent_pairs":415,"primary":summarize(rows,12),
        "fixed_donor_sets":True,"no_actual_loss_absence_or_function_claim":True}
    parent=json.loads((ROOT/"results/20261203_regional_lineage_shock/fixed_geographic_portfolio_verified_job_log.json").read_text())["result"]["primary"]
    z=out["primary"]["exact_decomposition"]
    assert z["focal_units"]==parent["focal_units"] and z["retained_targets"]==parent["retained_matched_targets"]
    for k in ("mixed_minus_same","marginal_component","joint_nonrecording_component"):
        assert abs(z["means"][k]-parent["means"][k])<1e-12
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_PAIR_COVARIANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
