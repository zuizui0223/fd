#!/usr/bin/env python3
"""Observed geographic identity turnover among original bee regional blocks."""
import argparse,collections,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from exact_geographic_turnover import fixed_pairs,prepare,pair,summarize,self_test
ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/"results/20261203_regional_lineage_shock/verified_job_log.json"
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    prev=json.loads(PARENT.read_text())["result"];old=json.loads(LEDGER.read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"] and len(itd)==1754
    families,genus,family_counts,sup=select(tax,itd,dist)
    assert sup==old["support"] and family_counts==old["family_support"]
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    ranks=(rankdata([itd[s] for s in names],method="average")-.5)/len(names)
    st=dict(zip(names,np.minimum((ranks*4).astype(int),3)));labels=list(range(4))
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==prev["eligible_blocks"]==35 and sum(map(len,active.values()))==5068
    pools={b:{s for s,yes in zip(names,pres[ids].any(0)) if yes} for b,ids in active.items()}
    climate={b:float(temp[ids].mean()) for b,ids in active.items()}
    ps,flow=fixed_pairs(pools,lambda x,y:max(abs(x[0]-y[0]),abs(x[1]-y[1]))>1)
    prep={b:prepare(z,st,genus) for b,z in pools.items()}
    rows=[];warm=collections.defaultdict(list);cool=collections.defaultdict(list)
    for x,ys in ps.items():
        for y in ys:
            v=pair(pools[x],pools[y],st,genus,labels,prep[x],prep[y]);rows.append((x,y,v))
            d=climate[y]-climate[x];o=len(pools[x]&pools[y])/len(pools[x]);k=int(o>=.5)
            if d>=2:warm[x,k].append(v)
            if d<=-2:cool[x,k].append(v)
    # Predeclared matched focal × overlap band climate contrast.
    shared=set(warm)&set(cool);co=collections.defaultdict(list)
    for x,k in sorted(shared):
        co[x].append(np.mean(warm[x,k],axis=0)-np.mean(cool[x,k],axis=0))
    c={"focal_blocks":len(co),"matched_focal_overlap_strata":len(shared),"status":"insufficient_support"}
    if len(co)>=10:
        z=np.array([np.mean(co[x],axis=0) for x in sorted(co)]).mean(0).sum(0)
        c.update(status="descriptive",warm_minus_cool_shared_retention_residual=float(z[1]-z[3]),
            warm_minus_cool_total_shared=float(z[1]),warm_minus_cool_donor_exclusive_addition=float(z[6]))
    out={"source_receipt":receipt,"trait_pins":pins,"original_cells":5068,"original_blocks":35,
         "eligible_donor_counts":flow,"primary":summarize(rows,labels,12),"warm_cool_sensitivity":c,
         "not_actual_temporal_loss_or_causal_climate_response":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_GEOGRAPHIC_TURNOVER_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
