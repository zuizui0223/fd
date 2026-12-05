#!/usr/bin/env python3
import argparse,collections,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from exact_geographic_turnover import fixed_pairs
from continuous_exclusive_trait_distance import distance,summarize
from range_conditioned_trait_distance import range_groups,range_metrics,candidate_metrics,summarize as summarize_new,RKEYS,SKEYS,self_test
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    prev=json.loads((ROOT/"results/20261203_regional_lineage_shock/geographic_turnover_verified_job_log.json").read_text())["result"]
    old=json.loads(LEDGER.read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]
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
    gr=range_groups(pools,genus)
    verified=json.loads((ROOT/"results/20261203_regional_lineage_shock/continuous_exclusive_distance_verified_job_log.json").read_text())["result"]
    climate={b:float(temp[ids].mean()) for b,ids in active.items()}
    ps,flow=fixed_pairs(pools,lambda x,y:max(abs(x[0]-y[0]),abs(x[1]-y[1]))>1)
    assert flow==prev["eligible_donor_counts"] and sum(map(len,ps.values()))==420
    rows=[];range_rows=[];warm=collections.defaultdict(list);cool=collections.defaultdict(list);dropped=0
    for x,ys in ps.items():
        for y in ys:
            aa,bb=pools[x],pools[y]
            if min(len(aa-bb),len(bb-aa))<5:dropped+=1;continue
            v=distance(aa,bb,t,genus);rows.append((x,y,v));range_rows.append((x,y,range_metrics(aa,bb,t,genus,gr)))
            k=int(len(aa&bb)/len(aa)>=.5);d=climate[y]-climate[x]
            if d>=2:warm[x,k].append(v)
            if d<=-2:cool[x,k].append(v)
    both=set(warm)&set(cool);co=collections.defaultdict(list)
    for x,k in sorted(both):co[x].append(np.mean(warm[x,k],axis=0)-np.mean(cool[x,k],axis=0))
    c={"focal_blocks":len(co),"matched_strata":len(both),"status":"insufficient_support"}
    if len(co)>=10:
        z=np.array([np.mean(v,axis=0) for v in co.values()]).mean(0)
        c.update(status="descriptive",warm_minus_cool_distance=float(z[0]),warm_minus_cool_genus_gain=float(z[4]))
    out={"source_receipt":receipt,"trait_pins":pins,"parent_pairs":420,"excluded_donor_exclusive_support":dropped,
        "primary":summarize(rows,12),"warm_cool_sensitivity":c,"not_actual_temporal_replacement":True}
    assert out["primary"]["pairs"]==verified["primary"]["pairs"]
    assert abs(out["primary"]["means"]["genus_minus_observed"]-verified["primary"]["means"]["genus_minus_observed"])<1e-12
    out["range_conditioned"]=summarize_new(range_rows,RKEYS,"genus_range_gain",12)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_RANGE_CONDITIONED_DISTANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
