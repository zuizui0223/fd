#!/usr/bin/env python3
"""Exact state-specific rarefied retention, original bee regional pool."""
import argparse,collections,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from exact_regional_state_retention import M,pool_metrics,summary,self_test
PARENT=Path(__file__).resolve().parents[1]/"results/20261203_regional_lineage_shock/verified_job_log.json"
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    prev=json.loads(PARENT.read_text())["result"]
    old=json.loads(LEDGER.read_text())["result"];data,receipt=acquire_needed()
    dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"] and len(itd)==1754
    families,genus,family_counts,sup=select(tax,itd,dist)
    assert sup==old["support"] and family_counts==old["family_support"]
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    ranks=(rankdata([itd[s] for s in names],method="average")-.5)/len(names)
    st=dict(zip(names,np.minimum((ranks*4).astype(int),3)))
    labels=list(range(4));groups=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=M:groups[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in groups.items() if len(ids)>=10}
    n=sum(map(len,active.values()))
    assert n==prev["eligible_cells"]==5068 and len(active)==prev["eligible_blocks"]==35
    v=[]
    for b,ids in sorted(active.items()):
        rows=[pool_metrics([s for s,yes in zip(names,pres[i]) if yes],st,genus,labels) for i in ids]
        v.append(np.mean(rows,axis=0))
    v=np.array(v);mean=v.mean(0)
    s=summary(mean,labels)
    old=prev["block_equal"]["means"]
    errs={k:s["absolute"][a]-old[b] for k,a,b in [("initial","initial","initial_states"),("independent","independent","independent_retained_states"),("genus","genus_shared","genus_retained_states")]}
    penalty=v[:,:,1]-v[:,:,3]
    out={"source_receipt":receipt,"trait_pins":pins,"eligible_cells":n,"eligible_blocks":len(v),
         "exact":s,"exact_minus_previous_MC_absolute":errs,
         "positive_blocks_by_state":{str(i):int((penalty[:,i]>1e-12).sum()) for i in labels},
         "block_equal_state_penalty":dict(zip(map(str,labels),map(float,penalty.mean(0)))),
         "all_loss_scenarios_marginal_p":.5,"no_actual_extinction_or_function_claim":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_EXACT_REGIONAL_STATE_RETENTION_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
