#!/usr/bin/env python3
"""Regional documented bee species pools: not visitation rosters."""
import argparse,collections,json
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from external_macro_grid_genus_climate import grid_inputs,LEDGER,acquire_needed,distributions,load_traits,corrected_traits,select
from regional_lineage_shock_core import M,REPS,P,KEYS,sample_pool,describe,self_test
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"];data,receipt=acquire_needed()
    dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"] and len(itd)==1754
    families,genus,family_counts,sup=select(tax,itd,dist)
    assert sup==old["support"] and family_counts==old["family_support"]
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    ranks=(rankdata([itd[s] for s in names],method="average")-.5)/len(names)
    st=dict(zip(names,np.minimum((ranks*4).astype(int),3)))
    groups=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=M:groups[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in groups.items() if len(ids)>=10}
    n=sum(map(len,active.values()))
    out={"source_receipt":receipt,"trait_pins":pins,"support":sup,"m":M,"reps":REPS,"p":P,
         "eligible_cells":n,"eligible_blocks":len(active),"states":4,"no_climate_response_or_local_function":True}
    if n>=300 and len(active)>=12:
        v=[];genera=set();species=set()
        for b,ids in sorted(active.items()):
            rows=[]
            for i in ids:
                pool=[s for s,yes in zip(names,pres[i]) if yes]
                species.update(pool);genera.update(genus[s] for s in pool)
                rows.append(sample_pool(pool,st,genus,f"bee:{i}"))
            v.append(np.mean(rows,axis=0))
        v=np.array(v);out.update(status="descriptive",covered_species=len(species),covered_genera=len(genera),
             block_equal=describe(v.mean(0)),positive_blocks=int((v[:,0,7]>1e-12).sum()),
             leave_block_range=[float(x) for x in (np.min((v[:,0,7].sum()-v[:,0,7])/(len(v)-1)),np.max((v[:,0,7].sum()-v[:,0,7])/(len(v)-1)))])
    else:out["status"]="insufficient_support"
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_REGIONAL_LINEAGE_SHOCK_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
