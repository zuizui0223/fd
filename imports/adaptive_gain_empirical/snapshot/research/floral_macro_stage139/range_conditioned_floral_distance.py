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
from exact_geographic_turnover import fixed_pairs,eligible
from continuous_exclusive_trait_distance import distance,summarize
from range_conditioned_trait_distance import range_groups,range_metrics,candidate_metrics,summarize as summarize_new,RKEYS,SKEYS,self_test
def run(archive,wcvp,archives,out):
    prev=json.loads((BASE.parent/"results/20261203_regional_lineage_shock/geographic_turnover_verified_job_log.json").read_text())["result"]["panels"]["NHM_tube"]
    e,t=load(archive);assert digest(wcvp)==WCVP_SHA
    native,audit=wcvp_regions(wcvp,set(t.plant))
    q=t[t.panel.eq("NHM_tube")];st=dict(zip(q.plant,q.state));ge={s:s.split()[0] for s in st}
    d=read(archives,14313209081);d["species"]=d.taxon.map(species);d=d.dropna(subset=["species"]).copy()
    assert not d.species.duplicated().any()
    d["lo"]=d["corolla tube min. length [cm]"].map(num);d["hi"]=d["corolla tube max. length [cm]"].map(num)
    d=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy();assert len(d)==11252
    cuts=np.unique(np.quantile(d.hi,[.25,.5,.75]));assert len(cuts)==3
    d["state_label"]=np.digitize(d.hi,cuts).astype(str)
    q0=q.merge(d[["species","state_label","hi"]],left_on="plant",right_on="species",suffixes=("_prior","_original"),validate="1:1")
    assert len(q0)==len(q) and q0.state_label_prior.astype(str).eq(q0.state_label_original).all()
    rr=(rankdata(d.hi,method="average")-.5)/len(d);tr=dict(zip(d.species,rr))
    pools={r:z&set(st) for r,z in native.items() if len(z&set(st))>=20};assert len(pools)==prev["native_regions"]
    gr=range_groups(native,ge)
    verified=json.loads((BASE.parent/"results/20261203_regional_lineage_shock/continuous_exclusive_distance_verified_job_log.json").read_text())["result"]
    dd=direct_edges(e,st);regions=dd.groupby("plant").region.agg(frozenset).to_dict()
    ps,flow=fixed_pairs(pools);assert flow==prev["eligible_focal_donor_counts"]
    assert sum(map(len,ps.values()))==prev["primary_native"]["pairs"]
    rows=[];candidate=[];matched=[];range_rows=[];range_candidate=[];range_matched=[];subset=[];candidate_support=0;excluded=0
    for x,ys in ps.items():
        for y in ys:
            aa,bb=pools[x],pools[y]
            ca={s for s in aa if regions.get(s,frozenset())-{x,y}}
            cb={s for s in bb if regions.get(s,frozenset())-{x,y}}
            ok=eligible(ca,cb);candidate_support+=int(ok)
            if min(len(aa-bb),len(bb-aa))<5:excluded+=1;continue
            v=distance(aa,bb,tr,ge);rows.append((x,y,v));rv=range_metrics(aa,bb,tr,ge,gr);range_rows.append((x,y,rv))
            if ok and min(len(ca-cb),len(cb-ca))>=5:
                candidate.append((x,y,distance(ca,cb,tr,ge)));matched.append((x,y,v))
                range_candidate.append((x,y,range_metrics(ca,cb,tr,ge,gr)));range_matched.append((x,y,rv))
                subset.append((x,y,candidate_metrics(aa,bb,ca,cb,tr,ge,gr)))
    assert candidate_support==prev["pair_excluded_candidate_sensitivity"]["pairs"]
    result={"source_audit":audit,"source_numeric_tube_species":len(d),"original_state_replay":len(q0),
        "parent_pairs":prev["primary_native"]["pairs"],"excluded_donor_exclusive_support":excluded,
        "primary_native":summarize(rows,30),"candidate":summarize(candidate,30),"matched_native":summarize(matched,30),
        "no_actual_rewiring_or_functional_equivalence":True}
    for k in ("primary_native","candidate","matched_native"):
        assert result[k]["pairs"]==verified[k]["pairs"] and abs(result[k]["means"]["genus_minus_observed"]-verified[k]["means"]["genus_minus_observed"])<1e-12
    result["range_native"]=summarize_new(range_rows,RKEYS,"genus_range_gain",30)
    result["range_candidate"]=summarize_new(range_candidate,RKEYS,"genus_range_gain",30)
    result["range_matched_native"]=summarize_new(range_matched,RKEYS,"genus_range_gain",30)
    result["candidate_subset_reference"]=summarize_new(subset,SKEYS,"genus_range_gain",30)
    out.parent.mkdir(parents=True,exist_ok=True);out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("AG_RANGE_CONDITIONED_DISTANCE_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","wcvp","archives","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.wcvp,a.archives,a.out)
