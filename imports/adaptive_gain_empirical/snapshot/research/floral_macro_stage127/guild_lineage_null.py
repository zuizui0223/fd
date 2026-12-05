#!/usr/bin/env python3
"""Source-species-preserving trait-label null for Stage126 guild contrast.
Exploratory, conditional on recorded incidence, not an evolutionary null
or proof of resource selection. Preserve the exact eligible network pairs.
"""
import argparse,itertools,json,sys
from collections import defaultdict
from pathlib import Path
import numpy as np
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage126"))
from cross_network_turnover import prepare,networks,geo_dist,exclusive_pools,hosts_supported

def pairs(nets,genus_disjoint):
    out=[]
    for h,j in itertools.combinations(nets,2):
        if h["source"]==j["source"] or geo_dist(h,j)<500:continue
        p,v=exclusive_pools(h["pool"],j["pool"],genus_disjoint)
        if min(len(p),len(v))<10:continue
        a,b,c,d=h["ha"]&p,h["hb"]&p,j["ha"]&v,j["hb"]&v
        if not all(hosts_supported(x) for x in (a,b,c,d)):continue
        out.append((tuple(sorted([h["source"],j["source"]])),a,b,c,d))
    return out

def matrices(p,st):
    species=sorted(set().union(*(a|b|c|d for _,a,b,c,d in p)))
    ix={x:i for i,x in enumerate(species)}
    bins=np.array([st[x] for x in species])
    A=np.zeros((len(p),len(species)));B=A.copy();n=defaultdict(int)
    for i,(key,a,b,c,d) in enumerate(p):
        n[key]+=1
        for m,v,w in [(A,a,b),(B,c,d)]:
            m[i,[ix[x] for x in v]]+=1/len(v)
            m[i,[ix[x] for x in w]]-=1/len(w)
    wt=np.array([1/(len(n)*n[key]) for key,*_ in p])
    if not np.allclose(A.sum(axis=1),0) or not np.allclose(B.sum(axis=1),0) or not np.isclose(wt.sum(),1):
        raise ValueError("guild contrast weight identity failed")
    return species,bins,A,B,wt,len(n)

def score(b,A,B,wt,k=4):
    I=np.eye(k)
    # The common local reference pool cancels algebraically in the
    # original same-vs-cross guild dot-product difference.
    return float(.5*np.sum(wt[:,None]*(A@I[b])*(B@I[b])))

def nulls(p,st,nets,reps=1999):
    sp,bins,A,B,wt,n=matrices(p,st)
    obs=score(bins,A,B,wt)
    out={"pairs":len(p),"source_pairs":n,"plant_species":len(sp),"observed":obs,"nulls":{}}
    occ={s:sum(s in g["pool"] for g in nets) for s in sp}
    for mode in ["all","genus","genus_frequency"]:
        groups=defaultdict(list)
        for i,s in enumerate(sp):
            key="all" if mode=="all" else s.split()[0] if mode=="genus" else (s.split()[0],int(np.digitize(occ[s],[2,5,10])))
            groups[key].append(i)
        movable=[v for v in groups.values() if len(set(bins[v]))>1]
        rng=np.random.default_rng(20261130);sims=[]
        for _ in range(reps):
            z=bins.copy()
            for v in movable:z[v]=rng.permutation(bins[v])
            sims.append(score(z,A,B,wt))
        a=np.array(sims)
        out["nulls"][mode]={"strata":len(groups),"movable_species":sum(map(len,movable)),
            "mixed_strata":len(movable),"null_mean":float(a.mean()),
            "q95":np.quantile(a,[.025,.975]).tolist(),
            "upper_tail":float((1+np.sum(a>=obs-1e-12))/(reps+1)),
            "centered_two_sided":float((1+np.sum(abs(a-a.mean())>=abs(obs-a.mean())-1e-12))/(reps+1))}
    return out

def run(root):
    q,receipt=prepare(root);nets,k=networks(q,"tube")
    if k!=4 or len(nets)!=64:raise ValueError("original Stage126 network scope drift")
    st={}
    for net in nets:
        for sp,v in net["states"].items():
            if sp in st and st[sp]!=v:raise ValueError("species trait identity drift")
            st[sp]=v
    out={}
    for gd in [False,True]:
        p=pairs(nets,gd)
        if len(p)!=(86 if gd else 216):raise ValueError("Stage126 fixed pair cohort drift")
        r=nulls(p,st,nets)
        if not np.isclose(r["observed"],.0288089165598566 if gd else .0256960673939867,atol=1e-12,rtol=0):
            raise ValueError("exact Stage126 contrast replay failed")
        out["genus_disjoint" if gd else "species_disjoint"]=r
    return {"source_receipt":receipt,"results":out,"reps":1999,"seed":20261130,
            "fixed_species_occurrence_and_guild_record_incidence":True,
            "within_genus_label_exchangeability_is_assumed":True,
            "no_independent_source_pair_significance_or_causal_claim":True,
            "no_geographic_holdout_outcomes":True}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    d=run(a.archives);a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE127_GUILD_LINEAGE_NULL",json.dumps(d,sort_keys=True,allow_nan=False))
