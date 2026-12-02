#!/usr/bin/env python3
"""Exact reciprocal ordinal-state retention under hypothetical genus shocks.
Uses only the pinned external carrier of FD PR101/102. No fitness inference.
"""
import argparse,collections,itertools,json,math,tempfile
from functools import lru_cache
from pathlib import Path
import numpy as np
import pandas as pd
from external_bidirectional_morphology_bridge import (
    load_traits,corrected_traits,scope,components,prepare_network,BASE,SOURCES,PLANT,download,
    name,tube_traits,build_sites,pair_weights,SIDES)
from external_bidirectional_common_rank_null import rank_bins,collect
SEED=20261203
P=.5
NAMES=("initial_J","independent_surviving_J","genus_surviving_J","placement_reference_J",
       "independent_fraction","genus_fraction","placement_reference_fraction",
       "placement_excess_loss_fraction","genus_vs_independent_loss_fraction",
       "independent_no_partner","genus_no_partner",
       "genus_nonempty_conditional_J","placement_nonempty_conditional_J")
@lru_cache(maxsize=None)
def placement_loss(sizes,n,p=P):
    """E[p^H] for n class members uniformly assigned to k slots in genus groups.
    H counts occupied genus groups; polynomial coefficient / choose(k,n).
    """
    k=sum(sizes)
    assert 1<=n<=k and 0<p<1
    a=[1.]+[0.]*n
    for g in sizes:
        b=[0.]*(n+1)
        for i,v in enumerate(a):
            if not v:continue
            for j in range(min(g,n-i)+1):
                b[i+j]+=v*math.comb(g,j)*(p if j else 1.)
        a=b
    return a[n]/math.comb(k,n)
def roster(partners,labels,p=P):
    seq=sorted(partners);k=len(seq)
    c=collections.Counter(labels[s] for s in seq);J=len(c)
    if k<3 or J<2:return None
    gen=collections.Counter(s.split()[0] for s in seq)
    sizes=tuple(sorted(gen.values()))
    h={b:len({s.split()[0] for s in seq if labels[s]==b}) for b in c}
    i=sum(1-p**n for n in c.values());g=sum(1-p**v for v in h.values())
    r=sum(1-placement_loss(sizes,n,p) for n in c.values())
    a=p**k;b=p**len(sizes)
    vals=np.array([J,i,g,r,i/J,g/J,r/J,(r-g)/J,(i-g)/J,a,b,g/(1-b),r/(1-b)])
    assert g<=i+1e-10 and r<=i+1e-10 and np.isfinite(vals).all()
    return (k,J,sizes,tuple(sorted(c.values()))),vals
def aggregate(sites,labels,mp,strict=False):
    rows=[];focal=[set(),set()];allstrata=0
    for (study,year),ss in sites.items():
        for site,rs in ss.items():
            groups=[]
            for side in range(2):
                d=collections.defaultdict(list)
                for s,z in rs[side].items():
                    x=roster(z,labels[side])
                    if x is None:continue
                    key,v=x
                    d[key if strict else key[:2]].append((s,v))
                groups.append(d)
            common=sorted(set(groups[0])&set(groups[1]))
            if not common:continue
            val=[]
            for key in common:
                val.append([np.mean([v for s,v in groups[i][key]],axis=0) for i in range(2)])
                for i in range(2):focal[i].update(s for s,v in groups[i][key])
            allstrata+=len(common)
            rows.append(dict(study=study,year=year,v=np.mean(val,axis=0)))
    cs=sorted({mp[z["study"]] for z in rows})
    out={"matched_sites":len(rows),"matched_site_strata":allstrata,
         "components":len(cs),"studies":len({z["study"] for z in rows}),
         "focal_species":[len(s) for s in focal],
         "focal_genera":[len({x.split()[0] for x in s}) for s in focal]}
    gate=(len(rows)>=30 and len(cs)>=10 and min(out["focal_species"])>=50 and min(out["focal_genera"])>=20)
    out["status"]="estimated_exploratory" if gate else "insufficient_support"
    if not gate:return out
    w=pair_weights(rows);v=np.array([z["v"] for z in rows]);avg=np.einsum("i,ijk->jk",w,v)
    out["directions"]={s:dict(zip(NAMES,map(float,avg[i]))) for i,s in enumerate(SIDES)}
    j=NAMES.index("placement_excess_loss_fraction")
    delta=v[:,0,j]-v[:,1,j];out["primary_paired_difference"]=float(w@delta)
    ga=np.array([mp[z["study"]] for z in rows])
    cw=np.array([w[ga==c].sum() for c in cs]);cv=np.array([w[ga==c]@delta[ga==c] for c in cs])
    rng=np.random.default_rng(SEED)
    n=rng.multinomial(len(cs),np.repeat(1/len(cs),len(cs)),size=9999)
    sim=(n@cv)/(n@cw)
    out["fixed_component_resampling_95"]=np.quantile(sim,[.025,.975]).tolist()
    loo=(cv.sum()-cv)/(cw.sum()-cw)
    out["leave_component_range"]=[float(loo.min()),float(loo.max())]
    return out
def self_test():
    # Exhaustive subset assignment for every n in several small partitions.
    for sizes in [(2,2),(1,2,3),(1,1,1,1),(5,)]:
        g=[j for j,n in enumerate(sizes) for _ in range(n)]
        for n in range(1,len(g)+1):
            e=np.mean([P**len({g[j] for j in s}) for s in itertools.combinations(range(len(g)),n)])
            assert np.isclose(placement_loss(sizes,n),e,atol=1e-12)
    x=["a one","a two","b one","b two"]
    _,cluster=roster(x,dict(zip(x,[0,0,1,1])))
    _,spread=roster(x,dict(zip(x,[0,1,0,1])))
    j=NAMES.index("placement_excess_loss_fraction")
    assert np.isclose(cluster[j],1/6) and np.isclose(spread[j],-1/12)
    assert np.isclose(cluster[NAMES.index("genus_no_partner")],.25)
    assert roster(x,dict.fromkeys(x,0)) is None
    print("RECIPROCAL_LINEAGE_SHOCK_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp);tube,audit=tube_traits(w)
        npins={f:download(BASE+f,w/f,sha,5_000_000,blob) for f,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,_=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    fam=tax.set_index("name").family.to_dict()
    q=val[val.group.eq("bee")&val.name.isin(itd)&val.name.map(fam).eq(val.family)].copy()
    assert len(q)==438950 and q.name.nunique()==501
    q["plant_name"]=q[PLANT].map(name)
    bad=set(q.groupby("plant_name")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q[q.plant_name.isin(tube)&~q.plant_name.isin(bad)].copy()
    assert (len(q),q.plant_name.nunique(),q.name.nunique())==(392462,225,356)
    rec,idx=collect(q,tube,itd,fam);assert len(rec)==555
    assert [sum(len(z["quartets"][i]) for z in rec) for i in range(2)]==[3565,8620]
    sites=build_sites(q);assert sum(map(len,sites.values()))==340
    out={"source_pins":pins,"network_pins":npins,"tube_source":audit,
         "original_PR101_carrier_replayed":True,"common_sites":340,"loss_probability":P,
         "placement_reference_is_descriptive_not_inferential":True,"no_actual_extinction_or_function_claim":True}
    for k in (4,8):
        labels=[dict(zip(z["names"],map(int,rank_bins(z["T"],k)))) for z in idx]
        out[f"rank{k}_site_degree_richness_matched"]=aggregate(sites,labels,mp)
        if k==4:out["rank4_exact_partitions_sensitivity"]=aggregate(sites,labels,mp,True)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("RECIPROCAL_LINEAGE_SHOCK",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
