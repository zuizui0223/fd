#!/usr/bin/env python3
"""Original two-sided morphology alignment on identical external carrier webs.
No new manuscript claim, no measured functional equivalence, no actual cue
access/order. NHM botanical description lengths and EuPollTrait species ITD.
"""
import argparse,collections,itertools,json,math,re,tempfile
from pathlib import Path
import numpy as np,pandas as pd
from external_eupolltrait_local_dispersion import (
    load_traits,corrected_traits,scope,components,prepare_network,BASE,SOURCES,PLANT,download
)
from external_floral_replication_intake import NHM_ROOT,NHM,name
from external_eupolltrait_normalized_alignment import geometry
from external_eupolltrait_visitor_genus import genus_design

SEED=20261202
DRAWS=999
MIN_QUARTETS=3
SIDES=("plant_focal_visitor_ITD","bee_focal_flower_tube")
def number(v):
    m=re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*",str(v),re.I)
    return float(m[1]) if m and 0<float(m[1])<150 else np.nan
def tube_traits(work):
    p=work/"nhm_combined.csv"
    pin=download(NHM_ROOT+"combined.csv",p,None,26_000_000,NHM["combined.csv"])
    d=pd.read_csv(p,dtype=str,encoding="utf-8-sig",keep_default_na=False,low_memory=False)
    assert len(d)==59369 and d.taxon.nunique()==59369
    d["lo"]=d["corolla tube min. length [cm]"].map(number)
    d["hi"]=d["corolla tube max. length [cm]"].map(number)
    q=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy()
    assert len(q)==11252
    q["name"]=q.taxon.map(name);q=q[q.name.notna()]
    bad=set(q.loc[q.name.duplicated(False),"name"])
    q=q[~q.name.isin(bad)]
    return dict(zip(q.name,np.log2(q.hi))),{"pin":pin,"original_rows":len(d),"numeric_tube_labels":11252,"strict_unique_tube_species":len(q),"name_collisions_quarantined":len(bad)}
def build_sites(q):
    out={}
    for (study,year,lat,lon),g in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=g[["plant_name","name"]].drop_duplicates()
        if e.plant_name.nunique()<5 or e.name.nunique()<5:continue
        out.setdefault((study,int(year)),{})[(float(lat),float(lon))]=(
            e.groupby("plant_name").name.agg(frozenset).to_dict(),
            e.groupby("name").plant_name.agg(frozenset).to_dict())
    return out
def quartet_sets(a,b):
    # Exact original fd reciprocal construction: remove ALL shared partners
    # in the union of the two focal rosters across the two sites.
    for x,y in itertools.combinations(sorted(set(a)&set(b)),2):
        rosters=(a[x],a[y],b[x],b[y]);shared=(rosters[0]|rosters[1])&(rosters[2]|rosters[3])
        rosters=tuple(z-shared for z in rosters)
        if all(rosters):yield (x,y,rosters)
def distance_coeff(W,rr,weight):
    a,b,c,d=rr
    for x,y,s in [(a,d,1),(b,c,1),(a,c,-1),(b,d,-1)]:
        W[np.ix_(x,y)]+=s*weight/(2*len(x)*len(y))
def side_index(traits,families):
    names=sorted(traits);T=np.array([traits[s] for s in names],float);ix={s:i for i,s in enumerate(names)}
    groups,codes,E,movable=genus_design(names,families,T)
    return {"names":names,"T":T,"ix":ix,"groups":groups,"codes":codes,"E":E,"movable":movable}
def prepare_quartets(a,b,idx):
    rows=[]
    for x,y,sets in quartet_sets(a,b):
        rr=tuple(np.array([idx["ix"][s] for s in sorted(z)],int) for z in sets)
        h1,h2,g,mag,C,info=geometry(*[idx["T"][z] for z in rr])
        rows.append((x,y,rr,float(g),float(C),bool(info)))
    return rows
def pair_weights(rec):
    # Equal site pair within study/year, equal years within study, equal studies.
    counts=collections.Counter((z["study"],z["year"]) for z in rec)
    ny=collections.Counter(s for s,y in counts)
    w=np.array([1/(len(ny)*ny[z["study"]]*counts[z["study"],z["year"]]) for z in rec])
    assert np.isclose(w.sum(),1)
    return w
def conditional_gain(rec,w,side,idx,gate):
    n=len(idx["T"]);W=np.zeros((n,n))
    for z,v in zip(rec,w):
        rr=z["quartets"][side]
        for _,_,r,*_ in rr:distance_coeff(W,r,v/len(rr))
    assert abs(W.sum())<1e-10
    ii,jj=np.nonzero(abs(W)>1e-15);weights=W[ii,jj]
    assert not np.any(ii==jj)
    T=idx["T"];codes=idx["codes"];E=idx["E"]
    obs=float(weights@abs(T[ii]-T[jj]))
    replay=float(w@np.array([np.mean([r[3] for r in z["quartets"][side]]) for z in rec]))
    if not np.isclose(obs,replay,rtol=0,atol=1e-10):raise ValueError("dual raw gain coefficient identity failed")
    mean=float(weights@E[codes[ii],codes[jj]])
    active=set(ii)|set(jj);mov=[g for g in idx["movable"] if any(i in active for i in g)]
    movable=sum(sum(i in active for i in g) for g in mov)
    out={"raw_gain":obs,"within_partner_genus_label_expected_gain":mean,"raw_gain_residual":obs-mean,
         "active_partner_species":len(active),"movable_partner_species":int(movable),"movable_partner_genera":len(mov),"label_null_status":"insufficient_support"}
    if gate and len(mov)>=10 and movable>=30:
        rng=np.random.default_rng(SEED);sim=[]
        for _ in range(DRAWS):
            tt=T.copy()
            for g in mov:tt[g]=rng.permutation(tt[g])
            sim.append(float(weights@abs(tt[ii]-tt[jj])))
        a=np.array(sim)
        out.update(label_null_status="estimated_exploratory",reps=DRAWS,null_mean_mc=float(a.mean()),
                   null_q025_q975=np.quantile(a,[.025,.975]).tolist(),
                   centered_two_sided_tail_fraction=float((1+np.sum(abs(a-mean)>=abs(obs-mean)-1e-12))/(DRAWS+1)))
    return out
def summarize(rec,index,mp):
    if not rec:return {"status":"insufficient_common_site_pair_support","site_pairs":0}
    w=pair_weights(rec)
    data=np.array([[np.mean([q[4] for q in z["quartets"][i]]) for i in range(2)] for z in rec])
    info=np.array([[np.mean([q[5] for q in z["quartets"][i]]) for i in range(2)] for z in rec])
    focal=[{s for z in rec for q in z["quartets"][i] for s in q[:2]} for i in range(2)]
    groups=sorted({mp[z["study"]] for z in rec})
    ga=np.array([mp[z["study"]] for z in rec])
    gate=len(rec)>=30 and len(groups)>=10 and all(len(s)>=50 and len({x.split()[0] for x in s})>=20 for s in focal)
    obs=w@data
    result={"status":"estimated_exploratory" if gate else "insufficient_common_site_pair_support",
            "site_pairs":len(rec),"studies":len({z["study"] for z in rec}),"source_components":len(groups),
            "primary_common_support_gate":bool(gate),"directions":{},
            "difference_C_plant_focal_minus_bee_focal":float(obs[0]-obs[1])}
    for i,k in enumerate(SIDES):
        result["directions"][k]={"quartets":sum(len(z["quartets"][i]) for z in rec),
            "focal_species":len(focal[i]),"focal_genera":len({s.split()[0] for s in focal[i]}),
            "zero_separation_neutral_C":float(obs[i]),"informative_fraction":float(w@info[:,i]),
            "raw_gain_lineage_reference":conditional_gain(rec,w,i,index[i],gate)}
    # A source component resampling range of the fixed site-pair summaries,
    # not a crossed species phylogenetic or population-level CI.
    if len(groups)>=2:
        comp=np.array([w[ga==g].sum() for g in groups])
        val=np.array([(w[ga==g]@data[ga==g]) for g in groups])
        rng=np.random.default_rng(SEED+1)
        b=rng.multinomial(len(groups),np.ones(len(groups))/len(groups),size=9999)
        sims=(b@val)/(b@comp)[:,None]
        z=np.column_stack((sims,sims[:,0]-sims[:,1]))
        result["fixed_weight_component_resampling_95"]={k:np.quantile(z[:,i],[.025,.975]).tolist() for i,k in enumerate((*SIDES,"difference"))}
        leave=np.array([(val.sum(0)-v)/(comp.sum()-x) for x,v in zip(comp,val)])
        result["leave_component_difference_range"]=[float((leave[:,0]-leave[:,1]).min()),float((leave[:,0]-leave[:,1]).max())]
    return result
def analyze(q,tube,itd,bee_family,mp):
    sites=build_sites(q);counts=collections.Counter()
    # Use only trait-matched taxa observed in this identical network frame.
    plant_names=set(q.plant_name);bee_names=set(q.name)
    index=[side_index({s:itd[s] for s in bee_names},{s:bee_family[s] for s in bee_names}),
           side_index({s:tube[s] for s in plant_names},{s:"source_plant_genus" for s in plant_names})]
    allrows=[]
    for (study,year),ss in sites.items():
        counts["eligible_sites"]+=len(ss)
        for a,b in itertools.combinations(sorted(ss),2):
            counts["candidate_site_pairs"]+=1
            rr=[prepare_quartets(ss[a][i],ss[b][i],index[i]) for i in range(2)]
            for i,k in enumerate(SIDES):
                counts[k+"_eligible_quartets"]+=len(rr[i])
                counts[k+"_site_pairs_any"]+=bool(rr[i])
            if min(map(len,rr))<1:continue
            counts["site_pairs_both_ge1"]+=1
            if min(map(len,rr))<MIN_QUARTETS:continue
            allrows.append({"study":study,"year":year,"quartets":rr})
    counts["site_pairs_both_ge3"]=len(allrows)
    return {"support_flow":dict(counts),"primary":summarize(allrows,index,mp)}
def self_test():
    a={"a one":frozenset({"x one","s same"}),"b two":frozenset({"y one"})}
    b={"a one":frozenset({"z one"}),"b two":frozenset({"w one","s same"})}
    x,y,r=next(quartet_sets(a,b));assert r==({"x one"},{"y one"},{"z one"},{"w one"})
    T=np.array([0.,2.,1.,3.]);idx={"T":T}
    rr=tuple(np.array([i]) for i in range(4));W=np.zeros((4,4));distance_coeff(W,rr,1.)
    assert np.isclose((W*abs(T[:,None]-T[None,:])).sum(),geometry(*[[v] for v in T])[2])
    assert np.isclose(geometry([0],[2],[0],[2])[4],1)
    assert np.isclose(geometry([0],[2],[2],[0])[4],-1)
    w=pair_weights([{"study":"s","year":1},{"study":"s","year":1},{"study":"t","year":2}])
    assert np.allclose(w,[.25,.25,.5])
    print("FD_BIDIRECTIONAL_BRIDGE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,_,pins=load_traits();itd,sel=corrected_traits(m,"bee")
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp);tube,tube_audit=tube_traits(w)
        npins={f:download(BASE+f,w/f,sha,5_000_000,blob) for f,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,scope_audit=scope(md);mp,provenance=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys)
    fam=tax.set_index("name").family.to_dict()
    q=val[val.group.eq("bee")&val.name.isin(itd)&val.name.map(fam).eq(val.family)].copy()
    assert len(q)==438950 and q.name.nunique()==501
    q["plant_name"]=q[PLANT].map(name)
    collisions=set(q.groupby("plant_name")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q[q.plant_name.isin(tube)&~q.plant_name.isin(collisions)].copy()
    if q.empty:raise ValueError("no two-sided morphology support")
    out={"source_pins":pins,"network_source_pins":npins,"tube_source":tube_audit,
         "parent_fd_ITD_rows_replayed":438950,"parent_fd_ITD_species_replayed":501,
         "common_trait_rows":len(q),"common_trait_plants":int(q.plant_name.nunique()),"common_trait_bees":int(q.name.nunique()),
         "plant_name_collisions_quarantined":len(collisions),"results":analyze(q,tube,itd,fam,mp),
         "same_network_not_independent_replication":True,
         "orientation_not_absolute_similarity_or_reproductive_equivalence":True,
         "no_actual_learning_cue_acquisition_or_causal_claim":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BIDIRECTIONAL_MORPHOLOGY_BRIDGE",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
