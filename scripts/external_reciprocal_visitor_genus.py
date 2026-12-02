#!/usr/bin/env python3
"""Within-visitor-genus coherent trait-label reference on the unchanged reciprocal quartets."""
import argparse,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_eupolltrait_normalized_alignment import (
    ROOT,EPS,DRAWS,SEED,PAIR,cells_and_means,verify_parent,load_traits,corrected_traits,
    scope,components,prepare_network,focal_visits,BASE,SOURCES,PLANT,download,contrast_rows,_support,
)
from external_eupolltrait_visitor_genus import genus_design

PERM_DRAWS=999
COLS=["observed","expected","residual"]

def coefficients(a,b,c,d):
    # Two site-specific signed probability vectors, disjoint across sites.
    i=np.array(sorted(a|b),dtype=int);j=np.array(sorted(c|d),dtype=int)
    assert len(set(i)&set(j))==0 and len(a)*len(b)*len(c)*len(d)>0
    u=np.array([(1/len(a) if k in a else 0)-(1/len(b) if k in b else 0) for k in i])
    v=np.array([(1/len(c) if k in c else 0)-(1/len(d) if k in d else 0) for k in j])
    w=-np.outer(u,v)/2
    assert abs(w.sum())<1e-12
    return i,j,w

def build(visits,traits,families,monthly=False):
    source=visits.dropna(subset=["month"]) if monthly else visits
    rows,flow=contrast_rows(source,traits,month=monthly)
    # The genus reference is the entire exact-name trait-linked annual
    # carrier cohort, including species not represented in eligible quartets.
    names=sorted(visits.name.unique());ids={n:i for i,n in enumerate(names)}
    T=np.array([traits[n] for n in names])
    groups,codes,E,movable=genus_design(names,families,T)
    D=np.abs(T[:,None]-T[None,:]);ED=E[codes[:,None],codes[None,:]]
    period=["Study_id","year"]+(["month"] if monthly else [])
    lookup=source.groupby(period+["Latitude","Longitude",PLANT],sort=False).name.agg(frozenset).to_dict()
    records=[];weights=[];mins=[]
    for r in rows.itertuples(index=False):
        t=(r.study,r.year)+((r.month,) if monthly else ())
        a,b,c,d=(set(ids[n] for n in lookup[t+tuple(site)+(plant,)]) for site in (r.site_a,r.site_b) for plant in (r.plant_a,r.plant_b))
        shared=(a|b)&(c|d);sets=[z-shared for z in (a,b,c,d)]
        i,j,w=coefficients(*sets)
        obs=float(np.sum(w*D[np.ix_(i,j)]))
        mu=float(np.sum(w*ED[np.ix_(i,j)]))
        assert abs(obs-r.gain)<1e-10
        records.append((obs,mu,obs-mu));weights.append((i,j,w));mins.append(min(map(len,sets)))
    rows[COLS]=pd.DataFrame(records,index=rows.index,columns=COLS)
    rows["min_roster"]=mins
    rows["coef_id"]=np.arange(len(rows))
    return rows,flow,(T,D,ED,groups,movable,weights)

def summary(rows,group_map,monthly=False):
    sup=_support(rows,monthly)
    sup["groups"]=len(set(rows.study.map(group_map)))
    if rows.empty:return {"support":sup,"supported_residual_intervals":False,"estimate":None}
    cells,study=cells_and_means(rows,COLS,monthly)
    est={k:float(v) for k,v in study.mean().items()}
    assert abs(est["observed"]-est["expected"]-est["residual"])<1e-10
    labels=np.array([group_map[s] for s in study.index]);unique,codes=np.unique(labels,return_inverse=True)
    ci=None
    if len(unique)>=2:
        m=np.random.default_rng(SEED).multinomial(len(unique),np.ones(len(unique))/len(unique),size=DRAWS)[:,codes]
        draws=m@study.residual.to_numpy()/m.sum(axis=1)
        ci=np.quantile(draws,[.025,.975]).tolist()
    lg=[float(study.loc[labels!=g,"residual"].mean()) for g in unique if (labels!=g).any()]
    ga=cells.plant_a.str.split().str[0];gb=cells.plant_b.str.split().str[0]
    genera=sorted(set(ga)|set(gb));ld=[]
    for g in genera:
        keep=(ga!=g)&(gb!=g)
        if keep.any():
            ld.append(float(cells.loc[keep].groupby(["study","year"]).residual.mean().groupby(level="study").mean().mean()))
    nper=cells.groupby(["study","year"]).residual.transform("size").to_numpy()
    ny=cells[["study","year"]].drop_duplicates().groupby("study").size()
    w=1/(len(study)*cells.study.map(ny).to_numpy()*nper)
    y=cells.residual.to_numpy()
    assert np.isclose(w.sum(),1) and np.isclose(w@y,est["residual"],atol=1e-12)
    cross=None;valid=0
    if len(unique)>=2 and len(genera)>=2:
        gc={g:i for i,g in enumerate(unique)};ac={g:i for i,g in enumerate(genera)}
        sc=np.array([gc[group_map[s]] for s in cells.study]);ai=ga.map(ac).to_numpy();bi=gb.map(ac).to_numpy()
        rng=np.random.default_rng(SEED+1);rr=[]
        for lo in range(0,DRAWS,100):
            n=min(100,DRAWS-lo)
            p=rng.multinomial(len(unique),np.ones(len(unique))/len(unique),size=n)
            q=rng.multinomial(len(genera),np.ones(len(genera))/len(genera),size=n)
            ww=p[:,sc]*q[:,ai]*np.where(ai==bi,1,q[:,bi])*w
            den=ww.sum(axis=1);ok=den>0
            rr.extend(((ww[ok]@y)/den[ok]).tolist())
        valid=len(rr)
        if valid==DRAWS:cross=np.quantile(rr,[.025,.975]).tolist()
    rg=[min(lg),max(lg)] if lg else None;rd=[min(ld),max(ld)] if ld else None
    sample=sup["groups"]>=10 and sup["plant_species"]>=50 and sup["plant_genera"]>=20 and sup["study_year_site_pairs"]>=30
    ok=sample and all(x is not None and x[0]>0 for x in (ci,cross,rg,rd))
    return {"support":sup,"estimate":est,"sample_gate":bool(sample),"group_ci95_residual":ci,"crossed_sensitivity_residual":cross,
            "crossed_valid_draws":valid,"leave_group_range":rg,"leave_genus_range":rd,"supported_residual_intervals":bool(ok),
            "expected_over_observed":est["expected"]/est["observed"] if abs(est["observed"])>EPS else None}

def permute(rows,design,monthly=False):
    T,D,ED,groups,movable,weights=design
    if rows.empty:return {"supported":False}
    # Exactly the original hierarchy: studies, years, unordered plant pairs,
    # months (if present), then site pairs. Recompute for each selected panel.
    keys=["study","year",*PAIR]
    r=rows.copy()
    if monthly:
        counts=r.groupby(keys+["month"])["observed"].transform("size")
        nm=r.groupby(keys).month.transform("nunique")
    else:
        counts=r.groupby(keys)["observed"].transform("size");nm=1
    pc=r[keys].drop_duplicates().groupby(["study","year"]).size().to_dict()
    ny=r[["study","year"]].drop_duplicates().groupby("study").size().to_dict()
    pairs=np.array([pc[(s,y)] for s,y in r[["study","year"]].itertuples(index=False,name=None)])
    scale=1/(r.study.nunique()*r.study.map(ny).to_numpy()*pairs*counts.to_numpy()*np.asarray(nm))
    assert abs(scale.sum()-1)<1e-10
    W=np.zeros_like(D)
    for k,wgt in zip(r.coef_id,scale):
        i,j,w=weights[k];W[np.ix_(i,j)]+=w*wgt
    # The same taxon label is permuted once globally, across all networks.
    assert np.max(np.abs(np.diag(W)))<1e-12
    obs=float(np.sum(W*D));mu=float(np.sum(W*ED))
    assert abs(obs-float(scale@r.observed.to_numpy()))<1e-10
    assert abs(mu-float(scale@r.expected.to_numpy()))<1e-10
    ii,jj=np.where(np.abs(W)>1e-16);w=W[ii,jj];active=set(ii)|set(jj)
    mov=[g for g in movable if any(int(x) in active for x in g)]
    nm=sum(sum(int(x) in active for x in g) for g in mov)
    rng=np.random.default_rng(SEED+71);draws=[]
    for _ in range(PERM_DRAWS):
        t=T.copy()
        for g in mov:t[g]=rng.permutation(t[g])
        draws.append(float(w@np.abs(t[ii]-t[jj])))
    vals=np.array(draws)
    p=(1+int(np.sum(vals>=obs-1e-12)))/(PERM_DRAWS+1)
    eligible=len(mov)>=10 and nm>=30
    return {"observed":obs,"exact_expectation":mu,"mc_mean":float(vals.mean()),
            "mc_ci95":np.quantile(vals,[.025,.975]).tolist(),"one_sided_p":p,"draws":PERM_DRAWS,
            "reference_species":len(T),"reference_family_genus_groups":len(groups),"active_species":len(active),
            "movable_groups":len(mov),"active_movable_species":int(nm),"permutation_gate":bool(eligible),
            "supported":bool(eligible and obs>mu and p<.05)}

def self_test():
    T=np.array([0.,2.,1.,3.]);names=["g a","g b","g c","g d"];f={n:"f" for n in names}
    g,c,E,m=genus_design(names,f,T)
    i,j,w=coefficients({0},{1},{2},{3})
    obs=float(np.sum(w*np.abs(T[i,None]-T[j][None,:])))
    assert abs(obs-1)<1e-12
    assert abs(np.sum(w*E[c[i,None],c[j][None,:]]))<1e-12
    import itertools
    vals=[np.sum(w*np.abs(np.array(t)[i,None]-np.array(t)[j][None,:])) for t in itertools.permutations(T)]
    assert abs(np.mean(vals))<1e-12
    i,j,w=coefficients({0,1},{0,1},{2},{3});assert np.allclose(w,0)
    # Exercise full annual/month weighting and prevent pandas GroupBy.observed collision.
    row={"study":"s","year":2016,"plant_a":"a x","plant_b":"b x","site_a":(1,2),"site_b":(2,3),"month":5,
         "observed":1.,"expected":0.,"residual":1.,"coef_id":0}
    i,j,w=coefficients({0},{1},{2},{3})
    frame=pd.DataFrame([row])
    dist=np.abs(T[:,None]-T[None,:]);expected=E[c[:,None],c[None,:]]
    for monthly in (False,True):
        ans=permute(frame,(T,dist,expected,g,m,[(i,j,w)]),monthly)
        assert abs(ans["observed"]-1)<1e-12 and abs(ans["exact_expectation"])<1e-12
    print("FD_RECIPROCAL_VISITOR_GENUS_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    parent=json.loads((ROOT/"results/20261128_external_euppollnet/eupolltrait_plant_identity_verified.json").read_text())["result"]
    tax,m,_,pins=load_traits();traits,sel=corrected_traits(m,"bee");families=tax.set_index("name").family.to_dict()
    with TemporaryDirectory() as tmp:
        path=Path(tmp);npins={f:download(BASE+f,path/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(path/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(path/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,audit=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);disc,_=prepare_network(raw,md)
    assert set(val.Study_id).isdisjoint(set(disc.Study_id))
    v,vi=focal_visits(val,traits,tax);d,di=focal_visits(disc,traits,tax)
    assert vi["trait_linked_rows"]==438950 and di["trait_linked_rows"]==45164
    dc={mp[s] for s in disc.Study_id.unique()}
    panels={}
    for label,vis,monthly in (("validation_annual",v,False),("validation_month",v,True),("discovery_annual",d,False)):
        rows,flow,design=build(vis,traits,families,monthly)
        replay=verify_parent(rows,flow,parent[label],monthly)
        main=summary(rows,mp,monthly);perm=permute(rows,design,monthly)
        assert abs(main["estimate"]["observed"]-replay["gain"])<1e-10
        assert abs(main["estimate"]["expected"]-perm["exact_expectation"])<1e-10
        panels[label]={"parent_replay":replay,"all_quartets":main,"coherent_permutation":perm,
                       "supported_residual":bool(main["supported_residual_intervals"] and perm["supported"])}
        if label=="validation_annual":
            panels[label]["exclude_discovery_components_descriptive"]=summary(rows.loc[~rows.study.map(mp).isin(dc)],mp)
            panels[label]["strict_four_rosters_descriptive"]=summary(rows.loc[rows.min_roster>=2],mp)
    result={"source_pins":pins,"network_source_pins":npins,"selection":sel,"panels":panels,
            "primary_supported":panels["validation_annual"]["supported_residual"],
            "scope":"Post-result coherent within-visitor-genus trait-label reference on original signed reciprocal gain; not causal taxonomy, an independent replication or pollination test."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_RECIPROCAL_VISITOR_GENUS_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
