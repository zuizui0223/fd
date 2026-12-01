#!/usr/bin/env python3
"""Post-result geometry diagnostic on the original external reciprocal quartets."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components
from external_eupolltrait_plant_identity import focal_visits
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE, SOURCES, PLANT, download
from eupolltrait_plant_swap import contrast_rows
from eupolltrait_plant_swap_summary import _support

ROOT=Path(__file__).resolve().parents[1]
EPS=1e-12
DRAWS=9999
SEED=20261201
PAIR=["plant_a","plant_b"]

def geometry(a,b,c,d):
    """Empirical CDF differences integrated over the exact union of cutpoints."""
    arrays=[np.sort(np.asarray(z,dtype=float)) for z in (a,b,c,d)]
    assert all(len(z) and np.isfinite(z).all() for z in arrays)
    cuts=np.unique(np.concatenate(arrays))
    dt=np.diff(cuts)
    f=[np.searchsorted(z,cuts[:-1],side="right")/len(z) for z in arrays]
    x,y=f[0]-f[1],f[2]-f[3]
    h1=float(dt@(x*x)); h2=float(dt@(y*y)); g=float(dt@(x*y))
    denom=float(np.sqrt(h1*h2))
    assert abs(g)<=denom+1e-10
    informative=h1>EPS and h2>EPS
    cosine=float(np.clip(g/denom,-1,1)) if informative else 0.
    if informative:
        assert abs(g-cosine*denom)<1e-10
    return h1,h2,g,denom,cosine,informative

def build(visits,traits,monthly):
    source=visits.dropna(subset=["month"]) if monthly else visits
    rows,flow=contrast_rows(source,traits,month=monthly)
    period=["Study_id","year"]+(["month"] if monthly else [])
    # Read original binary visits with the parent coordinate and time keys.
    groups=source.groupby(period+["Latitude","Longitude",PLANT],sort=False)["name"].agg(frozenset).to_dict()
    rec=[]
    for r in rows.itertuples(index=False):
        t=(r.study,r.year)+((r.month,) if monthly else ())
        a,b,c,d=(groups[t+tuple(site)+(plant,)] for site in (r.site_a,r.site_b)
                   for plant in (r.plant_a,r.plant_b))
        shared=(a|b)&(c|d)
        rosters=[z-shared for z in (a,b,c,d)]
        assert all(rosters)
        out=geometry(*[[traits[name] for name in sorted(z)] for z in rosters])
        assert np.isclose(out[2],r.gain,rtol=0,atol=1e-10), "parent row gain mismatch"
        rec.append((*out,min(map(len,rosters))))
    for k,v in zip(["h1","h2","inner","magnitude","cosine","informative","min_roster"],
                   zip(*rec)):
        rows[k]=v
    if rows.empty:
        for k in ["h1","h2","inner","magnitude","cosine","informative","min_roster"]:
            rows[k]=pd.Series(dtype=bool if k=="informative" else float)
    return rows,flow

def cells_and_means(rows,cols,monthly):
    keys=["study","year",*PAIR]
    cells=rows.groupby(keys+(["month"] if monthly else []),as_index=False)[cols].mean()
    if monthly:
        cells=cells.groupby(keys,as_index=False)[cols].mean()
    by_study=cells.groupby(["study","year"])[cols].mean().groupby(level="study").mean()
    return cells,by_study

def mean_and_ci(rows,groups,monthly=False):
    sup=_support(rows,monthly); sup["groups"]=len(set(rows.study.map(groups)))
    if rows.empty:
        return {"support":sup,"mean":None,"group_ci95":None,
                "crossed_weight_sensitivity_ci95":None,"leave_group_range":None,
                "leave_genus_range":None,"supported":False}
    cols=["cosine","h1","h2","inner","magnitude","positive","negative","tie","informative"]
    frame=rows.assign(positive=(rows.cosine>EPS).astype(float),
                      negative=(rows.cosine < -EPS).astype(float),
                      tie=(rows.cosine.abs()<=EPS).astype(float))
    cells,study=cells_and_means(frame,cols,monthly)
    estimate={k:float(v) for k,v in study.mean().items()}
    labels=np.array([groups[s] for s in study.index])
    unique,codes=np.unique(labels,return_inverse=True)
    rng=np.random.default_rng(SEED)
    ci=None
    if len(unique)>=2:
        m=rng.multinomial(len(unique),np.ones(len(unique))/len(unique),size=DRAWS)[:,codes]
        draws=m@study.cosine.to_numpy()/m.sum(axis=1)
        ci=np.quantile(draws,[.025,.975]).tolist()
    lg=[float(study.loc[labels!=g,"cosine"].mean()) for g in unique if (labels!=g).any()]
    ga=cells.plant_a.str.split().str[0];gb=cells.plant_b.str.split().str[0]
    genera=sorted(set(ga)|set(gb))
    ld=[]
    for g in genera:
        keep=(ga!=g)&(gb!=g)
        if keep.any():
            v=cells.loc[keep].groupby(["study","year"]).cosine.mean().groupby(level="study").mean().mean()
            ld.append(float(v))
    # Explicit multi-membership fixed-cell-weight resampling sensitivity:
    # independent survey-component and plant-genus multinomial weights;
    # multiply the weights of both distinct genera in each pair, count
    # a shared genus once. This is not a calibrated multiway population CI.
    nper=cells.groupby(["study","year"]).cosine.transform("size").to_numpy()
    ny=cells[["study","year"]].drop_duplicates().groupby("study").size()
    w=1/(len(study)*cells.study.map(ny).to_numpy()*nper)
    assert np.isclose(w.sum(),1)
    z=cells.cosine.to_numpy()
    assert np.isclose(w@z,estimate["cosine"],atol=1e-12)
    cross=None; valid=0
    if len(unique)>=2 and len(genera)>=2:
        gcode={g:i for i,g in enumerate(unique)}
        ac={g:i for i,g in enumerate(genera)}
        sc=np.array([gcode[groups[s]] for s in cells.study])
        ai=ga.map(ac).to_numpy();bi=gb.map(ac).to_numpy()
        rng=np.random.default_rng(SEED+1)
        rr=[]
        for lo in range(0,DRAWS,100):
            n=min(100,DRAWS-lo)
            p=rng.multinomial(len(unique),np.ones(len(unique))/len(unique),size=n)
            q=rng.multinomial(len(genera),np.ones(len(genera))/len(genera),size=n)
            weight=p[:,sc]*q[:,ai]*np.where(ai==bi,1,q[:,bi])*w
            den=weight.sum(axis=1)
            good=den>0
            rr.extend(((weight[good]@z)/den[good]).tolist())
        valid=len(rr)
        if valid==DRAWS:cross=np.quantile(rr,[.025,.975]).tolist()
    rg=[min(lg),max(lg)] if lg else None
    rd=[min(ld),max(ld)] if ld else None
    sample=(sup["groups"]>=10 and sup["plant_species"]>=50 and
            sup["plant_genera"]>=20 and sup["study_year_site_pairs"]>=30)
    ok=sample and all(x is not None and x[0]>0 for x in (ci,rg,rd,cross))
    return {"support":sup,"mean":estimate,"group_ci95":ci,
            "crossed_weight_sensitivity_ci95":cross,"crossed_valid_draws":valid,
            "leave_group_range":rg,"leave_genus_range":rd,
            "support_gate":bool(sample),"supported":bool(ok),
            "raw_directions":{"positive":int((rows.cosine>EPS).sum()),
                              "negative":int((rows.cosine < -EPS).sum()),
                              "tie":int((rows.cosine.abs()<=EPS).sum())}}

def verify_parent(rows,flow,panel,monthly):
    assert flow==panel["flow"]
    _,means=cells_and_means(rows,["same","swapped","gain"],monthly)
    old=panel["all_plants"]["estimate"]
    assert len(rows)==panel["all_plants"]["support"]["quartets"]
    for col in ["same","swapped","gain"]:
        assert np.isclose(means[col].mean(),old[col],rtol=0,atol=1e-10)
    return {"quartets":len(rows),"same":float(means.same.mean()),
            "swapped":float(means.swapped.mean()),"gain":float(means.gain.mean())}

def self_test():
    for a,b,c,d,want in [([0],[2],[0],[2],1),([0],[2],[2],[0],-1),
                          ([0],[2],[1],[3],.5),([0],[0],[1],[3],0),
                          ([0],[2],[3],[4],0)]:
        z=geometry(a,b,c,d)
        assert np.isclose(z[4],want)
        assert np.isclose(geometry(b,a,d,c)[4],want)
        assert np.isclose(geometry(a,b,d,c)[4],-want)
        assert np.isclose(geometry(c,d,a,b)[4],want)
        assert np.isclose(geometry([3*x+5 for x in a],[3*x+5 for x in b],
                                   [3*x+5 for x in c],[3*x+5 for x in d])[4],want)
    rng=np.random.default_rng(7)
    for _ in range(200):
        arrays=[rng.normal(size=rng.integers(1,9)) for i in range(4)]
        a,b,c,d=arrays
        dist=lambda x,y: np.abs(x[:,None]-y[None,:]).mean()
        g=(dist(a,d)+dist(b,c)-dist(a,c)-dist(b,d))/2
        z=geometry(*arrays)
        assert abs(z[2]-g)<1e-10
    # Exercise hierarchical and multi-membership code, including empty panels.
    frame=pd.DataFrame([("s",1,(0,0),(1,1),"a x","b y",1.,1.,1.,1.,1.,True),
                        ("t",1,(0,0),(1,1),"a x","c z",1.,1.,1.,1.,1.,True)],
                       columns=["study","year","site_a","site_b","plant_a","plant_b",
                                "h1","h2","inner","magnitude","cosine","informative"])
    z=mean_and_ci(frame,{"s":"s","t":"t"})
    assert z["mean"]["cosine"]==1 and z["group_ci95"]==[1.,1.] and not z["supported"]
    print("FD_NORMALIZED_ALIGNMENT_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    ledger=json.loads((ROOT/"results/20261128_external_euppollnet/eupolltrait_plant_identity_verified.json").read_text())["result"]
    tax,m,meta,pins=load_traits();traits,selection=corrected_traits(m,"bee")
    with TemporaryDirectory() as td:
        w=Path(td);npins={f:download(BASE+f,w/f,sha,5_000_000,blob) for f,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,audit=scope(md);mp,ma=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys)
    disc,_=prepare_network(raw,md)
    assert set(val.Study_id).isdisjoint(set(disc.Study_id))
    v,vi=focal_visits(val,traits,tax);d,di=focal_visits(disc,traits,tax)
    assert vi["trait_linked_rows"]==438950 and di["trait_linked_rows"]==45164
    dc={mp[s] for s in disc.Study_id.unique()}
    results={}
    for label,vis,monthly in (("validation_annual",v,False),("validation_month",v,True),("discovery_annual",d,False)):
        rows,flow=build(vis,traits,monthly)
        parent=verify_parent(rows,flow,ledger[label],monthly)
        informative=rows.loc[rows.informative]
        out={"parent_replay":parent,"flow":flow,"undefined_cosine_quartets":len(rows)-len(informative),
             "conditional_orientation":mean_and_ci(informative,mp,monthly),
             "zero_separation_neutral_descriptive":mean_and_ci(rows,mp,monthly)}
        if label=="validation_annual":
            out["excluding_discovery_components_descriptive"]=mean_and_ci(informative.loc[~informative.study.map(mp).isin(dc)],mp)
            out["all_four_rosters_ge2_descriptive"]=mean_and_ci(informative.loc[informative.min_roster>=2],mp)
        results[label]=out
        print("FD_NORMALIZED_ALIGNMENT_PANEL",label,json.dumps(out,allow_nan=False),flush=True)
    result={"source_pins":pins,"network_source_pins":npins,"selection":selection,"panels":results,
            "primary_supported":results["validation_annual"]["conditional_orientation"]["supported"],
            "scope":"Single post-result geometry diagnostic, annual conditional cosine >0; all original parent gains unchanged. No independent data, absolute stability, causal sorting, pollination or island claim."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_NORMALIZED_ALIGNMENT_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
