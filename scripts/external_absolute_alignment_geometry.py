#!/usr/bin/env python3
"""Distinguish absolute distribution change from relative plant contrast alignment."""
import argparse
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import zipfile
import numpy as np
import pandas as pd
from external_eupolltrait_normalized_alignment import (
    ROOT, EPS, DRAWS, SEED, PAIR, cells_and_means, verify_parent,
    load_traits, corrected_traits, scope, components, prepare_network,
    focal_visits, BASE, SOURCES, PLANT, download, contrast_rows, _support,
)
from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha
from external_zurich_joint_reproduction import ARCHIVE_SHA, TRAITS, captured, read_member, effort_table, distributions, distance
from external_zurich_measured_plant_identity import EFFORT_SHA, KEYS, PAIR_KEYS, roster, weighted, collect, analyze

# H is half-energy distance. A negative-type metric embeds it as squared
# Hilbert distance. Order throughout: A1,B1,A2,B2.
COLS=["same_H","swap_H","local_H","common_shift","contrast_change","magnitude_change","direction_change","signed_gain","margin"]

def partition(H):
    assert H.shape==(4,4) and np.allclose(H,H.T) and np.allclose(np.diag(H),0)
    assert H.min()>=-1e-10
    H=np.maximum(H,0.)
    h1,h2=H[0,1],H[2,3]
    S=(H[0,2]+H[1,3])/2
    X=(H[0,3]+H[1,2])/2
    L=(h1+h2)/2
    G=X-S
    mag=np.sqrt(h1*h2)
    assert abs(G)<=mag+1e-10
    # Common shift of the equal-plant mixture, not the site's whole pool.
    M=(S+X-L)/2
    R=(h1+h2-2*G)/4
    A=(np.sqrt(h1)-np.sqrt(h2))**2/4
    O=(mag-G)/2
    assert min(M,R,A,O)>=-1e-10
    assert abs(S-M-R)<1e-10 and abs(R-A-O)<1e-10
    assert abs(X-M-(h1+h2+2*G)/4)<1e-10
    return dict(zip(COLS,map(float,(S,X,L,max(M,0),max(R,0),A,max(O,0),G,L-S))))

def scalar(a):
    arr=[np.sort(np.asarray(x,float)) for x in a]
    assert all(len(x)>0 and np.isfinite(x).all() for x in arr)
    cuts=np.unique(np.concatenate(arr));dt=np.diff(cuts)
    f=np.array([np.searchsorted(x,cuts[:-1],side="right")/len(x) for x in arr])
    H=np.sum((f[:,None,:]-f[None,:,:])**2*dt,axis=2)
    return partition(H)

def build_europe(visits,traits,monthly):
    v=visits.dropna(subset=["month"]) if monthly else visits
    rows,flow=contrast_rows(v,traits,month=monthly)
    period=["Study_id","year"]+(["month"] if monthly else [])
    rosters=v.groupby(period+["Latitude","Longitude",PLANT],sort=False)["name"].agg(frozenset).to_dict()
    records=[];mins=[]
    for r in rows.itertuples(index=False):
        t=(r.study,r.year)+((r.month,) if monthly else ())
        a,b,c,d=(rosters[t+tuple(site)+(plant,)] for site in (r.site_a,r.site_b) for plant in (r.plant_a,r.plant_b))
        shared=(a|b)&(c|d)
        sets=[z-shared for z in (a,b,c,d)]
        assert all(sets)
        z=scalar([[traits[n] for n in sorted(x)] for x in sets])
        assert np.isclose(z["signed_gain"],r.gain,rtol=0,atol=1e-10)
        records.append(z);mins.append(min(map(len,sets)))
    for k in COLS:rows[k]=[z[k] for z in records]
    rows["min_roster"]=mins
    return rows,flow

def europe_summary(rows,groups,monthly=False):
    support=_support(rows,monthly)
    support["groups"]=len(set(rows.study.map(groups)))
    if rows.empty:return {"support":support,"supported":False,"mean":None}
    cells,study=cells_and_means(rows,COLS,monthly)
    est={k:float(v) for k,v in study.mean().items()}
    assert abs(est["same_H"]-est["common_shift"]-est["contrast_change"])<1e-10
    labels=np.array([groups[s] for s in study.index])
    unique,codes=np.unique(labels,return_inverse=True)
    ci=None
    if len(unique)>=2:
        m=np.random.default_rng(SEED).multinomial(len(unique),np.ones(len(unique))/len(unique),size=DRAWS)[:,codes]
        draws=m@study.margin.to_numpy()/m.sum(axis=1)
        ci=np.quantile(draws,[.025,.975]).tolist()
    lg=[float(study.loc[labels!=g,"margin"].mean()) for g in unique if (labels!=g).any()]
    ga=cells.plant_a.str.split().str[0];gb=cells.plant_b.str.split().str[0]
    genera=sorted(set(ga)|set(gb));ld=[]
    for g in genera:
        keep=(ga!=g)&(gb!=g)
        if keep.any():
            ld.append(float(cells.loc[keep].groupby(["study","year"]).margin.mean().groupby(level="study").mean().mean()))
    nper=cells.groupby(["study","year"]).margin.transform("size").to_numpy()
    ny=cells[["study","year"]].drop_duplicates().groupby("study").size()
    w=1/(len(study)*cells.study.map(ny).to_numpy()*nper)
    y=cells.margin.to_numpy()
    assert np.isclose(w.sum(),1) and np.isclose(w@y,est["margin"],atol=1e-12)
    cross=None;valid=0
    if len(unique)>=2 and len(genera)>=2:
        gc={g:i for i,g in enumerate(unique)};ac={g:i for i,g in enumerate(genera)}
        sc=np.array([gc[groups[s]] for s in cells.study])
        ai=ga.map(ac).to_numpy();bi=gb.map(ac).to_numpy()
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
    sample=support["groups"]>=10 and support["plant_species"]>=50 and support["plant_genera"]>=20 and support["study_year_site_pairs"]>=30
    supported=bool(sample and all(x is not None and x[0]>0 for x in (ci,cross,rg,rd)))
    return {"support":support,"mean":est,"same_over_local":est["same_H"]/est["local_H"] if est["local_H"]>EPS else None,
            "common_share_of_same":est["common_shift"]/est["same_H"] if est["same_H"]>EPS else None,
            "direction_share_of_contrast_change":est["direction_change"]/est["contrast_change"] if est["contrast_change"]>EPS else None,
            "group_ci95_margin":ci,"crossed_sensitivity_margin":cross,"crossed_valid_draws":valid,"leave_group_range":rg,"leave_genus_range":rd,
            "sample_gate":bool(sample),"supported":supported}

def europe():
    parent=json.loads((ROOT/"results/20261128_external_euppollnet/eupolltrait_plant_identity_verified.json").read_text())["result"]
    norm=json.loads((ROOT/"results/20261201_external_normalized_alignment/normalized_alignment_from_verified_job_log.json").read_text())["result"]
    tax,measure,_,pins=load_traits();traits,sel=corrected_traits(measure,"bee")
    with TemporaryDirectory() as tmp:
        path=Path(tmp)
        npins={f:download(BASE+f,path/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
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
        rows,flow=build_europe(vis,traits,monthly)
        replay=verify_parent(rows,flow,parent[label],monthly)
        main=europe_summary(rows,mp,monthly)
        old=norm["panels"][label]["zero_separation_neutral_descriptive"]["mean"]
        assert abs(main["mean"]["local_H"]-(old["h1"]+old["h2"])/2)<1e-10
        assert abs(main["mean"]["signed_gain"]-old["inner"])<1e-10
        panels[label]={"parent_replay":replay,"all_quartets":main}
        if label=="validation_annual":
            panels[label]["exclude_discovery_components_descriptive"]=europe_summary(rows.loc[~rows.study.map(mp).isin(dc)],mp)
            panels[label]["strict_four_rosters_descriptive"]=europe_summary(rows.loc[rows.min_roster>=2],mp)
    return {"source_pins":pins,"network_source_pins":npins,"panels":panels,"primary_supported":panels["validation_annual"]["all_quartets"]["supported"]}

def zurich_summary(rows,pairs):
    support={"quartets":len(rows),"gardens":len(set(rows.garden_a)|set(rows.garden_b)),
             "garden_pairs":len(rows[["garden_a","garden_b"]].drop_duplicates())}
    got=set(rows[list(PAIR_KEYS)].itertuples(index=False,name=None))
    if got!=pairs:return {"support":support,"status":"missing_fixed_pair_type"}
    types=[]
    for k,z in rows.groupby(list(PAIR_KEYS),sort=True):
        types.append({"plant_pair":list(k),"quartets":len(z),"mean":{a:float(b) for a,b in z[COLS].mean().items()}})
    est={k:float(v) for k,v in rows.groupby(list(PAIR_KEYS))[COLS].mean().mean().items()}
    # Separate case, descriptive counterpart, no new significance gate.
    return {"support":support,"mean":est,"plant_pair_types":types,"same_over_local":est["same_H"]/est["local_H"] if est["local_H"]>EPS else None,
            "common_share_of_same":est["common_shift"]/est["same_H"] if est["same_H"]>EPS else None}

def zurich():
    old=json.loads((ROOT/"results/20261201_external_zurich/measured_plant_identity_from_verified_job_log.json").read_text())["result"]
    norm=json.loads((ROOT/"results/20261201_external_zurich/normalized_alignment_from_verified_job_log.json").read_text())["result"]
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        effort,er=effort_table(z);assert er["sha256"]==EFFORT_SHA
        q,ca=captured(read_member(z,"individual_traits.csv"),read_member(z,"taxa_checklist.csv"))
        eligible,_=distributions(q,effort)
    assert ca["joint_valid_bees"]==3340
    rows,flow=collect(q,eligible);parent=analyze(rows);assert flow==old["flow"]
    assert parent["primary"]["quartets"]==329 and parent["primary"]["gardens"]==22
    for k,v in old["primary"]["estimate"].items():assert abs(parent["primary"]["estimate"][k]-v)<1e-10
    pairs={tuple(x["plant_pair"]) for x in parent["plant_pair_support"] if x["included"]}
    main=rows.loc[[tuple(x) in pairs for x in rows[list(PAIR_KEYS)].itertuples(index=False,name=None)]].reset_index(drop=True)
    assert len(main)==329
    rosters={(g,p):roster(t) for (g,p),t in q.groupby(["garden","plant"],sort=True) if g in eligible[p]}
    records=[]
    for r in main.itertuples(index=False):
        g,h,a,b=r.garden_a,r.garden_b,r.plant_a,r.plant_b
        rr=[rosters[k] for k in ((g,a),(g,b),(h,a),(h,b))]
        shared=(set(rr[0])|set(rr[1]))&(set(rr[2])|set(rr[3]))
        p=[weighted({k:v for k,v in x.items() if k not in shared}) for x in rr]
        D=np.zeros((4,4))
        for i in range(4):
            for j in range(i,4):D[i,j]=D[j,i]=distance(p[i],p[j])[0]
        H=D-(np.diag(D)[:,None]+np.diag(D)[None,:])/2
        z=partition(H)
        assert np.allclose([z["same_H"],z["swap_H"],z["signed_gain"]],[r.same_joint,r.swapped_joint,r.gain_joint],rtol=0,atol=1e-10)
        records.append(z)
    for k in COLS:main[k]=[z[k] for z in records]
    ans=zurich_summary(main,pairs)
    prev=norm["panels"]["joint"]["conditional"]
    assert abs(ans["mean"]["local_H"]-(prev["mean_H1"]+prev["mean_H2"])/2)<1e-10
    return {"archive_sha256":ARCHIVE_SHA,"parent_replay":parent["primary"],"all_quartets_descriptive":ans,
            "strict_descriptive":zurich_summary(main.loc[main.strict],pairs)}

def self_test():
    # Pure synthetic contrasts: stable, reversed, common shift and
    # orthogonal CDF contrasts. These are not empirical observations.
    for x,want in [([[0],[2],[0],[2]],(0,2,2,0,0)),
                   ([[0],[2],[2],[0]],(2,0,2,0,2)),
                   ([[0],[2],[1],[3]],(1,2,2,.5,.5)),
                   ([[0],[2],[4],[6]],(4,4,2,3,1)),
                   ([[0],[0],[1],[1]],(1,1,0,1,0))]:
        z=scalar(x);assert np.allclose([z[k] for k in COLS[:5]],want)
        assert np.allclose(list(z.values()),list(scalar([x[2],x[3],x[0],x[1]]).values()))
    rng=np.random.default_rng(SEED)
    for _ in range(250):
        x=[rng.normal(size=rng.integers(1,9)) for i in range(4)]
        z=scalar(x);v=scalar([x[0],x[1],x[3],x[2]])
        assert np.isclose(z["same_H"],v["swap_H"]) and np.isclose(z["common_shift"],v["common_shift"])
        assert np.isclose(z["signed_gain"],-v["signed_gain"])
    print("FD_ABSOLUTE_ALIGNMENT_GEOMETRY_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    e=europe();print("FD_ABSOLUTE_ALIGNMENT_EUROPE",json.dumps(e,allow_nan=False),flush=True)
    z=zurich()
    out={"europe":e,"zurich":z,"scope":"Post-result absolute same-plant half-energy versus within-site plant separation; exact pool-shift/contrast-change accounting; no equivalence, causal or island claim."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ABSOLUTE_ALIGNMENT_GEOMETRY_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
