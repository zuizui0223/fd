#!/usr/bin/env python3
"""Nested genus-by-coverage reference for the morphology-climate differential."""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_roster_climate_space import (
    ROOT,SCHEMA,acquire,distributions,make_bins,pair_distances,site_matrix,
    metrics,union,constrained_bank,AXES,KEYS,DRAWS,SEED,EPS,
    roster_census,load_traits,corrected_traits,scope,components,prepare_network,
    BASE,SOURCES,PLANT,download,assign_genus,means,cluster_infer,support
)
from external_macro_genus_conditioned_buffering import genus_risk
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/roster_climate_space_from_verified_job_log.json"
NEST_SEED=SEED+2701

def labels(local,dist):
    has=np.array([int(n in dist) for n in local],int)
    _,genus=np.unique([n.split()[0] for n in local],return_inverse=True)
    nested=2*genus+has
    return has,genus,nested

def collect(net,traits,tax,dist,masks,pair,eligible):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(traits)&net.name.map(fm).eq(net.family)]
    want={}
    for row in eligible.itertuples(index=False):
        want.setdefault((row.study,row.year,row.site),{})[row.plant]=row.roster
    rng=np.random.default_rng(SEED);nrng=np.random.default_rng(NEST_SEED)
    rows=[];diag=collections.Counter();split=[]
    for (study,year,lat,lon),s in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        site=(lat,lon);key=(study,year,site)
        if key not in want:continue
        e=s[[PLANT,"name"]].drop_duplicates()
        local=sorted(e.name.unique());ix={n:i for i,n in enumerate(local)}
        plant_rosters=e.groupby(PLANT).name.agg(set).to_dict()
        plants=sorted(plant_rosters)
        rr=[{ix[v] for v in plant_rosters[p]} for p in plants]
        has,genus,nested=labels(local,dist)
        pool=[n for n in local if n in dist];pi={ix[n]:i for i,n in enumerate(pool)}
        assert len(pool)>=5
        D=site_matrix(pool,pair);scale=D.sum((0,1))/(len(pool)*(len(pool)-1))
        vals=np.array([traits[n] for n in pool])
        if scale[0]<=EPS or scale[1]<=EPS:
            diag["degenerate_sites"]+=1;diag["degenerate_records"]+=len(want[key]);continue
        pool_range=float(np.ptp(vals));assert pool_range>EPS
        bits=[masks[n] for n in pool];nb=union(bits).bit_count()
        full,fi=constrained_bank(rr,has,rng,DRAWS)
        fixed,ni=constrained_bank(rr,nested,nrng,DRAWS)
        diag["simulated_sites"]+=1
        for k,v in fi.items():diag["full_"+k]+=v
        for k,v in ni.items():diag["nested_"+k]+=v
        diag["nested_frozen_sites"]+=int(ni["sample_changes"]==0)
        for p,a,bb,cc in zip(plants,rr,zip(*full),zip(*fixed)):
            if p not in want[key]:continue
            assert {local[j] for j in a}==want[key][p]
            assert len(a)>=3 and all(has[j] for j in a)
            assert all(all(has[j] for j in z) for z in (*bb,*cc))
            a0={pi[j] for j in a};b0=[{pi[j] for j in z} for z in bb];c0=[{pi[j] for j in z} for z in cc]
            o=metrics([a0],D,scale,bits,vals,nb,pool_range)[0]
            b=metrics(b0,D,scale,bits,vals,nb,pool_range)
            h=metrics(c0,D,scale,bits,vals,nb,pool_range)
            f=b.mean(0);n=h.mean(0)
            risk=float(genus_risk([a],genus)[0])
            assert np.allclose(genus_risk(cc,genus),risk,rtol=0,atol=1e-12)
            row=dict(study=study,year=int(year),site=site,plant=p,degree=len(a),
                     full_changed=float(any(a!=z for z in bb)),nested_changed=float(any(a!=z for z in cc)),
                     risk_obs=risk,risk_full=float(genus_risk(bb,genus).mean()),risk_nested=risk)
            for k,ov,fv,qv in zip(KEYS,o,f,n):
                row.update({k+"_obs":float(ov),k+"_full":float(fv),k+"_nested":float(qv),
                            k+"_gain":float(fv-ov),k+"_allocation":float(fv-qv),k+"_residual":float(qv-ov)})
                assert abs((fv-ov)-(fv-qv)-(qv-ov))<1e-12
            for k in ("gain","allocation","residual"):
                row["differential_"+k]=row["itd_"+k]-row["thermal_"+k]
            assert abs(row["differential_gain"]-row["differential_allocation"]-row["differential_residual"])<1e-12
            z=h[:DRAWS//2].mean(0)-h[DRAWS//2:].mean(0)
            split.append(abs(z[0]-z[1]))
            rows.append(row)
    assert len(rows)+diag["degenerate_records"]==len(eligible)
    diag["median_nested_differential_split_half_gap"]=float(np.median(split)) if split else None
    return pd.DataFrame(rows),dict(diag)

def panel(r,mp):
    if r.empty:return {"status":"no_rows","supported":False}
    sup=support(r,mp)
    if not (sup["groups"]>=10 and sup["plants"]>=50 and sup["genera"]>=20 and sup["sites"]>=30):
        return {"status":"support_gate_failed","support":sup,"supported":False}
    cols=[k+s for k in KEYS for s in ("_obs","_full","_nested","_gain","_allocation","_residual")]
    cols+=["differential_gain","differential_allocation","differential_residual","full_changed","nested_changed","risk_obs","risk_full","risk_nested"]
    z=means(r,cols)
    assert abs(z["differential_gain"]-z["differential_allocation"]-z["differential_residual"])<1e-10
    def infer(o,n,g):
        t=r.assign(size_obs=r[o],size_null=r[n],size_gain=r[g])
        i=cluster_infer(t,mp,site_columns=("study","year","site"))
        assert abs(i["estimate"]-z[g])<1e-10
        return i
    primary=infer("thermal_allocation","itd_allocation","differential_allocation")
    residual=infer("thermal_residual","itd_residual","differential_residual")
    return {"status":"estimated","support":sup,"means":z,"allocation_primary":primary,
            "residual_descriptive":residual,
            "allocation_over_total":z["differential_allocation"]/z["differential_gain"] if abs(z["differential_gain"])>EPS else None,
            "supported":bool(primary["supported"])}

def self_test():
    ns=["a x","a y","b x","b y","c x"];d={n:{} for n in ns[:-1]}
    h,g,z=labels(ns,d);a=[{0,2,4},{1,3},{0,3},{1,2}]
    bank,info=constrained_bank(a,z,np.random.default_rng(11),40)
    assert info["movable_blocks"]==2
    assert all(np.allclose(genus_risk(b,g),genus_risk(a,g)) for b in bank)
    assert all([sum(h[j] for j in r) for r in b]==[sum(h[j] for j in r) for r in a] for b in bank)
    assert np.isclose((.9-.7)-(.98-.95),(.9-.71)-(.98-.96)+(.71-.7)-(.96-.95))
    print("FD_MACRO_ROSTER_GENUS_CLIMATE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    schema=json.loads(SCHEMA.read_text())["result"]["source"]
    data,receipt=acquire()
    assert receipt["version_id"]==schema["version_id"]=="229629" and receipt["member_pins"]==schema["member_pins"]
    dist,census=distributions(data);assert census==old["distribution_census"]
    masks,bc=make_bins(data,dist);assert bc==old["joint_bin_census"];del data
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["trait_pins"] and npins==old["network_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    pair,_=pair_distances(itd,dist);panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,{"STI":dist,"SCI":dist});r,na=assign_genus(r)
        eligible=r.loc[r.site_coverage&r.sti_complete].copy();par=old["panels"][label]
        assert support(eligible,mp)==par["original_support"]
        z,di=collect(net,itd,tax,dist,masks,pair,eligible);z,nm=assign_genus(z)
        assert len(z)==par["primary"]["support"]["records"]
        assert di["simulated_sites"]==par["simulation"]["simulated_sites"]
        for k in ("movable_blocks","fixed_blocks","sample_changes"):
            assert di["full_"+k]==par["simulation"][k]
        rep=means(z,[k+s for k in KEYS for s in ("_obs","_full","_gain")]+["differential_gain","full_changed"])
        for k,x in rep.items():
            parent=("changed" if k=="full_changed" else k.replace("_full","_ref"))
            assert abs(x-par["primary"]["means"][parent])<1e-10,(k,x,par["primary"]["means"][parent])
        ans={"network":flow,"name_audit":nm,"parent_replay":rep,"simulation":di,"primary":panel(z,mp),
             "degree_ge4_descriptive":panel(z.loc[z.degree.ge(4)],mp)}
        if label=="validation":ans["exclude_discovery_linked_descriptive"]=panel(z.loc[~z.study.map(mp).isin(disc)],mp)
        panels[label]=ans
        print("FD_MACRO_ROSTER_GENUS_CLIMATE_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    out={"source_receipt":receipt,"trait_pins":pins,"network_pins":npins,"distribution_census":census,
         "joint_bin_census":bc,"panels":panels,"primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Nested genus-by-coverage allocation of whole-roster differential; exact arithmetic contrast, not causal mediation, climate equivalence, observed response or continuous hypervolume."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_ROSTER_GENUS_CLIMATE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
