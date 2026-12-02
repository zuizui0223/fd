#!/usr/bin/env python3
"""Nested reference: hold each plant's visitor-genus counts and all species degrees."""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_trait_loss_buffering import (
    ROOT,metrics,means,load_traits,corrected_traits,scope,components,cluster_infer,
    prepare_network,BASE,SOURCES,PLANT,download,simulate,DRAWS,SEED,assign_genus
)
from external_euppollnet_curveball import margin
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json"
COLOSS=ROOT/"results/20261202_external_macro_trait_loss/genus_coloss_from_verified_job_log.json"
EPS=1e-12

def constrained_bank(rows,genus,rng,draws=DRAWS):
    # Each genus induces a disjoint visitor-column block. Its nonzero
    # plant degrees and species degrees are fixed. The Cartesian product
    # of those ensembles is the genus-count-conditioned ensemble.
    out=[[set() for _ in rows] for _ in range(draws)]
    blocks=collections.defaultdict(dict)
    for i,r in enumerate(rows):
        for j in r:blocks[int(genus[j])].setdefault(i,set()).add(j)
    movable=0;changes=0;fixed=0
    for g,rr in sorted(blocks.items()):
        ii=sorted(rr);a=[rr[i] for i in ii]
        # A binary margin configuration admits a legal trade iff there
        # exist two rows each with a species not shared by the other.
        can=any(bool(x-y) and bool(y-x) for i,x in enumerate(a) for y in a[i+1:])
        if can:
            z,info=simulate(a,draws,rng);movable+=1;changes+=info["sample_changes"]
        else:
            z=[a]*draws;fixed+=1
        for s,b in zip(out,z):
            for i,x in zip(ii,b):s[i].update(x)
    orig=margin(rows)
    gc=lambda x: [collections.Counter(int(genus[j]) for j in r) for r in x]
    want=gc(rows)
    for z in out:
        assert margin(z)==orig and gc(z)==want
    return [[frozenset(x) for x in z] for z in out],{"movable_blocks":movable,"fixed_blocks":fixed,"sample_changes":changes}

def genus_risk(rosters,genus):
    return np.array([.5**len({int(genus[j]) for j in r}) for r in rosters])

def collect(d,traits,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(traits)&d.name.map(fm).eq(d.family)]
    names=sorted(q.name.unique());ix={s:i for i,s in enumerate(names)}
    T=np.array([traits[n] for n in names]);_,genus=np.unique([n.split()[0] for n in names],return_inverse=True)
    rng=np.random.default_rng(SEED);nested_rng=np.random.default_rng(SEED+1307)
    rows=[];diag=collections.Counter();half=[];frozen=0
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for site,s in g.groupby(["Latitude","Longitude"],sort=True):
            e=s[[PLANT,"name"]].drop_duplicates()
            if e[PLANT].nunique()<5 or e.name.nunique()<5:continue
            pp=e.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[n] for n in pp[p]} for p in plants]
            # Reuse original full-bank traversal even if no core record.
            sim,_=simulate(rr,DRAWS,rng);diag["eligible_sites"]+=1
            if not any(len(a)>=3 for a in rr):continue
            nested,info=constrained_bank(rr,genus,nested_rng);diag.update(info)
            diag["sites_with_core_rosters"]+=1
            frozen+=int(info["sample_changes"]==0)
            for p,a,b,h in zip(plants,rr,zip(*sim),zip(*nested)):
                if len(a)<3:continue
                obs=metrics([a],T)[0];full=metrics(b,T);fixed=metrics(h,T)
                o,n,f=map(float,(obs[2],full[:,2].mean(),fixed[:,2].mean()))
                risk=float(genus_risk([a],genus)[0]);nr=float(genus_risk(b,genus).mean())
                assert np.allclose(genus_risk(h,genus),risk,rtol=0,atol=1e-12)
                gap=float(n-o);allocation=float(n-f);residual=float(f-o)
                assert abs(gap-allocation-residual)<1e-12
                half.append(abs(fixed[:DRAWS//2,2].mean()-fixed[DRAWS//2:,2].mean()))
                rows.append(dict(study=study,year=int(year),site=site,plant=p,degree=len(a),
                    pair_obs=float(obs[0]),pair_null=float(full[:,0].mean()),
                    gap_obs=o,gap_full=n,gap_fixed=f,total_gain=gap,allocation_gain=allocation,residual_gain=residual,
                    risk_obs=risk,risk_full=nr,risk_fixed=risk,risk_excess=risk-nr,
                    both_positive=float(gap>EPS and risk-nr>EPS),allocation_positive=float(allocation>EPS),
                    any_nested_roster_change=any(a!=z for z in h)))
    return pd.DataFrame(rows),dict(diag,linked_visits=len(q),linked_species=len(names),
        frozen_nested_sites=frozen,median_nested_gap_split_half=float(np.median(half)) if half else None)

def panel(r,mp):
    if r.empty:return {"status":"no_rows","supported":False}
    keys=["pair_obs","pair_null","gap_obs","gap_full","gap_fixed","total_gain","allocation_gain","residual_gain",
          "risk_obs","risk_full","risk_fixed","risk_excess","both_positive","allocation_positive","any_nested_roster_change"]
    z=means(r,keys)
    assert abs(z["total_gain"]-z["allocation_gain"]-z["residual_gain"])<1e-10
    assert abs(z["risk_fixed"]-z["risk_obs"])<1e-10
    def infer(a,b,k):
        s=r.assign(size_obs=r[a],size_null=r[b],size_gain=r[k])
        i=cluster_infer(s,mp,site_columns=("study","year","site"))
        assert abs(i["estimate"]-z[k])<1e-10
        return i
    i=infer("gap_fixed","gap_full","allocation_gain")
    residual=infer("gap_obs","gap_fixed","residual_gain")
    return {"means":z,"allocation_inference":i,"residual_descriptive_inference":residual,
            "allocation_over_total":z["allocation_gain"]/z["total_gain"] if abs(z["total_gain"])>EPS else None,
            "raw_rows_both_absolute_gain_and_risk_excess_positive":int(((r.total_gain>EPS)&(r.risk_excess>EPS)).sum()),
            "supported":bool(i["supported"])}

def self_test():
    # Two genera with exchangeable species and one fixed singleton block.
    g=np.array([0,0,1,1,2]);a=[{0,2,4},{1,3},{0,3},{1,2}]
    z,di=constrained_bank(a,g,np.random.default_rng(43),draws=40)
    assert len(z)==40 and di["movable_blocks"]==2
    assert any(z0!=[frozenset(x) for x in a] for z0 in z)
    assert all(np.allclose(genus_risk(s,g),genus_risk(a,g)) for s in z)
    # Identical genus rosters but differing ITD gap can arise.
    t=np.array([0.,2.,.1,3.,7.])
    assert not np.isclose(metrics([{0,2,4}],t)[0,2],metrics([{1,2,4}],t)[0,2])
    print("FD_MACRO_GENUS_CONDITIONED_BUFFERING_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"];co=json.loads(COLOSS.read_text())["result"]
    tax,m,_,pins=load_traits();traits,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["source_pins"]==co["source_pins"] and npins==old["network_source_pins"]==co["network_source_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        rows,diag=collect(net,traits,tax);r,na=assign_genus(rows)
        parent=old["panels"][label]["degree_ge3"];risk=co["panels"][label]["degree_ge3_descriptive"]["means"]
        assert len(r)==parent["support"]["records"]
        for k in ("eligible_sites","linked_visits","linked_species"):assert diag[k]==old["panels"][label]["network"][k]
        vals=means(r,["pair_obs","pair_null","gap_obs","gap_full","total_gain","risk_obs","risk_full","risk_excess"])
        for k,j in (("pair_obs","pair_obs"),("pair_null","pair_null"),("gap_obs","50_obs"),("gap_full","50_null"),("total_gain","50_gain")):
            assert abs(vals[k]-parent["means"][j])<1e-10
        for k,j in (("risk_obs","risk50_genus_obs"),("risk_full","risk50_genus_ref"),("risk_excess","excess_risk")):
            assert abs(vals[k]-risk[j])<1e-10
        z={"network":diag,"name_audit":na,"parent_replay":vals,"primary":panel(r,mp),
           "degree_ge4_descriptive":panel(r.loc[r.degree.ge(4)],mp)}
        if label=="validation":z["exclude_discovery_linked_descriptive"]=panel(r.loc[~r.study.map(mp).isin(disc)],mp)
        panels[label]=z
        print("FD_MACRO_GENUS_CONDITIONED_BUFFERING_PANEL",label,json.dumps(z,allow_nan=False),flush=True)
    out={"source_pins":pins,"network_source_pins":npins,"panels":panels,
         "primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Post-result nested genus-count allocation reference, same degree>=3 rosters and signed genus shock risk replay. Arithmetic, not causal mediation or observed pollination."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_GENUS_CONDITIONED_BUFFERING_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
