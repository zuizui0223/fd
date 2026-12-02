#!/usr/bin/env python3
"""Conditional close-size candidate coverage under a specified thermal analog shift."""
import argparse,collections,itertools,json,math
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_macro_grid_genus_climate import grid_inputs,heldout_mask
from external_macro_climate_gradient import acquire_needed,grid_index,point_match
from external_macro_species_pool_genus_coherence import select
from external_macro_climate_distribution import (
    ROOT,csv,distributions,roster_census,load_traits,corrected_traits,scope,components,
    prepare_network,BASE,SOURCES,PLANT,download,assign_genus,means,cluster_infer,support
)
PARENT=ROOT/"results/20261202_external_macro_trait_loss/climate_distribution_from_verified_job_log.json"
POOL=ROOT/"results/20261202_external_macro_trait_loss/species_pool_genus_coherence_from_verified_job_log.json"
SHIFT=2.
TAU=float(np.log2(1.2))
EPS=1e-12

def limits(names,pres,temp,xy,blocks):
    # Compute outside-block-plus-buffer quantiles once per occupied block.
    out={}
    for b in sorted(set(map(tuple,blocks.tolist()))):
        m=heldout_mask(xy,b);t=temp[m];p=pres[m]
        counts=p.sum(0);z={}
        for j in np.flatnonzero(counts>=30):
            lo,hi=np.quantile(t[p[:,j]],[.05,.95])
            z[names[j]]=(float(lo),float(hi))
        out[b]=z
    return out

def any_survivor(n,L,m):
    """Conditional on focal in an exact-L simple random deletion of n."""
    assert 1<=L<n and 0<=m<n
    if m>L-1:return 1.
    return 1.-math.comb(L-1,m)/math.comb(n-1,m)

def candidates(roster,flagged,pool,itd):
    assert roster<=pool and 1<=len(flagged)<len(pool) and flagged<=pool
    targets=sorted(roster&flagged)
    result=[]
    for target in targets:
        other=roster-{target}
        close={n for n in other if abs(itd[n]-itd[target])<=TAU+EPS}
        result.append((len(close),float(bool(close-flagged)),any_survivor(len(pool),len(flagged),len(close)),
                       float(bool(other-flagged)),any_survivor(len(pool),len(flagged),len(other))))
    assert result
    a=np.asarray(result,float)
    return {"target_count":len(a),"informative_target_count":int((a[:,0]>0).sum()),
        "close_obs":float(a[:,1].mean()),"close_ref":float(a[:,2].mean()),
        "any_obs":float(a[:,3].mean()),"any_ref":float(a[:,4].mean())}

def prepare(net,itd,tax,dist,eligible,index,layer_block,limit):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(itd)&net.name.map(fm).eq(net.family)]
    want={}
    for row in eligible.itertuples(index=False):
        want.setdefault((row.study,row.year,row.site),{})[row.plant]=row.roster
    rows=[];flow=collections.Counter()
    for (study,year,lat,lon),s in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        site=(lat,lon);key=(study,year,site)
        if key not in want:continue
        focal=want[key];flow["original_sites"]+=1;flow["original_records"]+=len(focal)
        status,v=point_match(site,index)
        if status!="matched":
            flow["unmatched_sites"]+=1;flow["unmatched_records"]+=len(focal);continue
        layer,t,_=v;li=limit[layer_block[layer]]
        e=s[[PLANT,"name"]].drop_duplicates()
        ec=e.loc[e.name.isin(dist)];covered=set(ec.name)
        assert len(covered)>=5
        # Baseline is within the recorded central interval (not an
        # inferred actual tolerance); insufficient analogs are unknown.
        pool={n for n in covered if n in li and li[n][0]-EPS<=t<=li[n][1]+EPS}
        ep=ec.loc[ec.name.isin(pool)]
        if len(pool)<5 or ep[PLANT].nunique()<5 or len(pool)/len(covered)<.8 or len(ep)/len(ec)<.8:
            flow["failed_analog_site_coverage"]+=1;flow["failed_analog_site_records"]+=len(focal);continue
        flagged={n for n in pool if li[n][1]+EPS<t+SHIFT}
        flow["coverage_sites"]+=1
        if not flagged or flagged==pool:
            flow["uniform_status_sites"]+=1;flow["uniform_status_records"]+=len(focal);continue
        flow["mixed_status_sites"]+=1
        for p,a in focal.items():
            a=set(a)
            assert len(a)>=3 and a<=covered
            if not a<=pool:
                flow["incomplete_analog_roster"]+=1;continue
            if not a&flagged:
                flow["no_flagged_target"]+=1;continue
            # Candidate support only; no stress coverage outcome inspected.
            inf=sum(any(v!=n and abs(itd[v]-itd[n])<=TAU+EPS for v in a) for n in a&flagged)
            rows.append(dict(study=study,year=int(year),site=site,plant=p,degree=len(a),
                roster=frozenset(a),flagged=frozenset(flagged),pool=frozenset(pool),
                informative_targets=inf,flagged_targets=len(a&flagged),
                pool_flagged_fraction=len(flagged)/len(pool)))
    flow["eligible_records"]=len(rows)
    columns=["study","year","site","plant","degree","roster","flagged","pool","informative_targets","flagged_targets","pool_flagged_fraction"]
    return pd.DataFrame(rows,columns=columns),dict(flow)

def panel(r,itd,mp):
    sup=support(r,mp)
    i=r.loc[r.informative_targets.gt(0)]
    informative=support(i,mp)
    sup.update(informative_sites=informative["sites"],informative_groups=informative["groups"],
               flagged_targets=int(r.flagged_targets.sum()),informative_targets=int(r.informative_targets.sum()))
    gate=(sup["groups"]>=10 and sup["plants"]>=50 and sup["genera"]>=20 and sup["sites"]>=30
          and sup["informative_groups"]>=10 and sup["informative_sites"]>=30)
    out={"support":sup,"gate":bool(gate),"status":"support_gate_failed_no_effect","supported":False}
    if not gate:return out
    z=[candidates(a,f,p,itd) for a,f,p in zip(r.roster,r.flagged,r.pool)]
    a=r.reset_index(drop=True).join(pd.DataFrame(z))
    assert np.array_equal(a.informative_targets,a.informative_target_count)
    assert np.array_equal(a.flagged_targets,a.target_count)
    a["close_gain"]=a.close_obs-a.close_ref
    a["any_gain"]=a.any_obs-a.any_ref
    m=means(a,["close_obs","close_ref","close_gain","any_obs","any_ref","any_gain","pool_flagged_fraction"])
    # Inference helper uses a null-minus-observed sign. Reverse arguments
    # deliberately to give the registered analog minus random contrast.
    t=a.assign(size_obs=a.close_ref,size_null=a.close_obs,size_gain=a.close_gain)
    inf=cluster_infer(t,mp,site_columns=("study","year","site"))
    assert abs(inf["estimate"]-m["close_gain"])<1e-10
    ci=inf.get("crossed_component_plant_genus_ci");lc=inf.get("leave_component_range");lg=inf.get("leave_plant_genus_range")
    good=bool(inf["gate"] and ci and lc and lg and ((ci[0]>0 and lc[0]>0 and lg[0]>0) or (ci[1]<0 and lc[1]<0 and lg[1]<0)))
    out.update(status="estimated",means=m,inference_analog_minus_random=inf,supported=good)
    return out

def self_test():
    for n in range(3,8):
        for L in range(1,n):
            for m in range(n):
                z=[bool(set(range(m))-set(x)) for x in itertools.combinations(range(n-1),L-1)]
                assert np.isclose(any_survivor(n,L,m),np.mean(z))
    t={"a x":0.,"b x":.1,"c x":1.,"d x":2.}
    z=candidates({"a x","b x","c x"},{"a x","b x"},set(t),t)
    assert z["close_obs"]==0 and np.isclose(z["close_ref"],2/3) and z["any_obs"]==1.
    print("FD_MACRO_THERMAL_ANALOG_STRESS_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--out",type=Path);args=ap.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:ap.error("--out required")
    old=json.loads(PARENT.read_text())["result"];po=json.loads(POOL.read_text())["result"]
    data,receipt=acquire_needed();dist,census=distributions(data)
    assert census==old["distribution_census"]==po["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"]==po["trait_pins"]
    families,genus,fc,sup=select(tax,itd,dist)
    assert sup==po["support"] and fc==po["family_support"]
    names,pres,temp,rain,xy,blocks=grid_inputs(data,families)
    lay=csv(data["Aggregated_Data.csv"]).layer.to_numpy()
    layer_block={int(k):tuple(map(int,b)) for k,b in zip(lay,blocks)}
    lim=limits(names,pres,temp,xy,blocks);index=grid_index(data);del data,pres
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and npins==old["network_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,{"STI":dist,"SCI":dist});r,na=assign_genus(r)
        eligible=r.loc[r.site_coverage&r.sti_complete].copy();par=old["panels"][label]
        assert flow==par["network"] and len(r)==par["parent_records"]
        assert support(eligible,mp)==par["primary"]["support"]
        rr,di=prepare(net,itd,tax,dist,eligible,index,layer_block,lim)
        assert di["original_records"]==len(eligible)
        rr,nm=assign_genus(rr)
        # assign_genus sees a subset of already exact-name unique records.
        assert len(rr)==di["eligible_records"]
        ans={"parent_support":support(eligible,mp),"flow":di,"name_audit":nm,"primary":panel(rr,itd,mp)}
        if label=="validation":ans["exclude_discovery_linked_descriptive"]=panel(rr.loc[~rr.study.map(mp).isin(disc)],itd,mp)
        panels[label]=ans
        print("FD_MACRO_THERMAL_ANALOG_STRESS_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    result={"source_receipt":receipt,"trait_pins":pins,"network_pins":npins,"distribution_census":census,
        "shift_c":SHIFT,"close_itd_factor":1.2,"panels":panels,"primary_supported":panels["validation"]["primary"]["supported"],
        "scope":"Specified warm-edge analog flagging, not predicted species loss. Conditional size-close survivor coverage versus exact-count random deletion. Held-out observed climate ranges, no real future response or function."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_THERMAL_ANALOG_STRESS_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
