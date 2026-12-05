#!/usr/bin/env python3
"""Common geographic grain and source-record sensitivity for reciprocal partner overlap.

A separate, post-result diagnostic; no prior endpoint or threshold changed.
Training provenance groups are disjoint from the focal group, but locations
may overlap and data come from the same compilation. No independent validation.
"""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from pyproj import Transformer
from external_joint_local_partner_overlap import (
    ROOT,PLANT,name,index_geo,near_pairs,floral,bee_frame,BASE,SOURCES,download,
    scope,components,prepare_network,complementarity,support,gate,sample,both,
    PRED,DRAWS,CHAINS,SEED,self_test as parent_test)
PARENT=ROOT/"results/20261203_regional_lineage_shock/joint_local_partner_overlap_verified_job_log.json"
GRID_METRES=500000
MIN_TRAIN_BLOCKS=10
MIN_BLOCK_WEBS=2
MIN_RECORD_BLOCKS=2
ROLES=("bee","plant")
# Exact prior admission with the two full carrier name vectors retained
# transiently for record-matrix construction. No raw names exported.
def make_sites_named(net,bee,plant,tax,itd,mp):
    q=net.loc[net.group.eq("bee")&net.name.isin(itd)].copy()
    q=q.loc[q.name.map(tax.set_index("name").family.to_dict()).eq(q.family)].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)]
    bi,bg=index_geo(bee,set(q.name));pi,pg=index_geo(plant,set(q.plant))
    flow=collections.Counter(original_trait_linked_rows=len(q),exact_geo_bees=len(bi),exact_geo_plants=len(pi));sites=[]
    for (study,year,lat,lon),h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=h[["name","plant"]].drop_duplicates()
        if e.name.nunique()<5 or e.plant.nunique()<5:continue
        flow["original_carrier_eligible_sites"]+=1
        e=e.loc[e.name.isin(bi)&e.plant.isin(pi)]
        bs=sorted(e.name.unique());ps=sorted(e.plant.unique())
        if min(len(bs),len(ps))<5:flow["below_joint_carrier_minimum"]+=1;continue
        bidx={s:i for i,s in enumerate(bs)};pidx={s:i for i,s in enumerate(ps)}
        a=np.zeros((len(bs),len(ps)),np.int64)
        a[e.name.map(bidx).to_numpy(),e.plant.map(pidx).to_numpy()]=1
        B=near_pairs(bs,a.sum(1),bi,bg,len(ps));P=near_pairs(ps,a.sum(0),pi,pg,len(bs))
        if min(len(B[0]),len(P[0]))<3:flow["below_three_near_pairs_in_either_role"]+=1;continue
        sites.append({"key":(study,int(year),float(lat),float(lon)),"study":study,"group":mp[study],"year":int(year),"a":a,"names":{"bee":bs,"plant":ps},"pairs":{"bee":B,"plant":P}})
    flow["joint_supported_sites"]=len(sites)
    return sites,dict(flow)
def attach_blocks(sites):
    tf=Transformer.from_crs(4326,6933,always_xy=True)
    for s in sites:
        _,_,lat,lon=s["key"];x,y=tf.transform(lon,lat)
        assert np.isfinite([x,y]).all()
        s["block"]=(int(np.floor(x/GRID_METRES)),int(np.floor(y/GRID_METRES)))
def training(train):
    # Identical training blocks for both roles; only sites of other
    # provenance groups. Union over original common induced webs.
    by=collections.defaultdict(list)
    for s in train:by[s["block"]].append(s)
    use={k:v for k,v in sorted(by.items()) if len(v)>=MIN_BLOCK_WEBS}
    n=len(use);out={}
    if n<MIN_TRAIN_BLOCKS:return n,out
    for role in ROLES:
        sets=[set().union(*(set(s["names"][role]) for s in v)) for v in use.values()]
        ns=sorted(set().union(*sets))
        a=np.array([[s in z for s in ns] for z in sets],bool)
        m=a.sum(0);ok=(m>=MIN_RECORD_BLOCKS)&(m<=n-MIN_RECORD_BLOCKS)
        ns=[s for s,k in zip(ns,ok) if k];a=a[:,ok]
        if len(ns)<2:out[role]=({},np.zeros(0),np.zeros((0,0)));continue
        q,_,phi=complementarity(a);out[role]=({s:i for i,s in enumerate(ns)},q,phi)
    return n,out
def restricted_frame(sites):
    attach_blocks(sites)
    groups=sorted({s["group"] for s in sites})
    flow=collections.Counter(parent_sites=len(sites),parent_groups=len(groups))
    blocks=[];training_species={r:[] for r in ROLES};ext=[];common=[]
    for g in groups:
        train=[s for s in sites if s["group"]!=g];test=[s for s in sites if s["group"]==g]
        assert not {s["group"] for s in train}&{g}
        n,bank=training(train);blocks.append(n)
        if not bank:flow["groups_below_training_block_gate"]+=1;flow["sites_below_training_block_gate"]+=len(test);continue
        for r in ROLES:training_species[r].append(len(bank[r][0]))
        for s in test:
            pair_ext={};pair_common={}
            for r in ROLES:
                ij,X,ids=s["pairs"][r];idx,q,phi=bank[r]
                use=[i for i,(a,b) in enumerate(ids) if a in idx and b in idx]
                xx=X[use].copy();yy=xx.copy();pp=[ids[i] for i in use]
                for i,(a,b) in enumerate(pp):
                    ia,ib=idx[a],idx[b];lo,hi=sorted([q[ia],q[ib]])
                    yy[i,4:7]=[lo,hi,lo*hi];yy[i,-1]=phi[ia,ib]
                pair_ext[r]=(ij[use],xx,pp);pair_common[r]=(ij[use],yy,pp)
            if min(len(pair_ext[r][2]) for r in ROLES)<3:
                flow["sites_below_three_common_pairs_in_either_role"]+=1;continue
            ext.append(s|{"pairs":pair_ext});common.append(s|{"pairs":pair_common})
    flow["matched_sites"]=len(ext)
    assert len(ext)==len(common)
    return ext,common,dict(flow),{"training_blocks_per_heldout_group_sorted":sorted(blocks),
      "variable_training_species_counts_sorted":{r:sorted(v) for r,v in training_species.items()}}
def analyze(sites):
    ex,co,flow,counts=restricted_frame(sites)
    sp={r:support(ex,r) for r in ROLES}
    assert sp=={r:support(co,r) for r in ROLES}
    out={"status":"insufficient_common_support","flow":flow,"training_support":counts,"support":sp}
    if not all(gate(v) for v in sp.values()):return out
    # Same original full matrices, original chain seeds and pair rows.
    # Sample once and reuse identical outcome/reference values in both
    # regressions; only the three geographic marginal terms and geographic
    # complementarity differ between the matched models.
    for a,b in zip(ex,co):
        assert a["key"]==b["key"] and np.array_equal(a["a"],b["a"])
        for r in ROLES:
            assert a["pairs"][r][2]==b["pairs"][r][2] and np.array_equal(a["pairs"][r][0],b["pairs"][r][0])
        sample(a)
        b["out"]=a["out"];b["movable"]=a["movable"]
    out.update(status="common_frame_sampled",external_geography_same_support=both(ex),
               other_group_record_geography_same_support=both(co),
               changed_proposals=sum(s["changed_proposals"] for s in ex),
               total_proposals=sum(s["proposals"] for s in ex))
    return out
def self_test():
    parent_test()
    # Tiny synthetic block roster demonstrates independent group exclusion
    # and identical plant/bee denominator, with opposite-record pairs.
    s=[]
    for b in range(12):
        for k in range(2):
            s.append({"block":(b,0),"group":"train","names":{"bee":["a" if b<6 else "b","c"],"plant":["x" if b<6 else "y","z"]}})
    n,m=training(s);assert n==12
    for role,aa,bb in (("bee","a","b"),("plant","x","y")):
        i,q,phi=m[role];assert set(i)=={aa,bb} and abs(phi[i[aa],i[bb]]-1)<1e-12
    print("FD_JOINT_COMMON_RECORD_GRID_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    prev=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr=floral(w);bee,tax,itd,br=bee_frame()
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    # The Dryad archive packaging byte length may change; source members
    # and trait pins, not ZIP byte length, define the original input.
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"]
    assert br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    disc={mp[s] for s in sa["discovery_study_ids"]};panels={}
    for label,net in (("validation",val),("discovery",dis)):
        sites,flow=make_sites_named(net,bee,plant,tax,itd,mp)
        sp={r:support(sites,r) for r in ROLES}
        assert flow==prev["panels"][label]["flow"] and sp==prev["panels"][label]["support"]
        if not all(gate(v) for v in sp.values()):
            panels[label]={"status":"parent_support_failure","support":sp};continue
        panels[label]=analyze(sites)
        if label=="validation":
            strict=[s for s in sites if s["group"] not in disc]
            assert all(support(strict,r)==prev["panels"]["validation"]["exclude_discovery_linked"][r]["equal_pair"]["support"] for r in ROLES)
            panels["validation_excluding_discovery_linked"]=analyze(strict)
    out={"panels":panels,"projection":"EPSG:6933","grid_metres":GRID_METRES,
        "min_training_blocks":MIN_TRAIN_BLOCKS,"min_webs_per_training_block":MIN_BLOCK_WEBS,
        "min_record_and_nonrecord_blocks_per_species":MIN_RECORD_BLOCKS,
        "same_focal_pair_rows_and_degree_reference":True,"other_provenance_groups_only":True,
        "training_and_test_blocks_may_overlap":True,"same_compilation_not_independent_validation":True,
        "no_actual_occupancy_function_or_causal_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_JOINT_COMMON_RECORD_GRID_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
