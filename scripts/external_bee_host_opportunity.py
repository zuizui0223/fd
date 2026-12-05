#!/usr/bin/env python3
"""Cross-provenance bee host identity and native-flora opportunity diagnostic."""
import argparse,collections,json
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_joint_local_partner_overlap import (
 ROOT,bee_frame,BASE,SOURCES,download,scope,components,prepare_network,PLANT,name,
 support,gate,sample,weights,PRED)
from external_joint_common_record_grid import make_sites_named,PARENT
from external_joint_common_tdwg_geography import floral_with_regions,geometry,assign
from external_bee_partner_climate import climate_data,prepare as climate_prepare,EXTRA,self_test as parent_test

CLIMATE_RECEIPT=ROOT/"results/20261203_regional_lineage_shock/bee_partner_climate_verified_job_log.json"
MARGINS=("log_donor_hosts_min","log_donor_hosts_max","native_host_fraction_min","native_host_fraction_max")
HOST=("donor_host_overlap","native_opportunity_overlap_delta")
COLS=PRED+EXTRA+MARGINS+HOST
DIMS=(len(PRED)+len(EXTRA)+len(MARGINS),len(COLS)-1,len(COLS))
MIN_DONOR_GROUPS=2
MIN_HOSTS=3
MIN_NATIVE_HOSTS=2
def donors(net,bee,plant,tax,itd,mp):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(bee[0])&net.name.isin(itd)&net.name.map(fm).eq(net.family)].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)&q.plant.isin(plant[0])].copy()
    q["component"]=q.Study_id.map(mp);assert q.component.notna().all()
    edge=q[["component","name","plant"]].drop_duplicates()
    bank=collections.defaultdict(dict)
    for (bee_name,group),z in edge.groupby(["name","component"]):
        bank[bee_name][group]=frozenset(z.plant)
    return dict(bank),{"source_link_rows":len(q),"distinct_component_bee_plant_links":len(edge),"bee_species":len(bank),"plant_species":int(edge.plant.nunique()),"donor_groups":int(edge.component.nunique())}
def sor(a,b):
    return 2*len(a&b)/(len(a)+len(b))
def profiles(bank,pools):
    @lru_cache(maxsize=None)
    def get(bee,exclude,region):
        z=[v for g,v in bank.get(bee,{}).items() if g not in exclude]
        if len(z)<MIN_DONOR_GROUPS:return None,"donor_group"
        a=frozenset().union(*z)
        if len(a)<MIN_HOSTS:return None,"donor_hosts"
        b=a&pools[region]
        if len(b)<MIN_NATIVE_HOSTS:return None,"native_hosts"
        return (a,b),"ok"
    return get
def restrict(sites,get,outer=None):
    out=[];flow=collections.Counter(parent_sites=len(sites))
    for s in sites:
        region=s["region"]
        if region is None:
            flow["site_region_unresolved"]+=1;continue
        excluded=frozenset([s["group"]]) if outer is None else frozenset([s["group"],outer])
        ij,X,ids=s["pairs"]["bee"];used=[];extra=[]
        for k,(a,b) in enumerate(ids):
            u,reason=get(a,excluded,region)
            if u is None:
                flow["pair_"+reason]+=1;continue
            v,reason=get(b,excluded,region)
            if v is None:
                flow["pair_"+reason]+=1;continue
            x,y=u;w,z=v
            r=sorted([np.log(len(x)),np.log(len(w))])
            f=sorted([len(y)/len(x),len(z)/len(w)])
            o=sor(x,w);p=sor(y,z)
            used.append(k);extra.append([*r,*f,o,p-o])
        if len(used)<3:
            flow["sites_below_three_pairs"]+=1;continue
        old=s["out"]["bee"]
        new=s|{"pairs":s["pairs"].copy(),"out":s["out"].copy(),"climate":s["climate"][used],"host":np.asarray(extra,float)}
        new["pairs"]["bee"]=(ij[used],X[used],[ids[k] for k in used])
        new["out"]["bee"]={"obs":old["obs"][used],"ref":[v[used] for v in old["ref"]]}
        out.append(new)
    flow["matched_sites"]=len(out)
    flow["matched_pair_rows"]=sum(len(s["pairs"]["bee"][2]) for s in out)
    return out,dict(flow)
def arrays(sites,repeat):
    rec=collections.Counter(p for s in sites for p in s["pairs"]["bee"][2])
    rows=[]
    for s,w in zip(sites,weights(sites)):
        _,x,ps=s["pairs"]["bee"];a=np.column_stack([x,s["climate"],s["host"]])
        z=s["out"]["bee"];ref=np.mean(z["ref"],axis=0)
        y=np.column_stack([z["obs"],ref,z["obs"]-ref,*z["ref"]])
        v=np.array([1/rec[p] for p in ps]) if repeat else np.ones(len(ps));v/=v.sum()
        rows.append((s["group"],a-v@a,y-v@y,v*w))
    return rows
def regression(rows,d):
    if not rows:return None
    x=np.concatenate([a[:,:d]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    # Host predictor must vary in model that includes it.
    if not ok[len(PRED)-1] or (d>DIMS[0] and not ok[DIMS[0]:].all()):return None
    z,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    b=np.zeros((d,y.shape[1]));b[ok]=z/sc[ok,None]
    assert np.max(np.abs(b[:,0]-b[:,1]-b[:,2]))<1e-8
    return b
def score(rows,b,d):
    v=sum(float(w@((y[:,2]-a[:,:d]@b[:,2])**2)) for _,a,y,w in rows)
    return v/sum(float(w.sum()) for _,a,y,w in rows)
def train_gate(sites):
    s=support(sites,"bee")
    return s["sites"]>=30 and s["groups"]>=8 and s["carriers"]>=50 and s["genera"]>=20 and s["unique_pairs"]>=100
def nested(sites,get,repeat):
    groups=sorted({s["group"] for s in sites});out=[];fails=collections.Counter();test_union=[]
    for g in groups:
        # For EVERY training observation, both outer test component and its
        # own component excluded from the training-derived host sets.
        train,_=restrict([s for s in sites if s["group"]!=g],get,g)
        test,_=restrict([s for s in sites if s["group"]==g],get,g)
        if not train_gate(train):
            fails["training_support"]+=1;continue
        if not test:
            fails["test_support"]+=1;continue
        tr=arrays(train,repeat);te=arrays(test,repeat)
        b=[regression(tr,d) for d in DIMS]
        if any(x is None for x in b):
            fails["rank"]+=1;continue
        out.append([score(te,x,d) for x,d in zip(b,DIMS)])
        test_union.extend(test)
    su=support(test_union,"bee")
    z={"valid_outer_groups":len(out),"candidate_outer_groups":len(groups),"failures":dict(fails),"scored_support":su,"status":"insufficient_nested_support"}
    if len(out)!=len(groups) or not gate(su):return z
    a=np.asarray(out)
    return z|{"status":"descriptive_cross_component_prediction","group_equal_mse":dict(zip(("baseline","donor","native"),a.mean(0).tolist())),
        "donor_gain":float((a[:,0]-a[:,1]).mean()),"native_increment":float((a[:,1]-a[:,2]).mean()),
        "full_gain":float((a[:,0]-a[:,2]).mean()),"groups_improved_donor":int((a[:,0]>a[:,1]).sum()),"groups_improved_native_increment":int((a[:,1]>a[:,2]).sum())}
def summarize(sites,get,repeat):
    s=support(sites,"bee");out={"support":s,"status":"insufficient_support","inverse_recurrence":repeat}
    if not gate(s):return out
    mov=[a for a in sites if a["movable"]]
    if len(mov)<30 or len({a["group"] for a in mov})<10:return out|{"status":"reference_mobility_failed"}
    rows=arrays(sites,repeat);b=[regression(rows,d) for d in DIMS]
    if any(x is None for x in b):return out|{"status":"rank_failure"}
    sd=np.sqrt(sum(((x*x)*w[:,None]).sum(0) for _,x,y,w in rows))
    chain=[]
    for d,z in zip(DIMS,b):
        dd=abs(z[len(PRED)-1,3]-z[len(PRED)-1,4])
        cc=np.abs((z[len(PRED):,3]-z[len(PRED):,4])*sd[len(PRED):d])
        chain.append(float(max(dd,*cc)))
    out["max_chain_disagreement"]=chain
    if max(chain)>.025:return out|{"status":"chain_agreement_failure"}
    labels=("baseline","donor","native")
    out.update(status="descriptive",coefficients={k:{m:dict(zip(COLS[:d],z[:,i].tolist())) for i,m in enumerate(("observed","reference","residual"))} for k,d,z in zip(labels,DIMS,b)})
    # Rebuild donor predictors for all remaining components in each deletion.
    loo=[];groups=sorted({a["group"] for a in sites})
    for g in groups:
        zz,_=restrict([a["_original"] for a in sites if a["group"]!=g],get,g)
        if not zz:continue
        a=regression(arrays(zz,repeat),DIMS[-1])
        if a is not None:loo.append(a[:,2])
    out["leave_group_valid"]=len(loo)
    if len(loo)==len(groups):
        aa=np.asarray(loo);out["delete_group_ranges"]={k:[float(aa[:,i].min()),float(aa[:,i].max())] for i,k in enumerate(COLS)}
    return out
def run_panel(sites,bank,pools):
    get=profiles(bank,pools);a,flow=restrict(sites,get)
    # Keep original full climate-supported rows to reconstruct donor
    # features without inheriting any earlier host-based row selection.
    originals={s["key"]:s for s in sites}
    for z in a:z["_original"]=originals[z["key"]]
    su=support(a,"bee")
    out={"flow":flow,"support":su,"status":"insufficient_support"}
    if not gate(su):return out
    out["status"]="common_support"
    for label,repeat in (("equal_pair",False),("inverse_recurrence",True)):
        q=summarize(a,get,repeat)
        if q["status"]=="descriptive":q["nested_prediction"]=nested(sites,get,repeat)
        out[label]=q
    return out
def self_test():
    parent_test()
    bank={"a":{"g1":frozenset(["x","y"]),"g2":frozenset(["z"]),"g3":frozenset(["w"])},
          "b":{"g1":frozenset(["y","z"]),"g2":frozenset(["v"]),"g3":frozenset(["x"])}}
    get=profiles(bank,{"r":frozenset(["x","y","z"])})
    p,status=get("a",frozenset(["g3"]),"r");assert status=="ok" and p[0]==frozenset(["x","y","z"])
    assert get("a",frozenset(["g2","g3"]),"r")[1]=="donor_group"
    assert sor({"a","b"},{"b","c"})==.5
    rng=np.random.default_rng(20261206);n=100;d=len(COLS);x=rng.normal(size=(n,d));y=x@rng.normal(size=d);r=x@rng.normal(size=d)
    z=regression([("test",x,np.column_stack([y+r,r,y,r,r]),np.ones(n)/n)],d)
    assert z is not None and np.max(np.abs(z[:,0]-z[:,1]-z[:,2]))<1e-8
    print("FD_BEE_HOST_OPPORTUNITY_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();self_test()
    prev=json.loads(PARENT.read_text())["result"];old=json.loads(CLIMATE_RECEIPT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);bee,tax,itd,br=bee_frame()
        tree,codes,gr=geometry(w)
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"] and br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    clim,cr=climate_data(bee,prev)
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites_named(val,bee,plant,tax,itd,mp)
    assert flow==prev["panels"]["validation"]["flow"]
    disc={mp[s] for s in sa["discovery_study_ids"]}
    strict=[s for s in sites if s["group"] not in disc]
    cl,clflow=climate_prepare(sites,clim);cs,csflow=climate_prepare(strict,clim)
    assert clflow==old["panels"]["validation"]["flow"] and csflow==old["panels"]["validation_excluding_discovery_linked"]["flow"]
    assert support(cl,"bee")==old["panels"]["validation"]["support"] and support(cs,"bee")==old["panels"]["validation_excluding_discovery_linked"]["support"]
    # Sample exact full climate-supported web reference once. For strict
    # scope its deterministic site seed and full pair rows are identical.
    for s in cl:sample(s)
    ref={s["key"]:s for s in cl}
    for s in cs:
        q=ref[s["key"]];assert s["pairs"]["bee"][2]==q["pairs"]["bee"][2]
        s["out"]=q["out"];s["movable"]=q["movable"]
    pools={r:frozenset(n for n,k in zip(plant[0],v) if k) for r,v in zip(regions,plant[3])}
    for group in (cl,cs):
        loc,diag=assign(tree,codes,[[s["key"][3],s["key"][2]] for s in group])
        for s,r in zip(group,loc):s["region"]=r if r in pools else None
    bank,bd=donors(val,bee,plant,tax,itd,mp)
    bs,sd=donors(val.loc[~val.Study_id.map(mp).isin(disc)],bee,plant,tax,itd,mp)
    out={"parent_climate_replayed":True,"source_pins":{"plant":pr,"bee":br,"network":pins,"climate":cr,"geometry":gr},
      "donor_support":{"validation":bd,"strict":sd},"panels":{"validation":run_panel(cl,bank,pools),"validation_excluding_discovery_linked":run_panel(cs,bs,pools)},
      "training_exclusion":"Outer test group excluded from all donor profiles, also exclude each observation's own group; no source or spatial independence claim.",
      "native_range_proxy_not_local_availability":True,"taxonomic_genus_family_not_phylogenetic_distance":True,
      "no_causal_mediation_actual_function_or_raw_rows":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_HOST_OPPORTUNITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
