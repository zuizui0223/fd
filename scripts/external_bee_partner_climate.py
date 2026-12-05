#!/usr/bin/env python3
"""Spatially buffered climatic dissimilarity and local bee partner overlap.
Replay the same induced webs and degree-reference draws; do not rescue
failed common-grain two-role analysis or claim physiological niches.
"""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance
from external_joint_local_partner_overlap import (
 ROOT,floral,bee_frame,BASE,SOURCES,download,scope,components,prepare_network,
 support,gate,sample,weights,fit,panel,PRED,self_test as parent_test)
from external_joint_common_record_grid import make_sites_named,PARENT
from external_macro_climate_gradient import acquire_needed,grid_index,point_match
from external_macro_grid_genus_climate import grid_inputs,grid_centers
EXTRA=("thermal_w1_c","precip_w1_1000mm")
MIN_OUTSIDE=30
BLOCK=500000.
def climate_data(bee,prev):
    data,rec=acquire_needed()
    assert rec["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    fam=collections.defaultdict(list)
    for n in bee[0]:fam[bee[2][n]].append(n)
    names,pres,temp,rain,xy,blocks=grid_inputs(data,fam)
    assert names==sorted(bee[0]) and len(names)==770
    return (names,pres,temp,rain,blocks,grid_index(data),grid_centers(data)),rec
def prepare(sites,clim):
    names,pres,temp,rain,blocks,index,centers=clim
    ni={n:i for i,n in enumerate(names)}
    byblock={};flow=collections.Counter(parent_sites=len(sites))
    out=[]
    for s in sites:
        _,_,lat,lon=s["key"]
        status,match=point_match((lat,lon),index)
        if status!="matched":
            flow["unmatched_site_"+status]+=1;continue
        xy=centers.loc[match[0],["x","y"]].to_numpy(float)
        block=tuple(np.floor(xy/BLOCK).astype(int))
        if block not in byblock:
            outside=(np.abs(blocks-np.array(block)).max(1)>1)
            n=pres[outside].sum(0)
            byblock[block]=(outside,n,{})
        outside,n,cache=byblock[block]
        ij,X,ids=s["pairs"]["bee"];use=[];extra=[]
        for k,(a,b) in enumerate(ids):
            ia,ib=ni[a],ni[b]
            if min(n[ia],n[ib])<MIN_OUTSIDE:
                flow["pair_rows_below_outside_cells"]+=1;continue
            key=(ia,ib)
            if key not in cache:
                xa=outside&pres[:,ia];xb=outside&pres[:,ib]
                cache[key]=(float(wasserstein_distance(temp[xa],temp[xb])),
                            float(wasserstein_distance(rain[xa],rain[xb])/1000.))
            use.append(k);extra.append(cache[key])
        if len(use)<3:
            flow["sites_below_three_pairs"]+=1;continue
        z=s|{"pairs":s["pairs"].copy(),"climate":np.asarray(extra,float)}
        z["pairs"]["bee"]=(ij[use],X[use], [ids[k] for k in use])
        # Original full matrix and other-role indices retained. Seed and
        # chain trajectory unchanged; only the scored bee pair rows subset.
        out.append(z)
    flow["matched_sites"]=len(out)
    flow["matched_pair_rows"]=sum(len(s["pairs"]["bee"][2]) for s in out)
    return out,dict(flow)
def arrays(sites,repeat):
    rec=collections.Counter(p for s in sites for p in s["pairs"]["bee"][2])
    rows=[]
    for s,w in zip(sites,weights(sites)):
        _,x,ps=s["pairs"]["bee"]
        a=np.column_stack([x,s["climate"]])
        z=s["out"]["bee"]
        ref=np.mean(z["ref"],axis=0)
        y=np.column_stack([z["obs"],ref,z["obs"]-ref,*z["ref"]])
        v=np.array([1/rec[p] for p in ps]) if repeat else np.ones(len(ps))
        v/=v.sum()
        rows.append((s["group"],(a-v@a),(y-v@y),v*w))
    return rows
def regress(rows,expanded):
    d=len(PRED)+(len(EXTRA) if expanded else 0)
    if not rows:return None
    x=np.concatenate([a[:,:d]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    if not ok[len(PRED)-1] or (expanded and not ok[-2:].all()):return None
    z,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    b=np.zeros((d,y.shape[1]));b[ok]=z/sc[ok,None]
    assert np.max(np.abs(b[:,0]-b[:,1]-b[:,2]))<1e-8
    return b
def score(rows,b,expanded):
    d=len(PRED)+(len(EXTRA) if expanded else 0)
    # Held-out within-web centered target: conditional pair contrasts,
    # not prospective absolute link predictions.
    loss=0.;total=0.
    for _,a,y,w in rows:
        loss+=float(w@((y[:,2]-a[:,:d]@b[:,2])**2));total+=float(w.sum())
    return loss/total
def summarize(sites,repeat):
    su=support(sites,"bee")
    out={"support":su,"inverse_recurrence":repeat,"status":"insufficient_support"}
    if not gate(su):return out
    mov=[s for s in sites if s["movable"]]
    if len(mov)<30 or len({s["group"] for s in mov})<10:return out|{"status":"reference_mobility_failed"}
    rows=arrays(sites,repeat)
    b0=regress(rows,False);b1=regress(rows,True)
    if b0 is None or b1 is None:return out|{"status":"rank_failure"}
    # Independent reconstruction of matched parent coefficient and reference.
    for i,k in enumerate(("obs","ref","res","0","1")):
        v=fit(sites,"bee",k,repeat);assert v is not None and np.allclose(v[0],b0[:,i],atol=1e-8,rtol=1e-8)
    j=len(PRED)-1
    d0=abs(b0[j,3]-b0[j,4]);d1=abs(b1[j,3]-b1[j,4])
    out["geo_chain_difference"]=[float(d0),float(d1)]
    # Climate chains in common outcome units per 1 SD centered predictor.
    sc=np.sqrt(sum(((x*x)*w[:,None]).sum(0) for _,x,y,w in rows))
    dc=np.abs((b1[-2:,3]-b1[-2:,4])*sc[-2:])
    out["climate_standardized_chain_difference"]=dc.tolist()
    if max(d0,d1,*dc)>.025:return out|{"status":"chain_agreement_failure"}
    names=("obs","ref","res")
    out.update(status="descriptive",base={k:dict(zip(PRED,b0[:,i].tolist())) for i,k in enumerate(names)},
       climate={k:dict(zip(PRED+EXTRA,b1[:,i].tolist())) for i,k in enumerate(names)},
       geo_residual_change=float(b1[j,2]-b0[j,2]),climate_centered_sd=sc[-2:].tolist())
    # Leave one provenance component out; recompute site weights and pair
    # recurrence weights independently in train and test (no held-out
    # target used to fit coefficients).
    groups=sorted({s["group"] for s in sites});loo=[];pred=[]
    for g in groups:
        train=[s for s in sites if s["group"]!=g];test=[s for s in sites if s["group"]==g]
        tr=arrays(train,repeat);te=arrays(test,repeat)
        a=regress(tr,False);b=regress(tr,True)
        if a is None or b is None:continue
        loo.append([a[j,2],b[j,2],b[-2,2],b[-1,2],b[j,2]-a[j,2]])
        pred.append([score(te,a,False),score(te,b,True)])
    out["leave_group_valid"]=len(loo)
    if len(loo)==len(groups):
        z=np.asarray(loo);out["delete_group_ranges"]={k:[float(x.min()),float(x.max())] for k,x in zip(("base_geo","climate_adjusted_geo","thermal","precip","geo_change"),z.T)}
        z=np.asarray(pred);out["heldout_group_equal_mse"]={"base":float(z[:,0].mean()),"climate":float(z[:,1].mean()),"base_minus_climate":float((z[:,0]-z[:,1]).mean()),"groups_improved":int((z[:,0]>z[:,1]).sum()),"groups":len(z)}
    return out
def analyze(sites,clim):
    a,flow=prepare(sites,clim);s=support(a,"bee")
    out={"flow":flow,"support":s,"status":"insufficient_support"}
    if not gate(s):return out
    for x in a:sample(x)
    out.update(status="matched_frame_sampled",equal_pair=summarize(a,False),inverse_recurrence=summarize(a,True))
    return out
def self_test():
    parent_test()
    assert abs(wasserstein_distance([0,2],[1,3])-1)<1e-12
    rng=np.random.default_rng(20261206);n=80;d=len(PRED)+2
    x=rng.normal(size=(n,d));y=x@rng.normal(size=d);r=x@rng.normal(size=d)
    z=regress([("test",x,np.column_stack([y+r,r,y,r,r]),np.ones(n)/n)],True)
    assert z is not None and np.max(np.abs(z[:,0]-z[:,1]-z[:,2]))<1e-8
    print("FD_BEE_PARTNER_CLIMATE_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();self_test()
    prev=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr=floral(w);bee,tax,itd,br=bee_frame()
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"] and br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    clim,cr=climate_data(bee,prev)
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites_named(val,bee,plant,tax,itd,mp)
    assert flow==prev["panels"]["validation"]["flow"] and {r:support(sites,r) for r in ("bee","plant")}==prev["panels"]["validation"]["support"]
    disc={mp[s] for s in sa["discovery_study_ids"]}
    strict=[s for s in sites if s["group"] not in disc]
    assert support(strict,"bee")==prev["panels"]["validation"]["exclude_discovery_linked"]["bee"]["equal_pair"]["support"]
    out={"parent_flow":flow,"climate_source":cr,"panels":{"validation":analyze(sites,clim),"validation_excluding_discovery_linked":analyze(strict,clim)},
      "source_pins_replayed":True,"minimum_occupied_cells_outside_buffer":MIN_OUTSIDE,"buffer":"500-km focal block and eight touching blocks excluded from climate samples",
      "same_pair_rows_between_regressions":True,"same_original_web_degree_reference":True,"not_common_geography_test":True,"no_causal_mediation_or_intrinsic_role_difference_claim":True,
      "no_independent_dataset_or_true_niche_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_PARTNER_CLIMATE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
