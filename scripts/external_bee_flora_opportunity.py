#!/usr/bin/env python3
"""External native flora opportunity, climate and local recorded bee partner overlap.
Same parent webs, restricted exact source support; no observed host rows in
the flora predictor and no ecological equivalence or causal mediation claim.
"""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.spatial.distance import pdist,squareform
from pyproj import CRS,Transformer
from external_joint_local_partner_overlap import (
 ROOT,BASE,SOURCES,download,scope,components,prepare_network,support,gate,
 sample,weights,PRED,complementarity,self_test as parent_test)
from external_joint_common_record_grid import make_sites_named,PARENT
from external_joint_common_tdwg_geography import floral_with_regions,bee_with_cells,geometry,assign,aligned_frames
from external_bee_partner_climate import climate_data,prepare as climate_prepare,EXTRA
CLIMATE=ROOT/"results/20261203_regional_lineage_shock/bee_partner_climate_verified_job_log.json"
TDWG=ROOT/"results/20261203_regional_lineage_shock/joint_common_tdwg_geography_verified_job_log.json"
REG=("region_qlo","region_qhi","region_qproduct","region_complementarity")
COLS=PRED+EXTRA+REG+("flora_excess_distance",)
TAX=("same_genus","same_family")
MODELS={"core":PRED+REG,"climate":PRED+REG+EXTRA,"full":COLS,
        "no_taxonomy":tuple(k for k in COLS if k not in TAX)}
MIN_RECORDED=2
MIN_UNRECORDED=2
EPS=1e-12

def common_regions(bee,plant,cells,regions,tree,codes):
    tf=Transformer.from_crs(CRS.from_wkt(cells["crs_wkt"]),4326,always_xy=True)
    lon,lat=tf.transform(cells["xy"][:,0],cells["xy"][:,1])
    assigned,_=assign(tree,codes,np.column_stack([lon,lat]))
    by=collections.defaultdict(list)
    for i,r in enumerate(assigned):
        if r is not None:by[r].append(i)
    ri={r:i for i,r in enumerate(regions)}
    common=sorted(r for r,v in by.items() if len(v)>=10 and r in ri)
    frames,audit=aligned_frames(bee,plant,cells,regions,tree,codes)
    assert frames is not None and len(common)==24
    return common,frames["bee"][1],frames["plant"][1],audit

def flora_bank(bee_mat,plant_mat):
    """Region-equal mixture of square-root relative native species lists.
    Exact expectation for randomly assigning flora vectors to region labels.
    """
    n=len(bee_mat);assert n==len(plant_mat) and n>=10
    bm=np.asarray(bee_mat,bool);pm=np.asarray(plant_mat,bool)
    k=bm.sum(0)
    good=(k>=MIN_RECORDED)&(k<=n-MIN_UNRECORDED)
    ix=np.flatnonzero(good)
    assert (pm.sum(1)>0).all()
    if len(ix)<2:return ix,{},np.zeros(0),np.zeros((0,0)),np.zeros((0,0)),np.zeros((0,0))
    # Each region has unit squared norm, regardless of its floral richness.
    V=np.sqrt(pm/pm.sum(1)[:,None])
    w=bm[:,ix].T/k[ix,None]
    profiles=w@V
    D=squareform(pdist(profiles,metric="sqeuclidean"))
    # For zero-sum region weight differences, exact label-exchange expectation:
    # n/(n-1) times mean squared spread of region flora vectors times sum of squared weights.
    spread=float(np.mean(np.sum((V-V.mean(0))**2,axis=1)))
    E=squareform(pdist(w,metric="sqeuclidean"))*(n/(n-1))*spread
    q,_,phi=complementarity(bm[:,ix])
    assert np.allclose(np.diag(D),0) and np.allclose(np.diag(E),0)
    assert np.all(D>=-EPS) and np.all(E>=-EPS)
    return ix,{int(x):i for i,x in enumerate(ix)},q,phi,D,E

def attach_flora(sites,bee,regions,B,F,tree,codes):
    names={s:i for i,s in enumerate(bee[0])};ri={s:i for i,s in enumerate(regions)}
    points=[[float(s["key"][3]),float(s["key"][2])] for s in sites]
    assigned,diag=assign(tree,codes,points)
    flow=collections.Counter(parent_climate_sites=len(sites));banks={};out=[];raw=[]
    for s,r in zip(sites,assigned):
        if r is None or r not in ri:
            flow["sites_without_unique_common_region"]+=1;continue
        if r not in banks:
            keep=np.arange(len(regions))!=ri[r]
            banks[r]=flora_bank(B[keep],F[keep])
        _,ix,q,phi,D,E=banks[r]
        ij,X,ids=s["pairs"]["bee"];use=[];extra=[]
        for k,(a,b) in enumerate(ids):
            ia=ix.get(names[a]);ib=ix.get(names[b])
            if ia is None or ib is None:
                flow["pair_rows_below_other_region_support"]+=1;continue
            lo,hi=sorted([q[ia],q[ib]])
            residual=D[ia,ib]-E[ia,ib]
            extra.append([lo,hi,lo*hi,phi[ia,ib],residual])
            raw.append((float(D[ia,ib]),float(E[ia,ib]),float(residual)))
            use.append(k)
        if len(use)<3:
            flow["sites_below_three_flora_pairs"]+=1;continue
        z=s|{"pairs":s["pairs"].copy(),"climate":s["climate"][use],"flora":np.asarray(extra,float)}
        z["pairs"]["bee"]=(ij[use],X[use],[ids[k] for k in use])
        out.append(z)
    flow["matched_sites"]=len(out)
    flow["matched_pair_rows"]=sum(len(s["pairs"]["bee"][2]) for s in out)
    return out,dict(flow),{"site_region_assignment":diag,"leave_region_banks":len(banks),
       "eligible_carriers_per_bank_sorted":sorted(len(v[0]) for v in banks.values()),
       "pair_candidate_diagnostics_before_site_gate":np.quantile(np.asarray(raw),[0,.25,.5,.75,1],axis=0).tolist() if raw else None,
       "diagnostic_columns":["actual_flora_distance_sq","label_exchange_expected_distance_sq","excess_distance_sq"]}

def arrays(sites,repeat):
    rec=collections.Counter(p for s in sites for p in s["pairs"]["bee"][2]);rows=[]
    for s,w in zip(sites,weights(sites)):
        _,x,ps=s["pairs"]["bee"]
        a=np.column_stack([x,s["climate"],s["flora"]])
        assert a.shape[1]==len(COLS)
        v=np.array([1/rec[p] for p in ps]) if repeat else np.ones(len(ps))
        v/=v.sum()
        z=s["out"]["bee"];ref=np.mean(z["ref"],axis=0)
        y=np.column_stack([z["obs"],ref,z["obs"]-ref,*z["ref"]])
        rows.append((s["group"],a-v@a,y-v@y,v*w))
    return rows
def fit(rows,cols):
    j=np.array([COLS.index(k) for k in cols])
    x=np.concatenate([a[:,j]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    essential={"geo_complementarity","region_complementarity",*EXTRA,"flora_excess_distance"}
    if any(not v and k in essential for k,v in zip(cols,ok)):return None
    z,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    b=np.zeros((len(cols),y.shape[1]));b[ok]=z/sc[ok,None]
    assert np.max(np.abs(b[:,0]-b[:,1]-b[:,2]))<1e-8
    return b,sc
def score(rows,cols,b):
    j=[COLS.index(k) for k in cols]
    loss=total=0.
    for _,a,y,w in rows:
        loss+=float(w@((y[:,2]-a[:,j]@b[:,2])**2));total+=float(w.sum())
    return loss/total
def summarize(sites,repeat):
    su=support(sites,"bee");out={"status":"insufficient_support","support":su,"inverse_recurrence":repeat}
    if not gate(su):return out
    mov=[s for s in sites if s["movable"]]
    if len(mov)<30 or len({s["group"] for s in mov})<10:return out|{"status":"reference_mobility_failed"}
    rows=arrays(sites,repeat)
    ff={k:fit(rows,cols) for k,cols in MODELS.items()}
    if any(x is None for x in ff.values()):return out|{"status":"rank_failure"}
    # Compare the original raw geography coefficient and within-web
    # standardized new predictors against the two frozen finite chains.
    agreement={}
    for k,(b,sc) in ff.items():
        cols=MODELS[k];j=cols.index("geo_complementarity")
        v={"raw_original_geo":float(abs(b[j,3]-b[j,4]))}
        for a in ("region_complementarity",*EXTRA,"flora_excess_distance"):
            if a in cols:
                i=cols.index(a);v[a]=float(abs(b[i,3]-b[i,4])*sc[i])
        agreement[k]=v
    out["chain_differences"]=agreement
    if max(v for d in agreement.values() for v in d.values())>.025:return out|{"status":"chain_agreement_failure"}
    out.update(status="descriptive",
      residual_coefficients={k:dict(zip(MODELS[k],b[:,2].tolist())) for k,(b,sc) in ff.items()},
      standardized_residual_coefficients={k:dict(zip(MODELS[k],(b[:,2]*sc).tolist())) for k,(b,sc) in ff.items()})
    groups=sorted({s["group"] for s in sites});loo=[];pred=[]
    for g in groups:
        train=[s for s in sites if s["group"]!=g];test=[s for s in sites if s["group"]==g]
        tr=arrays(train,repeat);te=arrays(test,repeat)
        f={k:fit(tr,cols) for k,cols in MODELS.items()}
        if any(v is None for v in f.values()):continue
        z={k:dict(zip(MODELS[k],b[:,2].tolist())) for k,(b,sc) in f.items()}
        loo.append({"core_geo":z["core"]["geo_complementarity"],
           "climate_geo":z["climate"]["geo_complementarity"],"full_geo":z["full"]["geo_complementarity"],
           "flora_excess":z["full"]["flora_excess_distance"],"thermal":z["full"][EXTRA[0]],
           "precip":z["full"][EXTRA[1]],"same_genus":z["full"]["same_genus"],"same_family":z["full"]["same_family"]})
        pred.append({k:score(te,MODELS[k],v[0]) for k,v in f.items()})
    out["leave_group_valid"]=len(loo)
    if len(loo)==len(groups):
        out["delete_group_ranges"]={k:[float(min(r[k] for r in loo)),float(max(r[k] for r in loo))] for k in loo[0]}
        out["heldout_group_equal_mse"]={k:float(np.mean([r[k] for r in pred])) for k in MODELS}
        out["heldout_nested_gains"]={}
        for lab,a,b in (("climate","core","climate"),("flora","climate","full"),("taxonomy","no_taxonomy","full")):
            gain=np.array([r[a]-r[b] for r in pred])
            out["heldout_nested_gains"][lab]={"mse_gain":float(gain.mean()),"groups_improved":int((gain>0).sum()),"groups":len(gain)}
    return out
def analyze(sites,bee,regions,B,F,tree,codes):
    a,flow,bank=attach_flora(sites,bee,regions,B,F,tree,codes)
    su=support(a,"bee");out={"status":"insufficient_support","flow":flow,"support":su,"flora_bank":bank}
    if not gate(su):return out
    for s in a:sample(s)
    out.update(status="matched_frame_sampled",equal_pair=summarize(a,False),inverse_recurrence=summarize(a,True))
    return out
def self_test():
    parent_test()
    # Independent exact permutation enumeration of the expected distance.
    import itertools
    n=10;B=np.array([[i<4,i in (0,4,5,6)] for i in range(n)],bool)
    F=np.array([[i%2==0,i%2==1,True] for i in range(n)],bool)
    _,ix,q,phi,D,E=flora_bank(B,F)
    V=np.sqrt(F/F.sum(1)[:,None]);w=B.T/B.sum(0)[:,None]
    # Enumerate unique allocations of five identical flora profiles.
    z=[]
    for j in itertools.combinations(range(n),5):
        u=np.broadcast_to(V[1],V.shape).copy();u[list(j)]=V[0]
        z.append(float(np.sum(((w[0]-w[1])@u)**2)))
    assert abs(E[0,1]-np.mean(z))<1e-12
    assert abs(D[0,1]-np.sum(((w[0]-w[1])@V)**2))<1e-12
    print("FD_BEE_FLORA_OPPORTUNITY_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();self_test()
    prev=json.loads(PARENT.read_text())["result"];pc=json.loads(CLIMATE.read_text())["result"];pt=json.loads(TDWG.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);bee,tax,itd,br,cells=bee_with_cells()
        tree,codes,g=geometry(w);common,B,F,geo=common_regions(bee,plant,cells,regions,tree,codes)
        assert geo==pt["geographic_support"] and g==pt["geometry"]
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"] and br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    clim,cr=climate_data(bee,prev)
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites_named(val,bee,plant,tax,itd,mp)
    assert flow==prev["panels"]["validation"]["flow"] and {r:support(sites,r) for r in ("bee","plant")}==prev["panels"]["validation"]["support"]
    disc={mp[s] for s in sa["discovery_study_ids"]};panels={}
    for lab,ss in (("validation",sites),("validation_excluding_discovery_linked",[s for s in sites if s["group"] not in disc])):
        cs,cf=climate_prepare(ss,clim)
        assert cf==pc["panels"][lab]["flow"] and support(cs,"bee")==pc["panels"][lab]["support"]
        panels[lab]=analyze(cs,bee,common,B,F,tree,codes)
    out={"panels":panels,"geographic_support":geo,"geometry":g,"climate_source":cr,
         "source_pins_replayed":True,"flora_source":"NHM tube-documented WCVP native pools, equal region weights; not entire flora or actual available hosts",
         "common_regions":len(common),"minimum_recorded_and_unrecorded_other_regions":2,"heldout_focal_region_from_flora":True,
         "flora_excess":"squared distance of mean square-root regional relative species lists minus exact expectation of random regional flora-label assignment",
         "same_pair_rows_across_models":True,"taxonomy_is_genus_family_not_phylogenetic_distance":True,
         "no_actual_host_choice_or_causal_mediation_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_FLORA_OPPORTUNITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
