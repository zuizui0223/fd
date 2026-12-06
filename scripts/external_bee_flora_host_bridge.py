#!/usr/bin/env python3
"""Common-support regional flora versus cross-provenance recorded host overlap."""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import external_bee_flora_opportunity as flora
import external_bee_host_opportunity as host
import external_bee_host_phylogeny as hp
import external_bee_flora_phylogeny as fp
from external_bee_flora_phylogeny import (
    ROOT,PARENT,CLIMATE,TDWG,BASE,SOURCES,download,scope,components,prepare_network,
    support,gate,sample,weights,PRED,REG,EXTRA,make_sites_named,climate_prepare,
    climate_data,floral_with_regions,bee_with_cells,geometry,common_regions)
from external_joint_common_tdwg_geography import assign
DIR=ROOT/"results/20261203_regional_lineage_shock"
HREC=DIR/"bee_host_phylogeny_verified_job_log.json"
FREC=DIR/"bee_flora_phylogeny_verified_job_log.json"
COLS=host.COLS+REG+("flora_excess_distance","patristic_distance")
H=set(host.HOST);F="flora_excess_distance";D="patristic_distance"
CORE=tuple(k for k in COLS if k not in H|{F})
MODELS={"core":CORE,"host":tuple(k for k in COLS if k!=F),
        "flora":tuple(k for k in COLS if k not in H),"both":COLS,
        "both_tree_replaces_taxonomy":tuple(k for k in COLS if k not in flora.TAX)}
def key(p):return tuple(sorted(p))
def restrict_keys(sites,ds):
    out=[]
    for s in sites:
        ij,x,ps=s["pairs"]["bee"]
        k=[i for i,p in enumerate(ps) if key(p) in ds]
        if len(k)>=3:
            z=s|{"pairs":s["pairs"].copy()}
            z["pairs"]["bee"]=(ij[k],x[k],[ps[i] for i in k])
            out.append(z)
    return out
def join(hs,fs,ds,allowed=None):
    fm={s["key"]:s for s in fs};out=[]
    for s in hs:
        f=fm.get(s["key"])
        if f is None:continue
        ij,x,ps=s["pairs"]["bee"];fj,fx,fpairs=f["pairs"]["bee"]
        fi={key(p):i for i,p in enumerate(fpairs)}
        assert len(fi)==len(fpairs)
        k=[i for i,p in enumerate(ps) if key(p) in fi and key(p) in ds
           and (allowed is None or key(p) in allowed.get(s["key"],set()))]
        if len(k)<3:continue
        v=[fi[key(ps[i])] for i in k]
        assert np.array_equal(x[k],fx[v]) and np.array_equal(s["climate"][k],f["climate"][v])
        assert np.array_equal(ij[k],fj[v])
        o=s["out"]["bee"]
        z=s|{"pairs":s["pairs"].copy(),"out":s["out"].copy(),
             "climate":s["climate"][k],
             "host":np.column_stack([s["host"][k],f["flora"][v],[ds[key(ps[i])] for i in k]])}
        z["pairs"]["bee"]=(ij[k],x[k],[ps[i] for i in k])
        z["out"]["bee"]={"obs":o["obs"][k],"ref":[r[k] for r in o["ref"]]}
        out.append(z)
    return out
def fit(rows,cols):
    if not rows:return None
    j=[COLS.index(k) for k in cols]
    x=np.concatenate([a[:,j]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    required={"geo_complementarity","region_complementarity",*EXTRA,*H,F,D}
    if any(not v and k in required for k,v in zip(cols,ok)):return None
    z,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    b=np.zeros((len(cols),y.shape[1]));b[ok]=z/sc[ok,None]
    assert np.max(np.abs(b[:,0]-b[:,1]-b[:,2]))<1e-8
    return b,sc
def estimate(sites,deletions,repeat):
    rows=host.arrays(sites,repeat)
    assert rows[0][1].shape[1]==len(COLS)
    ff={k:fit(rows,c) for k,c in MODELS.items()}
    if any(v is None for v in ff.values()):return {"status":"rank_failure"}
    results={}
    for k,(b,sc) in ff.items():
        c=MODELS[k];raw=abs(b[:,3]-b[:,4])
        ch=max(float(raw[c.index("geo_complementarity")]),
               max(float(raw[i]*sc[i]) for i,p in enumerate(c) if p not in PRED))
        results[k]={"raw":dict(zip(c,b[:,2].tolist())),
                    "standardized":dict(zip(c,(b[:,2]*sc).tolist())),
                    "chain_disagreement":ch}
    if max(v["chain_disagreement"] for v in results.values())>.025:
        return {"status":"chain_agreement_failure","chain":{k:v["chain_disagreement"] for k,v in results.items()}}
    loo=[]
    for g,ss in deletions.items():
        rr=host.arrays(ss,repeat)
        f={k:fit(rr,c) for k,c in MODELS.items()}
        if any(v is None for v in f.values()):continue
        loo.append({k:dict(zip(MODELS[k],b[:,2].tolist())) for k,(b,sc) in f.items()})
    if len(loo)==len(deletions):
        for k,c in MODELS.items():
            results[k]["delete_ranges"]={p:[min(a[k][p] for a in loo),max(a[k][p] for a in loo)] for p in c}
    return {"status":"descriptive","valid_deletions":len(loo),"candidate_deletions":len(deletions),"models":results}
def analyze(sites,bee,regions,B,Fmat,geotree,codes,phylogeny,tax,label,bank,pools):
    hr=json.loads(HREC.read_text())["result"]["panels"][label]
    fr=json.loads(FREC.read_text())["result"]["panels"][label]
    assert len(sites)>0
    loc,_=assign(geotree,codes,[[s["key"][3],s["key"][2]] for s in sites])
    for s,r in zip(sites,loc):
        s["region"]=r if r in pools else None
        sample(s)
    get=host.profiles(bank,pools)
    hs,hflow=host.restrict(sites,get)
    fs,fflow,_=flora.attach_flora(sites,bee,regions,B,Fmat,geotree,codes)
    assert support(hs,"bee")==hr["parent_support"] and support(fs,"bee")==fr["parent_support"]
    pairs={key(p) for s in hs+fs for p in s["pairs"]["bee"][2]}
    names={n for p in pairs for n in p}
    mt,_=hp.tax_match(phylogeny,tax,names)
    _,_,par,depth=phylogeny
    ds={p:hp.patristic(mt[p[0]],mt[p[1]],par,depth) for p in pairs if all(n in mt for n in p)}
    ht=support(restrict_keys(hs,ds),"bee");ft=support(restrict_keys(fs,ds),"bee")
    assert ht==hr["matched_support"] and ft==fr["matched_support"],"PARENT_TREE_SUPPORT_MISMATCH"
    z=join(hs,fs,ds);su=support(z,"bee")
    out={"status":"support_failed","host_tree_support":ht,"flora_tree_support":ft,"bridge_support":su,
         "species_fraction_of_original_host_panel":su["carriers"]/hr["parent_support"]["carriers"],
         "pair_fraction_of_original_host_panel":su["unique_pairs"]/hr["parent_support"]["unique_pairs"]}
    if not gate(su) or out["species_fraction_of_original_host_panel"]<.7 or out["pair_fraction_of_original_host_panel"]<.5:return out
    mov=[s for s in z if s["movable"]]
    if len(mov)<30 or len({s["group"] for s in mov})<10:return out|{"status":"mobility_failed"}
    allowed={s["key"]:{key(p) for p in s["pairs"]["bee"][2]} for s in z}
    deletions={}
    for g in sorted({s["group"] for s in z}):
        hz,_=host.restrict([s for s in sites if s["key"] in allowed and s["group"]!=g],get,g)
        deletions[g]=join(hz,fs,ds,allowed)
    out["status"]="eligible_matched_panel"
    out["delete_support_by_group_sorted"]=sorted((len(v),support(v,"bee")["unique_pairs"]) for v in deletions.values())
    for k,repeat in (("equal_pair",False),("inverse_recurrence",True)):
        out[k]=estimate(z,deletions,repeat)
    return out
def self_test():
    flora.self_test();hp.self_test()
    rng=np.random.default_rng(20261206);n=200
    x=rng.normal(size=(n,len(COLS)));y=x@rng.normal(size=len(COLS));r=x@rng.normal(size=len(COLS))
    rows=[("g",x,np.column_stack([y+r,r,y,r,r]),np.ones(n)/n)]
    for c in MODELS.values():assert fit(rows,c) is not None
    assert len(set(COLS))==len(COLS)
    # Different input row order; verify exact common pair and outcome alignment.
    ps=[("a","b"),("a","c"),("b","c"),("b","d")]
    jj=np.array([[0,1],[0,2],[1,2],[1,3]])
    xx=np.arange(4*len(PRED),dtype=float).reshape(4,-1)
    cc=np.arange(4*len(EXTRA),dtype=float).reshape(4,-1)
    s={"key":"x","pairs":{"bee":(jj,xx,ps)},"climate":cc,"host":np.ones((4,len(host.MARGINS)+len(host.HOST))),"out":{"bee":{"obs":np.arange(4),"ref":[np.arange(4),np.arange(4)]}}}
    ii=[3,2,0]
    f={"key":"x","pairs":{"bee":(jj[ii],xx[ii],[ps[i] for i in ii])},"climate":cc[ii],"flora":np.ones((3,len(REG)+1))}
    d={p:float(i+1) for i,p in enumerate(ps)}
    q=join([s],[f],d)[0]
    assert q["pairs"]["bee"][2]==[ps[i] for i in [0,2,3]]
    assert q["out"]["bee"]["obs"].tolist()==[0,2,3] and q["host"][:,-1].tolist()==[1,3,4]
    print("FD_BEE_FLORA_HOST_BRIDGE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();self_test();phylogeny,source=hp.load_tree()
    prev=json.loads(PARENT.read_text())["result"];pc=json.loads(CLIMATE.read_text())["result"];pt=json.loads(TDWG.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);bee,tax,itd,br,cells=bee_with_cells()
        geotree,codes,g=geometry(w);common,B,F,geo=common_regions(bee,plant,cells,regions,geotree,codes)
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
    pools={r:frozenset(n for n,k in zip(plant[0],v) if k) for r,v in zip(regions,plant[3])}
    bank,bd=host.donors(val,bee,plant,tax,itd,mp)
    strictbank,sd=host.donors(val.loc[~val.Study_id.map(mp).isin(disc)],bee,plant,tax,itd,mp)
    for lab,ss in (("validation",sites),("validation_excluding_discovery_linked",[s for s in sites if s["group"] not in disc])):
        cs,cf=climate_prepare(ss,clim)
        assert cf==pc["panels"][lab]["flow"] and support(cs,"bee")==pc["panels"][lab]["support"]
        panels[lab]=analyze(cs,bee,common,B,F,geotree,codes,phylogeny,tax,lab,bank if lab=='validation' else strictbank,pools)
    out={"panels":panels,"tree_source":source,"geographic_support":geo,"geometry":g,"climate_source":cr,
         "source_pins_replayed":True,"donor_support":{"validation":bd,"strict":sd},"flora_source":"NHM tube-documented WCVP native pools, equal region weights; not entire flora or actual available hosts",
         "common_regions":len(common),"minimum_recorded_and_unrecorded_other_regions":2,"heldout_focal_region_from_flora":True,
         "flora_excess":"squared distance of mean square-root regional relative species lists minus exact expectation of random regional flora-label assignment",
         "same_pair_rows_across_models":True,"patristic_covariate_not_phylogenetic_residual_covariance":True,
         "no_causal_mediation_or_prospective_prediction_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_FLORA_HOST_BRIDGE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
