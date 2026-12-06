#!/usr/bin/env python3
"""Matched regional native flora and patristic-distance sensitivity."""
import argparse,collections,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import external_bee_flora_opportunity as flora
import external_bee_host_phylogeny as hp
from external_bee_flora_opportunity import (
    ROOT,PARENT,CLIMATE,TDWG,BASE,SOURCES,download,scope,components,prepare_network,
    support,gate,sample,weights,PRED,REG,EXTRA,make_sites_named,climate_prepare,
    climate_data,floral_with_regions,bee_with_cells,geometry,common_regions)
RECEIPT=ROOT/"results/20261203_regional_lineage_shock/bee_flora_opportunity_verified_job_log.json"
COLS=flora.COLS+("patristic_distance",)
D="patristic_distance"
F="flora_excess_distance"
MODELS={
    "core":flora.MODELS["core"],
    "climate":flora.MODELS["climate"],
    "flora":flora.MODELS["full"],
    "core_tree":flora.MODELS["core"]+(D,),
    "climate_tree":flora.MODELS["climate"]+(D,),
    "flora_tree":COLS,
    "flora_tree_replace_taxonomy":tuple(k for k in COLS if k not in flora.TAX),
}
def filter_tree(sites,distances):
    out=[]
    for s in sites:
        ij,x,ids=s["pairs"]["bee"]
        use=[i for i,p in enumerate(ids) if tuple(sorted(p)) in distances]
        if len(use)<3:continue
        z=s|{"pairs":s["pairs"].copy(),"climate":s["climate"][use],
             "flora":s["flora"][use],
             "phylo":np.array([distances[tuple(sorted(ids[i]))] for i in use],float)}
        z["pairs"]["bee"]=(ij[use],x[use],[ids[i] for i in use])
        # sample uses the unmodified full induced adjacency matrix and
        # original deterministic site seed; only output pair indexes change.
        sample(z)
        out.append(z)
    return out

def arrays(sites,repeat):
    rec=collections.Counter(p for s in sites for p in s["pairs"]["bee"][2]);rows=[]
    for s,w in zip(sites,weights(sites)):
        _,x,ps=s["pairs"]["bee"]
        a=np.column_stack([x,s["climate"],s["flora"],s["phylo"]])
        assert a.shape[1]==len(COLS)
        v=np.array([1/rec[p] for p in ps]) if repeat else np.ones(len(ps))
        v/=v.sum()
        z=s["out"]["bee"];ref=np.mean(z["ref"],axis=0)
        y=np.column_stack([z["obs"],ref,z["obs"]-ref,*z["ref"]])
        rows.append((s["group"],a-v@a,y-v@y,v*w))
    return rows

def fit(rows,cols):
    j=[COLS.index(k) for k in cols]
    x=np.concatenate([a[:,j]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sc=np.sqrt((x*x).sum(0));ok=sc>1e-10
    essential={"geo_complementarity","region_complementarity",*EXTRA,F,D}
    if any(not v and k in essential for k,v in zip(cols,ok)):return None
    z,_,rank,sv=np.linalg.lstsq(x[:,ok]/sc[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    b=np.zeros((len(cols),y.shape[1]));b[ok]=z/sc[ok,None]
    assert np.max(np.abs(b[:,0]-b[:,1]-b[:,2]))<1e-8
    return b,sc

def score(rows,cols,b):
    j=[COLS.index(k) for k in cols]
    return sum(float(w@((y[:,2]-a[:,j]@b[:,2])**2)) for _,a,y,w in rows)/sum(float(w.sum()) for _,a,y,w in rows)

def summarize(sites,repeat):
    rows=arrays(sites,repeat);ff={k:fit(rows,c) for k,c in MODELS.items()}
    if any(v is None for v in ff.values()):return {"status":"rank_failure"}
    results={}
    for k,(b,sc) in ff.items():
        cols=MODELS[k];j=cols.index("geo_complementarity")
        chain={"raw_original_geo":float(abs(b[j,3]-b[j,4]))}
        for a in ("region_complementarity",*EXTRA,F,D):
            if a in cols:
                i=cols.index(a);chain[a]=float(abs(b[i,3]-b[i,4])*sc[i])
        results[k]={"chain":chain,"raw":dict(zip(cols,b[:,2].tolist())),
                    "standardized":dict(zip(cols,(b[:,2]*sc).tolist()))}
    if max(v for q in results.values() for v in q["chain"].values())>.025:
        return {"status":"chain_agreement_failure","chain":{k:v["chain"] for k,v in results.items()}}
    groups=sorted({s["group"] for s in sites});loo=[];pred=[]
    for g in groups:
        tr=arrays([s for s in sites if s["group"]!=g],repeat)
        te=arrays([s for s in sites if s["group"]==g],repeat)
        f={k:fit(tr,c) for k,c in MODELS.items()}
        if any(v is None for v in f.values()):continue
        loo.append({k:dict(zip(MODELS[k],b[:,2].tolist())) for k,(b,sc) in f.items()})
        pred.append({k:score(te,MODELS[k],b) for k,(b,sc) in f.items()})
    out={"status":"descriptive","models":results,"valid_deletions":len(loo),"candidate_deletions":len(groups)}
    if len(loo)==len(groups):
        for k,c in MODELS.items():
            results[k]["delete_ranges"]={p:[min(a[k][p] for a in loo),max(a[k][p] for a in loo)] for p in c}
        out["heldout_group_equal_mse"]={k:float(np.mean([a[k] for a in pred])) for k in MODELS}
        out["heldout_nested_gains"]={}
        for label,a,b in (("flora_given_climate","climate","flora"),
                          ("tree_given_flora","flora","flora_tree"),
                          ("flora_given_climate_and_tree","climate_tree","flora_tree"),
                          ("full_tree_vs_core","core","flora_tree"),
                          ("taxonomy_given_tree","flora_tree_replace_taxonomy","flora_tree")):
            v=np.array([z[a]-z[b] for z in pred])
            out["heldout_nested_gains"][label]={"mse_gain":float(v.mean()),"groups_improved":int((v>0).sum()),"groups":len(v)}
    return out

def analyze(sites,bee,regions,B,Fmat,geotree,codes,phylogeny,tax,label):
    a,flow,bank=flora.attach_flora(sites,bee,regions,B,Fmat,geotree,codes)
    old=json.loads(RECEIPT.read_text())["result"]["panels"][label]
    su=support(a,"bee")
    assert su==old["support"] and flow==old["flow"],"FLORA_PARENT_REPLAY_MISMATCH"
    pairs={tuple(sorted(p)) for s in a for p in s["pairs"]["bee"][2]}
    ns={n for p in pairs for n in p}
    matched,states=hp.tax_match(phylogeny,tax,ns)
    _,_,par,depth=phylogeny
    ds={p:hp.patristic(matched[p[0]],matched[p[1]],par,depth) for p in pairs if all(n in matched for n in p)}
    z=filter_tree(a,ds);su2=support(z,"bee")
    out={"status":"support_failed","parent_support":su,"matching":states,"matched_support":su2,
         "matched_species":len(matched),"matched_pairs_before_web_gate":len(ds),
         "species_fraction":len(matched)/max(1,len(ns)),
         "pair_fraction_after_web_gate":su2["unique_pairs"]/max(1,len(pairs))}
    if not gate(su2) or out["species_fraction"]<.7 or out["pair_fraction_after_web_gate"]<.5:return out
    mov=[s for s in z if s["movable"]]
    if len(mov)<30 or len({s["group"] for s in mov})<10:return out|{"status":"mobility_failed"}
    out["status"]="eligible_matched_panel"
    for k,repeat in (("equal_pair",False),("inverse_recurrence",True)):
        out[k]=summarize(z,repeat)
    return out

def self_test():
    flora.self_test();hp.self_test()
    rng=np.random.default_rng(20261206)
    x=rng.normal(size=(150,len(COLS)));y=x@rng.normal(size=len(COLS));r=x@rng.normal(size=len(COLS))
    rows=[("g",x,np.column_stack([y+r,r,y,r,r]),np.ones(len(x))/len(x))]
    for c in MODELS.values():
        fit0=fit(rows,c)
        assert fit0 is not None and np.isfinite(score(rows,c,fit0[0]))
    print("FD_BEE_FLORA_PHYLOGENY_SELF_TEST_PASS",flush=True)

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
    for lab,ss in (("validation",sites),("validation_excluding_discovery_linked",[s for s in sites if s["group"] not in disc])):
        cs,cf=climate_prepare(ss,clim)
        assert cf==pc["panels"][lab]["flow"] and support(cs,"bee")==pc["panels"][lab]["support"]
        panels[lab]=analyze(cs,bee,common,B,F,geotree,codes,phylogeny,tax,lab)
    out={"panels":panels,"tree_source":source,"geographic_support":geo,"geometry":g,"climate_source":cr,
         "source_pins_replayed":True,"flora_source":"NHM tube-documented WCVP native pools, equal region weights; not entire flora or actual available hosts",
         "common_regions":len(common),"minimum_recorded_and_unrecorded_other_regions":2,"heldout_focal_region_from_flora":True,
         "flora_excess":"squared distance of mean square-root regional relative species lists minus exact expectation of random regional flora-label assignment",
         "same_pair_rows_across_models":True,"patristic_covariate_not_phylogenetic_residual_covariance":True,
         "no_actual_host_choice_or_causal_mediation_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_FLORA_PHYLOGENY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
