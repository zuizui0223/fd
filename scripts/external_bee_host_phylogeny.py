#!/usr/bin/env python3
"""Matched host overlap versus observed patristic distance; no phylogenetic imputation."""
import argparse,collections,hashlib,io,json,sys
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from Bio import Phylo
import external_bee_host_opportunity as host
from external_bee_host_opportunity import (
    ROOT,BASE,SOURCES,download,scope,components,prepare_network,PLANT,name,
    support,gate,sample,weights,PRED,CLIMATE_RECEIPT,PARENT,
    floral_with_regions,bee_frame,geometry,climate_data,make_sites_named,
    climate_prepare,assign,donors)
from external_joint_local_partner_overlap import strict

STAGE46=ROOT/"imports/adaptive_gain_empirical/snapshot/research/floral_visual_macro_stage46"
sys.path.insert(0,str(STAGE46))
from discover_pollinator_sdm_sources import _get_json
from zip_range_catalog import get_range,central_directory_location,parse_central_directory
from extract_bee_pa_matrix import decompress_original_member
RECORD="https://zenodo.org/api/records/20525240"
MEMBER="data/BEE_mat7_fulltree_tplo35_sf20lp.nwk"
SHA="7bd21fe796209e9108baf989ff3bc9f05d127aa64e67bbf8255ade93b0c74525"
RECEIPT=ROOT/"results/20261203_regional_lineage_shock/bee_host_opportunity_verified_job_log.json"
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
COLS=host.COLS+("patristic_distance",)
HOST_INDEX=COLS.index("donor_host_overlap")
DIST_INDEX=len(COLS)-1
TAX_INDICES={COLS.index("same_genus"),COLS.index("same_family")}
MODELS={
    "parent_matched":tuple(range(DIST_INDEX)),
    "distance_added":tuple(range(len(COLS))),
    "distance_replaces_taxonomy":tuple(i for i in range(len(COLS)) if i not in TAX_INDICES),
    "distance_without_host_overlap":tuple(i for i in range(len(COLS)) if i not in (HOST_INDEX,HOST_INDEX+1)),
}
def parse_tree(raw):
    t=Phylo.read(io.StringIO(raw.decode("utf-8-sig")),"newick")
    par={c:p for p in t.find_clades(order="level") for c in p.clades}
    lengths=np.array([c.branch_length if c.branch_length is not None else np.nan for c in par],float)
    if not len(lengths) or not np.isfinite(lengths).all() or (lengths<0).any():
        raise ValueError("NO_GO_INVALID_BRANCH_LENGTHS")
    depths=t.depths()
    by=collections.defaultdict(list)
    fam={}
    for tip in t.get_terminals():
        parts=(tip.name or "").split("_")
        key=strict(" ".join(parts[:2])) if len(parts)>=2 else None
        if key is None:raise ValueError("NO_GO_UNPARSEABLE_TIP")
        by[key].append(tip)
        families={p.casefold() for p in parts[2:] if p.casefold() in FAMILIES}
        fam[tip]=next(iter(families)) if len(families)==1 else None
    roots=np.array([depths[t] for v in by.values() for t in v])
    q={"tip_count":int(len(roots)),"unique_binomials":len(by),
       "duplicate_binomials":sum(len(v)>1 for v in by.values()),
       "zero_nonroot_edges":int((lengths==0).sum()),"nonroot_edges":len(lengths),
       "branch_length_range":[float(lengths.min()),float(lengths.max())],
       "root_to_tip_range":[float(roots.min()),float(roots.max())],
       "tips_with_recognized_family_suffix":sum(v is not None for v in fam.values())}
    return (by,fam,par,depths),q

def load_tree():
    meta,msha=_get_json(RECORD)
    if str(meta.get("id"))!="20525240":raise ValueError("NO_GO_SOURCE_RECORD")
    files=[f for f in meta.get("files",[]) if f.get("key")=="data.zip"]
    if len(files)!=1:raise ValueError("NO_GO_TREE_ARCHIVE")
    f=files[0];total=f["size"];url=f["links"]["self"]
    if total!=126014850 or f.get("checksum")!="md5:4bfd250a66d21c791d0a55db08b5ada6":
        raise ValueError("NO_GO_ARCHIVE_PIN")
    off,nbytes,n=central_directory_location(get_range(url,total,total-262144,total-1),total)
    cd=parse_central_directory(get_range(url,total,off,off+nbytes-1),n)
    z=[e for e in cd if e["filename"]==MEMBER]
    if len(z)!=1:raise ValueError("NO_GO_TREE_MEMBER")
    raw=decompress_original_member(url,total,z[0])
    if hashlib.sha256(raw).hexdigest()!=SHA:raise ValueError("NO_GO_TREE_SHA256")
    tree,q=parse_tree(raw)
    if q["tip_count"]!=4586:raise ValueError("NO_GO_TREE_TIP_COUNT")
    q.update(record_id=20525240,metadata_sha256=msha,member=MEMBER,member_sha256=SHA,
             member_bytes=len(raw),member_crc32=z[0]["crc32"],archive_declared_md5=f["checksum"],
             source_tree_doi="10.5061/dryad.80gb5mkw1",source_copy_doi="10.5281/zenodo.20525239")
    print("FD_BEE_PHYLOGENY_SOURCE_QC",json.dumps(q,allow_nan=False),flush=True)
    return tree,q

def patristic(a,b,par,depth):
    x=a;anc={a}
    while x in par:
        x=par[x];anc.add(x)
    y=b
    while y not in anc:y=par[y]
    v=depth[a]+depth[b]-2*depth[y]
    if v < -1e-9 or not np.isfinite(v):raise ValueError("NO_GO_INVALID_PATRISTIC")
    return max(0.,float(v))

def tax_match(tree,tax,names):
    by,fam,par,depth=tree
    tf=tax.set_index("name").family.to_dict()
    matched={};states=collections.Counter()
    for s in names:
        z=by.get(strict(s),[])
        if len(z)!=1:states["missing" if not z else "ambiguous"]+=1;continue
        tip=z[0];f=fam[tip]
        if f is not None and f!=str(tf.get(s,"")).casefold().strip():
            states["family_conflict"]+=1;continue
        matched[s]=tip;states["exact_family_checked" if f is not None else "exact_family_suffix_unavailable"]+=1
    return matched,dict(states)

def filter_sites(sites,distances):
    out=[]
    for s in sites:
        ij,x,ids=s["pairs"]["bee"]
        k=[i for i,p in enumerate(ids) if tuple(sorted(p)) in distances]
        if len(k)<3:continue
        o=s["out"]["bee"]
        z=s|{"pairs":s["pairs"].copy(),"out":s["out"].copy(),
              "climate":s["climate"][k],
              "host":np.column_stack([s["host"][k],[distances[tuple(sorted(ids[i]))] for i in k]])}
        z["pairs"]["bee"]=(ij[k],x[k],[ids[i] for i in k])
        z["out"]["bee"]={"obs":o["obs"][k],"ref":[v[k] for v in o["ref"]]}
        out.append(z)
    return out

def fit(rows,cols):
    x=np.concatenate([a[:,cols]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sd=np.sqrt((x*x).sum(0));ok=sd>1e-10
    required={COLS.index("geo_complementarity"),HOST_INDEX,DIST_INDEX}
    if any(not ok[i] for i,j in enumerate(cols) if j in required):return None
    b,_,rank,sv=np.linalg.lstsq(x[:,ok]/sd[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    z=np.zeros((len(cols),y.shape[1]));z[ok]=b/sd[ok,None]
    if np.max(np.abs(z[:,0]-z[:,1]-z[:,2]))>1e-8:raise ValueError("NO_GO_COEFFICIENT_IDENTITY")
    return z,sd

def estimate(sites,repeat,get,distances,originals):
    rows=host.arrays(sites,repeat)
    fit_all={m:fit(rows,c) for m,c in MODELS.items()}
    if any(v is None for v in fit_all.values()):return {"status":"rank_failure"}
    q={}
    for m,c in MODELS.items():
        z,sd=fit_all[m]
        raw=abs(z[:,3]-z[:,4])
        ix=c.index(COLS.index("geo_complementarity"))
        chain=float(max(raw[ix],np.max((raw*sd)[[i for i,j in enumerate(c) if j>=len(PRED)]])))
        q[m]={"chain_disagreement":chain,
              "residual_coefficients":{COLS[j]:float(z[i,2]) for i,j in enumerate(c)},
              "standardized_residual_coefficients":{COLS[j]:float(z[i,2]*sd[i]) for i,j in enumerate(c)}}
    if max(x["chain_disagreement"] for x in q.values())>.025:return {"status":"chain_agreement_failure","chain":{k:x["chain_disagreement"] for k,x in q.items()}}
    loo={m:[] for m in MODELS}
    groups=sorted({s["group"] for s in sites})
    keys={s["key"] for s in sites}
    for g in groups:
        # Keep original admitted web support and recompute donor banks.
        a,_=host.restrict([s for s in originals if s["key"] in keys and s["group"]!=g],get,g)
        a=filter_sites(a,distances)
        if not a:continue
        rr=host.arrays(a,repeat)
        for m,c in MODELS.items():
            z=fit(rr,c)
            if z is not None:loo[m].append(z[0][:,2])
    for m,c in MODELS.items():
        q[m]["valid_deletions"]=len(loo[m])
        if len(loo[m])==len(groups):
            a=np.array(loo[m]);q[m]["deletion_ranges"]={COLS[j]:[float(a[:,i].min()),float(a[:,i].max())] for i,j in enumerate(c)}
    return {"status":"descriptive_only","models":q}

def run_panel_tree(sites,bank,pools,tree,tax,label):
    get=host.profiles(bank,pools)
    a,flow=host.restrict(sites,get)
    old=json.loads(RECEIPT.read_text())["result"]["panels"][label]
    su=support(a,"bee")
    assert su==old["support"] and flow==old["flow"],"HOST_PARENT_REPLAY_MISMATCH"
    pairs={tuple(sorted(p)) for s in a for p in s["pairs"]["bee"][2]}
    ns={n for p in pairs for n in p}
    matched,states=tax_match(tree,tax,ns)
    _,_,par,depth=tree
    d={p:patristic(matched[p[0]],matched[p[1]],par,depth) for p in pairs if all(n in matched for n in p)}
    a2=filter_sites(a,d);su2=support(a2,"bee")
    out={"status":"support_failed","parent_support":su,"matching":states,
         "matched_species":len(matched),"matched_pairs_before_web_gate":len(d),
         "matched_support":su2,"species_fraction":len(matched)/max(1,len(ns)),
         "pair_fraction_before_web_gate":len(d)/max(1,len(pairs)),
         "pair_fraction_after_web_gate":su2["unique_pairs"]/max(1,len(pairs)),
         "positive_distances":sum(x>0 for x in d.values()),"distance_range":[min(d.values()),max(d.values())] if d else None}
    if not gate(su2) or out["species_fraction"]<.7 or out["pair_fraction_after_web_gate"]<.5:return out
    mov=[s for s in a2 if s["movable"]]
    if len(mov)<30 or len({s["group"] for s in mov})<10:return out|{"status":"mobility_failed"}
    out["status"]="eligible_matched_panel"
    for k,repeat in (("equal_pair",False),("inverse_recurrence",True)):
        out[k]=estimate(a2,repeat,get,d,sites)
    return out

def self_test():
    host.self_test()
    tree,q=parse_tree(b"((Apis_mellifera_n1_Apidae:2,Apis_cerana_n1_Apidae:3):4,Bombus_terrestris_n1_Apidae:5);")
    by,fam,par,depth=tree
    a,b,c=[by[s][0] for s in ("apis mellifera","apis cerana","bombus terrestris")]
    assert q["tip_count"]==3 and patristic(a,b,par,depth)==5 and patristic(a,c,par,depth)==11
    tax=pd.DataFrame({"name":["apis mellifera","apis cerana","bombus terrestris"],"family":["apidae","halictidae","apidae"]})
    m,s=tax_match(tree,tax,set(tax.name));assert len(m)==2 and s["family_conflict"]==1
    try:parse_tree(b"(Apis_mellifera:-1,Apis_cerana:2);")
    except ValueError:pass
    else:raise AssertionError("negative length accepted")
    rng=np.random.default_rng(6);x=rng.normal(size=(100,len(COLS)));y=x@rng.normal(size=len(COLS));r=x@rng.normal(size=len(COLS))
    rr=[("t",x,np.column_stack([y+r,r,y,r,r]),np.ones(100)/100)]
    for c in MODELS.values():assert fit(rr,c) is not None
    print("FD_BEE_HOST_PHYLOGENY_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args();self_test(); phylogeny,source=load_tree()
    prev=json.loads(PARENT.read_text())["result"];old=json.loads(CLIMATE_RECEIPT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);bee,tax,itd,br=bee_frame()
        geotree,codes,gr=geometry(w)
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
        loc,diag=assign(geotree,codes,[[s["key"][3],s["key"][2]] for s in group])
        for s,r in zip(group,loc):s["region"]=r if r in pools else None
    bank,bd=donors(val,bee,plant,tax,itd,mp)
    bs,sd=donors(val.loc[~val.Study_id.map(mp).isin(disc)],bee,plant,tax,itd,mp)
    out={"parent_climate_replayed":True,"tree_source":source,"source_pins":{"plant":pr,"bee":br,"network":pins,"climate":cr,"geometry":gr},
      "donor_support":{"validation":bd,"strict":sd},"panels":{"validation":run_panel_tree(cl,bank,pools,phylogeny,tax,'validation'),"validation_excluding_discovery_linked":run_panel_tree(cs,bs,pools,phylogeny,tax,'validation_excluding_discovery_linked')},
      "training_exclusion":"Each observation excludes its own provenance group; component deletion additionally excludes deleted group. No new held-out prediction or spatial independence claim.",
      "native_range_proxy_not_local_availability":True,"patristic_distance_covariate_not_phylogenetic_residual_covariance":True,
      "no_causal_mediation_actual_function_or_raw_rows":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_HOST_PHYLOGENY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
