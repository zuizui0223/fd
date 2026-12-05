#!/usr/bin/env python3
"""Expand source coverage without requiring simultaneous floral trait records.
Original Noori GloBI DOI 10.5281/zenodo.18303036, CC BY 4.0.
External NHM text and original Keasar/Bodner morphology; no own flora.
"""
import argparse,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage125"))
from global_portfolios import (
    MD5,digest,columns,read_global,wcvp_regions,source_families,geometries,
    members,read_table,HASHES,species,hue,read,num
)
GLOBI_SHA="d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0"
OLD_SHA="7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32"
EDGE_KEYS=["bee","plant","bee_family","region","direct","source","x500000","y500000","x1000000","y1000000"]

def trait_panels(archives,author=None):
    d=read(archives,14313209081)
    d["species"]=d.taxon.map(species)
    d=d.dropna(subset=["species"]).copy()
    if d.species.duplicated().any():raise ValueError("ambiguous NHM names")
    d["hue"]=d.apply(hue,axis=1)
    d["lo"]=d["corolla tube min. length [cm]"].map(num)
    d["hi"]=d["corolla tube max. length [cm]"].map(num)
    h=d[d.hue.notna()&d.hue.ne("multiple_hue_words")].copy()
    t=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy()
    cuts=np.unique(np.quantile(t.hi,[.25,.5,.75]))
    t["state"]=np.digitize(t.hi,cuts)
    h["state"]=h.hue
    if len(t)!=11252 or len(set(h.species)&set(t.species))!=4012:
        raise ValueError("original NHM single/joint support drift")
    panels={"NHM_hue":h[["species","state"]],"NHM_tube":t[["species","state"]]}
    info={"NHM_hue_single_word_species":len(h),"NHM_numeric_tube_species":len(t),
          "NHM_joint_species":4012,"NHM_tube_quartiles_cm":cuts.tolist(),
          "author_status":"not_retrieved"}
    if author is not None:
        raw=members(author)
        if any(hashlib.sha256(raw[k]).hexdigest()!=HASHES[k] for k in HASHES):
            raise ValueError("original author member SHA drift")
        m,audit=read_table(raw["morphology"],"morphology")
        if len(m)!=4635 or len(m.dropna(subset=["tube","shape","symmetry"]))!=1872:
            raise ValueError("original author morphology scope drift")
        for col in ("shape","symmetry"):
            p=m.dropna(subset=[col]).rename(columns={col:"state","family":"source_family"})
            panels["author_"+col]=p[["species","state","source_family"]]
        info.update(author_status="loaded",author_single_shape_species=len(panels["author_shape"]),
                    author_single_symmetry_species=len(panels["author_symmetry"]),
                    author_joint_morphology_species=1872)
    return panels,info,set(d.species)

def edge_set(e,names):
    q=e[e.plant.isin(names)][EDGE_KEYS].drop_duplicates()
    return set(q.itertuples(index=False,name=None))

def replay_previous(old,e,t,author_available):
    if digest(old,"sha256")!=OLD_SHA:raise ValueError("Stage125 artifact digest drift")
    with zipfile.ZipFile(old) as z:
        a=pd.read_csv(z.open("stage125_native_trait_matched_edge_checkpoint.csv.gz"),compression="gzip",keep_default_na=False)
        b=pd.read_csv(z.open("stage125_trait_state_checkpoint.csv"),keep_default_na=False)
    assert len(a)==45518 and len(b)==5350
    sets={}
    for panel in ["NHM_tube_hue"]+(["author_morphology"] if author_available else []):
        names=set(b.loc[b.panel==panel,"plant"])
        p=edge_set(a,names);q=edge_set(e,names)
        if p!=q:raise ValueError("complete-case original edge replay failed: "+panel+str((len(p),len(q),len(p-q),len(q-p))))
        sets[panel]=len(p)
    return sets

def run(a):
    if digest(a.source,"md5")!=MD5 or digest(a.source,"sha256")!=GLOBI_SHA:raise ValueError("original GloBI digest drift")
    panels,info,all_nhm=trait_panels(a.archives,a.author)
    names=set().union(*(set(d.species) for d in panels.values()))
    native,meta=wcvp_regions(a.wcvp,names)
    family,_=source_families(a.wcvp,all_nhm|names)
    header,cols=columns(a.source)
    if not {"bee","plant","bee_family","longitude","latitude","interaction","source","reference","reference_doi","source_doi"}<=set(cols):
        raise ValueError("original GloBI mandatory columns drift")
    tree,codes,geo=geometries(a.tdwg)
    e,raw=read_global(a.source,cols,names,tree,codes,native)
    assert raw["source_rows"]==981982 and len(e)>0
    rows=[];audit={}
    for label,t in panels.items():
        q=t[t.species.isin(family)].copy()
        q["family"]=q.species.map(family)
        conflicts=0
        if "source_family" in q:
            ok=q.source_family.str.casefold().eq(q.family.str.casefold())
            conflicts=int((~ok).sum());q=q[ok].copy()
        q["state_label"]=q.state.map(str)
        st={v:i for i,v in enumerate(sorted(q.state_label.unique()))}
        q["state"]=q.state_label.map(st)
        rows.append(q.rename(columns={"species":"plant"}).assign(panel=label)[["panel","plant","family","state","state_label"]])
        x=e[e.plant.isin(q.species)];d=x[x.direct]
        audit[label]={"original_trait_species":len(t),"WCVP_family_matched_species":len(q),"author_family_conflict_exclusions":conflicts,
            "matched_all_plant_species":int(x.plant.nunique()),"matched_all_bee_species":int(x.bee.nunique()),
            "direct_plant_species":int(d.plant.nunique()),"direct_bee_species":int(d.bee.nunique()),
            "direct_TDWG_regions":int(d.region.nunique()),"direct_source_labels":int(d.source.nunique()),
            "direct_provenance_deduplicated_rows":len(d)}
    t=pd.concat(rows,ignore_index=True)
    assert not t.duplicated(["panel","plant"]).any()
    replay=replay_previous(a.previous,e,t,a.author is not None)
    a.outdir.mkdir(parents=True,exist_ok=True)
    e.to_csv(a.outdir/"stage129_expanded_edges.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    t.to_csv(a.outdir/"stage129_single_trait_states.csv",index=False)
    out={"original_GloBI_SHA256":GLOBI_SHA,"original_complete_case_artifact_SHA256":OLD_SHA,
        "original_complete_case_edges_replayed":replay,"original_source_audit":raw,"WCVP_audit":meta,"geometry_audit":geo,
        "trait_source_coverage":info,"panel_coverage":audit,"source_rows_deduplicated":len(e),
        "source_scope_complete":a.author is not None,"no_local_availability_or_causal_claim":True,
        "source_author_attribution":"Noori et al. 2026, DOI 10.5281/zenodo.18303036; NHM plant-traits; Keasar & Bodner 10.1002/ajb2.70125"}
    (a.outdir/"stage129_expanded_source_receipt.json").write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE129_EXPANDED_SOURCE",json.dumps(out,sort_keys=True,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","archives","wcvp","tdwg","previous","outdir"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--author",type=Path)
    run(p.parse_args())
