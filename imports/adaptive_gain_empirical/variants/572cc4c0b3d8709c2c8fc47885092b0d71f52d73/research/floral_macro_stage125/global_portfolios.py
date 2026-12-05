#!/usr/bin/env python3
"""Global geographic transfer of recorded floral host portfolios (not pollinator
preferences, actual flower reward, or cognition). Noori et al. 2026 curated
GloBI v3.1, DOI 10.5281/zenodo.18303036 CC BY 4.0. Native scope uses
strict WCVP accepted species + point TDWG3 native-range membership.
"""
import argparse,csv,hashlib,itertools,json,math,sys
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np,pandas as pd,shapely
from pyproj import Transformer
BASE=Path(__file__).resolve().parents[1]
for folder in ("floral_macro_stage119","floral_macro_stage87","floral_macro_stage88"):
    sys.path.insert(0,str(BASE/folder))
from budgeted_reward import members,read_table,HASHES,species,hue
from global_native_floral_signal_tdwg3 import wcvp_regions,WCVP_SHA
from global_gbif_bombus_tdwg3_observed_richness import geometries
from source_taxonomic_family_exclusion_native_flora import source_families
from eupp_guild_tube import read,num
MD5="a8e280aad62f2f6d99ff00f84ef30cd1"
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
MAPPING={
 "bee":("scientificName","bee_species","beeSpecies","beeScientificName"),
 "plant":("plant_species","plantSpecies"),
 "bee_family":("bee_family","beeFamily"),
 "longitude":("x","decimalLongitude","longitude"),
 "latitude":("y","decimalLatitude","latitude"),
 "interaction":("interactionTypeName","interaction_type","interactionType"),
 "reference":("referenceCitation","reference_citation","citation","reference"),
 "source":("database","ref","source","dataset","datasetName"),
 "reference_doi":("referenceDoi",),
 "source_doi":("sourceDOI",)}
DIRECT={"visitsflowersof","hasflowersvisitedby","pollinates","pollinatedby","visitsflowerof","flowervisitorof","hasflowervisitor"}
def norm(s):return "".join(c for c in str(s).casefold() if c.isalnum())
def digest(path,kind):
    h=hashlib.new(kind)
    with path.open("rb") as f:
        for b in iter(lambda:f.read(4*1024*1024),b""):h.update(b)
    return h.hexdigest()
def columns(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        h=next(csv.reader(f))
    result={}
    for label,aliases in MAPPING.items():
        hits=[v for v in h if v in aliases]
        # Prefer exact author R-script names; when multiple coordinate/name
        # fields exist, fail rather than guessing which identifies records.
        if len(hits)==1:result[label]=hits[0]
    return h,result
def morphology_states(m):
    m=m.dropna(subset=["tube","shape","symmetry"]).copy()
    if m.empty:raise ValueError("no complete original morphology rows")
    if m.species.duplicated().any():raise ValueError("ambiguous morphology species")
    cuts=np.unique(np.quantile(m["tube"],[.25,.5,.75]))
    # DataFrame.shape is the two-element dimension tuple, NOT the shape
    # column. Access every trait by its explicit column key.
    m["state"]=list(zip(np.digitize(m["tube"],cuts),m["shape"],m["symmetry"]))
    return m,cuts

def traits(author,archives):
    raw=members(author)
    if any(hashlib.sha256(raw[k]).hexdigest()!=HASHES[k] for k in HASHES):raise ValueError("original morphology SHA drift")
    m,_=read_table(raw["morphology"],"morphology")
    # Fit bins on all source morphology traits, without interaction outcomes.
    # Author tube scale kept separate from NHM cm.
    m,cuts=morphology_states(m)
    t=read(archives,14313209081);t["species"]=t.taxon.map(species)
    t=t.dropna(subset=["species"]).copy()
    t["tube_min"]=t["corolla tube min. length [cm]"].map(num)
    t["tube_max"]=t["corolla tube max. length [cm]"].map(num)
    t["hue"]=t.apply(hue,axis=1)
    t=t[t.tube_min.notna()&t.tube_max.notna()&t.tube_min.le(t.tube_max)&t.hue.notna()&t.hue.ne("multiple_hue_words")].copy()
    if t.species.duplicated().any():raise ValueError("NHM ambiguous species")
    if t.empty:raise ValueError("no complete original NHM tube/hue rows")
    cuts2=np.unique(np.quantile(t.tube_max,[.25,.5,.75]))
    t["state"]=list(zip(np.digitize(t.tube_max,cuts2),t.hue))
    return {"author_morphology":m[["species","state"]],"NHM_tube_hue":t[["species","state"]]},{"author_log1p_tube_cuts":cuts.tolist(),"NHM_cm_tube_cuts":cuts2.tolist()}
def locate(df,tree,codes):
    pts=shapely.points(df.longitude.to_numpy(),df.latitude.to_numpy())
    hits=tree.query(pts,predicate="within")
    result=np.full(len(df),None,dtype=object)
    ids,counts=np.unique(hits[0],return_counts=True)
    unique=set(ids[counts==1])
    for i,j in zip(hits[0],hits[1]):
        if i in unique:result[i]=codes[j]
    return result
def read_global(path,cols,panel_names,tree,codes,native):
    mapper={v:k for k,v in cols.items()}
    chunks=[];n=0;types=Counter();bees=set();plants=set();geo=0;match=0;native_n=0
    transformer=Transformer.from_crs(4326,6933,always_xy=True)
    databases=Counter();native_types=Counter();direct_types=Counter()
    # Separate exact direct flower/pollination labels from broader all
    # recorded associations; unspecified interaction types are never direct.
    for raw in pd.read_csv(path,usecols=list(mapper),chunksize=100000,dtype=str,low_memory=False):
        n+=len(raw);d=raw.rename(columns=mapper)
        types.update(d.interaction.fillna("MISSING"))
        if "source" in d:databases.update(d["source"].fillna("MISSING"))
        d["bee"]=d.bee.map(species);d["plant"]=d.plant.map(species);d["bee_family"]=d.bee_family.str.casefold().str.strip()
        d=d[d.bee.notna()&d.plant.notna()&d.bee_family.isin(FAMILIES)].copy()
        bees.update(d.bee);plants.update(d.plant)
        for c in ("latitude","longitude"):d[c]=pd.to_numeric(d[c],errors="coerce")
        d=d[d.latitude.between(-85,85)&d.longitude.between(-180,180)&~(d.latitude.eq(0)&d.longitude.eq(0))].copy()
        geo+=len(d)
        d=d[d.plant.isin(panel_names)].copy();match+=len(d)
        if not len(d):continue
        d["region"]=locate(d,tree,codes)
        d=d[d.region.notna()].copy()
        mask=[sp in native.get(region,set()) for sp,region in zip(d.plant,d.region)]
        d=d[np.asarray(mask,dtype=bool)].copy();native_n+=len(d)
        if not len(d):continue
        native_types.update(d.interaction.fillna("MISSING"))
        d["direct"]=d.interaction.map(norm).isin(DIRECT)
        direct_types.update(d.loc[d.direct,"interaction"].fillna("MISSING"))
        # Use exact literal reference as provenance, not presumed study ID.
        # Missing reference never becomes a fabricated independent source.
        d["reference"]=d.get("reference",pd.Series(index=d.index,dtype=object))
        d["source"]=d.get("source",pd.Series(index=d.index,dtype=object))
        for field in ("reference_doi","source_doi"):
            if field not in d:d[field]=None
        x,y=transformer.transform(d.longitude.to_numpy(),d.latitude.to_numpy())
        for scale in (500000,1000000):
            d["x"+str(scale)]=np.floor(x/scale).astype(int);d["y"+str(scale)]=np.floor(y/scale).astype(int)
        chunks.append(d[["bee","plant","bee_family","region","direct","reference","source","reference_doi","source_doi","x500000","y500000","x1000000","y1000000"]])
    if n!=981982:raise ValueError("published original source record count drift "+str(n))
    out=pd.concat(chunks,ignore_index=True).drop_duplicates() if chunks else pd.DataFrame()
    return out,{"source_rows":n,"strict_bee_species":len(bees),"strict_plant_species":len(plants),"coordinate_valid_rows":geo,"trait_matched_coordinate_rows":match,"native_TDWG3_matched_rows":native_n,"interaction_type_counts":dict(types),"database_counts":dict(databases),"native_matched_interaction_types":dict(native_types),"native_direct_interaction_types":dict(direct_types)}
def profile(host,pool,family,states,k):
    # Match host plant family composition exactly; the comparison pool is
    # other recorded plants, NOT an independently measured available flora.
    hc=Counter(family[p] for p in host);local=defaultdict(list)
    for p in pool:local[family[p]].append(states[p])
    obs=np.bincount([states[p] for p in host],minlength=k)/len(host)
    exp=np.zeros(k)
    for f,n in hc.items():
        a=local[f]
        if len(a)<n:raise ValueError("host not in local reference pool")
        exp+=n/len(host)*np.bincount(a,minlength=k)/len(a)
    return obs-exp
def supported(host):
    return len(host)>=5 and len({p.split()[0] for p in host})>=3
def pair_test(d,state,family,scale):
    # For every receiver choose ONE most widely separated eligible pair
    # before examining state similarities. Exclude all shared plants from
    # both local recorded pools, ensuring zero cross-cell plant identity.
    x,y="x"+str(scale),"y"+str(scale);d=d.copy()
    d["cell"]=list(zip(d[x],d[y]))
    d=d[d.plant.isin(state)&d.plant.isin(family)]
    # one plant association per bee per cell; source/record multiplicity
    # cannot increase host count.
    g=d[["bee","bee_family","plant","cell"]].drop_duplicates()
    pools={c:set(q.plant) for c,q in g.groupby("cell")}
    fam={b:set(q.bee_family) for b,q in g.groupby("bee")}
    host={k:set(q.plant) for k,q in g.groupby(["bee","cell"])}
    cells_by_bee=defaultdict(list);bees_by_cell=defaultdict(list)
    for (b,c),p in host.items():
        if supported(p) and len(pools[c])>=20 and len(fam[b])==1:
            cells_by_bee[b].append(c);bees_by_cell[c].append(b)
    records=[];k=len(set(state.values()))
    for b,cs in sorted(cells_by_bee.items()):
        if len(cs)<2:continue
        # Limit computational cost without looking at the outcome: the
        # 30 largest cell host sets, ordered deterministically by key.
        cs=sorted(cs,key=lambda c:(-len(host[b,c]),c))[:30]
        pairs=sorted(itertools.combinations(sorted(cs),2),key=lambda p:(-sum((a-z)**2 for a,z in zip(*p)),p))
        chosen=None
        for c1,c2 in pairs:
            if sum((a-z)**2 for a,z in zip(c1,c2))<4:continue
            p1=pools[c1]-pools[c2];p2=pools[c2]-pools[c1]
            a=host[b,c1]&p1;v=host[b,c2]&p2
            if not supported(a) or not supported(v) or min(len(p1),len(p2))<20:continue
            # Different-receiver control in the SAME destination cell, same
            # bee family and comparable observed host richness. Prefer another
            # bee genus as sensitivity is reported separately below.
            alt=[]
            for other in bees_by_cell[c2]:
                if other==b or fam[other]!=fam[b]:continue
                w=host[other,c2]&p2
                if not supported(w) or not .5<=len(w)/len(v)<=2:continue
                alt.append((other,w))
            if not alt:continue
            chosen=(c1,c2,p1,p2,a,v,alt);break
        if chosen is None:continue
        c1,c2,p1,p2,a,v,alt=chosen
        A=profile(a,p1,family,state,k);V=profile(v,p2,family,state,k)
        others=[float(A@profile(w,p2,family,state,k)) for _,w in alt]
        diff=float(A@V)-float(np.mean(others))
        distinct_genus=[z for (other,_),z in zip(alt,others) if other.split()[0]!=b.split()[0]]
        records.append({"bee":b,"bee_genus":b.split()[0],"bee_family":next(iter(fam[b])),"cell1":c1,"cell2":c2,"hosts1":len(a),"hosts2":len(v),"alternatives":len(alt),"same_receiver_alignment":float(A@V),"different_receiver_alignment":float(np.mean(others)),"delta":diff,"different_genus_delta":float(A@V)-float(np.mean(distinct_genus)) if distinct_genus else None})
    if not records:return {"status":"insufficient_support","n_receiver_species":0},[]
    z=pd.DataFrame(records);v=z.groupby("bee_genus").delta.mean()
    status="estimated_descriptive" if len(z)>=20 and z.bee_genus.nunique()>=5 and len(set(zip(z.cell1,z.cell2)))>=5 else "insufficient_support"
    result={"status":status,"n_receiver_species":len(z),"n_receiver_genera":int(z.bee_genus.nunique()),"n_receiver_families":int(z.bee_family.nunique()),"n_cell_pairs":len(set(zip(z.cell1,z.cell2))),"eligible_species_cell_portfolios":sum(len(cs) for cs in cells_by_bee.values()),"same_receiver_median_alignment":float(z.same_receiver_alignment.median()),"different_receiver_median_alignment":float(z.different_receiver_alignment.median()),"equal_receiver_genus_mean_delta":float(v.mean()),"positive_receiver_genera":int((v>0).sum()),"positive_receiver_species":int((z.delta>0).sum()),"different_genus_control_n":int(z.different_genus_delta.notna().sum()),"no_iid_pvalues":True}
    # A conservative leverage screen, not independent geographic replication.
    vals=[float(v.drop(i).mean()) for i in v.index if len(v)>1]
    result["leave_one_receiver_genus_out_minmax"]=[min(vals),max(vals)] if vals else None
    return result,records
def run(path,author,archives,wcvp,tdwg,outdir):
    if digest(path,"md5")!=MD5:raise ValueError("Zenodo original CSV MD5 mismatch")
    source_sha=digest(path,"sha256")
    if source_sha!="d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0":
        raise ValueError("Stage125 first original CSV SHA256 changed")
    headers,cols=columns(path)
    outdir.mkdir(parents=True,exist_ok=True)
    # Publish actual schema even if no safe semantic mapping.
    receipt={"original_md5":MD5,"source_sha256":source_sha,"headers":headers,"exact_header_mapping":cols}
    (outdir/"stage125_original_schema.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    required={"bee","plant","bee_family","longitude","latitude","interaction","source","reference","reference_doi","source_doi"}
    if not required<=set(cols):raise ValueError("source schema needs review; no inferred columns")
    panels,cut=traits(author,archives);names=set().union(*(set(x.species) for x in panels.values()))
    native,meta=wcvp_regions(wcvp,names)
    # The Stage88 source-family reader verifies >=50k accepted names, so
    # give it the full original NHM source universe plus the new panel names,
    # then restrict the result to the two prespecified panels.
    full_source_names=set(read(archives,14313209081).taxon.map(species).dropna())
    family,_=source_families(wcvp,names|full_source_names)
    family={p:f for p,f in family.items() if p in names}
    tree,codes,geo_audit=geometries(tdwg)
    data,raw=read_global(path,cols,names,tree,codes,native)
    if not len(data):raise ValueError("no native source/trait matches")
    # Compact derived checkpoint of unique observed edges at grid resolution,
    # with database and citation provenance only, no raw records or coordinates.
    # CC BY 4.0 original Noori et al. DOI 10.5281/zenodo.18303036.
    data.to_csv(outdir/"stage125_native_trait_matched_edge_checkpoint.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    (outdir/"stage125_source_match_checkpoint.json").write_text(json.dumps({"source":receipt,"global_source_audit":raw,"trait_panels":{k:len(v) for k,v in panels.items()},"WCVP_source_audit":meta,"source_geo_audit":geo_audit,"no_portfolio_results_yet":True},indent=2,sort_keys=True)+"\n")
    result={"doi":"10.5281/zenodo.18303036","source":receipt,"global_source_audit":raw,"WCVP_source_audit":meta,"source_geo_audit":geo_audit,"trait_bins_outcome_blind":cut,"panels":{},"native_range_not_local_availability":True,"direct_types_only_vs_all_associations_separate":True,"prior_37_floral_outcome_rows_not_joined":True,"no_cognitive_or_causal_adaptation_claim":True}
    allrows=[]
    for label,t in panels.items():
        st={v:i for i,v in enumerate(sorted(set(t.state)))}
        states={p:st[s] for p,s in zip(t.species,t.state)}
        p=data[data.plant.isin(states)].copy() if len(data) else data
        result["panels"][label]={"original_trait_species":len(states),"matched_plant_species":int(p.plant.nunique()) if len(p) else 0,"matched_bee_species":int(p.bee.nunique()) if len(p) else 0,"matched_TDWG_regions":int(p.region.nunique()) if len(p) else 0,"panels":{}}
        if not len(p):continue
        for scope,q in (("direct_flower_types",p[p.direct]),("all_recorded_bee_plant_associations",p)):
            for scale in (500000,1000000):
                diag,rows=pair_test(q,states,family,scale)
                key=scope+"_"+str(scale)
                result["panels"][label]["panels"][key]=diag
                allrows.extend({"trait_panel":label,"source_scope":scope,"scale_m":scale,**z} for z in rows)
    (outdir/"stage125_global_portfolio_receipt.json").write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    # Derived aggregate score rows, not raw location/citation records.
    pd.DataFrame(allrows).to_csv(outdir/"stage125_receiver_portfolio_diagnostics.csv",index=False)
    print("STAGE125_GLOBAL_RECEIVER_PORTFOLIOS",json.dumps(result,sort_keys=True,allow_nan=False))
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","author","archives","wcvp","tdwg","outdir"):p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args();run(a.source,a.author,a.archives,a.wcvp,a.tdwg,a.outdir)
