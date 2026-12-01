#!/usr/bin/env python3
"""Outcome-free feasibility audit of inter-island same-plant comparisons.

No trait distances, null permutations, effect sizes, or inferential models.
Source-first: public external observations and neutral geography only.
"""
import argparse, collections, hashlib, io, itertools, json, math, pathlib, tempfile, zipfile
import numpy as np
import pandas as pd
from external_euppollnet_bee_loss import BASE, SOURCES, GEO as GEO_URL, GEO_SHA, PLANT, download
from external_euppollnet_channel_retention import prepare
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components
from external_euppollnet_spatial_scaling import assign_genus
from tropical_pollinator_source_preflight import get

GATE={"source_components":10,"plant_species":50,"plant_genera":20,
      "study_year_coordinate_pairs":30,"geographic_clusters":3}
# Geography below copied from historical external-only PR #85, not its fitted output.
def digest(b):
    return hashlib.sha256(b).hexdigest()

def geography(rr):
    import geopandas as gpd
    from shapely import make_valid
    from shapely.ops import unary_union
    from shapely.geometry import Point
    raw=get(GEO_URL,maxbytes=300_000_000)
    assert digest(raw)==GEO_SHA,"GSHHG pinned source checksum mismatch"
    with tempfile.TemporaryDirectory() as tmp,zipfile.ZipFile(io.BytesIO(raw)) as z:
        dest=pathlib.Path(tmp)
        found=[]
        for n in z.namelist():
            p=pathlib.PurePosixPath(n)
            if p.name.startswith("GSHHS_h_L1."):
                (dest/p.name).write_bytes(z.read(n));found.append(p.name)
        assert "GSHHS_h_L1.shp" in found
        g=gpd.read_file(dest/"GSHHS_h_L1.shp")
    if g.crs is None:
        raise ValueError("GSHHG CRS absent")
    g=g.to_crs(4326)
    key=next((x for x in ("sibling_id","SIBLING_ID","id","ID") if x in g),None)
    if key is None:
        raise ValueError("GSHHG source id absent")
    grouped=g.groupby(key,sort=True)
    pieces=[(str(i),make_valid(unary_union(list(v.geometry)))) for i,v in grouped]
    land=gpd.GeoDataFrame({"unit":[a for a,_ in pieces]},geometry=[b for _,b in pieces],crs=4326)
    land["area_km2"]=land.to_crs(6933).area/1e6
    # Positive membership only, no unmatched point treated as mainland.
    # Include islands >=20 km2; smaller/ambiguous/unmapped remain unresolved.
    land=land.loc[land.area_km2>=20].copy()
    assert 3<=int((land.area_km2>7_000_000).sum())<=9
    pts=gpd.GeoDataFrame({"ix":range(len(rr))},geometry=[Point(z["lon"],z["lat"]) for z in rr],crs=4326)
    j=gpd.sjoin(pts,land[["unit","area_km2","geometry"]],predicate="within",how="inner")
    for i,z in enumerate(rr):
        m=j.loc[j.ix.eq(i)]
        if len(m)!=1:
            z["class"]="unresolved"
            continue
        a=m.iloc[0]
        z["class"]="mainland" if a.area_km2>7_000_000 else "island"
        z["unit"]=str(a.unit)
        geom=land.loc[land.unit.eq(a.unit),"geometry"].iloc[0]
        z["coast_clear"]=bool(geom.boundary.distance(pts.geometry.iloc[i])>.005)
    return {"source_sha256":digest(raw),"area_min_km2":20,"continental_threshold_km2":7_000_000,"unmatched_or_small_is_unresolved":True,"classification_counts":dict(collections.Counter(x["class"] for x in rr))}


def classify(coords):
    controls=[(46.5,2.5,"mainland"),(52.5,-1.5,"island"),
              (64.8,-18.5,"island"),(45.,-35.,"unresolved")]
    points=[{"lat":float(y),"lon":float(x)} for y,x in sorted(set(coords)|{(y,x) for y,x,_ in controls})]
    rec=geography(points)
    lookup={(p["lat"],p["lon"]):p for p in points}
    for y,x,c in controls:
        assert lookup[(y,x)]["class"]==c, "fixed geographic control failed"
    assert lookup[(52.5,-1.5)]["unit"]!=lookup[(64.8,-18.5)]["unit"]
    rec["fixed_controls_passed"]=len(controls)
    return {c:lookup[c] for c in coords},rec

def make_sites(d,lookup,linked=False):
    sites={}
    for (study,year,lat,lon),g in d.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        geo=lookup[(lat,lon)]
        # All-visitor census is an upper bound without carrier-size restriction.
        if linked and (g[PLANT].nunique()<5 or g.name.nunique()<5):continue
        if geo["class"]!="island":continue
        roster=g.groupby(PLANT).name.agg(set).to_dict() if linked else {p:set() for p in g[PLANT].unique()}
        sites.setdefault((study,int(year)),[]).append({
            "coord":(float(lat),float(lon)),"unit":geo["unit"],
            "block":(math.floor(lat/10),math.floor(lon/10)),
            "clear":geo.get("coast_clear",False),"roster":roster})
    return sites

def rows(sites,mode):
    out=[]
    for (study,year),ss in sorted(sites.items()):
        for a,b in itertools.combinations(ss,2):
            if a["unit"]==b["unit"]:continue
            for p in sorted(a["roster"].keys()&b["roster"].keys()):
                if mode in ("turnover","strict"):
                    aa,bb=a["roster"][p],b["roster"][p]
                    minimum=2 if mode=="strict" else 1
                    if min(len(aa-bb),len(bb-aa))<minimum:continue
                out.append({"study":study,"year":year,"plant":p,
                            "site_a":a["coord"],"site_b":b["coord"],
                            "unit_a":a["unit"],"unit_b":b["unit"],
                            "block_a":a["block"],"block_b":b["block"],
                            "coast_clear":bool(a["clear"] and b["clear"])})
    cols=["study","year","plant","site_a","site_b","unit_a","unit_b","block_a","block_b","coast_clear"]
    return pd.DataFrame(out,columns=cols)

def geographic_clusters(r):
    # Connect contributing island units whenever they occur in the same
    # fixed 10-degree cell or in an observed candidate pair. A connected
    # group is a deliberately conservative geographical coverage proxy,
    # not a named archipelago or independent sampling unit.
    parent={}
    def root(x):
        parent.setdefault(x,x)
        while parent[x]!=x:
            parent[x]=parent[parent[x]];x=parent[x]
        return x
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    cells={}
    for z in r.itertuples():
        union(z.unit_a,z.unit_b)
        for u,b in ((z.unit_a,z.block_a),(z.unit_b,z.block_b)):
            if b in cells:union(u,cells[b])
            else:cells[b]=u
    return len({root(u) for u in parent})

def counts(r,mp,linked_gate=False):
    r,na=assign_genus(r)
    cs=set(r.study.map(mp))
    assert not r.study.map(mp).isna().any()
    units=set(r.unit_a)|set(r.unit_b)
    blocks=set(r.block_a)|set(r.block_b)
    v={"comparisons":len(r),"plant_species":int(r.exact_name.nunique()),
       "plant_genera":int(r.genus.nunique()),"study_ids":int(r.study.nunique()),
       "source_components":len(cs),
       "study_years":len(r[["study","year"]].drop_duplicates()),
       "study_year_coordinate_pairs":len(r[["study","year","site_a","site_b"]].drop_duplicates()),
       "study_year_island_pairs":len({(z.study,z.year,tuple(sorted((z.unit_a,z.unit_b)))) for z in r.itertuples()}),
       "distinct_islands":len(units),
       "distinct_island_pairs":len({tuple(sorted((z.unit_a,z.unit_b))) for z in r.itertuples()}),
       "ten_degree_blocks":len(blocks),"geographic_clusters":geographic_clusters(r),
       "same_block_comparisons":sum(int(a==b) for a,b in zip(r.block_a,r.block_b)),
       "name_audit":na}
    if linked_gate:
        v["gate_requirements"]={k:{"observed":v[k],"minimum":n,"pass":v[k]>=n} for k,n in GATE.items()}
        v["pre_null_support_gate"]=all(x["pass"] for x in v["gate_requirements"].values())
    return v

def panel(raw,prepared,tax,carrier_names,lookup,mp,expected=None):
    fm=tax.set_index("name").family.to_dict()
    q=prepared.loc[prepared.group.eq("bee")&prepared.name.isin(carrier_names)&prepared.name.map(fm).eq(prepared.family)].copy()
    allsites=sum(1 for _,g in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True)
                 if g[PLANT].nunique()>=5 and g.name.nunique()>=5)
    identity={"linked_visit_rows":len(q),"linked_visitor_species":int(q.name.nunique()),"eligible_coordinate_networks_all_land":allsites}
    if expected is not None:assert tuple(identity.values())==expected, f"parent carrier census drift: {identity}"
    a=make_sites(raw,lookup);b=make_sites(q,lookup,linked=True)
    aa=rows(a,"same");bb=rows(b,"same");cc=rows(b,"turnover");dd=rows(b,"strict")
    return {"parent_carrier_identity":identity,
            "all_visitor_island_networks":sum(map(len,a.values())),
            "linked_eligible_island_networks":sum(map(len,b.values())),
            "same_plant_all_visitor_upper_bound":counts(aa,mp),
            "same_plant_linked_eligible_networks":counts(bb,mp),
            "two_sided_exclusive_pre_null":counts(cc,mp,True),
            "strict_two_exclusive_each_pre_null":counts(dd,mp,True),
            "coast_clear_two_sided_pre_null":counts(cc.loc[cc.coast_clear],mp,True)}

def self_test():
    def z(coord,unit,roster,block=(0,0),clear=True):
        return {"coord":coord,"unit":unit,"roster":roster,"block":block,"clear":clear}
    A=z((1,1),"I1",{"Genus species":{"a","b"},"Other species":{"a"}})
    B=z((2,2),"I2",{"Genus species":{"b","c"},"Other species":{"a","c"}})
    C=z((3,3),"I1",{"Genus species":{"d"}},clear=False)
    ss={("s",2020):[A,B,C],("s",2021):[A]}
    mp={"s":"s"}
    same=counts(rows(ss,"same"),mp)
    x=counts(rows(ss,"turnover"),mp,True)
    assert same["comparisons"]==3 and same["distinct_islands"]==2
    assert x["comparisons"]==2 and x["plant_species"]==1 and x["geographic_clusters"]==1
    assert not x["pre_null_support_gate"]
    assert counts(rows(ss,"strict"),mp)["comparisons"]==0
    assert counts(rows({},"turnover"),mp)["plant_species"]==0
    print("FD_INTER_ISLAND_COUNTS_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,_,tp=load_traits()
    tab,_=corrected_traits(m,"bee")
    assert len(tab)==1754
    carrier_names=set(tab);del tab,m
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);npins={}
        for f,(sha,blob) in SOURCES.items():npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False)
        assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        keys,sa=scope(md);mp,ma=components(md)
        disc=prepare(raw,md);val=prepare(raw,md,eligible_study_year=keys)
        d,_=prepare_network(raw,md);v,_=prepare_network(raw,md,eligible_study_year=keys)
        assert not set(d.Study_id)&set(v.Study_id)
        coords=set(zip(disc.Latitude,disc.Longitude))|set(zip(val.Latitude,val.Longitude))
        lookup,geo=classify(coords)
        print("FD_INTER_ISLAND_GEOGRAPHY_OK",json.dumps(geo),flush=True)
        discovery=panel(disc,d,tax,carrier_names,lookup,mp,(45164,484,126))
        validation=panel(val,v,tax,carrier_names,lookup,mp,(438950,501,633))
        dc={mp[s] for s in sa["discovery_study_ids"]}
        disjoint_ids={s for s in keys.Study_id if mp[s] not in dc}
        strict=panel(val.loc[val.Study_id.isin(disjoint_ids)],v.loc[v.Study_id.isin(disjoint_ids)],tax,carrier_names,lookup,mp)
        combined=panel(pd.concat([disc,val]),pd.concat([d,v]),tax,carrier_names,lookup,mp)
        passed=validation["two_sided_exclusive_pre_null"]["pre_null_support_gate"]
        out={"protocol":"counts-only; no trait distances or null draws; no fitted effect",
             "network_source_pins":npins,"trait_source_pins":tp,"geography":geo,
             "source_component_audit":ma,"discovery":discovery,"validation":validation,
             "validation_excluding_discovery_linked_components":strict,
             "combined_descriptive_only":combined,
             "decision":"eligible_for_separate_predeclared_effect_test_not_yet_performed" if passed else "stop_insufficient_pre_null_support_keep_general_paper",
             "limitations":"Pre-null candidates are upper bounds; null acceptance and dependence may reduce support. Ten-degree blocks and connected island groups are geographic coverage proxies, not named archipelagos or independently sampled regions. No inferred species absence or historical loss; no overlap audit with island Ch1 S12.3; no project-derived inputs."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_INTER_ISLAND_SUPPORT_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
