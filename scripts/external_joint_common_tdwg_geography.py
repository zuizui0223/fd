#!/usr/bin/env python3
"""External-source geographic-grain sensitivity on identical focal webs.
Bee records and WCVP native lists share TDWG3 IDs, not detection processes.
"""
import argparse,collections,csv,io,json,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from pyproj import CRS,Transformer
import shapely
from shapely.geometry import shape
from shapely.strtree import STRtree
from external_joint_local_partner_overlap import (
 ROOT,LEDGER,acquire_needed,distributions,load_pinned,corrected_traits,select,
 grid_inputs,scope,components,prepare_network,BASE,SOURCES,download,PLANT,name,
 complementarity,NHM,NSHA,NBLOB,WCVP,WSHA,strict,num,support,gate,sample,both,
 self_test as parent_test)
from external_joint_common_record_grid import make_sites_named
PARENT=ROOT/"results/20261203_regional_lineage_shock/joint_local_partner_overlap_verified_job_log.json"
GEOMETRY="https://raw.githubusercontent.com/tdwg/wgsrpd/master/geojson/level3.geojson"
GEO_BLOB="91104e5159e31f88154833a51d3b0d1c9271083f"
MIN_CELLS=10
MIN_REGIONS=10
MIN_RECORDED_AND_UNRECORDED=2
ROLES=("bee","plant")
def floral_with_regions(work):
    f=work/"nhm.csv";pin=download(NHM,f,NSHA,26000000,NBLOB)
    z=work/"wcvp.zip";wp=download(WCVP,z,WSHA,110000000)
    tr={};seen=set();n=0
    with f.open(encoding="utf-8-sig",newline="") as h:
        for row in csv.DictReader(h):
            n+=1;s=strict(row["taxon"])
            if s is None:continue
            if s in seen:raise ValueError("duplicate normalized NHM label")
            seen.add(s)
            lo=num(row["corolla tube min. length [cm]"]);hi=num(row["corolla tube max. length [cm]"])
            if lo is not None and hi is not None and lo<=hi:tr[s]=hi
    assert n==59369 and len(tr)==11252
    ranks=dict(zip(sorted(tr),(rankdata([tr[s] for s in sorted(tr)],method="average")-.5)/len(tr)))
    ids=collections.defaultdict(set);families=collections.defaultdict(set)
    with zipfile.ZipFile(z) as a:
        with io.TextIOWrapper(a.open("wcvp_names.csv"),encoding="utf-8",errors="replace",newline="") as h:
            reader=csv.DictReader(h,delimiter="|");fc=[k for k in reader.fieldnames if k.casefold() in {"family","family_name"}]
            assert len(fc)==1
            for row in reader:
                if row["taxon_rank"].strip().casefold()!="species" or row["taxon_status"].strip().casefold()!="accepted":continue
                s=strict(row["taxon_name"])
                if s not in tr:continue
                ids[s].add(row["plant_name_id"].strip())
                v=row[fc[0]].strip().casefold().replace(" ","")
                if v:families[s].add(v)
        fam={s:next(iter(v)) for s,v in families.items() if len(v)==1}
        print("FD_FLORAL_FRAME_COUNTS",len(tr),len(fam),flush=True)
        assert len(fam)==10685,"prior AG accepted-family trait frame mismatch"
        valid={next(iter(v)):s for s,v in ids.items() if s in fam and len(v)==1 and next(iter(v))}
        states=collections.defaultdict(set)
        with io.TextIOWrapper(a.open("wcvp_distribution.csv"),encoding="utf-8",errors="replace",newline="") as h:
            for row in csv.DictReader(h,delimiter="|"):
                s=valid.get(row["plant_name_id"].strip());r=row["area_code_l3"].strip().upper()
                if s is None or not r:continue
                if row["extinct"].strip()!="0" or row["location_doubtful"].strip()!="0":continue
                t=row["introduced"].strip()
                if t in {"0","1"}:states[r,s].add(t)
    pools=collections.defaultdict(set)
    for (r,s),v in states.items():
        if v=={"0"}:pools[r].add(s)
    pools={r:p for r,p in pools.items() if len(p)>=20}
    names=sorted(set().union(*pools.values()))
    print("FD_FLORAL_NATIVE_FRAME",len(pools),len(names),flush=True)
    assert len(pools)==318 and len(names)==10663,"prior AG native carrier frame mismatch"
    mat=np.array([[s in pools[r] for s in names] for r in sorted(pools)],bool)
    return (names,ranks,fam,mat),{"NHM":pin,"WCVP":wp,"numeric_tubes":len(tr),"family_matched":len(fam),"native_regions":len(pools),"native_carrier_species":len(names)},sorted(pools)
def bee_with_cells():
    old=json.loads(LEDGER.read_text())["result"]
    netold=json.loads((ROOT/"results/20261202_external_macro_trait_loss/macro_trait_loss_from_verified_job_log.json").read_text())["result"]
    data,rec=acquire_needed();dist,census=distributions(data);assert census==old["distribution_census"]
    tax,m,_,pins=load_pinned();itd,_=corrected_traits(m,"bee");assert pins==old["trait_pins"]==netold["source_pins"]
    families,genus,fc,sup=select(tax,itd,dist);assert sup==old["support"] and fc==old["family_support"]
    ns,pres,_,_,xy,blocks=grid_inputs(data,families)
    g=collections.defaultdict(list)
    for i,b in enumerate(blocks):
        if pres[i].sum()>=20:g[tuple(map(int,b))].append(i)
    active={b:ids for b,ids in g.items() if len(ids)>=10}
    assert len(active)==35 and sum(map(len,active.values()))==5068
    mat=np.array([pres[ids].any(0) for b,ids in sorted(active.items())],bool)
    fam={s:f for f,ss in families.items() for s in ss}
    rank=dict(zip(ns,(rankdata([itd[s] for s in ns],method="average")-.5)/len(ns)))
    keep=np.array(sorted(i for ids in active.values() for i in ids),int)
    assert len(keep)==5068 and len(set(keep))==5068
    return (ns,rank,fam,mat),tax,itd,{"source":rec,"trait_pins":pins,"blocks":35,"species":len(ns)},{"xy":xy[keep],"pres":pres[keep],"crs_wkt":data["Grid.prj"].decode("utf-8-sig").strip()}
def geometry(work):
    p=work/"level3.geojson"
    pin=download(GEOMETRY,p,None,100_000_000,GEO_BLOB)
    features=json.loads(p.read_bytes())["features"]
    polys=[];codes=[];invalid=0
    for a in features:
        c=str(a["properties"].get("LEVEL3_COD","")).strip().upper()
        assert c
        g=shape(a["geometry"])
        if g.is_empty or not g.is_valid:invalid+=1;continue
        polys.append(g);codes.append(c)
    assert len(polys)>=350 and invalid==19
    return STRtree(polys),codes,{"source":pin,"valid_features":len(polys),"invalid_features_excluded":invalid}
def assign(tree,codes,lonlat):
    a=tree.query(shapely.points(np.asarray(lonlat,float)),predicate="within")
    hits=collections.defaultdict(set)
    for i,j in zip(a[0],a[1]):hits[int(i)].add(codes[int(j)])
    return [next(iter(hits[i])) if len(hits.get(i,()))==1 else None for i in range(len(lonlat))],{
       "unique_region_centres":sum(len(v)==1 for v in hits.values()),
       "multiple_region_codes":sum(len(v)>1 for v in hits.values()),
       "no_region_match":len(lonlat)-len(hits)}
def aligned_frames(bee,plant,cells,regions,tree,codes):
    crs=CRS.from_wkt(cells["crs_wkt"])
    tf=Transformer.from_crs(crs,4326,always_xy=True)
    lon,lat=tf.transform(cells["xy"][:,0],cells["xy"][:,1])
    assert np.isfinite(lon).all() and np.isfinite(lat).all()
    assert np.all(np.abs(lon)<=180) and np.all(np.abs(lat)<=90)
    assigned,audit=assign(tree,codes,np.column_stack([lon,lat]))
    by=collections.defaultdict(list)
    for i,r in enumerate(assigned):
        if r is not None:by[r].append(i)
    ri={r:i for i,r in enumerate(regions)}
    common=sorted(r for r,v in by.items() if len(v)>=MIN_CELLS and r in ri)
    audit.update(source_grid_crs=crs.to_string(),admitted_bee_cells=len(assigned),
       regions_with_assigned_bee_cells=len(by),regions_with_minimum_bee_cells=sum(len(v)>=MIN_CELLS for v in by.values()),
       common_regions=len(common),common_region_cell_counts_sorted=sorted(len(by[r]) for r in common),
       cells_in_common_regions=sum(len(by[r]) for r in common))
    if len(common)<MIN_REGIONS:return None,audit
    a=np.array([cells["pres"][by[r]].any(0) for r in common],bool)
    b=plant[3][[ri[r] for r in common]]
    assert len(a)==len(b)==len(common)
    return {"bee":(bee[0],a),"plant":(plant[0],b)},audit
def bank(frame,observed):
    names,mat=frame;n=len(mat);m=mat.sum(0)
    ix=[i for i,s in enumerate(names) if s in observed and MIN_RECORDED_AND_UNRECORDED<=m[i]<=n-MIN_RECORDED_AND_UNRECORDED]
    ns=[names[i] for i in ix]
    if len(ix)<2:return {},np.zeros(0),np.zeros((0,0))
    q,_,phi=complementarity(mat[:,ix])
    return {s:i for i,s in enumerate(ns)},q,phi
def restricted_frame(sites,frames):
    banks={r:bank(frames[r],{n for s in sites for pair in s["pairs"][r][2] for n in pair}) for r in ROLES}
    ex=[];co=[];flow=collections.Counter(parent_sites=len(sites))
    for s in sites:
        pair0={};pair1={}
        for r in ROLES:
            ij,x,ids=s["pairs"][r];idx,q,phi=banks[r]
            keep=[i for i,(a,b) in enumerate(ids) if a in idx and b in idx]
            pp=[ids[i] for i in keep];xx=x[keep].copy();yy=xx.copy()
            for i,(a,b) in enumerate(pp):
                ia,ib=idx[a],idx[b];lo,hi=sorted([q[ia],q[ib]])
                yy[i,4:7]=[lo,hi,lo*hi];yy[i,-1]=phi[ia,ib]
            pair0[r]=(ij[keep],xx,pp);pair1[r]=(ij[keep],yy,pp)
        if min(len(pair0[r][2]) for r in ROLES)<3:
            flow["sites_below_three_common_pairs"]+=1;continue
        ex.append(s|{"pairs":pair0});co.append(s|{"pairs":pair1})
    flow["matched_sites"]=len(ex)
    return ex,co,dict(flow),{"variable_geographic_carriers":{r:len(banks[r][0]) for r in ROLES}}
def analyze(sites,frames):
    ex,co,flow,counts=restricted_frame(sites,frames)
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
    out.update(status="common_frame_sampled",original_geography_same_support=both(ex),
               common_TDWG_geography_same_support=both(co),
               changed_proposals=sum(s["changed_proposals"] for s in ex),
               total_proposals=sum(s["proposals"] for s in ex))
    return out
def self_test():
    parent_test()
    from shapely.geometry import box
    t=STRtree([box(0,0,1,1),box(.5,0,1.5,1)])
    a,b=assign(t,["A","B"],[[.25,.5],[.75,.5],[1.25,.5],[3,3]])
    assert a==["A",None,"B",None] and b=={"unique_region_centres":2,"multiple_region_codes":1,"no_region_match":1}
    m=np.array([[1,0]]*5+[[0,1]]*5,bool)
    i,q,phi=bank((["a","b"],m),{"a","b"})
    assert abs(phi[i["a"],i["b"]]-1)<1e-12
    print("FD_JOINT_COMMON_TDWG_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    prev=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);bee,tax,itd,br,cells=bee_with_cells()
        tree,codes,geom=geometry(w);frames,geo=aligned_frames(bee,plant,cells,regions,tree,codes)
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"]
    assert br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    keys,sa=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    disc={mp[s] for s in sa["discovery_study_ids"]};panels={}
    for label,net in (("validation",val),("discovery",dis)):
        sites,flow=make_sites_named(net,bee,plant,tax,itd,mp)
        sp={r:support(sites,r) for r in ROLES}
        assert flow==prev["panels"][label]["flow"] and sp==prev["panels"][label]["support"]
        if not all(gate(v) for v in sp.values()):
            panels[label]={"status":"parent_support_failure","support":sp};continue
        if frames is None:
            panels[label]={"status":"geographic_region_support_failure","parent_support":sp};continue
        panels[label]=analyze(sites,frames)
        if label=="validation":
            ss=[s for s in sites if s["group"] not in disc]
            assert all(support(ss,r)==prev["panels"]["validation"]["exclude_discovery_linked"][r]["equal_pair"]["support"] for r in ROLES)
            panels["validation_excluding_discovery_linked"]=analyze(ss,frames)
    out={"geometry":geom,"geographic_support":geo,"panels":panels,
       "min_common_regions":MIN_REGIONS,"min_admitted_bee_cells_per_region":MIN_CELLS,
       "min_record_and_nonrecord_regions_per_species":MIN_RECORDED_AND_UNRECORDED,
       "same_region_ids_not_same_within_region_coverage":True,"external_geographic_source_processes_still_differ":True,
       "same_focal_pair_rows_and_degree_reference":True,"not_independent_validation":True,
       "no_causal_function_or_actual_occupancy_claim":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_JOINT_COMMON_TDWG_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
