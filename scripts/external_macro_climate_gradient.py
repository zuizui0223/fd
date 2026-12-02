#!/usr/bin/env python3
"""Macro climate gradients on exactly replayed visitor-roster deficits."""
import argparse,collections,hashlib,io,json,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import shapefile
from pyproj import CRS,Transformer
from shapely.geometry import shape,Point,box
from shapely.strtree import STRtree
from external_macro_roster_climate_space import (
    ROOT,SCHEMA,csv,distributions,make_bins,pair_distances,collect,
    roster_census,load_traits,corrected_traits,scope,components,prepare_network,
    BASE,SOURCES,PLANT,download,assign_genus,means,cluster_infer,support,KEYS
)
from external_north_american_measured_intake import get,API
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/roster_climate_space_from_verified_job_log.json"
GENUS_LEDGER=ROOT/"results/20261202_external_macro_trait_loss/roster_genus_climate_from_verified_job_log.json"
EXTRA={"Grid.shp":"19a15db3c50fa41e86dd34d40bea8f27dd477595a912bfd1cd25fc8318028f83",
       "Grid.shx":"63ac00af0d9e8b8bbf3f7c9a98813738ce969c06cf5009760ce4b2af2513e3de"}
VERSION="229629"
EPS=1e-12
KEY=["study","year","plant","genus"]
OUTCOMES=["itd_gain","thermal_gain","differential_gain"]

def acquire_needed():
    old=json.loads(SCHEMA.read_text())["result"]["source"]
    assert old["version_id"]==VERSION
    want={n:old["member_pins"][n]["sha256"] for n in
          ("Aggregated_Data.csv","Diversity_Env_All.csv","Grid.dbf","Grid.prj")}
    want.update(EXTRA)
    b=get(API+"versions/"+VERSION+"/download",135_000_000)
    data={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for k,h in want.items():
            m=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==k]
            assert len(m)==1 and m[0].file_size<=60_000_000
            raw=z.read(m[0]);assert hashlib.sha256(raw).hexdigest()==h
            data[k]=raw
    return data,{"version_id":VERSION,"archive_bytes":len(b),"verified_member_sha256":want,
                 "extra_pin_source":"publisher file-list job 143391433125, run 46861425048"}

def grid_index(data):
    src=shapefile.Reader(shp=io.BytesIO(data["Grid.shp"]),shx=io.BytesIO(data["Grid.shx"]),
                         dbf=io.BytesIO(data["Grid.dbf"]),encoding="latin1")
    grid=[];polys=[]
    for v in src.iterShapeRecords():
        k=int(v.record.as_dict()["layer"])
        p=shape(v.shape.__geo_interface__)
        assert p.is_valid and not p.is_empty and p.area>0
        grid.append(k);polys.append(p)
    assert len(grid)==len(set(grid))==8983
    e=csv(data["Diversity_Env_All.csv"])
    assert len(e)==8809 and e.layer.is_unique and set(e.layer)<=set(grid)
    e=e.set_index("layer")
    transformer=Transformer.from_crs(CRS.from_epsg(4326),CRS.from_wkt(data["Grid.prj"].decode("ascii")),always_xy=True)
    return grid,STRtree(polys),e,transformer

def point_match(site,index):
    grid,tree,e,tr=index
    lat,lon=map(float,site)
    if not(-90<=lat<=90 and -180<=lon<=180):return "invalid_coordinate",None
    x,y=tr.transform(lon,lat)
    if not np.isfinite([x,y]).all():return "invalid_projection",None
    jj=tree.query(Point(x,y),predicate="covered_by")
    if len(jj)==0:return "outside_grid",None
    if len(jj)>1:return "ambiguous_boundary",None
    k=grid[int(jj[0])]
    if k not in e.index:return "no_source_climate",None
    a=e.loc[k]
    t,p=float(a.Bio1_ME),float(a.Bi12_ME)
    if not (np.isfinite([t,p]).all() and -40<=t<=45 and 0<p<=20000):
        return "invalid_climate",None
    return "matched",(k,t,p)

def attach(r,index):
    cache={};diag=collections.Counter();cells=[]
    for s in r.site.unique():
        st,z=point_match(s,index);cache[s]=(st,z);diag[st]+=1
    out=r.copy()
    out["match_status"]=out.site.map(lambda x:cache[x][0])
    for k,i in (("grid",0),("temp",1),("rain",2)):
        out[k]=out.site.map(lambda x:cache[x][1][i] if cache[x][1] is not None else np.nan)
    good=out.loc[out.match_status.eq("matched")].copy()
    good["grid"]=good.grid.astype(int)
    diag["distinct_matched_grid_cells"]=int(good.grid.nunique())
    return good,{"distinct_coordinate_status":dict(diag),"row_status":out.match_status.value_counts().to_dict()}

def design(r,axis):
    """Fixed plant-study-year design; grid-average prevents grid duplication."""
    # Work from covariates only, before evaluating outcome slopes.
    groups=[]
    for key,a in r.groupby(KEY,sort=True):
        e=a[["grid",axis]].drop_duplicates()
        assert e.grid.is_unique
        x=e[axis].to_numpy(float)
        if axis=="rain":x=np.log2(x)
        span=float(np.ptp(x)) if len(x) else 0.
        if len(x)>=2 and span>=(2. if axis=="temp" else np.log2(1.25)):
            groups.append(key)
    keep=pd.MultiIndex.from_frame(r[KEY]).isin(pd.MultiIndex.from_tuples(groups,names=KEY))
    return r.loc[keep].copy()

def gate(r,mp):
    s=support(r,mp)
    s["plant_study_year_cells"]=len(r[KEY].drop_duplicates())
    s["distinct_grid_cells"]=int(r.grid.nunique())
    s["gate"]=bool(s["groups"]>=10 and s["plants"]>=50 and s["genera"]>=20
                  and s["sites"]>=30 and s["distinct_grid_cells"]>=30)
    return s

def slope_panel(r,mp,axis):
    s=gate(r,mp)
    out={"status":"support_gate_failed_no_effect","support":s,"supported":False}
    if not s["gate"]:return out
    rows=[]
    for k,a in r.groupby(KEY,sort=True):
        v=a.groupby("grid",as_index=False)[[axis,*OUTCOMES]].mean()
        x=v[axis].to_numpy(float)
        x=x/5 if axis=="temp" else np.log2(x)
        xc=x-x.mean();den=float(xc@xc);assert den>EPS
        coef={z:float(xc@v[z].to_numpy(float)/den) for z in OUTCOMES}
        assert abs(coef["differential_gain"]-coef["itd_gain"]+coef["thermal_gain"])<1e-10
        # Repeat cell slope on original records for the existing inference
        # helper, which averages site records once within plant/year/study.
        for row in a.itertuples(index=False):
            rows.append(dict(study=row.study,year=row.year,plant=row.plant,genus=row.genus,site=row.site,**coef))
    z=pd.DataFrame(rows)
    assert len(z)==len(r)
    q=z.assign(size_obs=z.thermal_gain,size_null=z.itd_gain,size_gain=z.differential_gain)
    i=cluster_infer(q,mp,site_columns=("study","year","site"))
    m=means(z,OUTCOMES);assert abs(i["estimate"]-m["differential_gain"])<1e-10
    ci=i.get("crossed_component_plant_genus_ci")
    lc=i.get("leave_component_range");lg=i.get("leave_plant_genus_range")
    # Two-sided, predeclared. Require stable sign under deletions in
    # whichever direction the estimate falls; no directional rescue.
    good=bool(i["gate"] and ci and lc and lg and
        ((ci[0]>0 and lc[0]>0 and lg[0]>0) or (ci[1]<0 and lc[1]<0 and lg[1]<0)))
    out.update(status="estimated",means=m,inference=i,supported=good,
               slope_units="per 5 C" if axis=="temp" else "per precipitation doubling")
    return out

def bands(r,mp):
    out={}
    for key,sel in (
        ("temperature_below_8_c",r.temp.lt(8)),
        ("temperature_8_to_below_12_c",r.temp.ge(8)&r.temp.lt(12)),
        ("temperature_at_least_12_c",r.temp.ge(12)),
        ("precipitation_below_600_mm",r.rain.lt(600)),
        ("precipitation_600_to_below_1000_mm",r.rain.ge(600)&r.rain.lt(1000)),
        ("precipitation_at_least_1000_mm",r.rain.ge(1000))):
        a=r.loc[sel];s=support(a,mp)
        z={"support":s,"status":"descriptive_support_insufficient"}
        if s["groups"]>=3 and s["plants"]>=20 and s["sites"]>=10:
            z.update(status="descriptive_only",means=means(a,OUTCOMES+["temp","rain"]))
        out[key]=z
    return out

def self_test():
    t=STRtree([box(0,0,1,1),box(1,0,2,1)])
    assert len(t.query(Point(.5,.5),predicate="covered_by"))==1
    assert len(t.query(Point(1,.5),predicate="covered_by"))==2
    r=pd.DataFrame([dict(study="s",year=2020,plant="A a",genus="a",site=(x,x),grid=g,temp=v,rain=p)
        for x,g,v,p in [(0,1,8.,500),(1,1,8.,500),(2,2,10.,750)]])
    assert len(design(r,"temp"))==3 and len(design(r,"rain"))==3
    assert len(design(r.iloc[:2],"temp"))==0
    print("FD_MACRO_CLIMATE_GRADIENT_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--out",type=Path);args=ap.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:ap.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    genusold=json.loads(GENUS_LEDGER.read_text())["result"]
    data,receipt=acquire_needed()
    dist,census=distributions(data);assert census==old["distribution_census"]==genusold["distribution_census"]
    masks,bc=make_bins(data,dist);assert bc==old["joint_bin_census"]
    index=grid_index(data);del data
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["trait_pins"] and npins==old["network_pins"]
    keys,sa=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    pair,_=pair_distances(itd,dist);panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,{"STI":dist,"SCI":dist});r,na=assign_genus(r)
        eligible=r.loc[r.site_coverage&r.sti_complete].copy();par=old["panels"][label]
        assert support(eligible,mp)==par["original_support"]
        # Outcome-blind spatial support and design; no effect computed
        # from unmatched records or in a failed slope cohort.
        match,geo=attach(eligible,index)
        ts=design(match,"temp");ps=design(match,"rain")
        counts={"parent_support":support(eligible,mp),"spatial_match":geo,
                "matched_support":support(match,mp),"temperature_support":gate(ts,mp),
                "precipitation_support":gate(ps,mp)}
        print("FD_MACRO_CLIMATE_GRADIENT_SUPPORT",label,json.dumps(counts,allow_nan=False),flush=True)
        z,di=collect(net,itd,tax,dist,masks,pair,eligible);z,nm=assign_genus(z)
        assert len(z)==par["primary"]["support"]["records"]
        assert di==par["simulation"]
        cols=[k+s for k in KEYS for s in ("_obs","_ref","_gain")]+["differential_gain"]
        replay=means(z,cols)
        assert all(abs(x-par["primary"]["means"][k])<1e-10 for k,x in replay.items())
        g=match[["study","year","site","plant","grid","temp","rain"]]
        zz=z.merge(g,on=["study","year","site","plant"],how="inner",validate="one_to_one")
        assert len(zz)==len(match)
        a=design(zz,"temp");b=design(zz,"rain")
        assert gate(a,mp)==counts["temperature_support"] and gate(b,mp)==counts["precipitation_support"]
        ans={"flow":flow,"support_audit":counts,"parent_replay":replay,
             "temperature_primary":slope_panel(a,mp,"temp"),
             "precipitation_descriptive":slope_panel(b,mp,"rain"),
             "climate_band_descriptive":bands(zz,mp)}
        # Only temperature on validation is the primary. Precipitation
        # and discovery intervals are descriptive, never promoted.
        ans["precipitation_descriptive"]["directional_interval_only"]=ans["precipitation_descriptive"].pop("supported",False)
        panels[label]=ans
        print("FD_MACRO_CLIMATE_GRADIENT_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    out={"source_receipt":receipt,"trait_pins":pins,"network_pins":npins,"distribution_census":census,
         "panels":panels,"primary_supported":panels["validation"]["temperature_primary"]["supported"],
         "scope":"Exact grid polygon join, within-plant/study/year across grid cells association with long-term climate, not causal climate response, independent sites or observed extinction."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_CLIMATE_GRADIENT_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
