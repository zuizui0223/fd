#!/usr/bin/env python3
"""Bounded provenance audit, no effect estimation or raw source export."""
import argparse
import io
import json
import re
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory
import zipfile

import numpy as np
import pandas as pd

from external_zurich_envidat_intake import URL, MAX_ARCHIVE, fetch, sha
from external_zurich_joint_reproduction import ARCHIVE_SHA, read_member
from external_euppollnet_bee_loss import BASE, SOURCES, PLANT, download
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_size_turnover import load_traits

DOIS=("10.1016/j.dib.2025.112013","10.16904/envidat.676")
SIGNALS={
 "registered_doi":re.compile("|".join(re.escape(d) for d in DOIS),re.I),
 "project_bettergardens":re.compile(r"better[ -]?gardens",re.I),
 "reji_chacko":re.compile(r"reji[\s,_.-]+chacko|chacko[\s,_.-]+reji",re.I),
 "zurich":re.compile(r"z[üu]rich|zuerich",re.I),
}
PLANTS={"carrot":"daucus carota","radish":"raphanus sativus",
        "sainfoin":"onobrychis viciifolia","comfrey":"symphytum officinale"}
RADII=(.1,1.,5.,20.)


def norm(s):
    return " ".join(str(s).strip().casefold().split())


def signals(frame):
    # Public metadata only; concatenate rows in memory. No matched text output.
    t=frame.fillna("").astype(str).agg(" | ".join,axis=1)
    out={k:t.str.contains(v,regex=True) for k,v in SIGNALS.items()}
    out["moretti_and_frey"]=t.str.contains(r"\bmoretti\b",case=False,regex=True)&t.str.contains(r"\bfrey\b",case=False,regex=True)
    return out


def signal_counts(frame, study=False):
    return {k:{"rows":int(v.sum()),**({"study_ids":sorted(frame.loc[v,"Study_id"].dropna().unique().tolist())} if study else {})}
            for k,v in signals(frame).items()}


def coordinates(z):
    names=[n for n in z.namelist() if not n.startswith("__MACOSX/")
           and PurePosixPath(n).stem.casefold()=="garden_site_coordinates"
           and PurePosixPath(n).suffix.casefold() in {".csv",".xlsx"}]
    if len(names)!=1:raise ValueError("Unresolved garden coordinate member")
    raw=z.read(names[0]);wanted={"Id","latitude","longitude"}
    if names[0].lower().endswith(".csv"):
        f=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False,encoding="utf-8-sig")
    else:
        x=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
        frames=[f for s in x.sheet_names if wanted<=set((f:=x.parse(s,dtype=str,keep_default_na=False)).columns)]
        if len(frames)!=1:raise ValueError("Unresolved garden coordinate sheet")
        f=frames[0]
    assert wanted<=set(f)
    f=f[list(sorted(wanted))].copy();f["Id"]=f.Id.str.strip()
    for c in ["latitude","longitude"]:f[c]=pd.to_numeric(f[c],errors="coerce")
    assert len(f)==24 and f.Id.is_unique and f.Id.ne("").all()
    assert f.latitude.between(-90,90).all() and f.longitude.between(-180,180).all()
    return f,{"member":names[0],"sha256":sha(raw),"gardens":len(f)}


def distance(lat,lon,xy):
    la=np.deg2rad(np.asarray(lat,float))[:,None];lo=np.deg2rad(np.asarray(lon,float))[:,None]
    a=np.deg2rad(xy[:,0])[None,:];b=np.deg2rad(xy[:,1])[None,:]
    x=np.sin((a-la)/2)**2+np.cos(a)*np.cos(la)*np.sin((b-lo)/2)**2
    return 2*6371.0088*np.arcsin(np.sqrt(np.clip(x,0,1)))


def garden_visits(t,c):
    dates=pd.to_datetime(t.capture_date,format="%d.%m.%Y",errors="coerce")
    assert dates.notna().all() and set(dates.dt.year)=={2016}
    q=pd.DataFrame({"Id":t.Id.str.strip(),"day":dates.dt.strftime("%Y-%m-%d"),
                    "plant":t.phytometer_plant.map(norm).map(PLANTS)})
    assert q.plant.notna().all() and set(q.Id)==set(c.Id)
    days={g:set(t.day) for g,t in q.groupby("Id")}
    pairs={g:set(zip(t.day,t.plant)) for g,t in q.groupby("Id")}
    return days,pairs


def count_near(d,c,days,pairs):
    # Scope is raw EuPPollNet records, not the smaller effect carrier roster.
    iso=d.Date.fillna("").str.fullmatch(r"\d{4}-\d{2}-\d{2}")
    dt=pd.to_datetime(d.Date.where(iso),format="%Y-%m-%d",errors="coerce")
    year=d.Date.fillna("").str.extract(r"^(\d{4})(?:-|$)",expand=False)
    coord_lat=pd.to_numeric(d.Latitude,errors="coerce")
    coord_lon=pd.to_numeric(d.Longitude,errors="coerce")
    valid=coord_lat.between(-90,90)&coord_lon.between(-180,180)
    inyear=year.eq("2016")
    k=d.loc[inyear&valid].copy()
    k["_lat"]=coord_lat.loc[k.index];k["_lon"]=coord_lon.loc[k.index]
    k["_day"]=dt.loc[k.index].dt.strftime("%Y-%m-%d").fillna("")
    k["_plant"]=k[PLANT].map(norm)
    xy=c[["latitude","longitude"]].to_numpy(float)
    ids=c.Id.tolist()
    totals={str(r):{"records":0,"same_day_records":0,"same_day_plant_records":0,
                    "near_studies":set(),"same_day_studies":set(),"same_day_plant_studies":set()} for r in RADII}
    for start in range(0,len(k),10000):
        block=k.iloc[start:start+10000]
        M=distance(block._lat,block._lon,xy)
        for radius in RADII:
            hit=M<=radius
            idx=np.flatnonzero(hit.any(axis=1))
            z=totals[str(radius)]
            for i in idx:
                v=block.iloc[i];study=v.Study_id
                g=[ids[j] for j in np.flatnonzero(hit[i])]
                z["records"]+=1;z["near_studies"].add(study)
                if any(v["_day"] in days[a] for a in g):
                    z["same_day_records"]+=1;z["same_day_studies"].add(study)
                if any((v["_day"],v["_plant"]) in pairs[a] for a in g):
                    z["same_day_plant_records"]+=1;z["same_day_plant_studies"].add(study)
    out={}
    for r,v in totals.items():
        out[r]={k:sorted(x) if isinstance(x,set) else x for k,x in v.items()}
        assert v["same_day_plant_records"]<=v["same_day_records"]<=v["records"]
    return {"source_rows":len(d),"rows_without_parsable_year":int(year.isna().sum()),
            "rows_2016":int(inyear.sum()),"rows_2016_valid_coordinates":len(k),
            "rows_2016_valid_coordinates_and_iso_day":int((inyear&valid&dt.notna()).sum()),
            "distance_threshold_km":out}


def self_test():
    c=pd.DataFrame({"Id":["a","b"],"latitude":[47.,47.1],"longitude":[8.,8.]})
    d=pd.DataFrame({"Study_id":["s","t","u","v"],"Date":["2016-06-01","2016-06-01","2017-06-01","2016-06"],
                    "Latitude":[47.,47.,47.,47.],"Longitude":[8.,8.,8.,8.],
                    PLANT:["Daucus carota","Other plant","Daucus carota","Daucus carota"]})
    days={"a":{"2016-06-01"},"b":set()};pairs={"a":{("2016-06-01","daucus carota")},"b":set()}
    z=count_near(d,c,days,pairs)
    q=z["distance_threshold_km"]["0.1"]
    assert q["records"]==3 and q["same_day_records"]==2 and q["same_day_plant_records"]==1
    assert q["same_day_plant_studies"]==["s"]
    x=signal_counts(pd.DataFrame({"Study_id":["s","t"],"DOI":["https://doi.org/"+DOIS[0],"NA"]}),True)
    assert x["registered_doi"]["study_ids"]==["s"]
    print("FD_ZURICH_EUROPE_PROVENANCE_SELF_TEST_PASS",flush=True)


def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    raw=fetch(URL,MAX_ARCHIVE);assert sha(raw)==ARCHIVE_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        c,cr=coordinates(z)
        t=read_member(z,"individual_traits.csv")
        days,pairs=garden_visits(t,c)
    with TemporaryDirectory() as td:
        w=Path(td);pins={}
        for f,(digest,blob) in SOURCES.items():pins[f]=download(BASE+f,w/f,digest,5_000_000,blob)
        d=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        m=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(d)==623476
    keys,sa=scope(m)
    disc=set(sa["discovery_study_ids"]);val=set(sa["validation_study_ids"])
    assert disc.isdisjoint(val)
    dyears=pd.to_numeric(d.Date.fillna("").str.extract(r"^(\d{4})(?:-|$)",expand=False),errors="coerce")
    allowed=set(keys[["Study_id","year"]].itertuples(index=False,name=None))
    valrows=np.array([(s,y) in allowed for s,y in zip(d.Study_id,dyears)],dtype=bool)
    panels={}
    for label,dd,mm in (("all",d,m),("discovery_candidate_studies",d.loc[d.Study_id.isin(disc)],m.loc[m.Study_id.isin(disc)]),
                        ("validation_candidate_study_years",d.loc[valrows],m.loc[m.Study_id.isin(val)])):
        panels[label]={"metadata_signals":signal_counts(mm,True),"field_candidates":count_near(dd,c,days,pairs)}
    print("FD_ZURICH_EUROPE_NETWORK_AUDIT",json.dumps(panels,allow_nan=False),flush=True)
    tax,meas,meta,tpins=load_traits()
    src=meas[["measurementSource"]].copy()
    bee_itd=meas.group.eq("bee")&meas.measurementType.eq("intertegular_distance")
    traits={"all_measurement_source_rows":len(src),"bee_itd_source_rows":int(bee_itd.sum()),
            "all_measurement_source_signals":signal_counts(src),"bee_itd_source_signals":signal_counts(src.loc[bee_itd]),
            "trait_metadata_signals":signal_counts(meta)}
    out={"zurich_archive_sha256":ARCHIVE_SHA,"garden_coordinates_receipt":cr,
         "network_pins":pins,"trait_pins":tpins,"network_panels":panels,"trait_source_audit":traits,
         "scope":"Candidate source/field overlaps only; no effect estimation. No detected match would not prove complete independence. Validation scope is metadata-selected raw rows, not final effect support. No raw coordinates, dates, individual records, identifiers of contributors or biological values exported."}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_ZURICH_EUROPE_PROVENANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
