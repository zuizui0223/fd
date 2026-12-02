#!/usr/bin/env python3
"""Original Olympus network reconstruction and parent overlap, counts only."""
import argparse,hashlib,io,json,zipfile,re
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.error import HTTPError,URLError
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from external_north_american_measured_intake import get,API
from external_grass_dopi_readiness import support,xyz,coords,BASE,SOURCES,download,load_traits,corrected_traits,name,SITE
from external_euppollnet_bee_loss import PLANT,VISITOR
URL=API+"versions/219480/download"
PINS={"Decoding_Plants.xlsx":"699f01f96c09cdc986bb6bcb2d524b523073ef212d5ac4ca9021ccd9328679ad",
      "Decoding_Pollinators.xlsx":"f440e04d3b6b2962f92ed732e6cb72eccc8d7d3be59d9d0c846c0218ad8d1f79",
      "Raw_network_data.xlsx":"16a4b0d6cf8a1103fbcd8f94c395261b364f40e2d79cfe78e2fc73788e2460ca",
      "README_Dataset_Olympus_Pollinators.txt":"2a76b1732e998eb15555c20075d243c99de9e87531472dafa528d9fc7678195a",
      "Site_info.xlsx":"ec3da7e00628a3c1f9a61115ad21cfd480b453ce5d5e9a755a87b98862eedf05"}
YEARS={2013,2014,2016}
AMBIGUOUS={"bombus terrestris","bombus lucorum","bombus cryptarum","bombus magnus"}
def key(x):
    if pd.isna(x):return ""
    if isinstance(x,(float,np.floating)) and float(x).is_integer():return str(int(x))
    return str(x).strip()
def format_name(s):
    # Only documented lexical-equivalent transformations: whitespace or
    # one underscore separating two complete alphabetic tokens, letter case.
    # No author stripping, spelling correction, abbreviation expansion or
    # inference from another column. Reject unresolved-rank labels.
    s=key(s)
    if not re.fullmatch(r"[A-Za-z][A-Za-z-]+(?:\s+|_)[A-Za-z][A-Za-z-]+",s):return None
    a,b=re.split(r"\s+|_",s)
    if b.casefold() in {"sp","spp","spec","species","unknown","indet","morph","group","complex","unidentified","cf","aff"}:return None
    return name(a.capitalize()+" "+b.lower())
def shape(s):
    return re.sub(r"[a-z]","a",re.sub(r"[A-Z]","A",re.sub(r"[0-9]","0",key(s))))[:100]
def decoder(q,idcol,label):
    assert idcol in q and label in q
    q=q.copy();q["code"]=q[idcol].map(key)
    assert q.code.ne("").all() and q.code.is_unique
    q["strict_canonical"]=q[label].map(lambda x:name(key(x)))
    q["canonical"]=q[label].map(format_name)
    # Multiple source codes for an exact binomial are not silently merged.
    bad=q.loc[q.canonical.notna()&q.canonical.duplicated(keep=False),"canonical"]
    q.loc[q.canonical.isin(set(bad)),"canonical"]=None
    bad0=q.loc[q.strict_canonical.notna()&q.strict_canonical.duplicated(keep=False),"strict_canonical"]
    q.loc[q.strict_canonical.isin(set(bad0)),"strict_canonical"]=None
    return q
def original():
    b=get(URL)
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        data={}
        for f,h in PINS.items():
            m=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==f]
            assert len(m)==1 and m[0].file_size<=25_000_000
            raw=z.read(m[0]);assert hashlib.sha256(raw).hexdigest()==h
            data[f]=raw
    def tab(f,s):return pd.read_excel(io.BytesIO(data[f]),sheet_name=s,dtype=object,engine="openpyxl")
    p=decoder(tab("Decoding_Plants.xlsx","Sheet2"),"Species code","Plant Species")
    v=decoder(tab("Decoding_Pollinators.xlsx","Sheet1"),"Species code","Pollinator Species")
    s=tab("Site_info.xlsx","sites");r=tab("Raw_network_data.xlsx","Network Analysis Data")
    assert (len(p),len(v),len(s),len(r))==(163,333,10,2779)
    s["site"]=s.siteID.map(key);assert s.site.ne("").all() and s.site.is_unique
    s=s.rename(columns={"Latitude":"latitude","Longitude":"longitude"})
    for col in ["latitude","longitude"]:s[col]=pd.to_numeric(s[col],errors="coerce")
    assert s.latitude.between(-90,90).all() and s.longitude.between(-180,180).all()
    assert not s[["latitude","longitude"]].duplicated().any()
    r["pcode"]=r["Plant Species code"].map(key);r["vcode"]=r["Insect Species code"].map(key);r["site"]=r.site.map(key)
    r["year"]=pd.to_numeric(r.year,errors="coerce");assert set(r.year)==YEARS
    counts={"raw_rows":len(r),"plant_decoder_rows":len(p),"visitor_decoder_rows":len(v),"site_rows":len(s),
            "unmatched_plant_code_rows":int((~r.pcode.isin(p.code)).sum()),
            "unmatched_visitor_code_rows":int((~r.vcode.isin(v.code)).sum()),
            "unmatched_site_code_rows":int((~r.site.isin(s.site)).sum())}
    if any(counts[k] for k in ("unmatched_plant_code_rows","unmatched_visitor_code_rows","unmatched_site_code_rows")):
        return None,counts
    r["strict_plant"]=r.pcode.map(p.set_index("code").strict_canonical)
    r["strict_visitor"]=r.vcode.map(v.set_index("code").strict_canonical)
    r["plant"]=r.pcode.map(p.set_index("code").canonical);r["visitor"]=r.vcode.map(v.set_index("code").canonical)
    r["family"]=r.vcode.map(v.set_index("code").Family).map(lambda x:key(x).casefold())
    r["order"]=r.vcode.map(v.set_index("code").Order).map(lambda x:key(x).casefold())
    r=r.merge(s[["site","latitude","longitude"]],on="site",validate="many_to_one")
    num=pd.to_numeric(r["abundance of insects"],errors="coerce")
    positive=num.gt(0)&np.isfinite(num)
    def shape_counts(q,col):
        return {str(k):int(n) for k,n in q[col].map(shape).value_counts().head(15).items()}
    counts["name_format_diagnostic"]={"plant_label_shapes":shape_counts(p,"Plant Species"),"visitor_label_shapes":shape_counts(v,"Pollinator Species"),
        "strict_plant_rows":int((positive&r.strict_plant.notna()).sum()),
        "strict_visitor_rows":int((positive&r.strict_visitor.notna()).sum()),
        "strict_both_rows":int((positive&r.strict_plant.notna()&r.strict_visitor.notna()).sum()),
        "format_normalized_plant_codes":int(p.canonical.notna().sum()),
        "format_normalized_visitor_codes":int(v.canonical.notna().sum())}
    counts.update(positive_abundance_rows=int(positive.sum()),sum_positive_reported_abundance=float(num.loc[positive].sum()),
        all_site_years=int(r[["site","year"]].drop_duplicates().shape[0]),
        exact_plant_rows=int((positive&r.plant.notna()).sum()),exact_visitor_rows=int((positive&r.visitor.notna()).sum()),
        exact_both_rows=int((positive&r.plant.notna()&r.visitor.notna()).sum()),
        ambiguous_bombus_exact_names_rows=int((positive&r.visitor.isin(AMBIGUOUS)).sum()),
        honeybee_exact_rows=int((positive&r.visitor.eq("apis mellifera")).sum()))
    r=r.loc[positive].copy()
    exact=r.loc[r.plant.notna()&r.visitor.notna()&~r.visitor.isin(AMBIGUOUS|{"apis mellifera"})].copy()
    counts["exact_unambiguous_links"]=len(exact[["site","year","plant","visitor"]].drop_duplicates())
    return (r,exact),counts
def parent(work):
    pins={f:download(BASE+f,work/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
    q=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
    assert len(q)==623476
    q=q.rename(columns={"Latitude":"latitude","Longitude":"longitude"})
    q["year"]=pd.to_numeric(q.Date.str.extract(r"^(\d{4})-",expand=False),errors="coerce")
    q=coords(q);q=q.loc[q.year.isin(YEARS)&pd.to_numeric(q.Interaction,errors="coerce").gt(0)].copy()
    q["plant"]=q[PLANT].map(lambda x:name(key(x)));q["visitor"]=q[VISITOR].map(lambda x:name(key(x)))
    q["exact_rank"]=q.Plant_rank.str.strip().str.casefold().eq("species")&q.Pollinator_rank.str.strip().str.casefold().eq("species")
    return q,pins
def overlap(original,exact,p,km):
    # All original positive-record site-years vs all positive dated parent
    # site-years, including parent studies not in the manuscript's cohort.
    a=original[["site",*SITE]].drop_duplicates()
    b=p[["Study_id",*SITE]].drop_duplicates()
    A={k:set(zip(z.plant,z.visitor)) for k,z in exact.groupby(["site","year"])}
    y=p.loc[p.exact_rank&p.plant.notna()&p.visitor.notna()]
    B={k:set(zip(z.plant,z.visitor)) for k,z in y.groupby(["Study_id",*SITE])}
    hits=set();parents=set();studies=set();n=0;matched_pairs=0;intersections=0;orig_links=set();parent_links=set()
    cut=2*np.sin(km/(2*6371.0088))
    for yr,g in a.groupby("year"):
        h=b.loc[b.year.eq(yr)].reset_index(drop=True)
        if h.empty:continue
        for row,js in zip(g.itertuples(index=False),cKDTree(xyz(h)).query_ball_point(xyz(g),cut)):
            for j in js:
                rr=h.iloc[j];ak=(row.site,row.year);bk=(rr.Study_id,rr.year,rr.latitude,rr.longitude)
                hits.add(ak);parents.add(bk);studies.add(rr.Study_id);n+=1
                common=A.get(ak,set())&B.get(bk,set())
                if common:matched_pairs+=1
                intersections+=len(common)
                orig_links.update((ak,p,v) for p,v in common);parent_links.update((bk,p,v) for p,v in common)
    return {"radius_km":km,"original_site_years":len(a),"original_site_years_near_parent":len(hits),
            "parent_study_coordinate_years_near_original":len(parents),"parent_studies_near_original":len(studies),
            "site_year_candidate_pairs":n,"pairs_with_at_least_one_exact_link":matched_pairs,
            "sum_exact_link_intersections":intersections,"distinct_original_binary_links_matched":len(orig_links),
            "distinct_parent_binary_links_matched":len(parent_links)}
def geometry(exact,traits,families):
    q=exact.loc[exact.visitor.isin(traits)&exact.visitor.map(families).eq(exact.family)&exact.order.eq("hymenoptera")].copy()
    # Use publisher site IDs rather than approximate coordinates as keys.
    # support() uses the two coordinate-named columns only as group labels.
    d=q[["site","year","plant","visitor"]].drop_duplicates().rename(columns={"site":"latitude"})
    d["longitude"]=0;d["source"]="olympus_original"
    return {"carrier_rows":len(q),"carrier_visitors":int(q.visitor.nunique()),"carrier_plants":int(q.plant.nunique()),
            "carrier_site_years":len(d[["latitude","year"]].drop_duplicates()),
            "geometry":support(d[["source",*SITE,"plant","visitor"]])}
def self_test():
    assert format_name("bombus_lapidarius")=="bombus lapidarius"
    assert format_name("BOMBUS LAPIDARIUS")=="bombus lapidarius"
    assert format_name("B. lapidarius") is None and format_name("Bombus sp") is None
    assert format_name("Bombus lapidarius Linnaeus") is None
    a=pd.DataFrame([("s",2013,1.,1.,"rosa alba","bee alba")],columns=["site",*SITE,"plant","visitor"])
    p=a.drop(columns=["site"]).assign(Study_id="x",exact_rank=True)
    out=overlap(a,a,p,2);assert out["original_site_years_near_parent"]==1 and out["distinct_original_binary_links_matched"]==1
    print("FD_OLYMPUS_ORIGINAL_OVERLAP_SELF_TEST_PASS",flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--out",type=Path);args=ap.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:ap.error("--out required")
    try:
        tables,c=original()
        result={"original_member_pins":PINS,"original_counts":c}
        if tables is None:result["status"]="original_id_join_unresolved"
        else:
            original_rows,exact=tables
            with TemporaryDirectory() as t:q,pins=parent(Path(t))
            tax,m,_,tpins=load_traits();traits,_=corrected_traits(m,"bee")
            families=tax.set_index("name").family.to_dict()
            result.update(status="counts_only",parent_pins=pins,trait_pins=tpins,
                overlap=[overlap(original_rows,exact,q,k) for k in (2,20)],
                carrier=geometry(exact,traits,families))
    except HTTPError as e:result={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:result={"status":"transport_error","error_type":type(e).__name__}
    result["scope"]="Original site-year and exact species link overlap risk; counts only, no DoPI row-level equivalence or independent ecological effect."
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_OLYMPUS_ORIGINAL_OVERLAP_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
