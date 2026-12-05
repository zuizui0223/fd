"""Outcome-blind original-link source and exact join support audit.
No ecological outcomes, no guessed taxon or site mapping, no raw rows.
"""
import argparse,collections,hashlib,io,json,re,zipfile
from pathlib import Path
from urllib.parse import quote
import pandas as pd
from external_north_american_measured_intake import get,metadata,API,public_file_list
from external_functional_backup_source_intake import inspect,verify_digest,scalar
DOI="10.5061/dryad.pm29d"
MAX=15_000_000
H24={
"data_main.csv":(44120981,"63415103b856323ff4d9c8ce4d3ab835"),
"data_pollen.csv":(44120984,"308d29e434afd392924300da7aa9db42"),
"data_sp_plant.csv":(44120987,"66eaacdc0af918fb181ebdfaf3dfec42"),
"data_sp_pollinator.csv":(44120990,"a044cffeb31b128c96d7f88dfd72c852")}
def sha(b):return hashlib.sha256(b).hexdigest()
def normalize_header(q):
    return [str(k).strip() for k in q.columns]
def get_h24():
    j,h=metadata("https://api.figshare.com/v2/articles/25025000/versions/1")
    assert j["version"]==1
    meta={f["name"]:f for f in j["files"]}
    tables={}
    for name,(id,md5) in H24.items():
        f=meta[name];assert f["id"]==id and (f.get("computed_md5") or f.get("supplied_md5"))==md5
        url=f.get("download_url") or f.get("downloadUrl") or f"https://api.figshare.com/v2/file/download/{id}"
        raw=get(url,MAX);assert len(raw)==f["size"];verify_digest(raw,md5,"md5")
        tables[name]=pd.read_csv(io.BytesIO(raw),dtype=str,keep_default_na=False)
    return tables,{"metadata_sha256":h,"files":{k:{"id":v[0],"md5":v[1]} for k,v in H24.items()}}
def keyset(q,cols):
    x=q.loc[:,cols].apply(lambda c:c.map(scalar))
    valid=x.ne("").all(axis=1);return set(map(tuple,x.loc[valid].to_numpy())),{"rows":len(x),"complete":int(valid.sum()),"duplicate_complete_rows":int(x.loc[valid].duplicated(keep=False).sum())}
def h24_keys(t):
    a=t["data_main.csv"];p=t["data_pollen.csv"];f=t["data_sp_plant.csv"];v=t["data_sp_pollinator.csv"]
    main,m=keyset(a,["site","season"])
    pollen,ps=keyset(p,["site","season","plant"])
    plant,fs=keyset(f,["siteid","season","plant"])
    insect,vs=keyset(v,["siteid","season","insect"])
    return {"network":m|{"unique_keys":len(main)},"pollen":ps|{"unique_keys":len(pollen)},
        "plant":fs|{"unique_keys":len(plant)},"insect":vs|{"unique_keys":len(insect)},
        "pollen_network_exact_overlap":len({x[:2] for x in pollen}&main),
        "pollen_plant_exact_overlap":len(pollen&plant),
        "network_plant_exact_overlap":len({x[:2] for x in plant}&main),
        "network_insect_exact_overlap":len({x[:2] for x in insect}&main),
        "site_labels":{"main":sorted(set(a.site.map(scalar))),"pollen":sorted(set(p.site.map(scalar))),"plant":sorted(set(f.siteid.map(scalar))),"insect":sorted(set(v.siteid.map(scalar)))},
        "season_labels":{"main":sorted(set(a.season.map(scalar))),"pollen":sorted(set(p.season.map(scalar))),"plant":sorted(set(f.season.map(scalar))),"insect":sorted(set(v.season.map(scalar)))},
        "pollen_plant_labels":sorted(set(p.plant.map(scalar))),
        "no_original_interaction_edges_in_h24_tables":True}
def h17():
    out={"doi":DOI}
    try:
        url=API+"datasets/"+quote("doi:"+DOI,safe="")
        j,h=metadata(url);assert j["identifier"].casefold()=="doi:"+DOI
        vv,vh=metadata(url+"/versions")
        versions=vv["_embedded"]["stash:versions"]
        cand=[x for x in versions if str(x.get("publicationDate","")).startswith("2016-12-01")]
        if len(cand)!=1:raise ValueError("dated version not uniquely identified")
        v=cand[0];href=v["_links"]["self"]["href"];assert re.fullmatch(r"/api/v2/versions/[0-9]+",href);vid=href.rsplit("/",1)[-1]
        f,fh=metadata(API+"versions/"+vid+"/files?per_page=100")
        fl=public_file_list(f);assert len(fl)==1 and Path(fl[0]["path"]).name=="primary_data.xlsx"
        out.update(title=j.get("title"),license=j.get("license"),version_id=vid,version=v.get("versionNumber"),metadata_sha256=h,versions_metadata_sha256=vh,files_metadata_sha256=fh,files=fl)
        raw=get(API+"versions/"+vid+"/download",MAX)
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            members=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name=="primary_data.xlsx"]
            assert len(members)==1 and members[0].file_size<=MAX
            wb=z.read(members[0])
        verify_digest(wb,fl[0]["digest"],fl[0]["digestType"])
        book=pd.ExcelFile(io.BytesIO(wb),engine="openpyxl")
        out.update(status="publisher_workbook_audited",archive_sha256=sha(raw),workbook_sha256=sha(wb),inventory=inspect("primary_data.xlsx",wb),sheet_names=book.sheet_names)
        # Additional outcome-blind layout: first 5 rows of each sheet only
        # classify cell types, never print original values or numeric outcomes.
        layouts=[]
        for s in book.sheet_names:
            q=book.parse(s,header=None,dtype=object)
            def typ(x):
                if pd.isna(x) or str(x).strip()=="":return "blank"
                if isinstance(x,(float,int)):return "numeric"
                return "text"
            layouts.append({"sheet":s,"rows":len(q),"columns":q.shape[1],"first5_row_cell_types":[dict(collections.Counter(map(typ,r))) for r in q.iloc[:5].to_numpy()]})
        out["layouts"]=layouts
    except Exception as e:
        out.update(status="unresolved",error_type=type(e).__name__,detail=str(e)[:240])
    return out
def cantwell_labels():
    # Do not resolve names by guessing: print only distinct published taxon
    # labels and the exact literal overlap, not observation records.
    raw=get(API+"versions/374609/download",MAX)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        files={Path(x.filename).name:z.read(x) for x in z.infolist() if not x.is_dir()}
    pins={"Working_spreadsheet_ITV_1819212223_v2.xlsx":"a4135ea45aaea25900b2311a4719c383c5bf9b854f2e8add9af403e3d7934093","Different_phenology_ranges_using_phenology_data.csv":"30622687d7225b0631ab2f6d2c20a082b14cdefdb8f2cafabe12ee9eef89da1b","Different_elevation_ranges_using_phenology_data.csv":"255fa8d82b2bd84b46a22025ea27948a2419bc3b77970785459df938399c7d09"}
    for k,v in pins.items():assert sha(files[k])==v
    q=pd.read_excel(io.BytesIO(files["Working_spreadsheet_ITV_1819212223_v2.xlsx"]),engine="openpyxl")
    ph=pd.read_csv(io.BytesIO(files["Different_phenology_ranges_using_phenology_data.csv"]),dtype=str)
    el=pd.read_csv(io.BytesIO(files["Different_elevation_ranges_using_phenology_data.csv"]),dtype=str)
    a=set(q.Corrected_Flower_Species_ID2.map(scalar));b=set(ph.Species.map(scalar));assert b==set(el.Species.map(scalar))
    return {"workbook_plant_labels":sorted(a),"range_plant_labels":sorted(b),"exact_overlap":sorted(a&b),"no_mapping_or_effect_inferred":True}
def self_test():
    x=pd.DataFrame({"s":["a","a",""],"k":["b","b","c"]})
    s,f=keyset(x,["s","k"]);assert s=={("a","b")} and f["duplicate_complete_rows"]==2
    print("HIRAIWA_PROVENANCE_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if not a.self_test:
        out={"scope":"source keys and workbook inventory only; no fitted outcomes or raw rows"}
        t,m=get_h24();out["hiraiwa_2024"]={"receipt":m,"keys":h24_keys(t)}
        out["hiraiwa_2017"]=h17()
        try:out["cantwell_taxon_label_audit"]=cantwell_labels()
        except Exception as e:out["cantwell_taxon_label_audit"]={"status":"unresolved","error_type":type(e).__name__}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
        print("FD_HIRAIWA_LINK_PROVENANCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
