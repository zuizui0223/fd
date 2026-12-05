"""Source-pinned, outcome-blind readiness audit for two measured studies."""
import argparse,collections,csv,hashlib,io,json,re,zipfile,sys
from pathlib import Path
from urllib.parse import quote,urlparse
from urllib.error import HTTPError,URLError
import numpy as np
import pandas as pd
from external_north_american_measured_intake import get,metadata,API,public_file_list
MAX=50_000_000
FIG="https://api.figshare.com/v2/articles/25025000/versions/1"
DRY="10.5061/dryad.t76hdr8cg"
def sha(b):return hashlib.sha256(b).hexdigest()
def hashes(b):return {"bytes":len(b),"sha256":sha(b),"md5":hashlib.md5(b).hexdigest()}
def scalar(x):
    if pd.isna(x):return ""
    return str(x).strip()
def tab(q,header=True):
    # Headers and column completeness only. Never export records or effect estimates.
    return {"rows":len(q),"columns":len(q.columns),"headers":[str(k) for k in q.columns] if header else None,
            "nonempty":[int(q.iloc[:,i].map(scalar).ne("").sum()) for i in range(len(q.columns))]}
def inspect(name,b,depth=0):
    out={"name":name,**hashes(b)};ext=Path(name).suffix.lower()
    try:
        if ext==".zip":
            if depth>=2:raise ValueError("nested archive depth")
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                members=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith("__MACOSX/")]
                if len(members)>300 or sum(x.file_size for x in members)>MAX*4:raise ValueError("archive bound")
                out["members"]=[inspect(x.filename,z.read(x),depth+1) if x.file_size<=MAX else {"name":x.filename,"bytes":x.file_size,"status":"over_bound"} for x in members]
        elif ext in (".xlsx",".xls"):
            book=pd.ExcelFile(io.BytesIO(b),engine="openpyxl" if ext==".xlsx" else "xlrd")
            out["sheets"]=[{"name":s,**tab(book.parse(s,dtype=object))} for s in book.sheet_names]
        elif ext in (".csv",".tsv",".txt"):
            try:
                txt=b.decode("utf-8-sig")
            except UnicodeDecodeError:
                txt=b.decode("cp932")
            q=pd.read_csv(io.StringIO(txt),sep=None,engine="python",dtype=str,keep_default_na=False)
            out["table"]=tab(q)
        elif ext in (".rdata",".rds",".rda"):
            # R object inventory via a temporary input; no raw source output.
            import tempfile,subprocess
            with tempfile.TemporaryDirectory() as d:
                p=Path(d)/("object"+ext);p.write_bytes(b)
                cmd=["Rscript","--vanilla","-e",'''
args <- commandArgs(TRUE)
env <- new.env()
if (grepl("[.]rds$", args[1], ignore.case=TRUE)) assign("rds",readRDS(args[1]),env) else load(args[1], envir=env)
for (nm in ls(env)) {
  x <- get(nm,env)
  cat("OBJECT",nm,paste(class(x),collapse=","),paste(dim(x),collapse="x"),"\n",sep="\t")
  if (is.data.frame(x)||is.matrix(x)) cat("HEADERS",nm,paste(colnames(x),collapse="|"),"\n",sep="\t")
  if (is.list(x) && !is.data.frame(x)) cat("LIST_NAMES",nm,paste(head(names(x),100),collapse="|"),"\n",sep="\t")
}
''',str(p)]
                z=subprocess.run(cmd,capture_output=True,text=True,timeout=60,check=True)
                out["r_object_inventory"]=z.stdout.splitlines()[:300]
        elif ext in (".r",".rmd"):
            # Do not run original analysis scripts. Inspect only data loading
            # statements, without exporting source records or author contacts.
            txt=b.decode("utf-8-sig",errors="replace")
            out["data_read_statements"]=[l.strip()[:300] for l in txt.splitlines() if re.search(r"read[.]csv|read[.]table|read_excel|readRDS|load[(]",l,re.I) and "@" not in l][:80]
        elif ext==".md":
            out["readme_available"]=True
        else:out["status"]="unparsed_type"
    except Exception as e:out.update(status="schema_unresolved",error_type=type(e).__name__,detail=str(e)[:180])
    return out
def verify_digest(b,digest,kind):
    kind=str(kind).lower().replace("-","")
    if kind not in ("md5","sha1","sha256","sha512"):raise ValueError("unsupported digest")
    if hashlib.new(kind,b).hexdigest().lower()!=str(digest).lower():raise ValueError("publisher digest mismatch")
def figshare():
    out={"doi":"10.6084/m9.figshare.25025000.v1","endpoint":FIG}
    try:
        j,h=metadata(FIG);assert j["version"]==1 and "25025000" in j["doi"]
        out.update(title=j.get("title"),version=j["version"],license=(j.get("license") or {}).get("name"),metadata_sha256=h,
            files=[{k:f.get(k) for k in ("id","name","size","computed_md5","supplied_md5","download_url")} for f in j["files"]])
        expected={44120978:("code.R","de20726bd7899b2c1a0bcc66f1543a71"),44120981:("data_main.csv","63415103b856323ff4d9c8ce4d3ab835"),44120984:("data_pollen.csv","308d29e434afd392924300da7aa9db42"),44120987:("data_sp_plant.csv","66eaacdc0af918fb181ebdfaf3dfec42"),44120990:("data_sp_pollinator.csv","a044cffeb31b128c96d7f88dfd72c852")}
        assert {int(f["id"]):(f["name"],f.get("computed_md5") or f.get("supplied_md5")) for f in j["files"]}==expected
        rows=[]
        for f in j["files"]:
            if f.get("size",MAX+1)>MAX:rows.append({"name":f["name"],"status":"over_bound"});continue
            # Retrieve only the published file URL, once; no alternative access routes.
            url=f.get("download_url") or f.get("downloadUrl")
            if not url:
                # Documented public-file endpoint; only the exact listed file ID.
                url=f"https://api.figshare.com/v2/file/download/{int(f['id'])}"
            if urlparse(url).scheme!="https":raise ValueError("non HTTPS publisher link")
            b=get(url,MAX)
            assert len(b)==f["size"]
            digest=f.get("computed_md5") or f.get("supplied_md5")
            if not digest:raise ValueError("missing publisher MD5")
            verify_digest(b,digest,"md5")
            rows.append(inspect(f["name"],b))
        out.update(status="publisher_files_audited",inventory=rows)
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except Exception as e:out.update(status="schema_or_transport_failure",error_type=type(e).__name__,detail=str(e)[:220])
    return out
def cantwell_support(book,files):
    # Original README gives these exact columns. Counts only; Bombus is
    # a single genus, and estimated prementum is not direct measurement.
    req={"Sample_No","Year","DOY","Sub_Transect","Bombus_Species","ITD_mm","Head_width_mm","Wing_length_mm","Corrected_Flower_Species_ID2"}
    x=pd.ExcelFile(io.BytesIO(book),engine="openpyxl");matches=[]
    for s in x.sheet_names:
        q=x.parse(s,dtype=object)
        if req<=set(q.columns):matches.append((s,q))
    if len(matches)!=1:return {"status":"documented_schema_unresolved","matching_sheets":len(matches)}
    s,q=matches[0];q=q.copy()
    keys=["Sample_No","Year","DOY","Sub_Transect","Bombus_Species","Corrected_Flower_Species_ID2"]
    for k in keys:q[k]=q[k].map(scalar)
    good=q[keys].ne("").all(axis=1)&~q.Sample_No.duplicated(keep=False)
    for k in ("ITD_mm","Head_width_mm","Wing_length_mm"):
        v=pd.to_numeric(q[k],errors="coerce");good&=np.isfinite(v)&v.gt(0)
    z=q[good].copy();z["week"]=(pd.to_numeric(z.DOY,errors="coerce")//14).astype("Int64")
    counts=z.groupby(["Year","Sub_Transect","week"],dropna=False).agg(rows=("Sample_No","size"),visitors=("Bombus_Species","nunique"),plants=("Corrected_Flower_Species_ID2","nunique"))
    ph=pd.read_csv(io.BytesIO(files["Different_phenology_ranges_using_phenology_data.csv"]),dtype=str,keep_default_na=False)
    el=pd.read_csv(io.BytesIO(files["Different_elevation_ranges_using_phenology_data.csv"]),dtype=str,keep_default_na=False)
    for p in (ph,el):
        p["Year"]=p.Year.map(scalar);p["Species"]=p.Species.map(scalar)
        assert not p.duplicated(["Year","Species"]).any()
    pk=set(zip(ph.Year,ph.Species));ek=set(zip(el.Year,el.Species));assert pk==ek
    matched=z.loc[[ (y,s) in pk for y,s in zip(z.Year,z.Corrected_Flower_Species_ID2) ]]
    mf=matched.groupby(["Year","Sub_Transect","week"]).agg(rows=("Sample_No","size"),visitors=("Bombus_Species","nunique"),plants=("Corrected_Flower_Species_ID2","nunique"))
    cats={c:{str(k):int(v) for k,v in z[c].map(scalar).value_counts(dropna=False).items()} for c in ("Activity_Flying_Foraging","Catch_Y_N","Bombus_Species_Certainty","Social_parasitic","SD3_outliers","Caste_Assigned_CT")}
    support={"phenology_elevation_join_keys":len(pk),"plant_labels_in_phenology":int(ph.Species.nunique()),"exact_focal_plant_year_rows":len(matched),"exact_focal_plant_labels":int(matched.Corrected_Flower_Species_ID2.nunique()),"observed_categories":cats,"focal_plant_windows":len(mf),"focal_windows_ge5_rows_ge2_visitor_labels":int(((mf.rows>=5)&(mf.visitors>=2)).sum()),"no_guessed_taxon_mapping":True}
    return {"status":"counts_only","sheet":s,"rows":len(q),"complete_unique_measured_rows":len(z),"years":z.Year.nunique(),
      "plots":z.Sub_Transect.nunique(),"visitor_labels":z.Bombus_Species.nunique(),"plant_labels":z.Corrected_Flower_Species_ID2.nunique(),
      "plot_year_fortnights":len(counts),"windows_ge5_rows_ge2_visitor_labels":int(((counts.rows>=5)&(counts.visitors>=2)).sum()),
      "article_focal_plant_support":support,"single_genus_Bombus_by_study_design":True,"no_cross_genus_backup_test":True,"tongue_length_estimated_not_measured":True}
def dryad():
    url=API+"datasets/"+quote("doi:"+DRY,safe="")
    out={"doi":DRY,"endpoint":url}
    try:
        j,h=metadata(url);assert j["identifier"].casefold()=="doi:"+DRY
        vs,vh=metadata(url+"/versions")
        versions=vs["_embedded"]["stash:versions"]
        # Select the article's dated 2025-07-07 release, not future revision.
        cand=[v for v in versions if str(v.get("publicationDate","")).startswith("2025-07-07")]
        if len(cand)!=1:raise ValueError("dated version not uniquely identified")
        v=cand[0];href=v["_links"]["self"]["href"];assert re.fullmatch(r"/api/v2/versions/\d+",href)
        vid=href.rsplit("/",1)[1];f,fh=metadata(API+"versions/"+vid+"/files?per_page=100")
        fl=public_file_list(f)
        out.update(title=j.get("title"),license=j.get("license"),version_id=vid,version=v.get("versionNumber"),metadata_sha256=h,version_metadata_sha256=vh,files_metadata_sha256=fh,files=fl)
        raw=get(API+"versions/"+vid+"/download",MAX);members={}
        with zipfile.ZipFile(io.BytesIO(raw)) as zz:
            for x in zz.infolist():
                if x.is_dir():continue
                name=Path(x.filename).name
                if name in members or x.file_size>MAX:raise ValueError("archive bound or duplicate")
                members[name]=zz.read(x)
        for f in fl:
            n=Path(f["path"]).name
            if n not in members:raise ValueError("missing published member")
            verify_digest(members[n],f["digest"],f["digestType"])
        assert {"Working_spreadsheet_ITV_1819212223_v2.xlsx","Different_elevation_ranges_using_phenology_data.csv","Different_phenology_ranges_using_phenology_data.csv"}<=set(members)
        out.update(status="publisher_files_audited",archive_sha256=sha(raw),inventory=[inspect(k,b) for k,b in sorted(members.items())],
            necessary_support=cantwell_support(members["Working_spreadsheet_ITV_1819212223_v2.xlsx"],members))
    except HTTPError as e:out.update(status="http_error",http_status=int(e.code))
    except Exception as e:out.update(status="schema_or_transport_failure",error_type=type(e).__name__,detail=str(e)[:220])
    return out
def self_test():
    b=b"site,taxon,value\na,x,1\nb,y,\n"
    d=inspect("x.csv",b);assert d["table"]["rows"]==2 and d["table"]["nonempty"]==[2,2,1]
    verify_digest(b,sha(b),"sha256")
    print("FUNCTIONAL_BACKUP_INTAKE_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);a=p.parse_args();self_test()
    if not a.self_test:
        result={"hiraiwa_2024":figshare(),"cantwell_jones_2025":dryad(),"scope":"source schema and necessary support only; no ecological effects","raw_rows_exported":False}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
        print("FD_FUNCTIONAL_BACKUP_INTAKE_RESULT",json.dumps(result,allow_nan=False),flush=True)
