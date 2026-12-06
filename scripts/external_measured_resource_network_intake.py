#!/usr/bin/env python3
"""Independent measured-resource survey intake; no trait-distance or effect calculation."""
import argparse,collections,hashlib,io,itertools,json,re,zipfile
from pathlib import Path
from urllib.parse import quote
from urllib.error import HTTPError,URLError
import numpy as np
import pandas as pd
from external_north_american_measured_intake import API,get,metadata,public_file_list
# Identical exact-binomial predicate as the previous resource intake;
# keep this independent-source job free of prior network/geo dependencies.
def binomial(v):
    if pd.isna(v):return None
    x=" ".join(str(v).strip().split()).casefold()
    if not re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",x):return None
    if x.split()[-1] in {"sp","spp","species","unknown","indet","hybrid"}:return None
    return x

MAX=25_000_000
SPECS={
 "costa_rica":{"doi":"10.5061/dryad.w9ghx3fw9","published_version_date":"2024-07-26",
               "files":["1_Plant_level.csv","2_Interactions_level.csv","README.md"]},
 "villavicencio":{"doi":"10.5061/dryad.8cz8w9gm1","published_version_date":"2020-10-14",
                  "files":["plant_pollinator_data.xlsx"]},
 "hengduan":{"doi":"10.5061/dryad.sf7m0cg34","published_version_date":"2020-08-27",
              "files":["functionnal_traits_bumblebees.xlsx","functionnal_traits_plant.xlsx","plant-bumblebee_interaction_matrix.csv"]}}
def sha(b):return hashlib.sha256(b).hexdigest()
def version_id(obj):
    for k in ("stash:version","self"):
        href=obj.get("_links",{}).get(k,{}).get("href","")
        if re.fullmatch(r"/api/v2/versions/\d+",href):return href.rsplit("/",1)[1]
    return None
def pub_date(obj):
    return str(obj.get("publicationDate",""))[:10]
def acquire(spec):
    url=API+"datasets/"+quote("doi:"+spec["doi"],safe="")
    obj,d=metadata(url)
    assert str(obj.get("identifier","")).casefold() in ("doi:"+spec["doi"],spec["doi"])
    # Match the explicitly reviewed dated publication, not latest by default.
    v=version_id(obj)
    date=spec["published_version_date"]
    vm=None
    if v and pub_date(obj)==date:
        vm,vsha=metadata(API+"versions/"+v)
        if pub_date(vm)!=date:vm=None
    if vm is None:
        vv,_=metadata(url+"/versions")
        versions=vv.get("_embedded",{}).get("stash:versions",[])
        matching=[x for x in versions if pub_date(x)==date and version_id(x)]
        if len(matching)!=1:
            raise ValueError("published version date unresolved; candidates "+str([(x.get("versionNumber"),pub_date(x)) for x in versions])[:200])
        v=version_id(matching[0]);vm,vsha=metadata(API+"versions/"+v)
        assert pub_date(vm)==date
    f,fs=metadata(API+"versions/"+v+"/files")
    files=public_file_list(f)
    chosen={}
    for name in spec["files"]:
        q=[x for x in files if Path(str(x.get("path"))).name==name]
        assert len(q)==1 and 0<int(q[0]["size"])<=MAX,(name,"publisher file unresolved")
        assert q[0].get("digest") and q[0].get("digestType"),"publisher digest missing"
        chosen[name]=q[0]
    raw=get(API+"versions/"+v+"/download",MAX)
    out={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        members=[p for p in z.infolist() if not p.is_dir()]
        assert len(members)<=200 and sum(x.file_size for x in members)<=MAX*2
        for name,q in chosen.items():
            ff=[p for p in members if Path(p.filename).name==name]
            assert len(ff)==1 and ff[0].file_size==int(q["size"])
            b=z.read(ff[0])
            kind=str(q["digestType"]).lower().replace("-","")
            assert kind in ("md5","sha1","sha256","sha512")
            assert hashlib.new(kind,b).hexdigest().lower()==str(q["digest"]).lower()
            out[name]=b
    rec={"doi":spec["doi"],"version_id":v,"version_number":vm.get("versionNumber"),
         "published_date":pub_date(vm),"metadata_sha256":d,"version_metadata_sha256":vsha,
         "files_metadata_sha256":fs,"license":vm.get("license",obj.get("license")),
         "archive_sha256":sha(raw),"archive_bytes":len(raw),
         "selected_members":{name:{"bytes":len(b),"sha256":sha(b),"publisher_digest":chosen[name]["digest"],
             "publisher_digest_type":chosen[name]["digestType"]} for name,b in out.items()}}
    return out,rec

def csv_table(b):
    for enc in ("utf-8-sig","cp1252"):
        try:s=b.decode(enc);break
        except UnicodeDecodeError:continue
    else:raise ValueError("unknown encoding")
    d=pd.read_csv(io.StringIO(s),sep=None,engine="python",dtype=object)
    d.columns=[str(c).strip() for c in d.columns]
    assert d.columns.is_unique
    return d

def inventory(d):
    out={"rows":len(d),"headers":list(map(str,d.columns)),"nonempty":{}}
    for j,c in enumerate(d.columns):
        x=d.iloc[:,j].astype("string").str.strip()
        out["nonempty"][str(c)]=int((x.notna()&x.ne("")).sum())
    return out

def name(x):
    if pd.isna(x):return None
    return binomial(str(x).replace("_"," "))
def numeric(s):
    return pd.to_numeric(s,errors="coerce")

def support(rosters):
    # Counts only, no trait values or distances. Retain documented exact
    # source bird identities; no candidate ranking or effect.
    ns=sorted(rosters);pair_support=collections.defaultdict(set);site_pairs=set()
    quartets=0;genus_quartets=0;minr=collections.Counter()
    birds=set();plants=set()
    for x,y in itertools.combinations(ns,2):
        a,b=rosters[x],rosters[y]
        for p,q in itertools.combinations(sorted(set(a)&set(b)),2):
            rr=(a[p],a[q],b[p],b[q]);shared=(rr[0]|rr[1])&(rr[2]|rr[3])
            zz=[r-shared for r in rr]
            if min(map(len,zz))<2:continue
            quartets+=1;pair_support[(p,q)].add((x,y));site_pairs.add((x,y));birds.update((p,q));plants.update(set.union(*zz))
            minr[min(map(len,zz))]+=1
            shared_g={s.split()[0] for s in rr[0]|rr[1]}&{s.split()[0] for s in rr[2]|rr[3]}
            if min(sum(s.split()[0] not in shared_g for s in r) for r in rr)>=2:genus_quartets+=1
    return {"site_webs":len(ns),"turnover_only_quartets_ge2_each":quartets,
            "genus_disjoint_quartets_ge2_each":genus_quartets,"site_pairs":len(site_pairs),
            "sites_in_quartets":len({s for p in site_pairs for s in p}),
            "bird_species_in_quartets":len(birds),"bird_pair_types":len(pair_support),
            "plant_species_in_quartets":len(plants),"minimum_roster_histogram":dict(minr),
            "status":"support_only_no_effect"}

def costa(members):
    p=csv_table(members["1_Plant_level.csv"]);q=csv_table(members["2_Interactions_level.csv"])
    out={"plant_schema":inventory(p),"interaction_schema":inventory(q)}
    r={"species","Fl_length","Fl_opening","Volumen","Concent"}
    s={"Site","plant_revised_name","hummingbird","NoInterac","Sampling.hours","Volumen","Concent","MeanElev"}
    if not r<=set(p) or not s<=set(q):
        return out|{"status":"documented_headers_unresolved","missing_plant":sorted(r-set(p)),"missing_interaction":sorted(s-set(q))}
    p=p.copy();q=q.copy();p["plant"]=p["species"].map(name)
    q["plant"]=q.plant_revised_name.map(name);q["bird"]=q.hummingbird.map(name)
    q["site"]=q.Site.astype("string").str.strip();q["visits"]=numeric(q.NoInterac)
    q["hours"]=numeric(q["Sampling.hours"])
    valid_count=np.isfinite(q.visits)&q.visits.ge(0)&q.visits.eq(q.visits.round())
    ids=q.plant.notna()&q.bird.notna()&q.site.notna()&q.site.ne("")
    positive=q.loc[valid_count&ids&q.visits.gt(0)].copy()
    allkeys=["site","plant","bird"]
    out["published_census"]={"published_plants":59,"published_birds":22,"published_sites":10,"published_visits":6925}
    out["interaction_audit"]={"numeric_nonnegative_integer_rows":int(valid_count.sum()),
          "zero_rows":int((valid_count&q.visits.eq(0)).sum()),"exact_identity_rows":int(ids.sum()),
          "positive_exact_rows":len(positive),"positive_exact_visits":int(positive.visits.sum()),
          "plant_labels":int(positive.plant.nunique()),"bird_labels":int(positive.bird.nunique()),
          "sites":int(positive.site.nunique()),"duplicate_positive_key_rows":int(positive.duplicated(allkeys,keep=False).sum()),
          "positive_rows_with_positive_hours":int((np.isfinite(positive.hours)&positive.hours.gt(0)).sum())}
    out["published_census_exact"]=bool(out["interaction_audit"]["positive_exact_visits"]==6925 and positive.plant.nunique()==59 and positive.bird.nunique()==22 and positive.site.nunique()==10 and not positive.duplicated(allkeys).any())
    # Plant table is documented species-level. Do not pool conflicting
    # repeated trait vectors; separately audit site-level nectar variables.
    dims=("Fl_length","Fl_opening","Volumen","Concent")
    t={}
    invalid=set();conflicts=set()
    for k,g in p.dropna(subset=["plant"]).groupby("plant"):
        x=np.array([numeric(g[a]).to_numpy(dtype=float,na_value=np.nan) for a in dims]).T
        v=np.isfinite(x).all(1)&(x[:,:3]>=0).all(1)&(x[:,1]>0)&(x[:,3]>=0)&(x[:,3]<=100)
        if not v.all():invalid.add(k);continue
        u={tuple(row) for row in x}
        if len(u)!=1:conflicts.add(k);continue
        t[k]=next(iter(u))
    joined=positive.loc[positive.plant.isin(t)].copy()
    out["plant_join_audit"]={"plant_exact_labels":int(p.plant.nunique()),"valid_consensus_joint_trait_labels":len(t),
        "invalid_trait_label_count":len(invalid),"conflicting_trait_label_count":len(conflicts),
        "overlap_positive_interaction_plants":len(set(positive.plant)&set(t)),
        "joint_trait_positive_rows":len(joined),"joint_trait_visits":int(joined.visits.sum())}
    # Compare documented nectar values at interaction rows and plant-table
    # level, but don't silently use mixed grain or average discrepancies.
    agree=0;complete=0
    for row in joined.itertuples(index=False):
        v=pd.to_numeric(pd.Series([row.Volumen,row.Concent]),errors="coerce").to_numpy(float)
        if np.isfinite(v).all():
            complete+=1;agree+=int(np.allclose(v,t[row.plant][2:],atol=1e-8,rtol=1e-8))
    out["nectar_grain_audit"]={"joined_rows_with_numeric_volume_concentration":complete,
        "rows_exact_numeric_agreement_with_species_table":agree}
    rosters={}
    if out["published_census_exact"]:
        for site,g in joined.groupby("site"):
            a={b:set(z.plant) for b,z in g.groupby("bird")}
            if len(a)>=5 and len(set.union(*a.values()))>=5:
                rosters[str(site)]=a
    out["joint_resource_quartet_support"]=support(rosters)
    out["status"]="verified_census_support_only" if out["published_census_exact"] else "published_census_unresolved"
    return out

def other(members):
    out={}
    for f,b in members.items():
        if f.endswith(".csv"):out[f]=inventory(csv_table(b))
        elif f.endswith(".xlsx"):
            w=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
            out[f]={"sheets":{s:inventory(w.parse(s,dtype=object)) for s in w.sheet_names}}
    return {"status":"schema_only","tables":out}

def self_test():
    r={"a":{"aves alba":{"rosa alba","rosa canina"},"aves rubra":{"viola alba","viola odorata"}},
       "b":{"aves alba":{"salvia pratensis","salvia nemorosa"},"aves rubra":{"campanula patula","campanula punctata"}}}
    z=support(r);assert z["turnover_only_quartets_ge2_each"]==1 and z["genus_disjoint_quartets_ge2_each"]==1
    assert name("Rosa_canina")=="rosa canina" and name("Rosa canina L.") is None
    print("FD_MEASURED_RESOURCE_SOURCE_INTAKE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--source",choices=list(SPECS));p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    spec=SPECS[a.source];out={"source":a.source,"requested":spec,"scope":"Source/version/member integrity, schema and necessary support only; no biological effect, no actual consumption or pollination claim."}
    try:
        members,pins=acquire(spec);out["pins"]=pins
        out["audit"]=costa(members) if a.source=="costa_rica" else other(members)
    except HTTPError as e:out["audit"]={"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:out["audit"]={"status":"transport_error","error_type":type(e).__name__}
    except Exception as e:out["audit"]={"status":"schema_or_integrity_unresolved","error_type":type(e).__name__,"detail":str(e)[:300]}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MEASURED_RESOURCE_SOURCE_INTAKE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
