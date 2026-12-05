#!/usr/bin/env python3
"""Original post-snapshot publication source admission, counts only.
Publication date does not establish independent field observations.
Do not export raw biological observations or precise locations.
"""
import argparse, collections, hashlib, io, itertools, json, re, sys, zipfile
from pathlib import Path
from urllib.parse import quote, urljoin
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError
import numpy as np,pandas as pd
SHA="b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7"
API="https://datadryad.org/api/v2/"
PANELS=("NHM_hue","NHM_tube","author_shape","author_symmetry")
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
BAD={"sp","spp","cf","aff","indet","unknown","species","morph","complex","group","unidentified","spec","s","sppp"}
SOURCES={
 "caatinga":{"doi":"10.5061/dryad.c59zw3rr7","region":"BZE",
  "aliases":["brito","aguiar","caatinga","cabaceiras","casa nova"],
  "required":["plant_bee_interactions_SAC_OAC.xlsx","README.md"]},
 "heathland":{"doi":"10.5061/dryad.v6wwpzhc5","region":"GRB",
  "aliases":["brett","mijares","10.1111/1365-2664.70569","heathland pollinator communities"],
  "required":["Brett_et_al_2026b_plant_pollinator_network_data.csv","Brett_et_al_2026b_flowering_phenology_data.csv","Brett_et_al_2026b_bee_pollen_data.csv","README.md"]},
 "aride":{"doi":"10.5061/dryad.44j0zpcww","region":"SEY",
  "aliases":["kaiser-bunbury","kaiser bunbury","aride","seasonal shifts in network structure"],
  "required":["Early_Oct.csv","Mid_Nov.csv","Late_Dec.csv","Corolla_size.xlsx","README.md"]}}
def sha(raw):return hashlib.sha256(raw).hexdigest()
def fetch(url,limit=25_000_000):
    # Only public publisher API/download endpoints, no credentials or bypass.
    with urlopen(Request(url,headers={"User-Agent":"adaptive-gain public-source reproducibility audit"}),timeout=100) as f:
        raw=f.read(limit+1)
    if not raw or len(raw)>limit:raise ValueError("empty or oversized publisher response")
    return raw
def metadata(url):
    b=fetch(url,5_000_000);return json.loads(b),sha(b)
def path_api(href):
    u=urljoin("https://datadryad.org",href)
    if not u.startswith(API):raise ValueError("unexpected publisher API URL")
    return u
def dryad(key):
    spec=SOURCES[key];u=API+"datasets/"+quote("doi:"+spec["doi"],safe="")
    m,md=metadata(u)
    if spec["doi"].lower() not in str(m.get("identifier","")).lower():raise ValueError("dataset identity mismatch")
    v=m.get("_links",{}).get("stash:version",{}).get("href","")
    if not re.search(r"/api/v2/versions/\d+$",v):
        vv,_=metadata(u+"/versions")
        ver=max(vv["_embedded"]["stash:versions"],key=lambda x:int(x.get("versionNumber",0)))
        v=ver["_links"]["self"]["href"]
    vu=path_api(v);vid=vu.rsplit("/",1)[-1]
    if not vid.isdigit():raise ValueError("invalid version")
    f,fs=metadata(vu+"/files")
    files=f["_embedded"]["stash:files"]
    if f.get("_links",{}).get("next"):raise ValueError("unexpected paginated source file set")
    listed={Path(str(x["path"])).name:x for x in files}
    if len(listed)!=len(files) or not set(spec["required"])<=set(listed):raise ValueError("required original members missing")
    b=fetch(vu+"/download")
    members={};pins={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for name in spec["required"]:
            a=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==name]
            if len(a)!=1 or a[0].file_size>25_000_000:raise ValueError("ambiguous source member "+name)
            raw=z.read(a[0]);x=listed[name]
            typ=str(x["digestType"]).lower().replace("-","")
            if typ not in ("md5","sha1","sha256","sha512") or hashlib.new(typ,raw).hexdigest().lower()!=str(x["digest"]).lower():
                raise ValueError("publisher file digest mismatch "+name)
            members[name]=raw;pins[name]={"sha256":sha(raw),"bytes":len(raw),"publisher_digest_verified":True}
    return members,{"doi":spec["doi"],"version_id":vid,"title":m.get("title"),"publication_date":m.get("publicationDate"),
        "license":m.get("license"),"dataset_metadata_sha256":md,"file_metadata_sha256":fs,"archive_sha256":sha(b),"member_pins":pins}
def name(v):
    s=" ".join(str(v).strip().replace("_"," ").casefold().split())
    if re.fullmatch(r"[a-z][a-z-]+ [a-z][a-z-]+",s) and s.split()[1] not in BAD and s.split()[0] not in {"unknown","species","plant","bee","unidentified"}:return s
    return None
def canon_names(d,col):
    z=d[col].map(name)
    # Quarantine multiple distinct literal source labels mapping to one name.
    f=pd.DataFrame({"raw":d[col].astype(str).str.strip(),"name":z}).dropna()
    bad=set(f.groupby("name").raw.nunique().loc[lambda v:v>1].index)
    return z.where(~z.isin(bad)),len(bad)
def csv_table(raw):
    # Strict decode first; CP1252 if and only if UTF8 is invalid.
    for enc in ("utf-8-sig","cp1252"):
        try:return pd.read_csv(io.StringIO(raw.decode(enc)),dtype=str,keep_default_na=False,low_memory=False)
        except UnicodeDecodeError:continue
    raise ValueError("unresolved CSV encoding")
def schema(d):return {"rows":len(d),"columns":[str(c) for c in d.columns]}
def nonempty(d,cols):return d[cols].astype(str).apply(lambda s:s.str.strip().ne("")).all(1)
def exact_family_map(e):
    fam=e.groupby("bee").bee_family.agg(set)
    return {s:next(iter(f)) for s,f in fam.items() if len(f)==1 and next(iter(f)) in FAMILIES}
def caatinga(m):
    d=pd.read_excel(io.BytesIO(m["plant_bee_interactions_SAC_OAC.xlsx"]),sheet_name="interactions",dtype=str,keep_default_na=False,engine="openpyxl")
    req={"habitat","year","season","sampling","municipality","state_abbreviation","country","plant","bee","plant_full_name","bee_full_name","tribe"}
    assert req<=set(d) and len(d)==2726
    assert set(d.country)=={"Brazil"} and set(d.habitat)=={"OAC","SAC"} and set(d.state_abbreviation)=={"BA","PB"}
    assert len(set(d.plant_full_name))==86 and len(set(d.bee_full_name))==87
    yr=pd.to_numeric(d.year,errors="coerce");assert yr.between(1987,1993).all()
    p,pb=canon_names(d,"plant");b,bb=canon_names(d,"bee")
    # Short names are documented author-supplied species candidates.
    # Require corresponding full label begins with same TWO entire tokens;
    # never strip an authority string to invent a short name.
    def agree(a,s):
        return isinstance(a,str) and (" ".join(str(s).casefold().split())==a or " ".join(str(s).casefold().split()).startswith(a+" "))
    p=p.where([agree(x,y) for x,y in zip(p,d.plant_full_name)])
    b=b.where([agree(x,y) for x,y in zip(b,d.bee_full_name)])
    # Distinct original full labels must not collapse onto the same short species.
    badp=set(pd.DataFrame({"name":p,"full":d.plant_full_name}).dropna().groupby("name").full.nunique().loc[lambda x:x>1].index)
    badb=set(pd.DataFrame({"name":b,"full":d.bee_full_name}).dropna().groupby("name").full.nunique().loc[lambda x:x>1].index)
    p=p.where(~p.isin(badp));b=b.where(~b.isin(badb))
    q=pd.DataFrame({"plant":p,"bee":b,"unit":list(zip(d.habitat,yr.astype(int))),"family":"","positive":True})
    audit={"table":schema(d),"sampling_years":sorted(set(yr.astype(int))),"habitats":2,
        "canonical_plant_collision_labels":pb+len(badp),"canonical_bee_collision_labels":bb+len(badb),
        "original_units":int(q.unit.nunique()),"all_rows_explicit_flower_visits":True,
        "unit_definition":"author habitat × recorded sampling year"}
    return q,audit
def heathland(m):
    d=csv_table(m["Brett_et_al_2026b_plant_pollinator_network_data.csv"])
    req={"site_name","land_type","bee_type","site_block","plot","period","date","survey_repeat","plant_sp","insect_sp","insect_order","insect_family","freq_observed"}
    assert req<=set(d)
    assert set(d.period.str.strip().str.casefold())=={"pre","during"}, "observed period codes drift"
    # Publisher README identifies these as prior/during hive introductions;
    # actual verified files use pre/during, not the prose label before.
    d["period"]=d.period.str.strip().str.casefold().replace({"pre":"before"})
    dt=pd.to_datetime(d.date,format="%d/%m/%Y",errors="coerce")
    # The public README fixes 2022 as collection year. Fail on ambiguity.
    assert dt.notna().all() and set(dt.dt.year)=={2022}
    pos=pd.to_numeric(d.freq_observed,errors="coerce")
    p,pb=canon_names(d,"plant_sp");b,bb=canon_names(d,"insect_sp")
    f=d.insect_family.str.strip().str.casefold().replace({"na":"","n/a":""})
    # Preserve native original fields. Before introduced hives primary;
    # retain all plots within site but never mix before/during treatments.
    q=pd.DataFrame({"plant":p,"bee":b,"unit":list(zip(d.site_name,d.period.str.strip().str.casefold())),
        "family":f,"positive":pos.gt(0)&np.isfinite(pos)&d.insect_order.str.strip().str.casefold().eq("hymenoptera")&(f.isin(FAMILIES)|f.eq(""))})
    q=q[d.period.str.strip().str.casefold().eq("before")].copy()
    ph=csv_table(m["Brett_et_al_2026b_flowering_phenology_data.csv"])
    pol=csv_table(m["Brett_et_al_2026b_bee_pollen_data.csv"])
    assert {"site_name","plot","period","date","survey_repeat","species","freq"}<=set(ph)
    assert {"site_name","plot","period","date_collected","plant_sp","insect_sp","insect_ITD_mm"}<=set(pol)
    for table in (ph,pol):
        assert set(table.period.str.strip().str.casefold())=={"pre","during"}
        table["period"]=table.period.str.strip().str.casefold().replace({"pre":"before"})
    # Counts of exact contemporaneous floral census keys; not proof of
    # complete availability; no join of pooled site visits to individuals.
    v=d[d.period.str.strip().str.casefold().eq("before") & pd.to_numeric(d.freq_observed,errors="coerce").gt(0)].copy()
    v["p"]=v.plant_sp.map(name);ph["p"]=ph.species.map(name)
    def keys(x):
        x=x[x.p.notna()]
        return set(x[["site_name","plot","period","date","survey_repeat","p"]].itertuples(index=False,name=None))
    a=keys(v);w=keys(ph[pd.to_numeric(ph.freq,errors="coerce").gt(0)])
    u=pol.insect_sp.map(name);itd=pd.to_numeric(pol.insect_ITD_mm,errors="coerce")
    audit={"network_table":schema(d),"phenology_table":schema(ph.drop(columns="p")),"individual_ITD_table":schema(pol),
           "original_sites":int(d.site_name.nunique()),"periods":sorted(set(d.period)),
           "canonical_plant_collision_labels":pb,"canonical_bee_collision_labels":bb,"original_units":int(q.unit.nunique()),
           "positive_before_visit_plant_census_keys":len(a),"exact_positive_census_key_overlap":len(a&w),
           "measured_positive_ITD_exact_species":int(u[itd.gt(0)&np.isfinite(itd)].nunique()),
           "missing_family_hymenoptera_rows":int((d.insect_order.str.strip().str.casefold().eq("hymenoptera")&f.eq("")).sum()),
           "missing_family_resolved_only_by_exact_unambiguous_parent_bee_map":True,
           "unit_definition":"original site × before-hive introduction period; 2022"}
    return q,audit
def aride(m):
    rows=[];audit={}
    for f in ("Early_Oct.csv","Mid_Nov.csv","Late_Dec.csv"):
        d=csv_table(m[f]);assert len(d)>0 and len(d.columns)>1
        # Publisher states first matrix axis is plant rows; first column
        # carries row labels. Do not transpose based on fit or guessing.
        p,pc=canon_names(d,d.columns[0])
        bees=[name(x) for x in d.columns[1:]]
        dup={x for x,n in collections.Counter(bees).items() if x and n>1}
        x=d.iloc[:,1:].apply(pd.to_numeric,errors="coerce")
        assert np.isfinite(x.to_numpy()).all() and (x>=0).all().all()
        ii,jj=np.nonzero(x.to_numpy()>0)
        for i,j in zip(ii,jj):
            if bees[j] in dup:continue
            rows.append({"plant":p.iloc[i],"bee":bees[j],"unit":f,"family":"","positive":True})
        audit[f]={"table":schema(d),"positive_matrix_cells":len(ii),"plant_name_collisions":pc,"visitor_name_collisions":len(dup)}
    sz=pd.read_excel(io.BytesIO(m["Corolla_size.xlsx"]),engine="openpyxl",dtype=str)
    assert {"plant_species","flower_size_quant (diameter cm)","flower_size_cat"}<=set(sz)
    s=sz.plant_species.map(name);v=pd.to_numeric(sz["flower_size_quant (diameter cm)"],errors="coerce")
    audit["corolla_size"]={"table":schema(sz),"exact_positive_diameter_species":int(s[v.gt(0)&np.isfinite(v)].nunique()),
        "diameter_not_corolla_tube_length":True}
    return pd.DataFrame(rows,columns=["plant","bee","unit","family","positive"]),{"tables":audit,"visitor_columns_are_abbreviated_no_mapping_assumed":True,"unit_definition":"three original monthly matrices, October–December 2016"}
def load_parent(path):
    raw=path.read_bytes();assert sha(raw)==SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        r=json.loads(z.read("stage129_expanded_source_receipt.json"))
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False)
        t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and r["source_scope_complete"] and int(e.direct.sum())==56143
    return e,t,r
def overlap_and_support(key,q,e,t):
    spec=SOURCES[key];reg=spec["region"];fm=exact_family_map(e)
    # Only exact species represented as an unambiguous bee in the parent
    # species-level family table; do not infer that all Aride visitors are bees.
    q=q[q.positive&q.plant.notna()&q.bee.notna()].copy()
    q["bee_family"]=q.bee.map(fm)
    explicit=q.family.ne("")
    concord=q.bee_family.notna()&(~explicit|q.family.eq(q.bee_family))
    zz=q[concord].copy()
    # Risk audit on recovered trait-matched parent, including non-direct records.
    pat="|".join(re.escape(a) for a in [spec["doi"],*spec["aliases"]])
    risk=e[["source","reference","reference_doi","source_doi"]].apply(lambda s:s.str.contains(pat,case=False,regex=True)).any(axis=1)
    risk_labels=sorted(set(e.loc[risk,"source"]))
    old=set(zip(e.loc[e.region.eq(reg),"bee"],e.loc[e.region.eq(reg),"plant"]))
    new=set(zip(zz.bee,zz.plant))
    audit={"positive_strict_species_rows":len(q),"strict_species_family_concordant_parent_bee_rows":len(zz),
      "strict_family_concordant_bees":int(zz.bee.nunique()),"strict_family_concordant_plants":int(zz.plant.nunique()),
      "same_TDWG_parent_exact_pair_intersection":len(old&new),"new_exact_species_pair_count":len(new),
      "trait_matched_parent_metadata_risk_rows":int(risk.sum()),"risk_source_labels":risk_labels,
      "original_parent_snapshot_has_no_sampling_year":True,"risk_screen_not_independence":True,
      "native_range_check_of_target_pending":True}
    out={}
    # Necessary readiness ONLY, no effect calculation or tuning.
    for panel in PANELS:
        m=t[t.panel.eq(panel)].copy();state=dict(zip(m.plant,m.state));family=dict(zip(m.plant,m.family))
        mnames=set(state);d=zz[zz.plant.isin(mnames)].copy()
        d=d.drop_duplicates(["unit","plant","bee","bee_family"])
        tr=e[e.direct&e.plant.isin(mnames)&e.region.ne(reg)&~e.source.isin(risk_labels)&e.source.ne("")]
        eligible_units=0;swaps=collections.Counter();pairs=collections.Counter();bees=collections.defaultdict(set);units=collections.Counter()
        for unit,g in d.groupby("unit",sort=True):
            if g.plant.nunique()<5 or g.bee.nunique()<5:continue
            hp=tr[~tr.plant.isin(set(g.plant))&tr.bee.isin(set(g.bee))].groupby("bee").plant.agg(set)
            roster=g.groupby("bee").plant.agg(set);fa=g.groupby("bee").bee_family.agg(set)
            ok=[b for b in roster.index if b in hp.index and len(hp[b])>=5 and len({p.split()[0] for p in hp[b]})>=3]
            if len(ok)<5:continue
            eligible_units+=1;cells=collections.Counter();cp=collections.Counter();cb=collections.defaultdict(set)
            for b,c in itertools.combinations(sorted(ok),2):
                if fa[b]!=fa[c] or len(fa[b])!=1:continue
                p=roster[b]-roster[c];v=roster[c]-roster[b]
                n=len(p)*len(v)
                if not n:continue
                ns=collections.Counter(all_swaps=n)
                for a,z in itertools.product(p,v):
                    if state[a]!=state[z]:
                        if family[a]==family[z]:ns["same_plant_family"]+=1
                        if a.split()[0]==z.split()[0] and family[a]==family[z]:ns["same_plant_genus"]+=1
                for k,n in ns.items():
                    if n:cells[k]+=n;cp[k]+=1;cb[k].update((b,c))
            for k in cells:
                if cp[k]>=5 and len(cb[k])>=5:
                    units[k]+=1;pairs[k]+=cp[k];swaps[k]+=cells[k];bees[k].update(cb[k])
        out[panel]={"carrier_links":len(d),"plants":int(d.plant.nunique()),"bees":int(d.bee.nunique()),
                    "source_units":int(d.unit.nunique()),"eligible_units_before_swaps":eligible_units,
                    "comparison_support":{k:{"units":units[k],"bee_pairs":pairs[k],"swaps":swaps[k],"bees":len(bees[k])} for k in ("all_swaps","same_plant_family","same_plant_genus")}}
    return audit,out
def oregon():
    # Provider's current occurrence archive is NC-licensed. Do not assume
    # occurrence-level plant associations are observed floral visits.
    base="https://osac.oregonstate.edu/ipt/"
    eml=fetch(base+"eml.do?r=osac-oba",1_000_000)
    b=fetch(base+"archive.do?r=osac-oba",30_000_000)
    from xml.etree import ElementTree as ET
    root=ET.fromstring(eml);texts=[" ".join(x.itertext()).strip() for x in root.iter() if x.tag.split("}")[-1] in ("title","pubDate","intellectualRights","alternateIdentifier")]
    if not any("Oregon Bee Atlas" in s for s in texts):raise ValueError("Oregon archive title mismatch")
    tables=[]
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        assert "meta.xml" in z.namelist()
        meta=ET.fromstring(z.read("meta.xml"))
        for tab in meta:
            if tab.tag.split("}")[-1] not in ("core","extension"):continue
            loc=[x.text for x in tab.iter() if x.tag.split("}")[-1]=="location"]
            if len(loc)!=1 or loc[0] not in z.namelist():raise ValueError("archive metadata file location not resolved")
            fields={int(x.attrib["index"]):x.attrib.get("term",x.tag).rsplit("/",1)[-1] for x in tab if "index" in x.attrib}
            sep=tab.attrib.get("fieldsTerminatedBy",r"\t").replace(r"\t","\t")
            if sep not in ("\t",",",";"):raise ValueError("unknown DWCA delimiter")
            d=pd.read_csv(z.open(loc[0]),sep=sep,dtype=str,keep_default_na=False,encoding="utf-8",low_memory=False,header=None,skiprows=int(tab.attrib.get("ignoreHeaderLines","0")))
            terms={k:int(d[i].str.strip().ne("").sum()) for i,k in fields.items() if i<len(d.columns) and ("taxa" in k.lower() or "association" in k.lower() or "remark" in k.lower() or "interaction" in k.lower() or k in ("eventDate","scientificName","occurrenceID","basisOfRecord","identifiedBy"))}
            tables.append({"table":loc[0],"row_type":tab.attrib.get("rowType"),"rows":len(d),"fields":fields,"relevant_nonempty_fields":terms})
    return {"status":"occurrence_archive_schema_only","doi":"10.15468/fqxchw","archive_sha256":sha(b),"metadata_sha256":sha(eml),
            "declared_metadata":texts[:20],"tables":tables,"no_direct_visit_semantics_assumed":True,
            "no_raw_occurrence_rows_exported":True,"license":"publisher CC BY-NC 4.0; review before redistribution"}
def self_test():
    assert name("Bombus terrestris")=="bombus terrestris"
    assert name("Bombus sp.") is None and name("Bombus terrestris Linnaeus") is None
    assert name("Bombus cf") is None
    d=pd.DataFrame({"bee":["bombus terrestris","bombus terrestris","andrena vaga"],"bee_family":["apidae","halictidae","andrenidae"]})
    assert exact_family_map(d)=={"andrena vaga":"andrenidae"}
    print("STAGE136_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=[*SOURCES,"oregon"],required=True);p.add_argument("--archive",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    self_test();result={"source":a.source,"status":"pending"}
    try:
        if a.source=="oregon":result.update(oregon())
        else:
            m,pins=dryad(a.source);result["publisher_receipt"]=pins
            q,doc={"caatinga":caatinga,"heathland":heathland,"aride":aride}[a.source](m);result["original_schema_and_protocol"]=doc
            e,t,r=load_parent(a.archive);risk,support=overlap_and_support(a.source,q,e,t)
            result.update(status="original_bytes_verified_counts_only",overlap_risk=risk,trait_and_transfer_support=support,
                          parent_checkpoint_SHA256=SHA,not_independent_replication=True,no_effect_computed=True)
    except Exception as err:
        result.update(status="blocked",error_type=type(err).__name__,error=str(err)[:350])
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE136_SOURCE_ADMISSION",json.dumps(result,sort_keys=True,allow_nan=False),flush=True)
    if result["status"]=="blocked":sys.exit(1)
if __name__=="__main__":main()
