#!/usr/bin/env python3
"""Original-source semantic repair, availability census and Oregon transfer.
No exact localities, specimen identifiers, collector identities or raw rows exported.
"""
import argparse,collections,csv,hashlib,io,json,re,sys,traceback,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage136"))
from source_admission import dryad,fetch,name,canon_names,load_parent,overlap_and_support,exact_family_map,FAMILIES,PANELS,sha
sys.path.insert(0,str(ROOT/"floral_macro_stage135"))
from receiver_transfer import Design,graph
PINS={
"heathland":("456521",{
"Brett_et_al_2026b_plant_pollinator_network_data.csv":"6014e179b770a59cbce9dbe373ed5cdcc46b07af218da3105210dcec47cb677a",
"Brett_et_al_2026b_flowering_phenology_data.csv":"a55828f1f48273f3ea5d72e651a83257966280d2f6c365c89a16a619fea9b3f9",
"Brett_et_al_2026b_bee_pollen_data.csv":"5a992eed5afcd7991cd860c6cf9fe442fb6615bbfde5b515774ba9940a1565dd",
"README.md":"895d2b643cfcfa13e4b4188c732072d31d7cd5db215bb1d3531218d35a03ac40"}),
"aride":("450996",{
"Early_Oct.csv":"df77175165bd2aa274ea92dc974aa89ae8bb464333f20ad6ff01192a0b6ec077",
"Mid_Nov.csv":"c9bdefe99a2283b94af3ca45e5754a4b551a654b1be6532337f92bda3f3952cc",
"Late_Dec.csv":"eb1b4663dd260f7275014a30a73d7e9af5e694e6e62437de3c0e87a88adf2008",
"Corolla_size.xlsx":"d3be8b13843df8ab0047148c7d4d464a46d438a32bf9af9e23324dfd59f50e1b",
"README.md":"47f3bc8cfe572bd5a611d1a08e13fcfb43ababd0af207e13b22b475924f44cbe"})}
ORE_SHA="162825f026147e7f33f25185b546ba61f0fa6422a49e5ff892fcf2619c75f55b"
GLOBI_SHA="d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0"
WEST={"ORE","WAS","IDA","CAL"}
ORE_ALIASES=re.compile(r"oregon bee atlas|master melittolog|10\.15468/(?:fqxchw|dmyc73|kuwm6h)|10\.5399/osu/cat_osac\.(?:5\.1\.4647|6\.1\.4906)|1fa69ff3-3e40-465f-927f-12b1484d3731|b2974853-6c41-4c63-a11b-7989e58a3ad4",re.I)
MISSING={"","na","n/a","nan","null"}
EVENT=["site_name","plot","period","date_key","survey_repeat"]

def pinned(key):
    m,receipt=dryad(key);v,p=PINS[key]
    assert receipt["version_id"]==v and set(m)==set(p)
    for k,h in p.items():
        if sha(m[k])!=h:raise ValueError("source member changed "+k)
    return m,receipt
def normhead(s):
    return re.sub(r"[^a-z0-9]+","_",str(s).strip().casefold()).strip("_")
def table(raw,required=None):
    """Choose exactly one rectangular delimiter; no guess based on outcome."""
    txt=None
    for enc in ("utf-8-sig","cp1252"):
        try:txt=raw.decode(enc);break
        except UnicodeDecodeError:pass
    if txt is None:raise ValueError("unresolved encoding")
    options=[]
    for sep in (",",";","\t"):
        try:
            rr=list(csv.reader(io.StringIO(txt),delimiter=sep,strict=True))
        except csv.Error:
            continue  # Invalid alternative delimiter, not a failure of other candidates.
        rr=[v for v in rr if any(x.strip() for x in v)]
        if len(rr)<2 or len(rr[0])<2 or any(len(v)!=len(rr[0]) for v in rr):continue
        h=[normhead(x) for x in rr[0]]
        if required is not None and not set(required)<=set(h):continue
        # Matrix header names are kept verbatim, and a blank first header
        # is allowed for the R-written row-name column only.
        if len(set(h))!=len(h):continue
        d=pd.DataFrame(rr[1:],columns=h if required is not None else rr[0])
        options.append((d,{"separator":repr(sep),"encoding":enc,"rows":len(d),
                           "column_count":len(d.columns),
                           "columns":list(d.columns) if required is not None else [str(d.columns[0])]}))
    if len(options)!=1:raise ValueError("rectangular documented-header parse count "+str(len(options)))
    return options[0]
def safe_freq(s):
    return {str(k)[:100]:int(v) for k,v in s.astype(str).value_counts().head(30).items()}
def dates(s):
    # Original UK paper specifies May–September 2022. Explicit UK/ISO
    # representations only. Quarantine missing/nonmatching rather than
    # shifting date or inferring it from survey repeat.
    raw=s.astype(str).str.strip();out=pd.Series(pd.NaT,index=s.index,dtype="datetime64[ns]")
    formats=[(r"\d{4}-\d{1,2}-\d{1,2}","%Y-%m-%d"),
             (r"\d{4}/\d{1,2}/\d{1,2}","%Y/%m/%d"),
             (r"\d{1,2}/\d{1,2}/\d{4}","%d/%m/%Y"),
             (r"\d{1,2}-\d{1,2}-\d{4}","%d-%m-%Y"),
             (r"\d{1,2}/\d{1,2}/\d{2}","%d/%m/%y"),
             (r"\d{1,2}-\d{1,2}-\d{2}","%d-%m-%y"),
             (r"\d{1,2}\s+[A-Za-z]{3}\s+\d{4}","%d %b %Y"),
             (r"\d{1,2}-[A-Za-z]{3}-\d{4}","%d-%b-%Y")]
    for pat,fmt in formats:
        ok=raw.str.fullmatch(pat)
        out.loc[ok]=pd.to_datetime(raw[ok],format=fmt,errors="coerce")
    return out.where(out.dt.year.eq(2022)&out.dt.month.between(5,9))
def harmonize_event(d):
    d=d.copy()
    for k in ("site_name","plot","period","survey_repeat"):
        d[k]=d[k].astype(str).str.strip().str.casefold()
    # Verified raw Stage137 before-period label is "pre"; publisher README
    # defines the before-hive and during-hive periods. Explicit alias only.
    d["period"]=d.period.replace({"pre":"before"})
    d["date_key"]=dates(d.date).dt.strftime("%Y-%m-%d")
    ok=d[EVENT].notna().all(axis=1)&~d[EVENT].isin(MISSING).any(axis=1)&d.period.isin(["before","during"])
    return d,ok
def eventset(d):return set(d[EVENT].itertuples(index=False,name=None))
def native_flower_counts(v,c,t):
    """Same-day census only, genus-composition-conditioned abundance mix.
    Exact counted inflorescences are a proxy, not detection or accessibility.
    Equal bee-event within site, sites equally; one study, no inferential p.
    """
    ans={}
    for panel in PANELS:
        m=t[t.panel.eq(panel)].copy();states=dict(zip(m.plant,m.state_label))
        vv=v[v.plant.isin(states)].copy();cc=c[c.plant.isin(states)].copy()
        pools={k:g.groupby("plant").freq.sum().to_dict() for k,g in cc.groupby(EVENT,sort=True)}
        rows=[];attr=collections.Counter()
        for k,g in vv.groupby(EVENT+["bee"],sort=True):
            attr["trait_covered_positive_bee_events"]+=1
            h=g.groupby("plant").nvis.sum().to_dict()
            if len(h)<2:continue
            attr["at_least_two_visited_plants"]+=1
            a=pools.get(k[:-1],{})
            if not set(h)<=set(a):continue
            attr["all_visited_plants_censused"]+=1
            genus=collections.Counter()
            for p,w in h.items():genus[p.split()[0]]+=w
            pools_by=collections.defaultdict(dict)
            for p,w in a.items():pools_by[p.split()[0]][p]=w
            eligible=any(len({states[p] for p in pools_by[z]})>1 for z in genus)
            if not eligible:continue
            attr["within_genus_state_variation"]+=1
            O=collections.Counter();E=collections.Counter();tot=sum(h.values())
            for p,w in h.items():O[states[p]]+=w/tot
            for z,w in genus.items():
                b=pools_by[z];den=sum(b.values())
                for p,n in b.items():E[states[p]]+=(w/tot)*(n/den)
            assert np.isclose(sum(O.values()),1) and np.isclose(sum(E.values()),1)
            row={"site":k[0],"bee":k[-1],"TV":.5*sum(abs(O[s]-E[s]) for s in set(O)|set(E))}
            row.update({"delta_"+s:O[s]-E[s] for s in sorted(set(states.values()))})
            rows.append(row)
        f=pd.DataFrame(rows);out={"attrition":dict(attr),"sites":0,"bees":0,"bee_events":len(f)}
        if len(f):
            b=f.drop(columns="bee").groupby("site").mean()
            out.update(sites=len(b),bees=int(f.bee.nunique()),genera=int(f.bee.str.split().str[0].nunique()),
                       means={k:float(z) for k,z in b.mean().items()},
                       within_study_support=bool(len(b)>=10 and len(f)>=30 and f.bee.nunique()>=5 and f.bee.str.split().str[0].nunique()>=3))
        ans[panel]=out
    return ans
def heathland(m,e,t,out):
    names={k:k for k in m if k.endswith(".csv")}
    vfile=next(k for k in names if "network" in k);cfile=next(k for k in names if "phenology" in k);pfile=next(k for k in names if "pollen" in k)
    # Print actual headers even if the strict documented schema fails.
    for f in names:
        raw=m[f].decode("utf-8-sig",errors="replace").splitlines()
        out.setdefault("header_diagnostic",{})[f]=raw[0][:1000] if raw else ""
    v,va=table(m[vfile],["site_name","plot","period","date","survey_repeat","plant_sp","insect_sp","insect_order","insect_family","freq_observed"])
    c,ca=table(m[cfile],["site_name","plot","period","date","survey_repeat","species","freq"])
    p,pa=table(m[pfile],["insect_sp","insect_itd_mm","plant_sp","date_collected"])
    out["schema"]={"visits":va,"census":ca,"pollen":pa}
    out["controlled_labels"]={"visit_period":safe_freq(v.period),"census_period":safe_freq(c.period),"visit_order":safe_freq(v.insect_order),"visit_family":safe_freq(v.insect_family)}
    v,ok=harmonize_event(v);c,ck=harmonize_event(c)
    v["plant"],pb=canon_names(v,"plant_sp");v["bee"],bb=canon_names(v,"insect_sp");c["plant"],cb=canon_names(c,"species")
    v["family"]=v.insect_family.str.strip().str.casefold();v["nvis"]=pd.to_numeric(v.freq_observed,errors="coerce")
    c["freq"]=pd.to_numeric(c.freq,errors="coerce")
    eligible=ok&v.period.eq("before")&v.plant.notna()&v.bee.notna()&v.insect_order.str.strip().str.casefold().eq("hymenoptera")&v.nvis.gt(0)&np.isfinite(v.nvis)
    hv=v[eligible].copy()
    out["before_hymenoptera_family_labels"]=safe_freq(hv.family)
    # Preserve the source-family-only result. A separate sensitivity uses
    # exact independently source-labelled parent bee species only when the
    # source family is missing. An explicit conflicting family is never fixed.
    fm=exact_family_map(e)
    vv=hv[hv.family.isin(FAMILIES)].copy()
    fallback=hv[hv.family.isin(MISSING)&hv.bee.map(fm).notna()].copy()
    fallback["family"]=fallback.bee.map(fm)
    conflicts=set(hv.loc[~hv.family.isin(MISSING)&hv.bee.map(fm).notna()&hv.family.ne(hv.bee.map(fm)),"bee"])
    vv=vv[~vv.bee.isin(conflicts)].copy()
    fallback=fallback[~fallback.bee.isin(conflicts)].copy()
    out["parent_family_sensitivity_admission"]={"hymenoptera_before_exact_rows":len(hv),"source_missing_family_exact_parent_bee_rows":len(fallback),"explicit_family_conflict_species":len(conflicts)}
    
    cc=c[ck&c.period.eq("before")&c.plant.notna()&c.freq.gt(0)&np.isfinite(c.freq)].copy()
    # Quarantine source family conflicts; no imputed taxon IDs.
    z=vv.groupby("bee").family.nunique()
    vv=vv[~vv.bee.isin(z[z>1].index)].copy()
    ve=eventset(vv);ce=eventset(cc)
    cv=set(cc[EVENT+["plant"]].itertuples(index=False,name=None))
    vk=set(vv[EVENT+["plant"]].itertuples(index=False,name=None))
    rr=["site_name","plot","period","survey_repeat"]
    # Repeat-only joins are support diagnostics, never substitute dates.
    def distinct_dates(d):
        g=d.groupby(rr).date_key.nunique()
        return set(g[g==1].index)
    both=distinct_dates(vv)&distinct_dates(cc)
    out["availability_support"]={"visit_rows":len(v),"census_rows":len(c),
       "valid_visit_event_rows":int(ok.sum()),"valid_census_event_rows":int(ck.sum()),
       "invalid_visit_date_rows":int(v.date_key.isna().sum()),"invalid_census_date_rows":int(c.date_key.isna().sum()),
       "before_exact_bee_visit_rows":len(vv),"before_positive_exact_census_rows":len(cc),
       "before_bee_species":int(vv.bee.nunique()),"before_plant_species":int(vv.plant.nunique()),
       "visit_events":len(ve),"census_events":len(ce),"same_day_events":len(ve&ce),
       "visit_event_plant_keys":len(vk),"same_day_positive_census_keys":len(vk&cv),
       "unique_date_repeat_key_overlap":len(both),"plant_collision_labels":pb+cb,"bee_collision_labels":bb,
       "pollen_positive_exact_ITD_species":int(p.insect_sp.map(name)[pd.to_numeric(p.insect_itd_mm,errors="coerce").gt(0)].nunique())}
    out["census_conditioned_descriptive"]=native_flower_counts(vv,cc,t)
    q=vv.assign(unit=list(zip(vv.site_name,vv.period)),positive=True)
    out["overlap_risk"],out["trait_and_transfer_support"]=overlap_and_support("heathland",q,e,t)
    sensitivity=pd.concat([vv,fallback],ignore_index=True)
    z=sensitivity.groupby("bee").family.nunique()
    sensitivity=sensitivity[~sensitivity.bee.isin(z[z>1].index)].copy()
    se=eventset(sensitivity);sk=set(sensitivity[EVENT+["plant"]].itertuples(index=False,name=None))
    out["parent_family_sensitivity"]={"admitted_visit_rows":len(sensitivity),
         "exact_bee_species":int(sensitivity.bee.nunique()),"exact_plant_species":int(sensitivity.plant.nunique()),
         "visit_events":len(se),"same_day_events":len(se&ce),"visit_event_plant_keys":len(sk),
         "same_day_positive_census_keys":len(sk&cv),
         "census_conditioned_descriptive":native_flower_counts(sensitivity,cc,t)}
    q=sensitivity.assign(unit=list(zip(sensitivity.site_name,sensitivity.period)),positive=True)
    out["parent_family_sensitivity"]["overlap_risk"],out["parent_family_sensitivity"]["trait_and_transfer_support"]=overlap_and_support("heathland",q,e,t)

def aride(m,e,t,out):
    rows=[];audit={}
    for f in ("Early_Oct.csv","Mid_Nov.csv","Late_Dec.csv"):
        d,a=table(m[f]);p,pc=canon_names(d,d.columns[0])
        bees=[name(x) for x in d.columns[1:]];dup={x for x,n in collections.Counter(bees).items() if x and n>1}
        raw=d.iloc[:,1:].astype(str).apply(lambda s:s.str.strip())
        missing=raw.apply(lambda s:s.str.casefold().isin(MISSING))
        num=raw.apply(pd.to_numeric,errors="coerce")
        bad=(num.isna()&~missing)|num.lt(0)|(num.notna()&~np.isfinite(num))
        a.update(missing_cells=int(missing.to_numpy().sum()),unrecognized_numeric_cells=int(bad.to_numpy().sum()),
                 positive_cells=int(num.gt(0).to_numpy().sum()),plant_name_collisions=pc,visitor_name_collisions=len(dup))
        audit[f]=a;out["matrix_diagnostic"]=audit
        if bad.to_numpy().any():raise ValueError("unrecognized matrix cell "+f)
        # Missing is UNKNOWN; only documented positive visits counted.
        for i,j in zip(*np.nonzero(num.gt(0).to_numpy())):
            if bees[j] not in dup:rows.append({"plant":p.iloc[i],"bee":bees[j],"unit":f,"family":"","positive":True})
    book=pd.ExcelFile(io.BytesIO(m["Corolla_size.xlsx"]),engine="openpyxl")
    cand=[]
    for sheet in book.sheet_names:
        d=pd.read_excel(book,sheet_name=sheet,dtype=str);d.columns=[normhead(c) for c in d.columns]
        out.setdefault("diameter_schema",[]).append({"sheet":sheet,"rows":len(d),"columns":list(d.columns)})
        if {"plant_species","flower_size_quant_diameter_cm","flower_size_cat"}<=set(d):cand.append(d)
    if len(cand)!=1:raise ValueError("documented diameter table not uniquely resolved")
    d=cand[0];v=pd.to_numeric(d.flower_size_quant_diameter_cm,errors="coerce")
    out["diameter_positive_species"]=int(d.plant_species.map(name)[v.gt(0)&np.isfinite(v)].nunique())
    out["diameter_not_tube_length"]=True
    out["overlap_risk"],out["trait_and_transfer_support"]=overlap_and_support("aride",pd.DataFrame(rows,columns=["plant","bee","unit","family","positive"]),e,t)

def oregon_host(v):
    # Published Darwin Core semantics: a direct foraging association only.
    # No genus completion, splitting multiple hosts or using fieldNotes.
    s=str(v).strip()
    a=re.fullmatch(r"""["']?foraging\s+on["']?\s*:\s*["']?([A-Za-z][A-Za-z-]+[ _]+[A-Za-z][A-Za-z-]+)["']?\s*""",s,re.I)
    return name(a.group(1)) if a else None
def original_oregon(out):
    base="https://osac.oregonstate.edu/ipt/"
    raw=fetch(base+"archive.do?r=osac-oba",30_000_000)
    out["source_archive_SHA256"]=sha(raw)
    if sha(raw)!=ORE_SHA:raise ValueError("Oregon snapshot ZIP differs from Stage136; do not assume identical bytes")
    from xml.etree import ElementTree as ET
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        root=ET.fromstring(z.read("meta.xml"));cores=[v for v in root if v.tag.split("}")[-1]=="core"]
        assert len(cores)==1;tab=cores[0]
        loc=[x.text for x in tab.iter() if x.tag.split("}")[-1]=="location"];assert loc==["occurrence.txt"]
        fields={int(x.attrib["index"]):x.attrib["term"].rsplit("/",1)[-1] for x in tab if "index" in x.attrib and "term" in x.attrib}
        sep=tab.attrib.get("fieldsTerminatedBy",r"\t").replace(r"\t","\t");assert sep in ("\t",",",";")
        d=pd.read_csv(z.open(loc[0]),sep=sep,dtype=str,keep_default_na=False,encoding="utf-8",header=None,skiprows=int(tab.attrib.get("ignoreHeaderLines","0")),low_memory=False)
        d=d.rename(columns=fields)
    assert len(d)==64927 and int(d.associatedTaxa.str.strip().ne("").sum())==22855
    req={"associatedTaxa","family","genus","specificEpithet","taxonRank","scientificName","samplingProtocol","basisOfRecord","stateProvince","county","year","catalogNumber","occurrenceID","institutionCode"}
    assert req<=set(d)
    out["source_rows"]=len(d);out["source_license"]="CC BY-NC 4.0, aggregate only"
    out["controlled_labels"]={"protocol":safe_freq(d.samplingProtocol),"rank":safe_freq(d.taxonRank),"basis":safe_freq(d.basisOfRecord),"state":safe_freq(d.stateProvince),"years":safe_freq(d.year)}
    d["plant"]=d.associatedTaxa.map(oregon_host);d["bee"]=(d.genus.str.strip()+" "+d.specificEpithet.str.strip()).map(name)
    d["bee_family"]=d.family.str.strip().str.casefold()
    agreement=np.array([isinstance(b,str) and (" ".join(s.casefold().split())==b or " ".join(s.casefold().split()).startswith(b+" ")) for b,s in zip(d.bee,d.scientificName)])
    p=d.samplingProtocol.str.strip().str.casefold()
    net=p.str.contains(r"\b(?:aerial|hand)\s*net(?:ting)?\b|^net(?:ted|ting)?$",regex=True)&~p.str.contains("trap|sweep|vane|bowl",regex=True)
    yr=pd.to_numeric(d.year,errors="coerce")
    state=d.stateProvince.str.strip().str.casefold().map({"oregon":"ORE","or":"ORE","washington":"WAS","wa":"WAS","idaho":"IDA","id":"IDA","california":"CAL","ca":"CAL"})
    direct=d.plant.notna()&d.bee.notna()&agreement&d.bee_family.isin(FAMILIES)&d.taxonRank.str.strip().str.casefold().eq("species")&net&d.basisOfRecord.str.casefold().str.replace(r"[\s_]","",regex=True).eq("preservedspecimen")&yr.between(2017,2024)&state.notna()&d.county.str.strip().ne("")
    q=d[direct].copy()
    q["region"]=state[direct];q["yr"]=yr[direct].astype(int)
    q["unit"]=list(zip(q.region,q.county.str.strip().str.casefold(),q.yr))
    bad=q.groupby("bee").bee_family.nunique();q=q[~q.bee.isin(bad[bad>1].index)].copy()
    out["direct_semantics"]={"associated_taxa_nonempty":22855,"strict_foraging_binomial_host":int(d.plant.notna().sum()),
       "strict_foraging_with_documented_net":int((d.plant.notna()&net).sum()),"admitted_rows":len(q),
       "bee_species":int(q.bee.nunique()),"plant_species":int(q.plant.nunique()),
       "public_county_year_units":int(q.unit.nunique()),"foraging_not_effective_pollination":True}
    return q
def full_risk(path,q):
    # Full raw parent provenance screen. No specimen IDs emitted.
    if path is None:return set(),{"status":"full_source_not_retrieved"}
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(2**20),b""):h.update(b)
    assert h.hexdigest()==GLOBI_SHA
    ids=set(q.catalogNumber.str.strip().str.casefold())-{""};occ=set(q.occurrenceID.str.strip().str.casefold())-{""}
    labels=set();n=0;alias=0;match=0;counts=collections.Counter()
    fields=["database","sourceCitation","referenceCitation","referenceDoi","sourceDOI","sourceArchiveURI","sourceCatalogNumber","sourceInstitutionCode","sourceCollectionCode"]
    with path.open("r",encoding="latin-1",newline="") as f:
        rd=csv.DictReader(f);assert set(fields)<=set(rd.fieldnames)
        for row in rd:
            n+=1;src=str(row["database"]).strip()
            a=bool(ORE_ALIASES.search(" ".join(str(row[k] or "") for k in fields[1:6])))
            c=str(row["sourceCatalogNumber"] or "").strip().casefold()
            org=" ".join(str(row[k] or "") for k in ("sourceInstitutionCode","sourceCollectionCode","database"))
            b=(c in ids or c in occ) and bool(re.search(r"\bosac\b|oregon state",org,re.I))
            alias+=a;match+=b
            if a or b:
                labels.add(src);counts[src]+=1
    assert n==981982
    return labels,{"status":"exact_full_parent_scanned","rows":n,"metadata_alias_rows":alias,"institution_qualified_catalog_match_rows":match,"risk_labels":dict(counts)}
def oregon(e,t,raw,out):
    q=original_oregon(out)
    risk=e[["source","reference","reference_doi","source_doi"]].apply(lambda s:s.str.contains(ORE_ALIASES)).any(axis=1)
    labels=set(e.loc[risk,"source"]);extra,rec=full_risk(raw,q);labels|=extra
    out["parent_overlap"]={"expanded_checkpoint_alias_rows":int(risk.sum()),"full_original":rec,"excluded_source_labels":sorted(labels),
          "excluded_training_regions":sorted(WEST),"not_certified_independent":True}
    ans={}
    for panel in PANELS:
        D=Design(t[t.panel.eq(panel)].set_index("plant"))
        train=e[e.direct&e.plant.isin(D.ix)&~e.region.isin(WEST)&~e.source.isin(labels)&e.source.ne("")].copy()
        train=train[["bee","plant","bee_family"]].drop_duplicates();train["pid"]=train.plant.map(D.ix)
        z=q[q.plant.isin(D.ix)].copy()
        z=z[["unit","bee","plant","bee_family"]].drop_duplicates();z["pid"]=z.plant.map(D.ix)
        rows=[]
        for _,g in z.groupby("unit",sort=True):
            if g.plant.nunique()<5 or g.bee.nunique()<5:continue
            rows.extend(graph(train,g,D))
        d=pd.DataFrame(rows);a={"carrier_links":len(z),"plants":int(z.plant.nunique()),"bees":int(z.bee.nunique()),"units":int(z.unit.nunique()),"results":{}}
        if len(d):
            for (c,s),g in d.groupby(["comparison","swap_scope"]):
                cols=[k for k in g if k.startswith(("acc_","caploss_","loss_")) or (c=="species_vs_congeners" and k.startswith("donor_"))]
                bs=set(x for v in g.bee_names for x in v);a["results"][c+"|"+s]={"units":len(g),"bee_species":len(bs),"bee_genera":len({x.split()[0] for x in bs}),"swaps":int(g.swaps.sum()),"means":{k:float(v) for k,v in g[cols].mean().items()}}
        ans[panel]=a
        print("STAGE137_OREGON_PANEL",panel,json.dumps(a,allow_nan=False),flush=True)
    out["transfer"]=ans;out["one_source_only_no_independent_source_gate"]=True

def self_test():
    assert oregon_host('"foraging on": "Ericameria nauseosa"')=="ericameria nauseosa"
    assert oregon_host("foraging on: Ericameria nauseosa")=="ericameria nauseosa"
    assert oregon_host("near: Ericameria nauseosa") is None and oregon_host("foraging on: Ericameria sp.") is None
    assert dates(pd.Series(["2022-05-31","31/05/2022","31/05/22","bad"])).notna().sum()==3
    d,a=table(b"site name;date\ns;2022-05-31\n",["site_name","date"]);assert len(d)==1
    d,a=table(b'"","bee one","bee two"\n"plant one",0.1,NA\n')
    assert d.shape==(1,3)
    e,ok=harmonize_event(pd.DataFrame({"site_name":["s"],"plot":["a"],"period":["pre"],"survey_repeat":["1"],"date":["31/05/2022"]}))
    assert ok.iloc[0] and e.period.iloc[0]=="before"
    print("STAGE137_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",choices=["heathland","aride","oregon"],required=True)
    p.add_argument("--archive",type=Path,required=True);p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    self_test();out={"source":a.source,"status":"pending"}
    try:
        e,t,_=load_parent(a.archive)
        if a.source=="oregon":oregon(e,t,a.globi,out)
        else:
            m,pins=pinned(a.source);out["publisher_receipt"]=pins
            {"heathland":heathland,"aride":aride}[a.source](m,e,t,out)
        out["status"]="completed_within_source_diagnostic"
    except Exception as err:
        out.update(status="blocked",error_type=type(err).__name__,error=str(err)[:300],failure_frame=traceback.extract_tb(err.__traceback__)[-1].name,failure_line=traceback.extract_tb(err.__traceback__)[-1].lineno)
    out["no_raw_observations_or_coordinates_exported"]=True
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE137_RESULT",json.dumps(out,allow_nan=False),flush=True)
    if out["status"]=="blocked":sys.exit(1)
if __name__=="__main__":main()
