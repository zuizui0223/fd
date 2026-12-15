#!/usr/bin/env python3
"""Geographically external replication of local bee size dispersion on published networks."""
import argparse, collections, csv, hashlib, io, json, pathlib, re, zipfile, unicodedata
import numpy as np
import pandas as pd
from external_global_bee_replication_intake import get,checks
from external_euppollnet_curveball import simulate,DRAWS,SEED
from external_eupolltrait_local_dispersion import distinct_dispersion,sampled_dispersion
from external_eupolltrait_provenance import cluster_infer

# Pinned publisher files, not dynamic latest-version metadata.
FILES={
 "networks":("https://ndownloader.figshare.com/files/59583533","9c6c298814b45b84ddf36da3dc20ed573a257f92bf5d1c919c65f2e2bef19f48"),
 "studies":("https://ndownloader.figshare.com/files/59583515","6f0a0315206f006fecab4d9eaa356baba957f2da911f3464d04bbc45b1272aee"),
 "sites":("https://ndownloader.figshare.com/files/59583536","429fd7a533ca9dc44a4fb08103914e7350503f31929f47ac5578be5a2383e823"),
 "traits":("https://zenodo.org/api/records/13366989/files/Sup%20Table%204%20Morphological%20Dataset%20Revised.csv/content","f5d216603e196fb1a3cd90cdbc493ff7b762246c42cff94866d89e2ee8661300")
}
REGION={**dict.fromkeys(["usa","eua","canada","mexico"],"North America"),
 **dict.fromkeys(["brazil","ecuador","jamaica","dominica"],"Neotropics"),
 **dict.fromkeys(["south_africa","kenya","tanzania"],"Africa"),
 **dict.fromkeys(["india"],"Asia"),
 **dict.fromkeys(["australia","new_zealand"],"Oceania")}
UNRESOLVED={"sp","spp","species","cf","aff","nr","indet","unknown","unidentified","aggr","agg"}
DIRECT=re.compile(r"cal[iil]*p[ee]r|callip|microscop|micromet|ocular|reticle|imagej|stereo|ruler|measur|vernier",re.I)
INDIRECT=re.compile(r"estimat|proxy|predic|imput|allometr|regression|calculat|infer|deriv",re.I)

def read(data):
    try:return pd.read_csv(io.BytesIO(data),dtype=str,keep_default_na=False,encoding="utf-8-sig"),"utf-8-sig"
    except UnicodeDecodeError:
        try:return pd.read_csv(io.BytesIO(data),dtype=str,keep_default_na=False,encoding="cp1252"),"cp1252"
        except UnicodeDecodeError:
            # Latin-1 is a reversible byte mapping, not a claim about source encoding.
            # Exact scientific-name keys admit ASCII letters only.
            return pd.read_csv(io.BytesIO(data),dtype=str,keep_default_na=False,encoding="latin-1"),"latin-1-byte-preserving"

def key(s):
    s=" ".join(str(s).replace("_"," ").split())
    if not re.fullmatch(r"[A-Za-z][A-Za-z-]* [A-Za-z][A-Za-z-]*",s):return None
    a,b=s.casefold().split()
    if a in UNRESOLVED or b in UNRESOLVED:return None
    return a+" "+b

def norm(s):
    return " ".join(re.findall(r"\w+",unicodedata.normalize("NFKC",str(s)).casefold()))

def traits(data):
    d,enc=read(data);assert len(d)==11967
    it=d.loc[d.traitName.str.strip().str.casefold().eq("body size")&d.measurementType.str.strip().str.casefold().eq("itd")].copy()
    assert len(it)==7399
    it["taxon"]=it.verbatimAcceptedNameUsage.map(key)
    it["val"]=pd.to_numeric(it.measurementValue,errors="coerce")
    for k in ("sex","recordLevel","valueSummary","measurementMethod","measurementUnit","lifeStage"):
        it[k]=it[k].str.strip().str.casefold()
    valid=it.measurementUnit.eq("mm")&it.lifeStage.eq("adult")&it.val.between(.3,15)&it.sex.isin(["f","female","worker"])&it.acceptedNameUsageID.str.strip().ne("")
    valid &= it.taxon.notna() & (~it.taxon.str.split().str[0].isin(["apis","bombus"])|it.sex.eq("worker"))
    q=it.loc[valid].copy()
    # IDs only screen ambiguity; no synonym inference.
    i=q.groupby("taxon").acceptedNameUsageID.nunique()
    j=q.groupby("acceptedNameUsageID").taxon.nunique()
    q=q.loc[~q.taxon.isin(i[i>1].index)&~q.acceptedNameUsageID.isin(j[j>1].index)].copy()
    q["ref"]=q.associatedReferencesID.str.strip()
    q.loc[q.ref.eq(""),"ref"]=q.loc[q.ref.eq(""),"associatedReferences"].map(norm)
    q=q.loc[q.ref.ne("")]
    # Reject explicitly indirect methods and retain a separate recorded-method sensitivity.
    no_indirect=~q.measurementMethod.str.contains(INDIRECT,na=False)&~q.measurementRemarks.str.contains(INDIRECT,na=False)
    direct=no_indirect&q.measurementMethod.str.contains(DIRECT,na=False)
    means=q.recordLevel.isin(["species","mean"])&q.valueSummary.isin(["mean","average","arithmetic mean"])
    def summary_table(z):
        # A conflicting species mean within one reference is not arbitrarily resolved.
        v=z.groupby(["taxon","ref"]).val.agg(["nunique","first"])
        single=v.loc[v["nunique"].eq(1),"first"]
        return single.map(np.log2).groupby(level=0).mean().to_dict(),int((v["nunique"]>1).sum())
    def individual_table(z):
        # Independent catalogue/record IDs; do not merge summary and specimen levels.
        z=z.copy()
        z["specimen"]=z.catalogNumber.str.strip()
        z.loc[z.specimen.eq(""),"specimen"]=z.loc[z.specimen.eq(""),"recordNumber"].str.strip()
        z=z.loc[z.specimen.ne("")]
        g=z.groupby(["taxon","ref","specimen"]).val.agg(["nunique","first"])
        g=g.loc[g["nunique"].eq(1),"first"].groupby(level=[0,1]).agg(["size","mean"])
        return g.loc[g["size"].ge(2),"mean"].map(np.log2).groupby(level=0).mean().to_dict()
    primary,conf=summary_table(q.loc[means&direct])
    sens,conf2=summary_table(q.loc[means&no_indirect])
    indiv=individual_table(q.loc[direct&q.recordLevel.isin(["individual","single observation"])])
    def counts(s):return {str(k):int(v) for k,v in s.value_counts().items()}
    audit={"encoding":enc,"itd_rows":len(it),"sex_counts":counts(it.sex),"level_counts":counts(it.recordLevel),
        "value_summary_counts":counts(it.valueSummary),"measurement_method_counts":counts(it.measurementMethod),
        "explicit_female_worker_rows":len(q),"explicit_female_worker_species":q.taxon.nunique(),
        "ambiguous_name_ids":int((i>1).sum()),"ambiguous_id_names":int((j>1).sum()),
        "direct_method_rows":int(direct.sum()),"reported_mean_rows":int(means.sum()),
        "direct_mean_rows":int((means&direct).sum()),"primary_species":len(primary),"reported_mean_species":len(sens),"individual_species":len(indiv),
        "primary_conflicting_reference_means":conf,"reported_conflicting_reference_means":conf2,
        "eligible_method_counts":counts(q.measurementMethod),"eligible_level_counts":counts(q.recordLevel),"eligible_summary_counts":counts(q.valueSummary)}
    return {"direct_mean":primary,"reported_mean_sensitivity":sens,"individual_direct_sensitivity":indiv},audit

def source_networks(data,studies,sites):
    # Publisher inventory showed exactly ID/Authors/Article Title. Resolve delimiter
    # using the same sniffing approach, with strict schema and one-to-one ID gates.
    def metadata_table(data,required):
        for enc in ("utf-8-sig","cp1252","latin-1"):
            try:txt=data.decode(enc);break
            except UnicodeDecodeError:continue
        for sep in (None,";",",","\t"):
            try:
                z=pd.read_csv(io.StringIO(txt),sep=sep,engine="python",dtype=str,keep_default_na=False)
                if len(z)==80 and required.issubset(z.columns):return z
            except (pd.errors.ParserError,UnicodeError,ValueError):continue
        raise ValueError("Publisher metadata delimiter/schema unresolved")
    st=metadata_table(studies,{"ID","Authors","Article Title"})
    si=metadata_table(sites,{"ID_Net","country","latitude","longitude"})
    assert len(st)==len(si)==80
    assert not st.ID.duplicated().any() and not si.ID_Net.duplicated().any()
    def nid(s):return str(s).strip().removesuffix(".csv")
    st["net"]=st.ID.map(nid);si["net"]=si.ID_Net.map(nid)
    m=st.merge(si[["net","country","latitude","longitude"]],on="net",validate="one_to_one")
    assert len(m)==80
    m["title"]=m["Article Title"].map(norm);m["authors"]=m.Authors.map(norm)
    m["region"]=m.country.str.strip().str.casefold().map(REGION)
    m["lat"]=pd.to_numeric(m.latitude,errors="coerce");m["lon"]=pd.to_numeric(m.longitude,errors="coerce")
    assert m.lat.between(-90,90).all() and m.lon.between(-180,180).all()
    # Same exact title OR identical author list links sources. No DOI/year in these tables.
    title=sorted(set(m.title)-{""});tid={s:i for i,s in enumerate(title)}
    parent={i:i for i in tid.values()}
    def root(i):
        while parent[i]!=i:parent[i]=parent[parent[i]];i=parent[i]
        return i
    for _,q in m.loc[m.title.ne("")&m.authors.ne("")].groupby("authors"):
        ids=sorted({tid[s] for s in q.title})
        if ids:
            for i in ids[1:]:parent[root(i)]=root(ids[0])
    nets=[];audit=collections.Counter();rejected=[]
    mm=m.set_index("net")
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        names=[n for n in z.namelist() if n.lower().endswith(".csv") and not n.startswith("__MACOSX")]
        assert len(names)==80
        assert {pathlib.PurePosixPath(n).stem for n in names}==set(m.net)
        for name in sorted(names):
            net=pathlib.PurePosixPath(name).stem;a=mm.loc[net]
            if pd.isna(a.region):audit["excluded_region_networks"]+=1;continue
            if not a.title or not a.authors:audit["excluded_source_metadata"]+=1;continue
            raw=z.read(name)
            for enc in ("utf-8-sig","cp1252","latin-1"):
                try:txt=raw.decode(enc);break
                except UnicodeDecodeError:continue
            # Each matrix must be rectangular with >=1 numeric visitor column,
            # distinct raw headers, a plant row label and positive links.
            candidates=[]
            for sep in (",",";","\t"):
                rr=list(csv.reader(io.StringIO(txt),delimiter=sep))
                if len(rr)<2 or len(rr[0])<2 or any(len(x)!=len(rr[0]) for x in rr):continue
                header=rr[0]
                if len(set(header))!=len(header):continue
                p=pd.Series([x[0] for x in rr[1:]],dtype=str);c=header[1:]
                if p.eq("").any() or p.duplicated().any():continue
                v=pd.DataFrame([x[1:] for x in rr[1:]]).apply(pd.to_numeric,errors="coerce").to_numpy(float)
                if not np.isfinite(v).all() or (v<0).any() or not (v>0).any():continue
                candidates.append((p,c,v))
            if len(candidates)!=1:
                audit["invalid_or_ambiguous_matrix"]+=1
                rejected.append({"network":net,"valid_numeric_rectangular_interpretations":len(candidates)})
                continue
            p,c,v=candidates[0]
            assert v.shape==(len(p),len(c)) and v.shape[1]>=1 and (v>0).any()
            # Remove all duplicate normalized visitor IDs; no merger of morphotaxa.
            names_b=[key(x) for x in c];counts=collections.Counter(x for x in names_b if x)
            bkeys=[x if x and counts[x]==1 else None for x in names_b]
            pkeys=[key(x) for x in p];pc=collections.Counter(x for x in pkeys if x)
            pkeys=[x.capitalize() if x and pc[x]==1 else None for x in pkeys]
            nets.append({"id":net,"study":str(tid[a.title]),"group":str(root(tid[a.title])),"region":a.region,
                "plant":pkeys,"bee":bkeys,"matrix":v>0})
    assert nets and sum(int(n["matrix"].sum()) for n in nets)>0
    return nets,{"publisher_networks":80,"publisher_exact_titles":len(title),"region_networks":dict(collections.Counter(n["region"] for n in nets)),
        "rejected_matrices":rejected,"non_europe_networks":len(nets),"non_europe_titles":len({n["study"] for n in nets}),"non_europe_linked_groups":len({n["group"] for n in nets}),**dict(audit),
        "metadata_fields":list(si.columns[:27]),"no_date_or_doi_columns":not any(re.search(r"year|date|doi",c,re.I) for c in list(st.columns)+list(si.columns))}

def run_panel(nets,tab,do_effect=True):
    rng=np.random.default_rng(SEED);rows=[];aud=[];total=collections.Counter();carrier_species=set()
    for net in nets:
        a=net["matrix"];bi=[i for i,k in enumerate(net["bee"]) if k in tab]
        sub=a[:,bi];active=sub.any(0);bi=[i for i,k in zip(bi,active) if k];sub=a[:,bi]
        kept=sub.any(1);pi=np.flatnonzero(kept);sub=sub[kept,:]
        pp=[net["plant"][i] for i in pi];b=[net["bee"][i] for i in bi]
        assert len(set(b))==len(b)
        eligible=len(b)>=5 and len(pp)>=5
        count=int(sum(p is not None and k>=2 for p,k in zip(pp,sub.sum(1)))) if eligible else 0
        carrier_species.update(b)
        aud.append({"network":net["id"],"region":net["region"],"study_group":net["group"],"raw_plant_nodes":a.shape[0],"raw_visitor_nodes":a.shape[1],
            "raw_positive_links":int(a.sum()),"carrier_plants":len(pp),"carrier_bees":len(b),"carrier_positive_links":int(sub.sum()),
            "eligible":bool(eligible),"exact_multi_visitor_focal_plants":count})
        total["raw_links"]+=int(a.sum());total["linked_links"]+=int(sub.sum())
        if not eligible:continue
        total["eligible_networks"]+=1;total["eligible_focal_records"]+=count
        if not count or not do_effect:continue
        T=np.array([tab[k] for k in b]);D=np.abs(T[:,None]-T[None,:])
        rr=[set(np.flatnonzero(v).tolist()) for v in sub]
        sims,info=simulate(rr,DRAWS,rng);total["frozen_networks"]+=int(info["sample_changes"]==0)
        for p,q,ds in zip(pp,rr,zip(*sims)):
            if not p or len(q)<2:continue
            obs=distinct_dispersion(q,D)
            values=sampled_dispersion(ds,D,D)[:,0]
            nul=float(values.mean())
            rows.append({"study":net["study"],"year":0,"plant":p,"site":net["id"],"region":net["region"],
                "size_obs":obs,"size_null":nul,"size_gain":nul-obs,
                "split_half_gap":float(abs(values[:DRAWS//2].mean()-values[DRAWS//2:].mean()))})
    eligible=[n for n in aud if n["eligible"] and n["exact_multi_visitor_focal_plants"]>0]
    out={"coverage":{**dict(total),"network_count":len(nets),"carrier_species":len(carrier_species),
         "contributing_networks":len(eligible),"contributing_source_groups":len({n["study_group"] for n in eligible}),
         "contributing_regions":dict(collections.Counter(n["region"] for n in eligible))},
         "network_coverage":aud,"effect":None}
    if rows:
        d=pd.DataFrame(rows);mp={n["study"]:n["group"] for n in nets}
        out["effect"]=cluster_infer(d,mp,site_columns=("study","year","site"))
        # Reproduce local endpoint's 30-site gate, regardless of source readiness.
        out["relative_reduction"]=float(out["effect"]["estimate"]/out["effect"]["null"]) if out["effect"]["null"]>0 else None
        out["median_null_split_half_gap"]=float(d.split_half_gap.median())
        out["regional_descriptive"]={}
        for name,q in d.groupby("region"):
            out["regional_descriptive"][name]=cluster_infer(q,mp,site_columns=("study","year","site"))
    return out

def self_test():
    assert key("Bombus_terrestris")=="bombus terrestris" and key("Genus sp") is None
    assert key("Genus species_1") is None
    n={"id":"test","study":"0","group":"0","region":"test","plant":[f"Genus {x}" for x in ("alba","beta","gamma","delta","epsilon")],
       "bee":[f"bee {x}" for x in ("alba","beta","gamma","delta","epsilon")],"matrix":np.eye(5,dtype=bool)|np.roll(np.eye(5,dtype=bool),1,axis=1)}
    z=run_panel([n],{s:float(i) for i,s in enumerate(n["bee"])},False)
    assert z["coverage"]["eligible_focal_records"]==5
    print("FD_GLOBAL_LOCAL_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    raw={};pins={}
    for k,(url,sha) in FILES.items():
        raw[k],_=get(url);pins[k]=checks(raw[k]);assert pins[k]["sha256"]==sha
    tt,ta=traits(raw["traits"])
    print("FD_GLOBAL_LOCAL_TRAIT_AUDIT",json.dumps(ta,allow_nan=False,default=int),flush=True)
    nets,na=source_networks(raw["networks"],raw["studies"],raw["sites"])
    out={"pins":pins,"trait_audit":ta,"network_audit":na}
    print("FD_GLOBAL_LOCAL_COMPONENT",json.dumps(out,allow_nan=False,default=int),flush=True)
    for name,t in tt.items():
        # Fixed primary carrier definition; secondary panels kept separate.
        out[name]=run_panel(nets,t)
        print("FD_GLOBAL_LOCAL_COMPONENT",json.dumps({name:out[name]},allow_nan=False,default=int),flush=True)
    out["scope"]="Non-European published pooled local networks, not necessarily one site-year. Exact source titles and author-list clusters are not verified DOI independence. Strict species-level female/worker mean ITD, separate sensitivity definitions. No cross-site inference without date and source audit; no raw observations."
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False,default=int)+"\n")
if __name__=="__main__":main()
