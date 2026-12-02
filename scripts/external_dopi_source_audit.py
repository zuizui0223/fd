#!/usr/bin/env python3
"""Outcome-blind direct observation, source identity and spatial support audit."""
import argparse, collections, concurrent.futures, hashlib, json, re, unicodedata
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import Request,urlopen
from urllib.error import HTTPError,URLError
from urllib.parse import quote
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from external_grass_dopi_readiness import (
    download_dopi,DOPI_COLS,canonical_doi,coords,near_sources,xyz,support,SITE,
    BASE,SOURCES,download,doi_set,load_traits,corrected_traits,name
)
ROOT=Path(__file__).resolve().parents[1]
PIN="b95d3084399ed2c0978af2485801108a27d14e843b9fed2611934ea582b745c8"
README_URL="https://zenodo.org/records/22876365/files/README.md?download=1"
README_MD5="cf464d2de88a5dea02171be54f9c656e"
EXTRA=["date","month","country","grid_letter","grid_code","record"]
COLS=["source",*SITE,"plant","visitor"]

def norm(x):
    s=unicodedata.normalize("NFKD",str(x)).casefold()
    return "".join(c for c in s if c.isalnum())

def readme():
    try:
        with urlopen(Request(README_URL,headers={"User-Agent":"FD public data source intake"}),timeout=45) as f:
            b=f.read(100001)
        assert len(b)<=100000 and hashlib.md5(b).hexdigest()==README_MD5
        t=b.decode("utf-8-sig")
        # Only dictionary rows, not free text, contacts or source records.
        lines=[x.strip()[:400] for x in t.splitlines() if re.search(r"methodology|direct observation|pollen analysis|\bDO\b",x,re.I)]
        lines=[re.sub(r"\S+@\S+","[redacted]",x) for x in lines]
        # The raw dictionary must still be reviewed before any effects.
        return {"status":"verified","sha256":hashlib.sha256(b).hexdigest(),"dictionary_lines":lines[:15]}
    except HTTPError as e:return {"status":"http_error","http_status":int(e.code)}
    except (URLError,TimeoutError) as e:return {"status":"transport_error","error_type":type(e).__name__}

def crossref(doi):
    try:
        url="https://api.crossref.org/works/"+quote(doi,safe="")
        with urlopen(Request(url,headers={"User-Agent":"fd-bibliographic-audit/1.0","Accept":"application/json"}),timeout=20) as f:
            b=f.read(5_000_001)
        if len(b)>5_000_000:raise ValueError("metadata bound")
        m=json.loads(b)["message"]
        assert m["DOI"].casefold()==doi
        names=set();orcids=set()
        for a in m.get("author",[]):
            family=norm(a.get("family",""));given=norm(a.get("given",""))
            if family and len(given)>1:names.add(family+"|"+given)
            o=str(a.get("ORCID","")).rsplit("/",1)[-1]
            if re.fullmatch(r"[0-9]{4}-[0-9]{4}-[0-9]{4}-[0-9]{3}[0-9X]",o,re.I):orcids.add(o.upper())
        title=str(m.get("title",[""])[0])
        related=set()
        for items in m.get("relation",{}).values():
            for v in items:
                if v.get("id-type")=="doi":
                    related.update(doi_set([v.get("id","")]))
        return {"status":"retrieved","title":title,"type":m.get("type"),"year":m.get("published",{}).get("date-parts",[[None]])[0][0],
                "names":names,"orcids":orcids,"related":related,"sha256":hashlib.sha256(b).hexdigest()}
    except (OSError,ValueError,KeyError,IndexError,TypeError,AssertionError) as e:
        return {"status":"unresolved","error_type":type(e).__name__}

def components(sources,meta,geo_pairs):
    ids=sorted(sources);parent={s:s for s in ids}
    def root(s):
        while parent[s]!=s:
            parent[s]=parent[parent[s]];s=parent[s]
        return s
    def union(a,b):
        a,b=root(a),root(b)
        if a!=b:parent[max(a,b)]=min(a,b)
    reasons=collections.Counter()
    for a,b in combinations(ids,2):
        x,y=meta[a],meta[b]
        if x.get("names",set())&y.get("names",set()) or x.get("orcids",set())&y.get("orcids",set()):
            union(a,b);reasons["shared_author"]+=1
        if b in x.get("related",set()) or a in y.get("related",set()):
            union(a,b);reasons["related_doi"]+=1
        if norm(x.get("title","")) and norm(x.get("title",""))==norm(y.get("title","")):
            union(a,b);reasons["same_title"]+=1
        if (a,b) in geo_pairs:
            union(a,b);reasons["near_same_year"]+=1
    mp={s:root(s) for s in ids}
    return mp,dict(reasons)

def near_pairs(d):
    pairs=set();cut=2*np.sin(2/(2*6371.0088))
    for y,g in d[["source",*SITE]].drop_duplicates().groupby("year"):
        g=g.reset_index(drop=True)
        if len(g)<2:continue
        for i,j in cKDTree(xyz(g)).query_pairs(cut):
            a,b=g.source.iloc[i],g.source.iloc[j]
            if a!=b:pairs.add(tuple(sorted((a,b))))
    return pairs

def counts_date(d):
    m=pd.to_numeric(d.month,errors="coerce");dd=pd.to_numeric(d.date,errors="coerce")
    raw=pd.DataFrame({"year":d.year,"month":m,"day":dd})
    days=pd.to_datetime(raw,errors="coerce")
    valid=days.notna()
    return {"rows":len(d),"valid_full_dates":int(valid.sum()),
            "valid_month":int((m.between(1,12)&m.mod(1).eq(0)).sum()),
            "valid_full_date_site_years":int(d.loc[valid,SITE].drop_duplicates().shape[0]),
            "grid_code_present":int((~d.grid_code.str.strip().str.casefold().isin(["","na","nan","none"])).sum()),
            "countries":sorted(set(d.country.str.strip())-{"","NA","na"}),
            "years":[int(d.year.min()),int(d.year.max())] if len(d) else None}

def load(work):
    path=work/"dopi.csv";receipt=download_dopi(path)
    assert receipt["sha256"]==PIN and receipt["bytes"]==384896230
    pins={f:download(BASE+f,work/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
    md=pd.read_csv(work/"Metadata.csv",dtype=str);pd0=doi_set(md.DOI)
    par=pd.read_csv(work/"Interaction_data.csv.gz",dtype=str,usecols=["Date","Latitude","Longitude"],encoding_errors="replace")
    assert len(par)==623476
    par=par.rename(columns={"Latitude":"latitude","Longitude":"longitude"})
    par["year"]=par.Date.str.extract(r"^(\d{4})-",expand=False);par=coords(par)[SITE].drop_duplicates()
    tax,m,_,trait_pins=load_traits();traits,_=corrected_traits(m,"bee");families=tax.set_index("name").family.to_dict()
    parts=[]
    for d in pd.read_csv(path,usecols=DOPI_COLS+EXTRA,dtype=str,encoding="utf-8-sig",chunksize=50000,keep_default_na=False):
        d["source"]=[canonical_doi(a,b) for a,b in zip(d.doi,d.article_url)]
        parts.append(d.drop(columns=["doi","article_url"]))
    d=pd.concat(parts,ignore_index=True);del parts
    assert len(d)==676900
    single=d.loc[d.source.notna()]
    matched=set(single.source)&pd0
    fresh=coords(single.loc[~single.source.isin(matched)])
    near,_=near_sources(fresh,par)
    fresh=fresh.loc[~fresh.source.isin(near)].copy()
    assert len(fresh)==247260 and fresh.source.nunique()==262
    fresh["visitor"]=fresh.pollinator_species.map(name);fresh["plant"]=fresh.plant_species.map(name)
    fam=fresh.pollinator_family.str.strip().str.casefold();n=pd.to_numeric(fresh.interactions,errors="coerce")
    car=fresh.loc[fresh.visitor.isin(traits)&fresh.visitor.map(families).eq(fam)&
        fresh.pollinator_order.str.strip().str.casefold().eq("hymenoptera")&fresh.plant.notna()&n.gt(0)&np.isfinite(n)].copy()
    assert len(car)==102822
    both=car.pollinator_survey.str.strip().str.casefold().eq("all")&car.plant_survey.str.strip().str.casefold().eq("all")
    x=car.loc[both].copy()
    old=support(x[COLS].drop_duplicates());assert old["reciprocal_quartets"]==10744 and old["reciprocal_doi_sources"]==21
    strict=x.loc[x.methodology.str.strip().str.upper().eq("DO")].copy()
    return strict,fresh,md,pd0,{"dopi":receipt,"parent":pins,"traits":trait_pins,"parent_replay":old}

def audit(d,fresh,parent_dois):
    summary=support(d[COLS].drop_duplicates())
    source_support={}
    for doi,z in d.groupby("source",sort=True):
        a=support(z[COLS].drop_duplicates())
        if a["reciprocal_quartets"]:
            source_support[doi]=dict(support=a,**counts_date(z))
    candidates=set(source_support)
    assert len(candidates)==summary["reciprocal_doi_sources"]
    queries=sorted(candidates|parent_dois)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as e:
        meta=dict(zip(queries,e.map(crossref,queries)))
    known_parent=[meta[s] for s in parent_dois if meta[s]["status"]=="retrieved"]
    pn=set().union(*(x["names"] for x in known_parent));po=set().union(*(x["orcids"] for x in known_parent))
    pt={norm(x["title"]) for x in known_parent if norm(x["title"])}
    # Related DOI and exact title are stronger exclusion risks than
    # shared coauthors. Predeclare the shared-author sensitivity separately.
    direct=set();shared_author=set();unresolved=set()
    for s in sorted(candidates):
        x=meta[s]
        if x["status"]!="retrieved" or not x.get("title") or not (x.get("names") or x.get("orcids")):
            unresolved.add(s);continue
        if norm(x["title"]) in pt or x["related"]&parent_dois or any(s in y["related"] for y in known_parent):
            direct.add(s)
        if x["names"]&pn or x["orcids"]&po:shared_author.add(s)
    keep=candidates-direct-unresolved
    pairs=near_pairs(fresh.loc[fresh.source.isin(keep)])
    mp,reasons=components(keep,meta,pairs)
    strict_keep=keep-shared_author
    strict_mp,strict_reasons=components(strict_keep,meta,{x for x in pairs if set(x)<=strict_keep})
    def group_support(ss,mp):
        out=support(d.loc[d.source.isin(ss),COLS].drop_duplicates())
        out["bibliographic_spatial_groups"]=len(set(mp.values()))
        out["necessary_group_gate"]=bool(out["necessary_doi_count_gate"] and out["bibliographic_spatial_groups"]>=10)
        return out
    rows=[]
    groups={v:"C%02d"%(i+1) for i,v in enumerate(sorted(set(mp.values())))}
    for doi in sorted(candidates):
        x=meta[doi];z=source_support[doi]
        # DOI and article titles are public scholarly references, not raw visits.
        rows.append({"doi":doi,"title":x.get("title"),"publication_year":x.get("year"),"publication_type":x.get("type"),
                     "metadata_status":x["status"],"metadata_sha256":x.get("sha256"),
                     "parent_title_or_related_doi_risk":doi in direct,"parent_author_risk":doi in shared_author,
                     "unresolved_bibliography":doi in unresolved,
                     "component":groups.get(mp.get(doi)),"original_methods_review":"pending",**z})
    return {"DO_all_all_method_code_screen":summary,"strict_carrier_rows":len(d),
            "strict_carrier_sources":int(d.source.nunique()),"candidate_sources":rows,
            "parent_registry_dois":len(parent_dois),"parent_registry_resolved":len(known_parent),
            "candidate_title_related_risk_sources":len(direct),"candidate_shared_author_risk_sources":len(shared_author),
            "candidate_unresolved_registry_sources":len(unresolved),
            "component_edge_counts":reasons,"additional_strict_edge_counts":strict_reasons,
            "bibliographic_risk_screen":group_support(keep,mp),
            "exclude_parent_author_sensitivity":group_support(strict_keep,strict_mp),
            "scope":"Method code DO is counted, not interpreted until dictionary verification. No original-method certification, ecological outcome, or independent replication."}

def self_test():
    meta={"a":{"names":{"x|alice"}},"b":{"names":{"x|alice"}},"c":{},"d":{}}
    mp,r=components(set(meta),meta,{("b","c")})
    assert mp["a"]==mp["c"] and mp["a"]!=mp["d"]
    z=pd.DataFrame([("a",2020,0.,0.),("b",2020,0.,.01),("c",2021,0.,0.)],columns=["source",*SITE])
    assert near_pairs(z)=={("a","b")}
    print("FD_DOPI_SOURCE_AUDIT_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    rd=readme();print("FD_DOPI_DICTIONARY",json.dumps(rd,allow_nan=False),flush=True)
    with TemporaryDirectory() as t:
        d,f,md,pd0,pins=load(Path(t));out=audit(d,f,pd0)
    result={"dictionary":rd,"pins":pins,"audit":out}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_DOPI_SOURCE_AUDIT_RESULT",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":main()
