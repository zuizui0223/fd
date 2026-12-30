#!/usr/bin/env python3
"""Separate pinned floral architecture sensitivity on the unchanged FD exchange estimand."""
import argparse
import csv
from contextlib import redirect_stdout
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import tempfile
import urllib.request
from urllib.parse import quote
import xml.etree.ElementTree as ET
import zipfile

import pandas as pd
from external_global_bidirectional_multitrait import (
    key, rank_table, sym, fetch, digest, emit, save, load_plants, load_bees,
    read_globi, run_panel, plant_tree, bee_tree, distance_matrix,
    GLOBI_URL, GLOBI_SHA,
)

URL="https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12640470/supplementaryFiles"
MEMBER="AJB2-112-e70125-s001.csv"
SHA="e42b1d0a8a0b6f332e6843c4a16bd5af9c3afa6f0270cd9b9a867df7ad7c3bd3"
# Same article, independent official distribution endpoints. Do not accept
# a different version/encoding, even if it appears to contain similar data.
PMC_BUCKET="https://pmc-oa-opendata.s3.amazonaws.com/"
PMC_LIST=PMC_BUCKET+"?list-type=2&prefix=PMC12640470."
PMC_FILE=PMC_BUCKET+"PMC12640470.1/"+MEMBER
PUBLISHER_FILE=("https://bsapubs.onlinelibrary.wiley.com/doi/suppl/10.1002/ajb2.70125/"
                "supinfo/ajb270125-sup-0001-Appendix-S1-Flower-traits1.csv")
ZENODO_API="https://zenodo.org/api/records/17157828"
ZENODO_BASE="https://zenodo.org/records/17157828/files/"
MAX_MEMBER=2_000_000
MAX_ARCHIVE=80_000_000

def parse_author(raw):
    for enc in ("utf-8-sig","cp1252"):
        try:
            s=raw.decode(enc);break
        except UnicodeDecodeError:
            pass
    else:
        raise ValueError("original morphology encoding unresolved")
    dialect=csv.Sniffer().sniff(s[:8192],delimiters=",;\t")
    rows=list(csv.reader(io.StringIO(s),dialect))
    header=[str(x).strip() for x in rows[3]]
    required=["Species","Genus","Family","Tube_length","Floral_shape_class","Symmetry","Orientation"]
    if any(header.count(k)!=1 for k in required):
        raise ValueError("original morphology header changed")
    idx=[header.index(k) for k in required]
    items=[]
    def cat(x):
        v=str(x).strip().casefold()
        return None if v in {"","na","n/a","nan","none","unknown","?","-"} else v
    for row in rows[4:]:
        if max(idx)>=len(row):continue
        sp,ge,fa,tube,shape,sy,_=[row[j] for j in idx]
        name=key(sp.replace("_"," "))
        gen=cat(ge);fam=cat(fa)
        if name is None or name.split()[0]!=gen or fam is None:continue
        try:v=float(tube)
        except ValueError:v=math.nan
        if not math.isfinite(v) or v<0:v=math.nan
        items.append([name,gen,fam,v,cat(shape),sym(sy)])
    d=pd.DataFrame(items,columns=["species","genus","family","tube","shape","symmetry"])
    if d.empty:raise ValueError("no valid source plant rows")
    def unique(x):
        vals=set(x.dropna())
        return next(iter(vals)) if len(vals)==1 else None
    t=d.groupby("species",sort=True).agg(genus=("genus",unique),family=("family",unique),tube=("tube","mean"),shape=("shape",unique),symmetry=("symmetry",unique))
    complete=t.dropna(subset=["genus","family","tube","shape","symmetry"])
    values={name:[math.log1p(float(r.tube)),r["shape"],r.symmetry] for name,r in complete.iterrows()}
    out={"encoding":enc,"delimiter":dialect.delimiter,"source_rows":len(rows)-4,
         "valid_taxonomic_rows":len(d),"valid_taxonomic_species":int(d.species.nunique()),
         "complete_tube_shape_symmetry":len(values),"shape_levels":dict(Counter(complete["shape"])),
         "symmetry_levels":dict(Counter(complete.symmetry))}
    return values,out

def read_bounded(url,limit):
    req=urllib.request.Request(url,headers={"User-Agent":"FD external source verification"})
    with urllib.request.urlopen(req,timeout=90) as response:
        raw=response.read(limit+1)
    if len(raw)>limit:raise ValueError("response exceeds source size bound")
    return raw


def verify_author_member(raw,expected=SHA):
    if not 0<len(raw)<=MAX_MEMBER or hashlib.sha256(raw).hexdigest()!=expected:
        raise ValueError("author morphology member SHA/size mismatch")
    return raw


def extract_author_member(archive,expected=SHA):
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        matches=[x for x in z.infolist() if Path(x.filename).name.casefold()==MEMBER.casefold()]
        if len(matches)!=1 or matches[0].file_size>MAX_MEMBER:
            raise ValueError("exact bounded author morphology member not found")
        return verify_author_member(z.read(matches[0]),expected)


def pmc_candidates(fetcher):
    listing=ET.fromstring(fetcher(PMC_LIST,2_000_000))
    keys=[n.text or "" for n in listing.findall(".//{*}Key")]
    # Only the exact supplementary member within this article's version
    # prefixes: never follow arbitrary URLs or other articles.
    return [PMC_BUCKET+quote(k,safe="/") for k in keys
            if k.startswith("PMC12640470.") and Path(k).name==MEMBER][:8]


def zenodo_candidates(fetcher):
    record=json.loads(fetcher(ZENODO_API,2_000_000))
    if int(record["id"])!=17157828:raise ValueError("Zenodo record ID mismatch")
    candidates=[]
    for f in record.get("files",[]):
        k=f.get("key","")
        if (k and Path(k).name==k and k.lower().endswith(".csv") and
                0<int(f.get("size",0))<=MAX_MEMBER):
            if "flower" in k.casefold() or "trait" in k.casefold():
                candidates.append(ZENODO_BASE+quote(k,safe="")+"?download=1")
    return candidates[:8]


def retrieve_author_member(fetcher=read_bounded,expected=SHA):
    """Try independent official routes; every accepted byte is hash-pinned."""
    attempted=set();errors=[]
    def attempt(url,kind):
        if url in attempted:return None
        attempted.add(url)
        try:
            if kind=="zip":
                raw=extract_author_member(fetcher(url,MAX_ARCHIVE),expected)
            else:
                raw=verify_author_member(fetcher(url,MAX_MEMBER),expected)
            emit("FD_ARCHITECTURE_SOURCE_ROUTE",{"url":url,"status":"verified","kind":kind})
            return raw,{"retrieval_url":url,"retrieval_method":kind,"cache_reused":False}
        except (OSError,ValueError,zipfile.BadZipFile) as exc:
            errors.append(f"{url}: {type(exc).__name__}: {exc}"[:350])
            emit("FD_ARCHITECTURE_SOURCE_ROUTE",{"url":url,"status":"rejected",
                                                "error":f"{type(exc).__name__}: {exc}"[:250]})
            return None
    # Prior successful source plus new independent direct PMC S3 object.
    for url,kind in ((URL,"zip"),(PMC_FILE,"direct_csv")):
        result=attempt(url,kind)
        if result is not None:return result
    # Discover any alternate article version, accepting only the same member.
    for discover in (pmc_candidates,):
        try:urls=discover(fetcher)
        except (OSError,ValueError,ET.ParseError,KeyError,TypeError) as exc:
            errors.append(f"PMC listing: {exc}"[:250])
            emit("FD_ARCHITECTURE_SOURCE_DISCOVERY",{"route":"PMC listing","error":str(exc)[:250]})
            urls=[]
        for url in urls:
            result=attempt(url,"direct_csv")
            if result is not None:return result
    result=attempt(PUBLISHER_FILE,"direct_csv")
    if result is not None:return result
    # Authors deposit the same study on Zenodo. The deposit is a candidate
    # route, not a substitute data source: pin verification is still mandatory.
    try:urls=zenodo_candidates(fetcher)
    except (OSError,ValueError,KeyError,TypeError) as exc:
        errors.append(f"Zenodo listing: {exc}"[:250])
        emit("FD_ARCHITECTURE_SOURCE_DISCOVERY",{"route":"Zenodo listing","error":str(exc)[:250]})
        urls=[]
    for url in urls:
        result=attempt(url,"direct_csv")
        if result is not None:return result
    raise RuntimeError("No approved route returned the pinned original author member: "+"; ".join(errors)[:1400])


def cached_author_member(cache_path=None,fetcher=read_bounded,expected=SHA):
    if cache_path is not None and cache_path.exists():
        if cache_path.stat().st_size>MAX_MEMBER:
            raise ValueError("cached author morphology exceeds bound")
        raw=verify_author_member(cache_path.read_bytes(),expected)
        return raw,{"retrieval_url":None,"retrieval_method":"sha256_verified_cache","cache_reused":True}
    raw,route=retrieve_author_member(fetcher,expected)
    if cache_path is not None:
        cache_path.parent.mkdir(parents=True,exist_ok=True)
        # Do not publish unverified bytes. Atomic local write before cache/save.
        with tempfile.NamedTemporaryFile(dir=cache_path.parent,delete=False) as f:
            tmp=Path(f.name);f.write(raw)
        try:tmp.replace(cache_path)
        finally:tmp.unlink(missing_ok=True)
    return raw,route


def author_source(work,cache_path=None):
    raw,route=cached_author_member(cache_path)
    v,q=parse_author(raw)
    if len(v)!=1872:raise ValueError("pinned original author 1872-species complete panel did not replay: "+str(len(v)))
    q.update(url=URL,article_doi="10.1002/ajb2.70125",member=MEMBER,sha256=SHA,bytes=len(raw),**route)
    emit("FD_ARCHITECTURE_SOURCE",q)
    return rank_table(v,[False,True,True]),q

def source_path(path):
    if path.exists():
        if digest(path)!=GLOBI_SHA:raise ValueError("cached GloBI SHA mismatch")
        return {"url":GLOBI_URL,"bytes":path.stat().st_size,"sha256":GLOBI_SHA}
    return fetch(GLOBI_URL,path,700_000_000,sha=GLOBI_SHA)

def relabel(result,author):
    # Core supplies the same three-axis categorical/continuous distance.
    # Correct the second-axis diagnostic label before any result is emitted.
    result["plant_axes"]=["tube","shape","symmetry"] if author else ["tube","hue"]
    if author and "observed" in result:
        obs=result["observed"]["bee_focal_plant_traits"]
        assert "hue" in obs and "shape" not in obs
        obs["shape"]=obs.pop("hue")
    return result

def main(a):
    report={"status":"started","scope":"Independent complete three-axis plant architecture source; same original GloBI and EuPollTrait bee morphology as parent, separate complete carrier panel, no threshold changes.","panels":[]}
    save(a.out,report)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td)
            pt,pr=author_source(work)
            nhm,_,nr=load_plants(work/"nhm.csv")
            bt,family,tax,br=load_bees()
            report["sources"]={"plant_architecture":pr,"nhm":nr,"bee":br}
            gr=source_path(a.globi if a.globi else work/"globi.csv")
            report["sources"]["globi"]=gr
            emit("FD_ARCHITECTURE_GLOBI_SOURCE",gr)
            d,flow=read_globi(a.globi if a.globi else work/"globi.csv",pt,bt,family)
            report["flow"]=flow;save(a.out,report)
            common=set(pt)&set(nhm)
            common_d=d.loc[d.plant.isin(common)]
            ap={s:pt[s] for s in common};nhmp={s:nhm[s] for s in common}
            report["common_source_panel"]={"plant_source_species":len(common),"linked_plant_species":int(common_d.plant.nunique()),"linked_bee_species":int(common_d.bee.nunique()),"provenance_rows":len(common_d)}
            def panel(data,p,scale,grain,label,author=True,phy=None):
                q=run_panel(data,p,bt,[False,True,True] if author else [False,True],scale,grain,1,label,phy=phy)
                q=relabel(q,author)
                report["panels"].append(q);emit("FD_ARCHITECTURE_PANEL",q);save(a.out,report)
                return q
            for scale in (500000,1000000):
                for grain in ("pooled","source_cell"):
                    panel(d,pt,scale,grain,f"architecture_all_{scale//1000}_{grain}")
                    q=panel(common_d,ap,scale,grain,f"matched_architecture_{scale//1000}_{grain}")
                    z=panel(common_d,nhmp,scale,grain,f"matched_nhm_{scale//1000}_{grain}",author=False)
                    for k in ("complete_carrier_edges","eligible_graphs","flow","support","gate"):
                        assert q.get(k)==z.get(k),"matched panel support differs: "+k
            # Do not silently drop missing tree source. Restrict jointly on both sides.
            pm,pdist,prec=plant_tree(work)
            bm,bdist,brec=bee_tree(tax,sorted(set(d.bee)),work)
            bp={s:v for s,v in pt.items() if s in pm}
            bt={s:v for s,v in bt.items() if s in bm}
            both=d.loc[d.plant.isin(bp)&d.bee.isin(bt)]
            report["trees"]={"plant":prec,"bee":brec,"plant_species":int(both.plant.nunique()),"bee_species":int(both.bee.nunique()),"provenance_rows":len(both)}
            save(a.out,report)
            for scale in (500000,1000000):
                for grain in ("pooled","source_cell"):
                    panel(both,bp,scale,grain,f"two_tree_architecture_{scale//1000}_{grain}",phy=(lambda names:distance_matrix(names,pdist),lambda names:distance_matrix(names,bdist)))
            report["status"]="completed";save(a.out,report);emit("FD_ARCHITECTURE_COMPLETE",{"panels":len(report["panels"])})
    except Exception as exc:
        report["status"]="incomplete";report["error"]=type(exc).__name__+": "+str(exc)[:600]
        save(a.out,report);raise

def self_test():
    raw=("meta,,,,,,\ncaption,,,,,,\nunits,,,,,,\nSpecies,Genus,Family,Tube_length,Floral_shape_class,Symmetry,Orientation\n"
         "Planta alpha,Planta,Familia,2,tube,bilateral,upright\n"
         "Planta alpha,Planta,Familia,4,tube,bilateral,upright\n"
         "Planta beta,Planta,Familia,0,bowl,radial,upright\n"
         "Planta gamma,Planta,Familia,1,bowl,radial,upright\n"
         "Planta gamma,Planta,Familia,1,tube,radial,upright\n").encode()
    v,q=parse_author(raw)
    assert set(v)=={"planta alpha","planta beta"} and v["planta alpha"]==[math.log1p(3),"tube","bilateral"]
    assert q["complete_tube_shape_symmetry"]==2
    x=relabel({"observed":{"bee_focal_plant_traits":{"hue":1}}},True)
    assert x["observed"]["bee_focal_plant_traits"]=={"shape":1}
    expected=hashlib.sha256(raw).hexdigest()
    archive=io.BytesIO()
    with zipfile.ZipFile(archive,"w") as z:z.writestr(MEMBER,raw)
    assert extract_author_member(archive.getvalue(),expected)==raw
    for wrong in (b"not the original",b""):
        try:verify_author_member(wrong,expected)
        except ValueError:pass
        else:raise AssertionError("wrong member accepted")
    calls=[]
    def fake(url,limit):
        calls.append(url)
        if url==URL:raise OSError("simulated HTTP 500")
        if url==PMC_FILE:return b"wrong hash"
        if url==PMC_LIST:
            return ("<ListBucketResult><Contents><Key>PMC12640470.2/"+MEMBER+
                    "</Key></Contents><Contents><Key>PMC999.1/"+MEMBER+
                    "</Key></Contents></ListBucketResult>").encode()
        if url==PMC_BUCKET+"PMC12640470.2/"+MEMBER:return raw
        raise AssertionError("unexpected fixture URL "+url)
    with tempfile.TemporaryDirectory() as td:
        cache=Path(td)/"member.csv"
        with redirect_stdout(io.StringIO()):
            got,route=cached_author_member(cache,fake,expected)
        assert got==raw and route["retrieval_url"]==PMC_BUCKET+"PMC12640470.2/"+MEMBER
        assert calls==[URL,PMC_FILE,PMC_LIST,PMC_BUCKET+"PMC12640470.2/"+MEMBER]
        calls.clear()
        got,route=cached_author_member(cache,fake,expected)
        assert got==raw and route["cache_reused"] and not calls
        cache.write_bytes(b"tampered")
        try:cached_author_member(cache,fake,expected)
        except ValueError:pass
        else:raise AssertionError("corrupt cache accepted")
        assert not calls
    def unavailable(url,limit):
        raise OSError("fixture source unavailable")
    with redirect_stdout(io.StringIO()):
        try:retrieve_author_member(unavailable,expected)
        except RuntimeError as exc:assert "No approved route" in str(exc)
        else:raise AssertionError("all-source failure silently accepted")
    def zenodo_fixture(url,limit):
        if url==ZENODO_API:
            return json.dumps({"id":17157828,"files":[{"key":"Flower traits.csv","size":len(raw)}]}).encode()
        if url==ZENODO_BASE+"Flower%20traits.csv?download=1":return raw
        raise OSError("fixture source unavailable")
    with redirect_stdout(io.StringIO()):
        got,route=retrieve_author_member(zenodo_fixture,expected)
    assert got==raw and route["retrieval_url"]==ZENODO_BASE+"Flower%20traits.csv?download=1"
    print("FD_ARCHITECTURE_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_flower_architecture.json"));a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
