#!/usr/bin/env python3
"""Separate pinned floral architecture sensitivity on the unchanged FD exchange estimand."""
import argparse
import csv
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import tempfile
import time
import urllib.request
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

def author_source(work):
    # The member hash is the immutable identity, not the changing outer archive.
    error=None
    for attempt in range(3):
        try:
            r=urllib.request.Request(URL,headers={"User-Agent":"FD external source verification"})
            path=work/"author-morphology.zip"
            n=0
            with urllib.request.urlopen(r,timeout=120) as src,path.open("wb") as dst:
                while True:
                    b=src.read(1024*1024)
                    if not b:break
                    n+=len(b)
                    if n>80_000_000:raise ValueError("author supplement archive exceeds bound")
                    dst.write(b)
            with zipfile.ZipFile(path) as z:
                members=[x for x in z.namelist() if Path(x).name.casefold()==MEMBER.casefold()]
                if len(members)!=1:raise ValueError("exact author morphology member not found")
                raw=z.read(members[0])
            if hashlib.sha256(raw).hexdigest()!=SHA:raise ValueError("author morphology member SHA drift")
            break
        except (OSError,zipfile.BadZipFile) as e:
            error=e
            emit("FD_ARCHITECTURE_SOURCE_ATTEMPT",{"attempt":attempt+1,"error":str(e)[:250]})
            if attempt==2:raise
            time.sleep(3*(attempt+1))
    v,q=parse_author(raw)
    if len(v)!=1872:raise ValueError("pinned original author 1872-species complete panel did not replay: "+str(len(v)))
    q.update(url=URL,article_doi="10.1002/ajb2.70125",member=MEMBER,sha256=SHA,bytes=len(raw))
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
    print("FD_ARCHITECTURE_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_flower_architecture.json"));a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
