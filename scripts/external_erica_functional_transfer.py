#!/usr/bin/env python3
"""FD external Erica case: morphology and vision predict held-out field marks?"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
from urllib.request import Request, urlopen
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
WORKBOOK="Data_Is_bee-avoidance_driven_by_nectar_robbing__Data_Dryad_20Jan2026.xlsx"
DOI="10.5061/dryad.6djh9w1gz"
VERSION="421991"
PINS={WORKBOOK:"08fbd44ad4826ecf9b8caadee8fde992299bc6575089cbe14e95a9b92ee976c9","Erica.population.spectra.1.csv":"60da3ef8c2fa64eea9282d069c954c1c2a7b1a7e6efad4db35a36cf9cd08b83a","README.md":"08f7e8ff9c95f012739ffcd5d714e6a1a82fa5f3d9f4c220d3cf2b9cf8b62462"}
KEY=["site","population","species"]
OUT=["pollination_mark_rate","robbing_mark_rate"]
FEAT=["log_length","bee_contrast","bird_contrast"]
def get(url):
    with urlopen(Request(url,headers={"User-Agent":"FD public source audit"}),timeout=90) as f:b=f.read(10000001)
    assert 0<len(b)<=10000000
    return b
def sha(b):return hashlib.sha256(b).hexdigest()
def source():
    prev=json.loads((ROOT/"results/20261205_ag_migration/erica_schema_from_verified_job_log.json").read_text())["result"]
    assert prev["doi"]==DOI and prev["version_id"]==VERSION and {k:v["sha256"] for k,v in prev["file_pins"].items()}==PINS
    url="https://datadryad.org/api/v2/versions/"+VERSION
    fm=json.loads(get(url+"/files"))
    assert not fm.get("_links",{}).get("next")
    listed={Path(x["path"]).name:x for x in fm["_embedded"]["stash:files"]}
    assert set(listed)==set(PINS)
    for k,h in PINS.items():
        assert listed[k]["digestType"].lower().replace("-","")=="sha256" and listed[k]["digest"].lower()==h
    raw=get(url+"/download");files={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        for k,h in PINS.items():
            m=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==k]
            assert len(m)==1 and m[0].file_size<=2000000
            b=z.read(m[0]);assert sha(b)==h and len(b)==int(listed[k]["size"])
            files[k]=b
    return files[WORKBOOK],{"doi":DOI,"version":VERSION,"member_sha256":PINS,"archive_sha256":sha(raw)}
def norm(x):return "" if pd.isna(x) else " ".join(str(x).strip().casefold().split())
def num(x):return pd.to_numeric(x,errors="coerce").replace([np.inf,-np.inf],np.nan)
def keys(d):
    for k in KEY:d[k]=d[k].map(norm)
    return d
def ks(d):return set(map(tuple,d[KEY].itertuples(index=False,name=None)))
def complete(d):return d[KEY].ne("").all(axis=1)
def prepare(b):
    book=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
    m=keys(book.parse("metrics",dtype=object));f=keys(book.parse("flowers",dtype=object));r=keys(book.parse("pollrob",dtype=object))
    assert (len(m),len(f),len(r))==(108,1516,640)
    for k in ["chromatic.contrast.apis","chromatic.contrast.bird"]:m[k]=num(m[k])
    f["corolla.length"]=num(f["corolla.length"])
    for k in ("poll.sum","rob.sum","total.flower.sum"):r[k]=num(r[k])
    for k in ("date","plotnr","plantnr"):r[k]=r[k].map(norm)
    valid=complete(r)&r[["date","plotnr","plantnr"]].ne("").all(axis=1)&r["total.flower.sum"].gt(0)
    for k in ("poll.sum","rob.sum"):valid &= r[k].ge(0)&r[k].le(r["total.flower.sum"])
    for k in ("poll.sum","rob.sum","total.flower.sum"):valid &= r[k].eq(np.floor(r[k]))
    q=r[valid].copy();du=q.duplicated(KEY+["plotnr","plantnr"],keep=False);q=q[~du].copy()
    q[OUT[0]]=q["poll.sum"]/q["total.flower.sum"];q[OUT[1]]=q["rob.sum"]/q["total.flower.sum"]
    rates=q.groupby(KEY)[OUT].mean().reset_index().merge(q.groupby(KEY).size().rename("plants").reset_index(),on=KEY,validate="1:1")
    vm=complete(m)&~m.duplicated(KEY,keep=False)&m["chromatic.contrast.apis"].ge(0)&m["chromatic.contrast.bird"].ge(0)
    vis=m[vm][KEY+["chromatic.contrast.apis","chromatic.contrast.bird"]].rename(columns={"chromatic.contrast.apis":"bee_contrast","chromatic.contrast.bird":"bird_contrast"})
    lens=f[complete(f)&f["corolla.length"].gt(0)].groupby(KEY)["corolla.length"].mean().rename("length").reset_index()
    d=rates.merge(lens,on=KEY,validate="1:1").merge(vis,on=KEY,validate="1:1")
    d["log_length"]=np.log(d.length)
    a=d[d.plants.between(8,40)].reset_index(drop=True)
    return a,{"source_rows":{"metrics":len(m),"flowers":len(f),"pollrob":len(r)},"valid_survey_rows":int(valid.sum()),"duplicate_plant_key_rows_quarantined":int(du.sum()),"field_populations":len(rates),"field_sites":int(rates.site.nunique()),"field_species":int(rates.species.nunique()),"valid_visual_populations":len(vis),"valid_length_populations":len(lens),"field_visual_exact_overlap":len(ks(rates)&ks(vis)),"field_length_exact_overlap":len(ks(rates)&ks(lens)),"joint_exact_population_overlap":len(d),"admitted_populations":len(a),"admitted_sites":int(a.site.nunique()),"admitted_species":int(a.species.nunique()),"survey_counts_range":[int(a.plants.min()),int(a.plants.max())] if len(a) else None}
def baseline(t):return t.groupby("species")[OUT].mean().mean().to_numpy(float)
def predict(t,a,cols):
    x=t[cols].to_numpy(float);v=a[cols].to_numpy(float);s=x.std(0);ok=s>1e-12
    if not ok.any():return baseline(t),False
    d=np.mean(((x[:,ok]-v[ok])/s[ok])**2,axis=1)
    q=t[["species"]+OUT].copy();q["dist"]=d
    cand=[]
    for _,g in q.groupby("species",sort=True):
        k=g.dist.min();cand.append((float(k),g.loc[np.isclose(g.dist,k,atol=1e-12,rtol=0),OUT].mean().to_numpy(float)))
    cut=sorted(x[0] for x in cand)[2];near=[y for k,y in cand if k<cut-1e-12];tie=[y for k,y in cand if abs(k-cut)<=1e-12]
    assert len(near)<3 and len(tie)>=3-len(near)
    return (sum(near,np.zeros(2))+(3-len(near))*np.mean(tie,axis=0))/3,True
def analyze(d):
    rows=[];skipped=0
    for site,test in d.groupby("site"):
        t=d[d.site.ne(site)&~d.species.isin(test.species)]
        if len(t)<8 or t.site.nunique()<4 or t.species.nunique()<4:skipped+=len(test);continue
        for _,a in test.iterrows():
            p,ok=predict(t,a,["log_length"]);q,k=predict(t,a,FEAT)
            if not(ok and k):skipped+=1;continue
            err=np.stack([(x-a[OUT].to_numpy(float))**2 for x in (baseline(t),p,q)])
            r={"site":site,"species":a.species}
            for j,label in enumerate(("baseline","morph","joint")):
                r[label]=float(err[j].mean());r["poll_"+label]=float(err[j,0]);r["rob_"+label]=float(err[j,1])
            rows.append(r)
    q=pd.DataFrame(rows,columns=["site","species","baseline","morph","joint","poll_baseline","poll_morph","poll_joint","rob_baseline","rob_morph","rob_joint"])
    z={"scored_populations":len(q),"scored_sites":int(q.site.nunique()),"scored_species":int(q.species.nunique()),"unscored_populations":skipped,"gates":{"populations":20,"sites":8,"species":8,"training_populations":8,"training_sites":4,"training_species":4}}
    if len(q)<20 or q.site.nunique()<8 or q.species.nunique()<8:return z|{"status":"insufficient_support"}
    g=q.groupby("site").mean(numeric_only=True);m=g.mean()
    z.update(status="descriptive_heldout_case",site_equal_mse=m.to_dict(),morphology_gain=float(m.baseline-m.morph),added_vision_gain=float(m.morph-m.joint),joint_gain=float(m.baseline-m.joint),sites_positive_morphology=int((g.baseline>g.morph).sum()),sites_positive_added_vision=int((g.morph>g.joint).sum()))
    for label,a,b in [("morphology","baseline","morph"),("added_vision","morph","joint")]:
        x=(g[a]-g[b]);v=[float(x.drop(i).mean()) for i in x.index];z["delete_site_"+label+"_gain_range"]=[min(v),max(v)]
    return z
def self_test():
    d=pd.DataFrame({"site":list("abcd"),"species":list("abcd"),"population":list("abcd"),"log_length":[0.,1.,2.,3.],"bee_contrast":[0.]*4,"bird_contrast":[1.]*4,OUT[0]:[0.,.3,.6,.9],OUT[1]:[.9,.6,.3,0.]})
    a,ok=predict(d,d.iloc[0],["log_length"]);b,ok2=predict(d,d.iloc[0],FEAT)
    assert ok and ok2 and np.allclose(a,[.3,.6]) and np.allclose(a,b)
    assert analyze(d)["status"]=="insufficient_support"
    print("FD_ERICA_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--outdir",type=Path,required=True);a=p.parse_args()
    self_test();b,rec=source();d,audit=prepare(b)
    result={"source":rec,"population_join":audit,"analysis":analyze(d),"scope":"One genus, single regional case. Field marks are not measured seed set, pollen deposition, visitor identity or causality.","heldout":"Site and every species in that site's test set removed from training.","primary":"Training species-equal mean vs nearest three distinct species with log corolla length vs log length and both chromatic contrasts.","no_raw_rows_exported":True,"no_syndrome_labels_used":True}
    a.outdir.mkdir(parents=True,exist_ok=True);(a.outdir/"erica_functional_transfer.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FD_ERICA_TRANSFER_RESULT",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
