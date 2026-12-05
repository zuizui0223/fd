#!/usr/bin/env python3
"""Stage124: decompose pollen production into grain count and mean grain mass.
The ratio of compiled mass to count is NOT a direct grain-size measurement.
Source-row matching is distinguished from matching by study/site/year.
No different-species subtraction, inferred pollen density, or geographic holdout.
"""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import kendalltau
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage123"))
from reward_study_site_transfer import read_sources,usable,FIL_SHA,MIN_N,MIN_G

TARGETS=("pollen","pollen_mass")
def valid(d,k):
    return d[k].notna()&np.isfinite(d[k])&d[k].gt(0)
def matched(d,a,b,scope):
    """One row per source/species or source/site/species; preserve evidence grade.
    For same-row scope, first require both positive numbers in the original row.
    Otherwise match separately reported quantities only by exact site/year keys.
    Log-medians aggregate repeated source values; identity is constructed AFTER
    aggregation, not a measurement of mean particle mass.
    """
    d=d[d.single_source&d.tube.notna()].copy()
    keys=["source","species"]
    if scope in ("same_row_site","exact_site_separate_rows"):
        d=d[d.site_ok].copy()
        keys=["source","site_key","species"]
    if scope in ("same_row","same_row_site"):
        d=d[valid(d,a)&valid(d,b)].copy()
    elif scope!="exact_site_separate_rows":raise ValueError("invalid source scope")
    d=d[valid(d,a)|valid(d,b)].copy()
    for k in (a,b):
        d[k]=np.log10(d[k].where(valid(d,k)))
    q=d.groupby(keys,dropna=False,sort=True).agg(**{a:(a,"median"),b:(b,"median"),"tube":("tube","first"),"genus":("genus","first"),"family":("family","first"),"rows":("species","size")}).reset_index()
    q=q.dropna(subset=[a,b])
    return q
def tau(x,y):
    t=kendalltau(x,y).statistic
    return float(t) if np.isfinite(t) else None
def slope(x,y):
    x=np.asarray(x,float);y=np.asarray(y,float)
    x=x-x.mean()
    return float(x@y/(x@x)) if x@x>1e-12 else None
def slope_components(q,a,b):
    q=q.copy()
    q["difference"]=q[b]-q[a]
    # source tube uses ln(1+reported tube length), outcomes log10.
    out={k:slope(q.tube,q[k]) for k in (a,b,"difference")}
    if all(v is not None for v in out.values()):
        if not np.isclose(out[b],out[a]+out["difference"],atol=1e-11,rtol=0):
            raise ValueError("common-outcome additive identity failed")
    return out
def diagnose(q,a,b,scope):
    keys=["source","site_key"] if "site_key" in q else ["source"]
    res=[]
    for key,g in q.groupby(keys if len(keys)>1 else keys[0],sort=True):
        if len(g)<MIN_N or g.genus.nunique()<MIN_G:continue
        slopes=slope_components(g,a,b)
        if any(v is None for v in slopes.values()):continue
        res.append({"source":key if isinstance(key,str) else key[0],"n":len(g),"genera":int(g.genus.nunique()),"slopes":slopes,"tau":{k:tau(g.tube,g[k]) for k in (a,b)}})
    out={"scope":scope,"paired_species":int(q.species.nunique()),"paired_source_species_or_site_species_rows":len(q),"paired_sources":int(q.source.nunique()),"eligible_groups":len(res),"eligible_source_labels":len({r["source"] for r in res}),"groups":res}
    if res:
        for k in (a,b,"difference"):
            by_source=pd.DataFrame({"source":[r["source"] for r in res],"coef":[r["slopes"][k] for r in res]}).groupby("source").coef.mean()
            out[k+"_source_equal_slope"]={"median":float(by_source.median()),"positive_sources":int((by_source>0).sum()),"negative_sources":int((by_source<0).sum()),"range":[float(by_source.min()),float(by_source.max())]}
    return out
def run(path,author):
    raw,z,old,raw_old,audit=read_sources(path,author)
    result={}
    # Additional pairings test equal target definitions on the same taxa.
    # Do not interpret total sugar/daily sugar ratio as measured longevity.
    for a,b,label in [("pollen","pollen_mass","grain_count_mass"),("nectar","pollen_mass","daily_sugar_pollen_mass"),("nectar","sugar_total","daily_total_sugar")]:
        result[label]={}
        for scope in ("same_row","same_row_site","exact_site_separate_rows"):
            q=matched(z,a,b,scope)
            result[label][scope]=diagnose(q,a,b,scope)
    # Source exact positive mass panels used in Stage123, and only their
    # own taxonomic composition; source-level numbers not independent trials.
    mass=usable(z,"pollen_mass");mass=mass[mass.single_source]
    mass=mass.assign(logmass=np.log10(mass.pollen_mass)).groupby(["source","species"],sort=True).agg(logmass=("logmass","median"),tube=("tube","first"),genus=("genus","first"),family=("family","first")).reset_index()
    massres=[]
    for s,q in mass.groupby("source",sort=True):
        if len(q)<MIN_N or q.genus.nunique()<MIN_G:continue
        whole=tau(q.tube,q.logmass)
        deletions=[tau(q.loc[q.genus.ne(g),"tube"],q.loc[q.genus.ne(g),"logmass"]) for g in q.genus.unique()]
        deletions=[v for v in deletions if v is not None]
        massres.append({"source":s,"n":len(q),"genera":int(q.genus.nunique()),"families":int(q.family.nunique()),"tau":whole,"genus_deletion_negative":sum(v<0 for v in deletions),"genus_deletion_n":len(deletions),"genus_deletion_range":[min(deletions),max(deletions)] if deletions else None})
    if len(massres)!=3 or not all(r["tau"]<0 for r in massres):raise ValueError("Stage123 pollen mass source scope drift")
    return {"source_sha256":FIL_SHA,"paired_contrasts":result,"pollen_mass_stage123_replay":massres,"ratio_is_not_direct_grain_mass_measurement":True,"site_label_not_verified_coflowering":True,"no_geographic_holdout_outcomes":True}
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("source","author","out"):p.add_argument("--"+k,required=True,type=Path)
    a=p.parse_args();r=run(a.source,a.author);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+"\n");print("STAGE124_PAIRED_REWARD_COMPONENTS",json.dumps(r,sort_keys=True,allow_nan=False))
