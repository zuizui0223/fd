#!/usr/bin/env python3
"""Measured-source tube geometry and nectar sugar composition resource niches.
Separate from failed NHM petal-width support; no threshold or carrier rescue.
"""
import argparse,collections,hashlib,io,json,re,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_floral_resource_niche_alignment import (
    ROOT,BASE,SOURCES,download,scope,components,prepare_network,roster,
    common_frame,select,quartet,mean,EPS)
import external_floral_resource_niche_alignment as geom
from external_resource_reward_intake import API,SPECS,get,sha,binomial
PREV=ROOT/"results/20261203_regional_lineage_shock/resource_reward_intake_verified_job_log.json"
PARENT=ROOT/"results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
COLS=("joint_same","joint_swapped","joint_gain","tube_gain","sugar_composition_gain",
      "product_marginals_gain","joint_minus_product_gain")
LIU=SPECS["Liu2024"]

def get_members(spec,old):
    # Archive packaging can vary; identical selected member bytes required.
    b=get(API+spec["pmc"]+"/supplementaryFiles",30000000)
    out={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        for f in spec["files"]:
            ff=[p for p in z.infolist() if Path(p.filename).name==f and not p.is_dir()]
            assert len(ff)==1 and ff[0].file_size<=15000000
            v=z.read(ff[0]);p=old["members"][f]
            assert len(v)==p["bytes"] and sha(v)==p["sha256"],"supplement member changed"
            out[f]=v
    return out,{"archive_sha256":sha(b),"bytes":len(b),
        "members":{f:{"sha256":sha(v),"bytes":len(v)} for f,v in out.items()}}

def numeric(v):
    if pd.isna(v):return None
    if isinstance(v,(bool,np.bool_)):return None
    try:x=float(v)
    except (ValueError,TypeError):return None
    return x if np.isfinite(x) else None

def tables(raw):
    w=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
    a=w.parse("nectar",dtype=object);b=w.parse("corolla_tube_length",dtype=object)
    assert list(a)==["species","sucrose(%)","fructose(%)","glucose(%)"]
    assert list(b)==["species","corolla_tube_length(mm)"]
    sugar={};tube={};f=collections.Counter()
    for row in a.itertuples(index=False,name=None):
        s=binomial(row[0])
        if not s:f["sugar_unresolved_name"]+=1;continue
        assert s not in sugar
        v=[numeric(x) for x in row[1:]]
        if any(x is None or x<0 or x>100 for x in v):
            f["sugar_missing_or_invalid"]+=1;continue
        total=sum(v)
        if abs(total-100)>1.0:
            f["sugar_sum_outside_rounding_tolerance"]+=1;continue
        sugar[s]=np.asarray(v)/total
    for row in b.itertuples(index=False,name=None):
        s=binomial(row[0])
        if not s:f["tube_unresolved_name"]+=1;continue
        assert s not in tube
        v=numeric(row[1])
        # Explicit measured zero is a legitimate shallow resource; blanks
        # or text-coded absent/unknown values are never assigned zero.
        if v is None or v<0:f["tube_missing_or_invalid"]+=1;continue
        tube[s]=np.log1p(v);f["tube_zero"]+=int(v==0)
    return sugar,tube,dict(f)

def source_traits(sugar,tube):
    ns=sorted(sugar.keys()&tube.keys())
    audit={"valid_sugar_species":len(sugar),"valid_tube_species":len(tube),"joint_species":len(ns),
           "published_own_nectar_species":89,"published_measured_tube_species":388}
    if len(ns)<2:return {},audit|{"status":"no_joint_scale"}
    x=np.array([tube[s] for s in ns]);p=np.array([sugar[s] for s in ns])
    H=np.sqrt(p);sd=x.std()
    # A single resource-composition block, not three independent sugars:
    # source-wide RMS pairwise Hellinger distance (sqrt(p) distance).
    hs=np.sqrt(2*np.mean(((H-H.mean(0))**2).sum(1)))
    if min(sd,hs)<=EPS:return {},audit|{"status":"no_joint_scale"}
    z=np.column_stack([(x-x.mean())/sd,H/hs])
    audit.update(status="valid",tube_log1p_mean=float(x.mean()),tube_log1p_sd=float(sd),
                 sugar_composition_rms_distance=float(hs),tube_sucrose_correlation=float(np.corrcoef(x,p[:,0])[0,1]))
    return dict(zip(ns,z)),audit

def kernels(x):
    x=np.asarray(x,float).reshape(-1,4)
    diff=x[:,None,:]-x[None,:,:]
    t=np.exp(-.5*diff[:,:,0]**2)
    s=np.exp(-.5*(diff[:,:,1:]**2).sum(2))
    return t*s,t,s

def header_key_audit(data,plants):
    """Only candidate header/key representations; no trait semantics inferred."""
    out={"rows":int(len(data)),"columns":int(data.shape[1]),"early_header_labels":[],"candidate_keys":[]}
    # Titles and actual field labels may be separated by blank lines.
    # Only short header-like terms are printed, no species or values.
    pattern=re.compile(r"species|genus|taxon|family|plant name|scientific|source|reference|length|symmetr|nectar|sugar|pollen|flower|unit|\bmg\b|\bmm\b|\bday\b",re.I)
    for i in range(min(12,len(data))):
        labels={str(j):str(v)[:200] for j,v in enumerate(data.iloc[i]) if isinstance(v,str) and pattern.search(v) and not binomial(v) and not re.search(r"https?://",v)}
        if labels:out["early_header_labels"].append({"row":i,"labels":labels})
    for j in range(data.shape[1]):
        col=data.iloc[:,j]
        forms={"space":[binomial(v) for v in col],
               "underscore":[binomial(str(v).replace("_"," ")) if pd.notna(v) and "_" in str(v) else None for v in col]}
        for kind,ns in forms.items():
            ss={s for s in ns if s}
            if len(ss)>=5:out["candidate_keys"].append({"columns":[j],"form":kind,"unique_names":len(ss),"network_overlap":len(ss&plants)})
    # Separate genus/epithet columns, requiring two single-word tokens.
    for j,k in itertools.permutations(range(data.shape[1]),2):
        ns=[]
        for a,b in zip(data.iloc[:,j],data.iloc[:,k]):
            if isinstance(a,str) and isinstance(b,str) and re.fullmatch(r"[A-Z][a-z-]+",a.strip()) and re.fullmatch(r"[a-z][a-z-]+",b.strip()):
                ns.append(binomial(a.strip()+" "+b.strip()))
        ss={s for s in ns if s}
        if len(ss)>=5 and len(ss&plants)>=1:out["candidate_keys"].append({"columns":[j,k],"form":"separate_genus_epithet","unique_names":len(ss),"network_overlap":len(ss&plants)})
    return out

def audit_kb(members,plants):
    out={}
    for f,b in members.items():
        if f.endswith(".csv"):
            try:x=b.decode("utf-8-sig")
            except UnicodeDecodeError:x=b.decode("cp1252")
            # Original generic schema reader used sniffed delimiter.
            d=pd.read_csv(io.StringIO(x),header=None,sep=None,engine="python",dtype=object)
            out[f]={"csv":header_key_audit(d,plants)}
        else:
            w=pd.ExcelFile(io.BytesIO(b),engine="openpyxl")
            out[f]={s:header_key_audit(w.parse(s,header=None,dtype=object),plants) for s in w.sheet_names}
    return out

def self_test():
    p={"a":np.array([1.,0.,0.]),"b":np.array([0.,.5,.5]),"c":np.array([.2,.4,.4])}
    t={"a":0.,"b":np.log1p(2),"c":np.log1p(5)}
    z,a=source_traits(p,t);assert a["joint_species"]==3
    K=kernels(np.array([z[s] for s in sorted(z)]))
    assert all(np.allclose(np.diag(k),1.) and np.allclose(k,k.T) for k in K)
    assert np.allclose(K[0],K[1]*K[2])
    assert numeric("NA") is None and numeric(0)==0
    print("FD_FLORAL_REWARD_NICHE_SELF_TEST_PASS",flush=True)

import itertools
def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PREV.read_text())["result"];parent=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==old["network_pins"]==parent["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys);sites,_,flow=roster(net,mp)
    assert flow==parent["flow"]
    plants=set().union(*(s["plants"] for s in sites));assert len(plants)==old["eligible_web_resource_labels"]
    liu,lp=get_members(LIU,old["source_results"]["Liu2024"])
    sugar,tube,q=tables(liu[LIU["files"][0]]);traits,ta=source_traits(sugar,tube)
    ta.update(valid_sugar_overlap=len(plants&sugar.keys()),valid_tube_overlap=len(plants&tube.keys()),
              valid_joint_overlap=len(plants&traits.keys()),value_audit=q)
    filtered,cf=common_frame(sites,traits)
    print("FD_FLORAL_REWARD_NICHE_SOURCE_SUPPORT",json.dumps({"traits":ta,"frame":cf},allow_nan=False),flush=True)
    selected,sf=select(filtered)
    ns=sorted({p for s in filtered for ps in s["resource"].values() for p in ps})
    idx={p:i for i,p in enumerate(ns)};K=kernels([traits[p] for p in ns])
    out={"network_pins":pins,"parent_flow":flow,"liu_source_pins":lp,"trait_audit":ta,
         "carrier_flow":cf,"quartet_selection":sf,"panels":{},
         "scope":"Same-bee vs exchanged-bee alignment of recorded plant sugar-composition and tube proxies, not nectar quantity, consumed reward, intrinsic preference or pollination."}
    priorcols=geom.COLS
    try:
        geom.COLS=COLS
        for mode,g in (("species_disjoint",False),("genus_disjoint",True)):
            rows,fl=geom.cells(filtered,selected,idx,K,g)
            out["panels"][mode]={"flow":fl}
            for label,exc in (("validation",set()),("strict",disc)):
                ss=[r for r in rows if not set(r["groups"])&exc]
                out["panels"][mode][label]={str(k):geom.summarize(ss,k) for k in (False,True)}
    finally:geom.COLS=priorcols
    try:
        kb,kp=get_members(SPECS["KeasarBodner2025"],old["source_results"]["KeasarBodner2025"])
        out["KB_schema_audit"]={"status":"candidate_headers_only","pins":kp,"tables":audit_kb(kb,plants)}
    except Exception as e:out["KB_schema_audit"]={"status":"source_or_schema_unresolved","error_type":type(e).__name__,"detail":str(e)[:250]}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_FLORAL_REWARD_NICHE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
