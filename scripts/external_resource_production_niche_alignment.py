#!/usr/bin/env python3
"""Published per-flower reward production and tube-length rank niches."""
import argparse,collections,io,json,re
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import rankdata
import external_floral_resource_niche_alignment as geom
from external_floral_reward_niche_alignment import get_members,numeric
from external_resource_reward_intake import SPECS,binomial
from external_floral_resource_niche_alignment import ROOT,BASE,SOURCES,download,scope,components,prepare_network,roster,EPS
PARENT=ROOT/"results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
PREV=ROOT/"results/20261203_regional_lineage_shock/resource_reward_intake_verified_job_log.json"
REC=ROOT/"results/20261203_regional_lineage_shock/floral_reward_niche_alignment_verified_job_log.json"
KB=SPECS["KeasarBodner2025"]
# Explicit row/column identities from verified source headers, not chosen
# from strongest network coverage or outcome.
SPEC={
 "tube":("AJB2-112-e70125-s001.csv","csv",(0,1,2,3),"Tube_length",4646,407,5336,8),
 "nectar":("AJB2-112-e70125-s003.xlsx","Appendix S1",(1,2,3,4),"Nectar (µg/day)",942,285,1294,7),
 "pollen":("AJB2-112-e70125-s002.xlsx","Sheet 1 - AJB-Keasar-D-24-00386",(1,2,3,4),"log No. pollen grains",1490,133,1499,5)}
COLS=("joint_same","joint_swapped","joint_gain","tube_gain","reward_gain","product_marginals_gain","joint_minus_product_gain")

def parse_key(v):
    if not isinstance(v,str) or v.count("_")!=1:return None
    return binomial(v.replace("_"," "))

def table(raw,sheet):
    if sheet=="csv":
        try:t=raw.decode("utf-8-sig")
        except UnicodeDecodeError:t=raw.decode("cp1252")
        return pd.read_csv(io.StringIO(t),header=None,sep=None,engine="python",dtype=object)
    return pd.read_excel(io.BytesIO(raw),sheet_name=sheet,header=None,dtype=object,engine="openpyxl")

def parse(d,role,cols,header):
    i,j,k,l=cols
    assert list(d.iloc[3,[i,j,k,l]])==["Species","Genus","Family",header]
    val=collections.defaultdict(set);families=collections.defaultdict(set);f=collections.Counter();keys=set();bad=set()
    for row in d.iloc[4:].itertuples(index=False,name=None):
        s=parse_key(row[i])
        if not s:f["unresolved_species_label"]+=1;continue
        keys.add(s)
        g=str(row[j]).strip().casefold();fam=str(row[k]).strip().casefold()
        if g!=s.split()[0] or not re.fullmatch(r"[a-z]+aceae",fam):
            bad.add(s);f["invalid_genus_or_family_rows"]+=1;continue
        families[s].add(fam)
        v=numeric(row[l])
        if v is None or (role!="pollen" and v<0):
            f["invalid_or_missing_numeric_rows"]+=1;continue
        val[s].add(v);f["valid_numeric_rows"]+=1
    conflicts={s for s,z in families.items() if len(z)!=1}
    numeric_conflict={s for s,z in val.items() if len(z)!=1}
    excluded=bad|conflicts|numeric_conflict
    t={s:next(iter(z)) for s,z in val.items() if s not in excluded}
    fam={s:next(iter(families[s])) for s in t}
    f.update(candidate_keys=len(keys),invalid_taxonomy_species=len(bad),within_source_family_conflicts=len(conflicts),
             conflicting_numeric_species=len(numeric_conflict),valid_species=len(t),zero_values=sum(v==0 for v in t.values()))
    if t:f["value_range"]=[min(t.values()),max(t.values())]
    return t,fam,keys,dict(f)

def rank_traits(a,b,fa,fb):
    shared=set(a)&set(b);bad={s for s in shared if fa[s]!=fb[s]}
    ns=sorted(shared-bad);audit={"numeric_intersection":len(shared),"cross_source_family_conflicts":len(bad),"joint_species":len(ns)}
    if len(ns)<2:return {},audit|{"status":"no_joint_scale"}
    raw=np.array([[a[s],b[s]] for s in ns],float)
    ranks=np.column_stack([rankdata(raw[:,i],method="average") for i in range(2)])
    sd=ranks.std(0)
    if min(sd)<=EPS:return {},audit|{"status":"no_joint_scale"}
    x=(ranks-ranks.mean(0))/sd
    audit.update(status="valid",rank_axis_correlation=float(np.corrcoef(x.T)[0,1]))
    return dict(zip(ns,x)),audit

def assess(sites,traits,disc):
    ss,flow=geom.common_frame(sites,traits);sel,sf=geom.select(ss)
    ns=sorted({p for s in ss for ps in s["resource"].values() for p in ps})
    ix={p:i for i,p in enumerate(ns)}
    K=geom.kernels(np.array([traits[p] for p in ns],float).reshape(-1,2))
    out={"carrier_flow":flow,"quartet_selection":sf,"panels":{}}
    old=geom.COLS
    try:
        geom.COLS=COLS
        for label,g in (("species_disjoint",False),("genus_disjoint",True)):
            rows,fl=geom.cells(ss,sel,ix,K,g)
            out["panels"][label]={"flow":fl}
            for k,exc in (("validation",set()),("strict",disc)):
                rr=[r for r in rows if not set(r["groups"])&exc]
                out["panels"][label][k]={str(v):geom.summarize(rr,v) for v in (False,True)}
    finally:geom.COLS=old
    return out

def self_test():
    d=pd.DataFrame([[None]*4]*3+[["Species","Genus","Family","Tube_length"],
        ["Rosa_canina","Rosa","Rosaceae",0],
        ["Rosa_rubiginosa","Rosa","Rosaceae",1],
        ["Rosa_rubiginosa","Rosa","Rosaceae",2],
        ["Salvia_pratensis","Other","Lamiaceae",3],
        ["Viola_odorata","Viola","Violaceae",5],
        ["Viola_odorata","Viola","Violaceae",5]])
    t,f,k,a=parse(d,"tube",(0,1,2,3),"Tube_length")
    assert t=={"rosa canina":0.,"viola odorata":5.} and a["conflicting_numeric_species"]==1
    z,q=rank_traits(t,t,f,f);assert len(z)==2 and abs(q["rank_axis_correlation"]-1)<EPS
    assert parse_key("Rosa_canina_L") is None
    assert parse_key("Rosa__canina") is None and binomial("Rosa__canina".replace("_"," "))=="rosa canina"
    print("FD_RESOURCE_PRODUCTION_NICHE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PREV.read_text())["result"];ref=json.loads(REC.read_text())["result"];parent=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==old["network_pins"]==ref["network_pins"]==parent["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys);sites,_,flow=roster(net,mp)
    assert flow==parent["flow"]==ref["parent_flow"]
    plants=set().union(*(s["plants"] for s in sites));assert len(plants)==803
    b,kp=get_members(KB,old["source_results"]["KeasarBodner2025"])
    assert kp["members"]==ref["KB_schema_audit"]["pins"]["members"]
    tables={};fams={};audits={}
    for role,(f,sheet,cols,head,n,o,nrow,ncol) in SPEC.items():
        d=table(b[f],sheet);assert d.shape==(nrow,ncol)
        t,fam,ns,a=parse(d,role,cols,head)
        # Replay the prior discovery audit with its actual broader rule;
        # preserve the stricter exactly-one-underscore admission rule.
        audit_keys={binomial(str(v).replace("_"," ")) for v in d.iloc[:,cols[0]]
                    if pd.notna(v) and "_" in str(v)}
        audit_keys.discard(None)
        assert len(audit_keys)==n and len(audit_keys&plants)==o,(role,len(audit_keys),len(audit_keys&plants),n,o)
        assert ns<=audit_keys
        a["original_broad_candidate_keys"]=len(audit_keys)
        a["original_broad_network_overlap"]=len(audit_keys&plants)
        a["broad_only_keys_excluded"]=len(audit_keys-ns)
        a["broad_only_network_keys_excluded"]=len((audit_keys-ns)&plants)
        a["candidate_network_overlap"]=len(ns&plants);a["valid_network_overlap"]=len(set(t)&plants)
        print("FD_RESOURCE_PRODUCTION_VALUE_AUDIT",role,json.dumps(a,allow_nan=False),flush=True)
        tables[role]=t;fams[role]=fam;audits[role]=a
    triple=set.intersection(*(set(v) for v in tables.values()))
    triple={s for s in triple if len({v[s] for v in fams.values()})==1}
    out={"network_pins":pins,"parent_flow":flow,"source_pins":kp,"trait_audit":audits,
        "complete_three_axis_support_only":{"source_species":len(triple),"network_overlap":len(triple&plants)},
        "endpoints":{},"scope":"Source-ranked floral tube and reward production, recorded host traits. Not actual ingested reward, intrinsic preference, function or independent replication."}
    for reward in ("nectar","pollen"):
        traits,a=rank_traits(tables["tube"],tables[reward],fams["tube"],fams[reward])
        a["joint_network_overlap"]=len(set(traits)&plants)
        print("FD_RESOURCE_PRODUCTION_SUPPORT",reward,json.dumps(a,allow_nan=False),flush=True)
        out["endpoints"]["tube_"+reward]={"joint_audit":a,**assess(sites,traits,disc)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_RESOURCE_PRODUCTION_NICHE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
