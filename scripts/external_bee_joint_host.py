#!/usr/bin/env python3
"""FD/AG joint corolla-state host similarity on frozen PR116/118 support."""
import argparse, collections, csv, json
from functools import lru_cache
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import external_bee_host_phylogeny as phy
import external_bee_host_opportunity as host
from external_joint_local_partner_overlap import NHM, NSHA, NBLOB, strict, num
from external_bee_host_phylogeny import (
    ROOT,BASE,SOURCES,download,scope,components,prepare_network,support,gate,sample,
    PRED,CLIMATE_RECEIPT,PARENT,floral_with_regions,bee_frame,geometry,climate_data,
    make_sites_named,climate_prepare,assign,donors)
from scipy.stats import rankdata

COLOURS=frozenset("white yellow pink red purple blue orange green brown black cream violet".split())
EXTRA=("complete_fraction_min","complete_fraction_max","colour_similarity","tube_similarity","joint_similarity")
COLS=phy.COLS+EXTRA
MODELS={"identity":tuple(range(len(COLS)-3)),
        "marginals":tuple(range(len(COLS)-1)),
        "joint":tuple(range(len(COLS)))}
P118=ROOT/"results/20261203_regional_lineage_shock/bee_host_phylogeny_verified_job_log.json"

def trait_states(work,plant):
    f=work/"nhm_joint.csv"; pin=download(NHM,f,NSHA,26000000,NBLOB)
    all_tubes={}; colours={}; seen=set(); n=0
    columns=("flower symmetry","flower shape","flower colour","corolla colour","petal colour","petal max. width [cm]")
    counts=collections.Counter()
    with f.open(encoding="utf-8-sig",newline="") as h:
        reader=csv.DictReader(h)
        assert set(columns)<=set(reader.fieldnames)
        for row in reader:
            n+=1; s=strict(row["taxon"])
            if s is None:continue
            assert s not in seen; seen.add(s)
            lo=num(row["corolla tube min. length [cm]"]); hi=num(row["corolla tube max. length [cm]"])
            if lo is None or hi is None or lo>hi:continue
            all_tubes[s]=hi
            for col in columns:
                if row[col].strip():counts[col]+=1
            c=row["corolla colour"].strip().casefold()
            if c in COLOURS:colours[s]=c
    assert n==59369 and len(all_tubes)==11252 and len(colours)==3334
    assert dict(counts)=={"flower symmetry":18,"flower shape":176,"flower colour":1840,"corolla colour":8926,"petal colour":253,"petal max. width [cm]":90}
    order=sorted(all_tubes)
    ranks=dict(zip(order,(rankdata([all_tubes[s] for s in order],method="average")-.5)/len(order)))
    assert ranks==plant[1]
    whole={s:(c,min(3,int(4*ranks[s]))) for s,c in colours.items()}
    native_names=set(plant[0]); states={s:v for s,v in whole.items() if s in native_names}
    genera=collections.defaultdict(set)
    for s,v in states.items():genera[s.split()[0]].add(v)
    qc={"source":pin,"rows":n,"numeric_tubes":len(all_tubes),"joint_nonblank_by_field":dict(counts),
        "literal_single_colour_complete":len(whole),"accepted_native_frame_complete":len(states),
        "complete_colour_counts":dict(collections.Counter(c for c,t in states.values())),
        "complete_tube_bin_counts":dict(collections.Counter(str(t) for c,t in states.values())),
        "joint_state_count":len(set(states.values())),"genera":len(genera),
        "genera_with_multiple_joint_states":sum(len(v)>1 for v in genera.values())}
    return states,qc

def subset(s,indices,features=None):
    ij,x,ids=s["pairs"]["bee"]; k=np.array(indices,dtype=int)
    z=s|{"pairs":s["pairs"].copy(),"climate":s["climate"][k]}
    z["pairs"]["bee"]=(ij[k],x[k],[ids[i] for i in k])
    if features is not None:z["host"]=np.asarray(features,float)
    if "out" in s:
        o=s["out"]["bee"]; z["out"]=s["out"].copy()
        z["out"]["bee"]={"obs":o["obs"][k],"ref":[v[k] for v in o["ref"]]}
    return z

def parent_scope(sites,get):
    # Identical PR116 eligibility, without reading or manufacturing outcomes.
    out=[];flow=collections.Counter(parent_sites=len(sites))
    for s in sites:
        if s["region"] is None:
            flow["site_region_unresolved"]+=1;continue
        exclude=frozenset([s["group"]]); keep=[]
        for i,(a,b) in enumerate(s["pairs"]["bee"][2]):
            u,reason=get(a,exclude,s["region"])
            if u is None:flow["pair_"+reason]+=1;continue
            v,reason=get(b,exclude,s["region"])
            if v is None:flow["pair_"+reason]+=1;continue
            keep.append(i)
        if len(keep)<3:flow["sites_below_three_pairs"]+=1;continue
        out.append(subset(s,keep))
    flow["matched_sites"]=len(out)
    flow["matched_pair_rows"]=sum(len(s["pairs"]["bee"][2]) for s in out)
    return out,dict(flow)

def tree_scope(sites,tree,tax):
    pairs={tuple(sorted(p)) for s in sites for p in s["pairs"]["bee"][2]}
    names={n for p in pairs for n in p}
    matched,matching=phy.tax_match(tree,tax,names)
    _,_,par,depth=tree
    d={p:phy.patristic(matched[p[0]],matched[p[1]],par,depth) for p in pairs if all(n in matched for n in p)}
    out=[]
    for s in sites:
        k=[i for i,p in enumerate(s["pairs"]["bee"][2]) if tuple(sorted(p)) in d]
        if len(k)>=3:out.append(subset(s,k))
    return out,d,matching

def histogram_overlap(a,b):
    a,b=collections.Counter(a),collections.Counter(b)
    n,m=sum(a.values()),sum(b.values())
    assert n and m
    return sum(min(a[k]/n,b[k]/m) for k in a.keys()|b.keys())

def similarities(a,b,states):
    x=[states[s] for s in sorted(a)]; y=[states[s] for s in sorted(b)]
    c=histogram_overlap([i[0] for i in x],[i[0] for i in y])
    t=histogram_overlap([i[1] for i in x],[i[1] for i in y])
    j=histogram_overlap(x,y)
    assert -1e-12<=j<=min(c,t)+1e-12<=1+1e-12
    return c,t,j

def joint_profiles(bank,pools,states):
    complete=frozenset(states)
    parent=host.profiles(bank,pools)
    @lru_cache(maxsize=None)
    def get(bee,exclude,region):
        old,reason=parent(bee,exclude,region)
        if old is None:return None,"parent_"+reason
        z=[v&complete for g,v in bank[bee].items() if g not in exclude and v&complete]
        if len(z)<host.MIN_DONOR_GROUPS:return None,"complete_donor_groups"
        a=frozenset().union(*z)
        if len(a)<host.MIN_HOSTS:return None,"complete_hosts"
        b=a&pools[region]
        if len(b)<host.MIN_NATIVE_HOSTS:return None,"complete_native_hosts"
        return (a,b,len(a)/len(old[0])),"ok"
    return get

def joint_scope(sites,get,d,states,outer=None,allowed=None):
    out=[];flow=collections.Counter(parent_sites=len(sites))
    for s in sites:
        if s["group"]==outer:continue
        exclude=frozenset([s["group"]]) if outer is None else frozenset([s["group"],outer])
        used=[];features=[]
        for i,(a,b) in enumerate(s["pairs"]["bee"][2]):
            if allowed is not None and (s["key"],a,b) not in allowed:continue
            u,reason=get(a,exclude,s["region"])
            if u is None:flow["pair_"+reason]+=1;continue
            v,reason=get(b,exclude,s["region"])
            if v is None:flow["pair_"+reason]+=1;continue
            x,y,fx=u;w,z,fz=v
            richness=sorted([np.log(len(x)),np.log(len(w))])
            native=sorted([len(y)/len(x),len(z)/len(w)])
            o=host.sor(x,w); p=host.sor(y,z)
            dist=d[tuple(sorted((a,b)))]
            features.append([*richness,*native,o,p-o,dist,*sorted([fx,fz]),*similarities(x,w,states)])
            used.append(i)
        if len(used)<3:flow["sites_below_three_pairs"]+=1;continue
        out.append(subset(s,used,features))
    flow["matched_sites"]=len(out);flow["matched_pair_rows"]=sum(len(s["pairs"]["bee"][2]) for s in out)
    return out,dict(flow)

def fit(rows,cols):
    if not rows:return None
    x=np.concatenate([a[:,cols]*np.sqrt(w[:,None]) for _,a,y,w in rows])
    y=np.concatenate([y*np.sqrt(w[:,None]) for _,a,y,w in rows])
    sd=np.sqrt((x*x).sum(0));ok=sd>1e-10
    required={"geo_complementarity","donor_host_overlap","patristic_distance","colour_similarity","tube_similarity","joint_similarity"}
    if any(not ok[i] for i,j in enumerate(cols) if COLS[j] in required):return None
    b,_,rank,sv=np.linalg.lstsq(x[:,ok]/sd[ok],y,rcond=1e-10)
    if rank!=int(ok.sum()) or sv[-1]/sv[0]<1e-8:return None
    z=np.zeros((len(cols),y.shape[1]));z[ok]=b/sd[ok,None]
    assert np.max(np.abs(z[:,0]-z[:,1]-z[:,2]))<1e-8
    mse=float(np.sum((y[:,2]-x@z[:,2])**2)/sum(w.sum() for _,_,_,w in rows))
    return z,sd,mse

def estimate(sites,originals,get,d,states,repeat):
    rows=host.arrays(sites,repeat); models={m:fit(rows,c) for m,c in MODELS.items()}
    if any(v is None for v in models.values()):return {"status":"rank_failure"}
    q={}
    for m,c in MODELS.items():
        z,sd,mse=models[m]
        raw=abs(z[:,3]-z[:,4]); ix=c.index(COLS.index("geo_complementarity"))
        chain=float(max(raw[ix],np.max((raw*sd)[[i for i,j in enumerate(c) if j>=len(PRED)]])))
        q[m]={"chain_disagreement":chain,"in_sample_centered_mse":mse,
              "residual_coefficients":{COLS[j]:float(z[i,2]) for i,j in enumerate(c)},
              "scaled_residual_coefficients":{COLS[j]:float(z[i,2]*sd[i]) for i,j in enumerate(c)}}
    if max(v["chain_disagreement"] for v in q.values())>.025:
        return {"status":"chain_agreement_failure","chain":{m:v["chain_disagreement"] for m,v in q.items()}}
    allowed={(s["key"],a,b) for s in sites for a,b in s["pairs"]["bee"][2]}
    groups=sorted({s["group"] for s in sites}); deletions={m:[] for m in MODELS};deletion_support=[]
    for g in groups:
        s,_=joint_scope(originals,get,d,states,g,allowed)
        deletion_support.append(support(s,"bee"))
        rr=host.arrays(s,repeat) if s else []
        for m,c in MODELS.items():
            z=fit(rr,c)
            if z is not None:deletions[m].append(z[0][:,2])
    for m,c in MODELS.items():
        q[m]["valid_deletions"]=len(deletions[m])
        if len(deletions[m])==len(groups):
            v=np.array(deletions[m])
            q[m]["deletion_ranges"]={COLS[j]:[float(v[:,i].min()),float(v[:,i].max())] for i,j in enumerate(c)}
    a=q["marginals"]["in_sample_centered_mse"];b=q["joint"]["in_sample_centered_mse"]
    return {"status":"descriptive_only","models":q,"joint_increment_in_sample_mse":a-b,
            "deletion_support":deletion_support,"deletion_ranges_are_not_CI":True}

def run_panel(sites,bank,pools,tree,tax,states,label,old):
    a,flow=parent_scope(sites,host.profiles(bank,pools))
    p=old[label]; su=support(a,"bee")
    assert su==p["parent_support"],"PR118 parent support mismatch"
    a2,d,matching=tree_scope(a,tree,tax)
    assert matching==p["matching"] and support(a2,"bee")==p["matched_support"],"PR118 tree support mismatch"
    get=joint_profiles(bank,pools,states)
    a3,flow3=joint_scope(a2,get,d,states)
    s3=support(a3,"bee")
    out={"status":"support_failed","parent_support":su,"tree_support":support(a2,"bee"),
         "tree_matching":matching,"parent_flow":flow,"joint_flow":flow3,"joint_support":s3,
         "species_fraction_of_original_host_panel":s3["carriers"]/max(1,su["carriers"]),
         "pair_fraction_of_original_host_panel":s3["unique_pairs"]/max(1,su["unique_pairs"])}
    if not gate(s3) or out["species_fraction_of_original_host_panel"]<.7 or out["pair_fraction_of_original_host_panel"]<.5:return out
    # Sample original full webs only after the outcome-blind support gates.
    # The fixed seed and full original matrices are unchanged.
    originals={s["key"]:s for s in sites}
    needed={s["key"] for s in a3}
    for k in sorted(needed):
        s=originals[k]
        if "out" not in s:sample(s)
    refscope,refd,_=tree_scope(parent_scope([originals[k] for k in sorted(needed)],host.profiles(bank,pools))[0],tree,tax)
    a4,flow4=joint_scope(refscope,get,refd,states)
    assert support(a4,"bee")==s3
    assert all(np.array_equal(a["host"],b["host"]) for a,b in zip(sorted(a3,key=lambda s:s["key"]),sorted(a4,key=lambda s:s["key"])))
    mov=[s for s in a4 if s["movable"]]
    out["movable_sites"]=len(mov);out["movable_groups"]=len({s["group"] for s in mov})
    if len(mov)<30 or out["movable_groups"]<10:return out|{"status":"mobility_failed"}
    out["status"]="eligible_matched_panel"
    for k,repeat in (("equal_pair",False),("inverse_recurrence",True)):
        out[k]=estimate(a4,refscope,get,refd,states,repeat)
    return out

def self_test():
    phy.self_test()
    # Identical marginals but different joint states; unequal species counts,
    # not occurrence multiplicity, define empirical repertoire frequencies.
    st={"a":("white",0),"b":("red",1),"c":("white",1),"d":("red",0)}
    assert similarities({"a","b"},{"c","d"},st)==(1.,1.,0.)
    assert similarities({"a","b"},{"a","b"},st)==(1.,1.,1.)
    assert abs(histogram_overlap([1,1,2],[1,2])-(.5+1/3))<1e-12
    bank={"bee":{"x":frozenset({"a","b","e"}),"y":frozenset({"c","d"})}}
    get=joint_profiles(bank,{"r":frozenset(st)},st)
    v,why=get("bee",frozenset(),"r");assert why=="ok" and v[2]==.8
    assert get("bee",frozenset({"x"}),"r")[0] is None
    rng=np.random.default_rng(8);x=rng.normal(size=(100,len(COLS)));y=x@rng.normal(size=len(COLS));r=x@rng.normal(size=len(COLS))
    rows=[("synthetic",x,np.column_stack([y+r,r,y,r,r]),np.ones(100)/100)]
    assert all(fit(rows,c) is not None for c in MODELS.values())
    print("FD_BEE_JOINT_HOST_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    assert a.out is not None
    tree,source=phy.load_tree()
    prev=json.loads(PARENT.read_text())["result"];old=json.loads(CLIMATE_RECEIPT.read_text())["result"]
    pr118=json.loads(P118.read_text())["result"]
    assert all(source[k]==pr118["tree_source"][k] for k in ("member_sha256","tip_count","unique_binomials","nonroot_edges"))
    with TemporaryDirectory() as t:
        w=Path(t);plant,pr,regions=floral_with_regions(w);states,trait_qc=trait_states(w,plant)
        print("FD_BEE_JOINT_HOST_TRAIT_QC",json.dumps(trait_qc,allow_nan=False),flush=True)
        bee,tax,itd,br=bee_frame()
        geotree,codes,gr=geometry(w)
        pins={f:download(BASE+f,w/f,d,5000000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False);md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==prev["network_pins"] and pr==prev["plant_source"]
    assert br["trait_pins"]==prev["bee_source"]["trait_pins"] and br["source"]["verified_member_sha256"]==prev["bee_source"]["source"]["verified_member_sha256"]
    clim,cr=climate_data(bee,prev)
    keys,sa=scope(md);mp,_=components(md);val,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites_named(val,bee,plant,tax,itd,mp)
    assert flow==prev["panels"]["validation"]["flow"]
    disc={mp[s] for s in sa["discovery_study_ids"]}
    strict_sites=[s for s in sites if s["group"] not in disc]
    cl,clflow=climate_prepare(sites,clim);cs,csflow=climate_prepare(strict_sites,clim)
    assert clflow==old["panels"]["validation"]["flow"] and csflow==old["panels"]["validation_excluding_discovery_linked"]["flow"]
    assert support(cl,"bee")==old["panels"]["validation"]["support"] and support(cs,"bee")==old["panels"]["validation_excluding_discovery_linked"]["support"]
    pools={r:frozenset(n for n,k in zip(plant[0],v) if k) for r,v in zip(regions,plant[3])}
    for group in (cl,cs):
        loc,_=assign(geotree,codes,[[s["key"][3],s["key"][2]] for s in group])
        for s,r in zip(group,loc):s["region"]=r if r in pools else None
    bank,bd=donors(val,bee,plant,tax,itd,mp)
    bs,sd=donors(val.loc[~val.Study_id.map(mp).isin(disc)],bee,plant,tax,itd,mp)
    out={"tree_source":source,"trait_qc":trait_qc,"source_pins":{"plant":pr,"bee":br,"network":pins,"climate":cr,"geometry":gr},
         "donor_support":{"validation":bd,"strict":sd},
         "panels":{label:run_panel(s,b,pools,tree,tax,states,label,pr118["panels"]) for label,s,b in
                   (("validation",cl,bank),("validation_excluding_discovery_linked",cs,bs))},
         "no_function_cognition_causal_or_prospective_transfer_claim":True,
         "new_label_null_not_run":True,"raw_rows_exported":False}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BEE_JOINT_HOST_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
