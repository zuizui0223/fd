#!/usr/bin/env python3
"""Reciprocal bee identity alignment of plant-resource morphology distributions.
Source-pinned floral-description proxies, no bee morphology or reward imputation.
"""
import argparse,collections,csv,hashlib,heapq,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_host_portfolio_fixed_marginals import (
    ROOT,BASE,SOURCES,download,scope,components,prepare_network,roster)
from external_joint_local_partner_overlap import NHM,NSHA,NBLOB,strict,num

RECEIPT=ROOT/"results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
CAP=16
EPS=1e-10
COLS=("joint_same","joint_swapped","joint_gain","tube_gain","petal_gain",
      "product_marginals_gain","joint_minus_product_gain")

def source_traits(path):
    t={};seen=set();nt=0;nw=0;n=0
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.DictReader(f):
            n+=1;s=strict(row["taxon"])
            if s is None:continue
            assert s not in seen
            seen.add(s)
            tl,th=(num(row[f"corolla tube {k}. length [cm]"]) for k in ("min","max"))
            wl,wh=(num(row[f"petal {k}. width [cm]"]) for k in ("min","max"))
            tok=tl is not None and th is not None and tl<=th
            wok=wl is not None and wh is not None and wl<=wh
            nt+=tok;nw+=wok
            if tok and wok:t[s]=(np.log2(th),np.log2(wh))
    assert n==59369 and nt==11252,"original tube-source replay mismatch"
    ns=sorted(t)
    if len(ns)<2:raise ValueError("no common floral trait carriers")
    x=np.array([t[s] for s in ns]);mu=x.mean(0);sd=x.std(0)
    assert np.isfinite(x).all() and (sd>EPS).all()
    z=(x-mu)/sd
    return dict(zip(ns,z)),{"source_rows":n,"tube_valid":nt,"petal_width_valid":nw,
       "joint_carriers":len(ns),"axes":["log2 corolla tube max cm","log2 petal max width cm"],
       "source_means":mu.tolist(),"source_sd":sd.tolist(),"axis_correlation":float(np.corrcoef(z.T)[0,1])}

def common_frame(sites,traits):
    out=[];flow=collections.Counter(parent_webs=len(sites))
    for s in sites:
        loc={b:frozenset(p for p in ps if p in traits) for b,ps in s["local"].items()}
        plants=frozenset().union(*loc.values())
        flow["original_links"]+=sum(map(len,s["local"].values()))
        flow["complete_plant_trait_links"]+=sum(map(len,loc.values()))
        loc={b:ps for b,ps in loc.items() if ps}
        if len(loc)<5 or len(plants)<5:
            flow["below_five_carriers_each_role"]+=1;continue
        bee={b:ps for b,ps in loc.items() if len(ps)>=2}
        if len(bee)<2:
            flow["below_two_bees_with_two_hosts"]+=1;continue
        out.append(s|{"resource":bee})
    flow["admitted_webs"]=len(out)
    flow["admitted_groups"]=len({s["group"] for s in out})
    flow["admitted_blocks"]=len({s["block"] for s in out})
    flow["admitted_bees"]=len({b for s in out for b in s["resource"]})
    flow["admitted_plants"]=len(set().union(*(set().union(*s["resource"].values()) for s in out))) if out else 0
    return out,dict(flow)

def quartet(a,b,c,d,genus=False):
    if genus:
        k=lambda s:s.split()[0]
        shared={k(p) for p in a|b}&{k(p) for p in c|d}
        z=tuple(frozenset(p for p in r if k(p) not in shared) for r in (a,b,c,d))
    else:
        shared=(a|b)&(c|d)
        z=tuple(r-shared for r in (a,b,c,d))
    if min(map(len,z))<2:return None
    return z

def deterministic(*x):
    return int.from_bytes(hashlib.sha256(repr(("fd-floral-niche-quartet-v1",*x)).encode()).digest()[:8],"big")

def select(sites):
    index=collections.defaultdict(list)
    for i,s in enumerate(sites):
        for pair in itertools.combinations(sorted(s["resource"]),2):index[pair].append(i)
    out=[];flow=collections.Counter(candidate_species_pairs=len(index))
    for pair,ids in sorted(index.items()):
        groups=collections.defaultdict(list)
        for i in ids:groups[sites[i]["group"]].append(i)
        for g1,g2 in itertools.combinations(sorted(groups),2):
            heap=[]
            for i,j in itertools.product(groups[g1],groups[g2]):
                s,t=sites[i],sites[j]
                if max(abs(a-b) for a,b in zip(s["block"],t["block"]))<=1:continue
                flow["cross_group_nonadjacent_candidate_quartets"]+=1
                a,b=pair
                z=quartet(s["resource"][a],s["resource"][b],t["resource"][a],t["resource"][b])
                if z is None:flow["below_exclusive_host_support"]+=1;continue
                flow["eligible_before_fixed_cap"]+=1
                score=deterministic(pair,s["key"],t["key"])
                item=(-score,i,j)
                if len(heap)<CAP:heapq.heappush(heap,item)
                elif item>heap[0]:heapq.heapreplace(heap,item)
            for _,i,j in sorted(heap):
                out.append((i,j,pair))
    flow["retained_quartets"]=len(out)
    return out,dict(flow)

def kernels(z):
    dif=z[:,None,:]-z[None,:,:]
    k=np.exp(-.5*dif*dif)
    return k[:,:,0]*k[:,:,1],k[:,:,0],k[:,:,1]

def score(sets,idx,K):
    ii=[np.array([idx[p] for p in sorted(s)],int) for s in sets]
    pair=((0,2),(1,3),(0,3),(1,2))
    vals=np.array([[d[np.ix_(ii[a],ii[b])].mean() for a,b in pair] for d in K])
    gain=lambda a:float(.5*(a[0]+a[1]-a[2]-a[3]))
    same=float(vals[0,:2].mean());swapped=float(vals[0,2:].mean())
    actual=gain(vals[0]);tube=gain(vals[1]);petal=gain(vals[2]);product=gain(vals[1]*vals[2])
    assert abs(actual-same+swapped)<EPS
    # Product-of-marginal distributions discards length-width association.
    # Difference is arithmetic, not a causal/independent interaction term.
    return np.array([same,swapped,actual,tube,petal,product,actual-product])

def cells(sites,selected,idx,K,genus):
    out=[];flow=collections.Counter(selected_quartets=len(selected))
    for i,j,p in selected:
        s,t=sites[i],sites[j];a,b=p
        z=quartet(s["resource"][a],s["resource"][b],t["resource"][a],t["resource"][b],genus)
        if z is None:flow["below_exclusive_host_support"]+=1;continue
        out.append({"i":i,"j":j,"pair":p,"groups":(s["group"],t["group"]),
                    "blocks":(s["block"],t["block"]),"v":score(z,idx,K),
                    "plant_count":len(set().union(*z))})
    flow["scored_quartets"]=len(out)
    return out,dict(flow)

def mean(rows,repeat):
    if not rows:return None
    by=collections.defaultdict(lambda:collections.defaultdict(list))
    for r in rows:by[r["groups"]][r["pair"]].append(r["v"])
    rec=collections.Counter(p for g in by.values() for p in g)
    vals=[]
    for g in by.values():
        v=np.array([np.mean(z,axis=0) for z in g.values()])
        w=np.array([1/rec[p] for p in g]) if repeat else np.ones(len(g))
        vals.append(np.average(v,axis=0,weights=w))
    z=np.mean(vals,axis=0)
    assert abs(z[2]-z[0]+z[1])<EPS and abs(z[6]-z[2]+z[5])<EPS
    return z

def summarize(rows,repeat):
    ps={r["pair"] for r in rows};ns={s for p in ps for s in p}
    groups={g for r in rows for g in r["groups"]};blocks={g for r in rows for g in r["blocks"]}
    q={"quartets":len(rows),"webs":len({i for r in rows for i in (r["i"],r["j"])}),
       "distinct_web_pairs":len({(r["i"],r["j"]) for r in rows}),
       "groups":len(groups),"group_pairs":len({r["groups"] for r in rows}),
       "blocks":len(blocks),"bee_species":len(ns),"bee_genera":len({s.split()[0] for s in ns}),
       "unique_bee_pairs":len(ps),"minimum_distinct_plants_per_quartet":min((r["plant_count"] for r in rows),default=0)}
    out={"status":"insufficient_support","support":q}
    if not(q["quartets"]>=100 and q["webs"]>=30 and q["distinct_web_pairs"]>=30 and q["groups"]>=10 and q["blocks"]>=12 and q["bee_species"]>=50 and q["bee_genera"]>=20 and q["unique_bee_pairs"]>=100):return out
    v=mean(rows,repeat)
    def deletion(labels,field):
        ans=[]
        for g in sorted(labels):
            z=mean([r for r in rows if g not in r[field]],repeat)
            if z is not None:ans.append(z)
        if len(ans)!=len(labels):return {"valid":len(ans),"required":len(labels)}
        z=np.array(ans)
        return {"valid":len(ans),"required":len(labels),"ranges":{k:[float(a),float(b)] for k,a,b in zip(COLS,z.min(0),z.max(0))}}
    out.update(status="descriptive",means=dict(zip(COLS,map(float,v))),
               both_role_component_deletion=deletion(groups,"groups"),
               both_role_block_deletion=deletion(blocks,"blocks"))
    return out

def self_test():
    v=np.array([[0.,0.],[.1,.1],[2.,2.],[2.1,2.1],[.2,.1],[.3,.2],[2.2,2.],[2.3,2.2]])
    names=["p"+str(i) for i in range(8)];idx=dict(zip(names,range(8)))
    a,b,c,d=(frozenset(names[i:i+2]) for i in (0,2,4,6));K=kernels(v)
    z=score((a,b,c,d),idx,K);w=score((a,b,d,c),idx,K)
    assert z[2]>0 and np.allclose(z[2:],-w[2:])
    assert np.allclose(z,score((c,d,a,b),idx,K))
    assert abs(z[2]-z[5]-z[6])<EPS
    assert quartet(a,b,c,d)==(a,b,c,d)
    print("FD_FLORAL_RESOURCE_NICHE_ALIGNMENT_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    prior=json.loads(RECEIPT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==prior["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        fp=download(NHM,w/"nhm.csv",NSHA,26000000,NBLOB)
        traits,ta=source_traits(w/"nhm.csv")
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,_,flow=roster(net,mp);assert flow==prior["flow"]
    sites,cf=common_frame(sites,traits)
    print("FD_FLORAL_RESOURCE_NICHE_SUPPORT",json.dumps(cf),flush=True)
    ns=sorted({p for s in sites for ps in s["resource"].values() for p in ps})
    idx={p:i for i,p in enumerate(ns)};K=kernels(np.array([traits[p] for p in ns]).reshape(-1,2))
    selected,sf=select(sites)
    out={"source_pins":{"network":pins,"NHM":fp},"trait_audit":ta,"parent_network_flow":flow,
         "carrier_flow":cf,"quartet_selection":sf,"panels":{},
         "scope":"External literature-extracted flower geometry proxies, same bee identities across nonadjacent distinct-provenance webs with plant names removed. Not reward, tube aperture, measured access or actual function."}
    for mode,g in (("species_disjoint",False),("genus_disjoint",True)):
        rows,fl=cells(sites,selected,idx,K,g)
        out["panels"][mode]={"flow":fl}
        for label,exc in (("validation",set()),("strict",disc)):
            ss=[r for r in rows if not set(r["groups"])&exc]
            out["panels"][mode][label]={str(k):summarize(ss,k) for k in (False,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_FLORAL_RESOURCE_NICHE_ALIGNMENT_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
