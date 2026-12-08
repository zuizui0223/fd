#!/usr/bin/env python3
"""Cross-provenance, nonadjacent-web recorded resource-link transfer.
Evaluate a fixed local host repertoire mask against actual recorded remote links.
"""
import argparse,collections,hashlib,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_resource_niche_geographic_coverage import (
    ROOT,PARENT,PORTFOLIO,load_pinned,corrected_traits,hair_table,matrix,
    scope,components,prepare_network,BASE,SOURCES,download,make_sites,
    support,site_weights,bank,profiles,rms,sor,choose,MODES,EPS,load_geo,geographic_sites)
from external_resource_niche_portfolio_transfer import PLANT,name
PREV=ROOT/"results/20261203_regional_lineage_shock/resource_niche_geographic_coverage_verified_job_log.json"
MIN_SHARED=2
MAX_GROUPS=3
MAX_WEBS=4
METRICS=("focal_union","remote_candidate_any","remote_mask","remote_links",
         "mask_only","new_links","remote_double","training_union","trait_distance")
CONTRASTS=("individual_minus_morphology","joint_minus_morphology","joint_minus_individual")

def hashed(*x):
    return hashlib.sha256(repr(("fd-remote-links-v1",*x)).encode()).digest()

def named(sites,net,tax,traits):
    # Recover exact names for the parent induced graph, checking every edge.
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")].copy()
    q["plant"]=q[PLANT].map(name)
    z=q.loc[q.name.isin(traits)&q.name.map(fm).eq(q.family)]
    bad=set(z.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)]
    by={k:h for k,h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True)}
    out=[]
    for s in sites:
        h=by[s["key"]]
        r=h.loc[h.name.isin(traits)&h.name.map(fm).eq(h.family)]
        bs=sorted(r.name.unique());ps=sorted(r.plant.unique())
        assert bs==sorted({n for p in s["ids"] for n in p})
        assert s["a"].shape==(len(bs),len(ps))
        local={n:frozenset(g.plant) for n,g in r.groupby("name")}
        for n,row in zip(bs,s["a"]):
            assert local[n]==frozenset(ps[i] for i in np.flatnonzero(row))
        out.append(s|{"local":local,"resource_records":frozenset(h.plant),
                      "all_bee_records":frozenset(h.name)})
    return out

def donors(focal,anchor,sites,exclude):
    # Conditioning uses anchor nonrecording and shared recorded host labels,
    # never candidate identity, occurrence or resource-link outcomes.
    groups=collections.defaultdict(list);f=focal["local"][anchor]
    for s in sites:
        if s["group"]==focal["group"] or s["group"] in exclude:continue
        if max(abs(a-b) for a,b in zip(s["block"],focal["block"]))<=1:continue
        if anchor in s["all_bee_records"]:continue
        u=f&s["resource_records"]
        if len(u)<MIN_SHARED:continue
        groups[s["group"]].append((s,u))
    # Deterministic hash selection caps evaluation burden without
    # looking at any candidate's links. Groups and webs selected separately.
    keys=sorted(groups,key=lambda g:hashed(focal["key"],anchor,g))[:MAX_GROUPS]
    return {g:sorted(groups[g],key=lambda z:hashed(focal["key"],anchor,g,z[0]["key"]))[:MAX_WEBS] for g in keys}

def metrics(f,la,lb,remote,ra,rb):
    mask=(la if ra else frozenset())|(lb if rb else frozenset())
    actual=ra|rb
    mask=f&mask;actual=f&actual
    n=len(f)
    return np.array([len(mask)/n,len(actual)/n,len(mask-actual)/n,len(actual-mask)/n,len(f&ra&rb)/n])

def evaluate(anchor,cands,train,focal,ds,traits,taxa,match_family):
    f=focal["local"][anchor];t=train[anchor];local=focal["local"]
    degree={s:len(local[s]) for s in cands}
    d={s:rms(traits[anchor],traits[s]) for s in cands}
    sim={s:sor(t,train[s]) for s in cands}
    strata=collections.defaultdict(list)
    for a,b in itertools.combinations(cands,2):
        k=tuple(sorted([degree[a],degree[b]]))
        if match_family:k+=tuple(sorted([int(taxa[a]==taxa[anchor]),int(taxa[b]==taxa[anchor])]))
        strata[k].append((a,b))
    out=[]
    for pp in strata.values():
        if len(pp)<2:continue
        scores=[];vals=[]
        for a,b in pp:
            tr=len(t&(train[a]|train[b]))/len(t);dd=(d[a]+d[b])/2
            scores.append([0.,-dd,(sim[a]+sim[b])/2,tr])
            la,lb=local[a],local[b];v=[]
            for s,u in ds:
                # Remote occurrence flag is any admitted local record,
                # including a host outside the focal opportunity set.
                ra=s["local"].get(a,frozenset());rb=s["local"].get(b,frozenset())
                v.append(np.r_[float(bool(ra or rb)),metrics(u,la,lb,s,ra,rb)])
            z=np.mean(v,axis=0)
            vals.append([len(f&(la|lb))/len(f),*z,tr,dd])
        scores=np.asarray(scores);vals=np.asarray(vals)
        picks=[choose(scores[:,i],m) for i,m in enumerate(MODES)]
        ans=np.array([vals[ix].mean(0) for ix in picks])
        assert np.max(np.abs(ans[:,3]-ans[:,2]-ans[:,5]+ans[:,4]))<1e-9
        assert ans[3,-2]+EPS>=max(ans[:3,-2])
        out.append((ans,len(pp)))
    return out

def build(sites,b,traits,taxa,excluded,match_family):
    sites=[s for s in sites if s["group"] not in excluded]
    cache={};out=[];flow=collections.Counter()
    for s in sites:
        if s["group"] not in cache:cache[s["group"]]=profiles(b,excluded|{s["group"]})
        anchor_pool=[x for x in s["bits"] if x in cache[s["group"]]]
        anchors=[]
        for x in anchor_pool:
            flow["candidate_anchors"]+=1
            gs=donors(s,x,sites,excluded)
            if not gs:flow["no_remote_opportunity"]+=1;continue
            units=[]
            for g,ds in gs.items():
                k=frozenset(excluded|{s["group"],g})
                if k not in cache:cache[k]=profiles(b,k)
                p=cache[k]
                if x not in p:flow["anchor_no_two_group_bank"]+=1;continue
                cand=[y for y in s["bits"] if y!=x and y in p]
                z=evaluate(x,cand,p,s,ds,traits,taxa,match_family)
                if not z:flow["no_matched_portfolio"]+=1;continue
                units.append({"group":g,"vals":np.mean([r[0] for r in z],axis=0),
                              "strata":len(z),"portfolios":sum(r[1] for r in z),
                              "donor_webs":tuple(a["key"] for a,u in ds),
                              "donor_blocks":tuple(a["block"] for a,u in ds),
                              "shared_resource_counts":tuple(len(u) for a,u in ds)})
            if units:
                anchors.append({"anchor":x,"units":units})
        if anchors:out.append(s|{"anchors":anchors})
    return out,dict(flow)

def panel(sites,repeat):
    groups=sorted({s["group"] for s in sites});ns={a["anchor"] for s in sites for a in s["anchors"]}
    units=[u for s in sites for a in s["anchors"] for u in a["units"]]
    q={"focal_webs":len(sites),"focal_groups":len(groups),"focal_blocks":len({s["block"] for s in sites}),
       "donor_webs":len({w for u in units for w in u["donor_webs"]}),
       "donor_groups":len({u["group"] for u in units}),"donor_blocks":len({b for u in units for b in u["donor_blocks"]}),
       "anchor_species":len(ns),"anchor_genera":len({s.split()[0] for s in ns}),
       "web_anchor_units":sum(len(s["anchors"]) for s in sites),"anchor_donor_group_units":len(units),
       "matched_strata":sum(u["strata"] for u in units),"candidate_portfolio_rows":sum(u["portfolios"] for u in units)}
    out={"status":"insufficient_support","support":q}
    if not (q["focal_webs"]>=30 and q["donor_webs"]>=30 and q["focal_groups"]>=10 and q["donor_groups"]>=10 and q["focal_blocks"]>=12 and q["donor_blocks"]>=12 and q["anchor_species"]>=50 and q["anchor_genera"]>=20 and q["anchor_donor_group_units"]>=100):return out
    def mean(ss):
        rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
        v=np.zeros((len(MODES),len(METRICS)))
        for s,w in zip(ss,site_weights(ss)):
            a=s["anchors"];wt=np.array([1/rec[x["anchor"]] for x in a]) if repeat else np.ones(len(a))
            v+=w*np.average([np.mean([u["vals"] for u in x["units"]],axis=0) for x in a],axis=0,weights=wt)
        assert np.max(np.abs(v[:,3]-v[:,2]-v[:,5]+v[:,4]))<1e-9
        return v
    def contrasts(v):return np.array([v[2]-v[1],v[3]-v[1],v[3]-v[2]])
    v=mean(sites)
    # Focal-component deletion is a fixed-comparison sensitivity, not
    # refitting the already held-out training bank or independent inference.
    loo=np.array([contrasts(mean([s for s in sites if s["group"]!=g])) for g in groups])
    block_loo=np.array([contrasts(mean([s for s in sites if s["block"]!=b])) for b in sorted({s["block"] for s in sites})])
    out.update(status="descriptive",means={m:dict(zip(METRICS,map(float,z))) for m,z in zip(MODES,v)},
        contrasts={k:dict(zip(METRICS,map(float,z))) for k,z in zip(CONTRASTS,contrasts(v))},
        focal_component_deletion_ranges={k:{m:[float(a),float(b)] for m,a,b in zip(METRICS,l,h)} for k,l,h in zip(CONTRASTS,loo.min(0),loo.max(0))},
        focal_block_deletion_ranges={k:{m:[float(a),float(b)] for m,a,b in zip(METRICS,l,h)} for k,l,h in zip(CONTRASTS,block_loo.min(0),block_loo.max(0))},
        shared_resource_count_range=[min(n for u in units for n in u["shared_resource_counts"]),max(n for u in units for n in u["shared_resource_counts"])])
    return out

def self_test():
    f=frozenset([1,2,3,4]);la=frozenset([1,2]);lb=frozenset([2,3])
    a=frozenset([2,4]);b=frozenset()
    assert np.allclose(metrics(f,la,lb,None,a,b),[.5,.5,.25,.25,0.])
    assert np.allclose(metrics(f,la,lb,None,frozenset(),frozenset()),0.)
    assert hashed("a",1)==hashed("a",1)
    print("FD_REMOTE_RESOURCE_LINK_TRANSFER_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PARENT.read_text())["result"];prev=json.loads(PORTFOLIO.read_text())["result"];geo=json.loads(PREV.read_text())["result"]
    tax,m,_,pins=load_pinned();assert pins==old["trait_pins"]==prev["source_pins"]==geo["trait_pins"]
    itd,_=corrected_traits(m,"bee");hl,_=hair_table(m,"hair_length");hd,_=hair_table(m,"hair_density")
    traits,Z,ma=matrix([itd,hl,hd]);assert len(traits)==368 and np.allclose(ma["source_axis_correlation"],old["source_scaling"]["source_axis_correlation"])
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert npins==old["network_pins"]==prev["network_pins"]==geo["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites(net,tax,traits,mp);assert support(sites)==old["support"]==prev["parent_support"] and flow==old["flow"]
    b,ba=bank(net,tax,traits,mp);assert ba==prev["bank"]
    pools,index,centers,rec=load_geo(tax,itd,pins);sites,gflow=geographic_sites(sites,pools,index,centers);assert gflow==geo["geo_flow"]
    sites=named(sites,net,tax,traits);fam=tax.set_index("name").family.to_dict()
    out={"parent_geo_flow":gflow,"trait_pins":pins,"network_pins":npins,"geo_source_receipt":rec,"bank":ba,"panels":{},
         "scope":"Actual recorded remote links conditional on recorded target resource opportunities and target nonrecording, not true absences, flowering, or pollen function."}
    for label,exc in (("validation",set()),("strict",disc)):
        out["panels"][label]={}
        for mt in (False,True):
            ss,fl=build(sites,b,traits,fam,exc,mt)
            out["panels"][label][str(mt)]={"flow":fl,"equal_anchor":panel(ss,False),"inverse_anchor_recurrence":panel(ss,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_REMOTE_RESOURCE_LINK_TRANSFER_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
