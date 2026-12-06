#!/usr/bin/env python3
"""Paired same-resource local/remote contrasts and exact popularity-class reference.
Exchange resource labels within equal-degree classes; not an independent-network null.
"""
import argparse,collections,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import external_resource_niche_remote_link_transfer as remote
from external_resource_niche_remote_link_transfer import (
    ROOT,PARENT,PORTFOLIO,PREV,load_pinned,corrected_traits,hair_table,matrix,
    scope,components,prepare_network,BASE,SOURCES,download,make_sites,support,
    bank,profiles,rms,sor,choose,MODES,EPS,load_geo,geographic_sites,named,donors,metrics)
from external_resource_niche_portfolio_transfer import site_weights

RECEIPT=ROOT/"results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json"
ORIGINAL=remote.METRICS
EXTRA=("focal_same_resources","focal_degree_reference","focal_identity_residual",
       "remote_degree_reference","remote_identity_residual","paired_remote_minus_focal",
       "paired_reference_difference","paired_residual_difference","focal_mobile","remote_mobile")
COLS=ORIGINAL+EXTRA
IX={k:i for i,k in enumerate(COLS)}

def popularity(s):
    # Plant degree in the original complete-trait induced network, zero
    # for plant names observed only with other validated visitors.
    d=collections.Counter(p for hosts in s["local"].values() for p in hosts)
    assert set(d)<=s["resource_records"]
    return dict(d)

def reference(universe,u,degree):
    assert u and u<=universe
    counts=collections.Counter(degree.get(p,0) for p in universe)
    targets=collections.Counter(degree.get(p,0) for p in u)
    mobile={k for k,n in counts.items() if 0<targets[k]<n}
    w={p:targets[degree.get(p,0)]/counts[degree.get(p,0)]/len(u) for p in universe}
    assert abs(sum(w.values())-1)<1e-9
    return universe,degree,counts,mobile,w

def expected(covered,ref):
    un,degree,counts,mobile,w=ref
    covered=covered&un
    v=sum(w[p] for p in sorted(covered))
    c=collections.Counter(degree.get(p,0) for p in covered)
    movable=any(0<c[k]<counts[k] for k in mobile)
    assert -EPS<=v<=1+EPS
    return v,float(movable)

def evaluate(anchor,cands,train,focal,ds,traits):
    f=focal["local"][anchor];t=train[anchor];local=focal["local"]
    degree={s:len(local[s]) for s in cands}
    d={s:rms(traits[anchor],traits[s]) for s in cands}
    sim={s:sor(t,train[s]) for s in cands}
    strata=collections.defaultdict(list)
    for a,b in itertools.combinations(cands,2):
        strata[tuple(sorted([degree[a],degree[b]]))].append((a,b))
    refs=[(reference(f,u,focal["popularity"]),reference(s["resource_records"],u,s["popularity"])) for s,u in ds]
    out=[]
    for pp in strata.values():
        if len(pp)<2:continue
        scores=[];vals=[]
        for a,b in pp:
            tr=len(t&(train[a]|train[b]))/len(t);dd=(d[a]+d[b])/2
            scores.append([0.,-dd,(sim[a]+sim[b])/2,tr])
            la,lb=local[a],local[b];v=[];extra=[]
            for (s,u),(fr,rr) in zip(ds,refs):
                ra=s["local"].get(a,frozenset());rb=s["local"].get(b,frozenset())
                base=metrics(u,la,lb,s,ra,rb);v.append(np.r_[float(bool(ra or rb)),base])
                fl=len(u&(la|lb))/len(u);re=float(base[1])
                fe,fm=expected(la|lb,fr);rrv,rm=expected(ra|rb,rr)
                extra.append([fl,fe,fl-fe,rrv,re-rrv,re-fl,rrv-fe,(re-rrv)-(fl-fe),fm,rm])
            vals.append([len(f&(la|lb))/len(f),*np.mean(v,axis=0),tr,dd,*np.mean(extra,axis=0)])
        scores=np.asarray(scores);vals=np.asarray(vals)
        picks=[choose(scores[:,i],m) for i,m in enumerate(MODES)]
        ans=np.array([vals[ix].mean(0) for ix in picks])
        identities(ans)
        assert ans[3,IX["training_union"]]+EPS>=max(ans[:3,IX["training_union"]])
        out.append((ans,len(pp)))
    return out

def identities(x):
    c=lambda k:x[...,IX[k]]
    for err in (c("remote_links")-c("remote_mask")-c("new_links")+c("mask_only"),
                c("focal_same_resources")-c("focal_degree_reference")-c("focal_identity_residual"),
                c("remote_links")-c("remote_degree_reference")-c("remote_identity_residual"),
                c("paired_remote_minus_focal")-c("remote_links")+c("focal_same_resources"),
                c("paired_remote_minus_focal")-c("paired_reference_difference")-c("paired_residual_difference")):
        assert np.max(np.abs(err))<1e-9

def build(sites,b,traits,excluded):
    sites=[s for s in sites if s["group"] not in excluded]
    cache={};out=[];flow=collections.Counter()
    for s in sites:
        k=frozenset(excluded|{s["group"]})
        if k not in cache:cache[k]=profiles(b,k)
        anchor_pool=[x for x in s["bits"] if x in cache[k]]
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
                z=evaluate(x,cand,p,s,ds,traits)
                if not z:flow["no_matched_portfolio"]+=1;continue
                units.append({"group":g,"vals":np.mean([r[0] for r in z],axis=0),
                              "strata":len(z),"portfolios":sum(r[1] for r in z),
                              "donor_webs":tuple(a["key"] for a,u in ds),
                              "donor_blocks":tuple(a["block"] for a,u in ds),
                              "shared_resource_counts":tuple(len(u) for a,u in ds)})
            if units:anchors.append({"anchor":x,"units":units})
        if anchors:out.append(s|{"anchors":anchors})
    return out,dict(flow)

def aggregate(ss,repeat):
    if not ss:return None
    rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
    v=np.zeros((len(MODES),len(COLS)))
    for s,w in zip(ss,site_weights(ss)):
        a=s["anchors"];wt=np.array([1/rec[x["anchor"]] for x in a]) if repeat else np.ones(len(a))
        v+=w*np.average([np.mean([u["vals"] for u in x["units"]],axis=0) for x in a],axis=0,weights=wt)
    identities(v)
    return v

def delete_component(ss,g):
    out=[]
    for s in ss:
        if s["group"]==g:continue
        a=[]
        for x in s["anchors"]:
            u=[u for u in x["units"] if u["group"]!=g]
            if u:a.append(x|{"units":u})
        if a:out.append(s|{"anchors":a})
    return out

def assess(ss,repeat,prior):
    # Original panel is generic in the metric names. Temporarily extend
    # only this process's labels; original metric order and checks unchanged.
    assert remote.METRICS==ORIGINAL
    try:
        remote.METRICS=COLS
        z=remote.panel(ss,repeat)
    finally:remote.METRICS=ORIGINAL
    assert z["support"]==prior["support"] and z["status"]==prior["status"],"parent support mismatch"
    if z["status"]!="descriptive":return z
    for mode in MODES:
        assert np.allclose([z["means"][mode][k] for k in ORIGINAL],
                           [prior["means"][mode][k] for k in ORIGINAL],rtol=0,atol=1e-10),"parent result mismatch"
    v=aggregate(ss,repeat)
    for mode,row in zip(MODES,v):assert np.allclose(list(z["means"][mode].values()),row,rtol=0,atol=1e-10)
    # Nontrivial support for this exact conditional reference, separately
    # from the original empirical contrast. Keep raw results on failure.
    mobil={}
    for k in ("focal_mobile","remote_mobile"):
        j=IX[k]
        sites=[s for s in ss if any(u["vals"][0,j]>EPS for a in s["anchors"] for u in a["units"])]
        mass=float(v[0,j])
        groups=len({s["group"] for s in sites})
        mobil[k]={"uniform_weighted_fraction":mass,"webs_with_any":len(sites),"focal_groups_with_any":groups,
                  "passes":bool(mass>=.10 and len(sites)>=30 and groups>=10)}
    z["identity_reference_mobility"]=mobil
    z["identity_reference_status"]="descriptive" if all(q["passes"] for q in mobil.values()) else "insufficient_mobility"
    # Delete a component in BOTH evaluation roles on the fixed comparisons.
    # Do not refit already frozen training banks, not an independent CI.
    groups=sorted({s["group"] for s in ss}|{u["group"] for s in ss for a in s["anchors"] for u in a["units"]})
    rows=[]
    for g in groups:
        x=aggregate(delete_component(ss,g),repeat)
        if x is not None:rows.append(np.array([x[2]-x[1],x[3]-x[1],x[3]-x[2]]))
    z["both_role_component_deletion_valid"]=len(rows);z["both_role_component_deletion_required"]=len(groups)
    if len(rows)==len(groups):
        x=np.array(rows);z["both_role_component_deletion_ranges"]={
            k:{m:[float(a),float(b)] for m,a,b in zip(COLS,l,h)}
            for k,l,h in zip(remote.CONTRASTS,x.min(0),x.max(0))}
    return z

def self_test():
    # Exhaustive permutation in two popularity strata; the reference is
    # exact, including the focal case conditioning on anchor's host set.
    un=frozenset("abcdef");u=frozenset("ad");deg={x:1 if x in "abc" else 2 for x in un}
    covered=frozenset("abde")
    e,m=expected(covered,reference(un,u,deg))
    sims=[]
    for a in itertools.permutations("abc"):
        for b in itertools.permutations("def"):
            mp=dict(zip("abcdef",a+b));sims.append(len({mp[x] for x in covered}&u)/len(u))
    assert np.isclose(e,np.mean(sims)) and m==1.
    e,m=expected(frozenset("abc"),reference(un,u,deg));assert np.isclose(e,.5) and m==0.
    assert expected(frozenset(),reference(un,u,deg))==(0.,0.)
    e,m=expected(un,reference(un,u,deg));assert abs(e-1.)<1e-12 and m==0.
    print("FD_SHARED_RESOURCE_IDENTITY_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PARENT.read_text())["result"];prev=json.loads(PORTFOLIO.read_text())["result"];geo=json.loads(PREV.read_text())["result"];ref=json.loads(RECEIPT.read_text())["result"]
    tax,m,_,pins=load_pinned();assert pins==old["trait_pins"]==prev["source_pins"]==geo["trait_pins"]==ref["trait_pins"]
    itd,_=corrected_traits(m,"bee");hl,_=hair_table(m,"hair_length");hd,_=hair_table(m,"hair_density")
    traits,Z,ma=matrix([itd,hl,hd]);assert len(traits)==368 and np.allclose(ma["source_axis_correlation"],old["source_scaling"]["source_axis_correlation"])
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert npins==old["network_pins"]==prev["network_pins"]==geo["network_pins"]==ref["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites(net,tax,traits,mp);assert support(sites)==old["support"]==prev["parent_support"] and flow==old["flow"]
    b,ba=bank(net,tax,traits,mp);assert ba==prev["bank"]==ref["bank"]
    pools,index,centers,rec=load_geo(tax,itd,pins);sites,gflow=geographic_sites(sites,pools,index,centers);assert gflow==geo["geo_flow"]==ref["parent_geo_flow"]
    sites=named(sites,net,tax,traits)
    for s in sites:s["popularity"]=popularity(s)
    out={"trait_pins":pins,"network_pins":npins,"geo_source_receipt":rec,"bank":ba,"parent_geo_flow":gflow,"panels":{},
         "scope":"Paired same-resource local/remote comparisons and exact equal-popularity label exchange reference conditioning on candidate union counts. Descriptive, not causal, not independent replication, not effective pollination."}
    for label,exc in (("validation",set()),("strict",disc)):
        ss,fl=build(sites,b,traits,exc)
        prior=ref["panels"][label]["False"];assert fl==prior["flow"]
        out["panels"][label]={"flow":fl,"equal_anchor":assess(ss,False,prior["equal_anchor"]),
                              "inverse_anchor_recurrence":assess(ss,True,prior["inverse_anchor_recurrence"])}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_SHARED_RESOURCE_IDENTITY_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
