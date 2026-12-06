#!/usr/bin/env python3
"""Held-provenance resource identity portfolio transfer; conditional on local roster/degree.
Distinct endpoint, not a rescue of failed multivariate prediction.
"""
import argparse,collections,itertools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_bee_multitrait_resource_niche import (
    ROOT,RECEIPT,load_pinned,corrected_traits,hair_table,matrix,
    scope,components,prepare_network,BASE,SOURCES,PLANT,download,name,make_sites,support,site_weights)

PARENT=ROOT/"results/20261203_regional_lineage_shock/bee_multitrait_resource_niche_verified_job_log.json"
MIN_GROUPS=10
MIN_DONOR_GROUPS=2
MIN_HOSTS=3
MODES=("uniform","morphology","individual_niche","joint_niche")
METRICS=("coverage","double_coverage","candidate_overlap","training_joint_coverage","training_mean_distance")
EPS=1e-10

def bank(net,tax,traits,mp):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(traits)&net.name.map(fm).eq(net.family)].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)].copy()
    q["group"]=q.Study_id.map(mp);assert q.group.notna().all()
    e=q[["name","group","plant"]].drop_duplicates()
    b=collections.defaultdict(dict)
    for (s,g),z in e.groupby(["name","group"]):b[s][g]=frozenset(z.plant)
    return dict(b),{"links":len(e),"species":len(b),"plants":int(e.plant.nunique()),"groups":int(e.group.nunique())}

def profiles(b,excluded):
    p={}
    for s,gs in b.items():
        z=[v for g,v in gs.items() if g not in excluded]
        if len(z)<MIN_DONOR_GROUPS:continue
        u=frozenset().union(*z)
        if len(u)>=MIN_HOSTS:p[s]=u
    return p

def sor(x,y):
    return 2*len(x&y)/(len(x)+len(y))
def rms(x,y):
    return float(np.sqrt(np.mean((x-y)**2)))
def choose(scores,mode):
    v=np.asarray(scores,float)
    if mode=="uniform":return np.arange(len(v))
    x=np.max(v)
    return np.flatnonzero(np.isclose(v,x,rtol=0,atol=EPS))

def evaluate(anchor,cands,train,local,traits,degree,taxa,match_taxonomy=False):
    """All candidate pairs in exact local-degree strata. No focal held-out plant identities used in selection."""
    t=train[anchor];f=local[anchor]
    assert f
    d={s:rms(traits[anchor],traits[s]) for s in cands}
    sim={s:sor(t,train[s]) for s in cands}
    grp=collections.defaultdict(list)
    for a,b in itertools.combinations(cands,2):
        k=tuple(sorted([degree[a],degree[b]]))
        if match_taxonomy:
            k+=tuple(sorted([int(taxa[a]==taxa[anchor]),int(taxa[b]==taxa[anchor])]))
        grp[k].append((a,b))
    strata=[]
    for key,pp in grp.items():
        if len(pp)<2:continue
        # Candidate selection is based only on the outside-provenance host
        # sets, fixed measured morphology and given local degree/roster.
        scores=[];values=[]
        for a,b in pp:
            j=len(t&(train[a]|train[b]))/len(t)
            scores.append([0.,-(d[a]+d[b])/2,(sim[a]+sim[b])/2,j])
            la,lb=local[a],local[b]
            values.append([len(f&(la|lb))/len(f),len(f&la&lb)/len(f),sor(la,lb),j,(d[a]+d[b])/2])
        scores=np.asarray(scores);values=np.asarray(values)
        pick={m:choose(scores[:,i],m) for i,m in enumerate(MODES)}
        ans=np.array([values[pick[m]].mean(0) for m in MODES])
        # Training objective union optimization cannot be worse than another selected portfolio.
        assert ans[3,3]+EPS>=max(ans[:3,3])
        distinct=float(set(pick["morphology"])!=set(pick["joint_niche"]))
        strata.append({"vals":ans,"distinct":distinct,"portfolios":len(pp)})
    return strata

def run_sites(sites,b,traits,taxa,excluded_groups,match_taxonomy):
    cache={};out=[];flow=collections.Counter()
    for s in sites:
        if s["group"] in excluded_groups:continue
        if s["group"] not in cache:cache[s["group"]]=profiles(b,excluded_groups|{s["group"]})
        p=cache[s["group"]]
        # make_sites uses sorted exact bee labels in a; all unordered pairs recover same roster.
        bs=sorted({n for a in s["ids"] for n in a})
        a=s["a"];assert len(bs)==len(a)
        loc={n:frozenset(np.flatnonzero(row).tolist()) for n,row in zip(bs,a)}
        deg={n:len(v) for n,v in loc.items()}
        cand=[n for n in bs if n in p]
        flow["candidate_webs"]+=1;flow["roster_members"]+=len(bs);flow["donor_eligible_roster_members"]+=len(cand)
        anchors=[]
        for x in cand:
            v=evaluate(x,[y for y in cand if y!=x],p,loc,traits,deg,taxa,match_taxonomy)
            if not v:continue
            anchors.append({"anchor":x,"vals":np.mean([z["vals"] for z in v],axis=0),
                            "distinct":float(np.mean([z["distinct"] for z in v])),
                            "strata":len(v),"portfolios":sum(z["portfolios"] for z in v)})
        if not anchors:continue
        out.append(s|{"anchors":anchors})
    return out,dict(flow)

def panel(sites,repeat):
    ns={a["anchor"] for s in sites for a in s["anchors"]}
    groups=sorted({s["group"] for s in sites})
    q={"webs":len(sites),"groups":len(groups),"anchor_species":len(ns),
       "anchor_genera":len({s.split()[0] for s in ns}),
       "web_anchor_units":sum(len(s["anchors"]) for s in sites),
       "matched_strata":sum(a["strata"] for s in sites for a in s["anchors"]),
       "candidate_portfolio_rows":sum(a["portfolios"] for s in sites for a in s["anchors"])}
    out={"status":"insufficient_support","support":q}
    if not (q["webs"]>=30 and q["groups"]>=10 and q["anchor_species"]>=50 and q["anchor_genera"]>=20 and q["web_anchor_units"]>=100):return out
    def means(ss):
        rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
        ans=np.zeros((len(MODES),len(METRICS)));diff=0.
        for s,w in zip(ss,site_weights(ss)):
            z=s["anchors"];v=np.array([1/rec[a["anchor"]] for a in z]) if repeat else np.ones(len(z))
            v/=v.sum()
            ans+=w*np.average(np.array([a["vals"] for a in z]),axis=0,weights=v)
            diff+=w*float(np.average([a["distinct"] for a in z],weights=v))
        return ans,diff
    m,d=means(sites)
    deltas=lambda m:np.array([m[2,0]-m[1,0],m[3,0]-m[1,0],m[3,0]-m[2,0]])
    keys=("individual_minus_morphology","joint_minus_morphology","joint_minus_individual")
    ld=np.array([deltas(means([s for s in sites if s["group"]!=g])[0]) for g in groups])
    per=np.array([deltas(means([s for s in sites if s["group"]==g])[0]) for g in groups])
    out.update(status="descriptive",means={k:dict(zip(METRICS,map(float,v))) for k,v in zip(MODES,m)},
       contrasts=dict(zip(keys,map(float,deltas(m)))),
       deletion_ranges={k:[float(a),float(b)] for k,a,b in zip(keys,ld.min(0),ld.max(0))},
       groups_positive=dict(zip(keys,map(int,(per>EPS).sum(0)))),
       different_joint_morphology_selection_weight=d)
    return out

def self_test():
    # Three equally generalist candidates in both observed and training data.
    # Morphology picks b,c, which overlap exactly; joint niche picks b,d or c,d.
    t={"a":frozenset([1,2,3,4]),"b":frozenset([1,2,5]),"c":frozenset([1,2,5]),"d":frozenset([3,4,6])}
    l={k:v for k,v in t.items()};x={k:np.array([u,0.,0.]) for k,u in zip(t,[0,.1,.2,2.])}
    z=evaluate("a",["b","c","d"],t,l,x,{k:len(v) for k,v in l.items()},{k:"g" for k in t})
    assert len(z)==1
    assert np.isclose(z[0]["vals"][1,0],.5) and np.isclose(z[0]["vals"][3,0],1.)
    # Selection unchanged after held-out resource identity permutation.
    l2={k:frozenset(v+10 for v in z) for k,z in l.items()}
    z2=evaluate("a",["b","c","d"],t,l2,x,{k:len(v) for k,v in l2.items()},{k:"g" for k in t})
    assert np.allclose(z[0]["vals"],z2[0]["vals"])
    b={"a":{"g1":frozenset([1,2,3]),"g2":frozenset([4]),"g3":frozenset([99])}}
    assert profiles(b,{"g3"})["a"]==frozenset([1,2,3,4])
    assert not profiles(b,{"g2","g3"})
    print("FD_RESOURCE_NICHE_PORTFOLIO_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(PARENT.read_text())["result"]
    tax,m,_,pins=load_pinned();assert pins==old["trait_pins"]
    itd,_=corrected_traits(m,"bee");hl,_=hair_table(m,"hair_length");hd,_=hair_table(m,"hair_density")
    traits,Z,ma=matrix([itd,hl,hd]);assert len(traits)==368
    assert np.allclose(ma["source_axis_correlation"],old["source_scaling"]["source_axis_correlation"])
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert npins==old["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,_=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites(net,tax,traits,mp);assert support(sites)==old["support"] and flow==old["flow"]
    b,ba=bank(net,tax,traits,mp);fam=tax.set_index("name").family.to_dict()
    out={"parent_support":support(sites),"source_pins":pins,"network_pins":npins,"bank":ba,"panels":{},
         "scope":"Equal local roster and degree conditional candidate selection using other provenance host records; not actual availability, pollen transfer, realized replacement, or independent study replication."}
    for label,exc in (("validation",set()),("strict",disc)):
        out["panels"][label]={}
        for mt in (False,True):
            ss,fl=run_sites(sites,b,traits,fam,exc,mt)
            out["panels"][label][str(mt)]={"flow":fl,"equal_anchor":panel(ss,False),"inverse_anchor_recurrence":panel(ss,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_RESOURCE_NICHE_PORTFOLIO_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
