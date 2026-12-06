#!/usr/bin/env python3
"""Distinguish remote candidate recording from resource identity coverage.
Retrospective exact roster-pattern conditioning; not prospective prediction.
"""
import argparse,collections,itertools,json,math
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
import external_resource_niche_remote_link_transfer as remote
from external_resource_niche_remote_link_transfer import (
    ROOT,PARENT,PORTFOLIO,PREV,load_pinned,corrected_traits,hair_table,matrix,
    scope,components,prepare_network,BASE,SOURCES,download,make_sites,support,
    bank,profiles,rms,sor,choose,MODES,EPS,load_geo,geographic_sites,named,donors,metrics,panel)

RECEIPT=ROOT/"results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json"
MATCHES=("record_breadth","exact_remote_roster","both")
# The score rules themselves remain exactly those of PR127.
def training_breadth(bank,p,exclude):
    return {s:(int(math.log2(len(hosts))),int(math.log2(sum(g not in exclude for g in bank[s]))))
            for s,hosts in p.items()}

def pair_key(a,b,degree,pattern,breadth,mode):
    def signature(s):
        k=(degree[s],)
        if mode in ("exact_remote_roster","both"):k+=(pattern[s],)
        if mode in ("record_breadth","both"):k+=breadth[s]
        return k
    return tuple(sorted((signature(a),signature(b))))

def evaluate(anchor,cands,train,focal,ds,traits,breadth,mode):
    f=focal["local"][anchor];t=train[anchor];local=focal["local"]
    degree={s:len(local[s]) for s in cands}
    d={s:rms(traits[anchor],traits[s]) for s in cands}
    sim={s:sor(t,train[s]) for s in cands}
    # Complete vector of candidate record flags in the original fixed,
    # ordered donor webs; no information on which resource was used.
    # The pair signature is unordered but binds each flag vector to its degree.
    pattern={s:tuple(int(s in web["local"]) for web,u in ds) for s in cands}
    strata=collections.defaultdict(list)
    for a,b in itertools.combinations(cands,2):
        k=pair_key(a,b,degree,pattern,breadth,mode)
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
                ra=s["local"].get(a,frozenset());rb=s["local"].get(b,frozenset())
                v.append(np.r_[float(bool(ra or rb)),metrics(u,la,lb,s,ra,rb)])
            vals.append([len(f&(la|lb))/len(f),*np.mean(v,axis=0),tr,dd])
        scores=np.asarray(scores);vals=np.asarray(vals)
        if mode in ("exact_remote_roster","both"):
            assert np.ptp(vals[:,1])<EPS
        picks=[choose(scores[:,i],m) for i,m in enumerate(MODES)]
        ans=np.array([vals[ix].mean(0) for ix in picks])
        assert np.max(np.abs(ans[:,3]-ans[:,2]-ans[:,5]+ans[:,4]))<1e-9
        assert ans[3,-2]+EPS>=max(ans[:3,-2])
        out.append((ans,len(pp)))
    return out

def build(sites,b,traits,excluded,mode):
    sites=[s for s in sites if s["group"] not in excluded]
    cache={};breadth_cache={};out=[];flow=collections.Counter()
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
                if k not in breadth_cache:breadth_cache[k]=training_breadth(b,p,k)
                cand=[y for y in s["bits"] if y!=x and y in p]
                z=evaluate(x,cand,p,s,ds,traits,breadth_cache[k],mode)
                if not z:flow["no_matched_portfolio"]+=1;continue
                units.append({"group":g,"vals":np.mean([r[0] for r in z],axis=0),
                              "strata":len(z),"portfolios":sum(r[1] for r in z),
                              "donor_webs":tuple(a["key"] for a,u in ds),
                              "donor_blocks":tuple(a["block"] for a,u in ds),
                              "shared_resource_counts":tuple(len(u) for a,u in ds)})
            if units:anchors.append({"anchor":x,"units":units})
        if anchors:out.append(s|{"anchors":anchors})
    return out,dict(flow)

def self_test():
    # Equal marginal occurrence counts do not imply identical donor patterns.
    d={s:2 for s in "abcd"}
    p={"a":(1,0),"b":(0,1),"c":(1,0),"d":(0,1)}
    br={"a":(1,1),"b":(2,1),"c":(1,1),"d":(3,1)}
    assert pair_key("a","b",d,p,br,"exact_remote_roster")==pair_key("c","d",d,p,br,"exact_remote_roster")
    assert pair_key("a","b",d,p,br,"exact_remote_roster")!=pair_key("a","c",d,p,br,"exact_remote_roster")
    assert pair_key("a","b",d,p,br,"both")!=pair_key("c","d",d,p,br,"both")
    assert pair_key("a","b",d,p,br,"both")==pair_key("b","a",d,p,br,"both")
    b={"a":{"g1":frozenset([1,2]),"g2":frozenset([3]),"g3":frozenset([4,5,6,7,8])}}
    ex={"g3"};t=profiles(b,ex);assert training_breadth(b,t,ex)=={"a":(1,1)}
    print("FD_REMOTE_MATCHED_RESOURCE_IDENTITY_SELF_TEST_PASS",flush=True)

def verify_parent(sites,b,traits,tax,excluded,prior):
    ss,fl=remote.build(sites,b,traits,tax,excluded,False)
    assert fl==prior["flow"],"parent flow mismatch"
    for k,w in (("equal_anchor",False),("inverse_anchor_recurrence",True)):
        a=panel(ss,w);old=prior[k]
        assert a["support"]==old["support"] and a["status"]==old["status"]
        if a["status"]=="descriptive":
            for mode in MODES:
                assert np.allclose(list(a["means"][mode].values()),list(old["means"][mode].values()),rtol=0,atol=1e-10)
    return {"flow":fl,"support":prior["equal_anchor"]["support"],"means_replayed":True}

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
    sites=named(sites,net,tax,traits);fam=tax.set_index("name").family.to_dict()
    out={"parent_geo_flow":gflow,"trait_pins":pins,"network_pins":npins,"geo_source_receipt":rec,"bank":ba,"panels":{},"parent_replay":{},
         "scope":"Retrospective exact remote record-pattern and coarse training record-breadth matching. Conditional recorded resource identity coverage, not prospective prediction or a causal response."}
    for label,exc in (("validation",set()),("strict",disc)):
        out["parent_replay"][label]=verify_parent(sites,b,traits,fam,exc,ref["panels"][label]["False"])
        out["panels"][label]={}
        for mode in MATCHES:
            ss,fl=build(sites,b,traits,exc,mode)
            z={"flow":fl,"equal_anchor":panel(ss,False),"inverse_anchor_recurrence":panel(ss,True)}
            if mode in ("exact_remote_roster","both"):
                for k in ("equal_anchor","inverse_anchor_recurrence"):
                    if z[k]["status"]=="descriptive":
                        assert max(abs(x["remote_candidate_any"]) for x in z[k]["contrasts"].values())<1e-10
            out["panels"][label][mode]=z
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_REMOTE_MATCHED_RESOURCE_IDENTITY_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
