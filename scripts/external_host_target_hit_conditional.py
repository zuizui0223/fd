#!/usr/bin/env python3
"""New retrospective network-only exact target-hit matching diagnostic.
Imports the frozen PR131 data admission/weighting helpers, not its completed analysis.
No morphology frame, no empirical rerun of PR131 or PR125-127.
"""
import argparse, collections, itertools, json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_host_portfolio_fixed_marginals import (
    ROOT, EPS, MAX_CANDIDATES, h, roster, profiles, donor_groups, weights,
    BASE, SOURCES, download, scope, components, prepare_network,
)

PARENT = ROOT / "results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
COLS = ("train_sum", "train_union", "train_double",
        "remote_sum", "remote_union", "remote_double",
        "focal_sum", "focal_union", "focal_double",
        "remote_minus_focal_union", "remote_any")
# Two fixed nested diagnostic conditions. No tuning or alternative donor frames.
MODES = ("remote_target_hits", "both_context_target_hits")
RULES = ("individual_uniform", "joint")

def evaluate(anchor, cands, train, focal, ds):
    t = train[anchor]
    local = focal["local"]
    # Target-specific realized hit counts for each selected donor opportunity.
    remote = {a: tuple(w["local"].get(a, frozenset()) for w,u in ds) for a in cands}
    hits = {a: len(t & train[a]) for a in cands}
    rd = {a: tuple(map(len, remote[a])) for a in cands}
    flags = {a: tuple(int(n>0) for n in rd[a]) for a in cands}
    uh = {a: tuple(len(u & ra) for (w,u),ra in zip(ds,remote[a])) for a in cands}
    fh = {a: tuple(len(u & local[a]) for w,u in ds) for a in cands}
    sig = {a: (len(local[a]), flags[a], hits[a], rd[a], uh[a]) for a in cands}
    bank = {m: collections.defaultdict(list) for m in MODES}
    for a,b in itertools.combinations(cands,2):
        if not any(x or y for x,y in zip(flags[a],flags[b])):
            continue
        tr_double = len(t & train[a] & train[b])
        tr_sum = hits[a]+hits[b]
        tr_union = tr_sum-tr_double
        assert tr_union == len(t & (train[a] | train[b]))
        v=[]
        for i,(w,u) in enumerate(ds):
            ra,rb=remote[a][i],remote[b][i]
            n=len(u)
            R=len(u & (ra|rb))/n
            D=len(u & ra & rb)/n
            T=(uh[a][i]+uh[b][i])/n
            F=len(u & (local[a]|local[b]))/n
            FD=len(u & local[a] & local[b])/n
            FT=(fh[a][i]+fh[b][i])/n
            assert abs(T-R-D)<EPS and abs(FT-F-FD)<EPS
            v.append((tr_sum/len(t),tr_union/len(t),tr_double/len(t),
                      T,R,D,FT,F,FD,R-F,float(bool(ra or rb))))
        row=np.mean(v,axis=0)
        for mode in MODES:
            pair=(sig[a],sig[b]) if mode=="remote_target_hits" else (sig[a]+(fh[a],),sig[b]+(fh[b],))
            bank[mode][tuple(sorted(pair))].append((tr_union,row))
    ans={}
    for mode, groups in bank.items():
        ans[mode]=[]
        for rows in groups.values():
            if len(rows)<2: continue
            scores=np.array([r[0] for r in rows],dtype=int)
            z=np.array([r[1] for r in rows],dtype=float)
            assert np.ptp(z[:,0])<EPS and np.ptp(z[:,3])<EPS and np.ptp(z[:,10])<EPS
            if mode=="both_context_target_hits": assert np.ptp(z[:,6])<EPS
            chosen=z[scores==scores.max()]
            v=np.array([z.mean(0),chosen.mean(0)])
            assert v[1,1]+EPS>=v[0,1]
            assert np.max(np.abs(v[:,0]-v[:,1]-v[:,2]))<EPS
            assert np.max(np.abs(v[:,3]-v[:,4]-v[:,5]))<EPS
            assert np.max(np.abs(v[:,6]-v[:,7]-v[:,8]))<EPS
            assert np.max(np.abs(v[:,9]-v[:,4]+v[:,7]))<EPS
            assert abs((v[1,4]-v[0,4])+(v[1,5]-v[0,5]))<EPS
            if mode=="both_context_target_hits":
                assert abs((v[1,7]-v[0,7])+(v[1,8]-v[0,8]))<EPS
            train_var=bool(np.ptp(scores)>0)
            remote_var=bool(np.ptp(z[:,5])>EPS)
            focal_var=bool(np.ptp(z[:,8])>EPS)
            ans[mode].append((v,len(rows),np.array([train_var,remote_var,train_var and remote_var,
                                                    focal_var,train_var and focal_var],float)))
    return ans

INFO=("training_varies","remote_overlap_varies","training_and_remote_vary",
      "focal_overlap_varies","training_and_focal_vary")

def build(sites,bank,excluded):
    sites=[s for s in sites if s["group"] not in excluded]
    cache={}; out={m:[] for m in MODES}; flow=collections.Counter()
    for index,s in enumerate(sites):
        k=frozenset(excluded|{s["group"]})
        if k not in cache: cache[k]=profiles(bank,k)
        pool=[x for x in s["local"] if x in cache[k] and len(s["local"][x])>=2]
        bymode={m:[] for m in MODES}
        for x in sorted(pool):
            flow["candidate_anchors"]+=1
            gs=donor_groups(s,x,sites)
            if not gs:flow["no_donor_opportunity"]+=1;continue
            units={m:[] for m in MODES}
            for g,ds in gs.items():
                k=frozenset(excluded|{s["group"],g})
                if k not in cache:cache[k]=profiles(bank,k)
                p=cache[k]
                if x not in p:flow["anchor_no_training_profile"]+=1;continue
                cand=sorted((y for y in s["local"] if y!=x and y in p),
                            key=lambda y:h(s["key"],x,g,y))[:MAX_CANDIDATES]
                if len(cand)<3:flow["below_three_candidates"]+=1;continue
                z=evaluate(x,cand,p,s,ds)
                for m,rows in z.items():
                    if not rows:flow[m+"_no_matched_strata"]+=1;continue
                    units[m].append({"group":g,"vals":np.mean([v[0] for v in rows],axis=0),
                        "strata":len(rows),"portfolios":sum(v[1] for v in rows),
                        "info":np.mean([v[2] for v in rows],axis=0),
                        "informative_strata":[int(q) for q in np.sum([v[2] for v in rows],axis=0)],
                        "donor_webs":tuple(w["key"] for w,u in ds),
                        "donor_blocks":tuple(w["block"] for w,u in ds)})
            for m,v in units.items():
                if v:bymode[m].append({"anchor":x,"units":v})
        for m,a in bymode.items():
            if a:out[m].append(s|{"anchors":a})
        if index%100==0:print("FD_TARGET_HIT_PROGRESS",index,len(sites),flush=True)
    return out,dict(flow)

def summarize(sites,repeat,mode):
    groups=sorted({s["group"] for s in sites})
    ns={a["anchor"] for s in sites for a in s["anchors"]}
    units=[u for s in sites for a in s["anchors"] for u in a["units"]]
    q={"focal_webs":len(sites),"focal_groups":len(groups),"focal_blocks":len({s["block"] for s in sites}),
       "donor_webs":len({w for u in units for w in u["donor_webs"]}),
       "donor_groups":len({u["group"] for u in units}),"donor_blocks":len({b for u in units for b in u["donor_blocks"]}),
       "anchor_species":len(ns),"anchor_genera":len({s.split()[0] for s in ns}),
       "web_anchor_units":sum(len(s["anchors"]) for s in sites),
       "anchor_donor_group_units":len(units),"matched_strata":sum(u["strata"] for u in units),
       "candidate_portfolio_rows":sum(u["portfolios"] for u in units)}
    out={"status":"insufficient_support","support":q,
         "unweighted_informative_strata":{k:sum(u["informative_strata"][i] for u in units) for i,k in enumerate(INFO)}}
    def mean(ss):
        if not ss:return None
        rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
        v=np.zeros((len(RULES),len(COLS))); info=np.zeros(len(INFO))
        for s,w in zip(ss,weights(ss)):
            aa=s["anchors"];wt=np.array([1/rec[a["anchor"]] for a in aa]) if repeat else np.ones(len(aa))
            v+=w*np.average([np.mean([u["vals"] for u in a["units"]],axis=0) for a in aa],axis=0,weights=wt)
            info+=w*np.average([np.mean([u["info"] for u in a["units"]],axis=0) for a in aa],axis=0,weights=wt)
        assert np.ptp(v[:,0])<EPS and np.ptp(v[:,3])<EPS and np.ptp(v[:,10])<EPS
        assert np.max(np.abs(v[:,3]-v[:,4]-v[:,5]))<EPS
        if mode=="both_context_target_hits": assert np.ptp(v[:,6])<EPS
        return v,info
    # Always report identifiability/support, but no effect if the old gates fail.
    z=mean(sites)
    if z is not None: out["weighted_informative_fraction"]=dict(zip(INFO,map(float,z[1])))
    if not(q["focal_webs"]>=30 and q["donor_webs"]>=30 and q["focal_groups"]>=10 and q["donor_groups"]>=10
           and q["focal_blocks"]>=12 and q["donor_blocks"]>=12 and q["anchor_species"]>=50
           and q["anchor_genera"]>=20 and q["anchor_donor_group_units"]>=100):
        return out
    v,info=z
    if info[0]<.10:return out|{"status":"insufficient_training_score_variation"}
    def delete(g):
        ss=[]
        for s in sites:
            if s["group"]==g:continue
            aa=[]
            for a in s["anchors"]:
                u=[u for u in a["units"] if u["group"]!=g]
                if u:aa.append(a|{"units":u})
            if aa:ss.append(s|{"anchors":aa})
        return ss
    def contrast(x):return x[1]-x[0]
    allgroups=sorted(set(groups)|{u["group"] for u in units})
    loo=[contrast(z[0]) for g in allgroups if (z:=mean(delete(g))) is not None]
    blocks=sorted({s["block"] for s in sites})
    lb=[contrast(z[0]) for b in blocks if (z:=mean([s for s in sites if s["block"]!=b])) is not None]
    def ranges(a):
        z=np.array(a)
        return {m:[float(l),float(h)] for m,l,h in zip(COLS,z.min(0),z.max(0))}
    out.update(status="descriptive",means={m:dict(zip(COLS,map(float,r))) for m,r in zip(RULES,v)},
               joint_minus_individual_uniform=dict(zip(COLS,map(float,contrast(v)))),
               both_role_component_deletions=len(loo),required_component_deletions=len(allgroups),
               focal_block_deletions=len(lb),required_block_deletions=len(blocks))
    if len(loo)==len(allgroups):out["both_role_component_deletion_ranges"]=ranges(loo)
    if len(lb)==len(blocks):out["focal_block_deletion_ranges"]=ranges(lb)
    return out

def self_test():
    t={k:frozenset(v) for k,v in {"a":[1,2,3,4],"b":[1,2],"c":[1,2],"d":[3,4]}.items()}
    f={"local":t}; donor={"local":{k:t[k] for k in ("b","c","d")}}
    z=evaluate("a",["b","c","d"],t,f,[(donor,t["a"])])
    for mode in MODES:
        assert len(z[mode])==1
        v,n,info=z[mode][0]
        assert n==3 and np.allclose(info,np.ones(5))
        assert np.allclose(v[:,3],1.) and np.allclose(v[:,4],[5/6,1.])
        assert np.allclose(v[:,5],[1/6,0.]) and np.allclose(v[:,7],[5/6,1.])
    # Distinct realized target margins do not pool, even at equal total degree.
    d={"local":{"b":frozenset([1,2]),"c":frozenset([1,2]),"d":frozenset([1,9])}}
    z=evaluate("a",["b","c","d"],t,f,[(d,t["a"])])
    for mode in MODES:
        # The mixed-margin pairs (b,d) and (c,d) still share a stratum;
        # (b,c) is a singleton in a different stratum and is excluded.
        assert len(z[mode])==1
        v,n,info=z[mode][0]
        assert n==2 and np.allclose(v[0],v[1])
        assert np.allclose(v[:,3],.75) and np.allclose(v[:,4],.5)
        assert np.allclose(v[:,5],.25) and np.allclose(info,np.zeros(5))
    print("FD_TARGET_HIT_CONDITIONAL_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    prev=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as d:
        w=Path(d);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==prev["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,pa=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,na=prepare_network(raw,md,eligible_study_year=keys)
    sites,bank,flow=roster(net,mp)
    assert pa==prev["provenance_audit"] and na==prev["name_audit"] and flow==prev["flow"]
    print("FD_TARGET_HIT_SOURCE_VERIFIED",json.dumps(flow),flush=True)
    out={"parent_receipt_commit":"45c1999b209fef681212ffe52355c92b0516e606","network_pins":pins,"provenance_audit":pa,
         "name_audit":na,"flow":flow,"panels":{},
         "scope":"New outcome-conditioned exact target-hit diagnostic in PR131 network-only source frame; no morphology comparator or causal transfer claim."}
    for label,exc in (("validation",set()),("strict",disc)):
        z,fl=build(sites,bank,exc);out["panels"][label]={"flow":fl,"conditions":{}}
        for m,ss in z.items():out["panels"][label]["conditions"][m]={str(k):summarize(ss,k,m) for k in (False,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_TARGET_HIT_CONDITIONAL_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
