#!/usr/bin/env python3
"""Network-only resource portfolio complementarity at fixed marginal host overlap.
No morphology data, occurrence database, or substitute for PR128/129.
"""
import argparse, collections, hashlib, itertools, json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from pyproj import Transformer
from external_euppollnet_bee_loss import BASE,SOURCES,PLANT,download
from external_eupolltrait_intake import prepare_network
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components
from external_floral_replication_intake import name

ROOT=Path(__file__).resolve().parents[1]
PARENT=ROOT/"results/20261203_regional_lineage_shock/resource_niche_remote_link_transfer_verified_job_log.json"
MODES=("uniform","individual","joint")
PANELS=("roster","fixed_hits","fixed_hits_remote_degree")
COLS=("focal_shared","remote_shared","remote_minus_focal","remote_any",
      "training_individual_sum","training_union","training_shared","remote_union_size",
      "local_link_mask","new_link_fraction","mask_only_fraction")
EPS=1e-10
MAX_CANDIDATES=24
MAX_GROUPS=3
MAX_WEBS=4

def h(*x):return hashlib.sha256(repr(("fd-network-only-fixed-marginals-v1",*x)).encode()).digest()

def roster(q,mp):
    q=q.loc[q.group.eq("bee")].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)].copy()
    q["component"]=q.Study_id.map(mp);assert q.component.notna().all()
    by=collections.defaultdict(dict)
    for (s,g),z in q.groupby(["name","component"],sort=True):by[s][g]=frozenset(z.plant)
    proj=Transformer.from_crs(4326,6933,always_xy=True)
    sites=[]
    for (study,year,lat,lon),g in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        local={s:frozenset(z.plant) for s,z in g.groupby("name",sort=True)}
        plants=frozenset(g.plant)
        if len(local)<5 or len(plants)<5:continue
        x,y=proj.transform(float(lon),float(lat));assert np.isfinite([x,y]).all()
        sites.append({"key":(str(study),int(year),float(lat),float(lon)),"study":study,
          "year":int(year),"group":mp[study],"block":(int(np.floor(x/500000)),int(np.floor(y/500000))),
          "local":local,"plants":plants})
    return sites,dict(by),{"linked_rows":len(q),"bee_species":int(q.name.nunique()),"plants":int(q.plant.nunique()),
                        "groups":int(q.component.nunique()),"ambiguous_plant_labels":len(bad),"eligible_webs":len(sites),
                        "eligible_blocks":len({s["block"] for s in sites})}

def profiles(bank,excluded):
    out={}
    for s,groups in bank.items():
        z=[v for g,v in groups.items() if g not in excluded]
        if len(z)<2:continue
        p=frozenset().union(*z)
        if len(p)>=3:out[s]=p
    return out

def donor_groups(focal,anchor,sites):
    f=focal["local"][anchor];groups=collections.defaultdict(list)
    for s in sites:
        if s["group"]==focal["group"]:continue
        if max(abs(a-b) for a,b in zip(s["block"],focal["block"]))<=1:continue
        if anchor in s["local"]:continue
        u=f&s["plants"]
        if len(u)<2:continue
        groups[s["group"]].append((s,u))
    keys=sorted(groups,key=lambda g:h(focal["key"],anchor,g))[:MAX_GROUPS]
    return {g:sorted(groups[g],key=lambda z:h(focal["key"],anchor,g,z[0]["key"]))[:MAX_WEBS] for g in keys}

def signature(s,local,records,training_hits,remote_degrees,mode):
    k=(len(local[s]),records[s])
    if mode!="roster":k+=(training_hits[s],)
    if mode=="fixed_hits_remote_degree":k+=(remote_degrees[s],)
    return k

def evaluate(anchor,cands,train,focal,ds):
    t=train[anchor];loc=focal["local"]
    hits={s:len(t&train[s]) for s in cands}
    rd={s:tuple(len(web["local"].get(s,frozenset())) for web,u in ds) for s in cands}
    flags={s:tuple(int(d>0) for d in rd[s]) for s in cands}
    values=[];individual=[];joint=[];strata={k:collections.defaultdict(list) for k in PANELS}
    for a,b in itertools.combinations(cands,2):
        if not any(x or y for x,y in zip(flags[a],flags[b])):continue
        both=len(t&train[a]&train[b]);summ=hits[a]+hits[b];union=summ-both
        assert union==len(t&(train[a]|train[b]))
        indiv=summ/len(t);comb=union/len(t)
        v=[]
        for s,u in ds:
            ra=s["local"].get(a,frozenset());rb=s["local"].get(b,frozenset())
            local=u&(loc[a]|loc[b]);actual=u&(ra|rb)
            mask=u&((loc[a] if ra else frozenset())|(loc[b] if rb else frozenset()))
            fl=len(local)/len(u);re=len(actual)/len(u)
            v.append([fl,re,re-fl,float(bool(ra or rb)),indiv,comb,both/len(t),
                      len(ra|rb),len(mask)/len(u),len(actual-mask)/len(u),len(mask-actual)/len(u)])
        ix=len(values);values.append(np.mean(v,axis=0));individual.append(indiv);joint.append(comb)
        for k in PANELS:
            key=tuple(sorted((signature(a,loc,flags,hits,rd,k),signature(b,loc,flags,hits,rd,k))))
            strata[k][key].append(ix)
    if not values:return {k:[] for k in PANELS}
    values=np.array(values);individual=np.array(individual);joint=np.array(joint)
    out={}
    for mode,groups in strata.items():
        rows=[]
        for pp in groups.values():
            if len(pp)<2:continue
            p=np.array(pp,int);z=values[p]
            assert np.ptp(z[:,3])<EPS,"remote occurrence pattern not fixed"
            if mode!="roster":assert np.ptp(individual[p])<EPS
            best_i=p[np.isclose(individual[p],individual[p].max(),atol=EPS,rtol=0)]
            best_j=p[np.isclose(joint[p],joint[p].max(),atol=EPS,rtol=0)]
            ans=np.array([values[p].mean(0),values[best_i].mean(0),values[best_j].mean(0)])
            if mode!="roster":assert np.allclose(ans[0],ans[1],atol=EPS,rtol=0)
            assert ans[2,5]+EPS>=ans[:2,5].max()
            assert np.ptp(ans[:,3])<EPS
            assert np.max(abs(ans[:,2]-ans[:,1]+ans[:,0]))<EPS
            assert np.max(abs(ans[:,1]-ans[:,8]-ans[:,9]+ans[:,10]))<EPS
            rows.append((ans,len(pp),float(set(best_i)!=set(best_j))))
        out[mode]=rows
    return out

def build(sites,bank,excluded):
    sites=[s for s in sites if s["group"] not in excluded];cache={}
    out={k:[] for k in PANELS};flow=collections.Counter()
    for index,s in enumerate(sites):
        k=frozenset(excluded|{s["group"]})
        if k not in cache:cache[k]=profiles(bank,k)
        pool=[x for x in s["local"] if x in cache[k] and len(s["local"][x])>=2]
        bymode={k:[] for k in PANELS}
        for x in sorted(pool):
            flow["candidate_anchors"]+=1
            gs=donor_groups(s,x,sites)
            if not gs:flow["no_donor_opportunity"]+=1;continue
            units={k:[] for k in PANELS}
            for g,ds in gs.items():
                k=frozenset(excluded|{s["group"],g})
                if k not in cache:cache[k]=profiles(bank,k)
                p=cache[k]
                if x not in p:flow["anchor_no_training_profile"]+=1;continue
                cand=sorted((y for y in s["local"] if y!=x and y in p),
                            key=lambda y:h(s["key"],x,g,y))[:MAX_CANDIDATES]
                if len(cand)<3:flow["below_three_candidates"]+=1;continue
                z=evaluate(x,cand,p,s,ds)
                for mode,rows in z.items():
                    if not rows:flow[mode+"_no_matched_strata"]+=1;continue
                    units[mode].append({"group":g,"vals":np.mean([r[0] for r in rows],axis=0),
                        "strata":len(rows),"portfolios":sum(r[1] for r in rows),
                        "informative":float(np.mean([r[2] for r in rows])),
                        "donor_webs":tuple(a["key"] for a,u in ds),"donor_blocks":tuple(a["block"] for a,u in ds)})
            for mode,v in units.items():
                if v:bymode[mode].append({"anchor":x,"units":v})
        for mode,a in bymode.items():
            if a:out[mode].append(s|{"anchors":a})
        if index%100==0:print("FD_FIXED_MARGINAL_PROGRESS",index,len(sites),flush=True)
    return out,dict(flow)

def weights(sites):
    by=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
    for s in sites:by[s["group"]][s["study"]][s["year"]]+=1
    return [1/(len(by)*len(by[s["group"]])*len(by[s["group"]][s["study"]])*by[s["group"]][s["study"]][s["year"]]) for s in sites]

def summarize(sites,repeat):
    groups=sorted({s["group"] for s in sites})
    ns={a["anchor"] for s in sites for a in s["anchors"]}
    units=[u for s in sites for a in s["anchors"] for u in a["units"]]
    q={"focal_webs":len(sites),"focal_groups":len(groups),"focal_blocks":len({s["block"] for s in sites}),
       "donor_webs":len({w for u in units for w in u["donor_webs"]}),
       "donor_groups":len({u["group"] for u in units}),"donor_blocks":len({b for u in units for b in u["donor_blocks"]}),
       "anchor_species":len(ns),"anchor_genera":len({s.split()[0] for s in ns}),
       "web_anchor_units":sum(len(s["anchors"]) for s in sites),"anchor_donor_group_units":len(units),
       "matched_strata":sum(u["strata"] for u in units),"candidate_portfolio_rows":sum(u["portfolios"] for u in units)}
    out={"status":"insufficient_support","support":q}
    if not(q["focal_webs"]>=30 and q["donor_webs"]>=30 and q["focal_groups"]>=10 and q["donor_groups"]>=10 and q["focal_blocks"]>=12 and q["donor_blocks"]>=12 and q["anchor_species"]>=50 and q["anchor_genera"]>=20 and q["anchor_donor_group_units"]>=100):return out
    def mean(ss):
        if not ss:return None
        rec=collections.Counter(a["anchor"] for s in ss for a in s["anchors"])
        v=np.zeros((len(MODES),len(COLS)));info=0.
        for s,w in zip(ss,weights(ss)):
            aa=s["anchors"];wt=np.array([1/rec[a["anchor"]] for a in aa]) if repeat else np.ones(len(aa))
            v+=w*np.average([np.mean([u["vals"] for u in a["units"]],axis=0) for a in aa],axis=0,weights=wt)
            info+=w*np.average([np.mean([u["informative"] for u in a["units"]]) for a in aa],weights=wt)
        assert np.ptp(v[:,3])<EPS
        return v,float(info)
    def contrast(v):return np.array([v[2]-v[1],v[2]-v[0]])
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
    v,info=mean(sites);d=contrast(v)
    out["informative_selection_weight"]=info
    if info<.10:return out|{"status":"insufficient_training_score_variation"}
    loo=[]
    allgroups=sorted(set(groups)|{u["group"] for u in units})
    for g in allgroups:
        z=mean(delete(g))
        if z is not None:loo.append(contrast(z[0]))
    lb=[]
    for b in sorted({s["block"] for s in sites}):
        z=mean([s for s in sites if s["block"]!=b])
        if z is not None:lb.append(contrast(z[0]))
    keys=("joint_minus_individual","joint_minus_uniform")
    def ranges(a):
        z=np.array(a)
        return {k:{m:[float(l),float(h)] for m,l,h in zip(COLS,x,y)} for k,x,y in zip(keys,z.min(0),z.max(0))}
    out.update(status="descriptive",means={m:dict(zip(COLS,map(float,r))) for m,r in zip(MODES,v)},
               contrasts={m:dict(zip(COLS,map(float,r))) for m,r in zip(keys,d)},
               both_role_component_deletions=len(loo),required_component_deletions=len(allgroups),
               focal_block_deletions=len(lb),required_block_deletions=q["focal_blocks"])
    if len(loo)==len(allgroups):out["both_role_component_deletion_ranges"]=ranges(loo)
    if len(lb)==q["focal_blocks"]:out["focal_block_deletion_ranges"]=ranges(lb)
    return out

def self_test():
    t={k:frozenset(v) for k,v in {"a":[1,2,3,4],"b":[1,2,5],"c":[1,2,6],"d":[3,4,7]}.items()}
    f={"local":t};s={"local":t}
    z=evaluate("a",["b","c","d"],t,f,[(s,t["a"])])
    for mode in PANELS:
        assert len(z[mode])==1
        v,n,info=z[mode][0]
        assert n==3 and info==1.
        assert np.allclose(v[:2,1],5/6) and np.isclose(v[2,1],1.)
        assert np.isclose(v[2,5],1.) and np.ptp(v[:,4])<EPS and np.ptp(v[:,3])<EPS
    print("FD_FIXED_MARGINAL_HOST_PORTFOLIO_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    prev=json.loads(PARENT.read_text())["result"]
    with TemporaryDirectory() as t:
        w=Path(t);pins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert pins==prev["network_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,pa=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,na=prepare_network(raw,md,eligible_study_year=keys)
    sites,bank,flow=roster(net,mp)
    print("FD_FIXED_MARGINAL_SOURCE_SUPPORT",json.dumps(flow),flush=True)
    out={"network_pins":pins,"provenance_audit":pa,"name_audit":na,"flow":flow,"panels":{},
         "scope":"Network-only, no morphology source or external occurrence source. Same shared recorded target resources and exact candidate remote record patterns; conditional comparison, not function."}
    for label,exc in (("validation",set()),("strict",disc)):
        z,fl=build(sites,bank,exc);out["panels"][label]={"flow":fl,"conditions":{}}
        for mode,ss in z.items():
            out["panels"][label]["conditions"][mode]={str(k):summarize(ss,k) for k in (False,True)}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_FIXED_MARGINAL_HOST_PORTFOLIO_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
