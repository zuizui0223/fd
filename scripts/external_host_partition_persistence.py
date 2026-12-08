#!/usr/bin/env python3
"""New same-pair, cross-region persistence of differential resource use.
Network-only; imports the frozen admission helpers, not any prior analysis main.
"""
import argparse, collections, hashlib, heapq, itertools, json, math
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_host_portfolio_fixed_marginals import (
    ROOT, BASE, SOURCES, download, scope, components, prepare_network, roster
)
PARENT=ROOT/"results/20261203_regional_lineage_shock/host_portfolio_fixed_marginals_verified_job_log.json"
CAP=8
EPS=1e-12
FIELDS=("raw_alignment","unstratified_expected","unstratified_residual",
        "degree_expected","degree_residual","other_bee_roster_distance",
        "shared_count","log_shared_count","log_distance_km",
        "degree_informative","unstratified_informative","exclusive_turnover_common_background",
        "exclusive_turnover_outside_common_background","host_sorensen_dissimilarity")
def H(*x):
    return int.from_bytes(hashlib.sha256(repr(("fd-pair-partition-persistence-v1",*x)).encode()).digest()[:8],"big")
def background(s,pair):
    c=s["counts"].copy()
    for a in pair:c.subtract(s["local"][a])
    return {p:n for p,n in c.items() if n>0}
def calc(s,t,pair):
    g=background(s,pair); h=background(t,pair)
    u=sorted(set(g)&set(h))
    if len(u)<2:return None
    a,b=pair
    x=np.array([int(p in s["local"][a])-int(p in s["local"][b]) for p in u],float)
    y=np.array([int(p in t["local"][a])-int(p in t["local"][b]) for p in u],float)
    raw=float(np.dot(x,y)/len(u)); simple=float(x.mean()*y.mean())
    strata=collections.defaultdict(list)
    for i,p in enumerate(u):strata[(min(3,g[p]),min(3,h[p]))].append(i)
    exp=0.; informative=False
    for idx in strata.values():
        xx=x[idx];yy=y[idx]
        exp+=float(xx.sum()*yy.sum()/len(idx))/len(u)
        informative |= bool(np.ptp(xx)>0 and np.ptp(yy)>0)
    bg_dist=1-2*len(u)/(len(g)+len(h))
    # Geographic distance uses the original web coordinates (haversine).
    lat,lon=map(math.radians,s["key"][2:]);lat2,lon2=map(math.radians,t["key"][2:])
    q=math.sin((lat2-lat)/2)**2+math.cos(lat)*math.cos(lat2)*math.sin((lon2-lon)/2)**2
    km=max(1.,2*6371*math.asin(min(1.,math.sqrt(max(0.,q)))))
    common=set(u)
    within=[];outside=[];total=[]
    for bee in pair:
        f=s["local"][bee];d=t["local"][bee]
        z=f^d; den=len(f)+len(d)
        within.append(len(z&common)/den);outside.append(len(z-common)/den);total.append(len(z)/den)
    assert abs(np.mean(within)+np.mean(outside)-np.mean(total))<EPS
    if not informative:assert abs(raw-exp)<EPS
    return np.array([raw,simple,raw-simple,exp,raw-exp,bg_dist,len(u),math.log(len(u)),math.log(km),
                     informative,bool(np.ptp(x)>0 and np.ptp(y)>0),
                     np.mean(within),np.mean(outside),np.mean(total)],float)
def build(sites,excluded):
    ss=[s|{"counts":collections.Counter(p for pp in s["local"].values() for p in pp)}
        for s in sites if s["group"] not in excluded]
    idx=collections.defaultdict(list)
    for i,s in enumerate(ss):
        for pair in itertools.combinations(sorted(s["local"]),2):idx[pair].append(i)
    rows=[]; flow=collections.Counter()
    for pair,ids in sorted(idx.items()):
        by=collections.defaultdict(list)
        for i in ids:by[ss[i]["group"]].append(i)
        if len(by)<2:continue
        flow["pairs_in_multiple_components"]+=1
        for ga,gb in itertools.combinations(sorted(by),2):
            heap=[]
            for i in by[ga]:
                for j in by[gb]:
                    s,t=ss[i],ss[j]
                    if max(abs(a-b) for a,b in zip(s["block"],t["block"]))<=1:continue
                    flow["eligible_web_pair_rows_before_cap"]+=1
                    v=(-H(pair,s["key"],t["key"]),i,j)
                    if len(heap)<CAP:heapq.heappush(heap,v)
                    elif v>heap[0]:heapq.heapreplace(heap,v)
            for k,i,j in sorted(heap):
                flow["selected_web_pair_rows"]+=1
                s,t=ss[i],ss[j]
                v=calc(s,t,pair)
                if v is None:flow["fewer_than_two_shared_background_plants"]+=1;continue
                rows.append({"pair":pair,"groups":(ga,gb),"blocks":(s["block"],t["block"]),
                             "webs":(s["key"],t["key"]),"vals":v})
    flow["retained_web_pair_rows"]=len(rows)
    return rows,dict(flow)
def support(rows):
    ps={r["pair"] for r in rows};bs={a for p in ps for a in p}
    return {"web_pair_rows":len(rows),"webs":len({a for r in rows for a in r["webs"]}),
            "groups":len({a for r in rows for a in r["groups"]}),
            "blocks":len({a for r in rows for a in r["blocks"]}),
            "bee_pairs":len(ps),"bee_species":len(bs),"bee_genera":len({a.split()[0] for a in bs}),
            "pair_component_dyad_units":len({(r["pair"],r["groups"]) for r in rows}),
            "component_dyads":len({r["groups"] for r in rows})}
def weighted(rows,scheme):
    if not rows:return None
    # Equal bee pair -> equal component dyad -> equal sampled web pair,
    # or equal component dyad -> equal bee pair -> equal sampled web pair.
    a=collections.defaultdict(collections.Counter)
    keys=[(r["pair"],r["groups"]) if scheme=="pair" else (r["groups"],r["pair"]) for r in rows]
    for k,l in keys:a[k][l]+=1
    w=np.array([1/(len(a)*len(a[k])*a[k][l]) for k,l in keys])
    assert abs(w.sum()-1)<1e-10
    v=np.array([r["vals"] for r in rows])
    # Within-pair AND component-dyad regression; remove constant strata.
    bank=collections.defaultdict(list)
    for i,r in enumerate(rows):bank[(r["pair"],r["groups"])].append(i)
    x=[];y=[];ww=[];variable=[]
    for key,ix in bank.items():
        z=v[ix]; wt=w[ix]
        if len(ix)<2 or np.ptp(z[:,5])<EPS:continue
        var=z[:,[5,7,8]];xc=var-np.average(var,axis=0,weights=wt)
        yc=z[:,4]-np.average(z[:,4],weights=wt)
        x.append(xc);y.append(yc);ww.append(wt);variable.append(key)
    reg={"status":"insufficient_within_dyad_variation","variable_units":len(variable),
         "variable_pairs":len({p for p,g in variable}),"variable_groups":len({a for p,g in variable for a in g})}
    if x and reg["variable_pairs"]>=30 and reg["variable_groups"]>=10:
        X=np.concatenate(x); Y=np.concatenate(y); W=np.concatenate(ww)
        Xw=X*np.sqrt(W)[:,None];Yw=Y*np.sqrt(W)
        if np.linalg.matrix_rank(Xw)==3:
            coef=np.linalg.lstsq(Xw,Yw,rcond=None)[0]
            reg.update(status="descriptive",background_distance_per_0p1=float(coef[0]/10),
                       log_shared_count=float(coef[1]),log_distance_km=float(coef[2]))
    return np.average(v,axis=0,weights=w),reg
def summarize(rows,scheme):
    q=support(rows);inform=[r for r in rows if r["vals"][9]>0]
    qi=support(inform);z=weighted(rows,scheme)
    out={"status":"insufficient_support","support":q,"informative_support":qi}
    if z is None:return out
    v,reg=z
    out["weighted_degree_informative_fraction"]=float(v[9])
    out["weighted_unstratified_informative_fraction"]=float(v[10])
    if not(q["webs"]>=30 and q["groups"]>=10 and q["blocks"]>=12 and q["bee_species"]>=50
           and q["bee_genera"]>=20 and q["bee_pairs"]>=100 and q["pair_component_dyad_units"]>=100):
        return out
    # Outcome variation gate declared before effects; no filtering by sign.
    if not(qi["bee_pairs"]>=30 and qi["groups"]>=10 and v[9]>=.10):
        return out|{"status":"insufficient_joint_degree_stratum_variation"}
    assert abs(v[0]-v[3]-v[4])<1e-10
    assert abs(v[11]+v[12]-v[13])<1e-10
    out.update(status="descriptive",means=dict(zip(FIELDS,map(float,v))),within_pair_dyad_regression=reg)
    for label,field in (("both_role_component","groups"),("both_role_block","blocks")):
        levels=sorted({k for r in rows for k in r[field]})
        vals=[];slopes=[]
        for k in levels:
            d=weighted([r for r in rows if k not in r[field]],scheme)
            if d is None:continue
            vals.append(d[0])
            if d[1]["status"]=="descriptive":slopes.append(d[1]["background_distance_per_0p1"])
        out[label+"_required_deletions"]=len(levels)
        out[label+"_valid_deletions"]=len(vals)
        if len(vals)==len(levels):
            m=np.array(vals);out[label+"_deletion_ranges"]={k:[float(a),float(b)] for k,a,b in zip(FIELDS,m.min(0),m.max(0))}
        out[label+"_valid_slope_deletions"]=len(slopes)
        if reg["status"]=="descriptive" and len(slopes)==len(levels):out[label+"_slope_range_per_0p1"]=[min(slopes),max(slopes)]
    return out
def fake(a,b,c,d,e):
    loc={k:frozenset(v) for k,v in zip(("A","B","C","D","E"),(a,b,c,d,e))}
    return {"local":loc,"counts":collections.Counter(p for v in loc.values() for p in v),"key":("test",2000,0.,0.)}
def self_test():
    s=fake([1,2],[3,4],[1,3],[2,4],[5]);t=fake([1,2],[3,4],[1,3],[2,4],[6])
    z=calc(s,t,("A","B"));assert np.allclose(z[[0,1,2,3,4,6,9,10]],[1,0,1,0,1,4,1,1])
    t=fake([3,4],[1,2],[1,3],[2,4],[6]);z=calc(s,t,("A","B"));assert np.isclose(z[4],-1)
    # The focal pair's exclusive host is excluded from background U.
    t=fake([1,9],[3,4],[1,3],[2,4],[6]);z=calc(s,t,("A","B"));assert z[6]==4 and np.isclose(z[11]+z[12],z[13])
    # Degree strata can make a raw identity difference mechanically expected.
    s=fake([1],[2],[1,2],[1],[3]);t=fake([1],[2],[1,2],[1],[4])
    z=calc(s,t,("A","B"));assert np.isclose(z[0],1) and np.isclose(z[4],0) and z[9]==0
    print("FD_HOST_PARTITION_PERSISTENCE_SELF_TEST_PASS",flush=True)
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
    print("FD_HOST_PARTITION_SOURCE_VERIFIED",json.dumps(flow),flush=True)
    out={"network_pins":pins,"provenance_audit":pa,"name_audit":na,"source_flow":flow,
         "parent_receipt_commit":"45c1999b209fef681212ffe52355c92b0516e606","panels":{}}
    for label,exc in (("validation",set()),("strict",disc)):
        rows,flow=build(sites,exc)
        print("FD_HOST_PARTITION_SCOPE",label,json.dumps(flow),flush=True)
        out["panels"][label]={"flow":flow,"weights":{w:summarize(rows,w) for w in ("pair","dyad")}}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_HOST_PARTITION_PERSISTENCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
