#!/usr/bin/env python3
"""Bounded direct floral-resource alignment case in six pooled annual networks."""
import argparse,collections,io,itertools,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from external_measured_resource_network_intake import SPECS,acquire,costa
ROOT=Path(__file__).resolve().parents[1]
DIR=ROOT/"results/20261203_regional_lineage_shock"
YEARS=tuple(range(2006,2012))
COLS=("joint_same","joint_swapped","joint_gain","length_gain","aperture_gain","product_marginal_gain","joint_minus_product_gain")
EPS=1e-10

def pinned(label):
    old=json.loads((DIR/("measured_resource_"+label+"_intake_verified_job_log.json")).read_text())["result"]
    members,pins=acquire(SPECS[label])
    assert pins["version_id"]==old["pins"]["version_id"]
    assert pins["selected_members"]==old["pins"]["selected_members"]
    return members,pins

def keys(z):
    assert z.notna().all()
    a=z.astype(str).str.strip().tolist();assert all(a) and len(a)==len(set(a))
    return a

def parse_book(raw):
    w=pd.ExcelFile(io.BytesIO(raw),engine="openpyxl")
    p=w.parse("plant_names");i=w.parse("insect_names")
    assert list(p)==["plant_code","species_name"] and list(i)==["pol_code","species_name"]
    pp=keys(p.plant_code);ii=keys(i.pol_code);assert len(pp)==45 and len(ii)==135
    t=w.parse("plant_traits");assert list(t)==["Unnamed: 0","corolla_length","corolla_aperture","height_mean"]
    ids=keys(t.iloc[:,0]);assert set(ids)==set(pp)
    a=t[["corolla_length","corolla_aperture"]].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    ok=np.isfinite(a).all(1)&(a[:,0]>=0)&(a[:,1]>0)
    names=[s for s,q in zip(ids,ok) if q];x=a[ok]
    assert len(names)>=2
    r=np.column_stack([rankdata(x[:,k],method="average") for k in range(2)])
    assert (r.std(0)>EPS).all()
    r=(r-r.mean(0))/r.std(0)
    traits=dict(zip(names,r))
    tables={};audit={}
    for y in YEARS:
        d=w.parse("interactions_"+str(y))
        assert d.shape==(45,136)
        rows=keys(d.iloc[:,0]);cols=list(map(str,d.columns[1:]))
        assert len(set(cols))==135 and set(rows)==set(pp) and set(cols)==set(ii)
        v=d.iloc[:,1:].apply(pd.to_numeric,errors="coerce").to_numpy(float)
        assert np.isfinite(v).all() and (v>=0).all()
        local={}
        for j,s in enumerate(cols):
            rr=frozenset(p for p,k in zip(rows,v[:,j]) if k>0 and p in traits)
            if rr:local[s]=rr
        tables[y]=local
        audit[str(y)]={"positive_cells":int((v>0).sum()),"sum_published_weight":float(v.sum()),
           "plant_trait_links":sum(map(len,local.values())),"visitor_codes":len(local),
           "plant_codes":len(set().union(*local.values())) if local else 0,
           "noninteger_positive_cells":int(((v>0)&(v!=np.floor(v))).sum())}
    return tables,traits,{"plant_codes":len(pp),"visitor_codes":len(ii),"joint_plant_traits":len(traits),
             "source_rank_correlation":float(np.corrcoef(r.T)[0,1]),"annual":audit}

def kernels(traits):
    p=sorted(traits);x=np.array([traits[s] for s in p]);d=x[:,None,:]-x[None,:,:];a=np.exp(-.5*d*d)
    return dict(zip(p,range(len(p)))),(a[:,:,0]*a[:,:,1],a[:,:,0],a[:,:,1])

def score(rosters,ix,K):
    z=[np.array([ix[p] for p in sorted(s)]) for s in rosters]
    cross=((0,2),(1,3),(0,3),(1,2))
    v=np.array([[k[np.ix_(z[a],z[b])].mean() for a,b in cross] for k in K])
    gain=lambda a:float((a[0]+a[1]-a[2]-a[3])/2)
    same=float(v[0,:2].mean());swapped=float(v[0,2:].mean());g=gain(v[0]);prod=gain(v[1]*v[2])
    assert abs(same-swapped-g)<EPS
    return np.array([same,swapped,g,gain(v[1]),gain(v[2]),prod,g-prod])

def collect(tables,traits):
    ix,K=kernels(traits);rows=[];flow=collections.Counter()
    for y,z in itertools.combinations(YEARS,2):
        a,b=tables[y],tables[z]
        for p,q in itertools.combinations(sorted(a.keys()&b.keys()),2):
            orig=(a[p],a[q],b[p],b[q])
            flow["recurring_visitor_pair_comparisons"]+=1
            shared=(orig[0]|orig[1])&(orig[2]|orig[3])
            rr=tuple(x-shared for x in orig)
            if min(map(len,rr))<2:flow["below_turnover_host_support"]+=1;continue
            rows.append({"years":(y,z),"pair":(p,q),"v":score(rr,ix,K),
                         "plants":frozenset.union(*rr),"min_hosts":min(map(len,rr))})
    flow["retained_quartets"]=len(rows)
    return rows,dict(flow)

def mean(rows,repeat):
    if not rows:return None
    by=collections.defaultdict(dict);rec=collections.Counter(r["pair"] for r in rows)
    for r in rows:by[r["years"]][r["pair"]]=r["v"]
    a=[]
    for g in by.values():
        w=[1/rec[p] if repeat else 1 for p in g]
        a.append(np.average(list(g.values()),axis=0,weights=w))
    x=np.mean(a,axis=0);assert abs(x[2]-x[0]+x[1])<EPS and abs(x[6]-x[2]+x[5])<EPS
    return x

def summarize(rows,repeat,min_years,min_pairs,min_q):
    yrs=sorted({y for r in rows for y in r["years"]})
    pairs={r["pair"] for r in rows};ns={x for p in pairs for x in p}
    q={"quartets":len(rows),"years":len(yrs),"year_pairs":len({r["years"] for r in rows}),
       "visitor_codes":len(ns),"visitor_pair_types":len(pairs),
       "plant_codes":len(set().union(*(r["plants"] for r in rows))) if rows else 0}
    out={"support":q,"status":"insufficient_case_support"}
    if not(q["quartets"]>=min_q and q["years"]>=min_years and q["year_pairs"]>=min_pairs and q["visitor_codes"]>=10 and q["visitor_pair_types"]>=20 and q["plant_codes"]>=10):return out
    v=mean(rows,repeat);loo=[]
    for y in yrs:
        x=mean([r for r in rows if y not in r["years"]],repeat)
        if x is not None:loo.append(x)
    out.update(status="descriptive",means=dict(zip(COLS,map(float,v))),
       year_deletions=len(loo),required_year_deletions=len(yrs),
       year_pair_means=[{"years":list(y),"quartets":sum(r["years"]==y for r in rows),
          "means":dict(zip(COLS,map(float,mean([r for r in rows if r["years"]==y],repeat))))}
          for y in sorted({r["years"] for r in rows})])
    if len(loo)==len(yrs):
        z=np.array(loo);out["year_deletion_ranges"]={k:[float(a),float(b)] for k,a,b in zip(COLS,z.min(0),z.max(0))}
    return out

def self_test():
    t={str(i):np.array(v,float) for i,v in enumerate([[0,0],[.1,.1],[2,2],[2.1,2.1],[.2,.1],[.3,.2],[2.2,2],[2.3,2.2]])}
    ix,K=kernels(t);r=tuple(frozenset([str(i),str(i+1)]) for i in (0,2,4,6))
    a=score(r,ix,K);b=score((r[0],r[1],r[3],r[2]),ix,K)
    assert a[2]>0 and np.allclose(a[2:],-b[2:])
    assert np.allclose(a,score((r[2],r[3],r[0],r[1]),ix,K))
    print("FD_MEASURED_RESOURCE_TEMPORAL_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--source",choices=["costa_rica","villavicencio"]);p.add_argument("--out",type=Path);a=p.parse_args()
    self_test()
    if a.self_test:return
    members,pins=pinned(a.source)
    out={"source":a.source,"pins":pins}
    if a.source=="costa_rica":
        out["audit"]=costa(members)
        out["scope"]="Technical Volumen header repair only, no biological effect; retain published census gate."
    else:
        tables,traits,ta=parse_book(members["plant_pollinator_data.xlsx"])
        rows,flow=collect(tables,traits)
        out.update(trait_audit=ta,flow=flow,panels={},
           scope="Single pooled region, static measured floral geometry and observed binary host turnover; not true preference, rewiring, function, or independent macro replication.")
        for label,ss,gate in (
            ("all_year_pairs",rows,(5,10,100)),
            ("adjacent_years",[r for r in rows if r["years"][1]-r["years"][0]==1],(5,4,60)),
            ("strict_2008_2011",[r for r in rows if r["years"][0]>=2008],(4,6,60))):
            out["panels"][label]={str(k):summarize(ss,k,*gate) for k in (False,True)}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MEASURED_RESOURCE_TEMPORAL_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
