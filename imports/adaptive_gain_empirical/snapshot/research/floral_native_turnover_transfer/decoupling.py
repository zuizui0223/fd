#!/usr/bin/env python3
"""Retrospective interaction diagnostic on unchanged matched-donor cohorts."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from transfer import evaluate,weights,eligible,support,PANELS,BLOCK,SHA
NATIVE_SHA="44e801d9363abf4c824710af19944a03cc1a8fb806650a61f2ce10c4ccf1b821"
KEY=["panel","target_source","target_region","donor_source","donor_region"]
Y=["taxon_skill","trait_skill","joint_skill","trait_advantage","joint_advantage"]
G="native_genus_jaccard"
V=["native_state_TV","native_exclusive_state_TV"]
def fit(d,cols):
    w=weights(d);c=d[cols+Y]-d.groupby(BLOCK)[cols+Y].transform("mean")
    x=c[cols].to_numpy()*np.sqrt(w[:,None]);y=c[Y].to_numpy()*np.sqrt(w[:,None])
    if np.linalg.matrix_rank(x)<len(cols):return None
    return np.linalg.lstsq(x,y,rcond=None)[0]
def analysis(d,v,old,p):
    d=eligible(d,[G,v]).copy()
    a=d[KEY+[G,v]].drop_duplicates();lo,mid,hi=np.quantile(a[v],[.25,.5,.75]);gm=a[G].median()
    d["g"]=(d[G]-gm)/.1;d["v"]=(d[v]-mid)/.1;d["gv"]=d.g*d.v
    prev=old["results"][p]["models"]["joint" if v==V[0] else "exclusive_sensitivity"]["per_0_1_slopes"]
    b=fit(d,["g","v"]);err=max(abs(b[i,j]-prev[y][k]) for i,k in enumerate([G,v]) for j,y in enumerate(Y));assert err<1e-10
    def summary(b):
        return {y:{"genus_at_low_TV":float(b[0,i]+b[2,i]*(lo-mid)/.1),"genus_at_high_TV":float(b[0,i]+b[2,i]*(hi-mid)/.1),
                "low_minus_high":float(b[2,i]*(lo-hi)/.1),"interaction":float(b[2,i])} for i,y in enumerate(Y)}
    m=fit(d,["g","v","gv"]);assert m is not None
    s=summary(m);loo={}
    for k in ("target_source","donor_source","target_region"):
        rr=[]
        for z in d[k].unique():
            q=eligible(d[d[k].ne(z)],["g","v","gv"])
            if q.empty:continue
            b=fit(q,["g","v","gv"])
            if b is not None:rr.append(summary(b))
        loo[k]={"deletions":len(rr),"ranges":{y:{j:[min(r[y][j] for r in rr),max(r[y][j] for r in rr)] if rr else None for j in s[y]} for y in Y}}
    span=d.groupby(BLOCK)[v].agg(["min","max"]);gspan=d.groupby(BLOCK)[G].agg(["min","max"])
    w=weights(d);x=d[["g","v","gv"]]-d.groupby(BLOCK)[["g","v","gv"]].transform("mean")
    sv=np.linalg.svd(x.to_numpy()*np.sqrt(w[:,None]),compute_uv=False)
    return {"support":support(d),"parent_slope_max_error":float(err),"TV_quartiles":[float(lo),float(mid),float(hi)],
        "blocks_spanning_both_TV_quartiles":int(((span["min"]<=lo)&(span["max"]>=hi)&(gspan["max"]>gspan["min"])).sum()),
        "condition_number":float(sv[0]/sv[-1]),"interaction_results":s,"deletion_sensitivity":loo}
def main():
    p=argparse.ArgumentParser();p.add_argument("--source",type=Path,required=True);p.add_argument("--native",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert hashlib.sha256(a.source.read_bytes()).hexdigest()==SHA
    assert hashlib.sha256(a.native.read_bytes()).hexdigest()==NATIVE_SHA
    with zipfile.ZipFile(a.source) as z:
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False)
        t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
    with zipfile.ZipFile(a.native) as z:
        n=pd.read_csv(z.open("regional_donor_summary.csv"));old=json.load(z.open("native_turnover_transfer.json"))
    d=pd.concat([evaluate(e,t[t.panel.eq(p)],p) for p in PANELS],ignore_index=True)
    assert len(d)==2910 and len(n)==904
    replay=d.groupby(KEY)[Y].mean().reset_index().merge(n[KEY+Y],on=KEY,validate="1:1",suffixes=("_local","_remote"))
    assert len(replay)==904
    err=max(float((replay[k+"_local"]-replay[k+"_remote"]).abs().max()) for k in Y);assert err<1e-10
    d=d.merge(n[KEY+[G]+V],on=KEY,validate="m:1");assert len(d)==2910
    out={}
    for p in PANELS:
        out[p]={v:analysis(d[d.panel.eq(p)],v,old,p) for v in V}
        print("NATIVE_DECOUPLING",p,json.dumps(out[p],allow_nan=False),flush=True)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps({"parent_aggregate_max_error":err,"results":out,"descriptive_only":True},indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()
