#!/usr/bin/env python3
"""Fixed-roster trait-state representation after regional taxonomic turnover.

Structural category representation, not actual usable resources, functional
equivalence, replacement interactions, or information acquisition by bees.
"""
import argparse,collections,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage143"))
from climate_analogs import sources,TRAITS,LAT,LON,WCVP
PINS={
 "native":(15742949311,"3f68fc0b76065a06af08a5b2b1cd627ef844bb70957b92385184552f13c5db6c","stage144_capped_triples.csv","stage144_summary.json"),
 "recorded":(15744059605,"659262270b04f0e139400b9f80ab27a1a39b6c05f770cee11b0b15d8fc8ebf7e","recorded_triples.csv","recorded_summary.json"),
 "old_native":(15744767891,"c67ec53873735e9b8849b455c1f7c5d4926f51f08faab39b4816cc789357afec","native_triples.csv","native_summary.json")
}
M=20;REPS=999;SEED=20261204;EPS=1e-12
METRICS=("class_coverage20","species_weighted_coverage20","full_roster_class_coverage","composition_D","cross_class_match","donor_concentration")
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(root,key):
    i,h,member,summary=PINS[key];p=root/f"github-actions-artifact-{i}.zip"
    assert digest(p)==h
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open(member));s=json.loads(z.read(summary))
    assert not d.duplicated(["panel","focal"]).any()
    assert np.allclose(d.far_D-d.near_D,d.gain,atol=EPS,rtol=0)
    return d,s
def holm(p):
    keys=sorted(p,key=lambda k:(p[k],k));v=np.array([p[k] for k in keys])
    adj=np.clip(np.maximum.accumulate(v*np.arange(len(v),0,-1)),0,1)
    return dict(zip(keys,adj.tolist()))
def coverage(f,d,m=M):
    # Count rows are exact finite documented species rosters. Sample m
    # distinct species uniformly without replacement from each donor.
    N=d.sum(1)[:,None];P=f/f.sum(1)[:,None];Q=d/N
    assert (N>=m).all() and (f.sum(1)>=m).all()
    no=np.ones_like(Q)
    for i in range(m):no*=np.maximum(N-d-i,0)/(N-i)
    present=1-no;mask=f>0
    class_cov=(present*mask).sum(1)/mask.sum(1)
    species_cov=(P*present).sum(1)
    full=((d>0)*mask).sum(1)/mask.sum(1)
    D=.5*((P-Q)**2).sum(1);cross=(P*Q).sum(1);conc=(Q*Q).sum(1)
    return np.column_stack([class_cov,species_cov,full,D,cross,conc])
def contrasts(near,far):
    d=near-far;d[:,3]*=-1
    # D(far)-D(near) = cross-match change - .5 donor concentration change.
    assert np.allclose(d[:,3],d[:,4]-.5*d[:,5],atol=EPS,rtol=0)
    return d
def pack(df,pools,meta):
    # Freeze actual parent triples, reconstruct original roster exclusions
    # exactly. No new donor choice or threshold search.
    genus=dict(zip(meta.index,meta.family+"|"+meta.index.str.split().str[0]))
    g={r:{genus[s] for s in p} for r,p in pools.items()}
    rec=[]
    for x in df.itertuples(index=False):
        f={s for s in pools[x.focal] if genus[s] not in g[x.near]|g[x.far]}
        n={s for s in pools[x.near] if genus[s] not in g[x.focal]}
        d={s for s in pools[x.far] if genus[s] not in g[x.focal]}
        assert (len(f),len(n),len(d))==(x.n_focal,x.n_near,x.n_far)
        assert not {genus[s] for s in f}&({genus[s] for s in n}|{genus[s] for s in d})
        rec.append((f,n,d))
    names=sorted(set().union(*(s for v in rec for s in v)))
    idx={s:i for i,s in enumerate(names)};a=[];b=[]
    for i,v in enumerate(rec):
        for j,p in enumerate(v):
            a.extend([3*i+j]*len(p));b.extend(idx[s] for s in sorted(p))
    matrix=csr_matrix((np.ones(len(a),dtype=np.int32),(a,b)),shape=(3*len(rec),len(names)))
    assert np.array_equal(np.asarray(matrix.sum(1)).ravel(),df[["n_focal","n_near","n_far"]].to_numpy().ravel())
    meta=meta.loc[names];state=pd.factorize(meta.state_label.astype(str),sort=True)[0]
    breadth=collections.Counter(s for p in pools.values() for s in p)
    groups=collections.defaultdict(list)
    for i,s in enumerate(names):
        groups[(genus[s],int(np.searchsorted([1,5,20,50],breadth[s],side="left")))].append(i)
    move=[np.array(v,int) for v in groups.values() if len(set(state[v]))>1]
    return matrix,state,move
def dictionary(v):return {k:float(x) for k,x in zip(METRICS,v)}
def leverage(df,c,gain):
    used=set(df[["focal","near","far"]].to_numpy().ravel());out={}
    for scope in ("region","block"):
        g={r:r if scope=="region" else (int((c.loc[r,LAT]+90)//30),int((c.loc[r,LON]+180)//60)) for r in used}
        roles=np.array([str(g[r]) for r in df[["focal","near","far"]].to_numpy().ravel()]).reshape(-1,3)
        v=[];n=[]
        for k in sorted(set(roles.ravel())):
            keep=~(roles==k).any(1)
            if keep.sum()>=10:v.append(gain[keep].mean(0));n.append(int(keep.sum()))
        out[scope]={"groups":len(set(roles.ravel())),"valid_deletions":len(v),
            "minimum_remaining":min(n) if n else None,
            "min":dictionary(np.min(v,axis=0)) if v else None,"max":dictionary(np.max(v,axis=0)) if v else None}
    return out
def test(df,pools,meta,c,old,mode):
    matrix,state,move=pack(df,pools,meta)
    eye=np.eye(int(state.max())+1,dtype=np.int32)
    def score(s):
        counts=(matrix@eye[s]).reshape(-1,3,len(eye))
        return coverage(counts[:,0,:],counts[:,1,:]),coverage(counts[:,0,:],counts[:,2,:])
    a,b=score(state);g=contrasts(a,b)
    assert np.allclose(a[:,3],df.near_D,atol=EPS,rtol=0)
    assert np.allclose(b[:,3],df.far_D,atol=EPS,rtol=0)
    assert np.allclose(g[:,3],df.gain,atol=EPS,rtol=0)
    result={"triples":len(df),"active_species":len(state),"near":dictionary(a.mean(0)),"far":dictionary(b.mean(0)),
        "gain":dictionary(g.mean(0)),"positive_focals":{k:int(v) for k,v in zip(METRICS,(g>EPS).sum(0))},
        "geographic_leverage":leverage(df,c,g),"null":{"status":"insufficient_support","movable_groups":len(move),"movable_species":sum(map(len,move))}}
    result["support_gate"]=bool(len(df)>=30 and result["geographic_leverage"]["block"]["groups"]>=12)
    if result["support_gate"] and len(move)>=10 and sum(map(len,move))>=30:
        rng=np.random.default_rng(SEED);sims=[]
        for _ in range(REPS):
            s=state.copy()
            for q in move:s[q]=rng.permutation(s[q])
            x,y=score(s);sims.append(contrasts(x,y).mean(0))
        v=np.array(sims);mu=v.mean(0);obs=g.mean(0)
        q=np.quantile(v,[.025,.975],axis=0)
        upper=(1+(v>=obs-EPS).sum(0))/(REPS+1)
        two=(1+(abs(v-mu)>=abs(obs-mu)-EPS).sum(0))/(REPS+1)
        result["null"].update(status="estimated_exploratory",draws=REPS,mean=dictionary(mu),
            q025=dictionary(q[0]),q975=dictionary(q[1]),upper_tail=dictionary(upper),centered_two_sided_tail=dictionary(two))
        if mode=="native":
            # EXACT same species universe, label strata, RNG order and
            # contrast as Stage144. Revalidate entire D reference.
            p=old["nulls"]["genus_breadth"]
            assert p["status"]=="estimated_exploratory"
            assert p["movable_groups"]==len(move) and p["movable_species"]==sum(map(len,move))
            assert abs(mu[3]-p["mean"])<EPS
            assert np.allclose(q[:,3],p["q95"],atol=EPS,rtol=0)
            assert abs(upper[3]-p["upper_tail"])<EPS and abs(two[3]-p["centered_two_sided_tail"])<EPS
            result["parent_D_null_replayed"]=True
    rows=df.copy()
    for i,k in enumerate(METRICS):
        rows[k+"_near"]=a[:,i];rows[k+"_far"]=b[:,i];rows[k+"_gain"]=g[:,i]
    return result,rows
def self_test():
    # Three plants in a donor, 2 red, 1 blue; focal 1 red 1 blue.
    # At m=2, red always represented, blue 2/3, mean 5/6.
    f=np.array([[1,1]]);d=np.array([[2,1]])
    v=coverage(f,d,2)
    assert np.isclose(v[0,0],5/6) and np.isclose(v[0,1],5/6)
    assert np.isclose(v[0,2],1)
    assert np.allclose(contrasts(v,v),0)
    assert holm({"a":.05,"b":.173,"c":.373,"d":.407})=={"a":.2,"b":.519,"c":.746,"d":.746} or np.allclose(list(holm({"a":.05,"b":.173,"c":.373,"d":.407}).values()),[.2,.519,.746,.746])
    print("STAGE145_SELF_TEST_PASS",flush=True)
def run(a):
    e,t,c=sources(a.archives)
    d,s=read(a.archives,a.mode)
    native=None
    if a.mode=="native":
        assert digest(a.wcvp)==WCVP
        sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
        from global_native_floral_signal_tdwg3 import wcvp_regions
        native,_=wcvp_regions(a.wcvp,set(t.plant))
    result={};rows=[]
    expected={"NHM_hue":(.18186294479997298,.05172911738525252),
              "NHM_tube":(-.00041981746872878924,-.0005969875032817207),
              "author_shape":(.020799862111491686,-.0028282552061407173),
              "author_symmetry":(.002220828137069269,.0016411732564777862)}
    for tr,n in zip(TRAITS,(265,256,225,226) if a.mode=="native" else (17,40,48,48)):
        m=t[t.panel.eq(tr)].set_index("plant");names=set(m.index)
        if a.mode=="native":
            pools={r:p&names for r,p in native.items()}
        else:
            q=e[e.direct&e.source.ne("")&e.plant.isin(names)&e.region.isin(c.index)]
            pools=q.groupby("region").plant.agg(set).to_dict()
        x=d[d.panel.eq(tr)].sort_values("focal").reset_index(drop=True)
        assert len(x)==n and set(x[["focal","near","far"]].to_numpy().ravel())<=set(c.index)
        z,rr=test(x,pools,m,c,s["results"][tr],a.mode)
        if a.mode=="recorded":
            assert np.allclose([z["gain"]["class_coverage20"],z["gain"]["species_weighted_coverage20"]],expected[tr],atol=EPS,rtol=0)
        result[tr]=z;rows.append(rr)
        print("STAGE145_COVERAGE",a.mode,tr,json.dumps(z,allow_nan=False),flush=True)
    p={k:v["null"]["centered_two_sided_tail"]["class_coverage20"] for k,v in result.items() if v["null"]["status"]=="estimated_exploratory"}
    extra={}
    if a.mode=="native":
        old,_=read(a.archives,"old_native")
        for tr in TRAITS:
            x=d[d.panel.eq(tr)].merge(old[old.panel.eq(tr)],on=["panel","focal"],suffixes=("_cap","_old"),validate="1:1")
            extra[tr]={"matched_focals":len(x),"old_mean":float(x.gain_old.mean()),"capped_mean":float(x.gain_cap.mean())}
        extra["original_stage144_D_holm"]=holm({k:v["nulls"]["genus_breadth"]["centered_two_sided_tail"] for k,v in s["results"].items()})
    out={"mode":a.mode,"results":result,"primary_class_coverage_holm":holm(p) if p else {},
        "old_design_common_focal_diagnostic":extra,"fixed_donor_sample_species":M,
        "fixed_parent_rosters_no_new_donor_selection":True,"coarse_categories_not_functional_equivalence":True,
        "actual_availability_unknown":True,"post_result_exploratory":True,"no_independent_region_inference":True}
    a.outdir.mkdir(parents=True,exist_ok=True)
    pd.concat(rows,ignore_index=True).to_csv(a.outdir/f"stage145_{a.mode}_coverage.csv",index=False)
    (a.outdir/f"stage145_{a.mode}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("STAGE145_PRIMARY_HOLM",json.dumps(out["primary_class_coverage_holm"]),flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path);p.add_argument("--outdir",type=Path);p.add_argument("--wcvp",type=Path)
    p.add_argument("--mode",choices=["native","recorded"],default="native");p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:run(a)
