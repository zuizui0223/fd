#!/usr/bin/env python3
"""Limit donor reuse in climate analogs, without selecting on floral-state outcomes.

New exploratory design after observed Stage143 donor concentration.
WCVP documented native ranges and discretized traits, not local coflowering,
independent evolutionary transitions, receiver preferences, or sensory signals.
"""
import argparse,collections,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage143"))
from climate_analogs import sources,geo,TRAITS,CLIM,LAT,LON,MIN,GEN,WCVP
PARENT="c67ec53873735e9b8849b455c1f7c5d4926f51f08faab39b4816cc789357afec"
SEED=20261204
CAP=3
REPS=999
EPS=1e-12

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def parent(path):
    assert digest(path)==PARENT
    with zipfile.ZipFile(path) as z:
        d=pd.read_csv(z.open("native_triples.csv"))
        s=json.loads(z.read("native_summary.json"))
    assert not d.duplicated(["panel","focal"]).any()
    for tr,n in zip(TRAITS,(265,256,228,228)):
        q=d[d.panel.eq(tr)]
        a=s["results"][tr]
        assert len(q)==n==a["triples"]
        assert np.allclose(q.far_D-q.near_D,q.gain,atol=EPS,rtol=0)
        assert abs(q.gain.mean()-a["gain"])<EPS
    return d

def old_leverage(d):
    counts=pd.concat([d.near,d.far]).value_counts()
    w=1/np.maximum(d.near.map(counts),d.far.map(counts)).to_numpy(float)
    w/=w.sum()
    # Frequency weights are descriptive; not a sampling variance estimate.
    k=counts.index[0]
    oo={}
    for mode in ("near","far"):
        q=[float(d.loc[d[mode].ne(v),"gain"].mean()) for v in sorted(d[mode].unique())]
        oo[mode]={"unique":int(d[mode].nunique()),"equal_donor_mean":float(d.groupby(mode).gain.mean().mean()),
                  "leave_donor_range":[min(q),max(q)]}
    out={"triples":len(d),"equal_focal":float(d.gain.mean()),"roles":oo,
        "inverse_max_donor_frequency_mean":float(w@d.gain),
        "weight_effective_n_not_independent_n":float(1/(w@w)),
        "equal_donor_pair_mean":float(d.groupby(["near","far"]).gain.mean().mean()),
        "maximum_donor_reuse":int(counts.iloc[0]),"most_reused_donor":str(k),
        "exclude_top_donor_any_role_mean":float(d.loc[~d[["focal","near","far"]].eq(k).any(axis=1),"gain"].mean())}
    return out

def options(pools,c,genus):
    """All distance/richness-feasible pairs before common focal exclusion.
    Store candidate pairs and retained rosters, no trait values read.
    """
    z=c[CLIM].to_numpy(float);z=(z-z.mean(0))/z.std(0)
    cd=np.sqrt(((z[:,None]-z[None,:])**2).mean(2));gd=geo(c)
    rr=[r for r in c.index if r in pools and len(pools[r])>=MIN and len({genus[s] for s in pools[r]})>=GEN]
    pos={r:i for i,r in enumerate(c.index)}
    gs={r:{genus[s] for s in pools[r]} for r in rr}
    out={}
    for f in rr:
        i=pos[f];ex={}
        for a in rr:
            if a==f or gd[i,pos[a]]<1000:continue
            p={s for s in pools[a] if genus[s] not in gs[f]}
            if len(p)>=MIN and len({genus[s] for s in p})>=GEN:ex[a]=p
        ids=sorted(ex)
        if len(ids)<2:continue
        ii,jj=np.triu_indices(len(ids),1);loc=np.array([pos[a] for a in ids])
        dc=cd[i,loc];km=gd[i,loc];n=np.array([len(ex[a]) for a in ids]);n0=np.array([len(pools[a]) for a in ids])
        diff=np.abs(dc[ii]-dc[jj])
        ok=(np.maximum(km[ii],km[jj])<=1.25*np.minimum(km[ii],km[jj]))&(np.maximum(n[ii],n[jj])<=2*np.minimum(n[ii],n[jj]))&(np.maximum(n0[ii],n0[jj])<=2*np.minimum(n0[ii],n0[jj]))&(diff>=.5)
        a=ii[ok];b=jj[ok];v=diff[ok]
        near=np.where(dc[a]<dc[b],a,b);far=np.where(dc[a]<dc[b],b,a)
        order=np.lexsort((far,near,-v))
        if len(order):
            out[f]={"ids":ids,"near":near[order],"far":far[order],"contrast":v[order],"ex":ex,"dc":dc,"km":km}
    return rr,out,gs

def capped(pools,c,genus):
    rr,opts,gs=options(pools,c,genus)
    # Fixed sequence of deterministic greedy orderings. Choose by number of
    # feasible triples, then summed climate contrast, NEVER by state distance.
    keys=sorted(opts)
    orders=[sorted(keys,key=lambda k:(len(opts[k]["near"]),k))]
    rng=np.random.default_rng(SEED)
    orders.extend([list(rng.permutation(keys)) for _ in range(3)])
    best=[];bestobj=(-1,-1.);runs=[]
    for oi,order in enumerate(orders):
        used=collections.Counter();rows=[];csum=0.
        for f in order:
            a=opts[f];ids=a["ids"];allow=np.array([used[x]<CAP for x in ids],bool)
            good=np.flatnonzero(allow[a["near"]]&allow[a["far"]])
            for k in good:
                x=int(a["near"][k]);y=int(a["far"][k]);n=ids[x];v=ids[y]
                fp={s for s in pools[f] if genus[s] not in gs[n] and genus[s] not in gs[v]}
                if len(fp)<MIN or len({genus[s] for s in fp})<GEN:continue
                rows.append((f,n,v,fp,a["ex"][n],a["ex"][v],float(a["dc"][x]),float(a["dc"][y]),float(a["km"][x]),float(a["km"][y])))
                used[n]+=1;used[v]+=1;csum+=float(a["contrast"][k])
                break
        obj=(len(rows),csum)
        assert max(used.values(),default=0)<=CAP
        runs.append({"ordering":oi,"triples":len(rows),"climate_contrast_sum":csum,"max_reuse":max(used.values(),default=0)})
        if obj>bestobj:bestobj=obj;best=rows
    return rr,sorted(best,key=lambda v:v[0]),runs

def evaluate(pools,c,m):
    genus=dict(zip(m.index,m.family+"|"+m.index.str.split().str[0]))
    rr,recs,search=capped(pools,c,genus)
    if not recs:return {"eligible_regions":len(rr),"triples":0,"design_search":search},[]
    donor=collections.Counter(x for r in recs for x in r[1:3])
    assert len({r[0] for r in recs})==len(recs) and max(donor.values())<=CAP
    names=sorted(set().union(*(v for r in recs for v in r[3:6])));ix={s:i for i,s in enumerate(names)}
    m=m.loc[names];state=pd.factorize(m.state_label.astype(str),sort=True)[0];K=int(state.max())+1
    a=[];b=[];w=[]
    for i,r in enumerate(recs):
        assert not {genus[s] for s in r[3]}&({genus[s] for s in r[4]}|{genus[s] for s in r[5]})
        for j,v in enumerate(r[3:6]):
            assert len(v)>=MIN and len({genus[s] for s in v})>=GEN
            a.extend([i*3+j]*len(v));b.extend(ix[s] for s in sorted(v));w.extend([1/len(v)]*len(v))
    M=csr_matrix((w,(a,b)),shape=(len(recs)*3,len(names)));assert np.allclose(np.asarray(M.sum(1)).ravel(),1)
    eye=np.eye(K)
    def score(s):
        p=(M@eye[s]).reshape(-1,3,K)
        dn=.5*((p[:,0]-p[:,1])**2).sum(1);df=.5*((p[:,0]-p[:,2])**2).sum(1)
        return dn,df
    dn,df=score(state);delta=df-dn
    def deletion(groups):
        used=sorted(set(groups.values()));v=[]
        for g in used:
            keep=np.array([all(groups[x]!=g for x in r[:3]) for r in recs])
            if keep.sum()>=10:v.append(float(delta[keep].mean()))
        return {"groups":len(used),"valid_deletions":len(v),"range":[min(v),max(v)] if v else None}
    used={x for r in recs for x in r[:3]}
    block={r:(int((c.loc[r,LAT]+90)//30),int((c.loc[r,LON]+180)//60)) for r in used}
    gl=deletion(block);reg=deletion({x:x for x in used})
    out={"eligible_regions":len(rr),"triples":len(recs),"design_search":search,
         "active_species":len(names),"unique_near":len({r[1] for r in recs}),"unique_far":len({r[2] for r in recs}),
         "max_donor_reuse":max(donor.values()),"total_donors":len(donor),
         "near_distance":float(dn.mean()),"far_distance":float(df.mean()),"gain":float(delta.mean()),
         "positive_focals":int((delta>EPS).sum()),"all_role_geoblock_deletion":gl,"all_role_region_deletion":reg,
         "mean_climate_near_far":[float(np.mean([r[k] for r in recs])) for k in (6,7)],
         "mean_geographic_near_far_km":[float(np.mean([r[k] for r in recs])) for k in (8,9)],
         "support_gate":bool(len(recs)>=30 and gl["groups"]>=12),"nulls":{}}
    breadth=collections.Counter(s for v in pools.values() for s in v)
    for mode in ("family","genus","genus_breadth"):
        gr=collections.defaultdict(list)
        for i,s in enumerate(names):
            k=(m.family.iloc[i],) if mode=="family" else (genus[s],)
            if mode=="genus_breadth":k+=(int(np.searchsorted([1,5,20,50],breadth[s],side="left")),)
            gr[k].append(i)
        mov=[np.array(g,int) for g in gr.values() if len(set(state[g]))>1]
        num=sum(map(len,mov));o={"movable_groups":len(mov),"movable_species":num,"status":"insufficient_support"}
        if out["support_gate"] and len(mov)>=10 and num>=30:
            rng=np.random.default_rng(SEED);v=[]
            for _ in range(REPS):
                s=state.copy()
                for g in mov:s[g]=rng.permutation(s[g])
                x,y=score(s);v.append(float((y-x).mean()))
            v=np.asarray(v);mu=float(v.mean());obs=out["gain"]
            o.update(status="estimated_exploratory",mean=mu,q95=np.quantile(v,[.025,.975]).tolist(),
                upper_tail=float((1+(v>=obs-EPS).sum())/(REPS+1)),
                centered_two_sided_tail=float((1+(abs(v-mu)>=abs(obs-mu)-EPS).sum())/(REPS+1)))
        out["nulls"][mode]=o
    rows=[dict(focal=r[0],near=r[1],far=r[2],n_focal=len(r[3]),n_near=len(r[4]),n_far=len(r[5]),climate_near=r[6],climate_far=r[7],km_near=r[8],km_far=r[9],near_D=float(x),far_D=float(y),gain=float(y-x)) for r,x,y in zip(recs,dn,df)]
    return out,rows

def self_test():
    d=pd.DataFrame({"focal":["a","b","c"],"near":["x","x","y"],"far":["z","z","w"],"gain":[1.,2.,3.]})
    v=old_leverage(d);assert abs(v["equal_focal"]-2)<EPS and v["maximum_donor_reuse"]==2
    assert abs(v["roles"]["far"]["equal_donor_mean"]-2.25)<EPS
    assert abs(v["inverse_max_donor_frequency_mean"]-2.25)<EPS
    # The exact donor-use cap is checked on every actual greedy ordering.
    print("STAGE144_SELF_TEST_PASS",flush=True)
def run(a):
    old=parent(a.parent);replay={tr:old_leverage(old[old.panel.eq(tr)]) for tr in TRAITS}
    # Independently computed local values from the exact parent artifact.
    expected={"NHM_hue":(.016696564815751623,.019147948719128897,.022173776735393037),
              "NHM_tube":(-.0011946134854820538,-.000589313679165988,-.0000605405615450843),
              "author_shape":(-.0028481482628485047,-.0028828363460924556,-.003010897592032958),
              "author_symmetry":(.006302607713096065,.005894579945556813,.004773512620847992)}
    for tr,exp in expected.items():
        o=replay[tr]
        assert np.allclose([o["roles"]["far"]["equal_donor_mean"],o["inverse_max_donor_frequency_mean"],o["exclude_top_donor_any_role_mean"]],exp,atol=EPS,rtol=0)
        print("STAGE144_OLD_LEVERAGE",tr,json.dumps(o,allow_nan=False),flush=True)
    a.outdir.mkdir(parents=True,exist_ok=True)
    (a.outdir/"stage144_original_leverage.json").write_text(json.dumps(replay,indent=2,allow_nan=False)+"\n")
    if a.mode=="replay":return
    e,t,c=sources(a.archives);assert digest(a.wcvp)==WCVP
    sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    native,audit=wcvp_regions(a.wcvp,set(t.plant))
    out={};rows=[]
    for tr in TRAITS:
        m=t[t.panel.eq(tr)].set_index("plant");names=set(m.index)
        pools={r:v&names for r,v in native.items()}
        result,rr=evaluate(pools,c,m);out[tr]=result;rows.extend([{"panel":tr,**x} for x in rr])
        print("STAGE144_CAPPED",tr,json.dumps(result,allow_nan=False),flush=True)
    pd.DataFrame(rows).to_csv(a.outdir/"stage144_capped_triples.csv",index=False)
    (a.outdir/"stage144_summary.json").write_text(json.dumps({"results":out,"native_audit":audit,"donor_cap":CAP,
       "post_result_design":True,"heuristic_not_proven_optimal":True,"no_trait_outcomes_used_in_selection":True,
       "prior_37_holdout_regions_excluded_all_roles":True,"coherent_null_not_independent_replication":True,
       "documented_states_not_actual_perception":True},indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path);p.add_argument("--parent",type=Path)
    p.add_argument("--wcvp",type=Path);p.add_argument("--outdir",type=Path)
    p.add_argument("--mode",choices=["replay","native"],default="native");p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:run(a)
