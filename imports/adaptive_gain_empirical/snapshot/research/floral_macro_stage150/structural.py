#!/usr/bin/env python3
"""Separate full-roster structural absence from finite sample nonrepresentation.
A documented state match is not actual resource access or functional equivalence.
"""
import argparse,collections,functools,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage149"))
from membership import one,source,verify,WCVP,M,EPS,KEYS
PARENT="6ec316ddaea7ddb8562664d2d412e2e85efd06f888acdbf18be0265d30a756ba"
ID=15776090832
TOL=2e-12
def parent(root):
    p=root/f"github-actions-artifact-{ID}.zip";verify(p,PARENT)
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open("stage149_types.csv"))
        r=pd.read_csv(z.open("stage149_regions.csv"))
    assert len(d)==1521 and len(r)==98 and r.region.is_unique
    assert not d.duplicated(["region","hue","tube"]).any()
    assert int(d.n_target.sum())==6244
    assert d.groupby("region").n_target.sum().equals(r.set_index("region").target_species.sort_index())
    return d.merge(r[["region","native_species","candidate_species","target_species"]],on="region",validate="many_to_one"),r
@functools.lru_cache(maxsize=1024)
def presence(n,m):
    assert 1<=m<=n
    k=np.arange(n+1);q=np.ones(n+1)
    for i in range(m):q*=np.maximum(n-k-i,0)/(n-i)
    return 1-q
def invert(n,p,m):
    # Identify the integer matching-species count(s) compatible with the
    # stored finite-sample probability. Do not guess when saturated.
    a=presence(n,M)
    ids=np.flatnonzero(abs(a-p)<=TOL)
    assert len(ids)>0,(n,p)
    assert m>=M
    b=presence(n,m)
    return int(ids[0]),int(ids[-1]),float(b[ids[0]]),float(b[ids[-1]])
def summarize(d):
    z={}
    for label in ("species_weighted","class_balanced"):
        w=d.n_target/d.target_species if label=="species_weighted" else 1/d.groupby("region").region.transform("size")
        assert np.allclose(w.groupby(d.region).sum(),1,atol=EPS,rtol=0)
        cols=[p+"_"+k for p in ("native","candidate") for k in
              ("joint_present","full_joint","full_split","full_missing","sampling_loss","structural_loss")]
        cols+=["native_equal_K_joint_lower","native_equal_K_joint_upper"]
        a=d[cols].mul(w,axis=0).groupby(d.region).sum()
        a["equal_K_gap_lower"]=a.candidate_full_joint-a.native_equal_K_joint_upper
        a["equal_K_gap_upper"]=a.candidate_full_joint-a.native_equal_K_joint_lower
        a["m20_gap"]=a.candidate_joint_present-a.native_joint_present
        a["full_roster_gap"]=a.candidate_full_joint-a.native_full_joint
        a["finite_budget_offset"]=a.native_sampling_loss-a.candidate_sampling_loss
        assert np.allclose(a.m20_gap,a.full_roster_gap+a.finite_budget_offset,atol=EPS,rtol=0)
        v=a.mean();lo=(a.sum()-a)/(len(a)-1)
        z[label]={"means":v.to_dict(),"regions":len(a),
            "increased_structural_loss_regions":int((a.full_roster_gap<-EPS).sum()),
            "negative_equal_K_regions":int((a.equal_K_gap_upper<-EPS).sum()),
            "candidate_structural_split_regions":int((a.candidate_full_split>EPS).sum()),
            "candidate_marginal_absence_regions":int((a.candidate_full_missing>EPS).sum()),
            "leave_region_out_ranges":{k:[float(lo[k].min()),float(lo[k].max())] for k in ("m20_gap","full_roster_gap","finite_budget_offset","equal_K_gap_lower","equal_K_gap_upper")}}
    return z
def audit(root):
    d,r=parent(root)
    for p in ("native","candidate"):
        # For m>0 a documented state exists iff finite-sample presence
        # probability is positive. Minimum nonzero probability is m/N,
        # well above the numerical zero tolerance in these rosters.
        for k in ("hue_present","tube_present","joint_present"):
            n=d.native_species-1 if p=="native" else d.candidate_species
            q=d[p+"_"+k]
            assert ((q.abs()<=EPS)|(q>=M/n-TOL)).all()
        d[p+"_full_joint"]=(d[p+"_joint_present"]>EPS).astype(float)
        b=((d[p+"_hue_present"]>EPS)&(d[p+"_tube_present"]>EPS)).astype(float)
        d[p+"_full_split"]=b-d[p+"_full_joint"]
        d[p+"_full_missing"]=1-b
        d[p+"_sampling_loss"]=d[p+"_full_joint"]-d[p+"_joint_present"]
        d[p+"_structural_loss"]=1-d[p+"_full_joint"]
        assert (d[[p+"_full_split",p+"_full_missing",p+"_sampling_loss"]]>=-EPS).all().all()
        assert np.allclose(d[p+"_structural_loss"]+d[p+"_sampling_loss"],1-d[p+"_joint_present"],atol=EPS,rtol=0)
    x=[invert(int(a.native_species)-1,float(a.native_joint_present),int(a.candidate_species)) for a in d.itertuples()]
    d[["native_count_min","native_count_max","native_equal_K_joint_lower","native_equal_K_joint_upper"]]=x
    out=summarize(d)
    out["count_reconstruction"]={"rows":len(d),"ambiguous_counts":int((d.native_count_min!=d.native_count_max).sum()),
        "max_equal_K_interval_width":float((d.native_equal_K_joint_upper-d.native_equal_K_joint_lower).max()),
        "inversion_tolerance":TOL}
    # Anchor all local independently computed results.
    for mode,values in [
        ("species_weighted",[.912240984,.7450796643989266,.7859390587694202]),
        ("class_balanced",[.764510685,.5839564762996584,.5713928882348441])]:
        a=out[mode]["means"]
        # Full-native anchors rounded in original printed diagnostic;
        # equal-K and full candidate anchors retain full precision.
        assert abs(a["native_full_joint"]-values[0])<2e-6
        assert np.allclose([a["candidate_full_joint"],a["native_equal_K_joint_lower"]],values[1:],atol=EPS,rtol=0)
    assert out["count_reconstruction"]["ambiguous_counts"]==0
    return out,d,r
def native(root,wcvp,old,d):
    verify(wcvp,WCVP);e,j=source(root)
    sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    ns,wa=wcvp_regions(wcvp,set(j.index));pools={r:p&set(j.index) for r,p in ns.items()}
    rb=collections.Counter(s for p in pools.values() for s in p)
    j["genus_range"]=j.genus+"|"+pd.Series(np.searchsorted([1,5,20,50],[rb[s] for s in j.index],side="left"),index=j.index).astype(str)
    q=e[e.direct&e.source.ne("")&e.plant.isin(j.index)][["region","plant"]].drop_duplicates()
    by=q.groupby("region").plant.agg(set).to_dict();f=q.groupby("plant").region.nunique()
    multi=set(f[f>=2].index);single=set(f[f==1].index)
    rows=[];types=[]
    for o in old.itertuples():
        a=pools[o.region];c=a&(multi|(single-by.get(o.region,set())))
        assert (len(a),len(c),len(a-c))==(o.native_species,o.candidate_species,o.target_species)
        K=len(c);v,t=one(j,a,c,["genus","genus_range"],m=K)
        # At m=K the candidate is completely observed. Reconstruct same
        # type counts and native equal-K probability from original m20
        # ledger independently, then verify the source-derived result.
        t=t.merge(d[d.region.eq(o.region)][["hue","tube","n_target","candidate_full_joint","native_equal_K_joint_lower","native_equal_K_joint_upper"]],
                  on=["hue","tube","n_target"],validate="1:1")
        assert len(t)==v["target_combinations"]
        assert np.allclose(t.candidate_joint_present,t.candidate_full_joint,atol=EPS,rtol=0)
        assert (t.native_joint_present>=t.native_equal_K_joint_lower-TOL).all() and (t.native_joint_present<=t.native_equal_K_joint_upper+TOL).all()
        rows.append({"region":o.region,**{k:x for k,x in v.items() if not isinstance(x,dict)},
                     **{mode+"_"+k:x for mode in ("species_weighted","class_balanced") for k,x in v[mode].items()}})
        types.append(t.assign(region=o.region))
        if len(rows)%10==0:print("STAGE150_NATIVE_PROGRESS",len(rows),flush=True)
    d=pd.DataFrame(rows);assert len(d)==98
    out={"regions":len(d),"source_audit":wa,"means":d.drop(columns="region").mean().to_dict(),"conditional_reference_at_full_candidate_budget":True,
         "negative_residual_regions":{mode:int((d[mode+"_candidate_residual_joint_present"]<-EPS).sum()) for mode in ("species_weighted","class_balanced")},
         "no_independent_region_inference":True}
    return out,d,pd.concat(types,ignore_index=True)
def self_test():
    for n,m,k in [(30,25,2),(30,30,30),(40,24,1),(20,20,0)]:
        q=presence(n,M)[k];l,u,a,b=invert(n,q,m)
        assert l<=k<=u and a-TOL<=presence(n,m)[k]<=b+TOL
    print("STAGE150_SELF_TEST_PASS",flush=True)
def run():
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path);p.add_argument("--wcvp",type=Path);p.add_argument("--outdir",type=Path)
    p.add_argument("--mode",choices=["audit","native"],default="audit");p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    a.outdir.mkdir(parents=True,exist_ok=True)
    z,d,r=audit(a.archives);d.to_csv(a.outdir/"stage150_structural_types.csv",index=False)
    out={"mode":a.mode,"audit":z,"fixed_original_target_cohorts":True,"no_new_threshold_or_region_selection":True,
         "full_pool_unequal_richness_ceiling_not_fair_budget":True,"equal_K_matches_candidate_count":True,
         "documented_match_not_actual_ecological_function":True}
    print("STAGE150_AUDIT",json.dumps(z,allow_nan=False),flush=True)
    if a.mode=="native":
        v,x,t=native(a.archives,a.wcvp,r,d);out["native_reference"]=v
        x.to_csv(a.outdir/"stage150_equal_K_regions.csv",index=False)
        t.to_csv(a.outdir/"stage150_equal_K_types.csv",index=False)
        print("STAGE150_NATIVE_REFERENCE",json.dumps(v,allow_nan=False),flush=True)
    (a.outdir/f"stage150_{a.mode}.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":run()
