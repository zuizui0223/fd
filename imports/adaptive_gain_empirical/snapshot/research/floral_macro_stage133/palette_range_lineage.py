#!/usr/bin/env python3
"""Floral palette compression: native lineage and range-conditioned candidate null.
Source-labelled range and bee associations only, not local floral abundance,
pollination mode, independent field observations or causal filtering.
"""
import argparse,collections,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage132"))
from external_host_pool import load,digest,rare_vector,wcvp_regions,WCVP_SHA
PARENT_SHA="56334da76986a02a21944ee752120228ebf1e86aca0df04a9e915159ab913275"
GIFT_SHA="26ffa12c78a583743735d89575b6b8d4c4066a01da5b2a7e54aea531915bb7a8"
GIFT_MEMBER="stage89_original_GIFT32_native_animal_wind_unknown_367_TDWG3_hues.csv"
M=20
GRAMINOIDS={"Poaceae","Cyperaceae","Juncaceae"}
MASKS=("all","exclude_green_brown","exclude_graminoids","exclude_both")
SCOPES=("all_direct","exclude_EuPP_iNaturalist")
STRATA=("family","genus","genus_range")
RANGE_BINS=(1,5,20,50)
def read_parent(path):
    assert digest(path)==PARENT_SHA
    with zipfile.ZipFile(path) as z:
        b=pd.read_csv(z.open("stage132_broad.csv"))
        o=pd.read_csv(z.open("stage132_original.csv"))
    assert not b.duplicated(["panel","region"]).any()
    assert not o.duplicated(["panel","region"]).any()
    return b,o
def support(mask,t):
    q=t.copy()
    if mask in ("exclude_green_brown","exclude_both"):
        q=q[~q.state_label.isin(["green","brown"])]
    if mask in ("exclude_graminoids","exclude_both"):
        q=q[~q.family.isin(GRAMINOIDS)]
    return q
def convcoef(k,n,nj,m):
    # Draw k taxa in stratum and subsequently rarefy across combined pool.
    # Probability that r of these uniformly sampled taxa omit state j is
    # choose(n-nj,r)/choose(n,r). Coefficients include choose(k,r).
    assert 0<=nj<=n and 0<=k<=n
    return np.array([math.comb(k,r)*(math.comb(n-nj,r)/math.comb(n,r) if r<=n-nj else 0.)
                     for r in range(min(m,k)+1)],float)
def conditional(native,candidate,st,groups,K,m=M):
    """Exact class-presence expectation with fixed candidate stratum counts."""
    assert candidate<=native and len(candidate)>=m
    need=collections.Counter(groups[s] for s in candidate)
    nat=collections.defaultdict(list)
    for s in native:
        g=groups[s]
        if g in need:nat[g].append(st[s])
    rows=[]
    for g,k in sorted(need.items()):
        h=np.bincount(nat[g],minlength=K)
        n=int(h.sum());assert k<=n
        rows.append((k,n,h))
    den=math.comb(len(candidate),m)
    out=[]
    for j in range(K):
        # Groups with no state j have ordinary binomial polynomial and
        # can be combined before convolution (Vandermonde identity).
        k0=sum(k for k,n,h in rows if h[j]==0)
        p=np.array([math.comb(k0,r) for r in range(min(k0,m)+1)],float)
        for k,n,h in rows:
            if h[j]:
                p=np.convolve(p,convcoef(k,n,int(h[j]),m))[:m+1]
        assert len(p)==m+1
        absent=float(p[m]/den)
        assert -1e-10<=absent<=1+1e-10
        out.append(1-np.clip(absent,0,1))
    # Actual support: can alternative membership change a state's count?
    active=[(k,n,h) for k,n,h in rows if k<n and (h>0).sum()>1]
    return np.array(out),{"movable_strata":len(active),
        "movable_native_species":sum(n for k,n,h in active),
        "movable_candidate_species":sum(k for k,n,h in active)}
def maps(t,native):
    breadth=collections.Counter(s for pool in native.values() for s in pool)
    fam=dict(zip(t.plant,t.family))
    # Fixed breadth classes 1, 2-5, 6-20, 21-50, 51+.
    # This is source native-range incidence, not actual geographic area.
    rbin={s:int(np.searchsorted(RANGE_BINS,breadth[s],side="left")) for s in fam}
    groups={"family":{s:(fam[s],) for s in fam},
            "genus":{s:(fam[s],s.split()[0]) for s in fam},
            "genus_range":{s:(fam[s],s.split()[0],rbin[s]) for s in fam}}
    return breadth,groups
def local_audit(b,o,gift=None):
    result={}
    for name,d,keys in [("external",b,["gap_R5","gap_R10","gap_R20"]),("recorded",o,["total_gap"])]:
        q=d[d.panel.eq("NHM_hue")].merge(d[d.panel.eq("NHM_hue_exclude_green_brown")],
             on="region",suffixes=("_all","_no"),validate="1:1")
        assert len(q)==(194 if name=="external" else 25)
        result[name]={"matched_regions":len(q),"metrics":{}}
        for k in keys:
            a=q[k+"_all"];c=q[k+"_no"]
            result[name]["metrics"][k]={"all_hues_mean":float(a.mean()),"excluded_mean":float(c.mean()),
                "paired_difference":float((c-a).mean()),"negative_all":int((a<0).sum()),"negative_excluded":int((c<0).sum())}
    if gift is not None:
        assert digest(gift)==GIFT_SHA
        with zipfile.ZipFile(gift) as z:g=pd.read_csv(z.open(GIFT_MEMBER))
        assert len(g)==1101 and not g.duplicated(["TDWG_L3","pollination_mode"]).any()
        cols=[k for k in g if k.startswith("hue_") and k.endswith("_count")]
        assert len(cols)==11
        panels={}
        for m in (5,10,20):
            for excl in (False,True):
                cs=[k for k in cols if not(excl and k in ("hue_green_count","hue_brown_count"))]
                n=g[cs].sum(axis=1)
                d=g[(g.pollination_mode.isin(["animal","wind"]))&(n>=m)].copy()
                def rv(c):
                    a=np.asarray(c,int);N=a.sum();i=np.arange(m)
                    return float(np.sum(1-np.prod(np.maximum(N-a[:,None]-i,0)/(N-i),axis=1)))
                d["R"]=d[cs].apply(rv,axis=1)
                p=d.pivot(index="TDWG_L3",columns="pollination_mode",values="R").reindex(columns=["animal","wind"]).dropna()
                res={"regions":len(p)}
                if len(p):res.update(animal=float(p.animal.mean()),wind=float(p.wind.mean()),
                      animal_minus_wind=float((p.animal-p.wind).mean()),positive_regions=int((p.animal>p.wind).sum()))
                panels[str(m)+("_exclude_green_brown" if excl else "_all")]=res
        result["earlier_GIFT_mode_summary_diagnostic"]={"panels":panels,"different_original_source_hue_extraction":True,
            "repeated_source_species_not_independent_mode_transitions":True,"not_a_join_to_GloBI_candidate_species":True}
    return result
def summary(d):
    if d.empty:return {"regions":0}
    cols=["native_R20","candidate_R20","total_gap","family_R20","genus_R20","genus_range_R20",
          "family_component","increment_genus","increment_range","residual_genus_range","candidate_fraction"]
    out={"regions":len(d),"mean":{k:float(d[k].mean()) for k in cols},
         "median":{k:float(d[k].median()) for k in cols},
         "negative":{k:int((d[k]< -1e-12).sum()) for k in cols if "gap" in k or k.startswith("residual")},
         "support":{k:float(d[k].median()) for k in d if k.endswith("_movable_candidate_species")}}
    return out
def run(archive,parent,wcvp,gift,outdir):
    e,t=load(archive);b0,o0=read_parent(parent)
    audit=local_audit(b0,o0,gift)
    assert digest(wcvp)==WCVP_SHA
    t=t[t.panel.eq("NHM_hue")].copy()
    native,wa=wcvp_regions(wcvp,set(t.plant))
    # Every mask uses the same range-breadth definition on the full source.
    breadth,allgroups=maps(t,native)
    old={x.region:x for x in b0[b0.panel.eq("NHM_hue")].itertuples()}
    old_ex={x.region:x for x in b0[b0.panel.eq("NHM_hue_exclude_green_brown")].itertuples()}
    records=[]
    for scope in SCOPES:
        raw=e[e.direct&e.source.ne("")].copy()
        if scope=="exclude_EuPP_iNaturalist":
            raw=raw[~raw.source.isin(["Lanuza et al. 2025","iNaturalist"])]
        raw=raw[raw.plant.isin(set(t.plant))][["region","plant","source"]].drop_duplicates()
        for mask in MASKS:
            q=support(mask,t);labels=sorted(q.state_label.unique())
            ix={v:i for i,v in enumerate(labels)};st={p:ix[v] for p,v in zip(q.plant,q.state_label)}
            K=len(labels);names=set(st);z=raw[raw.plant.isin(names)]
            # Set of regions per recorded plant. A taxon is in the outside
            # candidate pool iff at least one recorded region is not focal.
            region_count=z.groupby("plant").region.nunique()
            multi=set(region_count[region_count>=2].index)
            single=z[z.plant.isin(set(region_count[region_count==1].index))]
            single_by_reg={reg:set(g.plant) for reg,g in single.groupby("region")}
            allsingle=set(single.plant)
            current=[]
            for reg,n in sorted(native.items()):
                n=n&names
                if len(n)<M:continue
                a=n&(multi|(allsingle-single_by_reg.get(reg,set())))
                if len(a)<M:continue
                v=rare_vector(n,st,K,M);o=rare_vector(a,st,K,M)
                row={"scope":scope,"mask":mask,"region":reg,"n_native":len(n),"n_candidate":len(a),
                     "candidate_fraction":len(a)/len(n),"native_R20":float(v.sum()),"candidate_R20":float(o.sum()),
                     "total_gap":float((o-v).sum()),"native_range_median":float(np.median([breadth[s] for s in n])),
                     "candidate_range_median":float(np.median([breadth[s] for s in a]))}
                for mode in STRATA:
                    vec,sp=conditional(n,a,st,allgroups[mode],K)
                    row[mode+"_R20"]=float(vec.sum())
                    for k,value in sp.items():row[mode+"_"+k]=value
                row["family_component"]=row["family_R20"]-row["native_R20"]
                row["increment_genus"]=row["genus_R20"]-row["family_R20"]
                row["increment_range"]=row["genus_range_R20"]-row["genus_R20"]
                row["residual_genus_range"]=row["candidate_R20"]-row["genus_range_R20"]
                assert abs(row["total_gap"]-sum(row[k] for k in ("family_component","increment_genus","increment_range","residual_genus_range")))<1e-10
                if scope=="all_direct" and mask in ("all","exclude_green_brown"):
                    z0=(old if mask=="all" else old_ex)[reg]
                    assert len(n)==z0.n_native and len(a)==z0.n_external
                    assert abs(row["native_R20"]-z0.native_R20)<1e-10
                    assert abs(row["candidate_R20"]-z0.external_R20)<1e-10
                current.append(row)
            if scope=="all_direct" and mask in ("all","exclude_green_brown"):
                assert {r["region"] for r in current}==set(old if mask=="all" else old_ex)
            records.extend(current)
            print("STAGE133_PALETTE",scope,mask,json.dumps(summary(pd.DataFrame(current)),allow_nan=False),flush=True)
    f=pd.DataFrame(records);out={}
    for scope in SCOPES:
        z=f[f.scope.eq(scope)];out[scope]={}
        ref=z[z["mask"].eq("all")]
        for mask in MASKS:
            d=z[z["mask"].eq(mask)]
            same=ref[ref.region.isin(set(d.region))]
            out[scope][mask]={"all_eligible":summary(d),
                "original_all_hues_on_matched_regions":summary(same)}
    outdir.mkdir(parents=True,exist_ok=True)
    f.to_csv(outdir/"stage133_region_palette_decomposition.csv",index=False)
    result={"same_region_replay":audit,"native_source_audit":wa,"regional_results":out,
        "range_breadth_bins":[1,"2-5","6-20","21-50","51+"],"all_195_and_194_parent_rows_replayed":True,
        "conditional_expectations_not_independent_randomized_regions":True,
        "family_genus_and_range_not_causal_mediators":True,
        "green_brown_and_graminoids_not_pollination_mode_labels":True,
        "prior_GIFT_different_coverage_not_independent_field_replication":True,
        "no_actual_availability_learning_or_fitness_claim":True}
    (outdir/"stage133_summary.json").write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE133_COMPLETE",json.dumps(out,allow_nan=False),flush=True)
def self_test():
    st={"a one":0,"a two":1,"a three":1,"b one":0,"b two":1}
    n=set(st);a={"a one","a two","b one"};g={s:(s.split()[0],) for s in st}
    v,sp=conditional(n,a,st,g,2,2)
    exact=[]
    for aa in itertools.combinations(["a one","a two","a three"],2):
        for b in ["b one","b two"]:
            for r in itertools.combinations((*aa,b),2):
                exact.append([int(k in {st[s] for s in r}) for k in range(2)])
    assert np.allclose(v,np.mean(exact,axis=0))
    assert np.isclose(v.sum(),14/9)
    assert np.allclose(conditional(n,n,st,g,2,3)[0],rare_vector(n,st,2,3))
    print("STAGE133_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","parent","wcvp","gift","outdir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.parent,a.wcvp,a.gift,a.outdir)
