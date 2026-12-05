#!/usr/bin/env python3
"""Native floral repertoire conditional on recorded associations outside a region.
No native range is actual local abundance, and a recorded host is not proof of
effective pollination. Cross-region source observations are not independent.
"""
import argparse,collections,itertools,json,math,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/"floral_macro_stage131"))
from regional_conversion import load,digest,rare,counts,genus_conditioned,PANELS,WCVP_SHA
sys.path.insert(0,str(BASE/"floral_macro_stage87"))
from global_native_floral_signal_tdwg3 import wcvp_regions
PARENT_SHA="d8c1e59562b638c2ed22fd35249c2d7a744c90b650ac37f94e4b8da8ca768b50"
M=20
MODES=("leave_region","leave_region_and_all_local_source_labels")

def previous(path):
    if digest(path)!=PARENT_SHA:raise ValueError("original Stage131 receipt drift")
    with zipfile.ZipFile(path) as z:
        n=pd.read_csv(z.open("stage131_native_R20.csv"))
        r=pd.read_csv(z.open("stage131_regional_recorded_conversion.csv"))
    assert not n.duplicated(["panel","region"]).any()
    r=r[r.scope.eq("all_direct_sources")].copy()
    assert r.groupby("panel").size().to_dict()==dict(NHM_hue=27,NHM_tube=48,author_shape=53,author_symmetry=53)
    return n,r

def valid(pool):
    return len(pool)>=M and len({s.split()[0] for s in pool})>=5

def rare_vector(pool,st,K,m):
    c=counts(pool,st,K);n=len(pool)
    if n<m:raise ValueError("unsupported rarefaction")
    a=np.arange(m)
    return 1-np.prod(np.maximum(n-c[:,None]-a,0)/(n-a),axis=1)

def genus_vector(native,observed,st,K,m):
    assert observed<=native and len(observed)>=m
    groups=collections.defaultdict(list);ob=collections.Counter(s.split()[0] for s in observed)
    for s in native:
        if s.split()[0] in ob:groups[s.split()[0]].append(st[s])
    denom=math.comb(len(observed),m);out=[]
    for j in range(K):
        poly=np.array([1.])
        for g,k in sorted(ob.items()):
            a=groups[g];n=len(a);nj=a.count(j);assert k<=n
            co=np.array([math.comb(k,v)*(math.comb(n-nj,v)/math.comb(n,v) if v<=n-nj else 0.) for v in range(min(m,k)+1)],float)
            poly=np.convolve(poly,co)[:m+1]
        p=float(poly[m]/denom)
        assert -1e-10<=p<=1+1e-10
        out.append(1-np.clip(p,0,1))
    return np.array(out)

def decomposition(native,candidate,observed,st,K,m):
    common=observed&candidate
    assert common<=candidate<=native and observed<=native
    a=rare_vector(native,st,K,m);b=rare_vector(candidate,st,K,m)
    c=genus_vector(candidate,common,st,K,m)
    d=rare_vector(common,st,K,m);e=rare_vector(observed,st,K,m)
    parts={"external_candidate_gap":b-a,"local_genus_composition_gap":c-b,
           "within_genus_record_gap":d-c,"local_only_species_inclusion_gap":e-d}
    assert np.allclose(sum(parts.values()),e-a,atol=1e-12)
    return {"native_R":a,"external_candidate_R":b,"external_genus_matched_R":c,
            "common_recorded_R":d,"all_recorded_R":e,"total_gap":e-a,**parts}

def direct_edges(e,st):
    return e[e.direct&e.plant.isin(st)&e.source.ne("")][["plant","region","source"]].drop_duplicates()

def values(v):
    return {k:float(z.sum()) for k,z in v.items()}

def aggregate(df,cols):
    if df.empty:return {"regions":0}
    return {"regions":len(df),"mean":{k:float(df[k].mean()) for k in cols},
            "median":{k:float(df[k].median()) for k in cols},
            "positive":{k:int((df[k]>1e-12).sum()) for k in cols if "gap" in k}}

def panel(e,p,native,prior_n,prior_r,remove_achromatic=False):
    if remove_achromatic:
        # Lexical green/brown exclusion is a descriptive sensitivity only;
        # it is NOT a classification of wind-pollinated plants.
        p=p[~p.state_label.isin(["green","brown"])].copy()
    labels=sorted(set(p.state_label.astype(str)))
    codes={v:i for i,v in enumerate(labels)};st={s:codes[str(v)] for s,v in zip(p.plant,p.state_label)}
    K=len(labels);d=direct_edges(e,st)
    by_region={k:g for k,g in d.groupby("region",sort=True)}
    pools={r:v&set(st) for r,v in native.items()}
    assert all(set(g.plant)<=pools[r] for r,g in by_region.items())
    base_rows=[];parts=[];broad=[];state_rows=[];support=[]
    for reg,n in sorted(pools.items()):
        if len(n)<M:continue
        nvec=rare_vector(n,st,K,M)
        old=prior_n.get(reg)
        if not remove_achromatic:
            assert old is not None and len(n)==old.n_native and np.isclose(nvec.sum(),old.native_R,atol=1e-10,rtol=0)
        # No target-region records used to construct the external candidate
        # pool. Distinct source-label sensitivity excludes ALL labels that
        # record this trait panel in the target region.
        o=by_region.get(reg,d.iloc[:0]);obs=set(o.plant);local_sources=set(o.source)
        other=d[d.region.ne(reg)]
        for mode in MODES:
            z=other if mode=="leave_region" else other[~other.source.isin(local_sources)]
            external=n&set(z.plant)
            common=obs&external
            if mode=="leave_region" and len(external)>=M:
                row={"region":reg,"n_native":len(n),"n_external":len(external),
                     "external_fraction":len(external)/len(n)}
                for m in (5,10,20):
                    a=rare_vector(n,st,K,m);b=rare_vector(external,st,K,m)
                    row.update({f"native_R{m}":float(a.sum()),f"external_R{m}":float(b.sum()),f"gap_R{m}":float((b-a).sum())})
                broad.append(row)
            if not valid(obs):continue
            support.append({"region":reg,"mode":mode,"n_observed":len(obs),"n_common":len(common),
                "common_fraction":len(common)/len(obs),"eligible":valid(common),"local_sources":len(local_sources)})
            if not valid(common):continue
            v=decomposition(n,external,obs,st,K,M)
            parts.append({"region":reg,"mode":mode,"n_native":len(n),"n_external":len(external),
                          "n_observed":len(obs),"n_common":len(common),"local_sources":len(local_sources),**values(v)})
            for j,label in enumerate(labels):
                state_rows.append({"region":reg,"mode":mode,"state":label,**{k:float(a[j]) for k,a in v.items()}})
        # Full original recorded contrast on its own fixed regional cohort.
        if valid(obs):
            ovec=rare_vector(obs,st,K,M);gvec=genus_vector(n,obs,st,K,M)
            if not remove_achromatic:
                oldr=prior_r.get(reg)
                assert oldr is not None and len(obs)==oldr.n_recorded
                for got,k in [(ovec.sum(),"recorded_R"),(gvec.sum(),"genus_matched_R")]:
                    assert np.isclose(got,getattr(oldr,k),rtol=0,atol=1e-10), (reg,k)
            base_rows.append({"region":reg,"n_native":len(n),"n_observed":len(obs),
                              "native_R":float(nvec.sum()),"recorded_R":float(ovec.sum()),
                              "genus_matched_R":float(gvec.sum()),"total_gap":float((ovec-nvec).sum()),
                              "genus_composition_gap":float((gvec-nvec).sum()),"within_genus_gap":float((ovec-gvec).sum())})
            for j,label in enumerate(labels):
                state_rows.append({"region":reg,"mode":"original_native_vs_recorded","state":label,
                                   "native_R":float(nvec[j]),"all_recorded_R":float(ovec[j]),
                                   "total_gap":float(ovec[j]-nvec[j]),
                                   "local_genus_composition_gap":float(gvec[j]-nvec[j]),
                                   "within_genus_record_gap":float(ovec[j]-gvec[j])})
    b=pd.DataFrame(base_rows);q=pd.DataFrame(parts);f=pd.DataFrame(broad);s=pd.DataFrame(support);h=pd.DataFrame(state_rows)
    if not remove_achromatic:
        assert set(b.region)==set(prior_r) and sum(len(v)>=M for v in pools.values())==len(prior_n)
    out={"native_region_count":sum(len(v)>=M for v in pools.values()),
         "original_native_recorded":aggregate(b,["native_R","recorded_R","genus_matched_R","total_gap","genus_composition_gap","within_genus_gap"]),
         "broad_external_candidate":aggregate(f,["native_R5","external_R5","gap_R5","native_R10","external_R10","gap_R10","native_R20","external_R20","gap_R20","external_fraction"]),
         "common_support":{}}
    keys=["native_R","external_candidate_R","external_genus_matched_R","common_recorded_R","all_recorded_R","total_gap","external_candidate_gap","local_genus_composition_gap","within_genus_record_gap","local_only_species_inclusion_gap"]
    for mode in MODES:
        w=s[s["mode"].eq(mode)] if len(s) else s
        v=q[q["mode"].eq(mode)] if len(q) else q
        out["common_support"][mode]={"original_regions":len(w),"median_fraction_external_record":float(w.common_fraction.median()) if len(w) else None,
            **aggregate(v,keys)}
    if len(h):
        z=h[h["mode"].eq("original_native_vs_recorded")]
        out["original_statewise_mean_gap"]={k:float(v) for k,v in z.groupby("state").total_gap.mean().items()}
        assert np.isclose(sum(out["original_statewise_mean_gap"].values()),b.total_gap.mean(),atol=1e-10)
    return out,b,q,f,s,h

def run(archive,parent,wcvp,outdir):
    e,t=load(archive);n0,r0=previous(parent)
    if digest(wcvp)!=WCVP_SHA:raise ValueError("original WCVP pin changed")
    native,audit=wcvp_regions(wcvp,set(t.plant))
    outputs={};frames=collections.defaultdict(list)
    for label in PANELS:
        p=t[t.panel.eq(label)].copy()
        pn={z.region:z for z in n0[n0.panel.eq(label)].itertuples()}
        pr={z.region:z for z in r0[r0.panel.eq(label)].itertuples()}
        for exclude in ([False,True] if label=="NHM_hue" else [False]):
            name=label+("_exclude_green_brown" if exclude else "")
            result,*tables=panel(e,p,native,pn,pr,exclude)
            outputs[name]=result
            for k,f in zip(("original","decomposition","broad","support","state_contributions"),tables):
                if len(f):frames[k].append(f.assign(panel=name))
            print("STAGE132_EXTERNAL_HOST_POOL",name,json.dumps(result,sort_keys=True,allow_nan=False),flush=True)
    outdir.mkdir(parents=True,exist_ok=True)
    for k,fs in frames.items():pd.concat(fs,ignore_index=True).to_csv(outdir/f"stage132_{k}.csv",index=False)
    out={"native_source_audit":audit,"panels":outputs,"m":M,"source_candidate_not_actual_availability":True,
         "source_labels_not_independent_field_studies":True,"repeated_regions_not_IID":True,
         "green_brown_not_pollination_mode":True,"no_causal_or_pollinator_learning_claim":True,
         "no_geographic_holdout_outcome_join":True}
    (outdir/"stage132_summary.json").write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")

def self_test():
    st={"a one":0,"a two":1,"a three":1,"b one":0,"b two":1}
    n=set(st);o={"a one","a two","b one"};a={"a one","a two","a three","b one"}
    g=genus_vector(n,o,st,2,2)
    assert np.isclose(g.sum(),genus_conditioned(n,o,st,2,2))
    assert np.isclose(g.sum(),14/9)
    r=decomposition(n,a,o,st,2,2)
    assert np.allclose(sum(r[k] for k in ("external_candidate_gap","local_genus_composition_gap","within_genus_record_gap","local_only_species_inclusion_gap")),r["total_gap"])
    print("STAGE132_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","parent","wcvp","outdir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.parent,a.wcvp,a.outdir)
