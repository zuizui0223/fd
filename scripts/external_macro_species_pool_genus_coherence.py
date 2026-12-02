#!/usr/bin/env python3
"""European bee species-pool morphology versus thermal genus coherence."""
import argparse,collections,json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import pdist,squareform
from scipy.stats import wasserstein_distance
from external_macro_climate_distribution import SCHEMA,acquire,distributions,load_traits,corrected_traits,ROOT
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/climate_distribution_from_verified_job_log.json"
SEED=20261202+3811
DRAWS=9999
EPS=1e-12

def thermal_matrix(samples):
    # Exact empirical W1 on the union of observed support:
    # integral |F_i(x)-F_j(x)| dx, with a finite step CDF.
    x=np.unique(np.concatenate(samples))
    if len(x)<2:return np.zeros((len(samples),len(samples)))
    steps=np.diff(x)
    z=np.array([np.searchsorted(a,x[:-1],side="right")/len(a)*steps for a in samples])
    return squareform(pdist(z,metric="cityblock"))

def distinct_mean(D):
    n=len(D);assert n>=2 and np.allclose(np.diag(D),0)
    return float(D.sum()/(n*(n-1)))

def partition(groups):
    left=[];right=[];weight=[];n=0
    multi=[a for a in groups if len(a)>=2]
    for a in multi:
        b=np.array(a,int);i,j=np.triu_indices(len(a),1)
        left.extend(b[i]);right.extend(b[j])
        weight.extend([1/(len(multi)*len(i))]*len(i));n+=len(i)
    w=np.array(weight,float);assert np.isclose(w.sum(),1)
    return np.array(left,int),np.array(right,int),w,n

def run_family(names,genus,itd,dist,rng,draws=DRAWS):
    by=collections.defaultdict(list)
    for i,n in enumerate(names):by[genus[n]].append(i)
    groups=list(by.values());multi=[a for a in groups if len(a)>=2]
    assert len(multi)>=2
    t=np.array([itd[n] for n in names]);m=np.abs(t[:,None]-t[None,:])
    c=thermal_matrix([dist[n]["temp"] for n in names])
    # Independent exact W1 numerical checks on fixed species-index pairs.
    n=len(names)
    for i,j in [(0,n-1),(n//3,n//2),(0,1)]:
        assert abs(c[i,j]-wasserstein_distance(dist[names[i]]["temp"],dist[names[j]]["temp"]))<1e-9
    pm,pc=distinct_mean(m),distinct_mean(c)
    assert pm>EPS and pc>EPS,"degenerate family scale"
    M,C=m/pm,c/pc
    diff=C-M
    i,j,w,pairs=partition(groups)
    obs_m=float(M[i,j]@w);obs_c=float(C[i,j]@w)
    obs=float(diff[i,j]@w);assert abs(obs-obs_c+obs_m)<1e-10
    # Permute whole species bundles across fixed genus slots within the
    # family. Singleton slots retained but not scored. Exact genus sizes
    # and covariance between each species' ITD and climate are preserved.
    null=np.empty(draws)
    block=max(1,min(64,500_000//len(i)))
    for k in range(0,draws,block):
        z=np.stack([rng.permutation(n) for _ in range(min(block,draws-k))])
        null[k:k+len(z)]=diff[z[:,i],z[:,j]]@w
    genus_values=[]
    for a in multi:
        b=np.array(a,int);u,v=np.triu_indices(len(a),1)
        genus_values.append(float(diff[b[u],b[v]].mean()))
    assert abs(np.mean(genus_values)-obs)<1e-10
    cent=np.array([dist[x]["center"] for x in names])
    width=np.array([dist[x]["width"] for x in names])
    def aux(a):
        D=np.abs(a[:,None]-a[None,:]);p=distinct_mean(D)
        return {"family_pair_mean":p,"within_genus_pair_mean":float(D[i,j]@w),
                "normalized_within_genus":float(D[i,j]@w/p) if p>EPS else None}
    out={"species":n,"genera":len(groups),"multi_species_genera":len(multi),
         "species_in_multi_species_genera":sum(map(len,multi)),
         "within_genus_unordered_pairs":pairs,"largest_genus_species":max(map(len,groups)),
         "family_itd_scale":pm,"family_thermal_scale":pc,
         "normalized_within_genus_itd":obs_m,"normalized_within_genus_thermal":obs_c,
         "differential":obs,
         "mean_temperature_descriptive":aux(cent),"central90_width_descriptive":aux(width),
         "null_mean":float(null.mean())}
    return out,null,np.asarray(genus_values)

def select(tax,itd,dist):
    by=collections.defaultdict(list)
    g={}
    for row in tax.loc[tax.group.eq("bee"),["name","family"]].itertuples(index=False):
        if row.name not in itd or row.name not in dist:continue
        by[row.family].append(row.name);g[row.name]=row.name.split()[0]
    assert len(g)==sum(map(len,by.values()))
    # If an exact genus name appears in conflicting families, quarantine
    # the entire genus before computing support (not resolved by guessing).
    gf=collections.defaultdict(set)
    for f,ns in by.items():
        for n in ns:gf[g[n]].add(f)
    conflict={x for x,fs in gf.items() if len(fs)>1}
    result={};census={}
    for f,ns in sorted(by.items()):
        ns=sorted(x for x in ns if g[x] not in conflict)
        gc=collections.Counter(g[x] for x in ns)
        ng=sum(v>=2 for v in gc.values());n=sum(v for v in gc.values() if v>=2)
        census[f]={"matched_species":len(ns),"genera":len(gc),"multi_species_genera":ng,
                   "species_in_multi_species_genera":n,"eligible":ng>=2}
        if ng>=2:result[f]=ns
    sup={"matched_species":sum(v["matched_species"] for v in census.values()),
         "matched_families":len(census),"genus_family_conflicts":len(conflict),
         "eligible_families":len(result),"eligible_species":sum(len(v) for v in result.values()),
         "eligible_multi_species_genera":sum(census[f]["multi_species_genera"] for f in result),
         "eligible_species_in_multi_species_genera":sum(census[f]["species_in_multi_species_genera"] for f in result)}
    sup["gate"]=bool(sup["eligible_families"]>=4 and sup["eligible_multi_species_genera"]>=20 and sup["eligible_species_in_multi_species_genera"]>=100)
    return result,g,census,sup

def estimate(families,genus,itd,dist):
    rng=np.random.default_rng(SEED)
    panels={};banks=[];gg=[]
    for family,ns in sorted(families.items()):
        z,b,v=run_family(ns,genus,itd,dist,rng)
        panels[family]=z;banks.append(b);gg.append(v)
    obs=np.array([p["differential"] for p in panels.values()])
    val=float(obs.mean());null=np.stack(banks).mean(0)
    p=float((1+np.sum(null>=val-EPS))/(DRAWS+1))
    lf=(obs.sum()-obs)/(len(obs)-1)
    # Delete one scored genus from its family mean, retaining its family's
    # original scale and other families. No refit or inferential interval.
    lg=[]
    for f,v in enumerate(gg):
        for h in range(len(v)):
            lg.append(float((obs.sum()-obs[f]+(v.sum()-v[h])/(len(v)-1))/len(obs)))
    out={"family_equal_itd":float(np.mean([z["normalized_within_genus_itd"] for z in panels.values()])),
         "family_equal_thermal":float(np.mean([z["normalized_within_genus_thermal"] for z in panels.values()])),
         "differential":val,"conditional_permutation_p_one_sided":p,
         "null_expectation_analytic":0.,"null_mean":float(null.mean()),
         "null_reference_range":np.quantile(null,[.025,.975]).tolist(),
         "draws":DRAWS,"leave_family_range":[float(lf.min()),float(lf.max())],
         "leave_scored_genus_range":[min(lg),max(lg)],
         "families":panels}
    out["supported"]=bool(val>0 and p<=.05 and lf.min()>0 and min(lg)>0)
    return out

def self_test():
    x=[np.array([0.,2.]),np.array([1.,1.]),np.array([0.,1.,2.])]
    D=thermal_matrix(x)
    for i in range(3):
        for j in range(3):
            assert np.isclose(D[i,j],wasserstein_distance(x[i],x[j]))
    # Unequal genus size plus singleton: fixed-slot weighted statistic
    # has exactly zero expectation after whole-species permutations.
    import itertools
    groups=[[0,1],[2,3,4],[5]]
    a,b,w,_=partition(groups)
    t=np.arange(6,dtype=float);M=np.abs(t[:,None]-t[None,:])
    t=np.array([0.,1.,5.,2.,8.,3.]);C=np.abs(t[:,None]-t[None,:])
    d=C/distinct_mean(C)-M/distinct_mean(M)
    z=np.array([d[np.array(q)[a],np.array(q)[b]]@w for q in itertools.permutations(range(6))])
    assert abs(z.mean())<1e-12
    print("FD_MACRO_SPECIES_POOL_GENUS_COHERENCE_SELF_TEST_PASS",flush=True)

def main():
    ap=argparse.ArgumentParser();ap.add_argument("--self-test",action="store_true");ap.add_argument("--out",type=Path);args=ap.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:ap.error("--out required")
    schema=json.loads(SCHEMA.read_text())["result"]["source"]
    old=json.loads(LEDGER.read_text())["result"]
    data,receipt=acquire()
    assert receipt["version_id"]==schema["version_id"]=="229629" and receipt["member_pins"]==schema["member_pins"]
    dist,census=distributions(data);del data
    assert census==old["distribution_census"]
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    assert pins==old["trait_pins"] and len(itd)==1754
    families,genus,family_counts,sup=select(tax,itd,dist)
    print("FD_MACRO_SPECIES_POOL_GENUS_SUPPORT",json.dumps(sup,allow_nan=False),flush=True)
    out={"source_receipt":receipt,"trait_pins":pins,"distribution_census":census,
         "family_support":family_counts,"support":sup,"status":"support_gate_failed_no_effect","primary_supported":False,
         "scope":"Recorded species-pool genus coherence, family-conditioned label randomization on jointly measured species; no visit-network selection, phylogenetic model, actual response, or causal inference."}
    if sup["gate"]:
        ans=estimate(families,genus,itd,dist)
        out.update(status="estimated",primary=ans,primary_supported=ans["supported"])
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_SPECIES_POOL_GENUS_COHERENCE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
