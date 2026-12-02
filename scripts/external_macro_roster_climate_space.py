#!/usr/bin/env python3
"""Matched full-roster morphology and climate differentiation on fixed margins."""
import argparse,collections,functools,json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from scipy.stats import wasserstein_distance
from external_macro_climate_distribution import (
    SCHEMA,PARENT,acquire,csv,distributions,pair_fn,metrics as backup_metrics,
    roster_census,load_traits,corrected_traits,scope,components,prepare_network,
    BASE,SOURCES,PLANT,download,assign_genus,means,cluster_infer,ROOT,support
)
from external_macro_genus_conditioned_buffering import constrained_bank
from external_floral_replication_intake import name
LEDGER=ROOT/"results/20261202_external_macro_trait_loss/climate_distribution_from_verified_job_log.json"
DRAWS=399
SEED=20261202
EPS=1e-12
AXES=("itd","thermal","centered_thermal","mean_temperature","precipitation")
KEYS=(*AXES,"joint_bin_coverage","itd_range_coverage")

def make_bins(data,dist):
    """Fixed 1 C x 100 mm bins of paired climate values, not a KDE volume."""
    a=csv(data["Aggregated_Data.csv"]);e=csv(data["Diversity_Env_All.csv"])
    assert a.layer.is_unique and e.layer.is_unique and set(a.layer)==set(e.layer)
    e=e.set_index("layer").loc[a.layer]
    x=e.Bio1_ME.to_numpy(float);y=e.Bi12_ME.to_numpy(float)
    ok=np.isfinite(x)&(x>=-40)&(x<=45)&np.isfinite(y)&(y>=0)&(y<=20000)
    pairs=np.column_stack([np.floor(x[ok]).astype(int),np.floor(y[ok]/100).astype(int)])
    ub,ids=np.unique(pairs,axis=0,return_inverse=True)
    ids=ids.reshape(-1)
    cols={name(k):k for k in a if k!="layer"}
    masks={}
    for species,v in dist.items():
        occupied=a[cols[species]].to_numpy(float)[ok]>0
        assert occupied.sum()==v["cells"]
        bits=0
        for j in np.unique(ids[occupied]):bits|=1<<int(j)
        assert bits!=0
        masks[species]=bits
    return masks,{"grid_climate_bins":len(ub),"species_with_bins":len(masks),
                  "bin_width_temperature_c":1.,"bin_width_precipitation_mm":100.,
                  "bin_origin":[0.,0.]}

def union(masks):
    x=0
    for b in masks:x|=b
    return x

def pair_distances(itd,dist):
    base=pair_fn(dist)
    @functools.lru_cache(maxsize=None)
    def one(a,b):
        if a==b:return np.zeros(len(AXES))
        assert a<b
        p=base(a,b);x,y=dist[a],dist[b]
        centered=float(wasserstein_distance(x["temp"]-x["center"],y["temp"]-y["center"]))
        return np.array([abs(itd[a]-itd[b]),p[0],centered,p[1],p[4]],float)
    return one,base

def site_matrix(pool,pair):
    n=len(pool);v=np.zeros((n,n,len(AXES)),float)
    for i,a in enumerate(pool):
        for j in range(i+1,n):v[i,j]=v[j,i]=pair(a,pool[j])
    return v

def pair_mean(rosters,D):
    k=len(rosters[0]);assert k>=2 and all(len(a)==k for a in rosters)
    out=[];step=max(1,min(64,500000//(k*k*D.shape[2])))
    for i in range(0,len(rosters),step):
        j=np.array([sorted(a) for a in rosters[i:i+step]],int)
        out.extend((D[j[:,:,None],j[:,None,:]].sum((1,2))/(k*(k-1))).tolist())
    return np.asarray(out)

def metrics(rosters,D,scales,mask,values,pool_bins,pool_range):
    x=pair_mean(rosters,D)
    # Other axes' raw means are retained. Normalization of the two primary
    # axes uses local pool means fixed across all draws.
    x[:,0]/=scales[0];x[:,1]/=scales[1]
    cov=np.array([union(mask[j] for j in a).bit_count()/pool_bins for a in rosters])
    rg=np.array([np.ptp(values[list(a)])/pool_range for a in rosters])
    assert np.all((cov>0)&(cov<=1+EPS)) and np.all((rg>=0)&(rg<=1+EPS))
    return np.column_stack([x,cov,rg])

def collect(net,traits,tax,dist,masks,pair,eligible):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(traits)&net.name.map(fm).eq(net.family)]
    want={}
    for row in eligible.itertuples(index=False):
        want.setdefault((row.study,row.year,row.site),{})[row.plant]=row.roster
    rng=np.random.default_rng(SEED)
    rows=[];diag=collections.Counter();halves=[]
    for (study,year,lat,lon),s in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        site=(lat,lon);key=(study,year,site)
        if key not in want:continue
        e=s[[PLANT,"name"]].drop_duplicates()
        local=sorted(e.name.unique());ix={n:i for i,n in enumerate(local)}
        plant_rosters=e.groupby(PLANT).name.agg(set).to_dict()
        plants=sorted(plant_rosters)
        rr=[{ix[v] for v in plant_rosters[p]} for p in plants]
        # The two blocks preserve each plant's number of climate-supported
        # and unsupported visitors as well as all original species degrees.
        has=np.array([int(n in dist) for n in local],int)
        pool=[n for n in local if n in dist];pi={ix[n]:i for i,n in enumerate(pool)}
        assert len(pool)>=5
        D=site_matrix(pool,pair)
        scale=D.sum((0,1))/(len(pool)*(len(pool)-1))
        vals=np.array([traits[n] for n in pool])
        if scale[0]<=EPS or scale[1]<=EPS:
            diag["degenerate_sites"]+=1;diag["degenerate_records"]+=len(want[key]);continue
        pool_range=float(np.ptp(vals));assert pool_range>EPS
        bit=[masks[n] for n in pool];nb=union(bit).bit_count()
        sims,info=constrained_bank(rr,has,rng,DRAWS)
        diag.update(info);diag["simulated_sites"]+=1
        diag["frozen_sites"]+=int(info["sample_changes"]==0)
        for p,a,draws in zip(plants,rr,zip(*sims)):
            if p not in want[key]:continue
            assert {local[j] for j in a}==want[key][p]
            assert len(a)>=3 and all(has[j] for j in a)
            assert all(all(has[j] for j in z) for z in draws)
            a0={pi[j] for j in a};z0=[{pi[j] for j in z} for z in draws]
            o=metrics([a0],D,scale,bit,vals,nb,pool_range)[0]
            n=metrics(z0,D,scale,bit,vals,nb,pool_range);f=n.mean(0)
            raw_o=o[:2]*scale[:2];raw_f=f[:2]*scale[:2]
            row=dict(study=study,year=int(year),site=site,plant=p,degree=len(a),
                     pool_itd=float(scale[0]),pool_thermal=float(scale[1]),
                     itd_raw_obs=float(raw_o[0]),itd_raw_ref=float(raw_f[0]),
                     thermal_raw_obs=float(raw_o[1]),thermal_raw_ref=float(raw_f[1]),
                     changed=float(any(a!=z for z in draws)))
            for k,ov,nv in zip(KEYS,o,f):
                row[k+"_obs"]=float(ov);row[k+"_ref"]=float(nv);row[k+"_gain"]=float(nv-ov)
            row["differential_gain"]=row["itd_gain"]-row["thermal_gain"]
            h=n[:DRAWS//2].mean(0)-n[DRAWS//2:].mean(0)
            halves.append(abs(h[0]-h[1]))
            rows.append(row)
    assert len(rows)+diag["degenerate_records"]==len(eligible)
    diag["median_differential_split_half_gap"]=float(np.median(halves)) if halves else None
    return pd.DataFrame(rows),dict(diag)

def panel(r,mp):
    if r.empty:return {"status":"no_rows","supported":False}
    sup=support(r,mp)
    gate=sup["groups"]>=10 and sup["plants"]>=50 and sup["genera"]>=20 and sup["sites"]>=30
    if not gate:return {"status":"support_gate_failed","support":sup,"supported":False}
    cols=[k+s for k in KEYS for s in ("_obs","_ref","_gain")]
    cols+=["differential_gain","pool_itd","pool_thermal","itd_raw_obs","itd_raw_ref",
           "thermal_raw_obs","thermal_raw_ref","changed"]
    z=means(r,cols)
    assert abs(z["differential_gain"]-z["itd_gain"]+z["thermal_gain"])<1e-10
    def infer(o,n,g):
        t=r.assign(size_obs=r[o],size_null=r[n],size_gain=r[g])
        i=cluster_infer(t,mp,site_columns=("study","year","site"))
        assert abs(i["estimate"]-z[g])<1e-10
        return i
    primary=infer("thermal_gain","itd_gain","differential_gain")
    # Each marginal interval is descriptive; no claim of equivalence if it
    # spans zero. Coverage gain is reference minus observed (positive deficit).
    details={k:infer(k+"_obs",k+"_ref",k+"_gain") for k in ("itd","thermal","joint_bin_coverage")}
    return {"status":"estimated","support":sup,"means":z,"primary_differential":primary,
            "marginal_descriptive_inference":details,"supported":bool(primary["supported"])}

def self_test():
    # Same degrees and climate membership by construction; compare two
    # complete rosters with a broader climate union but smaller size range.
    D=np.zeros((4,4,len(AXES)))
    t=np.array([0.,1.,3.,4.]);w=np.array([0.,4.,1.,2.])
    D[:,:,0]=np.abs(t[:,None]-t[None,:]);D[:,:,1]=np.abs(w[:,None]-w[None,:])
    v=metrics([{0,1},{2,3}],D,np.ones(len(AXES)),[1,6,1,1],t,3,4.)
    assert np.allclose(v[:,0],[1,1]) and np.allclose(v[:,1],[4,1])
    assert np.allclose(v[:,-2],[1,1/3]) and np.allclose(v[:,-1],[.25,.25])
    a=[{0,1,2},{0,2,3},{1,3,4},{0,4}]
    has=np.array([1,1,1,1,0])
    sims,_=constrained_bank(a,has,np.random.default_rng(41),40)
    assert all(all(has[j] for j in z[0]) and all(has[j] for j in z[1]) for z in sims)
    print("FD_MACRO_ROSTER_CLIMATE_SPACE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    if args.out is None:p.error("--out required")
    old=json.loads(LEDGER.read_text())["result"]
    schema=json.loads(SCHEMA.read_text())["result"]["source"]
    data,receipt=acquire()
    assert receipt["version_id"]==schema["version_id"]=="229629" and receipt["member_pins"]==schema["member_pins"]
    dist,census=distributions(data)
    assert census==old["distribution_census"]
    masks,bc=make_bins(data,dist);del data
    tax,m,_,pins=load_traits();itd,_=corrected_traits(m,"bee")
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,d,5_000_000,b) for f,(d,b) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476 and pins==old["trait_pins"] and npins==old["network_pins"]
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    val,_=prepare_network(raw,md,eligible_study_year=keys);dis,_=prepare_network(raw,md)
    pair,base=pair_distances(itd,dist);panels={}
    for label,net in (("validation",val),("discovery",dis)):
        r,flow=roster_census(net,itd,tax,{"STI":dist,"SCI":dist});r,na=assign_genus(r)
        par=old["panels"][label]
        assert flow==par["network"] and na==par["name_audit"] and len(r)==par["parent_records"]
        eligible=r.loc[r.site_coverage&r.sti_complete].copy()
        assert len(eligible)==par["eligible_records"] and support(eligible,mp)==par["primary"]["support"]
        # Replay the published nearest/uniform primary before the new
        # roster-level allocation question; same pairs and original weighting.
        replay_rows=[backup_metrics(a,itd,dist,base) for a in eligible.roster]
        re=eligible.reset_index(drop=True).join(pd.DataFrame(replay_rows))
        replay=means(re,["thermal_w1_nearest","thermal_w1_uniform","thermal_w1_gain","itd_nearest","itd_uniform"])
        assert all(abs(v-par["primary"]["means"][k])<1e-10 for k,v in replay.items())
        z,di=collect(net,itd,tax,dist,masks,pair,eligible)
        z,nm=assign_genus(z);assert len(z)==len(eligible)-di.get("degenerate_records",0)
        ans={"original_support":support(eligible,mp),"parent_replay":replay,"simulation":di,"name_audit":nm,
             "primary":panel(z,mp),"degree_ge4_descriptive":panel(z.loc[z.degree.ge(4)],mp)}
        if label=="validation":ans["exclude_discovery_linked_descriptive"]=panel(z.loc[~z.study.map(mp).isin(disc)],mp)
        panels[label]=ans
        print("FD_MACRO_ROSTER_CLIMATE_SPACE_PANEL",label,json.dumps(ans,allow_nan=False),flush=True)
    out={"source_receipt":receipt,"trait_pins":pins,"network_pins":npins,"distribution_census":census,
         "joint_bin_census":bc,"unique_pair_distances":pair.cache_info().currsize,"panels":panels,
         "primary_supported":panels["validation"]["primary"]["supported"],
         "scope":"Original complete climate rosters; observed-vs-coverage-block-fixed margins, site-pool-normalized morphology minus thermal W1 deficit. Descriptive joint climate bin occupancy, not hypervolume, actual response diversity or climate persistence."}
    args.out.parent.mkdir(parents=True,exist_ok=True);args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MACRO_ROSTER_CLIMATE_SPACE_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
