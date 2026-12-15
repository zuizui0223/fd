#!/usr/bin/env python3
"""Local partner-set size dispersion, independent of cross-site turnover selection."""
import argparse,collections,json,pathlib,tempfile
import numpy as np
import pandas as pd
from external_eupolltrait_size_turnover import load_traits
from external_eupolltrait_size_qc_family import corrected_traits
from external_eupolltrait_visitor_genus import genus_design
from external_eupolltrait_disjoint_validation import scope
from external_eupolltrait_provenance import components,cluster_infer
from external_eupolltrait_intake import prepare_network
from external_euppollnet_bee_loss import BASE,SOURCES,PLANT,download
from external_euppollnet_curveball import simulate,DRAWS,SEED
from external_euppollnet_spatial_scaling import assign_genus,infer,fixed_weights

def distinct_dispersion(ids,D):
    i=np.array(sorted(ids),dtype=int);k=len(i)
    assert k>=2 and len(set(i))==k
    return float(D[np.ix_(i,i)].sum()/(k*(k-1)))

def sampled_dispersion(sets,D,E):
    k=len(sets[0]);assert k>=2
    n=len(sets);chunk=max(1,min(64,1000000//(k*k)))
    out=[]
    for start in range(0,n,chunk):
        i=np.array([sorted(a) for a in sets[start:start+chunk]],dtype=int)
        assert i.ndim==2 and i.shape[1]==k
        ds=D[i[:,:,None],i[:,None,:]].sum(axis=(1,2))/(k*(k-1))
        es=E[i[:,:,None],i[:,None,:]].sum(axis=(1,2))/(k*(k-1))
        out.extend(zip(ds,es))
    return np.array(out)

def local_network(d,tab,tax):
    fm=tax.set_index("name").family.to_dict()
    q=d.loc[d.group.eq("bee")&d.name.isin(tab)&d.name.map(fm).eq(d.family)].copy()
    names=sorted(q.name.unique());ix={x:i for i,x in enumerate(names)}
    T=np.array([tab[k] for k in names]);D=np.abs(T[:,None]-T[None,:])
    groups,codes,E0,movable=genus_design(names,fm,T)
    E=E0[codes[:,None],codes[None,:]];np.fill_diagonal(E,0.)
    rng=np.random.default_rng(SEED);rows=[];diag=collections.Counter();moves=[];halfgap=[]
    for (study,year),g in q.groupby(["Study_id","year"],sort=True):
        for coord,s in g.groupby(["Latitude","Longitude"],sort=True):
            edge=s[[PLANT,"name"]].drop_duplicates()
            diag["candidate_sites"]+=1
            if edge[PLANT].nunique()<5 or edge.name.nunique()<5:
                diag["small_sites"]+=1;continue
            pp=edge.groupby(PLANT).name.agg(set).to_dict();plants=sorted(pp)
            rr=[{ix[x] for x in pp[k]} for k in plants]
            sims,info=simulate(rr,DRAWS,rng)
            diag["eligible_sites"]+=1
            diag["frozen_sites"]+=int(info["sample_changes"]==0)
            moves.append(info["sample_changes"])
            for p,a,draws in zip(plants,rr,zip(*sims)):
                diag["all_focal_site_records"]+=1
                if len(a)<2:
                    diag["single_visitor_focal_records"]+=1;continue
                assert all(len(x)==len(a) for x in draws)
                obs=distinct_dispersion(a,D);genus_obs=distinct_dispersion(a,E)
                values=sampled_dispersion(draws,D,E)
                assert values.shape==(DRAWS,2)
                null,genus_null=values.mean(0)
                gain=float(null-obs);gg=float(genus_null-genus_obs)
                halfgap.append(abs(values[:DRAWS//2,0].mean()-values[DRAWS//2:,0].mean()))
                rows.append({"study":study,"year":int(year),"plant":p,"site":coord,"degree":len(a),
                    "size_obs":obs,"size_null":float(null),"size_gain":gain,
                    "genus_obs":genus_obs,"genus_null":float(genus_null),"genus_gain":gg,"genus_residual":gain-gg})
    out=pd.DataFrame(rows)
    return out,{"linked_visits":len(q),"linked_species":len(names),"studies_with_visits":int(q.Study_id.nunique()),**dict(diag),
       "distinct_pair_focal_records":len(rows),
       "median_site_sample_changes":float(np.median(moves)) if moves else None,
       "median_absolute_null_split_half_gap":float(np.median(halfgap)) if halfgap else None,
       "degree_quantiles":np.quantile(out.degree,[0,.25,.5,.75,1]).tolist() if len(out) else []}

def panel(rows,mp):
    if rows.empty:return {"status":"no_rows","supported":False}
    r,audit=assign_genus(rows)
    if r.empty:return {"status":"no_exact_names","supported":False}
    cols=["size_obs","size_null","size_gain","genus_obs","genus_null","genus_gain","genus_residual"]
    q=r.groupby(["study","year","plant","genus"],as_index=False)[cols].mean()
    w=fixed_weights(q);means={k:float(np.average(q[k],weights=w)) for k in cols}
    assert abs(means["size_gain"]-means["genus_gain"]-means["genus_residual"])<1e-10
    sites=len(r[["study","year","site"]].drop_duplicates())
    group=cluster_infer(r,mp,site_columns=("study","year","site"))
    assert abs(group["estimate"]-means["size_gain"])<1e-10
    return {"name_audit":audit,"focal_plant_site_records":len(r),"contributing_sites":sites,
       "study_equal":means,"study_plant_genus_inference":infer(q,"size_gain"),
       "component_plant_genus_inference":group,
       "descriptive_genus_label_residual":infer(q,"genus_residual"),
       "supported":bool(sites>=30 and group["supported"])}

def self_test():
    t=np.array([0.,1.,3.]);D=np.abs(t[:,None]-t[None,:])
    assert distinct_dispersion({0,1},D)==1 and distinct_dispersion({0,1,2},D)==2
    z=sampled_dispersion([{0,1},{0,2},{1,2}],D,D)
    assert np.allclose(z,[[1,1],[3,3],[2,2]])
    print("FD_EUPOLLTRAIT_LOCAL_DISPERSION_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=pathlib.Path);p.add_argument("--self-test",action="store_true");a=p.parse_args()
    self_test()
    if a.self_test:return
    tax,m,meta,pins=load_traits();tab,selection=corrected_traits(m,"bee")
    with tempfile.TemporaryDirectory() as td:
        w=pathlib.Path(td);npins={}
        for f,(sha,blob) in SOURCES.items():npins[f]=download(BASE+f,w/f,sha,5_000_000,blob)
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding="utf-8",encoding_errors="replace",low_memory=False);assert len(raw)==623476
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
        keys,sa=scope(md);mp,ma=components(md)
        disc={mp[s] for s in sa["discovery_study_ids"]}
        d,na=prepare_network(raw,md);v,va=prepare_network(raw,md,eligible_study_year=keys)
        assert not set(d.Study_id)&set(v.Study_id)
        rd,dd=local_network(d,tab,tax);rv,dv=local_network(v,tab,tax)
        assert dd["linked_species"]==484 and dd["linked_visits"]==45164 and dd["eligible_sites"]==126
        assert dv["linked_species"]==501 and dv["linked_visits"]==438950 and dv["eligible_sites"]==633
        strict=rv.loc[~rv.study.map(mp).isin(disc)] if not rv.empty else rv
        out={"source_pins":pins,"network_source_pins":npins,"selection":selection,"scope_audit":sa,
           "metadata_components":ma,"discovery_network":dd,"validation_network":dv,
           "discovery_descriptive":panel(rd,mp),"primary_validation":panel(rv,mp),
           "descriptive_discovery_component_disjoint":panel(strict,mp),
           "scope":"Post-discovery direct within-site size dispersion among distinct visitor species of each plant. All eligible local subwebs, no cross-site turnover or shared-overlap conditioning, fixed binary margins and plant degree. Minimum 2 partners; mean over distinct pairs, not singleton-padded Rao Q. Study equal, component x plant genus support gate. Genus-label expectations descriptive; not direct evidence of plant preference, local causal filtering, independent publisher replication, generalized FD or pollination effectiveness."}
        a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False))
        print("FD_EUPOLLTRAIT_LOCAL_DISPERSION_RESULT",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
