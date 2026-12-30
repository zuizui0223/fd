#!/usr/bin/env python3
"""Observed other-genus local partner alternatives: degree/phylogeny matched."""
import argparse
from collections import defaultdict, Counter
from pathlib import Path
import tempfile

import numpy as np
from scipy.stats import rankdata

from external_global_bidirectional_multitrait import (
    genus, web, block, load_bees, read_globi, plant_tree, bee_tree,
    distance_matrix, metrics, emit, save,
)
from external_global_bidirectional_flower_architecture import author_source, source_path

PANELS={(500000,"pooled"):39,(500000,"source_cell"):60,
        (1000000,"pooled"):22,(1000000,"source_cell"):36}
DESIGNS={"degree_only":(None,False),"degree_phylo_rank_0.20":(.20,False),
         "degree_phylo_rank_0.10":(.10,False),
         "degree_phylo_rank_0.10_candidate_genus":(.10,True)}
PRIMARY="degree_phylo_rank_0.10"
MIN_EDGES=10
MIN_REGIONS=8
COLUMNS=("joint_rms","joint_rank","max_axis","axis_1","axis_2","axis_3",
         "phylo_rank","phylo_scaled","degree")
SIDES=("plant","bee")


def midrank(a):
    # Empirical CDF midrank (ties equal), conditioned on focal and local pool.
    # Candidate species are equally weighted; not equivalent physical units.
    return (rankdata(a,method="average")-.5)/len(a)


def match_candidates(value,observed,degree,gid,width,by_genus):
    """Match observed/unrecorded candidate species in pre-specified strata.
    Equal mass per arm per common stratum, proportional to min arm count.
    A focal edge with no overlap returns None, not a zero effect.
    """
    groups=[defaultdict(list),defaultdict(list)]
    for i in range(len(value)):
        key=(int(degree[i]),)
        if width is not None:
            key+= (int(np.floor(min(value[i,6],1-1e-12)/width)),)
        if by_genus:key+=(int(gid[i]),)
        groups[int(observed[i])][key].append(i)
    keys=sorted(groups[0].keys()&groups[1].keys())
    if not keys:return None
    w=np.zeros((2,len(value)))
    mass=sum(min(len(groups[0][k]),len(groups[1][k])) for k in keys)
    for k in keys:
        n=min(len(groups[0][k]),len(groups[1][k]))
        for j in (0,1):
            ids=groups[j][k];w[j,ids]=n/(mass*len(ids))
        assert abs(w[0,groups[0][k]].sum()-w[1,groups[1][k]].sum())<1e-10
    assert np.allclose(w.sum(1),1) and not w[0,observed].any() and not w[1,~observed].any()
    means=w@value
    assert abs(means[0,-1]-means[1,-1])<1e-9
    return {"means":means,"contrast":means[0]-means[1],
            "candidate_n":(w>0).sum(1).tolist(),"strata":len(keys),"mass":mass,
            "effective_n":(1/(w*w).sum(1)).tolist()}


def focal_edges(rosters,side,D,phy,gid):
    # D rows: RMS joint distance and its three component distances.
    # For each observed edge fix the OTHER endpoint and local graph. Candidate
    # species are from other recorded genera on the focal side.
    own,other=rosters[side],rosters[1-side]
    pool=np.asarray(sorted(own),int)
    coverage={};matched={k:{} for k in DESIGNS}
    for i,partners in sorted(own.items()):
        c=pool[gid[pool]!=gid[i]]
        if len(c):
            degree=np.asarray([len(own[j]) for j in c])
            rms=D[0][i,c]; axes=np.column_stack([a[i,c] for a in D[1:]])
            p=phy[i,c]
            v=np.column_stack([rms,midrank(rms),axes.max(1),axes,midrank(p),p,degree])
            assert v.shape==(len(c),len(COLUMNS)) and np.isfinite(v).all()
        for j in sorted(partners):
            edge=(i,j) if side==0 else (j,i)
            obs=np.asarray([k in other[j] for k in c],bool)
            row={"available_other_genus_species":len(c),"observed_other_genus_species":int(obs.sum()),
                 "observed_other_genera":len(set(gid[c[obs]])),
                 "focal_species_degree":len(partners),"opposite_partner_degree":len(other[j])}
            if len(c):row["pool_nearest_joint_rms"]=float(rms.min())
            if obs.any():
                row.update(observed_nearest_joint_rms=float(rms[obs].min()),
                           observed_nearest_joint_rank=float(v[obs,1].min()),
                           observed_nearest_phylo_scaled=float(p[obs].min()))
            coverage[edge]=row
            if not obs.any() or obs.all():continue
            for name,(width,by_genus) in DESIGNS.items():
                q=match_candidates(v,obs,degree,gid[c],width,by_genus)
                if q is not None:matched[name][edge]=q
    return coverage,matched


def summarize_coverage(rows):
    n=len(rows)
    if not rows:return {}
    obs=[r for r in rows if r["observed_other_genus_species"]]
    available=[r for r in rows if r["available_other_genus_species"]]
    return {"edges":n,"edges_with_other_genus_pool":len(available),
            "edges_with_observed_other_genus_backup":len(obs),
            "backup_fraction":len(obs)/n,
            "backup_given_other_genus_pool":len(obs)/len(available) if available else None,
            "mean_observed_other_genus_species":float(np.mean([r["observed_other_genus_species"] for r in rows])),
            "mean_observed_other_genera":float(np.mean([r["observed_other_genera"] for r in rows])),
            "mean_pool_nearest_joint_rms":float(np.mean([r["pool_nearest_joint_rms"] for r in available])) if available else None,
            "mean_observed_nearest_joint_rms":float(np.mean([r["observed_nearest_joint_rms"] for r in obs])) if obs else None,
            "mean_observed_nearest_joint_rank":float(np.mean([r["observed_nearest_joint_rank"] for r in obs])) if obs else None,
            "mean_observed_nearest_phylo_scaled":float(np.mean([r["observed_nearest_phylo_scaled"] for r in obs])) if obs else None,
            "backup_with_rms_le_0.05_fraction":sum(r["observed_nearest_joint_rms"]<=.05 for r in obs)/n,
            "backup_with_rms_le_0.10_fraction":sum(r["observed_nearest_joint_rms"]<=.10 for r in obs)/n,
            "backup_with_rms_le_0.20_fraction":sum(r["observed_nearest_joint_rms"]<=.20 for r in obs)/n}


def summarize_matched(rows):
    if not rows:return {"edges":0,"status":"no_support"}
    means=np.mean([q["means"] for q in rows],axis=0)
    delta=np.mean([q["contrast"] for q in rows],axis=0)
    assert np.allclose(delta,means[0]-means[1])
    return {"edges":len(rows),"status":"descriptive" if len(rows)>=MIN_EDGES else "below_edge_gate",
            "observed":dict(zip(COLUMNS,map(float,means[1]))),
            "unrecorded":dict(zip(COLUMNS,map(float,means[0]))),
            "unrecorded_minus_observed":dict(zip(COLUMNS,map(float,delta))),
            "mean_abs_phylo_rank_gap":float(np.mean([abs(q["contrast"][6]) for q in rows])),
            "mean_abs_phylo_scaled_gap":float(np.mean([abs(q["contrast"][7]) for q in rows])),
            "candidate_n_unrecorded_observed":np.sum([q["candidate_n"] for q in rows],axis=0).tolist(),
            "mean_effective_n_unrecorded_observed":np.mean([q["effective_n"] for q in rows],axis=0).tolist(),
            "common_strata":sum(q["strata"] for q in rows),"common_stratum_mass":sum(q["mass"] for q in rows)}


def analyze_graph(w,D,phy,gid,scale):
    cov=[];match=[]
    for side in (0,1):
        a,b=focal_edges(w["rosters"],side,D[side],phy[side],gid[side])
        cov.append(a);match.append(b)
    assert cov[0].keys()==cov[1].keys() and len(cov[0])==w["links"]
    result={"cell":w["cell"],"region":block(w["cell"],scale),"source":w["source"],
            "source_count":len(w["sources"]),"edges":w["links"],
            "species":[len(r) for r in w["rosters"]],
            "genera":[len(set(gid[k][list(w["rosters"][k])])) for k in (0,1)],
            "coverage":{s:summarize_coverage(list(a.values())) for s,a in zip(SIDES,cov)},"designs":{}}
    for name in DESIGNS:
        a,b=(m[name] for m in match);common=sorted(a.keys()&b.keys())
        # Primary per-side comparison, then same-focal-edge comparison on
        # the intersection of eligible edges, equal edge weights in each.
        result["designs"][name]={"side_specific":{s:summarize_matched(list(m.values())) for s,m in zip(SIDES,(a,b))},
                                 "same_focal_edges":{s:summarize_matched([m[e] for e in common]) for s,m in zip(SIDES,(a,b))}}
        assert all(v["edges"]==len(common) for v in result["designs"][name]["same_focal_edges"].values())
    return result


def regional_values(graphs,fn):
    by=defaultdict(list)
    for g in graphs:by[tuple(g["region"])].append(fn(g))
    return {str(k):float(np.mean(v)) for k,v in sorted(by.items())}


def stat(values):
    v=list(values.values())
    if not v:return {"regions":0,"mean":None,"eight_region_descriptive_gate":False}
    return {"regions":len(v),"mean":float(np.mean(v)),"min":min(v),"max":max(v),
            "positive_regions":sum(a>1e-12 for a in v),"negative_regions":sum(a<-1e-12 for a in v),
            "eight_region_descriptive_gate":len(v)>=MIN_REGIONS}


def rollup(graphs):
    out={"graphs":len(graphs),"recorded_edge_instances":sum(g["edges"] for g in graphs),
         "regions":len({tuple(g["region"]) for g in graphs}),"coverage":{},"designs":{}}
    # Equal graph weights within a geographic block; equal blocks across
    # geography. Counts remain edge instances, not independent replicates.
    for s in SIDES:
        cov={}
        for k in ("backup_fraction","backup_given_other_genus_pool","mean_observed_other_genera",
                  "mean_pool_nearest_joint_rms","mean_observed_nearest_joint_rms",
                  "mean_observed_nearest_joint_rank","mean_observed_nearest_phylo_scaled",
                  "backup_with_rms_le_0.05_fraction","backup_with_rms_le_0.10_fraction","backup_with_rms_le_0.20_fraction"):
            gg=[g for g in graphs if g["coverage"][s][k] is not None]
            cov[k]=stat(regional_values(gg,lambda g:g["coverage"][s][k]))
        cov["edge_instances_with_observed_other_genus_backup"]=sum(g["coverage"][s]["edges_with_observed_other_genus_backup"] for g in graphs)
        out["coverage"][s]=cov
    out["coverage_bee_minus_plant"]=stat(regional_values(graphs,lambda g:g["coverage"]["bee"]["backup_fraction"]-g["coverage"]["plant"]["backup_fraction"]))
    for name in DESIGNS:
        out["designs"][name]={}
        for mode in ("side_specific","same_focal_edges"):
            def get(g,s):return g["designs"][name][mode][s]
            res={}
            for s in SIDES:
                gg=[g for g in graphs if get(g,s)["edges"]>=MIN_EDGES]
                rr={"candidate_edges_all_graphs":sum(get(g,s)["edges"] for g in graphs),
                    "eligible_edges":sum(get(g,s)["edges"] for g in gg),"eligible_graphs":len(gg),
                    "contrasts":{}}
                for k in COLUMNS:
                    rr["contrasts"][k]=stat(regional_values(gg,lambda g:get(g,s)["unrecorded_minus_observed"][k]))
                for k in ("mean_abs_phylo_rank_gap","mean_abs_phylo_scaled_gap"):
                    rr[k]=stat(regional_values(gg,lambda g:get(g,s)[k]))
                res[s]=rr
            if mode=="same_focal_edges":
                gg=[g for g in graphs if all(get(g,s)["edges"]>=MIN_EDGES for s in SIDES)]
                res["bee_minus_plant"]={k:stat(regional_values(gg,lambda g:get(g,"bee")["unrecorded_minus_observed"][k]-get(g,"plant")["unrecorded_minus_observed"][k]))
                                         for k in ("joint_rank","joint_rms","max_axis")}
            out["designs"][name][mode]=res
    return out


def analysis_panel(d,names,D,phy,gid,scale,grain):
    ix=[{s:i for i,s in enumerate(n)} for n in names]
    webs=web(d,*ix,scale,grain)
    assert len(webs)==PANELS[scale,grain], "parent graph cohort drift"
    rows=[analyze_graph(w,D,phy,gid,scale) for w in webs]
    return {"scale_km":scale//1000,"grain":grain,"summary":rollup(rows),"graphs":rows}


def compact(q):
    # All prespecified contrasts, including residual phylogenetic imbalance,
    # and common-support counts are retained in logs. Full graph data in artifact.
    return {k:q[k] for k in ("scale_km","grain","summary")}


def main(args):
    out={"status":"started","scope":"Same external-only exact-tree GloBI carrier; observed local other-genus partner alternatives, conditional on local recorded degree and phylogenetic proximity. Not temporal turnover or pollination efficacy.",
         "specification":{"designs":DESIGNS,"primary":PRIMARY,"min_focal_edges_per_graph":MIN_EDGES,"min_regions":MIN_REGIONS,
                          "axis_names":{"plant":["tube_length_rank","shape","symmetry"],"bee":["ITD_rank","hair_length_rank","hair_density_rank"]}},"panels":[]}
    save(args.out,out)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);pt,pr=author_source(work,cache_path=args.author_cache);bt,family,tax,br=load_bees()
            gp=args.globi if args.globi else work/"globi.csv";gr=source_path(gp)
            d,flow=read_globi(gp,pt,bt,family)
            assert (flow["plants"],flow["bees"],flow["provenance_deduplicated_rows"])==(459,231,9408)
            pm,pdist,prc=plant_tree(work);bm,bdist,brc=bee_tree(tax,sorted(set(d.bee)),work)
            d=d.loc[d.plant.isin(pm)&d.bee.isin(bm)].copy()
            assert (d.plant.nunique(),d.bee.nunique(),len(d))==(389,205,8128)
            names=[sorted(set(d.plant)),sorted(set(d.bee))]
            D=[metrics(names[0],pt,[False,True,True]),metrics(names[1],bt,[False]*3)]
            phy=[distance_matrix(n,f) for n,f in zip(names,(pdist,bdist))]
            phy=[p/max(1e-12,p.max()) for p in phy]
            gid=[np.unique([genus(s) for s in n],return_inverse=True)[1] for n in names]
            out.update(sources={"flower":pr,"bee":br,"globi":gr,"plant_tree":prc,"bee_tree":brc},
                       replayed_flow=flow,tree_cohort={"plants":389,"bees":205,"rows":8128})
            save(args.out,out)
            for scale,grain in PANELS:
                q=analysis_panel(d,names,D,phy,gid,scale,grain)
                out["panels"].append(q);save(args.out,out)
                emit("FD_LOCAL_TRAIT_BACKUP_PANEL",compact(q))
            out["status"]="completed";save(args.out,out)
            emit("FD_LOCAL_TRAIT_BACKUP_COMPLETE",{"panels":len(out["panels"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,out);raise


def self_test():
    assert np.allclose(midrank([0,0,1]),[1/3,1/3,5/6])
    # Two common degree strata; extra unmatched candidate excluded.
    v=np.zeros((5,len(COLUMNS)));v[:,0]=[.1,.5,.2,.4,.7];v[:,-1]=[1,1,2,2,3];v[:,6]=.05
    obs=np.array([True,False,True,False,False]);q=match_candidates(v,obs,v[:,-1],np.arange(5),.10,False)
    assert q["candidate_n"]==[2,2] and q["mass"]==2 and np.isclose(q["contrast"][0],.3)
    assert match_candidates(v,obs,v[:,-1],np.arange(5),.10,True) is None
    v[~obs,6]=.9
    assert match_candidates(v,obs,v[:,-1],np.arange(5),.10,False) is None
    # Synthetic two blocks of connected components, each other-genus backup
    # has identical traits, all available unrecorded candidates differ.
    r={i:{2*(i//2),2*(i//2)+1} for i in range(6)}
    w={"rosters":(r,r),"cell":(0,0),"source":"synthetic","sources":{"synthetic"},"links":12}
    t=np.repeat([0.,.5,1.],2);m=np.abs(t[:,None]-t);d=[m]*4
    phy=np.ones((6,6))-np.eye(6);g=np.arange(6)
    row=analyze_graph(w,[d,d],[phy,phy],[g,g],500000)
    for s in SIDES:
        assert row["coverage"][s]["backup_fraction"]==1
        q=row["designs"][PRIMARY]["same_focal_edges"][s]
        assert q["edges"]==12 and q["unrecorded_minus_observed"]["joint_rank"]>0
        assert q["unrecorded_minus_observed"]["phylo_rank"]==0
    z=rollup([row])
    assert z["designs"][PRIMARY]["same_focal_edges"]["bee_minus_plant"]["joint_rank"]["mean"]==0
    assert not z["designs"][PRIMARY]["same_focal_edges"]["plant"]["contrasts"]["joint_rank"]["eight_region_descriptive_gate"]
    # All focal genuses equal: no eligibility, no false zero contrasts.
    no=analyze_graph(w,[d,d],[phy,phy],[np.zeros(6,int)]*2,500000)
    assert no["coverage"]["plant"]["backup_fraction"]==0
    assert rollup([no])["designs"][PRIMARY]["side_specific"]["plant"]["contrasts"]["joint_rank"]["mean"] is None
    print("FD_LOCAL_TRAIT_BACKUP_SELF_TEST_PASS",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path)
    p.add_argument("--author-cache",type=Path)
    p.add_argument("--out",type=Path,default=Path("/tmp/global_local_trait_backup.json"))
    args=p.parse_args()
    if args.self_test:self_test()
    else:main(args)
