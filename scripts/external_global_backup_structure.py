#!/usr/bin/env python3
"""Decompose bidirectional local backup into degree structure and lineage organization."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import tempfile
import numpy as np

from external_global_bidirectional_multitrait import (
    SEED, genus, web, block, load_bees, read_globi, plant_tree, bee_tree,
    distance_matrix, metrics, emit, save,
)
from external_global_bidirectional_flower_architecture import author_source, source_path
from external_global_joint_trait_pairing import stable_seed
from external_global_local_trait_backup import PANELS, SIDES, midrank, stat, regional_values

# Degree-only: fixed recorded species and degrees. Genus-degree: also fix
# each species' number of recorded partners in every opposite-side genus.
NULLS=("degree","genus_degree")
CHAINS=2
DRAWS=48
BURN_MULT=20
THIN_MULT=3
METRICS=("backup_fraction","trait_rank_quality","trait_rank_le_0.10","trait_rank_le_0.25",
         "trait_rank_le_0.50","raw_rms_le_0.10","phylo_rank_quality",
         "joint_trait_phylo_rank_quality","mean_backup_species")
REPLAY={
 (500000,"pooled"):(5761,10,.879451689852969,.5100762079631816,.5292678113519818,.031995234945641104),
 (500000,"source_cell"):(5979,10,.8530987153066395,.519310603370178,.461576061947083,.028196272977675362),
 (1000000,"pooled"):(5147,11,.8894427762612339,.5620377387483116,.6033908204718307,.04136576416568876),
 (1000000,"source_cell"):(5538,11,.8517286494472768,.5419967685854791,.5240430623595458,.03054102276306857),
}


def local_graph(w,D,phy,gid):
    ix=[np.asarray(sorted(r),int) for r in w["rosters"]]
    maps=[{v:i for i,v in enumerate(x)} for x in ix]
    edge={(maps[0][i],maps[1][j]) for i,js in w["rosters"][0].items() for j in js}
    g=[gid[k][ix[k]] for k in (0,1)]
    mats=[]
    for k in (0,1):
        rms=D[k][0][np.ix_(ix[k],ix[k])]
        ph=phy[k][np.ix_(ix[k],ix[k])]
        same=g[k][:,None]==g[k][None,:]
        def ranks(a):
            r=np.full(a.shape,np.inf)
            for i in range(len(a)):
                valid=~same[i]
                if valid.any():r[i,valid]=midrank(a[i,valid])
            return r
        t=ranks(rms);p=ranks(ph)
        mats.append((t,p,np.maximum(t,p),np.where(same,np.inf,rms)))
    assert len(edge)==w["links"]
    return edge,g,mats


def neighbor_lists(edges,n):
    out=[[[] for _ in range(n[0])],[[] for _ in range(n[1])]]
    for i,j in sorted(edges):out[0][i].append(j);out[1][j].append(i)
    return out


def score(edges,g,mats):
    # Full edge denominator, even if no alternative: quality 0 in that
    # case. Rank quality is the area under the local rank coverage curve.
    nb=neighbor_lists(edges,[len(a) for a in g]);n=len(edges)
    out=np.zeros((2,len(METRICS)))
    for k in (0,1):
        tr,ph,both,rms=mats[k]
        for a in nb[1-k]:
            if len(a)<2:continue
            ix=np.ix_(a,a)
            t=tr[ix].min(1); p=ph[ix].min(1); j=both[ix].min(1); r=rms[ix].min(1)
            has=np.isfinite(t)
            out[k]+=np.array([has.sum(),(1-t[has]).sum(),(t<=.10).sum(),
                              (t<=.25).sum(),(t<=.50).sum(),(r<=.10).sum(),
                              (1-p[has]).sum(),(1-j[has]).sum(),
                              np.isfinite(tr[ix]).sum()])
    return out/n


def signatures(edges,g,by_genus):
    if by_genus:
        return (Counter((i,int(g[1][j])) for i,j in edges),
                Counter((j,int(g[0][i])) for i,j in edges))
    return (Counter(i for i,j in edges),Counter(j for i,j in edges))


class TradeChain:
    """Uniform Curveball redistribution inside fixed row-pair/genus blocks.

    Blocks keep their initial row sets and weights forever. Blocks with
    nested row neighborhoods admit no trade and can be omitted exactly.
    Only within-block trades, so both sides' genus marginals stay fixed.
    """
    def __init__(self,edges,g,by_genus):
        d=defaultdict(lambda:defaultdict(set))
        for i,j in sorted(edges):
            key=(int(g[0][i]),int(g[1][j])) if by_genus else (0,0)
            d[key][i].add(j)
        self.blocks=[];self.active=[];self.attempts=0;self.changed=0
        self.mutable_edges=0
        for key,rows in sorted(d.items()):
            ids=sorted(rows);sets=[rows[i].copy() for i in ids]
            self.blocks.append((ids,sets))
            if any(a-b and b-a for a,b in combinations(sets,2)):
                self.active.append((ids,sets))
                self.mutable_edges+=sum(map(len,sets))
        self.weights=np.cumsum([len(x[0]) for x in self.active],dtype=int)
        self.mass=int(self.weights[-1]) if len(self.weights) else 0
        self.sig=signatures(edges,g,by_genus);self.g=g;self.by_genus=by_genus

    def advance(self,rng,n):
        if not self.mass:return
        for _ in range(n):
            bi=int(np.searchsorted(self.weights,rng.integers(self.mass),side="right"))
            _,ss=self.active[bi];m=len(ss)
            i=int(rng.integers(m));j=int(rng.integers(m-1));j+=j>=i
            a,b=ss[i],ss[j]
            x=a-b;y=b-a
            self.attempts+=1
            if not x or not y:continue
            perm=rng.permutation(sorted(x|y));new=set(map(int,perm[:len(x)]))
            if new==x:continue
            common=a&b
            ss[i]=common|new;ss[j]=common|((x|y)-new)
            self.changed+=1

    def edges(self):
        out={(i,j) for ids,ss in self.blocks for i,s in zip(ids,ss) for j in s}
        assert signatures(out,self.g,self.by_genus)==self.sig,"fixed marginal drift"
        return out


def metric_dict(a):
    return {s:dict(zip(METRICS,map(float,row))) for s,row in zip(SIDES,a)}


def null_graph(edges,g,mats,obs,name,seed,draws=DRAWS):
    chains=[];delta=[];swaps=[];attempts=[];mutable=0
    for ci in range(CHAINS):
        rng=np.random.default_rng(stable_seed((seed,name,ci)))
        chain=TradeChain(edges,g,name=="genus_degree")
        mutable=chain.mutable_edges
        if not chain.mass:
            # Fixed null; retain defined zero residual, not evidence of
            # variation. Only one copy necessary for an immutable graph.
            return {"status":"immutable","expected":metric_dict(obs),
                    "residual":metric_dict(np.zeros_like(obs)),"null_sd":metric_dict(np.zeros_like(obs)),
                    "chain_mean_abs_gap":metric_dict(np.zeros_like(obs)),
                    "draws_per_chain":0,"mutable_block_edge_fraction":0.,
                    "mean_edge_turnover":0.,"changed_trades":0,"attempted_trades":0}
        chain.advance(rng,BURN_MULT*chain.mass)
        chain_vals=[]
        for _ in range(draws):
            chain.advance(rng,THIN_MULT*chain.mass)
            e=chain.edges();assert len(e)==len(edges)
            z=score(e,g,mats)
            if name=="genus_degree":
                # Each partner's genus-degree vector fixes other-genus
                # backup existence and counts for *every* graph.
                assert np.allclose(z[:,[0,8]],obs[:,[0,8]],atol=1e-12)
            chain_vals.append(z);delta.append(1-len(e&edges)/len(edges))
        chains.append(np.asarray(chain_vals))
        swaps.append(chain.changed);attempts.append(chain.attempts)
    v=np.asarray(chains);expected=v.mean((0,1));sd=v.reshape(-1,*obs.shape).std(0)
    return {"status":"sampled_movement" if any(x>0 for x in delta) else "no_realized_movement",
            "expected":metric_dict(expected),"residual":metric_dict(obs-expected),
            "null_sd":metric_dict(sd),"chain_mean_abs_gap":metric_dict(np.abs(v[0].mean(0)-v[1].mean(0))),
            "draws_per_chain":draws,"mutable_block_edge_fraction":mutable/len(edges),
            "mean_edge_turnover":float(np.mean(delta)),"changed_trades":sum(swaps),"attempted_trades":sum(attempts)}


def analyze_graph(w,D,phy,gid,scale,grain,draws=DRAWS):
    edges,g,mats=local_graph(w,D,phy,gid);obs=score(edges,g,mats)
    return {"cell":w["cell"],"region":block(w["cell"],scale),"source":w["source"],
            "edges":len(edges),"species":[len(x) for x in g],"genera":[len(set(x)) for x in g],
            "observed":metric_dict(obs),
            "nulls":{name:null_graph(edges,g,mats,obs,name,(SEED,scale,grain,w["cell"],w["source"]),draws)
                     for name in NULLS}}


def summary(rows):
    out={"graphs":len(rows),"regions":len(set(tuple(g["region"]) for g in rows)),
         "recorded_edge_instances":sum(g["edges"] for g in rows),"nulls":{}}
    def aggregate(gg,f):
        return stat(regional_values(gg,f))
    def directional(gg,get):
        ans={}
        for k in METRICS:
            a=aggregate(gg,lambda g:get(g)["plant"][k]);b=aggregate(gg,lambda g:get(g)["bee"][k])
            gap=aggregate(gg,lambda g:get(g)["plant"][k]-get(g)["bee"][k])
            ans[k]={"plant":a,"bee":b,"plant_minus_bee":gap}
        return ans
    out["observed"]=directional(rows,lambda g:g["observed"])
    for name in NULLS:
        null=lambda g:g["nulls"][name]
        moving=[g for g in rows if null(g)["status"]=="sampled_movement"]
        q={"status_counts":dict(Counter(null(g)["status"] for g in rows)),
           "moving_graphs":len(moving),"moving_edges":sum(g["edges"] for g in moving),
           "mutable_block_edge_fraction":aggregate(rows,lambda g:null(g)["mutable_block_edge_fraction"]),
           "mean_edge_turnover":aggregate(rows,lambda g:null(g)["mean_edge_turnover"]),
           "expected":directional(rows,lambda g:null(g)["expected"]),
           "residual_all":directional(rows,lambda g:null(g)["residual"]),
           "residual_moving":directional(moving,lambda g:null(g)["residual"]),
           "chain_mean_abs_gap":directional(rows,lambda g:null(g)["chain_mean_abs_gap"])}
        q["regional_backup_gap"]={phase:regional_values(rows,lambda g:get(g)["plant"]["backup_fraction"]-get(g)["bee"]["backup_fraction"])
                                  for phase,get in (("observed",lambda g:g["observed"]),("expected",lambda g:null(g)["expected"]),("residual",lambda g:null(g)["residual"]))}
        q["regional_trait_quality_gap"]={phase:regional_values(rows,lambda g:get(g)["plant"]["trait_rank_quality"]-get(g)["bee"]["trait_rank_quality"])
                                         for phase,get in (("observed",lambda g:g["observed"]),("expected",lambda g:null(g)["expected"]),("residual",lambda g:null(g)["residual"]))}
        out["nulls"][name]=q
    return out


def replay(s,scale,grain):
    n,r,p,b,pr,br=REPLAY[scale,grain]
    assert s["recorded_edge_instances"]==n and s["regions"]==r
    for key,values in (("backup_fraction",(p,b)),("raw_rms_le_0.10",(pr,br))):
        for side,x in zip(SIDES,values):
            assert abs(s["observed"][key][side]["mean"]-x)<1e-10,"PR185 observed coverage replay drift"


def compact(q):
    # Keep full side-specific metrics and residuals in artifact; key
    # outcomes and Monte Carlo diagnostics in log.
    s=q["summary"];keys=("backup_fraction","trait_rank_quality","trait_rank_le_0.25",
                        "raw_rms_le_0.10","phylo_rank_quality","joint_trait_phylo_rank_quality")
    out={k:s[k] for k in ("graphs","regions","recorded_edge_instances")}
    out["observed"]={k:s["observed"][k] for k in keys};out["nulls"]={}
    for name,n in s["nulls"].items():
        val={k:n[k] for k in ("status_counts","moving_graphs","moving_edges","mutable_block_edge_fraction","mean_edge_turnover","regional_backup_gap","regional_trait_quality_gap")}
        for phase in ("expected","residual_all","residual_moving","chain_mean_abs_gap"):
            val[phase]={k:n[phase][k] for k in keys}
        out["nulls"][name]=val
    return {"scale_km":q["scale_km"],"grain":q["grain"],"verified_parent_replay":True,"summary":out}


def main(args):
    out={"status":"started","scope":"Fixed local recorded species and degrees, then exact species-by-partner-genus degrees. Structural expectation versus observed other-genus trait redundancy, not causal replacement or pollination efficacy.",
         "specification":{"nulls":NULLS,"chains":CHAINS,"draws_per_chain":DRAWS,"burnin_attempts_per_active_row":BURN_MULT,
                          "spacing_attempts_per_active_row":THIN_MULT,"metrics":METRICS},"panels":[]}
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
            names=[sorted(set(d.plant)),sorted(set(d.bee))];ix=[{s:i for i,s in enumerate(n)} for n in names]
            D=[metrics(names[0],pt,[False,True,True]),metrics(names[1],bt,[False]*3)]
            phy=[distance_matrix(n,f) for n,f in zip(names,(pdist,bdist))]
            phy=[p/max(1e-12,p.max()) for p in phy]
            gid=[np.unique([genus(s) for s in n],return_inverse=True)[1] for n in names]
            out.update(sources={"flower":pr,"bee":br,"globi":gr,"plant_tree":prc,"bee_tree":brc},
                       replayed_flow=flow,tree_cohort={"plants":389,"bees":205,"rows":8128})
            save(args.out,out)
            for scale,grain in PANELS:
                ws=web(d,*ix,scale,grain);assert len(ws)==PANELS[scale,grain]
                rows=[analyze_graph(w,D,phy,gid,scale,grain) for w in ws]
                s=summary(rows);replay(s,scale,grain)
                q={"scale_km":scale//1000,"grain":grain,"summary":s,"graphs":rows}
                out["panels"].append(q);save(args.out,out);emit("FD_BACKUP_STRUCTURE_PANEL",compact(q))
            out["status"]="completed";save(args.out,out);emit("FD_BACKUP_STRUCTURE_COMPLETE",{"panels":len(out["panels"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,out);raise


def self_test():
    # In both 2 x 2 genus blocks, switchable observed links; some fixed.
    g=[np.repeat(np.arange(3),2)]*2
    edges={(0,0),(1,1),(0,2),(1,3),(2,0),(3,1),(2,2),(3,3),(4,4),(5,5)}
    nb=neighbor_lists(edges,[6,6])
    w={"rosters":tuple({i:set(v) for i,v in enumerate(side)} for side in nb),
       "links":len(edges),"cell":(0,0),"source":"fixture"}
    v=np.arange(6)/5;r=np.abs(v[:,None]-v)
    D=[[r]*4,[r]*4];phy=[r,r]
    e,gg,m=local_graph(w,D,phy,g);assert e==edges
    obs=score(e,gg,m)
    from external_global_local_trait_backup import focal_edges,summarize_coverage
    for k in (0,1):
        cov,_=focal_edges(w["rosters"],k,D[k],phy[k],g[k])
        s=summarize_coverage(list(cov.values()))
        assert np.isclose(s["backup_fraction"],obs[k,0])
        assert np.isclose(s["backup_with_rms_le_0.10_fraction"],obs[k,5])
        if s["backup_fraction"]:
            assert np.isclose(obs[k,1],s["backup_fraction"]*(1-s["mean_observed_nearest_joint_rank"]))
    for name in NULLS:
        q=null_graph(e,gg,m,obs,name,123,draws=12)
        assert q["status"]=="sampled_movement" and q["mean_edge_turnover"]>0
        assert q["changed_trades"]>0
        if name=="genus_degree":
            assert all(abs(q["residual"][s]["backup_fraction"])<1e-10 for s in SIDES)
    frozen={(i,j) for i in range(6) for j in range(6)}
    z=score(frozen,gg,m);q=null_graph(frozen,gg,m,z,"degree",123,draws=3)
    assert q["status"]=="immutable" and q["draws_per_chain"]==0
    assert all(q["residual"][s]["trait_rank_quality"]==0 for s in SIDES)
    x=analyze_graph(w,D,phy,g,500000,"pooled",draws=4)
    t=summary([x]);assert t["regions"]==1 and t["nulls"]["degree"]["moving_graphs"]==1
    assert not t["observed"]["backup_fraction"]["plant"]["eight_region_descriptive_gate"]
    print("FD_BACKUP_STRUCTURE_SELF_TEST_PASS",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path)
    p.add_argument("--author-cache",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_backup_structure.json"))
    args=p.parse_args()
    if args.self_test:self_test()
    else:main(args)
