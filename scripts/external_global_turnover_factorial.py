#!/usr/bin/env python3
"""Matched 2x2 plant/bee genus purge on the same regional choice switches."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path
import tempfile
import math

import numpy as np

from external_global_bidirectional_multitrait import (
    SEED, genus, web, load_bees, read_globi, plant_tree, bee_tree,
    distance_matrix, metrics, emit, save,
)
from external_global_bidirectional_flower_architecture import author_source,source_path
from external_global_joint_trait_pairing import (
    build, stable_seed, traits, phylo_embed, feature_blocks, graph_weights,
    fit_predict, evaluate, MODELS, ENDPOINTS, MIN_TRAIN, MIN_TEST, RIDGE,
)
REGIMES={"neither":(False,False),"plant":(True,False),
         "bee":(False,True),"both":(True,True)}
# Same fixed partition from PR182, plus a single independent partition
# specified here before the new numerical results, to identify sensitivity.
PARTITIONS=("parent","replicate")
SUBSETS=("all","exact_realized_factorial","novel_four_edges","exact_and_novel")


def group_bins(names,part):
    return [np.asarray([stable_seed(("genus",j,genus(s)) if part=="parent"
                                  else ("factorial_replicate",j,genus(s)))%2 for s in n])
            for j,n in enumerate(names)]


def eligible_indices(S,ids,rowblocks,region,bins,x,y):
    p,b=bins
    P=p[S[:,0]];Q=p[S[:,2]];B=b[S[:,1]];C=b[S[:,3]]
    is_test=np.all(rowblocks==region,axis=1)
    te=np.flatnonzero(is_test&(P==x)&(Q==x)&(B==y)&(C==y))
    train={}
    for label,(pp,bb) in REGIMES.items():
        yes=~is_test
        if pp:yes= yes & (P!=x)&(Q!=x)
        if bb:yes= yes & (B!=y)&(C!=y)
        train[label]=np.flatnonzero(yes)
    return te,train


def matched_train(ids,eligible,seed):
    """All four regimes have exactly the same graph set and switch counts per graph."""
    rng=np.random.default_rng(seed)
    g={k:defaultdict(list) for k in REGIMES}
    for k,arr in eligible.items():
        for i in arr:g[k][int(ids[i])].append(int(i))
    shared=sorted(set.intersection(*(set(x) for x in g.values())))
    ranks=rng.permutation(len(ids))
    out={k:[] for k in REGIMES}; counts={}
    for gi in shared:
        n=min(len(g[k][gi]) for k in REGIMES);counts[gi]=n
        for k in REGIMES:
            z=np.asarray(g[k][gi],int)
            out[k].extend(z[np.argsort(ranks[z],kind="stable")[:n]])
    out={k:np.asarray(sorted(v),int) for k,v in out.items()}
    for k in REGIMES:
        assert Counter(ids[out[k]])==Counter(counts)
    return out,counts


def seen_genera(S,gid,tr,te):
    r=S[tr];q=S[te];out=[]
    for k in (0,1):
        seen=np.unique(gid[k][r[:,[k,k+2]]])
        present=np.isin(gid[k][q[:,[k,k+2]]],seen)
        out.append(present)
    return out


def exact_factorial(S,gid,train,te):
    """The permitted side's two genera must actually occur in fitted switches.
    The purged side's two genera must both be absent. Same test rows for all models.
    """
    q=np.ones(len(te),bool);receipt={}
    for k,(p,b) in REGIMES.items():
        v=seen_genera(S,gid,train[k],te)
        for j,withheld in enumerate((p,b)):
            if withheld:assert not v[j].any()
            q &= np.all(~v[j] if withheld else v[j],axis=1)
        receipt[k]={"plant_both_seen":int(v[0].all(1).sum()),
                    "bee_both_seen":int(v[1].all(1).sum())}
    return q,receipt


def novelty(S,tr,te,trait_dist,phy_dist):
    r=S[tr];q=S[te];out={}
    for j,label in enumerate(("plant","bee")):
        idx=np.unique(r[:,[j,j+2]])
        for kind,Ds in (("trait",trait_dist),("phylo_scaled",phy_dist)):
            near=Ds[j][:,idx].min(1)
            out[label+"_"+kind]=near[q[:,[j,j+2]]].mean(1)
    return out


def analyze_fold(S,ids,graphs,gid,X,trait_dist,phy_dist,rowblocks,region,bins,x,y,part,scale,grain):
    te,eligible=eligible_indices(S,ids,rowblocks,region,bins,x,y)
    label=str((region,x,y,part))
    matched,counts=matched_train(ids,eligible,stable_seed((SEED,"matched",scale,grain,region,x,y,part)))
    base={"fold":label,"evaluation_unit":str(region),"partition":part,
          "candidate_test_switches":len(te),"original_train_switches":{k:len(v) for k,v in eligible.items()},
          "matched_train_switches":sum(counts.values()),"matched_train_graphs":len(counts),
          "test_graphs":len(set(ids[te]))}
    if len(te)<MIN_TEST or sum(counts.values())<MIN_TRAIN or len(counts)<3:
        return dict(base,status="insufficient")
    strict,receipt=exact_factorial(S,gid,matched,te)
    # Novel edge subset relative to all observed training-region graphs,
    # including edges omitted by switch sampling or matching.
    edges=set().union(*(g["edges"] for g in graphs if g["geo_block"]!=region))
    novel=np.asarray([all((p,b) not in edges for p in (r[0],r[2]) for b in (r[1],r[3])) for r in S[te]])
    masks={"all":np.ones(len(te),bool),"exact_realized_factorial":strict,
           "novel_four_edges":novel,"exact_and_novel":strict&novel}
    res={ep:{} for ep in SUBSETS}
    for k,tr in matched.items():
        w=graph_weights(ids[tr]); pred={"chance":np.zeros(len(te))}
        for m in MODELS:
            v=fit_predict(X,tr,te,w,m)
            if v is None:return dict(base,status="optimization_failure",regime=k,model=m)
            pred[m]=v
        dist=novelty(S,tr,te,trait_dist,phy_dist)
        for ep,mask in masks.items():
            if int(mask.sum())<MIN_TEST:continue
            q=evaluate(pred,ids[te],mask)
            if q is None:continue
            wte=graph_weights(ids[te][mask])
            q["nearest_training_distance"]={n:float(np.dot(wte,v[mask])) for n,v in dist.items()}
            res[ep][k]=q
    return dict(base,status="completed",realized_genus_audit=receipt,
                endpoint_candidate_counts={k:int(m.sum()) for k,m in masks.items()},
                endpoints={k:v for k,v in res.items() if len(v)==len(REGIMES)})


def rollup(folds):
    out={}
    for ep in SUBSETS:
        u=defaultdict(list)
        for f in folds:
            if f["status"]=="completed" and ep in f["endpoints"]:
                q=f["endpoints"][ep]
                # All regimes must use exactly the same test rows.
                assert len({v["switches"] for v in q.values()})==1
                u[f["evaluation_unit"]].append(q)
        v=[a for r in u.values() for a in r]
        if not v:out[ep]={"status":"no_supported_folds"};continue
        def mean(f):
            return float(np.mean([np.mean([f(q) for q in rows]) for rows in u.values()]))
        result={}
        for k in REGIMES:
            loss={m:mean(lambda q:q[k]["metrics"][m]["logloss"]) for m in ENDPOINTS}
            acc={m:mean(lambda q:q[k]["metrics"][m]["accuracy"]) for m in ENDPOINTS}
            nn={n:mean(lambda q:q[k]["nearest_training_distance"][n]) for n in
                ("plant_trait","bee_trait","plant_phylo_scaled","bee_phylo_scaled")}
            result[k]={"logloss":loss,"accuracy":acc,"nearest_training_distance":nn,
                       "axis_gain_beyond_lineage":1-loss["lineage_axis"]/loss["lineage"],
                       "joint_gain_beyond_axis":1-loss["lineage_joint"]/loss["lineage_axis"]}
        contrasts={}
        for m in ENDPOINTS:
            z={k:result[k]["logloss"][m] for k in REGIMES}
            contrasts[m]={"plant_purge_when_bee_allowed":z["plant"]-z["neither"],
                          "bee_purge_when_plant_allowed":z["bee"]-z["neither"],
                          "plant_purge_when_bee_purged":z["both"]-z["bee"],
                          "bee_purge_when_plant_purged":z["both"]-z["plant"],
                          "both_purge_vs_neither":z["both"]-z["neither"],
                          "plant_minus_bee_single_purge":z["plant"]-z["bee"],
                          "interaction":z["both"]-z["plant"]-z["bee"]+z["neither"]}
        # Paired unit-wise direction and empirical range, not independent-row inference.
        unit_contrast={}
        for m in MODELS:
            values=[float(np.mean([z["plant"]["metrics"][m]["logloss"]-z["bee"]["metrics"][m]["logloss"] for z in rows])) for rows in u.values()]
            unit_contrast[m]={"plant_minus_bee_positive_units":sum(a>0 for a in values),
                              "negative_units":sum(a<0 for a in values),"min":min(values),"max":max(values)}
        out[ep]={"completed_evaluation_units":len(u),"completed_folds":len(v),
                 "eight_unit_descriptive_replication_gate":len(u)>=8,
                 "endpoint_switches":sum(z["neither"]["switches"] for z in v),
                 "regimes":result,"paired_logloss_contrasts":contrasts,"unit_direction":unit_contrast}
    return out


def analysis_panel(d,names,basic,joint,phy,gid,trait_dist,phy_dist,scale,grain):
    idx=[{s:i for i,s in enumerate(n)} for n in names]
    graphs,S,ids,flow=build(web(d,*idx,scale,grain),scale)
    p={"scale_km":scale//1000,"grain":grain,"graphs":len(graphs),"switches":len(S),"sampling":flow,
       "partitions":{}}
    if not len(S):return dict(p,status="no_switches")
    # Exact parent graph/switch counts; no outcome-selected cohort.
    expected={(500000,"pooled"):(39,31568),(1000000,"pooled"):(22,21064),
              (500000,"source_cell"):(60,39303),(1000000,"source_cell"):(36,28888)}
    assert (len(set(ids)),len(S))==expected[(scale,grain)]
    X=feature_blocks(S,basic,joint,phy,gid)
    rowblocks=np.asarray([g["geo_block"] for g in graphs])[ids]
    regions=sorted({g["geo_block"] for g in graphs})
    for part in PARTITIONS:
        bins=group_bins(names,part);folds=[]
        for region in regions:
            for x in (0,1):
                for y in (0,1):
                    folds.append(analyze_fold(S,ids,graphs,gid,X,trait_dist,phy_dist,rowblocks,
                                 region,bins,x,y,part,scale,grain))
        p["partitions"][part]={"planned":len(folds),"completed":sum(f["status"]=="completed" for f in folds),
                               "fold_statuses":dict(Counter(f["status"] for f in folds)),"folds":folds,
                               "summary":rollup(folds)}
    return dict(p,status="completed")


def main(args):
    out={"status":"started","scope":"Matched 2x2 plant-genus and bee-genus training purge, same held region, test switches, training switch counts per graph, fixed conditional choice models. Prediction of recorded matching, not pollination effectiveness.","panels":[]}
    save(args.out,out)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);pt,pr=author_source(work);bt,family,tax,br=load_bees()
            gp=args.globi if args.globi else work/"globi.csv"
            gr=source_path(gp);d,flow=read_globi(gp,pt,bt,family)
            assert (flow["plants"],flow["bees"],flow["provenance_deduplicated_rows"])==(459,231,9408)
            pm,pdist,prec=plant_tree(work);bm,bdist,brec=bee_tree(tax,sorted(set(d.bee)),work)
            d=d.loc[d.plant.isin(pm)&d.bee.isin(bm)].copy()
            assert (d.plant.nunique(),d.bee.nunique(),len(d))==(389,205,8128)
            names=[sorted(set(d.plant)),sorted(set(d.bee))]
            basic,joint,tr=traits(names,pt,bt)
            phy=[];phy_dist=[];phy_receipts=[]
            for n,dist in zip(names,(pdist,bdist)):
                D=distance_matrix(n,dist);Z,q=phylo_embed(D);phy.append(Z);phy_receipts.append(q)
                phy_dist.append(D/max(1e-12,D.max()))
            trait_dist=[metrics(names[0],pt,[False,True,True])[0],metrics(names[1],bt,[False]*3)[0]]
            gid=[np.unique([genus(s) for s in n],return_inverse=True)[1] for n in names]
            out.update(sources={"plant":pr,"bee":br,"globi":gr,"plant_tree":prec,"bee_tree":brec},
                       replayed_flow=flow,tree_cohort={"plants":389,"bees":205,"rows":8128},trait_receipt=tr,
                       phylo_embeddings=phy_receipts,specification={"partitions":list(PARTITIONS),"ridge":RIDGE,
                       "min_train_switches":MIN_TRAIN,"min_train_graphs":3,"min_test_switches":MIN_TEST})
            save(args.out,out)
            for scale in (500000,1000000):
                for grain in ("pooled","source_cell"):
                    q=analysis_panel(d,names,basic,joint,phy,gid,trait_dist,phy_dist,scale,grain)
                    out["panels"].append(q);save(args.out,out)
                    emit("FD_TURNOVER_FACTORIAL_PANEL",dict(q,partitions={k:{kk:vv for kk,vv in v.items() if kk!="folds"} for k,v in q["partitions"].items()}))
            out["status"]="completed";save(args.out,out);emit("FD_TURNOVER_FACTORIAL_COMPLETE",{"panels":len(out["panels"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,out);raise


def self_test():
    rng=np.random.default_rng(912)
    # Four fixed synthetic graphs; each has many independent switch candidates.
    S=[];ids=[]
    for i in range(4):
        for _ in range(800):
            p,q=rng.choice(8,2,replace=False);b,c=rng.choice(8,2,replace=False)
            S.append([p,b,q,c]);ids.append(i)
    S=np.asarray(S);ids=np.asarray(ids);rowblocks=np.column_stack((ids,np.zeros(len(ids),int)))
    bins=[np.arange(8)%2]*2;gid=[np.arange(8)]*2
    te,elig=eligible_indices(S,ids,rowblocks,(0,0),bins,0,0)
    tr,ns=matched_train(ids,elig,138)
    assert len(ns)==3 and len(tr["both"])>=MIN_TRAIN
    assert all(Counter(ids[v])==Counter(ns) for v in tr.values())
    strict,receipt=exact_factorial(S,gid,tr,te)
    assert strict.all() and len(strict)>MIN_TEST
    Z=rng.normal(size=(8,2));D=np.abs(np.arange(8.)[:,None]-np.arange(8.))/7
    f=feature_blocks(S,(Z,Z),(Z*Z,Z*Z),(Z,Z),gid)
    graphs=[{"geo_block":(i,0),"edges":set()} for i in range(4)]
    q=analyze_fold(S,ids,graphs,gid,f,[D,D],[D,D],rowblocks,(0,0),bins,0,0,"parent",500000,"pooled")
    assert q["status"]=="completed" and q["endpoints"]["exact_realized_factorial"]["both"]["switches"]==len(te)
    a=rollup([q])["all"];z=a["paired_logloss_contrasts"]["lineage_joint"]
    assert abs(z["both_purge_vs_neither"]-z["plant_purge_when_bee_allowed"]-z["bee_purge_when_plant_purged"])<1e-10
    print("FD_TURNOVER_FACTORIAL_SELF_TEST_PASS",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_turnover_factorial.json"));a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
