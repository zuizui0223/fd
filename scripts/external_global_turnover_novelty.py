#!/usr/bin/env python3
"""Directional transfer after matching trait/phylogenetic novelty severity."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path
import tempfile
import numpy as np

from external_global_bidirectional_multitrait import (
    SEED,genus,web,load_bees,read_globi,plant_tree,bee_tree,distance_matrix,metrics,emit,save,
)
from external_global_bidirectional_flower_architecture import author_source,source_path
from external_global_joint_trait_pairing import (
    build,stable_seed,traits,phylo_embed,feature_blocks,graph_weights,fit_predict,
    MODELS,ENDPOINTS,MIN_TRAIN,MIN_TEST,RIDGE,
)
from external_global_turnover_factorial import (
    REGIMES,PARTITIONS,group_bins,eligible_indices,matched_train,exact_factorial,
)
# Prespecified, outcome-blind bins/tolerances. Primary is genus-relative
# novelty matching; absolute ranked-trait RMS is a distinct sensitivity.
CALIPERS=(.10,.20)
BIN_WIDTHS=(.10,.20)
TRAIT_RAW_CALIPER=.05
# Previous exact-realized directional joint loss from verified PR183 logs.
REPLAY={(500000,"pooled","parent"):(3911,9,.046582458174329266),
        (500000,"pooled","replicate"):(5465,9,.023142594353737334),
        (500000,"source_cell","parent"):(4774,9,.027480335197150985),
        (500000,"source_cell","replicate"):(6764,9,.04076903344957883),
        (1000000,"pooled","parent"):(2591,10,.10501651441236803),
        (1000000,"pooled","replicate"):(3691,10,.023178547340184652),
        (1000000,"source_cell","parent"):(4025,10,.016167610895876927),
        (1000000,"source_cell","replicate"):(5054,10,.042396261201094854)}


def reference_genus_min(D,gid):
    """For each focal species, reference one nearest distance per OTHER genus."""
    g=np.unique(gid)
    return [np.sort([D[i,np.flatnonzero(gid==k)].min() for k in g if k!=gid[i]])
            for i in range(len(gid))]


def percentile(nearest,reference):
    # Midrank against one nearest-distance value per reference genus.
    return np.asarray([(.5*(np.searchsorted(x,d,side="left")+np.searchsorted(x,d,side="right"))/len(x))
                       if len(x) else np.nan for d,x in zip(nearest,reference)])


def severity(S,tr,te,side,trait_dist,phy_dist,refs):
    arr=S[tr];q=S[te][:,[side,side+2]]
    use=np.unique(arr[:,[side,side+2]])
    td=trait_dist[side][:,use].min(1);pd=phy_dist[side][:,use].min(1)
    t=percentile(td,refs[0][side]);p=percentile(pd,refs[1][side])
    return np.column_stack([td[q].mean(1),pd[q].mean(1),t[q].mean(1),p[q].mean(1)])


def paired_weights(ids,mask):
    if not mask.any():return np.zeros(len(ids))
    w=np.zeros(len(ids));w[mask]=graph_weights(ids[mask]);return w


def cem_weights(ids,p,b,mask,width,raw=False):
    """Match both arms within a test graph and novelty bins, min-count strata.
    Return positive weights summing to 1 per arm (equal eligible graphs).
    """
    sides=(p,b); buckets=[defaultdict(list),defaultdict(list)]
    for j,a in enumerate(sides):
        # Two calibrated severity dimensions, plus absolute trait distance in
        # a separate sensitivity. Bin boundaries are common between arms.
        cols=[2,3,0] if raw else [2,3]
        z=np.floor(np.minimum(a[:,cols],1-1e-12)/width).astype(int)
        for i in np.flatnonzero(mask):
            buckets[j][(int(ids[i]),*z[i].tolist())].append(i)
    keys=sorted(buckets[0].keys()&buckets[1].keys())
    count=Counter()
    for k in keys:count[k[0]]+=min(len(buckets[j][k]) for j in (0,1))
    ws=[np.zeros(len(ids)),np.zeros(len(ids))]
    for key in keys:
        g=key[0];n=min(len(buckets[j][key]) for j in (0,1))
        for j in (0,1):
            rows=buckets[j][key]
            ws[j][rows]=n/(len(count)*count[g]*len(rows))
    if keys:
        assert all(abs(w.sum()-1)<1e-9 for w in ws)
        for key in keys:
            assert abs(ws[0][buckets[0][key]].sum()-ws[1][buckets[1][key]].sum())<1e-10
    return ws,{"common_graphs":len(count),"common_strata":len(keys),"min_count_mass":sum(count.values())}


def evaluate_weights(pred,weights,p,b,baseline_mask,ids,design,extra=None):
    wp,wb=weights;n=[int((w>0).sum()) for w in weights]
    if min(n)<MIN_TEST:return None
    # Each regime penalty is relative to its own same-row matched baseline.
    results={}
    for m in ENDPOINTS:
        base=np.logaddexp(0.,-pred["neither"][m])
        lp=np.logaddexp(0.,-pred["plant"][m]);lb=np.logaddexp(0.,-pred["bee"][m])
        pp=float(wp@(lp-base));bb=float(wb@(lb-base))
        results[m]={"plant_penalty":pp,"bee_penalty":bb,"bee_minus_plant":bb-pp,
                    "plant_loss":float(wp@lp),"bee_loss":float(wb@lb),
                    "plant_baseline_loss":float(wp@base),"bee_baseline_loss":float(wb@base)}
    def balance(a,w):return dict(zip(("trait_raw","phylo_scaled","trait_rank","phylo_rank"),map(float,w@a)))
    full=paired_weights(ids,baseline_mask)
    return {"design":design,"n_plant":n[0],"n_bee":n[1],"baseline_n":int(baseline_mask.sum()),
            "graphs_plant":len(set(ids[wp>0])),"graphs_bee":len(set(ids[wb>0])),
            "effective_switches_plant":float(1/np.dot(wp,wp)),"effective_switches_bee":float(1/np.dot(wb,wb)),
            "before":{"plant":balance(p,full),"bee":balance(b,full)},
            "after":{"plant":balance(p,wp),"bee":balance(b,wb)},
            "models":results,"matching":extra or {}}


def analyze_fold(S,ids,graphs,gid,X,trait_dist,phy_dist,refs,rowblocks,region,bins,x,y,part,scale,grain):
    te,eligible=eligible_indices(S,ids,rowblocks,region,bins,x,y)
    matched,counts=matched_train(ids,eligible,stable_seed((SEED,"matched",scale,grain,region,x,y,part)))
    base={"fold":str((region,x,y,part)),"evaluation_unit":str(region),"test_n":len(te),
          "train_n":sum(counts.values()),"train_graphs":len(counts)}
    if len(te)<MIN_TEST or sum(counts.values())<MIN_TRAIN or len(counts)<3:
        return dict(base,status="insufficient")
    strict,_=exact_factorial(S,gid,matched,te)
    edges=set().union(*(g["edges"] for g in graphs if g["geo_block"]!=region))
    novel=np.asarray([all((p,b) not in edges for p in (r[0],r[2]) for b in (r[1],r[3])) for r in S[te]])
    # Fit identical parent models on identical matched training sets; fit
    # both as a viability check to reproduce parent's common successful folds.
    pred={}
    for k,tr in matched.items():
        w=graph_weights(ids[tr]);pred[k]={"chance":np.zeros(len(te))}
        for m in MODELS:
            v=fit_predict(X,tr,te,w,m)
            if v is None:return dict(base,status="optimization_failure",regime=k,model=m)
            pred[k][m]=v
    p=severity(S,matched["plant"],te,0,trait_dist,phy_dist,refs)
    b=severity(S,matched["bee"],te,1,trait_dist,phy_dist,refs)
    assert np.isfinite(p).all() and np.isfinite(b).all()
    gg=ids[te];out={};counts0={}
    for ep,mask in (("strict",strict),("strict_novel",strict&novel)):
        if mask.sum()<MIN_TEST:continue
        designs={"unadjusted":(paired_weights(gg,mask),)*2}
        dif=np.abs(p-b)
        for c in CALIPERS:
            good=mask&(dif[:,2]<=c)&(dif[:,3]<=c)
            designs[f"same_switch_rank_{c:.2f}"]=(paired_weights(gg,good),)*2
            good_abs=good&(dif[:,0]<=TRAIT_RAW_CALIPER)
            designs[f"same_switch_rank_{c:.2f}_rawtrait"]=(paired_weights(gg,good_abs),)*2
        extra={}
        for c in BIN_WIDTHS:
            for raw in (False,True):
                label=f"within_graph_CEM_{c:.2f}"+("_rawtrait" if raw else "")
                w,receipt=cem_weights(gg,p,b,mask,c,raw)
                designs[label]=w;extra[label]=receipt
        out[ep]={};counts0[ep]={}
        for label,w in designs.items():
            counts0[ep][label]=[int((v>0).sum()) for v in w]
            q=evaluate_weights(pred,w,p,b,mask,gg,label,extra.get(label))
            if q is not None:out[ep][label]=q
    return dict(base,status="completed",endpoints=out,candidate_counts=counts0)


def rollup(folds):
    end=defaultdict(lambda:defaultdict(lambda:defaultdict(list)))
    candidates=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for f in folds:
        if f["status"]!="completed":continue
        for ep,ds in f["candidate_counts"].items():
            for name,c in ds.items():
                for j in (0,1):candidates[ep][name][j]+=c[j]
        for ep,ds in f["endpoints"].items():
            for name,q in ds.items():end[ep][name][f["evaluation_unit"]].append(q)
    out={}
    for ep,ds in candidates.items():
        out[ep]={}
        for name,counts in ds.items():
            u=end[ep][name];v=[q for r in u.values() for q in r]
            base={"candidate_positive_weight_switch_counts":counts,"completed_evaluation_units":len(u),
                  "completed_folds":len(v),"eight_unit_descriptive_replication_gate":len(u)>=8}
            if not v:out[ep][name]=dict(base,status="no_supported_folds");continue
            def mean(f):return float(np.mean([np.mean([f(q) for q in r]) for r in u.values()]))
            results={}
            for m in ENDPOINTS:
                z=[float(np.mean([q["models"][m]["bee_minus_plant"] for q in vs])) for vs in u.values()]
                results[m]={k:mean(lambda q:q["models"][m][k]) for k in v[0]["models"][m]}
                results[m].update(positive_units=sum(a>0 for a in z),negative_units=sum(a<0 for a in z),
                                  min_unit=min(z),max_unit=max(z))
            balance={phase:{side:{k:mean(lambda q:q[phase][side][k]) for k in v[0][phase][side]}
                      for side in ("plant","bee")} for phase in ("before","after")}
            out[ep][name]=dict(base,status="descriptive",n_plant=sum(q["n_plant"] for q in v),n_bee=sum(q["n_bee"] for q in v),
                              models=results,balance=balance,baseline_n_on_supported_folds=sum(q["baseline_n"] for q in v))
    return out


def analysis_panel(d,names,basic,joint,phy,gid,trait_dist,phy_dist,refs,scale,grain):
    idx=[{s:i for i,s in enumerate(n)} for n in names]
    graphs,S,ids,flow=build(web(d,*idx,scale,grain),scale)
    expected={(500000,"pooled"):(39,31568),(1000000,"pooled"):(22,21064),
              (500000,"source_cell"):(60,39303),(1000000,"source_cell"):(36,28888)}
    assert (len(set(ids)),len(S))==expected[(scale,grain)]
    X=feature_blocks(S,basic,joint,phy,gid)
    rowblocks=np.asarray([g["geo_block"] for g in graphs])[ids]
    regions=sorted({g["geo_block"] for g in graphs})
    out={"scale_km":scale//1000,"grain":grain,"graphs":len(graphs),"switches":len(S),"partitions":{}}
    for part in PARTITIONS:
        bins=group_bins(names,part);folds=[]
        for r in regions:
            for x in (0,1):
                for y in (0,1):
                    folds.append(analyze_fold(S,ids,graphs,gid,X,trait_dist,phy_dist,refs,rowblocks,r,bins,x,y,part,scale,grain))
        summary=rollup(folds)
        check=summary["strict"]["unadjusted"]
        n,u,z=REPLAY[(scale,grain,part)]
        assert check["n_plant"]==check["n_bee"]==n and check["completed_evaluation_units"]==u
        assert abs(check["models"]["lineage_joint"]["bee_minus_plant"]-z)<1e-4, "parent PR183 baseline did not reproduce"
        out["partitions"][part]={"planned":len(folds),"status_counts":dict(Counter(f["status"] for f in folds)),
                                 "folds":folds,"summary":summary,"verified_parent_replay":True}
    return out


def compact(panel):
    # Full matching diagnostics are uploaded in the artifact. Keep all
    # designs/support, but only the pre-specified main endpoints in logs.
    mods=("lineage","axis_pair","lineage_axis","lineage_joint")
    part={}
    for name,p in panel["partitions"].items():
        ss={}
        for ep,ds in p["summary"].items():
            ss[ep]={}
            for method,q in ds.items():
                a={k:v for k,v in q.items() if k not in ("models","balance")}
                if "models" in q:
                    a["models"]={m:{k:v for k,v in q["models"][m].items() if k in ("plant_penalty","bee_penalty","bee_minus_plant","positive_units","negative_units")} for m in mods}
                    a["balance"]=q["balance"]
                ss[ep][method]=a
        part[name]={"planned":p["planned"],"status_counts":p["status_counts"],"verified_parent_replay":p["verified_parent_replay"],"summary":ss}
    return dict(panel,partitions=part)


def main(args):
    out={"status":"started","scope":"Fixed matched PR183 directional purge; evaluate same-switch and within-graph common-support novelty severity, calibrated by nearest reference other genera. No inference of inherent lineage specialization from unmatched distance.","panels":[]}
    save(args.out,out)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);pt,pr=author_source(work);bt,family,tax,br=load_bees()
            gp=args.globi if args.globi else work/"globi.csv";gr=source_path(gp)
            d,flow=read_globi(gp,pt,bt,family)
            assert (flow["plants"],flow["bees"],flow["provenance_deduplicated_rows"])==(459,231,9408)
            pm,pdist,prc=plant_tree(work);bm,bdist,brc=bee_tree(tax,sorted(set(d.bee)),work)
            d=d.loc[d.plant.isin(pm)&d.bee.isin(bm)].copy()
            assert (d.plant.nunique(),d.bee.nunique(),len(d))==(389,205,8128)
            names=[sorted(set(d.plant)),sorted(set(d.bee))];basic,joint,_=traits(names,pt,bt)
            phy=[];phy_dist=[];phy_receipts=[]
            for n,dist in zip(names,(pdist,bdist)):
                D=distance_matrix(n,dist);Z,q=phylo_embed(D);phy.append(Z);phy_dist.append(D/max(1e-12,D.max()));phy_receipts.append(q)
            trait_dist=[metrics(names[0],pt,[False,True,True])[0],metrics(names[1],bt,[False]*3)[0]]
            gid=[np.unique([genus(s) for s in n],return_inverse=True)[1] for n in names]
            refs=[[reference_genus_min(D,g) for D,g in zip(ds,gid)] for ds in (trait_dist,phy_dist)]
            out.update(sources={"flower":pr,"bee":br,"globi":gr,"plant_tree":prc,"bee_tree":brc},
                       replayed_flow=flow,tree_cohort={"plants":389,"bees":205,"rows":8128},
                       genus_counts=[int(len(np.unique(g))) for g in gid],phylo_embeddings=phy_receipts,
                       specification={"calipers":CALIPERS,"bin_widths":BIN_WIDTHS,"raw_trait_caliper":TRAIT_RAW_CALIPER,
                                      "min_test":MIN_TEST,"ridge":RIDGE,"partitions":PARTITIONS})
            save(args.out,out)
            for scale in (500000,1000000):
                for grain in ("pooled","source_cell"):
                    q=analysis_panel(d,names,basic,joint,phy,gid,trait_dist,phy_dist,refs,scale,grain)
                    out["panels"].append(q);save(args.out,out)
                    emit("FD_TURNOVER_NOVELTY_PANEL",compact(q))
            out["status"]="completed";save(args.out,out);emit("FD_TURNOVER_NOVELTY_COMPLETE",{"panels":len(out["panels"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,out);raise


def self_test():
    D=np.abs(np.arange(5.)[:,None]-np.arange(5.))/4
    rr=reference_genus_min(D,np.array([0,0,1,2,2]))
    assert np.allclose(rr[0],[.5,.75])
    z=percentile(np.array([.5,.25,.25,.25,.5]),rr)
    assert abs(z[0]-.25)<1e-12
    # Exact CEM across unequal severity distribution; same graph, weights
    # balance at shared bin level, but do not claim exact continuous balance.
    ids=np.repeat([0,1],20);p=np.zeros((40,4));b=np.zeros((40,4))
    p[:,2:]=.05;b[:,2:]=.05;b[:10,2:]=.5
    w,rc=cem_weights(ids,p,b,np.ones(40,bool),.1)
    assert rc["common_graphs"]==2 and rc["min_count_mass"]==30
    assert np.isclose(w[0][:20].sum(),.5) and np.isclose(w[1][:20].sum(),.5)
    assert not w[1][:10].any()
    pred={k:{m:np.ones(40)*z for m in ENDPOINTS} for k,z in (("neither",1.),("plant",.5),("bee",0.))}
    q=evaluate_weights(pred,w,p,b,np.ones(40,bool),ids,"CEM",rc)
    assert q is not None and q["models"]["lineage_joint"]["bee_minus_plant"]>0
    # No common support cannot create a fake zero estimate.
    b[:,2:]=.8;w,c=cem_weights(ids,p,b,np.ones(40,bool),.1)
    assert c["common_graphs"]==0 and evaluate_weights(pred,w,p,b,np.ones(40,bool),ids,"CEM") is None
    # End-to-end matched training fold; fitted model predictions and strict
    # eligibility must be available before evaluating novelty matches.
    rng=np.random.default_rng(912)
    S=[];g=[]
    for k in range(4):
        for _ in range(800):
            i,j=rng.choice(8,2,replace=False);a,b=rng.choice(8,2,replace=False)
            S.append([i,a,j,b]);g.append(k)
    S=np.asarray(S);g=np.asarray(g);rb=np.column_stack((g,np.zeros(len(g),int)))
    gid=[np.arange(8)]*2;bins=[np.arange(8)%2]*2
    D=np.abs(np.arange(8.)[:,None]-np.arange(8.))/7
    refs=[[reference_genus_min(D,gid[j]) for j in (0,1)] for _ in (0,1)]
    Z=rng.normal(size=(8,2));X=feature_blocks(S,(Z,Z),(Z*Z,Z*Z),(Z,Z),gid)
    graphs=[{"geo_block":(i,0),"edges":set()} for i in range(4)]
    f=analyze_fold(S,g,graphs,gid,X,[D,D],[D,D],refs,rb,(0,0),bins,0,0,"parent",500000,"pooled")
    assert f["status"]=="completed" and "unadjusted" in f["endpoints"]["strict"]
    q=rollup([f])["strict"]["unadjusted"]
    assert q["n_plant"]==q["n_bee"] and q["completed_evaluation_units"]==1
    print("FD_TURNOVER_NOVELTY_SELF_TEST_PASS",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_turnover_novelty.json"));args=p.parse_args()
    if args.self_test:self_test()
    else:main(args)
