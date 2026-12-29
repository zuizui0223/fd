#!/usr/bin/env python3
"""Follow-up to PR180: lineage, regional pools, source disjointness, trait coupling."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import math
import tempfile

import numpy as np
from external_global_bidirectional_multitrait import (
    FAMILIES, PERMS, SEED, aggregate, block, conditional_groups, deletions, distance_matrix,
    emit, genus, haversine, jac, load_bees, metrics, nulltest, pair_rows,
    pair_values, pairs_summary, plant_tree, bee_tree, read_globi, rel, save,
    summarize_pair, web, weights, run_panel,
)
from external_global_bidirectional_flower_architecture import author_source, source_path, relabel

def disjoint_rows(ws,scale,names,min_partners=1):
    """Cross literal database labels; both have observed DOI and no exact overlap."""
    flow=Counter();rows=[]
    for a,b in combinations(ws,2):
        if a["source"]==b["source"] or a["cell"]==b["cell"]:continue
        if haversine(a["cell"],b["cell"],scale)<2*scale/1000:continue
        flow["geographic_cross_source_candidates"]+=1
        if not a["refdoi"] or not b["refdoi"]:
            flow["no_nonempty_doi_one_or_both"]+=1;continue
        if a["refdoi"]&b["refdoi"]:
            flow["known_shared_doi"]+=1;continue
        if all(len(a["rosters"][j].keys()&b["rosters"][j].keys())<2 for j in (0,1)):continue
        flow["candidate_geographic_pairs"]+=1
        qr,cs=summarize_pair(a,b,scale,names,min_partners)
        for j in (0,1):
            flow[f"candidate_focal_pairs_side{j}"]+=cs[j][0]
            flow[f"sampled_focal_pairs_side{j}"]+=cs[j][1]
            flow[f"eligible_geographic_pairs_side{j}"]+=int(qr[j] is not None)
        if any(q is None for q in qr):continue
        bs={block(a["cell"],scale),block(b["cell"],scale)}
        rows.append({"q":qr,"group":str(tuple(sorted((a["source"],b["source"])))),
                     "blocks":bs,"cells":(a["cell"],b["cell"]),"sources":a["sources"]|b["sources"],
                     "shared_doi":0,"dist_km":haversine(a["cell"],b["cell"],scale),
                     "species_jaccard":[jac(set(a["rosters"][j]),set(b["rosters"][j])) for j in (0,1)],
                     "genus_jaccard":[jac({genus(names[j][i]) for i in a["rosters"][j]},
                                           {genus(names[j][i]) for i in b["rosters"][j]}) for j in (0,1)]})
    flow["both_direction_pairs"]=len(rows)
    return rows,dict(flow)

def support(rows,names):
    if not rows:return {"status":"support_failure","gate":False,"common_geographic_pairs":0}
    fc=[set().union(*(r["q"][j][3] for r in rows)) for j in (0,1)]
    s={"common_geographic_pairs":len(rows),
       "unique_geographic_cell_pairs":len({tuple(sorted(r["cells"])) for r in rows}),
       "quartets_by_direction":[sum(r["q"][j][2] for r in rows) for j in (0,1)],
       "focal_species_by_direction":list(map(len,fc)),
       "focal_genera_by_direction":[len({genus(names[j][i]) for i in fc[j]}) for j in (0,1)],
       "geographic_blocks":len(set().union(*(r["blocks"] for r in rows))),
       "weight_groups":len({r["group"] for r in rows}),
       "source_labels_in_common_pairs":len(set().union(*(r["sources"] for r in rows)))}
    s["gate"]=(s["unique_geographic_cell_pairs"]>=30 and s["geographic_blocks"]>=8
               and min(s["focal_species_by_direction"])>=20 and min(s["focal_genera_by_direction"])>=5
               and s["weight_groups"]>=8 and s["source_labels_in_common_pairs"]>=10)
    s["status"]="descriptive_common_support" if s["gate"] else "descriptive_below_support_gate"
    return s

def endpoint_arrays(rows,vals,side):
    """Identical rows for all nested models; direction-specific partner composition."""
    kept=[];q=[]
    # [absolute log distance, partner genus gain, patristic gain,
    #  recorded partner species / genus pool overlap]
    for r,z in zip(rows,vals):
        if any(z[j][k]["relative"] is None for j in (0,1) for k in ("joint","genus","phylo")):continue
        y=[z[j]["joint"]["relative"] for j in (0,1)]
        xs=[[math.log1p(r["dist_km"]),z[j]["genus"]["relative"],z[j]["phylo"]["relative"],
             r["species_jaccard"][1-j],r["genus_jaccard"][1-j]] for j in (0,1)]
        if side==2:
            v=[y[0]-y[1],xs[0][0]]+[xs[0][k]-xs[1][k] for k in range(1,5)]
        else:v=[y[side],*xs[side]]
        q.append(v);kept.append(r)
    return kept,np.asarray(q,float)

MODELS={"intercept":(),"geography":(0,),"lineage":(0,1,2),"community":(0,3,4),"full":(0,1,2,3,4)}

def predict_model(x,y,xt,w,cols):
    if not cols:return np.repeat(float(np.average(y,weights=w)),len(xt))
    a=x[:,cols];b=xt[:,cols];mu=np.average(a,axis=0,weights=w)
    sd=np.sqrt(np.average((a-mu)**2,axis=0,weights=w))
    if np.any(sd<1e-12):return None
    a=np.column_stack((np.ones(len(a)),(a-mu)/sd))
    b=np.column_stack((np.ones(len(b)),(b-mu)/sd))
    coef,_,rank,_=np.linalg.lstsq(a*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)
    return b@coef if rank==a.shape[1] else None

def decomposition(rows,vals,side,mode):
    rr,a=endpoint_arrays(rows,vals,side)
    ng=len({r["group"] for r in rr});nb=len(set().union(*(r["blocks"] for r in rr))) if rr else 0
    if len(rr)<30 or ng<8 or nb<8:
        return {"status":"insufficient_pairs_or_groups","pairs":len(rr),"groups":ng,"blocks":nb}
    y=a[:,0];x=a[:,1:]
    if mode=="group":folds=sorted({r["group"] for r in rr})
    else:folds=sorted(set().union(*(r["blocks"] for r in rr)))
    loss={k:[] for k in MODELS};sizes=[]
    for f in folds:
        mask=np.array([r["group"]==f if mode=="group" else f in r["blocks"] for r in rr])
        train=np.flatnonzero(~mask);test=np.flatnonzero(mask)
        if len(train)<15 or not len(test):continue
        wt=weights([rr[i] for i in train]);we=weights([rr[i] for i in test])
        preds={k:predict_model(x[train],y[train],x[test],wt,cols) for k,cols in MODELS.items()}
        if any(v is None for v in preds.values()):continue
        for k,p in preds.items():loss[k].append(float(np.average((y[test]-p)**2,weights=we)))
        sizes.append(len(test))
    if not sizes:return {"status":"no_common_fit_folds","pairs":len(rr),"folds":len(folds)}
    m={k:float(np.mean(v)) for k,v in loss.items()}
    def gain(a,b):return 1-m[a]/m[b] if m[b]>1e-15 else None
    return {"status":"descriptive_held_out_comparison","pairs":len(rr),"groups":ng,"blocks":nb,
            "holdout":mode,"folds_planned":len(folds),"common_folds_completed":len(sizes),
            "complete_folds":len(sizes)==len(folds),"test_pairs_per_fold_min":min(sizes),"test_pairs_per_fold_max":max(sizes),
            "equal_fold_mse":m,"relative_mse_gain_vs_intercept":{k:gain(k,"intercept") for k in MODELS},
            "incremental_lineage_beyond_community":gain("full","community"),
            "incremental_community_beyond_lineage":gain("full","lineage"),
            "note":"Models use identical rows and successful folds; all scaling is training-only. A block holdout removes every training pair touching that spatial block. Gains are predictive comparisons, not unique causal variance partitions."}

def incidence(ws,names):
    out=[np.zeros(len(n),int) for n in names]
    for j in (0,1):
        cells=defaultdict(set)
        for w in ws:cells[w["cell"]].update(w["rosters"][j])
        for ids in cells.values():
            for k in ids:out[j][k]+=1
    return out

def axis_distance(S,E,axes,perms):
    def dot(M):
        rr,cc=M.row,M.col
        v=np.sqrt(np.mean([D[p[rr],p[cc]]**2 for D,p in zip(axes,perms)],axis=0))
        return float(M.data@v)
    a=dot(S);b=dot(E)
    return (b-a)/b if b>1e-12 else None

def coupling_reference(ag,Ds,names,inc):
    """Both nulls condition on genus+frequency; axis-wise null breaks tuple linkage."""
    gs=[conditional_groups(names[j],inc[j],"genus_frequency") for j in (0,1)]
    S=[(a.tocoo(),b.tocoo()) for a,b in ag]
    rng=np.random.default_rng(SEED+301)
    obs=[rel(*S[j],Ds[1-j][0])["relative"] for j in (0,1)]
    if any(x is None for x in obs):return {"status":"undefined_observed"}
    obs.append(obs[0]-obs[1])
    def perm(j):
        p=np.arange(len(names[j]))
        for g in gs[j]:
            if len(g)>1:p[g]=rng.permutation(g)
        return p
    v=[];q=[]
    for _ in range(PERMS):
        pp=[[perm(j) for D in Ds[j][1:]] for j in (0,1)]
        coherent=[axis_distance(*S[j],Ds[1-j][1:],[pp[1-j][0]]*len(pp[1-j])) for j in (0,1)]
        broken=[axis_distance(*S[j],Ds[1-j][1:],pp[1-j]) for j in (0,1)]
        if any(x is None for x in coherent+broken):continue
        v.append(coherent+[coherent[0]-coherent[1]])
        q.append(broken+[broken[0]-broken[1]])
    if not v:return {"status":"undefined_null"}
    v=np.array(v);q=np.array(q)
    def desc(arr):
        mu=arr.mean(axis=0)
        return {"mean":mu.tolist(),"range95":np.quantile(arr,[.025,.975],axis=0).tolist(),
                "observed_minus_mean":(np.array(obs)-mu).tolist(),
                "centered_two_sided_tail":((1+(np.abs(arr-mu)>=np.abs(np.array(obs)-mu)-1e-12).sum(axis=0))/(len(arr)+1)).tolist()}
    return {"status":"descriptive_tuple_vs_axis_reference","draws":len(v),"observed":obs,
            "whole_tuple":desc(v),"independent_axes":desc(q),
            "expected_tuple_minus_axis":(v-q).mean(axis=0).tolist(),
            "note":"Independent axis permutations preserve within-stratum marginal trait distributions but break correlations. Contrast quantifies dependence on tuple linkage under this reference; not a causal trait interaction."}

def context(d,pt,bt,phy,scale,mode):
    names=[sorted(set(d.plant)&set(pt)),sorted(set(d.bee)&set(bt))]
    base={"scale_km":scale//1000,"mode":mode,"plant_species":len(names[0]),"bee_species":len(names[1]),"rows":len(d)}
    if min(map(len,names))<5:return dict(base,status="support_failure",reason="too_few_carrier_species")
    idx=[{s:i for i,s in enumerate(n)} for n in names]
    ws=web(d,*idx,scale,"pooled" if mode=="pooled" else "source_cell")
    rows,flow=pair_rows(ws,scale,names,1,"pooled") if mode=="pooled" else disjoint_rows(ws,scale,names)
    sup=support(rows,names);base.update(sup,flow=flow,eligible_graphs=len(ws))
    if not rows:return base
    Ds=[metrics(names[0],pt,[False,True,True]),metrics(names[1],bt,[False]*3)]
    GD=[(np.array([genus(s) for s in n])[:,None]!=np.array([genus(s) for s in n])[None,:]).astype(float) for n in names]
    Ph=[phy[j](names[j]) for j in (0,1)]
    vals=pair_values(rows,Ds,Ph,GD);w=weights(rows)
    ag=[aggregate(rows,j,w,len(names[1-j])) for j in (0,1)]
    inc=incidence(ws,names)
    vals_axes=[]
    for j in (0,1):
        labels=("ITD","hair_length","hair_density") if j==0 else ("tube","shape","symmetry")
        vals_axes.append({k:rel(*ag[j],D) for k,D in zip(labels,Ds[1-j][1:])})
    base.update(paired_relative_gain_difference=pairs_summary(rows,vals),axes=vals_axes,
                block_deletion=deletions(rows,vals,"block"),group_deletion=deletions(rows,vals,"group"),
                conditional=nulltest(ag,Ds,names,inc,"genus_frequency",SEED+1),
                trait_coupling=coupling_reference(ag,Ds,names,inc),
                context_decomposition={label:{m:decomposition(rows,vals,j,m) for m in ("group","endpoint_block")}
                                       for j,label in enumerate(("plant_focal_bee_traits","bee_focal_plant_traits","paired_difference"))})
    return base

def main(a):
    out={"status":"started","scope":"Pinned author architecture x EuPollTrait on original GloBI, exact both trees; independent relative roles of lineage and recorded community and cross-database/DOI sensitivity. No change to PR180 primary scope.","panels":[],"source_deletions":[]}
    save(a.out,out)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);pt,pr=author_source(work);bt,family,tax,br=load_bees()
            gpath=a.globi if a.globi else work/"globi.csv"
            gr=source_path(gpath);d,flow=read_globi(gpath,pt,bt,family)
            # Reproduce the validated, unchanged source cohort before further analyses.
            if (flow["plants"],flow["bees"],flow["provenance_deduplicated_rows"])!=(459,231,9408):
                raise ValueError("PR180 floral architecture carrier replay changed")
            pm,pdist,prec=plant_tree(work);bm,bdist,brec=bee_tree(tax,sorted(set(d.bee)),work)
            p2={s:v for s,v in pt.items() if s in pm};b2={s:v for s,v in bt.items() if s in bm}
            both=d.loc[d.plant.isin(p2)&d.bee.isin(b2)].copy()
            if (both.plant.nunique(),both.bee.nunique(),len(both))!=(389,205,8128):
                raise ValueError("PR180 exact two-tree cohort replay changed")
            phy=(lambda n:distance_matrix(n,pdist),lambda n:distance_matrix(n,bdist))
            out["sources"]={"plant":pr,"bee":br,"globi":gr,"plant_tree":prec,"bee_tree":brec}
            out["replayed_flow"]=flow;out["tree_cohort"]={"plant":389,"bee":205,"rows":8128}
            save(a.out,out)
            for scale in (500000,1000000):
                for mode in ("pooled","cross_source_known_doi_disjoint"):
                    q=context(both,p2,b2,phy,scale,mode)
                    if mode=="pooled":
                        expected=350 if scale==500000 else 93
                        if q["common_geographic_pairs"]!=expected:raise ValueError("PR180 pooled pair support replay changed")
                    out["panels"].append(q);emit("FD_GLOBAL_CONTEXT_PANEL",q);save(a.out,out)
            # Rebuild graphs after removing each outcome-blind dominant source
            # (>=10% of deduplicated carrier records), and the parent's predefined exclusion.
            dominant=sorted(both.source.value_counts().loc[lambda x:x>=.10*len(both)].index)
            subsets=[("without_"+label,both.loc[both.source.ne(label)]) for label in dominant]
            subsets.append(("without_parent_opportunistic_labels",both.loc[~both.source.str.contains(r"inaturalist|eu.?ppollnet|lanuza",case=False,regex=True)]))
            for label,data in subsets:
                for scale in (500000,1000000):
                    q=relabel(run_panel(data,p2,b2,[False,True,True],scale,"pooled",1,label+"_"+str(scale//1000),phy=phy),True)
                    out["source_deletions"].append(q);emit("FD_GLOBAL_CONTEXT_SOURCE_DELETION",q);save(a.out,out)
            out["status"]="completed";save(a.out,out);emit("FD_GLOBAL_CONTEXT_COMPLETE",{"panels":len(out["panels"]),"source_deletions":len(out["source_deletions"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(a.out,out);raise

def self_test():
    # Non-overlapping source labels + known DOI sets; require both sides and distance.
    p=["plantus "+chr(97+i)*2 for i in range(8)];b=["beeus "+chr(97+i)*2 for i in range(8)]
    A={0:{2},1:{3},2:{0},3:{1},6:{6}};B={0:{4},1:{5},4:{0},5:{1},7:{7}}
    x={"cell":(0,0),"source":"a","sources":{"a"},"refdoi":{"doi-a"},"rosters":(A,A)}
    y={"cell":(5,0),"source":"b","sources":{"b"},"refdoi":{"doi-b"},"rosters":(B,B)}
    rs,fl=disjoint_rows([x,y],500000,[p,b])
    assert len(rs)==1 and fl["both_direction_pairs"]==1
    assert not disjoint_rows([x,dict(y,refdoi={"doi-a"})],500000,[p,b])[0]
    assert not disjoint_rows([x,dict(y,refdoi=set())],500000,[p,b])[0]
    assert not disjoint_rows([x,dict(y,source="a")],500000,[p,b])[0]
    # Nested predictors: no test-target centering, held-out predictions match known linear relation.
    rng=np.random.default_rng(31);X=rng.normal(size=(40,5));z=2+3*X[:,1]+.5*X[:,2]
    a=predict_model(X[:30],z[:30],X[30:],np.repeat(1/30,30),MODELS["lineage"])
    assert np.max(np.abs(a-z[30:]))<1e-10
    D=np.abs(np.arange(8)[:,None]-np.arange(8)[None,:])/7
    w=weights(rs);ag=[aggregate(rs,j,w,8) for j in (0,1)]
    for S,E in ag:
        assert abs(axis_distance(S.tocoo(),E.tocoo(),[D,D],[np.arange(8),np.arange(8)])-rel(S,E,D)["relative"])<1e-12
    inc=[np.repeat(2,8),np.repeat(2,8)]
    v=coupling_reference(ag,[[D,D,D,D],[D,D,D,D]],[p,b],inc)
    assert v["draws"]==PERMS
    print("FD_GLOBAL_CONTEXT_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_source_context.json"));a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
