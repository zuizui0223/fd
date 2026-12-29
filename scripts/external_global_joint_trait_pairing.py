#!/usr/bin/env python3
"""Fixed-degree local paired choices; transfer plant × bee trait associations."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import hashlib
import math
import tempfile

import numpy as np
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit

from external_global_bidirectional_multitrait import (
    SEED, block, genus, web, load_bees, read_globi, plant_tree, bee_tree,
    distance_matrix, emit, save,
)
from external_global_bidirectional_flower_architecture import author_source, source_path

MAX_CANDIDATES=20000
MAX_SWITCHES=1500
MIN_TRAIN=100
MIN_TEST=10
RIDGE=.01
PHY_AXES=12
MODELS={"lineage":("phylo","genus"),"axis_pair":("axis",),
        "lineage_axis":("phylo","genus","axis"),
        "lineage_joint":("phylo","genus","axis","joint")}
ENDPOINTS=("chance",*MODELS)

def stable_seed(x):
    return int.from_bytes(hashlib.sha256(repr(x).encode()).digest()[:8],"little")

def switches(edges,seed,cap=MAX_SWITCHES):
    """Sample unordered pairs of distinct edges with both crossed edges unrecorded."""
    e=np.asarray(sorted(edges),dtype=np.int64).reshape(-1,2)
    n=len(e); total=n*(n-1)//2
    if not total:return np.empty((0,4),int),{"candidate_universe":total,"checked":0,"eligible_sample":0}
    start=np.arange(n,dtype=np.int64)*(2*n-np.arange(n,dtype=np.int64)-1)//2
    rng=np.random.default_rng(seed)
    ix=np.arange(total) if total<=MAX_CANDIDATES else np.sort(rng.choice(total,MAX_CANDIDATES,replace=False))
    i=np.searchsorted(start,ix,side="right")-1;j=i+1+ix-start[i]
    a=e[i];b=e[j]
    ok=(a[:,0]!=b[:,0])&(a[:,1]!=b[:,1])
    rows=np.column_stack((a[ok],b[ok]))
    rows=np.asarray([r for r in rows if (r[0],r[3]) not in edges and (r[2],r[1]) not in edges],dtype=int).reshape(-1,4)
    eligible=len(rows)
    if eligible>cap:rows=rows[np.sort(rng.choice(eligible,cap,replace=False))]
    return rows,{"candidate_universe":total,"checked":len(ix),"eligible_sample":eligible}

def onehot(values):
    levels=sorted(set(values));idx={v:i for i,v in enumerate(levels)}
    return np.eye(len(levels))[[idx[v] for v in values]],levels

def traits(names,pt,bt):
    p=[pt[s] for s in names[0]];b=np.asarray([bt[s] for s in names[1]],float)
    shape,sh=onehot([v[1] for v in p]);sym,sy=onehot([v[2] for v in p])
    tube=np.asarray([v[0] for v in p],float)[:,None]
    basic_p=np.column_stack((tube,shape,sym))
    shape_sym=(shape[:,:,None]*sym[:,None,:]).reshape(len(p),-1)
    joint_p=np.column_stack((shape_sym,tube*shape,tube*sym,tube*shape_sym))
    joint_b=np.column_stack([b[:,i]*b[:,j] for i,j in ((0,1),(0,2),(1,2))])
    return (basic_p,b),(joint_p,joint_b),{"plant_shape_levels":sh,"plant_symmetry_levels":sy,
                    "basic_dimensions":[basic_p.shape[1],b.shape[1]],"expanded_dimensions":[joint_p.shape[1],joint_b.shape[1]]}

def phylo_embed(D,naxes=PHY_AXES):
    # A tree patristic distance is squared Euclidean under branch-incidence
    # embedding; double-center D (not D squared). No network labels involved.
    B=-.5*(D-D.mean(0)[None,:]-D.mean(1)[:,None]+D.mean())
    eig,V=np.linalg.eigh((B+B.T)/2)
    ix=np.flatnonzero(eig>max(1e-12,eig.max()*1e-10))[::-1]
    keep=ix[:naxes]
    Z=V[:,keep]*np.sqrt(eig[keep])
    return Z,{"positive_axes":len(ix),"retained_axes":len(keep),
              "retained_positive_inertia":float(eig[keep].sum()/eig[ix].sum()) if len(ix) else 0.,
              "negative_eigenvalue_mass":float(np.abs(eig[eig<0]).sum())}

def outer_contrast(s,p,b):
    return ((p[s[:,0]]-p[s[:,2]])[:,:,None]*(b[s[:,1]]-b[s[:,3]])[:,None,:]).reshape(len(s),p.shape[1]*b.shape[1])

def feature_blocks(s,basic,joint,phy,gid):
    p,b=basic;pj,bj=joint
    g0,g1=gid;nb=int(g1.max())+1
    a,c=g0[s[:,0]],g0[s[:,2]];x,y=g1[s[:,1]],g1[s[:,3]]
    cols=np.column_stack((a*nb+x,c*nb+y,a*nb+y,c*nb+x)).ravel()
    g=sparse.coo_matrix((np.tile([1.,1.,-1.,-1.],len(s)),(np.repeat(np.arange(len(s)),4),cols)),
           shape=(len(s),(int(g0.max())+1)*nb)).tocsr()
    g.eliminate_zeros()
    return {"phylo":sparse.csr_matrix(outer_contrast(s,*phy)),"genus":g,
            "axis":sparse.csr_matrix(outer_contrast(s,p,b)),
            "joint":sparse.csr_matrix(np.column_stack((outer_contrast(s,pj,b),outer_contrast(s,p,bj),outer_contrast(s,pj,bj))))}

def graph_weights(ids):
    c=Counter(ids.tolist())
    return np.asarray([1/(len(c)*c[i]) for i in ids])

def fit_predict(X,tr,te,w,model):
    A=[];B=[]
    for k in MODELS[model]:
        z=X[k]
        size=float(np.dot(w,np.asarray(z[tr].multiply(z[tr]).sum(axis=1)).ravel()))
        scale=math.sqrt(size) if size>1e-16 else 1.
        A.append(z[tr]/scale);B.append(z[te]/scale)
    a=sparse.hstack(A,format="csr");b=sparse.hstack(B,format="csr")
    def loss(x):
        z=a@x
        f=float(np.dot(w,np.logaddexp(0.,-z))+RIDGE*.5*np.dot(x,x))
        g=np.asarray(a.T@(-w*expit(-z))).ravel()+RIDGE*x
        return f,g
    r=minimize(loss,np.zeros(a.shape[1]),jac=True,method="L-BFGS-B",
               options={"maxiter":300,"ftol":1e-10,"gtol":1e-7})
    if not r.success or not np.isfinite(r.x).all():return None
    return np.asarray(b@r.x)

def evaluate(pred,ids,mask):
    if not mask.any():return None
    w=graph_weights(ids[mask])
    out={}
    for k,v in pred.items():
        z=v[mask]
        out[k]={"logloss":float(np.dot(w,np.logaddexp(0.,-z))),
                "accuracy":float(np.dot(w,(z>1e-12)+.5*(np.abs(z)<=1e-12)))}
    return {"switches":int(mask.sum()),"graphs":len(set(ids[mask])),"metrics":out}

def build(ws,scale):
    graphs=[];records=[];ids=[];flow=Counter()
    for w in ws:
        edges={(int(p),int(b)) for p,bs in w["rosters"][0].items() for b in bs}
        ss,f=switches(edges,stable_seed((SEED,scale,w["source"],w["cell"])))
        flow.update(f)
        g=dict(w,edges=edges,geo_block=block(w["cell"],scale))
        gi=len(graphs);graphs.append(g)
        if len(ss):
            records.append(ss);ids.extend([gi]*len(ss))
    return graphs,np.vstack(records) if records else np.empty((0,4),int),np.asarray(ids,int),dict(flow)

def fit_fold(S,ids,graphs,X,gid,tr,te,train_graphs,label):
    if len(tr)<MIN_TRAIN or len(te)<MIN_TEST or len(set(ids[tr]))<3:
        return {"fold":label,"status":"insufficient","train_switches":len(tr),"test_switches":len(te),"train_graphs":len(set(ids[tr])),"test_graphs":len(set(ids[te]))}
    w=graph_weights(ids[tr]);pred={"chance":np.zeros(len(te))}
    for k in MODELS:
        v=fit_predict(X,tr,te,w,k)
        if v is None:return {"fold":label,"status":"optimization_failure","model":k}
        pred[k]=v
    # Novel relative to all training graph edges, not only chosen switch samples.
    train_edges=set().union(*(graphs[i]["edges"] for i in train_graphs))
    train_p={p for p,b in train_edges};train_b={b for p,b in train_edges}
    train_g0={gid[0][p] for p in train_p};train_g1={gid[1][b] for b in train_b}
    q=S[te]
    nov=np.array([all((p,b) not in train_edges for p in (r[0],r[2]) for b in (r[1],r[3])) for r in q])
    nsp=np.array([r[0] not in train_p and r[2] not in train_p and r[1] not in train_b and r[3] not in train_b for r in q])
    ng=np.array([gid[0][r[0]] not in train_g0 and gid[0][r[2]] not in train_g0 and gid[1][r[1]] not in train_g1 and gid[1][r[3]] not in train_g1 for r in q])
    same=(gid[0][q[:,0]]==gid[0][q[:,2]])&(gid[1][q[:,1]]==gid[1][q[:,3]])
    return {"fold":label,"status":"completed","train_switches":len(tr),"test_switches":len(te),
            "train_graphs":len(set(ids[tr])),"test_graphs":len(set(ids[te])),
            "endpoints":{k:evaluate(pred,ids[te],m) for k,m in (("all",np.ones(len(te),bool)),("novel_four_edges",nov),
                       ("natural_unseen_all_species",nsp),("natural_unseen_all_genera",ng),("both_within_genus",same))}}

def rollup(folds):
    out={}
    for ep in ("all","novel_four_edges","natural_unseen_all_species","natural_unseen_all_genera","both_within_genus"):
        u=defaultdict(list)
        for f in folds:
            if f["status"]=="completed" and f["endpoints"][ep] is not None:
                u[f["evaluation_unit"]].append(f["endpoints"][ep])
        v=[x for vs in u.values() for x in vs]
        if not v:out[ep]={"status":"no_supported_folds"};continue
        # Average bin-split folds within each geographic block, then give
        # geographic blocks equal weight. For source holdout the unit is source.
        def metric(k,m):
            return float(np.mean([np.mean([x["metrics"][k][m] for x in vs]) for vs in u.values()]))
        loss={k:metric(k,"logloss") for k in ENDPOINTS}
        acc={k:metric(k,"accuracy") for k in ENDPOINTS}
        out[ep]={"completed_folds_with_endpoint":len(v),"completed_evaluation_units":len(u),
                 "eight_unit_descriptive_replication_gate":len(u)>=8,
                 "endpoint_switches":sum(x["switches"] for x in v),
                 "fold_graph_counts_sum":sum(x["graphs"] for x in v),
                 "equal_unit_logloss":loss,"equal_unit_accuracy":acc,
                 "axis_increment_beyond_lineage":1-loss["lineage_axis"]/loss["lineage"],
                 "joint_increment_beyond_lineage_axis":1-loss["lineage_joint"]/loss["lineage_axis"],
                 "full_gain_vs_chance":1-loss["lineage_joint"]/math.log(2),
                 "folds_joint_beats_lineage_axis":sum(x["metrics"]["lineage_joint"]["logloss"]<x["metrics"]["lineage_axis"]["logloss"] for x in v)}
    return out

def analysis_panel(d,names,basic,joint,phy,gid,scale,grain):
    idx=[{s:i for i,s in enumerate(n)} for n in names]
    ws=web(d,*idx,scale,grain)
    graphs,S,ids,flow=build(ws,scale)
    base={"scale_km":scale//1000,"grain":grain,"eligible_graphs":len(graphs),"graphs_with_switches":len(set(ids)),
          "switches":len(S),"sampling":flow}
    if not len(S):return dict(base,status="no_switches")
    X=feature_blocks(S,basic,joint,phy,gid)
    blocks=sorted({g["geo_block"] for g in graphs})
    gb=np.asarray([g["geo_block"] for g in graphs]);rowblocks=gb[ids]
    folds=[]
    for b in blocks:
        mask=np.all(rowblocks==b,axis=1);tr=np.flatnonzero(~mask);te=np.flatnonzero(mask)
        gs=[i for i,g in enumerate(graphs) if g["geo_block"]!=b]
        f=fit_fold(S,ids,graphs,X,gid,tr,te,gs,str(b));f["evaluation_unit"]=str(b);folds.append(f)
    base["regional_holdout"]={"planned":len(folds),"folds":folds,"summary":rollup(folds)}
    if grain=="pooled":
        # Fixed genus-bin partitions, independent of traits and links. For each
        # regional holdout and test-bin pair, all four test genera are disjoint
        # from all training switch genera. Do not silently substitute looser folds.
        bins=[np.asarray([stable_seed(("genus",j,genus(s)))%2 for s in n]) for j,n in enumerate(names)]
        a,b=bins
        pb=a[S[:,0]];qb=a[S[:,2]];bb=b[S[:,1]];cb=b[S[:,3]]
        cross=[]
        for region in blocks:
            out=np.all(rowblocks==region,axis=1)
            for x in (0,1):
                for y in (0,1):
                    te=np.flatnonzero(out&(pb==x)&(qb==x)&(bb==y)&(cb==y))
                    tr=np.flatnonzero(~out&(pb!=x)&(qb!=x)&(bb!=y)&(cb!=y))
                    assert not ({*S[te,0],*S[te,2]} & {*S[tr,0],*S[tr,2]})
                    assert not ({*S[te,1],*S[te,3]} & {*S[tr,1],*S[tr,3]})
                    for k in (0,1):
                        assert not (set(gid[k][S[te,k]])|set(gid[k][S[te,k+2]])) & (set(gid[k][S[tr,k]])|set(gid[k][S[tr,k+2]]))
                    # fit_fold handles novelty relative to entire training *graph*;
                    # in crossed holdout actual fitted features exclude both bins.
                    fit=fit_fold(S,ids,graphs,X,gid,tr,te,sorted(set(ids[tr])),str((region,x,y)))
                    if fit["status"]=="completed":
                        fit["actual_fitted_genus_disjoint_both_sides"]=True
                    fit["evaluation_unit"]=str(region);cross.append(fit)
        base["region_and_both_genus_holdout"]={"planned":len(cross),"folds":cross,"summary":rollup(cross)}
    else:
        # Source label holdout, purging every training graph in a test source's
        # geographic block or sharing a recorded DOI. Missing DOI not repaired.
        folds=[]
        for src in sorted({g["source"] for g in graphs}):
            gg=[g for g in graphs if g["source"]==src]
            bs={g["geo_block"] for g in gg};dois=set().union(*(g["refdoi"] for g in gg))
            gs=[i for i,g in enumerate(graphs) if g["source"]!=src and g["geo_block"] not in bs and not g["refdoi"]&dois]
            tr=np.flatnonzero(np.isin(ids,gs));te=np.flatnonzero(np.array([graphs[i]["source"]==src for i in ids]))
            f=fit_fold(S,ids,graphs,X,gid,tr,te,gs,src);f["evaluation_unit"]=src;folds.append(f)
        base["source_region_doi_purged_holdout"]={"planned":len(folds),"folds":folds,"summary":rollup(folds)}
    return dict(base,status="completed")

def main(args):
    out={"status":"started","scope":"Conditional choice between observed and crossed unrecorded local edges; species roster, individual species degrees and joint trait values fixed in every comparison. No true absences or pollination effectiveness inferred.","panels":[]}
    save(args.out,out)
    try:
        with tempfile.TemporaryDirectory() as td:
            work=Path(td);pt,pr=author_source(work);bt,family,tax,br=load_bees()
            gpath=args.globi if args.globi else work/"globi.csv"
            gr=source_path(gpath);d,flow=read_globi(gpath,pt,bt,family)
            assert (flow["plants"],flow["bees"],flow["provenance_deduplicated_rows"])==(459,231,9408)
            pm,pdist,prec=plant_tree(work);bm,bdist,brec=bee_tree(tax,sorted(set(d.bee)),work)
            d=d.loc[d.plant.isin(pm)&d.bee.isin(bm)].copy()
            assert (d.plant.nunique(),d.bee.nunique(),len(d))==(389,205,8128)
            names=[sorted(set(d.plant)),sorted(set(d.bee))]
            basic,joint,trait_receipt=traits(names,pt,bt)
            phy=[];phy_receipts=[]
            for n,dist in zip(names,(pdist,bdist)):
                Z,q=phylo_embed(distance_matrix(n,dist));phy.append(Z);phy_receipts.append(q)
            gid=[np.unique([genus(s) for s in n],return_inverse=True)[1] for n in names]
            out.update(sources={"plant":pr,"bee":br,"globi":gr,"plant_tree":prec,"bee_tree":brec},
                       replayed_flow=flow,tree_cohort={"plants":389,"bees":205,"rows":8128},traits=trait_receipt,phylo_embeddings=phy_receipts,
                       specification={"max_candidate_edge_pairs":MAX_CANDIDATES,"max_switches_per_graph":MAX_SWITCHES,"ridge":RIDGE,"phylo_axes":PHY_AXES,
                                      "min_train_switches":MIN_TRAIN,"min_test_switches":MIN_TEST,"min_train_graphs":3})
            save(args.out,out)
            for scale in (500000,1000000):
                for grain in ("pooled","source_cell"):
                    p=analysis_panel(d,names,basic,joint,phy,gid,scale,grain)
                    out["panels"].append(p);save(args.out,out)
                    # Full per-fold metrics in the artifact; compact summaries in log.
                    emit("FD_JOINT_PAIRING_PANEL",{k:({kk:vv for kk,vv in v.items() if kk!="folds"} if isinstance(v,dict) and "folds" in v else v) for k,v in p.items()})
            out["status"]="completed";save(args.out,out);emit("FD_JOINT_PAIRING_COMPLETE",{"panels":len(out["panels"])})
    except Exception as e:
        out["status"]="incomplete";out["error"]=type(e).__name__+": "+str(e)[:500];save(args.out,out);raise

def self_test():
    edges={(0,0),(1,1),(2,2),(0,2)}
    s,flow=switches(edges,11)
    assert len(s)==3, s
    for p,b,q,c in s:
        assert (p,b) in edges and (q,c) in edges and (p,c) not in edges and (q,b) not in edges
        old=edges;new=(old-{(p,b),(q,c)})|{(p,c),(q,b)}
        for j in (0,1):assert Counter(e[j] for e in old)==Counter(e[j] for e in new)
    a=np.arange(3.)[:,None];D=np.abs(a-a.T)
    z,receipt=phylo_embed(D)
    assert np.max(np.abs(np.sum((z[:,None,:]-z[None,:,:])**2,axis=2)-D))<1e-9
    x=np.array([[0,0,1,1],[1,1,2,2]])
    basic=(a,a);joint=(a*a,a*a);gid=(np.arange(3),np.arange(3))
    f=feature_blocks(x,basic,joint,(z,z),gid)
    rev=feature_blocks(x[:,[0,3,2,1]],basic,joint,(z,z),gid)
    for k in f:assert (f[k]+rev[k]).nnz==0
    r=np.tile(x,(80,1));F=feature_blocks(r,basic,joint,(z,z),gid)
    y=fit_predict(F,np.arange(120),np.arange(120,160),np.repeat(1/120,120),"axis_pair")
    assert y is not None and (y>0).all()
    # End-to-end synthetic graphs exercise folds, sparse features, novelty,
    # geographic and source/DOI purges, and equal-unit rollups.
    import pandas as pd
    p=[f"plant{i} species" for i in range(14)];b=[f"bee{i} species" for i in range(14)]
    n=[p,b];pt={v:[i/13,"tube" if i%2 else "open","radial" if i%3 else "bilateral"] for i,v in enumerate(p)}
    bt={v:[i/13,(i%5)/4,(i%3)/2] for i,v in enumerate(b)}
    data=[[p[i],b[j],str(k),"doi"+str(k),k*5,k*5] for k in range(4) for i in range(14) for j in (i,(i+1)%14)]
    frame=pd.DataFrame(data,columns=["plant","bee","source","reference_doi","x500000","y500000"])
    bs,js,_=traits(n,pt,bt);a=np.arange(14.)[:,None];z,_=phylo_embed(np.abs(a-a.T))
    for grain in ("pooled","source_cell"):
        q=analysis_panel(frame,n,bs,js,[z,z],[np.arange(14)]*2,500000,grain)
        result=q["regional_holdout"]["summary"]["all"]
        assert result["completed_evaluation_units"]==4 and not result["eight_unit_descriptive_replication_gate"]
        assert result["equal_unit_accuracy"]["lineage"]>.9
    print("FD_JOINT_PAIRING_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--globi",type=Path);p.add_argument("--out",type=Path,default=Path("/tmp/global_joint_pairing.json"));a=p.parse_args()
    if a.self_test:self_test()
    else:main(a)
