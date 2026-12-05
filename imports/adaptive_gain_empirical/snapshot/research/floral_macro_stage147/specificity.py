#!/usr/bin/env python3
"""Decompose fixed-roster continuous representation into focal-specific and
generic donor advantage, without selecting any new geographic comparisons.

Reference plants are an artificial uniform benchmark of OTHER documented
genera, not locally available substitutes or a counterfactual field trial.
"""
import argparse,collections,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
from numba import njit
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage146"))
from continuous import sources,tube_source,cdf_weights,leverage,digest,WCVP,M,REPS,SEED,EPS,METRICS
PINS={"native":(15770019585,"14f71519ddefbc305dc9069971ddc967441a4a922444247d0f92bdf9c62ad21a"),
      "recorded":(15771697186,"e9d869016541ea6a08938d9af5865e23c91ba3b6a6015879e8472962d7d71835")}
CUTS=(1,5,20,50)
NAMES=("actual","ref","adjusted","range_actual","range_ref","range_adjusted")

def parent(root,mode):
    i,h=PINS[mode];p=root/f"github-actions-artifact-{i}.zip";assert digest(p)==h
    with zipfile.ZipFile(p) as z:
        d=pd.read_csv(z.open(f"stage146_{mode}_continuous.csv"))
        s=json.loads(z.read(f"stage146_{mode}.json"))
    assert len(d)==(256 if mode=="native" else 40)==s["triples"] and not d.focal.duplicated().any()
    assert s["fixed_parent_sizes_and_all_D_replayed"]
    return d.sort_values("focal").reset_index(drop=True),s

def prepare(rows,pools,t,c):
    # Both donor rosters and the focal roster are frozen. Generic target
    # universe includes only taxa occurring in nonholdout climate regions.
    # Original breadth definition: all native regions for native mode,
    # eligible recorded regions for recorded mode.
    genus=dict(zip(t.index,t.family+"|"+t.index.str.split().str[0]))
    gs={r:{genus[s] for s in p} for r,p in pools.items()}
    universe=sorted(set().union(*(v for r,v in pools.items() if r in c.index)))
    ix={p:i for i,p in enumerate(universe)};t=t.loc[universe].copy()
    breadth=collections.Counter(s for p in pools.values() for s in p)
    rb=np.searchsorted(CUTS,[breadth[s] for s in universe],side="left")
    gen=np.array([genus[s] for s in universe]);rdata=[];N=[];D=[];meta=[]
    for i,x in enumerate(rows.itertuples()):
        f={s for s in pools[x.focal] if genus[s] not in gs[x.near]|gs[x.far]}
        n={s for s in pools[x.near] if genus[s] not in gs[x.focal]}
        d={s for s in pools[x.far] if genus[s] not in gs[x.focal]}
        assert (len(f),len(n),len(d))==(x.n_focal,x.n_near,x.n_far)
        assert not {genus[s] for s in f}&({genus[s] for s in n}|{genus[s] for s in d})
        # Same reference for both donors; exclude ALL original genera in
        # the three regions, not merely the taxa retained after exclusions.
        excl=gs[x.focal]|gs[x.near]|gs[x.far]
        ref=np.flatnonzero(~np.isin(gen,list(excl)))
        fi,ni,di=[np.array([ix[s] for s in sorted(v)],int) for v in (f,n,d)]
        assert min(len(fi),len(ni),len(di))>=M
        assert len(ref)>=M,("reference insufficient",x.focal,len(ref))
        assert not set(ref)&(set(fi)|set(ni)|set(di))
        p,q,v=[np.bincount(t.iloc[v].state,minlength=4)/len(v) for v in (fi,ni,di)]
        assert abs(.5*((p-q)**2).sum()-x.near_D)<EPS
        assert abs(.5*((p-v)**2).sum()-x.far_D)<EPS
        fc=np.bincount(rb[fi],minlength=5);rc=np.bincount(rb[ref],minlength=5)
        fs=fi[rc[rb[fi]]>0]
        assert len(fs)>0
        rw=np.divide(fc,rc,out=np.zeros(5,float),where=rc>0)[rb[ref]]/len(fs)
        assert abs(rw.sum()-1)<EPS
        # Match the same focal range-bin support in BOTH arms.
        assert np.allclose(np.bincount(rb[fs],minlength=5)/len(fs),np.bincount(rb[ref],weights=rw,minlength=5),atol=EPS,rtol=0)
        rdata.extend([(fi,np.full(len(fi),1/len(fi))),(ref,np.full(len(ref),1/len(ref))),
                      (fs,np.full(len(fs),1/len(fs))),(ref,rw)])
        N.append(ni);D.append(di);meta.append((len(ref),len(fs)/len(fi)))
    aa=[];bb=[];ww=[]
    for i,(v,w) in enumerate(rdata):
        aa.extend([i]*len(v));bb.extend(v);ww.extend(w)
    T=csr_matrix((ww,(aa,bb)),shape=(4*len(rows),len(universe)))
    assert np.allclose(np.asarray(T.sum(1)).ravel(),1)
    def flatten(a):return np.concatenate(a).astype(np.int64),np.r_[0,np.cumsum([len(x) for x in a])].astype(np.int64)
    N,pN=flatten(N);D,pD=flatten(D)
    cn=[cdf_weights(int(x),M) for x in np.diff(pN)];cd=[cdf_weights(int(x),M) for x in np.diff(pD)]
    CN,pCN=flatten(cn);CD,pCD=flatten(cd)
    # CDF is floating point, not an index.
    CN=np.concatenate(cn);CD=np.concatenate(cd)
    gr=collections.defaultdict(list)
    for i,p in enumerate(universe):gr[(genus[p],int(rb[i]))].append(i)
    val=t.logmax.to_numpy(float)
    move=[np.array(v,int) for v in gr.values() if len(set(val[v]))>1]
    return t,T,(N,D,pN,pD,CN,CD,pCN,pCD),move,np.array(meta)

@njit
def profile(values,counts,cdf):
    # Values sorted globally; positive donor multiplicities compress
    # repeated distances. Exact order statistic mass accumulated by count.
    ids=np.flatnonzero(counts)
    d=values[ids];n=counts[ids];out=np.empty(len(values))
    for k in range(len(values)):
        x=values[k];j=np.searchsorted(d,x);l=j-1;r=j;rank=0;v=0.
        while l>=0 or r<len(d):
            dl=x-d[l] if l>=0 else np.inf
            dr=d[r]-x if r<len(d) else np.inf
            if dl<=dr:
                p=n[l];v+=dl*(cdf[rank+p]-cdf[rank]);l-=1
            else:
                p=n[r];v+=dr*(cdf[rank+p]-cdf[rank]);r+=1
            rank+=p
        out[k]=v
    return out

@njit
def donor_profiles(values,state,N,D,pN,pD,CN,CD,pCN,pCD):
    n=len(pN)-1;K=len(values);near=np.empty((n,K));far=np.empty((n,K))
    for i in range(n):
        a=np.bincount(state[N[pN[i]:pN[i+1]]],minlength=K)
        b=np.bincount(state[D[pD[i]:pD[i+1]]],minlength=K)
        near[i]=profile(values,a,CN[pCN[i]:pCN[i+1]])
        far[i]=profile(values,b,CD[pCD[i]:pCD[i+1]])
    return near,far

def make_score(raw,T,args):
    values,state=np.unique(raw,return_inverse=True);K=len(values)
    # Construct target probability mass at the permuted labels. Only a
    # sparse multiplication, no dense species by species distance matrix.
    ii=np.arange(len(state))
    def score(s):
        Z=csr_matrix((np.ones(len(s)),(ii,s)),shape=(len(s),K))
        target=(T@Z).toarray().reshape(-1,4,K)
        n,d=donor_profiles(values,s,*args)
        nn=np.einsum("ijk,ik->ij",target,n);ff=np.einsum("ijk,ik->ij",target,d)
        g=ff-nn
        out=np.column_stack([g[:,0],g[:,1],g[:,0]-g[:,1],g[:,2],g[:,3],g[:,2]-g[:,3]])
        return out,nn[:,0],ff[:,0]
    return state,score

def check_small():
    x=np.array([0.,1.,2.,4.,6.]);d=np.array([0.,1.,4.,4.,6.]);counts=np.array([(d==v).sum() for v in x])
    for m in (1,2,5):
        a=profile(x,counts,cdf_weights(len(d),m))
        brute=np.mean([np.min(abs(x[:,None]-d[list(j)][None,:]),axis=1) for j in itertools.combinations(range(len(d)),m)],axis=0)
        assert np.allclose(a,brute,atol=EPS,rtol=0)
    print("STAGE147_SELF_TEST_PASS",flush=True)

def run(a):
    rows,old=parent(a.archives,a.mode)
    e,t,c=sources(a.archives);t,cuts=tube_source(a.archives/"github-actions-artifact-14313209081.zip",t)
    assert set(rows[["focal","near","far"]].to_numpy().ravel())<=set(c.index)
    if a.mode=="native":
        assert digest(a.wcvp)==WCVP
        sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
        from global_native_floral_signal_tdwg3 import wcvp_regions
        native,_=wcvp_regions(a.wcvp,set(t.index))
        pools={r:p&set(t.index) for r,p in native.items()}
    else:
        q=e[e.direct&e.source.ne("")&e.plant.isin(t.index)&e.region.isin(c.index)]
        pools=q.groupby("region").plant.agg(set).to_dict()
    t,T,args,move,meta=prepare(rows,pools,t,c)
    rows["n_reference"]=meta[:,0].astype(int);rows["range_support"]=meta[:,1]
    result={"mode":a.mode,"triples":len(rows),"reference_universe":len(t),
            "reference_species_min_median_max":[float(v) for v in np.quantile(meta[:,0],[0,.5,1])],
            "range_support_mean":float(meta[:,1].mean()),"range_support_min":float(meta[:,1].min()),
            "full_range_support_triples":int((meta[:,1]>1-EPS).sum()),
            "all_parent_D_and_continuous_scores_replayed":True,"results":{}}
    expected={"logmax":(-.003650570659961,.003120085620561,.002511137430491),
              "logmin":(-.002654448305088,.001689781501058,-.000713828165261),
              "logmid":(-.002440661050329,-.002880388585167,-.003918399608207),
              "rank":(.001488216242609,-.002349931517623,-.001891770982536)}
    for k in METRICS:
        state,score=make_score(t[k].to_numpy(float),T,args)
        g,n,d=score(state)
        assert np.allclose(n,rows[k+"_near"],atol=EPS,rtol=0)
        assert np.allclose(d,rows[k+"_far"],atol=EPS,rtol=0)
        assert np.allclose(g[:,0],rows[k+"_gain"],atol=EPS,rtol=0)
        z={"means":dict(zip(NAMES,g.mean(0).tolist())),
           "positive_focals":dict(zip(NAMES,(g>EPS).sum(0).tolist())),
           "all_role_deletion":{name:leverage(rows,c,g[:,j]) for j,name in enumerate(NAMES)}}
        if a.mode=="recorded":assert np.allclose(g.mean(0)[[1,2,5]],expected[k],atol=EPS,rtol=0)
        for j,name in enumerate(NAMES):rows[k+"_"+name]=g[:,j]
        result["results"][k]=z
        print("STAGE147_SPECIFICITY",a.mode,k,json.dumps(z,allow_nan=False),flush=True)
        if k=="logmax" and a.mode=="native":
            # New reference universe differs from Stage146 active roster.
            # Preserve one coherent label permutation across reference,
            # focal and donor rosters. No re-selection of any membership.
            blocks=z["all_role_deletion"]["adjusted"]["block"]["groups"]
            info={"status":"insufficient_support","movable_groups":len(move),
                  "movable_species":sum(map(len,move)),"reference_universe":len(state)}
            if len(rows)>=30 and blocks>=12 and len(move)>=10 and sum(map(len,move))>=30:
                rng=np.random.default_rng(SEED);sim=[]
                for i in range(REPS):
                    p=np.arange(len(state))
                    for v in move:p[v]=rng.permutation(v)
                    v,_,_=score(state[p]);sim.append(v.mean(0))
                s=np.array(sim);mu=s.mean(0);obs=g.mean(0)
                q=np.quantile(s,[.025,.975],axis=0)
                up=(1+(s>=obs-EPS).sum(0))/(REPS+1)
                two=(1+(abs(s-mu)>=abs(obs-mu)-EPS).sum(0))/(REPS+1)
                info.update(status="estimated_exploratory",draws=REPS,
                    primary_endpoint="adjusted",mean=dict(zip(NAMES,mu.tolist())),
                    q025=dict(zip(NAMES,q[0].tolist())),q975=dict(zip(NAMES,q[1].tolist())),
                    upper_tail=dict(zip(NAMES,up.tolist())),centered_two_sided_tail=dict(zip(NAMES,two.tolist())))
            result["logmax_conditional_null"]=info
            print("STAGE147_NULL",json.dumps(info,allow_nan=False),flush=True)
    result.update(fixed_20_donor_species=True,post_result_reference_diagnostic=True,
        reference_other_genera_not_ecological_availability=True,
        no_actual_function_or_causal_matching=True,prior_37_holdout_ids_excluded=True)
    a.outdir.mkdir(parents=True,exist_ok=True)
    rows.to_csv(a.outdir/f"stage147_{a.mode}.csv",index=False)
    (a.outdir/f"stage147_{a.mode}.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archives",type=Path);p.add_argument("--outdir",type=Path)
    p.add_argument("--wcvp",type=Path);p.add_argument("--mode",choices=["native","recorded"],default="native")
    p.add_argument("--self-test",action="store_true");a=p.parse_args();check_small()
    if not a.self_test:run(a)
