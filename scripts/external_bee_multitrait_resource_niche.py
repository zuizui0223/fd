#!/usr/bin/env python3
"""Does measured bee trait architecture explain local recorded resource-niche overlap?
New estimand, not a rescue of joint floral-state support or turnover tests.
"""
import argparse, collections, hashlib, itertools, json
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import pandas as pd
from external_eupolltrait_multivariate import AXES, hair_table, matrix
from external_eupolltrait_size_qc_family import corrected_traits
from external_macro_host_conditional_covariance import (
    ROOT, load_pinned, scope, components, prepare_network, BASE, SOURCES, PLANT, download, name)
from external_euppollnet_curveball import trade, margin

RECEIPT=ROOT/"results/20261128_external_euppollnet/eupolltrait_multivariate_from_verified_job_log.json"
SEED="20261206-multitrait-resource-niche-v1"
DRAWS=64
LAMBDA=.01
BASE_COLS=("degree_lo","degree_hi","degree_product","same_genus","same_family")
AXIS_COLS=tuple(f"{a}_{b}" for a in AXES for b in ("gap","gap_sq","mid","mid_sq"))
CROSS_COLS=tuple(f"{AXES[i]}_x_{AXES[j]}_{k}" for i,j in itertools.combinations(range(3),2) for k in ("signed_gap","mid"))
COLS=BASE_COLS+AXIS_COLS+CROSS_COLS
MODELS={"M0":5,"M1":9,"M2":17,"M3":23}

def features(x,y,deg,den,sg,sf):
    d=x-y
    m=(x+y)/2
    a,b=sorted([deg[0]/den,deg[1]/den])
    z=[a,b,a*b,float(sg),float(sf)]
    for u,v in zip(d,m):z.extend([abs(u),u*u,v,v*v])
    for i,j in itertools.combinations(range(3),2):z.extend([d[i]*d[j],m[i]*m[j]])
    return z

def overlap(a,ij):
    degree=a.sum(1)
    den=degree[ij[:,0]]+degree[ij[:,1]]
    assert (den>0).all()
    return 2*(a@a.T)[ij[:,0],ij[:,1]]/den

def sample(s):
    a=s["a"];ij=s["ij"]
    r0=[set(np.flatnonzero(r)) for r in a]
    before=margin(r0);s["obs"]=overlap(a,ij);refs=[];moves=[]
    for c in range(2):
        seed=int.from_bytes(hashlib.sha256(f"{SEED}|{s['key']}|{c}".encode()).digest()[:8],"little")
        rng=np.random.default_rng(seed);r=[set(z) for z in r0]
        for _ in range(20*len(r)):trade(r,rng)
        acc=0;total=np.zeros(len(ij))
        for _ in range(DRAWS):
            for _ in range(2*len(r)):acc+=int(trade(r,rng))
            assert margin(r)==before
            x=np.zeros_like(a)
            for i,z in enumerate(r):x[i,list(z)]=1
            total+=overlap(x,ij)
        refs.append(total/DRAWS);moves.append(acc)
    s["ref"]=np.array(refs);s["moves"]=moves

def support(sites):
    p={x for s in sites for x in s["ids"]}
    n={x for a in p for x in a}
    return {"webs":len(sites),"groups":len({s["group"] for s in sites}),
            "studies":len({s["study"] for s in sites}),"species":len(n),
            "genera":len({a.split()[0] for a in n}),"pairs":len(p),
            "pair_rows":sum(len(s["ids"]) for s in sites)}

def gate(q,min_groups=10):
    return q["webs"]>=30 and q["groups"]>=min_groups and q["species"]>=50 and q["genera"]>=20 and q["pairs"]>=100

def site_weights(sites):
    by=collections.defaultdict(lambda:collections.defaultdict(collections.Counter))
    for s in sites:by[s["group"]][s["study"]][s["year"]]+=1
    return [1/(len(by)*len(by[s["group"]])*len(by[s["group"]][s["study"]])*by[s["group"]][s["study"]][s["year"]]) for s in sites]

def arrays(sites,repeat,phylo):
    rec=collections.Counter(p for s in sites for p in s["ids"])
    X=[];Y=[];W=[]
    for s,w in zip(sites,site_weights(sites)):
        x=s["X"]
        if phylo:x=np.column_stack([s["phylo"],x])
        y=np.column_stack([s["obs"]-s["ref"].mean(0),s["obs"]-s["ref"][0],s["obs"]-s["ref"][1]])
        v=np.array([1/rec[p] for p in s["ids"]]) if repeat else np.ones(len(s["ids"]))
        v/=v.sum()
        X.append(x-v@x);Y.append(y-v@y);W.append(w*v)
    return np.concatenate(X),np.concatenate(Y),np.concatenate(W)

def fit(a,d):
    x,y,w=a;x=x[:,:d]
    sd=np.sqrt(w@(x*x));active=sd>1e-10
    z=np.zeros_like(x);z[:,active]=x[:,active]/sd[active]
    g=z.T@(w[:,None]*z)+LAMBDA*np.eye(d)
    b=np.linalg.solve(g,z.T@(w[:,None]*y))
    raw=np.zeros_like(b);raw[active]=b[active]/sd[active,None]
    return raw,b,active

def weighted_error(a,d,coef):
    x,y,w=a
    return float(w@((y[:,0]-x[:,:d]@coef[:,0])**2))

def quadrants(sites,qlo,qhi,repeat):
    counts=collections.defaultdict(float)
    rec=collections.Counter(p for s in sites for p in s["ids"])
    for s,w in zip(sites,site_weights(sites)):
        v=np.array([1/rec[p] for p in s["ids"]]) if repeat else np.ones(len(s["ids"]))
        v*=w/v.sum()
        for d,o,e,z in zip(s["distance"],s["obs"],s["ref"].mean(0),v):
            k="near" if d<=qlo else "far" if d>=qhi else "middle"
            counts[k+"_mass"]+=float(z)
            if o>=.5:counts[k+"_high_overlap"]+=float(z)
            if o>=.5 and o>e:counts[k+"_high_overlap_positive_residual"]+=float(z)
    return dict(counts)

def panel(sites,qlo,qhi,repeat,phylo=False):
    q=support(sites);out={"status":"insufficient_support","support":q}
    if not gate(q):return out
    movable=[s for s in sites if min(s["moves"])>0]
    out["movable_support"]=support(movable)
    if len(movable)<30 or len({s["group"] for s in movable})<10:return out|{"status":"reference_mobility_failed"}
    a=arrays(sites,repeat,phylo);models={m:d+int(phylo) for m,d in MODELS.items()}
    co={m:fit(a,d) for m,d in models.items()}
    # Required newly added morphology columns must vary. Taxonomy/degree
    # columns may be constant; ridge leaves their coefficient zero.
    start=len(BASE_COLS)+int(phylo)
    if not co["M3"][2][start:].all():return out|{"status":"trait_variation_failed"}
    chain={m:float(np.max(abs(b[:,1]-b[:,2]))) for m,(r,b,k) in co.items()}
    out["max_standardized_chain_difference"]=chain
    if max(chain.values())>.025:return out|{"status":"chain_agreement_failed"}
    out["status"]="descriptive"
    names=(("patristic_distance",) if phylo else ())+COLS
    out["standardized_coefficients"]={m:dict(zip(names[:models[m]],map(float,b[:,0]))) for m,(r,b,k) in co.items()}
    out["mean_overlap"]={"observed":float(sum(w*s["obs"].mean() for s,w in zip(sites,site_weights(sites)))),"note":"equal pair within web; independent of model weighting"}
    out["quadrant_weighted_masses"]=quadrants(sites,qlo,qhi,repeat)
    folds=[];deletions=[]
    groups=sorted({s["group"] for s in sites})
    for g in groups:
        train=[s for s in sites if s["group"]!=g];test=[s for s in sites if s["group"]==g]
        if not gate(support(train),8):continue
        tr=arrays(train,repeat,phylo);te=arrays(test,repeat,phylo)
        f={m:fit(tr,d) for m,d in models.items()}
        if not f["M3"][2][start:].all():continue
        # Recompute pair recurrence weights separately in train/test.
        # Held-out outcome is centered relative to its own web, not an absolute forecast.
        folds.append({"group_index":len(folds),"test_webs":len(test),
                      "mse":{m:weighted_error(te,d,f[m][0]) for m,d in models.items()}})
        deletions.append(f["M3"][1][:,0])
    out["cv"]={"status":"incomplete","valid_groups":len(folds),"required_groups":len(groups),"folds":folds}
    if len(folds)!=len(groups):return out
    e={m:float(np.mean([f["mse"][m] for f in folds])) for m in models}
    contrasts={f"{b}_vs_{a}":{"mse_gain":e[a]-e[b],
                  "relative_gain":(e[a]-e[b])/e[a] if e[a]>0 else None,
                  "groups_improved":sum(f["mse"][b]<f["mse"][a] for f in folds)}
               for a,b in (("M0","M1"),("M1","M2"),("M2","M3"))}
    out["cv"].update(status="complete_relative_within_web",mse=e,contrasts=contrasts)
    z=np.array(deletions)
    out["standardized_M3_deletion_ranges"]={k:[float(a),float(b)] for k,a,b in zip(names,z.min(0),z.max(0))}
    return out

def make_sites(net,tax,traits,mp):
    fm=tax.set_index("name").family.to_dict()
    q=net.loc[net.group.eq("bee")&net.name.isin(traits)&net.name.map(fm).eq(net.family)].copy()
    q["plant"]=q[PLANT].map(name)
    bad=set(q.dropna(subset=["plant"]).groupby("plant")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q.loc[q.plant.notna()&~q.plant.isin(bad)]
    sites=[]
    for (study,year,lat,lon),h in q.groupby(["Study_id","year","Latitude","Longitude"],sort=True):
        e=h[["name","plant"]].drop_duplicates()
        bs=sorted(e.name.unique());ps=sorted(e.plant.unique())
        if min(len(bs),len(ps))<5:continue
        bi={n:i for i,n in enumerate(bs)};pi={n:i for i,n in enumerate(ps)}
        a=np.zeros((len(bs),len(ps)),np.int64)
        a[e.name.map(bi).to_numpy(),e.plant.map(pi).to_numpy()]=1
        ij=np.array(list(itertools.combinations(range(len(bs)),2)),int)
        deg=a.sum(1);ids=[];X=[];ds=[]
        for i,j in ij:
            b,c=bs[i],bs[j];x,y=traits[b],traits[c]
            ids.append((b,c));ds.append(float(np.sqrt(np.mean((x-y)**2))))
            X.append(features(x,y,[deg[i],deg[j]],len(ps),b.split()[0]==c.split()[0],fm[b]==fm[c]))
        sites.append({"key":(study,int(year),float(lat),float(lon)),"study":study,
                     "year":int(year),"group":mp[study],"a":a,"ij":ij,"ids":ids,
                     "X":np.array(X),"distance":np.array(ds)})
    return sites,{"linked_rows":len(q),"linked_bees":int(q.name.nunique()),"linked_plants":int(q.plant.nunique()),"ambiguous_plant_labels":len(bad)}

def tree_sites(sites,tree,tax):
    # Keep the original full induced matrix and its fixed-margin null;
    # restrict the regression only, not the web reference.
    from external_bee_host_phylogeny import tax_match,patristic
    pairs={p for s in sites for p in s["ids"]};ns={n for p in pairs for n in p}
    mt,states=tax_match(tree,tax,ns);_,_,par,depth=tree
    d={p:patristic(mt[p[0]],mt[p[1]],par,depth) for p in pairs if all(n in mt for n in p)}
    out=[]
    for s in sites:
        ix=[i for i,p in enumerate(s["ids"]) if p in d]
        if len(ix)<3:continue
        z=s|{"ids":[s["ids"][i] for i in ix],"phylo":np.array([d[s["ids"][i]] for i in ix]),
             "X":s["X"][ix],"distance":s["distance"][ix],"obs":s["obs"][ix],"ref":s["ref"][:,ix]}
        out.append(z)
    return out,states

def self_test():
    x=np.array([1.,2.,-1.]);y=np.array([-1.,0.,1.])
    assert len(features(x,y,[2,3],5,False,True))==len(COLS)==MODELS["M3"]
    assert np.allclose(features(x,y,[2,3],5,False,True),features(y,x,[3,2],5,False,True))
    a=np.array([[1,1,0],[1,0,1],[0,1,1]],np.int64);ij=np.array([[0,1],[0,2],[1,2]])
    assert np.allclose(overlap(a,ij),.5)
    s={"a":a,"ij":ij,"key":"synthetic"};sample(s)
    assert np.allclose(s["ref"],.5)
    # Orthogonal synthetic interaction: additive main effects cannot
    # recover sign-product; full model can. Not empirical evidence.
    u=np.array(list(itertools.product([-1.,1.],repeat=3)))
    xx=np.column_stack([u,u[:,0]*u[:,1]]);yy=np.tile((u[:,0]*u[:,1])[:,None],(1,3))
    aa=(xx,yy,np.ones(len(u))/len(u))
    assert weighted_error(aa,4,fit(aa,4)[0])<.01*weighted_error(aa,3,fit(aa,3)[0])
    print("FD_MULTITRAIT_RESOURCE_NICHE_SELF_TEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true");p.add_argument("--out",type=Path);args=p.parse_args()
    self_test()
    if args.self_test:return
    old=json.loads(RECEIPT.read_text())["result"]
    tax,m,meta,pins=load_pinned();assert pins==old["source_pins"]
    itd,_=corrected_traits(m,"bee");hl,_=hair_table(m,"hair_length");hd,_=hair_table(m,"hair_density")
    traits,Z,ma=matrix([itd,hl,hd]);assert len(traits)==368
    assert np.allclose(ma["source_axis_correlation"],old["selection"]["scaling"]["source_axis_correlation"])
    diff=Z[:,None,:]-Z[None,:,:];ds=np.sqrt(np.mean(diff*diff,2))[np.triu_indices(len(Z),1)]
    lo,hi=map(float,np.quantile(ds,[.25,.75]))
    with TemporaryDirectory() as t:
        w=Path(t);npins={f:download(BASE+f,w/f,h,5000000,b) for f,(h,b) in SOURCES.items()}
        assert npins==old["network_source_pins"]
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,sa=scope(md);mp,_=components(md);disc={mp[s] for s in sa["discovery_study_ids"]}
    net,na=prepare_network(raw,md,eligible_study_year=keys)
    sites,flow=make_sites(net,tax,traits,mp)
    print("FD_MULTITRAIT_RESOURCE_NICHE_SUPPORT",json.dumps(support(sites)),flush=True)
    out={"trait_pins":pins,"network_pins":npins,"trait_axes":list(AXES),"source_scaling":ma,"source_distance_quartiles":[lo,hi],
         "name_audit":na,"flow":flow,"support":support(sites),"models":MODELS,"ridge_lambda":LAMBDA,"panels":{},
         "scope":"Recorded plant identities in complete-trait bee-induced local webs. Within-web degree-conditioned overlap; no actual functional replacement, floral-state overlap, range/phenology control or independent replication."}
    if gate(support(sites)):
        for s in sites:sample(s)
        for label,ss in (("validation",sites),("strict",[s for s in sites if s["group"] not in disc])):
            out["panels"][label]={str(k):panel(ss,lo,hi,k) for k in (False,True)}
        try:
            from external_bee_host_phylogeny import load_tree
            tree,tq=load_tree();ts,mt=tree_sites(sites,tree,tax)
            out["tree"]={"source":tq,"match":mt,"support":support(ts),"panels":{}}
            for label,ss in (("validation",ts),("strict",[s for s in ts if s["group"] not in disc])):
                out["tree"]["panels"][label]={str(k):{"matched_taxonomy":panel(ss,lo,hi,k),"patristic_added":panel(ss,lo,hi,k,True)} for k in (False,True)}
        except Exception as e:
            out["tree"]={"status":"technical_or_source_failure","error":type(e).__name__,"detail":str(e)[:250]}
    else:out["status"]="insufficient_support"
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_MULTITRAIT_RESOURCE_NICHE_RESULT",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
