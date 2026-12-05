#!/usr/bin/env python3
"""Post-result Oregon hue falsification: coherent label null and geographic leverage.
Same published provider and recorded link task; no field-independent confirmation,
measured receptor signal, real availability, preference, or causal claim.
"""
import argparse,collections,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage137"))
from field_semantics import original_oregon,load_parent,Design,ORE_SHA,WEST
PARENT="23bd8d1f643db88f30fb6fbd5dee25e29f87620d3b0748c6bf7e93f3eb6c919f"
SEED=20261202
REPS=999
EPS=1e-12

def previous(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PARENT
    with zipfile.ZipFile(path) as z:
        names=[x for x in z.namelist() if Path(x).name=="oregon.json"]
        assert len(names)==1
        d=json.loads(z.read(names[0]))
    assert d["source"]=="oregon" and d["status"]=="completed_within_source_diagnostic"
    assert d["source_archive_SHA256"]==ORE_SHA
    assert d["direct_semantics"]["admitted_rows"]==9024
    assert d["direct_semantics"]["public_county_year_units"]==73
    a=d["parent_overlap"];f=a["full_original"]
    assert f["status"]=="exact_full_parent_scanned" and f["rows"]==981982
    assert f["metadata_alias_rows"]==0 and f["institution_qualified_catalog_match_rows"]==0
    assert set(a["excluded_training_regions"])==WEST
    return d

def losses(v):
    v=np.asarray(v,float)
    acc=(v>EPS)+.5*(abs(v)<=EPS)
    cap=np.where(abs(v)<=EPS,np.log(2),np.where(v>0,-np.log(.55),-np.log(.45)))
    return np.stack([acc,np.logaddexp(0.,-v),cap],axis=-1)

def pack(train,test,D,unit):
    pp=sorted(test.plant.unique())
    pi=np.array([D.ix[p] for p in pp],int)
    tr=train[~train.plant.isin(pp)]
    h=tr.groupby("bee").pid.agg(set).to_dict()
    tf=tr.groupby("bee").bee_family.agg(set).to_dict()
    ro=test.groupby("bee").pid.agg(set).to_dict()
    fam=test.groupby("bee").bee_family.agg(set).to_dict()
    bees=sorted(b for b in ro if len(fam[b])==1 and fam[b]==tf.get(b) and D.ok(h.get(b,set())))
    if len(bees)<5:return None
    bidx={b:i for i,b in enumerate(bees)};pidx={p:i for i,p in enumerate(pi)}
    R=[];pairgens=[];counts=[];taxa=set()
    for b,c in itertools.combinations(bees,2):
        if fam[b]!=fam[c]:continue
        a=sorted(ro[b]-ro[c]);z=sorted(ro[c]-ro[b])
        if not a or not z:continue
        l=len(R)
        q=np.array([(bidx[b],bidx[c],pidx[i],pidx[j]) for i,j in itertools.product(a,z)],int)
        R.extend(q.tolist());counts.append(len(R)-l);taxa.update((b,c))
        pairgens.append((b.split()[0],c.split()[0]))
    if len(counts)<5 or len(taxa)<5:return None
    B,C,I,J=np.asarray(R,int).T
    # Restrict to contributing bees for the trait-label permutation universe.
    act=sorted(set(B)|set(C));active=np.array(act)
    mapping={b:i for i,b in enumerate(act)}
    B=np.array([mapping[b] for b in B]);C=np.array([mapping[c] for c in C])
    bees=[bees[i] for i in act]
    host=[np.array(sorted(h[b]),int) for b in bees]
    assert all(not(set(z)&set(pi)) for z in host)
    trb=np.repeat(np.arange(len(bees)),list(map(len,host)));trp=np.concatenate(host)
    cf=np.zeros((len(bees),D.F));np.add.at(cf,(trb,D.f[trp]),1)
    size=np.array(list(map(len,host)),float)
    sc=np.stack([D.score(set(z),pi) for z in host])
    tax=sc[:,0,:]
    v=tax[B,I]-tax[C,I]-tax[B,J]+tax[C,J]
    expected=sc[:,1,:]
    full=expected[B,I]-expected[C,I]-expected[B,J]+expected[C,J]
    pairs=np.repeat(np.arange(len(counts)),counts)
    w=1/(len(counts)*np.asarray(counts)[pairs])
    assert abs(w.sum()-1)<1e-10
    return {"unit":unit,"pi":pi,"trb":trb,"trp":trp,"cf":cf,"size":size,"B":B,"C":C,"I":I,"J":J,
            "tax":v,"full":full,"w":w,"pairs":pairs,"pairgens":pairgens,"taxa":taxa,
            "npairs":len(counts),"used_test":set(pi[I])|set(pi[J])}

def predict(d,D,state):
    # Within-family and within-genus shuffles preserve the complete source
    # family x hue and global hue counts; use fixed original priors.
    n=len(d["size"]);p=d["pi"];f=D.f[p];t=state[p];tt=state[d["trp"]]
    ct=np.zeros((n,D.K));np.add.at(ct,(d["trb"],tt),1)
    ft=np.zeros((n,D.F,D.K));np.add.at(ft,(d["trb"],D.f[d["trp"]],tt),1)
    bt=(ct+5*D.tp)/(d["size"][:,None]+5)
    sh=.5*D.bt[f,t][None,:]+.5*bt[:,t]
    numerator=ft[:,f,t]+5*sh
    logt=np.log(numerator/(d["cf"][:,f]+5))
    B,C,I,J=(d[k] for k in ("B","C","I","J"))
    return d["tax"]+logt[B,I]-logt[C,I]-logt[B,J]+logt[C,J]

def row(d,full):
    a=losses(d["tax"]);b=losses(full)
    return np.column_stack([b[:,0]-a[:,0],a[:,1]-b[:,1],a[:,2]-b[:,2]])

def aggregate(packs,values):
    z=np.array([d["w"]@v for d,v in zip(packs,values)])
    return z

def grouped(v,groups):
    a=pd.DataFrame(v);a["group"]=[str(g) for g in groups]
    return a.groupby("group",sort=True).mean().to_numpy()
def leverage(packs,v):
    groups={"county":[d["unit"][:2] for d in packs],"year":[d["unit"][2] for d in packs]}
    out={}
    for k,g in groups.items():
        h=grouped(v,g)
        keys=sorted(set(g));loo=[]
        for s in keys:
            m=np.array([x!=s for x in g])
            if m.any():loo.append(v[m].mean(0))
        out[k]={"groups":len(keys),"equal_group_mean":h.mean(0).tolist(),
                "positive_group_cap_gain":int((h[:,2]>EPS).sum()),
                "leave_group_out_range":np.array([np.min(loo,axis=0),np.max(loo,axis=0)]).tolist() if loo else None}
    return out
def genus_leverage(packs,values):
    gens=sorted({g for d in packs for pair in d["pairgens"] for g in pair})
    out=[]
    for g in gens:
        v=[]
        for d,x in zip(packs,values):
            keep=np.array([g not in p for p in d["pairgens"]])[d["pairs"]]
            if keep.any():
                w=d["w"][keep];v.append(w@x[keep]/w.sum())
        if v:out.append(np.mean(v,axis=0))
    return {"bee_genera":len(gens),"successful_deletions":len(out),
            "leave_bee_genus_out_range":np.array([np.min(out,axis=0),np.max(out,axis=0)]).tolist() if out else None,
            "deletions_keep_remaining_original_pairs_without_reselecting_graphs":True}

def null(packs,D,state,mode,obs):
    test=set().union(*(d["used_test"] for d in packs))
    train=set().union(*(set(d["trp"]) for d in packs))
    # Include all test-graph plant taxa, including those outside scored swaps,
    # and all training host taxa for the original contributing bees.
    universe=train|set().union(*(set(d["pi"]) for d in packs))
    key=D.g if mode=="genus" else D.f
    grouped0=collections.defaultdict(list)
    for s in sorted(universe):grouped0[int(key[s])].append(s)
    groups=[np.array(g,int) for g in grouped0.values() if len(set(state[g]))>1]
    mov=set().union(*(set(g) for g in groups)) if groups else set()
    info={"mode":mode,"active_source_species":len(universe),"active_training_species":len(train),
          "active_test_species":len(test),"movable_strata":len(groups),"movable_species":len(mov),
          "movable_test_species":len(test&mov),"movable_training_species":len(train&mov),
          "status":"insufficient_movable_support","coherent_across_training_and_test":True}
    if len(groups)<10 or len(mov)<30:return info
    rng=np.random.default_rng(SEED+(1 if mode=="family" else 0))
    v=[]
    counties=[d["unit"][:2] for d in packs]
    for _ in range(REPS):
        s=state.copy()
        for g in groups:s[g]=rng.permutation(s[g])
        a=aggregate(packs,[row(d,predict(d,D,s)) for d in packs])
        v.append(np.r_[a.mean(0),grouped(a,counties).mean(0)])
    sim=np.array(v)
    obs2=np.asarray(obs)
    mu=sim.mean(0)
    info.update(status="estimated_descriptive",draws=REPS,observed=obs2.tolist(),
                mean=mu.tolist(),q025_q975=np.quantile(sim,[.025,.975],axis=0).tolist(),
                upper_tail=((1+(sim>=obs2-EPS).sum(0))/(REPS+1)).tolist(),
                centered_two_sided_tail=((1+(abs(sim-mu)>=abs(obs2-mu)-EPS).sum(0))/(REPS+1)).tolist(),
                observed_minus_null_mean=(obs2-mu).tolist())
    return info

def run(archive,parent,outdir):
    old=previous(parent);e,t,_=load_parent(archive)
    source={};q=original_oregon(source)
    assert source["direct_semantics"]==old["direct_semantics"]
    m=t[t.panel.eq("NHM_hue")].set_index("plant")
    D=Design(m);labels=D.t
    excluded=set(old["parent_overlap"]["excluded_source_labels"])
    train=e[e.direct&e.plant.isin(D.ix)&~e.region.isin(WEST)&~e.source.isin(excluded)&e.source.ne("")]
    train=train[["bee","plant","bee_family"]].drop_duplicates();train["pid"]=train.plant.map(D.ix)
    z=q[q.plant.isin(D.ix)][["unit","bee","plant","bee_family"]].drop_duplicates()
    z["pid"]=z.plant.map(D.ix)
    assert len(z)==771 and z.plant.nunique()==104 and z.bee.nunique()==127 and z.unit.nunique()==60
    packs=[]
    for u,g in z.groupby("unit",sort=True):
        if g.plant.nunique()<5 or g.bee.nunique()<5:continue
        d=pack(train,g,D,u)
        if d is not None:packs.append(d)
    obs=old["transfer"]["NHM_hue"]["results"]["original|all_swaps"]
    assert len(packs)==obs["units"]==13 and sum(len(d["B"]) for d in packs)==obs["swaps"]==475
    assert len(set().union(*(d["taxa"] for d in packs)))==obs["bee_species"]==23
    for d in packs:
        assert np.allclose(predict(d,D,labels),d["full"],atol=1e-12,rtol=0)
    metrics={}
    for key,field in [("taxon","tax"),("taxon_trait","full")]:
        v=np.mean([d["w"]@losses(d[field]) for d in packs],axis=0)
        for name,a in zip(("acc","loss","caploss"),v):
            assert abs(a-obs["means"][name+"_"+key])<1e-12
        metrics[key]=v.tolist()
    values=[row(d,d["full"]) for d in packs]
    v=aggregate(packs,values)
    obs2=np.r_[v.mean(0),grouped(v,[d["unit"][:2] for d in packs]).mean(0)]
    result={"replayed_original_hue":True,"source_archive_SHA256":ORE_SHA,"parent_receipt_SHA256":PARENT,
            "metrics_order":["accuracy","raw_log_loss","fixed_confidence_log_loss"],
            "gain_order":["accuracy_increment","raw_log_loss_reduction","fixed_confidence_log_loss_reduction"],
            "original_models":metrics,"county_year_units":len(packs),"swaps":475,
            "mean_gain":v.mean(0).tolist(),"geographic_leverage":leverage(packs,v),
            "receiver_genus_leverage":genus_leverage(packs,values),"nulls":{},
            "single_provider_selected_after_positive_result":True,
            "geography_weights_not_independent_field_replicates":True,
            "no_causal_cognitive_or_actual_availability_claim":True}
    for mode in ("genus","family"):
        result["nulls"][mode]=null(packs,D,labels,mode,obs2)
        print("STAGE138_NULL",mode,json.dumps(result["nulls"][mode],allow_nan=False),flush=True)
    outdir.mkdir(parents=True,exist_ok=True)
    (outdir/"stage138_oregon_hue.json").write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("STAGE138_OREGON_HUE",json.dumps(result,allow_nan=False),flush=True)
def self_test():
    a=losses(np.array([0.,1.,-1.]))
    assert np.isclose(a[0,0],.5) and np.isclose(a[0,2],np.log(2))
    assert np.isclose(a[1,2],-np.log(.55)) and np.isclose(a[2,2],-np.log(.45))
    assert np.allclose(grouped([[1,2],[3,4],[7,8]],["a","a","b"]),[[2,3],[7,8]])
    print("STAGE138_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path);p.add_argument("--parent",type=Path)
    p.add_argument("--outdir",type=Path);p.add_argument("--self-test",action="store_true")
    a=p.parse_args();self_test()
    if not a.self_test:run(a.archive,a.parent,a.outdir)
