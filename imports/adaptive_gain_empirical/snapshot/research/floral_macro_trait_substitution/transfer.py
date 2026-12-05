"""Frozen host-orientation benchmark: trait-only substitution and complete plant-genus exclusion.
Recorded positive-edge swaps are conditional orientation tasks, not absence or preference data.
"""
import argparse,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage139"))
from budget_routing import Design,load,metrics,summary,graph,PANELS,EPS,PARENT
MODES=("taxon","trait_only","taxon_trait")
METRICS=("accuracy","raw_loss","fixed_confidence_loss")
A=5.
def scores(D,h,pi):
    old=D.score(h,pi)
    k=np.bincount(D.t[np.array(sorted(h))],minlength=D.K)
    trait=np.log((k[D.t[pi]]+A*D.tp[D.t[pi]])/(len(h)+A))
    return np.stack([old[0],trait,old[1]])
def graph_scores(train,test,D,exclude_genera):
    pp=sorted(test.plant.unique());pi=np.array([D.ix[s] for s in pp]);tr=train[~train.plant.isin(pp)]
    if exclude_genera:
        hold=set(D.g[pi]);tr=tr[~tr.pid.map(lambda p:D.g[p] in hold)]
        assert not set(D.g[tr.pid.to_numpy(int)])&hold
    h=tr.groupby("bee").pid.agg(set).to_dict();tf=tr.groupby("bee").bee_family.agg(set).to_dict()
    ro=test.groupby("bee").pid.agg(set).to_dict();fam=test.groupby("bee").bee_family.agg(set).to_dict()
    bees=sorted(b for b in ro if len(fam[b])==1 and fam[b]==tf.get(b) and D.ok(h.get(b,set())))
    if len(bees)<5:return {}
    sc={b:scores(D,h[b],pi) for b in bees};pix={v:i for i,v in enumerate(pi)}
    out={}
    for scope in ("all","same_family","taxon_tie"):
        rows=[];taxa=set();swaps=0;gains=[]
        for b,c in itertools.combinations(bees,2):
            if fam[b]!=fam[c]:continue
            a=ro[b]-ro[c];z=ro[c]-ro[b]
            if not a or not z:continue
            i=np.array([pix[p] for p in sorted(a)]);j=np.array([pix[p] for p in sorted(z)])
            d=sc[b]-sc[c];v=d[:,i,None]-d[:,None,j]
            if scope=="all":mask=np.ones(v.shape[1:],dtype=bool)
            elif scope=="same_family":mask=D.f[pi[i,None]]==D.f[pi[None,j]]
            else:mask=np.abs(v[0])<=EPS
            if not mask.any():continue
            vals=v[:,mask]
            # Equal bee-pair weights, equal swaps within bee pair.
            x=metrics(vals).mean(axis=1)
            rows.append(x);taxa.update((b,c));swaps+=int(mask.sum())
        if len(rows)<5 or len(taxa)<5:continue
        m=np.mean(rows,axis=0)
        out[scope]={"bee_pairs":len(rows),"swaps":swaps,"bee_names":sorted(taxa),
            **{metric+"_"+model:float(m[i,j]) for i,model in enumerate(MODES) for j,metric in enumerate(METRICS)},
            "trait_only_vs_taxon_cap":float(m[0,2]-m[1,2]),
            "joint_vs_taxon_cap":float(m[0,2]-m[2,2]),
            "trait_only_vs_chance_cap":float(np.log(2)-m[1,2]),
            "taxon_vs_chance_cap":float(np.log(2)-m[0,2])}
    return out
def summarize(rr):
    if not rr:return {"graphs":0,"sources":0,"swaps":0,"support_gate":False}
    d=pd.DataFrame(rr);cols=[c for c in d if c.startswith(METRICS) or c.endswith("_cap")];z=d.groupby("source")[cols].mean()
    bees=set(itertools.chain.from_iterable(d.bee_names));genera={b.split()[0] for b in bees}
    gain="trait_only_vs_taxon_cap"
    loo=[float(z.drop(s)[gain].mean()) for s in z.index if len(z)>1]
    return {"graphs":len(d),"sources":len(z),"bees":len(bees),"genera":len(genera),"swaps":int(d.swaps.sum()),
        "bee_pairs":int(d.bee_pairs.sum()),"support_gate":bool(len(z)>=10 and len(d)>=30 and len(bees)>=50 and len(genera)>=20),
        "equal_source_means":{k:float(v) for k,v in z.mean().items()},
        "positive_trait_only_sources":int((z[gain]>EPS).sum()),
        "leave_source_out_trait_only_vs_taxon_range":[min(loo),max(loo)] if loo else None}
def run(archive,parent,mode):
    e,t=load(archive)
    if mode=="globi":
        assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT
        with zipfile.ZipFile(parent) as z:old=json.loads(z.read("stage134_transfer.json"))
    else:
        sys.path.insert(0,str(ROOT/"floral_macro_stage138"))
        from oregon_hue import previous,original_oregon,WEST
        old=previous(parent);receipt={};target=original_oregon(receipt)
        assert receipt["direct_semantics"]==old["direct_semantics"]
    result={};allrows=[]
    for label in PANELS:
        D=Design(t[t.panel.eq(label)].set_index("plant"))
        q=e[e.direct&e.plant.isin(D.ix)&e.source.ne("")].copy()
        if mode=="globi":
            q=q[["source","region","bee","plant","bee_family"]].drop_duplicates();q["pid"]=q.plant.map(D.ix)
            groups=[(str(s),str(r),q[q.source.ne(s)&q.region.ne(r)],te) for (s,r),te in q.groupby(["source","region"],sort=True) if te.plant.nunique()>=5 and te.bee.nunique()>=5]
        else:
            train=q[~q.region.isin(WEST)&~q.source.isin(old["parent_overlap"]["excluded_source_labels"])][["bee","plant","bee_family"]].drop_duplicates()
            train["pid"]=train.plant.map(D.ix)
            te=target[target.plant.isin(D.ix)][["unit","bee","plant","bee_family"]].drop_duplicates();te["pid"]=te.plant.map(D.ix)
            groups=[("Oregon_Bee_Atlas",str(u),train,g) for u,g in te.groupby("unit",sort=True) if g.plant.nunique()>=5 and g.bee.nunique()>=5]
        bank={(hold,scope):[] for hold in ("species","genus") for scope in ("all","same_family","taxon_tie")}
        for s,r,tr,te in groups:
            for hold in ("species","genus"):
                for scope,v in graph_scores(tr,te,D,hold=="genus").items():
                    row={"panel":label,"source":s,"region":r,"holdout":hold,"scope":scope,**v};bank[(hold,scope)].append(row);allrows.append(row)
        a=summarize(bank[("species","all")])
        if mode=="globi":
            o=old[label+"|region_and_source|all_swaps"]
            assert all(a[k]==o[k] for k in ("graphs","sources","bees","swaps","bee_pairs")),(label,a,o)
            ref=o["equal_source_means"]
        else:
            o=old["transfer"][label]["results"]["original|all_swaps"]
            assert (a["graphs"],a["bees"],a["swaps"])==(o["units"],o["bee_species"],o["swaps"])
            ref=o["means"]
        for model in ("taxon","taxon_trait"):
            for k,orig in (("accuracy","acc"),("raw_loss","loss")):
                assert abs(a["equal_source_means"][k+"_"+model]-ref[orig+"_"+model])<1e-12,(label,k,model)
        result[label]={hold+"|"+scope:summarize(rows) for (hold,scope),rows in bank.items()}
        print("TRAIT_SUBSTITUTION",mode,label,json.dumps(result[label],allow_nan=False),flush=True)
    return result,pd.DataFrame(allrows)
def self_test():
    m=pd.DataFrame({"family":["f"]*6,"state":[0,1,0,1,0,1]},index=["a a","b b","c c","d d","e e","f f"])
    D=Design(m)
    h={D.ix["a a"],D.ix["c c"],D.ix["e e"]};p=np.array([D.ix["b b"],D.ix["d d"]])
    x=scores(D,h,p);assert x.shape==(3,2);assert np.allclose(x[:,0],x[:,1])
    assert np.allclose(metrics(np.array([[0.]]))[0,0],[.5,np.log(2),np.log(2)])
    print("TRAIT_SUBSTITUTION_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--parent",type=Path,required=True);p.add_argument("--mode",choices=["globi","oregon"],required=True);p.add_argument("--outdir",type=Path,required=True);a=p.parse_args()
    self_test();r,d=run(a.archive,a.parent,a.mode);a.outdir.mkdir(parents=True,exist_ok=True)
    (a.outdir/"trait_substitution.json").write_text(json.dumps({"mode":a.mode,"parent_replay":True,"fixed_smoothing":5,"fixed_confidence":.55,"results":r,"genus_holdout_removes_all_test_plant_genera_from_all_receiver_training_rosters":True,"different_holdouts_have_different_eligible_graphs":True,"no_animal_cognition_or_availability_claim":True},indent=2,sort_keys=True,allow_nan=False)+"\n")
    d.drop(columns="bee_names").to_csv(a.outdir/"graphs.csv",index=False)
