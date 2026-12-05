#!/usr/bin/env python3
"""Equal-budget routing of documented flower traits on fixed recorded-link swaps.
No actual animal acquisition cost, processing order, choice or sensory mechanism.
"""
import argparse,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage135"))
from receiver_transfer import Design
SHA="b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7"
PARENT="efc71c2558c014f25f521904ea0c021f1fb321d310c7cf1c6fb4db2926882a4c"
PANELS=("NHM_hue","NHM_tube","author_shape","author_symmetry");EPS=1e-12

def metrics(v):
    return np.stack([(v>EPS)+.5*(abs(v)<=EPS),np.logaddexp(0.,-v),
        np.where(abs(v)<=EPS,np.log(2),np.where(v>0,-np.log(.55),-np.log(.45)))],axis=-1)

def allocate(x,w,budget=.5):
    # Orientation-invariant baseline confidence. Expected randomized
    # allocation at ties; neither trait scores nor the correct orientation
    # determine allocation. Budget is weighted over the test benchmark.
    assert abs(w.sum()-1)<1e-10 and 0<=budget<=1
    x=np.round(np.abs(x),12);order=np.argsort(x,kind="stable")
    a=np.zeros(len(x));remaining=budget
    for group in np.split(order,np.flatnonzero(np.diff(x[order]))+1):
        mass=w[group].sum();p=min(1.,max(0.,remaining/mass))
        a[group]=p;remaining-=p*mass
        if remaining<EPS:break
    assert abs(w@a-budget)<1e-10
    return a

def graph(train,test,D):
    pp=sorted(test.plant.unique());pi=np.array([D.ix[s] for s in pp])
    tr=train[~train.plant.isin(pp)]
    h=tr.groupby("bee").pid.agg(set).to_dict();tf=tr.groupby("bee").bee_family.agg(set).to_dict()
    ro=test.groupby("bee").pid.agg(set).to_dict();fam=test.groupby("bee").bee_family.agg(set).to_dict()
    bees=sorted(b for b in ro if len(fam[b])==1 and fam[b]==tf.get(b) and D.ok(h.get(b,set())))
    if len(bees)<5:return None
    sc={b:D.score(h[b],pi) for b in bees};pix={v:i for i,v in enumerate(pi)}
    values=[];weights=[];taxa=set()
    for b,c in itertools.combinations(bees,2):
        if fam[b]!=fam[c]:continue
        a=ro[b]-ro[c];z=ro[c]-ro[b]
        if not a or not z:continue
        i=np.array([pix[x] for x in sorted(a)]);j=np.array([pix[x] for x in sorted(z)])
        d=sc[b]-sc[c];v=(d[:,i,None]-d[:,None,j]).reshape(2,-1)
        values.append(v);weights.append(np.full(v.shape[1],1/v.shape[1]));taxa.update((b,c))
    if len(values)<5 or len(taxa)<5:return None
    v=np.concatenate(values,axis=1);w=np.concatenate(weights)/len(values)
    a=allocate(v[0],w);x,y=metrics(v[0]),metrics(v[1]);g=y-x;g[:,1:]*=-1
    out={"bee_pairs":len(values),"swaps":len(w),"bee_names":sorted(taxa),
         "allocated_fraction":float(w@a),"tie_fraction":float(w@(abs(v[0])<=EPS))}
    for k,z in [("taxon",x),("taxon_trait",y)]:
        for name,z0 in zip(("acc","loss","caploss"),w@z):out[name+"_"+k]=float(z0)
    for k,p in [("always",np.ones(len(w))),("random",np.full(len(w),.5)),("low_margin",a),("high_margin",1-a)]:
        for name,z0 in zip(("acc","raw","cap"),(w*p)@g):out[k+"_"+name+"_gain"]=float(z0)
    for name in ("acc","raw","cap"):
        out["routing_"+name+"_advantage"]=out["low_margin_"+name+"_gain"]-out["random_"+name+"_gain"]
        assert abs(out["always_"+name+"_gain"]-out["low_margin_"+name+"_gain"]-out["high_margin_"+name+"_gain"])<1e-10
    return out

def summary(rows):
    if not rows:return {"graphs":0}
    d=pd.DataFrame(rows)
    cols=[c for c in d if c.endswith(("_gain","_advantage")) or c.startswith(("acc_","loss_","caploss_")) or c in ("allocated_fraction","tie_fraction")]
    z=d.groupby("source")[cols].mean()
    bees=set(itertools.chain.from_iterable(d.bee_names));genus={s.split()[0] for s in bees}
    loo=[float(z.drop(s).routing_cap_advantage.mean()) for s in z.index if len(z)>1]
    return {"graphs":len(d),"sources":len(z),"regions":int(d.region.nunique()),"bees":len(bees),"genera":len(genus),
        "swaps":int(d.swaps.sum()),"bee_pairs":int(d.bee_pairs.sum()),
        "support_gate":bool(len(z)>=10 and len(d)>=30 and len(bees)>=50 and len(genus)>=20),
        "equal_source_means":{k:float(v) for k,v in z.mean().items()},
        "positive_routing_sources":int((z.routing_cap_advantage>EPS).sum()),
        "positive_routing_graphs":int((d.routing_cap_advantage>EPS).sum()),
        "leave_source_out_cap_advantage_range":[min(loo),max(loo)] if loo else None}

def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False)
        t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
        r=json.loads(z.read("stage129_expanded_source_receipt.json"))
    assert r["source_scope_complete"] and len(e)==126659 and len(t)==30670
    return e,t

def globi(archive,parent):
    e,t=load(archive);assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT
    with zipfile.ZipFile(parent) as z:old=json.loads(z.read("stage134_transfer.json"))
    out={};rows=[]
    for label in PANELS:
        D=Design(t[t.panel.eq(label)].set_index("plant"))
        q=e[e.direct&e.plant.isin(D.ix)&e.source.ne("")][["source","region","bee","plant","bee_family"]].drop_duplicates()
        q["pid"]=q.plant.map(D.ix);rr=[]
        for (s,r),te in q.groupby(["source","region"],sort=True):
            if te.plant.nunique()<5 or te.bee.nunique()<5:continue
            tr=q[q.region.ne(r)&q.source.ne(s)];v=graph(tr,te,D)
            if v is not None:rr.append({"panel":label,"source":s,"region":r,**v})
        a=summary(rr);o=old[label+"|region_and_source|all_swaps"]
        assert all(a[k]==o[k] for k in ("graphs","sources","bees","swaps","bee_pairs"))
        for k in ("acc_taxon","acc_taxon_trait","loss_taxon","loss_taxon_trait"):
            assert abs(a["equal_source_means"][k]-o["equal_source_means"][k])<1e-12,(label,k)
        out[label]=a;rows.extend(rr)
        print("STAGE139_GLOBI",label,json.dumps(a,allow_nan=False),flush=True)
    return out,pd.DataFrame(rows)

def oregon(archive,parent):
    # Only aggregate output. Original source parser checks exact raw ZIP.
    sys.path.insert(0,str(ROOT/"floral_macro_stage138"))
    from oregon_hue import previous,original_oregon,WEST
    old=previous(parent);e,t=load(archive);source={};q=original_oregon(source)
    assert source["direct_semantics"]==old["direct_semantics"]
    out={}
    for label in PANELS:
        D=Design(t[t.panel.eq(label)].set_index("plant"))
        train=e[e.direct&e.plant.isin(D.ix)&~e.region.isin(WEST)&~e.source.isin(old["parent_overlap"]["excluded_source_labels"])&e.source.ne("")]
        train=train[["bee","plant","bee_family"]].drop_duplicates();train["pid"]=train.plant.map(D.ix)
        te=q[q.plant.isin(D.ix)][["unit","bee","plant","bee_family"]].drop_duplicates();te["pid"]=te.plant.map(D.ix)
        a0=old["transfer"][label]
        assert len(te)==a0["carrier_links"] and te.plant.nunique()==a0["plants"] and te.bee.nunique()==a0["bees"] and te.unit.nunique()==a0["units"]
        rows=[]
        for unit,z in te.groupby("unit",sort=True):
            if z.plant.nunique()<5 or z.bee.nunique()<5:continue
            v=graph(train,z,D)
            if v is not None:rows.append({"source":"Oregon_Bee_Atlas","region":str(unit),**v})
        a=summary(rows);o=a0["results"]["original|all_swaps"]
        assert a["graphs"]==o["units"] and a["bees"]==o["bee_species"] and a["swaps"]==o["swaps"]
        for k in ("acc_taxon","acc_taxon_trait","loss_taxon","loss_taxon_trait","caploss_taxon","caploss_taxon_trait"):
            assert abs(a["equal_source_means"][k]-o["means"][k])<1e-12,(label,k)
        out[label]=a
        print("STAGE139_OREGON",label,json.dumps(a,allow_nan=False),flush=True)
    return out,None

def self_test():
    x=np.array([0.,0.,1.,2.]);w=np.array([.3,.3,.2,.2])
    assert np.allclose(allocate(x,w,.5),[5/6,5/6,0,0])
    assert np.allclose(allocate(-x,w,.5),allocate(x,w,.5))
    assert np.allclose(allocate(x,w,0),0) and np.allclose(allocate(x,w,1),1)
    print("STAGE139_SELF_TEST_PASS",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--parent",type=Path,required=True)
    p.add_argument("--outdir",type=Path,required=True);p.add_argument("--mode",choices=["globi","oregon"],default="globi")
    a=p.parse_args();self_test();r,d={"globi":globi,"oregon":oregon}[a.mode](a.archive,a.parent)
    a.outdir.mkdir(parents=True,exist_ok=True)
    out={"weighted_trait_budget":.5,"fixed_confidence":.55,"mode":a.mode,"results":r,
         "benchmark_candidate_set_is_known_not_deployable_choice":True,"post_result_exploration":True,
         "no_actual_cognitive_cost_or_order_claim":True,"source_labels_not_independent_studies":True}
    (a.outdir/("stage139_"+a.mode+".json")).write_text(json.dumps(out,indent=2,sort_keys=True,allow_nan=False)+"\n")
    if d is not None:d.drop(columns="bee_names").to_csv(a.outdir/"stage139_graphs.csv",index=False)
