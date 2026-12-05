#!/usr/bin/env python3
"""External EuPollTrait receiver morphology x continuous flower tube and hue.
Fixed-margin recorded-link orientation; not choice, accessibility, or cognition.
"""
import argparse,collections,hashlib,io,itertools,json,math,re,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"floral_receiver_conservation"))
from continuous_tube import load_nhm
SHA="b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7"
FD_SHA="b6e6b2c0b9f4c348e11185382d3f604610d1aad4181b0088b18a146f6180f782"
PINS={"dwc_taxon_core_bees_hoverflies.csv":"17e487ecfe775858b786ca0e4e0e60529d5b7adfc670d18bde00d8f2ee193a2c",
"dwc_mof_bees_hoverflies.csv":"4c8f13913775483d458ed5e4f7946e6518873ed3b455a209b775bfa9c1cc310d",
"trait_metadata.csv":"fae52c364472e36958e49864d509fb3e8c7828aee8b795ae6a4c7ce470292378"}
FAMILIES={"andrenidae","apidae","colletidae","halictidae","megachilidae","melittidae","stenotritidae"}
SEED=20261204;PENALTY=.02;MAX_SWAPS=256
def name(s):
    s=" ".join(str(s).replace("_"," ").strip().split())
    if not s:return None
    s=s[0].upper()+s[1:]
    return s.casefold() if re.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+",s) else None
def norm(s):return re.sub("[^a-z0-9]","",s.casefold())
def read_csv(b):
    for enc in ("utf-8-sig","cp1252"):
        try:return pd.read_csv(io.StringIO(b.decode(enc)),sep=None,engine="python",dtype=str,keep_default_na=False)
        except UnicodeDecodeError:continue
    raise ValueError("source encoding unresolved")
def load_receiver(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==FD_SHA
    with zipfile.ZipFile(path) as z:
        tables={}
        for target,sha in PINS.items():
            hits=[p for p in z.namelist() if Path(p).name.casefold()==target];assert len(hits)==1
            raw=z.read(hits[0]);assert hashlib.sha256(raw).hexdigest()==sha
            tables[target]=read_csv(raw)
    t=tables["dwc_taxon_core_bees_hoverflies.csv"];m=tables["dwc_mof_bees_hoverflies.csv"]
    d=[]
    for row in t.to_dict("records"):
        if "taxonRank" in row and row["taxonRank"].strip().casefold()!="species":continue
        n=name(row.get("genus","")+" "+row.get("specificEpithet",""))
        s=name(row.get("scientificName",""))
        if n and s and n!=s:continue
        n=n or s;f=row.get("family","").strip().casefold()
        if n and row["taxonID"].strip() and f in FAMILIES:d.append((row["taxonID"],n,f))
    d=pd.DataFrame(d,columns=["taxonID","bee","bee_family"]).drop_duplicates()
    d=d[~d.taxonID.duplicated(keep=False)];d=d[~d.bee.duplicated(keep=False)]
    m=m.merge(d,on="taxonID",validate="m:1")
    # Reproduce fd corrected, publisher-defined female ITD (workers for social bees).
    q=m[m.measurementType.eq("intertegular_distance")&m.sex.str.strip().str.casefold().eq("f")&m.originalColumn.eq("ITD_F_mm")]
    q=q[q.lifeStage.str.strip().str.casefold().isin(["adult","adults","imago","na","nan","none",""])&q.measurementUnit.str.strip().str.casefold().isin(["mm","na","nan",""])]
    vals={}
    for n,g in q.groupby("bee"):
        a=set()
        for v in g.measurementValue:
            z=re.fullmatch(r"([0-9]+(?:[.,][0-9]+)?)\s*(?:mm)?",v.strip(),re.I)
            if z:
                x=float(z[1].replace(",","."));a.update([x] if np.isfinite(x) and x>0 else [])
        if len(a)==1:vals[n]=math.log2(next(iter(a)))
    assert len(vals)==1754,("FD corrected ITD replay",len(vals))
    d=d[d.bee.isin(vals)].copy();d["itd_log2_mm"]=d.bee.map(vals)
    mouth=m[m.measurementType.str.contains("tongue|probosc|glossa|mouthpart",case=False,regex=True)]
    schema={"archive_sha256":FD_SHA,"corrected_itd_species":len(d),
      "mouthpart_types":mouth.groupby(["measurementType","originalColumn","measurementUnit"],dropna=False).size().rename("rows").reset_index().to_dict("records"),
      "mouthpart_unique_species":int(mouth.bee.nunique()),"mouthpart_audit_only_not_assumed_numeric":True}
    return d,schema
def graph(g,plant,bee,rng):
    hosts=g.groupby("bee").plant.agg(set).to_dict()
    fa=g.groupby("bee").bee_family.agg(set).to_dict()
    rows=[];pairs=[]
    for a,b in itertools.combinations(sorted(hosts),2):
        if len(fa[a])!=1 or fa[a]!=fa[b]:continue
        l=sorted(hosts[a]-hosts[b]);r=sorted(hosts[b]-hosts[a])
        if not l or not r:continue
        n=len(l)*len(r);take=np.arange(n) if n<=MAX_SWAPS else np.sort(rng.choice(n,MAX_SWAPS,replace=False))
        p=[l[i//len(r)] for i in take];q=[r[i%len(r)] for i in take]
        av=bee.loc[a,"itd_log2_mm"];bv=bee.loc[b,"itd_log2_mm"]
        dt=plant.loc[p,"tube_log2_mm"].to_numpy()-plant.loc[q,"tube_log2_mm"].to_numpy()
        hp=plant.loc[p,"hue"].to_numpy(int);hq=plant.loc[q,"hue"].to_numpy(int)
        hue=np.eye(int(plant.hue.max())+1)[hp]-np.eye(int(plant.hue.max())+1)[hq]
        x=np.column_stack([(av-bv)*dt,(av-bv)*hue])
        # Equal receiver pair weights even if large Cartesian products were subsampled.
        rows.append((x,np.full(len(take),1/len(take)),np.array([a.split()[0]]*len(take)),np.array([b.split()[0]]*len(take)),np.array(p),np.array(q)))
        pairs.append((a,b))
    if len(pairs)<5 or len(set(itertools.chain.from_iterable(pairs)))<5:return None
    X,W,B1,B2,P1,P2=[np.concatenate(z,axis=0) for z in zip(*rows)]
    return {"X":X,"w":W/len(pairs),"b1":B1,"b2":B2,"p1":P1,"p2":P2,
      "bees":set(g.bee),"plants":set(g.plant),"pairs":len(pairs),"swaps":len(W)}
def fit(X,w):
    rms=np.sqrt(w@(X**2));rms=np.where(rms>1e-12,rms,1.)
    X=X/rms
    def fun(b):
        v=X@b
        return float(w@np.logaddexp(0,-v)+PENALTY/2*(b@b)),X.T@(-w*expit(-v))+PENALTY*b
    r=minimize(fun,np.zeros(X.shape[1]),jac=True,method="L-BFGS-B",options={"maxiter":500,"ftol":1e-12})
    if not r.success:raise RuntimeError(r.message)
    return r.x/rms
def scores(X,w,b):
    v=X@b;return {"logloss":float(w@np.logaddexp(0,-v)),"accuracy":float(w@((v>1e-12)+.5*(abs(v)<=1e-12)))}
def train_bank(graphs,target,strict):
    s,r=target;te=graphs[target]
    testpg={p.split()[0] for p in te["plants"]};testbg={b.split()[0] for b in te["bees"]}
    bank=[];sources=collections.Counter()
    for (a,z),g in graphs.items():
        if a==s or z==r:continue
        if strict:
            ok=~np.isin(g["b1"],list(testbg))&~np.isin(g["b2"],list(testbg))
            ok&=np.array([p.split()[0] not in testpg and q.split()[0] not in testpg for p,q in zip(g["p1"],g["p2"])])
        else:
            ok=~np.isin(g["p1"],list(te["plants"]))&~np.isin(g["p2"],list(te["plants"]))
        if ok.sum()<20:continue
        w=g["w"][ok];w=w/w.sum();bank.append((a,g["X"][ok],w));sources[a]+=1
    if len(bank)<5 or len(sources)<2:return None
    X=np.concatenate([x for _,x,_ in bank]);w=np.concatenate([w/(len(sources)*sources[a]) for a,_,w in bank]);assert abs(w.sum()-1)<1e-10
    return X,w,{"training_graphs":len(bank),"training_sources":len(sources),"training_swaps":len(w)}
def run(e,t,b):
    # Shared exact hue/tube carriers; do not impute or join on genus.
    h=t[t.panel.eq("NHM_hue")][["plant","family","state"]].rename(columns={"state":"hue"})
    q=t[t.panel.eq("NHM_tube")][["plant","family","state"]].merge(h,on=["plant","family"],validate="1:1")
    return q
def evaluate(e,p,b):
    q=e[e.direct&e.source.ne("")].merge(p[["plant"]],on="plant",validate="m:1").merge(b[["bee","bee_family"]],on=["bee","bee_family"],validate="m:1")
    q=q[["source","region","bee","bee_family","plant"]].drop_duplicates()
    graphs={};rng=np.random.default_rng(SEED);P=p.set_index("plant");B=b.set_index("bee")
    for k,g in q.groupby(["source","region"],sort=True):
        if g.bee.nunique()<5 or g.plant.nunique()<5:continue
        v=graph(g,P,B,rng)
        if v is not None:graphs[k]=v
    out={"matched_unique_links_source_region":len(q),"matched_bees":int(q.bee.nunique()),"matched_plants":int(q.plant.nunique()),
      "eligible_graphs":len(graphs),"eligible_source_labels":len({s for s,r in graphs}),"modes":{}}
    for strict in (False,True):
        rows=[];bees=set()
        for k,g in graphs.items():
            tr=train_bank(graphs,k,strict)
            if tr is None:continue
            x,w,a=tr
            z={"source":k[0],"region":k[1],"swaps":g["swaps"],**a}
            for label,sl in (("tube",slice(0,1)),("hue",slice(1,None)),("joint",slice(None))):
                c=fit(x[:,sl],w);v=scores(g["X"][:,sl],g["w"],c)
                for m,y in v.items():z[label+"_"+m]=y
            z["hue_increment"]=z["tube_logloss"]-z["joint_logloss"]
            z["tube_increment"]=z["hue_logloss"]-z["joint_logloss"]
            rows.append(z);bees|=g["bees"]
        d=pd.DataFrame(rows);n=len(d);mode="plant_and_receiver_genus_disjoint" if strict else "plant_species_disjoint"
        if not n:out["modes"][mode]={"graphs":0,"support_gate":False};continue
        cols=[c for c in d if c.endswith(("logloss","accuracy","increment"))];s=d.groupby("source")[cols].mean()
        leave=[float(s.drop(a).hue_increment.mean()) for a in s.index if len(s)>1]
        out["modes"][mode]={"graphs":n,"source_labels":len(s),"receiver_species":len(bees),"receiver_genera":len({b.split()[0] for b in bees}),"scored_swaps":int(d.swaps.sum()),
          "support_gate":bool(len(s)>=10 and n>=30 and len(bees)>=50 and len({b.split()[0] for b in bees})>=20),
          "equal_source_means":{k:float(v) for k,v in s.mean().items()},"positive_hue_increment_sources":int((s.hue_increment>0).sum()),
          "leave_source_out_hue_range":[min(leave),max(leave)] if leave else None,"graph_results":rows}
    return out
def self_test():
    x=np.array([[1.,0.],[2.,0.],[1.,1.]]);w=np.ones(3)/3;b=fit(x,w)
    assert scores(x,w,b)["logloss"]<np.log(2)
    assert np.allclose(scores(np.zeros((2,2)),np.ones(2)/2,b)["logloss"],np.log(2))
def main():
    p=argparse.ArgumentParser()
    for k in ("checkpoint","nhm","receiver","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();self_test();assert hashlib.sha256(a.checkpoint.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(a.checkpoint) as z:
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False)
        t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and int(e.direct.sum())==56143
    b,sch=load_receiver(a.receiver);d,cuts=load_nhm(a.nhm);p=run(e,t,b).merge(d,on="plant",validate="1:1")
    assert (p.state==p.bin).all()
    p["tube_log2_mm"]=np.log2(p.hi*10)
    print("MORPHOLOGY_BRIDGE_SOURCE",json.dumps({"receiver":sch,"paired_hue_tube_species":len(p)},allow_nan=False),flush=True)
    out={"receiver":sch,"paired_hue_tube_species":len(p),"result":evaluate(e,p,b),
      "itd_not_tongue_length":True,"no_physical_accessibility_or_sensory_claim":True,"source_labels_not_independent_studies":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("MORPHOLOGY_BRIDGE_RESULT",json.dumps({**out,"result":{**out["result"],"modes":{k:{a:b for a,b in v.items() if a!="graph_results"} for k,v in out["result"]["modes"].items()}}},allow_nan=False),flush=True)
if __name__=="__main__":main()
