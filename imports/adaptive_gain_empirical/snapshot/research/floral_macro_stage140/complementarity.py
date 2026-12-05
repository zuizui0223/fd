#!/usr/bin/env python3
"""Exact regional partition complementarity and held-out link-score accounting."""
import argparse,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage139"))
from budget_routing import Design,load,metrics,EPS,PANELS
PARENT="d5d7e3cdbb238a20f53bd62e7d2cd7aed1cebbbd8a0645442b069980be5bd174"
NATIVE_PARENT="d8c1e59562b638c2ed22fd35249c2d7a744c90b650ac37f94e4b8da8ca768b50"
WCVP_SHA="d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa"
CATS=("same_genus_same","same_genus_diff","same_family_diff_genus_same","same_family_diff_genus_diff","diff_family_same","diff_family_diff")
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def measure(p):
    n=len(p);N=n*(n-1)//2;assert n>=2 and p.plant.is_unique
    def pairs(cols):
        a=p.groupby(cols).size().to_numpy();return int((a*(a-1)//2).sum())
    def H(cols):
        a=p.groupby(cols).size().to_numpy()/n;return float(-a@np.log(a))
    F=pairs("family");G=pairs(["family","genus"]);T=pairs("state")
    FT=pairs(["family","state"]);GT=pairs(["family","genus","state"])
    parts=np.array([GT,G-GT,FT-GT,F-G-FT+GT,T-FT,N-F-T+FT],float)/N
    assert np.isclose(parts.sum(),1) and np.all(parts>=0)
    return dict(nplants=n,ngenera=p[["family","genus"]].drop_duplicates().shape[0],
        genus_pair_mass=G/N,genus_resolved_mass=(G-GT)/N,genus_cond_split=(G-GT)/G if G else None,
        family_pair_mass=F/N,family_resolved_mass=(F-FT)/N,family_cond_split=(F-FT)/F if F else None,
        H_T=H("state"),H_T_given_G=max(0.,H(["family","genus","state"])-H(["family","genus"])),
        H_T_given_F=max(0.,H(["family","state"])-H("family")),
        **{"pool_"+k:float(v) for k,v in zip(CATS,parts)})
def graph(tr,te,D):
    pp=sorted(te.plant.unique());pi=np.array([D.ix[s] for s in pp]);tr=tr[~tr.plant.isin(pp)]
    h=tr.groupby("bee").pid.agg(set).to_dict();tf=tr.groupby("bee").bee_family.agg(set).to_dict()
    ro=te.groupby("bee").pid.agg(set).to_dict();fam=te.groupby("bee").bee_family.agg(set).to_dict()
    bees=sorted(b for b in ro if len(fam[b])==1 and fam[b]==tf.get(b) and D.ok(h.get(b,set())))
    if len(bees)<5:return None
    sc={b:D.score(h[b],pi) for b in bees};ix={v:i for i,v in enumerate(pi)}
    f,g,t=D.f[pi],D.g[pi],D.t[pi];vs=[];ws=[];cs=[];taxa=set()
    for b,c in itertools.combinations(bees,2):
        if fam[b]!=fam[c]:continue
        a=ro[b]-ro[c];z=ro[c]-ro[b]
        if not a or not z:continue
        i=np.array([ix[x] for x in sorted(a)]);j=np.array([ix[x] for x in sorted(z)])
        d=sc[b]-sc[c];v=(d[:,i,None]-d[:,None,j]).reshape(2,-1)
        vs.append(v);ws.append(np.full(v.shape[1],1/v.shape[1]));taxa.update((b,c))
        cs.append((np.where(g[i,None]==g[None,j],0,np.where(f[i,None]==f[None,j],2,4))+(t[i,None]!=t[None,j])).ravel())
    if len(vs)<5 or len(taxa)<5:return None
    v=np.concatenate(vs,axis=1);w=np.concatenate(ws)/len(vs);c=np.concatenate(cs);x,y=metrics(v[0]),metrics(v[1]);gain=x[:,2]-y[:,2]
    assert abs(w.sum()-1)<1e-10
    assert np.max(abs(v[0,c<2]),initial=0)<1e-10
    assert np.max(abs((v[1]-v[0])[np.isin(c,[0,2])]),initial=0)<1e-10
    out={"bee_pairs":len(vs),"swaps":len(w),"acc_taxon":float(w@x[:,0]),"acc_taxon_trait":float(w@y[:,0]),
        "loss_taxon":float(w@x[:,1]),"loss_taxon_trait":float(w@y[:,1]),"always_cap_gain":float(w@gain),
        "trait_margin_nonzero":float(w@(abs(v[1]-v[0])>EPS)),"direction_changed":float(w@(abs(x[:,0]-y[:,0])>EPS))}
    for j,k in enumerate(CATS):
        out["mass_"+k]=float(w@(c==j));out["gain_"+k]=float((w*(c==j))@gain)
    assert abs(out["always_cap_gain"]-sum(out["gain_"+k] for k in CATS))<1e-12
    return out
def clean(x):
    return float(x) if np.isfinite(x) else None
def means(d,cols,source=True):
    if d.empty:return {}
    return {k:clean(v) for k,v in (d.groupby("source")[cols].mean() if source else d[cols]).mean().items()}
def corr(x,y):
    ok=x.notna()&y.notna();a=x[ok];b=y[ok]
    return float(spearmanr(a,b).statistic) if len(a)>=5 and a.nunique()>1 and b.nunique()>1 else None
def recorded(e,t,parent,outdir):
    assert digest(parent)==PARENT
    with zipfile.ZipFile(parent) as z:old=pd.read_csv(z.open("stage139_graphs.csv"))
    assert len(old)==168 and not old.duplicated(["panel","source","region"]).any()
    allp=[];allg=[];ans={}
    for panel in PANELS:
        m=t[t.panel.eq(panel)].copy();m["genus"]=m.plant.str.split().str[0];D=Design(m.set_index("plant"))
        q=e[e.direct&e.source.ne("")&e.plant.isin(m.plant)][["source","region","plant","bee","bee_family"]].drop_duplicates()
        q["pid"]=q.plant.map(D.ix);rows=[]
        for (s,r),g in q.groupby(["source","region"],sort=True):
            if g.plant.nunique()<5 or g.bee.nunique()<5:continue
            rows.append(dict(panel=panel,source=s,region=r,nbees=g.bee.nunique(),**measure(m[m.plant.isin(g.plant)])))
        p=pd.DataFrame(rows);o=old[old.panel.eq(panel)];gs=[]
        for x in o.itertuples():
            te=q[q.source.eq(x.source)&q.region.eq(x.region)]
            tr=q[q.source.ne(x.source)&q.region.ne(x.region)]
            a=graph(tr,te,D);assert a is not None
            for k in ("bee_pairs","swaps","acc_taxon","acc_taxon_trait","loss_taxon","loss_taxon_trait","always_cap_gain"):
                assert abs(a[k]-getattr(x,k))<1e-10,(panel,k)
            gs.append(dict(panel=panel,source=x.source,region=x.region,**a))
        g=pd.DataFrame(gs).merge(p,on=["panel","source","region"],validate="1:1")
        assert len(g)==len(o)
        b=p[(p.nplants>=20)&(p.ngenera>=5)]
        pc=[k for k in p if k not in ("panel","source","region")]
        gc=[k for k in g if k not in ("panel","source","region")]
        z=means(g,gc)
        a={"broad_source_regions":len(b),"broad_regions":int(b.region.nunique()),"broad_sources":int(b.source.nunique()),
           "broad_equal_source_means":means(b,pc),"replayed_graphs":len(g),"graph_sources":int(g.source.nunique()),
           "replayed_equal_source_means":z,
           "conditional_cap_gain_by_class":{k:z["gain_"+k]/z["mass_"+k] if z["mass_"+k]>EPS else None for k in CATS},
           "within_source_H_trait_given_genus_vs_gain":{s:{"graphs":len(v),"spearman":corr(v.H_T_given_G,v.always_cap_gain)} for s,v in g.groupby("source") if len(v)>=5}}
        ans[panel]=a;allp.extend(rows);allg.extend(g.to_dict("records"))
        print("STAGE140_RECORDED",panel,json.dumps(a,allow_nan=False),flush=True)
    assert sum(x["replayed_graphs"] for x in ans.values())==168
    pd.DataFrame(allp).to_csv(outdir/"stage140_recorded_pools.csv",index=False)
    pd.DataFrame(allg).to_csv(outdir/"stage140_swap_decomposition.csv",index=False)
    return ans
def native(e,t,wcvp,parent,outdir):
    assert digest(wcvp)==WCVP_SHA and digest(parent)==NATIVE_PARENT
    sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    ns,audit=wcvp_regions(wcvp,set(t.plant))
    with zipfile.ZipFile(parent) as z:old=pd.read_csv(z.open("stage131_native_R20.csv"))
    rows=[];ans={}
    for panel in PANELS:
        m=t[t.panel.eq(panel)].copy();m["genus"]=m.plant.str.split().str[0]
        names=set(m.plant);q=e[e.direct&e.source.ne("")&e.plant.isin(names)][["region","plant"]].drop_duplicates()
        by={r:set(g.plant) for r,g in q.groupby("region")}
        n=q.groupby("plant").region.nunique();multi=set(n[n>=2].index)
        single=set(n[n==1].index)
        rr=[]
        for reg,pool in sorted(ns.items()):
            p=pool&names
            if len(p)<20:continue
            v=measure(m[m.plant.isin(p)])
            # Same region-excluded known-host definition as Stage132.
            ext=p&(multi|(single-by.get(reg,set())))
            row={"panel":panel,"region":reg,**{"native_"+k:x for k,x in v.items()}}
            if len(ext)>=20:
                row.update({"candidate_"+k:x for k,x in measure(m[m.plant.isin(ext)]).items()})
            rr.append(row)
        f=pd.DataFrame(rr)
        p0=old[old.panel.eq(panel)][["region","n_native"]]
        check=f.merge(p0,on="region",validate="1:1")
        assert len(check)==len(f)==len(p0) and (check.native_nplants==check.n_native).all()
        matched=f[f.candidate_nplants.notna()]
        a={"native_regions":len(f),"candidate_regions":len(matched),
           "native_all_means":means(f,[k for k in f if k.startswith("native_")],False),
           "matched_means":means(matched,[k for k in f if k.startswith(("native_","candidate_"))],False),
           "native_genus_resolved_mass_q10_q50_q90":np.quantile(f.native_genus_resolved_mass,[.1,.5,.9]).tolist(),
           "native_conditional_genus_split_nonmissing":int(f.native_genus_cond_split.notna().sum())}
        ans[panel]=a;rows.extend(rr)
        print("STAGE140_NATIVE",panel,json.dumps(a,allow_nan=False),flush=True)
    pd.DataFrame(rows).to_csv(outdir/"stage140_native_and_candidate_pools.csv",index=False)
    return {"panels":ans,"native_source_audit":audit}
def self_test():
    d=pd.DataFrame({"plant":["a one","a two","b one","c one"],"genus":["a","a","b","c"],"family":["f","f","f","h"],"state":[0,1,1,0]})
    z=measure(d);assert abs(z["genus_resolved_mass"]-1/6)<1e-12 and z["genus_cond_split"]==1
    assert abs(sum(z["pool_"+k] for k in CATS)-1)<1e-12
    print("STAGE140_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--archive",type=Path,required=True);p.add_argument("--parent",type=Path,required=True)
    p.add_argument("--outdir",type=Path,required=True);p.add_argument("--wcvp",type=Path);p.add_argument("--mode",choices=["recorded","native"],default="recorded")
    a=p.parse_args();self_test();e,t=load(a.archive);a.outdir.mkdir(parents=True,exist_ok=True)
    r=recorded(e,t,a.parent,a.outdir) if a.mode=="recorded" else native(e,t,a.wcvp,a.parent,a.outdir)
    (a.outdir/("stage140_"+a.mode+".json")).write_text(json.dumps({"results":r,"mode":a.mode,
        "documented_trait_partition_not_sensory_categories":True,"uniform_species_pair_not_actual_encounter_frequency":True,
        "classification_not_physical_information_order":True,"post_result_descriptive":True,
        "no_causal_or_actual_pollinator_cost_claim":True},indent=2,allow_nan=False)+"\n")
