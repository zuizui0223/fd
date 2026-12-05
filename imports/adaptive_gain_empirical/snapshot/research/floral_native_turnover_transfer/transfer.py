#!/usr/bin/env python3
"""Matched donor prediction vs native regional taxonomic and floral-state turnover.
One source-labelled observational diagnostic, no actual sensory, availability or
causal claims. Retrospective analysis with fixed cohort and loss.
"""
import argparse,collections,itertools,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
from global_native_floral_signal_tdwg3 import wcvp_regions
SHA="b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7"
PANELS=("NHM_hue","NHM_tube","author_shape","author_symmetry")
BLOCK=["target_source","target_region","bee1","bee2","donor_source"]
DRAW=32;A=5.;EPS=1e-12
EXPECTED={"NHM_hue":(6,6),"NHM_tube":(133,26),"author_shape":(284,41),"author_symmetry":(283,40)}
class Design:
    def __init__(self,t):
        t=t.sort_values("plant");self.ix={s:i for i,s in enumerate(t.plant)}
        self.f,_=pd.factorize(t.family,sort=True);self.g,_=pd.factorize(t.family+"|"+t.plant.str.split().str[0],sort=True)
        self.t=t.state.to_numpy(int);self.F=self.f.max()+1;self.G=self.g.max()+1;self.K=self.t.max()+1
        self.fp=np.bincount(self.f,minlength=self.F).astype(float);self.fp/=self.fp.sum()
        gp=np.bincount(self.g,minlength=self.G).astype(float);par=np.zeros(self.G,int);par[self.g]=self.f;self.gp=gp/np.bincount(par,weights=gp,minlength=self.F)[par]
        self.bt=np.ones((self.F,self.K));np.add.at(self.bt,(self.f,self.t),1);self.bt/=self.bt.sum(1)[:,None]
        self.tp=1.+np.bincount(self.t,minlength=self.K);self.tp/=self.tp.sum()
    def ok(self,h):return len(h)>=5 and len(set(self.g[list(h)]))>=3
    def score(self,h,p):
        f,g,t=self.f[p],self.g[p],self.t[p];ff,gg,tt=self.f[h],self.g[h],self.t[h]
        cf=np.bincount(ff,minlength=self.F);cg=np.bincount(gg,minlength=self.G);ct=np.bincount(tt,minlength=self.K)
        a=np.log((cf[f]+A*self.fp[f])/(len(h)+A))+np.log((cg[g]+A*self.gp[g])/(cf[f]+A))
        ft=np.zeros((self.F,self.K));np.add.at(ft,(ff,tt),1)
        sh=.5*self.bt+.5*((ct+A*self.tp)/(len(h)+A))[None,:]
        c=np.log((ft[f,t]+A*sh[f,t])/(cf[f]+A));trait=np.log((ct[t]+A*self.tp[t])/(len(h)+A))
        return np.stack([a,trait,a+c])
def jac(a,b):return 1-len(a&b)/len(a|b)
def caploss(v):return np.where(abs(v)<=EPS,np.log(2.),np.where(v>0,-np.log(.55),-np.log(.45)))
def evaluate(e,t,p):
    D=Design(t);q=e[e.direct&e.plant.isin(D.ix)&e.source.ne("")][["source","region","bee","plant","bee_family"]].drop_duplicates();q["pid"]=q.plant.map(D.ix)
    units={k:g for k,g in q.groupby(["source","region"],sort=True) if g.plant.nunique()>=5 and g.bee.nunique()>=5}
    hist={k:{b:set(h.pid) for b,h in g.groupby("bee")} for k,g in units.items()};fam={k:g.groupby("bee").bee_family.agg(set).to_dict() for k,g in units.items()}
    plants={k:set(g.pid) for k,g in units.items()};genera={k:set(D.g[list(v)]) for k,v in plants.items()}
    rows=[];rng=np.random.default_rng(20261203)
    for (s,r),te in units.items():
        tk=(s,r);th=hist[tk];tf=fam[tk];ex=plants[tk];bank=collections.defaultdict(list)
        for dk,dh in hist.items():
            ds,dr=dk
            if ds==s or dr==r:continue
            hs={b:dh[b]-ex for b in sorted(set(dh)&set(th)) if len(tf[b])==1 and fam[dk][b]==tf[b]};bs=[b for b in hs if D.ok(hs[b])]
            for b,c in itertools.combinations(bs,2):
                if tf[b]!=tf[c] or not (th[b]-th[c]) or not (th[c]-th[b]):continue
                bank[b,c,ds].append((dk,hs[b],hs[c]))
        for (b,c,ds),donors in sorted(bank.items()):
            if len(donors)<2:continue
            nb=min(len(hb) for _,hb,_ in donors);nc=min(len(hc) for _,_,hc in donors)
            aa=np.array(sorted(th[b]-th[c]));zz=np.array(sorted(th[c]-th[b]));pi=np.r_[aa,zz];cut=len(aa)
            for dk,hb,hc in donors:
                vals=[]
                for _ in range(DRAW):
                    x=np.sort(rng.choice(sorted(hb),size=nb,replace=False));y=np.sort(rng.choice(sorted(hc),size=nc,replace=False));d=D.score(x,pi)-D.score(y,pi)
                    v=d[:,:cut,None]-d[:,None,cut:];vals.append(caploss(v).mean((1,2)))
                v=np.log(2)-np.mean(vals,axis=0)
                rows.append(dict(panel=p,target_source=s,target_region=r,donor_source=ds,donor_region=dk[1],bee1=b,bee2=c,n_train_b=nb,n_train_c=nc,
                    swaps=len(aa)*len(zz),recorded_genus_turnover=jac(genera[tk],genera[dk]),taxon_skill=float(v[0]),trait_skill=float(v[1]),joint_skill=float(v[2]),
                    trait_advantage=float(v[1]-v[0]),joint_advantage=float(v[2]-v[0])))
    return pd.DataFrame(rows)
def distances(a,b,D):
    # Counts are species-weighted regional compositions, not local abundance.
    def tv(x,y):
        cx=np.bincount(D.t[list(x)],minlength=D.K)/len(x);cy=np.bincount(D.t[list(y)],minlength=D.K)/len(y)
        return float(.5*np.abs(cx-cy).sum())
    return {"native_species_jaccard":jac(a,b),"native_genus_jaccard":jac(set(D.g[list(a)]),set(D.g[list(b)])),
            "native_state_TV":tv(a,b),"native_exclusive_state_TV":tv(a-b,b-a) if len(a-b)>=5 and len(b-a)>=5 else np.nan}
def eligible(d,cols):
    d=d.dropna(subset=cols).copy()
    return d.groupby(BLOCK,sort=False,group_keys=False).filter(lambda g:len(g)>=2)
def support(d):
    if d.empty:return {"rows":0,"blocks":0,"support_gate":False}
    b=d[BLOCK].drop_duplicates();bees=set(b.bee1)|set(b.bee2)
    s=int(b.target_source.nunique());g=len(b[["target_source","target_region"]].drop_duplicates());ds=int(b.donor_source.nunique())
    return dict(rows=len(d),blocks=len(b),target_graphs=g,target_sources=s,donor_sources=ds,
        bee_species=len(bees),bee_genera=len({v.split()[0] for v in bees}),
        unique_geographic_pairs=len(d[["target_region","donor_region"]].drop_duplicates()),
        support_gate=bool(s>=10 and g>=30 and len(bees)>=50 and len({v.split()[0] for v in bees})>=20 and ds>=3))
def replay(d,p):
    # Exact preceding donor contrast: one high/low per block, same RNG draws.
    rows=[]
    for k,g in d.groupby(BLOCK,sort=True):
        g=g.sort_values(["recorded_genus_turnover","donor_region"])
        a,b=g.iloc[0],g.iloc[-1]
        if b.recorded_genus_turnover-a.recorded_genus_turnover<=EPS:continue
        rows.append({**dict(zip(BLOCK,k)),"delta":float(b.joint_advantage-a.joint_advantage)})
    z=pd.DataFrame(rows);g=z.groupby(["target_source","target_region"]).delta.mean();s=g.groupby(level=0).mean()
    assert (len(z),len(g))==EXPECTED[p],(p,len(z),len(g))
    # Rounded previous published local contrasts; no outcome selection.
    prev=dict(NHM_hue=-.00810,NHM_tube=-.00968,author_shape=.00585,author_symmetry=.00391)
    assert abs(float(s.mean())-prev[p])<5.1e-6,(p,s.mean(),prev[p])
    return {"blocks":len(z),"target_graphs":len(g),"joint_advantage_high_minus_low":float(s.mean())}
def weights(d):
    # Equal donor rows within block, blocks within target graph, graphs within target source.
    n=d.groupby(BLOCK)["donor_region"].transform("size")
    b=d[BLOCK].drop_duplicates()
    nb=b.groupby(["target_source","target_region"]).size()
    ng=b[["target_source","target_region"]].drop_duplicates().groupby("target_source").size()
    w=np.array([1/(nn*nb.loc[s,r]*ng.loc[s]) for nn,s,r in zip(n,d.target_source,d.target_region)],float)
    return w/w.sum()
def regression(d,cols,outcomes):
    d=eligible(d,cols);res=support(d)
    if d.empty:return res
    def fit(q):
        w=weights(q);center=q[cols+outcomes]-q.groupby(BLOCK)[cols+outcomes].transform("mean")
        x=center[cols].to_numpy(float);y=center[outcomes].to_numpy(float)
        X=x*np.sqrt(w[:,None]);Y=y*np.sqrt(w[:,None])
        rank=np.linalg.matrix_rank(X)
        if rank<len(cols):return None
        co=np.linalg.lstsq(X,Y,rcond=None)[0]*.1
        return {m:{c:float(co[i,j]) for i,c in enumerate(cols)} for j,m in enumerate(outcomes)}
    co=fit(d)
    if co is None:return {**res,"status":"rank_deficient"}
    leave=[fit(d[d.target_source.ne(s)]) for s in sorted(d.target_source.unique()) if d.target_source.nunique()>1]
    leave=[x for x in leave if x is not None]
    cen=d[cols]-d.groupby(BLOCK)[cols].transform("mean");w=weights(d);x=cen.to_numpy(float)
    sd=np.sqrt(np.sum(w[:,None]*x*x,axis=0));corr=(x.T@(w[:,None]*x))/np.outer(sd,sd)
    return {**res,"status":"descriptive","per_0_1_slopes":co,"within_block_predictor_correlation":corr.tolist(),
        "leave_target_source_out_ranges":{m:{c:[min(v[m][c] for v in leave),max(v[m][c] for v in leave)] if leave else None for c in cols} for m in outcomes}}
def main():
    p=argparse.ArgumentParser();p.add_argument("--archive",type=Path,required=True);p.add_argument("--wcvp",type=Path,required=True);p.add_argument("--outdir",type=Path,required=True);a=p.parse_args()
    assert hashlib.sha256(a.archive.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(a.archive) as z:
        e=pd.read_csv(z.open("stage129_expanded_edges.csv.gz"),compression="gzip",keep_default_na=False);t=pd.read_csv(z.open("stage129_single_trait_states.csv"),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and int(e.direct.sum())==56143
    native,au=wcvp_regions(a.wcvp,set(t.plant));assert au["regional_native_taxon_incidence"]==200563
    out={};allrows=[];ys=["taxon_skill","trait_skill","joint_skill","trait_advantage","joint_advantage"]
    for p in PANELS:
        q=t[t.panel.eq(p)];D=Design(q);d=evaluate(e,q,p);rep=replay(d,p)
        pools={r:{D.ix[s] for s in z if s in D.ix} for r,z in native.items()}
        pools={r:z for r,z in pools.items() if len(z)>=20}
        # Keep identical recorded benchmark, no re-selection of receiver pairs.
        cache={}
        for x,y in d[["target_region","donor_region"]].drop_duplicates().itertuples(index=False,name=None):
            if x in pools and y in pools:cache[(x,y)]=distances(pools[x],pools[y],D)
        keys=["native_species_jaccard","native_genus_jaccard","native_state_TV","native_exclusive_state_TV"]
        for k in keys:d[k]=[cache.get((x,y),{}).get(k,np.nan) for x,y in zip(d.target_region,d.donor_region)]
        same=eligible(d,keys[:3])
        specs={"genus_only":["native_genus_jaccard"],"state_only":["native_state_TV"],"joint":["native_genus_jaccard","native_state_TV"]}
        rr={k:regression(same,v,ys) for k,v in specs.items()}
        rr["exclusive_sensitivity"]=regression(d,["native_genus_jaccard","native_exclusive_state_TV"],ys)
        rr["recorded_genus_matched_cohort"]=regression(same,["recorded_genus_turnover"],ys)
        out[p]={"parent_replay":rep,"all_donor_rows":len(d),"common_native":support(same),"models":rr}
        allrows.append(d);print("NATIVE_TURNOVER_TRANSFER",p,json.dumps(out[p],allow_nan=False),flush=True)
    a.outdir.mkdir(parents=True,exist_ok=True)
    (a.outdir/"native_turnover_transfer.json").write_text(json.dumps({"source_audit":au,"results":out,
      "trait_state_frequency_not_abundance_or_actual_function":True,"source_labels_not_independent":True,
      "post_result_descriptive":True,"no_cognitive_claim":True},indent=2,allow_nan=False)+"\n")
    # Export only regional summary, not receiver names or raw observations.
    z=pd.concat(allrows,ignore_index=True)
    z.groupby(["panel","target_source","target_region","donor_source","donor_region"])[keys+ys].mean().reset_index().to_csv(a.outdir/"regional_donor_summary.csv",index=False)
if __name__=="__main__":main()
