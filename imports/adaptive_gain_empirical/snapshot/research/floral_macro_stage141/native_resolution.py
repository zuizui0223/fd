#!/usr/bin/env python3
"""Exact within-genus pair-resolution references on documented native floras.
Candidate pools are observed elsewhere, not true local floral availability.
A shared plant cohort makes hue/tube comparison less carrier-dependent, not
equal sensory encodings. Global coherent label nulls are conditional models.
"""
import argparse,collections,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"floral_macro_stage140"))
from complementarity import load,measure,WCVP_SHA
sys.path.insert(0,str(ROOT/"floral_macro_stage87"))
from global_native_floral_signal_tdwg3 import wcvp_regions
PARENT="bfeed1ae5f97e4731eb77e88150777d686ec7b0fb515e5d4bcb6e8d7780ff9c9"
SEED=20261203;REPS=999;EPS=1e-12
PANELS=("NHM_hue","NHM_tube","author_shape","author_symmetry")
CUTS=(1,5,20,50)

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def pair_prob(b,keep,i,j):
    # Uniform sample with observed number from each native stratum.
    n=np.bincount(b);k=np.bincount(b,weights=keep,minlength=len(n))
    s=b[i];t=b[j]
    f=np.divide(k,n,out=np.zeros_like(k),where=n>0)
    prob=f[s]*f[t]
    same=s==t
    v=s[same]
    assert np.all(n[v]>=2)
    prob[same]=k[v]*(k[v]-1)/(n[v]*(n[v]-1))
    return prob
def group_arrays(g):
    d=collections.defaultdict(list)
    for i,k in enumerate(g):d[k].append(i)
    return {k:np.array(v,int) for k,v in d.items()}

def region_pack(n,c,state,genera,rbin):
    n=np.asarray(sorted(n),int);c=set(c);assert c<=set(n)
    L=state.shape[1];nd=len(n)*(len(n)-1)//2;cd=len(c)*(len(c)-1)//2
    dn=np.zeros(L);dc=np.zeros(L);dg=np.zeros(L);dr=np.zeros(L)
    gn=gc=0;ii=[];jj=[];ww=[];mov=0
    for _,loc in group_arrays(genera[n]).items():
        v=n[loc];ng=len(v)
        if ng<2:continue
        i,j=np.triu_indices(ng,1);a=v[i];b=v[j]
        h=state[a]!=state[b];gn+=len(i);dn+=h.sum(0)
        keep=np.array([x in c for x in v]);kg=int(keep.sum())
        if kg<2:continue
        choose=kg*(kg-1)//2;gc+=choose
        obs=(keep[i]&keep[j]).astype(float)
        pg=choose/len(i)
        pr=pair_prob(rbin[v],keep,i,j)
        assert abs(pr.sum()-choose)<1e-8 and obs.sum()==choose
        dc+=obs@h;dg+=pg*h.sum(0);dr+=pr@h
        # Number of candidate taxa in locally variable, non-full strata;
        # report as support, not independent observations.
        for q in np.unique(rbin[v]):
            x=v[rbin[v]==q];kx=sum(int(y in c) for y in x)
            if 0<kx<len(x) and np.unique(state[x],axis=0).shape[0]>1:mov+=kx
        w=obs-pr;ok=abs(w)>EPS
        ii.append(a[ok]);jj.append(b[ok]);ww.append(w[ok])
    assert gn<=nd and gc<=cd and gc<=gn
    # P(same genus,different state)=P(same genus) * conditional difference.
    sn=dn/gn if gn else np.zeros(L)
    sc=dc/gc if gc else np.zeros(L)
    sg=dg/gc if gc else np.zeros(L)
    sr=dr/gc if gc else np.zeros(L)
    an=gn/nd;ac=gc/cd;total=dc/cd-dn/nd
    parts=np.stack([(ac-an)*sn,ac*(sg-sn),ac*(sr-sg),ac*(sc-sr)])
    assert np.allclose(parts.sum(0),total,rtol=0,atol=1e-12)
    out={"n_native":len(n),"n_candidate":len(c),"native_congeneric_pairs":gn,
        "candidate_congeneric_pairs":gc,"local_movable_candidate_species":mov}
    def cat(a):
        return a.tolist() if gc else [None]*L
    out.update(native_pair_mass=an,candidate_pair_mass=ac,
        native_opportunity=(dn/nd).tolist(),candidate_opportunity=(dc/cd).tolist(),
        total_opportunity_gap=total.tolist(),
        pair_concentration_component=parts[0].tolist(),genus_count_component=parts[1].tolist(),
        genus_range_component=parts[2].tolist(),within_genus_range_component=parts[3].tolist(),
        native_conditional=sn.tolist() if gn else [None]*L,
        candidate_conditional=cat(sc),genus_matched_conditional=cat(sg),range_matched_conditional=cat(sr),
        conditional_residual=cat(sc-sr))
    if gc and ii:
        coef=(np.concatenate(ii),np.concatenate(jj),np.concatenate(ww)/gc)
    else:coef=(np.empty(0,int),np.empty(0,int),np.empty(0,float))
    return out,coef

def coherent_null(packs,state,genus,rbin,obs,regions):
    L=state.shape[1];N=len(state)
    if not packs:return {"status":"no_support"}
    i,j,w=(np.concatenate([v[k] for v in packs]) for k in range(3))
    if not len(w):return {"status":"no_movable_membership_pairs","regions":regions}
    z=i.astype(np.int64)*N+j
    u,iv=np.unique(z,return_inverse=True)
    w=np.bincount(iv,weights=w,minlength=len(u))/regions
    i=u//N;j=u%N;ok=abs(w)>EPS
    i,j,w=i[ok],j[ok],w[ok]
    assert np.allclose(np.sum(w[:,None]*(state[i]!=state[j]),axis=0),obs,rtol=0,atol=1e-10)
    active=set(i)|set(j)
    groups=group_arrays(list(zip(genus,rbin)))
    move=[g for g in groups.values() if active.intersection(g) and np.unique(state[g],axis=0).shape[0]>1]
    movable=set().union(*(set(x) for x in move)) if move else set()
    info={"status":"insufficient_movable_support","regions":regions,
        "active_pair_coefficients":len(w),"active_species":len(active),
        "movable_strata":len(move),"movable_species":len(movable),
        "active_movable_species":len(active&movable),
        "observed":obs.tolist(),"joint_trait_labels_permuted_together":True}
    if regions<30 or len(move)<10 or len(active&movable)<30:return info
    rng=np.random.default_rng(SEED);sim=np.empty((REPS,L))
    for k in range(REPS):
        p=np.arange(N)
        for g in move:p[g]=rng.permutation(g)
        sim[k]=np.sum(w[:,None]*(state[p[i]]!=state[p[j]]),axis=0)
    def stats(a,v):
        mu=a.mean(0)
        return {"observed":np.asarray(v).tolist(),"mean":mu.tolist(),"q025_q975":np.quantile(a,[.025,.975],axis=0).tolist(),
            "centered_two_sided_tail":((1+(abs(a-mu)>=abs(v-mu)-EPS).sum(0))/(REPS+1)).tolist(),
            "lower_tail":((1+(a<=v+EPS).sum(0))/(REPS+1)).tolist()}
    info.update(status="estimated_descriptive",draws=REPS,results=stats(sim,obs))
    if L==2:info["paired_first_minus_second"]=stats(sim[:,0]-sim[:,1],obs[0]-obs[1])
    return info

def summary(rows,traits):
    d=pd.DataFrame(rows)
    if d.empty:return {"regions":0}
    result={"regions":len(d),"conditional_regions":int((d.candidate_congeneric_pairs>0).sum()),
        "median_native_species":float(d.n_native.median()),"median_candidate_species":float(d.n_candidate.median()),
        "median_candidate_congeneric_pairs":float(d.candidate_congeneric_pairs.median()),
        "median_local_movable_candidate_species":float(d.local_movable_candidate_species.median()),
        "traits":{}}
    fields=("native_opportunity","candidate_opportunity","total_opportunity_gap",
        "pair_concentration_component","genus_count_component","genus_range_component","within_genus_range_component",
        "native_conditional","candidate_conditional","genus_matched_conditional","range_matched_conditional","conditional_residual")
    for tr in traits:
        cols=[tr+"_"+v for v in fields]
        x=d[cols].copy();x.columns=fields
        y=x[x.candidate_conditional.notna()]
        vals={k:float(v) if np.isfinite(v) else None for k,v in x.iloc[:,:7].mean().items()}
        vals.update({k:float(v) if np.isfinite(v) else None for k,v in y.iloc[:,7:].mean().items()})
        result["traits"][tr]={"means":vals,"negative_total_regions":int((x.total_opportunity_gap<-EPS).sum()),
            "negative_conditional_residual_regions":int((y.conditional_residual<-EPS).sum()),
            "nonzero_conditional_residual_regions":int((abs(y.conditional_residual)>EPS).sum())}
    if len(traits)==2:
        a=d[traits[0]+"_conditional_residual"]-d[traits[1]+"_conditional_residual"]
        result["paired_residual_difference"]=float(a.mean()) if a.notna().any() else None
    return result

def cohort(e,meta,native,old,traits,label,scope,run_null):
    # meta indexed by unique exact binomial, columns family, state label(s).
    names0=set(meta.index)
    names=sorted(set().union(*(s&names0 for s in native.values())))
    m=meta.loc[names];idx={s:i for i,s in enumerate(names)}
    state=np.column_stack([pd.factorize(m[tr],sort=True)[0] for tr in traits])
    genus=pd.factorize(m.family+"|"+m.index.str.split().str[0],sort=True)[0]
    breadth=collections.Counter(s for v in native.values() for s in v if s in idx)
    rb=np.searchsorted(CUTS,[breadth[s] for s in names],side="left")
    q=e[e.direct&e.source.ne("")&e.plant.isin(names)].copy()
    if scope=="exclude_EuPP_iNaturalist":
        q=q[~q.source.isin(["Lanuza et al. 2025","iNaturalist"])]
    z=q[["region","plant"]].drop_duplicates()
    by={r:set(v.plant) for r,v in z.groupby("region")}
    freq=z.groupby("plant").region.nunique()
    multi=set(freq[freq>=2].index);single=set(freq[freq==1].index)
    rows=[];packs=[]
    old0=old[old.panel.eq(label)&old.candidate_nplants.notna()].set_index("region") if label in PANELS and scope=="all_direct" else None
    for reg,p0 in sorted(native.items()):
        p=p0&names0;c=p&(multi|(single-by.get(reg,set())))
        if len(c)<20:continue
        v,coef=region_pack([idx[x] for x in p],[idx[x] for x in c],state,genus,rb)
        if old0 is not None:
            o=old0.loc[reg]
            assert v["n_native"]==o.native_nplants and v["n_candidate"]==o.candidate_nplants
            assert abs(v["native_opportunity"][0]-o.native_genus_resolved_mass)<1e-12
            assert abs(v["candidate_opportunity"][0]-o.candidate_genus_resolved_mass)<1e-12
        row={"panel":label,"scope":scope,"region":reg}
        for k,a in v.items():
            if isinstance(a,list):
                for tr,value in zip(traits,a):row[tr+"_"+k]=value
            else:row[k]=a
        rows.append(row)
        if v["candidate_congeneric_pairs"]:packs.append(coef)
    if old0 is not None:assert {r["region"] for r in rows}==set(old0.index)
    out=summary(rows,traits)
    if run_null and rows and packs:
        obs=np.array([out["traits"][t]["means"]["conditional_residual"] for t in traits])
        out["coherent_range_genus_null"]=coherent_null(packs,state,genus,rb,obs,len(packs))
    return out,rows

def run(a):
    assert digest(a.parent)==PARENT and digest(a.wcvp)==WCVP_SHA
    with zipfile.ZipFile(a.parent) as z:old=pd.read_csv(z.open("stage140_native_and_candidate_pools.csv"))
    e,t=load(a.archive);native,wa=wcvp_regions(a.wcvp,set(t.plant))
    allm={}
    for panel in PANELS:
        x=t[t.panel.eq(panel)].set_index("plant").copy()
        x[panel]=x.state_label.astype(str);allm[panel]=x[["family",panel]]
    hue,tube=allm["NHM_hue"],allm["NHM_tube"]
    joint=hue.join(tube,how="inner",lsuffix="",rsuffix="_tube")
    assert joint.family.eq(joint.family_tube).all()
    joint=joint.drop(columns="family_tube")
    models=[(p,allm[p],[p]) for p in PANELS]+[("NHM_joint",joint,["NHM_hue","NHM_tube"])]
    results={};rows=[]
    for label,m,traits in models:
        for scope in ("all_direct","exclude_EuPP_iNaturalist"):
            # Primary full roster and predeclared source exclusion; no
            # conditional null on the reduced source sensitivity.
            o,rr=cohort(e,m,native,old,traits,label,scope,scope=="all_direct")
            results[label+"|"+scope]=o;rows.extend(rr)
            print("STAGE141_RESOLUTION",label,scope,json.dumps(o,allow_nan=False),flush=True)
    # Same native trait definition, lexical exclusion not a wind-mode proxy.
    h=hue[~hue.NHM_hue.isin(["green","brown"])]
    o,rr=cohort(e,h,native,old,["NHM_hue"],"hue_no_green_brown","all_direct",False)
    results["hue_no_green_brown|all_direct"]=o;rows.extend(rr)
    print("STAGE141_RESOLUTION","hue_no_green_brown","all_direct",json.dumps(o,allow_nan=False),flush=True)
    a.outdir.mkdir(parents=True,exist_ok=True);pd.DataFrame(rows).to_csv(a.outdir/"stage141_regions.csv",index=False)
    (a.outdir/"stage141_summary.json").write_text(json.dumps({"native_source_audit":wa,"results":results,
        "range_bins":[1,"2-5","6-20","21-50","51+"],"parent_stage140_replay":True,
        "native_range_not_local_availability":True,"same_species_repeated_across_regions":True,
        "coherent_null_requires_conditional_exchangeability":True,"joint_cohort_not_equal_sensory_resolution":True,
        "no_causal_information_use_or_fitness_claim":True},indent=2,sort_keys=True,allow_nan=False)+"\n")

def self_test():
    st=np.array([0,1,0,1,1,2]);b=np.array([0,0,0,1,1,1]);keep=np.array([1,1,0,1,0,0],bool)
    i,j=np.triu_indices(6,1);p=pair_prob(b,keep,i,j)
    exact=[sum(st[x]!=st[y] for x,y in itertools.combinations(a+c,2))
           for a,c in itertools.product(itertools.combinations(range(3),2),itertools.combinations(range(3,6),1))]
    assert abs(p.sum()-3)<EPS and abs(p@(st[i]!=st[j])-np.mean(exact))<EPS
    assert abs(np.mean(exact)-20/9)<EPS
    v,_=region_pack(range(6),np.flatnonzero(keep),st[:,None],np.zeros(6,int),b)
    assert abs(v["range_matched_conditional"][0]-20/27)<EPS
    assert abs(v["candidate_conditional"][0]-2/3)<EPS
    print("STAGE141_SELF_TEST_PASS",flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("archive","parent","wcvp","outdir"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if not a.self_test:run(a)
