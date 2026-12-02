#!/usr/bin/env python3
"""Shared-graph reciprocal alignment on common ordinal trait resolution.
Post-result sensitivity: same Stage101 graph, sites, exclusive rosters,
and weights. No measured cognitive function or causal directional selection.
"""
import argparse,collections,itertools,json,tempfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
from scipy.stats import rankdata
from external_bidirectional_morphology_bridge import (
    load_traits,corrected_traits,scope,components,prepare_network,BASE,SOURCES,PLANT,download,
    name,tube_traits,build_sites,side_index,prepare_quartets,pair_weights,SIDES,MIN_QUARTETS
)
SEED=20261202
REPS=999
EPS=1e-12
def collect(q,tube,itd,family):
    sites=build_sites(q)
    pn=set(q.plant_name);bn=set(q.name)
    indexes=[side_index({s:itd[s] for s in bn},{s:family[s] for s in bn}),
             side_index({s:tube[s] for s in pn},{s:"source_plant_genus" for s in pn})]
    rec=[]
    for (study,year),ss in sites.items():
        for a,b in itertools.combinations(sorted(ss),2):
            rr=[prepare_quartets(ss[a][i],ss[b][i],indexes[i]) for i in range(2)]
            if min(map(len,rr))>=MIN_QUARTETS:
                rec.append({"study":study,"year":year,"quartets":rr})
    return rec,indexes
def packed(rec,side,idx):
    """Sparse rows are the two signed empirical-distribution contrasts."""
    w=pair_weights(rec)
    n=sum(len(z["quartets"][side]) for z in rec);ns=len(idx["T"])
    A=sparse.lil_matrix((n,ns),dtype=float);B=A.copy()
    weights=[];pair=[];focal=set();active=set();i=0;original=[]
    for j,(z,ww) in enumerate(zip(rec,w)):
        rr=z["quartets"][side]
        for x,y,(a,b,c,d),g,C,info in rr:
            focal.update([x,y])
            for m,v,u in ((A,a,b),(B,c,d)):
                for p in v:m[i,int(p)]+=1/len(v)
                for p in u:m[i,int(p)]-=1/len(u)
                active.update(map(int,v));active.update(map(int,u))
            weights.append(ww/len(rr));pair.append(j);original.append(C);i+=1
    A=A.tocsr();B=B.tocsr();weights=np.array(weights)
    assert np.isclose(weights.sum(),1) and np.max(np.abs(A.sum(axis=1)))<1e-10 and np.max(np.abs(B.sum(axis=1)))<1e-10
    return dict(A=A,B=B,w=weights,pair=np.array(pair),focal=focal,active=active,original=float(weights@original))
def scores(a,labels,k):
    # Equal-width ordinal trait bins in both directions. CDF differences
    # over the same k-1 intervals; multiplying by bin spacing cancels.
    Z=(labels[:,None]<=np.arange(k-1)[None,:]).astype(float)
    x=a["A"]@Z;y=a["B"]@Z
    h1=np.einsum("ij,ij->i",x,x);h2=np.einsum("ij,ij->i",y,y)
    info=(h1>EPS)&(h2>EPS)
    g=np.einsum("ij,ij->i",x,y)
    C=np.divide(g,np.sqrt(h1*h2),out=np.zeros(len(g)),where=info)
    C=np.clip(C,-1.,1.)
    return C,info
def rank_bins(T,k):
    # Preserve ties, independent of network outcomes.
    rank=(rankdata(T,method="average")-.5)/len(T)
    return np.minimum((rank*k).astype(int),k-1)
def gate(rec,packs,mp):
    return (len(rec)>=30 and len({mp[z["study"]] for z in rec})>=10
            and all(len(a["focal"])>=50 and len({s.split()[0] for s in a["focal"]})>=20 for a in packs))
def movable_groups(idx,bins,active):
    mov=[g for g in idx["groups"] if len(set(bins[g]))>1 and any(int(i) in active for i in g)]
    return mov,sum(sum(int(i) in active for i in g) for g in mov)
def summarize(rec,indexes,mp,k,draw=True):
    if not rec:return {"status":"insufficient_common_support","site_pairs":0}
    packs=[packed(rec,i,indexes[i]) for i in range(2)]
    ok=gate(rec,packs,mp);B=[rank_bins(idx["T"],k) for idx in indexes]
    wg=pair_weights(rec);siteC=[];out={"site_pairs":len(rec),"source_components":len({mp[z["study"]] for z in rec}),"support_gate":bool(ok),"bins":k,"directions":{}}
    moves=[]
    for side,(a,idx,b) in enumerate(zip(packs,indexes,B)):
        C,I=scores(a,b,k);n=len(rec)
        pairC=np.bincount(a["pair"],weights=a["w"]*C,minlength=n)/wg
        assert np.isclose(wg@pairC,a["w"]@C,atol=1e-10)
        siteC.append(pairC)
        mov,nmov=movable_groups(idx,b,a["active"]);moves.append(mov)
        out["directions"][SIDES[side]]={"quartets":len(C),"focal_species":len(a["focal"]),"focal_genera":len({s.split()[0] for s in a["focal"]}),
             "original_continuous_C":a["original"],"ordinal_C":float(a["w"]@C),"ordinal_informative_fraction":float(a["w"]@I),
             "conditional_informative_only_C":float((a["w"]@C)/(a["w"]@I)) if a["w"]@I>EPS else None,
             "active_partner_species":len(a["active"]),"movable_partner_species":int(nmov),"movable_partner_genera":len(mov),
             "source_trait_bin_counts":np.bincount(b,minlength=k).tolist()}
    siteC=np.array(siteC).T;obs=wg@siteC
    out["difference_C_plant_focal_minus_bee_focal"]=float(obs[0]-obs[1])
    cg=sorted({mp[z["study"]] for z in rec});g=np.array([mp[z["study"]] for z in rec])
    if len(cg)>=2:
        comp=np.array([wg[g==v].sum() for v in cg]);val=np.array([wg[g==v]@siteC[g==v] for v in cg])
        rng=np.random.default_rng(SEED+7);w=rng.multinomial(len(cg),np.repeat(1/len(cg),len(cg)),size=9999)
        x=(w@val)/(w@comp)[:,None];dif=x[:,0]-x[:,1]
        loo=(val.sum(0)-val)/(comp.sum()-comp)[:,None]
        out.update(fixed_component_resampling_difference_95=np.quantile(dif,[.025,.975]).tolist(),leave_component_difference_range=[float((loo[:,0]-loo[:,1]).min()),float((loo[:,0]-loo[:,1]).max())])
    eligible=ok and all(z["movable_partner_species"]>=30 and z["movable_partner_genera"]>=10 for z in out["directions"].values())
    out["lineage_null_status"]="insufficient_support" if not eligible else ("estimated_exploratory" if draw else "descriptive_no_permutation")
    if eligible and draw:
        rng=np.random.default_rng(SEED);sim=np.empty((REPS,2))
        for j in range(REPS):
            for i,(a,b,mov) in enumerate(zip(packs,B,moves)):
                p=b.copy()
                for g0 in mov:p[g0]=rng.permutation(p[g0])
                C,_=scores(a,p,k);sim[j,i]=a["w"]@C
        sim=np.column_stack((sim,sim[:,0]-sim[:,1]))
        z=np.r_[obs,obs[0]-obs[1]]
        result={}
        for i,key in enumerate((*SIDES,"difference")):
            center=float(sim[:,i].mean())
            result[key]={"observed":float(z[i]),"null_mean":center,"observed_minus_null_mean":float(z[i]-center),"null_q025_q975":np.quantile(sim[:,i],[.025,.975]).tolist(),
                         "upper_tail_fraction":float((1+np.sum(sim[:,i]>=z[i]-EPS))/(REPS+1)),
                         "centered_two_sided_tail_fraction":float((1+np.sum(abs(sim[:,i]-center)>=abs(z[i]-center)-EPS))/(REPS+1))}
        out["coherent_within_partner_genus_null"]=result
    return out
def self_test():
    a={"A":sparse.csr_matrix([[1.,-1.,0.,0.]]),"B":sparse.csr_matrix([[0.,0.,1.,-1.]])}
    z,i=scores(a,np.array([0,3,0,3]),4);assert np.isclose(z[0],1.) and i[0]
    z,i=scores(a,np.array([0,3,3,0]),4);assert np.isclose(z[0],-1.) and i[0]
    z,i=scores(a,np.array([0,0,0,3]),4);assert z[0]==0 and not i[0]
    assert len(set(rank_bins(np.array([1.,1.,2.,3.]),4)[:2]))==1
    idx={"T":np.array([0.,2.,1.,3.]),"groups":[np.array([0,1]),np.array([2,3])]}
    rec=[{"study":"s","year":1,"quartets":[[("a one","b one",tuple(np.array([i]) for i in range(4)),1.,.5,True)]]}]
    p=packed(rec,0,idx)
    assert np.isclose(p["original"],.5) and np.isclose(p["w"].sum(),1.)
    print("FD_BIDIRECTIONAL_COMMON_RANK_NULL_SELF_TEST_PASS",flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path);p.add_argument("--self-test",action="store_true");a=p.parse_args();self_test()
    if a.self_test:return
    if a.out is None:p.error("--out required")
    tax,m,_,pins=load_traits();itd,sel=corrected_traits(m,"bee")
    with tempfile.TemporaryDirectory() as tmp:
        w=Path(tmp);tube,audit=tube_traits(w)
        npins={f:download(BASE+f,w/f,sha,5_000_000,blob) for f,(sha,blob) in SOURCES.items()}
        raw=pd.read_csv(w/"Interaction_data.csv.gz",dtype=str,encoding_errors="replace",low_memory=False)
        md=pd.read_csv(w/"Metadata.csv",dtype=str)
    assert len(raw)==623476
    keys,_=scope(md);mp,_=components(md)
    val,_=prepare_network(raw,md,eligible_study_year=keys)
    fam=tax.set_index("name").family.to_dict()
    q=val[val.group.eq("bee")&val.name.isin(itd)&val.name.map(fam).eq(val.family)].copy()
    assert len(q)==438950 and q.name.nunique()==501
    q["plant_name"]=q[PLANT].map(name)
    bad=set(q.groupby("plant_name")[PLANT].nunique().loc[lambda x:x>1].index)
    q=q[q.plant_name.isin(tube)&~q.plant_name.isin(bad)].copy()
    assert (len(q),q.plant_name.nunique(),q.name.nunique())==(392462,225,356)
    rec,idx=collect(q,tube,itd,fam);assert len(rec)==555
    primary=summarize(rec,idx,mp,4)
    for i,expected,n in [(0,.22114049991980694,3565),(1,.00452829641587184,8620)]:
        z=primary["directions"][SIDES[i]]
        assert z["quartets"]==n and abs(z["original_continuous_C"]-expected)<1e-10
    strict=[]
    for z in rec:
        r=[[a for a in side if min(map(len,a[2]))>=2] for side in z["quartets"]]
        if min(map(len,r))>=MIN_QUARTETS:strict.append({**z,"quartets":r})
    out={"original_bridge_replayed":True,"source_pins":pins,"network_pins":npins,"tube_source":audit,
         "primary_quartile_resolution":primary,"octile_resolution_sensitivity":summarize(rec,idx,mp,8),
         "quartile_min2_each_exclusive_roster_sensitivity":summarize(strict,idx,mp,4,False),
         "reps":REPS,"lineage_null_preserves_species_rosters_and_all_degrees":True,
         "zero_separation_neutral_not_measured_absolute_similarity":True,
         "same_source_post_result_exploration_not_confirmation":True,
         "no_plant_pollinator_evolutionary_direction_or_cognitive_cost_claim":True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FD_BIDIRECTIONAL_COMMON_RANK_NULL",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
