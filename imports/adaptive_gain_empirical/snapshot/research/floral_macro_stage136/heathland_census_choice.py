"""Heathland contemporaneous observed floral census conditional choice.

Estimand: held-out predictive log loss conditional on a direct recorded visit
to an exact-named, census-observed, trait-covered candidate. Not actual
availability of every species, not realized preference or cognitive behavior.
No outcome selection or threshold search; source-site dependence retained.
"""
import argparse, hashlib, json, sys
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
from sklearn.feature_extraction import DictVectorizer
from source_admission import dryad,csv_table,canon_names,load_parent,exact_family_map,PANELS,FAMILIES
KEY=['site_name','plot','period','date','survey_repeat']
PINS={'Brett_et_al_2026b_plant_pollinator_network_data.csv':'6014e179b770a59cbce9dbe373ed5cdcc46b07af218da3105210dcec47cb677a','Brett_et_al_2026b_flowering_phenology_data.csv':'a55828f1f48273f3ea5d72e651a83257966280d2f6c365c89a16a619fea9b3f9'}
def check(m):
    for k,v in PINS.items():
        if hashlib.sha256(m[k]).hexdigest()!=v:raise ValueError('original member changed '+k)
def table(m,k,col):
    d=csv_table(m[k]);assert set(KEY+[col])<=set(d)
    for a in KEY:d[a]=d[a].str.strip()
    assert set(d.period)=={'pre','during'}
    dt=pd.to_datetime(d.date,format='%d/%m/%Y',errors='raise');assert set(dt.dt.year)=={2022}
    d['date']=dt.dt.strftime('%Y-%m-%d')
    d['plant'],n=canon_names(d,col);d=d[d.period.eq('pre')].copy()
    assert d[KEY].ne('').all().all()
    return d,n
def matched(m,edges):
    check(m);v,nv=table(m,'Brett_et_al_2026b_plant_pollinator_network_data.csv','plant_sp');a,na=table(m,'Brett_et_al_2026b_flowering_phenology_data.csv','species')
    # Exact parent-known bee identity, no family fabricated for unresolved names.
    v['bee'],nb=canon_names(v,'insect_sp');f=v.insect_family.str.strip().str.casefold().replace({'na':'','n/a':''})
    fm=exact_family_map(edges);v['family']=v.bee.map(fm)
    v['count']=pd.to_numeric(v.freq_observed,errors='coerce')
    use=v.insect_order.str.strip().str.casefold().eq('hymenoptera')&v.family.isin(FAMILIES)&(f.eq('')|f.eq(v.family))&v['count'].gt(0)&np.isfinite(v['count'])
    v=v[use&v.plant.notna()].copy()
    a['abundance']=pd.to_numeric(a.freq,errors='coerce');a=a[a.plant.notna()&a.abundance.gt(0)&np.isfinite(a.abundance)]
    av=a.groupby(KEY+['plant'],as_index=False).abundance.sum()
    vi=v.groupby(KEY+['bee','plant'],as_index=False)['count'].sum()
    hit=vi.merge(av,on=KEY+['plant'],how='inner',validate='many_to_one')
    audit={'exact_pre_visit_rows':len(v),'exact_pre_visit_total':float(v['count'].sum()),'positive_flowering_rows':len(a),'census_keys':len(av),'visit_keys':len(vi),'census_matched_visit_keys':len(hit),'census_matched_visit_total':float(hit['count'].sum()),'census_matched_sites':int(hit.site_name.nunique()),'name_collision_counts':{'visit_plant':nv,'visit_bee':nb,'census_plant':na}}
    return av,vi,audit
def contexts(av,vi,trait,within_genus=False):
    assert trait.plant.is_unique
    t=trait.set_index('plant')[['state','family']].to_dict('index')
    av=av[av.plant.isin(t)].copy();vi=vi[vi.plant.isin(t)].copy()
    pools={k:g for k,g in av.groupby(KEY,sort=True)}
    out=[];total=0.;matched=0.;same_genus_vary=0
    for key,g in vi.groupby(KEY+['bee'],sort=True):
        total+=float(g['count'].sum())
        if key[:-1] not in pools:continue
        q=pools[key[:-1]].copy();q['genus']=q.plant.str.split().str[0]
        v=g.set_index('plant')['count'];q['visits']=q.plant.map(v).fillna(0.)
        matched+=float(q.visits.sum())
        slices=list(q.groupby('genus',sort=True)) if within_genus else [('',q)]
        for _,d in slices:
            if len(d)<2 or d.visits.sum()<=0:continue
            states=[str(t[p]['state']) for p in d.plant]
            if len(set(states))<2:continue
            if not within_genus and d.genus.nunique()<2:continue
            if within_genus:same_genus_vary+=1
            bee=key[-1];bg=bee.split()[0]
            feats=[]
            for p,pg,state in zip(d.plant,d.genus,states):
                fam=str(t[p]['family'])
                tax={'plant_genus='+pg:1.,'plant_family='+fam:1.,'receiver_genus:'+bg+'|plant_genus:'+pg:1.,'receiver_genus:'+bg+'|plant_family:'+fam:1.}
                full={**tax,'state='+state:1.,'receiver_genus:'+bg+'|state:'+state:1.}
                feats.append((tax,full))
            out.append({'site':key[0],'bee':bee,'plants':list(d.plant),'states':states,'x':feats,'offset':np.log(d.abundance.to_numpy(float)),'y':d.visits.to_numpy(float)})
    return out,{'trait_covered_visit_total':total,'same_census_trait_matched_visit_total':matched,'within_genus':within_genus,'contexts':len(out),'sites':len(set(z['site'] for z in out)),'bees':len(set(z['bee'] for z in out)),'plant_genera':len({p.split()[0] for z in out for p in z['plants']}),'plants':len({p for z in out for p in z['plants']}),'visits':float(sum(z['y'].sum() for z in out)),'same_genus_vary_contexts':same_genus_vary}
def fit_model(train,mode):
    # Plant taxonomy and receiver-genus by taxonomy are fixed baseline.
    # Trait model differs only by adding cue and receiver-genus × cue.
    v=DictVectorizer(sparse=False);v.fit([row[mode] for z in train for row in z['x']])
    records=[(v.transform([r[mode] for r in z['x']]),z['offset'],z['y']) for z in train]
    den=sum(y.sum() for _,_,y in records)
    def fun(w):
        loss=.005*np.dot(w,w);grad=.01*w
        for x,o,y in records:
            p=o+x@w;l=logsumexp(p);n=y.sum()
            loss+=(n*l-y@p)/den;grad+=x.T@(n*np.exp(p-l)-y)/den
        return loss,grad
    r=minimize(fun,np.zeros(len(v.feature_names_)),jac=True,method='L-BFGS-B',options={'maxiter':500,'ftol':1e-10})
    if not r.success:raise RuntimeError('fixed conditional logit did not converge: '+r.message)
    return v,r.x
def loss(z,model=None,mode=0):
    p=z['offset'].copy()
    if model is not None:
        v,w=model;p+=v.transform([r[mode] for r in z['x']])@w
    return float(z['y'].sum()*logsumexp(p)-z['y']@p)
def evaluate(q,audit):
    # Gates fixed before observing effects; separate source-site task, not
    # relaxation of the existing cross-source/global swap gates.
    gates={'sites':audit['sites']>=10,'contexts':audit['contexts']>=50,'bees':audit['bees']>=5,'plant_genera':audit['plant_genera']>=5,'visits':audit['visits']>=100}
    if not all(gates.values()):return {**audit,'support_gates':gates,'status':'insufficient_support'}
    rows=[]
    for site in sorted({z['site'] for z in q}):
        tr=[z for z in q if z['site']!=site];te=[z for z in q if z['site']==site];assert not set(x['site'] for x in tr)&set(x['site'] for x in te)
        tax=fit_model(tr,0);full=fit_model(tr,1);n=sum(z['y'].sum() for z in te)
        l=[float(sum(loss(z,model,i) for z in te)/n) for model,i in [(None,0),(tax,0),(full,1)]]
        rows.append({'visits':float(n),'availability':l[0],'taxonomy':l[1],'traits':l[2],'trait_increment':l[1]-l[2],'tax_increment':l[0]-l[1]})
    # Equal site summaries, not iid visit inference or independent studies.
    return {**audit,'support_gates':gates,'status':'exploratory_site_holdout','equal_site_means':{k:float(np.mean([r[k] for r in rows])) for k in ('availability','taxonomy','traits','trait_increment','tax_increment')},'positive_trait_sites':int(sum(r['trait_increment']>1e-12 for r in rows)),'site_results_anonymous':rows}
def self_test():
    q=[]
    for s in range(11):
        for i in range(5):
            q.append({'site':str(s),'bee':'bee a','plants':['a a','b b'],'states':['0','1'],'x':[({'same':1},{'same':1,'signal':1}),({'same':1},{'same':1})],'offset':np.zeros(2),'y':np.array([9.,1.])})
    m=fit_model(q,1);assert loss(q[0],m,1)<loss(q[0])
def main():
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();self_test()
    m,rec=dryad('heathland');e,t,_=load_parent(a.archive);av,vi,au=matched(m,e)
    results={}
    for panel in PANELS:
        trait=t[t.panel.eq(panel)]
        results[panel]={}
        for mode in [False,True]:
            q,z=contexts(av,vi,trait,mode);results[panel]['within_genus' if mode else 'all_genera']=evaluate(q,z)
    r={'source_receipt':rec,'match_audit':au,'results':results,'availability_proxy':'positive contemporaneous quadrat inflorescence counts; no complete floral availability assertion','not_animal_preference_or_cognition':True,'holdout':'whole site; not source-disjoint or plant-lineage-disjoint','no_outcome_gate_changes':True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n');print('HEATHLAND_CENSUS_CONDITIONAL',json.dumps(r,sort_keys=True,allow_nan=False),flush=True)
if __name__=='__main__':main()
