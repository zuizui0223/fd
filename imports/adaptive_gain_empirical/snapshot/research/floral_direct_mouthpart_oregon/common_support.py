#!/usr/bin/env python3
"""Outcome-frozen common-support decomposition of direct matching contrast.
Same original capped swaps and source/graph weights; no new fitting or thresholds.
"""
import argparse,collections,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from transfer import (load_plos,load_nhm,sha,CHECK,PARENT,ORE_SHA,WEST,ORE_ALIASES,EPS,
    original_oregon,restrict,bank,direct)

def records(g,scope):
    rows=[];counts=collections.Counter()
    for (s,r),v in g.items():
        X=v['X'];ok=np.ones(len(X),bool) if scope=='all' else v['reverse']&(abs(X[:,0])>EPS)&(abs(X[:,1])>EPS)
        if scope=='opposed_congeneric':ok&=v['congeneric']
        if not ok.any():continue
        counts[s]+=1;w=v['w'][ok];w=w/w.sum()
        a=(X[ok]>EPS)+.5*(abs(X[ok])<=EPS)
        for b,c,p,q,z,t in zip(v['b1'][ok],v['b2'][ok],v['p1'][ok],v['p2'][ok],w,a):
            assert b<c
            rows.append((s,r,b,c,*sorted([p,q]),float(z),float(t[1]-t[0])))
    if not rows:return pd.DataFrame()
    d=pd.DataFrame(rows,columns=['source','region','b','c','p','q','weight','gain'])
    d.weight/=d.source.map(counts)*len(counts)
    d['pg']=d.p.str.split().str[0];d['qg']=d.q.str.split().str[0]
    a=np.sort(d[['pg','qg']].to_numpy(str),axis=1);d['pg']=a[:,0];d['qg']=a[:,1]
    assert abs(d.weight.sum()-1)<1e-10
    return d

def stats(d,keys):
    return d.assign(wg=d.weight*d.gain).groupby(keys,sort=True).agg(mass=('weight','sum'),weighted_gain=('wg','sum'),swaps=('gain','size')).assign(mean=lambda d:d.weighted_gain/d.mass)

def decompose(a,b,keys):
    A=stats(a,keys);B=stats(b,keys);j=A.join(B,how='outer',lsuffix='_g',rsuffix='_o').fillna(0.)
    m=np.minimum(j.mass_g,j.mass_o);shared=(j.mass_g>0)&(j.mass_o>0);mass=float(m.sum())
    G=float(A.weighted_gain.sum());O=float(B.weighted_gain.sum())
    within=float(m@(j.mean_o-j.mean_g));other_o=float((j.mass_o-m)@j.mean_o);other_g=float((j.mass_g-m)@j.mean_g)
    assert abs(O-G-(within+other_o-other_g))<1e-10
    # An unmatched mass term includes both entirely unshared keys and
    # excess weight on shared keys. It is not a causal composition effect.
    return {'global_keys':len(A),'oregon_keys':len(B),'shared_keys':int(shared.sum()),
      'global_swaps_on_shared_keys':int(j.loc[shared,'swaps_g'].sum()),'oregon_swaps_on_shared_keys':int(j.loc[shared,'swaps_o'].sum()),
      'global_weight_on_shared_keys':float(j.loc[shared,'mass_g'].sum()),'oregon_weight_on_shared_keys':float(j.loc[shared,'mass_o'].sum()),
      'overlap_minimum_weight':mass,'global_gain':G,'oregon_gain':O,'total_difference':O-G,
      'common_weight_within_key_component':within,'residual_oregon_mass_component':other_o,
      'residual_global_mass_component':other_g,'residual_weight_component':other_o-other_g,
      'overlap_weighted_global_gain':float(m@j.mean_g/mass) if mass>0 else None,
      'overlap_weighted_oregon_gain':float(m@j.mean_o/mass) if mass>0 else None}

def self_test():
    a=pd.DataFrame({'key':[1,2],'weight':[.6,.4],'gain':[.5,-.5]})
    b=pd.DataFrame({'key':[1,3],'weight':[.2,.8],'gain':[-.5,.5]})
    r=decompose(a,b,['key']);assert np.isclose(r['overlap_minimum_weight'],.2)
    assert np.isclose(r['common_weight_within_key_component'],-.2)
    assert np.isclose(r['total_difference'],.2)
    r=decompose(a,a,['key']);assert np.isclose(r['overlap_minimum_weight'],1) and np.isclose(r['total_difference'],0)

def run(a):
    self_test();b=load_plos(a.car,a.mel);assert sha(a.archive.read_bytes())==CHECK and sha(a.parent.read_bytes())==PARENT
    with zipfile.ZipFile(a.parent) as z:
        names=[x for x in z.namelist() if Path(x).name=='oregon.json'];assert len(names)==1;old=json.loads(z.read(names[0]))
    assert old['source_archive_SHA256']==ORE_SHA and old['direct_semantics']['admitted_rows']==9024
    assert set(old['parent_overlap']['excluded_training_regions'])==WEST
    full=old['parent_overlap']['full_original'];assert full['rows']==981982 and full['metadata_alias_rows']==full['institution_qualified_catalog_match_rows']==0
    with zipfile.ZipFile(a.archive) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False);t=pd.read_csv(z.open('stage129_single_trait_states.csv'))
    p,_=load_nhm(a.nhm);p=t[t.panel.eq('NHM_tube')].merge(p,on='plant',validate='1:1');assert len(p)==10685 and (p.state==p.bin).all();p=p.set_index('plant')
    e=e[e.direct&e.source.ne('')].copy();base=restrict(e,b,p);g0=bank(base,b,p);assert len(base)==4548 and len(g0)==35
    source={};q=original_oregon(source);assert source['direct_semantics']==old['direct_semantics'];q['source']='Oregon Bee Atlas';q['region']=q.unit.map(lambda v:'|'.join(map(str,v)))
    test=restrict(q,b,p);gt=bank(test,b,p);assert len(test)==431 and len(gt)==9
    labels=set(old['parent_overlap']['excluded_source_labels']);risk=e[['source','reference','reference_doi','source_doi']].apply(lambda s:s.str.contains(ORE_ALIASES)).any(axis=1);labels|=set(e.loc[risk,'source'])
    tr=restrict(e[~e.region.isin(WEST)&~e.source.isin(labels)],b,p);gw=bank(tr,b,p);assert len(tr)==4390 and len(gw)==34
    prev=direct(gt);assert abs(prev['opposed_congeneric']['equal_source_means']['tongue_acc']-.2916827977803587)<1e-12
    assert abs(direct(g0)['opposed_congeneric']['equal_source_means']['tongue_acc']-.5326997260638152)<1e-12
    out={}
    for k,g in [('west_excluded_primary',gw),('original_global_descriptive',g0)]:
        out[k]={}
        for scope in ('all','opposed','opposed_congeneric'):
            A=records(g,scope);B=records(gt,scope)
            z={}
            for label,keys in [('receiver_pair',['b','c']),('receiver_pair_plant_genera',['b','c','pg','qg']),('exact_species_quartet',['b','c','p','q'])]:
                z[label]=decompose(A,B,keys)
            out[k][scope]=z
    return {'results':out,'no_refit_or_threshold_change':True,'one_external_provider':True,'overlap_not_causal_composition_or_independent_validation':True,'no_raw_rows_or_species_names_exported':True}
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('archive','nhm','car','mel','parent','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();r=run(a);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
    print('OREGON_COMMON_SUPPORT',json.dumps(r,allow_nan=False),flush=True)
