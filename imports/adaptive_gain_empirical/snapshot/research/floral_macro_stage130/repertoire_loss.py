#!/usr/bin/env python3
"""Conditional retention of documented floral trait states under virtual plant species loss."""
import argparse,collections,hashlib,itertools,json,random,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA='7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32'
GLOBI_SHA='d4b2ddbf988a02095ebb7ac8da904896c6d8e99e78336215ad56b6a6d60080a0'
SEED=20261202; DRAWS=199; P=.5; MIN_MATCH=30
METRICS=('initial_classes','retained_fraction','retained_classes','all_classes_retained')

def load(path,expected=SHA,expanded=False):
    assert re.fullmatch(r'[0-9a-f]{64}',expected)
    assert hashlib.sha256(path.read_bytes()).hexdigest()==expected
    with zipfile.ZipFile(path) as z:
        if expanded:
            a=json.loads(z.read('stage129_expanded_source_receipt.json'))
            e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
            t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
            assert a['original_GloBI_SHA256']==GLOBI_SHA and a['original_complete_case_artifact_SHA256']==SHA
            assert a['original_source_audit']['source_rows']==981982 and len(e)==a['source_rows_deduplicated']
            assert 'NHM_tube_hue' in a['original_complete_case_edges_replayed']
            assert {'NHM_hue','NHM_tube'}<=set(t.panel)
            if a['source_scope_complete']:
                assert {'author_shape','author_symmetry'}<=set(t.panel)
        else:
            a=json.loads(z.read('stage125_global_portfolio_receipt.json'))
            e=pd.read_csv(z.open('stage125_native_trait_matched_edge_checkpoint.csv.gz'),compression='gzip',keep_default_na=False)
            t=pd.read_csv(z.open('stage125_trait_state_checkpoint.csv'),keep_default_na=False)
            assert a['scope_complete'] and len(e)==45518 and len(t)==5350 and e.direct.sum()==26246
    assert not t.duplicated(['panel','plant']).any()
    return e,t,a

def metrics(c,p=P):
    c=np.asarray(c,int);k=c.sum(axis=-1);j=(c>0).sum(axis=-1);assert np.all(k>0)
    live=1-p**k;keep=np.where(c>0,1-p**c,0.);n=keep.sum(axis=-1)/live
    return np.stack([j,n/j,n,np.prod(np.where(c>0,keep,1.),axis=-1)/live],axis=-1)

def trade(r,rng):
    i,j=rng.sample(range(len(r)),2);a,b=r[i],r[j];s=a&b;x=a-s;y=b-s
    if not x or not y:return False
    v=set(rng.sample(sorted(x|y),len(x)));r[i]=s|v;r[j]=s|((x|y)-v);return v!=x

def margins(r):return tuple(map(len,r)),collections.Counter(p for a in r for p in a)

def graph(rr,states,rng):
    eligible=[i for i,r in enumerate(rr) if len(r)>=3]
    if not eligible:return None
    k=int(states.max())+1
    def measure(r):return metrics(np.array([np.bincount(states[list(r[i])],minlength=k) for i in eligible]))
    obs=measure(rr);r=[set(v) for v in rr];before=margins(r)
    for _ in range(10*len(r)):trade(r,rng)
    a=[];moves=0
    for _ in range(DRAWS):
        for j in range(2*len(r)):moves+=trade(r,rng)
        a.append(measure(r))
    assert margins(r)==before
    a=np.array(a);ref=a.mean(0);m=a[:,:,0]==obs[None,:,0];n=m.sum(0)
    ok=(n>=MIN_MATCH)&(m[:DRAWS//2].sum(0)>=10)&(m[DRAWS//2:].sum(0)>=10)
    same=np.divide((a*m[:,:,None]).sum(0),n[:,None],out=np.zeros_like(obs),where=n[:,None]>0)
    return eligible,obs,ref,ok,same,moves

def summarize(rows):
    if not rows:return {'status':'no_support','source_cells':0}
    d=pd.DataFrame(rows);cols=[a+k for a in ('obs_','null_') for k in METRICS]+['no_partner']
    g=d.groupby(['source','cell'],sort=True)[cols].mean().groupby(level='source').mean()
    cells=len(d[['source','cell']].drop_duplicates());bees=d.bee.nunique();genera=d.bee.str.split().str[0].nunique()
    gate=len(g)>=10 and cells>=30 and bees>=50 and genera>=20
    out={'source_cells':cells,'sources':len(g),'focal_bee_cell_records':len(d),'unique_bees':int(bees),'bee_genera':int(genera),'source_gate':bool(gate),'no_partner_probability':float(g.no_partner.mean()),'status':'estimated_exploratory' if gate else 'insufficient_source_support_descriptive','metrics':{}}
    for k in METRICS:
        a=g['obs_'+k];b=g['null_'+k];delta=a-b;loo=[float(delta.drop(s).mean()) for s in delta.index] if len(delta)>1 else []
        out['metrics'][k]={'observed':float(a.mean()),'reference':float(b.mean()),'difference':float(delta.mean()),'positive_sources':int((delta>1e-12).sum()),'leave_source_range':[min(loo),max(loo)] if loo else None}
    return out

def panel(e,t,scale):
    d=e[e.direct&e.plant.isin(t.plant)&e.source.ne('')].copy();x,y='x'+str(scale),'y'+str(scale)
    d=d.drop_duplicates(['source',x,y,'bee','plant']);states=dict(zip(t.plant,t.state));rng=random.Random(SEED);rows=[];same=[];frozen=0
    for (s,cx,cy),g in d.groupby(['source',x,y],sort=True):
        p=sorted(g.plant.unique());b=g.groupby('bee').plant.agg(set)
        if len(p)<5 or len(b)<5 or (b.map(len)>=2).sum()<5:continue
        ix={v:i for i,v in enumerate(p)};rr=[{ix[v] for v in h} for h in b];ss=np.array([states[v] for v in p],int)
        z=graph(rr,ss,rng)
        if z is None:continue
        el,o,n,ok,sm,moves=z;frozen+=int(moves==0)
        for j,i in enumerate(el):
            r={'source':s,'cell':(int(cx),int(cy)),'bee':b.index[i],'no_partner':P**len(rr[i])}
            for dest,ref in [(rows,n)]+([(same,sm)] if ok[j] else []):
                dest.append({**r,**{'obs_'+k:float(v) for k,v in zip(METRICS,o[j])},**{'null_'+k:float(v) for k,v in zip(METRICS,ref[j])}})
    return {'all_degree_ge3':summarize(rows),'same_initial_breadth':summarize(same),'frozen_cells':frozen,'exclude_EuPP_iNaturalist':summarize([r for r in rows if r['source'] not in ('Lanuza et al. 2025','iNaturalist')])}

def self_test():
    q=metrics([2,1,0]);st=np.array([0,0,1]);r=[]
    for k in itertools.product([0,1],repeat=3):
        if any(k):r.append(len(set(st[np.array(k,bool)])))
    assert np.allclose(q,[2,np.mean(r)/2,np.mean(r),np.mean(np.array(r)==2)])
    assert np.allclose(metrics([3,0]),[1,1,1,1])
    assert metrics([2,2])[3]>metrics([3,1])[3]
    print('STAGE130_LOSS_SELF_TEST_PASS',flush=True)

def run(path,expected=SHA,expanded=False):
    self_test();e,t,a=load(path,expected,expanded);out={}
    names=sorted(t.panel.unique()) if expanded else ('author_morphology','NHM_tube_hue')
    for panelname in names:
        for scale in (500000,1000000):
            key=panelname+'_'+str(scale);out[key]=panel(e,t[t.panel.eq(panelname)],scale);print('STAGE130_LOSS_PANEL',key,json.dumps(out[key],allow_nan=False),flush=True)
    return {'source_sha256':expected,'expanded_single_trait_checkpoint':expanded,'source_scope_complete':a.get('source_scope_complete',a.get('scope_complete')),'p':P,'draws':DRAWS,'same_breadth_min_draws':MIN_MATCH,'results':out,'hypothetical_loss_only':True,'no_actual_replacement_preference_or_fitness_claim':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--sha256',default=SHA);p.add_argument('--expanded',action='store_true');a=p.parse_args();r=run(a.archive,a.sha256,a.expanded);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n')
