#!/usr/bin/env python3
"""Outside-region recorded-host transfer on fixed-margin two-edge swaps.
Predict recorded orientation, not absence, preferences or effective pollination.
"""
import argparse,hashlib,itertools,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
PANELS=('NHM_hue','NHM_tube','author_shape','author_symmetry')
ALPHA=5.
MIN_TRAIN=5
MIN_G=3
MIN_PAIRS=5

def load(p):
    assert hashlib.sha256(p.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(p) as z:
        r=json.loads(z.read('stage129_expanded_source_receipt.json'))
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
        t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
    assert r['source_scope_complete'] and len(e)==126659 and len(t)==30670
    assert not t.duplicated(['panel','plant']).any()
    return e,t

def model(train,plants,meta,bees):
    """Distinct training host species equal-weighted; fixed smoothing.
    Prior frequencies from original admitted plant trait table, without test
    link outcomes; genus identity is nested in family.
    """
    K=int(meta.state.max())+1
    T=meta.loc[plants];fams=sorted(meta.family.unique());genera=sorted(meta.genus.unique())
    fi={s:i for i,s in enumerate(fams)};gi={s:i for i,s in enumerate(genera)}
    F=len(fams);G=len(genera)
    f=T.family.map(fi).to_numpy();g=T.genus.map(gi).to_numpy();state=T.state.to_numpy(int)
    allf=meta.family.map(fi).to_numpy();allg=meta.genus.map(gi).to_numpy();allt=meta.state.to_numpy(int)
    fprior=np.bincount(allf,minlength=F).astype(float);fprior/=fprior.sum()
    gprior=np.bincount(allg,minlength=G).astype(float)
    parent=meta.drop_duplicates('genus').set_index('genus').loc[genera,'family'].map(fi).to_numpy()
    gprior/=np.bincount(parent,weights=gprior,minlength=F)[parent]
    bgt=np.ones((F,K));np.add.at(bgt,(allf,allt),1);bgt/=bgt.sum(1)[:,None]
    prior=np.ones(K)+np.bincount(allt,minlength=K);prior/=prior.sum()
    scores={}
    for b in bees:
        h=train.get(b,set())
        if len(h)<MIN_TRAIN or len({p.split()[0] for p in h})<MIN_G:continue
        a=meta.loc[sorted(h)];ff=a.family.map(fi).to_numpy();gg=a.genus.map(gi).to_numpy();tt=a.state.to_numpy(int)
        cf=np.bincount(ff,minlength=F);cg=np.bincount(gg,minlength=G);ct=np.bincount(tt,minlength=K)
        logf=np.log((cf[f]+ALPHA*fprior[f])/(len(a)+ALPHA))
        logg=np.log((cg[g]+ALPHA*gprior[g])/(cf[f]+ALPHA))
        bt=(ct+ALPHA*prior)/(len(a)+ALPHA)
        ft=np.zeros((F,K));np.add.at(ft,(ff,tt),1)
        shrink=.5*bgt+.5*bt[None,:]
        logt=np.log((ft[f,state]+ALPHA*shrink[f,state])/(cf[f]+ALPHA))
        # Additive predictive scores, not a generative independence claim.
        scores[b]=np.stack([logf,logf+logg,logf+logt,logf+logg+logt],axis=0)
    return scores

def loss(d):return np.logaddexp(0.,-d)

def graph(train,test,meta):
    p=sorted(test.plant.unique());P=set(p)
    if len(p)<5 or test.bee.nunique()<5:return {}
    h=train[~train.plant.isin(P)].groupby('bee').plant.agg(set).to_dict()
    assert all(not (v&P) for v in h.values())
    roster=test.groupby('bee').plant.agg(set).to_dict()
    fam=test.groupby('bee').bee_family.agg(set).to_dict()
    trainfam=train.groupby('bee').bee_family.agg(set).to_dict()
    bees=sorted(b for b in roster if len(fam[b])==1 and fam[b]==trainfam.get(b))
    s=model(h,p,meta,bees);bees=[b for b in bees if b in s]
    if len(bees)<5:return {}
    ix={a:i for i,a in enumerate(p)};f=meta.loc[p,'family'].to_numpy();g=meta.loc[p,'genus'].to_numpy()
    state=meta.loc[p,'state'].to_numpy()
    banks={k:[] for k in ('all_swaps','same_plant_family','same_plant_genus')}
    taxa={k:set() for k in banks};ns={k:0 for k in banks}
    for b,c in itertools.combinations(bees,2):
        if fam[b]!=fam[c]:continue
        a=sorted(roster[b]-roster[c]);z=sorted(roster[c]-roster[b])
        if not a or not z:continue
        i=np.array([ix[v] for v in a]);j=np.array([ix[v] for v in z]);D=s[b]-s[c]
        d=D[:,i,None]-D[:,None,j]
        masks={'all_swaps':np.ones((len(i),len(j)),bool),
               'same_plant_family':(f[i,None]==f[None,j]) & (state[i,None]!=state[None,j]),
               'same_plant_genus':(g[i,None]==g[None,j]) & (state[i,None]!=state[None,j])}
        for k,m in masks.items():
            if not m.any():continue
            v=d[:,m];ns[k]+=int(m.sum());taxa[k].update((b,c))
            if k=='same_plant_genus':assert np.max(np.abs(v[1]))<1e-10
            if k=='same_plant_family':assert np.max(np.abs(v[0]))<1e-10
            banks[k].append(np.r_[loss(v).mean(1),((v>1e-12)+.5*(abs(v)<=1e-12)).mean(1)])
    out={}
    for k,ls in banks.items():
        if len(ls)<MIN_PAIRS or len(taxa[k])<5:continue
        a=np.mean(ls,axis=0)
        out[k]={'bee_pairs':len(ls),'swaps':ns[k],'test_bees':len(taxa[k]),'bee_names':sorted(taxa[k]),
                **{name:float(v) for name,v in zip(('loss_family','loss_taxon','loss_family_trait','loss_taxon_trait','acc_family','acc_taxon','acc_family_trait','acc_taxon_trait'),a)}}
    return out

def run(e,t):
    out=[]
    for panel in PANELS:
        m=t[t.panel.eq(panel)].set_index('plant').copy()
        m['genus']=m.family+'|'+m.index.str.split().str[0]
        q=e[e.direct&e.plant.isin(m.index)&e.source.ne('')][['source','region','bee','plant','bee_family']].drop_duplicates()
        q=q.sort_values(['source','region','bee','plant'])
        for (src,reg),test in q.groupby(['source','region'],sort=True):
            if test.plant.nunique()<5 or test.bee.nunique()<5:continue
            for mode in ('region_only','region_and_source'):
                tr=q[q.region.ne(reg)]
                if mode=='region_and_source':tr=tr[tr.source.ne(src)]
                tr=tr[tr.bee.isin(test.bee.unique())]
                res=graph(tr,test,m)
                for k,a in res.items():out.append({'panel':panel,'mode':mode,'source':src,'region':reg,'swap_scope':k,**a})
        print('STAGE134_PANEL_DONE',panel,len(out),flush=True)
    return out

def summarize(rows):
    if not rows:return {}
    d=pd.DataFrame(rows);ans={}
    for (panel,mode,scope),q in d.groupby(['panel','mode','swap_scope']):
        v=q.copy();v['taxonomy_gain']=np.log(2)-v.loss_taxon
        v['trait_increment']=v.loss_taxon-v.loss_taxon_trait
        v['family_trait_gain']=v.loss_family-v.loss_family_trait
        cols=['loss_family','loss_taxon','loss_family_trait','loss_taxon_trait','acc_family','acc_taxon','acc_family_trait','acc_taxon_trait','taxonomy_gain','trait_increment','family_trait_gain']
        b=v.groupby('source')[cols].mean();taxa=set(x for y in v.bee_names for x in y);genus={x.split()[0] for x in taxa}
        loo=[float(b.drop(s).trait_increment.mean()) for s in b.index if len(b)>1]
        ans['|'.join((panel,mode,scope))]={'graphs':len(v),'sources':len(b),'regions':int(v.region.nunique()),'bees':len(taxa),'bee_genera':len(genus),'bee_pairs':int(v.bee_pairs.sum()),'swaps':int(v.swaps.sum()),'support_gate':bool(len(b)>=10 and len(v)>=30 and len(taxa)>=50 and len(genus)>=20),'equal_source_means':{k:float(x) for k,x in b.mean().items()},'positive_trait_increment_sources':int((b.trait_increment>0).sum()),'leave_one_source_out_trait_increment_range':[min(loo),max(loo)] if loo else None}
    return ans

def self_test():
    d=np.array([0.,1.,-1.]);assert np.isclose(loss(d)[0],np.log(2))
    assert np.isclose(loss(np.array([1.]))[0],.31326168751822286)
    m=pd.DataFrame({'family':['f']*5,'genus':['f|a','f|a','f|b','f|c','f|d'],'state':[0,1,0,1,0]},index=['a one','a two','b one','c one','d one'])
    sc=model({'bee one':set(m.index)},['a one','a two'],m,['bee one'])
    assert abs(sc['bee one'][1,0]-sc['bee one'][1,1])<1e-12
    assert np.isfinite(sc['bee one']).all()
    print('STAGE134_SELF_TEST_PASS',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if not a.self_test:
        e,t=load(a.archive);rows=run(e,t);res=summarize(rows);a.outdir.mkdir(parents=True,exist_ok=True)
        (a.outdir/'stage134_transfer.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
        if rows:pd.DataFrame(rows).drop(columns=['bee_names']).to_csv(a.outdir/'stage134_graphs.csv',index=False)
        print('STAGE134_TRANSFER',json.dumps(res,allow_nan=False),flush=True)
