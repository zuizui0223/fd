#!/usr/bin/env python3
"""Fixed-confidence and congeneric donor prediction of recorded link orientation."""
import argparse,collections,hashlib,itertools,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
PARENT='efc71c2558c014f25f521904ea0c021f1fb321d310c7cf1c6fb4db2926882a4c'
P=.55; A=5.; PANELS=('NHM_hue','NHM_tube','author_shape','author_symmetry')
class Design:
    def __init__(self,m):
        m=m.sort_index()
        self.ix={s:i for i,s in enumerate(m.index)}
        self.f,fs=pd.factorize(m.family,sort=True)
        self.g,gs=pd.factorize(m.family+'|'+m.index.str.split().str[0],sort=True)
        self.t=m.state.to_numpy(int);self.F=len(fs);self.G=len(gs);self.K=int(self.t.max())+1
        self.fp=np.bincount(self.f,minlength=self.F).astype(float);self.fp/=self.fp.sum()
        gp=np.bincount(self.g,minlength=self.G).astype(float);par=np.zeros(self.G,int);par[self.g]=self.f
        self.gp=gp/np.bincount(par,weights=gp,minlength=self.F)[par]
        self.bt=np.ones((self.F,self.K));np.add.at(self.bt,(self.f,self.t),1);self.bt/=self.bt.sum(1)[:,None]
        self.tp=1.+np.bincount(self.t,minlength=self.K);self.tp/=self.tp.sum()
    def ok(self,h):
        return len(h)>=5 and len(set(self.g[list(h)]))>=3
    def score(self,h,pi):
        i=np.array(sorted(h));f,g,t=self.f[pi],self.g[pi],self.t[pi];ff,gg,tt=self.f[i],self.g[i],self.t[i]
        cf=np.bincount(ff,minlength=self.F);cg=np.bincount(gg,minlength=self.G);ct=np.bincount(tt,minlength=self.K)
        a=np.log((cf[f]+A*self.fp[f])/(len(i)+A))+np.log((cg[g]+A*self.gp[g])/(cf[f]+A))
        ft=np.zeros((self.F,self.K));np.add.at(ft,(ff,tt),1)
        sh=.5*self.bt+.5*((ct+A*self.tp)/(len(i)+A))[None,:]
        c=np.log((ft[f,t]+A*sh[f,t])/(cf[f]+A))
        return np.stack([a,a+c])
def metric(d):
    win=(d>1e-12)+.5*(abs(d)<=1e-12)
    cap=np.where(abs(d)<=1e-12,np.log(2),np.where(d>0,-np.log(P),-np.log(1-P)))
    return np.r_[np.logaddexp(0,-d).mean(1),win.mean(1),cap.mean(1)]
def graph(tr,te,D):
    pp=sorted(te.plant.unique());pi=np.array([D.ix[s] for s in pp]);ps=set(pi)
    tr=tr[~tr.plant.isin(pp)]
    h=tr.groupby('bee').pid.agg(set).to_dict();tf=tr.groupby('bee').bee_family.agg(set).to_dict()
    ro=te.groupby('bee').pid.agg(set).to_dict();fam=te.groupby('bee').bee_family.agg(set).to_dict()
    by=collections.defaultdict(list)
    for b in h:
        if len(tf[b])==1:by[next(iter(tf[b])),b.split()[0]].append(b)
    sc={};don={}
    for b in sorted(ro):
        if len(fam[b])!=1 or fam[b]!=tf.get(b) or not D.ok(h.get(b,set())):continue
        sc[b]=D.score(h[b],pi)
        oth=[c for c in by[next(iter(fam[b])),b.split()[0]] if c!=b]
        if len(oth)>=2:
            dh=set().union(*(h[c] for c in oth));assert not dh&ps
            if D.ok(dh):don[b]=D.score(dh,pi)
    pix={v:i for i,v in enumerate(pi)};f,g,t=D.f[pi],D.g[pi],D.t[pi]
    bank=collections.defaultdict(list);taxa=collections.defaultdict(set);n=collections.Counter()
    for b,c in itertools.combinations(sc,2):
        if fam[b]!=fam[c]:continue
        a=ro[b]-ro[c];z=ro[c]-ro[b]
        if not a or not z:continue
        i=np.array([pix[x] for x in sorted(a)]);j=np.array([pix[x] for x in sorted(z)])
        d=sc[b]-sc[c];v=d[:,i,None]-d[:,None,j]
        masks={'all_swaps':np.ones((len(i),len(j)),bool),'same_plant_family':(f[i,None]==f[None,j])&(t[i,None]!=t[None,j]),'same_plant_genus':(g[i,None]==g[None,j])&(t[i,None]!=t[None,j])}
        for k,m in masks.items():
            if not m.any():continue
            key=('original',k);bank[key].append(metric(v[:,m]));taxa[key].update((b,c));n[key]+=m.sum()
            if b in don and c in don and b.split()[0]!=c.split()[0]:
                q=don[b]-don[c];dv=q[:,i,None]-q[:,None,j];key=('species_vs_congeners',k)
                bank[key].append(np.r_[metric(v[:,m]),metric(dv[:,m])]);taxa[key].update((b,c));n[key]+=m.sum()
    names=[a+'_'+b for a in ('loss','acc','caploss') for b in ('taxon','taxon_trait')]
    return [{'comparison':key[0],'swap_scope':key[1],'bee_pairs':len(ls),'swaps':int(n[key]),'bee_names':sorted(taxa[key]),**dict(zip(names+(['donor_'+x for x in names] if key[0]=='species_vs_congeners' else []),np.mean(ls,axis=0)))} for key,ls in bank.items() if len(ls)>=5 and len(taxa[key])>=5]
def run(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
        t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
        receipt=json.loads(z.read('stage129_expanded_source_receipt.json'))
    assert receipt['source_scope_complete'] and len(e)==126659 and len(t)==30670
    rows=[]
    for p in PANELS:
        D=Design(t[t.panel.eq(p)].set_index('plant'))
        q=e[e.direct&e.plant.isin(D.ix)&e.source.ne('')][['source','region','bee','plant','bee_family']].drop_duplicates()
        q['pid']=q.plant.map(D.ix)
        for (s,r),te in q.groupby(['source','region'],sort=True):
            if te.plant.nunique()<5 or te.bee.nunique()<5:continue
            tr=q[q.region.ne(r)&q.source.ne(s)]
            for x in graph(tr,te,D):rows.append({'panel':p,'source':s,'region':r,**x})
        print('PANEL',p,len(rows),flush=True)
    d=pd.DataFrame(rows);out={}
    for (p,k,s),v in d.groupby(['panel','comparison','swap_scope']):
        cols=[c for c in v if c.startswith(('loss_','acc_','caploss_','donor_')) and (k!='original' or not c.startswith('donor_'))]
        z=v.groupby('source')[cols].mean();bs=set(itertools.chain.from_iterable(v.bee_names));g={b.split()[0] for b in bs}
        gain=z.caploss_taxon-z.caploss_taxon_trait
        a={'graphs':len(v),'sources':len(z),'regions':int(v.region.nunique()),'bees':len(bs),'genera':len(g),'swaps':int(v.swaps.sum()),'bee_pairs':int(v.bee_pairs.sum()),'gate':bool(len(z)>=10 and len(v)>=30 and len(bs)>=50 and len(g)>=20),'means':{c:float(y) for c,y in z.mean().items()},'cap_trait_gain':float(gain.mean()),'positive_cap_trait_sources':int((gain>0).sum()),'cap_taxon_skill':float(np.log(2)-z.caploss_taxon.mean()),'cap_taxon_trait_skill':float(np.log(2)-z.caploss_taxon_trait.mean())}
        if k=='species_vs_congeners':
            a['species_vs_donor_cap_taxon_trait_gain']=float((z.donor_caploss_taxon_trait-z.caploss_taxon_trait).mean())
        out['|'.join((p,k,s))]=a
    return out,d
def replay(r,path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==PARENT
    with zipfile.ZipFile(path) as z:old=json.loads(z.read('stage134_transfer.json'))
    n=0;err=0.
    for k,v in r.items():
        panel,scope,typ=k.split('|')
        if scope!='original':continue
        a=old['|'.join([panel,'region_and_source',typ])]
        assert all(v[x]==a[x] for x in ['graphs','sources','bees','swaps','bee_pairs'])
        for name in ['acc_taxon','acc_taxon_trait','loss_taxon','loss_taxon_trait']:
            err=max(err,abs(v['means'][name]-a['equal_source_means'][name]))
            assert np.isclose(v['means'][name],a['equal_source_means'][name],atol=1e-12,rtol=0)
        n+=1
    assert n==11
    return {'replayed_panels':n,'maximum_absolute_error':err}
def self_test():
    assert np.isclose(metric(np.array([[1.,-1.,0.]]))[1],.5)
    assert metric(np.array([[10.]]))[2]==metric(np.array([[1.]]))[2]
    assert np.isclose(metric(np.array([[0.]]))[2],np.log(2))
    print('STAGE135_SELF_TEST_PASS',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--parent',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);a=p.parse_args()
    self_test();r,d=run(a.archive);a.outdir.mkdir(parents=True,exist_ok=True)
    audit=replay(r,a.parent)
    result={'fixed_confidence':P,'replay':audit,'panels':r,'all_results_descriptive':True}
    (a.outdir/'stage135_summary.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    d.drop(columns='bee_names').to_csv(a.outdir/'stage135_graphs.csv',index=False)
    print('STAGE135_RESULTS',json.dumps(result,allow_nan=False),flush=True)
