#!/usr/bin/env python3
"""Source-backed, non-imputed length pilot. Positive-link orientation, not choice/access.
Data are a re-use of EuPPollNet. No claim of independent measurement validation.
"""
import argparse,hashlib,io,itertools,json,re,zipfile
from collections import Counter
from pathlib import Path
import numpy as np,pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
PIN={'Appendix S1.csv':'9bf2db9e0ba3d05902e11dd092e12efcabd0497a257889bec6de5f0b116b3e45','Appendix S2.csv':'c785c94dff5a4b1aaa8e0fba767f9985cb1ea1608f565c1af17e698f21c7261e','Appendix S3.csv':'3bf20af9ca59e59d09ec3a4094dcf30743cc50e253dc3888a36033516b1879f1','Per-network analyses 191026.R':'327e303ec8517e78415c2e40e956cdfd91fd49f043cfd599adc63907014322a0'}
CHECK='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
F='Ostwald et al. 2024'; EPS=1e-12
MODELS={'itd':[0],'proboscis':[1],'both_lengths':[0,1],'both_plus_deficit':[0,1,2],'both_plus_deficit_symmetry':[0,1,2,3,4]}

def name(s):
    s=' '.join(str(s).replace('_',' ').casefold().split())
    return s if re.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+',s) else None

def read(path):
    with zipfile.ZipFile(path) as z:
        for k,h in PIN.items():assert hashlib.sha256(z.read(k)).hexdigest()==h
        a=pd.read_csv(z.open('Appendix S1.csv'),low_memory=False)
        p=pd.read_csv(z.open('Appendix S2.csv'),encoding='cp1252',low_memory=False)
        b=pd.read_csv(z.open('Appendix S3.csv'),encoding='cp1252',low_memory=False)
        r=z.read('Per-network analyses 191026.R').decode('cp1252')
    assert (len(a),len(p),len(b))==(61691,5332,4838)
    assert 'ITconverter' in r and 'Replace missing bee ITDs with genus averages' in r and 'EUPPollNet_data.csv' in r
    a['plant']=a.Plant.map(name);a['bee']=a['Bee.name'].map(name);a['family']=a['Bee.family'].str.casefold();p['plant']=p.Species.map(name);b['bee']=b.Bee.map(name)
    b['prob']=pd.to_numeric(b['Proboscis.length'],errors='coerce');b['itd']=pd.to_numeric(b.ITD,errors='coerce')
    p=p[p.plant.notna()].copy();b=b[b.bee.notna()].copy()
    # Exact name and declared genus coherence, family conflicts excluded.
    p=p[p.plant.str.split().str[0].eq(p.Genus.str.casefold())];b=b[b.bee.str.split().str[0].eq(b.Genus.str.casefold())]
    p=p[~p.plant.isin(p.groupby('plant').Family.nunique().loc[lambda x:x>1].index)]
    b=b[~b.bee.isin(b.groupby('bee').Family.nunique().loc[lambda x:x>1].index)]
    bp=b[b.Ref.eq(F)&b.prob.gt(0)&np.isfinite(b.prob)];bi=b[b.Ref.eq(F)&b.itd.gt(0)&np.isfinite(b.itd)]
    bb=bp.groupby('bee').prob.mean().to_frame().join(bi.groupby('bee').itd.mean(),how='inner')
    bb=bb.join(b.groupby('bee').Family.first().str.casefold().rename('family'))
    pt=p[p.Source.notna()&p.Source.str.strip().ne('')&p.Tube_length.ge(0)&np.isfinite(p.Tube_length)].groupby('plant').Tube_length.mean().to_frame('tube')
    sym=p[p.Symmetry.notna()].groupby('plant').Symmetry.agg(set);sym={k:next(iter(v)) for k,v in sym.items() if len(v)==1 and next(iter(v)) in ('Radial','Bilateral')}
    pt['sym']=pt.index.map(sym);pt=pt[pt.sym.notna()];pt['bilateral']=pt.sym.eq('Bilateral').astype(float)
    q=a[a.plant.notna()&a.bee.notna()&~a.bee.eq('apis mellifera')&a.plant.isin(pt.index)&a.bee.isin(bb.index)].copy()
    q=q[q.family.eq(q.bee.map(bb.family))&q.Symmetry.eq(q.plant.map(pt.sym))]
    q=q[np.isfinite(q.Latitude)&np.isfinite(q.Longitude)].copy()
    e=q[['Study_id','Latitude','Longitude','plant','bee','family']].drop_duplicates()
    a0={'S1_rows':len(a),'S1_studies':int(a.Study_id.nunique()),'S1_plants':int(a.Plant.nunique()),'S1_bees':int(a['Bee.name'].nunique()),'S1_source_site_keys':len(a[['Study_id','Latitude','Longitude']].drop_duplicates()),'Ostwald_numeric_proboscis_species':int(bp.bee.nunique()),'Ostwald_numeric_itd_species':int(bi.bee.nunique()),'paired_source_backed_bees':len(bb),'source_backed_tube_symmetry_plants':len(pt),'admitted_rows':len(q),'dedup_edges':len(e),'admitted_bees':int(e.bee.nunique()),'admitted_plants':int(e.plant.nunique()),'admitted_studies':int(e.Study_id.nunique()),'admitted_sites':len(e[['Study_id','Latitude','Longitude']].drop_duplicates()),'actual_primary_measurement_provenance_not_independently_verified':True}
    return e,pt,bb,a0

def graphs(e,p,b):
    out={};rng=np.random.default_rng(20261204)
    for key,g in e.groupby(['Study_id','Latitude','Longitude'],sort=True):
        if g.plant.nunique()<5 or g.bee.nunique()<5:continue
        h=g.groupby('bee').plant.agg(set).to_dict();fam=g.groupby('bee').family.agg(set).to_dict();r=[];bees=set();npairs=0
        for a,c in itertools.combinations(sorted(h),2):
            if fam[a]!=fam[c] or len(fam[a])!=1:continue
            u=sorted(h[a]-h[c]);v=sorted(h[c]-h[a]);n=len(u)*len(v)
            if not n:continue
            idx=np.arange(n) if n<=256 else np.sort(rng.choice(n,256,replace=False));x=np.array([u[i//len(v)] for i in idx]);y=np.array([v[i%len(v)] for i in idx]);n=len(idx)
            it=np.log2(b.loc[a,'itd']/b.loc[c,'itd']);pr=np.log2(b.loc[a,'prob']/b.loc[c,'prob']);d=p.loc[x,'tube'].to_numpy();f=p.loc[y,'tube'].to_numpy();s=p.loc[x,'bilateral'].to_numpy()-p.loc[y,'bilateral'].to_numpy();ld=np.log1p(d)-np.log1p(f)
            ap=b.loc[a,'prob'];cp=b.loc[c,'prob'];deficit=(np.maximum(f-ap,0)+np.maximum(d-cp,0))-(np.maximum(d-ap,0)+np.maximum(f-cp,0))
            X=np.column_stack([it*ld,pr*ld,deficit,it*s,pr*s]);r.append((X,np.full(n,1/n),x,y,np.full(n,a),np.full(n,c)));bees.update([a,c]);npairs+=1
        if npairs<5 or len(bees)<5:continue
        X,w,x,y,a,c=[np.concatenate(k) for k in zip(*r)]
        out[key]={'X':X,'w':w/npairs,'p1':x,'p2':y,'b1':a,'b2':c,'bees':bees,'plants':set(g.plant),'npairs':npairs}
    return out

def fit(X,w):
    rms=np.sqrt(w@(X*X));rms=np.where(rms>EPS,rms,1.);A=X/rms
    def fun(z):return float(w@np.logaddexp(0,-A@z)+.01*(z@z)),A.T@(-w*expit(-A@z))+.02*z
    q=minimize(fun,np.zeros(A.shape[1]),jac=True,method='L-BFGS-B',options={'ftol':1e-12,'maxiter':300});assert q.success,q.message
    return q.x/rms

def group(s):return s.split('_',1)[-1].casefold()
def train(g,key,mode):
    t=g[key];s,lat,lon=key;gp={x.split()[0] for x in t['plants']};gb={x.split()[0] for x in t['bees']};p=t['plants'];bank=[]
    for k,v in g.items():
        if group(k[0])==group(s) or k[1:]==key[1:]:continue
        if mode=='strict_genus':ok=np.array([a.split()[0] not in gp and b.split()[0] not in gp and c.split()[0] not in gb and d.split()[0] not in gb for a,b,c,d in zip(v['p1'],v['p2'],v['b1'],v['b2'])])
        elif mode=='plant_species_disjoint':ok=~np.isin(v['p1'],list(p))&~np.isin(v['p2'],list(p))
        else:ok=np.ones(len(v['w']),bool)
        if ok.sum()<20:continue
        w=v['w'][ok];bank.append((group(k[0]),v['X'][ok],w/w.sum()))
    c=Counter(k for k,x,w in bank)
    if len(bank)<5 or len(c)<2:return None
    return np.concatenate([x for k,x,w in bank]),np.concatenate([w/(len(c)*c[k]) for k,x,w in bank])
def evaluate(g,mode):
    rows=[];bees=set()
    for key,t in g.items():
        a=train(g,key,mode)
        if a is None:continue
        X,w=a;d={'study':key[0],'group':group(key[0]),'swaps':len(t['w'])}
        for k,j in MODELS.items():
            v=t['X'][:,j]@fit(X[:,j],w);d[k+'_loss']=float(t['w']@np.logaddexp(0,-v));d[k+'_acc']=float(t['w']@((v>EPS)+.5*(abs(v)<=EPS)))
        d['proboscis_increment']=d['itd_loss']-d['both_lengths_loss'];d['deficit_increment']=d['both_lengths_loss']-d['both_plus_deficit_loss'];d['symmetry_increment']=d['both_plus_deficit_loss']-d['both_plus_deficit_symmetry_loss'];rows.append(d);bees|=t['bees']
    if not rows:return {'sites':0,'support_gate':False}
    d=pd.DataFrame(rows);cols=[c for c in d if c.endswith(('_loss','_acc','_increment'))];s=d.groupby('group')[cols].mean();cols2=[c for c in cols if c.endswith('_increment')]
    return {'sites':len(d),'studies':int(d.study.nunique()),'study_author_groups':len(s),'bees':len(bees),'bee_genera':len({b.split()[0] for b in bees}),'swaps':int(d.swaps.sum()),'support_gate':bool(len(s)>=10 and len(d)>=30 and len(bees)>=50 and len({b.split()[0] for b in bees})>=20),'equal_group_means':{k:float(v) for k,v in s.mean().items()},'positive_groups':{k:int((s[k]>EPS).sum()) for k in cols2},'leave_group_ranges':{k:[float(min(s.drop(g)[k].mean() for g in s.index)),float(max(s.drop(g)[k].mean() for g in s.index))] for k in cols2} if len(s)>1 else {},'group_scores':s.to_dict('index')}
def main():
    a=argparse.ArgumentParser();a.add_argument('source',type=Path);a.add_argument('checkpoint',type=Path);a.add_argument('out',type=Path);a=a.parse_args();e,p,b,au=read(a.source);g=graphs(e,p,b)
    assert hashlib.sha256(a.checkpoint.read_bytes()).hexdigest()==CHECK
    with zipfile.ZipFile(a.checkpoint) as z:t=pd.read_csv(z.open('stage129_single_trait_states.csv'))
    h=t[t.panel.eq('NHM_hue')];eh=e[e.plant.isin(h.plant)];gh=graphs(eh,p,b)
    res={'source_audit':au,'eligible_sites':len(g),'eligible_study_author_groups':len({group(k[0]) for k in g}),'hue_coverage':{'links':len(eh),'plants':int(eh.plant.nunique()),'bees':int(eh.bee.nunique()),'sites':len(gh)},'results':{m:evaluate(g,m) for m in ('author_group_holdout','plant_species_disjoint','strict_genus')},'not_independent_of_EuPPollNet':True,'no_mechanical_or_cognitive_claim':True,'retrospective_pilot':True}
    a.out.write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print(json.dumps({**res,'results':{k:{j:v for j,v in x.items() if j!='group_scores'} for k,x in res['results'].items()}},indent=2))
if __name__=='__main__':main()
