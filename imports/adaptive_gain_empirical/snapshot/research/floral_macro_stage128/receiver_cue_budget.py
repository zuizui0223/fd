"""Stage128 exploratory, source-conditioned prediction of recorded Apidae identity.
No animal cue use, preference, reward, or ecological absence is identified.
Input: SHA-pinned Stage125 artifact 15582427853 (Noori et al. CC BY 4.0).
"""
import argparse, hashlib, itertools, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
SHA='7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32'
CUES=('tube','shape','symmetry')

def load(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA: raise ValueError('artifact digest mismatch')
    with zipfile.ZipFile(path) as z:
        e=pd.read_csv(z.open('stage125_native_trait_matched_edge_checkpoint.csv.gz'),compression='gzip')
        t=pd.read_csv(z.open('stage125_trait_state_checkpoint.csv'))
    if len(e)!=45518: raise ValueError('edge count mismatch')
    t=t[t.panel.eq('author_morphology')].copy()
    t[list(CUES)]=pd.DataFrame(t.state_label.map(json.loads).tolist(),index=t.index)
    d=e[e.direct & e.bee_family.eq('apidae') & e.source.notna()].merge(t[['plant','family',*CUES]],on='plant',validate='m:1')
    d['genus']=d.plant.str.split().str[0];d['y']=d.bee.str.startswith('bombus ').astype(float)
    d=d[['source','plant','bee','genus','family',*CUES,'y']].drop_duplicates()
    a=d.groupby(['source','plant','genus','family',*CUES],as_index=False).y.mean()
    counts=a.groupby('source').y.agg(n='size',positive=lambda x:int((x>0).sum()),negative=lambda x:int((x<1).sum()))
    keep=counts[(counts.n>=40)&(counts.positive>=10)&(counts.negative>=10)].index
    a=a[a.source.isin(keep)].reset_index(drop=True)
    return a,counts.to_dict('index')

def weights(d, training=False):
    # Equal source and class mass; within each source a plant is one unit,
    # its distinct receiver species split that unit between the two classes.
    p=np.zeros(len(d)); n=p.copy()
    for _,ix in d.groupby('source').indices.items():
        y=d.y.to_numpy()[ix];a=y.sum();b=(1-y).sum()
        if min(a,b)<=0:
            if training: continue  # unidentifiable source contrast; omit only in fit
            raise ValueError('one class absent from evaluation source split')
        p[ix]=y/a;n[ix]=(1-y)/b
    w=p+n
    if w.sum()==0: raise ValueError("no class-balanced training source")
    scale=np.count_nonzero(w)/w.sum()
    return p*scale,n*scale

def probs(train,test,cols):
    p,n=weights(train,training=True); tab={}
    for key,a,b in zip(train[list(cols)].itertuples(index=False,name=None),p,n):
        v=tab.setdefault(key,[0.,0.]);v[0]+=a;v[1]+=b
    # fixed symmetric prior: 2 total pseudo-observations per cell.
    return np.array([(tab.get(k,[0,0])[0]+1)/(sum(tab.get(k,[0,0]))+2) for k in test[list(cols)].itertuples(index=False,name=None)])

def loss(pred,p,n): return -p*np.log(pred)-n*np.log1p(-pred)

def tune(train,group):
    pairs=list(itertools.combinations(CUES,2)); oof={k:np.full(len(train),np.nan) for k in pairs}
    for i,j in GroupKFold(n_splits=3).split(train,groups=train[group]):
        for k in pairs:oof[k][j]=probs(train.iloc[i],train.iloc[j],k)
    p,n=weights(train,training=True); losses={k:loss(v,p,n) for k,v in oof.items()}
    fixed=min(pairs,key=lambda k:(losses[k].sum(),k))
    candidates=[]
    for root in CUES:
        options=[k for k in pairs if root in k]; default=min(options,key=lambda k:(losses[k].sum(),k))
        mapping={};score=0
        for value,ix in train.groupby(root).indices.items():
            # A small branch cannot support a separate cue choice.
            k=min(options,key=lambda k:(losses[k][ix].sum(),k)) if len(ix)>=12 and train.iloc[ix][group].nunique()>=4 else default
            mapping[value]=k;score+=losses[k][ix].sum()
        candidates.append((score,root,default,mapping))
    _,root,default,mapping=min(candidates,key=lambda a:(a[0],a[1]))
    return fixed,root,default,mapping

def evaluate(train,test,group):
    fixed,root,default,mapping=tune(train,group)
    f=probs(train,test,fixed);a=f.copy()
    for val,ix in test.groupby(root).indices.items():a[ix]=probs(train,test.iloc[ix],mapping.get(val,default))
    full=probs(train,test,CUES);p,n=weights(test);den=(p+n).sum()
    result={'fixed_pair':list(fixed),'router':root,'default_pair':list(default),'routes':{str(k):list(v) for k,v in mapping.items()},'train_n':len(train),'test_n':len(test),'train_genera':int(train.genus.nunique()),'test_genera':int(test.genus.nunique()),'fixed_logloss':float(loss(f,p,n).sum()/den),'adaptive_logloss':float(loss(a,p,n).sum()/den),'full_logloss':float(loss(full,p,n).sum()/den),'null_logloss':float(np.log(2)),'gain':float((loss(f,p,n)-loss(a,p,n)).sum()/den),'distinct_test_routes':len(set(mapping.get(v,default) for v in test[root]))}
    return result

def run(path):
    a,counts=load(path);out={'source_artifact_sha256':SHA,'source_support':counts,'n_plant_source':len(a),'n_plants':int(a.plant.nunique()),'n_genera':int(a.genus.nunique()),'n_families':int(a.family.nunique()),'n_sources':int(a.source.nunique()),'folds':{}}
    for group in ('genus','family'):
        rs=[]
        for i,j in GroupKFold(n_splits=5).split(a,groups=a[group]):
            rs.append(evaluate(a.iloc[i].reset_index(drop=True),a.iloc[j].reset_index(drop=True),group))
        out['folds'][group]=rs
    rs=[]
    for name,te in a.groupby('source'):
        tr=a[~a.source.eq(name)&~a.genus.isin(te.genus)]
        r=evaluate(tr.reset_index(drop=True),te.reset_index(drop=True),'genus');r['heldout_source']=name;rs.append(r)
    out['folds']['source_genus_disjoint']=rs
    out['summary']={k:{'mean_gain':float(np.mean([r['gain'] for r in rs])),'positive_folds':sum(r['gain']>1e-12 for r in rs),'n_folds':len(rs),'mean_fixed':float(np.mean([r['fixed_logloss'] for r in rs])),'mean_adaptive':float(np.mean([r['adaptive_logloss'] for r in rs])),'mean_full':float(np.mean([r['full_logloss'] for r in rs]))} for k,rs in out['folds'].items()}
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('artifact',type=Path);p.add_argument('out',type=Path);a=p.parse_args();r=run(a.artifact);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n');print(json.dumps(r['summary'],indent=2))
