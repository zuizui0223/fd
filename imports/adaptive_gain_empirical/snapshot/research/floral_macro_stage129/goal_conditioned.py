"""Nested paired reward test: known goal selects a subset before any cue is seen.
No biological sensory costs, adaptive within-encounter routing or fitness.
"""
import argparse, hashlib, itertools, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.compose import ColumnTransformer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.pipeline import make_pipeline
from sklearn.linear_model import Ridge
GOALS=('nectar','pollen')
CUES=('tube','shape','symmetry')
SUBSETS=tuple(s for k in range(3) for s in itertools.combinations(CUES,k))
COSTS=(0.,.05,.10,.20)

def predict(tr,te,goal,subset):
    if not subset:return np.full(len(te),tr[goal].mean())
    numeric=[s for s in subset if s=='tube'];categorical=[s for s in subset if s!='tube']
    transformer=ColumnTransformer([('num',StandardScaler(),numeric),('cat',OneHotEncoder(handle_unknown='ignore'),categorical)])
    model=make_pipeline(transformer,Ridge(alpha=5.,solver='lsqr'))
    model.fit(tr[list(subset)],tr[goal]);return model.predict(te[list(subset)])

def errors(tr,te):
    out={}
    for goal in GOALS:
        var=float(np.var(tr[goal]))
        if var<=0:raise ValueError('constant training outcome')
        out[goal]={s:(predict(tr,te,goal,s)-te[goal].to_numpy())**2/var for s in SUBSETS}
    return out

def select(err,options,cost):
    score={t:{s:float(np.mean(err[t][s]))+cost*len(s) for s in options} for t in GOALS}
    shared=min(options,key=lambda s:(sum(score[t][s] for t in GOALS)/2,len(s),s))
    aware={t:min(options,key=lambda s:(score[t][s],len(s),s)) for t in GOALS}
    return shared,aware

def evaluate(d,group):
    d=d.reset_index(drop=True)
    if len(d)<60 or d[group].nunique()<10 or min(d.symmetry.value_counts().reindex(['radial','bilateral'],fill_value=0))<12:return {'status':'insufficient_support','species':len(d),'groups':int(d[group].nunique())}
    modes={f'optional_cost_{c:.2f}':(SUBSETS,c) for c in COSTS}
    modes.update({f'exact_budget_{k}':(tuple(s for s in SUBSETS if len(s)==k),0.) for k in (1,2)})
    out={m:[] for m in modes}
    for fold,(i,j) in enumerate(GroupKFold(5).split(d,groups=d[group])):
        tr=d.iloc[i].reset_index(drop=True);te=d.iloc[j];assert not set(tr[group])&set(te[group])
        inner={t:{s:np.empty(len(tr)) for s in SUBSETS} for t in GOALS}
        for a,b in GroupKFold(3).split(tr,groups=tr[group]):
            assert not set(tr.iloc[a][group])&set(tr.iloc[b][group])
            er=errors(tr.iloc[a],tr.iloc[b])
            for t in GOALS:
                for s in SUBSETS:inner[t][s][b]=er[t][s]
        held=errors(tr,te)
        for mode,(options,cost) in modes.items():
            shared,aware=select(inner,options,cost)
            e={t:{'shared':float(held[t][shared].mean()),'aware':float(held[t][aware[t]].mean()),'no_cue':float(held[t][()].mean())} for t in GOALS}
            sf=np.mean([e[t]['shared']+cost*len(shared) for t in GOALS]);af=np.mean([e[t]['aware']+cost*len(aware[t]) for t in GOALS]);nc=np.mean([e[t]['no_cue'] for t in GOALS])
            out[mode].append({'fold':fold,'n':len(j),'shared_cues':list(shared),'goal_cues':{t:list(s) for t,s in aware.items()},'goal_prediction_losses':e,'shared_risk':float(sf),'aware_risk':float(af),'no_cue_risk':float(nc),'gain':float(sf-af),'mean_aware_cues':float(np.mean([len(s) for s in aware.values()])),'shared_cue_count':len(shared)})
    summary={}
    for mode,rows in out.items():
        w=[r['n'] for r in rows];summary[mode]={k:float(np.average([r[k] for r in rows],weights=w)) for k in ('shared_risk','aware_risk','no_cue_risk','gain','mean_aware_cues','shared_cue_count')};summary[mode].update(positive_folds=sum(r['gain']>1e-12 for r in rows),distinct_goal_choices_folds=sum(r['goal_cues']['nectar']!=r['goal_cues']['pollen'] for r in rows),folds=rows)
    return {'status':'exploratory_nested_cv','species':len(d),'groups':int(d[group].nunique()),'modes':summary}

def load(path):
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_macro_stage119'))
    from budgeted_reward import members,read_table,HASHES
    raw=members(path)
    if any(hashlib.sha256(raw[k]).hexdigest()!=HASHES[k] for k in HASHES):raise ValueError('source hash mismatch')
    m,_=read_table(raw['morphology'],'morphology');n,_=read_table(raw['nectar'],'nectar');p,_=read_table(raw['pollen'],'pollen')
    if (len(m),len(n),len(p))!=(4635,858,1490):raise ValueError('source counts drift')
    d=m[['species','genus','family',*CUES]].merge(n[['species','genus','family','target']].rename(columns={'target':'nectar'}),on=['species','genus','family'],validate='1:1').merge(p[['species','genus','family','target']].rename(columns={'target':'pollen'}),on=['species','genus','family'],validate='1:1')
    d=d.dropna(subset=['tube','symmetry',*GOALS]);
    if len(d)!=82:raise ValueError('matched Stage120 count drift')
    return d.dropna(subset=list(CUES)).reset_index(drop=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();d=load(a.source)
    r={'matched_pre_shape_count':82,'complete_three_cue_species':len(d),'results':{g:evaluate(d,g) for g in ('genus','family')},'goal_observed_before_cue_choice':True,'not_within_encounter_routing':True,'costs_not_measured':True,'no_publication_holdout_pollen_source_missing':True,'no_geographic_holdout':True};a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n');print('STAGE129_GOAL_CONDITIONED',json.dumps(r,sort_keys=True))
