"""UK measured reward transfer using frozen Stage125 outcome-blind tube bins.
Exploratory: old reward publication/name overlap not yet audited; no claim of
independent replication, cognitive behavior, or measured acquisition cost.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
SHA_UK='814b444b12cf81fa82e2814bd976c96922dfd93709c280fd7d12d9107e01ae72'
SHA_TRAIT='7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32'
SHA_P='b63f8800495f7d6fa62a749577aa806870e46c57d3bf58d08089efd16a8d60b8'
SHA_N='979a7fcfdd09673a004d8127ee57ec1343c5f7538ef607ab0d989f835607f382'
SHA_FLOWER='4267c86505ef3be52016b487121ccc0d11ef51ec22864deb7b9e89984ad9f7cf'
N='mean.nectar.sugar.content.per.flower'; COUNT='n.nectar.sugar.content.per.flower'; PC='totalpollengrainnumber_perflower'; PV='totalpollenvolume_perflower'; PVC='totalpollenvolume_perflower_corrected'
def checked(b,sha):
    if hashlib.sha256(b).hexdigest()!=sha:raise ValueError('source SHA mismatch')
    return b
def key(s):return s.str.lower().str.strip().str.replace(r'\s+',' ',regex=True)
def load(uk,traits):
    z=zipfile.ZipFile(io.BytesIO(checked(uk.read_bytes(),SHA_UK)))
    nz=zipfile.ZipFile(io.BytesIO(z.read('nectar-1.zip')));pz=zipfile.ZipFile(io.BytesIO(z.read('pollen-1.zip')))
    n=pd.read_csv(io.BytesIO(checked(nz.read('data/AgriLand_Nectar_perspecies.csv'),SHA_N)),encoding='cp1252',header=1)
    f=pd.read_csv(io.BytesIO(checked(nz.read('data/AgriLand_Nectar_perflower.csv'),SHA_FLOWER)),encoding='cp1252')
    p=pd.read_csv(io.BytesIO(checked(pz.read('data/agriland_pollen_perspecies.txt'),SHA_P)))
    m=pd.read_csv(zipfile.ZipFile(io.BytesIO(checked(traits.read_bytes(),SHA_TRAIT))).open('stage125_trait_state_checkpoint.csv'))
    m=m[m.panel.eq('author_morphology')].copy();m['tube_bin']=m.state_label.map(lambda s:json.loads(s)[0]);m['sp']=key(m.plant)
    n['sp']=key(n.species);p['sp']=key(p.accepted_species_name);p['orig']=key(p.taxon_name)
    p=p[p.sp.eq(p.orig)&p.sp.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)].copy()
    n=n[n.sp.str.fullmatch(r'[a-z]+ [a-z-]+',na=False)].copy()
    d=n.merge(p,on='sp',validate='one_to_one');g=d.merge(m,on='sp',suffixes=('_pollen','_trait'),validate='one_to_one')
    g['family_match']=key(g.family_pollen).eq(key(g.family_trait));g['genus_group']=g.sp.str.split().str[0];g['family_group']=key(g.family_trait)
    # No guessed synonym mapping or ambiguous family reassignment.
    g=g[g.family_match].copy();g['measured_nectar']=g[N].ge(0)&g[COUNT].gt(0)
    g['grain_valid']=g[PC].gt(0)&g.pollengrainnumber_perstamen_n.gt(0)
    g['volume_valid']=g[PV].gt(0)&g.pollenvolume_n.gt(0)&g.grain_valid
    g['corrected_volume_valid']=g[PVC].gt(0)&g.volume_valid
    g['historical_year']=g.collection_year.astype(str).isin(['2011','2012','2011/2012'])
    return g,{'nectar_flower_rows':len(f),'nectar_flower_species':int(f.species.nunique()),'bagged_rows':int(f.bagging.eq('bag').sum()),'exact_name_pairs':len(d),'measured_nectar_pairs':int((d[N].ge(0)&d[COUNT].gt(0)).sum()),'before_family_check':len(d.merge(m,on='sp',validate='one_to_one')),'after_family_check':len(g)}
def fit(d,group,target,include_zeros=False):
    x=d.tube_bin.to_numpy(float).reshape(-1,1); ys=[np.log10(1+d[N].to_numpy()) if include_zeros else np.log10(d[N].to_numpy()), np.log10(d[target].to_numpy())]; groups=d[group].to_numpy(); losses=np.zeros((len(d),2,2));folds=[]
    for i,(tr,te) in enumerate(GroupKFold(5).split(x,groups=groups)):
        assert not set(groups[tr])&set(groups[te]);fold={'fold':i,'n':len(te)}
        for j,y in enumerate(ys):
            mu=y[tr].mean();var=np.mean((y[tr]-mu)**2)
            if var<=0:raise ValueError('degenerate target')
            # Fixed linear ridge on ordinal bin (not continuous tube); train only standardization.
            xm=x[tr].mean();xs=x[tr].std() or 1.;pr=Ridge(alpha=1.).fit((x[tr]-xm)/xs,y[tr]).predict((x[te]-xm)/xs)
            losses[te,j,0]=(y[te]-mu)**2/var;losses[te,j,1]=(y[te]-pr)**2/var
        # direct equal-goal, equal-mean-cue comparison in common normalized loss units
        fold['same_budget_gain']=float(((losses[te,0,0]-losses[te,0,1])-(losses[te,1,0]-losses[te,1,1])).mean()/4);folds.append(fold)
    l=losses.mean(axis=0);skill=1-l[:,1]/l[:,0];gain=float(((l[0,0]-l[0,1])-(l[1,0]-l[1,1]))/4)
    # fixed prediction group bootstrap, descriptive uncertainty conditional on fitted CV models.
    ug=np.unique(groups); rng=np.random.default_rng(42);delta=((losses[:,0,0]-losses[:,0,1])-(losses[:,1,0]-losses[:,1,1]))/4
    by=[delta[groups==g] for g in ug];bs=[np.concatenate([by[k] for k in rng.integers(len(ug),size=len(ug))]).mean() for _ in range(2000)]
    return {'n':len(d),'groups':len(ug),'tube_skills_relative_to_no_cue':dict(zip(['nectar','pollen'],map(float,skill))),'mean_normalized_losses':l.tolist(),'same_mean_budget_gain':gain,'positive_folds':sum(f['same_budget_gain']>0 for f in folds),'folds':folds,'fixed_oof_group_bootstrap_95':np.quantile(bs,[.025,.975]).tolist()}
def run(uk,traits):
    g,audit=load(uk,traits);out={}
    for target,valid in [(PC,'grain_valid'),(PV,'volume_valid'),(PVC,'corrected_volume_valid')]:
        for years in ['historical','all']:
            for zeros in [False,True]:
                d=g[g.measured_nectar&g[valid]&(g.historical_year if years=='historical' else True)&(True if zeros else g[N].gt(0))].sort_values('sp').reset_index(drop=True)
                k=f'{target}/{years}/'+('zero_inclusive' if zeros else 'positive')
                out[k]={group:fit(d,group,target,zeros) for group in ['genus_group','family_group']}
    return {'audit':audit,'source_overlap_unknown':True,'primary':'totalpollengrainnumber_perflower/historical/positive','trait':'ordinal frozen Stage125 tube bin','no_fit_on_old_reward_labels':True,'results':out}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('uk',type=Path);p.add_argument('traits',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(run(a.uk,a.traits),indent=2,allow_nan=False)+'\n')
