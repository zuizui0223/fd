"""Matched-species decomposition of floral pollen reward prediction.
Use Stage125 fixed tube bin and identical grouped folds. Source arithmetic verified.
No causal mechanism or independent source validation inferred from component losses.
"""
import argparse,json,sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import Ridge
try:
    from paired_uk import load,N,PC,PV,PVC
except ImportError:
    sys.path.insert(0,str(Path(__file__).parent.parent/'uk-reward'))
    from paired_uk import load,N,PC,PV,PVC
COMP={'grains_per_stamen':'pollengrainnumber_perstamen_mean','stamen_number':'stamennumber_perflower','grain_volume':'pollenvolume_mean','sex_correction':'dicliny_factor'}
TARGETS={'grain_number':['grains_per_stamen','stamen_number'],'total_volume':['grains_per_stamen','stamen_number','grain_volume'],'corrected_volume':['grains_per_stamen','stamen_number','grain_volume','sex_correction']}

def data(uk,trait):
    g,a=load(uk,trait)
    d=g[g.measured_nectar&g.historical_year&g[N].gt(0)&g.volume_valid&g.corrected_volume_valid].copy()
    d=d[np.isfinite(d[list(COMP.values())]).all(axis=1)&d[list(COMP.values())].gt(0).all(axis=1)].sort_values('sp').reset_index(drop=True)
    yy={k:np.log10(d[v].to_numpy(float)) for k,v in COMP.items()}
    mismatch={k:float(np.max(np.abs(np.log10(d[col])-sum(yy[c] for c in TARGETS[k])))) for k,col in zip(TARGETS,(PC,PV,PVC))}
    assert max(mismatch.values())<1e-6, mismatch
    yy['nectar']=np.log10(d[N].to_numpy(float))
    return d,yy,mismatch

def bootstrap(v,g):
    rng=np.random.default_rng(42); groups=np.unique(g); by=[v[g==k] for k in groups]; b=np.array([np.concatenate([by[k] for k in rng.integers(len(by),size=len(by))]).mean() for _ in range(2000)])
    return list(map(float,np.quantile(b,[.025,.975])))

def evaluate(d,yy,group):
    groups=d[group].to_numpy(); x=d.tube_bin.to_numpy(float).reshape(-1,1)
    names=list(yy); y=np.column_stack([yy[k] for k in names]); idx={k:i for i,k in enumerate(names)}; n=len(d)
    e0=np.zeros_like(y);e1=np.zeros_like(y);var=np.zeros_like(y); target_var={k:np.zeros(n) for k in TARGETS}; slope={k:[] for k in names}; folds=[]
    for f,(tr,te) in enumerate(GroupKFold(5).split(x,groups=groups)):
        assert not set(groups[tr])&set(groups[te]); mu=x[tr].mean(); sd=x[tr].std() or 1.
        model=Ridge(alpha=1.).fit((x[tr]-mu)/sd,y[tr]); e0[te]=y[te]-y[tr].mean(axis=0);e1[te]=y[te]-model.predict((x[te]-mu)/sd);var[te]=y[tr].var(axis=0)
        for k in names:slope[k].append(float(model.coef_[idx[k],0]/sd))
        for k,parts in TARGETS.items():target_var[k][te]=y[tr][:,[idx[p] for p in parts]].sum(axis=1).var()
        folds.append({'n':len(te),'groups':len(np.unique(groups[te]))})
    assert np.all(var>0)
    imp=(e0**2-e1**2)/var; b=e0**2/var
    indiv={k:{'skill':float(imp[:,i].mean()/b[:,i].mean()),'normalized_loss_gain':float(imp[:,i].mean()),'median_slope_per_tube_bin':float(np.median(slope[k])),'slope_by_fold':slope[k],'gain_ci':bootstrap(imp[:,i],groups)} for k,i in idx.items()}
    composite={}
    for k,parts in TARGETS.items():
        ids=[idx[p] for p in parts];v=target_var[k];a0=e0[:,ids].sum(axis=1);a1=e1[:,ids].sum(axis=1);delta=(a0**2-a1**2)/v
        diag={p:(e0[:,idx[p]]**2-e1[:,idx[p]]**2)/v for p in parts}; cross={f'{p} x {q}':2*(e0[:,idx[p]]*e0[:,idx[q]]-e1[:,idx[p]]*e1[:,idx[q]])/v for p,q in itertools.combinations(parts,2)}
        assert np.allclose(delta,sum(diag.values())+sum(cross.values()),atol=1e-10)
        allocation=(imp[:,idx['nectar']]-delta)/4
        composite[k]={'skill':float(delta.mean()/np.mean(a0**2/v)),'normalized_loss_gain':float(delta.mean()),'gain_ci':bootstrap(delta,groups),'diagonal_terms':{k:float(v.mean()) for k,v in diag.items()},'cross_terms':{k:float(v.mean()) for k,v in cross.items()},'same_mean_budget_nectar_allocation_gain':float(allocation.mean()),'allocation_gain_ci':bootstrap(allocation,groups)}
    return {'groups':int(len(np.unique(groups))),'n':n,'folds':folds,'components':indiv,'composites':composite}

def run(uk,traits):
    d,y,mismatch=data(uk,traits);return {'n':len(d),'arithmetic_identity_max_log10_error':mismatch,'results':{g:evaluate(d,y,g) for g in ('genus_group','family_group')},'claim':'descriptive matched cohort, fixed OOF group bootstrap, not refit CI; no publication-disjoint claim'}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('uk',type=Path);p.add_argument('traits',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(run(a.uk,a.traits),indent=2,allow_nan=False)+'\n')
