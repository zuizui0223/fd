#!/usr/bin/env python3
"""Frozen prior swap cohorts: deterministic BeeIT duplicate-feature control."""
import argparse,json,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_measured_sources'))
from keasar_nonimputed import read,graphs,train,fit,group
MODES=('author_group_holdout','plant_species_disjoint','strict_genus')
def fitpen(X,w,lam):
    rms=np.sqrt(w@(X*X));rms=np.where(rms>1e-12,rms,1.);A=X/rms
    if A.shape[1]==1 or np.allclose(A,A[:,[0]],rtol=0,atol=1e-12):
        k=A.shape[1];a=A[:,0];c=brentq(lambda v:float((-w*expit(-v*a))@a+lam*v/k),-1000,1000,xtol=1e-13)
        return np.full(k,c/k)/rms
    return fit(X,w)
def run(path):
    e,p,b,a=read(path);g=graphs(e,p,b);assert len(g)==285
    out={}
    for mode in MODES:
        bank=defaultdict(list);err=0.;sites=0
        for key,t in g.items():
            tr=train(g,key,mode)
            if tr is None:continue
            X,w=tr;T=t['X'];wt=t['w'];x=X[:,[0]];v=T[:,[0]]
            duplicate=np.column_stack([x[:,0],.96*x[:,0]]);dv=np.column_stack([v[:,0],.96*v[:,0]])
            z0=v@fitpen(x,w,.02);z1=dv@fitpen(duplicate,w,.02);zh=v@fitpen(x,w,.01);zr=T[:,:2]@fitpen(X[:,:2],w,.02)
            err=max(err,float(np.max(abs(z1-zh))))
            bank[group(key[0])].append([float(wt@np.logaddexp(0,-z)) for z in [z0,z1,zh,zr]]);sites+=1
        means=np.mean([np.mean(z,axis=0) for z in bank.values()],axis=0)
        assert err<1e-10
        out[mode]={'sites':sites,'groups':len(bank),'itd_loss':float(means[0]),'synthetic_beeit_both_loss':float(means[1]),'half_penalty_itd_loss':float(means[2]),'reported_length_both_loss':float(means[3]),'synthetic_increment':float(means[0]-means[1]),'reported_increment':float(means[0]-means[3]),'max_duplicate_vs_half_penalty_margin_error':err}
    return {'source_audit':a,'results':out,'same_family_swap_beeit_log_slope':.96,'no_new_information':True,'not_reconstruction_of_every_reported_estimate':True}
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=Path);a.add_argument('out',type=Path);p=a.parse_args();z=run(p.source);p.out.parent.mkdir(parents=True,exist_ok=True);p.out.write_text(json.dumps(z,indent=2)+'\n');print('BEEIT_DUPLICATE_CONTROL',json.dumps(z['results']),flush=True)
