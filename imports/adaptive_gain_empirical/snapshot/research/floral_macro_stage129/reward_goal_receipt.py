"""Descriptive replay of archived Stage120 held-out losses, not fresh CV.
Cost per feature is illustrative, in units of each target's no-cue MSE.
The common comparator is the hindsight best among recorded fixed policies.
The target-aware policy (tube for nectar, none for pollen) is fixed using
already-known evidence; this is not independent confirmation.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path

SHA = 'd2699b1fded51adab805b3657bff5434bbde19565686f2421fd348ab7dcea381'
COST = {'no_cue':0,'symmetry':1,'tube':1,'symmetry_tube_joint':2,'symmetry_tube_routed':2}

def compare(d, c=.1, q=.5):
    if not 0<=q<=1 or c<0: raise ValueError('invalid mixture or cost')
    risk={t:{k:d[t]['mse'][k]/d[t]['mse']['no_cue'] for k in COST} for t in ('nectar','pollen')}
    a=q*(risk['nectar']['tube']+c)+(1-q)*risk['pollen']['no_cue']
    common={k:q*risk['nectar'][k]+(1-q)*risk['pollen'][k]+c*v for k,v in COST.items()}
    b=min(common,key=lambda k:(common[k],k))
    lo=0.;hi=float('inf');possible=True
    # Strictly favorable iff every common-policy minus aware line is positive.
    for k,v in COST.items():
        intercept=q*(risk['nectar'][k]-risk['nectar']['tube'])+(1-q)*(risk['pollen'][k]-1)
        slope=v-q
        if slope>0:lo=max(lo,-intercept/slope)
        elif slope<0:hi=min(hi,-intercept/slope)
        elif intercept<=0:possible=False
    interval=[lo,hi if hi<float('inf') else None] if possible and lo<hi else None
    return {'cost_per_cue':c,'nectar_task_fraction':q,'aware_risk':a,'best_common_policy':b,'best_common_risk':common[b],'common_minus_aware':common[b]-a,'all_common_risks':common,'strict_favorable_cost_interval_interior':interval,'target_specific_tube_skill':{t:1-risk[t]['tube'] for t in risk}}

def run(path):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=SHA:raise ValueError('source archive SHA mismatch')
    with zipfile.ZipFile(path) as z:d=json.loads(z.read('stage120_paired_reward.json'))
    if d['paired_morphology_and_rewards_n']!=82:raise ValueError('source matched count drift')
    out={'source_artifact_id':15089720778,'source_SHA256':SHA,'matched_species':82,'exploratory_hindsight_replay_not_fresh_training':True,'no_measured_cost_or_behavior':True,'groups':{}}
    for g,r in d['matched_cohort'].items():
        pooled=compare(r['outcomes']); folds=[{'fold':f['fold'],**compare(f)} for f in r['folds']]
        out['groups'][g]={'pooled':pooled,'folds':folds,'positive_folds':sum(f['common_minus_aware']>0 for f in folds)}
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('artifact',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.write_text(json.dumps(run(a.artifact),indent=2,sort_keys=True,allow_nan=False)+'\n')
