"""Reanalyse actual Stage129 and Stage121 archives, no new ecological records.
Goal known before acquisition. Randomized blind comparison matches mean cue count,
not per-encounter maximum. Region-level cost scenarios are illustrative.
"""
import argparse, csv, hashlib, io, json, math, statistics as st, zipfile
from collections import defaultdict
from pathlib import Path
SHA129='1bee76215cdaf594162433bf53a7876f67fc1db0e17e78809930b8bfc302fa42'
SHA121='2c4f13aed29d331488c3225a742a97327ce2d39f4bdf42c19e39bf90186c3a6a'
COSTS=(0.,.05,.10,.20)
GOALS=('nectar','pollen')

def checked(path,sha,member):
    if hashlib.sha256(path.read_bytes()).hexdigest()!=sha: raise ValueError('archive hash mismatch')
    with zipfile.ZipFile(path) as z:return z.read(member)

def allocation(sn,sp,c):
    # Loss units normalized by each goal's reference. Equal goal probabilities.
    # Goal-aware: tube for nectar, none for pollen, specified from Stage129.
    aware=1-(sn-c)/2
    blind_random=1-(sn+sp)/4+c/2
    common_none=1.;common_tube=1-(sn+sp)/2+c
    oracle=min(common_none,common_tube)
    gain=min((sn-c)/2,(c-sp)/2)
    assert math.isclose(gain,oracle-aware,abs_tol=1e-12)
    assert math.isclose(blind_random-aware,(sn-sp)/4,abs_tol=1e-12)
    return {'aware_risk':aware,'random_blind_risk':blind_random,'best_common_risk':oracle,
            'same_mean_budget_gain':(sn-sp)/4,'gain_vs_best_common':gain,
            'strict_window':sp<c<sn,'window_width':max(0.,sn-sp),
            'nonnegative_cost_lower':max(0.,sp),'nonnegative_cost_upper':sn if sn>max(0.,sp) else None}

def fold_decomposition(d):
    if d['complete_three_cue_species']!=82: raise ValueError('stage129 count drift')
    out={}
    for group,result in d['results'].items():
        out[group]={}
        for mode,rec in result['modes'].items():
            cost=float(mode.rsplit('_',1)[1]) if mode.startswith('optional_cost_') else 0.
            rows=[]
            for f in rec['folds']:
                pred={t:(f['goal_prediction_losses'][t]['shared']-f['goal_prediction_losses'][t]['aware'])/2 for t in GOALS}
                count={t:(f['shared_cue_count']-len(f['goal_cues'][t]))/2 for t in GOALS}
                gain=sum(pred.values())+cost*sum(count.values())
                assert math.isclose(gain,f['gain'],abs_tol=1e-10)
                rows.append({'fold':f['fold'],'n':f['n'],'nectar_prediction_gain':pred['nectar'],'pollen_prediction_gain':pred['pollen'],
                             'cue_cost_gain':cost*sum(count.values()),'cue_count_gain':sum(count.values()),'gain':gain,
                             'goal_cues':f['goal_cues'],'shared_cues':f['shared_cues']})
            n=sum(x['n'] for x in rows)
            summary={k:sum(x[k]*x['n'] for x in rows)/n for k in ('nectar_prediction_gain','pollen_prediction_gain','cue_cost_gain','cue_count_gain','gain')}
            assert math.isclose(summary['gain'],rec['gain'],abs_tol=1e-10)
            summary['folds']=rows;out[group][mode]=summary
    return out

def block_summary(rows,key):
    groups=defaultdict(list)
    for r in rows:groups[r['block']].append(r[key])
    blocks={k:st.mean(v) for k,v in sorted(groups.items())}
    vals=list(blocks.values());loo=[st.mean(vals[:i]+vals[i+1:]) for i in range(len(vals))] if len(vals)>1 else []
    return {'regions':len(rows),'blocks':len(vals),'region_median':st.median(r[key] for r in rows),'positive_regions':sum(r[key]>1e-12 for r in rows),'equal_block_mean':st.mean(vals),'positive_blocks':sum(v>1e-12 for v in vals),'block_means':blocks,'leave_one_block_out_minmax':[min(loo),max(loo)] if loo else None}

def macro(rows):
    out={}
    for lineage,n_expected in [('genus',19),('family',2)]:
        subset=[r for r in rows if r['cohort']=='paired' and r['lineage_excluded']==lineage and r['status']=='estimated_exploratory']
        if len(subset)!=n_expected or len({r['TDWG_L3'] for r in subset})!=n_expected:raise ValueError('stage121 support drift')
        out[lineage]={}
        for metric in ('transfer_skill_vs_training_mean','within_assemblage_pair_contrast_skill'):
            modes={}
            for c in COSTS:
                result=[]
                for r in subset:
                    sn=float(r['nectar_'+metric]);sp=float(r['pollen_'+metric]); a=allocation(sn,sp,c)
                    result.append({'region':r['TDWG_L3'],'block':r['source_geographic_block'],'n_species':int(r['n_test']),'nectar_skill':sn,'pollen_skill':sp,**a})
                modes[str(c)]={'same_mean_budget':block_summary(result,'same_mean_budget_gain'),'versus_region_hindsight_best_common':block_summary(result,'gain_vs_best_common'),'strict_window_regions':sum(r['strict_window'] for r in result),'rows':result}
            out[lineage][metric]=modes
    return out

def run(a,b):
    d=json.loads(checked(a,SHA129,'stage129_goal_conditioned.json'))
    rows=list(csv.DictReader(io.StringIO(checked(b,SHA121,'stage121_regional_reward_transfer_summary.csv').decode())))
    if len(rows)!=432:raise ValueError('stage121 row count drift')
    return {'source_artifacts':{'stage129':{'id':15590391708,'sha256':SHA129},'stage121':{'id':15172455309,'sha256':SHA121}},'no_new_raw_observations':True,'same_source_species_recur_across_regions':True,'geographic_block_summaries_descriptive_not_independent':True,'goal_known_before_acquisition':True,'randomized_blind_mean_budget_not_pathwise_budget':True,'costs_hypothetical':True,'pair_contrast_uses_test_centering_evaluation_only':True,'no_37_geographic_holdout':True,'fold_gain_decomposition':fold_decomposition(d),'regional_allocation':macro(rows)}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('stage129',type=Path);p.add_argument('stage121',type=Path);p.add_argument('out',type=Path);a=p.parse_args();r=run(a.stage129,a.stage121);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n')
