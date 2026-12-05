#!/usr/bin/env python3
"""Exact cognitive-stress species coverage and geographic measurement-design audit.
Recorded interactions are not abundance, true host availability, or effective pollination.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
from collections import Counter
import numpy as np
import pandas as pd
PINS={15585893260:'b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7',15823589589:'81b93ad798166140d02e6662510b774897c29cf9e4a39ef39a70485e9f9e8c4e',14595854235:'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90',14420920043:'4c0ab25596078be4b2aa35a254e42695fd260e1720864e173970aac8aa7db83a',15825989462:'9e1ccc3ee29314f312cbc31ed53c9762870e5a4a5a1ca3bd2b9f8dc39c55f646'}
LAT='region_sampling_latitude_mean';LON='region_sampling_longitude_mean';EPS=1e-12
K=4

def read(root,i,member,**kw):
    p=root/f'github-actions-artifact-{i}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==PINS[i]
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member),**kw)

def load(root):
    e=read(root,15585893260,'stage129_expanded_edges.csv.gz',compression='gzip',keep_default_na=False)
    t=read(root,15585893260,'stage129_single_trait_states.csv',keep_default_na=False)
    a=read(root,15823589589,'stage160_arms.csv');assert len(a)==66 and a.study_code.nunique()==21
    x=read(root,15825989462,'stage162_full_curve.csv');assert len(x)==330 and x.study_code.nunique()==21
    keys=['study_code','experiment_id','genus','species','task','exposure','stressor','treatment_id']
    assert set(map(tuple,a[keys].to_numpy()))==set(map(tuple,x[keys].to_numpy()))
    # Check full-curve upper endpoint rather than using it as a field parameter.
    q=x[x.threshold.eq(.75)].merge(a[keys+['upper']],on=keys,validate='1:1');assert np.allclose(q.observed_survival,q.upper,atol=EPS,rtol=0)
    assert len(e)==126659 and e.direct.sum()==56143 and len(t)==30670
    s=read(root,14595854235,'stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv',usecols=['TDWG_L3','original_fixed_geographic_split'])
    hold=set(s.loc[s.original_fixed_geographic_split.eq('holdout'),'TDWG_L3']);assert len(hold)==37
    c=read(root,14420920043,'stage87_original_global_TDWG3_NHM_WCVP_WorldClim_regions.csv',usecols=['TDWG_L3',LAT,LON]);assert c.TDWG_L3.is_unique
    block={r:(int((h+90)//30),int((l+180)//60)) for r,h,l in c.itertuples(index=False,name=None)}
    e=e[e.direct&e.source.ne('')&~e.region.isin(hold)].copy();assert len(e)==52741 and e.region.nunique()==142 and e.region.ne('').all()
    measured=set(a.species.str.lower());assert measured=={'apis cerana','apis mellifera','bombus impatiens','bombus terrestris'}
    both={k.lower() for k,g in a.groupby('species') if g.task.isin(['Appetitive visual','Aversive visual']).any() and g.task.isin(['Appetitive olfactory','Aversive olfactory']).any()}
    assert both=={'apis mellifera','bombus terrestris'}
    genus=set(a.genus.str.lower());panels={p:set(g.plant) for p,g in t.groupby('panel')};panels['joint']=panels['NHM_hue']&panels['NHM_tube'];assert len(panels['joint'])==3798
    panels={'all':None,**panels}
    return e,a,measured,both,genus,panels,block,hold

def roster(e):
    d=e[['region','plant','bee']].drop_duplicates();return d.groupby(['region','plant'],sort=True).bee.agg(set).to_dict(),d

def coverage(rosters,d,measured,both,genera):
    known={b for b in d.bee.unique() if b in measured};related={b for b in d.bee.unique() if b.split()[0] in genera}
    rows=[]
    for (r,p),s in rosters.items():
        k=s&measured;g=s&related;b=s&both
        assert k<=g and b<=k
        rows.append({'region':r,'plant':p,'partners':len(s),'known_partners':len(k),'genus_partners':len(g),'both_domains_partners':len(b),
            'known_any':int(bool(k)),'known_only':int(k==s),'mixed':int(bool(k) and k!=s),'unknown_only':int(not k),
            'genus_any':int(bool(g)),'genus_only':int(g==s),'both_domains_any':int(bool(b)),
            'known_fraction':len(k)/len(s),'genus_fraction':len(g)/len(s),'both_domains_fraction':len(b)/len(s)})
    x=pd.DataFrame(rows);assert len(x)>0 and (x.known_only+x.mixed+x.unknown_only==1).all()
    agg=x.drop(columns='plant').groupby('region').mean()
    q={'regions':len(agg),'plant_region_rosters':len(x),'distinct_links':len(d),'bee_species':d.bee.nunique(),'plant_species':d.plant.nunique(),'known_species_observed':len(known),'related_species_observed':len(related),
       'link_fraction_known':float(d.bee.isin(measured).mean()),'link_fraction_related':float(d.bee.isin(related).mean()),'link_fraction_both_domains':float(d.bee.isin(both).mean()),
       'plant_region_equal':x.drop(columns=['region','plant']).mean().to_dict(),'region_equal':agg.mean().to_dict(),
       'known_species_counts':{k:int(v) for k,v in d[d.bee.isin(measured)].bee.value_counts().items()}}
    # Marginal observed reach attributable uniquely to a measured species.
    q['leave_one_known_species_out_lost_rosters']={b:sum((s&measured)=={b} for s in rosters.values()) for b in sorted(known)}
    q['known_reach_partition']=dict(zip(['only_known','mixed','no_known'],[int(x.known_only.sum()),int(x.mixed.sum()),int(x.unknown_only.sum())]))
    return q,x

def choose(rosters,measured,k=K):
    # Equal region and equal plant roster within region. Candidate support:
    # at least two distinct training regions, excludes measured species.
    counts=Counter(r for r,p in rosters);weights={q:1/(len(counts)*counts[q[0]]) for q in rosters}
    hits={};ranges={}
    for q,ss in rosters.items():
        for b in ss-measured:hits.setdefault(b,set()).add(q);ranges.setdefault(b,set()).add(q[0])
    hits={b:s for b,s in hits.items() if len(ranges[b])>=2}
    assert len(hits)>=k
    def mass(s):return sum(weights[q] for q in sorted(s))
    degree=sorted(hits,key=lambda b:(-mass(hits[b]),b))[:k]
    uncovered={q for q,s in rosters.items() if not s&measured};sel=[];gains=[]
    for i in range(k):
        b=min((b for b in hits if b not in sel),key=lambda b:(-mass(hits[b]&uncovered),b));g=hits[b]&uncovered
        sel.append(b);gains.append(mass(g));uncovered-=g
    return {'greedy':sel,'degree':degree,'greedy_train_gains':gains,'eligible_species':len(hits)}

def score(rosters,measured,selected):
    rows=[]
    for (r,p),s in rosters.items():
        base=bool(s&measured);g=bool(s&set(selected['greedy']));d=bool(s&set(selected['degree']))
        rows.append({'region':r,'base':int(base),'greedy':int(base or g),'degree':int(base or d),'new_greedy':int(g and not base),'new_degree':int(d and not base)})
    return pd.DataFrame(rows).groupby('region').mean()

def self_test():
    r={('a','p'):{'known','x'},('a','q'):{'x','y'},('b','p'):{'known','x'},('b','q'):{'y'},('b','r'):{'x'}}
    p=choose(r,{'known'},k=1);assert p['greedy']==['y'] or p['greedy']==['x']
    v=score(r,{'known'},p);assert ((v.greedy-v.base-v.new_greedy).abs()<EPS).all()
    print('STAGE163_SELF_TEST_PASS',flush=True)

def run(root,out):
    self_test();e,a,measured,both,genera,panels,blocks,hold=load(root);out.mkdir(parents=True,exist_ok=True)
    summary={'source_pins':PINS,'excluded_holdout_ids':len(hold),'nonholdout_direct_rows':len(e),'nonholdout_regions':e.region.nunique(),'stress_species':sorted(measured),'separately_tested_visual_and_olfactory_species':sorted(both),'scopes':{},'no_cognition_value_assigned_to_field_species':True,'same_species_not_same_task_environment_or_individual':True,'not_true_pollination_or_local_cognition_measurement':True}
    detail=[];cv=[]
    for label,q in [('all_direct',e),('exclude_iNaturalist',e[e.source.ne('iNaturalist')])]:
        r,d=roster(q);s={};summary['scopes'][label]=s
        for panel,plants in panels.items():
            v=q if plants is None else q[q.plant.isin(plants)]
            rr,dd=roster(v);p,x=coverage(rr,dd,measured,both,genera);s[panel]=p
            # No individual or exact location data exported; regional aggregates only.
            z=x.drop(columns='plant').groupby('region').mean().reset_index();z['scope']=label;z['panel']=panel;detail.append(z)
        # New measurement design: retain the old holdout exclusions and choose
        # from other blocks, with no test data in species choice.
        sizes=d.groupby('region').agg(plants=('plant','nunique'),bees=('bee','nunique'))
        eligible=set(sizes.index[(sizes.plants>=10)&(sizes.bees>=5)])&set(blocks)
        rs={k:v for k,v in r.items() if k[0] in eligible};bs={blocks[k] for k in eligible};assert len(eligible)>0
        folds=[];records=[]
        for b in sorted(bs):
            train={k:v for k,v in rs.items() if blocks[k[0]]!=b};test={k:v for k,v in rs.items() if blocks[k[0]]==b}
            assert set(k[0] for k in train).isdisjoint(k[0] for k in test)
            if len({k[0] for k in train})<10:continue
            selected=choose(train,measured)
            folds.append({'block':str(b),'train_regions':len({k[0] for k in train}),'test_regions':len({k[0] for k in test}),**selected})
            v=score(test,measured,selected);v['block']=str(b);v['scope']=label;records.append(v.reset_index())
        z=pd.concat(records,ignore_index=True);z['gain_greedy_vs_degree']=z.greedy-z.degree
        cv.append(z);means=z.drop(columns=['region','block','scope']).mean();loo=[float(z.loc[z.block.ne(b),'gain_greedy_vs_degree'].mean()) for b in z.block.unique()]
        s['blocked_design']={'eligible_regions':len(eligible),'blocks':len(bs),'evaluated_regions':z.region.nunique(),'evaluated_blocks':z.block.nunique(),'means':means.to_dict(),'gain_positive_regions':int((z.gain_greedy_vs_degree>EPS).sum()),'gain_negative_regions':int((z.gain_greedy_vs_degree<-EPS).sum()),'delete_block_gain_range':[min(loo),max(loo)],'folds':folds,'full_data_priority_descriptive':choose(rs,measured),'status':'descriptive' if z.region.nunique()>=30 and z.block.nunique()>=8 else 'limited_support'}
    pd.concat(detail,ignore_index=True).to_csv(out/'stage163_region_coverage.csv',index=False)
    pd.concat(cv,ignore_index=True).to_csv(out/'stage163_blocked_design.csv',index=False)
    (out/'stage163.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print('STAGE163_RESULT',json.dumps(summary,allow_nan=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);a=p.parse_args();run(a.archives,a.outdir)
