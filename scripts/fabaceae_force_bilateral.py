"""Source-stratified force extension. No inferred bee strength or genus filling.
European and Argentine source-local analyses are kept distinct.
"""
from pathlib import Path
import json, collections
import pandas as pd
import numpy as np
# Published Table 4: Córdoba & Cocucci (2011), doi:10.1093/aob/mcr196.
# Escape-door maximum; morphospecies stay local, never assigned to an exact species.
bee_records=[
('apis mellifera',26.26,3.89,10,True),
('bombus bellicosus',253.03,41.67,7,True),
('bombus morio',236.52,47.11,11,True),
('bombus opifex',243.20,68.90,11,True),
('xylocopa ordinaria',420.85,190.60,9,True),
('xylocopa augusti',582.24,None,1,True),
('anthidium sp. A',66.08,14.11,7,False),
('megachile sp.',62.01,13.80,11,False)]
# Fig.3 digitized from published graph; baseline y=1067, 60mN tick y=776.
# Approximate SDs and means, +/-1mN digitization sensitivity, not exact table values.
plant_records=[
('spartium junceum',48.2,7.8),('lathyrus odoratus',37.7,8.0),
('collaea argentina',33.0,6.2),('desmodium uncinatum',15.7,3.1),
('tipuana tipu',8.0,4.7),('galactia latisiliqua',3.9,1.7)]
# Table 4 nonblank cells; unspecified combinations NOT assumed absences.
P,R,N='pollinator','robber','nonvisitor'
links={
'apis mellifera': ['R','N','N','N','N','P'],
'bombus bellicosus':['P','N','','','P',''],
'bombus morio':['','','','','','P'],
'bombus opifex':['P','P','','','',''],
'xylocopa ordinaria':['P','N','','','N',''],
'xylocopa augusti':['N','N','','','P',''],
'anthidium sp. A':['P','N','','','N',''],
'megachile sp.':['P','P','','P','P','']}
order=['collaea argentina','desmodium uncinatum','galactia latisiliqua','lathyrus odoratus','spartium junceum','tipuana tipu']
source='10.1093/aob/mcr196'
bd=pd.DataFrame(bee_records,columns=['species','force_mn','sd_mn','n','exact_species'])
bd['source']=source;bd['protocol']='escape_door_max';bd['locator']='Table 4'
# Separate behavioral assay, not pooled with escape door (Reith et al. 2006).
alt=pd.DataFrame([('apis mellifera',14,7.4,'worker'),('bombus terrestris',24.6,14.8,'worker'),('bombus terrestris',46.8,25.5,'queen')],columns=['species','force_mn','sd_mn','caste'])
alt['source']='Reith et al. 2006; reported in Training experiments with Bombus terrestris and Apis mellifera on artificial Salvia flowers (2015)';alt['protocol']='foraging_push';alt['use']='separate assay; no pooled estimate'
pd0=pd.DataFrame(plant_records,columns=['species','force_mn','sd_mn'])
pd0['source']=source;pd0['protocol']='flower_operative_strength';pd0['locator']='Fig 3; approximate digitization +/-1 mN'
ld=pd.DataFrame([(b,p,{'P':P,'R':R,'N':N}[s]) for b,st in links.items() for p,s in zip(order,st) if s],columns=['bee','plant','status'])
ld['source']=source;ld['locator']='Table 4'
dest=Path('/tmp/fabaceae_force_bilateral');dest.mkdir(exist_ok=True)
for name,df in [('bee_escape_force',bd),('bee_foraging_force',alt),('plant_opening_force',pd0),('source_local_links',ld)]:
    df.to_csv(dest/(name+'.csv'),index=False)
def local_panel():
    d=ld.merge(bd[['species','force_mn','sd_mn','n','exact_species']],left_on='bee',right_on='species').drop(columns='species')
    d=d.merge(pd0[['species','force_mn','sd_mn']],left_on='plant',right_on='species',suffixes=('_bee','_plant')).drop(columns='species')
    d['margin']=d.force_mn_bee-d.force_mn_plant
    modes={}
    for mode in ['all','noBombus','noBombus_exact_replicated']:
        q=d.copy()
        if mode!='all':q=q[~q.bee.str.startswith('bombus ')]
        if mode.endswith('replicated'):q=q[q.exact_species & q.n.ge(2)]
        n={}
        for eps in [-1.,0.,1.]:
            k=q.assign(above=q.margin.ge(eps))
            n[str(eps)]=pd.crosstab(k.status,k.above).reindex(index=[P,R,N],columns=[False,True],fill_value=0).values.tolist()
        # Loss simulations for the explicitly observed P links only:
        # removal in descending source measured force, no substitution by NV or R.
        # An unvisited but strong species is a candidate, not validated replacement.
        pos=q[q.status.eq(P)]
        plants=sorted(pos.plant.unique())
        bees=sorted(pos.bee.unique(),key=lambda b:-float(bd.loc[bd.species.eq(b),'force_mn'].iloc[0]))
        losses=[]
        for k in range(1,len(bees)+1):
            removed=set(bees[:k]);lost=[p for p in plants if not set(pos.loc[pos.plant.eq(p),'bee'])-removed]
            losses.append(dict(removed=sorted(removed),lost_observed_hosts=lost,fraction=len(lost)/len(plants)))
        modes[mode]=dict(pairs=len(q),plants=q.plant.nunique(),bees=q.bee.nunique(),counts=n,
            all_plant_roster=sorted(q.plant.unique()),plants_with_observed_pollinator=plants,
            observed_pollinators={p:sorted(pos.loc[pos.plant.eq(p),'bee']) for p in plants},
            strong_nonvisitors=int(((q.status==N)&(q.margin>1)).sum()),loss_by_force=losses)
    d.to_csv(dest/'source_local_margins.csv',index=False)
    return modes
result={'local':local_panel(),'local_design':'Descriptive same-study threshold and removal, no phylogenetic inference; loss of recorded pollination links, not measured reproductive loss',
        'local_threshold': 'counts columns below/above force margin; rows pollinator/robber/nonvisitor; +/-1mN digitization',
        'source_notes':['Córdoba & Cocucci (2011) Fig 3 Galactia digitized ~3.9mN although prose range differs; use +/-1mN digitization sensitivity, no exact mean claim',
                         'Escape-door force, foraging pushes, and floral force are not interchangeable protocols. No pooling.',
                         'No exact European species assigned to Argentine morphospecies. No extrapolation from body size.']}
print('LOCAL',json.dumps(result['local']),flush=True)
# Zhao et al. 2025 doi:10.3390/plants14111568, Fig.5A–E.
# Direct source figure obtained with separate Actions recovery run 51887718383.
# Digitized orange mean lines in panel A at x=842..2025 pixels, y=45 (40mN) and 741 (5mN).
# All panels share the same insect measurements; one record/species, not five replicates.
zhoa_names=['anthophora aeneiventris','anthophora agama','anthophora finitima','bombus kashmirensis','bombus impetuosus','bombus bicoloratus','bombus waltoni','bombus lantschouensis','apis mellifera','megachile sculpturalis','megachile rotundata','megachile manchuriana','megachile lagopoda','anthophora fulvitarsis','apis cerana','eristalis tenax','ichneumon sp.']
zhao_y=[491,515,543.5,247.5,282,292.5,304,378,388,401,415,453,470,508.5,625,654,662]
zc=pd.DataFrame({'species':zhoa_names,'mean_pixel_y':zhao_y,'force_mn':[round(40-(v-45)*35/(741-45),1) for v in zhao_y]})
zc['source']='10.3390/plants14111568';zc['protocol']='escape_baffle_max';zc['locator']='Fig5A orange mean; digitized +/-0.3mN'
zc['figure_sha256']='f51963bd47e7fe6b78e16383300de7b8ccce09c45407672ce3b26a22ed20ba79'
zc['exact_bee']=~zc.species.str.startswith(('eristalis ','ichneumon '))
zp={'sophora flavescens':12.59,'astragalus galactites':15.92,'vicia bungei':20.25,'oxytropis ochrantha var. longisepala':13.23,'thermopsis lanceolata':18.62}
zvisit={
'sophora flavescens':zhoa_names[:3],
'astragalus galactites':['apis mellifera','megachile sculpturalis','megachile manchuriana'],
'vicia bungei':['bombus kashmirensis','bombus impetuosus','bombus lantschouensis'],
'oxytropis ochrantha var. longisepala':['megachile lagopoda','bombus bicoloratus','anthophora fulvitarsis'],
'thermopsis lanceolata':['bombus bicoloratus','bombus waltoni','megachile sculpturalis']}
zd=pd.DataFrame([(p,b,b in vv,f) for p,vv in zvisit.items() for b,f in zip(zc.species,zc.force_mn)],columns=['plant','bee','pollinator','force_mn'])
zd['opening_mn']=zd.plant.map(zp);zd['margin']=zd.force_mn-zd.opening_mn
zc.to_csv(dest/'zhao2025_bee_force_digitized.csv',index=False)
zd.to_csv(dest/'zhao2025_local_links.csv',index=False)
from itertools import combinations
def loss_curve(q,plant_roster,bee_to_force,plantcol='plant',beecol='bee'):
    # Exact same number of removed observed pollinators for random baseline.
    pp={p:set(q.loc[q[plantcol].eq(p),beecol]) for p in plant_roster}
    bees=sorted(set().union(*pp.values()),key=lambda b:-bee_to_force[b])
    ans=[]
    for k in range(len(bees)+1):
        rm=set(bees[:k]);lost=[p for p in pp if not pp[p]-rm]
        ref=[sum(v<=set(x) for v in pp.values())/len(pp) for x in combinations(bees,k)]
        ans.append(dict(k=k,removed=sorted(rm),lost=sorted(lost),fraction=len(lost)/len(pp),random_mean=float(np.mean(ref))))
    return ans
zresult={}
for mode in ['all','noBombus']:
    q=zd.copy()
    if mode=='noBombus': q=q[~q.bee.str.startswith('bombus ')]
    # Non-bee negative controls retained in raw artifact but bee-specific panel only.
    q=q[~q.bee.str.startswith(('eristalis ','ichneumon '))]
    pos=q[q.pollinator]
    zresult[mode]={'pairs':len(q),'plants':len(zp),'bee_taxa':int(q.bee.nunique()),
      'positive_pairs':int(q.pollinator.sum()),'positive_above_margin':int((q.pollinator & q.margin.ge(.3)).sum()),
      'nonvisitor_above_margin':int((~q.pollinator & q.margin.ge(.3)).sum()),
      'nonvisitor_below_margin':int((~q.pollinator & q.margin.le(-.3)).sum()),
      'near_threshold_pairs':int(q.margin.abs().lt(.3).sum()),
      'loss_curve_fixed_all_plants':loss_curve(pos,sorted(zp),dict(zip(zc.species,zc.force_mn)))}
result['zhao2025']={'source': '10.3390/plants14111568','modes':zresult,
 'note':'Fig5 blue box=pollinator, green=nonpollinator, digitized means +/-0.3mN; no inference of actual force distribution or equivalence to 2011 assay. Fixed five plant roster even when Bombus exclusion eliminates all recorded pollinators.'}
# Source-local additional geometry from Table 2 (lamina, not whole keel) and body mass Table 4.
locg=pd.DataFrame([('collaea argentina',19.98,8.71,23.99),('desmodium uncinatum',11.45,4.73,11.12),('galactia latisiliqua',8.57,3.12,8.08),('lathyrus odoratus',15.18,7.69,20.47),('spartium junceum',22.70,5.37,18.64),('tipuana tipu',14.62,4.67,23.19)],columns=['species','keel_lamina_length_mm','keel_lamina_width_mm','wing_lamina_length_mm'])
locg['source']=source;locg['locator']='Table 2; lamina only, distinct from whole keel'
locg.to_csv(dest/'cordoba2011_lamina.csv',index=False)
mass=dict(zip(bd.species,[104.97,436.07,254.37,239.54,643.43,812.4,68.71,83.27]))
bd['body_mass_mg']=bd.species.map(mass);bd.to_csv(dest/'bee_escape_force.csv',index=False)
# Include explicitly recorded Anthidium B link for all-pollinator baseline; no force recorded,
# so report conditional fixed roster of five measured-force hosts only for ranked removal.
for mode in ['all','noBombus']:
    q=ld[ld.status.eq(P)]
    if mode=='noBombus':q=q[~q.bee.str.startswith('bombus ')]
    plants0=sorted(q.plant.unique())
    result['local'][mode]['loss_random_comparison']=loss_curve(q,plants0,dict(zip(bd.species,bd.force_mn)))
    result['local'][mode]['loss_mass_comparison']=loss_curve(q,plants0,mass)
print('ZHAO',json.dumps(zresult),flush=True)

# Load existing pinned European data, trees and continuous measured traits unchanged.
# Execute only intake and helper definitions, not the preceding independent analysis.
base=Path('scripts/fabaceae_continuous_mechanics.py').read_text()
marker="out['continuous_panels']={}"
assert base.count(marker)==1
# Separate namespace to protect source tables from variable names in the base script.
import sys
ns={'__name__':'__main__','__file__':'scripts/fabaceae_continuous_mechanics.py'}
exec(compile(base.split(marker)[0],'scripts/fabaceae_continuous_mechanics.py','exec'),ns)
names,bs,pt,sites,mouth,pred,base_pred=[ns[x] for x in ['names','bs','pt','sites','mouth','pred','base_pred']]
obs=set().union(*(set(p) for p in sites.values()))
# Exact match only; imported from other geographic settings is a transfer sensitivity.
plant_force={**base_pred['opening_force_heterogeneous'],**dict(zip(pd0.species,pd0.force_mn))}
plant_fields={**{k:base_pred[k] for k in ['keel_length','keel_aspect','wing_keel_ratio','nectar_depth']},'opening_force':plant_force}
joint_plants=set.intersection(*(set(v) for v in plant_fields.values()))
plant_detail={p:{k:v.get(p) for k,v in plant_fields.items()} for p in sorted(set(plant_force)&obs)}
bf=bd[bd.exact_species & bd.n.ge(2)].set_index('species').force_mn.to_dict()
force_zhao=zc[zc.exact_bee].set_index('species').force_mn.to_dict()
# Separate source-specific measurements; coverage union only, no numerical pooling.
force_species_union=set(bf)|set(force_zhao)
gen=lambda x:x.split()[0].lower()
result['europe']={'source_pins':ns['out']['source'],'plant_tree_sha':ns['out']['plant_sha'],'bee_tree_sha':ns['out']['bee_sha'],
    'plant_force_observed':plant_detail,'plant_force_tree':sorted(set(plant_force)&obs&set(pt)),
    'all_plant_traits_exact_tree_network':sorted(joint_plants&obs&set(pt)),
    'plant_traits_individually':{k:len(set(v)&obs&set(pt)) for k,v in plant_fields.items()},
    'modes':{}}
for mode in ['all','noBombus']:
    ix=[i for i in bs if mode=='all' or gen(names[i])!='bombus']
    forceix={i for i in ix if names[i] in force_species_union}
    tongueix={i for i in ix if names[i] in mouth}
    jointix=forceix&tongueix
    counts={}
    for label,plants0 in [('force',set(plant_force)&set(pt)),('joint',joint_plants&set(pt))]:
        rows=[]
        for w,pl in sites.items():
            pool=set().union(*(set(a) for a in pl.values()))&set(ix)
            for p,a0 in pl.items():
                if p not in plants0:continue
                a=set(a0)&set(ix)
                if not a:continue
                rows.append(dict(web=list(map(str,w)),plant=p,visitors=len(a),
                    force_n=len(a&forceix),joint_n=len(a&jointix),force_species=sorted(names[i] for i in a&forceix),
                    joint_species=sorted(names[i] for i in a&jointix),
                    web_joint_n=len(pool&jointix),web_n=len(pool)))
        good=[r for r in rows if r['joint_n']>=2 and r['joint_n']/r['visitors']>=.5 and r['web_n']>=5 and r['web_joint_n']/r['web_n']>=.5]
        wcnt=collections.Counter(tuple(r['web']) for r in good)
        common=[r for r in good if wcnt[tuple(r['web'])]>=2]
        counts[label]={'all_rows':len(rows),'rows_with_force':sum(r['force_n']>0 for r in rows),'rows_with_joint':sum(r['joint_n']>0 for r in rows),
                       'rows_ge2_joint':sum(r['joint_n']>=2 for r in rows),'same_web_eligible_rows':len(common),
                       'same_web_eligible_plants':sorted({r['plant'] for r in common}),
                       'same_web_eligible_webs':len({tuple(r['web']) for r in common}), 'records':rows}
    result['europe']['modes'][mode]={'force_exact_tree_network':sorted(names[i] for i in forceix),'force_source_2011':sorted(b for b in bf if b in {names[i] for i in ix}),'force_source_2025':sorted(b for b in force_zhao if b in {names[i] for i in ix}),'force_and_tongue_exact_tree_network':sorted(names[i] for i in jointix),
         'foraging_force_separate_exact_tree_network':sorted(set(alt.species)&{names[i] for i in ix}),
         'coverage':counts}
# A pre-specified fail-closed gate for two-sided phylogenetic and multivariate fit.
# At least 8 plants, 4 plant genera and 4 independent studies, plus 8 bee species
# across at least 4 genera; only same-roster before/after rows, >=50% trait coverage.
# Do not use a force surrogate derived from ITD, or an alternative protocol.
r=result['europe']['modes']['noBombus']
nbee=len(r['force_and_tongue_exact_tree_network'])
nplant=len(r['coverage']['joint']['same_web_eligible_plants'])
result['europe']['model_gate']={'status':'insufficient_independent_joint_support' if nbee<8 or nplant<8 else 'requires_full_model',
 'nbee':nbee,'nplant':nplant,'min_bee':8,'min_plant':8,
 'note':'No force coefficient or two-sided phylogenetically controlled inference when gate fails; joint coverage requires all measured traits and shared webs.'}
(dest/'results.json').write_text(json.dumps(result,allow_nan=False,indent=2))
print('EUROPE',json.dumps({k:v for k,v in result['europe'].items() if k!='modes'}),flush=True)
for m,v in result['europe']['modes'].items():
    print('EUROPE MODE',m,json.dumps({**{k:a for k,a in v.items() if k!='coverage'},'coverage':{k:{a:b for a,b in p.items() if a!='records'} for k,p in v['coverage'].items()}}),flush=True)
