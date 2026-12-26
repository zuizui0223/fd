"""Targeted direct-measurement bridge; source-local and European transfer stay separate."""
from pathlib import Path
import pandas as pd, numpy as np, requests, json, hashlib, io, zipfile, re, collections
dest=Path('/tmp/fabaceae_force_targeted_bridge');dest.mkdir(exist_ok=True)
# Rerun the unchanged pinned European inputs and previously digitized force data.
base=Path('scripts/fabaceae_force_bilateral.py').read_text()
marker="obs=set().union"
assert base.count(marker)==1
n={'__name__':'__main__','__file__':'scripts/fabaceae_force_bilateral.py'}
exec(compile(base.split(marker)[0],'scripts/fabaceae_force_bilateral.py','exec'),n)
names,bs,pt,sites,mouth,pred,base_pred=[n[x] for x in ['names','bs','pt','sites','mouth','pred','base_pred']]
obs=set().union(*(set(p) for p in sites.values()))
target={'apis mellifera','megachile lagopoda','megachile rotundata','megachile sculpturalis'}
sources={}
def get(url):
    r=requests.get(url,timeout=55,headers={'User-Agent':'fd scientific data audit/1.0'});r.raise_for_status()
    return r.content
def key(x):
    x=str(x).strip().lower().replace('_',' ')
    return x if re.fullmatch(r'[a-z-]+ [a-z-]+',x) else None
def norm(x):return re.sub('[^a-z0-9]','',str(x).lower())
# Direct Cariveau S1 primary species means; one confirmed exact species as fail-safe.
car=pd.DataFrame([['megachile sculpturalis',7.23,1]],columns=['species','proboscis_mm','n'])
try:
    url='https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0151482.s003'
    b=get(url);assert hashlib.sha256(b).hexdigest()=='ca24345d29e7a903aab31d2c2fdc6978ce01dca56c72e08036b5248422ed913e';sources['cariveau_xlsx']={'sha256':hashlib.sha256(b).hexdigest(),'url':url}
    a=pd.read_excel(io.BytesIO(b),header=None)
    a.to_csv(dest/'cariveau_source_audit.csv',index=False)
    # Explicit header identification, no inference from ITD or glossa alone.
    found=False
    for h in range(min(12,len(a))):
        hh=[norm(x) for x in a.iloc[h]]
        g=next((j for j,x in enumerate(hh) if x=='genus'),None)
        s=next((j for j,x in enumerate(hh) if x=='species'),None)
        t=next((j for j,x in enumerate(hh) if ('proboscis' in x or 'tonguelength' in x) and ('mean' in x or 'mm' in x)),None)
        if g is None or s is None or t is None:continue
        nn=next((j for j,x in enumerate(hh) if x in ('n','samplesize','total','totaln')),None)
        rows=[]
        for _,r in a.iloc[h+1:].iterrows():
            k=key(str(r.iloc[g])+' '+str(r.iloc[s]));v=pd.to_numeric(r.iloc[t],errors='coerce')
            if k and np.isfinite(v) and .05<=v<=50:rows.append([k,v,pd.to_numeric(r.iloc[nn],errors='coerce') if nn is not None else np.nan])
        z=pd.DataFrame(rows,columns=car.columns)
        if len(z)>=90 and np.isclose(z.loc[z.species=='megachile sculpturalis','proboscis_mm'].iloc[0],7.23,atol=.02):
            car=z;found=True;break
    sources['cariveau_xlsx']['parsed']=found
except Exception as e:sources['cariveau_xlsx']={'error':str(e)}
car['source']='10.1371/journal.pone.0151482 S1 Table; measured prementum+glossa'
car.to_csv(dest/'cariveau_measured.csv',index=False)
# Zurich source: inspect the original archive and workbook metadata. Explicit column selection only.
zur=pd.DataFrame(columns=['species','proboscis_mm','n'])
try:
    url='https://www.envidat.ch/dataset/d8e61f31-c2e5-4052-8784-b1624dfbfc40/resource/cef4a88c-0ef6-4327-a4a0-fc7d33b468e5/download/rejichacko_etal_2025_envidat.zip'
    b=get(url);assert hashlib.sha256(b).hexdigest()=='b1ea0dc54d0c6e33bfacb44d7285377ec3e113807cc945fc2dfbfcc3e534bcc9';sources['zurich']={'sha256':hashlib.sha256(b).hexdigest(),'url':url}
    z=zipfile.ZipFile(io.BytesIO(b))
    sources['zurich']['members']=[s for s in z.namelist() if s.endswith(('.csv','.xlsx'))]
    def member(suffix):return next(k for k in z.namelist() if k.lower().endswith('/'+suffix.lower()))
    v=pd.read_csv(io.BytesIO(z.read(member('individual_traits.csv'))))
    sources['zurich']['columns']=list(v.columns);sources['zurich']['nrows']=len(v)
    # Persist only data schema/aggregate (no personal site metadata).
    col={norm(c):c for c in v.columns}
    def pick(*choices):return next((col[x] for x in choices if x in col),None)
    sp=pick('taxon','species','taxonname','speciesname','taxonomicname','taxa')
    grp=pick('pollinatorgroup','group','insectgroup','taxongroup','order','taxonomicgroup')
    pre=pick('prementum','prementummm','prementumlength','prementumlengthmm','lengthprementum')
    glo=pick('glossa','glossamm','glossalength','glossalengthmm','lengthglossa')
    total=pick('proboscislength','proboscislengthmm','proboscis','proboscismm')
    sources['zurich']['selected']=[sp,grp,pre,glo,total]
    for c in v.columns:
        if v[c].dtype=='object':sources['zurich'].setdefault('categorical_examples',{})[c]=[str(x) for x in v[c].dropna().unique()[:10]]
    if sp and (total or (pre and glo)):
        # The actual archive has no group column in the trait table. Exact match to pinned bee-only network roster.
        mask=(v[sp].map(key).isin(set(names)))
        if grp:mask &= v[grp].astype(str).str.lower().isin(['bee','bees','hymenoptera: bees'])
        if mask.sum()>0:
            if not total and pre and glo:
                p=pd.to_numeric(v[pre],errors='coerce');g=pd.to_numeric(v[glo],errors='coerce')
                length=(p+g).where((p>0)&(g>0))
            else:length=pd.to_numeric(v[total],errors='coerce')
            q=pd.DataFrame({'species':v[sp].map(key),'proboscis_mm':length})[mask]
            q=q[q.proboscis_mm.between(.05,50)&q.species.notna()]
            zur=q.groupby('species').proboscis_mm.agg(proboscis_mm='median',n='size').reset_index()
    # Keep metadata schema in artifact for review if a parser requires another iteration.
    sources['zurich']['parsed_species']=len(zur)
    sources['zurich']['bee_filter']='exact binomial in pinned bee-only European network roster; reported combined proboscis length in mm' 
except Exception as e:sources.setdefault('zurich',{})['error']=str(e)
zur['source']='10.16904/envidat.676; individual measured, Zurich'
zur.to_csv(dest/'zurich_measured.csv',index=False)
# Original harmonized primary records from Ostwald et al. 2024, not a secondary subset.
ost=pd.DataFrame(columns=['species','proboscis_mm','n'])
try:
    url='https://zenodo.org/records/13366989/files/Sup%20Table%204%20Morphological%20Dataset%20Revised.csv?download=1'
    b=get(url);assert hashlib.md5(b).hexdigest()=='269dd1691695068817b218e395807c9d'
    try:o=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',low_memory=False)
    except UnicodeDecodeError:o=pd.read_csv(io.BytesIO(b),encoding='latin-1',low_memory=False)
    sources['ostwald']={'sha256':hashlib.sha256(b).hexdigest(),'rows':len(o),'url':url,'columns':list(o.columns)}
    typ=o.measurementType.astype(str).str.lower().str.strip()
    method=o.measurementMethod.astype(str).str.lower()
    unit=o.measurementUnit.astype(str).str.lower().str.strip()
    q=o[typ.str.contains('tongue|proboscis|glossa|prementum',regex=True)].copy()
    q['acceptedNameUsage']=q['verbatimAcceptedNameUsage']
    def ostkey(v):
        t=str(v).strip()
        a=key(t)
        if a and a.split()[1] not in ('sp','spp','cf','aff'):return a
        # Author-year suffix only, not a third species/subspecies epithet.
        m=re.fullmatch(r'([A-Z][a-z-]+ [a-z-]+) (?:\(?[A-Z][^0-9]*[12][0-9]{3}\)?)',t)
        return key(m.group(1)) if m else None
    q['species']=q.acceptedNameUsage.map(ostkey)
    q['value']=pd.to_numeric(q.measurementValue,errors='coerce')
    # Preserve an audit of method/definition, including target records excluded from strict intake.
    auditcols=['acceptedNameUsage','measurementType','measurementMethod','measurementUnit','measurementValue','associatedReferences','associatedReferencesID','recordLevel','valueSummary']
    q[q.species.isin(target)][auditcols].to_csv(dest/'ostwald_target_audit.csv',index=False)
    sources['ostwald']['measurement_types']=q.measurementType.value_counts().to_dict()
    sources['ostwald']['measurement_units']=q.measurementUnit.value_counts().to_dict()
    q.groupby(['measurementType','measurementMethod','associatedReferences'],dropna=False).size().rename('n').reset_index().to_csv(dest/'ostwald_definition_audit.csv',index=False)
    # Strict total proboscis measurement: explicit proboscis or explicit prementum AND glossa.
    direct=(typ.str.contains('proboscis')|((typ.str.contains('tongue'))&method.str.contains('prementum')&method.str.contains('glossa')))
    direct &= ~method.str.contains('estimate|predict|allometr|imput|categor',regex=True)
    mm=unit.isin(['mm','millimeter','millimetre','millimeters','millimetres'])
    x=q[direct.loc[q.index]&mm.loc[q.index]&q.value.between(.05,50)&q.species.notna()].copy()
    x[auditcols+['species','value']].to_csv(dest/'ostwald_strict_records.csv',index=False)
    # Equal weight per primary study before species median.
    per=x.groupby(['species','associatedReferences'],dropna=False).value.median().reset_index()
    ost=per.groupby('species').value.agg(proboscis_mm='median',n='size').reset_index()
    sources['ostwald']['strict_species']=len(ost)
except Exception as e:sources.setdefault('ostwald',{})['error']=str(e)
ost['source']='10.5281/zenodo.13366989, primary-source medians, explicit total only; n=studies'
ost.to_csv(dest/'ostwald_measured.csv',index=False)
# Primary previous protocol; add strictly source-labelled new measurements only if missing.
newmouth=mouth.copy()
for d in [car,zur,ost]:
    for row in d.itertuples():
        if row.species not in newmouth:newmouth[row.species]=float(row.proboscis_mm)
# Whole keel/wing estimates from PROTA: separately tagged approximate descriptive source.
# Force remains prior source-specific (no numeric pooling). Thimm p27-28 quotes unpublished Barry/Kutzmann:
# excluded from primary, a secondary-only feasibility sensitivity, not an actual new primary assay.
plant_force={**base_pred['opening_force_heterogeneous'],**dict(zip(n['pd0'].species,n['pd0'].force_mn))}
geo={k:dict(base_pred[k]) for k in ['keel_length','keel_aspect','wing_keel_ratio','nectar_depth']}
secondary_geo={'keel_length':15.,'keel_aspect':3.,'wing_keel_ratio':25/15}
sp2={'lathyrus sylvestris':25.0,'desmodium canadense':26.0}
pd.DataFrame([dict(species='vicia faba',keel_length_mm=15,keel_width_mm=5,wing_length_mm=25,quality='approximate described dimensions',source='https://plantuse.plantnet.org/en/Vicia_faba_(PROTA)')]).to_csv(dest/'vicia_geometry.csv',index=False)
pd.DataFrame([dict(species='lathyrus sylvestris',mean_mn=25,sd_mn=10,maximum_mn=40,quality='unpublished measurements quoted in Thimm 2008 p27–28, Barry; no primary dataset'),dict(species='desmodium canadense',mean_mn=np.nan,sd_mn=np.nan,maximum_mn=55,quality='26–55 mN range quoted in Thimm 2008 p28, Kutzmann; no primary dataset')]).to_csv(dest/'secondary_force_candidates.csv',index=False)
force_species=set(n['bd'].loc[n['bd'].exact_species & n['bd'].n.ge(2),'species'])|set(n['zc'].loc[n['zc'].exact_bee,'species'])
gen=lambda x:x.split()[0]
def audit(geom,force,mt):
    fields={**geom,'opening_force':force}
    allp=set.intersection(*(set(v) for v in fields.values()))&obs&set(pt)
    fp=set(force)&obs&set(pt)
    result={'plants_force':sorted(fp),'plants_joint':sorted(allp),'individual_plant_support':{k:len(set(v)&obs&set(pt)) for k,v in fields.items()},'modes':{}}
    for mode in ['all','noBombus']:
        ix={i for i in bs if mode=='all' or gen(names[i])!='bombus'}
        fi={i for i in ix if names[i] in force_species};ji={i for i in fi if names[i] in mt}
        rec=[]
        for w,pl in sites.items():
            pool=set().union(*(set(a) for a in pl.values()))&ix
            for p,a in pl.items():
                if p not in fp:continue
                aa=set(a)&ix
                if not aa:continue
                rec.append(dict(plant=p,web=list(map(str,w)),all_plant_traits=p in allp,nbee=len(aa),force_n=len(aa&fi),joint_n=len(aa&ji),web_n=len(pool),web_joint_n=len(pool&ji),joint_bees=sorted(names[i] for i in aa&ji)))
        good=[r for r in rec if r['all_plant_traits'] and r['joint_n']>=2 and r['joint_n']/r['nbee']>=.5 and r['web_n']>=5 and r['web_joint_n']/r['web_n']>=.5]
        wc=collections.Counter(tuple(r['web']) for r in good);g=[r for r in good if wc[tuple(r['web'])]>=2]
        result['modes'][mode]={'bee_force':sorted(names[i] for i in fi),'bee_force_tongue':sorted(names[i] for i in ji),'plant_rows_force':len(rec),'plant_rows_force_with_joint_bee':sum(r['joint_n']>0 for r in rec),'plant_rows_joint':sum(r['all_plant_traits'] for r in rec),'plant_rows_joint_with_joint_bee':sum(r['all_plant_traits'] and r['joint_n']>0 for r in rec),'same_web_eligible_rows':len(g),'same_web_eligible_plants':sorted({r['plant'] for r in g}),'records':rec}
    return result
old=audit(geo,plant_force,mouth)
new=audit(geo,plant_force,newmouth)
g2={k:dict(v) for k,v in geo.items()}
for k,val in secondary_geo.items():g2[k]['vicia faba']=val
vicia=audit(g2,plant_force,newmouth)
# L. sylvestris quoted mean only; D. canadense range not a mean and not used.
sec=audit(g2,{**plant_force,'lathyrus sylvestris':25.},newmouth)
out={'source_audit':sources,'new_measured_species':sorted(set(newmouth)-set(mouth)),'new_tree_network_species':sorted((set(newmouth)-set(mouth))&{names[i] for i in bs}),
     'target_tongues':{p:{'old':mouth.get(p),'new':newmouth.get(p),'cariveau':car.loc[car.species==p,'proboscis_mm'].tolist(),'zurich':zur.loc[zur.species==p,'proboscis_mm'].tolist(),'ostwald':ost.loc[ost.species==p,'proboscis_mm'].tolist()} for p in sorted(target)},
     'panels':{'old':old,'new_measured_tongue':new,'approximate_vicia_geometry':vicia,'secondary_force_sensitivity':sec}}
# Explicitly report if gate unavailable rather than substituting sizes as forces.
out['gate']='insufficient_independent_joint_support' if len(vicia['modes']['noBombus']['same_web_eligible_plants'])<8 or len(vicia['modes']['noBombus']['bee_force_tongue'])<8 else 'requires_full_model'
(dest/'results.json').write_text(json.dumps(out,indent=2,allow_nan=False))
print('RESULT',json.dumps({k:v for k,v in out.items() if k!='panels'}),flush=True)
for k,p in out['panels'].items():print(k,json.dumps({**{a:b for a,b in p.items() if a!='modes'},'modes':{m:{a:b for a,b in c.items() if a!='records'} for m,c in p['modes'].items()}}),flush=True)
# Parallel partial estimand, not the force model: test whether geometry/depth explains
# redundancy and simulated size-selective loss using the expanded actual mouthpart roster.
# Same fixed-support networks and excluded-genus rule in the existing continuous panel;
# run size-only and joint morphology on the same newly measured bee roster.
ns=n['ns']
cb=Path('scripts/fabaceae_continuous_mechanics.py').read_text()
mk="out['continuous_panels']={}"
tail=mk+cb.split(mk)[1]
tail=tail.replace("for panel in ('size_all','size_measured','joint_measured'):","for panel in ('size_measured','joint_measured'):")
tail=tail.replace("Path('/tmp/fabaceae_continuous_mechanics.json')","Path('/tmp/fabaceae_force_targeted_bridge/partial_morphology_results.json')")
ns['mouth']=newmouth
ns['pred']={k:dict(v) for k,v in pred.items() if k in ('keel_length','keel_aspect','wing_keel_ratio','nectar_depth')}
ns['predictors']=set().union(*(set(v) for v in ns['pred'].values()))
exec(compile(tail,'scripts/fabaceae_continuous_mechanics.py::partial_morphology','exec'),ns)
