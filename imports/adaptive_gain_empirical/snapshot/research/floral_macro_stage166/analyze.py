#!/usr/bin/env python3
"""Separate bird-network analysis; exact source-defined categories, no imputation."""
import argparse,collections,csv,hashlib,html,io,json,math,re,sys,traceback,zipfile
from pathlib import Path,PurePosixPath
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage165'))
import intake
from intake import name,table,sha,meta,zenodo,inspect,load,historical,SOURCE
from joint_core import subset_unions,observed,reference,group_counts,self_test,EPS
ID=15913290606
PIN='4d62fa4e2a29e1ed6de40740823dbc9938f86529bf3aabbb97848cb1f2664bb6'
BIRD_PINS={
'networkMetadata.csv':'80e4c572de8ddb6110dbb3789e956fe69d991f07d8d3142b9bef6dc4b3617359',
'1_networks.zip':'18a7a5e42d0dfe0a32858bdd4569d7bb3b66b0567249f8ec51aa565584a55622',
'hummingbirdTraits.csv':'f9137be677f9496ca68c27b625ad310eda02da1ccb43aadba7107e674378ebdc',
'plantTraitsIntroduced.csv':'593c59de8e6a5bb365935fb3bb7fe0cf35fb8364e7a4b375fc91e4188d181991',
'Fig 2. PlantTraitsCorrelations.R':'008bdfd676c7c0277ff9ed86c41d63294a9b620397b32dc125c5a696afe37d6b',
'Fig 1. MapStudyRegion.R':'eac0f7000b0b6088848bd1d5a72325bebf71211d0d8b37f2bdb77fdd8fcd5f13',
'Fig 3. PlantTraitsRegion.R':'7b6183831a1e48d882b56ea92955c1cda2e2dfe3077e93354a7bdc5fdc5a40f0',
'Fig 4. PlantTraitsHummerFctlDiv.R':'3c962527107571c57e185ed9eb4d8298890bccaa41d56209887bb906e7b2a1df'}
PART=('joint','same_receiver_split','different_receiver_split','missing_marginal')
MISSING={'','na','nan','n/a','null','none'}
def labels(x):
    return str(x).strip().casefold()
def network_id(x):
    s=PurePosixPath(str(x).strip()).stem.casefold()
    return re.sub(r'[^a-z0-9]+','_',s).strip('_')
def colour(x):
    s=labels(x).replace('_',' ').replace('-',' ')
    # Published paper defines One/white, Two/half red, Three/red.
    # These codes are syndrome categories, not NHM hue labels.
    mp={'one':0,'1':0,'1.0':0,'white':0,'two':1,'2':1,'2.0':1,'half red':1,
        'three':2,'3':2,'3.0':2,'red':2}
    return mp.get(s)
def numeric(s,positive=False,upper=None):
    z=s.astype(str).str.strip();v=pd.to_numeric(z,errors='coerce')
    ok=v.notna()&np.isfinite(v)
    if positive:ok&=v.gt(0)
    else:ok&=v.ge(0)
    if upper is not None:ok&=v.le(upper)
    return v.where(ok),{'nonmissing_source':int((~z.str.casefold().isin(MISSING)).sum()),'valid':int(ok.sum()),'nonmissing_unadmitted':int((~z.str.casefold().isin(MISSING)&~ok).sum())}
def local_audit(root):
    p=root/f'github-actions-artifact-{ID}.zip';assert sha(p.read_bytes())==PIN
    with zipfile.ZipFile(p) as z:d=json.loads(z.read('stage165_hummingbirds.json'))['new_source']
    assert d['record_id']==16760450 and d['verified_top_level_files']==8
    for k,h in BIRD_PINS.items():assert d['file_pins'][k]['sha256']==h
    q={k:v for k,v in d['schemas'].items() if k.startswith('1_networks.zip/1_networks/') and k.endswith('.csv')}
    assert all(v['status']=='schema' for v in q.values())
    out={'matrices':len(q),'plant_row_incidence':sum(v['rows'] for v in q.values()),
        'receiver_column_incidence':sum(v['column_count']-1 for v in q.values()),
        'unfiltered_m5_size_ceiling':sum(v['rows']>=5 and v['column_count']>=6 for v in q.values()),
        'unfiltered_m2_size_ceiling':sum(v['rows']>=5 and v['column_count']>=3 for v in q.values()),
        'distinct_literal_receiver_headers':len({s for v in q.values() for s in v['columns'][1:]}),
        'metadata_rows':d['schemas']['networkMetadata.csv']['rows'],'trait_rows':d['schemas']['plantTraitsIntroduced.csv']['rows']}
    assert list(out.values())==[103,1928,747,70,92,182,106,1031],out
    return out
def prepare(files):
    p=table(files['plantTraitsIntroduced.csv']);b=table(files['hummingbirdTraits.csv']);meta=table(files['networkMetadata.csv'])
    assert (len(p),len(b),len(meta))==(1031,181,106)
    assert {'family','species','colorcode','corolla','nectar','introduced','speciesold'}<=set(p)
    assert {'species','family'}<=set(b) and {'network','reference','region','country','latitude','longitude'}<=set(meta)
    p['name']=p.species.map(name);b['name']=b.species.map(name)
    dp=set(p.loc[p.name.notna()&p.name.duplicated(keep=False),'name'])
    db=set(b.loc[b.name.notna()&b.name.duplicated(keep=False),'name'])
    p['colour']=p.colorcode.map(colour)
    p['length'],lc=numeric(p.corolla,positive=True)
    p['reward'],rc=numeric(p.nectar,upper=100)
    raw={'plant_rows':len(p),'bird_rows':len(b),'plant_lexical_species':int(p.name.nunique()),'bird_lexical_species':int(b.name.nunique()),
        'duplicate_plant_name_keys':len(dp),'duplicate_bird_name_keys':len(db),
        'source_colour_labels':p.colorcode.value_counts().head(30).to_dict(),'introduced_labels':p.introduced.value_counts().head(20).to_dict(),
        'length_value_audit':lc,'reward_value_audit':rc,'source_region_labels':meta.region.value_counts().to_dict(),
        'source_reference_labels':int(meta.reference.nunique())}
    p=p[p.name.notna()&~p.name.isin(dp)&~p.family.map(labels).isin(MISSING)].copy().set_index('name',verify_integrity=True)
    b=b[b.name.notna()&~b.name.isin(db)].copy().set_index('name',verify_integrity=True)
    assert p.index.is_unique and b.index.is_unique
    p['genus']=[labels(f)+'|'+s.split()[0] for s,f in zip(p.index,p.family)]
    # Fixed global cut points for each numerical trait, before network
    # restriction; no network- or region-specific bin fitting.
    cuts={}
    for x in ('length','reward'):
        vv=p[x].dropna();cut=np.unique(np.quantile(vv,[.25,.5,.75]));assert len(cut)>=1
        p[x+'_class']=np.where(p[x].notna(),np.digitize(p[x],cut),np.nan)
        cuts[x]={'cuts':cut.tolist(),'source_values':len(vv),'observed_min':float(vv.min()),'observed_max':float(vv.max())}
    p['colour_class']=p.colour
    pair=p.dropna(subset=['colour_class','length_class'])
    triple=p.dropna(subset=['colour_class','length_class','reward_class'])
    raw.update(cuts=cuts,admitted_plant_names=len(p),admitted_bird_names=len(b),pair_carrier_species=len(pair),triple_carrier_species=len(triple),
               unknown_nonmissing_colour_code_rows=int((p.colour.isna()&~p.colorcode.map(labels).isin(MISSING)).sum()),
               source_defined_plant_traits_not_same_specimen=True)
    # Old author aliases are diagnostic only. Never create a join from them.
    aliases=set(p.speciesold.map(name).dropna())
    return p,b,meta,pair,triple,aliases,raw
def matrix(raw):
    txt=raw.decode('utf-8-sig');rr=list(csv.reader(io.StringIO(txt),delimiter=',',strict=True));rr=[r for r in rr if any(x.strip() for x in r)]
    assert len(rr)>1 and len(rr[0])>1 and all(len(r)==len(rr[0]) for r in rr)
    p=[name(r[0]) for r in rr[1:]];b=[name(v) for v in rr[0][1:]]
    # Never let pandas mangle duplicate columns or turn absent cells to 0.
    vv=pd.to_numeric(pd.Series([v for row in rr[1:] for v in row[1:]]),errors='coerce').to_numpy()
    assert np.isfinite(vv).all() and (vv>=0).all(),'missing or invalid matrix weight'
    a=vv.reshape(len(p),len(b)).T
    return p,b,a
def meta_match(key,meta):
    s=network_id(key)
    x=meta[meta.network.map(network_id).eq(s)]
    if len(x)==1:return x.iloc[0],'exact_stem'
    # Only use a numeric identifier when metadata explicitly stores the
    # integer identifier and the file name has a unique numeric prefix.
    z=re.fullmatch(r'(\d+)_.*',s)
    if z:
        y=meta[meta.network.astype(str).str.fullmatch(r'\d+(?:\.0)?')].copy()
        y=y[pd.to_numeric(y.network).eq(int(z.group(1)))]
        if len(y)==1:return y.iloc[0],'explicit_integer_id'
    return None,'unmatched_or_ambiguous'
def block_of(row):
    try:
        h=float(row.latitude);l=float(row.longitude)
        if np.isfinite(h) and np.isfinite(l) and -90<=h<=90 and -180<=l<=180:return str((int((h+90)//30),int((l+180)//60)))
    except (TypeError,ValueError):pass
    return 'unresolved'
def panel_graph(a,plants,birds,meta,carrier,cols,network,panel,info):
    # Only exact lexical, noncolliding names with documented traits.
    i=[k for k,b in enumerate(birds) if b is not None and b in meta['birds']]
    j=[k for k,p in enumerate(plants) if p is not None and p in carrier.index]
    if not i or not j:return []
    adj=a[np.ix_(i,j)]>0
    i2=np.flatnonzero(adj.any(1));j2=np.flatnonzero(adj.any(0))
    adj=adj[np.ix_(i2,j2)]
    p=[plants[j[k]] for k in j2];b=[birds[i[k]] for k in i2]
    if len(p)<5 or len(b)<2:return []
    q=carrier.loc[p];s=q[cols].to_numpy(int);g=q.genus.to_numpy(str)
    types,counts=np.unique(s,axis=0,return_counts=True)
    if len(set(g))<3 or len(types)<2:return []
    deg=adj.sum(0);strata={'uniform':np.array(['all']*len(p)),'genus':g,'genus_degree':np.array([f'{a}|{d}' for a,d in zip(g,deg)])}
    mov={k:sum(int(np.count_nonzero(v==x)) for x in set(v) if len(np.unique(s[v==x],axis=0))>1) for k,v in strata.items()}
    out=[]
    for m in (1,2,5):
        if m>len(b):continue
        u,w=subset_unions(adj,m);gs={k:group_counts(u,v) for k,v in strata.items()}
        v=[]
        for target in types:
            z=observed(adj,s,target,m,u,w);row=dict(zip(PART,z.tolist()))
            for k,(inds,d) in gs.items():
                r=reference(s,target,w,inds,d)
                row.update({k+'_joint':r[0],k+'_split_total':r[1],k+'_missing':r[2],
                            k+'_joint_residual':z[0]-r[0],k+'_split_residual':z[1]+z[2]-r[1]})
            v.append(row)
        x=pd.DataFrame(v);row={'network':network,'panel':panel,'m':m,'plants':len(p),'birds':len(b),'links':int(adj.sum()),
            'plant_genera':len(set(g)),'states':len(types),**{k+'_movable_plants':n for k,n in mov.items()},**info}
        for key,weights in [('species',counts/counts.sum()),('class',np.ones(len(types))/len(types))]:
            row.update({key+'_'+c:float(a) for c,a in x.mul(weights,axis=0).sum().items()})
        out.append(row)
    return out
def summary(g):
    if not len(g):return {'status':'insufficient_support','networks':0}
    cols=[k for k in g if k.startswith(('species_','class_'))]
    n=g[cols].mean();s=g.groupby('reference_label')[cols].mean();b=g[g.block.ne('unresolved')].block.nunique()
    out={'networks':len(g),'reference_labels':int(g.reference_label.nunique()),'geographic_blocks':int(b),
        'plants_network_incidence':int(g.plants.sum()),'birds_network_incidence':int(g.birds.sum()),
        'genus_degree_movable_plant_incidence':int(g.genus_degree_movable_plants.sum()),'movable_networks':int((g.genus_degree_movable_plants>0).sum()),
        'network_equal':n.to_dict(),'reference_label_equal':s.mean().to_dict(),
        'positive_networks_genus_degree_residual':int((g.species_genus_degree_joint_residual>EPS).sum()),
        'status':'descriptive' if len(g)>=30 and b>=8 and len(s)>=10 else 'limited_support'}
    loo=[]
    for k in g.block.unique():
        if k=='unresolved':continue
        x=g[g.block.ne(k)]
        if len(x):loo.append(float(x.species_genus_degree_joint_residual.mean()))
    out['delete_block_network_equal_residual_range']=[min(loo),max(loo)] if loo else None
    return out
def birds(root,out):
    a=local_audit(root);receipt={};f=zenodo(SOURCE['hummingbirds'],receipt)
    assert set(f)==set(BIRD_PINS)
    for k,h in BIRD_PINS.items():assert sha(f[k])==h
    p,b,md,pair,triple,aliases,ta=prepare(f);rows=[];flow=[];seen=set();rawrows=rawcols=0;parsed=0
    with zipfile.ZipFile(io.BytesIO(f['1_networks.zip'])) as z:
        members=[i for i in z.infolist() if re.fullmatch(r'1_networks/[^/]+\.csv',i.filename)]
        assert len(members)==a['matrices']
        for file in sorted(members,key=lambda q:q.filename):
            k=PurePosixPath(file.filename).stem
            info={'network':k};flow.append(info)
            try:pp,bb,x=matrix(z.read(file))
            except Exception as exc:info.update(status='matrix_schema_failed',error=str(exc)[:200]);continue
            parsed+=1;rawrows+=len(pp);rawcols+=len(bb)
            info.update(raw_plants=len(pp),raw_birds=len(bb),positive_cells=int((x>0).sum()),
                        invalid_plant_name_rows=pp.count(None),invalid_bird_name_cols=bb.count(None))
            ppdup={s for s,n in collections.Counter(pp).items() if s is not None and n>1}
            bbdup={s for s,n in collections.Counter(bb).items() if s is not None and n>1}
            info.update(colliding_plant_names=len(ppdup),colliding_bird_names=len(bbdup))
            pp=[None if s in ppdup else s for s in pp];bb=[None if s in bbdup else s for s in bb]
            info.update(exact_plant_trait_name_rows=sum(s in p.index for s in pp),exact_bird_name_cols=sum(s in b.index for s in bb),
                old_alias_only_plant_rows=sum(s in aliases and s not in p.index for s in pp),
                pair_trait_name_rows=sum(s in pair.index for s in pp),triple_trait_name_rows=sum(s in triple.index for s in pp))
            mm,match=meta_match(k,md);info['metadata_match']=match
            if mm is None:info.update(status='metadata_unresolved');continue
            if mm.name in seen:info.update(status='metadata_duplicate_match');continue
            seen.add(mm.name)
            ref=str(mm.reference).strip();region=str(mm.region).strip();country=str(mm.country).strip()
            if labels(ref) in MISSING or labels(region) in MISSING:info.update(status='reference_or_region_missing');continue
            mdinfo={'region':region,'country':country,'reference_label':ref,'block':block_of(mm)}
            info.update(status='admitted_source_matrix',region=region,block=mdinfo['block'])
            for label,car,cols in [('colour_length',pair,['colour_class','length_class']),
                                    ('colour_length_triple_cohort',triple,['colour_class','length_class']),
                                    ('colour_length_reward',triple,['colour_class','length_class','reward_class'])]:
                rows.extend(panel_graph(x,pp,bb,{'birds':b.index},car,cols,k,label,mdinfo))
    assert (parsed,rawrows,rawcols)==(103,1928,747),(parsed,rawrows,rawcols)
    d=pd.DataFrame(rows);out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(flow).to_csv(out/'stage166_network_support.csv',index=False)
    d.to_csv(out/'stage166_graphs.csv',index=False)
    ans={'source_receipt':receipt,'stage165_schema_replay':a,'source_trait_audit':ta,
        'matrix_status_counts':dict(collections.Counter(v['status'] for v in flow)),
        'unmatched_metadata_rows':len(md)-len(seen),'metadata_matching_not_inferred_from_geography':True,'panels':{}}
    if len(d):
        for (label,m),g in d.groupby(['panel','m']):
            ans['panels'][f'{label}|m{m}']={'all':summary(g),'by_source_region':{str(k):summary(x) for k,x in g.groupby('region')}}
        keys=['network','m'];z=d[d.panel.eq('colour_length_triple_cohort')].merge(d[d.panel.eq('colour_length_reward')],on=keys,suffixes=('_pair','_triple'),validate='1:1')
        assert (z.plants_pair==z.plants_triple).all() and (z.birds_pair==z.birds_triple).all() and (z.links_pair==z.links_triple).all()
        assert (z.species_joint_triple<=z.species_joint_pair+EPS).all()
        ans['matched_pair_triple']={}
        for m,g in z.groupby('m'):
            v=g.copy();v['gap']=v.species_joint_pair-v.species_joint_triple
            v['null_gap']=v.species_genus_degree_joint_pair-v.species_genus_degree_joint_triple
            v['excess']=v.gap-v.null_gap
            ans['matched_pair_triple'][str(m)]={'networks':len(v),'pair_joint':float(v.species_joint_pair.mean()),'triple_joint':float(v.species_joint_triple.mean()),
                'observed_gap':float(v.gap.mean()),'genus_degree_expected_gap':float(v.null_gap.mean()),'gap_residual':float(v.excess.mean()),
                'reference_equal_residual':float(v.groupby('reference_label_pair').excess.mean().mean())}
    # Source R scripts are documentation only: print relevant code snippets,
    # never source() or execute them. This identifies version/selection flags.
    snippets={}
    for k in BIRD_PINS:
        if k.endswith('.R'):
            text=f[k].decode('utf-8-sig',errors='replace')
            snippets[k]=[v.strip()[:240] for v in text.splitlines() if re.search(r'colorcode|imput|complete\.cases|na\.omit|speciesold|introduced',v,re.I)][:30]
    ans['author_code_semantic_snippets']=snippets
    ans.update(source_compilation_not_independent_studies=True,source_colour_not_bee_hue=True,
        no_imputation_performed=True,no_actual_individual_cognition_or_pollination_effectiveness_claim=True,
        reference_exact_within_graph_expected_label_exchange_not_global_permutation=True,
        same_network_different_receiver_draws_not_observed_loss=True,primary_m5=True,m2_separate_smaller_network_sensitivity=True)
    return ans
def erica(root,out):
    # Repair markup mismatch, not identity checking. Dryad HTML title
    # includes <em>Erica</em>; audit actual API title before validation.
    s=SOURCE['erica'];api='https://datadryad.org/api/v2/datasets/'+intake.quote('doi:'+s['doi'],safe='')
    m,h=meta(api)
    out0={'source':'erica','observed_title':m.get('title'),'observed_identifier':m.get('identifier'),'metadata_sha256':h}
    print('STAGE166_ERICA_IDENTITY',json.dumps(out0,allow_nan=False),flush=True)
    normal=intake.norm
    def clean(x):return normal(re.sub(r'<[^>]*>','',html.unescape(str(x))))
    assert s['doi'].casefold() in str(m.get('identifier','')).casefold() and clean(s['title']) in clean(m.get('title',''))
    intake.norm=clean
    try:f=intake.dryad(s,out0)
    finally:intake.norm=normal
    q,t,e,h,u,hold=load(root)
    out0['schemas']=inspect(f,h,u,e)
    out0['status']='verified_bytes_schema_only'
    out0['no_predicted_syndrome_as_observed_visitor']=True
    return out0
def main():
    a=argparse.ArgumentParser();a.add_argument('--archives',type=Path,required=True);a.add_argument('--outdir',type=Path,required=True);a.add_argument('--mode',choices=['audit','birds','erica'],required=True);p=a.parse_args()
    self_test();p.outdir.mkdir(parents=True,exist_ok=True);z={'mode':p.mode,'status':'started'}
    try:
        z['result']=local_audit(p.archives) if p.mode=='audit' else birds(p.archives,p.outdir) if p.mode=='birds' else erica(p.archives,p.outdir)
        z['status']='success'
    except Exception as exc:
        z.update(status='blocked',error_type=type(exc).__name__,error=str(exc)[:1000]);traceback.print_exc()
    (p.outdir/f'stage166_{p.mode}.json').write_text(json.dumps(z,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
    print('STAGE166_RESULT',p.mode,json.dumps(z,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x)),flush=True)
    if z['status']!='success':raise SystemExit(2)
if __name__=='__main__':main()
