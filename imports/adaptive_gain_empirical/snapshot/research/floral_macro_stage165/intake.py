#!/usr/bin/env python3
"""Original multi-trait source intake and exact historical VOC/network overlap.
No imputed traits, source-code execution, merged functional trait values or
independent-study claim from a DOI alone.
"""
import argparse,hashlib,io,json,re,sys,traceback,zipfile
from pathlib import Path,PurePosixPath
from urllib.parse import quote,urljoin
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'floral_macro_stage156'))
from behavior import fetch,meta,table,norm,sha
PINS={14296278415:'9522821741ad3054345235f6a3711a709144cc86cc13c0cc6e06cd278b2f6552',15585893260:'b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7',14595854235:'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90'}
VOC='original_VOC305_accepted_source_and_visual817_evidence_bridge.csv'
MAX=60_000_000
MISSING={'','na','nan','n/a','null','none'}
SOURCE={
 'hummingbirds':{'record':16760450,'concept':'10.5281/zenodo.15276347','title':'the role of insularity','paper':'10.1111/1365-2435.70068'},
 'erica':{'doi':'10.5061/dryad.6djh9w1gz','title':'is bee avoidance by bird pollinated flowers driven by nectar robbing in erica','date':'2026-01-29','files':['Data_Is_bee-avoidance_driven_by_nectar_robbing__Data_Dryad_20Jan2026.xlsx','Erica.population.spectra.1.csv','README.md']},
 'mexico':{'doi':'10.5061/dryad.00000005p','title':'flowering overlap and floral trait similarity help explain the structure of pollination network','date':'2022-05-02','files':['DataBaseSuárez_et_al._.xlsx','README.txt']}
}
def read(root,i,member,**kw):
 p=root/f'github-actions-artifact-{i}.zip';assert sha(p.read_bytes())==PINS[i]
 with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member),**kw)
def load(root):
 v=read(root,14296278415,VOC)
 t=read(root,15585893260,'stage129_single_trait_states.csv',keep_default_na=False)
 e=read(root,15585893260,'stage129_expanded_edges.csv.gz',compression='gzip',keep_default_na=False)
 a=read(root,14595854235,'stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv',usecols=['TDWG_L3','original_fixed_geographic_split'])
 hold=set(a[a.original_fixed_geographic_split.eq('holdout')].TDWG_L3)
 assert (len(v),len(t),len(e),int(e.direct.sum()),len(hold))==(305,30670,126659,56143,37)
 e=e[e.direct&e.source.ne('')&~e.region.isin(hold)].copy();assert len(e)==52741 and e.region.nunique()==142
 q=v[v.GBIF_strict_taxonomy_status.eq('EXACT_CONFIDENT_SPECIES_MAPPED')&v.source_VOC_positive_presence_columns_in_original_full_bouquet.gt(0)].copy()
 q['plant']=q.source_species_canonical_binomial_if_valid.str.lower()
 assert len(q)==q.plant.nunique()==q.GBIF_strict_accepted_species_key_or_unknown.nunique()==280
 h=set(t.loc[t.panel.eq('NHM_hue'),'plant']);u=set(t.loc[t.panel.eq('NHM_tube'),'plant']);assert len(h&u)==3798
 return q,t,e,h,u,hold
def counts(z):
 return {'plants':int(z.plant.nunique()),'bees':int(z.bee.nunique()),'regions':int(z.region.nunique()),'distinct_regional_links':len(z[['region','plant','bee']].drop_duplicates()),'source_labels':int(z.source.nunique()),'regions_with_at_least_5_plants':int(z.groupby('region').plant.nunique().ge(5).sum())}
def historical(q,e,h,u):
 names=set(q.plant);res={}
 for p,s in [('VOC',names),('VOC_hue',names&h),('VOC_tube',names&u),('VOC_joint',names&h&u)]:
  a=e[e.plant.isin(s)]
  res[p]={'literal_trait_species':len(s),'all_direct':counts(a),'exclude_iNaturalist':counts(a[a.source.ne('iNaturalist')])}
 for p,n,a,b in [('VOC',280,(40,60,579),(20,16,279)),('VOC_hue',22,(8,8,33),(3,2,19)),('VOC_tube',36,(11,28,206),(5,11,141)),('VOC_joint',7,(1,1,1),(0,0,0))]:
  z=res[p];assert z['literal_trait_species']==n
  for scope,exp in [('all_direct',a),('exclude_iNaturalist',b)]:
   assert tuple(z[scope][k] for k in ('plants','regions','distinct_regional_links'))==exp
 return res
def verify(raw,alg,h,size):
 alg=str(alg).lower().replace('-','')
 assert alg in ('md5','sha1','sha256','sha512')
 assert len(raw)==int(size) and hashlib.new(alg,raw).hexdigest()==str(h).lower()
 return {'bytes':len(raw),'sha256':sha(raw),'publisher_digest_type':alg,'publisher_digest':h}
def zenodo(s,out):
 m,h=meta('https://zenodo.org/api/records/'+str(s['record']))
 assert int(m['id'])==s['record'] and norm(s['title']) in norm(m['metadata']['title'])
 # This version is independently indexed by the institutional repository.
 # It must be related to the exact DOI in the paper, not an unrelated file.
 rel=str(m.get('conceptdoi',''))+' '+str(m.get('doi',''))+' '+json.dumps(m['metadata'].get('related_identifiers',[]))
 assert s['concept'] in rel or s['paper'] in rel,('unresolved version/related DOI',rel)
 out.update(record_id=m['id'],doi=m.get('doi'),concept_doi=m.get('conceptdoi'),publisher_title=m['metadata']['title'],license=m['metadata'].get('license'),metadata_sha256=h,file_pins={})
 files={}
 for x in m.get('files',[]):
  k=x['key'];n=int(x['size']);out['file_pins'][k]={'declared_bytes':n,'publisher_checksum':x.get('checksum')}
  if PurePosixPath(k).suffix.lower() not in {'.csv','.tsv','.txt','.xlsx','.xls','.zip','.r','.rds','.rdata','.rda','.md'}:continue
  if n>MAX or sum(map(len,files.values()))+n>120_000_000:out['file_pins'][k]['status']='size_cap';continue
  alg,pin=x['checksum'].split(':',1)
  u='https://zenodo.org/records/'+str(m['id'])+'/files/'+quote(k,safe='')+'?download=1'
  b=fetch(u,MAX);out['file_pins'][k].update(verify(b,alg,pin,n));files[k]=b
 assert files,'no source bytes verified'
 return files
def dryad(s,out):
 api='https://datadryad.org/api/v2/'
 u=api+'datasets/'+quote('doi:'+s['doi'],safe='')
 m,h=meta(u);assert s['doi'] in m.get('identifier','') and norm(s['title']) in norm(m['title'])
 v=m.get('_links',{}).get('stash:version',{}).get('href','')
 if not re.search(r'/api/v2/versions/\d+$',v):
  vv,_=meta(u+'/versions');v=max(vv['_embedded']['stash:versions'],key=lambda x:int(x['versionNumber']))['_links']['self']['href']
 vu=urljoin('https://datadryad.org',v);assert vu.startswith(api+'versions/') and vu.rsplit('/',1)[-1].isdigit()
 vm,vh=meta(vu);assert s['date'] in {str(x)[:10] for x in (m.get('publicationDate'),vm.get('publicationDate'))}
 fm,fh=meta(vu+'/files');assert not fm.get('_links',{}).get('next')
 listed={Path(x['path']).name:x for x in fm['_embedded']['stash:files']};assert set(s['files'])<=set(listed)
 out.update(doi=s['doi'],version_id=vu.rsplit('/',1)[-1],title=m['title'],license=m.get('license'),dataset_metadata_sha256=h,version_metadata_sha256=vh,file_metadata_sha256=fh,file_pins={})
 for k in s['files']:
  x=listed[k];out['file_pins'][k]={'digest':x['digest'],'digest_type':x['digestType'],'declared_bytes':x['size']}
 print('STAGE165_METADATA',json.dumps(out,allow_nan=False),flush=True)
 b=fetch(vu+'/download',MAX);out['archive_sha256']=sha(b);files={}
 with zipfile.ZipFile(io.BytesIO(b)) as z:
  for k in s['files']:
   a=[x for x in z.infolist() if not x.is_dir() and Path(x.filename).name==k];assert len(a)==1 and a[0].file_size<=MAX
   raw=z.read(a[0]);x=listed[k];out['file_pins'][k].update(verify(raw,x['digestType'],x['digest'],x['size']));files[k]=raw
 return files
def name(x):
 s=' '.join(str(x).strip().lower().replace('_',' ').split())
 if re.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+',s) and s.split()[1] not in {'sp','spp','cf','aff','indet','unknown'}:return s
 return None
def schema(d,h,u,e):
 # An explicit column label is only a candidate mapping. We do not infer
 # units, flower organ, taxon role, or whether a numeric value is imputed.
 names=[str(k) for k in d.columns];z={'rows':len(d),'columns':names[:250],'column_count':len(names),'candidate_name_overlap':[]}
 plants=set(e.plant)
 for k in d:
  n=norm(k)
  if n not in {'species','plant','plant_species','plant_name','taxon','species_name','scientific_name','scientificname','plant_species_name','plants'}:continue
  ss={name(x) for x in d[k]};ss.discard(None)
  if not ss:continue
  a=e[e.plant.isin(ss)]
  z['candidate_name_overlap'].append({'column':str(k),'lexical_binomials':len(ss),'literal_NHM_hue_overlap':len(ss&h),'literal_NHM_tube_overlap':len(ss&u),'literal_NHM_joint_overlap':len(ss&h&u),'literal_existing_direct_plant_overlap':len(ss&plants),'existing_direct_link_support':counts(a),'not_validated_plant_taxon_or_same_population':True})
 role={}
 for k in d:
  n=norm(k)
  if re.search(r'colou?r|reflectance|spectr|jnd|chromatic|achromatic',n):r='optical'
  elif re.search(r'corolla|tube_length|floral_length|flower_length|perianth|aperture',n):r='morphology'
  elif re.search(r'nectar|sugar|concentration',n):r='reward'
  elif re.search(r'visitation|visitor|pollinator|hummingbird|bird_species|bee_species|interaction|visit_count',n):r='interaction_candidate'
  else:continue
  v=d[k].astype(str).str.strip();role.setdefault(r,[]).append({'column':str(k),'nonmissing':int((~v.str.lower().isin(MISSING)).sum())})
 z['candidate_column_roles_not_semantic_admission']=role
 return z
def inspect(files,h,u,e):
 out={};budget=[0]
 def one(k,b,depth=0):
  suffix=PurePosixPath(k).suffix.lower();base=PurePosixPath(k).name.lower()
  if base.startswith(('readme','license','read_me')):
   # Source documentation, no raw biological rows.
   out[k]={'status':'documentation','text':b.decode('utf-8-sig',errors='replace')[:12000]};return
  if suffix=='.zip' and depth<2:
   with zipfile.ZipFile(io.BytesIO(b)) as z:
    total=sum(x.file_size for x in z.infolist())
    assert total<=180_000_000
    for v in z.infolist():
     p=PurePosixPath(v.filename)
     assert not p.is_absolute() and '..' not in p.parts
     if v.is_dir():continue
     if v.file_size>MAX or budget[0]+v.file_size>180_000_000:
      out[k+'/'+v.filename]={'status':'size_cap'};continue
     budget[0]+=v.file_size
     one(k+'/'+v.filename,z.read(v),depth+1)
   return
  try:
   if suffix in ('.csv','.tsv','.txt'):
    out[k]={'status':'schema',**schema(table(b),h,u,e)}
   elif suffix in ('.xlsx','.xls'):
    w=pd.ExcelFile(io.BytesIO(b),engine='openpyxl' if suffix=='.xlsx' else 'xlrd')
    out[k]={'status':'schema','sheets':{}}
    for sheet in w.sheet_names:
     d=pd.read_excel(w,sheet_name=sheet,dtype=str,keep_default_na=False)
     out[k]['sheets'][sheet]=schema(d,h,u,e)
   elif suffix in ('.rdata','.rda','.rds'):
    import tempfile,pyreadr
    with tempfile.TemporaryDirectory() as d:
     p=Path(d)/('data'+suffix);p.write_bytes(b);objects=pyreadr.read_r(str(p))
    out[k]={'status':'schema','objects':{str(n):schema(d,h,u,e) for n,d in objects.items() if isinstance(d,pd.DataFrame)}}
   else:out[k]={'status':'not_executed_or_parsed','bytes':len(b)}
  except Exception as exc:out[k]={'status':'schema_unresolved','error':str(exc)[:400]}
 for k,b in files.items():one(k,b)
 return out
def self_test():
 b=b'plant_species,corolla_length,colour,visitor\nErica caffra,2,white,x\nErica caffra,3,white,y\n'
 d=table(b);e=pd.DataFrame({'plant':['erica caffra'],'bee':['bee x'],'region':['A'],'source':['test']})
 x=schema(d,{'erica caffra'},{'erica caffra'},e);assert x['candidate_name_overlap'][0]['lexical_binomials']==1
 assert x['candidate_name_overlap'][0]['literal_NHM_joint_overlap']==1 and len(x['candidate_column_roles_not_semantic_admission']['morphology'])==1
 assert verify(b,'md5',hashlib.md5(b).hexdigest(),len(b))['sha256']==sha(b)
 print('STAGE165_SELF_TEST_PASS',flush=True)
def run(root,out,mode):
 self_test();q,t,e,h,u,hold=load(root);out.mkdir(parents=True,exist_ok=True)
 z={'mode':mode,'historical_VOC_overlap':historical(q,e,h,u),'holdout_ids_excluded':len(hold),'literal_names_not_population_matching':True,'no_joint_effect_estimated':True,'no_raw_individual_or_exact_coordinates_exported':True}
 if mode!='audit':
  s=SOURCE[mode];receipt={'source':mode,'status':'not_started'}
  try:
   f=zenodo(s,receipt) if 'record' in s else dryad(s,receipt)
   receipt['verified_top_level_files']=len(f);receipt['status']='verified_bytes_schema_audit_only'
   receipt['schemas']=inspect(f,h,u,e)
  except Exception as exc:
   receipt['status']='source_blocked';receipt['error_type']=type(exc).__name__;receipt['error']=str(exc)[:1000];traceback.print_exc()
  z['new_source']=receipt
 (out/f'stage165_{mode}.json').write_text(json.dumps(z,indent=2,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x))+'\n')
 print('STAGE165_RESULT',mode,json.dumps(z,allow_nan=False,default=lambda x:x.item() if hasattr(x,'item') else str(x)),flush=True)
 if z.get('new_source',{}).get('status')=='source_blocked':raise SystemExit(2)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--mode',choices=['audit',*SOURCE],required=True);a=p.parse_args();run(a.archives,a.outdir,a.mode)
