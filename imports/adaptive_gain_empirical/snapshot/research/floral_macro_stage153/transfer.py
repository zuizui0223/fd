#!/usr/bin/env python3
"""Blocked geographic transfer of a fixed two-cue order rule.
Structural model, not animal behavior, sensory measurements, or independent evolution.
"""
import argparse,collections,hashlib,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
PINS={15791432634:'2f3d51fed9bd33d11e8f23d23ffad3286236fc9aebe8cd6b4c47ad47577354f9',14420920043:'4c0ab25596078be4b2aa35a254e42695fd260e1720864e173970aac8aa7db83a',14595854235:'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90'}
EPS=1e-12
LAT='region_sampling_latitude_mean';LON='region_sampling_longitude_mean'
def read(root,id,member,cols=None):
 p=root/f'github-actions-artifact-{id}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==PINS[id]
 with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member),usecols=cols)
def rule(a,b):
 a=np.asarray(a);b=np.asarray(b);return (a<b-EPS).astype(float)+.5*(abs(a-b)<=EPS)
def load(root):
 d=read(root,15791432634,'stage151_exact_types.csv');assert len(d)==3042 and d.region.nunique()==98
 s=read(root,14595854235,'stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv',['TDWG_L3','original_fixed_geographic_split']);hold=set(s.loc[s.original_fixed_geographic_split.eq('holdout'),'TDWG_L3']);assert len(hold)==37
 c=read(root,14420920043,'stage87_original_global_TDWG3_NHM_WCVP_WorldClim_regions.csv',['TDWG_L3',LAT,LON]);assert c.TDWG_L3.is_unique
 keys=['region','hue','tube','n_target','target_species'];a=d[d.pool.eq('candidate')].merge(d[d.pool.eq('native')],on=keys,suffixes=('_c','_n'),validate='1:1');assert len(a)==1521 and a.n_target.sum()==6244
 a=a[~a.region.isin(hold)].merge(c.rename(columns={'TDWG_L3':'region'}),on='region',validate='many_to_one');assert a.region.nunique()==81 and len(a)==1225 and a.n_target.sum()==5110 and not a[[LAT,LON]].isna().any().any()
 a['rn']=a.N_n-a.N_c;a['rh']=a.hue_count_n-a.hue_count_c;a['rt']=a.tube_count_n-a.tube_count_c
 assert (a.rn==a.target_species-1).all() and (a.rn>0).all()
 a['local_weight']=rule(a.rh,a.rt);a['local_order']=a.local_weight*a.hue_first_c+(1-a.local_weight)*a.tube_first_c
 prof={}
 for r,q in a.groupby('region'):
  n=int(q.n_target.sum());assert n==q.target_species.iloc[0]
  h=q.groupby('hue').n_target.sum().reindex(range(11),fill_value=0).to_numpy()/n;t=q.groupby('tube').n_target.sum().reindex(range(4),fill_value=0).to_numpy()/n
  assert np.allclose(q.rh+1,h[q.hue]*n,atol=EPS,rtol=0) and np.allclose(q.rt+1,t[q.tube]*n,atol=EPS,rtol=0)
  prof[r]=(h,t)
 return a,prof,hold
def geographic_groups(a,scope):
 if scope=='region':return {r:r for r in a.region.unique()}
 h,t=scope
 return {r:(int((q[LAT].iloc[0]+90)//h),int((q[LON].iloc[0]+180)//t)) for r,q in a.groupby('region')}
def add_weights(a,mode):
 a=a.copy();a['w']=a.n_target/a.target_species if mode=='species_weighted' else 1/a.groupby('region').region.transform('size');assert np.allclose(a.groupby('region').w.sum(),1,atol=EPS,rtol=0)
 return a
def score_summary(d,groups,cols,primary):
 v=d[cols].mul(d.w,axis=0).assign(region=d.region).groupby('region').sum();m=v.mean();tr=v[primary]
 best='hue_first_c' if m.hue_first_c>=m.tube_first_c else 'tube_first_c'
 loo=[]
 for block in sorted({groups[r] for r in v.index}):
  keep=[r for r in v.index if groups[r]!=block]
  if keep:loo.append(float(tr.loc[keep].mean()))
 return {'regions':len(v),'blocks':len({groups[r] for r in v.index}),'means':m.to_dict(),'best_hindsight_fixed':best,'transfer_minus_hindsight_fixed':float(m.transfer_order-m[best]),'positive_vs_train_fixed':int((tr>EPS).sum()),'negative_vs_train_fixed':int((tr<-EPS).sum()),'delete_eval_block_range':[min(loo),max(loo)] if loo else None}
def evaluate(a,prof,scope,mode):
 groups=geographic_groups(a,scope);a=add_weights(a,mode)
 train_scores=a[['hue_first_c','tube_first_c']].mul(a.w,axis=0).assign(region=a.region).groupby('region').sum()
 rows=[];info=[]
 for block in sorted(set(groups.values())):
  train=sorted(r for r,g in groups.items() if g!=block);test=sorted(r for r,g in groups.items() if g==block);assert len(train)>=20 and not set(train)&set(test)
  h=np.mean([prof[r][0] for r in train],axis=0);t=np.mean([prof[r][1] for r in train],axis=0)
  s=train_scores.loc[train].mean();fix=float(s.hue_first_c>s.tube_first_c)+.5*float(s.hue_first_c==s.tube_first_c)
  q=a[a.region.isin(test)].copy();w=rule(h[q.hue],t[q.tube]);q['transfer_hue_weight']=w;q['transfer_order']=w*q.hue_first_c+(1-w)*q.tube_first_c;q['train_fixed']=fix*q.hue_first_c+(1-fix)*q.tube_first_c
  q['transfer_minus_train_fixed']=q.transfer_order-q.train_fixed;q['local_minus_transfer']=q.local_order-q.transfer_order;q['oracle_minus_transfer']=q.oracle_fixed_order_c-q.transfer_order
  q['scope']=str(scope);q['mode']=mode;q['train_regions']=len(train);q['block']=str(block);rows.append(q)
  info.append({'block':str(block),'train_regions':len(train),'test_regions':len(test),'train_fixed_hue_weight':fix})
 d=pd.concat(rows,ignore_index=True);assert len(d)==len(a)
 cols=['hue_first_c','tube_first_c','all_two_c','oracle_fixed_order_c','local_order','transfer_order','train_fixed','transfer_minus_train_fixed','local_minus_transfer','oracle_minus_transfer']
 out=score_summary(d,groups,cols,'transfer_minus_train_fixed');out.update(min_train_regions=min(x['train_regions'] for x in info),folds=info)
 return out,d

def exact_genus(root,wcvp,a,prof):
 # Restore the SAME original focal and reference memberships; no previous
 # holdout region is ever used as a training or evaluation region.
 ROOT=Path(__file__).resolve().parents[1]
 sys.path.insert(0,str(ROOT/'floral_macro_stage148'))
 from joint_representation import source,verify,WCVP
 verify(wcvp,WCVP);e,j=source(root)
 sys.path.insert(0,str(ROOT/'floral_macro_stage87'))
 from global_native_floral_signal_tdwg3 import wcvp_regions
 ns,wa=wcvp_regions(wcvp,set(j.index));pools={r:p&set(j.index) for r,p in ns.items()}
 q=e[e.direct&e.source.ne('')&e.plant.isin(j.index)][['region','plant']].drop_duplicates()
 by=q.groupby('region').plant.agg(set).to_dict();f=q.groupby('plant').region.nunique();multi=set(f[f>=2].index);single=set(f[f==1].index)
 refs={};natives={};genera=dict(zip(j.index,j.genus))
 def freq(p):
  x=j.loc[sorted(p)];return np.bincount(x.hue.to_numpy(int),minlength=11)/len(x),np.bincount(x.tube.to_numpy(int),minlength=4)/len(x)
 for r,g in a.groupby('region'):
  native=pools[r];cand=native&(multi|(single-by.get(r,set())));target=native-cand
  assert (len(native),len(cand),len(target))==(int(g.N_n.iloc[0])+1,int(g.N_c.iloc[0]),int(g.target_species.iloc[0]))
  counts=j.loc[sorted(target)].groupby(['hue','tube']).size().sort_index()
  assert counts.equals(g.set_index(['hue','tube']).n_target.sort_index())
  for x in (g,):
   for y,z in [(cand,'c'),(native,'n')]:
    mat=np.zeros((11,4),int);m=j.loc[sorted(y)];np.add.at(mat,(m.hue.to_numpy(int),m.tube.to_numpy(int)),1)
    k=int(z=='n')
    assert np.array_equal(mat.sum(1)[x.hue]-k,x['hue_count_'+z])
    assert np.array_equal(mat.sum(0)[x.tube]-k,x['tube_count_'+z])
    assert np.array_equal(mat[x.hue,x.tube]-k,x['joint_count_'+z])
  h,t=freq(target);assert np.allclose(h,prof[r][0],atol=EPS,rtol=0) and np.allclose(t,prof[r][1],atol=EPS,rtol=0)
  refs[r]=target;natives[r]={genera[s] for s in native}
 # Primary fixed 30x60 block, 20x45 sensitivity already in ledger.
 # Minimum 10 donor species, five genera, 10 donor regions. No fallback.
 groups=geographic_groups(a,(30,60));supports=[];parts=[]
 for r in sorted(refs):
  train=sorted(s for s in refs if groups[s]!=groups[r]);used=[];filtered=[]
  for s in train:
   p={x for x in refs[s] if genera[x] not in natives[r]}
   if len(p)<10 or len({genera[x] for x in p})<5:continue
   assert not {genera[x] for x in p}&natives[r]
   used.append(s);filtered.append(p)
  support={'region':r,'eligible_donor_regions':len(used),'original_donor_regions':len(train),'eligible_donor_blocks':len({groups[s] for s in used})}
  supports.append(support)
  if len(used)<10:continue
  hp,tp=[np.mean([freq(p)[i] for p in filtered],axis=0) for i in (0,1)]
  hu,tu=[np.mean([prof[s][i] for s in used],axis=0) for i in (0,1)]
  q=a[a.region.eq(r)].copy()
  for label,h,t in [('transfer',hp,tp),('same_donors_unfiltered',hu,tu)]:
   w=rule(h[q.hue],t[q.tube]);q[label+'_order']=w*q.hue_first_c+(1-w)*q.tube_first_c
  q['filtered_minus_unfiltered']=q.transfer_order-q.same_donors_unfiltered_order
  q['eligible_donor_regions']=len(used);q['retained_reference_species_mean']=float(np.mean([len(p) for p in filtered]));q['block']=str(groups[r]);parts.append(q)
 out={'source_audit':wa,'all_81_reference_profiles_and_candidate_counts_replayed':True,'region_support':supports,'eligible_regions':len(parts),'minimum_donor_regions':10,'minimum_donor_species':10,'minimum_donor_genera':5,'focal_native_genera_excluded_from_donors':True,'status':'insufficient_support'}
 if not parts:return out,pd.DataFrame()
 d=pd.concat(parts,ignore_index=True);out['eligible_blocks']=len({groups[r] for r in d.region.unique()});out['results']={}
 # Use comparator trained on the exact same geographic training fold
 # as ledger, not candidate outcomes of the focal block.
 for mode in ('species_weighted','class_balanced'):
  _,base=evaluate(a,prof,(30,60),mode)
  q=add_weights(d,mode).merge(base[['region','hue','tube','train_fixed','transfer_order']].rename(columns={'transfer_order':'all_donors_unfiltered'}),on=['region','hue','tube'],validate='1:1')
  q['transfer_minus_train_fixed']=q.transfer_order-q.train_fixed;q['oracle_minus_transfer']=q.oracle_fixed_order_c-q.transfer_order;q['local_minus_transfer']=q.local_order-q.transfer_order
  cols=['hue_first_c','tube_first_c','all_two_c','oracle_fixed_order_c','local_order','transfer_order','train_fixed','transfer_minus_train_fixed','same_donors_unfiltered_order','filtered_minus_unfiltered','all_donors_unfiltered','oracle_minus_transfer','local_minus_transfer']
  out['results'][mode]=score_summary(q,groups,cols,'transfer_minus_train_fixed')
 out['status']='descriptive' if out['eligible_regions']>=30 and out['eligible_blocks']>=8 else 'insufficient_support'
 out['independent_phylogenetic_transitions_not_established']=True
 return out,d
def run(root,out,mode,wcvp):
 a,p,hold=load(root);res={};rows=[]
 for scope in ('region',(20,45),(30,60),(60,120)):
  k='region' if scope=='region' else f'{scope[0]}x{scope[1]}';res[k]={}
  for weight in ('species_weighted','class_balanced'):
   v,d=evaluate(a,p,scope,weight);res[k][weight]=v;rows.append(d);print('STAGE153_TRANSFER',k,weight,json.dumps({z:x for z,x in v.items() if z!='folds'},allow_nan=False),flush=True)
 anchors={'region':.6317036309554843,'20x45':.6317164591591053,'30x60':.630988284650392,'60x120':.6306745632461431}
 for k,v in anchors.items():assert abs(res[k]['species_weighted']['means']['transfer_order']-v)<EPS
 assert res['30x60']['species_weighted']['blocks']==8 and res['60x120']['species_weighted']['blocks']==4
 out.mkdir(parents=True,exist_ok=True);pd.concat(rows,ignore_index=True)[['region','hue','tube','n_target','scope','mode','block','train_regions','w','transfer_hue_weight','transfer_order','train_fixed','transfer_minus_train_fixed','local_order','oracle_fixed_order_c']].to_csv(out/'stage153_predictions.csv',index=False)
 summary={'results':res,'holdout_ids_excluded':len(hold),'excluded_original_regions':17,'eligible_type_rows':len(a),'eligible_target_incidences':int(a.n_target.sum()),'regional_reference_equal_weight':True,'other_region_species_overlap_unknown':True,'not_independent_test_or_actual_cognition':True,'exploratory':True}
 if mode=='genus':
  z,d=exact_genus(root,wcvp,a,p);summary['genus_disjoint']=z
  if len(d):d.to_csv(out/'stage153_genus_predictions.csv',index=False)
  print('STAGE153_GENUS',json.dumps(z,allow_nan=False),flush=True)
 (out/f'stage153_{mode}.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);p.add_argument('--mode',choices=['ledger','genus'],default='ledger');p.add_argument('--wcvp',type=Path);a=p.parse_args();run(a.archives,a.outdir,a.mode,a.wcvp)
