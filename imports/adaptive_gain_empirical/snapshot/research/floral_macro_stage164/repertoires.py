#!/usr/bin/env python3
"""Exact floral joint-state representation across documented bee species."""
import argparse,hashlib,itertools,json,math,zipfile
from pathlib import Path
import numpy as np,pandas as pd
PINS={15585893260:'b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7',14595854235:'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90',14420920043:'4c0ab25596078be4b2aa35a254e42695fd260e1720864e173970aac8aa7db83a'}
EPS=1e-12
PART=['joint','within_receiver_split','between_receiver_split','missing_marginal']
def read(root,i,member,**kw):
 p=root/f'github-actions-artifact-{i}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==PINS[i]
 with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(member),**kw)
def absent(n,k,m):
 assert 0<=k<=n and 0<=m<=n
 return math.comb(n-k,m)/math.comb(n,m) if n-k>=m else 0.
def partition(a,b,j,m):
 n=len(a);a,b,j=map(np.asarray,(a,b,j));assert ((~j)|(a&b)).all()
 both=1-absent(n,int(a.sum()),m)-absent(n,int(b.sum()),m)+absent(n,int((a|b).sum()),m)
 same=1-absent(n,int((a&b).sum()),m);joint=1-absent(n,int(j.sum()),m)
 v=np.array([joint,same-joint,both-same,1-both]);assert (v>=-EPS).all() and abs(v.sum()-1)<EPS
 return v
def flags(adj,s,h,t):
 a=adj@(s[:,0]==h).astype(int)>0;b=adj@(s[:,1]==t).astype(int)>0;j=adj@((s[:,0]==h)&(s[:,1]==t)).astype(int)>0
 return a,b,j
def reference(adj,states,groups,target):
 h,t=target;H=states[:,0]==h;T=states[:,1]==t;J=H&T
 no=np.ones((adj.shape[0],4));movable=0
 for g in sorted(set(groups)):
  ix=np.array([x==g for x in groups]);n=int(ix.sum());d=adj[:,ix].sum(1)
  counts=[int(v[ix].sum()) for v in (H,T,H|T,J)]
  if len(set(map(tuple,states[ix])))>1:movable+=n
  for k,c in enumerate(counts):no[:,k]*=np.array([absent(n,c,int(x)) for x in d])
 A,B,U,J=no.mean(0);both=1-A-B+U;joint=1-J
 z=np.array([joint,both-joint,0.,1-both]);assert (z>=-EPS).all() and abs(z.sum()-1)<EPS
 return z,movable
def self_test():
 adj=np.array([[1,1,0,0],[0,0,1,0],[0,1,0,1]],bool);s=np.array([[0,0],[0,1],[1,0],[1,1]])
 H,T,J=flags(adj,s,0,0)
 for m in (1,2,3):
  z=partition(H,T,J,m);obs=[]
  for ix in itertools.combinations(range(3),m):
   ix=list(ix);a,b,j=H[ix],T[ix],J[ix]
   obs.append([j.any(),not j.any() and (a&b).any(),a.any() and b.any() and not (a&b).any(),not(a.any() and b.any())])
  assert np.allclose(z,np.mean(obs,0),atol=EPS,rtol=0)
 g=['a','a','b','b'];r,_=reference(adj,s,g,(0,0));obs=[]
 for a,b in itertools.product(itertools.permutations(s[:2]),itertools.permutations(s[2:])):
  obs.append(partition(*flags(adj,np.array(a+b),0,0),1))
 assert np.allclose(r,np.mean(obs,0),atol=EPS,rtol=0)
 print('STAGE164_SELF_TEST_PASS',flush=True)
def graph(g,meta):
 p=sorted(set(g.plant));b=sorted(set(g.bee));s=meta.loc[p,['hue','tube']].to_numpy(int);genera=meta.loc[p,'genus'].tolist();types,count=np.unique(s,axis=0,return_counts=True)
 if len(p)<5 or len(b)<5 or len(set(genera))<3 or len(types)<2:return None
 ix={v:i for i,v in enumerate(b)};jx={v:i for i,v in enumerate(p)};adj=np.zeros((len(b),len(p)),bool)
 for x,y in g[['bee','plant']].drop_duplicates().itertuples(index=False,name=None):adj[ix[x],jx[y]]=1
 assert adj.any(0).all() and adj.any(1).all()
 degree=adj.sum(0);groups={'uniform':['all']*len(p),'genus':genera,'genus_degree':[f'{v}|{d}' for v,d in zip(genera,degree)]}
 rows=[];mov={}
 for (h,t),n in zip(types,count):
  H,T,J=flags(adj,s,h,t);row={'hue':int(h),'tube':int(t),'target_species':int(n)}
  for m in (1,5):row.update({f'm{m}_{k}':float(v) for k,v in zip(PART,partition(H,T,J,m))})
  for k,v in groups.items():
   z,nn=reference(adj,s,v,(h,t));mov[k]=nn;row.update({f'{k}_{a}':float(x) for a,x in zip(PART,z)})
   row[f'{k}_joint_residual']=row['m1_joint']-row[f'{k}_joint'];row[f'{k}_split_residual']=row['m1_within_receiver_split']-row[f'{k}_within_receiver_split']
  rows.append(row)
 z=pd.DataFrame(rows);cols=[c for c in z if c not in ['hue','tube','target_species']]
 out={'plants':len(p),'bees':len(b),'plant_genera':len(set(genera)),'states':len(z),'unique_links':int(adj.sum()),**{k+'_movable_plants':v for k,v in mov.items()}}
 for mode,w in [('species',z.target_species/z.target_species.sum()),('class',np.ones(len(z))/len(z))]:out.update({mode+'_'+c:float(v) for c,v in z[cols].mul(w,axis=0).sum().items()})
 return out
def summary(x,blocks):
 if not len(x):return {'graphs':0,'status':'insufficient_support'}
 x=x.copy();x['block']=x.region.map(blocks);cols=[c for c in x if c.startswith(('species_','class_'))]
 v=x.groupby('region')[cols].mean();z=v.mean();rg=x[['region','block']].drop_duplicates().set_index('region').block;bb=rg.unique();loo=[]
 for b in bb:
  keep=rg[rg!=b].index
  if len(keep):loo.append(v.loc[keep].mean())
 q={'graphs':len(x),'regions':len(v),'blocks':len(bb),'source_labels':int(x.source.nunique()),'status':'descriptive' if len(v)>=30 and len(bb)>=8 else 'insufficient_support','region_equal':z.to_dict(),'genus_degree_movable_graphs':int((x.genus_degree_movable_plants>0).sum()),'genus_degree_movable_plant_incidence':int(x.genus_degree_movable_plants.sum()),'plant_incidence':int(x.plants.sum()),'positive_genus_degree_residual_regions':int((v.species_genus_degree_joint_residual>EPS).sum())}
 if loo:
  a=pd.DataFrame(loo);q['delete_eval_block_range']={k:[float(a[k].min()),float(a[k].max())] for k in ['species_m1_joint','species_m5_joint','species_m5_within_receiver_split','species_m5_between_receiver_split','species_genus_degree_joint_residual','class_genus_degree_joint_residual']}
 return q
def scopes(q):
 return [('all_direct',q),('exclude_iNaturalist',q[q.source.ne('iNaturalist')])]
GRAINS=[('region_pooled',['region']),('region_source',['region','source'])]
def support(e,t,blocks):
 rows=[]
 for panel,m in t.groupby('panel'):
  m=m.set_index('plant');m['genus']=m.family+'|'+m.index.str.split().str[0];q=e[e.plant.isin(m.index)]
  for scope,v in scopes(q):
   for grain,keys in GRAINS:
    elig=[];total=0
    for key,g in v.groupby(keys):
     total+=1;key=(key,) if isinstance(key,str) else key;g=g[['bee','plant']].drop_duplicates();p=m.loc[sorted(set(g.plant))].copy();p['degree']=g.groupby('plant').bee.nunique().reindex(p.index)
     if len(p)<5 or g.bee.nunique()<5 or p.genus.nunique()<3 or p.state.nunique()<2:continue
     n=sum(len(z) for _,z in p.groupby(['genus','degree']) if z.state.nunique()>1)
     elig.append((key[0],len(p),n))
    r={a[0] for a in elig};rows.append(dict(panel=panel,scope=scope,grain=grain,candidate_graphs=total,eligible_graphs=len(elig),regions=len(r),blocks=len({blocks[k] for k in r}),plant_incidence=sum(a[1] for a in elig),movable_graphs=sum(a[2]>0 for a in elig),movable_plant_incidence=sum(a[2] for a in elig)))
 return pd.DataFrame(rows)
def run(root,out):
 self_test();e=read(root,15585893260,'stage129_expanded_edges.csv.gz',compression='gzip',keep_default_na=False);t=read(root,15585893260,'stage129_single_trait_states.csv',keep_default_na=False)
 assert len(e)==126659 and e.direct.sum()==56143 and len(t)==30670
 h=t[t.panel.eq('NHM_hue')].set_index('plant');u=t[t.panel.eq('NHM_tube')].set_index('plant');m=h[['family','state']].join(u[['family','state']],how='inner',lsuffix='_h',rsuffix='_t',validate='1:1');assert len(m)==3798 and m.family_h.eq(m.family_t).all()
 m=m.rename(columns={'state_h':'hue','state_t':'tube'});m['genus']=m.family_h+'|'+m.index.str.split().str[0]
 sp=read(root,14595854235,'stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv',usecols=['TDWG_L3','original_fixed_geographic_split']);hold=set(sp[sp.original_fixed_geographic_split.eq('holdout')].TDWG_L3);assert len(hold)==37
 c=read(root,14420920043,'stage87_original_global_TDWG3_NHM_WCVP_WorldClim_regions.csv',usecols=['TDWG_L3','region_sampling_latitude_mean','region_sampling_longitude_mean']);blocks={r:str((int((h+90)//30),int((l+180)//60))) for r,h,l in c.itertuples(index=False,name=None)}
 e=e[e.direct&e.source.ne('')&~e.region.isin(hold)];assert len(e)==52741 and e.region.nunique()==142
 q=e[e.plant.isin(m.index)];assert len(q[['region','bee','plant']].drop_duplicates())==1414
 rows=[];res={}
 for scope,d in scopes(q):
  for grain,keys in GRAINS:
   xx=[];total=0
   for key,g in d.groupby(keys,sort=True):
    if isinstance(key,str):key=(key,)
    total+=1;v=graph(g,m)
    if v is not None:xx.append({'scope':scope,'grain':grain,'region':key[0],'source':key[1] if len(key)>1 else 'pooled',**v})
   z=pd.DataFrame(xx);s=summary(z,blocks);s['candidate_graphs']=total;res[scope+'|'+grain]=s;rows.extend(xx)
 out.mkdir(parents=True,exist_ok=True);pd.DataFrame(rows).to_csv(out/'stage164_graphs.csv',index=False)
 a=support(e,t,blocks);a.to_csv(out/'stage164_support.csv',index=False)
 # Frozen actual local numerical anchors; no new cohort or threshold selection.
 for key,regions,nb,m1,m5,resid in [
 ('all_direct|region_pooled',30,5,.3330532536169372,.7859960434210939,.0002469135802469132),
 ('all_direct|region_source',26,5,.34153447500862977,.8037396714362173,-.0002844316989053829),
 ('exclude_iNaturalist|region_pooled',5,4,.3178520650256094,.7591458870023772,0.),
 ('exclude_iNaturalist|region_source',5,4,.31721714439068877,.7571874261222217,0.)]:
  v=res[key];assert (v['regions'],v['blocks'])==(regions,nb)
  x=v['region_equal'];assert np.allclose([x['species_m1_joint'],x['species_m5_joint'],x['species_genus_degree_joint_residual']],[m1,m5,resid],atol=EPS,rtol=0)
 assert a[a.grain.eq('region_pooled')&a.scope.eq('all_direct')].regions.tolist()==[54,69,76,72]
 z={'results':res,'single_panel_support':a.to_dict('records'),'holdout_ids_excluded':37,'joint_carriers':3798,'scope_joint_link_count':1414,'virtual_uniform_receiver_draw_not_actual_loss':True,'within_graph_expected_label_exchange_not_coherent_across_graphs':True,'no_actual_cognition_or_pollination_claim':True}
 (out/'stage164.json').write_text(json.dumps(z,indent=2,allow_nan=False)+'\n');print('STAGE164_RESULT',json.dumps(z,allow_nan=False),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--outdir',type=Path);a=p.parse_args();run(a.archives,a.outdir)
