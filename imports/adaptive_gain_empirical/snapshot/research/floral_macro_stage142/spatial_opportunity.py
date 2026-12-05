#!/usr/bin/env python3
"""Exploratory regional floral-state resolution versus documented climate and bees.
All previous 37 geographical holdouts excluded by ID; no old outcome columns.
Regional ranges and recorded richness are not actual encounter frequencies.
"""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
PINS={
 'native':(15670640526,'bfeed1ae5f97e4731eb77e88150777d686ec7b0fb515e5d4bcb6e8d7780ff9c9','stage140_native_and_candidate_pools.csv'),
 'residual':(15670966303,'dac2985602f8ab20112b000cb2b93aee4aa81f0fe812e7efecddc9aceb215b8c','stage141_regions.csv'),
 'climate':(14420920043,'4c0ab25596078be4b2aa35a254e42695fd260e1720864e173970aac8aa7db83a','stage87_original_global_TDWG3_NHM_WCVP_WorldClim_regions.csv'),
 'bee':(14419407872,'2fe7510fe8c08189d63151fe255a00baafb96c7acc87d3d0fedc970966ca1a43','stage87D_original_GBIF_Bombus_TDWG3_recorded_richness.csv'),
 'split':(14595854235,'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90','stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv'),
 'era5':(15069908329,'8c9e02040c5a3e68331b636b0c61886410bb15242e3770c065657e65d9b7a6d2','stage114_original72_contactfree_mainland_ERA5point_3cue_reporting_frame_ONLY.csv')}
TRAITS=('NHM_hue','NHM_tube','author_shape','author_symmetry')
SEED=20261204; REPS=999
CLIM={'region_sampling_latitude_mean':'lat','region_sampling_longitude_mean':'lon','worldclim_baseline_wind_m_s':'wind','worldclim_baseline_mean_temperature_C':'temp','worldclim_baseline_precip_mm_month':'precip','worldclim_baseline_solar_kJ_m2_day':'solar','worldclim_baseline_vapour_kPa':'vapour','n_accepted_native_species_with_any_NHM_source':'nhm_n','source_all_5climate_variables_at_12_or_more_points':'valid_climate','source_original_TDWG_polygon_geometry_repaired_sensitivity':'repaired'}
BEE={'GBIF_Bombus_3occ_2grid_recorded_species_primary':'bombus','GBIF_Bombus_unique_1degree_recorded_cells':'cells','GBIF_Bombus_original_positive_occurrence_records':'occurrences'}
ERA={'source_ERA5_point_latitude':'era_lat','source_ERA5_point_longitude':'era_lon','source_ERA5_1991_2020_mean_temperature_C':'era_temp','gust15_ERA5model_1991_2020_point':'gust15'}
def read(root,key,cols=None):
    i,h,m=PINS[key];p=root/f'github-actions-artifact-{i}.zip'
    if hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError('source SHA mismatch '+key)
    with zipfile.ZipFile(p) as z:return pd.read_csv(z.open(m),usecols=cols)
def design(d,y,controls,terms):
    cols=controls+terms+[y];z=d[cols].rank(method='average').to_numpy(float);sd=z.std(0)
    if (sd<1e-12).any():return None
    z=(z-z.mean(0))/sd
    return np.column_stack([np.ones(len(d)),z[:,:-1]]),z[:,-1]
def fit(X,y,idx):
    A=X[idx];B=y[idx];b,_,rank,_=np.linalg.lstsq(A,B,rcond=None)
    return b if rank==X.shape[1] else None
def blocks(d,a,b):
    i=np.floor((d.lat.to_numpy()+90)/a).astype(int);j=np.floor((d.lon.to_numpy()+180)/b).astype(int)
    g=np.unique(np.column_stack([i,j]),axis=0,return_inverse=True)[1]
    return [np.where(g==k)[0] for k in np.unique(g)]
def model(d,y,controls,terms):
    d=d.dropna(subset=[y,*controls,*terms,'lat','lon']).copy()
    n=len(d);p=1+len(controls)+len(terms);groups=[blocks(d,20,45),blocks(d,30,60)] if n else [[],[]]
    out={'n':n,'blocks':[len(g) for g in groups],'parameters':p,'status':'insufficient_support','terms':{}}
    if 'movable' in d:out['movable_positive_regions']=int((d.movable>0).sum())
    if n<max(60,4*p) or min(map(len,groups))<12:return out
    xy=design(d,y,controls,terms)
    if xy is None:return dict(out,status='constant_column')
    X,Y=xy;ids=np.arange(n);beta=fit(X,Y,ids)
    if beta is None:return dict(out,status='rank_deficient')
    out.update(status='estimated_exploratory',condition_number=float(np.linalg.cond(X)),R2=float(1-np.sum((Y-X@beta)**2)/np.sum(Y**2)))
    inds=[1+len(controls)+j for j in range(len(terms))]
    for k,i in zip(terms,inds):out['terms'][k]={'beta':float(beta[i])}
    for t,g in enumerate(groups):
        rng=np.random.default_rng(SEED+t);res=[];loo=[]
        for _ in range(REPS):
            ix=np.concatenate([g[k] for k in rng.integers(0,len(g),size=len(g))]);b=fit(X,Y,ix)
            if b is not None:res.append(b[inds])
        for ix in g:
            b=fit(X,Y,np.setdiff1d(ids,ix,assume_unique=True))
            if b is not None:loo.append(b[inds])
        k='20x45' if t==0 else '30x60'
        for j,v in enumerate(terms):
            a=np.array(res);l=np.array(loo);o=out['terms'][v]
            o[k]={'valid_bootstrap':len(a),'interval':np.quantile(a[:,j],[.025,.975]).tolist() if len(a)>=800 else None,'leave_block_range':[float(l[:,j].min()),float(l[:,j].max())] if len(l) else None}
    return out
def run(root):
    n=read(root,'native');r=read(root,'residual');c=read(root,'climate',['TDWG_L3',*CLIM]).rename(columns={'TDWG_L3':'region',**CLIM});b=read(root,'bee',['TDWG_L3',*BEE]).rename(columns={'TDWG_L3':'region',**BEE});s=read(root,'split',['TDWG_L3','original_fixed_geographic_split']);era=read(root,'era5',['TDWG_L3',*ERA]).rename(columns={'TDWG_L3':'region',**ERA})
    hold=set(s.loc[s.original_fixed_geographic_split.eq('holdout'),'TDWG_L3']);ex=set(s.loc[s.original_fixed_geographic_split.eq('exploration'),'TDWG_L3']);assert len(hold)==37 and len(ex)==72 and set(era.region)==ex and not hold&ex
    assert len(c)==367 and len(b)==165 and not c.region.duplicated().any() and not b.region.duplicated().any()
    c=c[c.valid_climate.eq(1)&c.repaired.eq(0)&~c.region.isin(hold)].copy();c['abslat']=c.lat.abs();c['sinlon']=np.sin(np.deg2rad(c.lon));c['coslon']=np.cos(np.deg2rad(c.lon));b=b[b.bombus.gt(0)&b.cells.ge(5)].copy()
    base=['abslat','sinlon','coslon','temp','precip','solar','vapour','native_nplants','native_genus_pair_mass','nhm_n']
    out={};rows=[]
    for tr in TRAITS:
        q=n[n.panel.eq(tr)].merge(c,on='region',validate='1:1');assert not set(q.region)&hold
        assert len(n[n.panel.eq(tr)])==dict(zip(TRAITS,[331,318,276,279]))[tr]
        q=q.rename(columns={'native_genus_cond_split':'y'});q=q.dropna(subset=['y']);q['endpoint']='native_conditional'
        z=r[r.panel.eq(tr)&r.scope.eq('all_direct')][['region','n_candidate','local_movable_candidate_species',tr+'_conditional_residual']].rename(columns={tr+'_conditional_residual':'residual','local_movable_candidate_species':'movable'})
        v=q.merge(z,on='region',validate='1:1');v['y']=v.residual;v['endpoint']='range_genus_residual'
        for name,d,controls in [('native_conditional',q,base),('range_genus_residual',v,base+['n_candidate','movable'])]:
            # Candidate residuals include regions with zero movable species; these
            # structural zeros are part of the original estimand, not omitted.
            a=model(d,'y',controls,['wind']);f=d.merge(b,on='region',validate='1:1');g=model(f,'y',controls+['cells','occurrences'],['wind','bombus'])
            k=tr+'|'+name;out[k]={'global_wind':a,'recorded_bombus_positive':g}
            # Independent original 72-point exposure representation, not another independent study.
            u=d.merge(era,on='region',validate='1:1');u['lat']=u.era_lat;u['lon']=u.era_lon;u['abslat']=u.lat.abs();u['sinlon']=np.sin(np.deg2rad(u.lon));u['coslon']=np.cos(np.deg2rad(u.lon));u['temp']=u.era_temp
            cc=[x for x in controls if x not in ('solar','vapour')]
            out[k]['era5_72_exploration']=model(u,'y',cc,['gust15'])
            rows.extend(dict(panel=tr,endpoint=name,region=x) for x in d.region)
            print('STAGE142_SPATIAL',k,json.dumps(out[k],allow_nan=False),flush=True)
    return {'excluded_holdout_region_count':len(hold),'source_climate_regions_after_exclusion':len(c),'positive_bombus_source_regions':len(b),'results':out,'standardized_rank_coefficients':True,'bootstrap_not_iid_region_inference':True,'source_recurrence_not_removed':True,'no_actual_cognition_or_causal_claim':True,'exploratory_not_confirmatory':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=run(a.archives);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
