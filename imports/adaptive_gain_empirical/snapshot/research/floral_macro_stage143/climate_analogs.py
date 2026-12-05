#!/usr/bin/env python3
"""Climate analog contrast among taxonomically disjoint regional floras.
Regional trait documentation and recorded hosts, not sensory use or actual abundance.
"""
import argparse,collections,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
PINS={
'source':(15585893260,'b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'),
'climate':(14420920043,'4c0ab25596078be4b2aa35a254e42695fd260e1720864e173970aac8aa7db83a'),
'split':(14595854235,'95fb60fa049ed4e79673e1f1dc12aaddb97f5fadd1dc27f905d31dd25b8cfe90')}
WCVP='d32ea2b3a85e489b14e83bcc9eae7274532e1d113753f7be290d4b2dfde573fa'
TRAITS=('NHM_hue','NHM_tube','author_shape','author_symmetry')
CLIM=['worldclim_baseline_'+s for s in ('mean_temperature_C','precip_mm_month','solar_kJ_m2_day','vapour_kPa','wind_m_s')]
LAT='region_sampling_latitude_mean'; LON='region_sampling_longitude_mean'
SEED=20261204; REPS=999; MIN=20; GEN=5

def verified(root,key):
    i,h=PINS[key];p=root/f'github-actions-artifact-{i}.zip';assert hashlib.sha256(p.read_bytes()).hexdigest()==h,key
    return zipfile.ZipFile(p)
def sources(root):
    with verified(root,'source') as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
        t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and not t.duplicated(['panel','plant']).any()
    with verified(root,'split') as z:
        s=pd.read_csv(z.open('stage103_original_mainland_72_37_WFO_interval_size_source_counts.csv'),usecols=['TDWG_L3','original_fixed_geographic_split'])
    hold=set(s.loc[s.original_fixed_geographic_split.eq('holdout'),'TDWG_L3']);assert len(hold)==37
    with verified(root,'climate') as z:
        c=pd.read_csv(z.open('stage87_original_global_TDWG3_NHM_WCVP_WorldClim_regions.csv'),usecols=['TDWG_L3',LAT,LON,*CLIM,'source_all_5climate_variables_at_12_or_more_points','source_original_TDWG_polygon_geometry_repaired_sensitivity'])
    c=c[c.source_all_5climate_variables_at_12_or_more_points.eq(1)&c.source_original_TDWG_polygon_geometry_repaired_sensitivity.eq(0)&~c.TDWG_L3.isin(hold)].dropna(subset=[LAT,LON,*CLIM]).set_index('TDWG_L3').sort_index()
    assert len(c)==294 and c.index.is_unique and not set(c.index)&hold
    return e,t,c

def geo(c):
    la,lo=np.deg2rad(c[[LAT,LON]].to_numpy()).T
    v=np.column_stack((np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)))
    return np.arccos(np.clip(v@v.T,-1,1))*6371.0088

def choose(pools,c,genus):
    # Climate distances on the fixed eligible source geography, not trait outcomes.
    z=c[CLIM].to_numpy(float);z=(z-z.mean(0))/z.std(0);cd=np.sqrt(((z[:,None]-z[None,:])**2).mean(2));gd=geo(c)
    rr=[r for r in c.index if r in pools and len(pools[r])>=MIN and len({genus[s] for s in pools[r]})>=GEN]
    pos={r:i for i,r in enumerate(c.index)};gs={r:{genus[s] for s in pools[r]} for r in rr};out=[]
    for f in rr:
        i=pos[f];d=[];ex={}
        for a in rr:
            if a==f or gd[i,pos[a]]<1000:continue
            p={s for s in pools[a] if genus[s] not in gs[f]}
            if len(p)>=MIN and len({genus[s] for s in p})>=GEN:
                d.append(a);ex[a]=p
        options=[]
        for a,b in itertools.combinations(d,2):
            x,y=pos[a],pos[b];g1,g2=gd[i,x],gd[i,y];k1,k2=len(ex[a]),len(ex[b])
            if max(g1,g2)>1.25*min(g1,g2) or max(k1,k2)>2*min(k1,k2):continue
            if max(len(pools[a]),len(pools[b]))>2*min(len(pools[a]),len(pools[b])):continue
            dif=abs(cd[i,x]-cd[i,y])
            if dif<.5:continue
            near,far=(a,b) if cd[i,x]<cd[i,y] else (b,a)
            options.append((-dif,near,far))
        for neg,n,f2 in sorted(options):
            fp={s for s in pools[f] if genus[s] not in gs[n] and genus[s] not in gs[f2]}
            if len(fp)<MIN or len({genus[s] for s in fp})<GEN:continue
            assert not {genus[s] for s in fp}&({genus[s] for s in ex[n]}|{genus[s] for s in ex[f2]})
            out.append((f,n,f2,fp,ex[n],ex[f2],float(cd[i,pos[n]]),float(cd[i,pos[f2]]),float(gd[i,pos[n]]),float(gd[i,pos[f2]])))
            break
    return rr,out

def evaluate(pools,c,m,mode):
    universe=sorted(set().union(*pools.values())&set(m.index));m=m.loc[universe]
    genus=dict(zip(m.index,m.family+'|'+m.index.str.split().str[0]));rr,recs=choose(pools,c,genus)
    if not recs:return {'eligible_focal_regions':len(rr),'triples':0},[]
    names=sorted(set().union(*(s for q in recs for s in q[3:6])));ix={s:i for i,s in enumerate(names)};m=m.loc[names]
    state=pd.factorize(m.state_label.astype(str),sort=True)[0];K=int(state.max())+1
    a=[];b=[];w=[]
    for i,q in enumerate(recs):
        for j,s in enumerate(q[3:6]):
            a.extend([i*3+j]*len(s));b.extend(ix[p] for p in sorted(s));w.extend([1/len(s)]*len(s))
    M=csr_matrix((w,(a,b)),shape=(len(recs)*3,len(names)))
    assert np.allclose(np.asarray(M.sum(1)).ravel(),1)
    eye=np.eye(K)
    def score(s):
        p=(M@eye[s]).reshape(-1,3,K)
        dn=.5*((p[:,0]-p[:,1])**2).sum(1);df=.5*((p[:,0]-p[:,2])**2).sum(1)
        return dn,df
    dn,df=score(state);delta=df-dn
    out={'eligible_focal_regions':len(rr),'triples':len(recs),'distinct_regions_all_roles':len({x for r in recs for x in r[:3]}),'active_species':len(names),'near_distance':float(dn.mean()),'far_distance':float(df.mean()),'gain':float(delta.mean()),'positive_focal_regions':int((delta>1e-12).sum()),'mean_climate_near_far':[float(np.mean([r[k] for r in recs])) for k in (6,7)],'mean_geography_near_far_km':[float(np.mean([r[k] for r in recs])) for k in (8,9)],'nulls':{}}
    # Drop a geographic block in ANY role, not only the focal region.
    blocks={r:(int((c.loc[r,LAT]+90)//30),int((c.loc[r,LON]+180)//60)) for r in c.index}
    used={blocks[x] for r in recs for x in r[:3]};loo=[];remaining=[]
    for g in sorted(used):
        keep=np.array([all(blocks[x]!=g for x in r[:3]) for r in recs])
        if keep.sum()>=10:loo.append(float(delta[keep].mean()));remaining.append(int(keep.sum()))
    out.update(blocks=len(used),valid_block_deletions=len(loo),leave_any_role_block_out_range=[min(loo),max(loo)] if loo else None,min_remaining_triples=min(remaining) if remaining else None)
    # Reuse diagnostics for the selected triples, no new selection.
    donor=collections.Counter(x for r in recs for x in r[1:3])
    out.update(unique_near=len({r[1] for r in recs}),unique_far=len({r[2] for r in recs}),max_donor_reuse=max(donor.values()))
    breadth=collections.Counter(s for p in pools.values() for s in p)
    for key in ('family','genus','genus_breadth'):
        groups=collections.defaultdict(list)
        for i,s in enumerate(names):
            k=(m.family.iloc[i],) if key=='family' else (genus[s],)
            if key=='genus_breadth':k+=(int(np.searchsorted([1,5,20,50],breadth[s],side='left')),)
            groups[k].append(i)
        mov=[np.array(g,int) for g in groups.values() if len(set(state[g]))>1];n=sum(map(len,mov));ref={'movable_groups':len(mov),'movable_species':n,'status':'insufficient_support'}
        if len(recs)>=30 and len(used)>=12 and len(mov)>=10 and n>=30:
            rng=np.random.default_rng(SEED);sim=[]
            for _ in range(REPS):
                st=state.copy()
                for g in mov:st[g]=rng.permutation(st[g])
                x,y=score(st);sim.append(float((y-x).mean()))
            v=np.array(sim);mu=v.mean();obs=delta.mean();ref.update(status='estimated_exploratory',mean=float(mu),q95=np.quantile(v,[.025,.975]).tolist(),upper_tail=float((1+(v>=obs-1e-12).sum())/(REPS+1)),centered_two_sided_tail=float((1+(abs(v-mu)>=abs(obs-mu)-1e-12).sum())/(REPS+1)))
        out['nulls'][key]=ref
    rows=[dict(focal=r[0],near=r[1],far=r[2],n_focal=len(r[3]),n_near=len(r[4]),n_far=len(r[5]),climate_near=r[6],climate_far=r[7],km_near=r[8],km_far=r[9],near_D=float(x),far_D=float(y),gain=float(y-x)) for r,x,y in zip(recs,dn,df)]
    return out,rows

def main(root,out,mode,wcvp=None):
    e,t,c=sources(root);native=None
    if mode=='native':
        assert hashlib.sha256(wcvp.read_bytes()).hexdigest()==WCVP
        sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_macro_stage87'))
        from global_native_floral_signal_tdwg3 import wcvp_regions
        native,_=wcvp_regions(wcvp,set(t.plant))
    result={};rows=[]
    for tr in TRAITS:
        m=t[t.panel.eq(tr)].set_index('plant');names=set(m.index)
        if mode=='native':pools={r:p&names for r,p in native.items()}
        else:
            q=e[e.direct&e.source.ne('')&e.plant.isin(names)&e.region.isin(c.index)]
            pools={r:set(g.plant) for r,g in q.groupby('region')}
        ans,rr=evaluate(pools,c,m,mode);result[tr]=ans;rows.extend([{'panel':tr,**x} for x in rr]);print('STAGE143_ANALOG',mode,tr,json.dumps(ans,allow_nan=False),flush=True)
    if mode=='recorded':
        for tr,(n,g) in zip(TRAITS,[(17,.005680445772650122),(40,-.004853929172997136),(48,-.008673323861894025),(48,-.0010327612133988872)]):
            assert result[tr]['triples']==n and abs(result[tr]['gain']-g)<1e-12,(tr,'original local replay')
    out.mkdir(parents=True,exist_ok=True);pd.DataFrame(rows).to_csv(out/f'{mode}_triples.csv',index=False)
    (out/f'{mode}_summary.json').write_text(json.dumps({'mode':mode,'results':result,'37_prior_holdout_regions_excluded':True,'no_ordinary_IID_pair_inference':True,'documented_states_not_perception':True},indent=2,allow_nan=False)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--mode',choices=['recorded','native'],default='recorded');p.add_argument('--wcvp',type=Path);a=p.parse_args();main(a.archives,a.out,a.mode,a.wcvp)
