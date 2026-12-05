#!/usr/bin/env python3
"""Fixed-cost sequential screening in frozen Stage150 rosters.
Perfect unit-cost binary queries, known target, random unrevisited ordering.
These are model probabilities, not actual foraging or cognitive measurements.
"""
import argparse,collections,functools,hashlib,itertools,json,sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
ID=15774696861
SHA='d0dfb7b610513f0fb4fb8015f070675b95412bee9da6a39a47c92846b1e17c7a'
M=20; B=20; TOL=2e-12; EPS=1e-12
KEYS=('all_two','hue_first','tube_first','oracle_fixed_order','hue_gain','tube_gain','oracle_gain','oracle_minus_hue','hue_minus_tube','structural_ceiling','hue_gap_to_ceiling','oracle_gap_to_ceiling')
@functools.lru_cache(maxsize=512)
def presence(n,m):
    assert 0<=m<=n
    k=np.arange(n+1);q=np.ones(n+1)
    for i in range(m):q*=np.maximum(n-k-i,0)/(n-i)
    return 1-q
@functools.lru_cache(maxsize=200000)
def screening(n,a,j,b=B):
    assert 0<=j<=a<=n
    if not j or b<2:return 0.
    # k nonjoint plants before first joint match. Among them, the count
    # carrying the first trait is hypergeometric and adds one query each.
    k=np.arange(min(n-j,b-2)+1)
    surv=np.ones(len(k))
    for i in range(1,len(k)):surv[i]=surv[i-1]*(n-j-i+1)/(n-i+1)
    hit=surv*j/(n-k)
    if n==j:return 1.
    v=float(hit@hypergeom.cdf(b-2-k,n-j,a-j,k))
    assert -EPS<=v<=1+EPS
    return min(1.,max(0.,v))
def scores(n,a,c,j):
    both=float(presence(n,min(n,B//2))[j]);h=screening(n,a,j);t=screening(n,c,j);o=max(h,t);ceil=float(j>0)
    assert min(h,t)>=both-EPS and o<=ceil+EPS
    assert (h>=t-EPS if a<=c else t>=h-EPS)
    return np.array([both,h,t,o,h-both,t-both,o-both,o-h,h-t,ceil,ceil-h,ceil-o])
def candidates(n,ph,pt,pj,pboth):
    p=presence(n,M)
    A=np.flatnonzero(abs(p-ph)<=TOL);C=np.flatnonzero(abs(p-pt)<=TOL);J=np.flatnonzero(abs(p-pj)<=TOL)
    U=np.flatnonzero(abs(p-(ph+pt-pboth))<=3*TOL);us=set(U.tolist())
    vals=[(int(a),int(c),int(j)) for j in J for a in A if a>=j for c in C if c>=j and a+c-j<=n and a+c-j in us]
    assert vals,(n,ph,pt,pj,pboth)
    return vals
def self_test():
    for counts in [(2,1,2,1),(0,3,1,2),(6,0,0,0),(1,0,0,5)]:
        j,h,t,z=counts;n=sum(counts);x=[(1,1)]*j+[(1,0)]*h+[(0,1)]*t+[(0,0)]*z
        for b in (2,3,5,8):
            for first,a in ((0,j+h),(1,j+t)):
                success=[]
                for p in itertools.permutations(x):
                    cost=0;hit=False
                    for y in p:
                        cost+=1+int(y[first])
                        if cost>b:break
                        if all(y):hit=True;break
                    success.append(hit)
                assert abs(screening(n,a,j,b)-np.mean(success))<EPS
    print('STAGE151_SELF_TEST_PASS',flush=True)
def parent(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:d=pd.read_csv(z.open('stage150_structural_types.csv'))
    assert len(d)==1521 and d.region.nunique()==98 and d.n_target.sum()==6244
    return d
def probabilities(x,pool):
    return [getattr(x,pool+'_'+v) for v in ('hue_present','tube_present','joint_present','both_marginals_present')]
def bound_table(d):
    rows=[]
    for x in d.itertuples():
        for pool,n in [('native',int(x.native_species)-1),('candidate',int(x.candidate_species))]:
            vals=candidates(n,*probabilities(x,pool))
            m=np.array([scores(n,*v) for v in vals]);lo=m.min(0);hi=m.max(0)
            row={'region':x.region,'hue':x.hue,'tube':x.tube,'n_target':x.n_target,'target_species':x.target_species,'pool':pool,'N':n,'feasible_count_triples':len(vals),'joint_count_min':min(v[2] for v in vals),'joint_count_max':max(v[2] for v in vals),'hue_always_rarer':all(a<c for a,c,j in vals),'tube_always_rarer':all(a>c for a,c,j in vals),'possible_order_tie':any(a==c for a,c,j in vals)}
            row.update({k+'_lo':float(a) for k,a in zip(KEYS,lo)});row.update({k+'_hi':float(a) for k,a in zip(KEYS,hi)})
            rows.append(row)
    return pd.DataFrame(rows)
def aggregate(g,cols,mode):
    w=g.n_target/g.target_species if mode=='species_weighted' else 1/g.groupby('region').region.transform('size')
    assert np.allclose(w.groupby(g.region).sum(),1,atol=EPS,rtol=0)
    return g[cols].mul(w,axis=0).groupby(g.region).sum()
def summarize_bounds(a):
    res={};cols=[k+'_'+b for k in KEYS for b in ('lo','hi')]
    for pool,g in a.groupby('pool'):
        res[pool]={'rows':len(g),'ambiguous_count_rows':int((g.feasible_count_triples>1).sum()),'max_feasible_counts':int(g.feasible_count_triples.max()),'ambiguous_joint_rows':int((g.joint_count_min!=g.joint_count_max).sum()),'metrics':{}}
        for mode in ('species_weighted','class_balanced'):
            v=aggregate(g,cols+['hue_always_rarer','tube_always_rarer','possible_order_tie'],mode);s=v.mean()
            res[pool]['metrics'][mode]={k:[float(s[k+'_lo']),float(s[k+'_hi'])] for k in KEYS}
            res[pool]['metrics'][mode].update({k:float(s[k]) for k in ('hue_always_rarer','tube_always_rarer','possible_order_tie')})
            res[pool]['metrics'][mode]['max_bound_width']=float(max(s[k+'_hi']-s[k+'_lo'] for k in KEYS))
            res[pool]['metrics'][mode]['hue_gain_leave_region_range']=[float(((v.hue_gain_lo.sum()-v.hue_gain_lo)/(len(v)-1)).min()),float(((v.hue_gain_hi.sum()-v.hue_gain_hi)/(len(v)-1)).max())]
            res[pool]['metrics'][mode]['oracle_minus_hue_positive_regions_certified']=int((v.oracle_minus_hue_lo>EPS).sum())
    return res
def exact(root,wcvp,d,bounds):
    # Restore original source and exact membership; no model outcome used
    # to select the cohort. A native-roster order is not independent training.
    ROOT=Path(__file__).resolve().parents[1]
    sys.path.insert(0,str(ROOT/'floral_macro_stage148'))
    from joint_representation import source,verify,WCVP
    verify(wcvp,WCVP);e,j=source(root)
    sys.path.insert(0,str(ROOT/'floral_macro_stage87'))
    from global_native_floral_signal_tdwg3 import wcvp_regions
    ns,wa=wcvp_regions(wcvp,set(j.index));pools={r:p&set(j.index) for r,p in ns.items()}
    q=e[e.direct&e.source.ne('')&e.plant.isin(j.index)][['region','plant']].drop_duplicates()
    by=q.groupby('region').plant.agg(set).to_dict();f=q.groupby('plant').region.nunique()
    multi=set(f[f>=2].index);single=set(f[f==1].index)
    rows=[]
    for region,g in d.groupby('region'):
        native=pools[region];cand=native&(multi|(single-by.get(region,set())))
        target=native-cand
        def mat(s):
            a=j.loc[sorted(s)];z=np.zeros((11,4),int);np.add.at(z,(a.hue.to_numpy(int),a.tube.to_numpy(int)),1)
            return z
        nm=mat(native);cm=mat(cand);tm=nm-cm
        assert set(zip(*np.nonzero(tm)))==set(zip(g.hue,g.tube))
        for x in g.itertuples():
            assert (len(native),len(cand),len(target))==(x.native_species,x.candidate_species,x.target_species)
            h,t=int(x.hue),int(x.tube);assert tm[h,t]==x.n_target
            # Exclude the focal target from native. It is not a candidate.
            count={}
            for pool,z in [('native',nm),('candidate',cm)]:
                k=int(pool=='native')
                n=int(z.sum())-k;a=int(z[h,:].sum())-k;c=int(z[:,t].sum())-k;u=int(z[h,t])-k
                count[pool]=(n,a,c,u)
                p=presence(n,M)
                exp=[p[a],p[c],p[u],p[a]+p[c]-p[a+c-u]]
                assert np.allclose(exp,probabilities(x,pool),atol=TOL,rtol=0)
            _,a,c,_=count['native'];nh=float(a<c)+.5*float(a==c)
            for pool,(n,a,c,u) in count.items():
                v=scores(n,a,c,u);r={'region':region,'hue':h,'tube':t,'n_target':x.n_target,'target_species':x.target_species,'pool':pool,'N':n,'hue_count':a,'tube_count':c,'joint_count':u,'native_order_hue_probability':nh}
                r.update(dict(zip(KEYS,v.tolist())))
                r['native_derived_order']=nh*v[1]+(1-nh)*v[2]
                r['native_derived_gain']=r['native_derived_order']-v[0]
                r['native_derived_minus_hue']=r['native_derived_order']-v[1]
                r['native_derived_minus_tube']=r['native_derived_order']-v[2]
                r['oracle_minus_native_derived']=v[3]-r['native_derived_order']
                assert r['oracle_minus_native_derived']>=-EPS
                rows.append(r)
    a=pd.DataFrame(rows)
    m=a.merge(bounds,on=['region','hue','tube','pool'],validate='1:1',suffixes=('','_bound'))
    assert len(m)==3042
    for k in KEYS:assert ((m[k]>=m[k+'_lo']-TOL)&(m[k]<=m[k+'_hi']+TOL)).all(),k
    cols=list(KEYS)+['native_derived_order','native_derived_gain','native_derived_minus_hue','native_derived_minus_tube','oracle_minus_native_derived','native_order_hue_probability']
    res={}
    for pool,g in a.groupby('pool'):
        res[pool]={}
        for mode in ('species_weighted','class_balanced'):
            v=aggregate(g,cols,mode);loo=(v.sum()-v)/(len(v)-1)
            res[pool][mode]={'means':v.mean().to_dict(),'leave_region_range':{k:[float(loo[k].min()),float(loo[k].max())] for k in cols},'native_order_advantage_vs_hue_positive_regions':int((v.native_derived_minus_hue>EPS).sum()),'native_order_advantage_vs_tube_positive_regions':int((v.native_derived_minus_tube>EPS).sum())}
    return {'source_audit':wa,'all_parent_probabilities_and_bounds_replayed':True,'results':res,'native_order_not_independently_trained':True},a
def run():
    p=argparse.ArgumentParser();p.add_argument('--archives',type=Path);p.add_argument('--wcvp',type=Path);p.add_argument('--outdir',type=Path);p.add_argument('--mode',choices=['bounds','exact'],default='bounds');p.add_argument('--self-test',action='store_true');a=p.parse_args();self_test()
    if a.self_test:return
    d=parent(a.archives/f'github-actions-artifact-{ID}.zip');b=bound_table(d);res=summarize_bounds(b)
    # Independently computed actual local anchors.
    for pool,k,expect in [('native','all_two',[.5512380757114456]*2),('native','oracle_fixed_order',[.6803564707584077,.680367544892112]),('candidate','hue_gain',[.06462145788753922,.12407275400545105]),('candidate','oracle_fixed_order',[.6151259679615054,.6416520692885883])]:
        assert np.allclose(res[pool]['metrics']['species_weighted'][k],expect,atol=TOL,rtol=0)
    assert res['candidate']['ambiguous_count_rows']==796 and res['native']['ambiguous_count_rows']==79
    a.outdir.mkdir(parents=True,exist_ok=True);b.to_csv(a.outdir/'stage151_bounds.csv',index=False)
    out={'regions':98,'target_incidences':6244,'type_rows':1521,'query_budget':B,'source_m':M,'policy_costs_equal_assumed':True,'random_unrevisited_donor_order':True,'oracle_knows_target_specific_marginal_counts':True,'bounds_from_all_feasible_integer_counts':True,'bounds_not_confidence_intervals':True,'no_actual_pollinator_behavior_or_function_claim':True,'bounds':res}
    print('STAGE151_BOUNDS',json.dumps(res,allow_nan=False),flush=True)
    if a.mode=='exact':
        z,x=exact(a.archives,a.wcvp,d,b);out['exact']=z;x.to_csv(a.outdir/'stage151_exact_types.csv',index=False)
        print('STAGE151_EXACT',json.dumps(z,allow_nan=False),flush=True)
    (a.outdir/f'stage151_{a.mode}.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':run()
