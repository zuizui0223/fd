"""Cost-sensitive fixed-order screening, species-disjoint local reference."""
import argparse,functools,hashlib,itertools,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import hypergeom
SHA='2f3d51fed9bd33d11e8f23d23ffad3286236fc9aebe8cd6b4c47ad47577354f9'
COSTS=((1,4),(1,2),(1,1),(2,1),(4,1)); EPS=1e-12
@functools.lru_cache(maxsize=100000)
def screen(n,a,j,c1,c2,B):
    assert 0<=j<=a<=n and c1>0 and c2>0
    if j==0 or B<c1+c2:return 0.
    if j==n:return 1.
    k=np.arange(min(n-j,(B-c1-c2)//c1)+1)
    s=np.ones(len(k))
    for i in range(1,len(k)):s[i]=s[i-1]*(n-j-i+1)/(n-i+1)
    hit=s*j/(n-k);m=(B-c1-c2-k*c1)//c2
    return float(hit@hypergeom.cdf(m,n-j,a-j,k))
def rule(n,a,t,h,c):
    # Cost per rejection ordering: compare mean total query cost per plant.
    v=c*(n-a)-h*(n-t)
    return float(v>0)+.5*float(v==0)
def self_test():
    x=[(1,1),(1,0),(0,1),(0,0),(0,0)]
    for h,t in COSTS:
        for B in (h+t,2*(h+t),3*(h+t)):
            for f,c1,c2 in ((0,h,t),(1,t,h)):
                y=[]
                for perm in itertools.permutations(x):
                    cost=0;hit=False
                    for a in perm:
                        cost+=c1+c2*int(a[f])
                        if cost>B:break
                        if all(a):hit=True;break
                    y.append(hit)
                assert abs(np.mean(y)-screen(len(x),sum(a[f] for a in x),1,c1,c2,B))<EPS
def run(path,out):
    self_test();assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:d=pd.read_csv(z.open('stage151_exact_types.csv'))
    key=['region','hue','tube','n_target','target_species'];a=d[d.pool.eq('native')].merge(d[d.pool.eq('candidate')],on=key,suffixes=('_n','_c'),validate='1:1');assert len(a)==1521 and a.region.nunique()==98 and a.n_target.sum()==6244
    rows=[]
    for x in a.itertuples():
        n,A,T,J=[int(getattr(x,v+'_c')) for v in ('N','hue_count','tube_count','joint_count')]
        rn,ra,rt,rj=[int(getattr(x,v+'_n')-getattr(x,v+'_c')) for v in ('N','hue_count','tube_count','joint_count')]
        assert rn==x.target_species-1 and min(ra,rt,rj)>=0 and rj<=min(ra,rt) and ra+rt-rj<=rn and J<=min(A,T) and A+T-J<=n
        for h,t in COSTS:
            B=10*(h+t);p=screen(n,A,J,h,t,B);q=screen(n,T,J,t,h,B)
            base=1-np.prod([(n-J-i)/(n-i) if n-J>=i else 0 for i in range(10)])
            w=rule(rn,ra,rt,h,t);v=rule(n,A,T,h,t);ref=w*p+(1-w)*q;tar=v*p+(1-v)*q;oracle=max(p,q)
            assert min(p,q)>=base-EPS and oracle<=float(J>0)+EPS
            if (h,t)==(1,1):
                assert np.allclose([base,p,q,oracle],[x.all_two_c,x.hue_first_c,x.tube_first_c,x.oracle_fixed_order_c],atol=EPS,rtol=0)
            rows.append(dict(region=x.region,hue=x.hue,tube=x.tube,n_target=x.n_target,target_species=x.target_species,cost_ratio=f'{h}:{t}',B=B,ref_n=rn,base=base,hue_first=p,tube_first=q,disjoint_order=ref,target_cost_rule=tar,oracle=oracle,disjoint_minus_hue=ref-p,disjoint_minus_tube=ref-q,disjoint_gain=ref-base,oracle_regret=oracle-ref,target_rule_regret=oracle-tar,disjoint_hue_weight=w,order_agreement=w*v+(1-w)*(1-v),ceiling=float(J>0)))
    d=pd.DataFrame(rows);metrics=list(d.columns[8:]);out.mkdir(parents=True,exist_ok=True);d.to_csv(out/'stage152_types.csv',index=False)
    res={}
    for cost,g in d.groupby('cost_ratio',sort=False):
        res[cost]={}
        for mode in ['species_weighted','class_balanced']:
            w=g.n_target/g.target_species if mode=='species_weighted' else 1/g.groupby('region').region.transform('size');assert np.allclose(w.groupby(g.region).sum(),1)
            v=g[metrics].mul(w,axis=0).groupby(g.region).sum();m=v.mean()
            best='hue_first' if m.hue_first>=m.tube_first else 'tube_first';diff=v.disjoint_order-v[best]
            res[cost][mode]={'means':m.to_dict(),'best_global_fixed':best,'disjoint_minus_best_fixed':float(diff.mean()),'positive_regions':int((diff>EPS).sum()),'negative_regions':int((diff<-EPS).sum()),'leave_region_range':[float(((diff.sum()-diff)/(len(diff)-1)).min()),float(((diff.sum()-diff)/(len(diff)-1)).max())]}
    # Independently computed local anchors; no threshold adjustment.
    expected={'1:4':0.,'1:2':.00009143465326859816,'1:1':.01485751888157971,'2:1':-.00033449513216478744,'4:1':0.}
    for k,v in expected.items():
        assert abs(res[k]['species_weighted']['disjoint_minus_best_fixed']-v)<EPS
    assert res['1:1']['species_weighted']['positive_regions']==88
    assert (a.N_n==a.N_c).sum()==0
    (out/'stage152.json').write_text(json.dumps({'regions':98,'type_rows':1521,'target_incidences':6244,'empty_disjoint_reference_rows':int((a.N_n==a.N_c).sum()),'costs_hypothetical':True,'no_independent_geographic_training_or_actual_cognition':True,'results':res},indent=2)+'\n')
    print("STAGE152_COST_TRANSFER",json.dumps(res,allow_nan=False),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--outdir',type=Path,required=True);a=p.parse_args();run(a.archive,a.outdir)
