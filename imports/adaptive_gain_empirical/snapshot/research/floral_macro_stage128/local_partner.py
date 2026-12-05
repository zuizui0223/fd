"""Source-stratified GloBI grid-level recorded floral repertoire dispersion."""
import argparse,collections,hashlib,json,random,zipfile
from pathlib import Path
import numpy as np,pandas as pd
SHA='7483332ca3ff20df86902ba4278f976a7a9633246bf7ade5f263f990c3903b32'
REPS=199; PERMS=999; SEED=20261202

def load(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        receipt=json.loads(z.read('stage125_global_portfolio_receipt.json'))
        e=pd.read_csv(z.open('stage125_native_trait_matched_edge_checkpoint.csv.gz'),compression='gzip',keep_default_na=False)
        t=pd.read_csv(z.open('stage125_trait_state_checkpoint.csv'),keep_default_na=False)
    assert receipt['scope_complete'] and len(e)==45518 and len(t)==5350 and e.direct.sum()==26246
    assert not t.duplicated(['panel','plant']).any()
    return e,t

def distance(labels):
    x=np.array([v[0] for v in labels],float);D=abs(x[:,None]-x[None,:])/3
    for i in range(1,len(labels[0])):
        a=np.array([v[i] for v in labels]);D+=(a[:,None]!=a[None,:])
    return D/len(labels[0])

def roster_matrix(rows,n):
    k=np.array([len(v) for v in rows]);a=np.zeros((len(rows),n))
    for i,r in enumerate(rows):a[i,list(r)]=1
    s=k>=2;z=a[s];w=1/(k[s]*(k[s]-1)*s.sum());W=z.T@(z*w[:,None]);np.fill_diagonal(W,0)
    assert np.isclose(W.sum(),1)
    return W

def trade(rows,rng):
    i,j=rng.sample(range(len(rows)),2);a,b=rows[i],rows[j];s=a&b;x=a-s;y=b-s
    if not x or not y:return False
    u=x|y;v=set(rng.sample(sorted(u),len(x)));rows[i]=s|v;rows[j]=s|(u-v);return v!=x

def margins(rows):return [len(a) for a in rows],collections.Counter(p for a in rows for p in a)

def local_weights(rows,n,rng,reps=REPS):
    obs=roster_matrix(rows,n);rows=[set(v) for v in rows];before=margins(rows)
    for _ in range(10*len(rows)):trade(rows,rng)
    ref=np.zeros((n,n));moves=0
    for _ in range(reps):
        for j in range(2*len(rows)):moves+=trade(rows,rng)
        ref+=roster_matrix(rows,n)/reps
    assert margins(rows)==before
    return obs,ref,moves

def panel(e,t,scale):
    q=e[e.direct & e.plant.isin(t.plant)&e.source.ne('')].copy();x,y='x'+str(scale),'y'+str(scale)
    q=q.drop_duplicates(['source',x,y,'bee','plant']);names=sorted(q.plant.unique());ix={p:i for i,p in enumerate(names)}
    t=t.set_index('plant').loc[names];D=distance([json.loads(v) for v in t.state_label]);N=len(names)
    W=collections.defaultdict(lambda:np.zeros((N,N)));rows=[];focal=set();regions=set();rng=random.Random(SEED)
    for (s,cx,cy),g in q.groupby(['source',x,y],sort=True):
        plant=sorted(g.plant.unique());bees=g.groupby('bee').plant.agg(set);multi=bees[bees.map(len)>=2]
        if len(plant)<5 or len(bees)<5 or len(multi)<5:continue
        i={p:j for j,p in enumerate(plant)};rr=[{i[p] for p in r} for r in bees];J=np.array([ix[p] for p in plant]);o,n,m=local_weights(rr,len(plant),rng)
        dd=D[np.ix_(J,J)];obs=float(np.sum(o*dd));ref=float(np.sum(n*dd));gain=ref-obs;W[s][np.ix_(J,J)]+=n-o
        rows.append(dict(source=s,cell=(int(cx),int(cy)),multi=len(multi),obs=obs,ref=ref,gain=gain,moves=m));focal.update(multi.index);regions.update(g.region)
    if not rows:return {'status':'no_support'}
    a=pd.DataFrame(rows);b=a.groupby('source')[['obs','ref','gain']].mean()
    for s in W:W[s]/=int((a.source==s).sum())
    w=sum(W.values())/len(W);obs=float((w*D).sum());assert abs(obs-b.gain.mean())<1e-10
    groups=collections.defaultdict(list)
    for i,p in enumerate(names):groups[(t.family.iloc[i],p.split()[0])].append(i)
    active=set(np.nonzero(abs(w)>1e-15)[0])|set(np.nonzero(abs(w)>1e-15)[1]);mov=[g for g in groups.values() if len({t.state.iloc[i] for i in g})>1 and active.intersection(g)]
    ii,jj=np.nonzero(abs(w)>1e-15);ww=w[ii,jj];r=np.random.default_rng(SEED);sim=[]
    for _ in range(PERMS):
        p=np.arange(N)
        for g in mov:p[g]=r.permutation(g)
        sim.append(float(ww@D[p[ii],p[jj]]))
    sim=np.array(sim);center=float(sim.mean());genera={v.split()[0] for v in focal};loo={s:float(b.drop(s).gain.mean()) for s in b.index if len(b)>1};exclusions={}
    for label,bad in [('exclude_EuPP',['Lanuza et al. 2025']),('exclude_iNaturalist',['iNaturalist']),('exclude_both',['Lanuza et al. 2025','iNaturalist'])]:
        z=b.drop(bad,errors='ignore');ar=a[~a.source.isin(bad)];exclusions[label]={'sources':len(z),'source_cells':len(ar),'mean_gain':float(z.gain.mean()) if len(z) else None}
    gate=len(b)>=10 and len(a)>=30 and len(focal)>=50 and len(genera)>=20
    return {'status':'estimated_exploratory' if gate else 'insufficient_source_support_descriptive','source_gate':bool(gate),'source_cells':len(a),'unique_grid_cells':int(a.cell.nunique()),'source_labels':len(b),'focal_bee_cell_records':int(a.multi.sum()),'unique_focal_bees':len(focal),'focal_bee_genera':len(genera),'TDWG_regions_in_eligible_cells':len(regions),'plant_source_universe':N,'active_plant_species':len(active),'frozen_cells':int((a.moves==0).sum()),'source_equal_means':{k:float(v) for k,v in b.mean().items()},'relative_reduction':float(obs/b.ref.mean()) if b.ref.mean()>0 else None,'positive_source_labels':int((b.gain>0).sum()),'positive_source_cells':int((a.gain>0).sum()),'source_equal_results':{s:{k:float(v) for k,v in row.items()} for s,row in b.iterrows()},'leave_one_source_out':loo,'exclusions':exclusions,'lineage_null':{'movable_species':sum(len(set(g)&active) for g in mov),'movable_genera':len(mov),'mean':center,'q95':np.quantile(sim,[.025,.975]).tolist(),'upper_tail':float((1+sum(sim>=obs-1e-12))/(PERMS+1)),'centered_two_sided_tail':float((1+sum(abs(sim-center)>=abs(obs-center)-1e-12))/(PERMS+1))}}

def self_test():
    rows=[{0,1},{1,2},{0},{2,3},{1,3}];o,n,m=local_weights(rows,4,random.Random(1),11);assert np.isclose(o.sum(),1) and np.isclose(n.sum(),1)
    D=distance([[0,'a'],[3,'b'],[0,'a']]);assert D[0,1]==1 and D[0,2]==0 and np.allclose(D,D.T)

def run(path):
    self_test();e,t=load(path);out={}
    for name in ['author_morphology','NHM_tube_hue']:
        for scale in [500000,1000000]:
            k=name+'_'+str(scale);out[k]=panel(e,t[t.panel.eq(name)],scale);print(k,json.dumps(out[k],allow_nan=False),flush=True)
    return {'source_sha256':SHA,'fixed_degree_draws':REPS,'coherent_genus_label_draws':PERMS,'seed':SEED,'results':out,'source_labels_not_independent_studies':True,'grid_pools_not_local_census':True,'no_actual_preference_or_causal_function_claim':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();r=run(a.archive);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(r,indent=2,sort_keys=True,allow_nan=False)+'\n')
