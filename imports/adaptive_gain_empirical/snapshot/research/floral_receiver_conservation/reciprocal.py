#!/usr/bin/env python3
"""Reciprocal receiver identity x region contrast; fixed positive recorded links.
Species-weighted profiles, not visitation intensity, actual availability or sensory use.
"""
import argparse,collections,itertools,hashlib,json,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import csr_matrix
SHA='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
PANELS=('NHM_hue','NHM_tube','author_shape','author_symmetry')
SEED=20261204;REPS=999;MIN_POOL=20;MIN_HOST=5;MIN_GENERA=3

def profile(h,pool,groups=None):
    assert h and h<=pool
    v=collections.Counter({p:1/len(h) for p in h})
    if groups is not None:
        k=collections.Counter(groups[p] for p in h);n=collections.Counter(groups[p] for p in pool)
        for p in pool:
            if groups[p] in k:v[p]-=k[groups[p]]/n[groups[p]]/len(h)
    return dict(v)
def matrix(rows,ix):
    r=[];c=[];v=[]
    for i,a in enumerate(rows):
        for p,x in a.items():
            if abs(x)>1e-15:r.append(i);c.append(ix[p]);v.append(x)
    return csr_matrix((v,(r,c)),shape=(len(rows),len(ix)))
def roster_ok(h):return len(h)>=MIN_HOST and len({p.split()[0] for p in h})>=MIN_GENERA

def collect(e,t,scope):
    plant=set(t.plant);family=dict(zip(t.plant,t.family));genus={p:(family[p],p.split()[0]) for p in plant}
    q=e[e.direct&e.source.ne('')&e.plant.isin(plant)][['source','region','bee','plant','bee_family']].drop_duplicates()
    bf=q.groupby('bee').bee_family.agg(set);bf={b:next(iter(s)) for b,s in bf.items() if len(s)==1 and next(iter(s))!=''}
    q=q[q.bee.isin(bf)]
    pools={};hosts={}
    for k,g in q.groupby(['source','region'],sort=True):
        if g.plant.nunique()<MIN_POOL or g.bee.nunique()<5:continue
        pools[k]=set(g.plant);hosts[k]={b:set(h.plant) for b,h in g.groupby('bee')}
    rows=[]
    for u,v in itertools.combinations(sorted(pools),2):
        if u[1]==v[1] or (scope!='same_source' and u[0]==v[0]) or (scope=='same_source' and u[0]!=v[0]):continue
        p=pools[u]-pools[v];q=pools[v]-pools[u]
        if scope=='genus_disjoint':
            common={genus[z] for z in pools[u]}&{genus[z] for z in pools[v]};p={z for z in p if genus[z] not in common};q={z for z in q if genus[z] not in common}
        if min(len(p),len(q))<MIN_POOL:continue
        cand={b:(hosts[u][b]&p,hosts[v][b]&q) for b in hosts[u].keys()&hosts[v].keys()}
        cand={b:(h,k) for b,(h,k) in cand.items() if roster_ok(h) and roster_ok(k)}
        for b,c in itertools.combinations(sorted(cand),2):
            if bf[b]!=bf[c]:continue
            a,k=cand[b];d,l=cand[c]
            row={'unit1':u,'unit2':v,'source_pair':tuple(sorted([u[0],v[0]])),'bee1':b,'bee2':c,'receiver_same_genus':b.split()[0]==c.split()[0], 'counts':[len(a),len(d),len(k),len(l)]}
            for mode,groups in [('raw',None),('family',family),('genus',genus)]:
                row[mode]=[profile(h,pool,groups) for h,pool in [(a,p),(d,p),(k,q),(l,q)]]
            rows.append(row)
    return rows,set().union(*pools.values()),len(pools)

def weights(rows):
    unit=collections.Counter((r['unit1'],r['unit2']) for r in rows)
    sp=collections.Counter(tuple(sorted([a[0],b[0]])) for a,b in unit)
    w=np.array([1/(len(sp)*sp[r['source_pair']]*unit[r['unit1'],r['unit2']]) for r in rows]);assert abs(w.sum()-1)<1e-10
    return w

def summary(rows,t,universe,scope,nunits):
    if not rows:return {'rows':0,'status':'insufficient_support','eligible_units':nunits}
    names=sorted(universe);ix={p:i for i,p in enumerate(names)};t=t.set_index('plant').loc[names];st=t.state.to_numpy(int);K=int(st.max())+1
    w=weights(rows);src={u[0] for r in rows for u in (r['unit1'],r['unit2'])};unit={(r['unit1'],r['unit2']) for r in rows};bs={r[k] for r in rows for k in ('bee1','bee2')};bg={b.split()[0] for b in bs}
    s={'rows':len(rows),'unit_pairs':len(unit),'sources':len(src),'source_pairs':len({r['source_pair'] for r in rows}),'receiver_species':len(bs),'receiver_genera':len(bg),'same_receiver_genus_rows':sum(r['receiver_same_genus'] for r in rows),'eligible_units':nunits,'median_host_counts':np.median([r['counts'] for r in rows],axis=0).tolist(), 'support_gate':bool(len(src)>=10 and len(unit)>=30 and len(bs)>=50 and len(bg)>=20),'results':{}}
    mats={}
    for mode in ('raw','family','genus'):
        aa,bb,cc,dd=[matrix([r[mode][i] for r in rows],ix) for i in range(4)]
        a,b,c,d=[m@np.eye(K)[st] for m in (aa,bb,cc,dd)]
        same=((a-c)**2+(b-d)**2).sum(1)/2;cross=((a-d)**2+(b-c)**2).sum(1)/2
        A=aa-bb;B=cc-dd;val=np.einsum('ij,ij->i',a-b,c-d);assert np.max(abs(cross-same-val))<1e-12
        mats[mode]=(A,B)
        an=np.linalg.norm(a-b,axis=1);bn=np.linalg.norm(c-d,axis=1)
        structural=(np.asarray(abs(A).sum(1)).ravel()>1e-12)&(np.asarray(abs(B).sum(1)).ravel()>1e-12)
        nonzero=(an>1e-12)&(bn>1e-12)
        leave=[]
        for source in sorted(src):
            ids=[i for i,r in enumerate(rows) if source not in r['source_pair']]
            if ids:leave.append(float(weights([rows[i] for i in ids])@val[ids]))
        by=[]
        for key in sorted(unit):
            ids=[i for i,r in enumerate(rows) if (r['unit1'],r['unit2'])==key];by.append(float(val[ids].mean()))
        s['results'][mode]={'same_squared_distance':float(w@same),'cross_squared_distance':float(w@cross),'identity_alignment':float(w@val),'both_regions_nonzero_species_coefficients':int(structural.sum()),'both_regions_nonzero_trait_contrasts':int(nonzero.sum()),'nonzero_trait_contrast_weight':float(w@nonzero),'alignment_absolute_bound':float(w@(an*bn)),'positive_unit_pairs':int(sum(v>1e-12 for v in by)),'leave_source_out_range':[min(leave),max(leave)] if leave else None}
    rng=np.random.default_rng(SEED)
    for mode in ('family','genus'):
        groups=collections.defaultdict(list)
        for i,p in enumerate(names):groups[(t.family.iloc[i],p.split()[0]) if mode=='genus' else t.family.iloc[i]].append(i)
        active=set().union(*(set(a.indices)|set(b.indices) for a,b in mats.values()))
        movable=[np.array(g) for g in groups.values() if len(set(st[g]))>1 and active.intersection(g)]
        nactive=sum(len(active.intersection(g)) for g in movable)
        out={'movable_strata':len(movable),'active_movable_species':nactive}
        if len(movable)>=10 and nactive>=30:
            vals=[]
            for _ in range(REPS):
                z=st.copy()
                for g in movable:z[g]=rng.permutation(st[g])
                Z=np.eye(K)[z];vals.append([float(w@np.einsum('ij,ij->i',a@Z,b@Z)) for a,b in mats.values()])
            v=np.asarray(vals);obs=np.array([r['identity_alignment'] for r in s['results'].values()]);mu=v.mean(0)
            out.update(status='descriptive',draws=REPS,results={k:{'mean':float(mu[i]),'q025_q975':np.quantile(v[:,i],[.025,.975]).tolist(),'upper_tail':float((1+(v[:,i]>=obs[i]-1e-12).sum())/(REPS+1)),'centered_two_sided_tail':float((1+(abs(v[:,i]-mu[i])>=abs(obs[i]-mu[i])-1e-12).sum())/(REPS+1))} for i,k in enumerate(mats)})
        else:out['status']='insufficient_movable_support'
        s['null_'+mode]=out
    return s

def self_test():
    a,b,c,d=[np.array(v,float) for v in ([1,0],[0,1],[.9,.1],[.2,.8])]
    assert np.isclose((((a-d)**2+(b-c)**2).sum()-((a-c)**2+(b-d)**2).sum())/2,(a-b)@(c-d))
    assert abs(sum(profile({'a a','b b'},{'a a','a b','b b'},{'a a':'a','a b':'a','b b':'b'}).values()))<1e-12

def run(path):
    self_test();assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(path) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False);t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and int(e.direct.sum())==56143
    out={}
    for panel in PANELS:
        tr=t[t.panel.eq(panel)];out[panel]={}
        for scope in ('species_disjoint','genus_disjoint','same_source'):
            rows,universe,nunits=collect(e,tr,scope);res=summary(rows,tr,universe,scope,nunits);out[panel][scope]=res
            print(panel,scope,json.dumps({k:v for k,v in res.items() if k!='results' and not k.startswith('null_')}),flush=True)
    return {'source_sha256':SHA,'results':out,'reciprocal_squared_distance_identity_verified':True,'source_labels_not_independent':True,'no_cognition_or_function_claim':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive',type=Path);p.add_argument('out',type=Path);a=p.parse_args();r=run(a.archive);a.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
