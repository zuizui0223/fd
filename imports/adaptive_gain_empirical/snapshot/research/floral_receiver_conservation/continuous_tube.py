#!/usr/bin/env python3
"""Fixed-cohort continuous tube length comparison. Original botanical descriptions, not measured local flowers.
Ranks use complete original source; weighted CDF embedding measures distribution distance.
"""
import argparse,collections,hashlib,json,re,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from reciprocal import collect,weights,matrix,SHA,SEED,REPS
NHM_SHA='efa944763aa5971f7642f063295436119c9cafae204325922e9979f3214d1d85'

def load_nhm(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==NHM_SHA
    with zipfile.ZipFile(path) as z:d=pd.read_csv(z.open('combined/original_NHM_text_traits_compact.csv'),low_memory=False)
    assert len(d)==59369
    def num(v):
        m=re.fullmatch(r'\s*(\d+(?:\.\d+)?)\s*(?:cm)?\s*',str(v),re.I)
        return float(m[1]) if m and 0<float(m[1])<150 else np.nan
    d['plant']=d.taxon.str.casefold().str.strip();d=d[d.plant.str.fullmatch(r'[a-z][a-z-]* [a-z][a-z-]*')].copy()
    for k,short in [('min','lo'),('max','hi')]:d[short]=d[f'corolla tube {k}. length [cm]'].map(num)
    d=d[d.lo.notna()&d.hi.notna()&d.lo.le(d.hi)].copy();assert len(d)==11252 and d.plant.is_unique
    d['rank']=(rankdata(d.hi)-.5)/len(d)
    d['log_rank']=(np.log10(d.hi)-np.log10(d.hi).mean())/np.log10(d.hi).std(ddof=0)
    cuts=np.quantile(d.hi,[.25,.5,.75]);d['bin']=np.digitize(d.hi,cuts)
    return d[['plant','lo','hi','rank','log_rank','bin']],cuts

def basis(r):
    # Integral over t in [0,1] of squared differences of weighted CDFs.
    knots=np.unique(np.r_[0,r,1]);width=np.diff(knots)
    return (r[:,None]<=knots[:-1][None,:])*np.sqrt(width)[None,:]

def audit(rows,t,universe,nunits):
    if not rows:return {'rows':0,'status':'insufficient_support'}
    names=sorted(universe);ix={p:i for i,p in enumerate(names)};t=t.set_index('plant').loc[names]
    w=weights(rows);src={u[0] for r in rows for u in (r['unit1'],r['unit2'])};unit={(r['unit1'],r['unit2']) for r in rows};bs={r[k] for r in rows for k in ('bee1','bee2')};bg={b.split()[0] for b in bs}
    out={'rows':len(rows),'unit_pairs':len(unit),'sources':len(src),'receiver_species':len(bs),'receiver_genera':len(bg),'support_gate':bool(len(src)>=10 and len(unit)>=30 and len(bs)>=50 and len(bg)>=20),'modes':{}}
    r=t['rank'].to_numpy();emb={'rank_cdf':basis(r),'rank_mean':r[:,None],'log10_standardized_mean':t.log_rank.to_numpy()[:,None],'four_bins':np.eye(4)[t.state.to_numpy(int)]}
    mats={};parts={};obs={}
    for mode in ('raw','family','genus'):
        aa,bb,cc,dd=[matrix([row[mode][i] for row in rows],ix) for i in range(4)];A=aa-bb;B=cc-dd;mats[mode]=(A,B);out['modes'][mode]={}
        for key,E in emb.items():
            a,b,c,d=[M@E for M in (aa,bb,cc,dd)];u=a-b;v=c-d
            same=((a-c)**2+(b-d)**2).sum(1)/2;cross=((a-d)**2+(b-c)**2).sum(1)/2;val=np.einsum('ij,ij->i',u,v);assert np.max(abs(cross-same-val))<1e-10
            norm=np.linalg.norm(u,axis=1)*np.linalg.norm(v,axis=1);leave=[]
            for s in sorted(src):
                ii=[i for i,row in enumerate(rows) if s not in row['source_pair']]
                if ii:leave.append(float(weights([rows[i] for i in ii])@val[ii]))
            o={'alignment':float(w@val),'both_nonzero':int(((np.linalg.norm(u,axis=1)>1e-12)&(np.linalg.norm(v,axis=1)>1e-12)).sum()),'bound':float(w@norm),'same_distance':float(w@same),'cross_distance':float(w@cross),'leave_source_out_range':[min(leave),max(leave)] if leave else None};out['modes'][mode][key]=o;obs[mode,key]=o['alignment']
    active=set().union(*(set(a.indices)|set(b.indices) for a,b in mats.values()));rng=np.random.default_rng(SEED)
    for typ in ('family','genus'):
        groups=collections.defaultdict(list)
        for i,p in enumerate(names):groups[(t.family.iloc[i],p.split()[0]) if typ=='genus' else t.family.iloc[i]].append(i)
        mov=[np.array(g) for g in groups.values() if len(set(r[g]))>1 and active.intersection(g)];n=sum(len(active.intersection(g)) for g in mov)
        z={'movable_strata':len(mov),'active_movable_species':n}
        if len(mov)>=10 and n>=30:
            vals=[];keys=list(obs)
            for _ in range(REPS):
                p=np.arange(len(names))
                for g in mov:p[g]=rng.permutation(g)
                vals.append([float(w@np.einsum('ij,ij->i',mats[m][0]@emb[k][p],mats[m][1]@emb[k][p])) for m,k in keys])
            v=np.array(vals);mu=v.mean(0);z['results']={}
            for j,(m,k) in enumerate(keys):
                o=obs[m,k];z['results'][m+'|'+k]={'mean':float(mu[j]),'q025_q975':np.quantile(v[:,j],[.025,.975]).tolist(),'upper_tail':float((1+(v[:,j]>=o-1e-12).sum())/(REPS+1)),'centered_two_sided_tail':float((1+(abs(v[:,j]-mu[j])>=abs(o-mu[j])-1e-12).sum())/(REPS+1))}
            z['status']='descriptive';z['draws']=REPS
        else:z['status']='insufficient_movable_support'
        out['null_'+typ]=z
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('checkpoint',type=Path);p.add_argument('nhm',type=Path);p.add_argument('parent',type=Path);p.add_argument('out',type=Path);a=p.parse_args()
    assert hashlib.sha256(a.checkpoint.read_bytes()).hexdigest()==SHA
    with zipfile.ZipFile(a.checkpoint) as z:e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False);t=pd.read_csv(z.open('stage129_single_trait_states.csv'),keep_default_na=False)
    assert len(e)==126659 and len(t)==30670 and int(e.direct.sum())==56143
    d,cuts=load_nhm(a.nhm);t=t[t.panel.eq('NHM_tube')].merge(d,on='plant',validate='1:1');assert len(t)==10685 and (t.state==t.bin).all()
    old=json.loads(a.parent.read_text())['results']['NHM_tube'];out={}
    for scope in ('species_disjoint','genus_disjoint','same_source'):
        rows,u,n=collect(e,t,scope);z=audit(rows,t,u,n);assert z['rows']==old[scope]['rows']
        for m in ('raw','family','genus'):
            assert abs(z['modes'][m]['four_bins']['alignment']-old[scope]['results'][m]['identity_alignment'])<1e-12
        out[scope]=z;print(scope,json.dumps({k:{a:b for a,b in v.items() if a in ('alignment','both_nonzero','leave_source_out_range')} for k,v in z['modes']['genus'].items()}),flush=True)
    a.out.write_text(json.dumps({'source_carriers':11252,'matched_carriers':10685,'cuts_cm':cuts.tolist(),'same_cohort_bin_replay':True,'results':out,'rank_cdf_primary':True,'descriptive_only':True},indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
