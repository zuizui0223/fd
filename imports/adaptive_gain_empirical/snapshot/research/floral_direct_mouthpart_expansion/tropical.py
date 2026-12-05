#!/usr/bin/env python3
"""Pinned tropical measured species means: rank inversion and recorded-link support.
No fitted ecological effect and no taxonomic synonym inference.
"""
import argparse,hashlib,io,itertools,json,re,urllib.request,zipfile
from pathlib import Path
import pandas as pd,numpy as np
COMMIT='c256af02996c477ce37cdc7db021775115cd4851'
BLOB='4eca5bf24ee93ab832375025c1d53c9751a754fe'
PIN='b7ad878b64bf24f569acb77469fe3f69935aff28b727ee1b980262774b5fa3d7'
def get(url):
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research source audit'}),timeout=60) as r:b=r.read(20_000_001)
    assert len(b)<=20_000_000
    return b
def load():
    raw=get('https://raw.githubusercontent.com/kilian-fru/tropTongue-analysis/'+COMMIT+'/03_final_data/mean_traits.csv')
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==BLOB
    t=pd.read_csv(io.BytesIO(raw),sep=';',decimal=',');assert len(t)==106
    t=t[np.isfinite(t.mean_IT)&np.isfinite(t.mean_PB)&t.mean_IT.gt(0)&t.mean_PB.gt(0)].copy()
    assert len(t)==105
    t['bee']=t.species.str.casefold()
    t['strict']=t.bee.str.fullmatch(r'[a-z][a-z-]+ [a-z][a-z-]+')&~t.bee.str.contains(r'\b(?:sp|spp|cf|aff|nr)$')
    assert int(t.strict.sum())==78 and int((t.strict&t.num.ge(3)).sum())==58
    return t,hashlib.sha256(raw).hexdigest()
def compare(q,key):
    n=d=c=tie=sep=ds=0
    for _,g in q.groupby(key):
        for a,b in itertools.combinations(g.itertuples(index=False),2):
            n+=1;x=a.mean_IT-b.mean_IT;y=a.mean_PB-b.mean_PB
            if x*y<0:d+=1
            elif x*y>0:c+=1
            else:tie+=1
            if a.num>=3 and b.num>=3 and abs(x)>1.96*(a.sd_IT/np.sqrt(a.num)+b.sd_IT/np.sqrt(b.num)) and abs(y)>1.96*(a.sd_PB/np.sqrt(a.num)+b.sd_PB/np.sqrt(b.num)):
                sep+=1;ds+=int(x*y<0)
    return dict(pairs=n,discordant=d,concordant=c,ties=tie,discordant_fraction=d/(d+c) if d+c else None,nonoverlapping_approx_se_both_axes=sep,discordant_nonoverlap=ds)
def count(q):
    out=dict(links=len(q),bees=int(q.bee.nunique()),plants=int(q.plant.nunique()),sources=int(q.source.nunique()),regions=int(q.region.nunique()),graphs=0,swaps=0)
    bb=set();ss=set()
    for (s,r),g in q.groupby(['source','region']):
        if g.bee.nunique()<5 or g.plant.nunique()<5:continue
        h=g.groupby('bee').plant.agg(set)
        pairs=[(a,b,len(h[a]-h[b])*len(h[b]-h[a])) for a,b in itertools.combinations(h.index,2) if h[a]-h[b] and h[b]-h[a]]
        bs={x for a,b,n in pairs for x in (a,b)}
        if len(pairs)<5 or len(bs)<5:continue
        out['graphs']+=1;bb|=bs;ss.add(s);out['swaps']+=sum(min(n,256) for a,b,n in pairs)
    out.update(graph_bees=len(bb),graph_sources=len(ss));return out
def run(archive):
    t,sha=load()
    result={'source_commit':COMMIT,'git_blob_sha1':BLOB,'source_sha256':sha,'source_rows':106,'complete_source_labels':len(t),'strict_binomials':int(t.strict.sum()),'strict_n3':int((t.strict&t.num.ge(3)).sum()),'rank_inversion':{}}
    for k,q in [('all_labels',t),('strict_names',t[t.strict]),('strict_n3',t[t.strict&t.num.ge(3)])]:
        result['rank_inversion'][k]={a:compare(q,a) for a in ['family','tribe','genus']}
    result['tribe']={a:compare(g,'tribe') for a,g in t.groupby('tribe')}
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==PIN
    with zipfile.ZipFile(archive) as z:
        e=pd.read_csv(z.open('stage129_expanded_edges.csv.gz'),compression='gzip',keep_default_na=False)
        p=pd.read_csv(z.open('stage129_single_trait_states.csv'))
    assert len(e)==126659 and int(e.direct.sum())==56143 and len(p)==30670
    b=t[t.strict][['bee','family']].copy();b['bee_family']=b.family.str.casefold();assert b.bee.is_unique
    e=e[e.direct&e.source.ne('')].merge(b[['bee','bee_family']],on=['bee','bee_family'],validate='m:1')[['source','region','bee','plant']].drop_duplicates()
    result['coverage']={'all_direct_checkpoint':count(e)}
    for a in p.panel.unique():result['coverage'][a]=count(e[e.plant.isin(p[p.panel.eq(a)].plant)])
    result['coverage']['paired_hue_tube']=count(e[e.plant.isin(set(p[p.panel.eq('NHM_tube')].plant)&set(p[p.panel.eq('NHM_hue')].plant))])
    assert result['rank_inversion']['all_labels']['genus']['discordant']==421
    assert result['rank_inversion']['strict_n3']['genus']['discordant']==213
    assert result['coverage']['NHM_tube']['links']==26
    assert result['coverage']['NHM_tube']['graphs']==1
    result.update(no_interaction_effect_fit=True,approx_se_nonoverlap_is_descriptive_not_pairwise_inference=True,source_taxon_labels_not_all_species=True,sex_caste_and_geography_not_controlled=True)
    return result
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('archive',type=Path);a.add_argument('out',type=Path);p=a.parse_args()
    r=run(p.archive);p.out.parent.mkdir(parents=True,exist_ok=True);p.out.write_text(json.dumps(r,indent=2,allow_nan=False)+'\n');print('TROPICAL_DIRECT_MORPHOLOGY',json.dumps(r,allow_nan=False),flush=True)
