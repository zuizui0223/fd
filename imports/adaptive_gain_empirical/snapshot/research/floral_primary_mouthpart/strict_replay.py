"""Exact primary-source value admission; no guessed synonyms or inferred caste.
Compare on identical recorded-link cohorts with original estimator.
"""
import argparse,hashlib,json,io,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
import audit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_measured_sources'))
from keasar_nonimputed import read,graphs,evaluate,name
SHA='f5d216603e196fb1a3cd90cdbc493ff7b762246c42cff94866d89e2ee8661300'
TRAITS={'itd':('ITD','HAO_0002584'),'prob':('Proboscis.length','HAO_0002606')}
MODES=('author_group_holdout','plant_species_disjoint','strict_genus')
def run(k):
    raw=audit.get();assert hashlib.sha256(raw).hexdigest()==SHA
    d,enc=audit.read(raw);assert len(d)==11967
    d['sp']=d.verbatimAcceptedNameUsage.where(d.verbatimAcceptedNameUsage.str.fullmatch(r'[\x00-\x7f]*')).map(audit.name)
    d['val']=pd.to_numeric(d.measurementValue,errors='coerce')
    d=d[d.sp.notna()&d.acceptedNameUsageID.str.fullmatch(r'gbif:\d+')].copy()
    # Exclude ambiguous names/IDs among names in the compilation.
    e,p,b,au=read(k)
    z=d[d.sp.isin(b.index)][['sp','acceptedNameUsageID']].drop_duplicates()
    bad=set(z.loc[z.sp.duplicated(False)|z.acceptedNameUsageID.duplicated(False),'sp'])
    d=d[d.sp.isin(b.index)&~d.sp.isin(bad)&d.val.gt(0)&np.isfinite(d.val)&d.lifeStage.str.strip().str.casefold().eq('adult')&d.measurementUnit.str.strip().eq('mm')].copy()
    d=d[~d.associatedReferencesID.str.strip().str.casefold().isin(['','na','nan','none'])]
    with zipfile.ZipFile(k) as f:q=pd.read_csv(io.BytesIO(f.read('Appendix S3.csv')),encoding='cp1252')
    q=q[q.Ref.eq('Ostwald et al. 2024')].copy();q['sp']=q.Bee.map(name)
    q=q[q.sp.isin(b.index)&q.sp.str.split().str[0].eq(q.Genus.str.casefold())&q.Family.str.casefold().eq(q.sp.map(b.family))]
    out={'source_sha256':SHA,'parent':au,'ambiguous_name_or_identifier_excluded':len(bad),'panels':{},'direct_measurement_individually_not_certified':True,'no_independence_or_causal_claim':True}
    for panel in ('adult_all','explicit_adult_female','female_species_mean'):
        r=d
        if panel!='adult_all':r=r[r.sex.str.strip().str.casefold().isin(['f','female'])]
        if panel=='female_species_mean':r=r[r.recordLevel.str.strip().str.casefold().eq('species')&r.valueSummary.str.strip().str.casefold().eq('mean')]
        tabs={};detail={}
        for label,(col,ident) in TRAITS.items():
            t=r[r.measurementTypeID.eq('http://purl.obolibrary.org/obo/'+ident)]
            a=q[['sp',col]].rename(columns={col:'v'}).copy();a['v']=pd.to_numeric(a.v,errors='coerce')
            a=a[a.v.gt(0)&np.isfinite(a.v)].drop_duplicates()
            j=a.merge(t,on='sp');j=j[np.isclose(j.v,j.val,rtol=0,atol=1e-9)].copy()
            # One weight per distinct numeric value, not per duplicated source row.
            tabs[label]=j[['sp','v']].drop_duplicates().groupby('sp').v.mean()
            detail[label]={'matched_species':int(j.sp.nunique()),'matched_distinct_values':len(j[['sp','v']].drop_duplicates()),'references':int(j.associatedReferencesID.nunique()),'methods':j.measurementMethod.value_counts().head(20).to_dict(),'sex':j.sex.value_counts().to_dict(),'record_level_summary':audit.counts(j,['recordLevel','valueSummary'])}
        b2=pd.concat(tabs,axis=1).dropna();b2=b2.join(b.family)
        e2=e[e.bee.isin(b2.index)].copy()
        g=graphs(e2,p,b2);g0=graphs(e2,p,b)
        assert g.keys()==g0.keys()
        for k0 in g:
            for key in ('p1','p2','b1','b2','w'):
                assert np.array_equal(g[k0][key],g0[k0][key])
        v={'trait_audit':detail,'paired_species':len(b2),'network_bees':int(e2.bee.nunique()),'network_plants':int(e2.plant.nunique()),'links':len(e2),'eligible_sites':len(g),'results':{}}
        for mode in MODES:
            z=evaluate(g,mode);old=evaluate(g0,mode)
            assert z['sites']==old['sites']
            for a in (z,old):a.pop('group_scores',None)
            v['results'][mode]={'primary_matched':z,'original_values_same_cohort':old}
        out['panels'][panel]=v
        print('PRIMARY_REPLAY_PANEL',panel,json.dumps(v,allow_nan=False),flush=True)
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('keasar',type=Path);p.add_argument('out',type=Path);a=p.parse_args();o=run(a.keasar);a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
