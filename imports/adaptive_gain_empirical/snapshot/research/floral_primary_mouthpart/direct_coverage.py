#!/usr/bin/env python3
"""Direct-method coverage before fitting; conservative, not exhaustive."""
import argparse,json,hashlib,sys
from pathlib import Path
import numpy as np,pandas as pd
import audit
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_measured_sources'))
from keasar_nonimputed import read,graphs
SHA='f5d216603e196fb1a3cd90cdbc493ff7b762246c42cff94866d89e2ee8661300'
def run(k):
    raw=audit.get();assert hashlib.sha256(raw).hexdigest()==SHA
    d,_=audit.read(raw);assert len(d)==11967
    d['sp']=d.verbatimAcceptedNameUsage.where(d.verbatimAcceptedNameUsage.str.fullmatch(r'[\x00-\x7f]*')).map(audit.name)
    d['val']=pd.to_numeric(d.measurementValue,errors='coerce')
    p=d[d.measurementTypeID.eq('http://purl.obolibrary.org/obo/HAO_0002606')&d.measurementUnit.eq('mm')&d.lifeStage.str.casefold().eq('adult')&d.val.gt(0)&np.isfinite(d.val)].copy()
    assert len(p)==1608
    # Exact positive method anchors from the original matched-source audit.
    # All other descriptions remain unadmitted, even if they could represent measurements.
    m=p.measurementMethod
    known=m.eq('The proboscis length was defined as the length of the prementum plus the glossa. The proboscis from every individual was carefully dissected, the glossa fully straightened and accurately measured from the base of the prementum to the distal point of the labellum as described in Harder (1982).')|m.eq('(from labiomaxillary tube, where it attaches to the head) to the tip of the glossa after the tongue was fully stretched')
    inferred=m.str.contains(r'BeeIT|estimat|allometr|predict',case=False,regex=True)
    unknown=m.str.strip().str.casefold().isin(['','na','nan','none'])
    assert not (known&inferred).any()
    p['method_status']=np.select([known,inferred,unknown],['explicit_direct_anchor','explicit_estimation','unknown'],default='unreviewed')
    e,plants,b,parent=read(k);out={'source_sha256':SHA,'all_method_reference_census':audit.counts(p,['associatedReferencesID','measurementMethod','method_status']),'method_counts':p.method_status.value_counts().to_dict(),'panels':{},'not_exhaustive_measured_trait_inventory':True}
    for label in ('direct_all_adult','direct_explicit_female'):
        r=p[p.method_status.eq('explicit_direct_anchor')&p.sp.notna()&p.acceptedNameUsageID.str.fullmatch(r'gbif:\d+')].copy()
        if label=='direct_explicit_female':r=r[r.sex.str.strip().str.casefold().isin(['f','female'])]
        r=r[~r.associatedReferencesID.str.strip().str.casefold().isin(['','na','nan','none'])]
        ids=r[['sp','acceptedNameUsageID']].drop_duplicates()
        bad=set(ids.loc[ids.sp.duplicated(False)|ids.acceptedNameUsageID.duplicated(False),'sp'])
        r=r[~r.sp.isin(bad)]
        # Only directly documented values; original ITD remains compilation-derived.
        z=r[['sp','val']].drop_duplicates().groupby('sp').val.mean()
        b2=b.loc[b.index.intersection(z.index)].copy();b2['prob']=z.loc[b2.index]
        e2=e[e.bee.isin(b2.index)];g=graphs(e2,plants,b2)
        bees=set().union(*(v['bees'] for v in g.values())) if g else set()
        a={'direct_rows':len(r),'literal_species':int(r.sp.nunique()),'references':int(r.associatedReferencesID.nunique()),'paired_compilation_species':len(b2),'network_bees':int(e2.bee.nunique()),'network_plants':int(e2.plant.nunique()),'network_links':len(e2),'eligible_graphs':len(g),'graph_bees':len(bees),'graph_bee_genera':len({x.split()[0] for x in bees}),'measurement_methods':r.measurementMethod.value_counts().to_dict(),'no_fit_source_admission_only':True}
        out['panels'][label]=a
    return out
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('source',type=Path);a.add_argument('out',type=Path);p=a.parse_args();z=run(p.source);p.out.parent.mkdir(parents=True,exist_ok=True);p.out.write_text(json.dumps(z,indent=2,allow_nan=False)+'\n');print('DIRECT_MOUTHPART_CENSUS',json.dumps(z,allow_nan=False),flush=True)
