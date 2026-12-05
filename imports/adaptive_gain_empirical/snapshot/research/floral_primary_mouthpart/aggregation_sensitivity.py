"""Same-cohort sensitivity: change arithmetic mean to median, no new species."""
import argparse,io,zipfile,json,sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'floral_measured_sources'))
from keasar_nonimputed import read,graphs,evaluate,name,PIN,F

def run(source):
    e,p,b,audit=read(source)
    with zipfile.ZipFile(source) as z:
        raw=z.read('Appendix S3.csv');assert hashlib.sha256(raw).hexdigest()==PIN['Appendix S3.csv']
    q=pd.read_csv(io.BytesIO(raw),encoding='cp1252');q['bee']=q.Bee.map(name)
    q=q[q.bee.notna()&q.bee.str.split().str[0].eq(q.Genus.str.casefold())]
    q=q[~q.bee.isin(q.groupby('bee').Family.nunique().loc[lambda x:x>1].index)]
    q=q[q.Ref.eq(F)].copy();q['prob']=pd.to_numeric(q['Proboscis.length'],errors='coerce');q['itd']=pd.to_numeric(q.ITD,errors='coerce')
    b2=b.copy();spread={}
    for k in ['prob','itd']:
        v=q[q[k].gt(0)&np.isfinite(q[k])].groupby('bee')[k]
        x=v.mean();assert np.allclose(b[k],x.loc[b.index]);b2[k]=v.median().loc[b.index]
        r=v.agg(['count','nunique','min','max']).loc[sorted(set(e.bee))]
        spread[k]={'used_species':len(r),'multiple_distinct':int((r['nunique']>1).sum()),'range_ratio_gt2':int((r['max']/r['min']>2).sum()),'max_ratio':float((r['max']/r['min']).max())}
    g=graphs(e,p,b2);assert len(g)==285
    return {'aggregation':'median','unchanged_cohort':audit,'spread':spread,'results':{m:evaluate(g,m) for m in ('author_group_holdout','plant_species_disjoint','strict_genus')},'not_primary_measurement_verification':True}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();o=run(a.source);a.out.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:{'sites':v['sites'],'increment':v['equal_group_means']['proboscis_increment'],'range':v['leave_group_ranges']['proboscis_increment'],'support_gate':v['support_gate']} for k,v in o['results'].items()},indent=2))
