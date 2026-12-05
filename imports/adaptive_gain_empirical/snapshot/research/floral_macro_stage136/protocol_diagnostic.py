"""Diagnostic on original publisher-verified files; no data values from sites exported."""
import argparse,io,json,traceback
from pathlib import Path
import pandas as pd,numpy as np
from source_admission import dryad,csv_table,heathland,aride
def main():
    p=argparse.ArgumentParser();p.add_argument('source',choices=['heathland','aride']);p.add_argument('out',type=Path);a=p.parse_args()
    m,pins=dryad(a.source); result={'source':a.source,'publisher':pins,'tables':{}}
    for k,b in m.items():
        if k.endswith('.csv'):d=csv_table(b)
        elif k.endswith('.xlsx'):d=pd.read_excel(io.BytesIO(b),dtype=str,keep_default_na=False)
        else:continue
        s={'rows':len(d),'columns':list(d.columns)}
        for col in ['period','insect_order','insect_family']:
            if col in d:s[col+'_counts']=d[col].value_counts(dropna=False).to_dict()
        for col in ['date','date_collected']:
            if col in d:
                dates={}
                for fmt in [None,'mixed','%d/%m/%Y','%Y-%m-%d','%d/%m/%y']:
                    v=pd.to_datetime(d[col],format=fmt,dayfirst=True,errors='coerce')
                    dates[str(fmt)]={'valid':int(v.notna().sum()),'year_counts':{str(i):int(n) for i,n in v.dt.year.dropna().astype(int).value_counts().items()}}
                s[col+'_parsing']=dates
        if a.source=='aride' and k.endswith('.csv'):
            x=d.iloc[:,1:];v=x.apply(pd.to_numeric,errors='coerce')
            invalid=v.isna()
            s['matrix']={'numeric_cells':int(v.notna().sum().sum()),'negative_cells':int(v.lt(0).sum().sum()),'non_numeric_cells':int(invalid.sum().sum()),'non_numeric_token_counts':{str(i):int(n) for i,n in x.where(invalid).stack().value_counts().head(20).items()}}
        result['tables'][k]=s
    try:
        _,audit={'heathland':heathland,'aride':aride}[a.source](m);result['original_parser']='passed';result['protocol']=audit
    except Exception as e:result['original_parser']='blocked';result['exception_type']=type(e).__name__;result['traceback']=traceback.format_exc(limit=4)
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2,default=str)+'\n')
    print('FIELD_PROTOCOL_DIAGNOSIS',json.dumps(result,default=str,sort_keys=True),flush=True)
if __name__=='__main__':main()
