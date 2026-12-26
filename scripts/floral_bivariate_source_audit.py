"""Discover versioned source files and schema; do not guess units or imputation flags."""
import requests,hashlib,io,zipfile,json,pandas as pd
from pathlib import Path
D=Path('/tmp/floral-source-audit');D.mkdir(exist_ok=True)
s=requests.Session();s.headers['User-Agent']='fd-research-source-audit/1.0'
def get(url):
    r=s.get(url,timeout=60);r.raise_for_status();return r
def inspect(name,b):
    print('FILE',name,len(b),hashlib.sha256(b).hexdigest(),flush=True)
    if name.lower().endswith('.zip'):
        z=zipfile.ZipFile(io.BytesIO(b));print('MEMBERS',z.namelist(),flush=True)
        for n in z.namelist():
            if n.lower().endswith(('.csv','.tsv','.xlsx')) and not n.startswith('__MACOSX'):
                inspect(n,z.read(n))
    elif name.lower().endswith(('.csv','.tsv')):
        for enc in ('utf-8-sig','latin1'):
            try:
                d=pd.read_csv(io.BytesIO(b),sep=None,engine='python',encoding=enc,nrows=5)
                print('SCHEMA',name,list(d.columns),d.fillna('').to_dict('records'),flush=True);break
            except Exception as e: print('parse',str(e)[:200])
    elif name.lower().endswith('.xlsx'):
        x=pd.ExcelFile(io.BytesIO(b));print('SHEETS',name,x.sheet_names,flush=True)
        for n in x.sheet_names[:8]:
            d=pd.read_excel(x,sheet_name=n,nrows=3);print('SCHEMA',n,list(d.columns),d.fillna('').to_dict('records'),flush=True)
def mendeley():
    files=get('https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/files?version=1').json()
    print('MENDELEY',json.dumps(files)[:15000],flush=True)
    for f in files:
        if 'S2' not in f['filename'] and 'S3' not in f['filename']:continue
        b=get(f['content_details']['download_url']).content
        (D/f['filename']).write_bytes(b);inspect(f['filename'],b)
def zenodo():
    j=get('https://zenodo.org/api/records/7039499').json()
    print('ZENODO',[(f['key'],f['size'],f['checksum']) for f in j['files']],flush=True)
    for f in j['files']:
        if f['key'].lower().endswith('.zip') and f['size']<5_000_000:
            b=get(f['links']['self']).content;(D/f['key']).write_bytes(b);inspect(f['key'],b)
def eu():
    u='https://zenodo.org/records/18032357/files/pollinator_traits_bees_hoverflies_repository.zip?download=1'
    b=get(u).content
    print('EU_FILES',zipfile.ZipFile(io.BytesIO(b)).namelist(),flush=True)
for fn in (mendeley,zenodo,eu):
    try:fn()
    except Exception as e:print('ERROR',fn.__name__,repr(e),flush=True)
