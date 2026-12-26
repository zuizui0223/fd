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
    files=[]
    for url in ['https://data.mendeley.com/public-api/datasets/3jv3h7c3bh','https://data.mendeley.com/public-api/datasets/3jv3h7c3bh/files?folder_id=root&version=1','https://api.data.mendeley.com/datasets/publics/3jv3h7c3bh?version=1','https://api.data.mendeley.com/datasets/publics/3jv3h7c3bh/files?version=1']:
        try:
            j=get(url).json(); print('API',url,str(j)[:12000],flush=True)
            a=j.get('files',[]) if isinstance(j,dict) else j
            if isinstance(a,list) and a and isinstance(a[0],dict) and 'filename' in a[0]:files=a;break
        except Exception as e:print('API_FAIL',url,repr(e),flush=True)
    if not files:raise RuntimeError('Mendeley files not discovered')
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
def dryad():
    j=get('https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.djh9w0w29').json()
    print('DRYAD_META',str(j)[:10000])
    u=j['_links']['stash:version']['href']
    version=get('https://datadryad.org'+u).json();print('DRYAD_VERSION',str(version)[:8000])
    fs=get('https://datadryad.org'+version['_links']['stash:files']['href']).json()
    print('DRYAD_FILES',str(fs)[:12000])
    for x in fs['_embedded']['stash:files']:
        if x['path']=='Data.zip':
            for url in ['https://datadryad.org'+x['_links']['stash:download']['href'],'https://datadryad.org/stash/downloads/file_stream/'+str(x['id'])]:
                try:
                    b=get(url).content;assert zipfile.is_zipfile(io.BytesIO(b))
                    (D/'FloRes_Data.zip').write_bytes(b);inspect('FloRes_Data.zip',b);break
                except Exception as e:print('DRYAD_FAIL',repr(e))
for fn in (mendeley,dryad,eu):
    try:fn()
    except Exception as e:print('ERROR',fn.__name__,repr(e),flush=True)
