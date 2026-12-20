import io,json,urllib.request,pandas as pd
from pathlib import Path
for u in ['https://zenodo.org/api/records/7084355','https://zenodo.org/records/7084355/files-archive']:
    try:
        data=urllib.request.urlopen(u,timeout=40).read()
        if 'api/' in u:
            files=json.loads(data)['files']
            for f in files:
                print('FILE',f['key'],f['checksum'],f['size'])
                if f['size']<10000000 and f['key'].lower().endswith(('.csv','.xlsx')):
                    b=urllib.request.urlopen(f['links']['self']).read()
                    if f['key'].endswith('csv'):print('HEADER',b[:1000])
                    else:
                        x=pd.ExcelFile(io.BytesIO(b))
                        for sh in x.sheet_names[:6]:print('HEADER',sh,x.parse(sh,nrows=2).to_string(index=False)[:1400])
            break
        import zipfile
        print(zipfile.ZipFile(io.BytesIO(data)).namelist())
    except Exception as e:print(str(e)[:180])
from external_gift_floral_replication_coverage import source_tables
_,info,nhm,wang=source_tables(True)
print('SOURCES',info['source_pins'],list(nhm),list(wang))
Path('/tmp/dual.json').write_text(json.dumps(info))
