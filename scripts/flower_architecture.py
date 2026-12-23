import urllib.request,json,io,zipfile,hashlib,pandas as pd
from pathlib import Path
from external_floral_replication_intake import NHM_ROOT,NHM
from tropical_pollinator_source_preflight import get,blobsha
def fetch(url):
    return urllib.request.urlopen(url,timeout=35).read()
try:
    b=fetch('https://api.mendeley.com/datasets/hh42swfh9w/versions/3')
    print('MEN',b[:4000])
except Exception as e:print('MEN error',repr(e))
try:
    b=fetch('https://data.mendeley.com/public-api/datasets/hh42swfh9w/files?version=3')
    print('MEN files',b[:5000])
except Exception as e:print('MEN files error',repr(e))
try:
    b=fetch('https://static-content.springer.com/esm/art%3A10.1186%2Fs12862-022-02061-2/MediaObjects/12862_2022_2061_MOESM1_ESM.docx')
    from lxml import etree
    root=etree.fromstring(zipfile.ZipFile(io.BytesIO(b)).read('word/document.xml'))
    ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    for tbl in root.xpath('//w:tbl',namespaces=ns):
        rows=tbl.xpath('./w:tr',namespaces=ns)
        print('SWISS',len(rows))
        for row in rows[:4]:print([' '.join(c.xpath('.//w:t/text()',namespaces=ns)) for c in row.xpath('./w:tc',namespaces=ns)])
except Exception as e:print('SWISS error',repr(e))
b=get(NHM_ROOT+'combined.csv',maxbytes=25_000_000);assert blobsha(b)==NHM['combined.csv']
d=pd.read_csv(io.BytesIO(b),dtype=str)
for c in ('flower shape','flower architecture','petal fusion'):
    print('NHM',c,d[c].value_counts().head(40).to_dict())
Path('/tmp/dual.json').write_text('{}')
