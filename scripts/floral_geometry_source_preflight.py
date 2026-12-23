"""Independent supplementary-file preflight; no guessed trait values."""
import io, hashlib, json, re, tarfile, zipfile, urllib.request, urllib.parse, html
from pathlib import Path
import xml.etree.ElementTree as ET
import pandas as pd

out={}
def get(url,limit=50_000_000):
    req=urllib.request.Request(url,headers={'User-Agent':'fd-research-reproducibility/1.0'})
    with urllib.request.urlopen(req,timeout=35) as f:
        b=f.read(limit+1)
    if len(b)>limit: raise ValueError('size limit')
    return b
def inspect(b,name):
    info={'sha256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
    if name.lower().endswith(('.xlsx','.xls')):
        tables=pd.read_excel(io.BytesIO(b),sheet_name=None,header=None)
        info['sheets']={k:{'shape':list(d.shape),'preview':d.head(5).iloc[:,:22].fillna('').astype(str).values.tolist()} for k,d in tables.items()}
    elif name.lower().endswith('.csv'):
        d=pd.read_csv(io.BytesIO(b),sep=None,engine='python')
        info['sheets']={'csv':{'shape':list(d.shape),'columns':d.columns.tolist(),'preview':d.head(3).fillna('').astype(str).values.tolist()}}
    elif name.lower().endswith('.docx'):
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            root=ET.fromstring(z.read('word/document.xml'))
            ns={'w':'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
            info['paragraphs']=[' '.join(p.itertext())[:200] for p in root.findall('.//w:p',ns)[:20]]
            info['tables']=[{'rows':len(t.findall('w:tr',ns)),'preview':[[''.join(c.itertext())[:120] for c in row.findall('w:tc',ns)] for row in t.findall('w:tr',ns)[:4]]} for t in root.findall('.//w:tbl',ns)]
    return info
for pmcid,doi in [('PMC6856639','10.3389/fpls.2019.01371'),('PMC12630430','10.1111/nph.70600')]:
    rec={'doi':doi,'attempts':{},'supplements':{}}
    out[pmcid]=rec
    try:
        root=ET.fromstring(get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML',5_000_000))
        rec['xml_supplements']=[{'text':' '.join(e.itertext())[:700],'hrefs':[v for b in e.iter() for k,v in b.attrib.items() if k.endswith('href')]} for e in root.iter('supplementary-material')]
    except Exception as e:rec['attempts']['xml']=str(e)[:300]
    # Direct article-hosted table plus DataCite metadata for Frontiers supplements.
    if pmcid=='PMC6856639':
        try:
            query=urllib.parse.quote('relatedIdentifiers.relatedIdentifier:"'+doi+'"')
            j=json.loads(get('https://api.datacite.org/dois?query='+query+'&page[size]=50',3_000_000))
            rec['datacite']=[{'doi':v['id'],'url':v['attributes'].get('url'),'titles':v['attributes'].get('titles')} for v in j['data']]
        except Exception as e:rec['attempts']['datacite']=str(e)[:300]
        try:
            u='https://www.frontiersin.org/journals/plant-science/articles/'+doi+'/full'
            h=html.unescape(get(u,10_000_000).decode('utf8','replace')).replace('\\/','/')
            rec['frontiers_table_links']=sorted(set(re.findall(r'https?://[^"\s<>]+?(?:Table_3|table_3)[^"\s<>]*',h)))[:20]
            for u in rec['frontiers_table_links']:
                if 'frontiersin.org/' not in u or len(u)>500:continue
                try:
                    rec['supplements']['Table_3.xlsx']=inspect(get(u,5_000_000),'Table_3.xlsx')
                    break
                except Exception as e:rec['attempts']['frontiers_table']=str(e)[:300]
        except Exception as e:rec['attempts']['frontiers']=str(e)[:300]
        if not rec['supplements']:
            try:
                u='https://pmc.ncbi.nlm.nih.gov/articles/instance/6856639/bin/Table_3.xlsx'
                rec['supplements']['Table_3.xlsx']=inspect(get(u,5_000_000),'Table_3.xlsx')
            except Exception as e:rec['attempts']['pmc_table']=str(e)[:300]
    if rec['supplements']:
        print('SOURCE_PREFLIGHT',pmcid,json.dumps(rec,default=str),flush=True)
        continue
    for route in ('ncbi','europepmc'):
        try:
            if route=='ncbi':
                root=ET.fromstring(get(f'https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id={pmcid}',500000))
                u=next(a.attrib['href'] for a in root.iter('link') if a.attrib.get('format')=='tgz').replace('ftp://','https://')
                z=tarfile.open(fileobj=io.BytesIO(get(u)),mode='r:gz')
                names=z.getnames(); read=lambda n:z.extractfile(n).read()
            else:
                u=f'https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/supplementaryFiles'
                z=zipfile.ZipFile(io.BytesIO(get(u)));names=z.namelist();read=z.read
            rec['attempts'][route]={'url':u,'members':names}
            for n in names:
                if not n.lower().endswith(('.csv','.xlsx','.xls','.docx')):continue
                try:rec['supplements'][n]=inspect(read(n),n)
                except Exception as e:rec['supplements'][n]={'error':str(e)[:300]}
            if rec['supplements']:break
        except Exception as e:rec['attempts'][route]=str(e)[:300]
    print('SOURCE_PREFLIGHT',pmcid,json.dumps(rec,default=str),flush=True)
Path('/tmp/floral_source_preflight.json').write_text(json.dumps(out,default=str))
