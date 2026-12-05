#!/usr/bin/env python3
"""AgriLand paired source admission. Never infer a response column from a
name or its correlation with morphology. Original sources OGL; do not
redistribute Keasar/Bodner raw appendices.
"""
import argparse, csv, hashlib, io, json, sys, zipfile, re
from pathlib import Path
from collections import Counter
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'floral_macro_stage119'))
from budgeted_reward import members,read_table,HASHES,species,tables
POLLEN_MEMBER='data/agriland_pollen_perspecies.txt'
POLLEN_SHA='b63f8800495f7d6fa62a749577aa806870e46c57d3bf58d08089efd16a8d60b8'
POLLEN_FIELDS=('accepted_species_name','taxon_name','genus','family','collection_year','pollengrainnumber_perstamen_n','pollenvolume_n','totalpollengrainnumber_perflower','totalpollenvolume_perflower','totalpollenvolume_perflower_corrected','dicliny_factor')
def sha(b):return hashlib.sha256(b).hexdigest()
def archive(path):
    with zipfile.ZipFile(path) as z:
        d={i.filename:z.read(i) for i in z.infolist() if not i.is_dir()}
    if not d:raise ValueError('empty archive')
    return d
def repeat(a,b):
    if {k:sha(v) for k,v in a.items()}!={k:sha(v) for k,v in b.items()}:raise ValueError('source member drift')
def decode(b):
    try:return b.decode('utf-8-sig')
    except UnicodeDecodeError:return b.decode('cp1252')
def table(raw):
    s=decode(raw);d=csv.Sniffer().sniff(s[:8192],delimiters=',;\t')
    return list(csv.reader(io.StringIO(s),d)),d.delimiter
def docx_text(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as z:r=ET.fromstring(z.read('word/document.xml'))
    w='{http://schemas.openxmlformats.org/wordprocessingml/2006/main}'
    return '\n'.join(''.join(t.text or '' for t in p.iter(w+'t')) for p in r.iter(w+'p'))
def inventory(a):
    out={}
    for k,b in a.items():
        v={'sha256':sha(b),'bytes':len(b)};ext=Path(k).suffix.lower()
        if ext in ('.csv','.txt','.tsv') and k.startswith('data/'):
            rows,sep=table(b);v.update(rows=len(rows),header=rows[0],delimiter=sep,
                first_rows=rows[1:4],column_nonmissing={str(c):sum(len(r)>i and r[i].strip().lower() not in ('','na','nan','n/a') for r in rows[1:]) for i,c in enumerate(rows[0])})
        elif ext=='.docx':v['documentation_text']=docx_text(b)
        elif ext=='.txt' and k.startswith('supporting-documents/'):v['documentation_text']=decode(b)
        elif ext=='.pdf' and k.startswith('supporting-documents/'):
            # PDF documentation is retained, not interpreted by this script.
            v['requires_document_review']=True
        elif ext=='.xlsx':
            import openpyxl
            wb=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            try:v['sheets']={s.title:{'header_rows':[[str(x or '') for x in r] for r in list(s.values)[:6]]} for s in wb.worksheets}
            finally:wb.close()
        out[k]=v
    return out
def raw_names(raw,kind):
    _,rows,_=tables(raw,kind)[0]
    ix=[str(v or '').strip() for v in rows[3]].index('Species')
    return {s for r in rows[4:] if len(r)>ix and (s:=species(r[ix])) is not None}
def pollen_frame(p):
    raw=p[POLLEN_MEMBER]
    if sha(raw)!=POLLEN_SHA:raise ValueError('pollen pinned member SHA drift')
    d=pd.read_csv(io.BytesIO(raw),dtype=str)
    if not set(POLLEN_FIELDS)<=set(d):raise ValueError('pollen schema drift')
    d['sp']=d.accepted_species_name.map(species)
    d['original_sp']=d.taxon_name.map(species)
    # No synonym crosswalk. Published accepted-name changes are reported,
    # not silently joined in the exact-name primary cohort.
    d['exact_name']=d.sp.notna()&d.sp.eq(d.original_sp)
    d['genus_norm']=d.genus.str.casefold().str.strip()
    d['family_norm']=d.family.str.casefold().str.strip()
    d['exact_name'] &= d.sp.str.split().str[0].eq(d.genus_norm)
    for c in POLLEN_FIELDS[5:]:d[c]=pd.to_numeric(d[c],errors='coerce')
    return d
def support(d,m,old):
    q=d[d.exact_name].merge(m[['species','genus','family','tube','shape','symmetry']],left_on='sp',right_on='species',suffixes=('_p',''),validate='m:1')
    q=q[q.genus.eq(q.genus_norm)&q.family.eq(q.family_norm)]
    r={'source_rows':len(d),'exact_rows':int(d.exact_name.sum()),'exact_taxa':int(d.loc[d.exact_name,'sp'].nunique()),'matched_taxa':int(q.sp.nunique()),'duplicate_exact_taxa':int(q.sp.duplicated().sum()),'complete_morphology':int(q.dropna(subset=['tube','shape','symmetry']).sp.nunique()),'targets':{}}
    for col,needs in [('totalpollengrainnumber_perflower',['pollengrainnumber_perstamen_n']),('totalpollenvolume_perflower',['pollengrainnumber_perstamen_n','pollenvolume_n']),('totalpollenvolume_perflower_corrected',['pollengrainnumber_perstamen_n','pollenvolume_n'])]:
        z=q[q.tube.notna()&q[col].gt(0)&np.isfinite(q[col])].copy()
        for n in needs:z=z[z[n].gt(0)]
        s=set(z.sp);new=z[~z.sp.isin(old)]
        r['targets'][col]={'positive_measured_component_taxa':len(s),'both_old_reward_name_disjoint_taxa':int(new.sp.nunique()),'new_genera':int(new.genus.nunique()),'new_families':int(new.family.nunique())}
    return r
def main():
    p=argparse.ArgumentParser()
    for k in ('pollen','pollen-repeat','nectar','nectar-repeat','author','out'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();po=archive(a.pollen);ne=archive(a.nectar)
    repeat(po,archive(a.pollen_repeat));repeat(ne,archive(a.nectar_repeat))
    raw=members(a.author)
    if any(sha(raw[k])!=HASHES[k] for k in HASHES):raise ValueError('old member drift')
    m,_=read_table(raw['morphology'],'morphology')
    old={k:raw_names(raw[k],k) for k in ('nectar','pollen')}
    report={'pollen_doi':'10.5285/0b454d53-dfe7-48fd-9e18-b683d004b159','nectar_doi':'10.5285/69402002-1676-4de9-a04e-d17e827db93c','source_license':'Open Government Licence','repeated_member_hashes_identical':True,'pollen':inventory(po),'nectar':inventory(ne),'old_raw_reward_species':{k:len(v) for k,v in old.items()},'pollen_support':support(pollen_frame(po),m,old['nectar']|old['pollen']),'status':'source_admission_only','no_nectar_semantic_mapping_before_review':True,'no_paired_effect_estimate':True}
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(report,indent=2,sort_keys=True,ensure_ascii=False,allow_nan=False)+'\n')
    print('UK_PAIRED_ADMISSION',json.dumps(report,sort_keys=True,ensure_ascii=False,allow_nan=False))
if __name__=='__main__':main()
