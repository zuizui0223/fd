"""Acquire published measured species-mean supplements, not model predictions."""
import argparse,hashlib,io,json,urllib.request,zipfile
from pathlib import Path
import openpyxl
SOURCES={'cariveau2016':'10.1371/journal.pone.0151482.s003','melin2019':'10.1371/journal.pone.0217839.s005'}
def main():
    a=argparse.ArgumentParser();a.add_argument('source',choices=SOURCES);a.add_argument('out',type=Path);p=a.parse_args()
    doi=SOURCES[p.source]
    u='https://journals.plos.org/plosone/article/file?type=supplementary&id='+doi
    with urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Research data audit'}),timeout=90) as r:b=r.read(10_000_001)
    assert len(b)<=10_000_000 and zipfile.is_zipfile(io.BytesIO(b))
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    # Only original header/preamble, no guessed column mappings or trait estimates.
    tables={s.title:{'rows':s.max_row,'columns':s.max_column,'first_three_rows':[[str(v) if v is not None else None for v in row] for row in s.iter_rows(min_row=1,max_row=min(3,s.max_row),values_only=True)]} for s in w}
    o={'supplement_doi':doi,'url':u,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest(),'sheets':tables,'schema_only':True}
    p.out.mkdir(parents=True,exist_ok=True);(p.out/'receipt.json').write_text(json.dumps(o,indent=2)+'\n')
    (p.out/'original.xlsx').write_bytes(b)
    print('DIRECT_MEASUREMENT_SOURCE',json.dumps(o),flush=True)
if __name__=='__main__':main()
