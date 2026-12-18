from pathlib import Path
import fitz,re,zipfile,hashlib
for name,files in [('FD_Reading',[Path('FD_Main.pdf'),*sorted(Path('figures').glob('*.pdf'))]),('FD_Supporting',[Path('FD_SI.pdf'),*sorted(Path('supplement').glob('*.pdf'))])]:
 out=fitz.open()
 toc=[]
 for f in files:
  d=fitz.open(f)
  toc.append([1,f.stem.replace('_',' '),len(out)+1]);out.insert_pdf(d)
 out.set_toc(toc);out.save(name+'.pdf',garbage=1,deflate=True)
 # Avoid stream deduplication across independently exported vector panels.
 import numpy as np
 merged=fitz.open(name+'.pdf')
 fitz.TOOLS.mupdf_warnings()
 index=0
 for f in files:
  with fitz.open(f) as original:
   for page in original:
    target=merged[index]
    assert page.rect==target.rect and page.get_text()==target.get_text(),(name,index+1)
    a,b=[np.frombuffer(obj.get_pixmap().samples,dtype=np.uint8).astype(np.int16) for obj in [page,target]]
    assert np.max(np.abs(a-b))<=1,(name,index+1)
    warning=fitz.TOOLS.mupdf_warnings()
    assert 'syntax error' not in warning.lower(),(name,index+1,warning)
    index+=1
 assert index==len(merged)
 print(name,index,'verified text, geometry and rendered pixels')
assert len(fitz.open('FD_Supporting.pdf'))==len(fitz.open("FD_SI.pdf"))+15
assert len(fitz.open('FD_Reading.pdf'))==len(fitz.open("FD_Main.pdf"))+4
m=Path('FD_Main.md').read_text()
s=Path('FD_SI.md').read_text()
assert len(re.findall('^### Figure [MR][0-9]+',s,re.M))==15
assert all(t in m for t in ('0.0985','0.0365','0.0419','0.1273','93.4%','13,530','12,593','11.9%','0.205'))
assert all(t in s for t in ('0.09847','0.03652','0.04193','0.127285','13,530','12,593'))
paths=[Path(k) for k in ['FD_Main.md','FD_SI.md','FD_Main.docx','FD_SI.docx','FD_Main.pdf','FD_SI.pdf','FD_Reading.pdf','FD_Supporting.pdf','FD_Figures.pdf','plots.py','FD_18_surveys.csv','deletions.csv','render.py','layout.py','pack.py','AUTHOR_README.md']]+sorted(Path('figures').glob('*.pdf'))+sorted(Path('supplement').glob('*.pdf'))
with zipfile.ZipFile('FD_DualTaxonomy.zip','w',compression=8) as z:
 for f in paths:z.write(f)
 z.writestr('SHA256.txt',''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p)+'\n' for p in paths))
with zipfile.ZipFile('FD_DualTaxonomy.zip') as z:assert z.testzip()==None
