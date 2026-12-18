import layout as b
from pathlib import Path
import fitz,json,shutil
b.TITLE=Path('FD_Main.md').read_text().splitlines()[0][2:]
for i,k in enumerate(['FD_Main','FD_SI']):
 src=Path(k+'.md');doc=src.with_suffix('.docx').resolve()
 work=Path('work').resolve()
 ch=b.render_doc(src,doc,work,i==0)
 assert len(ch["tables"])==(1 if i==0 else 54) and not ch["table_numeric_mismatch_indices"]
 print(k,len(src.read_text().split()),len(ch['tables']),ch['table_numeric_mismatch_indices'],flush=True)
 pdf=b.pdf_export(doc,work);rows=b.audit_pdf(pdf,Path('qa'))
 assert not any(r["outside_text_spans"] for r in rows)
 print(len(rows),sum(r['outside_text_spans'] for r in rows),flush=True)
 with fitz.open(pdf) as d:
  for p in d:
   assert any(abs(w[0]-p.rect.width/2)<16 and w[1]>p.rect.height-75 and w[4]==str(p.number+1) for w in p.get_text('words'))
