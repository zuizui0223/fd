#!/usr/bin/env python3
"""Editorial-only rendering of the pinned v0.22.1 review candidate."""
from pathlib import Path
import argparse, collections, csv, hashlib, json, re, shutil, subprocess, tempfile, zipfile
import fitz
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt

ROOT = Path.cwd()
TITLE = ""
BAD = re.compile(r"zuizui0223|github\.com/zuizui0223/|(?<![a-f0-9])[a-f0-9]{40}(?![a-f0-9])|\bPR\s*#?\s*\d+\b", re.I)
def require(ok, msg):
    if not ok: raise ValueError(msg)
def run(*a, **kw): return subprocess.run(a, cwd=ROOT, check=True, **kw)
def sha(raw): return hashlib.sha256(raw).hexdigest()
def shapes(s):
    return [[len(m[0].rstrip().splitlines())-1,m[0].splitlines()[0].count("|")-1] for m in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+",s,re.M)]
def clean_xml(raw):
    require(not BAD.search(raw.decode("utf-8",errors="replace")), "identifying token in document XML")
def style_reference(work, main):
    p=work/("main_reference.docx" if main else "si_reference.docx")
    p.write_bytes(subprocess.check_output(["pandoc","--print-default-data-file","reference.docx"]))
    d=Document(p)
    s=d.sections[0]
    s.orientation=WD_ORIENT.PORTRAIT if main else WD_ORIENT.LANDSCAPE
    s.page_width,s.page_height=(Mm(210),Mm(297)) if main else (Mm(297),Mm(210))
    s.top_margin=s.bottom_margin=Mm(25 if main else 18)
    s.left_margin=s.right_margin=Mm(25 if main else 15)
    for n in ["Normal","Body Text","First Paragraph","Compact","Bibliography"]:
        if n in d.styles:
            st=d.styles[n];st.font.name="Liberation Serif";st.font.size=Pt(12 if main else 11)
            st.paragraph_format.line_spacing=2 if main else 1.15
            st.paragraph_format.space_after=Pt(5)
    for i in range(1,7):
        st=next(x for x in d.styles if x.name==f"Heading {i}");st.font.name="Liberation Serif";st.font.size=Pt(14 if i==1 else 12)
        st.paragraph_format.keep_with_next=True
    d.save(p)
    return p
def render_doc(src,out,work,main):
    ref=style_reference(work,main)
    run("pandoc",str(src),"--from=markdown+pipe_tables-smart","--to=docx","--reference-doc="+str(ref),"--output="+str(out))
    d=Document(out)
    d.core_properties.title=TITLE if main else "Supporting Information"
    for key in ("author","last_modified_by","subject","comments","keywords","category","identifier"):
        setattr(d.core_properties,key,"")
    expected=shapes(src.read_text())
    actual=[[len(t.rows),len(t.columns)] for t in d.tables]
    require(actual==expected, f"table shapes {actual} != {expected}")
    for t in d.tables:
        t.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
        for row in t.rows:
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing=1.15 if main else 1
                    p.paragraph_format.space_after=Pt(2)
                    for rr in p.runs:
                        rr.font.name="Liberation Sans";rr.font.size=Pt(10 if main else (8 if len(t.columns)>=10 else 9))
    for sec in d.sections:
        p=sec.footer.paragraphs[0]
        p._p.get_or_add_pPr().append(OxmlElement("w:suppressLineNumbers"))
        p.alignment=1
        field=OxmlElement("w:fldSimple");field.set(qn("w:instr"),"PAGE");p._p.append(field)
        if main:
            ln=OxmlElement("w:lnNumType")
            for k,v in {"countBy":"5","start":"1","restart":"continuous","distance":"180"}.items():ln.set(qn("w:"+k),v)
            sec._sectPr.insert_element_before(ln,"w:pgNumType","w:cols","w:formProt","w:vAlign","w:noEndnote","w:titlePg","w:textDirection","w:bidi","w:rtlGutter","w:docGrid","w:printerSettings")
    d.save(out)
    # Verify numbers in actual document tables against the saved candidate table cells.
    # Ignore evidence/section IDs and punctuation normalization; compare all remaining digit runs.
    numeric=lambda t:collections.Counter(re.findall(r"\d+(?:[.,]\d+)*",t))
    raw_tables=[x[0].rstrip().splitlines() for x in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+",src.read_text(),re.M)]
    numeric_checks=[]
    for i,(tab,lines) in enumerate(zip(d.tables,raw_tables)):
        # Pandoc has already parsed the source Markdown; exclude Markdown link destinations.
        visible=re.sub(r"\]\([^)]+\)","]"," ".join([lines[0]]+lines[2:]))
        vals=" ".join(c.text for row in tab.rows for c in row.cells)
        match=numeric(visible)==numeric(vals)
        numeric_checks.append(match)
    with zipfile.ZipFile(out) as z:
        require(z.testzip() is None,"invalid DOCX")
        for n in z.namelist():
            if n.endswith((".xml",".rels")):clean_xml(z.read(n))
    return {"tables":actual,"table_numeric_match":numeric_checks,"table_numeric_mismatch_indices":[i+1 for i,x in enumerate(numeric_checks) if not x]}
def pdf_export(doc,work):
    run("soffice","-env:UserInstallation=file://"+str(work/(doc.stem+"-lo")),"--headless","--convert-to","pdf","--outdir",str(doc.parent),str(doc),capture_output=True)
    pdf=doc.with_suffix(".pdf");require(pdf.is_file(),"missing PDF")
    return pdf
def audit_pdf(pdf,qa):
    dest=qa/pdf.stem;dest.mkdir(parents=True,exist_ok=True)
    rows=[]
    with fitz.open(pdf) as d:
        require(len(d)>0,"empty PDF")
        require(not BAD.search(str(d.metadata)), "PDF metadata identity")
        for i,p in enumerate(d,1):
            spans=[s for b in p.get_text("dict")["blocks"] if b.get("type")==0 for l in b.get("lines",[]) for s in l.get("spans",[])]
            outside=sum(not (p.rect+(-1,-1,1,1)).contains(fitz.Rect(s["bbox"])) for s in spans)
            text=p.get_text()
            require(not BAD.search(text),"identifying token in PDF text")
            for link in p.get_links():require(not BAD.search(str(link.get("uri",""))),"identifying PDF link")
            p.get_pixmap(matrix=fitz.Matrix(1.4,1.4),alpha=False).save(dest/f"page-{i:03}.png")
            rows.append({"page":i,"outside_text_spans":outside,"text_chars":len(text)})
    return rows
