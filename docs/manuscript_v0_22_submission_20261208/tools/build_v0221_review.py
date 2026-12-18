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

ROOT = Path(__file__).resolve().parents[3]
P = Path("docs/manuscript_v0_22_submission_20261208")
SCIENCE_PIN = "a4b25b15d6d106889c8f6cd89912d1a2efaea1cd"
PACKAGE_PIN = "3f4e02f7a3aad741ea901f9535ea1a17022c49e1"
TITLE = "Taxonomic structure of morphological continuity across spatial turnover of flower visitors"
BAD = re.compile(r"zuizui0223|github\.com/zuizui0223/|(?<![a-f0-9])[a-f0-9]{40}(?![a-f0-9])|\bPR\s*#?\s*\d+\b", re.I)
def require(ok, msg):
    if not ok: raise ValueError(msg)
def run(*a, **kw): return subprocess.run(a, cwd=ROOT, check=True, **kw)
def pinned(path, pin):
    path=Path(path)
    raw=(ROOT/path).read_bytes()
    require(raw == subprocess.check_output(["git","show",f"{pin}:{path.as_posix()}"],cwd=ROOT), f"changed source {path}")
    return raw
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
    run("libreoffice","-env:UserInstallation=file://"+str(work/(doc.stem+"-lo")),"--headless","--convert-to","pdf","--outdir",str(doc.parent),str(doc),capture_output=True)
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
def zip_folder(folder,path):
    files={p.relative_to(folder).as_posix():sha(p.read_bytes()) for p in sorted(folder.rglob("*")) if p.is_file()}
    (folder/"MANIFEST_SHA256.json").write_text(json.dumps(files,indent=2)+"\n")
    with zipfile.ZipFile(path,"w",zipfile.ZIP_DEFLATED) as z:
        for p in sorted(folder.rglob("*")):
            if p.is_file():z.write(p,p.relative_to(folder).as_posix())
    with zipfile.ZipFile(path) as z:
        require(z.testzip() is None,"ZIP CRC")
        require(all(sha(z.read(n))==h for n,h in files.items()),"ZIP manifest mismatch")
def build(out,qa):
    review=out/"review_candidate";author=out/"author_only"
    review.mkdir(parents=True,exist_ok=False);author.mkdir(parents=True,exist_ok=False);qa.mkdir(parents=True,exist_ok=False)
    main=pinned(P/"MAIN_REVIEW_CANDIDATE.md",PACKAGE_PIN).decode()
    si=pinned(P/"SUPPORTING_INFORMATION_REVIEW_CANDIDATE.md",PACKAGE_PIN).decode()
    mapping=json.loads(pinned(P/"AUTHOR_ONLY_EVIDENCE_MAP.json",PACKAGE_PIN))
    figmap=json.loads(pinned(P/"FIGURE_MAP.json",PACKAGE_PIN))
    require(shapes(main)==[[10,3]] and len(shapes(si))==53,"source table counts")
    require("| Scale of inference | Scale of comparison or factor | Number of supported units (not independent experiments) |" in main,"replication table headings")
    require(all(x in main for x in ("13,530","11.9%","0.0754","16.7%","21.4%","19.6%","93.4%","60.7%","0.005251","0.199314","0.025314","0.056387","0.110649","0.092491","0.031788","0.098272","0.069004")),"main audit values")
    require(not BAD.search(main+si),"identity in reviewer sources")
    require(len(figmap)==15,"figure inventory")
    # Keep the original sources and internal evidence map out of the reviewer candidate archive.
    for path in [P/"AUTHOR_ONLY_EVIDENCE_MAP.json",P/"AUTHOR_ONLY_SUBMISSION_GATE.md",P/"FIGURE_MAP.json"]:
        (author/path.name).write_bytes(pinned(path,PACKAGE_PIN))
    for path in mapping["source_blobs"]:
        if path.endswith(".md"):
            target=author/"SOURCE"/path
            target.parent.mkdir(parents=True,exist_ok=True)
            target.write_bytes(pinned(path,SCIENCE_PIN))
    figdir=review/"figures";figdir.mkdir()
    figures={};pages={};checks={}
    with tempfile.TemporaryDirectory(prefix="fd-v0221-review-") as tmp:
        work=Path(tmp)
        for name,s,is_main in [("Manuscript",main,True),("Supporting_Information",si,False)]:
            src=work/(name+".md");src.write_text(s,encoding="utf-8")
            doc=review/(name+".docx")
            checks[name]=render_doc(src,doc,work,is_main)
            pdf=pdf_export(doc,work);pages[name]=audit_pdf(pdf,qa)
            if is_main:
                with fitz.open(pdf) as d:
                    for i,page in enumerate(d,1):
                        duplicates=[w for w in page.get_text("words") if w[1]>page.rect.height-75 and w[4]==str(i)]
                        require(len(duplicates)==1,f"missing or duplicated page number at page {i}")
        # Only editorial identifiers are removed from copies of the original vectors.
        pr_map={v["value"]:k for k,v in mapping["neutral_evidence_mapping"].items() if v["kind"]=="Analysis"}
        for name,path in figmap.items():
            raw=pinned(path,SCIENCE_PIN)
            svg=raw.decode()
            svg=re.sub(r"<metadata\b[^>]*>.*?</metadata>", "",svg,flags=re.S|re.I)
            if name == "Figure_4":
                # Remove only redundant editorial identifiers in the narrow panel headings.
                for label in ("Local selection", "Geographic masking", "Conditional remote transfer"):
                    svg,n=re.subn(re.escape(label)+r" \(PR\d+\)",label,svg)
                    require(n==1,"expected one original panel title "+label)
            for old,new in pr_map.items():svg=re.sub(r"\b"+re.escape(old)+r"\b",new,svg)
            for k in range(1,6):
                if name==f"Figure_R{k+3}":
                    svg=re.sub(r"\b(?:Figure )?S"+str(k)+r"(?=\s*\|)",f"Figure R{k+3}",svg)
            # The archived numerical text and geometry are not regenerated.
            require(not BAD.search(svg),"identity in vector "+name)
            cleaned=work/(name+".svg");cleaned.write_text(svg,encoding="utf-8")
            pdf=figdir/(name+".pdf")
            run("inkscape",str(cleaned),"--export-type=pdf","--export-filename="+str(pdf),capture_output=True)
            with fitz.open(pdf) as d:require(len(d)==1,"figure page count")
            pages[name]=audit_pdf(pdf,qa)
            if name == "Figure_4":
                with fitz.open(pdf) as d:
                    text=d[0].get_text()
                    require(all(t in text for t in ("Local selection","Geographic masking","Conditional remote transfer")),"clipped Figure 4 panel heading")
            figures[name]={"original_sha256":sha(raw),"rendered_svg_sha256":sha(svg.encode()),"pdf_sha256":sha(pdf.read_bytes())}
            target=author/"SOURCE"/path;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
    flags={k:[p for p in v if p["outside_text_spans"] or not p["text_chars"]] for k,v in pages.items()}
    # Review candidate contains no author-only source map or unapproved access credentials.
    report={"source_pin":SCIENCE_PIN,"package_pin":PACKAGE_PIN,"main_source_words":len(main.split()),"si_source_words":len(si.split()),"si_tables":53,"main_figures":4,"supplementary_figures":11,"tables":checks,"figures":figures,"pages":{k:len(v) for k,v in pages.items()},"page_flags":flags,"visual_proof":False,"anonymous_repository_access":False,"ready_to_submit":False,"empirical_analysis_run":False}
    (qa/"PAGE_AUDIT.json").write_text(json.dumps({"report":report,"pages":pages},indent=2)+"\n")
    (author/"RENDER_REPORT.json").write_text(json.dumps(report,indent=2)+"\n")
    (review/"REVIEW_CANDIDATE_NOT_FOR_SUBMISSION.txt").write_text("Editorial render candidate. Human visual inspection and genuinely anonymous code/evidence access are pending. The separate author-only provenance map must not be sent to reviewers.\n")
    zip_folder(review,out/"FD_V0221_REVIEW_CANDIDATE.zip")
    zip_folder(author,out/"FD_V0221_AUTHOR_ONLY.zip")
    print("FD_V0221_REVIEW_RESULT "+json.dumps(report),flush=True)
    require(not any(flags.values()),"automated page flags; inspect QA")
    require(all(not v["table_numeric_mismatch_indices"] for v in checks.values()),"table numeric checks require inspection")
if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True);p.add_argument("--qa",type=Path,required=True)
    a=p.parse_args();build(a.out.resolve(),a.qa.resolve())

