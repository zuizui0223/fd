#!/usr/bin/env python3
"""Export pinned FD v0.21 sources and S1–S18; no biological fits."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from urllib.parse import quote

import fitz
from docx import Document
from docx.enum.section import WD_ORIENT
from docx.oxml import OxmlElement
from docx.shared import Mm, Pt

ROOT = Path(__file__).resolve().parents[3]
NEW = Path("docs/manuscript_v0_19_context_20261207")
OLD = Path("docs/manuscript_v0_18_20261206")
PIN = "4d854bf7e44b8d03bfbf3148e5f38489b61f667a"
MAIN = NEW / "FD_AG_manuscript_v0_21_AUTHOR_REVISED_20261208.md"
SI = NEW / "FD_AG_supporting_information_v0_21.md"
FIGS = [
    OLD / "figures" / f"{name}.pdf" for name in (
        "fig1_design", "fig2_regional_context", "fig3_context_comparison",
        "fig4_remote_sensitivity", "figS1_local_sensitivity", "figS2_geographic_sensitivity",
        "figS3_inherited_diagnostics", "figS4_conditional_records")
]
S5 = NEW / "figures/figS5_remote_single_double.svg"
DATA = [
    (OLD / "figures/all_24_configurations_long.csv", 2080),
    (NEW / "data/multitrait_cv_panels.csv", 12),
    (NEW / "data/host_flora_model_panels.csv", 42),
    (NEW / "data/s16_remote_single_double_means_32.csv", 32),
    (NEW / "data/s16_remote_single_double_contrasts_24.csv", 24),
    (NEW / "data/s17_resource_breadth_overlap_means_32.csv", 32),
    (NEW / "data/s17_resource_breadth_overlap_contrasts_24.csv", 24),
]
def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def run(*args, **kwargs):
    return subprocess.run(args, cwd=ROOT, check=True, **kwargs)

def pinned(path):
    path = Path(path)
    raw = (ROOT/path).read_bytes()
    ref = subprocess.check_output(["git", "show", f"{PIN}:{path.as_posix()}"], cwd=ROOT)
    require(raw == ref, "changed frozen source " + str(path))
    return raw

def tables(text):
    return [m[0].rstrip() for m in re.finditer(r"(?:^\|[^\n]*\|\r?\n)+", text, re.M)]

def linked_si(text):
    def replace(m):
        target = m[1]
        if re.match(r"^(https?:|mailto:|#)", target, re.I):
            return m[0]
        path = NEW / target
        if not (ROOT/path).is_file():
            path = OLD / target
        require((ROOT/path).is_file(), "unresolved SI link " + target)
        pinned(path)
        return "](" + "https://github.com/zuizui0223/fd/blob/" + PIN + "/" + quote(path.as_posix(), safe="/") + ")"
    return re.sub(r"\]\(([^)\s]+)\)", replace, text)

def word_reference(path):
    path.write_bytes(subprocess.check_output(["pandoc", "--print-default-data-file", "reference.docx"]))
    doc = Document(path)
    s = doc.sections[0]
    s.orientation = WD_ORIENT.LANDSCAPE
    s.page_width, s.page_height = Mm(297), Mm(210)
    s.top_margin = s.bottom_margin = Mm(19)
    s.left_margin = s.right_margin = Mm(15)
    for name in ("Normal", "Body Text", "First Paragraph"):
        if name in doc.styles:
            st = doc.styles[name]
            st.font.name = "Liberation Serif"
            st.font.size = Pt(11)
            st.paragraph_format.line_spacing = 1.15
            st.paragraph_format.space_after = Pt(5)
    doc.save(path)

def render_si(src, path, work):
    ref = work/"si-reference.docx"
    word_reference(ref)
    run("pandoc", str(src), "--from=markdown+pipe_tables", "--to=docx", "--reference-doc="+str(ref), "--output="+str(path))
    doc = Document(path)
    doc.core_properties.author = ""
    doc.core_properties.last_modified_by = ""
    doc.core_properties.title = "FD v0.21 companion supporting information"
    expected = tables(src.read_text())
    require(len(doc.tables) == len(expected) == 28, "SI table count")
    new_table_cells = 0
    for idx,(t,b) in enumerate(zip(doc.tables, expected)):
        if idx >= 24:
            literal = [[x.strip() for x in line.strip().strip("|").split("|")] for i,line in enumerate(b.splitlines()) if i != 1]
            for row, values in zip(t.rows, literal):
                for cell, value in zip(row.cells, values):
                    # Pandoc may apply smart punctuation; compare normalized visible characters.
                    norm = lambda x: " ".join(x.replace("–", "-").replace("−", "-").replace("—", "-").split())
                    require(norm(cell.text) == norm(value), f"new SI literal cell mismatch {idx+1}: {cell.text!r} vs {value!r}")
                    new_table_cells += 1
        require(len(t.rows) == len(b.splitlines())-1, "SI row count")
        require(len(t.columns) == b.splitlines()[0].count("|")-1, "SI column count")
        t.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
        for row in t.rows:
            row._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1
                    p.paragraph_format.space_after = Pt(2)
                    for rr in p.runs:
                        rr.font.name = "Liberation Sans"
                        rr.font.size = Pt(8.0 if idx >= 24 and len(t.columns) >= 11 else 8.5)
    doc.save(path)
    return {"table_shapes": [[len(t.rows),len(t.columns)] for t in doc.tables], "new_literal_cells_verified": new_table_cells}

def pdf_export(doc, work):
    run("libreoffice", "-env:UserInstallation=file://"+str(work/(doc.stem+"-lo")), "--headless", "--convert-to", "pdf", "--outdir", str(doc.parent), str(doc), capture_output=True)
    p = doc.with_suffix(".pdf")
    require(p.is_file(), "PDF export missing")
    return p

def page_qa(pdf, dest):
    dest.mkdir(parents=True, exist_ok=True)
    rows = []
    with fitz.open(pdf) as doc:
        require(len(doc)>0, "empty PDF")
        for i, p in enumerate(doc, 1):
            spans = [s for b in p.get_text("dict")["blocks"] if b.get("type")==0 for l in b.get("lines",[]) for s in l.get("spans",[])]
            outside = sum(1 for s in spans if not p.rect.contains(fitz.Rect(s["bbox"])+(-0.5,-0.5,0.5,0.5)))
            p.get_pixmap(matrix=fitz.Matrix(1.5,1.5), alpha=False).save(dest/f"page-{i:03d}.png")
            rows.append({"page":i,"outside_text_spans":outside,"text_chars":len(p.get_text())})
    return rows

def build(out, qa):
    # All numerical sources and original figure PDFs must match the admitted head.
    main = pinned(MAIN).decode()
    si = pinned(SI).decode()
    require("6.04" in main and "4.97" in main and "1.06" in main, "partition not in main")
    require(all(f"## S{i}." in si for i in (15,16,17,18)), "SI extension missing")
    require(all(token in main for token in ("7.10", "9.84%", "23,138", "6.29–7.78%")), "v0.21 limits missing")
    counts = {}
    for path,n in DATA:
        raw = pinned(path)
        with (ROOT/path).open(newline="", encoding="utf-8-sig") as f:
            count = sum(1 for _ in csv.reader(f))-1
        require(count == n, f"{path}: {count} != {n}")
        counts[str(path)] = {"rows":n,"sha256":sha(raw)}
    out.mkdir(parents=True, exist_ok=False)
    qa.mkdir(parents=True, exist_ok=False)
    # The exact source copies are retained. Only a version/status sentence and
    # relative evidence link destinations change in the editable exports.
    for path in [MAIN,SI,S5,*FIGS,*(p for p,n in DATA),NEW/"source_manifest.json",NEW/"S15_contextual_evidence.md",NEW/"S16_recorded_resource_partition.md",NEW/"S17_resource_breadth_overlap_diagnostic.md",OLD/"data/local_bee_hummingbird_saved_aggregate_comparison.csv"]:
        dest = out/"SOURCE"/path
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(pinned(path))
    gate = NEW/"SUBMISSION_GATE_v0_21_20261208.md"
    (out/"SUBMISSION_GATE_AUTHOR_ONLY.md").write_bytes((ROOT/gate).read_bytes())
    pages = {}
    with tempfile.TemporaryDirectory(prefix="fd-v021-review-") as tmp:
        work=Path(tmp)
        main_export=work/"main.md"
        old_status = "This source candidate has not been rendered, proofed or approved for submission."
        require(main.count(old_status)==1, "main status line")
        main_export.write_text(main.replace(old_status, "This rendered v0.21 export is for author review only; human proof and submission approval remain open."), encoding="utf-8")
        docx=out/"FD_AG_manuscript_v0_21.docx"
        run(sys.executable, str(ROOT/OLD/"tools/build_docx.py"), str(main_export), "--output",str(docx))
        d=Document(docx)
        d.core_properties.subject="Integrated ecological manuscript, v0.21 author revision"
        d.save(docx)
        main_qa=json.loads(docx.with_name(docx.stem+"_export_QA.json").read_text())
        require(main_qa["table_shape"]==[[10,3],[7,5]],"main table shapes")
        # Avoid embedding transient filesystem paths in the output QA.
        main_qa.update({"source":str(MAIN),"output":docx.name,"source_exact_sha256":sha(pinned(MAIN)),"export_status_line_only":True})
        docx.with_name(docx.stem+"_export_QA.json").write_text(json.dumps(main_qa,indent=2)+"\n")
        sup=work/"si.md"
        si_header = "# Supporting information for FD × Adaptive-gain v0.19 (source-only author review)"
        require(si.startswith(si_header), "SI header mismatch")
        old_intro = "7 December 2026. Complete saved aggregate results and inherited evidence boundaries. Sections S1–S14 preserve the inherited evidence; S15–S16 are subsequent saved-aggregate-only contextual and record-partition extensions. The reviewed v0.18 Word/PDF do not include these extensions. Values are extracted from the successful receipts; no model, resampling procedure, network reconstruction or workflow is executed by this document builder."
        require(si.count(old_intro)==1, "SI status paragraph")
        si_export = si.replace(si_header, "# Supporting information for FD × Adaptive-gain v0.21 (author review)",1).replace(old_intro,"8 December 2026. S1–S16 preserve the previous evidence; S17 adds saved-aggregate accounting and S18 reports subsequent registered network-only support diagnostics. This editorial builder executes no biological analyses, resampling or source acquisition.",1)
        sup.write_text(linked_si(si_export), encoding="utf-8")
        si_docx=out/"FD_AG_supporting_information_v0_21.docx"
        si_qa = render_si(sup,si_docx,work)
        for p in [docx,si_docx]:
            with zipfile.ZipFile(p) as z:
                require(z.testzip() is None,"Word CRC")
            pdf=pdf_export(p,work)
            pages[p.stem]=page_qa(pdf,qa/p.stem)
        # No redraw of numerical panels. Use the previous vectors byte-for-byte.
        figdir=out/"FIGURES"
        figdir.mkdir()
        for path in FIGS:
            (figdir/path.name).write_bytes(pinned(path))
        s5=figdir/"figS5_remote_single_double.pdf"
        run("inkscape",str(ROOT/S5),"--export-type=pdf","--export-filename="+str(s5),capture_output=True)
        for name, roster in [("FD_AG_main_figures_v0_21.pdf",FIGS[:4]),("FD_AG_supplementary_figures_v0_21.pdf",FIGS[4:]+[s5])]:
            with fitz.open() as book:
                for item in roster:
                    path=figdir/item.name
                    with fitz.open(path) as page:
                        require(len(page)==1,"standalone figure page")
                        book.insert_pdf(page)
                book.save(out/name,garbage=4,deflate=True)
            pages[name]=page_qa(out/name,qa/Path(name).stem)
    flags={k:[p for p in v if p["outside_text_spans"] or not p["text_chars"]] for k,v in pages.items()}
    audit={"source_commit":PIN,"render_commit":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),"main_visible_words":main_qa["visible_whitespace_word_count"],"main_word_count_note":"visible whitespace count including tables/references/legends; not a journal-certified count","main_blocks_verified":main_qa["visible_blocks_verified"],"original_figure_pdfs_exact":8,"new_vector_figure":1,"si_tables":28,"si_table_checks":si_qa,"aggregate_counts":counts,"pages":{k:len(v) for k,v in pages.items()},"page_flags":flags,"new_fit":False,"human_visual_proof":False,"ready_to_submit":False}
    (qa/"PAGE_AUDIT.json").write_text(json.dumps({"audit":audit,"pages":pages},indent=2)+"\n")
    (out/"README_AUTHOR_REVIEW_ONLY.txt").write_text("FD v0.21 author-review only. Eight prior figures copied unchanged, S5 rendered from the same saved aggregate SVG; no new fit. Main and SI S1–S18 are synchronized for this version. Human visual proof, length and author approval remain open. Do not submit.\n")
    manifest={"audit":audit,"files":{p.relative_to(out).as_posix():{"bytes":p.stat().st_size,"sha256":sha(p.read_bytes())} for p in sorted(out.rglob("*")) if p.is_file()}}
    (out/"REVIEW_MANIFEST.json").write_text(json.dumps(manifest,indent=2)+"\n")
    archive=out.parent/"FD_V021_AUTHOR_REVIEW_ONLY.zip"
    with zipfile.ZipFile(archive,"w",compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(out.rglob("*")):
            if p.is_file(): z.write(p,p.relative_to(out).as_posix())
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None and set(z.namelist())==set(manifest["files"])|{"REVIEW_MANIFEST.json"},"ZIP integrity")
        for name,spec in manifest["files"].items():
            raw=z.read(name);require(len(raw)==spec["bytes"] and sha(raw)==spec["sha256"],name)
    print("FD_V021_REVIEW_RESULT "+json.dumps(audit),flush=True)
    require(not any(flags.values()),"automated page flags")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--qa",type=Path,required=True)
    args=p.parse_args()
    build(args.out.resolve(),args.qa.resolve())
