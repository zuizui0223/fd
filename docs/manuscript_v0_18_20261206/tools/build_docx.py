#!/usr/bin/env python3
"""Export the source manuscript Markdown to editable Word without science changes.

Uses only python-docx and the Python standard library. Reference-style evidence
links and bare DOI URLs become native active hyperlinks. Mathematical symbols
remain Unicode. Figure files are separate deliverables.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

from docx import Document
from docx.enum.table import WD_CELL_VERTICAL_ALIGNMENT, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.opc.constants import RELATIONSHIP_TYPE as RT
from docx.shared import Inches, Pt, RGBColor

FONT = "Times New Roman"
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
INLINE = re.compile(
    r"(\*\*.+?\*\*|`[^`]+`|\[[^\]]+\]\[[^\]]+\]|\[[^\]]+\]\([^\s]+\)|https?://[^\s]+)"
)
REF = re.compile(r"^\[([^\]]+)\]:\s*(\S+)\s*$")


def font_properties(rpr, size=12, bold=False, italic=False, color="000000"):
    fonts = OxmlElement("w:rFonts")
    for attr in ("ascii", "hAnsi", "eastAsia", "cs"):
        fonts.set(qn("w:" + attr), FONT)
    rpr.append(fonts)
    for tag in ("sz", "szCs"):
        elem = OxmlElement("w:" + tag)
        elem.set(qn("w:val"), str(int(round(size * 2))))
        rpr.append(elem)
    for tag, flag in (("b", bold), ("i", italic)):
        if flag:
            rpr.append(OxmlElement("w:" + tag))
    elem = OxmlElement("w:color")
    elem.set(qn("w:val"), color)
    rpr.append(elem)


def set_style_font(style, size, bold=None):
    style.font.name = FONT
    style.font.size = Pt(size)
    style.font.color.rgb = RGBColor(0, 0, 0)
    if bold is not None:
        style.font.bold = bold
    rpr = style.element.get_or_add_rPr()
    fonts = rpr.find(qn("w:rFonts"))
    if fonts is None:
        fonts = OxmlElement("w:rFonts")
        rpr.insert(0, fonts)
    for a in list(fonts.attrib):
        if "Theme" in a:
            del fonts.attrib[a]
    for attr in ("ascii", "hAnsi", "eastAsia", "cs"):
        fonts.set(qn("w:" + attr), FONT)


def add_link(p, label, url, size=12, bold=False, italic=False):
    relationship = p.part.relate_to(url, RT.HYPERLINK, is_external=True)
    link = OxmlElement("w:hyperlink")
    link.set(qn("r:id"), relationship)
    link.set(qn("w:history"), "1")
    run = OxmlElement("w:r")
    rpr = OxmlElement("w:rPr")
    font_properties(rpr, size, bold, italic, "1F4E79")
    underline = OxmlElement("w:u")
    underline.set(qn("w:val"), "single")
    rpr.append(underline)
    run.append(rpr)
    text = OxmlElement("w:t")
    text.set(qn("xml:space"), "preserve")
    text.text = label
    run.append(text)
    link.append(run)
    p._p.append(link)


def add_text(p, text, refs, size=12, bold=False, italic=False):
    """Render inline Markdown and return the exact visible string."""
    visible = []
    for piece in INLINE.split(text):
        if not piece:
            continue
        if piece.startswith("**") and piece.endswith("**"):
            visible.append(add_text(p, piece[2:-2], refs, size, True, italic))
        elif piece.startswith("`") and piece.endswith("`"):
            visible.append(add_text(p, piece[1:-1], refs, size, bold, italic))
        elif piece.startswith("["):
            m = re.fullmatch(r"\[([^\]]+)\]\[([^\]]+)\]", piece)
            if m:
                label, key = m.groups()
                if key not in refs:
                    raise ValueError(f"Unresolved reference {key}")
                url = refs[key]
            else:
                m = re.fullmatch(r"\[([^\]]+)\]\(([^\s]+)\)", piece)
                if not m:
                    raise ValueError(piece)
                label, url = m.groups()
            add_link(p, label, url, size, bold, italic)
            visible.append(label)
        elif piece.startswith(("http://", "https://")):
            url = piece.rstrip(".,;:")
            while url.endswith(")") and url.count(")") > url.count("("):
                url = url[:-1]
            suffix = piece[len(url):]
            add_link(p, url, url, size, bold, italic)
            if suffix:
                add_text(p, suffix, refs, size, bold, italic)
            visible.append(piece)
        else:
            run = p.add_run(piece)
            run.font.name = FONT
            run.font.size = Pt(size)
            run.bold = bold
            run.italic = italic
            run.font.color.rgb = RGBColor(0, 0, 0)
            visible.append(piece)
    return "".join(visible)


def setup_document():
    d = Document()
    s = d.sections[0]
    s.page_width = Inches(8.5)
    s.page_height = Inches(11)
    for a in ("top_margin", "bottom_margin", "left_margin", "right_margin"):
        setattr(s, a, Inches(1))
    s.header_distance = Inches(.45)
    s.footer_distance = Inches(.45)
    for name, size, bold in (
        ("Normal", 12, False), ("Title", 18, False),
        ("Heading 1", 15, True), ("Heading 2", 13, True),
        ("Heading 3", 12, True), ("List Bullet", 12, False),
        ("List Number", 12, False), ("Caption", 12, False),
        ("Header", 10, False), ("Footer", 10, False),
    ):
        style = d.styles[name]
        set_style_font(style, size, bold)
        pf = style.paragraph_format
        pf.line_spacing = 2.0
        pf.space_before = Pt(0)
        pf.space_after = Pt(6)
        pf.widow_control = True
    for name in ("Heading 1", "Heading 2", "Heading 3"):
        pf = d.styles[name].paragraph_format
        pf.space_before = Pt(12)
        pf.space_after = Pt(6)
        pf.keep_with_next = True
        pf.keep_together = True
    d.styles["Title"].paragraph_format.space_after = Pt(12)
    d.styles["Title"].paragraph_format.keep_with_next = True
    for border in d.styles["Title"].element.xpath("./w:pPr/w:pBdr/w:bottom"):
        border.set(qn("w:val"), "nil")
    for name in ("List Bullet", "List Number"):
        pf = d.styles[name].paragraph_format
        pf.left_indent = Inches(.22)
        pf.first_line_indent = Inches(-.22)
    p = s.footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), "PAGE")
    run = OxmlElement("w:r")
    rpr = OxmlElement("w:rPr")
    font_properties(rpr, 10)
    run.append(rpr)
    t = OxmlElement("w:t")
    t.text = "1"
    run.append(t)
    field.append(run)
    p._p.append(field)
    line_numbers = OxmlElement("w:lnNumType")
    line_numbers.set(qn("w:countBy"), "5")
    line_numbers.set(qn("w:start"), "1")
    line_numbers.set(qn("w:restart"), "continuous")
    line_numbers.set(qn("w:distance"), "180")
    s._sectPr.insert_element_before(line_numbers, "w:pgNumType", "w:cols", "w:formProt", "w:vAlign", "w:noEndnote", "w:titlePg", "w:textDirection", "w:bidi", "w:rtlGutter", "w:docGrid", "w:printerSettings")
    d.core_properties.title = "Local resource overlap and cross-region link coverage favour different pollinator pairs"
    d.core_properties.subject = "Integrated ecological manuscript, v0.18 editorial revision"
    d.core_properties.author = ""
    d.core_properties.last_modified_by = ""
    d.core_properties.comments = "Editable export from the accompanying versioned Markdown manuscript."
    return d


def cell_options(cell, header=False, shade=None):
    cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER if header else WD_CELL_VERTICAL_ALIGNMENT.TOP
    tcpr = cell._tc.get_or_add_tcPr()
    margin = OxmlElement("w:tcMar")
    for name in ("top", "left", "bottom", "right"):
        e = OxmlElement("w:" + name)
        e.set(qn("w:w"), "70")
        e.set(qn("w:type"), "dxa")
        margin.append(e)
    tcpr.append(margin)
    if shade:
        e = OxmlElement("w:shd")
        e.set(qn("w:fill"), shade)
        tcpr.append(e)


def add_table(d, rows, refs, expected):
    split = lambda line: [x.strip() for x in line.strip().strip("|").split("|")]
    data = [split(row) for row in rows if not re.match(r"^\|\s*:?-+", row)]
    ncols = len(data[0])
    if any(len(row) != ncols for row in data):
        raise ValueError("Malformed table")
    table = d.add_table(rows=1, cols=ncols)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    if ncols == 5:
        widths = [2.3, 1.15, 1.1, .95, 1.0]
    elif ncols == 3:
        widths = [1.6, 2.1, 2.8]
    else:
        widths = [6.5 / ncols] * ncols
    for col, width in zip(table.columns, widths):
        col.width = Inches(width)
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "left", "bottom", "right", "insideH", "insideV"):
        e = OxmlElement("w:" + edge)
        e.set(qn("w:val"), "single")
        e.set(qn("w:sz"), "4")
        e.set(qn("w:color"), "D9D9D9")
        borders.append(e)
    table._tbl.tblPr.append(borders)
    for i, cells in enumerate(data):
        row = table.rows[0] if i == 0 else table.add_row()
        trpr = row._tr.get_or_add_trPr()
        trpr.append(OxmlElement("w:cantSplit"))
        if i == 0:
            trpr.append(OxmlElement("w:tblHeader"))
        for j, text in enumerate(cells):
            c = row.cells[j]
            c.width = Inches(widths[j])
            cell_options(c, i == 0, "E9EEF2" if i == 0 else ("F7F9FA" if i % 2 == 0 else None))
            p = c.paragraphs[0]
            p.paragraph_format.line_spacing = 1.5
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.keep_with_next = i == 0
            p.alignment = WD_ALIGN_PARAGRAPH.RIGHT if ncols == 5 and j >= 2 else WD_ALIGN_PARAGRAPH.LEFT
            expected.append(add_text(p, text, refs, 11, i == 0))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", nargs="?", type=Path,
        default=Path(__file__).resolve().parents[1] / "FD_AG_manuscript_v0_18.md")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    source = args.source.resolve()
    target = args.output or source.with_suffix(".docx")
    raw = source.read_text(encoding="utf-8")
    lines = raw.splitlines()
    refs = dict(REF.match(line).groups() for line in lines if REF.match(line))
    lines = [line for line in lines if not REF.match(line)]
    d = setup_document()
    expected = []
    i = 0
    section_heading = ""
    while i < len(lines):
        line = lines[i]
        if not line.strip():
            i += 1
            continue
        if line.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(lines[i]); i += 1
            add_table(d, rows, refs, expected)
            continue
        m = re.match(r"^(#{1,4})\s+(.+)$", line)
        if m:
            level, content = len(m[1]), m[2]
            if level == 2:
                section_heading = content
            sty = "Title" if level == 1 else f"Heading {level-1}"
            p = d.add_paragraph(style=sty)
            expected.append(add_text(p, content, refs, 18 if level == 1 else (15 if level == 2 else 13), level > 1))
            i += 1
            continue
        m = re.match(r"^(?:([-*])|(\d+)\.)\s+(.+)$", line)
        if m:
            p = d.add_paragraph(style="List Bullet" if m[1] else "List Number")
            if section_heading in ("References", "Archived evidence links"):
                p.paragraph_format.line_spacing = 2.0
                p.paragraph_format.space_after = Pt(0)
            expected.append(add_text(p, m[3], refs))
            i += 1
            continue
        para_lines = [line]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"^(?:#{1,4}\s|\||[-*]\s|\d+\.\s)", lines[i]):
            para_lines.append(lines[i]); i += 1
        content = " ".join(para_lines)
        p = d.add_paragraph()
        if content.startswith("**Table "):
            p.paragraph_format.keep_with_next = True
        expected.append(add_text(p, content, refs))
    target.parent.mkdir(parents=True, exist_ok=True)
    d.save(target)
    # Verify visible content, including hyperlink text, in exact document order.
    actual = []
    for child in d.element.body:
        if child.tag == qn("w:p"):
            actual.append("".join(t.text or "" for t in child.iter(qn("w:t"))))
        elif child.tag == qn("w:tbl"):
            for tr in child.findall(qn("w:tr")):
                for tc in tr.findall(qn("w:tc")):
                    actual.append("".join(t.text or "" for t in tc.iter(qn("w:t"))))
    if actual != expected:
        raise AssertionError("Visible-text export did not match source blocks")
    relationships = [r for r in d.part.rels.values() if r.reltype == RT.HYPERLINK]
    for r in relationships:
        if not str(r.target_ref).startswith(("https://", "http://")):
            raise AssertionError(f"Unexpected link target: {r.target_ref}")
    report = {
        "source": str(source), "output": str(target),
        "source_sha256": hashlib.sha256(raw.encode()).hexdigest(),
        "source_whitespace_word_count": len(raw.split()),
        "visible_whitespace_word_count": sum(len(block.split()) for block in actual),
        "visible_blocks_verified": len(actual),
        "distinct_external_links": len(relationships),
        "native_hyperlink_instances": len(d.element.xpath(".//w:hyperlink")),
        "table_count": len(d.tables),
        "table_shape": [[len(t.rows), len(t.columns)] for t in d.tables],
        "native_page_field": True,
        "native_continuous_line_numbers": {"increment": 5, "start": 1},
        "body_line_spacing": 2.0,
        "table_line_spacing": 1.5,
        "font_declared": FONT,
        "render_font_note": "Times New Roman is unavailable in the runtime; LibreOffice uses Liberation Serif as its metrically compatible substitute.",
        "content_check": "Exact visible-text equality against parsed source blocks, including all table cells and hyperlink labels.",
        "no_empirical_analysis_run": True,
    }
    report_path = target.with_name(target.stem + "_export_QA.json")
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
