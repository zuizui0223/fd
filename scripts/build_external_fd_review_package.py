#!/usr/bin/env python3
"""Build a separate anonymised author-review candidate; no new ecological fits."""
import argparse, hashlib, json, re, shutil, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree as ET
from docx import Document
from docx.shared import Inches, Pt, Mm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import cairosvg
from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/"docs"
MAIN=DOCS/"EXTERNAL_BEE_INTEGRATED_MANUSCRIPT_20261201.md"
SI=DOCS/"FD_ANONYMOUS_SUPPORTING_INFORMATION_20261201.md"
FIGS=ROOT/"results/20261201_external_bee_manuscript"
MAP={
 "EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md":"Appendices S1–S5",
 "EXTERNAL_BEE_RECIPROCAL_ALIGNMENT_IDENTITY_20261201.md":"Appendix S12",
 "EXTERNAL_EUPOLLTRAIT_BOMBUS_COMPOSITION_20261130.md":"Appendix S4",
 "EXTERNAL_EUPOLLTRAIT_BOMBUS_PLANT_IDENTITY_20261130.md":"Appendix S4",
 "EXTERNAL_ZURICH_MEASURED_PLANT_IDENTITY_20261201.md":"Appendix S6",
 "EXTERNAL_ZURICH_PROBOSCIS_ALLOMETRY_20261201.md":"Appendix S6",
 "EXTERNAL_HUMMINGBIRD_LOCAL_BILL_DISPERSION_20261201.md":"Appendix S8",
 "EXTERNAL_HUMMINGBIRD_FINITE_POOL_CAPACITY_20261201.md":"Appendices S9 and S12",
 "EXTERNAL_ZURICH_REPRODUCTION_INTAKE_20261201.md":"Appendix S7",
 "EXTERNAL_NZ_SEED_CASE_20261130.md":"Appendix S7",
 "EXTERNAL_ZURICH_EUROPEAN_PROVENANCE_20261201.md":"Appendix S6",
}
# Public external source identifiers remain. Review copies must not contain
# repository owner URLs, internal file paths, commit IDs or author placeholders.
FORBIDDEN=re.compile(r"zuizui0223|github\.com/zuizui|sandbox:/|shared_db_research|research/fd_own_db|EXTERNAL_[A-Z_]+_20\d+\.md|\.{2}/results/|\b[0-9a-f]{40}\b|PR #\d+|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}",re.I)
LINK=re.compile(r"(!?)\[([^\]\n]+)\]\(([^)\n]+)\)")
def clean_main(text):
    text=re.sub(r"^\*\*Author-review working manuscript[^\n]*\n\n","",text,flags=re.M)
    # Technical archive status is accurately retained, but identifying links
    # and preparation notes are kept outside the anonymous manuscript.
    x=text.index("## Data and code availability (working statement)")
    y=text.index("## References",x)
    text=text[:x]+("## Data and code availability\n\n"
        "The analyses use version-pinned public sources listed below. Supporting Information provides the detailed methods, support criteria, adverse results and reproducibility checks. "
        "A versioned, anonymous code and aggregate-result archive is planned; its permanent identifier and reviewer access remain pending. "
        "No new repository deposit or access approval is asserted.\n\n")+text[y:]
    text=re.sub(r"^The DOI-linked citations below use registry-supplied creators;[^\n]*\n\n","",text,flags=re.M)
    text=text.replace("Exact simulation, acceptance and bootstrap protocols are in the [European methods and results record](EXTERNAL_BEE_SIZE_MANUSCRIPT_RESULTS_20261129.md).","See Appendices S1–S5 for the simulation, acceptance and bootstrap protocols.")
    text=text.replace("[Composition protocol](EXTERNAL_EUPOLLTRAIT_BOMBUS_COMPOSITION_20261130.md) and [binary identity protocol](EXTERNAL_EUPOLLTRAIT_BOMBUS_PLANT_IDENTITY_20261130.md).","See Appendix S4.")
    text=text.replace("[Joint morphology](EXTERNAL_ZURICH_MEASURED_PLANT_IDENTITY_20261201.md) and [allometry](EXTERNAL_ZURICH_PROBOSCIS_ALLOMETRY_20261201.md).","See Appendix S6.")
    text=text.replace("[Bird local protocol](EXTERNAL_HUMMINGBIRD_LOCAL_BILL_DISPERSION_20261201.md).","See Appendix S8.")
    text=text.replace("Algorithm and derivation are in [the finite-web protocol](EXTERNAL_HUMMINGBIRD_FINITE_POOL_CAPACITY_20261201.md) and Appendix S12.","Algorithm and derivation are in Appendices S9 and S12.")
    text=text.replace("See [reproduction analysis](EXTERNAL_ZURICH_REPRODUCTION_INTAKE_20261201.md) and [NZ coverage audit](EXTERNAL_NZ_SEED_CASE_20261130.md).","See Appendix S7.")
    text=text.replace("[Provenance audit](EXTERNAL_ZURICH_EUROPEAN_PROVENANCE_20261201.md).","See Appendix S6.")
    seen=[]
    def repl(m):
        image,label,target=m.groups()
        if image:
            match=re.fullmatch(r"\.\./results/20261201_external_bee_manuscript/fig([1-5])\.svg",target)
            if not match:raise ValueError("Unexpected figure reference")
            n=int(match[1]);seen.append(n)
            return f"*Figure {n} about here.*"
        if target.startswith("https://doi.org/"):return m[0]
        if target not in MAP:raise ValueError("Unmapped manuscript link: "+target)
        return MAP[target]
    text=LINK.sub(repl,text)
    assert seen==[1,2,3,4,5]
    # Only placeholder substitution in Results; retain all results and legends.
    original=MAIN.read_text()
    a=original[original.index("## Results"):original.index("## Discussion")]
    b=text[text.index("## Results"):text.index("## Discussion")]
    a=re.sub(r"!\[[^\]\n]*\]\(\.\./results/20261201_external_bee_manuscript/fig([1-5])\.svg\)",lambda m:f"*Figure {m[1]} about here.*",a)
    assert a==b,"Scientific result text changed"
    return text
def clean_pls(text):
    return re.sub(r"\n\*Proposed plain language summary[^\n]*\n?","\n",text).strip()+"\n"
def check_text(text):
    m=FORBIDDEN.search(text)
    if m:raise ValueError("Review text has identifying/internal token")
    for x in LINK.finditer(text):
        if not x[3].startswith("https://doi.org/"):
            raise ValueError("Non-public citation link in review text")
def element(tag,attrs=None):
    e=OxmlElement(tag)
    for k,v in (attrs or {}).items():e.set(qn(k),str(v))
    return e
def format_docx(path, title, line_numbers=True):
    d=Document(path)
    cp=d.core_properties
    cp.author="";cp.last_modified_by="";cp.title=title;cp.subject="";cp.keywords="";cp.comments="";cp.category="";cp.identifier="";cp.version="";cp.revision=1
    cp.created=cp.modified=datetime(2000,1,1,tzinfo=timezone.utc)
    for name in ["Normal","Body Text","First Paragraph","Bibliography","Caption","Title","Subtitle"]+[f"Heading {i}" for i in range(1,7)]:
        if name not in d.styles:continue
        s=d.styles[name];s.font.name="Times New Roman";s.font.size=Pt(12);s.font.color.rgb=RGBColor(0,0,0)
        pf=s.paragraph_format;pf.line_spacing=2;pf.space_before=Pt(0);pf.space_after=Pt(6);pf.widow_control=True
        if name=="Title":s.font.size=Pt(16);s.font.bold=True;pf.keep_with_next=True
        if name.startswith("Heading"):s.font.bold=True;pf.space_before=Pt(10);pf.keep_with_next=True
    for sec in d.sections:
        sec.page_width=Mm(210);sec.page_height=Mm(297)
        sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Mm(25.4)
        sec.header_distance=Mm(12.7);sec.footer_distance=Mm(12.7)
        sp=sec._sectPr
        for old in sp.findall(qn("w:lnNumType")):sp.remove(old)
        if line_numbers:
            ln=element("w:lnNumType",{"w:countBy":1,"w:start":1,"w:restart":"continuous","w:distance":180})
            sp.insert_element_before(ln,"w:pgNumType","w:cols","w:formProt","w:vAlign","w:docGrid")
        p=sec.footer.paragraphs[0];p.clear();p.alignment=WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.line_spacing=1;p.paragraph_format.space_after=Pt(0)
        f=element("w:fldSimple",{"w:instr":"PAGE"});p._p.append(f)
    for t in d.tables:
        t.autofit=False
        widths=[0.25,0.35,0.40] if len(t.columns)==3 else ([0.46,0.54] if len(t.columns)==2 else [1/len(t.columns)]*len(t.columns))
        content_width=d.sections[0].page_width-d.sections[0].left_margin-d.sections[0].right_margin
        for i,frac in enumerate(widths):
            w=int(content_width*frac);t.columns[i].width=w
            for row in t.rows:
                row.cells[i].width=w
        for i,row in enumerate(t.rows):
            trpr=row._tr.get_or_add_trPr();trpr.append(element("w:cantSplit"))
            if i==0:trpr.append(element("w:tblHeader"))
            for c in row.cells:
                for p in c.paragraphs:
                    p.paragraph_format.line_spacing=1.5;p.paragraph_format.space_after=Pt(4)
                    for run in p.runs:
                        run.font.name="Times New Roman";run.font.size=Pt(10.5);run.font.color.rgb=RGBColor(0,0,0)
                        if i==0:run.bold=True
    d.save(path)
    # Remove author metadata from the generated package; retain all content.
    with zipfile.ZipFile(path) as z:
        for member in z.namelist():
            if member.endswith((".xml",".rels")):
                xml=z.read(member).decode("utf-8")
                if FORBIDDEN.search(xml):raise ValueError("Identifying token in DOCX part "+member)
                if "relationships" in member:
                    root=ET.fromstring(xml)
                    for rel in root:
                        if rel.attrib.get("TargetMode")=="External" and not rel.attrib.get("Target","").startswith("https://doi.org/"):
                            raise ValueError("Unexpected external document relationship")
        core=ET.fromstring(z.read("docProps/core.xml"))
        ns={"dc":"http://purl.org/dc/elements/1.1/","cp":"http://schemas.openxmlformats.org/package/2006/metadata/core-properties"}
        for k in ("dc:creator","cp:lastModifiedBy"):
            node=core.find(k,ns);assert node is None or not (node.text or "").strip()
    return {"paragraphs":len(d.paragraphs),"tables":len(d.tables),"continuous_line_numbers":line_numbers}
def build(out):
    out.mkdir(parents=True,exist_ok=True)
    texts={"Manuscript":clean_main(MAIN.read_text()),"Supporting_Information":SI.read_text(),
        "Plain_language_summary":clean_pls((DOCS/"FD_PLAIN_LANGUAGE_SUMMARY_20261201.md").read_text())}
    assert len(re.findall(r"^## Appendix S\d+\.",texts["Supporting_Information"],re.M))==12
    assert len(re.findall(r"^\*\*Figure [1-5]\.\*\*",texts["Manuscript"],re.M))==5
    receipts=[]
    for stem,text in texts.items():
        check_text(text)
        md=out/(stem+".md");md.write_text(text)
        dest=out/(stem+".docx")
        subprocess.run(["pandoc",str(md),"--from=markdown+tex_math_single_backslash","--to=docx","--output",str(dest)],check=True)
        audit=format_docx(dest,stem.replace("_"," "),line_numbers=stem!="Plain_language_summary")
        receipts.append({"file":dest.name,"sha256":hashlib.sha256(dest.read_bytes()).hexdigest(),"whitespace_words":len(text.split()),**audit})
    for i in range(1,6):
        src=FIGS/f"fig{i}.svg";dst=out/f"Figure_{i}.png"
        # Original SVG metadata contains the internal source manifest. Export
        # fresh raster files without metadata instead of distributing SVGs.
        temp=out/f"_temp{i}.png"
        cairosvg.svg2png(url=str(src),write_to=str(temp),scale=2.5)
        with Image.open(temp) as im:
            im.convert("RGB").save(dst,dpi=(300,300))
        temp.unlink()
        with Image.open(dst) as im:
            dims=list(im.size)
        receipts.append({"file":dst.name,"sha256":hashlib.sha256(dst.read_bytes()).hexdigest(),"pixels":dims})
    (out/"review_status.txt").write_text(
        "Author-review candidate only; not ready for submission.\n"
        "No author names or draft title page are included in this anonymous set.\n"
        "Source data identifiers are retained. No reviewer repository link or permanent archive is yet approved.\n"
        "Separate title page, human author and citation approval, actual disclosure, permissions, final page proof and upload decisions remain required.\n")
    (out/"build_receipt.json").write_text(json.dumps({"files":receipts,"results_text_preserved_except_figure_placeholders":True,"reviewer_access_approved":False,"human_author_approval":False,"scope":"Local build checks, not a guarantee of double-anonymity, final layout or journal compliance."},indent=2)+"\n")
    print("FD_ANONYMOUS_PACKAGE_BUILD",json.dumps(receipts),flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True)
    build(p.parse_args().out)
