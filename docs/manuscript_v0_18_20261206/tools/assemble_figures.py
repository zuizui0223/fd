#!/usr/bin/env python3
"""Renumber retained SVGs and combine final vector figure pages only."""
from pathlib import Path
import hashlib
import json
import re
import fitz
from pypdf import PdfReader, PdfWriter

ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures'
OLD=ROOT/'source_fd/results/20261203_regional_lineage_shock/integrated_figures'

def main():
    records=[]
    for num,src,dest in [(3,'fig3_diagnostics','figS3_inherited_diagnostics'),(4,'fig4_host_covariance','figS4_conditional_records')]:
        p=OLD/(src+'.svg'); original=p.read_text()
        new=original.replace(f'>{num}  |  ',f'>S{num}  |  ',1)
        assert new!=original
        assert new.replace(f'>S{num}  |  ',f'>{num}  |  ',1)==original
        output=FIG/(dest+'.svg');output.write_text(new)
        svg=fitz.open(stream=new.encode(),filetype='svg')
        raw=svg.convert_to_pdf();pdf=fitz.open(stream=raw,filetype='pdf')
        pdf.set_metadata({'title':f'Figure S{num}: inherited diagnostic evidence','subject':'Retained aggregate figure; only figure number changed'})
        pdf.save(FIG/(dest+'.pdf'),garbage=4,deflate=True)
        pix=pdf[0].get_pixmap(matrix=fitz.Matrix(1.6,1.6),alpha=False)
        pix.save(FIG/(dest+'.png'))
        records.append({'original':str(p.relative_to(ROOT)),'output':str(output.relative_to(ROOT)),'change':'figure number only','original_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'numerical_content_unchanged':True})
    for file,stems,titles in [
        ('FD_AG_main_figures_v0_18.pdf',['fig1_design','fig2_regional_context','fig3_context_comparison','fig4_remote_sensitivity'],['Figure 1: Design and denominators','Figure 2: Regional context','Figure 3: Local and remote comparisons','Figure 4: All eight remote configurations']),
        ('FD_AG_supplementary_figures_v0_18.pdf',['figS1_local_sensitivity','figS2_geographic_sensitivity','figS3_inherited_diagnostics','figS4_conditional_records'],['Figure S1: Local sensitivities','Figure S2: Geographic sensitivities','Figure S3: Inherited diagnostics','Figure S4: Conditional record reference'])]:
        writer=PdfWriter()
        for stem,title in zip(stems,titles):
            before=len(writer.pages)
            reader=PdfReader(FIG/(stem+'.pdf'))
            assert len(reader.pages)==1
            writer.append(reader,outline_item=title)
            assert len(writer.pages)==before+1
        writer.add_metadata({'/Title':file.removesuffix('.pdf').replace('_',' '),'/Subject':'Vector figures from archived successful analyses; no analysis rerun'})
        with (ROOT/file).open('wb') as f:writer.write(f)
    context=(ROOT/'context_figure_captions.md').read_text().split('## Rendering and validation')[0]
    resource=(FIG/'figure_captions.md').read_text().split('## Data and reproducibility')[0]
    oldread=(OLD/'README.md').read_text()
    old3=oldread.split('**Figure 3.**',1)[1].split('**Figure 4.**',1)[0].strip()
    old4=oldread.split('**Figure 4.**',1)[1].strip()
    old4=old4.replace('`figure_data.json` host values are additionally checked against both archived successful job receipts on each deterministic SVG rebuild. ', '')
    old4=old4.replace("This panel's values are verified against the new archived aggregate receipt on each rebuild.", 'The values are retained from the pinned prior integrated figure, without rerunning its reference analysis.')
    caption='# Figure captions for the integrated manuscript, v0.18\n\n6 December 2026. All numerical figures use saved aggregate outputs.\n\n'+context.split('\n',1)[1].strip()+'\n\n'+resource.split('\n',1)[1].strip()
    caption+='\n\n## Figure S3. Retained geographic diagnostic contrasts and support limits\n\n'+old3+'\n\nThis is the numerical content of the previous Figure 3, retained with its label changed to S3. No estimator or numerical value is changed. The source is the exact pinned prior integrated figure package.\n\n## Figure S4. Retained local complementarity and conditional-record accounting\n\n'+old4+'\n\nThis is the numerical content of the previous Figure 4, retained with its label changed to S4. No estimator or numerical value is changed. These diagnostics concern a different response and cohort from the donor-link portfolios.\n\n## Source and interpretation notes\n\nThe three PR125–127 receipts and complete long-form table are included in the package. Statistical deletion ranges are sensitivities, not confidence intervals. Displayed terms are rounded independently; exact identities refer to unrounded stored values. All percentages involving resource links refer to fractions of plant identities covered, not counts of visits or distinct bee–plant edges.\n'
    caption += '\nThe primary figure panels retain the PR125–127 observation frames. The distinct all-bee fixed-marginal diagnostic, measured-resource cases, unestimated follow-up tests and local morphology comparison are reported separately in supporting Tables S4–S10; their different endpoints and units are not pooled into these figures. Table S10A–C, in Supporting Information S14, preserves the archived bee and hummingbird local distances, the bee genus expectation and descriptive residual, and the unestimated bird-genus quantities. No additional figure or change to the eight existing figures is required for that comparison.\n'
    (ROOT/'FD_AG_figure_captions.md').write_text(caption)
    (ROOT/'audit/figure_assembly.json').write_text(json.dumps({'retained_figures':records,'main_pages':4,'supplementary_pages':4,'vector_pages':True},indent=2)+'\n')
    print('Combined four main and four supplementary vector pages; assembled complete captions.')

if __name__=='__main__':main()
