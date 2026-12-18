# Author review copy • 18 December 2026

This package is for the authors. Do not upload the entire ZIP for review. Start with FD_Reading.pdf and FD_Supporting.pdf. Each appends the figures to the corresponding manuscript. The PDFs without appended figures and editable DOCX sources use separate figure files.

## Changes from fd PR 168

The primary sequence is plant identity exchange, matched plant genus contrasts, within-bee-genus size exchange and hypothetical loss. The 18 survey estimates come from eupolltrait_plant_identity_verified.json in the original exact-name European analysis. The former main figures are preserved as M4–M6 and R9. The new main figures use the existing estimates and two input tables. The 18-survey mean weighted by matched context count is a descriptive reweighting of survey means. The genus deletion results come from run 50256183211. Neither the plant comparison nor the bee reference estimates a plant-by-bee genus interaction. No new raw-data analysis was performed for this revision.

## Rebuild

Use Python 3 with numpy, pandas, matplotlib, python-docx and PyMuPDF. Install Pandoc, LibreOffice with soffice on PATH, and Liberation fonts. In a repository checkout run python prepare.py first to derive CSV files and restore supplementary PDFs. For the standalone author ZIP those inputs are included. Run python plots.py, python render.py and python pack.py in a copy of this folder, creating work and qa subdirectories first. The last script checks the page totals against the generated text and figure files. Pagination can vary by software version. Supplementary vector PDFs are retained as fixed inputs. This is a manuscript and figure rebuild, not the full original ecological analysis.

## Before submission

Reconcile the author evidence map with new numbering, review the comparisons and historical execution records in Part R, finalise author declarations and permissions, and verify anonymous access to data and code. The source links in the supporting text describe earlier attempts. The later successful trait download did not execute resource controls 064 and 065. Obtain all-author approval. No publication or submission is implied.
