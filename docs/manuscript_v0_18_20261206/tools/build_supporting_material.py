#!/usr/bin/env python3
"""Assemble supporting text from stored aggregates and the prior manuscript.

This script never imports or executes an empirical analysis.
"""
from pathlib import Path
import difflib
import hashlib
import json
import re
import shutil
from urllib.parse import urljoin

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'source_fd'
PREFIX = SOURCE / 'results/20261203_regional_lineage_shock'
PIN = 'a0748e666fa0f554491307b54b5eee85b03e5abf'
DOC = 'docs/FD_ADAPTIVE_GAIN_GEOGRAPHIC_COMPLEMENTARITY_DRAFT_20261204.md'
WEIGHTS = ['equal_anchor', 'inverse_anchor_recurrence']

def table(headers, rows):
    return '\n'.join(['| ' + ' | '.join(headers) + ' |', '| ' + ' | '.join(['---']*len(headers)) + ' |'] + ['| ' + ' | '.join(str(x) for x in row) + ' |' for row in rows])

def pp(x):
    return f'{100*x:+.4f}'

def rng(x):
    return f'{100*x[0]:+.4f} to {100*x[1]:+.4f}'

def panels(d):
    for scope in ['validation','strict']:
        for matching in ['False','True']:
            for weight in WEIGHTS:
                yield scope, matching, weight, d['result']['panels'][scope][matching][weight]

def absolute_links(text):
    base = f'https://github.com/zuizui0223/fd/blob/{PIN}/docs/'
    def convert(m):
        label, dest = m.groups()
        return f'[{label}]({urljoin(base, dest)})' if not re.match(r'https?://|#',dest) else m.group(0)
    return re.sub(r'\[([^\]]+)\]\(([^)]+)\)',convert,text)

def main():
    d125=json.loads((PREFIX/'resource_niche_portfolio_transfer_verified_job_log.json').read_text())
    d126=json.loads((PREFIX/'resource_niche_geographic_coverage_verified_job_log.json').read_text())
    d127=json.loads((PREFIX/'resource_niche_remote_link_transfer_verified_job_log.json').read_text())
    text=['# Supporting information for FD × Adaptive-gain v0.18',
          '6 December 2026. Complete saved aggregate results and inherited evidence boundaries. Values are extracted from the successful receipts; no model, resampling procedure, network reconstruction or workflow is executed by this document builder.',
          '## S1. Reading the sensitivity tables',
          'V = validation scope; S = strict exclusion of discovery-linked provenance components. E = equal-anchor weighting; I = inverse-anchor-recurrence weighting normalized within a focal web. All displayed differences are joint niche minus morphology, in percentage points (pp), unless stated otherwise. The source CSV preserves unrounded values and all three contrasts. Positive means higher recorded coverage for joint selection.',
          'In PR125 and PR127, matching fixes the number of candidates sharing the anchor family (0, 1 or 2). In PR126, matching instead fixes each candidate’s donor record count jointly with local degree. Eight configurations in a PR are sensitivities of overlapping records, not independent replications. Deletion ranges are fixed-comparison sensitivities, not confidence intervals. Resource fractions count covered plant identities, not numbers of distinct bee–plant edges or visits.',
          'The local resource denominator is F, the anchor’s complete recorded focal plant set. In PR127, donor resource denominator U is the subset of F also recorded in the eligible donor web. Candidate-any recording has a donor-comparison denominator. These endpoints do not isolate the causal effect of scale.']
    rows=[]
    for s,m,w,p in panels(d125):
        v=p['means']; rows.append([s, 'on' if m=='True' else 'off', 'E' if w==WEIGHTS[0] else 'I',p['support']['webs'],*[f"{v[k]['coverage']*100:.4f}" for k in ['uniform','morphology','individual_niche','joint_niche']],pp(p['contrasts']['joint_minus_morphology']),rng(p['deletion_ranges']['joint_minus_morphology'])])
    text += ['## Table S1. PR125: all eight local coverage configurations',table(['Scope','Family count match','Weight','Webs','Uniform %','Morphology %','Individual %','Joint %','Difference pp','Provenance deletion pp'],rows),
             'The primary local superiority prediction is unsupported. All eight joint-minus-morphology point estimates and deletion ranges are negative. Individual-minus-morphology changes sign with weighting; the complete contrasts and their ranges remain in the long-form CSV. Figure S1 displays all three saved contrasts.']
    rows=[]
    for s,m,w,p in panels(d126):
        c=p['contrasts']['joint_minus_morphology'];rows.append([s,'on' if m=='True' else 'off','E' if w==WEIGHTS[0] else 'I',p['support']['webs'],pp(c['local_union']),pp(c['geo_any_candidate']),pp(c['geo_masked_coverage']),rng(p['component_deletion_ranges']['joint_minus_morphology']['geo_masked_coverage']),rng(p['block_deletion_ranges']['joint_minus_morphology']['geo_masked_coverage'])])
    text += ['## Table S2. PR126: all eight geographic-mask configurations',table(['Scope','Geographic margin match','Weight','Webs','Local pp','Candidate any pp','Resource mask pp','Provenance deletion pp','Block deletion pp'],rows),
             'The unmatched equal-anchor primary mask contrast has both deletion ranges crossing zero. Every masked point estimate is negative, but not every deletion range is negative. The four exact-margin-matched configurations retain negative ranges. Figure S2 preserves this distinction.']
    rows=[]
    supports=[]
    for s,m,w,p in panels(d127):
        c=p['contrasts']['joint_minus_morphology'];sup=p['support'];rows.append([s,'on' if m=='True' else 'off','E' if w==WEIGHTS[0] else 'I',pp(c['focal_union']),pp(c['remote_links']),pp(c['new_links']),pp(c['remote_mask']),pp(c['mask_only']),rng(p['focal_component_deletion_ranges']['joint_minus_morphology']['remote_links']),rng(p['focal_block_deletion_ranges']['joint_minus_morphology']['remote_links'])])
        if w==WEIGHTS[0]:supports.append([s,'on' if m=='True' else 'off',sup['focal_webs'],sup['donor_webs'],sup['anchor_species'],sup['anchor_genera'],sup['focal_groups'],sup['donor_groups'],sup['focal_blocks'],sup['donor_blocks'],sup['web_anchor_units'],sup['anchor_donor_group_units']])
    text += ['## Table S3. PR127: all eight remote-link configurations',table(['Scope','Family count match','Weight','Focal F pp','Donor links U pp','Absent from mask pp','Mask pp','Mask-only pp','Focal provenance deletion pp','Focal block deletion pp'],rows),
             'All eight local point estimates and both deletion ranges are negative. All eight recorded-donor and absent-from-mask estimates and both deletion ranges are positive. These sensitivity ranges are not p-values or confidence intervals. Figure 4 displays all eight configurations. The primary block upper bound rounds to +6.5617 pp in the archived JSON; the earlier narrative recorded +6.5618. All figures and tables in this revision use the JSON.',
             '### Table S3b. Support for the remote configurations',table(['Scope','Family count match','Focal webs','Donor webs','Anchors','Genera','Focal groups','Donor groups','Focal blocks','Donor blocks','Web-anchor units','Anchor-donor-group units'],supports),
             'Support counts are shared by E and I within each scope/matching pair. Repeated anchors, portfolios and donor groups are not independent observational replicates. The primary eligibility flow reports 7,169 candidate anchor rows, of which 5,681 lacked eligible donor opportunities. The final supported comparisons include 1,473 web-anchor units after additional profile/stratum conditions. Do not present those 1,473 as all candidate anchor rows with donors.']
    acct=[]
    for a in d127['derived_availability_accounting']:
        acct.append([a['label'],'on' if a['mt']=='True' else 'off','E' if a['w']==WEIGHTS[0] else 'I',f"{100*a['conditional_morph']:.4f}",f"{100*a['conditional_joint']:.4f}",pp(a['availability_term']),pp(a['conditional_term'])])
    text += ['## S2. Set accounting and pooled record-occurrence accounting',
             'The unrounded identity is R = M + N − M_only. For the primary between-rule contrast, +6.0364 ≈ +3.4840 +4.3558 −1.8035 pp; each printed term is rounded independently. Therefore the +4.36-point absent-from-projection term is included in the +6.04-point total, and the additional donor-record contrast over the projection is +2.5523 pp.',
             'The following is the already archived pooled factorization R = A(R/A), with the symmetric contrast decomposition. A denotes at least one candidate record anywhere in a donor network, not ecological availability measured independently of observation. R/A is a ratio of pooled summaries, not an equal-roster causal or conditional experiment. The terms must not be described as causal mediation.',
             table(['Scope','Family count match','Weight','Morphology pooled R/A %','Joint pooled R/A %','Candidate-record term pp','Conditional-coverage term pp'],acct),
             '## S3. File-level evidence ledger',
             'The exact receipts, source SHA-256 values, Git blob identities, run/job IDs and execution heads are recorded in figures/source_manifest.json. The full 2,080-row plotting export includes 736 selection-rule means, 456 contrasts and 888 deletion-range records across 24 configurations. Trait-distance metrics retain their original RMS units; they are not converted to percentage points.',
             table(['Evidence','Saved successful run','Receipt head','Role'],[
                 ['PR125','47605178035','c54e285604e022e61d92d5c17657b5fb4d3e3ef2','Local resource evaluation'],
                 ['PR126','47605578158','da9e89c25b61ac7231e334a5343eed965af017ef','Geographic masking'],
                 ['PR127','47606118016',PIN,'Recorded donor links'],
                 ['AG exact plant covariance','47201351703','f6442b1aefca3c18f9966f5565ccb92d82fdb371','Regional native-plant context']]),
             'PR127 execution head e49dc3e08e869610ac06189e291c75bb7930a5c1 differs from its later receipt/documentation head. Text source bytes were verified against Git blobs. Artifact ZIP hashes are job-reported only; no independent ZIP-byte validation is asserted.']
    old=(SOURCE/DOC).read_text()
    methods=old.split('## Materials and methods\n',1)[1].split('## Results\n',1)[0]
    results=old.split('## Results\n',1)[1].split('## Discussion\n',1)[0]
    # These are retained historical endpoints, not reused as new replications.
    results=results.replace('No changes to the primary geographic figures.','').replace('See Fig. 4 and','See Figure S4 and').replace('See Figure 4 and','See Figure S4 and').replace('(Fig. 3C)','(Figure S3C)')
    text += ['## S4. Detailed inherited methods',
             'The following methods are carried from v0.16 and describe the separate geographic, repeated-window and common-web endpoints. Their numerical estimates were not rerun for v0.18. New resource-portfolio methods are in the main manuscript; the archived protocols are included in the source snapshot.',absolute_links(methods),
             '## S5. Detailed inherited results, including unsupported tests',
             'The following outcomes are preserved from v0.16. Positive, negative, sensitivity-dependent and unestimated results remain distinct. Earlier claims about lack of transfer refer to their own geography or repeated-window endpoints, not to the new PR127 donor-link comparison.',absolute_links(results)]
    cases=old.split('### Measured visitor case: temporal transfer not estimable\n',1)[1].split('## Reciprocal integration status',1)[0]
    text += ['## S6. Retained temporal and measured-source diagnostics',
             'These source-specific diagnostics are separate from the resource-portfolio estimand. Their support failures or adverse results are retained; none is counted as a successful functional-compensation validation.',
             '### Measured visitor case: temporal transfer not estimable',absolute_links(cases),
             '## S7. Figure allocation and original-to-revised crosswalk',
             table(['Prior figure','Revised placement','Reason'],[
                 ['Original Fig1, synthetic geographic candidate example','Historical source snapshot; new main Fig1 replaces its role','The new selector compares two resource repertoires and requires F/U denominators'],
                 ['Original Fig2, regional coverage','Main Fig2 retains fixed-pair result; one-candidate results retained in S5','Separate regional context from niche-selection evaluation'],
                 ['Original Fig3, specificity and support failures','Figure S3','Preserve adverse diagnostic and unestimated masking endpoints'],
                 ['Original Fig4, conditional-record references','Figure S4','Retain the boundary between a recorded association and compensation'],
                 ['PR125 receipt','Main Fig3A and Figure S1','Four means and all eight configurations'],
                 ['PR126 receipt','Main Fig3B,C and Figure S2','Candidate recording differs from projected resource coverage'],
                 ['PR127 receipt','Main Fig3D and Figure4','Conditional ranking contrast, all eight configurations and exact set accounting']]),
             'The earlier SVGs used for Figures S3 and S4 retain every numeric value; only the displayed figure number is changed. See FD_AG_figure_captions.md for complete captions. The complete v0.16 manuscript remains in the source snapshot for exact provenance.']
    addendum = ROOT/'FD_AG_post127_evidence.md'
    if addendum.exists():
        text.append(addendum.read_text())
    (ROOT/'FD_AG_supporting_information_v0_18.md').write_text('\n\n'.join(text)+'\n')
    # A reviewable patch against the precise manuscript file originally read.
    new=(ROOT/'FD_AG_manuscript_v0_18.md').read_text()
    patch=''.join(difflib.unified_diff(old.splitlines(True),new.splitlines(True),fromfile='a/'+DOC,tofile='b/'+DOC))
    (ROOT/'FD_AG_v0_16_to_v0_18.patch').write_text(patch)
    print(json.dumps({'supporting_words':len(('\n'.join(text)).split()),'tables':sum(bool(re.match(r'^\|\s*:?-+', line)) for block in text for line in block.splitlines()),'manuscript_patch_bytes':len(patch.encode()),'no_analysis_executed':True}))

if __name__=='__main__':
    main()
