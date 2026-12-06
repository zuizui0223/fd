#!/usr/bin/env python3
"""Render manuscript context figures from archived aggregates; no analysis replay."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'figures'
SOURCE = ROOT / 'data' / 'geographic_context_source.json'
OUT.mkdir(parents=True, exist_ok=True)
INK = '#172C3D'
MUTED = '#607487'
BLUE = '#286A8F'
TEAL = '#147D92'
AMBER = '#C47A35'
GRID = '#D9E2E8'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10,
    'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': MUTED,
    'ytick.color': INK, 'axes.edgecolor': GRID, 'axes.spines.top': False,
    'axes.spines.right': False, 'axes.spines.left': False,
    'svg.fonttype': 'none', 'pdf.fonttype': 42,
    'savefig.facecolor': 'white', 'figure.facecolor': 'white',
})

def save(fig, stem):
    for ext in ('svg', 'pdf', 'png'):
        fig.savefig(OUT / f'{stem}.{ext}', dpi=220 if ext == 'png' else 300,
                    facecolor='white', bbox_inches=None)
    plt.close(fig)

def box(ax, x, y, w, h, color='#F4F7F9', edge=GRID, radius=.012, lw=1):
    p = FancyBboxPatch((x, y), w, h,
        boxstyle=f'round,pad=0.004,rounding_size={radius}',
        fc=color, ec=edge, lw=lw, transform=ax.transAxes)
    ax.add_patch(p)
    return p

def txt(ax, x, y, s, size=10, weight='normal', color=INK, ha='left', va='top', **kwargs):
    return ax.text(x, y, s, transform=ax.transAxes, fontsize=size,
                   fontweight=weight, color=color, ha=ha, va=va,
                   linespacing=1.35, **kwargs)

def arrow(ax, start, end, color=MUTED):
    ax.add_patch(FancyArrowPatch(start, end, transform=ax.transAxes,
        arrowstyle='-|>', mutation_scale=13, lw=1.2, color=color))

def fig1():
    fig = plt.figure(figsize=(11.2, 8.4))
    ax = fig.add_axes((0, 0, 1, 1)); ax.axis('off')
    txt(ax, .045, .968, 'Equal-size portfolios, distinct recorded-resource endpoints', 18, 'bold')
    txt(ax, .045, .924, 'Conceptual design of the source-excluded donor-link comparison', 10.5, color=MUTED)

    box(ax, .04, .594, .92, .285)
    txt(ax, .055, .858, 'A', 15, 'bold')
    txt(ax, .084, .855, 'Selection before donor-link scoring', 12, 'bold')
    txt(ax, .065, .812,
        'Resource-repertoire training excludes the entire focal and donor provenance groups.', 10.1)

    box(ax, .063, .664, .218, .112, color='white')
    txt(ax, .076, .755, 'Eligible candidate pool', 10.2, 'bold')
    txt(ax, .076, .725, 'Focal bee roster + training profiles\nExact local-degree strata', 9.1, color=MUTED)
    arrow(ax, (.29, .719), (.322, .719))
    starts = [.335, .488, .641, .794]
    cards = [
        ('Uniform', 'All eligible\ntwo-bee portfolios', '#F1F4F6'),
        ('Morphology', 'ITD + hair\nphenotype', '#EDF3F8'),
        ('Individual niche', 'Mean resource\nsimilarity', '#ECF6F5'),
        ('Joint niche', 'Union of resource\nrepertoires', '#FCF3E9'),
    ]
    for x, (title, desc, fc) in zip(starts, cards):
        box(ax, x, .664, .139, .112, color=fc)
        txt(ax, x+.0695, .754, title, 9.7, 'bold', ha='center')
        txt(ax, x+.0695, .723, desc, 8.9, color=MUTED, ha='center')
    txt(ax, .065, .633,
        'Each portfolio contains two distinct bees. Tied optima are averaged; portfolios are fixed within donor groups.',
        9.2)
    txt(ax, .065, .608,
        'Sensitivity: match the number of candidates in the same family as the anchor (0, 1 or 2).',
        8.8, color=MUTED)
    arrow(ax, (.26, .587), (.26, .551), BLUE)
    arrow(ax, (.74, .587), (.74, .551), TEAL)

    box(ax, .04, .230, .44, .313, color='#F2F7FB', edge='#B7CFDD')
    box(ax, .52, .230, .44, .313, color='#EFF8F7', edge='#ACD4D2')
    txt(ax, .055, .523, 'B', 15, 'bold', BLUE)
    txt(ax, .085, .521, 'Local resource overlap', 12, 'bold', BLUE)
    txt(ax, .065, .475,
        'F = resource identities recorded for the anchor\nin its focal web', 10)
    txt(ax, .26, .403,
        r'$C_F = \frac{|F\,\cap\,(L_1\,\cup\,L_2)|}{|F|}$',
        20, ha='center', color=BLUE)
    txt(ax, .065, .335, r'$L_1, L_2$: recorded local candidate links', 10, color=MUTED)
    txt(ax, .065, .291, 'Primary support: 464 focal webs; 93 anchor species', 9.4)
    txt(ax, .065, .261, 'Question: how much of the focal resource set is shared?', 9.1, color=MUTED)

    txt(ax, .535, .523, 'C', 15, 'bold', TEAL)
    txt(ax, .565, .521, 'Recorded links in donor webs', 12, 'bold', TEAL)
    txt(ax, .545, .475,
        'U = F ∩ resource identities recorded by any\nadmitted bee in the donor web', 10)
    txt(ax, .74, .403,
        r'$C_U = \frac{|U\,\cap\,(D_1\,\cup\,D_2)|}{|U|}$',
        20, ha='center', color=TEAL)
    txt(ax, .545, .335, r'$D_1, D_2$: recorded donor candidate links', 10, color=MUTED)
    txt(ax, .545, .291, 'Primary support: 448 donor webs; 14 provenance groups', 9.4)
    txt(ax, .545, .261, 'Distinct provenance; nonadjacent blocks; anchor unrecorded', 8.8, color=MUTED)

    box(ax, .04, .045, .92, .140, color='#FAFBFC')
    txt(ax, .055, .168, 'D', 15, 'bold')
    txt(ax, .085, .167, 'Scope of inference', 11.5, 'bold')
    txt(ax, .065, .132,
        'Compare selection-rule rankings within each endpoint. F and U have different denominators.', 10.2, 'bold')
    txt(ax, .065, .097,
        'Donor eligibility requires at least two shared resource identities. Recorded nonoccurrence is not confirmed absence.\n'
        'No removal treatment, temporal gain, pollen delivery or compensatory function is measured.', 9.5, color=MUTED)
    save(fig, 'fig1_design')

def fig2():
    d = json.loads(SOURCE.read_text())
    p = d['portfolios']
    for row in p:
        assert abs(row['gain'] - row['marginal'] - row['covariance']) < 1e-12
        assert abs(row['gain'] - (row['mixed']-row['same'])) < 1e-12
    fig = plt.figure(figsize=(11.2, 7.0))
    fig.text(.055, .952, 'Geographic complementarity of morphology-close candidates', fontsize=18, weight='bold', color=INK)
    fig.text(.055, .910, 'Fixed two-candidate genus allocations in distinct bee and native-plant source frames', fontsize=10.5, color=MUTED)

    left = fig.add_axes((.235, .24, .30, .56))
    right = fig.add_axes((.65, .24, .29, .56))
    for ax in (left, right):
        ax.set_ylim(-.55, 3.25)
        ax.set_yticks([])
        ax.grid(axis='x', color=GRID, lw=.7, zorder=0)
        ax.tick_params(axis='both', length=0, labelsize=9)
        ax.spines['bottom'].set_color(GRID)
    left.set_xlim(0, 80);left.set_xticks([0,20,40,60,80])
    left.set_xlabel('Donors with ≥1 candidate recorded (%)', labelpad=10, fontsize=10)
    right.set_xlim(0, 10); right.set_xticks([0,2,4,6,8,10])
    right.set_xlabel('Mixed − congeneric coverage (pp)', labelpad=10, fontsize=10)

    fig.text(.055, .848, 'A', fontsize=14, weight='bold', color=INK)
    fig.text(.086, .848, 'Observed geographic coverage', fontsize=11.5, weight='bold', color=INK)
    fig.text(.60, .848, 'B', fontsize=14, weight='bold', color=INK)
    fig.text(.631, .848, 'Exact contribution accounting', fontsize=11.5, weight='bold', color=INK)

    SAME = '#8295A4'; MIXED = TEAL; MARG = '#91B8C6'; COV = AMBER
    for row, y in zip(p, [2.40, .43]):
        vals = [row['same']*100, row['mixed']*100]
        yy = [y+.22,y-.22]
        left.barh(yy, vals, height=.30, color=[SAME,MIXED], zorder=3)
        for v, by in zip(vals, yy):
            left.text(v+1.2, by, f'{v:.2f}', va='center', fontsize=10, color=INK)
        right.barh(y, row['marginal']*100, height=.40, color=MARG, zorder=3)
        right.barh(y, row['covariance']*100, left=row['marginal']*100, height=.40, color=COV, zorder=3)
        right.text(row['marginal']*50, y, f"{row['marginal']*100:.2f}", ha='center', va='center', fontsize=10, color=INK, weight='bold')
        right.text(row['marginal']*100+row['covariance']*50, y, f"{row['covariance']*100:.2f}", ha='center', va='center', fontsize=10, color='white', weight='bold')
        right.text(row['gain']*100+.18, y, f"+{row['gain']*100:.2f}", va='center', fontsize=10.5, weight='bold')
        lo,hi = [100*x for x in row['covrange']]
        right.text(0, y-.46,
            f"Positive covariance contrast: {row['covpositive']}/{row['focals']} focal units\n"
            f'Covariance deletion range: {lo:.2f}–{hi:.2f} pp',
            va='top', fontsize=9.1, color=MUTED, linespacing=1.4)
        fy=left.transData.transform((0,y))
        fxy=fig.transFigure.inverted().transform(fy)
        name = 'European bees' if row['name']=='Bees' else 'Native plants'
        unit='500-km blocks' if row['name']=='Bees' else 'native regions'
        fig.text(.055, fxy[1]+.065, name, fontsize=12, weight='bold', color=INK, va='top')
        fig.text(.055, fxy[1]+.018, f"{row['focals']} {unit}\n{row['targets']} focal-target rows", fontsize=9.4, color=MUTED, linespacing=1.45, va='top')
        if row['name']=='Bees':
            fig.text(.055, fxy[1]-.076, 'European bee grid\n+ EuPollTrait', fontsize=9.2, color=MUTED, va='top', linespacing=1.4)
        else:
            fig.text(.055, fxy[1]-.076, 'WCVP native ranges\n+ NHM tube traits', fontsize=9.2, color=MUTED, va='top', linespacing=1.4)

    fig.legend(handles=[Patch(fc=SAME,label='Two congeners'),Patch(fc=MIXED,label='Congener + other genus')],
        loc='upper left', bbox_to_anchor=(.21,.815), frameon=False, ncol=2, fontsize=8.9, handlelength=1.5, columnspacing=1.2)
    fig.legend(handles=[Patch(fc=MARG,label='Pair-product term'),Patch(fc=COV,label='Pair-covariance term')],
        loc='upper left', bbox_to_anchor=(.61,.815), frameon=False, ncol=2, fontsize=8.9, handlelength=1.5, columnspacing=1.2)
    fig.text(.055, .133,
        r'$C_{ij}=1-q_iq_j-\mathrm{Cov}(X_i,X_j)$'+'     '+r'$X_i=1$'+' when candidate i is unrecorded in a donor.',
        fontsize=10.5, color=INK, va='top')
    fig.text(.055, .085,
        'Coverage and decomposition are descriptive. Deletion ranges assess focal-unit sensitivity; they are not confidence intervals.\n'
        'Geographic units and trait proxies differ between frames. No pooled cross-taxon test or measured functional compensation.',
        fontsize=9.4, color=MUTED, linespacing=1.5, va='top')
    save(fig, 'fig2_regional_context')

if __name__ == '__main__':
    fig1(); fig2()
    print('Rendered fig1_design and fig2_regional_context from design definitions and archived aggregate JSON.')
