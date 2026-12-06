#!/usr/bin/env python3
"""Render manuscript figures from archived aggregates only.

No source acquisition, fitting, resampling, scoring, or workflow execution.
Run with the installed primary Python; --source-root points to the local
source_fd checkout/snapshot and --out controls the export directory.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.collections import LineCollection
from matplotlib.text import Text
import numpy as np

BASE = Path(__file__).resolve().parents[1]
REPO = 'zuizui0223/fd'
PIN = 'a0748e666fa0f554491307b54b5eee85b03e5abf'
PREFIX = 'results/20261203_regional_lineage_shock/'
SOURCE = {
    125: ('portfolio_transfer', '9998c7447f8cc1adcc8b01b3247811a6d9394416'),
    126: ('geographic_coverage', 'f5cdf8b1431a7a038224488e18a402a177269f70'),
    127: ('remote_link_transfer', '0ccec16a089bfa781f9a0ecef722a9a47239cf17'),
}
RULES = ['uniform', 'morphology', 'individual_niche', 'joint_niche']
RULE_LABELS = {'uniform': 'Uniform', 'morphology': 'Morphology',
               'individual_niche': 'Individual niche', 'joint_niche': 'Joint niche'}
COLORS = {'uniform': '#87919A', 'morphology': '#236B8E',
          'individual_niche': '#318A7B', 'joint_niche': '#BE623C'}
MARKERS = {'uniform': 'D', 'morphology': 'o', 'individual_niche': '^', 'joint_niche': 's'}
INK = '#253544'
MUTED = '#627280'
GRID = '#E2E8EC'
LOCAL = '#236B8E'
REMOTE = '#BE623C'
NEW = '#318A7B'
CONTRASTS = ['individual_minus_morphology', 'joint_minus_morphology', 'joint_minus_individual']
WEIGHTS = ['equal_anchor', 'inverse_anchor_recurrence']

plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10.5,
    'axes.titlesize': 12, 'axes.labelsize': 10.5,
    'axes.titleweight': 'bold', 'axes.titlecolor': INK,
    'text.color': INK, 'axes.labelcolor': INK, 'xtick.color': MUTED,
    'ytick.color': INK, 'axes.edgecolor': '#9BA8B3',
    'axes.spines.top': False, 'axes.spines.right': False,
    'axes.spines.left': False, 'axes.linewidth': .65,
    'xtick.major.size': 3, 'ytick.major.size': 0,
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'svg.fonttype': 'none', 'svg.hashsalt': 'fd-resource-niche-20261206',
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white',
})


def panel_list(d):
    """Explicit iteration excludes the flow metadata entry."""
    for scope in ('validation', 'strict'):
        for match in ('False', 'True'):
            for weight in WEIGHTS:
                yield scope, match, weight, d['result']['panels'][scope][match][weight]


def range_keys(pr):
    return {125: [('component', 'deletion_ranges')],
            126: [('component', 'component_deletion_ranges'), ('block', 'block_deletion_ranges')],
            127: [('focal_component', 'focal_component_deletion_ranges'),
                  ('focal_block', 'focal_block_deletion_ranges')]}[pr]


def metric_items(pr, v):
    return [('coverage', v)] if pr == 125 else list(v.items())


def panel_id(scope, match, weight):
    return f'{scope}__match_{match.lower()}__{weight}'


def source_hash(raw):
    return hashlib.sha1(b'blob ' + str(len(raw)).encode() + b'\0' + raw).hexdigest()


def read_sources(root):
    data, manifest = {}, []
    for pr, (name, blob) in SOURCE.items():
        rel = PREFIX + f'resource_niche_{name}_verified_job_log.json'
        path = root / rel
        raw = path.read_bytes()
        exact = source_hash(raw) == blob
        # A connector copy may append one newline; recognize without silently
        # accepting any other byte changes. Root's current snapshots are exact.
        one_newline = not exact and raw.endswith(b'\n') and source_hash(raw[:-1]) == blob
        if not (exact or one_newline):
            raise ValueError(f'Git blob mismatch: {path}')
        d = json.loads(raw)
        data[pr] = d
        manifest.append({
            'pr': pr, 'local_source': str(path), 'repository_path': rel,
            'repository': REPO, 'snapshot_commit': PIN,
            'source_url': f'https://github.com/{REPO}/blob/{PIN}/{rel}',
            'original_git_blob': blob, 'local_git_blob': source_hash(raw),
            'local_sha256': hashlib.sha256(raw).hexdigest(), 'local_bytes': len(raw),
            'exact_git_bytes': exact, 'only_one_added_newline': one_newline,
            'run': d['run'], 'job': d['job'], 'analysis_head': d['head'],
            'reported_artifact_sha256': d['artifact_digest_reported'],
            'artifact_zip_downloaded_or_revalidated': False,
        })
    return data, manifest


def load_primary(data, pr):
    return data[pr]['result']['panels']['validation']['False']['equal_anchor']


def style_axis(ax, zero=False):
    ax.set_axisbelow(True)
    ax.grid(axis='x', color=GRID, linewidth=.6)
    if zero:
        ax.axvline(0, color='#647581', lw=.9, zorder=1)
    ax.tick_params(axis='y', pad=8)


def title(ax, letter, text):
    ax.set_title(text, loc='left', pad=17)
    ax.text(-.075, 1.08, letter, transform=ax.transAxes,
            fontsize=14, fontweight='bold', va='bottom', ha='right')


def export(fig, out, name):
    # Validate presentation only: no aggregate or statistical recomputation.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    width, height = fig.canvas.get_width_height()
    outside_ticks = set()
    for ax in fig.axes:
        for axis, limits in ((ax.xaxis, ax.get_xlim()), (ax.yaxis, ax.get_ylim())):
            lo, hi = sorted(limits)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if tick.get_loc() < lo or tick.get_loc() > hi:
                    outside_ticks.update((tick.label1, tick.label2))
    for artist in fig.findobj(match=Text):
        if artist in outside_ticks or not artist.get_visible() or not artist.get_text().strip():
            continue
        box = artist.get_window_extent(renderer)
        if box.x0 < -1 or box.x1 > width+1 or box.y0 < -1 or box.y1 > height+1:
            raise ValueError(f'Text outside {name} canvas: {artist.get_text()!r}; {box.bounds}')
    for ax in fig.axes:
        lo, hi = ax.get_xlim()
        for coll in ax.collections:
            if isinstance(coll, LineCollection):
                for segment in coll.get_segments():
                    if len(segment) and (segment[:, 0].min() < lo-1e-10 or segment[:, 0].max() > hi+1e-10):
                        raise ValueError(f'Clipped line or deletion range in {name}')
    for ext in ('pdf', 'svg', 'png'):
        kwargs = {'dpi': 300} if ext == 'png' else {}
        if ext == 'pdf':
            kwargs['metadata'] = {'Title': name, 'Author': 'FD–Adaptive-gain manuscript revision',
                                  'CreationDate': None, 'ModDate': None}
        elif ext == 'svg':
            kwargs['metadata'] = {'Title': name, 'Date': None,
                                  'Description': 'Archived aggregates only; no refitting or resampling.'}
        fig.savefig(out / f'{name}.{ext}', **kwargs)
    plt.close(fig)


def legend_rules(fig, x, y):
    handles = [Line2D([], [], marker=MARKERS[r], ls='', color=COLORS[r],
                      markersize=6.8, label=RULE_LABELS[r])
               for r in ('morphology', 'joint_niche')]
    fig.legend(handles=handles, loc='center', bbox_to_anchor=(x, y),
               ncol=2, frameon=False, handletextpad=.45, columnspacing=1.5)


def deletion_legend(fig, x=.65, y=.94, focal=False):
    prefix = 'Focal ' if focal else ''
    handles = [Line2D([], [], color=INK, marker='o', ls='', markersize=4.5, label='Saved contrast'),
               Line2D([], [], color=INK, lw=2.0, label=f'{prefix}source-group deletion'),
               Line2D([], [], color=INK, lw=1.5, ls=(0, (3, 2)), label=f'{prefix}block deletion')]
    fig.legend(handles=handles, bbox_to_anchor=(x, y), loc='center', ncol=3,
               frameon=False, fontsize=9.3, handlelength=2.3, columnspacing=1.5)


def plot_range(ax, y, value, component, block=None, color=INK):
    if block is None:
        ax.hlines(y, component[0], component[1], color=color, lw=2.0, zorder=3)
    else:
        ax.hlines(y + .09, component[0], component[1], color=color, lw=2.0, zorder=3)
        ax.hlines(y - .09, block[0], block[1], color=color, lw=1.5,
                  linestyles=(0, (3, 2)), zorder=3)
    ax.plot(value, y, 'o', ms=5.4, color=color, zorder=4)


def fig3(data, out):
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.8))
    fig.subplots_adjust(left=.22, right=.97, bottom=.17, top=.87, wspace=.72, hspace=.88)
    fig.suptitle('Portfolio rankings depend on the recorded resource context',
                 x=.5, y=.975, fontsize=16, fontweight='bold')
    legend_rules(fig, .69, .935)

    ax = axes[0, 0]
    p = load_primary(data, 125)
    ys = np.arange(4)[::-1]
    for y, rule in zip(ys, RULES):
        value = 100 * p['means'][rule]['coverage']
        ax.hlines(y, 0, value, color=COLORS[rule], lw=1.5, alpha=.38)
        ax.plot(value, y, marker=MARKERS[rule], color=COLORS[rule], ms=8, ls='')
        ax.text(value + 1.1, y, f'{value:.2f}', va='center', fontsize=10)
    ax.set(yticks=ys, yticklabels=[RULE_LABELS[r] for r in RULES],
           xlim=(0, 58), ylim=(-.65, 3.65), xlabel='Local recorded resource coverage (%)')
    style_axis(ax)
    title(ax, 'A', 'Local selection (PR125)')
    ax.text(0, 1.01, '595 webs · 142 anchor species', transform=ax.transAxes,
            fontsize=9.5, color=MUTED)

    ax = axes[0, 1]
    p = load_primary(data, 126)
    for y, key in [(1, 'geo_any_candidate'), (0, 'geo_masked_coverage')]:
        vals = [100*p['means'][r][key] for r in ('morphology', 'joint_niche')]
        ax.hlines(y, *sorted(vals), color='#9AA8B3', lw=1.8)
        for off, rule, value in zip([-.08, .08], ('morphology', 'joint_niche'), vals):
            ax.plot(value, y+off, marker=MARKERS[rule], ms=8, color=COLORS[rule], ls='')
            ax.text(value, y+(-.27 if off<0 else .28), f'{value:.2f}', ha='center',
                    va='center', color=COLORS[rule], fontsize=9.4)
    ax.set(yticks=[1, 0], yticklabels=['Any geographic\ncandidate record', 'Local-link resource\nmask'],
           xlim=(0, 101), ylim=(-.62, 1.65), xlabel='Record-based coverage (%)')
    style_axis(ax)
    title(ax, 'B', 'Geographic masking (PR126)')
    ax.text(0, 1.01, '571 webs · 121 anchors · 17 focal blocks', transform=ax.transAxes,
            fontsize=9.5, color=MUTED)

    ax = axes[1, 0]
    ps = [data[126]['result']['panels']['validation'][m][w]
          for m in ('False', 'True') for w in WEIGHTS]
    labels = ['Degree · E', 'Degree · I', 'Degree + margins · E', 'Degree + margins · I']
    for y, p in zip(np.arange(4)[::-1], ps):
        c = p['contrasts']['joint_minus_morphology']['geo_masked_coverage']
        cg = p['component_deletion_ranges']['joint_minus_morphology']['geo_masked_coverage']
        cb = p['block_deletion_ranges']['joint_minus_morphology']['geo_masked_coverage']
        plot_range(ax, y, c*100, np.array(cg)*100, np.array(cb)*100, color=REMOTE)
    ax.set(yticks=np.arange(4)[::-1], yticklabels=labels, xlim=(-3.5, .65),
           ylim=(-.65, 3.65), xlabel='Joint − morphology (percentage points)')
    style_axis(ax, zero=True)
    title(ax, 'C', 'Masked coverage: matched margins')
    ax.text(0, 1.01, 'PR126 validation; E = equal, I = inverse recurrence',
            transform=ax.transAxes, fontsize=9.1, color=MUTED)

    ax = axes[1, 1]
    p = load_primary(data, 127)
    for y, key in [(1, 'focal_union'), (0, 'remote_links')]:
        vals = [100*p['means'][r][key] for r in ('morphology', 'joint_niche')]
        ax.hlines(y, *sorted(vals), color='#9AA8B3', lw=1.8)
        for off, rule, value in zip([-.08, .08], ('morphology', 'joint_niche'), vals):
            ax.plot(value, y+off, marker=MARKERS[rule], color=COLORS[rule], ms=8, ls='')
            ax.text(value, y+(-.27 if off<0 else .28), f'{value:.2f}', ha='center',
                    va='center', color=COLORS[rule], fontsize=9.4)
        ax.text(62, y, f'Δ {vals[1]-vals[0]:+.2f}', va='center', ha='right', fontsize=10,
                fontweight='bold')
    ax.set(yticks=[1, 0], yticklabels=['Focal coverage\nDenominator: F', 'Remote recorded links\nDenominator: U'],
           xlim=(0, 64), ylim=(-.62, 1.65), xlabel='Recorded resource coverage (%)')
    style_axis(ax)
    title(ax, 'D', 'Conditional remote transfer (PR127)')
    ax.text(0, 1.01, '464 focal / 448 donor webs · 93 anchors', transform=ax.transAxes,
            fontsize=9.5, color=MUTED)

    fig.text(.22, .055,
             'F = all focal anchor plant records; U = plants in F also recorded in the donor web.\n'
             'Panel C: solid = source-group deletion; dashed = block deletion. Ranges are sensitivities, not confidence intervals.',
             fontsize=9.5, color=MUTED, va='center', linespacing=1.65)
    export(fig, out, 'fig3_context_comparison')


def config_label(scope, match, weight, pr):
    s = 'Validation' if scope == 'validation' else 'Strict'
    if pr == 126:
        m = 'degree + geo margins' if match == 'True' else 'degree only'
    else:
        m = 'family count fixed' if match == 'True' else 'no family match'
    w = 'E' if weight == 'equal_anchor' else 'I'
    return f'{s} · {m} · {w}'


def fig4(data, out):
    fig = plt.figure(figsize=(13, 9.1))
    gs = fig.add_gridspec(2, 3, height_ratios=[3.4, 1.35],
                          left=.285, right=.975, bottom=.13, top=.855,
                          wspace=.24, hspace=.61)
    panels = list(panel_list(data[127]))
    labels = [config_label(s, m, w, 127) for s, m, w, p in panels]
    metrics = [('focal_union', 'Local focal coverage (F)', LOCAL, (-3.0, .45)),
               ('remote_links', 'Remote recorded links (U)', REMOTE, (0, 8.4)),
               ('new_links', 'Absent from local mask (U)', NEW, (0, 6.9))]
    for i, (metric, heading, color, limits) in enumerate(metrics):
        ax = fig.add_subplot(gs[0, i])
        for j, (s, m, w, p) in enumerate(panels):
            y = 7-j
            c = p['contrasts']['joint_minus_morphology'][metric]
            cg = p['focal_component_deletion_ranges']['joint_minus_morphology'][metric]
            cb = p['focal_block_deletion_ranges']['joint_minus_morphology'][metric]
            plot_range(ax, y, 100*c, np.array(cg)*100, np.array(cb)*100, color=color)
        ax.axhline(3.5, color=GRID, lw=1)
        ax.set(xlim=limits, ylim=(-.6, 7.6), yticks=np.arange(8)[::-1],
               yticklabels=labels if i == 0 else ['']*8,
               xlabel='Difference (percentage points)')
        ax.tick_params(axis='y', labelsize=9.7)
        style_axis(ax, zero=True)
        title(ax, chr(65+i), heading)

    ax = fig.add_subplot(gs[1, :])
    p = load_primary(data, 127)
    c = p['contrasts']['joint_minus_morphology']
    parts = np.array([c['remote_mask'], c['new_links'], -c['mask_only']])*100
    running = np.r_[0, np.cumsum(parts)]
    part_colors = ['#7A98AC', NEW, '#A4ACB4']
    xs = [0, 1, 2, 3.25]
    for i, part in enumerate(parts):
        lower = min(running[i], running[i+1])
        ax.bar(xs[i], abs(part), bottom=lower, width=.59, color=part_colors[i], zorder=3)
        ax.text(xs[i], (running[i]+running[i+1])/2, f'{part:+.4f}',
                ha='center', va='center', fontsize=10.5, color='white', fontweight='bold')
        if i < 2:
            ax.hlines(running[i+1], xs[i]+.295, xs[i+1]-.295,
                      color='#82909B', lw=.8, ls=':')
    total = c['remote_links']*100
    ax.bar(xs[3], total, width=.64, color=REMOTE, zorder=3)
    ax.text(xs[3], total/2, f'{total:+.4f}', ha='center', va='center',
            fontsize=10.5, color='white', fontweight='bold')
    ax.set(xticks=xs, xticklabels=['Local-link mask', 'Absent from local mask', 'Mask-only (subtracted)', 'Recorded remote total'],
           ylim=(0, 8.65), xlim=(-.55, 3.85), ylabel='Difference (pp)')
    ax.grid(axis='y', color=GRID, linewidth=.6)
    ax.set_axisbelow(True)
    ax.tick_params(axis='x', labelsize=9.5)
    title(ax, 'D', 'Exact accounting of the primary remote difference')
    fig.suptitle('The local–remote ranking difference persists across all eight specifications',
                 y=.973, fontsize=15.8, fontweight='bold')
    deletion_legend(fig, .63, .925, focal=True)
    fig.text(.285, .048,
             'E = equal anchors; I = inverse anchor recurrence. Two candidates are compared at matched local degrees.\n'
             'Solid / dashed lines = focal source-group / block deletion ranges (sensitivities, not confidence intervals).\n'
             'Links absent from the local mask are spatial record differences, not temporal novelty.',
             fontsize=9.3, color=MUTED, va='center', linespacing=1.65)
    export(fig, out, 'fig4_remote_sensitivity')


def fig_s1(data, out):
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 6.9))
    fig.subplots_adjust(left=.29, right=.975, bottom=.22, top=.79, wspace=.24)
    panels = list(panel_list(data[125]))
    labels = [config_label(s, m, w, 125) for s, m, w, p in panels]
    headings = ['Individual − morphology', 'Joint − morphology', 'Joint − individual']
    colors = [NEW, REMOTE, '#75639D']
    for i, (contrast, heading, color) in enumerate(zip(CONTRASTS, headings, colors)):
        ax = axes[i]
        for j, (s, m, w, p) in enumerate(panels):
            c = p['contrasts'][contrast]
            r = p['deletion_ranges'][contrast]
            plot_range(ax, 7-j, 100*c, np.array(r)*100, color=color)
        ax.axhline(3.5, color=GRID, lw=1)
        ax.set(xlim=(-3.5, 1.3), ylim=(-.6, 7.6), yticks=np.arange(8)[::-1],
               yticklabels=labels if i == 0 else ['']*8,
               xlabel='Local coverage difference (pp)')
        style_axis(ax, zero=True)
        title(ax, chr(65+i), heading)
        ax.tick_params(axis='y', labelsize=9.5)
    fig.suptitle('Figure S1 | Local resource coverage: every saved contrast and specification',
                 y=.96, fontsize=15.3, fontweight='bold')
    fig.text(.29, .89, 'Points: saved contrasts. Lines: source-group deletion ranges; not confidence intervals.',
             fontsize=10.1, color=MUTED)
    fig.text(.29, .055,
             'PR125. E = equal anchors; I = inverse anchor recurrence. Strict excludes discovery-linked source groups.\n'
             'Family-count matching fixes the number of candidates sharing the anchor family.\n'
             'Negative estimates and zero-crossing ranges are retained.',
             fontsize=9.6, color=MUTED, linespacing=1.65)
    export(fig, out, 'figS1_local_sensitivity')


def fig_s2(data, out):
    fig, axes = plt.subplots(1, 3, figsize=(13.1, 7.25))
    fig.subplots_adjust(left=.31, right=.975, bottom=.23, top=.79, wspace=.24)
    panels = list(panel_list(data[126]))
    labels = [config_label(s, m, w, 126) for s, m, w, p in panels]
    metrics = [('local_union', 'Local resource union', LOCAL, (-5.0, .4)),
               ('geo_any_candidate', 'Any geographic candidate', '#75639D', (-.35, 7.8)),
               ('geo_masked_coverage', 'Masked resource coverage', REMOTE, (-3.5, 1.0))]
    for i, (metric, heading, color, limits) in enumerate(metrics):
        ax = axes[i]
        for j, (s, m, w, p) in enumerate(panels):
            c = p['contrasts']['joint_minus_morphology'][metric]
            cg = p['component_deletion_ranges']['joint_minus_morphology'][metric]
            cb = p['block_deletion_ranges']['joint_minus_morphology'][metric]
            plot_range(ax, 7-j, 100*c, np.array(cg)*100, np.array(cb)*100, color=color)
        ax.axhline(3.5, color=GRID, lw=1)
        ax.set(xlim=limits, ylim=(-.6, 7.6), yticks=np.arange(8)[::-1],
               yticklabels=labels if i == 0 else ['']*8,
               xlabel='Joint − morphology (pp)')
        style_axis(ax, zero=True)
        title(ax, chr(65+i), heading)
        ax.tick_params(axis='y', labelsize=9.5)
    fig.suptitle('Figure S2 | Geographic records do not by themselves establish resource coverage',
                 y=.962, fontsize=15.1, fontweight='bold')
    deletion_legend(fig, .64, .88)
    fig.text(.31, .062,
             'PR126. E = equal anchors; I = inverse anchor recurrence. “Geo margins” fixes donor-record counts with local degree.\n'
             'The matching factor is geographic margins, not family counts. All zero-crossing ranges are retained.\n'
             'Lines are deletion sensitivities, not confidence intervals.',
             fontsize=9.3, color=MUTED, linespacing=1.65)
    export(fig, out, 'figS2_geographic_sensitivity')


def write_csv(path, rows):
    cols = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def export_tables(data, manifest, out):
    rows, audit = [], []
    for source in manifest:
        pr = source['pr']
        d = data[pr]
        for scope, match, weight, p in panel_list(d):
            base = {
                'pr': pr, 'panel_id': panel_id(scope, match, weight),
                'scope': scope, 'matching_factor': 'geographic_margins' if pr == 126 else 'same_family_count',
                'matching_applied': match == 'True', 'weighting': weight,
                'status': p['status'], 'run': d['run'], 'job': d['job'],
                'analysis_head': d['head'], 'snapshot_commit': PIN,
                'source_git_blob': source['original_git_blob'], 'source_sha256': source['local_sha256'],
                'source_url': source['source_url'],
                'support_json': json.dumps(p['support'], sort_keys=True, separators=(',', ':')),
                'support_ranges_json': json.dumps({k: p[k] for k in ('donor_count_range', 'shared_resource_count_range') if k in p},
                                                sort_keys=True, separators=(',', ':')),
                'flow_json': json.dumps(d['result']['panels'][scope][match]['flow'], sort_keys=True, separators=(',', ':')),
            }
            def row(kind, rule, contrast, metric, value=None, lo=None, hi=None, sensitivity=''):
                is_distance = metric in ('trait_distance', 'mean_trait_distance', 'training_mean_distance')
                factor = 1 if is_distance else 100
                unit = 'source_scaled_RMS' if is_distance else ('percent' if kind == 'mean' else 'percentage_points')
                rows.append(base | {'record_type': kind, 'rule': rule, 'contrast': contrast,
                    'metric': metric, 'sensitivity': sensitivity,
                    'value_raw': value, 'lower_raw': lo, 'upper_raw': hi,
                    'display_unit': unit, 'value_display': None if value is None else value*factor,
                    'lower_display': None if lo is None else lo*factor,
                    'upper_display': None if hi is None else hi*factor})
            for rule in RULES:
                for metric, v in p['means'][rule].items():
                    row('mean', rule, '', metric, value=v)
            for contrast in CONTRASTS:
                for metric, v in metric_items(pr, p['contrasts'][contrast]):
                    row('contrast', '', contrast, metric, value=v)
                for sensitivity, rk in range_keys(pr):
                    for metric, bounds in metric_items(pr, p[rk][contrast]):
                        row('deletion_range', '', contrast, metric,
                            lo=bounds[0], hi=bounds[1], sensitivity=sensitivity)
            keep = {125: ['coverage'], 126: ['local_union', 'geo_any_candidate', 'geo_masked_coverage', 'covariance_term'],
                    127: ['focal_union', 'remote_candidate_any', 'remote_mask', 'remote_links', 'new_links', 'mask_only']}[pr]
            a = base.copy()
            for metric in keep:
                contrast = p['contrasts']['joint_minus_morphology']
                v = contrast if pr == 125 else contrast[metric]
                a[metric+'_joint_minus_morphology_pp'] = 100*v
                for sensitivity, rk in range_keys(pr):
                    bounds = p[rk]['joint_minus_morphology'] if pr == 125 else p[rk]['joint_minus_morphology'][metric]
                    a[f'{metric}_{sensitivity}_lower_pp'] = 100*bounds[0]
                    a[f'{metric}_{sensitivity}_upper_pp'] = 100*bounds[1]
                    a[f'{metric}_{sensitivity}_crosses_zero'] = bounds[0] <= 0 <= bounds[1]
            audit.append(a)
    write_csv(out/'all_24_configurations_long.csv', rows)
    write_csv(out/'eight_panel_audit.csv', audit)
    # Descriptive decomposition was already archived; export unchanged values.
    accounting = data[127]['derived_availability_accounting']
    write_csv(out/'record_occurrence_accounting.csv', accounting)
    return rows, audit


CAPTIONS = '''# Revised figure captions (English)

## Figure 3. Portfolio rankings depend on the recorded resource context.

(A) Held-out local plant-identity coverage for four fixed two-candidate selection rules in PR125: uniform, morphology, individual resource-niche similarity, and joint resource-niche coverage (595 webs, 142 anchor species). (B) In PR126, the fraction of nonadjacent eligible geographic blocks with at least one candidate record and the coverage produced by masking focal candidate resource links with those records (571 webs, 121 anchors, 17 focal blocks). These quantities describe geographic records and an explicit local-link projection, respectively. (C) Joint-minus-morphology masked-coverage differences within the validation scope, first with exact local-degree strata and then with exact joint strata of local degree and candidate donor-record counts; E and I indicate equal-anchor and inverse-anchor-recurrence weighting. Solid and dashed segments are source-group and focal-block deletion ranges. They are fixed-comparison sensitivity ranges, not confidence intervals; zero-crossing ranges are retained. (D) Focal and recorded-remote coverage for the same conditional PR127 portfolio comparisons (464 focal webs, 448 donor webs, 93 anchors). The focal denominator F is the anchor's complete locally recorded plant set. The remote denominator U comprises plant identities in F also recorded in the eligible donor web. Thus panel D compares conditional recorded-resource contexts, not a controlled effect of spatial scale alone. No uncertainty interval is attached to raw means because none is supplied in the archived aggregates. All values come from the successful archived runs; no selection rules, models or analyses were rerun. The outcomes do not measure pollination effectiveness, species removal or functional compensation.

## Figure 4. Local and remote portfolio rankings across all eight PR127 specifications.

Joint-minus-morphology differences in (A) focal recorded resource coverage, (B) recorded donor links to U, and (C) donor links to U absent from the local-link projection. All portfolios contain exactly two candidates and are compared within exact focal-degree strata. The eight rows cross validation versus strict scope, optional matching of the number of candidates sharing the anchor family, and equal-anchor (E) versus inverse-anchor-recurrence (I) weighting. Strict scope excludes discovery-linked provenance components from both evaluation and host-repertoire training. These are eight sensitivity specifications, not eight independent replications. Points are saved contrasts; solid and dashed lines show deletion of focal provenance groups and focal spatial blocks, respectively. Training banks and selected comparisons are held fixed during these deletions, and ranges are not confidence intervals. Local coverage remains lower under joint selection, while recorded-remote and local-mask-absent coverage remain higher, across all eight specifications and their recorded deletion ranges. (D) Accounting of the primary remote contrast: +6.0364 pp ≈ +3.4840 pp in local-link mask coverage +4.3558 pp in links absent from that mask −1.8035 pp in mask-only links. Displayed terms are rounded separately; the identity is exact for unrounded stored values (R = M + N − M_only). The +4.3558 pp component is contained within, rather than additional to, the +6.0364 pp total. “Absent from the local mask” denotes a difference between spatial records, not a newly evolved or temporally acquired interaction. Donor eligibility conditions on anchor nonrecording and at least two shared recorded plant identities; 5,681 of 7,169 candidate anchor rows lacked an eligible donor. F and U have the meanings in Figure 3. Recorded interactions are not direct evidence of functional compensation.

## Figure S1. All saved local-coverage contrasts across eight PR125 specifications.

Differences in held-out local resource coverage for (A) individual niche minus morphology, (B) joint niche minus morphology, and (C) joint niche minus individual niche. Rows cross validation or strict scope, optional same-family-count matching, and equal-anchor (E) or inverse-anchor-recurrence (I) weighting. Each point is an archived contrast; horizontal lines are fixed-comparison provenance-group deletion ranges, not confidence intervals. All configurations, including negative and zero-crossing outcomes, are retained. Individual-versus-morphology contrasts depend on weighting, whereas all joint-minus-morphology point estimates and deletion ranges are negative. The strict, family-matched, inverse-recurrence joint-minus-individual deletion range crosses zero. Neither the number of candidate portfolios nor the number of specifications represents independent replication. The outcomes condition on observed focal rosters and degrees and do not measure responses to actual removal.

## Figure S2. Geographic occurrence and local resource masking across eight PR126 specifications.

Joint-minus-morphology differences in (A) local recorded resource union, (B) any candidate's geographic recording, and (C) geographically masked local-resource coverage. The matching factor is exact geographic margins—candidate donor-record counts jointly matched with focal local degrees—not family-count matching. Rows cross validation or strict scope, degree-only or degree-plus-geographic-margin strata, and equal-anchor (E) or inverse-anchor-recurrence (I) weighting. Solid and dashed lines denote provenance-group and focal-block deletion ranges. All are descriptive fixed-comparison sensitivities, not confidence intervals. All eight masked-coverage point contrasts are negative, but the equal-anchor primary contrast and additional unmatched strict contrasts have deletion ranges crossing zero. All four exact-geographic-margin configurations retain negative masked-coverage deletion ranges. More candidate records therefore do not by themselves establish retained resource identities, recorded remote links, or functional insurance.

## Data and reproducibility

The script reads only the three archived PR125–127 result receipts. `all_24_configurations_long.csv` exports all four rule means, all three saved contrasts and all available deletion ranges for all 24 configurations. Raw floating-point values are preserved; percentage and percentage-point columns are explicit arithmetic display conversions. Trait-distance metrics retain their source-scaled RMS units. `eight_panel_audit.csv` presents the principal joint-minus-morphology contrasts across all eight configurations in each PR, and `record_occurrence_accounting.csv` reproduces the descriptive PR127 factorization already present in its receipt. `source_manifest.json` records source commit/blob identifiers, local byte hashes and analysis-run metadata. The archived artifact ZIPs were not downloaded or independently revalidated. No fitting, resampling, post hoc score tuning or workflow execution is performed by this rendering package.
'''


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-root', type=Path, default=BASE/'source_fd')
    parser.add_argument('--out', type=Path, default=BASE/'figures')
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    data, manifest = read_sources(args.source_root)
    rows, audit = export_tables(data, manifest, args.out)
    fig3(data, args.out)
    fig4(data, args.out)
    fig_s1(data, args.out)
    fig_s2(data, args.out)
    (args.out/'figure_captions.md').write_text(CAPTIONS, encoding='utf-8')
    metadata = {'repository': REPO, 'snapshot_commit': PIN,
                'revision_date': '2026-12-06', 'sources': manifest,
                'environment': {'python': platform.python_version(), 'matplotlib': matplotlib.__version__,
                                'numpy': np.__version__},
                'operations': ['read archived JSON', 'convert fractions to display units',
                               'export all saved means, contrasts and ranges', 'render vector and raster figures'],
                'no_analysis_rerun': True, 'no_refitting': True, 'no_resampling': True,
                'no_network_or_workflow_execution': True,
                'render_checks': {'text_inside_canvas': True, 'all_plotted_deletion_ranges_inside_axes': True},
                'long_table_rows': len(rows), 'configuration_rows': len(audit),
                'range_interpretation': 'Fixed-comparison deletion sensitivity, not confidence intervals'}
    (args.out/'source_manifest.json').write_text(json.dumps(metadata, indent=2)+'\n', encoding='utf-8')
    counts = {kind: sum(r['record_type'] == kind for r in rows)
              for kind in ('mean', 'contrast', 'deletion_range')}
    print(json.dumps({'output': str(args.out), 'rows': len(rows), 'counts': counts,
                      'configurations': len(audit), 'sources_exact': all(x['exact_git_bytes'] for x in manifest)}))


if __name__ == '__main__':
    main()
