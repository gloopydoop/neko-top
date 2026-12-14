#!/usr/bin/env python3
"""Plot Neko-TOP optimisation histories, including individual inner ROM steps.

Usage: put this script beside optimization_data.csv and run
    python plot_optimization.py
Optional: put a second CSV named optimization_data_baseline.csv beside it
for automatic comparison plots. Edit the settings below if desired.
Dependencies: numpy, pandas, matplotlib.
"""
from pathlib import Path
import warnings

import matplotlib
matplotlib.use('Agg')  # Works on headless HPC/login nodes.
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
INPUT = ROOT / 'optimization_data.csv'
BASELINE = ROOT / 'optimization_data_baseline.csv'
OUT = ROOT / 'postprocessing'
FORMATS = ('png', 'svg')
DPI = 220
# Set to an integer if the planned number of inner steps is known and the
# CSV contains only an incomplete first cycle. Otherwise inferred from data.
INNER_STEPS = None
# Optional labels for comparison plots. None uses the logged objective weights.
RUN_LABEL = None
BASELINE_LABEL = None

COMPONENTS = {
    'scalar_mixing': 'Scalar mixing',
    'viscous_dissipation': 'Viscous dissipation',
    'brinkman_dissipation': 'Brinkman dissipation',
}
TIMERS = {
    'rom_forward_seconds': 'ROM compute (logged forward timer)',
    'rom_adjoint_seconds': 'ROM sensitivity (logged adjoint timer)',
    'mma_seconds': 'MMA',
    'full_order_seconds': 'Full-order evaluation',
}


def load(path):
    d = pd.read_csv(path)
    d.columns = d.columns.str.strip()
    required = ['phase', 'outer_iteration', 'inner_iteration', 'total_objective', *COMPONENTS]
    missing = [c for c in required if c not in d]
    if missing:
        raise ValueError(f'{path}: missing columns {missing}')
    d['phase'] = d.phase.str.strip().str.lower()
    d = d[d.phase.isin(['outer', 'inner'])].copy()
    for c in d.columns.difference(['phase', 'source', 'status']):
        d[c] = pd.to_numeric(d[c], errors='raise')
    for c in ('outer_iteration', 'inner_iteration'):
        if d[c].isna().any() or (d[c] % 1 != 0).any():
            raise ValueError(f'{path}: invalid iteration index in {c}')
        d[c] = d[c].astype(int)
    # Older Neko-TOP logs sometimes used k+1 for non-reference inner rows.
    # Detect only the known chronological pattern; never blindly shift indices.
    d['cycle'] = d.outer_iteration.where(d.phase.eq('outer')).ffill()
    if d.cycle.isna().any():
        raise ValueError(f'{path}: inner rows before first outer evaluation')
    d['cycle'] = d.cycle.astype(int)
    r = d.phase.eq('inner') & d.inner_iteration.eq(0)
    s = d.phase.eq('inner') & d.inner_iteration.gt(0)
    if not (d.loc[r, 'outer_iteration'] == d.loc[r, 'cycle']).all():
        raise ValueError(f'{path}: reference rows do not match preceding outer cycle')
    offsets = set(d.loc[s, 'outer_iteration'] - d.loc[s, 'cycle'])
    if not offsets.issubset({0, 1}) or len(offsets) > 1:
        raise ValueError(f'{path}: ambiguous inner indexing {offsets}; inspect CSV')
    if offsets == {1}:
        warnings.warn(f'{path.name}: detected legacy inner index offset; corrected for plots only')
    if d.duplicated(['phase', 'cycle', 'inner_iteration']).any():
        raise ValueError(f'{path}: duplicate iteration rows; inspect restart history')
    d['combined_dissipation'] = d.viscous_dissipation + d.brinkman_dissipation
    if all(c+'.weight' in d for c in COMPONENTS):
        for c in COMPONENTS:
            d[c+'_weighted'] = d[c] * d[c+'.weight']
        d['combined_dissipation_weighted'] = d.viscous_dissipation_weighted + d.brinkman_dissipation_weighted
        total = sum(d[c+'_weighted'] for c in COMPONENTS)
        if not np.allclose(total, d.total_objective, rtol=1e-6, atol=1e-9, equal_nan=True):
            warnings.warn(f'{path.name}: weighted components do not exactly sum to logged total; total plotted as logged')
    outer = d[d.phase.eq('outer')].sort_values('cycle').copy()
    inner = d[d.phase.eq('inner')].sort_values(['cycle', 'inner_iteration']).copy()
    if outer.empty:
        raise ValueError(f'{path}: no outer evaluations')
    if outer.cycle.duplicated().any():
        raise ValueError(f'{path}: repeated outer cycles')
    for k, g in inner.groupby('cycle'):
        if g.inner_iteration.iloc[0] != 0 or not np.array_equal(g.inner_iteration, np.arange(len(g))):
            raise ValueError(f'{path}: missing inner reference or steps in cycle {k}')
    n = INNER_STEPS if INNER_STEPS is not None else max(1, int(inner.inner_iteration.max())) if not inner.empty else 1
    if n < 1 or (inner.inner_iteration > n).any():
        raise ValueError('INNER_STEPS must be at least the largest logged inner index')
    # With variable inner counts, completed cycles end at the next outer tick.
    # An unfinished final cycle uses the planned/inferred count, not its length.
    inner['x'] = inner.cycle.astype(float)
    for k, g in inner.groupby('cycle'):
        last = int(g.inner_iteration.max())
        denominator = max(1, last) if k+1 in set(outer.cycle) else n
        inner.loc[g.index, 'x'] = k + g.inner_iteration / denominator
    return outer, inner


def label_for(o, fallback):
    wcols = [c+'.weight' for c in COMPONENTS]
    if all(c in o for c in wcols) and all(o[c].nunique() == 1 for c in wcols):
        return 'Weights (' + ', '.join(f'{o[c].iloc[0]:g}' for c in wcols) + ')'
    return fallback


def axis_style(ax, ylabel):
    ax.set(xlabel='Outer iteration', ylabel=ylabel)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=14))
    ax.grid(alpha=.18)
    ax.spines[['top', 'right']].set_visible(False)


def save(fig, name):
    for ext in FORMATS:
        fig.savefig(OUT / f'{name}.{ext}', dpi=DPI, bbox_inches='tight')
    plt.close(fig)


def history(o, i, col, title, ylabel, name):
    fig, ax = plt.subplots(figsize=(10.5, 4.6), layout='constrained')
    ax.plot(o.cycle, o[col], '-o', color='black', lw=1.8, ms=4.5, zorder=4)
    palette = plt.get_cmap('tab10').colors
    for k, g in i.groupby('cycle'):
        color = palette[k % len(palette)]
        ax.plot(g.x, g[col], '-o', color=color, lw=1.5, ms=2.8, zorder=3)
        # Reference and last available candidate are open circles.
        ends = g.iloc[[0, -1]] if len(g) > 1 else g
        ax.plot(ends.x, ends[col], 'o', color=color, mfc='white', mew=1.3, ms=5.5, zorder=5)
    axis_style(ax, ylabel)
    ax.set_title(title)
    ax.legend(handles=[Line2D([0], [0], color='black', marker='o', label='FOM'),
                       Line2D([0], [0], color='tab:blue', marker='o', mfc='white', label='ROM inner cycle')], frameon=False)
    save(fig, name)


def compare(runs, col, title, ylabel, name):
    fig, ax = plt.subplots(figsize=(10.5, 4.6), layout='constrained')
    for (o, i, label), color in zip(runs, ('tab:blue', 'tab:orange')):
        ax.plot(o.cycle, o[col], '-o', color=color, lw=1.8, ms=4.5, label=label, zorder=4)
        for _, g in i.groupby('cycle'):
            ax.plot(g.x, g[col], '--o', color=color, lw=1.3, ms=2.8, zorder=3)
            ends = g.iloc[[0, -1]] if len(g) > 1 else g
            ax.plot(ends.x, ends[col], 'o', color=color, mfc='white', mew=1.3, ms=5.5, zorder=5)
    h, l = ax.get_legend_handles_labels()
    h.append(Line2D([0], [0], color='0.4', ls='--', marker='o', mfc='white', label='ROM inner cycle'))
    axis_style(ax, ylabel)
    ax.set_title(title)
    ax.legend(handles=h, frameon=False)
    save(fig, name)


def diagnostics(o, i):
    """Use the same outer cycle's reference and final candidate; never invent a FOM result."""
    indexed = o.set_index('cycle')
    rows = []
    columns = ['total_objective', *COMPONENTS, 'combined_dissipation']
    for k, g in i.groupby('cycle'):
        if len(g) < 2:
            continue
        r = {'outer_iteration': k, 'last_inner_iteration': int(g.inner_iteration.iloc[-1])}
        next_outer = indexed.loc[k+1] if k+1 in indexed.index else None
        r['next_outer_status'] = next_outer.get('status', '') if next_outer is not None else 'pending'
        for c in columns:
            r['rom_delta_'+c] = g[c].iloc[-1] - g[c].iloc[0]
            r['fom_delta_'+c] = next_outer[c] - indexed.loc[k, c] if next_outer is not None else np.nan
        pred = -r['rom_delta_total_objective']
        actual = -r['fom_delta_total_objective']
        r['actual_over_predicted'] = actual/pred if pred > 0 else np.nan
        rows.append(r)
    result = pd.DataFrame(rows)
    if not result.empty:
        result.to_csv(OUT/'cycle_diagnostics.csv', index=False)
        complete = result.dropna(subset=['fom_delta_total_objective'])
        if not complete.empty:
            fig, ax = plt.subplots(figsize=(10.5, 4.4), layout='constrained')
            x = complete.outer_iteration
            ax.bar(x-.18, -complete.rom_delta_total_objective, width=.36, label='Predicted reduction')
            ax.bar(x+.18, -complete.fom_delta_total_objective, width=.36, label='Actual reduction')
            ax.axhline(0, color='0.4', lw=.8)
            axis_style(ax, 'Weighted objective reduction')
            ax.legend(frameon=False)
            save(fig, 'predicted_vs_actual')
            valid = complete.dropna(subset=['actual_over_predicted'])
            if not valid.empty:
                fig, ax = plt.subplots(figsize=(10.5, 4.2), layout='constrained')
                ax.bar(valid.outer_iteration, valid.actual_over_predicted, color='tab:blue')
                ax.axhline(1, color='0.3', ls='--', label='Perfect agreement')
                ax.axhline(0, color='0.4', lw=.8)
                axis_style(ax, 'Actual / predicted reduction')
                ax.legend(frameon=False)
                save(fig, 'agreement_ratio')
    # Changes relative to preceding inner step, not the reference.
    cols = ['total_objective', *COMPONENTS, 'combined_dissipation']
    delta = i.groupby('cycle')[cols].diff().loc[i.inner_iteration.gt(0)]
    counts = pd.DataFrame({'decreases': (delta < 0).sum(), 'increases': (delta > 0).sum(),
                           'unchanged': (delta == 0).sum(), 'nonfinite': (~np.isfinite(delta)).sum()})
    counts.to_csv(OUT/'inner_step_counts.csv')
    print('\nInner steps (relative to preceding step):\n'+counts.to_string())
    if len(o) > 1:
        start, end = o.total_objective.iloc[[0,-1]]
        print(f'\nFOM: {start:.8g} -> {end:.8g}; reduction = {(start-end)/start:.2%}' if start != 0 else f'FOM: {start} -> {end}')
    return result


def timing(o, i):
    fig, ax = plt.subplots(figsize=(10.5, 4.5), layout='constrained')
    for col, label in TIMERS.items():
        d = o if col == 'full_order_seconds' else i[i.inner_iteration.gt(0)]
        if col not in d:
            continue
        valid = d[col].gt(0) & np.isfinite(d[col])
        if valid.any():
            ax.plot(d.loc[valid, 'cycle' if col == 'full_order_seconds' else 'x'], d.loc[valid,col], '-o', ms=3, lw=1.2, label=label)
    if ax.lines:
        ax.set_yscale('log')
        axis_style(ax, 'Logged time [s]')
        ax.legend(frameon=False)
        save(fig, 'timings')
    else:
        plt.close(fig)
    # Sum only the three top-level logged inner timers; not end-to-end walltime.
    cols = list(TIMERS)[:3]
    if all(c in i for c in cols):
        s = i[i.inner_iteration.gt(0)].copy()
        s['total_logged_inner_seconds'] = s[cols].sum(axis=1, min_count=3)
        s[['cycle','inner_iteration',*cols,'total_logged_inner_seconds']].to_csv(OUT/'inner_timings.csv',index=False)
        print('\nMedian logged non-reference inner times [s]:\n'+s[cols+['total_logged_inner_seconds']].median().to_string())


def main():
    OUT.mkdir(exist_ok=True)
    o, i = load(INPUT)
    history(o, i, 'total_objective', 'Total objective', 'Weighted total objective', 'convergence')
    terms = {**COMPONENTS, 'combined_dissipation':'Combined dissipation'}
    for col, title in terms.items():
        history(o, i, col, title, 'Unweighted objective contribution', col)
        if col+'_weighted' in o:
            history(o, i, col+'_weighted', title+' (weighted)', 'Weighted objective contribution', col+'_weighted')
    diagnostics(o, i)
    timing(o, i)
    if BASELINE.is_file():
        b, bi = load(BASELINE)
        runs = [(b, bi, BASELINE_LABEL or label_for(b, 'Baseline')), (o, i, RUN_LABEL or label_for(o, 'Current run'))]
        for col, title in terms.items():
            compare(runs, col, title, 'Unweighted objective contribution', 'comparison_'+col)
        # Different objectives should not be directly compared without reweighting.
        # If weights exist, evaluate each trajectory using each constant weight set.
        wcols = [c+'.weight' for c in COMPONENTS]
        for name, ref in [('baseline', b), ('current', o)]:
            if not all(c in ref and ref[c].nunique() == 1 for c in wcols):
                continue
            weights = [ref[c].iloc[0] for c in wcols]
            evaluated = []
            for oo, ii, label in runs:
                oo, ii = oo.copy(), ii.copy()
                for t in (oo, ii):
                    t['common_objective'] = sum(w*t[c] for w,c in zip(weights, COMPONENTS))
                evaluated.append((oo, ii, label))
            compare(evaluated, 'common_objective', 'Common objective: weights ('+', '.join(f'{w:g}' for w in weights)+')', 'Reweighted total objective', 'comparison_total_'+name+'_weights')
    print(f'\nSaved plots and diagnostics to {OUT}')
    print('Candidate/FOM comparisons assume the next outer evaluation corresponds to the final inner candidate; check statuses and any rollback.')
    print('Timing data exclude overheads not included in the CSV timers.')


if __name__ == '__main__':
    main()

