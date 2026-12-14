#!/usr/bin/env python3
"""Plot legacy Neko-TOP ROM trajectories against FOM POD reconstructions.

Place this script in the case directory (or above one unique case directory).
Run with `python3 plot_rom_vs_fom.py`. Requires numpy and matplotlib.
No CLI arguments. Edit the settings below if desired.

Legacy E:E diagnostics, fixed basis, time-integrated objectives. POD coefficients
are already snapshot-denormalised. FOM adjoint uses the backward clock and an
internal factor of T; the ROM exports physical coefficients on physical time.
T_F/T_A map streamed POD coordinates to final E:E coordinates, but do not prove
that the Python CSVs and streamed modes have identical signs. Never silently
infer signs. Optional provisional early-time alignment is a separate plot.
"""
from pathlib import Path
import csv
import json
import re
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
matplotlib.rcParams['svg.fonttype'] = 'none'
from matplotlib.lines import Line2D

# ========================== USER SETTINGS ==========================
N_MODES = 4                     # per family; None = all available modes
INNER_ITERATIONS = 'all'        # 'all', or e.g. (0,), (0, 1, 2, 3)
OVERLAY_INNERS = True            # one SVG per outer; False = one per inner
WRITE_PROVISIONAL_SIGN_PLOTS = True  # additional, labelled heuristic views
SIGN_ALIGNMENT_WINDOW = 0.4     # physical time units from start of integration
SIGN_MIN_CORRELATION = 0.7      # uncentred correlation; only flip strong evidence
FORWARD_YLIM = None             # e.g. (-2.5, 2.5); None = global automatic
ADJOINT_YLIM = None             # e.g. (-40, 40)
TIME_LIM = None                 # e.g. (0, 15)
OUTPUT_DIRECTORY = 'rom_plots'
LEGACY_ADJOINT_SCALE = None      # None = 1/(t_end-t_start); explicit override only
# ==================================================================


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    with path.open() as f:
        return json.load(f)


def find_case():
    root = Path(__file__).resolve().parent
    direct = sorted(root.glob('*.case'))
    files = direct or sorted(p for p in root.rglob('*.case')
                             if not any(s.startswith('.') for s in p.relative_to(root).parts))
    require(len(files) == 1, f'Expected one .case file below {root}; found {files}')
    return files[0]


def load_series(path, kind):
    """Strictly read the known legacy CSV schema; preserve sample timestamps."""
    with path.open() as f:
        header = next(csv.reader(f))
    header = [s.strip() for s in header]
    prefix = {'pod': 'a', 'forward': 'a_', 'adjoint': 'lambda_'}[kind]
    time_key = 't' if kind == 'pod' else 'time'
    require(time_key in header, f'{path}: missing {time_key} column')
    cols = [(int(m.group(1)), i) for i, s in enumerate(header)
            if (m := re.fullmatch(re.escape(prefix) + r'(\d+)', s))]
    cols.sort()
    require(bool(cols) and [c[0] for c in cols] == list(range(1, len(cols)+1)),
            f'{path}: unexpected coefficient columns {header}')
    arr = np.loadtxt(path, delimiter=',', skiprows=1, ndmin=2,
                     usecols=[header.index(time_key)] + [c[1] for c in cols])
    require(len(arr) > 1 and np.all(np.isfinite(arr)), f'{path}: incomplete or nonfinite data')
    require(np.all(np.diff(arr[:, 0]) > 0), f'{path}: timestamps not strictly increasing')
    return arr[:, 0], arr[:, 1:]


def get_family_indices(path, rank):
    groups = {'forward': [], 'adjoint': []}
    with path.open() as f:
        for row in csv.DictReader(f):
            groups[row['family'].strip()].append((int(row['family_index']),
                                                 int(row['dictionary_index'])-1))
    out = []
    for key in ('forward', 'adjoint'):
        rows = sorted(groups[key])
        require([i for i, _ in rows] == list(range(1, len(rows)+1)), f'{path}: invalid family order')
        out.append(np.asarray([j for _, j in rows], dtype=int))
    all_indices = np.concatenate(out)
    require(len(all_indices) == rank and np.array_equal(np.sort(all_indices), np.arange(rank)),
            f'{path}: not a complete E:E dictionary')
    return out


def load_matrix(path):
    a = np.loadtxt(path, delimiter=',', ndmin=2)
    require(np.all(np.isfinite(a)), f'{path}: nonfinite matrix')
    return a


def windows(case, t0, t1):
    objectives = case['optimization']['objectives']
    active = [o for o in objectives if float(o.get('weight', 1)) != 0]
    require(bool(active), 'No active objectives')
    # The legacy normalisation was verified for these running objectives.
    known = {'scalar_mixing', 'viscous_dissipation', 'brinkman_dissipation'}
    if LEGACY_ADJOINT_SCALE is None:
        require(all(o['type'] in known for o in active),
                'Unverified objective normalisation: set LEGACY_ADJOINT_SCALE only after checking source')
    spans = sorted(set((max(t0, float(o.get('start_time', t0))),
                        min(t1, float(o.get('end_time', t1)))) for o in active))
    return [(lo, hi) for lo, hi in spans if hi > lo]


def check_normalization(path, t, coeffs):
    """The known exporter has already undone snapshot normalisation.
    This consistency check is necessary, not sufficient, for that convention.
    Do not multiply by pod_divisor again.
    """
    if not path.exists():
        warnings.warn(f'{path}: missing normalisation history; cannot cross-check POD magnitude')
        return
    a = np.genfromtxt(path, delimiter=',', names=True)
    require(a.dtype.names is not None and {'t', 'mass_norm', 'pod_divisor'} <= set(a.dtype.names),
            f'{path}: unknown normalisation schema')
    require(len(a) == len(t) and np.allclose(a['t'], t, atol=1e-8, rtol=0),
            f'{path}: snapshot timestamps do not match coefficient CSV')
    require(np.all(np.isfinite(a['mass_norm'])) and np.all(a['mass_norm'] >= 0),
            f'{path}: invalid mass norms')
    norm = np.linalg.norm(coeffs, axis=1)
    require(np.all(norm <= 1.01*a['mass_norm'] + 1e-8),
            f'{path}: POD coefficient norms exceed physical snapshot norms; check normalisation')


def early_signs(tref, raw, mapping, tode, ode, indices, backward, t0, t1):
    """Optional heuristic, NOT a basis identity test. No fitting of amplitudes.
    Only use for near-diagonal family embeddings, and base on one inner run.
    """
    sign = np.ones(raw.shape[1])
    # Match each raw POD column to its dominant ROM coordinate, only if the
    # column is effectively a signed coordinate embedding. For rotated modes,
    # trajectories cannot establish a spatial change of basis.
    allowed = set(indices.tolist())
    used = set()
    for j in range(raw.shape[1]):
        col = mapping[:, j]
        k = int(np.argmax(np.abs(col)))
        if k not in allowed or k in used or abs(col[k]) < 1e-12:
            continue
        residual = np.linalg.norm(np.delete(col, k)) / abs(col[k])
        if residual > 1e-5:
            continue
        used.add(k)
        near = (tref >= t1-SIGN_ALIGNMENT_WINDOW-1e-9) if backward else (tref <= t0+SIGN_ALIGNMENT_WINDOW+1e-9)
        near &= (tref >= tode[0]-1e-9) & (tref <= tode[-1]+1e-9)
        if near.sum() < 3:
            continue
        x = raw[near, j]*col[k]
        y = np.interp(tref[near], tode, ode[:, k])
        denom = np.linalg.norm(x)*np.linalg.norm(y)
        if denom > 1e-14 and np.dot(x,y)/denom < -SIGN_MIN_CORRELATION:
            sign[j] = -1
    return sign


def read_outer(path, case):
    meta = read_json(path/'rom_metadata.json')
    basis = read_json(path/'basis_metadata.json')
    require(meta['basis_forward'] == meta['basis_adjoint'] == 'enriched',
            'This legacy plotting script supports E:E only; mixed spaces need distinct maps')
    require(meta.get('basis_transform', 'none') == 'none',
            'Adaptive candidate bases need per-candidate coordinate maps')
    t0, t1 = float(meta['time_start']), float(meta['time_end'])
    T = t1-t0
    require(T > 0, 'Nonpositive integration duration')
    # The inspected legacy FOM uses n_steps * dt for the backward clock.
    # Only use the known constant-dt case convention; no guessing for substeps
    # in the FOM or adaptive timestep runs.
    case_time = case['case']['time']
    require('timestep' in case_time and abs(T-(float(case_time['end_time'])-t0)) < 1e-7*max(1,T),
            'ROM and case time ranges differ; verify actual FOM duration')
    scale = 1/T if LEGACY_ADJOINT_SCALE is None else float(LEGACY_ADJOINT_SCALE)
    require(scale > 0 and np.isfinite(scale), 'Invalid adjoint scale')
    spans = windows(case, t0, t1)
    red = path/'reduced_system'
    H = load_matrix(red/'H.csv')
    rank = H.shape[0]
    require(H.shape == (rank, rank), 'Non-square E:E mass matrix')
    ids = get_family_indices(red/'family_indices.csv', rank)
    tf = load_matrix(red/'T_F.csv')
    ta = load_matrix(red/'T_A.csv')
    ft, fc = load_series(path/'forward_pod_coefficients.csv', 'pod')
    tau, ac = load_series(path/'adjoint_pod_coefficients.csv', 'pod')
    check_normalization(path/'adjoint_pod_normalization.csv', tau, ac)
    require(np.all((tau >= -1e-8) & (tau <= T+1e-8)), 'Adjoint POD backward time outside run')
    require(ft[0] >= t0-1e-8 and ft[-1] <= t1+1e-8, 'Forward POD time outside run')
    at = (t1-tau)[::-1]
    ac = ac[::-1]*scale
    require(tf.shape == (rank, fc.shape[1]) and ta.shape == (rank, ac.shape[1]),
            'POD maps do not match coefficient dimensions; cannot establish coordinates')
    # These maps are H^{-1} E^T W P_streamed, not a proof of Python CSV provenance.
    # If multiple generations are recycled, the raw streamed modes may be a
    # rotation of several POD bases; current-only coefficients are insufficient.
    require(all(len(set(basis.get(key, []))) <= 1 for key in
                ('forward_history_iterations', 'adjoint_history_iterations')),
            'Multiple recycled POD generations: legacy maps cannot identify current CSV coordinates')
    if 'history_outer_iterations_requested' in basis:
        require(int(basis['history_outer_iterations_requested']) <= 1 or
                int(basis.get('history_outer_iterations_included', 0)) <= 1,
                'Recycled dictionary provenance is ambiguous in this legacy output')
    reference = (fc @ tf.T, ac @ ta.T)
    pairs = []
    for f in sorted(path.glob('forward_coefficients_inner_*.csv')):
        m = re.fullmatch(r'forward_coefficients_inner_(\d+)\.csv', f.name)
        if not m:
            continue
        inner = int(m.group(1))
        if INNER_ITERATIONS != 'all' and inner not in INNER_ITERATIONS:
            continue
        a = path/f'adjoint_coefficients_inner_{m.group(1)}.csv'
        if not a.exists():
            print(f'  skipping inner {inner}: adjoint file absent')
            continue
        try:
            x, u = load_series(f, 'forward')
            y, v = load_series(a, 'adjoint')
            require(u.shape[1] == v.shape[1] == rank, 'ROM coefficient dimension does not match H')
            require(len(x) == len(y) and np.allclose(x,y,atol=1e-9,rtol=0), 'ROM time grids differ')
            require(abs(x[0]-t0) < 1e-8 and abs(x[-1]-t1) < 1e-8, 'Incomplete ROM integration')
            require(len(x) == int(meta['n_steps'])+1, 'Unexpected number of ROM time samples')
        except (ValueError, OSError) as exc:
            print(f'  skipping inner {inner}: {exc}')
            continue
        pairs.append((inner, x, u, v))
    require(bool(pairs), 'No complete forward/adjoint inner pair')
    pairs.sort(key=lambda p: p[0])
    # Reference always belongs to the outer design, not later MMA candidates.
    sf, sa = np.ones(fc.shape[1]), np.ones(ac.shape[1])
    initial = next((p for p in pairs if p[0] == 0), None)
    if WRITE_PROVISIONAL_SIGN_PLOTS and initial is not None:
        _, x, u, v = initial
        sf = early_signs(ft, fc, tf, x, u, ids[0], False, t0,t1)
        sa = early_signs(at, ac, ta, x, v, ids[1], True, t0,t1)
    provisional = ((fc*sf)@tf.T, (ac*sa)@ta.T)
    chosen = [g if N_MODES is None else g[:N_MODES] for g in ids]
    return dict(path=path, outer=int(meta['outer_iteration']), t0=t0, t1=t1,
                spans=spans, scale=scale, times=(ft,at), reference=reference,
                provisional=provisional, signs=(sf,sa), pairs=pairs, ids=chosen,
                rank=(len(ids[0]),len(ids[1])))


def maxima(data):
    result = np.zeros(2)
    indices = np.concatenate(data['ids'])
    for c in range(2):
        arrays = [data['reference'][c]]
        if WRITE_PROVISIONAL_SIGN_PLOTS:
            arrays.append(data['provisional'][c])
        arrays.extend(p[2+c] for p in data['pairs'])
        result[c] = max(np.max(np.abs(a[:,indices])) for a in arrays)
    return result


def plot_outer(data, output, xlim, ylims, provisional=False):
    reference = data['provisional'] if provisional else data['reference']
    pairs = data['pairs']
    groups = [pairs] if OVERLAY_INNERS else [[p] for p in pairs]
    n = max(len(i) for i in data['ids'])
    colors = plt.get_cmap('tab20' if n > 10 else 'tab10').colors
    for group in groups:
        fig, ax = plt.subplots(2, 2, figsize=(11.8, 7.3), sharex=True, sharey='col')
        for r, idx in enumerate(data['ids']):
            for c in range(2):
                a = ax[r,c]
                for lo,hi in data['spans']:
                    a.axvspan(lo,hi,color='0.5',alpha=.09,zorder=0)
                a.axhline(0,color='0.65',lw=.65,zorder=0)
                for j,k in enumerate(idx):
                    color=colors[j % len(colors)]
                    for h,(inner,t,u,v) in enumerate(group):
                        vals=(u,v)[c]
                        a.plot(t,vals[:,k],color=color,lw=1.25 if h==0 else .9,
                               alpha=1 if h==0 else max(.25,.65-.10*(h-1)),
                               linestyle='-' if h==0 else (0,(1,1+h%4)),zorder=2)
                    a.plot(data['times'][c],reference[c][:,k],color=color,
                           ls='--',lw=1.35,zorder=3)
                a.set_xlim(xlim); a.set_ylim(ylims[c]); a.grid(alpha=.15,lw=.6)
                a.set_ylabel(('F' if r==0 else 'A')+'-family coefficient')
                if r==1: a.set_xlabel('Physical time, $t$')
        ax[0,0].set_title('Forward solution  →')
        ax[0,1].set_title('Adjoint solution  ←')
        mode_handles=[Line2D([0],[0],color=colors[j%len(colors)],lw=1.7,label=f'Mode {j+1}') for j in range(n)]
        style_handles=[Line2D([0],[0],color='black',ls='--',label='FOM POD (outer reference)')]
        style_handles.extend(Line2D([0],[0],color='black',ls='-' if h==0 else (0,(1,1+h%4)),
                                    alpha=1 if h==0 else max(.25,.65-.10*(h-1)),label=f'ROM inner {p[0]:03d}')
                             for h,p in enumerate(group))
        fig.legend(handles=mode_handles+style_handles,loc='lower center',ncol=min(7,n+len(style_handles)),
                   frameon=False,fontsize=9,bbox_to_anchor=(.5,.015))
        title=f'Outer {data["outer"]:03d} | {data["rank"][0]}F + {data["rank"][1]}A'
        title+= ' | provisional sign alignment' if provisional else ' | exported POD signs'
        fig.suptitle(title,fontsize=13,y=.975)
        note=f'Legacy adjoint POD: physical time = end − backward time; scale = {data["scale"]:.8g}. '
        note+= 'POD refers to the outer design. '
        note+= 'Signs inferred from early trajectories, NOT spatially verified.' if provisional else 'CSV-to-streamed-basis signs not independently verified.'
        fig.text(.5,.925,note,ha='center',va='center',fontsize=8)
        fig.tight_layout(rect=(0,.10,1,.90))
        suffix='' if OVERLAY_INNERS else f'_inner_{group[0][0]:03d}'
        suffix+= '_provisional_signs' if provisional else ''
        file=output/f'outer_{data["outer"]:03d}{suffix}.svg'
        fig.savefig(file,format='svg',bbox_inches='tight'); plt.close(fig)


def main():
    case_path=find_case(); case=read_json(case_path)
    root=case_path.parent/'rom_output'
    require(root.is_dir(),f'Cannot find {root}')
    dirs=sorted((p for p in root.iterdir() if p.is_dir() and re.fullmatch(r'outer_\d+',p.name)),
                key=lambda p:int(p.name.split('_')[-1]))
    require(bool(dirs), f'No outer iterations in {root}')
    out=case_path.parent/OUTPUT_DIRECTORY; out.mkdir(exist_ok=True)
    print(f'Case: {case_path}\nOutput: {out}')
    # First pass across all complete outer/inner evaluations. Do not retain
    # full trajectory histories across outer iterations (memory remains bounded).
    good=[]; peaks=np.zeros(2); lo=np.inf; hi=-np.inf
    for path in dirs:
        try:
            data=read_outer(path,case)
            peaks=np.maximum(peaks,maxima(data)); lo=min(lo,data['t0']); hi=max(hi,data['t1'])
            good.append(path)
            print(f'{path.name}: {len(data["pairs"])} inner pairs, adjoint scale={data["scale"]:.8g}; '
                  f'provisional sign flips F={np.flatnonzero(data["signs"][0]<0)+1}, A={np.flatnonzero(data["signs"][1]<0)+1}')
        except (ValueError, KeyError, OSError) as exc:
            print(f'SKIP {path.name}: {exc}',file=sys.stderr)
    require(bool(good), 'No complete supported outer iterations found')
    # Shared symmetric y limits per solution column across ALL outer/inner
    # iterations and both sign conventions; no per-panel autoscaling.
    auto=[(-max(p*1.07,1e-12),max(p*1.07,1e-12)) for p in peaks]
    ylims=(FORWARD_YLIM or auto[0],ADJOINT_YLIM or auto[1]); xlim=TIME_LIM or (lo,hi)
    print(f'Global limits: time {xlim}, forward {ylims[0]}, adjoint {ylims[1]}')
    for path in good:
        try:
            data=read_outer(path,case)
            plot_outer(data,out,xlim,ylims)
            if WRITE_PROVISIONAL_SIGN_PLOTS and any(np.any(s<0) for s in data['signs']):
                plot_outer(data,out,xlim,ylims,provisional=True)
        except (ValueError, KeyError, OSError) as exc:
            print(f'SKIP changed/incomplete {path.name}: {exc}',file=sys.stderr)
    print(f'Finished. {len(good)} outer iterations selected; SVGs in {out}')


if __name__=='__main__':
    try:
        main()
    except (ValueError, KeyError, OSError) as exc:
        sys.exit(f'Error: {exc}')
