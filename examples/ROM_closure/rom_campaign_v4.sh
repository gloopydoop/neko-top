#!/usr/bin/env bash
# Neko-TOP ROM campaign: independent runs, one MPI job/GPU allocation at a time.
# Run from the working ROM_closure case directory (or set TEMPLATE_DIR).
#   bash rom_campaign_v4.sh smoke              # T=1, all 16, five outer iterations
#   bash rom_campaign_v4.sh production 15      # T=15, five outer iterations
#   bash rom_campaign_v4.sh production 20      # T=20, five outer iterations
#   DRY_RUN=1 bash rom_campaign_v4.sh smoke    # generate cases only
# Optional env: MAIN_DIR, NEKO_BIN, NEKO_RANKS, PY_RANKS, CAMPAIGN_ROOT,
# TEMPLATE_DIR, CASE_IDS="02 05 08", SMOKE_OUTERS=2,
# RUN_TIMEOUT=30m|6h|0, NEKO_ROM_POD_REFERENCE_OUTPUT (existing Python option).
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: bash rom_campaign_v4.sh smoke
       bash rom_campaign_v4.sh production [15|20]
Run from a working ROM_closure directory with the usual MPI/ADIOS2 environment.
DRY_RUN=1 generates the configurations only. CASE_IDS='02 05 08' selects a subset.
Four modes per family are the baseline; cases 08, 10 and 11 sweep 4, 8, 16 with memory and three inner updates.
SMOKE_OUTERS=2 shortens the smoke phase; production always has five outer steps.
Each invocation creates a new run directory. Production starts from the original
initial design, never from a smoke test. Do not start overlapping GPU campaigns.
EOF
}

stage=${1:-smoke}
case "$stage" in
    smoke) [[ $# -le 1 ]] || { usage; exit 2; }; T=1.0; stream=20; outer=${SMOKE_OUTERS:-5}; default_timeout=30m ;;
    production) [[ $# -le 2 ]] || { usage; exit 2; }; T=${2:-15}; stream=80; outer=4; default_timeout=6h ;;
    -h|--help|help) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
esac
[[ "$outer" =~ ^[1-5]$ ]] || { echo 'SMOKE_OUTERS must be 1..5.' >&2; exit 2; }
primary=4
[[ "${PRIMARY_RANK:-4}" == 4 ]] || { echo 'This campaign fixes the primary rank at 4. Unset PRIMARY_RANK.' >&2; exit 2; }

TEMPLATE_DIR=$(realpath "${TEMPLATE_DIR:-$PWD}")
base_case="$TEMPLATE_DIR/ROM_closure.case"
[[ -f "$base_case" && -f "$TEMPLATE_DIR/run.sh" && -f "$TEMPLATE_DIR/prepare.sh" ]] || {
    echo "Expected ROM_closure.case, run.sh and prepare.sh in $TEMPLATE_DIR" >&2; exit 2;
}

# The copied run.sh normally infers ../..; use the real repository instead.
if [[ -z "${MAIN_DIR:-}" ]]; then
    MAIN_DIR="$TEMPLATE_DIR"
    while [[ "$MAIN_DIR" != / && ! -f "$MAIN_DIR/scripts/mpmd_run_helpers.sh" ]]; do
        MAIN_DIR=$(dirname "$MAIN_DIR")
    done
fi
MAIN_DIR=$(realpath "$MAIN_DIR")
[[ -f "$MAIN_DIR/scripts/mpmd_run_helpers.sh" && -f "$MAIN_DIR/scripts/python/rom_state_recover.py" ]] || {
    echo 'Cannot find Neko-TOP repository. Set MAIN_DIR to its root.' >&2; exit 2;
}
export MAIN_DIR
export NEKO_RANKS=${NEKO_RANKS:-1} PY_RANKS=${PY_RANKS:-7}
for ranks in "$NEKO_RANKS" "$PY_RANKS"; do
    [[ "$ranks" =~ ^[1-9][0-9]*$ ]] || { echo 'MPI rank counts must be positive integers.' >&2; exit 2; }
done
python_cmd=$(command -v python3) || { echo 'python3 is required for case generation.' >&2; exit 2; }

DRY_RUN=${DRY_RUN:-0}
[[ "$DRY_RUN" == 0 || "$DRY_RUN" == 1 ]] || { echo 'DRY_RUN must be 0 or 1.' >&2; exit 2; }
run_timeout=${RUN_TIMEOUT:-$default_timeout}
if [[ "$run_timeout" != 0 && "$DRY_RUN" == 0 ]]; then command -v timeout >/dev/null || { echo 'GNU timeout required (or RUN_TIMEOUT=0).' >&2; exit 2; }; fi

# Refuse to silently run with a pre-patch executable, as happened previously.
if [[ "$DRY_RUN" == 0 ]]; then
    bin=${NEKO_BIN:-$TEMPLATE_DIR/neko}
    if [[ ! -x "$bin" ]]; then bin=$(command -v "$bin" || true); fi
    [[ -n "$bin" && -f "$bin" && -x "$bin" ]] || { echo 'Set NEKO_BIN to the rebuilt Neko-TOP executable.' >&2; exit 2; }
    bin=$(realpath "$bin")
    if ! LC_ALL=C grep -aFq 'memory_closure.use_history' "$bin" || ! LC_ALL=C grep -aFq 'Temporal linear closure' "$bin"; then
        echo "Executable lacks the temporal linear closure patch markers: $bin" >&2
        echo 'Apply temporal_linear_closure.patch, rebuild, and set NEKO_BIN correctly.' >&2
        exit 2
    fi
fi

CAMPAIGN_ROOT=$(realpath -m "${CAMPAIGN_ROOT:-$TEMPLATE_DIR/../rom_campaign}")
mkdir -p "$CAMPAIGN_ROOT"
# Avoid concurrent runs in this campaign tree. This does not reserve GPUs globally.
if [[ "$DRY_RUN" == 0 ]]; then
    command -v flock >/dev/null || { echo 'flock is required.' >&2; exit 2; }
    exec 9>"$CAMPAIGN_ROOT/.campaign.lock"
    flock -n 9 || { echo 'Another campaign is running in this directory.' >&2; exit 2; }
fi
root=$(mktemp -d "$CAMPAIGN_ROOT/${stage}_$(date +%Y%m%d-%H%M%S)_XXXXXX")
mkdir -p "$root/shared"
cp "$base_case" "$root/shared/base.case"
cp "$TEMPLATE_DIR/run.sh" "$TEMPLATE_DIR/prepare.sh" "$root/shared/"
for f in user.f90 CMakeLists.txt plot_ee_coefficients.py README.md; do
    [[ ! -f "$TEMPLATE_DIR/$f" ]] || cp "$TEMPLATE_DIR/$f" "$root/shared/"
done

# Generate ALL selected cases first, before any MPI processes start.
# IDs match the agreed matrix. Sequence prioritises complete comparisons.
"$python_cmd" - "$root" "$stage" "$T" "$outer" "$stream" "$primary" "${CASE_IDS:-}" <<'PY'
import copy, csv, json, math, sys
from pathlib import Path
root = Path(sys.argv[1])
stage, T, outer, stream = sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
primary = int(sys.argv[6])
selected = set(sys.argv[7].replace(',', ' ').split())
if stage == 'production' and T not in (15.0, 20.0):
    raise SystemExit('Production time must be 15 or 20.')
base = json.loads((root/'shared/base.case').read_text())
if base['state_recovery']['type'] != 'rom':
    raise SystemExit('Template must use ordinary ROM POD, not URANS.')
rom_base = base['optimization']['solver']['rom']
if rom_base.get('basis', {}).get('forward') != 'enriched' or rom_base.get('basis', {}).get('adjoint') != 'enriched':
    raise SystemExit('Expected E:E template.')
if base['case']['mesh_file'] != 'box.nmsh':
    raise SystemExit('Expected box.nmsh mesh from supplied template.')
dt = float(base['case']['time']['timestep'])
if not math.isfinite(dt) or dt <= 0:
    raise SystemExit('Invalid timestep.')
nstep = round(T/dt)
if not math.isclose(nstep*dt, T, abs_tol=1e-10):
    raise SystemExit('End time must be a whole number of steps.')
# Allow for initial/final samples in either streaming convention, then round up.
batch = max(200, 50*math.ceil((math.ceil(nstep/stream)+2)/50))
# (id, rank per family, closure, inner updates, adjoint exponent, lambda)
cases = [
    ('01', primary, 'none',   1, 1.0, 0.0),
    ('02', primary, 'none',   3, 1.0, 0.0),
    ('03', primary, 'none',   5, 1.0, 0.0),
    ('04', primary, 'linear', 1, 1.0, 0.0),
    ('05', primary, 'linear', 3, 1.0, 0.0),
    ('06', primary, 'linear', 5, 1.0, 0.0),
    ('07', primary, 'memory', 1, 1.0, 0.0),
    ('08', primary, 'memory', 3, 1.0, 0.0),
    ('09', primary, 'memory', 5, 1.0, 0.0),
    ('10', 8,       'memory', 3, 1.0, 0.0),
    ('11', 16,      'memory', 3, 1.0, 0.0),
    ('12', primary, 'none',   3, 0.0, 0.0),
    ('13', primary, 'none',   3, 0.5, 0.0),
    ('14', primary, 'none',   3, 1.0, 0.7),
    ('15', primary, 'linear', 3, 1.0, 0.7),
    ('16', primary, 'memory', 3, 1.0, 0.7),
]
byid = {row[0]: row for row in cases}
if selected - byid.keys():
    raise SystemExit(f'Unknown CASE_IDS: {sorted(selected - byid.keys())}')
order = '02 05 08 10 11 01 04 07 03 06 09 12 13 14 15 16'.split()
if nstep//stream < max(row[1] for row in cases if not selected or row[0] in selected):
    raise SystemExit('Too few snapshots for the requested POD rank.')
with (root/'manifest.tsv').open('w', newline='') as mf:
    writer = csv.writer(mf, delimiter='\t', lineterminator='\n')
    writer.writerow(['id','rank','closure','inner','normalization','forgetting','directory'])
    for cid in order:
        if selected and cid not in selected:
            continue
        _, rank, closure, inner, p, lam = byid[cid]
        d = copy.deepcopy(base)
        d['case']['time']['end_time'] = T
        sr = d['state_recovery']
        sr['reconstruction_n_modes'] = rank
        for key in ('forward_stream', 'adjoint_stream'):
            s = sr[key]
            s.update(n_modes=rank, i_stream=stream, batch_size=batch, write_modes=False)
            # Single-batch baseline; don't rely on the internal-rank patch.
            s.pop('internal_pod_rank', None)
            s.pop('output_reconstruction', None)
        sr['forward_stream']['output_reconstruction'] = False
        sr['adjoint_stream']['normalization_exponent'] = p
        opt = d['optimization']['solver']
        opt['max_iterations'] = outer
        opt['checkpoint']['interval'] = -1
        rom = opt['rom']
        rom.update(inner_iterations=inner, history_outer_iterations=1,
                   basis_transform='none', differentiate_basis=False,
                   validate_full_order=False, export_reduced_system=True,
                   write_trajectory_fields=False)
        rom['basis'].update(forward='enriched', adjoint='enriched',
                            forward_modes=rank, adjoint_modes=rank)
        # Same exponential path for every case, isolating lambda itself.
        rom['history'] = dict(type='exponential', forgetting_factor=lam,
                              forward_rank=rank, adjoint_rank=rank)
        rom['spatial_closure'] = dict(enabled=False)
        rom.pop('urans_closure', None)
        if 'eddy_viscosity' in rom:
            rom['eddy_viscosity'] = {'ratio': 0.0}
        rom['memory_closure'] = dict(enabled=closure != 'none',
                                     use_history=closure == 'memory',
                                     tau=0.1, relative_ridge=0.01)
        # Smoke tests must actually exercise nonzero objective forcing.
        if stage == 'smoke':
            for obj in d['optimization']['objectives']:
                obj['start_time'] = 0.0
        else:
            for obj in d['optimization']['objectives']:
                if float(obj.get('start_time', 0.0)) >= T:
                    raise SystemExit('Production objective start_time must precede T.')
        directory = f'{cid}_r{rank}_{closure}_i{inner}_p{p:g}_f{lam:g}'
        case_dir = root/directory
        case_dir.mkdir()
        (case_dir/'ROM_closure.case').write_text(json.dumps(d, indent=4)+'\n')
        writer.writerow([cid, rank, closure, inner, p, lam, directory])
print(f'Generated {sum(1 for c in order if not selected or c in selected)} cases: '
      f'T={T:g}, dt={dt:g}, {outer} outer iterations, stream={stream}, batch={batch}.')
print('Objective start times: ' + ('0 (smoke only)' if stage=='smoke' else
      str([o.get('start_time', 0) for o in base['optimization']['objectives']])))
PY

printf 'Campaign: %s\n' "$root"
printf 'Stage: %s | outer steps: %s | Neko ranks: %s | Python ranks: %s\n' "$stage" "$outer" "$NEKO_RANKS" "$PY_RANKS"
cat "$root/manifest.tsv"
if [[ "$DRY_RUN" == 1 ]]; then echo 'Dry run: no simulations launched.'; exit 0; fi

# One immutable executable and one identical mesh for the entire stage.
# No recompilation and no changes to the original case.
cp --reflink=auto "$bin" "$root/shared/neko"
chmod +x "$root/shared/neko"
export NEKO_BIN="$root/shared/neko"

# Runtime-only preparation. Never call find_neko/find_parmetis or any
# dependency installer: the executable has already been built.
# Source the user's normal site configuration, in the original case directory.
printf 'Initialising Neko-TOP runtime environment (no builds)...\n'
setup_log="$root/shared/runtime_setup.log"
: > "$setup_log"
# An exit inside prepare.env must still report the actual log.
exec 8>&2
trap 'rc=$?; if (( rc != 0 )); then echo "Runtime setup failed: $setup_log" >&8; tail -n 50 "$setup_log" >&8; fi' EXIT
set +eu
saved_dir="$PWD"
cd "$TEMPLATE_DIR" || exit 1
setup_rc=0
if [[ -f "$MAIN_DIR/prepare.env" ]]; then
    source "$MAIN_DIR/prepare.env" >>"$setup_log" 2>&1 || setup_rc=$?
fi
cd "$saved_dir" || exit 1
set -euo pipefail
[[ "$setup_rc" == 0 ]] || exit "$setup_rc"
# Respect explicit prefixes (including relative names under EXTERNAL_DIR).
# If not configured, prefer an installed repo-local prefix to the legacy AFS
# default. Never recursively search the home directory or install anything.
resolve_prefix() {
    local value=$1 name=$2 candidate
    if [[ -n "$value" ]]; then
        if [[ "$value" == /* ]]; then printf '%s\n' "$value";
        else printf '%s\n' "${EXTERNAL_DIR:-$HOME/tmp/external}/$value"; fi
        return 0
    fi
    for candidate in "${EXTERNAL_DIR:-$MAIN_DIR/external}/$name" "$MAIN_DIR/external/$name" "$HOME/tmp/external/$name"; do
        if [[ -d "$candidate/lib" || -d "$candidate/lib64" || -d "$candidate/bin" ]]; then
            printf '%s\n' "$candidate"; return 0
        fi
    done
    return 0
}
export NEKO_DIR=$(resolve_prefix "${NEKO_DIR:-}" neko)
export ADIOS2_DIR=$(resolve_prefix "${ADIOS2_DIR:-}" adios2)
export JSON_FORTRAN_DIR=$(resolve_prefix "${JSON_FORTRAN_DIR:-}" json-fortran)
export HDF5_ROOT=$(resolve_prefix "${HDF5_ROOT:-${HDF5_DIR:-}}" hdf5)
# Use the exact same executable that was checked and copied above.
export NEKO_BIN="$root/shared/neko"
source "$MAIN_DIR/scripts/mpmd_run_helpers.sh"
# JSON-Fortran and HDF5 are not covered by the MPMD helper. Add only existing
# runtime library directories; the ldd check below detects missing libraries.
for prefix in "$JSON_FORTRAN_DIR" "$HDF5_ROOT" "$NEKO_DIR"; do
    [[ -n "$prefix" ]] || continue
    for libdir in "$prefix/lib" "$prefix/lib64"; do
        [[ -d "$libdir" ]] || continue
        case ":${LD_LIBRARY_PATH:-}:" in
            *:"$libdir":*) ;;
            *) export LD_LIBRARY_PATH="$libdir${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}" ;;
        esac
    done
done
if [[ -n "${NEKO_DIR:-}" && -d "$NEKO_DIR/bin" ]]; then
    export PATH="$NEKO_DIR/bin:$PATH"
fi
# Retain a Python executable explicitly selected by the site configuration.
if [[ -z "${PYTHON_BIN:-}" && -n "${PYTHON_EXECUTABLE:-}" ]]; then
    export PYTHON_BIN="$PYTHON_EXECUTABLE"
fi
{
    printf 'NEKO_DIR=%s\nADIOS2_DIR=%s\nJSON_FORTRAN_DIR=%s\nHDF5_ROOT=%s\nPYTHON_BIN=%s\n' \
        "$NEKO_DIR" "$ADIOS2_DIR" "$JSON_FORTRAN_DIR" "$HDF5_ROOT" "${PYTHON_BIN:-<PATH>}"
    printf 'LD_LIBRARY_PATH=%s\n' "${LD_LIBRARY_PATH:-}"
} >>"$setup_log"
# Use the actual MPMD runtime preflight, not the build dependency functions.
mpmd_ensure_adios2_python "$MAIN_DIR" >>"$setup_log" 2>&1 || exit 1
mpmd_print_runtime_env >>"$setup_log" 2>&1
# Detect unresolved shared libraries once, before running sixteen cases.
check_shared_libraries() {
    local exe=$1 report
    if ! command -v ldd >/dev/null 2>&1; then return 0; fi
    report=$(ldd "$exe" 2>&1) || true
    printf '\nldd %s\n%s\n' "$exe" "$report" >>"$root/shared/runtime_setup.log"
    if grep -q 'not found' <<<"$report"; then
        echo "Unresolved shared libraries in $exe:" >&2
        grep 'not found' <<<"$report" >&2
        return 1
    fi
}
check_shared_libraries "$NEKO_BIN" || exit 1
if [[ ! -f "$TEMPLATE_DIR/box.nmsh" ]]; then
    mesh_tool=$(command -v genmeshbox) || { echo 'genmeshbox not found after environment setup.' >&2; exit 1; }
    check_shared_libraries "$mesh_tool" || exit 1
fi
trap - EXIT
exec 8>&-
printf 'Runtime validation passed. Log: %s/shared/runtime_setup.log\n' "$root"
if [[ -f "$TEMPLATE_DIR/box.nmsh" ]]; then
    cp --reflink=auto "$TEMPLATE_DIR/box.nmsh" "$root/shared/box.nmsh"
else
    (cd "$root/shared" && bash prepare.sh) >"$root/shared/genmeshbox.log" 2>&1 || {
        echo "Mesh generation failed: $root/shared/genmeshbox.log" >&2; tail -n 40 "$root/shared/genmeshbox.log" >&2; exit 1;
    }
fi
[[ -s "$root/shared/box.nmsh" ]] || { echo 'Missing generated mesh.' >&2; exit 1; }
{
    printf 'stage=%s\nT=%s\nouter=%s\nsource_executable=%s\nrepo=%s\nNEKO_RANKS=%s\nPY_RANKS=%s\n' \
        "$stage" "$T" "$outer" "$bin" "$MAIN_DIR" "$NEKO_RANKS" "$PY_RANKS"
    printf 'reference_output=%s\n' "${NEKO_ROM_POD_REFERENCE_OUTPUT:-default}"
    sha256sum "$root/shared/neko" "$root/shared/box.nmsh" "$root/shared/base.case"
    git -C "$MAIN_DIR" rev-parse HEAD 2>/dev/null || true
    git -C "$MAIN_DIR" status --short --untracked-files=no 2>/dev/null || true
} > "$root/provenance.txt"

# Use the standard existing MPMD script, not a second hand-written MPI launcher.
# Each case has an independent working directory and hence independent SST names.
# No cross-case restarting or old POD history files are copied.
printf 'id,rank,closure,inner,normalization,forgetting,status,exit_code,wall_seconds,outer_evaluations,completed_outer_groups,inner_updates,initial_FOM,last_FOM,change_percent,notes\n' > "$root/summary.csv"
failed=0
completed=0
while IFS=$'\t' read -r id rank closure inner p lam directory; do
    [[ "$id" != id ]] || continue
    case_dir="$root/$directory"
    cp "$root/shared/run.sh" "$root/shared/prepare.sh" "$case_dir/"
    chmod +x "$case_dir/run.sh" "$case_dir/prepare.sh"
    cp --reflink=auto "$root/shared/box.nmsh" "$case_dir/box.nmsh"
    # Existing launch path does not need the shared data symlink; give the case
    # its own data directory to prevent output collisions if any routine uses it.
    mkdir -p "$case_dir/data"
    printf '\n[%s] Starting %s\n' "$(date '+%F %T')" "$directory"
    start=$(date +%s)
    rc=0
    (
        cd "$case_dir"
        export NEKO_LOG_FILE="$case_dir/ROM_closure.log"
        export LOG_FILE="$case_dir/mpmd_ROM_closure.log"
        if [[ "$run_timeout" == 0 ]]; then
            bash ./run.sh "$case_dir/ROM_closure.case"
        else
            timeout --kill-after=60s "$run_timeout" bash ./run.sh "$case_dir/ROM_closure.case"
        fi
    ) </dev/null >"$case_dir/launcher.log" 2>&1 || rc=$?
    elapsed=$(( $(date +%s) - start ))
    if [[ "$rc" != 0 && ! -s "$case_dir/optimization_data.csv" ]]; then
        echo "Startup failure: $case_dir" >&2
        for f in launcher.log mpmd_ROM_closure.log; do
            if [[ -s "$case_dir/$f" ]]; then
                echo "--- $f (last 30 lines) ---" >&2
                tail -n 30 "$case_dir/$f" >&2
            fi
        done
    fi

    # Verify scientific execution, not just a zero MPI return code. In particular,
    # catch a silently ignored closure flag and an early stop before outer five.
    result=0
    "$python_cmd" - "$root" "$directory" "$id" "$rank" "$closure" "$inner" "$p" "$lam" "$outer" "$rc" "$elapsed" <<'PY' || result=$?
import csv, json, math, sys
from pathlib import Path
root = Path(sys.argv[1]); directory, cid, rank, closure, inner, p, lam = sys.argv[2:9]
outer, rc, elapsed = map(int, sys.argv[9:12]); inner=int(inner); rank=int(rank)
case = root/directory
notes=[]; status='PASS'; full={}; updates=set(); refs=set(); nonfinite=False
if rc:
    status='TIMEOUT' if rc in (124,137) else 'FAILED'
    notes.append(f'launcher exit {rc}')
try:
    with (case/'optimization_data.csv').open() as f:
        for row in csv.DictReader(f):
            phase=row['phase'].strip(); source=row['source'].strip()
            o=int(row['outer_iteration']); i=int(row['inner_iteration']); val=float(row['total_objective'])
            if not all(math.isfinite(float(row[k])) for k in ('total_objective','scalar_mixing','viscous_dissipation','brinkman_dissipation')):
                nonfinite=True
            if phase=='outer' and source=='full_order': full[o]=val
            if phase=='inner' and source=='rom':
                if i==0: refs.add(o)
                elif i>0: updates.add((o,i))
except (OSError, ValueError, TypeError, KeyError) as e:
    notes.append(f'CSV read: {e}')
    if status=='PASS': status='CHECK_FAILED'
expected=set(range(outer))
complete={o for o in expected if o in full and o in refs and all((o,i) in updates for i in range(1,inner+1))}
if nonfinite:
    notes.append('nonfinite objective')
    if status=='PASS': status='FAILED'
if complete!=expected:
    notes.append(f'completed {len(complete)}/{outer} outer groups')
    if status=='PASS': status='INCOMPLETE'
# Verify the fit actually ran, and that linear regression did not include history.
# The patched routine records use_history in each rom_memory_fit CSV.
for o in sorted(complete):
    try:
        fit=case/f'rom_memory_fit_outer_{o:04d}.csv'
        if closure=='none':
            if fit.exists(): raise ValueError('unexpected closure fit')
        else:
            with fit.open() as f:
                info={r['record'].strip():r['value'].strip() for r in csv.DictReader(f) if int(r['index'])==0}
            if int(float(info['use_history']))!=int(closure=='memory'):
                raise ValueError('wrong use_history flag')
            if not math.isfinite(float(info['relative_residual'])):
                raise ValueError('nonfinite fit residual')
        with (case/f'rom_output/outer_{o:03d}/basis_metadata.json').open() as f:
            m=json.load(f)
        for name in ('forward_stream','adjoint_stream'):
            if int(m[name]['n_modes'])!=rank: raise ValueError(f'{name} rank mismatch')
        if not math.isclose(float(m['adjoint_pod_normalization_exponent']),float(p)):
            raise ValueError('adjoint normalisation mismatch')
        if not math.isclose(float(m['forgetting_factor']),float(lam)):
            raise ValueError('forgetting factor mismatch')
    except (OSError, ValueError, TypeError, KeyError) as e:
        notes.append(f'outer {o}: {e}')
        if status=='PASS': status='CHECK_FAILED'
initial=full.get(0); last=full[max(full)] if full else None
change=(100*(last/initial-1)) if initial and last is not None and math.isfinite(initial) and math.isfinite(last) else None
fmt=lambda v: '' if v is None or not math.isfinite(v) else f'{v:.10g}'
with (root/'summary.csv').open('a',newline='') as f:
    csv.writer(f).writerow([cid,rank,closure,inner,p,lam,status,rc,elapsed,len(full),len(complete),len(updates),fmt(initial),fmt(last),fmt(change),'; '.join(notes)])
(case/'campaign_status.txt').write_text(f'{status}\nExit code: {rc}\nWall seconds: {elapsed}\n'+'\n'.join(notes)+'\n')
print(f'{cid}: {status}; {len(complete)}/{outer} outer groups; {elapsed}s; FOM {fmt(initial)} -> {fmt(last)}')
if notes: print('  '+'; '.join(notes))
raise SystemExit(0 if status=='PASS' else 1)
PY
    if [[ "$result" != 0 ]]; then failed=$((failed+1)); else completed=$((completed+1)); fi
    # Even on failure the case, logs and intermediate exports remain intact.
done < "$root/manifest.tsv"

printf '\nFinished: %s passed, %s failed/incomplete/check failed.\nSummary: %s/summary.csv\n' "$completed" "$failed" "$root"
if [[ "$stage" == smoke ]]; then
    echo 'Production is not started automatically. Review the smoke summary first.'
fi
[[ "$failed" == 0 ]]
