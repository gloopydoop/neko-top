#!/bin/bash -l

# Minimal LUMI-G smoke launch for the independent ROM_low_Re_mini case.
# One Neko GPU rank and one CPU-side Python ADIOS2 rank are enough to exercise
# scalar streaming, ROM assembly, reduced forward/backward integration and the
# engineering output path.  It is deliberately not a production optimisation.

#SBATCH --partition=small-g
#SBATCH --ntasks=2
#SBATCH --gpus-per-node=1
#SBATCH --cpus-per-task=2
#SBATCH --time=00:10:00
#SBATCH --open-mode=append
#SBATCH --output=rom_low_Re_mini.%j.out
#SBATCH --error=rom_low_Re_mini.%j.err

set -euo pipefail
example=${1:-ROM_low_Re_mini}
ml craype-accel-amd-gfx90a rocm
source functions.sh

export MPICH_GPU_SUPPORT_ENABLED=1
export MPICH_DMAPP_APP_IS_WORLD=1
export CASE_FILE=${CASE_FILE:-ROM_low_Re_mini.case}
export PYTHON_BIN=${PYTHON_BIN:-$(command -v python3 || command -v python)}
export PYTHON_SCRIPT=${PYTHON_SCRIPT:-${MAIN_DIR}/scripts/python/pod_state_recover.py}
export NEKO_RANKS=${NEKO_RANKS:-1}
export PY_RANKS=${PY_RANKS:-1}
export NEKO_STARTUP_DELAY=${NEKO_STARTUP_DELAY:-5}

run "$example"

# The launcher archives the run before returning.  Keep these checks small and
# fail the smoke job if the coupled ROM lifecycle did not produce its primary
# engineering evidence.  Neko's installed device layer has no portable
# memcpy-counter API, so the transfer line records the source-level ROM
# contract; a site profiler must supply runtime byte counts for acceptance.
result_dir="${RPATH}/${example}"
test -s "${result_dir}/optimization_data.csv"
grep -q '^outer,' "${result_dir}/optimization_data.csv"
grep -q '^inner,' "${result_dir}/optimization_data.csv"
if ! find "${result_dir}" -maxdepth 1 -name 'ROM_sensitivity_iter_*.f00000' -print -quit | grep -q .; then
    echo "ROM HIP smoke: sensitivity field was not archived" >&2
    exit 1
fi
printf '%s\n' \
    'ROM HIP smoke: scalar/forward/backward lifecycle passed output checks' \
    'ROM HIP smoke: inner_rom_mma mesh-sized H2D=0, D2H=0 by ROM source contract' \
    'ROM HIP smoke: runtime memcpy bytes require the site profiler (not available in this script)' \
    "ROM HIP smoke: artifacts=${result_dir}"
