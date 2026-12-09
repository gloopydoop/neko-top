#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
BUILD_DIR=${1:-"${REPO_ROOT}/build"}
DIAGNOSTIC=${URANS_STATS_DIAGNOSTIC_BIN:-"${BUILD_DIR}/tests/rom_rugby_ball/ROM_rugby_ball_urans_window_stats_diagnostic"}
CASE_TEMPLATE="${REPO_ROOT}/examples/ROM_low_Re_mini/ROM_low_Re_mini.case"
MESH_TEMPLATE="${REPO_ROOT}/examples/ROM_low_Re_mini/box.nmsh"

if [ -n "${URANS_STATS_ENV_FILE:-}" ]; then
    source "${URANS_STATS_ENV_FILE}"
else
    source "${REPO_ROOT}/prepare.env"
fi
DIAGNOSTIC=$(realpath "${DIAGNOSTIC}")
export NEKO_DIR ADIOS2_DIR HDF5_DIR JSON_FORTRAN_DIR
export LD_LIBRARY_PATH="${ADIOS2_DIR}/lib:${HDF5_DIR}/lib:${JSON_FORTRAN_DIR}/lib:${LD_LIBRARY_PATH:-}"

cmake --build "${BUILD_DIR}" --target ROM_rugby_ball_urans_window_stats_diagnostic --parallel 2
test -x "${DIAGNOSTIC}"

TMP_ROOT=$(mktemp -d "${TMPDIR:-/tmp}/urans-window-stats.XXXXXX")
cleanup() {
    status=$?
    echo "Preserving URANS statistics fixture (status ${status}) at ${TMP_ROOT}"
}
trap cleanup EXIT

python3 - "${CASE_TEMPLATE}" "${MESH_TEMPLATE}" "${TMP_ROOT}" "${REPO_ROOT}" <<'PY'
import json
import os
import re
import shutil
import sys

repo = sys.argv[4]
sys.path.insert(0, os.path.join(repo, "scripts", "python"))
from urans_pod_state_recover_tools import strip_json_comments

template, mesh_template, root = sys.argv[1:4]
with open(template, encoding="utf-8") as handle:
    text = strip_json_comments(handle.read())
case = json.loads(re.sub(r",\s*([}\]])", r"\1", text))
case["case"]["time"] = {
    "start_time": 0.25,
    "end_time": 0.286,
    "timestep": 0.004,
}
case["state_recovery"] = {
    "type": "urans_pod",
    "batch_size": 2,
    "n_modes": 1,
    "dtype": "double",
    "window_duration": 0.012,
    "fit_eddy_viscosity": False,
    "scalar_closure": "off",
    "output_reconstruction": False,
    "write_modes": False,
}
shutil.copy2(mesh_template, os.path.join(root, "box.nmsh"))

for averaging, method in (("constant", "constant"),
                          ("piecewise", "piecewise_linear")):
    for kind, scalar in (("fluid", False), ("scalar", True)):
        config = json.loads(json.dumps(case))
        if not scalar:
            config["case"].pop("scalar", None)
            config["case"].pop("adjoint_scalar", None)
        if averaging == "piecewise":
            config["state_recovery"]["averaging_method"] = method
        config_path = os.path.join(root, f"{averaging}_{kind}.case")
        with open(config_path, "w", encoding="utf-8") as handle:
            json.dump(config, handle)

invalid_dt = json.loads(json.dumps(case))
invalid_dt["state_recovery"]["window_duration"] = 0.006
with open(os.path.join(root, "invalid_dt.case"), "w", encoding="utf-8") as handle:
    json.dump(invalid_dt, handle)

invalid_horizon = json.loads(json.dumps(case))
invalid_horizon["case"]["time"]["end_time"] = 0.270
with open(os.path.join(root, "invalid_horizon.case"), "w", encoding="utf-8") as handle:
    json.dump(invalid_horizon, handle)
PY

source "${REPO_ROOT}/scripts/mpmd_run_helpers.sh"
mpmd_ensure_runtime "${REPO_ROOT}"
export NEKO_STARTUP_DELAY=1
for ranks in "1 1" "2 2"; do
    read -r py_ranks neko_ranks <<<"${ranks}"
    for kind in constant_fluid constant_scalar piecewise_fluid piecewise_scalar; do
        timeout 120s bash -c '
            source "$1/scripts/mpmd_run_helpers.sh"
            mpmd_launch_shared "$2" "$3" "$4" "$5" "$6" "$7"
        ' _ "${REPO_ROOT}" \
            "${TMP_ROOT}/${kind}.case" \
            "${REPO_ROOT}/scripts/python/test_urans_window_stats_peer.py" \
            "${DIAGNOSTIC}" \
            "${py_ranks}" "${neko_ranks}" \
            "${TMP_ROOT}/${kind}_${py_ranks}_${neko_ranks}.log"
        grep -E 'production URANS statistics passed|ERROR|Error|Traceback' \
            "${TMP_ROOT}/${kind}_${py_ranks}_${neko_ranks}.log" || true
    done
done

for spec in \
    "invalid_dt|window_duration must be an integer number" \
    "invalid_horizon|final time must be a multiple of window_duration"; do
    name=${spec%%|*}
    expected=${spec#*|}
    log_file="${TMP_ROOT}/${name}.log"
    if NEKO_COMM_ID=0 NEKO_CTRL_PEER_ROOT=0 timeout 30s \
        mpirun -n 1 bash -c \
        'cd "$1" && exec "$2" "$3"' _ "${TMP_ROOT}" \
        "${DIAGNOSTIC}" "${TMP_ROOT}/${name}.case" \
        >"${log_file}" 2>&1; then
        echo "Expected ${name} configuration to fail validation" >&2
        exit 1
    fi
    if ! grep -Fq "${expected}" "${log_file}"; then
        cat "${log_file}" >&2
        echo "${name} failed without the expected validation diagnostic" >&2
        exit 1
    fi
    echo "Expected rejection verified: ${name}: ${expected}"

    mpmd_log="${TMP_ROOT}/${name}_2plus2.log"
    set +e
    timeout 30s bash -c '
        source "$1/scripts/mpmd_run_helpers.sh"
        mpmd_launch_shared "$2" "$3" "$4" 2 2 "$5"
    ' _ "${REPO_ROOT}" \
        "${TMP_ROOT}/${name}.case" \
        "${REPO_ROOT}/scripts/python/test_urans_window_stats_peer.py" \
        "${DIAGNOSTIC}" "${mpmd_log}"
    rc=$?
    set -e
    if [ "${rc}" -eq 124 ]; then
        echo "${name} collective validation hung until timeout" >&2
        exit 1
    fi
    if [ "${rc}" -eq 0 ]; then
        echo "${name} invalid config unexpectedly passed MPMD validation" >&2
        exit 1
    fi
    if ! grep -Fq "${expected}" "${mpmd_log}"; then
        cat "${mpmd_log}" >&2
        echo "${name} MPMD failed without the expected diagnostic" >&2
        exit 1
    fi
    echo "Expected 2+2 MPMD rejection completed with rc=${rc}: ${name}"
done

echo "Production URANS statistics checks passed in ${TMP_ROOT}"
