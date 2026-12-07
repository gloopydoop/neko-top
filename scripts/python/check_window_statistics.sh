#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
cd "${REPO_ROOT}"

python3 -m unittest tests.python.test_urans_pod_window_statistics -v
python3 -m py_compile \
    scripts/python/window_statistics.py \
    scripts/python/urans_pod_state_recover.py \
    scripts/python/urans_pod_state_recover_tools.py \
    tests/python/test_urans_pod_window_statistics.py
