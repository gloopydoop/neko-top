#!/usr/bin/env python3
"""Neko/ADIOS2 peer for ROM modes, including opt-in URANS closure handoff."""

import sys

from mpi4py import MPI
from pod_state_recover import main as pod_main
from urans_pod_state_recover_tools import load_case_config


def main() -> None:
    if len(sys.argv) < 2:
        pod_main()
        return
    case = load_case_config(sys.argv[1])
    rom = case.get("optimization", {}).get("solver", {}).get("rom", {})
    urans_closure = rom.get("urans_closure", {}) if isinstance(rom, dict) else {}
    recovery_type = case.get("state_recovery", {}).get("type", "pod")
    mode = str(urans_closure.get("mode", "off")).strip().lower()
    if recovery_type == "urans_pod" and mode != "eddy":
        message = (
            "ROM peer with state_recovery.type=urans_pod requires explicit "
            "optimization.solver.rom.urans_closure.mode=eddy"
        )
        print(message, file=sys.stderr, flush=True)
        MPI.COMM_WORLD.Abort(2)
        raise RuntimeError(message)
    if mode == "eddy":
        from urans_pod_state_recover import main as urans_main

        urans_main()
        return
    pod_main()


if __name__ == "__main__":
    main()
