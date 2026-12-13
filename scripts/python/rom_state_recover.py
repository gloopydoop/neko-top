#!/usr/bin/env python3
"""Neko/ADIOS2 peer for ROM modes, including opt-in URANS closure handoff."""

import sys

from mpi4py import MPI
from pod_state_recover import main as pod_main
from urans_pod_state_recover_tools import load_case_config
from rom_config_tools import validate_rom_closures


def main() -> None:
    if len(sys.argv) < 2:
        pod_main()
        return
    case = load_case_config(sys.argv[1])
    rom = case.get("optimization", {}).get("solver", {}).get("rom", {})
    closures = (rom.get("closures", []) if isinstance(rom, dict) else [])
    has_urans_closure = "urans" in validate_rom_closures(closures)
    recovery_type = case.get("state_recovery", {}).get("type", "pod")
    if recovery_type == "urans_pod" and not has_urans_closure:
        message = (
            "ROM peer with state_recovery.type=urans_pod requires an active "
            "optimization.solver.rom.closures entry of type urans"
        )
        print(message, file=sys.stderr, flush=True)
        MPI.COMM_WORLD.Abort(2)
        raise RuntimeError(message)
    if has_urans_closure:
        from urans_pod_state_recover import main as urans_main

        urans_main()
        return
    pod_main()


if __name__ == "__main__":
    main()
