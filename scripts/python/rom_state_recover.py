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
    has_urans_closure = any(
        item["type"] == "urans" for item in validate_rom_closures(closures)
    )
    recovery_type = case.get("state_recovery", {}).get("type", "pod")
    # URANS-POD selects the window-averaged reference recovery algorithm.
    # Streaming optional turbulent-transport fields is a separate choice made
    # by the active closure list; the recovery algorithm also supports a
    # mean-only run with no closure payload.
    if recovery_type == "urans_pod" or has_urans_closure:
        from urans_pod_state_recover import main as urans_main

        urans_main()
        return
    pod_main()


if __name__ == "__main__":
    main()
