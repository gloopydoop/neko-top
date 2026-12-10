#!/usr/bin/env python3
"""Generate enriched-ROM coefficient and outside-family plots for this case.

Run with no arguments from the simulation case directory. The script discovers
``rom_output`` there (or beside this example) and writes both own-family and
full-enriched POD reference figures into that output directory.
"""
from __future__ import annotations

from pathlib import Path
import sys


EXAMPLE_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXAMPLE_DIR.parents[1]


def _is_rom_output(path: Path) -> bool:
    return path.is_dir() and any(
        (outer / "reduced_system" / "family_indices.csv").is_file()
        for outer in path.glob("outer_[0-9][0-9][0-9]")
    )


def _find_rom_output() -> Path:
    cwd = Path.cwd().resolve()
    candidates = (
        cwd / "rom_output",
        cwd,
        EXAMPLE_DIR / "rom_output",
    )
    for candidate in candidates:
        if _is_rom_output(candidate):
            return candidate
    raise SystemExit(
        "No completed ROM output found. Run this script from the simulation "
        "case directory containing rom_output/outer_NNN, or place rom_output/ "
        "beside examples/ROM_low_Re_mini."
    )


def _latest_completed_outer(output_root: Path) -> Path:
    outers = [
        path for path in output_root.glob("outer_[0-9][0-9][0-9]")
        if (path / "reduced_system" / "family_indices.csv").is_file()
        and any(path.glob("forward_coefficients_inner_*.csv"))
    ]
    if not outers:
        raise SystemExit(f"No completed ROM coefficient histories found under {output_root}")
    return max(outers, key=lambda path: int(path.name.rsplit("_", 1)[1]))


def main() -> None:
    output_root = _find_rom_output()
    outer = _latest_completed_outer(output_root)
    backend_dir = REPO_ROOT / "scripts" / "python"
    sys.path.insert(0, str(backend_dir))
    from plot_enriched_coefficients import main as plot_main

    references = []
    for reference, suffix, filename in (
        ("own", "pod_projection", "enriched_own_family.png"),
        ("enriched", "enriched_pod_projection", "enriched_full_pod.png"),
    ):
        if all((outer / f"{family}_{suffix}.csv").is_file()
               for family in ("forward", "adjoint")):
            references.append((reference, filename))
    if not references:
        # Keep the usual output filenames fresh, but the plot title clearly
        # states that these are ODE-only because this run lacks POD projections.
        references.extend((
            ("own", "enriched_own_family.png"),
            ("enriched", "enriched_full_pod.png"),
        ))

    for reference, filename in references:
        plot_main(
            [
                "--outer-dir",
                str(outer),
                "--pod-reference",
                reference,
                "--output",
                str(output_root / filename),
            ]
        )
    print(f"Plotted {outer.name}; saved coefficient figures under {output_root}")


if __name__ == "__main__":
    main()
