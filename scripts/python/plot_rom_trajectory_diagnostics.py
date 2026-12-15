#!/usr/bin/env python3
"""Plot POD references projected into the active ROM spaces against ROM histories."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read_history(path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader)
        rows = np.asarray([[float(value) for value in row] for row in reader])
    if rows.ndim != 2 or rows.shape[1] != len(header):
        raise ValueError(f"malformed trajectory history: {path}")
    return rows[:, 1], rows[:, 2:], header[2:]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outer_dir", type=Path, help="rom_output/outer_NNN")
    parser.add_argument("--inner", type=int, default=0)
    parser.add_argument("--output", type=Path, default=None)
    args = parser.parse_args()
    outer = args.outer_dir
    metadata_path = outer / "trajectory_diagnostics_metadata.json"
    if not metadata_path.is_file():
        raise FileNotFoundError(f"missing {metadata_path}; run the trajectory projection tool")
    with metadata_path.open(encoding="utf-8") as handle:
        metadata = json.load(handle)
    if metadata.get("status") != "exact_original_POD_to_active_ROM_projection":
        raise ValueError(f"unsupported or unavailable diagnostic status: {metadata.get('status')}")

    fig, axes = plt.subplots(2, 2, figsize=(13, 8), squeeze=False)
    for row, family in enumerate(("forward", "adjoint")):
        reference_path = outer / f"{family}_pod_in_rom_basis.csv"
        rom_path = outer / f"{family}_coefficients_inner_{args.inner:03d}.csv"
        if not reference_path.is_file() or not rom_path.is_file():
            axes[row, 0].set_visible(False)
            axes[row, 1].set_visible(False)
            continue
        ref_t, ref, ref_names = read_history(reference_path)
        rom_t, rom, rom_names = read_history(rom_path)
        if ref.shape[1] != rom.shape[1]:
            raise ValueError(f"{family} projected and integrated ranks differ")
        axis = axes[row, 0]
        for mode, name in enumerate(ref_names):
            axis.plot(ref_t, ref[:, mode], "--", label=f"POD projection {name}")
            axis.plot(rom_t, rom[:, mode], "-", label=f"ROM {rom_names[mode]}")
        axis.set_title(f"{family.capitalize()} coefficients in active ROM basis")
        axis.set_xlabel("physical forward time")
        axis.grid(True, alpha=0.25)
        if ref.shape[1] <= 4:
            axis.legend(fontsize="small", ncols=2)

        error_axis = axes[row, 1]
        rep_path = outer / f"{family}_representation_error.csv"
        dyn_path = outer / f"{family}_dynamical_error_inner_{args.inner:03d}.csv"
        if rep_path.is_file():
            t, rep, _ = read_history(rep_path)
            error_axis.plot(t, rep[:, 0], label="representation error")
        if dyn_path.is_file():
            t, dyn, _ = read_history(dyn_path)
            error_axis.plot(t, dyn[:, 0], label="dynamical error")
        error_axis.set_title(f"{family.capitalize()} mass-norm errors")
        error_axis.set_xlabel("physical forward time")
        error_axis.grid(True, alpha=0.25)
        error_axis.legend(fontsize="small")

    fig.suptitle(
        f"outer {metadata.get('outer_reference_iteration')} · "
        f"basis revision {metadata.get('active_basis_revision')} · "
        f"inner {args.inner}; adjoint scale={metadata.get('adjoint_amplitude_conversion')}"
    )
    fig.tight_layout()
    output = args.output or outer / f"trajectory_diagnostics_inner_{args.inner:03d}.png"
    fig.savefig(output, dpi=160)
    print(output)


if __name__ == "__main__":
    main()
