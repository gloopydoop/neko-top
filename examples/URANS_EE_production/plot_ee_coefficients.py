#!/usr/bin/env python3
"""Plot production E:E ROM coefficients against POD references.

Run from the case directory after an ordinary MPMD evaluation:
  python plot_ee_coefficients.py rom_output/outer_000

The only spatial comparison data are the small T_F/T_A maps exported by
Neko.  This script never reads diagnostic logs or rank-local basis shards.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read_csv(path: Path) -> tuple[np.ndarray, np.ndarray, list[str]]:
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle))
    if len(rows) < 2:
        raise ValueError(f"{path} has no data rows")
    header = rows[0]
    data = np.asarray([[float(value) for value in row] for row in rows[1:]], dtype=float)
    if header[0] == "step":
        return data[:, 1], data[:, 2:], header[2:]
    return data[:, 0], data[:, 1:], header[1:]


def matrix(path: Path) -> np.ndarray:
    return np.loadtxt(path, delimiter=",")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("outer", type=Path, help="rom_output/outer_NNN directory")
    parser.add_argument("--forward-pod", type=Path, help="forward POD coefficient CSV")
    parser.add_argument("--adjoint-pod", type=Path, help="adjoint POD coefficient CSV")
    parser.add_argument("--output", type=Path, help="output image (default: outer/ee_coefficients.png)")
    args = parser.parse_args()

    outer = args.outer.resolve()
    case_dir = outer.parent.parent
    f_pod_path = args.forward_pod or case_dir / "pod_time_coeffs.csv"
    a_pod_path = args.adjoint_pod or case_dir / f"adjoint_pod_time_coeffs_{outer.name}.csv"
    f_rom_path = outer / "forward_coefficients_inner_000.csv"
    a_rom_path = outer / "adjoint_coefficients_inner_000.csv"
    reduced = outer / "reduced_system"
    required = [f_pod_path, a_pod_path, f_rom_path, a_rom_path,
                reduced / "T_F.csv", reduced / "T_A.csv", reduced / "metadata.json"]
    missing = [str(path) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("missing production outputs:\n  " + "\n  ".join(missing))

    with (reduced / "metadata.json").open() as handle:
        metadata = json.load(handle)
    nf = int(metadata["forward_retained_rank"])
    na = int(metadata["adjoint_retained_rank"])
    tf, ta = matrix(reduced / "T_F.csv"), matrix(reduced / "T_A.csv")
    tpf, cpf, _ = read_csv(f_pod_path)
    tpa, cpa, _ = read_csv(a_pod_path)
    tfwd, cfwd, f_labels = read_csv(f_rom_path)
    tadj, cadj, a_labels = read_csv(a_rom_path)
    if tf.shape != (cfwd.shape[1], cpf.shape[1]) or ta.shape != (cfwd.shape[1], cpa.shape[1]):
        raise ValueError("T_F/T_A dimensions do not match the POD and ROM coefficient files")
    if nf + na > cfwd.shape[1] or cadj.shape[1] != cfwd.shape[1]:
        raise ValueError("coefficient dimensions do not match E:E family ranks")

    refs = [tf @ cpf.T, ta @ cpa.T]
    ref_times = [tpf, tpa]
    families = [("Forward POD family", slice(0, nf)),
                ("Adjoint POD family", slice(nf, nf + na))]
    roms = [("Forward ROM", tfwd, cfwd, f_labels),
            ("Adjoint ROM", tadj, cadj, a_labels)]
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex="col", squeeze=False)
    for row, (family_name, family_slice) in enumerate(families):
        for col, (solution_name, time, values, labels) in enumerate(roms):
            ax = axes[row, col]
            # Columns identify the integrated solution and its matching POD
            # reference; rows select the forward/adjoint coordinates within E.
            ref_time = ref_times[col]
            ref = refs[col][family_slice, :]
            rom = values[:, family_slice].T
            if ref.shape[0] != rom.shape[0]:
                raise ValueError(f"{family_name} block has inconsistent retained rank")
            for mode in range(ref.shape[0]):
                ax.plot(ref_time, ref[mode], "--", linewidth=1.5,
                        label=f"POD {mode + 1}" if col == 0 else None)
                ax.plot(time, rom[mode], "-", linewidth=1.4,
                        label=f"ROM {mode + 1}" if col == 0 else None)
            ax.set_title(f"{family_name}: {solution_name}")
            ax.grid(True, alpha=0.25)
            ax.set_ylabel("coefficient")
        axes[row, 0].legend(fontsize="small", ncol=2)
    axes[1, 0].set_xlabel("time")
    axes[1, 1].set_xlabel("time")
    fig.tight_layout()
    output = args.output or outer / "ee_coefficients.png"
    fig.savefig(output, dpi=180)
    print(output)


if __name__ == "__main__":
    main()
