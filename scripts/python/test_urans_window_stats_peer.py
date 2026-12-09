#!/usr/bin/env python3
"""MPI peer for the production Fortran URANS window-statistics diagnostic.

Run only under the repository's MPMD launcher. It receives the actual Neko
ADIOS records and compares them with independently batched population moments.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from mpi4py import MPI
from pysemtools.io.adios2.stream import DataStreamer

from neko_communicator import (
    CtrlClient,
    MODE_FORWARD,
    MODE_IDLE,
    MODE_STOP,
    PHASE_FWD_RUNNING,
    PHASE_FWD_INITIAL,
    PHASE_INIT,
    get_peer_root,
    make_local_comm,
)


HIGH_BASE = np.array([1.0e4, -2.0e4, 3.0e4, -4.0e4])
HIGH_DELTA = np.array([
    [-0.5, 0.0, 0.5],
    [-0.5, 0.0, 0.5],
    [-0.25, 0.0, 0.25],
    [-0.5, 0.0, 0.5],
])
MODERATE_BASE = np.array([10.0, 4.0, -2.0, 7.0])
MODERATE_DELTA = np.array([
    [-2.0, 0.0, 2.0],
    [1.0, -2.0, 1.0],
    [0.0, 1.0, -1.0],
    [-1.0, 2.0, -1.0],
])
CONSTANT_BASE = np.array([6.0, -3.0, 2.0, 11.0])
SLOPES = np.array([0.4, -0.3, 0.2, 0.5])
INITIAL_BASES = np.array([
    [101.0, 202.0, 303.0, 404.0],
    [111.0, 212.0, 313.0, 414.0],
    [121.0, 222.0, 323.0, 424.0],
])


def expected_record(
    window: int, scalar: bool, piecewise: bool, xcoord: np.ndarray
) -> list[np.ndarray]:
    q = np.asarray(xcoord, dtype=np.float64).reshape(-1) - 0.5
    if window == 0:
        base, delta, slopes = HIGH_BASE, HIGH_DELTA, SLOPES
    elif window == 1:
        base, delta, slopes = MODERATE_BASE, MODERATE_DELTA, SLOPES
    else:
        base = CONSTANT_BASE
        delta = np.zeros((4, 3))
        slopes = np.zeros(4)
    amplitude = 1.0 + 0.2 * q
    means = (
        base[:, None]
        + delta.mean(axis=1)[:, None] * amplitude[None, :]
        + slopes[:, None] * q[None, :]
    )
    alphas = np.arange(1, 4, dtype=np.float64) / 3.0
    samples = (
        base[:, None, None]
        + delta[:, :, None] * amplitude[None, None, :]
        + slopes[:, None, None] * q[None, None, :]
    )
    fluctuations = (
        delta - delta.mean(axis=1)[:, None]
    ).transpose(1, 0)[:, :, None] * amplitude[None, None, :]
    u, v, w = fluctuations[:, :3, :].transpose(1, 0, 2)
    result = [means[0], means[1], means[2]]
    result.extend([
        np.mean(u * u, axis=0), np.mean(v * v, axis=0),
        np.mean(w * w, axis=0), np.mean(u * v, axis=0),
        np.mean(u * w, axis=0), np.mean(v * w, axis=0),
    ])
    if scalar:
        theta = fluctuations[:, 3, :]
        result = list(means) + result[3:]
        result.extend(
            [np.mean(u * theta, axis=0), np.mean(v * theta, axis=0),
             np.mean(w * theta, axis=0), np.mean(theta * theta, axis=0)]
        )
    if piecewise:
        centered_samples = samples - samples.mean(axis=1, keepdims=True)
        alpha_cov = np.mean(
            centered_samples * (alphas - alphas.mean())[None, :, None], axis=1
        )
        result.extend(alpha_cov[: 4 if scalar else 3])
    return result


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_urans_window_stats_peer.py CASE")
    case_name = Path(sys.argv[1]).stem
    scalar = case_name.endswith("scalar")
    piecewise = case_name.startswith("piecewise")
    world = MPI.COMM_WORLD
    comm = make_local_comm(world)
    rank = comm.Get_rank()
    ds = DataStreamer(comm)

    # The stream starts with mesh coordinates, physical initial fields, then
    # the fixed mean lift used by the ROM path.
    initial_count = 4 if scalar else 3
    xcoord = np.asarray(ds.recieve(), dtype=np.float64)
    for _ in range(2 + 2 * initial_count):
        ds.recieve()

    ctrl = CtrlClient(world, get_peer_root(), debug=False) if rank == 0 else None
    records: list[tuple[int, float, list[np.ndarray]]] = []
    initial_events = 0
    while True:
        if rank == 0:
            state = ctrl.read_state()
        else:
            state = None
        mode, phase, step, center = comm.bcast(state, root=0)
        if mode == MODE_STOP:
            break
        if mode == MODE_IDLE and phase == PHASE_INIT:
            continue
        if mode == MODE_FORWARD and phase == PHASE_FWD_INITIAL:
            if step != 0 or center != 0.0:
                raise AssertionError(
                    f"initial knot must carry relative time zero, got {state}"
                )
            fields = [
                np.asarray(ds.recieve(), dtype=np.float64)
                for _ in range(initial_count)
            ]
            if initial_events >= len(INITIAL_BASES):
                raise AssertionError("received too many initial-knot events")
            for component, field in enumerate(fields):
                np.testing.assert_allclose(
                    field,
                    INITIAL_BASES[initial_events, component],
                    rtol=0.0,
                    atol=1e-12,
                    err_msg=f"initial knot {initial_events}, field {component}",
                )
            initial_events += 1
            continue
        if mode != MODE_FORWARD or phase != PHASE_FWD_RUNNING:
            raise RuntimeError(f"unexpected diagnostic control state: {state}")
        count = (4 if scalar else 3) + 6 + (4 if scalar else 0)
        if piecewise:
            count += 3 + int(scalar)
        fields = [np.asarray(ds.recieve(), dtype=np.float64) for _ in range(count)]
        comm.Barrier()
        records.append((step, center, fields))

    base_count = 14 if scalar else 9
    expected_count = base_count + (3 + int(scalar) if piecewise else 0)
    if len(records) != 3:
        raise AssertionError(f"expected 3 windows, got {len(records)}")
    if piecewise and initial_events != 3:
        raise AssertionError(f"expected 3 refreshed initial knots, got {initial_events}")
    if not piecewise and initial_events:
        raise AssertionError("constant averaging unexpectedly emitted initial knots")
    for window, (step, center, fields) in enumerate(records):
        if step != 3:
            raise AssertionError(f"reset should restart POD step count at 3, got {step}")
        if len(fields) != expected_count:
            raise AssertionError(f"expected {expected_count} fields, got {len(fields)}")
        np.testing.assert_allclose(center, 0.006 + 0.012 * window, rtol=0.0, atol=1e-14)
        expected = expected_record(window, scalar, piecewise, xcoord)
        for field_index, (field, reference) in enumerate(zip(fields, expected)):
            np.testing.assert_allclose(
                field,
                reference.reshape(field.shape),
                # Large means are near 1e5--4e5 while fluctuations are below
                # one; allow small input-rounding differences, not a population
                # vs sample covariance or field-order error.
                rtol=0.0,
                atol=5e-11,
                err_msg=f"window {window}, wire field {field_index}",
            )
        stress_offset = 4 if scalar else 3
        stress = np.zeros((3, 3, fields[0].size), dtype=np.float64)
        stress[0, 0] = fields[stress_offset]
        stress[1, 1] = fields[stress_offset + 1]
        stress[2, 2] = fields[stress_offset + 2]
        stress[0, 1] = stress[1, 0] = fields[stress_offset + 3]
        stress[0, 2] = stress[2, 0] = fields[stress_offset + 4]
        stress[1, 2] = stress[2, 1] = fields[stress_offset + 5]
        minimum_eigenvalue = float(np.min(np.linalg.eigvalsh(
            np.moveaxis(stress, (0, 1), (-2, -1))
        )))
        if minimum_eigenvalue < -5.0e-11:
            raise AssertionError(
                f"window {window} emitted non-PSD stress: {minimum_eigenvalue}"
            )
        if scalar and float(np.min(fields[-1])) < -5.0e-11:
            raise AssertionError(f"window {window} emitted negative scalar variance")

    if rank == 0:
        print(
            f"production URANS statistics passed: scalar={scalar}, "
            f"piecewise={piecewise}, "
            f"windows={len(records)}, payload_fields={expected_count}",
            flush=True,
        )
    if ctrl is not None:
        ctrl.close()


if __name__ == "__main__":
    main()
