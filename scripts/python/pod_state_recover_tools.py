#!/usr/bin/env python3

import json
import csv
import argparse
import os
import re
import glob
import hashlib
import shutil
from dataclasses import dataclass
from typing import Optional

import numpy as np

try:
    from statistical_closure import reynolds_stress, fit_scalar_gammat
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .statistical_closure import reynolds_stress, fit_scalar_gammat
try:
    from rom_config_tools import (
        resolve_rom_config,
    )
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .rom_config_tools import (
        resolve_rom_config,
    )
from mpi4py import MPI

try:
    from recycled_pod_tools import DistributedPODFactors, update_exponential_history
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .recycled_pod_tools import DistributedPODFactors, update_exponential_history

from pysemtools.datatypes.msh import Mesh
from pysemtools.io.adios2.stream import DataStreamer
from pysemtools.io.hdf.vtkhdf import VTKHDFFile
from pysemtools.io.utils import get_fld_from_ndarray
from pysemtools.io.wrappers import write_data
from pysemtools.rom.io_help import IoHelp
from pysemtools.rom.pod import POD

DEBUG = False


class PodReferenceLayoutError(ValueError):
    """The local POD shard and active Neko basis use different partitions."""


# The fixed floor is expressed in the global coupled mass norm. It prevents
# near-zero snapshots from receiving an unbounded amplitude weight and, unlike
# a trajectory-relative threshold, is independent of snapshot ordering.
ADJOINT_POD_NORM_FLOOR = float(np.sqrt(np.finfo(np.float64).eps))


def mass_weighted_snapshot_norm(
    comm: MPI.Comm,
    fields: list[np.ndarray],
    bm: np.ndarray,
    field_metric_weights: list[float] | tuple[float, ...],
) -> float:
    """Return the global coupled SEM mass norm of one physical snapshot."""

    mass = np.asarray(bm, dtype=np.float64).reshape(-1)
    local_valid = (
        bool(np.all(np.isfinite(mass)) and np.all(mass > 0.0))
        and len(fields) == len(field_metric_weights)
        and bool(fields)
    )
    local_max = 0.0
    for field, weight in zip(fields, field_metric_weights):
        try:
            values = np.asarray(field, dtype=np.float64).reshape(-1)
        except (TypeError, ValueError):
            local_valid = False
            continue
        if values.size != mass.size:
            local_valid = False
        if not np.isfinite(weight) or weight <= 0.0:
            local_valid = False
        if np.any(~np.isfinite(values)):
            local_valid = False
        elif values.size:
            local_max = max(local_max, float(np.max(np.abs(values))))
    # Agree on malformed input before any rank enters a later collective.
    if not comm.allreduce(int(local_valid), op=MPI.MIN):
        raise ValueError("snapshot fields, mass, or metric weights are invalid")
    global_max = float(comm.allreduce(local_max, op=MPI.MAX))
    if global_max == 0.0:
        return 0.0
    local_scaled_norm2 = 0.0
    for field, weight in zip(fields, field_metric_weights):
        scaled = np.asarray(field, dtype=np.float64).reshape(-1) / global_max
        local_scaled_norm2 += float(weight) * float(np.dot(mass, scaled * scaled))
    global_scaled_norm2 = float(comm.allreduce(local_scaled_norm2, op=MPI.SUM))
    result = global_max * float(np.sqrt(max(global_scaled_norm2, 0.0)))
    if not np.isfinite(result):
        raise ValueError("global coupled mass norm is not finite")
    return result


def adjoint_pod_snapshot_scale(
    norm: float,
    exponent: float,
    epsilon: float = ADJOINT_POD_NORM_FLOOR,
) -> float:
    """Return the divisor max(norm, epsilon)**exponent for one snapshot."""

    if not np.isfinite(norm) or norm < 0.0:
        raise ValueError("snapshot norm must be finite and nonnegative")
    if not np.isfinite(exponent) or exponent < 0.0:
        raise ValueError("adjoint POD normalization exponent must be finite and nonnegative")
    if not np.isfinite(epsilon) or epsilon <= 0.0:
        raise ValueError("adjoint POD normalization floor must be finite and positive")
    scale = float(max(norm, epsilon) ** exponent)
    if not np.isfinite(scale) or scale <= 0.0:
        raise ValueError("adjoint POD snapshot divisor is not finite and positive")
    return scale


def restore_physical_pod_coefficients(
    coefficient_data: np.ndarray, snapshot_scales: list[float] | np.ndarray
) -> np.ndarray:
    """Undo per-snapshot POD amplitude scaling in exported physical coefficients."""

    data = np.asarray(coefficient_data, dtype=np.float64)
    scales = np.asarray(snapshot_scales, dtype=np.float64).reshape(-1)
    if data.ndim != 2 or data.shape[0] != scales.size:
        raise ValueError(
            "coefficient rows and per-snapshot divisors must have identical lengths"
        )
    if np.any(~np.isfinite(scales)) or np.any(scales <= 0.0):
        raise ValueError("snapshot divisors must be finite and positive")
    physical = np.array(data, copy=True)
    if physical.shape[1] > 1:
        physical[:, 1:] *= scales[:, None]
    return physical


def write_adjoint_pod_normalization(
    comm: MPI.Comm,
    times: list[float],
    norms: list[float],
    scales: list[float],
    file_name: str,
) -> None:
    """Write the exact per-snapshot mass norms and POD divisors used."""

    if comm.Get_rank() != 0:
        return
    if not (len(times) == len(norms) == len(scales)):
        raise ValueError("normalization times, norms, and divisors must align")
    data = np.column_stack((times, norms, scales))
    np.savetxt(
        file_name,
        data,
        delimiter=",",
        header="t,mass_norm,pod_divisor",
        comments="",
    )


def spatial_layout_fingerprint(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> str:
    """Hash rank-local streamed coordinates and shape to bind factors to a mesh ordering."""

    arrays = [np.asarray(value, dtype="<f8") for value in (x, y, z)]
    if arrays[0].shape != arrays[1].shape or arrays[0].shape != arrays[2].shape:
        raise ValueError("streamed x/y/z coordinate shapes do not match")
    digest = hashlib.sha256()
    for array in arrays:
        contiguous = np.ascontiguousarray(array)
        digest.update(np.asarray(contiguous.shape, dtype="<i8").tobytes())
        digest.update(contiguous.tobytes())
    return digest.hexdigest()


def distributed_weighted_projection(
    comm: MPI.Comm,
    local_states: np.ndarray,
    local_basis: np.ndarray,
    local_weights: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Project locally owned state rows onto a distributed weighted basis.

    ``local_states`` has shape ``(local_rows, snapshots)`` and
    ``local_basis`` has shape ``(local_rows, rank)``.  Only the small Gram,
    right-hand-side, and norm contractions are reduced; no spatial basis or
    state is gathered.  The returned residual and state norms are global.
    """

    states = np.asarray(local_states, dtype=np.float64)
    basis = np.asarray(local_basis, dtype=np.float64)
    weights = np.asarray(local_weights, dtype=np.float64).reshape(-1)
    if states.ndim != 2 or basis.ndim != 2:
        raise ValueError("projection states and basis must be two-dimensional")
    if states.shape[0] != weights.size or basis.shape[0] != weights.size:
        raise ValueError(
            "projection local row mismatch: "
            f"states={states.shape}, basis={basis.shape}, weights={weights.shape}"
        )
    if states.shape[1] < 1 or basis.shape[1] < 1:
        raise ValueError("projection requires at least one state and basis mode")
    if (np.any(~np.isfinite(states)) or np.any(~np.isfinite(basis))
            or np.any(~np.isfinite(weights)) or np.any(weights <= 0.0)):
        raise ValueError("projection inputs must be finite and weights positive")

    local_gram = basis.T @ (weights[:, None] * basis)
    local_rhs = basis.T @ (weights[:, None] * states)
    local_state_norm2 = np.einsum("ij,ij->j", states, weights[:, None] * states)
    gram = np.empty_like(local_gram)
    rhs = np.empty_like(local_rhs)
    state_norm2 = np.empty_like(local_state_norm2)
    comm.Allreduce(local_gram, gram, op=MPI.SUM)
    comm.Allreduce(local_rhs, rhs, op=MPI.SUM)
    comm.Allreduce(local_state_norm2, state_norm2, op=MPI.SUM)
    try:
        coordinates = np.linalg.solve(gram, rhs)
    except np.linalg.LinAlgError as exc:
        raise ValueError("active projection basis Gram matrix is singular") from exc

    residual = states - basis @ coordinates
    local_residual_norm2 = np.einsum(
        "ij,ij->j", residual, weights[:, None] * residual
    )
    residual_norm2 = np.empty_like(local_residual_norm2)
    comm.Allreduce(local_residual_norm2, residual_norm2, op=MPI.SUM)
    return coordinates, np.sqrt(np.maximum(residual_norm2, 0.0)), np.sqrt(
        np.maximum(state_norm2, 0.0)
    )


def project_pod_coefficients_from_gram(
    rom_gram: np.ndarray,
    pod_to_rom_overlap: np.ndarray,
    pod_gram: np.ndarray,
    pod_coefficients: np.ndarray,
    *,
    amplitude_scale: float = 1.0,
    rom_lift_offset: np.ndarray | None = None,
    pod_lift_overlap: np.ndarray | None = None,
    lift_difference_norm2: float = 0.0,
    return_coordinate_map: bool = False,
) -> tuple[np.ndarray, np.ndarray] | tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Project a POD coefficient history using compact metric products.

    No spatial trajectory is reconstructed.  The ROM Gram factorization is
    reused for every snapshot by one multi-RHS solve.
    """
    gram = np.asarray(rom_gram, dtype=np.float64)
    overlap = np.asarray(pod_to_rom_overlap, dtype=np.float64)
    source_gram = np.asarray(pod_gram, dtype=np.float64)
    coefficients = np.asarray(pod_coefficients, dtype=np.float64)
    if (gram.ndim != 2 or gram.shape[0] != gram.shape[1]
            or overlap.shape != (gram.shape[0], source_gram.shape[0])
            or source_gram.ndim != 2 or source_gram.shape[0] != source_gram.shape[1]
            or coefficients.ndim != 2 or coefficients.shape[1] != source_gram.shape[0]):
        raise ValueError("POD-to-ROM Gram and coefficient shapes do not agree")
    if (not np.isfinite(amplitude_scale) or amplitude_scale == 0.0
            or not np.isfinite(lift_difference_norm2) or lift_difference_norm2 < 0.0):
        raise ValueError("trajectory projection amplitude or lift norm is invalid")
    offset = (np.zeros(gram.shape[0]) if rom_lift_offset is None
              else np.asarray(rom_lift_offset, dtype=np.float64).reshape(-1))
    pod_offset = (np.zeros(source_gram.shape[0]) if pod_lift_overlap is None
                  else np.asarray(pod_lift_overlap, dtype=np.float64).reshape(-1))
    if offset.size != gram.shape[0] or pod_offset.size != source_gram.shape[0]:
        raise ValueError("trajectory projection lift offsets have incompatible shapes")
    physical_coefficients = amplitude_scale * coefficients
    rhs = physical_coefficients @ overlap.T + offset[None, :]
    try:
        if return_coordinate_map:
            solved = np.linalg.solve(
                gram,
                np.concatenate((rhs.T, amplitude_scale * overlap, offset[:, None]), axis=1),
            )
            projected = solved[:, :rhs.shape[0]].T
            coordinate_map = solved[:, rhs.shape[0]:rhs.shape[0] + overlap.shape[1]]
            lift_coordinates = solved[:, -1]
        else:
            projected = np.linalg.solve(gram, rhs.T).T
    except np.linalg.LinAlgError as exc:
        raise ValueError("active ROM Gram matrix is singular") from exc
    state_norm2 = np.einsum(
        "ti,ij,tj->t", physical_coefficients, source_gram, physical_coefficients
    )
    state_norm2 += 2.0 * (physical_coefficients @ pod_offset)
    state_norm2 += lift_difference_norm2
    projection_norm2 = np.einsum("ti,ti->t", rhs, projected)
    residual2 = state_norm2 - projection_norm2
    tolerance = 512.0 * np.finfo(np.float64).eps * np.maximum(1.0, state_norm2)
    if np.any(residual2 < -tolerance):
        raise ValueError("projection residual norm is materially negative")
    residual = np.sqrt(np.maximum(residual2, 0.0))
    if return_coordinate_map:
        return projected, residual, coordinate_map, lift_coordinates
    return projected, residual


def trajectory_dynamical_error(
    reference_times: np.ndarray,
    reference_coefficients: np.ndarray,
    rom_times: np.ndarray,
    rom_coefficients: np.ndarray,
    rom_gram: np.ndarray,
) -> np.ndarray:
    """Interpolate ROM coordinates at reference times and compute M norms."""
    tref = np.asarray(reference_times, dtype=np.float64).reshape(-1)
    cref = np.asarray(reference_coefficients, dtype=np.float64)
    trom = np.asarray(rom_times, dtype=np.float64).reshape(-1)
    crom = np.asarray(rom_coefficients, dtype=np.float64)
    gram = np.asarray(rom_gram, dtype=np.float64)
    if (cref.ndim != 2 or crom.ndim != 2 or cref.shape[0] != tref.size
            or crom.shape != (trom.size, gram.shape[0])
            or cref.shape[1] != gram.shape[0] or tref.size < 1 or trom.size < 2):
        raise ValueError("trajectory histories have incompatible dimensions")
    if np.any(np.diff(trom) <= 0.0):
        raise ValueError("ROM trajectory times must be strictly increasing")
    if tref[0] < trom[0] - 1e-12 or tref[-1] > trom[-1] + 1e-12:
        raise ValueError("POD reference times extend beyond the ROM trajectory")
    sampled = np.column_stack([
        np.interp(tref, trom, crom[:, mode]) for mode in range(crom.shape[1])
    ])
    delta = cref - sampled
    error2 = np.einsum("ti,ij,tj->t", delta, gram, delta)
    tolerance = 512.0 * np.finfo(np.float64).eps * np.maximum(1.0, np.abs(error2))
    if np.any(error2 < -tolerance):
        raise ValueError("ROM dynamical error norm is materially negative")
    return np.sqrt(np.maximum(error2, 0.0))


def adjoint_elapsed_to_forward_time(
    elapsed_times: np.ndarray, fom_runtime: float
) -> np.ndarray:
    """Map the saved adjoint solver clock to physical forward time.

    The Neko state-recovery hook stores ``adjoint_case%time%t``. The FOM
    adjoint loop uses ``T - adjoint_case%time%t`` when evaluating forward-time
    objective forcing, so use that same mapping for the reference snapshots.
    """
    elapsed = np.asarray(elapsed_times, dtype=np.float64)
    if not np.isfinite(fom_runtime) or fom_runtime <= 0.0:
        raise ValueError("FOM runtime must be finite and positive")
    if np.any(~np.isfinite(elapsed)):
        raise ValueError("adjoint elapsed times must be finite")
    forward = fom_runtime - elapsed
    tolerance = 1e-10 * max(1.0, fom_runtime)
    if np.any(forward < -tolerance) or np.any(forward > fom_runtime + tolerance):
        raise ValueError("adjoint elapsed times lie outside the accumulated FOM runtime")
    return np.clip(forward, 0.0, fom_runtime)


def _read_active_element_index(system_dir: str) -> tuple[dict, dict, np.ndarray]:
    """Read small Neko shard indexes and metadata, not spatial basis arrays."""

    metadata_path = os.path.join(system_dir, "metadata.json")
    with open(metadata_path, encoding="utf-8") as handle:
        root_metadata = json.load(handle)
    shard_layout = root_metadata.get("projection_shards")
    if not isinstance(shard_layout, dict):
        raise PodReferenceLayoutError(
            f"{metadata_path}: missing projection_shards metadata"
        )
    index = {}
    metadata = {}
    ordered_ids = []
    for element_path in sorted(
        path for path in os.listdir(system_dir)
        if re.fullmatch(r"elements_rank\d{6}\.csv", path)
    ):
        rank_text = re.search(r"rank(\d{6})", element_path).group(1)
        rank = int(rank_text)
        with open(os.path.join(system_dir, element_path), newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        meta = dict(shard_layout)
        meta["nel_local"] = len(rows)
        meta["trial_basis_rank"] = int(root_metadata["trial_basis_rank"])
        meta["test_basis_rank"] = int(root_metadata["test_basis_rank"])
        metadata[rank] = meta
        rows.sort(key=lambda row: int(row["local_element_index"]))
        if rank != len(metadata) - 1:
            raise PodReferenceLayoutError(
                f"noncontiguous Neko shard ranks near {element_path}"
            )
        local_indices = [int(row["local_element_index"]) for row in rows]
        if local_indices != list(range(1, len(rows) + 1)):
            raise PodReferenceLayoutError(
                f"{element_path} local element indices must be unique and contiguous"
            )
        for row in rows:
            # Neko local element indices are one-based; retain explicit checks
            # so malformed shard maps cannot silently select a neighboring elt.
            local_index = int(row["local_element_index"]) - 1
            global_id = int(row["global_element_id"])
            nel = int(meta["nel_local"])
            if not (0 <= local_index < nel) or global_id < 1:
                raise PodReferenceLayoutError(
                    f"invalid element map entry in {element_path}: {row}"
                )
            if global_id in index:
                raise PodReferenceLayoutError(
                    f"global element ID {global_id} occurs in multiple Neko shards"
                )
            index[global_id] = (rank, local_index)
            ordered_ids.append(global_id)
    if not metadata:
        raise PodReferenceLayoutError(
            f"no elements_rankNNNNNN.csv active shard maps in {system_dir}"
        )
    expected_shards = int(shard_layout.get("neko_shard_count", len(metadata)))
    if len(metadata) != expected_shards:
        raise PodReferenceLayoutError(
            f"found {len(metadata)} Neko element maps, metadata expects {expected_shards}"
        )
    return index, metadata, np.asarray(ordered_ids, dtype=np.int64)


def _python_stream_element_ids(
    ordered_ids: np.ndarray,
    python_rank: int,
    python_size: int,
    local_spatial_rows: int,
    points_per_element: int,
) -> np.ndarray:
    """Rebuild Python-local GIDs from the original DataStreamer partition.

    Neko streams each rank's local elements at `msh%offset_el`; pySEMTools
    splits that global linear element sequence with its documented
    `element_mapping_load_balanced_linear` formula. This reproduces that exact
    split offline without adding an ID field to the in-situ protocol.
    """

    ids = np.asarray(ordered_ids, dtype=np.int64).reshape(-1)
    rank = int(python_rank)
    size = int(python_size)
    n_total = ids.size
    if size < 1 or rank < 0 or rank >= size or points_per_element < 1:
        raise PodReferenceLayoutError("invalid Python partition or GLL point count")
    if local_spatial_rows % points_per_element:
        raise PodReferenceLayoutError(
            f"Python local rows {local_spatial_rows} do not divide by "
            f"{points_per_element} GLL points per element"
        )
    local_elements = int(local_spatial_rows) // int(points_per_element)
    linear_size = n_total // size
    remainder = n_total % size
    expected_local = (n_total + size - rank - 1) // size
    offset = rank * linear_size + min(rank, remainder)
    if local_elements != expected_local:
        raise PodReferenceLayoutError(
            f"Python rank {rank}/{size} factor rows imply {local_elements} elements; "
            f"DataStreamer load balancing assigns {expected_local}"
        )
    return ids[offset:offset + local_elements].copy()


def _read_local_active_arrays(
    system_dir: str,
    element_ids: np.ndarray,
    kind: str,
    scalar_metric_weight: float,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Read only this Python rank's element blocks from the Neko files."""

    ids = np.asarray(element_ids, dtype=np.int64).reshape(-1)
    index, shard_metadata, _ordered_ids = _read_active_element_index(system_dir)
    missing = [int(gid) for gid in ids if int(gid) not in index]
    if missing:
        raise PodReferenceLayoutError(
            f"Python POD elements are absent from Neko active shards: {missing[:8]}"
        )
    first = next(iter(shard_metadata.values()))
    nx, ny, nz = (int(first[key]) for key in ("nx", "ny", "nz"))
    n_fields = int(first["n_fields"])
    field_order = [str(name).lower() for name in first["field_order"]]
    if field_order != (["u", "v", "w", "scalar"] if n_fields == 4
                       else ["u", "v", "w"]):
        raise PodReferenceLayoutError(f"unsupported active field order: {field_order}")
    for rank, meta in shard_metadata.items():
        if ((int(meta["nx"]), int(meta["ny"]), int(meta["nz"]),
             int(meta["n_fields"])) != (nx, ny, nz, n_fields)
                or [str(name).lower() for name in meta["field_order"]] != field_order):
            raise PodReferenceLayoutError(
                f"Neko shard {rank} has inconsistent GLL or field layout"
            )

    n_modes = int(first[f"{kind}_basis_rank"])
    npoints = nx * ny * nz
    basis_blocks = [[] for _ in range(n_fields)]
    weight_blocks = []
    open_maps = {}
    try:
        for gid in ids:
            rank, local_index = index[int(gid)]
            meta = shard_metadata[rank]
            nel = int(meta["nel_local"])
            if rank not in open_maps:
                basis_path = os.path.join(
                    system_dir, f"{kind}_basis_rank{rank:06d}.bin"
                )
                weights_path = os.path.join(
                    system_dir, f"weights_rank{rank:06d}.bin"
                )
                basis_shape = (nx, ny, nz, nel, n_fields, n_modes)
                weight_shape = (nx, ny, nz, nel)
                open_maps[rank] = (
                    np.memmap(basis_path, dtype=np.float64, mode="r",
                              shape=basis_shape, order="F"),
                    np.memmap(weights_path, dtype=np.float64, mode="r",
                              shape=weight_shape, order="F"),
                )
            basis, weights = open_maps[rank]
            for field in range(n_fields):
                block = np.asarray(basis[:, :, :, local_index, field, :])
                basis_blocks[field].append(
                    block.reshape((npoints, n_modes), order="F")
                )
            weight_block = np.asarray(weights[:, :, :, local_index])
            weight_blocks.append(weight_block.reshape(npoints, order="F"))
    finally:
        open_maps.clear()

    local_basis = np.concatenate([
        np.concatenate(blocks, axis=0) if blocks else np.empty((0, n_modes))
        for blocks in basis_blocks
    ], axis=0)
    spatial_weights = (np.concatenate(weight_blocks) if weight_blocks
                       else np.empty(0))
    local_weights = np.concatenate([
        spatial_weights * (scalar_metric_weight if field == 3 else 1.0)
        for field in range(n_fields)
    ])
    layout = {
        "nx": nx, "ny": ny, "nz": nz, "n_fields": n_fields,
        "n_modes": n_modes, "field_order": field_order,
        "scalar_metric_weight": scalar_metric_weight,
    }
    return local_basis, local_weights, layout


def export_rank_independent_pod_reference_projections(
    outer_dir: str, comm: MPI.Comm
) -> dict:
    """Project Python-local POD reference states onto Neko active bases.

    Each Python rank reconstructs its element IDs from the saved Neko stream
    ordering and pySEMTools' saved linear partition, then reads only those
    active basis blocks. Weighted local Gram and
    RHS contractions are reduced over the Python communicator; only the
    reduced coordinates and norms are written by Python rank zero.
    """

    system_dir = os.path.join(outer_dir, "reduced_system")
    metadata_path = os.path.join(system_dir, "metadata.json")
    family_path = os.path.join(system_dir, "family_indices.csv")
    if not os.path.isfile(metadata_path) or not os.path.isfile(family_path):
        return {"status": "unavailable", "reason": "missing active basis metadata"}
    with open(metadata_path, encoding="utf-8") as handle:
        global_metadata = json.load(handle)

    family_columns = {}
    with open(family_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            name = row["family"].strip().lower()
            col = int(row["dictionary_index"]) - 1
            if col < 0:
                raise ValueError(f"invalid dictionary index {col + 1}")
            family_columns.setdefault(name, []).append(col)
    family_columns = {name: np.unique(cols) for name, cols in family_columns.items()}
    if not family_columns:
        return {"status": "unavailable", "reason": "active basis has no family map"}

    local_results = {}
    for family, kind in (("forward", "trial"), ("adjoint", "test")):
        factor_path = os.path.join(
            outer_dir,
            f"{family}_pod_reference_rank{comm.Get_rank():03d}.npz",
        )
        coefficient_path = os.path.join(outer_dir, f"{family}_pod_coefficients.csv")
        present = int(os.path.isfile(factor_path) and os.path.isfile(coefficient_path))
        present_min = comm.allreduce(present, op=MPI.MIN)
        present_max = comm.allreduce(present, op=MPI.MAX)
        if present_min != present_max:
            raise PodReferenceLayoutError(
                f"{family} POD reference files are not consistently visible on Python ranks"
            )
        if not present:
            continue
        with np.load(factor_path) as saved:
            modes = np.asarray(saved["modes"], dtype=np.float64)
            mode_count = int(saved["mode_count"])
            n_fields = int(saved["n_fields"])
            python_rank = int(saved["python_rank"])
            python_size = int(saved["python_mpi_ranks"])
            local_spatial_rows = int(saved["python_local_spatial_rows"])
        if python_rank != comm.Get_rank() or python_size != comm.Get_size():
            raise PodReferenceLayoutError(
                f"{factor_path}: factor rank metadata {python_rank}/{python_size} "
                f"does not match active Python rank {comm.Get_rank()}/{comm.Get_size()}"
            )
        if modes.ndim != 2 or modes.shape[1] != mode_count:
            raise PodReferenceLayoutError(f"{factor_path}: malformed local POD modes")
        shard_layout = global_metadata.get("projection_shards", {})
        gll_shape = tuple(int(shard_layout[key]) for key in ("nx", "ny", "nz"))
        npoints = int(np.prod(gll_shape))
        _element_index, _shards, stream_ids = _read_active_element_index(system_dir)
        element_ids = _python_stream_element_ids(
            stream_ids, python_rank, python_size, local_spatial_rows, npoints
        )

        scalar_weight = float(global_metadata.get("scalar_metric_weight", 1.0))
        if not np.isfinite(scalar_weight) or scalar_weight <= 0.0:
            raise ValueError("active scalar metric weight must be positive and finite")
        trial_active, weights, layout = _read_local_active_arrays(
            system_dir, element_ids, "trial", scalar_weight
        )
        test_active, test_weights, test_layout = _read_local_active_arrays(
            system_dir, element_ids, "test", scalar_weight
        )
        active = trial_active if kind == "trial" else test_active
        if (not np.array_equal(weights, test_weights)
                or any(layout[key] != test_layout[key]
                       for key in ("nx", "ny", "nz", "n_fields", "field_order"))
                or (layout["nx"], layout["ny"], layout["nz"]) != gll_shape
                or layout["n_fields"] != n_fields
                or modes.shape[0] != active.shape[0]):
            raise PodReferenceLayoutError(
                f"{family} POD/Neko local layout mismatch: POD modes={modes.shape}, "
                f"active basis={active.shape}, GLL={tuple(gll_shape)} versus "
                f"{(layout['nx'], layout['ny'], layout['nz'])}"
            )
        with open(coefficient_path, newline="", encoding="utf-8") as handle:
            coefficient_rows = list(csv.reader(handle, skipinitialspace=True))
        if len(coefficient_rows) < 2:
            raise ValueError(f"{coefficient_path}: empty POD coefficient history")
        coeff = np.asarray(
            [[float(value) for value in row] for row in coefficient_rows[1:]],
            dtype=np.float64,
        )
        if coeff.shape[1] < mode_count + 1:
            raise ValueError(f"{coefficient_path}: POD coefficient rank mismatch")
        pod_coeff = coeff[:, 1:1 + mode_count]
        physical = modes @ pod_coeff.T
        # Forward and adjoint FOM snapshots were already shifted by the Neko
        # ROM lift before POD accumulation, so these factors are homogeneous.
        projection_state = physical

        def resolve_basis(basis: np.ndarray, columns: np.ndarray) -> np.ndarray:
            if basis.shape[1] == columns.size:
                return basis
            if columns.size and int(columns[-1]) < basis.shape[1]:
                return basis[:, columns]
            raise PodReferenceLayoutError(
                f"active shard rank {basis.shape[1]} cannot resolve family columns "
                f"{columns.tolist()}"
            )

        family_basis = resolve_basis(
            active, family_columns.get(family, np.empty(0, dtype=int))
        )
        coords, residual_norm, _state_norm = distributed_weighted_projection(
            comm, projection_state, family_basis, weights
        )
        local_physical_norm2 = np.einsum(
            "ij,ij->j", physical, weights[:, None] * physical
        )
        physical_norm2 = np.empty_like(local_physical_norm2)
        comm.Allreduce(local_physical_norm2, physical_norm2, op=MPI.SUM)

        # The enriched diagnostic uses the union of family dictionary columns
        # when available in this active basis, otherwise it concatenates the
        # exported family spaces in their declared order.
        union = np.unique(np.concatenate(list(family_columns.values())))
        if union.size and int(union[-1]) < trial_active.shape[1]:
            enriched = trial_active[:, union]
        else:
            blocks = []
            if "forward" in family_columns:
                blocks.append(resolve_basis(trial_active, family_columns["forward"]))
            if "adjoint" in family_columns:
                blocks.append(resolve_basis(test_active, family_columns["adjoint"]))
            enriched = np.column_stack(blocks) if blocks else family_basis
        enriched_coords, enriched_residual, _ = distributed_weighted_projection(
            comm, projection_state, enriched, weights
        )
        local_results[family] = {
            "coeff": coords,
            "residual": residual_norm,
            "physical_norm": np.sqrt(np.maximum(physical_norm2, 0.0)),
            "enriched_coeff": enriched_coords,
            "enriched_residual": enriched_residual,
            "times": [row[0] for row in coefficient_rows[1:]],
        }

    result = {"status": "available", "families": sorted(local_results)}
    if comm.Get_rank() == 0:
        for family, values in local_results.items():
            coefficient_out = os.path.join(outer_dir, f"{family}_pod_projection.csv")
            with open(coefficient_out, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", *[
                    f"{family}_family_{i+1}" for i in range(values["coeff"].shape[0])
                ]])
                for i, row in enumerate(values["coeff"].T):
                    writer.writerow([i, values["times"][i], *row.tolist()])
            metric_out = os.path.join(
                outer_dir, f"{family}_pod_projection_metrics.csv"
            )
            with open(metric_out, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", "physical_norm", "family_residual_norm"])
                for i, residual in enumerate(values["residual"]):
                    writer.writerow([
                        i, values["times"][i], values["physical_norm"][i], residual
                    ])
            enriched_out = os.path.join(
                outer_dir, f"{family}_enriched_pod_projection.csv"
            )
            with open(enriched_out, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", *[
                    f"enriched_{i+1}"
                    for i in range(values["enriched_coeff"].shape[0])
                ]])
                for i, row in enumerate(values["enriched_coeff"].T):
                    writer.writerow([i, values["times"][i], *row.tolist()])
            enriched_metric_out = os.path.join(
                outer_dir, f"{family}_enriched_pod_projection_metrics.csv"
            )
            with open(enriched_metric_out, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", "physical_norm", "enriched_residual_norm"])
                for i, residual in enumerate(values["enriched_residual"]):
                    writer.writerow([
                        i, values["times"][i], values["physical_norm"][i], residual
                    ])
    return comm.bcast(result, root=0)


def export_rom_trajectory_diagnostics(outer_dir: str, comm: MPI.Comm) -> dict:
    """Write exact POD-to-active-ROM trajectory diagnostics from compact products.

    Only rank-local POD modes and active basis shards are read. The routine
    reduces Gram and overlap matrices, then evaluates every reference snapshot
    in reduced coordinates without constructing a spatial trajectory.
    """
    outer_dir = os.path.abspath(outer_dir)
    system_dir = os.path.join(outer_dir, "reduced_system")
    system_metadata_path = os.path.join(system_dir, "metadata.json")
    rom_metadata_path = os.path.join(outer_dir, "rom_metadata.json")
    family_path = os.path.join(system_dir, "family_indices.csv")
    if not all(os.path.isfile(path) for path in (
            system_metadata_path, rom_metadata_path, family_path)):
        return {"status": "unavailable", "reason": "active basis metadata is missing"}
    with open(system_metadata_path, encoding="utf-8") as handle:
        system_metadata = json.load(handle)
    with open(rom_metadata_path, encoding="utf-8") as handle:
        rom_metadata = json.load(handle)
    if not rom_metadata.get("trajectory_diagnostics_enabled", False):
        return {"status": "disabled", "reason": "output option is disabled"}
    if system_metadata.get("projection_shard_schema") != "neko_element_local_gll_v1":
        return {"status": "unavailable", "reason": "active basis shards are not supported"}
    runtime = float(rom_metadata.get("fom_reference_runtime", 0.0))
    gamma = float(rom_metadata.get("adjoint_reference_scale", 0.0))
    if not np.isfinite(runtime) or runtime <= 0.0 or not np.isfinite(gamma) or gamma <= 0.0:
        raise ValueError("ROM metadata has no valid accumulated FOM runtime for adjoint scaling")

    family_rows = []
    with open(family_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            family_rows.append({
                "family": row["family"].strip().lower(),
                "family_index": int(row["family_index"]),
                "dictionary_index": int(row["dictionary_index"]),
            })
    family_rows.sort(key=lambda row: row["dictionary_index"])
    family_columns = {}
    for row in family_rows:
        family_columns.setdefault(row["family"], []).append(row["dictionary_index"])
    if not family_rows:
        return {"status": "unavailable", "reason": "active basis family provenance is missing"}

    _element_index, _shards, stream_ids = _read_active_element_index(system_dir)
    shard_layout = system_metadata["projection_shards"]
    results = {}

    def write_history(path: str, times: np.ndarray, values: np.ndarray,
                      prefix: str) -> None:
        with open(path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["step", "time", *[
                f"{prefix}_{index + 1}" for index in range(values.shape[1])
            ]])
            for step, (time_value, row) in enumerate(zip(times, values)):
                writer.writerow([step, f"{time_value:.16e}", *[
                    f"{value:.16e}" for value in row
                ]])

    def write_numeric(path: str, values: np.ndarray) -> None:
        np.savetxt(path, np.asarray(values, dtype=np.float64), delimiter=",",
                   fmt="%.16e")

    def coordinate_metadata(family: str, active_kind: str, gram: np.ndarray,
                            source_gram: np.ndarray, scalar_weight: float,
                            revision: int) -> None:
        if family == "forward" or active_kind == "trial":
            selected = str(system_metadata.get("basis_forward", "forward"))
        else:
            selected = str(system_metadata.get("basis_adjoint", "forward"))
        if selected == "enriched":
            dictionaries = sorted(set(
                family_columns.get("forward", []) + family_columns.get("adjoint", [])
            ))
        else:
            dictionaries = family_columns.get(selected, [])
        dictionary_rows = {
            row["dictionary_index"]: row for row in family_rows
        }
        active_path = os.path.join(outer_dir, f"{family}_coordinate_metadata.csv")
        norms = np.sqrt(np.maximum(np.diag(gram), 0.0))
        with open(active_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([
                "coefficient_column", "basis_family", "family_local_index",
                "dictionary_index", "physical_mass_norm", "effective_rank",
                "scalar_metric_weight", "basis_revision", "lift_reference_identity",
            ])
            for index, norm in enumerate(norms):
                dictionary_index = dictionaries[index] if index < len(dictionaries) else index + 1
                row = dictionary_rows.get(dictionary_index, {})
                writer.writerow([
                    index + 1, row.get("family", selected),
                    row.get("family_index", index + 1),
                    dictionary_index, f"{norm:.16e}",
                    len(norms), f"{scalar_weight:.16e}", revision,
                    "same_case_ROM_lift",
                ])
        pod_path = os.path.join(outer_dir, f"{family}_pod_coordinate_metadata.csv")
        pod_norms = np.sqrt(np.maximum(np.diag(source_gram), 0.0))
        with open(pod_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow([
                "coefficient_column", "basis_family", "family_local_index",
                "dictionary_index", "physical_mass_norm", "effective_rank",
                "scalar_metric_weight", "basis_revision", "lift_reference_identity",
            ])
            for index, norm in enumerate(pod_norms):
                writer.writerow([
                    index + 1, f"original_{family}_pod", index + 1, "",
                    f"{norm:.16e}", len(pod_norms), f"{scalar_weight:.16e}",
                    revision, "same_case_ROM_lift",
                ])

    for family in ("forward", "adjoint"):
        factor_path = os.path.join(
            outer_dir, f"{family}_pod_reference_rank{comm.Get_rank():03d}.npz"
        )
        run_root = os.path.dirname(os.path.dirname(outer_dir))
        outer_iteration = int(rom_metadata.get("outer_iteration", 0))
        urans_factor_path = os.path.join(
            run_root,
            f"pod_basis_{family}_outer_{outer_iteration:03d}_rank"
            f"{comm.Get_rank():06d}.npy",
        )
        coeff_path = os.path.join(outer_dir, f"{family}_pod_coefficients.csv")
        factor_exists = os.path.isfile(factor_path) or os.path.isfile(urans_factor_path)
        present = int(factor_exists and os.path.isfile(coeff_path))
        present_min = comm.allreduce(present, op=MPI.MIN)
        present_max = comm.allreduce(present, op=MPI.MAX)
        if present_min != present_max:
            raise PodReferenceLayoutError(
                f"{family} POD reference files are not consistently visible on Python ranks"
            )
        if present_min == 0:
            continue
        if os.path.isfile(factor_path):
            with np.load(factor_path) as saved:
                pod_modes = np.asarray(saved["modes"], dtype=np.float64)
                pod_rank = int(saved["mode_count"])
                n_fields = int(saved["n_fields"])
                python_rank = int(saved["python_rank"])
                python_size = int(saved["python_mpi_ranks"])
                local_rows = int(saved["python_local_spatial_rows"])
        else:
            # URANS ROM recovery already persists the original unprocessed
            # POD family shards for its existing basis handoff. Reuse those
            # arrays rather than writing another spatial mode export.
            pod_modes = np.asarray(np.load(urans_factor_path), dtype=np.float64)
            pod_rank = pod_modes.shape[1] if pod_modes.ndim == 2 else 0
            n_fields = int(shard_layout["n_fields"])
            python_rank = comm.Get_rank()
            pattern = f"pod_basis_{family}_outer_{outer_iteration:03d}_rank*.npy"
            python_size = len(glob.glob(os.path.join(run_root, pattern)))
            if python_size < 1 or pod_modes.shape[0] % n_fields:
                raise PodReferenceLayoutError(
                    f"invalid existing URANS {family} POD factor shard"
                )
            local_rows = pod_modes.shape[0] // n_fields
        if (python_rank != comm.Get_rank() or python_size != comm.Get_size()
                or pod_modes.ndim != 2 or pod_modes.shape[1] != pod_rank):
            raise PodReferenceLayoutError(f"invalid original {family} POD factor shard")
        if family == "forward":
            active_kind = "trial"
            coefficient_inner_prefix = "forward_coefficients_inner_"
            output_prefix = "a_ref"
            amplitude = 1.0
        else:
            active_kind = str(rom_metadata.get("adjoint_output_space", "test")).lower()
            if active_kind not in ("trial", "test"):
                raise ValueError(f"invalid adjoint output space {active_kind!r}")
            coefficient_inner_prefix = "adjoint_coefficients_inner_"
            output_prefix = "lambda_ref"
            amplitude = gamma
        points_per_element = int(shard_layout["nx"]) * int(shard_layout["ny"]) * int(shard_layout["nz"])
        element_ids = _python_stream_element_ids(
            stream_ids, python_rank, python_size, local_rows, points_per_element
        )
        scalar_weight = float(system_metadata.get("scalar_metric_weight", 1.0))
        active, weights, layout = _read_local_active_arrays(
            system_dir, element_ids, active_kind, scalar_weight
        )
        if (layout["n_fields"] != n_fields or pod_modes.shape[0] != active.shape[0]
                or not np.isfinite(scalar_weight) or scalar_weight <= 0.0):
            raise PodReferenceLayoutError(
                f"{family} POD and active basis layouts do not match"
            )
        if active.shape[1] < 1:
            raise ValueError(f"active {active_kind} basis is empty")
        local_gram = active.T @ (weights[:, None] * active)
        local_overlap = active.T @ (weights[:, None] * pod_modes)
        local_pod_gram = pod_modes.T @ (weights[:, None] * pod_modes)
        packed = np.concatenate((local_gram.ravel(), local_overlap.ravel(),
                                 local_pod_gram.ravel()))
        global_packed = np.empty_like(packed)
        comm.Allreduce(packed, global_packed, op=MPI.SUM)
        n_rom, n_pod = active.shape[1], pod_modes.shape[1]
        first = n_rom * n_rom
        second = first + n_rom * n_pod
        gram = global_packed[:first].reshape((n_rom, n_rom))
        overlap = global_packed[first:second].reshape((n_rom, n_pod))
        pod_gram = global_packed[second:].reshape((n_pod, n_pod))
        gram = 0.5 * (gram + gram.T)
        pod_gram = 0.5 * (pod_gram + pod_gram.T)
        eigenvalues = np.linalg.eigvalsh(gram)
        if (eigenvalues.size != n_rom or eigenvalues[-1] <= 0.0
                or eigenvalues[0] <= np.finfo(np.float64).eps * n_rom * eigenvalues[-1]):
            raise ValueError(f"active {family} trajectory Gram is singular or ill-conditioned")
        expected_rank = int(system_metadata[
            "trial_basis_rank" if active_kind == "trial" else "test_basis_rank"
        ])
        recorded_rank = int(system_metadata.get(
            "active_trial_mass_rank" if active_kind == "trial" else "active_test_mass_rank",
            expected_rank,
        ))
        if n_rom != expected_rank or recorded_rank != expected_rank:
            raise ValueError(
                f"active {family} basis rank/conditioning metadata disagrees with its shard"
            )
        coefficient_rows = np.genfromtxt(coeff_path, delimiter=",", skip_header=1)
        coefficient_rows = np.atleast_2d(coefficient_rows)
        if coefficient_rows.shape[1] < n_pod + 1:
            raise ValueError(f"original {family} POD coefficient rank mismatch")
        reference_times = coefficient_rows[:, 0]
        pod_coeff = coefficient_rows[:, 1:1 + n_pod]
        if family == "adjoint":
            reference_times = adjoint_elapsed_to_forward_time(reference_times, runtime)
        order = np.argsort(reference_times, kind="stable")
        reference_times = reference_times[order]
        pod_coeff = pod_coeff[order]
        projected, representation_error, coordinate_map, lift_offset_coordinates = \
            project_pod_coefficients_from_gram(
                gram, overlap, pod_gram, pod_coeff, amplitude_scale=amplitude,
                return_coordinate_map=True,
        )
        lift_offset = np.zeros(n_rom, dtype=np.float64)
        revision = int(system_metadata.get("basis_value_revision", 0))
        if comm.Get_rank() == 0:
            write_numeric(os.path.join(outer_dir, f"{family}_gram.csv"), gram)
            write_numeric(
                os.path.join(outer_dir, f"{family}_mass_weighted_overlap.csv"), overlap
            )
            write_numeric(
                os.path.join(outer_dir, f"{family}_pod_to_rom.csv"), coordinate_map
            )
            if family == "forward":
                write_numeric(
                    os.path.join(outer_dir, "forward_lift_offset.csv"),
                    lift_offset.reshape((-1, 1)),
                )
                write_numeric(
                    os.path.join(outer_dir, "forward_lift_offset_coordinates.csv"),
                    lift_offset_coordinates.reshape((-1, 1)),
                )
            write_history(os.path.join(outer_dir, f"{family}_pod_in_rom_basis.csv"),
                          reference_times, projected, output_prefix)
            write_history(os.path.join(outer_dir, f"{family}_representation_error.csv"),
                          reference_times, representation_error[:, None], "mass_norm")
            coordinate_metadata(family, active_kind, gram, pod_gram,
                                scalar_weight, revision)
        results[family] = {
            "active_space": active_kind,
            "active_rank": n_rom,
            "pod_rank": n_pod,
            "reference_rows": int(reference_times.size),
            "representation_error_max": float(np.max(representation_error)),
        }

        if family == "adjoint" and not rom_metadata.get(
                "adjoint_snapshot_normalization_restored", False):
            raise ValueError("adjoint POD snapshot normalization is not confirmed restored")
        transform = str(system_metadata.get("basis_transform", "none"))
        allowed_inners = [0] if transform != "none" else list(range(1000))
        for inner in allowed_inners:
            rom_path = os.path.join(
                outer_dir, f"{coefficient_inner_prefix}{inner:03d}.csv"
            )
            if not os.path.isfile(rom_path):
                continue
            data = np.genfromtxt(rom_path, delimiter=",", skip_header=1)
            data = np.atleast_2d(data)
            if data.shape[1] != n_rom + 2:
                raise ValueError(f"active ROM rank mismatch in {rom_path}")
            rom_times = data[:, 1]
            rom_coeff = data[:, 2:]
            dyn_error = trajectory_dynamical_error(
                reference_times, projected, rom_times, rom_coeff, gram
            )
            if comm.Get_rank() == 0:
                with open(os.path.join(
                        outer_dir, f"{family}_dynamical_error_inner_{inner:03d}.csv"),
                        "w", newline="", encoding="utf-8") as handle:
                    writer = csv.writer(handle)
                    writer.writerow(["step", "time", "dynamical_error"])
                    for step, (time_value, error) in enumerate(zip(reference_times, dyn_error)):
                        writer.writerow([step, f"{time_value:.16e}", f"{error:.16e}"])
                with open(os.path.join(
                        outer_dir, f"{family}_error_decomposition_inner_{inner:03d}.csv"),
                        "w", newline="", encoding="utf-8") as handle:
                    writer = csv.writer(handle)
                    writer.writerow([
                        "step", "time", "representation_error", "dynamical_error",
                        "total_error",
                    ])
                    rep2 = representation_error**2
                    dyn2 = dyn_error**2
                    for step, (time_value, rep, dyn) in enumerate(
                            zip(reference_times, representation_error, dyn_error)):
                        writer.writerow([
                            step, f"{time_value:.16e}", f"{rep:.16e}",
                            f"{dyn:.16e}", f"{np.sqrt(rep*rep + dyn*dyn):.16e}",
                        ])
        if comm.Get_rank() == 0 and transform != "none":
            results[family]["adaptive_comparison"] = "reference inner 000 only"

    result = {"status": "available", "families": results}
    if comm.Get_rank() == 0:
        reference_design_path = os.path.join(outer_dir, "design0.f00000")
        reference_design_identity = None
        if os.path.isfile(reference_design_path):
            digest = hashlib.sha256()
            with open(reference_design_path, "rb") as design_file:
                for block in iter(lambda: design_file.read(1024 * 1024), b""):
                    digest.update(block)
            reference_design_identity = {
                "file": "design0.f00000",
                "sha256": digest.hexdigest(),
            }
        diagnostic_metadata = {
            "status": "exact_original_POD_to_active_ROM_projection",
            "reference_status": {
                "forward": "exact",
                "adjoint": ("exact" if "adjoint" in results else
                            "unavailable: no original adjoint POD was accumulated"),
            },
            "outer_reference_iteration": int(rom_metadata.get("outer_iteration", -1)),
            "active_basis_revision": int(system_metadata.get("basis_value_revision", 0)),
            "active_basis_storage_revision": int(
                system_metadata.get("basis_storage_revision", 0)
            ),
            "associated_inner_iteration": 0,
            "design_identity": reference_design_identity,
            "coordinate_system": "physical coupled-state mass metric",
            "scalar_metric_weight": float(system_metadata.get("scalar_metric_weight", 1.0)),
            "forward_overlap_semantics": "raw distributed mass-weighted V_f^T M Phi_F",
            "adjoint_overlap_semantics": "raw distributed mass-weighted V_a^T M Phi_A",
            "coordinate_map_semantics": (
                "solved G^{-1} C map; adjoint map additionally includes gamma"
            ),
            "forward_lift_offset_semantics": (
                "forward_lift_offset.csv is raw d_f=V_f^T M(l_P-l_R); "
                "forward_lift_offset_coordinates.csv is G_f^{-1}d_f"
            ),
            "projected_coefficients": {
                "forward": "G_f^{-1}(C_f c_F + d_f)",
                "adjoint": "G_a^{-1}(gamma C_a c_A)",
            },
            "adjoint_amplitude_conversion": gamma,
            "adjoint_amplitude_conversion_meaning": "1 / accumulated FOM runtime",
            "fom_reference_runtime": runtime,
            "adjoint_snapshot_normalization_restored": True,
            "adjoint_time_mapping": (
                "physical forward time = accumulated FOM runtime - saved adjoint "
                "solver elapsed time; rows sorted by mapped time with coefficient "
                "association preserved"
            ),
            "forward_lift_identity": "state recovery and ROM use the same case lift",
            "approximation": "none for exported reference basis; adaptive candidates after inner 000 are not compared",
            "files": {
                "native_forward_coefficients": "forward_pod_coefficients.csv",
                "native_adjoint_coefficients": (
                    "adjoint_pod_coefficients.csv" if "adjoint" in results else None
                ),
                "forward_reference": "forward_pod_in_rom_basis.csv",
                "adjoint_reference": "adjoint_pod_in_rom_basis.csv" if "adjoint" in results else None,
                "forward_rom_coefficients_pattern": "forward_coefficients_inner_NNN.csv",
                "adjoint_rom_coefficients_pattern": "adjoint_coefficients_inner_NNN.csv",
                "forward_gram": "forward_gram.csv",
                "adjoint_gram": "adjoint_gram.csv" if "adjoint" in results else None,
                "forward_raw_overlap": "forward_mass_weighted_overlap.csv",
                "adjoint_raw_overlap": (
                    "adjoint_mass_weighted_overlap.csv" if "adjoint" in results else None
                ),
                "forward_coordinate_map": "forward_pod_to_rom.csv",
                "adjoint_coordinate_map": (
                    "adjoint_pod_to_rom.csv" if "adjoint" in results else None
                ),
                "forward_lift_offset": "forward_lift_offset.csv",
                "forward_lift_offset_coordinates": "forward_lift_offset_coordinates.csv",
                "forward_coordinate_metadata": "forward_coordinate_metadata.csv",
                "adjoint_coordinate_metadata": (
                    "adjoint_coordinate_metadata.csv" if "adjoint" in results else None
                ),
            },
            "families": results,
        }
        with open(os.path.join(outer_dir, "trajectory_diagnostics_metadata.json"),
                  "w", encoding="utf-8") as handle:
            json.dump(diagnostic_metadata, handle, indent=2)
    return comm.bcast(result, root=0)


def offline_projection_preflight(outer_dir: str) -> dict:
    """Check whether an existing outer directory has complete shard inputs."""

    system_dir = os.path.join(outer_dir, "reduced_system")
    metadata_path = os.path.join(system_dir, "metadata.json")
    family_path = os.path.join(system_dir, "family_indices.csv")
    if not os.path.isfile(metadata_path) or not os.path.isfile(family_path):
        return {"status": "unavailable", "reason": "active basis metadata is missing"}
    try:
        with open(metadata_path, encoding="utf-8") as handle:
            metadata = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        return {"status": "unavailable", "reason": f"invalid active metadata: {exc}"}
    shard_layout = metadata.get("projection_shards")
    required_keys = ("nx", "ny", "nz", "n_fields", "neko_shard_count", "field_order")
    if (metadata.get("projection_shard_schema") != "neko_element_local_gll_v1"
            or not isinstance(shard_layout, dict)
            or any(key not in shard_layout for key in required_keys)):
        return {
            "status": "unavailable",
            "reason": "active metadata predates rank-local projection shards",
        }
    try:
        neko_size = int(shard_layout["neko_shard_count"])
        if neko_size < 1:
            raise ValueError("Neko shard count must be positive")
        index_files = [
            os.path.join(system_dir, f"elements_rank{rank:06d}.csv")
            for rank in range(neko_size)
        ]
        if any(not os.path.isfile(path) for path in index_files):
            raise ValueError("one or more Neko element-map files are missing")
        for rank in range(neko_size):
            for stem in ("trial_basis", "test_basis", "weights"):
                path = os.path.join(system_dir, f"{stem}_rank{rank:06d}.bin")
                if not os.path.isfile(path):
                    raise ValueError(f"missing active shard file: {path}")
        forward_files = sorted(
            path for path in os.listdir(outer_dir)
            if re.fullmatch(r"forward_pod_reference_rank\d{3}\.npz", path)
        )
        if forward_files:
            with np.load(os.path.join(outer_dir, forward_files[0])) as saved:
                python_size = int(saved["python_mpi_ranks"])
        else:
            run_root = os.path.dirname(os.path.dirname(outer_dir))
            outer_iteration = int(json.load(open(
                os.path.join(outer_dir, "rom_metadata.json"), encoding="utf-8"
            )).get("outer_iteration", 0))
            forward_pattern = f"pod_basis_forward_outer_{outer_iteration:03d}_rank*.npy"
            forward_files = glob.glob(os.path.join(run_root, forward_pattern))
            if not forward_files:
                raise ValueError("forward POD factor shards are missing")
            python_size = len(forward_files)
        if python_size < 1:
            raise ValueError("saved Python rank count must be positive")
        for family in ("forward", "adjoint"):
            factor_files = sorted(
                path for path in os.listdir(outer_dir)
                if re.fullmatch(fr"{family}_pod_reference_rank\d{{3}}\.npz", path)
            )
            if not factor_files:
                continue
            coefficient_path = os.path.join(
                outer_dir, f"{family}_pod_coefficients.csv"
            )
            if not os.path.isfile(coefficient_path):
                raise ValueError(f"missing POD coefficient history: {coefficient_path}")
            ranks = []
            for factor_file in factor_files:
                rank = int(re.search(r"rank(\d{3})", factor_file).group(1))
                ranks.append(rank)
                with np.load(os.path.join(outer_dir, factor_file)) as saved:
                    if (int(saved["python_rank"]) != rank
                            or int(saved["python_mpi_ranks"]) != python_size):
                        raise ValueError(f"inconsistent Python rank metadata in {factor_file}")
            if sorted(ranks) != list(range(python_size)):
                raise ValueError(
                    f"{family} POD factors contain ranks {sorted(ranks)}, "
                    f"expected 0..{python_size - 1}"
                )
        return {"status": "available", "python_mpi_ranks": python_size,
                "neko_mpi_ranks": neko_size}
    except (OSError, KeyError, ValueError, json.JSONDecodeError) as exc:
        return {"status": "unavailable", "reason": str(exc)}


def export_rom_coefficient_projections(outer_dir: str) -> dict:
    """Project each inner ROM coefficient history onto its exported families.

    Neko writes the final, active trial/test bases as Fortran column-major
    float64 arrays.  The family map is the authoritative mapping from those
    dictionary columns to the forward and adjoint families.  Projections use
    the exported coupled-state weights and include the velocity/scalar lift
    for forward states.  Adjoint coordinates are reconstructed with the
    physical test basis and are not given a forward-state lift.
    """

    system_dir = os.path.join(outer_dir, "reduced_system")
    metadata_path = os.path.join(system_dir, "metadata.json")
    family_path = os.path.join(system_dir, "family_indices.csv")
    weights_path = os.path.join(system_dir, "weights.bin")
    if not all(os.path.isfile(path) for path in
               (metadata_path, family_path, weights_path)):
        return {"status": "unavailable", "reason": "missing active basis export"}

    with open(metadata_path, encoding="utf-8") as handle:
        metadata = json.load(handle)
    nrows = int(metadata["trial_basis_rows"])
    trial_rank = int(metadata["trial_basis_rank"])
    test_rank = int(metadata["test_basis_rank"])
    spatial_weights = np.fromfile(weights_path, dtype=np.float64)
    if spatial_weights.size == 0 or nrows % spatial_weights.size:
        raise ValueError(
            f"{weights_path}: {spatial_weights.size} spatial weights do not divide "
            f"the active state row count {nrows}"
        )
    n_fields = nrows // spatial_weights.size
    expected_fields = 4 if bool(metadata.get("has_scalar", False)) else 3
    if n_fields != expected_fields:
        raise ValueError(
            f"active state has {n_fields} fields but metadata requires "
            f"{expected_fields} physical fields"
        )
    scalar_weight = float(metadata.get("scalar_metric_weight", 1.0))
    if not np.isfinite(scalar_weight) or scalar_weight <= 0.0:
        raise ValueError("active scalar metric weight must be positive and finite")
    weights = np.concatenate([
        spatial_weights if field < 3 else scalar_weight * spatial_weights
        for field in range(n_fields)
    ])
    if np.any(~np.isfinite(weights)) or np.any(weights <= 0.0):
        raise ValueError("active ROM weights must be positive and finite")

    families: dict[str, list[int]] = {}
    with open(family_path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            family = row["family"].strip().lower()
            index = int(row["dictionary_index"]) - 1
            if index < 0:
                raise ValueError(f"family index {index + 1} is invalid")
            families.setdefault(family, []).append(index)
    if not families:
        raise ValueError("active basis export contains no family indices")
    family_columns = {name: np.unique(indices) for name, indices in families.items()}

    def read_basis(path: str, rank: int) -> np.ndarray:
        values = np.fromfile(path, dtype=np.float64)
        if values.size != nrows * rank:
            raise ValueError(
                f"{path}: expected {nrows * rank} values, found {values.size}"
            )
        return values.reshape((nrows, rank), order="F")

    trial = read_basis(os.path.join(system_dir, "trial_basis.bin"), trial_rank)
    test_path = os.path.join(system_dir, "test_basis.bin")
    if os.path.isfile(test_path):
        test = read_basis(test_path, test_rank)
    elif test_rank == trial_rank:
        test = trial
    else:
        raise ValueError("dual ROM basis export is missing test_basis.bin")

    def resolve_family_basis(name: str, basis: np.ndarray) -> np.ndarray | None:
        indices = family_columns[name]
        if basis.shape[1] == len(indices):
            # Separate Petrov spaces (F:A) store only the corresponding family;
            # dictionary indices still refer to the conceptual concatenation.
            return basis
        if indices.size == 0 or int(indices[-1]) >= basis.shape[1]:
            return None
        return basis[:, indices]

    trial_family_basis = {
        name: resolved for name in family_columns
        if (resolved := resolve_family_basis(name, trial)) is not None
    }
    test_family_basis = {
        name: resolved for name in family_columns
        if (resolved := resolve_family_basis(name, test)) is not None
    }
    family_basis = {}
    if "forward" in trial_family_basis:
        family_basis["forward"] = trial_family_basis["forward"]
    if "adjoint" in test_family_basis:
        family_basis["adjoint"] = test_family_basis["adjoint"]
    if not family_basis:
        raise ValueError("no active family could be mapped to trial/test bases")

    dictionary_union = np.unique(np.concatenate(list(family_columns.values())))
    if dictionary_union.size and int(dictionary_union[-1]) < trial.shape[1]:
        enriched_basis = trial[:, dictionary_union]
    elif dictionary_union.size and int(dictionary_union[-1]) < test.shape[1]:
        enriched_basis = test[:, dictionary_union]
    else:
        enriched_basis = np.column_stack(list(family_basis.values()))

    def read_lift() -> np.ndarray:
        lift = np.zeros(nrows, dtype=np.float64)
        velocity_path = os.path.join(system_dir, "lift_velocity.bin")
        if not os.path.isfile(velocity_path):
            return lift
        velocity = np.fromfile(velocity_path, dtype=np.float64)
        if velocity.size % 3:
            raise ValueError("lift_velocity.bin must contain three components")
        ndof = velocity.size // 3
        if nrows % ndof:
            raise ValueError("velocity lift is incompatible with active state rows")
        nfields = nrows // ndof
        lift[:3 * ndof] = velocity
        scalar_path = os.path.join(system_dir, "scalar_lift.bin")
        if os.path.isfile(scalar_path):
            scalar = np.fromfile(scalar_path, dtype=np.float64)
            if scalar.size != ndof or nfields < 4:
                raise ValueError("scalar lift is incompatible with active state")
            lift[3 * ndof:4 * ndof] = scalar
        return lift

    lift = read_lift()

    def project_file(family: str, state_basis: np.ndarray, lift_state: bool) -> int:
        source = os.path.join(outer_dir, f"{family}_coefficients_inner_")
        if not any(os.path.isfile(source + f"{idx:03d}.csv") for idx in range(1000)):
            return 0
        count = 0
        for inner in range(1000):
            input_path = source + f"{inner:03d}.csv"
            if not os.path.isfile(input_path):
                continue
            with open(input_path, newline="", encoding="utf-8") as handle:
                reader = csv.reader(handle, skipinitialspace=True)
                header = next(reader)
                rows = list(reader)
            if not rows:
                raise ValueError(f"empty coefficient history: {input_path}")
            coeff = np.asarray([[float(value) for value in row] for row in rows])
            if coeff.shape[1] != state_basis.shape[1] + 2:
                raise ValueError(
                    f"{input_path}: coefficient rank {coeff.shape[1]-2} does not "
                    f"match exported basis rank {state_basis.shape[1]}"
                )
            coordinates = coeff[:, 2:]
            physical = coordinates @ state_basis.T
            if lift_state:
                physical += lift[None, :]
            projection_state = physical - lift[None, :] if lift_state else physical

            out_path = os.path.join(
                outer_dir, f"{family}_projection_inner_{inner:03d}.csv"
            )
            metric_path = os.path.join(
                outer_dir, f"{family}_projection_metrics_inner_{inner:03d}.csv"
            )
            active_spaces = (test_family_basis if family == "adjoint"
                             else trial_family_basis)
            family_coords = {}
            residual_norms = {}
            for name, space in active_spaces.items():
                gram = space.T @ (weights[:, None] * space)
                rhs = projection_state @ (weights[:, None] * space)
                coords = np.linalg.solve(gram, rhs.T).T
                residual = projection_state - coords @ space.T
                family_coords[name] = coords
                residual_norms[name] = np.sqrt(np.maximum(
                    0.0, np.einsum("ij,ij->i", residual, residual * weights)
                ))
            enriched = enriched_basis
            gram = enriched.T @ (weights[:, None] * enriched)
            rhs = projection_state @ (weights[:, None] * enriched)
            enriched_coords = np.linalg.solve(gram, rhs.T).T
            residual = projection_state - enriched_coords @ enriched.T
            full_residual = np.sqrt(np.maximum(
                0.0, np.einsum("ij,ij->i", residual, residual * weights)
            ))
            physical_norm = np.sqrt(np.maximum(
                0.0, np.einsum("ij,ij->i", physical, physical * weights)
            ))
            with open(out_path, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                coord_names = [f"{name}_{i+1}" for name in family_basis
                               for i in range(family_basis[name].shape[1])]
                writer.writerow(["step", "time", *coord_names,
                                 *[f"enriched_{i+1}" for i in range(enriched.shape[1])]])
                with open(metric_path, "w", newline="", encoding="utf-8") as metrics:
                    metric_writer = csv.writer(metrics)
                    metric_writer.writerow(["step", "time", "physical_norm",
                                            *[f"{name}_residual_norm" for name in active_spaces],
                                            "enriched_residual_norm"])
                    for row_index in range(len(physical)):
                        coordinates = []
                        for name in family_basis:
                            if name in family_coords:
                                coordinates.extend(family_coords[name][row_index].tolist())
                            else:
                                coordinates.extend([0.0] * family_basis[name].shape[1])
                        writer.writerow([rows[row_index][0], rows[row_index][1],
                                         *coordinates, *enriched_coords[row_index]])
                        metric_writer.writerow([
                            rows[row_index][0], rows[row_index][1],
                            physical_norm[row_index],
                            *[residual_norms[name][row_index]
                              for name in active_spaces],
                            full_residual[row_index],
                        ])
            count += 1
        return count

    forward_count = project_file("forward", trial, True)
    adjoint_count = project_file("adjoint", test, False)

    # The current-trajectory POD histories provide the reference physical
    # states. Reconstruct q_POD = U * a_POD, then project those states into the
    # actual active ROM family and enriched spaces using their weighted Gram
    # matrices. These are separate from the per-inner ODE states projected
    # above.
    def project_pod_reference(family: str, family_basis: np.ndarray) -> int:
        factor_path = os.path.join(
            outer_dir, f"{family}_pod_reference_rank000.npz"
        )
        coefficient_path = os.path.join(outer_dir, f"{family}_pod_coefficients.csv")
        if not os.path.isfile(factor_path) or not os.path.isfile(coefficient_path):
            return 0
        with np.load(factor_path) as saved:
            modes = np.asarray(saved["modes"], dtype=np.float64)
            mode_count = int(saved["mode_count"])
            python_rank = int(saved["python_rank"]) if "python_rank" in saved else 0
            python_ranks = (int(saved["python_mpi_ranks"])
                            if "python_mpi_ranks" in saved else None)
            python_spatial_rows = (int(saved["python_local_spatial_rows"])
                                   if "python_local_spatial_rows" in saved else None)
        neko_ranks = metadata.get("neko_mpi_ranks")
        if python_rank != 0:
            raise PodReferenceLayoutError(
                f"{factor_path}: expected Python rank 0 shard, found rank {python_rank}"
            )
        if python_ranks is not None and neko_ranks is not None and python_ranks != int(neko_ranks):
            raise PodReferenceLayoutError(
                f"{family} POD/Neko partition mismatch: Python uses {python_ranks} ranks, "
                f"Neko uses {int(neko_ranks)}; rank-local element shards cannot be paired"
            )
        if python_spatial_rows is not None and python_spatial_rows != spatial_weights.size:
            raise PodReferenceLayoutError(
                f"{family} POD/Neko partition mismatch: Python rank 0 has "
                f"{python_spatial_rows} spatial rows, Neko rank 0 has "
                f"{spatial_weights.size}; element-local mode rows cannot be paired"
            )
        if modes.ndim != 2 or modes.shape[0] != nrows or modes.shape[1] != mode_count:
            raise PodReferenceLayoutError(
                f"{family} POD/Neko local layout mismatch: {factor_path} has shape "
                f"{modes.shape}, active basis requires ({nrows}, {mode_count}); "
                "projection is withheld because rows may refer to different element shards"
            )
        with open(coefficient_path, newline="", encoding="utf-8") as handle:
            rows = list(csv.reader(handle, skipinitialspace=True))
        pod_coeff = np.asarray([[float(value) for value in row] for row in rows[1:]])
        if pod_coeff.shape[1] < mode_count + 1:
            raise ValueError(f"{coefficient_path}: POD coefficient rank mismatch")
        physical = pod_coeff[:, 1:1 + mode_count] @ modes.T
        # The POD factor snapshots were lift-subtracted by Neko before they
        # entered the POD.  Do not subtract the lift a second time here.
        projection_state = physical
        if family_basis.ndim != 2 or family_basis.shape[0] != nrows:
            raise ValueError(f"active {family} family basis has incompatible row shape")
        family_gram = family_basis.T @ (weights[:, None] * family_basis)
        family_coeff = np.linalg.solve(
            family_gram,
            family_basis.T @ (weights[:, None] * projection_state.T),
        ).T
        residual = projection_state - family_coeff @ family_basis.T
        out_path = os.path.join(outer_dir, f"{family}_pod_projection.csv")
        with open(out_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["step", "time", *[
                f"{family}_family_{i+1}" for i in range(family_basis.shape[1])
            ]])
            for i, row in enumerate(family_coeff):
                writer.writerow([i, rows[i+1][0], *row.tolist()])
        metric_path = os.path.join(
            outer_dir, f"{family}_pod_projection_metrics.csv"
        )
        with open(metric_path, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["step", "time", "physical_norm", "family_residual_norm"])
            for i, value in enumerate(residual):
                writer.writerow([
                    i, rows[i+1][0],
                    np.sqrt(max(0.0, physical[i] @ (weights * physical[i]))),
                    np.sqrt(max(0.0, value @ (weights * value))),
                ])
        return physical, rows, 1

    forward_pod_count = 0
    adjoint_pod_count = 0
    enriched_pod_count = 0
    reference_states = {}
    try:
        if "forward" in family_columns:
            reference = project_pod_reference("forward", family_basis["forward"])
            if reference:
                reference_states["forward"] = reference[0]
                forward_pod_count = reference[2]
        if "adjoint" in family_columns:
            reference = project_pod_reference("adjoint", family_basis["adjoint"])
            if reference:
                reference_states["adjoint"] = reference[0]
                adjoint_pod_count = reference[2]
    except PodReferenceLayoutError as exc:
        return {"status": "unavailable", "reason": str(exc),
                "forward_histories": forward_count,
                "adjoint_histories": adjoint_count,
                "forward_pod_histories": 0,
                "adjoint_pod_histories": 0,
                "enriched_pod_histories": 0}

    if reference_states:
        enriched_gram = enriched_basis.T @ (weights[:, None] * enriched_basis)
        for family, physical in reference_states.items():
            coefficient_path = os.path.join(outer_dir, f"{family}_pod_coefficients.csv")
            with open(coefficient_path, newline="", encoding="utf-8") as handle:
                rows = list(csv.reader(handle, skipinitialspace=True))
            projection_state = physical
            basis = enriched_basis
            enriched_coeff = np.linalg.solve(
                enriched_gram,
                basis.T @ (weights[:, None] * projection_state.T),
            ).T
            residual = projection_state - enriched_coeff @ basis.T
            out_path = os.path.join(
                outer_dir, f"{family}_enriched_pod_projection.csv"
            )
            with open(out_path, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", *[
                    f"enriched_{i+1}" for i in range(enriched_basis.shape[1])
                ]])
                for i, row in enumerate(enriched_coeff):
                    writer.writerow([i, rows[i+1][0], *row.tolist()])
            with open(os.path.join(
                    outer_dir, f"{family}_enriched_pod_projection_metrics.csv"),
                    "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle)
                writer.writerow(["step", "time", "physical_norm", "enriched_residual_norm"])
                for i, value in enumerate(residual):
                    writer.writerow([
                        i, rows[i+1][0],
                        np.sqrt(max(0.0, physical[i] @ (weights * physical[i]))),
                        np.sqrt(max(0.0, value @ (weights * value))),
                    ])
            enriched_pod_count += 1

    # Export overlaps between the actual family subspaces.  These are the
    # weighted cross-Gram entries used to diagnose family mixing.
    overlap_path = os.path.join(outer_dir, "family_overlaps.csv")
    names = list(family_basis)
    with open(overlap_path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["row_family", "row_mode", "column_family", "column_mode",
                         "weighted_overlap"])
        for left_name in names:
            left = family_basis[left_name]
            for right_name in names:
                right = family_basis[right_name]
                cross = left.T @ (weights[:, None] * right)
                for i in range(cross.shape[0]):
                    for j in range(cross.shape[1]):
                        writer.writerow([left_name, i + 1, right_name, j + 1,
                                         f"{cross[i,j]:.16e}"])
    return {"status": "available", "forward_histories": forward_count,
            "adjoint_histories": adjoint_count,
            "forward_pod_histories": forward_pod_count,
            "adjoint_pod_histories": adjoint_pod_count,
            "enriched_pod_histories": enriched_pod_count, "family_rank": {
                name: int(basis.shape[1]) for name, basis in family_basis.items()
            }}


def write_pod_reference_factors(
    comm: MPI.Comm,
    outer_dir: str,
    family: str,
    pod,
    n_fields: int,
    times: list[float],
    field_size: int,
    mode_limit: int,
    layout_fingerprint: str,
) -> None:
    """Persist compact physical POD modes and coefficient time labels.

    A rank-local shard is written for each Python peer rank. The row order is
    field-major, then local elements, then GLL points. The optional
    NEKO_ROM_POD_REFERENCE_OUTPUT environment setting selects compressed
    (default), uncompressed, or none. It does not affect online POD or
    the separately saved bounded restart history.
    """

    output = os.environ.get("NEKO_ROM_POD_REFERENCE_OUTPUT", "compressed").strip().lower()
    if output not in ("compressed", "uncompressed", "none"):
        raise ValueError("NEKO_ROM_POD_REFERENCE_OUTPUT must be compressed, uncompressed or none")
    if output == "none":
        return
    save_reference = np.savez_compressed if output == "compressed" else np.savez
    modes = np.asarray(getattr(pod, "u_1t", np.empty((0, 0))), dtype=np.float64)
    singular = np.asarray(getattr(pod, "d_1t", np.empty(0)), dtype=np.float64)
    # factors_from_pod consumes every paired POD mode/singular value, without
    # applying the output/plotting mode limit.  Keep the raw factor complete so
    # a later process can replay the history recurrence exactly.
    usable = min(modes.shape[1] if modes.ndim == 2 else 0, singular.size)
    if (field_size < 1 or modes.shape[0] % field_size != 0
            or n_fields > modes.shape[0] // field_size or usable < 1):
        raise ValueError(f"cannot persist empty or malformed {family} POD factors")
    projection_count = min(usable, int(mode_limit))
    # The physical components are already the leading field-major rows.
    # Avoid constructing a second complete mode matrix just to write a shard.
    physical_modes = modes[:n_fields * field_size, :projection_count]
    path = os.path.join(
        outer_dir, f"{family}_pod_reference_rank{comm.Get_rank():03d}.npz"
    )
    save_reference(
        path,
        modes=physical_modes,
        singular_values=singular[:projection_count],
        times=np.asarray(times, dtype=np.float64),
        mode_count=np.asarray(projection_count, dtype=np.int64),
        layout_fingerprint=np.asarray(str(layout_fingerprint)),
        n_fields=np.asarray(n_fields, dtype=np.int64),
        python_rank=np.asarray(comm.Get_rank(), dtype=np.int64),
        python_mpi_ranks=np.asarray(comm.Get_size(), dtype=np.int64),
        python_local_spatial_rows=np.asarray(field_size, dtype=np.int64),
    )


def restart_outer_index(case_cfg: dict, case_path: str) -> int:
    """Return the next ROM outer index implied by an optimizer checkpoint."""

    optimization = case_cfg.get("optimization", {})
    solver = optimization.get("solver", {}) if isinstance(optimization, dict) else {}
    restart_file = solver.get("restart_file") if isinstance(solver, dict) else None
    if not restart_file:
        return 0
    checkpoint_path = os.path.expanduser(str(restart_file))
    if not os.path.isabs(checkpoint_path):
        checkpoint_path = os.path.join(os.path.dirname(os.path.abspath(case_path)), checkpoint_path)
    if not os.path.isfile(checkpoint_path):
        raise FileNotFoundError(f"optimizer restart checkpoint not found: {checkpoint_path}")
    try:
        import h5py
        with h5py.File(checkpoint_path, "r") as checkpoint:
            iteration = int(checkpoint["Optimizer/checkpoint"].attrs["iter"])
    except (ImportError, KeyError, OSError, TypeError, ValueError) as exc:
        raise ValueError(
            f"cannot read optimizer iteration from checkpoint {checkpoint_path}"
        ) from exc
    if iteration < 0:
        raise ValueError(f"checkpoint iteration must be nonnegative, got {iteration}")
    return iteration


def promote_history_state_after_checkpoint(
    comm: MPI.Comm,
    case_cfg: dict,
    case_path: str,
    output_root: str,
    state_outer: int,
) -> bool:
    """Promote current history only after its matching HDF5 checkpoint exists."""

    if state_outer < 0:
        return False
    optimization = case_cfg.get("optimization", {})
    solver = optimization.get("solver", {}) if isinstance(optimization, dict) else {}
    checkpoint = solver.get("checkpoint", {}) if isinstance(solver, dict) else {}
    checkpoint = checkpoint if isinstance(checkpoint, dict) else {}
    checkpoint_dir = os.path.expanduser(str(checkpoint.get("path", "./checkpoints/")))
    if not os.path.isabs(checkpoint_dir):
        checkpoint_dir = os.path.join(
            os.path.dirname(os.path.abspath(case_path)), checkpoint_dir
        )
    base = str(checkpoint.get("base", "optimizer_checkpoint"))
    file_format = str(checkpoint.get("format", "hdf5")).lower()
    extension = "h5" if file_format in ("h5", "hdf5", "hf5", "hdf") else file_format
    checkpoint_path = os.path.join(
        checkpoint_dir, f"{base}_{state_outer + 1:05d}.{extension}"
    )
    visibility = comm.allgather(os.path.isfile(checkpoint_path))
    if not any(visibility):
        return False
    if not all(visibility):
        raise RuntimeError(f"checkpoint visibility differs across Python ranks: {checkpoint_path}")
    local_error = None
    try:
        import h5py
        with h5py.File(checkpoint_path, "r") as handle:
            saved_iteration = int(handle["Optimizer/checkpoint"].attrs["iter"])
        if saved_iteration != state_outer + 1:
            raise RuntimeError(
                f"checkpoint file {checkpoint_path} has iteration {saved_iteration}, "
                f"expected {state_outer + 1}"
            )
    except Exception as exc:
        local_error = f"Python rank {comm.Get_rank()}: {exc}"
    errors = [item for item in comm.allgather(local_error) if item]
    if errors:
        raise RuntimeError("could not verify optimizer checkpoint: " + "; ".join(errors))

    state_dir = os.path.join(output_root, "history_state")
    for family in ("forward", "adjoint"):
        current = os.path.join(
            state_dir, f"{family}_current_rank{comm.Get_rank():03d}.npz"
        )
        if not os.path.isfile(current):
            continue
        with np.load(current) as saved:
            matches = int(saved["outer_iteration"]) == state_outer
        if not comm.allreduce(int(matches), op=MPI.MIN):
            continue
        committed = os.path.join(
            state_dir, f"{family}_committed_rank{comm.Get_rank():03d}.npz"
        )
        temporary = committed + f".tmp.{os.getpid()}"
        shutil.copyfile(current, temporary)
        os.replace(temporary, committed)
    return True


def _stream_policy(stream):
    if stream is None:
        return None
    return {
        "batch_size": int(stream.batch_size),
        "n_modes": int(stream.n_modes),
        **({"internal_pod_rank": int(stream.internal_pod_rank)}
           if stream.internal_pod_rank is not None and stream.internal_pod_rank != stream.n_modes else {}),
        "i_stream": int(stream.i_stream),
        "dtype": np.dtype(stream.dtype).name,
        "write_modes": bool(stream.write_modes),
        "output_reconstruction": bool(stream.output_reconstruction),
        "normalization_exponent": float(stream.normalization_exponent),
        "output_precision": stream.output_precision,
        "output_format": stream.output_format,
        "output_file_name": stream.output_file_name,
        "reconstruction_output_precision": stream.reconstruction_output_precision,
        "reconstruction_output_format": stream.reconstruction_output_format,
        "reconstruction_output_file_name": stream.reconstruction_output_file_name,
    }


def validate_restart_history(
    output_root: str,
    start_outer: int,
    cfg,
    python_size: int,
) -> None:
    """Validate complete, compatible prior outer records before restart."""

    if start_outer == 0:
        existing = os.listdir(output_root) if os.path.isdir(output_root) else []
        if existing:
            raise RuntimeError(
                "fresh optimizer start would overwrite existing ROM outputs/state; "
                "move them or set optimization.solver.restart_file"
            )
        return
    if not os.path.isdir(output_root):
        raise RuntimeError(
            f"checkpoint resumes at outer {start_outer}, but {output_root} is missing"
        )
    expected_names = {f"outer_{i:03d}" for i in range(start_outer)}
    actual_names = {
        name for name in os.listdir(output_root) if re.fullmatch(r"outer_\d+", name)
    }
    missing = sorted(expected_names - actual_names)
    unexpected = sorted(
        name for name in actual_names
        if int(name.split("_")[1]) >= start_outer
    )
    if missing or unexpected:
        raise RuntimeError(
            "restart output sequence is incomplete or would overwrite data: "
            f"missing={missing}, existing_at_or_after_resume={unexpected}"
        )
    for outer in range(start_outer):
        outer_dir = os.path.join(output_root, f"outer_{outer:03d}")
        metadata_path = os.path.join(outer_dir, "basis_metadata.json")
        history_path = os.path.join(outer_dir, "recycled_rom_history.json")
        if not (os.path.isfile(metadata_path) and os.path.isfile(history_path)):
            raise RuntimeError(f"outer {outer} is incomplete; required history manifests are missing")
        with open(metadata_path, encoding="utf-8") as handle:
            metadata = json.load(handle)
        if int(metadata.get("outer_iteration", -1)) != outer:
            raise RuntimeError(f"outer {outer} metadata has a mismatched outer_iteration")
        expected_policy = {
            "history_type": cfg.history_type,
            "forgetting_factor": float(cfg.forgetting_factor),
            "history_outer_iterations_requested": int(cfg.history_outer_iterations),
            "history_forward_rank": int(cfg.history_forward_rank),
            "history_adjoint_rank": int(cfg.history_adjoint_rank),
            "field_metric_weights": [float(value) for value in cfg.field_metric_weights],
            "scalar_metric_weight": float(cfg.scalar_metric_weight),
            "adjoint_pod_normalization_exponent": float(
                cfg.adjoint_pod_normalization_exponent
                if cfg.basis_adjoint != "forward" else 0.0
            ),
        }
        # A few direct restart-validator callers construct the historical
        # lightweight policy namespace. Production PODConfig always carries
        # both resolved stream fields, for which these policies are strict.
        if hasattr(cfg, "forward_stream"):
            expected_policy["forward_stream"] = _stream_policy(cfg.forward_stream)
        if hasattr(cfg, "adjoint_stream_config"):
            expected_policy["adjoint_stream"] = _stream_policy(
                cfg.adjoint_stream_config
            )
        absent = [
            key for key in expected_policy
            if key not in metadata and not (
                key == "adjoint_pod_normalization_exponent"
                and expected_policy[key] == 0.0
            )
        ]
        if absent:
            raise RuntimeError(
                f"outer {outer} predates restart history policy metadata: {absent}; "
                "cannot guarantee the same history recurrence"
            )
        changed = {
            key: (metadata[key], expected)
            for key, expected in expected_policy.items()
            if metadata.get(
                key,
                0.0 if key == "adjoint_pod_normalization_exponent" else None,
            ) != expected
        }
        if changed:
            raise RuntimeError(f"outer {outer} history configuration differs from restart: {changed}")
    state_dir = os.path.join(output_root, "history_state")
    if not os.path.isdir(state_dir):
        raise RuntimeError("bounded optimizer history_state directory is missing")
    families = (
        ("forward_velocity", "forward_scalar", "adjoint_velocity", "adjoint_scalar")
        if getattr(cfg, "basis_variables", "coupled") == "independent"
        else ("forward", "adjoint")
    )
    for family in families:
        required = family.startswith("forward") or cfg.basis_adjoint != "forward"
        if not required:
            continue
        for py_rank in range(python_size):
            state_path = os.path.join(state_dir, f"{family}_rank{py_rank:03d}.npz")
            if not os.path.isfile(state_path):
                raise RuntimeError(f"bounded {family} history state is missing: {state_path}")
            with np.load(state_path) as saved:
                if (int(saved["python_rank"]) != py_rank
                        or int(saved["python_mpi_ranks"]) != python_size
                        or str(saved["history_type"]) != cfg.history_type
                        or int(saved["outer_iteration"]) != start_outer - 1):
                    raise RuntimeError(
                        f"bounded {family} history state does not match checkpoint outer "
                        f"{start_outer - 1}: {state_path}"
                    )


def write_recycled_history_state(
    comm: MPI.Comm,
    outer_dir: str,
    family: str,
    history: list,
    n_fields: int,
    local_rows: int,
    layout_fingerprint: str,
    cfg,
) -> None:
    """Persist only the bounded aggregate/window needed by the next restart."""

    if not history:
        raise ValueError(f"cannot save empty {family} history state")
    counts = [int(item.modes.shape[1]) for item in history]
    modes = np.concatenate([np.asarray(item.modes, dtype=np.float64) for item in history], axis=1)
    singular = np.concatenate([
        np.asarray(item.singular_values, dtype=np.float64) for item in history
    ])
    if (modes.shape != (n_fields * local_rows, sum(counts))
            or singular.shape != (sum(counts),)
            or np.any(~np.isfinite(modes))
            or np.any(~np.isfinite(singular))
            or np.any(singular < 0.0)):
        raise ValueError(f"malformed or nonfinite {family} history state")
    state_dir = os.path.join(os.path.dirname(outer_dir), "history_state")
    os.makedirs(state_dir, exist_ok=True)
    path = os.path.join(state_dir, f"{family}_rank{comm.Get_rank():03d}.npz")
    temporary_path = path + f".tmp.{os.getpid()}"
    with open(temporary_path, "wb") as handle:
        np.savez_compressed(
        handle,
        modes=modes,
        singular_values=singular,
        mode_counts=np.asarray(counts, dtype=np.int64),
        iterations=np.asarray([int(item.iteration) for item in history], dtype=np.int64),
        history_type=np.asarray(cfg.history_type),
        outer_iteration=np.asarray(int(history[-1].iteration), dtype=np.int64),
        forgetting_factor=np.asarray(cfg.forgetting_factor, dtype=np.float64),
        history_outer_iterations=np.asarray(cfg.history_outer_iterations, dtype=np.int64),
        history_rank=np.asarray(
            cfg.history_forward_rank if family.startswith("forward") else cfg.history_adjoint_rank,
            dtype=np.int64,
        ),
        field_metric_weights=np.asarray(cfg.field_metric_weights, dtype=np.float64),
        scalar_metric_weight=np.asarray(cfg.scalar_metric_weight, dtype=np.float64),
        adjoint_pod_normalization_exponent=np.asarray(
            cfg.adjoint_pod_normalization_exponent, dtype=np.float64
        ),
        layout_fingerprint=np.asarray(layout_fingerprint),
        n_fields=np.asarray(n_fields, dtype=np.int64),
        local_rows=np.asarray(local_rows, dtype=np.int64),
        python_rank=np.asarray(comm.Get_rank(), dtype=np.int64),
        python_mpi_ranks=np.asarray(comm.Get_size(), dtype=np.int64),
        )
    os.replace(temporary_path, path)
def restore_factor_history(
    comm: MPI.Comm,
    output_root: str,
    start_outer: int,
    family: str,
    local_mass: np.ndarray,
    n_fields: int,
    local_rows: int,
    cfg,
    svd,
    layout_fingerprint: str,
) -> list:
    """Restore the bounded history state saved beside the previous outer basis."""

    if start_outer == 0:
        return []
    raw_factors = []
    local_error = None
    try:
        state_outer = start_outer - 1
        path = os.path.join(
            output_root, "history_state",
            f"{family}_rank{comm.Get_rank():03d}.npz",
        )
        with np.load(path) as saved:
            modes = np.asarray(saved["modes"], dtype=np.float64)
            singular = np.asarray(saved["singular_values"], dtype=np.float64)
            counts = np.asarray(saved["mode_counts"], dtype=np.int64)
            iterations = np.asarray(saved["iterations"], dtype=np.int64)
            expected_rank = (
                cfg.history_forward_rank if family.startswith("forward")
                else cfg.history_adjoint_rank
            )
            if (int(saved["python_rank"]) != comm.Get_rank()
                    or int(saved["python_mpi_ranks"]) != comm.Get_size()
                    or int(saved["n_fields"]) != n_fields
                    or int(saved["local_rows"]) != local_rows
                    or str(saved["history_type"]) != cfg.history_type
                    or float(saved["forgetting_factor"]) != float(cfg.forgetting_factor)
                    or int(saved["history_outer_iterations"]) != int(cfg.history_outer_iterations)
                    or int(saved["history_rank"]) != int(expected_rank)
                    or int(saved["outer_iteration"]) != state_outer
                    or not np.array_equal(
                        np.asarray(saved["field_metric_weights"], dtype=np.float64),
                        np.asarray(cfg.field_metric_weights, dtype=np.float64),
                    )
                    or float(saved["scalar_metric_weight"]) != float(cfg.scalar_metric_weight)
                    or (family.startswith("adjoint") and (
                        ("adjoint_pod_normalization_exponent" not in saved.files
                         and cfg.adjoint_pod_normalization_exponent != 0.0)
                        or ("adjoint_pod_normalization_exponent" in saved.files
                            and float(saved["adjoint_pod_normalization_exponent"])
                            != float(cfg.adjoint_pod_normalization_exponent))
                    ))
                    or str(saved["layout_fingerprint"]) != layout_fingerprint
                    or modes.shape != (n_fields * local_rows, int(np.sum(counts)))
                    or singular.shape != (int(np.sum(counts)),)
                    or counts.ndim != 1 or iterations.shape != counts.shape
                    or np.any(counts < 0) or np.any(~np.isfinite(modes))
                    or np.any(~np.isfinite(singular)) or np.any(singular < 0.0)
                    or not np.all(np.isfinite(local_mass))
                    or np.any(np.asarray(local_mass) <= 0.0)
                    or (cfg.history_type == "exponential" and counts.size != 1)
                    or (cfg.history_type == "fixed_depth" and (
                        counts.size > cfg.history_outer_iterations
                        or not np.array_equal(
                            iterations,
                            np.arange(max(0, start_outer - cfg.history_outer_iterations), start_outer),
                        )
                    ))
                    or (cfg.history_type == "exponential" and (
                        iterations.shape != (1,) or int(iterations[0]) != state_outer
                    ))):
                raise RuntimeError(
                    f"saved {family} checkpoint history at outer {state_outer} has incompatible metadata/layout"
                )
        offsets = np.concatenate(([0], np.cumsum(counts)))
        for index, (outer, count) in enumerate(zip(iterations, counts)):
            raw_factors.append(DistributedPODFactors(
                modes[:, offsets[index]:offsets[index + 1]],
                singular[offsets[index]:offsets[index + 1]],
                int(outer),
            ))
    except Exception as exc:
        local_error = f"Python rank {comm.Get_rank()}: {exc}"
    errors = [item for item in comm.allgather(local_error) if item]
    if errors:
        raise RuntimeError("could not restore distributed POD factors: " + "; ".join(errors))

    return raw_factors


def set_debug(enabled: bool) -> None:
    global DEBUG
    DEBUG = enabled


def log(comm: MPI.Comm, msg: str) -> None:
    if not DEBUG:
        return
    print(
        f"[py r={comm.Get_rank()}/{comm.Get_size()}] {msg}",
        flush=True,
    )


def as_bool(value, default: bool = False) -> bool:
    if value is None:
        return default
    if isinstance(value, str):
        return value.strip().lower() in ("1", "true", "yes", "y", "t")
    return bool(value)


def strip_json_comments(text: str) -> str:
    out = []
    idx = 0
    n_chars = len(text)
    in_string = False
    escaped = False

    while idx < n_chars:
        char = text[idx]

        if in_string:
            out.append(char)
            if escaped:
                escaped = False
            elif char == "\\":
                escaped = True
            elif char == '"':
                in_string = False
            idx += 1
            continue

        if char == '"':
            in_string = True
            out.append(char)
            idx += 1
            continue

        if char == "/" and idx + 1 < n_chars:
            nxt = text[idx + 1]
            if nxt == "/":
                idx += 2
                while idx < n_chars and text[idx] != "\n":
                    idx += 1
                continue
            if nxt == "*":
                idx += 2
                while idx + 1 < n_chars:
                    if text[idx] == "*" and text[idx + 1] == "/":
                        break
                    idx += 1
                idx += 2
                continue

        out.append(char)
        idx += 1

    return "".join(out)


def load_case_config(case_path: str) -> dict:
    with open(case_path, "r", encoding="utf-8") as handle:
        text = handle.read()
    cleaned = strip_json_comments(text)
    cleaned = re.sub(r",\s*([}\]])", r"\1", cleaned)
    return json.loads(cleaned)


def rotate_existing_file(path: str) -> Optional[str]:
    if not os.path.exists(path):
        return None

    stem, ext = os.path.splitext(path)
    idx = 1
    while True:
        candidate = f"{stem}_{idx:03d}{ext}"
        if not os.path.exists(candidate):
            os.rename(path, candidate)
            return candidate
        idx += 1


def count_enabled_scalars(case_cfg: dict) -> int:
    case_data = case_cfg.get("case", {})
    if not isinstance(case_data, dict):
        return 0

    scalar_cfg = case_data.get("scalar")
    if isinstance(scalar_cfg, dict):
        return int(as_bool(scalar_cfg.get("enabled"), True))

    scalar_cfgs = case_data.get("scalars")
    if not isinstance(scalar_cfgs, list):
        return 0

    return sum(
        1
        for entry in scalar_cfgs
        if not isinstance(entry, dict)
        or as_bool(entry.get("enabled"), True)
    )


@dataclass(frozen=True)
class PODConfig:
    batch_size: int
    keep_modes: int
    i_stream: int
    dtype: type
    write_modes: bool
    mode_output_dtype: type
    mode_output_format: str
    mode_output_file_name: str
    adjoint_mode_output_file_name: str
    include_scalar: bool
    debug: bool
    snapshot_dt: float
    input_mode: str = "instantaneous"
    window_duration: float = 0.0
    statistics_start_time: float = 0.0
    keep_partial_window: bool = False
    closure_enabled: bool = False
    closure_regularisation: float = 1.0e-12
    closure_nut_max: float | None = None
    closure_field_scale: float = 1.0
    scalar_closure: str = "off"
    gammat_regularisation: float = 1.0e-12
    gammat_max: float | None = None
    gammat_field_scale: float = 1.0
    turbulent_schmidt: float = 0.7
    stream_adjoint: bool = False
    adjoint_i_stream: int = 1
    history_outer_iterations: int = 3
    history_type: str = "fixed_depth"
    forgetting_factor: float = 0.7
    history_forward_rank: int = 0
    history_adjoint_rank: int = 0
    basis_forward: str = "forward"
    basis_adjoint: str = "forward"
    basis_variables: str = "coupled"
    pod_variables: str = "coupled"
    pod_component: str = "coupled"
    scalar_metric_weight: float = 1.0
    trajectory_diagnostics_enabled: bool = False
    admissibility_projection: str = "velocity_inlet_xmin"
    # These are derived implementation labels retained in the peer metadata;
    # they are never read from a migrated nested case.
    formulation: str = "forward_galerkin"
    sensitivity_source: str = "exact_galerkin"
    # Design transformation is applied by the Neko ROM after physical POD
    # construction and history recycling.
    basis_transform: str = "none"
    differentiate_basis: bool = False
    basis_transform_tau: float = 1.0
    adjoint_pod_normalization_exponent: float = 0.0
    # Stream settings are kept as resolved records so independent Python
    # forward/adjoint POD policies remain inspectable and reproducible.
    forward_stream: "PODStreamConfig | None" = None
    adjoint_stream_config: "PODStreamConfig | None" = None
    # Working rank of the incremental SVD, never the communicated rank.
    internal_pod_rank: int | None = None

    @property
    def n_fields(self) -> int:
        if self.pod_component == "velocity":
            return 3
        if self.pod_component == "scalar":
            return 1
        return (4 if self.include_scalar else 3) + int(self.closure_enabled) + int(self.scalar_closure_enabled)

    @property
    def n_input_fields(self) -> int:
        if self.pod_component == "velocity":
            return 3
        if self.pod_component == "scalar":
            return 1
        return 4 if self.include_scalar else 3

    @property
    def scalar_closure_enabled(self) -> bool:
        return self.scalar_closure != "off"

    @property
    def field_metric_weights(self) -> list[float]:
        """Return the spatial-metric multiplier for every POD field.

        Closure fields are diagnostic/enrichment fields in the existing POD
        path and retain unit weight.  Only the physical passive scalar gets
        the user-configured coupled-state weighting.
        """

        if self.pod_component in ("velocity", "scalar"):
            return [1.0] * self.n_fields
        weights = [1.0, 1.0, 1.0]
        if self.include_scalar:
            weights.append(self.scalar_metric_weight)
        weights.extend([1.0] * (self.n_fields - len(weights)))
        return weights


@dataclass(frozen=True)
class PODStreamConfig:
    """Resolved settings for one physical snapshot stream."""

    batch_size: int
    n_modes: int
    i_stream: int
    dtype: type
    write_modes: bool
    output_reconstruction: bool
    normalization_exponent: float = 0.0
    output_precision: str = "sp"
    output_format: str = "fld"
    output_file_name: str = "POD_modes"
    reconstruction_output_precision: str | None = None
    reconstruction_output_format: str | None = None
    reconstruction_output_file_name: str = "pod_reconstruction"
    internal_pod_rank: int | None = None


@dataclass
class EnergyState:
    total: float = 0.0
    count: int = 0

    def add(
        self, comm: MPI.Comm, fields: list[np.ndarray], bm: np.ndarray
    ) -> None:
        local_energy = 0.0
        for field in fields:
            local_energy += np.sum(field * field * bm, dtype=np.float64)
        self.total += float(comm.allreduce(local_energy, op=MPI.SUM))
        self.count += 1


def load_pod_config(case_path: str) -> tuple[dict, PODConfig]:
    case = load_case_config(case_path)
    state_recovery = case.get("state_recovery", {})
    optimization = case.get("optimization", {})
    solver = optimization.get("solver", {}) if isinstance(optimization, dict) else {}
    nested_rom = solver.get("rom") if isinstance(solver, dict) else None
    if "rom" in case:
        raise ValueError(
            "top-level rom configuration was removed; use optimization.solver.rom"
        )
    rom_active = (isinstance(solver, dict) and
                  str(solver.get("type", "")).strip() == "rom_mma")
    if rom_active and state_recovery.get("type", "pod") != "pod":
        raise ValueError(
            "POD ROM recovery requires state_recovery.type=pod; "
            "use the URANS POD recovery tool for urans_pod"
        )
    if nested_rom is None:
        if rom_active:
            raise KeyError("rom_mma requires optimization.solver.rom")
        rom_cfg = {}
    else:
        rom_cfg = nested_rom
    if not isinstance(rom_cfg, dict):
        raise KeyError("optimization.solver.rom must be a JSON object")
    rom_schema = resolve_rom_config(rom_cfg)
    if "stream_adjoint" in rom_cfg:
        raise ValueError(
            "optimization.solver.rom.stream_adjoint is obsolete; use "
            "state_recovery.adjoint_stream"
        )
    if not isinstance(state_recovery, dict):
        raise KeyError("case['state_recovery'] must be a dict")

    # ROM recovery has one explicit forward stream policy and an optional
    # independent adjoint policy. Presence of adjoint_stream, including an
    # empty object, enables that stream. Do not mix the old flat stream keys
    # with the nested schema: that made Python and Fortran resolve different
    # values depending on which field happened to be present.
    forward_stream_raw = state_recovery.get("forward_stream")
    legacy_flat_stream = forward_stream_raw is None and not rom_active
    if forward_stream_raw is None:
        if rom_active:
            raise ValueError("state_recovery.forward_stream must be an object")
        flat_keys = {
            "batch_size", "n_modes", "i_stream", "dtype", "write_modes",
            "internal_pod_rank", "output_reconstruction", "output_precision",
            "output_format", "output_file_name", "reconstruction_output_precision",
            "reconstruction_output_format", "reconstruction_output_file_name",
        }
        forward_stream_raw = {key: value for key, value in state_recovery.items()
                              if key in flat_keys}
    if not isinstance(forward_stream_raw, dict):
        raise ValueError("state_recovery.forward_stream must be an object")
    legacy_stream_keys = {
        "batch_size", "n_modes", "i_stream", "dtype", "write_modes",
        "output_reconstruction", "stream_adjoint", "adjoint_i_stream",
        "adjoint_pod_normalization_exponent", "internal_pod_rank", "output_precision",
        "output_format", "output_file_name", "reconstruction_output_precision",
        "reconstruction_output_format", "reconstruction_output_file_name",
    }
    legacy_present = legacy_stream_keys.intersection(state_recovery) if not legacy_flat_stream else set()
    if legacy_present:
        raise ValueError(
            "legacy flat state_recovery stream fields are not supported with "
            "forward_stream: " + ", ".join(sorted(legacy_present))
        )
    adjoint_present = ("adjoint_stream" in state_recovery or
                       (legacy_flat_stream and as_bool(state_recovery.get("stream_adjoint"), False)))
    adjoint_stream_raw = state_recovery.get("adjoint_stream")
    if legacy_flat_stream and adjoint_present:
        adjoint_stream_raw = {
            "i_stream": state_recovery.get("adjoint_i_stream", state_recovery.get("i_stream", 1)),
            "normalization_exponent": state_recovery.get(
                "adjoint_pod_normalization_exponent", 0.0
            ),
        }
    if adjoint_present and not isinstance(adjoint_stream_raw, dict):
        raise ValueError("state_recovery.adjoint_stream must be an object")

    def resolve_stream(raw: dict, base: dict, *, adjoint: bool = False):
        allowed = {
            "batch_size", "n_modes", "i_stream", "dtype", "write_modes",
            "internal_pod_rank", "output_reconstruction", "output_precision", "output_format",
            "output_file_name", "reconstruction_output_precision",
            "reconstruction_output_format", "reconstruction_output_file_name",
        }
        if adjoint:
            allowed.add("normalization_exponent")
        unknown = set(raw).difference(allowed)
        if unknown:
            name = "adjoint_stream" if adjoint else "forward_stream"
            raise ValueError(
                f"unsupported state_recovery.{name} fields: {sorted(unknown)}"
            )
        if adjoint and as_bool(raw.get("output_reconstruction"), False):
            raise ValueError(
                "state_recovery.adjoint_stream.output_reconstruction is not "
                "supported; reconstruction output is forward-stream only"
            )
        values = {**base, **raw}
        if rom_active:
            name = "adjoint_stream" if adjoint else "forward_stream"
            for key in ("write_modes", "output_reconstruction"):
                if key in values and not isinstance(values[key], bool):
                    raise ValueError(
                        f"state_recovery.{name}.{key} must be a JSON boolean"
                    )
        required = ("batch_size", "n_modes", "i_stream", "dtype")
        missing = [key for key in required if key not in values]
        if missing:
            name = "adjoint_stream" if adjoint else "forward_stream"
            raise ValueError(f"state_recovery.{name} missing required fields: {missing}")
        # Resolve independently for each stream. If omitted, use that stream's
        # output rank (not the other stream's internal rank).
        values.setdefault("internal_pod_rank", values["n_modes"])
        integer_values = {}
        for key in ("batch_size", "n_modes", "i_stream", "internal_pod_rank"):
            value = values[key]
            if isinstance(value, bool):
                raise ValueError(f"stream {key} must be a positive integer")
            try:
                integer = int(value)
            except (TypeError, ValueError) as exc:
                raise ValueError(f"stream {key} must be a positive integer") from exc
            if integer != value or integer < 1:
                raise ValueError(f"stream {key} must be a positive integer")
            integer_values[key] = integer
        if integer_values["internal_pod_rank"] < integer_values["n_modes"]:
            raise ValueError("stream internal_pod_rank must be at least n_modes")
        dtype_name = str(values["dtype"]).strip().lower()
        if dtype_name == "single":
            stream_dtype = np.float32
        elif dtype_name == "double":
            stream_dtype = np.float64
        else:
            raise ValueError(f"Unsupported stream dtype '{dtype_name}'")
        output_precision = str(values.get("output_precision", "sp")).strip().lower()
        if output_precision not in ("sp", "single", "dp", "double"):
            raise ValueError(
                f"Unsupported stream output_precision '{output_precision}'"
            )
        exponent = 0.0
        if adjoint:
            exponent_raw = values.get("normalization_exponent", 0.0)
            try:
                exponent = float(exponent_raw)
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    "adjoint_stream.normalization_exponent must be finite and nonnegative"
                ) from exc
            if isinstance(exponent_raw, bool) or not np.isfinite(exponent) or exponent < 0.0:
                raise ValueError(
                    "adjoint_stream.normalization_exponent must be finite and nonnegative"
                )
        return PODStreamConfig(
            **integer_values,
            dtype=stream_dtype,
            write_modes=as_bool(values.get("write_modes")),
            output_reconstruction=as_bool(values.get("output_reconstruction")),
            normalization_exponent=exponent,
            output_precision=output_precision,
            output_format=str(values.get("output_format", "fld")),
            output_file_name=str(values.get("output_file_name", "POD_modes")),
            reconstruction_output_precision=(
                str(values["reconstruction_output_precision"])
                if values.get("reconstruction_output_precision") is not None
                else None
            ),
            reconstruction_output_format=(
                str(values["reconstruction_output_format"])
                if values.get("reconstruction_output_format") is not None
                else None
            ),
            reconstruction_output_file_name=str(
                values.get("reconstruction_output_file_name", "pod_reconstruction")
            ),
        )

    forward_stream = resolve_stream(forward_stream_raw, {})
    adjoint_stream = (
        resolve_stream(adjoint_stream_raw, {
            "batch_size": forward_stream.batch_size,
            "n_modes": forward_stream.n_modes,
            "i_stream": forward_stream.i_stream,
            "dtype": "single" if forward_stream.dtype is np.float32 else "double",
            "write_modes": forward_stream.write_modes,
            # Neko has a single forward reconstruction writer. Do not report
            # the forward setting as an effective adjoint capability.
            "output_reconstruction": False,
            "output_precision": forward_stream.output_precision,
            "output_format": forward_stream.output_format,
            "output_file_name": forward_stream.output_file_name,
            "reconstruction_output_precision": forward_stream.reconstruction_output_precision,
            "reconstruction_output_format": forward_stream.reconstruction_output_format,
            "reconstruction_output_file_name": forward_stream.reconstruction_output_file_name,
        }, adjoint=True)
        if adjoint_present else None
    )
    enabled_scalars = count_enabled_scalars(case)
    include_scalar = enabled_scalars > 0
    if enabled_scalars > 1:
        raise ValueError(
            "POD state recovery currently supports exactly one enabled "
            "scalar in the case."
        )
    basis_variables = rom_schema.get("basis_variables", "coupled")
    pod_variables = state_recovery.get("pod_variables", basis_variables)
    if pod_variables not in ("coupled", "independent"):
        raise ValueError("state_recovery.pod_variables must be coupled or independent")
    if pod_variables == "independent" and basis_variables != "independent":
        raise ValueError("independent POD collection requires basis.variables=independent")
    if pod_variables == "independent" and not include_scalar:
        raise ValueError("independent POD collection requires one enabled passive scalar")

    dtype = forward_stream.dtype

    output_precision = str(forward_stream.output_precision).strip().lower()
    if output_precision in ("sp", "single"):
        mode_output_dtype = np.float32
    elif output_precision in ("dp", "double"):
        mode_output_dtype = np.float64
    else:
        raise ValueError(
            f"Unsupported output_precision '{output_precision}'"
        )

    mode_output_format = str(forward_stream.output_format).strip().lower()
    mode_output_file_name = str(forward_stream.output_file_name).strip()
    adjoint_mode_output_file_name = str(
        state_recovery.get("adjoint_output_file_name", "adjoint_POD_modes")
    ).strip()

    i_stream = forward_stream.i_stream
    timestep = float(case["case"]["time"]["timestep"])

    # Public ROM selection is the basis pair, basis transformation, and
    # whether that transformation is differentiated. Total-rank overrides
    # and legacy sensitivity/formulation labels are not accepted.
    if rom_active:
        state_rank_keys = {
            "rank_forward", "rank_adjoint", "rank_enriched", "rank_total_max"
        }
        if any(key in state_recovery for key in state_rank_keys):
            raise ValueError(
                "obsolete ROM state_recovery rank fields; use "
                "state_recovery.forward_stream.n_modes and the corresponding "
                "adjoint stream rank"
            )
        if "history_outer_iterations" in state_recovery:
            raise ValueError(
                "obsolete ROM setting state_recovery.history_outer_iterations; "
                "use optimization.solver.rom.basis.history.depth"
            )

        obsolete = {
            "formulation", "sensitivity_source", "rank_forward", "rank_adjoint",
            "rank_enriched", "rank_total_max",
        }
        present_obsolete = sorted(obsolete.intersection(rom_cfg))
        if present_obsolete:
            raise ValueError(
                "removed ROM fields " + ", ".join(present_obsolete) +
                "; use optimization.solver.rom.basis.forward, "
                "optimization.solver.rom.basis.adjoint, and the state-recovery "
                "stream n_modes fields"
            )
    basis_cfg = rom_cfg.get("basis", {})
    if not isinstance(basis_cfg, dict):
        raise ValueError("optimization.solver.rom.basis must be an object")
    basis_forward = rom_schema["basis_forward"]
    basis_adjoint = rom_schema["basis_adjoint"]
    formulation = rom_schema["formulation"]
    sensitivity_source = rom_schema["sensitivity_source"]
    requested_forward_rank = basis_cfg.get("forward_modes", 0)
    requested_adjoint_rank = basis_cfg.get("adjoint_modes", 0)
    for key, value in (("forward_modes", requested_forward_rank),
                       ("adjoint_modes", requested_adjoint_rank)):
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError(f"optimization.solver.rom.basis.{key} must be a nonnegative integer")
    if basis_forward == "enriched" and adjoint_stream is None:
        raise ValueError("basis.forward=enriched requires state_recovery.adjoint_stream")
    if basis_adjoint != "forward" and adjoint_stream is None:
        raise ValueError(f"basis.adjoint={basis_adjoint} requires state_recovery.adjoint_stream")
    forward_limit = forward_stream.n_modes
    if basis_forward == "enriched":
        forward_limit += adjoint_stream.n_modes
    adjoint_limit = forward_stream.n_modes
    if basis_adjoint == "adjoint":
        adjoint_limit = adjoint_stream.n_modes if adjoint_stream is not None else 0
    elif basis_adjoint == "enriched":
        adjoint_limit += adjoint_stream.n_modes if adjoint_stream is not None else 0
    if requested_forward_rank > forward_limit:
        raise ValueError("optimization.solver.rom.basis.forward_modes exceeds the recovered basis rank")
    if requested_adjoint_rank > adjoint_limit:
        raise ValueError("optimization.solver.rom.basis.adjoint_modes exceeds the recovered basis rank")

    history_cfg = basis_cfg.get("history", {})
    history_type = rom_schema["history_type"]
    forgetting_factor = rom_schema["history_forgetting_factor"]
    def history_rank(name, default):
        value = history_cfg.get(name, default)
        path = f"optimization.solver.rom.basis.history.{name}"
        if isinstance(value, bool) or not isinstance(value, int) or value < 1:
            raise ValueError(f"{path} must be a positive integer")
        if value > default:
            raise ValueError(
                f"{path} cannot exceed the recovered stream rank ({default})"
            )
        return value
    history_forward_rank = history_rank("forward_rank", forward_stream.n_modes)
    history_adjoint_rank = history_rank(
        "adjoint_rank",
        (adjoint_stream.n_modes if adjoint_stream is not None
         else forward_stream.n_modes),
    )
    projection_type = rom_schema["projection_type"]

    basis_transform = rom_schema["basis_transform"]
    basis_transform_tau = rom_schema["basis_transform_tau"]
    differentiate_basis = rom_schema["differentiate_basis"]
    sensitivity_source = rom_schema["sensitivity_source"]
    adjoint_pod_normalization_exponent = (
        adjoint_stream.normalization_exponent if adjoint_stream is not None else 0.0
    )
    if basis_transform != "none":
        if str(state_recovery.get("input_mode", "instantaneous")).lower() != "instantaneous":
            raise ValueError(
                "design-dependent basis transformations currently require "
                "state_recovery.input_mode=instantaneous"
            )

    cfg = PODConfig(
        batch_size=forward_stream.batch_size,
        keep_modes=forward_stream.n_modes,
        internal_pod_rank=forward_stream.internal_pod_rank,
        i_stream=i_stream,
        dtype=dtype,
        write_modes=forward_stream.write_modes,
        mode_output_dtype=mode_output_dtype,
        mode_output_format=mode_output_format,
        mode_output_file_name=mode_output_file_name,
        adjoint_mode_output_file_name=adjoint_mode_output_file_name,
        include_scalar=include_scalar,
        debug=as_bool(state_recovery.get("debug")),
        snapshot_dt=timestep * i_stream,
        input_mode=str(state_recovery.get("input_mode", "instantaneous")).lower(),
        window_duration=float(state_recovery.get("window_duration", 0.0)),
        statistics_start_time=float(state_recovery.get("statistics_start_time", 0.0)),
        keep_partial_window=as_bool(state_recovery.get("keep_partial_window")),
        closure_enabled=(
            str(state_recovery.get("closure", "off")).lower()
            not in ("off", "none", "false", "0")
            or as_bool(state_recovery.get("fit_eddy_viscosity"))
        ),
        closure_regularisation=float(
            state_recovery.get("strain_regularisation", 1.0e-12)
        ),
        closure_nut_max=(
            float(state_recovery["nut_max"])
            if state_recovery.get("nut_max") is not None else None
        ),
        closure_field_scale=float(state_recovery.get("closure_field_scale", 1.0)),
        scalar_closure=str(state_recovery.get("scalar_closure", "off")).lower(),
        gammat_regularisation=float(
            state_recovery.get("gammat_regularisation", state_recovery.get("strain_regularisation", 1.0e-12))
        ),
        gammat_max=(
            float(state_recovery["gammat_max"])
            if state_recovery.get("gammat_max") is not None else None
        ),
        gammat_field_scale=float(state_recovery.get("gammat_field_scale", 1.0)),
        turbulent_schmidt=float(state_recovery.get("turbulent_schmidt", 0.7)),
        stream_adjoint=adjoint_present,
        adjoint_i_stream=(adjoint_stream.i_stream if adjoint_stream is not None else i_stream),
        history_outer_iterations=rom_schema["history_depth"],
        history_type=history_type,
        forgetting_factor=forgetting_factor,
        history_forward_rank=history_forward_rank,
        history_adjoint_rank=history_adjoint_rank,
        basis_forward=basis_forward,
        basis_adjoint=basis_adjoint,
        basis_variables=basis_variables,
        pod_variables=pod_variables,
        scalar_metric_weight=rom_schema["scalar_metric_weight"],
        trajectory_diagnostics_enabled=rom_schema["trajectory_diagnostics_enabled"],
        admissibility_projection=str(projection_type),
        formulation=formulation,
        sensitivity_source=sensitivity_source,
        basis_transform=basis_transform,
        differentiate_basis=differentiate_basis,
        basis_transform_tau=basis_transform_tau,
        adjoint_pod_normalization_exponent=adjoint_pod_normalization_exponent,
        forward_stream=forward_stream,
        adjoint_stream_config=adjoint_stream,
    )
    if cfg.input_mode not in ("instantaneous", "windowed_statistics"):
        raise ValueError("input_mode must be instantaneous or windowed_statistics")
    if cfg.closure_enabled and cfg.input_mode != "windowed_statistics":
        raise ValueError("eddy-viscosity closure requires input_mode=windowed_statistics")
    if cfg.scalar_closure not in ("off", "flux_least_squares", "schmidt"):
        raise ValueError("scalar_closure must be off, flux_least_squares, or schmidt")
    if cfg.scalar_closure_enabled and not cfg.include_scalar:
        raise ValueError("scalar_closure requires an enabled scalar")
    if cfg.scalar_closure_enabled and cfg.input_mode != "windowed_statistics":
        raise ValueError("scalar_closure requires input_mode=windowed_statistics")
    if cfg.basis_transform != "none" and cfg.input_mode != "instantaneous":
        raise ValueError(
            "design-dependent basis transformations currently require instantaneous snapshots"
        )
    if cfg.scalar_closure == "schmidt" and not cfg.closure_enabled:
        raise ValueError("scalar_closure=schmidt requires fit_eddy_viscosity")
    if cfg.turbulent_schmidt <= 0.0:
        raise ValueError("turbulent_schmidt must be positive")
    if cfg.scalar_metric_weight <= 0.0:
        raise ValueError("scalar_metric_weight must be positive")
    if cfg.input_mode == "windowed_statistics" and cfg.window_duration <= 0.0:
        raise ValueError("window_duration must be positive for windowed_statistics")
    return case, cfg


class WindowStatistics:
    """Time-weighted, non-spatially-averaged velocity/scalar accumulator."""

    def __init__(self, duration: float, start_time: float, dtype: type, keep_partial: bool = False):
        self.duration = float(duration)
        self.next_start = float(start_time)
        self.dtype = dtype
        self.keep_partial_window = keep_partial
        self.sum_weight = 0.0
        self.samples = 0
        self.sum_u = None
        self.sum_raw = None
        self.sum_phi = None
        self.sum_flux = None
        self.previous_time = None
        self.pending_fields = None
        self.windows = []

    def _start(self, fields: list[np.ndarray]) -> None:
        shape = fields[0].shape
        self.sum_u = [np.zeros(shape, dtype=self.dtype) for _ in range(3)]
        self.sum_raw = [np.zeros(shape, dtype=self.dtype) for _ in range(6)]
        if len(fields) >= 4:
            self.sum_phi = np.zeros(shape, dtype=self.dtype)
            self.sum_flux = [np.zeros(shape, dtype=self.dtype) for _ in range(3)]
        self.sum_weight = 0.0
        self.samples = 0

    def _add(self, fields: list[np.ndarray], weight: float) -> None:
        if self.sum_u is None:
            self._start(fields)
        u, v, w = fields[:3]
        self.sum_u[0] += weight * u
        self.sum_u[1] += weight * v
        self.sum_u[2] += weight * w
        self.sum_raw[0] += weight * u * u
        self.sum_raw[1] += weight * v * v
        self.sum_raw[2] += weight * w * w
        self.sum_raw[3] += weight * u * v
        self.sum_raw[4] += weight * u * w
        self.sum_raw[5] += weight * v * w
        if self.sum_phi is not None:
            phi = fields[3]
            self.sum_phi += weight * phi
            self.sum_flux[0] += weight * u * phi
            self.sum_flux[1] += weight * v * phi
            self.sum_flux[2] += weight * w * phi
        self.sum_weight += weight
        self.samples += 1

    def _finish(self, end_time: float, partial: bool = False) -> None:
        if self.sum_u is None or self.samples < 2:
            return
        mean = np.asarray(self.sum_u) / self.sum_weight
        raw = np.asarray(self.sum_raw) / self.sum_weight
        reynolds = reynolds_stress(raw, mean)
        item = {
            "start": self.next_start,
            "end": float(end_time),
            "center": 0.5 * (self.next_start + float(end_time)),
            "samples": self.samples,
            "weight": self.sum_weight,
            "mean": [np.asarray(x, dtype=self.dtype) for x in mean],
            "raw": [np.asarray(x, dtype=self.dtype) for x in raw],
            "reynolds": reynolds,
            "partial": partial,
        }
        if self.sum_phi is not None:
            scalar_mean = self.sum_phi / self.sum_weight
            scalar_flux_raw = np.asarray(self.sum_flux) / self.sum_weight
            item["scalar_mean"] = np.asarray(scalar_mean, dtype=self.dtype)
            item["scalar_raw_flux"] = [np.asarray(x, dtype=self.dtype) for x in scalar_flux_raw]
            item["scalar_flux"] = np.asarray(scalar_flux_raw) - mean * scalar_mean
        self.windows.append(item)
        self.sum_u = None
        self.sum_raw = None
        self.sum_phi = None
        self.sum_flux = None
        self.sum_weight = 0.0
        self.samples = 0

    def add(self, fields: list[np.ndarray], time_value: float) -> None:
        t = float(time_value)
        if t < self.next_start:
            self.previous_time = t
            return
        if self.previous_time is None:
            self.pending_fields = fields
            self.previous_time = t
            return
        weight = max(t - self.previous_time, 0.0)
        if self.pending_fields is not None and weight > 0.0:
            self._add(self.pending_fields, weight)
        self.previous_time = t
        self.pending_fields = fields
        while t >= self.next_start + self.duration:
            end = self.next_start + self.duration
            self._finish(end)
            self.next_start = end
            # The sample exactly at the boundary is the first sample of the
            # next interval; its following interval is assigned on the next
            # call.  This keeps window weights equal to elapsed time.

    def finish(self) -> list[dict]:
        if self.samples and self.keep_partial_window:
            self._finish(self.next_start + self.duration, partial=True)
        return self.windows


def recv_field(ds: DataStreamer, dtype: type) -> np.ndarray:
    field = get_fld_from_ndarray(ds.recieve(), ds.lx, ds.ly, ds.lz, ds.nelv)
    return field.astype(dtype)


def recv_fields(
    ds: DataStreamer, n_fields: int, dtype: type
) -> list[np.ndarray]:
    return [recv_field(ds, dtype) for _ in range(n_fields)]


def make_pod(
    comm: MPI.Comm,
    bm: np.ndarray,
    cfg: PODConfig,
) -> tuple[POD, IoHelp]:
    internal_rank = cfg.internal_pod_rank if cfg.internal_pod_rank is not None else cfg.keep_modes
    if comm.Get_rank() == 0:
        print(f"POD working rank: {internal_rank}; retained rank: {cfg.keep_modes}", flush=True)
    pod = POD(
        comm,
        number_of_modes_to_update=internal_rank,
        global_updates=True,
        auto_expand=False,
        bckend="numpy",
    )
    ioh = IoHelp(
        comm,
        number_of_fields=cfg.n_fields,
        batch_size=cfg.batch_size,
        field_size=bm.size,
        field_data_type=cfg.dtype,
        mass_matrix_data_type=cfg.dtype,
    )
    mass_fields = [np.copy(np.sqrt(weight * bm))
                   for weight in cfg.field_metric_weights]
    ioh.copy_fieldlist_to_xi(mass_fields)
    ioh.bm1sqrt[:, :] = np.copy(ioh.xi[:, :])
    return pod, ioh


def make_admissibility_projector(mesh: Mesh, bm: np.ndarray, cfg: PODConfig):
    """Return the physical admissibility handoff for the common basis.

    The streamed snapshots are the Neko physical velocity fields with the
    shared ROM spatial lift already subtracted in the Fortran state-recovery
    path.  They are not altered in Python: boundary and discrete
    incompressibility admissibility are checked using Neko's native constraints
    after basis transfer.
    """

    if cfg.admissibility_projection not in (
        "velocity_inlet_xmin", "direct_pod", "pressure", "none"
    ):
        raise RuntimeError(
            "unsupported ROM admissibility_projection; expected "
            "velocity_inlet_xmin, direct_pod, pressure or none"
        )

    def project(vector: np.ndarray) -> np.ndarray:
        values = np.asarray(vector, dtype=np.float64)
        if values.ndim != 1 or values.size == 0:
            raise RuntimeError("ROM projector received an invalid local vector")
        return values.copy()

    return project


def flush_buffer(comm: MPI.Comm, pod: POD, ioh: IoHelp) -> None:
    if ioh.buffer_index > 0 and not ioh.update_from_buffer:
        log(comm, f"POD.update(buff) buffer_index={ioh.buffer_index}")
        pod.update(comm, buff=ioh.buff[:, :ioh.buffer_index])
        ioh.buffer_index = 0


def add_snapshot(
    comm: MPI.Comm,
    pod: POD,
    ioh: IoHelp,
    bm: np.ndarray,
    fields: list[np.ndarray],
    tcur: Optional[float],
    times: list[float],
    energy: EnergyState,
) -> None:
    if tcur is not None:
        times.append(float(tcur))

    energy.add(comm, fields, bm)
    ioh.copy_fieldlist_to_xi(fields)
    ioh.load_buffer(scale_snapshot=True)

    if ioh.update_from_buffer:
        log(comm, f"POD.update(buff) buffer_index={ioh.buffer_index}")
        pod.update(comm, buff=ioh.buff[:, :ioh.buffer_index])
        ioh.buffer_index = 0
        ioh.update_from_buffer = False


def available_modes(pod: POD, keep_modes: int) -> int:
    local_modes = getattr(pod, "u_1t", None)
    if local_modes is None:
        return 0
    return min(keep_modes, local_modes.shape[1])


def build_time_coefficients(
    comm: MPI.Comm,
    pod: POD,
    cfg: PODConfig,
    times: list[float],
) -> tuple[np.ndarray, str, int]:
    n_avail = available_modes(pod, cfg.keep_modes)
    if n_avail > 0:
        coeffs = (
            pod.d_1t[:n_avail, None] * pod.vt_1t[:n_avail, :]
        ).T
    else:
        coeffs = np.zeros((0, 0), dtype=np.float64)

    n_snaps = coeffs.shape[0]
    if len(times) == n_snaps:
        time_vec = np.asarray(times, dtype=np.float64)
    else:
        raise ValueError(
            "POD record-time count "
            f"({len(times)}) does not match coefficient snapshot count "
            f"({n_snaps}); refusing to invent reconstruction times"
        )
    if not np.all(np.isfinite(time_vec)):
        raise ValueError("POD record times must all be finite")
    if time_vec.size > 1 and np.any(np.diff(time_vec) <= 0.0):
        raise ValueError("POD record times must be strictly increasing")

    if coeffs.shape[1] < cfg.keep_modes:
        coeffs = np.hstack(
            [
                coeffs,
                np.zeros(
                    (n_snaps, cfg.keep_modes - coeffs.shape[1]),
                    dtype=coeffs.dtype,
                ),
            ]
        )

    header = "t," + ",".join(f"a{i + 1}" for i in range(cfg.keep_modes))
    return np.column_stack([time_vec, coeffs]), header, n_avail


def write_time_coefficients(
    comm: MPI.Comm,
    data: np.ndarray,
    header: str,
    rotate_existing: bool = False,
    file_name: str = "pod_time_coeffs.csv",
    latest_alias: str | None = None,
) -> None:
    if comm.Get_rank() != 0:
        return

    if rotate_existing:
        rotated = rotate_existing_file(file_name)
        if rotated:
            log(comm, f"archived {file_name} -> {rotated}")

    np.savetxt(
        file_name,
        data,
        delimiter=",",
        header=header,
        comments="",
    )
    if latest_alias is not None:
        target = os.path.abspath(file_name)
        alias = os.path.abspath(latest_alias)
        if os.path.lexists(alias):
            os.unlink(alias)
        os.symlink(os.path.relpath(target, os.path.dirname(alias)), alias)


def singular_value_header(keep_modes: int) -> str:
    return "iteration,total_energy," + ",".join(
        f"sigma{i + 1}" for i in range(keep_modes)
    )


def singular_value_row(
    pod: POD,
    keep_modes: int,
    iteration: int,
) -> np.ndarray:
    singular_values = np.asarray(
        getattr(pod, "d_1t", np.zeros((0,), dtype=np.float64)),
        dtype=np.float64,
    ).reshape(-1)

    if singular_values.size < keep_modes:
        singular_values = np.pad(
            singular_values,
            (0, keep_modes - singular_values.size),
            mode="constant",
        )
    else:
        singular_values = singular_values[:keep_modes]

    total_energy = float(np.sum(singular_values * singular_values))
    return np.concatenate(
        [
            np.array([float(iteration), total_energy], dtype=np.float64),
            singular_values,
        ]
    )


def write_singular_values(
    comm: MPI.Comm,
    pod: POD,
    keep_modes: int,
    iteration: int,
    rotate_existing: bool = False,
    file_name: str = "pod_singular_values.csv",
    latest_alias: str | None = None,
) -> None:
    if comm.Get_rank() != 0:
        return

    path = file_name
    write_header = not os.path.exists(path)
    if rotate_existing:
        rotated = rotate_existing_file(path)
        if rotated:
            log(comm, f"archived {path} -> {rotated}")
        write_header = True

    mode = "w" if rotate_existing or write_header else "a"
    row = singular_value_row(pod, keep_modes, iteration)
    fmt = ["%d", "%.18e"] + ["%.18e"] * keep_modes

    with open(path, mode, encoding="utf-8") as handle:
        if rotate_existing or write_header:
            handle.write(singular_value_header(keep_modes) + "\n")
        np.savetxt(
            handle,
            row.reshape(1, -1),
            delimiter=",",
            fmt=fmt,
        )
    if latest_alias is not None:
        target = os.path.abspath(file_name)
        alias = os.path.abspath(latest_alias)
        if os.path.lexists(alias):
            os.unlink(alias)
        os.symlink(os.path.relpath(target, os.path.dirname(alias)), alias)


def report_energy_capture(
    pod: POD,
    energy: EnergyState,
    keep_modes: int,
) -> None:
    if energy.total <= 0.0 or energy.count == 0:
        print("POD energy capture: no snapshot energy available.", flush=True)
        return

    singular_values = getattr(pod, "d_1t", None)
    if singular_values is None or singular_values.size == 0:
        print("POD energy capture: no singular values available.", flush=True)
        return

    energies = np.asarray(singular_values, dtype=np.float64) ** 2
    fractions = 100.0 * energies / energy.total
    n_report = min(keep_modes, fractions.size)

    print("POD energy capture (% of snapshot energy):", flush=True)
    for idx in range(n_report):
        print(f"  mode {idx + 1}: {fractions[idx]:.6f}%", flush=True)
    print(
        f"  sum first {n_report}: "
        f"{np.sum(fractions[:n_report]):.6f}%",
        flush=True,
    )


def stream_mode_fields(
    ds: DataStreamer,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
) -> None:
    for idx in range(cfg.keep_modes):
        for field in mode_fields_1d(
            ioh, pod, cfg, zero_field, n_avail, idx
        ):
            ds.stream(field.astype(cfg.dtype, copy=False))


def mode_fields_1d(
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    idx: int,
) -> list[np.ndarray]:
    if idx < n_avail:
        return ioh.split_narray_to_1dfields(pod.u_1t[:, idx])
    return [zero_field for _ in range(cfg.n_fields)]


def mode_output_base(cfg: PODConfig) -> tuple[str, str]:
    file_name = os.path.normpath(cfg.mode_output_file_name)
    out_dir = os.path.dirname(file_name)
    out_stem = os.path.splitext(os.path.basename(file_name))[0]
    return out_dir, out_stem


def fld_mode_output_paths(cfg: PODConfig) -> tuple[str, str, str]:
    out_dir, out_stem = mode_output_base(cfg)
    sample_base = os.path.join(out_dir, f"{out_stem}0")
    meta_path = os.path.join(out_dir, f"{out_stem}0.nek5000")
    return out_dir, sample_base, meta_path


def ensure_mode_output_dir(comm: MPI.Comm, out_dir: str) -> None:
    if comm.Get_rank() == 0 and out_dir:
        os.makedirs(out_dir, exist_ok=True)
    comm.Barrier()


def fld_mode_field_names(n_total: int, closure_enabled: bool = False,
                         include_scalar: bool = False,
                         scalar_closure_enabled: bool = False) -> list[str]:
    if n_total < 1 or n_total > 99:
        raise ValueError(
            f"Unsupported number of POD output fields: {n_total}"
        )

    if n_total == 1:
        return ["p"]
    if n_total == 2:
        return ["p", "t"]
    if n_total == 3:
        return ["u", "v", "w"]
    n_per_mode = 3 + int(include_scalar) + int(closure_enabled) + int(scalar_closure_enabled)
    if n_total > n_per_mode and n_total % n_per_mode == 0:
        n_modes = n_total // n_per_mode
        names = []
        for mode_idx in range(n_modes):
            suffix = f"_mode{mode_idx + 1:04d}"
            names.extend([f"u{suffix}", f"v{suffix}", f"w{suffix}"])
            if include_scalar:
                names.append(f"t{suffix}")
            if closure_enabled:
                names.append(f"nut{suffix}")
            if scalar_closure_enabled:
                names.append(f"gammat{suffix}")
        return names
    if n_total == 4:
        return ["p", "u", "v", "w"]

    names = ["p", "u", "v", "w", "t"]
    names.extend(f"s{i}" for i in range(n_total - 5))
    return names


def build_mode_output_data(
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    field_names: list[str],
) -> dict[str, np.ndarray]:
    flat_fields = []
    for mode_idx in range(cfg.keep_modes):
        flat_fields.extend(
            mode_fields_1d(ioh, pod, cfg, zero_field, n_avail, mode_idx)
        )

    return {
        name: np.asarray(field, dtype=cfg.mode_output_dtype)
        for name, field in zip(field_names, flat_fields)
    }


def write_nek_index_file(
    comm: MPI.Comm,
    sample_base: str,
    meta_path: str,
    n_steps: int,
) -> None:
    if comm.Get_rank() != 0:
        return

    series_name = os.path.basename(sample_base[:-1])
    with open(meta_path, "w", encoding="utf-8") as handle:
        handle.write(
            f"filetemplate:         {series_name}%01d.f%05d\n"
        )
        handle.write(f"firsttimestep: {0:5d}\n")
        handle.write(f"numtimesteps: {n_steps:5d}\n")


def vtk_mode_field_names(cfg: PODConfig) -> list[str]:
    names = []
    for mode_idx in range(cfg.keep_modes):
        names.extend(
            [
                f"u_mode_{mode_idx + 1}",
                f"v_mode_{mode_idx + 1}",
                f"w_mode_{mode_idx + 1}",
            ]
        )
        if cfg.include_scalar:
            names.append(f"s_mode_{mode_idx + 1}")
        if cfg.closure_enabled:
            names.append(f"nut_mode_{mode_idx + 1}")
        if cfg.scalar_closure_enabled:
            names.append(f"gammat_mode_{mode_idx + 1}")
    return names


def vtk_mode_output_path(
    cfg: PODConfig,
    output_index: int,
) -> tuple[str, str, str]:
    out_dir, out_stem = mode_output_base(cfg)
    vtk_path = os.path.join(out_dir, f"{out_stem}_{output_index:05d}.vtkhdf")
    mesh_link = f"{out_stem}_{0:05d}.vtkhdf"
    return out_dir, vtk_path, mesh_link


def build_vtk_mode_output_data(
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
) -> dict[str, np.ndarray]:
    return build_mode_output_data(
        ioh,
        pod,
        cfg,
        zero_field,
        n_avail,
        vtk_mode_field_names(cfg),
    )


def write_modes_to_vtkhdf(
    comm: MPI.Comm,
    mesh: Mesh,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    output_index: int,
) -> int:
    out_dir, vtk_path, mesh_link = vtk_mode_output_path(
        cfg, output_index
    )
    ensure_mode_output_dir(comm, out_dir)
    mode_data = build_vtk_mode_output_data(
        ioh,
        pod,
        cfg,
        zero_field,
        n_avail,
    )

    vtk_file = VTKHDFFile(
        comm,
        vtk_path,
        "w",
        parallel=comm.Get_size() > 1,
    )

    if output_index == 0:
        vtk_file.write_mesh_data(mesh.x, mesh.y, mesh.z)
    else:
        vtk_file.link_to_existing_mesh(mesh_link)

    for name, field in mode_data.items():
        vtk_file.write_point_data(
            name,
            field.astype(cfg.mode_output_dtype),
        )

    vtk_file.close()
    return output_index + 1


def write_modes_to_disk(
    comm: MPI.Comm,
    mesh: Mesh,
    ioh: IoHelp,
    pod: POD,
    cfg: PODConfig,
    zero_field: np.ndarray,
    n_avail: int,
    output_index: int,
) -> int:
    if not cfg.write_modes:
        return output_index

    fmt = cfg.mode_output_format
    if fmt in ("fld", "nek5000"):
        out_dir, sample_base, meta_path = fld_mode_output_paths(cfg)
        ensure_mode_output_dir(comm, out_dir)

        mode_data = build_mode_output_data(
            ioh,
            pod,
            cfg,
            zero_field,
            n_avail,
            fld_mode_field_names(
                cfg.keep_modes * cfg.n_fields,
                closure_enabled=cfg.closure_enabled,
                include_scalar=cfg.include_scalar,
                scalar_closure_enabled=cfg.scalar_closure_enabled,
            ),
        )

        write_data(
            comm,
            fname=f"{sample_base}.f{output_index:05d}",
            data_dict=mode_data,
            parallel_io=False,
            dtype=cfg.mode_output_dtype,
            msh=[mesh.x, mesh.y, mesh.z],
            write_mesh=output_index == 0,
        )
        comm.Barrier()
        write_nek_index_file(
            comm,
            sample_base,
            meta_path,
            output_index + 1,
        )
        comm.Barrier()
        return output_index + 1

    if fmt == "vtkhdf":
        return write_modes_to_vtkhdf(
            comm,
            mesh,
            ioh,
            pod,
            cfg,
            zero_field,
            n_avail,
            output_index,
        )

    raise ValueError(f"Unsupported output_format '{fmt}'")


def _projection_cli() -> None:
    """Run rank-independent POD projections from saved files only."""

    parser = argparse.ArgumentParser(
        description=(
            "Write compact POD-to-ROM trajectory projections and error "
            "decompositions from saved rank-local POD modes and active basis "
            "shards. Use the same Python MPI rank count as the saved POD shards."
        )
    )
    parser.add_argument(
        "outer_dirs", nargs="+",
        help="one or more rom_output/outer_NNN directories",
    )
    args = parser.parse_args()
    comm = MPI.COMM_WORLD
    for outer_dir in args.outer_dirs:
        if comm.Get_rank() == 0:
            preflight = offline_projection_preflight(os.path.abspath(outer_dir))
            if (preflight["status"] == "available"
                    and int(preflight["python_mpi_ranks"]) != comm.Get_size()):
                preflight = {
                    "status": "unavailable",
                    "reason": (
                        f"this run has {comm.Get_size()} Python ranks; saved factor "
                        f"shards require {preflight['python_mpi_ranks']}"
                    ),
                }
        else:
            preflight = None
        preflight = comm.bcast(preflight, root=0)
        if preflight["status"] != "available":
            if comm.Get_rank() == 0:
                print(json.dumps({"outer_dir": outer_dir, **preflight}, indent=2), flush=True)
            continue
        result = export_rom_trajectory_diagnostics(
            os.path.abspath(outer_dir), comm
        )
        if comm.Get_rank() == 0:
            print(json.dumps({"outer_dir": outer_dir, **result}, indent=2), flush=True)


if __name__ == "__main__":
    _projection_cli()
