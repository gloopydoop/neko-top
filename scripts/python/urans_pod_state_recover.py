#!/usr/bin/env python3

import os
import sys
import time
import json

import numpy as np
from mpi4py import MPI

from pysemtools.datatypes.coef import Coef
from pysemtools.datatypes.msh_connectivity import MeshConnectivity
from pysemtools.datatypes.msh import Mesh
from pysemtools.datatypes.utils import get_gradient
from pysemtools.io.adios2.stream import DataStreamer
from pysemtools.io.utils import get_fld_from_ndarray
from pysemtools.rom.io_help import IoHelp
from pysemtools.rom.pod import POD

from neko_communicator import CtrlClient
from neko_communicator import MODE_ADJOINT
from neko_communicator import MODE_FORWARD
from neko_communicator import MODE_STOP
from neko_communicator import PHASE_FWD_INITIAL
from neko_communicator import PHASE_ADJ_DONE
from neko_communicator import PHASE_ADJ_SNAPSHOT
from neko_communicator import PHASE_ADJ_RUNNING
from neko_communicator import PHASE_FWD_DONE
from neko_communicator import PHASE_FWD_RUNNING
from neko_communicator import get_peer_root
from neko_communicator import make_local_comm
from urans_pod_state_recover_tools import EnergyState
from urans_pod_state_recover_tools import PODConfig
from urans_pod_state_recover_tools import add_snapshot
from urans_pod_state_recover_tools import as_bool
from urans_pod_state_recover_tools import available_modes
from urans_pod_state_recover_tools import build_time_coefficients
from urans_pod_state_recover_tools import flush_buffer
from urans_pod_state_recover_tools import load_pod_config
from urans_pod_state_recover_tools import make_pod
from urans_pod_state_recover_tools import recv_field
from urans_pod_state_recover_tools import recv_fields
from urans_pod_state_recover_tools import report_energy_capture
from urans_pod_state_recover_tools import set_debug
from urans_pod_state_recover_tools import stream_mode_fields
from window_statistics import (
    build_window_metadata,
    unpack_window_statistics,
    piecewise_linear_residual_covariance,
)
from urans_pod_state_recover_tools import write_modes_to_disk
from urans_pod_state_recover_tools import write_singular_values
from urans_pod_state_recover_tools import write_time_coefficients
from pod_state_recover_tools import spatial_layout_fingerprint
from urans_window_rolling import PiecewiseWindowRoller
from statistical_closure import (
    coefficient_only_diagnostics,
    fit_boussinesq_nut,
    fit_scalar_gammat,
    reduce_fit_diagnostics,
)


def init_runtime(
    comm: MPI.Comm,
    cfg: PODConfig,
) -> tuple[
    DataStreamer,
    Mesh,
    Coef,
    np.ndarray,
    POD,
    IoHelp,
    list[np.ndarray],
    list[np.ndarray],
    int,
]:
    ds = DataStreamer(comm)

    x_wire = ds.recieve()
    transport_bytes = int(np.asarray(x_wire).dtype.itemsize)
    x = get_fld_from_ndarray(x_wire, ds.lx, ds.ly, ds.lz, ds.nelv).astype(cfg.dtype)
    y = recv_field(ds, cfg.dtype)
    z = recv_field(ds, cfg.dtype)

    initial_fields = recv_fields(ds, cfg.n_input_fields, cfg.dtype)
    lift_fields = (
        recv_fields(ds, cfg.n_input_fields, cfg.dtype)
        if cfg.rom_mean_enabled else []
    )

    mesh = Mesh(comm, x=x, y=y, z=z, create_connectivity=False)
    coef = Coef(mesh, comm)
    # Closure ratios need the raw least-squares numerator and denominator
    # assembled over shared GLL nodes, including rank interfaces.  Reuse
    # pySEMTools' existing mesh connectivity/G-S implementation.
    need_closure_fit = cfg.closure_enabled or cfg.scalar_closure_enabled
    coef.urans_mesh_connectivity = (
        MeshConnectivity(comm, msh=mesh) if need_closure_fit else None
    )
    pod, ioh = make_pod(comm, coef.B, cfg)
    return ds, mesh, coef, pod, ioh, initial_fields, lift_fields, transport_bytes


def load_runtime_config(case_path: str):
    if not os.path.isfile(case_path):
        raise FileNotFoundError(f"Case file not found: {case_path}")
    case_cfg, cfg = load_pod_config(case_path)
    time_cfg = case_cfg.get("case", {}).get("time", {})
    dt = float(time_cfg.get("timestep", 0.0))
    time_origin = float(time_cfg.get("start_time", 0.0))
    time_end = float(time_cfg.get("end_time", 0.0))
    sample_count_per_window = total_steps = total_windows = 0
    if (cfg.rom_mean_enabled or cfg.direct_closure_enabled or
            cfg.averaging_method == "piecewise_linear"):
        if dt <= 0.0 or time_end <= time_origin:
            raise ValueError("URANS windowed state recovery requires a positive fixed case time grid")
        sample_count_per_window = int(round(cfg.window_duration / dt))
        total_steps = int(round((time_end - time_origin) / dt))
        total_windows = int(round((time_end - time_origin) / cfg.window_duration))
        grid_tol = 100.0 * np.finfo(np.float64).eps * max(
            1.0, abs(time_end), abs(time_origin), cfg.window_duration
        )
        if sample_count_per_window < 1 or abs(
            sample_count_per_window * dt - cfg.window_duration
        ) > grid_tol:
            raise ValueError("URANS ROM window duration must be an integer number of fixed steps")
        if total_steps < 1 or abs(total_steps * dt - (time_end - time_origin)) > grid_tol:
            raise ValueError("URANS ROM requires a fixed-step exact physical horizon")
        if total_windows < 1 or abs(
            total_windows * cfg.window_duration - (time_end - time_origin)
        ) > grid_tol:
            raise ValueError("URANS ROM horizon must contain complete statistics windows")
        adjoint_fluid = case_cfg.get("case", {}).get("adjoint_fluid", {})
        adjoint_scalar = case_cfg.get("case", {}).get("adjoint_scalar", {})
        if (isinstance(adjoint_fluid, dict) and adjoint_fluid.get("nut_field") and
                not cfg.closure_enabled):
            raise ValueError("FOM nut_field requires state_recovery.fit_eddy_viscosity")
        if (isinstance(adjoint_scalar, dict) and
                as_bool(adjoint_scalar.get("variable_material_properties"), False) and
                cfg.include_scalar and not cfg.scalar_closure_enabled):
            raise ValueError("FOM scalar variable properties require scalar_closure")
        if cfg.rom_closure_enabled and not cfg.closure_enabled:
            raise ValueError("URANS ROM mode=eddy requires fit_eddy_viscosity")
        if not np.isfinite(cfg.closure_regularisation) or cfg.closure_regularisation <= 0.0:
            raise ValueError("strain_regularisation must be finite and positive")
        if cfg.closure_nut_max is not None and (
            not np.isfinite(cfg.closure_nut_max) or cfg.closure_nut_max < 0.0
        ):
            raise ValueError("nut_max must be finite and non-negative")
        if cfg.include_scalar:
            if cfg.scalar_closure not in ("off", "flux_least_squares"):
                raise ValueError(
                    "URANS ROM scalar closure supports only off or flux_least_squares"
                )
            if cfg.scalar_closure_enabled and (
                not np.isfinite(cfg.gammat_regularisation) or
                cfg.gammat_regularisation <= 0.0
            ):
                raise ValueError("gammat_regularisation must be finite and positive")
            if cfg.gammat_max is not None and (
                not np.isfinite(cfg.gammat_max) or cfg.gammat_max < 0.0
            ):
                raise ValueError("gammat_max must be finite and non-negative")
    return (case_cfg, cfg, dt, time_origin, time_end,
            sample_count_per_window, total_steps, total_windows)


def validate_rom_window_event(
    *, step: int, centre_relative: float, previous_step: int,
    sample_count: int, dt: float, time_origin: float, duration: float,
    outer_design_id: int,
) -> dict:
    if step <= 0 or step != previous_step + sample_count or step % sample_count:
        raise ValueError(
            "URANS ROM windows must arrive at sequential positive multiples "
            "of the fixed window sample count"
        )
    start = time_origin + previous_step * dt
    end = time_origin + step * dt
    centre = start + 0.5 * (end - start)
    scale = max(1.0, abs(start), abs(end), abs(duration))
    tol = 1.0e-6 * dt
    if abs((time_origin + centre_relative + 0.5 * duration) - end) > tol:
        raise ValueError(
            f"Window time mismatch: step={step}, "
            f"reported_end={time_origin + centre_relative + 0.5 * duration:.16e}, "
            f"expected_end={end:.16e}, tolerance={tol:.3e}"
        )
    sample_times = time_origin + dt * np.arange(
        previous_step + 1, step + 1, dtype=np.float64
    )
    metadata = build_window_metadata(
        window_index=previous_step // sample_count,
        sample_times=sample_times,
        window_start=start,
        window_end=end,
        time_origin=time_origin,
        window_duration=duration,
        outer_design_id=outer_design_id,
    )
    metadata["sample_time_provenance"] = (
        "inferred_from_verified_fixed_step_save_callback"
    )
    metadata["reported_relative_center_time"] = float(centre_relative)
    return metadata


def _full_covariance(
    reynolds: np.ndarray,
    scalar_flux: np.ndarray | None,
    scalar_variance: np.ndarray | None,
) -> np.ndarray:
    """Pack streamed central moments into a symmetric component matrix."""
    n_fields = 4 if scalar_flux is not None else 3
    shape = reynolds.shape[2:]
    covariance = np.zeros((n_fields, n_fields) + shape, dtype=reynolds.dtype)
    covariance[:3, :3] = reynolds
    if n_fields == 4:
        covariance[:3, 3] = scalar_flux
        covariance[3, :3] = scalar_flux
        covariance[3, 3] = scalar_variance
    return covariance


def _alpha_moments(sample_count: int) -> tuple[float, float]:
    """Moments for the production right-endpoint temporal quadrature."""
    if sample_count < 1:
        raise ValueError("a statistics window must contain at least one sample")
    alpha = np.arange(1, sample_count + 1, dtype=np.float64) / sample_count
    mean_alpha = float(np.mean(alpha))
    variance_alpha = float(np.mean((alpha - mean_alpha) ** 2))
    return mean_alpha, variance_alpha


def _weighted_moments(
    comm: MPI.Comm, field: np.ndarray, bm: np.ndarray
) -> tuple[float, float]:
    local_volume = float(np.sum(bm, dtype=np.float64))
    global_volume = comm.allreduce(local_volume, op=MPI.SUM)
    local_value = float(np.sum(field * bm, dtype=np.float64))
    global_value = comm.allreduce(local_value, op=MPI.SUM)
    mean_value = global_value / max(global_volume, np.finfo(float).tiny)
    local_max = float(np.max(np.asarray(field)))
    global_max = comm.allreduce(local_max, op=MPI.MAX)
    return mean_value, global_max


def _fit_window_closures(
    comm: MPI.Comm,
    mesh: Mesh,
    coef: Coef,
    cfg: PODConfig,
    covariance: np.ndarray,
    velocity_mean: list[np.ndarray],
    scalar_mean: np.ndarray | None,
) -> tuple[np.ndarray | None, np.ndarray | None, dict | None, dict | None]:
    """Apply the existing spatial least-squares closures to one mean/covariance."""
    nut = None
    nut_diag = None
    scalar_flux = covariance[:3, 3] if covariance.shape[0] == 4 else None
    gammat = None
    gammat_diag = None
    if cfg.closure_enabled:
        gradients = get_gradient(mesh, coef, velocity_mean)
        gradients = np.moveaxis(gradients, (-2, -1), (0, 1))
        nut, nut_diag = fit_boussinesq_nut(
            covariance[:3, :3],
            gradients + np.swapaxes(gradients, 0, 1),
            regularisation=cfg.closure_regularisation,
            maximum=cfg.closure_nut_max,
            clip_negative=True,
            weights=coef.B,
            assemble_shared=(
                lambda values: coef.urans_mesh_connectivity.dssum(
                    values, mesh, average=None
                )
            ),
            strain_convention="deviatoric",
        )
        nut_diag = reduce_fit_diagnostics(comm, nut_diag)
    if cfg.scalar_closure_enabled:
        if scalar_mean is None:
            raise RuntimeError("scalar closure requires a scalar mean")
        scalar_gradient = get_gradient(mesh, coef, [scalar_mean])
        scalar_gradient = np.moveaxis(scalar_gradient, (-2, -1), (0, 1))[0]
        if cfg.scalar_closure == "flux_least_squares":
            gammat, gammat_diag = fit_scalar_gammat(
                scalar_flux,
                scalar_gradient,
                regularisation=cfg.gammat_regularisation,
                maximum=cfg.gammat_max,
                clip_negative=True,
                weights=coef.B,
                assemble_shared=(
                    lambda values: coef.urans_mesh_connectivity.dssum(
                        values, mesh, average=None
                    )
                ),
            )
            gammat_diag = reduce_fit_diagnostics(comm, gammat_diag)
        else:
            if nut is None:
                raise RuntimeError(
                    "scalar_closure=schmidt requires fit_eddy_viscosity"
                )
            gammat = nut / cfg.turbulent_schmidt
            gammat_diag = coefficient_only_diagnostics(
                gammat, weights=coef.B, maximum_key="local_max_gammat"
            )
            gammat_diag = reduce_fit_diagnostics(comm, gammat_diag)
    return nut, gammat, nut_diag, gammat_diag


def stream_rom_reference(
    comm: MPI.Comm, world: MPI.Comm, rank: int, ds: DataStreamer,
    ctrl: CtrlClient | None, mesh: Mesh, ioh: IoHelp, pod: POD,
    cfg: PODConfig, n_avail: int,
    adjoint_pod: POD | None = None, adjoint_n_avail: int = 0,
) -> None:
    """Send the forward mean basis and, for Petrov ROMs, adjoint basis."""
    field_size = int(np.asarray(mesh.x).size)
    n_fields = cfg.n_input_fields
    modes = np.asarray(getattr(pod, "u_1t", np.empty((0, 0))))
    local_error = int(modes.ndim != 2 or modes.shape[0] != n_fields * field_size)
    if comm.allreduce(local_error, op=MPI.MAX):
        message = "URANS ROM local basis preflight failed before stream handoff"
        if rank == 0:
            print(message, file=sys.stderr, flush=True)
        world.Abort(2)
        raise RuntimeError(message)

    basis_blocks = [("forward mean", pod, n_avail)]
    if cfg.rom_adjoint_basis != "forward":
        if adjoint_pod is None or adjoint_n_avail < 1:
            raise RuntimeError(
                "Petrov URANS ROM requires a non-empty independent adjoint POD"
            )
        basis_blocks.append(("adjoint", adjoint_pod, adjoint_n_avail))

    for label, basis_pod, n_modes in basis_blocks:
        modes = np.asarray(getattr(basis_pod, "u_1t", np.empty((0, 0))))
        local_error = int(
            modes.ndim != 2 or modes.shape[0] != n_fields * field_size
            or n_modes < 1 or modes.shape[1] < n_modes
        )
        if comm.allreduce(local_error, op=MPI.MAX):
            message = f"URANS ROM {label} basis preflight failed before stream handoff"
            if rank == 0:
                print(message, file=sys.stderr, flush=True)
            world.Abort(2)
            raise RuntimeError(message)

        if cfg.debug and rank == 0:
            print(f"URANS ROM: sending ADJ_DONE {label} basis n_modes={n_modes}",
                  flush=True)
        comm.Barrier()
        if rank == 0:
            assert ctrl is not None
            ctrl.send_basis_header(n_modes, n_fields)
        comm.Barrier()
        for mode_index in range(n_modes):
            for field_index in range(n_fields):
                first = field_index * field_size
                last = (field_index + 1) * field_size
                ds.stream(np.ascontiguousarray(
                    modes[first:last, mode_index], dtype=cfg.dtype
                ))
        comm.Barrier()


def write_rom_basis_shards(
    comm: MPI.Comm, pod: POD, cfg: PODConfig, n_modes: int,
    family: str, outer_design_id: int, field_size: int,
) -> None:
    """Persist the unprocessed family basis for verified offline projections."""
    rank = comm.Get_rank()
    modes = np.asarray(getattr(pod, "u_1t", np.empty((0, 0))))
    expected_rows = cfg.n_input_fields * int(field_size)
    local_error = int(
        modes.ndim != 2 or modes.shape[0] != expected_rows
        or n_modes < 1 or modes.shape[1] < n_modes
    )
    if comm.allreduce(local_error, op=MPI.MAX):
        raise RuntimeError(f"cannot save malformed {family} POD basis shard")
    path = f"pod_basis_{family}_outer_{outer_design_id:03d}_rank{rank:06d}.npy"
    np.save(path, np.ascontiguousarray(modes[:, :n_modes], dtype=np.float64))
    comm.Barrier()


def stream_urans_closure_table(
    comm: MPI.Comm, world: MPI.Comm, rank: int, ds: DataStreamer,
    ctrl: CtrlClient | None, mesh: Mesh, cfg: PODConfig,
    closure_knots: list[list[np.ndarray]], metadata: list[dict],
    outer_design_id: int, transport_bytes: int,
) -> None:
    """Stream direct closure data after full-space modes at FWD_DONE."""
    if not cfg.direct_closure_enabled:
        raise ValueError("closure table transport requires a FOM or ROM closure")
    expected_knot_fields = 1 + int(cfg.include_scalar)
    local_error = int(rank == 0 and len(closure_knots) != len(metadata))
    knot_count_min = comm.allreduce(len(closure_knots), op=MPI.MIN)
    knot_count_max = comm.allreduce(len(closure_knots), op=MPI.MAX)
    local_error |= int(knot_count_min != knot_count_max)
    expected_field_size = int(getattr(ds, "py2f_field_my_count", np.asarray(mesh.x).size))
    for knot in closure_knots:
        local_error |= int(len(knot) != expected_knot_fields)
        for field in knot:
            values = np.asarray(field)
            local_error |= int(values.size != expected_field_size)
            local_error |= int(not np.all(np.isfinite(values)) or np.any(values < 0.0))
    if comm.allreduce(local_error, op=MPI.MAX):
        message = "URANS closure table preflight failed before stream handoff"
        if rank == 0:
            print(message, file=sys.stderr, flush=True)
        world.Abort(2)
        raise RuntimeError(message)

    if cfg.debug and rank == 0:
        print(f"URANS ROM: sending FWD_DONE closure header knots={len(closure_knots)}",
              flush=True)

    centers = (
        [float(item["relative_center_time"]) for item in metadata]
        if rank == 0 else []
    )
    centers = comm.bcast(centers, root=0)
    n_knots = len(closure_knots)
    global_elements = int(comm.allreduce(int(mesh.nelv), op=MPI.SUM))
    points_per_element = int(mesh.lx * mesh.ly * mesh.lz)
    header = np.asarray(
        [1431454035, 1, outer_design_id, n_knots, int(cfg.include_scalar),
         transport_bytes, 1, 1, 0, expected_knot_fields,
         global_elements, points_per_element, 3],
        dtype=np.int32,
    )
    comm.Barrier()
    status = 0
    if rank == 0:
        assert ctrl is not None
        ctrl.send_urans_header(header)
        status = ctrl.receive_urans_ack(1)
    status = comm.bcast(status, root=0)
    if status != 0:
        message = f"Neko rejected URANS closure header with status {status}"
        if rank == 0:
            print(message, file=sys.stderr, flush=True)
        world.Abort(2)
        raise RuntimeError(message)
    if cfg.debug and rank == 0:
        print("URANS ROM: closure header accepted", flush=True)

    if n_knots:
        status = 0
        if rank == 0:
            assert ctrl is not None
            ctrl.send_urans_times(np.asarray(centers, dtype=np.float64))
            status = ctrl.receive_urans_ack(2)
        status = comm.bcast(status, root=0)
        if status != 0:
            message = f"Neko rejected URANS closure times with status {status}"
            if rank == 0:
                print(message, file=sys.stderr, flush=True)
            world.Abort(2)
            raise RuntimeError(message)
        if cfg.debug and rank == 0:
            print("URANS ROM: closure times accepted", flush=True)

    comm.Barrier()
    for knot in closure_knots:
        for field in knot:
            ds.stream(np.asarray(field).ravel(order="F").astype(cfg.dtype, copy=False))
    comm.Barrier()
    if cfg.debug and rank == 0:
        print("URANS ROM: closure fields sent", flush=True)


def main() -> None:
    world = MPI.COMM_WORLD
    try:
        if len(sys.argv) < 2:
            raise SystemExit(
                f"Usage: {os.path.basename(sys.argv[0])} <case-file>"
            )
        comm = make_local_comm(world)
        rank = comm.Get_rank()
        peer_root = get_peer_root()
        case_path = os.path.abspath(sys.argv[1])
        (case_cfg, cfg, dt, time_origin, time_end,
         sample_count_per_window, total_steps, total_windows) = (
            load_runtime_config(case_path)
        )
    except Exception as exc:
        print(f"URANS peer startup validation failed: {exc}", file=sys.stderr, flush=True)
        world.Abort(2)
        raise
    set_debug(cfg.debug)

    try:
        ds, mesh, coef, pod, ioh, initial_fields, lift_fields, transport_bytes = init_runtime(
            comm, cfg
        )
        local_layout_fingerprint = spatial_layout_fingerprint(
            mesh.x, mesh.y, mesh.z
        )
        rank_layout_fingerprints = comm.allgather(local_layout_fingerprint)
        if (cfg.rom_mean_enabled or cfg.averaging_method == "piecewise_linear") and \
                np.dtype(cfg.dtype).itemsize != transport_bytes:
            raise ValueError(
                "state_recovery.dtype must match the actual Neko ADIOS field "
                f"precision ({transport_bytes} bytes)"
            )
    except Exception as exc:
        if rank == 0:
            print(f"URANS peer field-layout validation failed: {exc}",
                  file=sys.stderr, flush=True)
        world.Abort(2)
        raise
    bm = coef.B
    times = []
    energy = EnergyState()
    # The initial condition is received only to establish the distributed
    # field layout. URANS-POD consumes one Fortran-computed statistics record
    # per completed window.
    times = []
    energy = EnergyState()
    window_metadata = []
    closure_rows = []
    scalar_closure_rows = []
    averaging_diagnostic_rows = []
    closure_knots = []
    previous_window_step = 0
    current_initial_fields = None
    piecewise_roller = None
    adjoint_pod = None
    adjoint_ioh = None
    adjoint_times: list[float] = []
    adjoint_energy = EnergyState()
    last_adjoint_sample = 0
    outer_design_id = 0
    mode_output_index = 0
    pod_iteration = 0
    singular_value_history_new = True

    ctrl = None
    if rank == 0:
        ctrl = CtrlClient(world, peer_root, cfg.debug)

    my_count = getattr(ds, "py2f_field_my_count", None)
    if my_count is None:
        my_count = initial_fields[0].size
    zero_field = np.zeros(my_count, dtype=cfg.dtype)

    def add_mean_knot(knot: np.ndarray, relative_time: float) -> None:
        fields = [np.asarray(knot[index]) for index in range(cfg.n_input_fields)]
        if cfg.rom_mean_enabled:
            fields = [
                np.asarray(field) - np.asarray(lift_fields[index])
                for index, field in enumerate(fields)
            ]
        add_snapshot(
            comm, pod, ioh, bm, fields, relative_time, times, energy,
            cfg.pod_field_weights,
        )

    def finish_piecewise_window(
        record: dict, left_knot: np.ndarray, right_knot: np.ndarray
    ) -> None:
        covariance_residual = piecewise_linear_residual_covariance(
            record["mean"], record["covariance"], record["alpha_cross"],
            record["mean_alpha"], record["variance_alpha"],
            left_knot, right_knot,
        )
        center_mean = left_knot + 0.5 * (right_knot - left_knot)
        means = record["mean"]
        orig_tke_field = 0.5 * np.trace(record["covariance"][:3, :3], axis1=0, axis2=1)
        resid_tke_field = 0.5 * np.trace(covariance_residual[:3, :3], axis1=0, axis2=1)
        trend_tke_field = 0.0
        if record["variance_alpha"] > 0.0:
            drift = record["alpha_cross"][:3]
            trend_tke_field = 0.5 * np.sum(
                drift * drift, axis=0
            ) / record["variance_alpha"]
        orig_tke, _ = _weighted_moments(comm, orig_tke_field, coef.B)
        resid_tke, _ = _weighted_moments(comm, resid_tke_field, coef.B)
        trend_tke, _ = _weighted_moments(comm, trend_tke_field, coef.B)
        variance_fraction = trend_tke / orig_tke if orig_tke > 0.0 else 0.0

        scalar_orig = scalar_resid = None
        if cfg.include_scalar:
            scalar_orig, _ = _weighted_moments(
                comm, record["covariance"][3, 3], coef.B
            )
            scalar_resid, _ = _weighted_moments(
                comm, covariance_residual[3, 3], coef.B
            )

        orig_nut = orig_gammat = corrected_nut = corrected_gammat = None
        orig_nut_diag = orig_gammat_diag = None
        corrected_nut_diag = corrected_gammat_diag = None
        orig_closures = (None, None)
        if cfg.closure_enabled or cfg.scalar_closure_enabled:
            orig_closures = _fit_window_closures(
                comm, mesh, coef, cfg, record["covariance"],
                [means[0], means[1], means[2]],
                means[3] if cfg.include_scalar else None,
            )
            orig_nut, orig_gammat, orig_nut_diag, orig_gammat_diag = orig_closures
            corrected_closures = _fit_window_closures(
                comm, mesh, coef, cfg, covariance_residual,
                [center_mean[0], center_mean[1], center_mean[2]],
                center_mean[3] if cfg.include_scalar else None,
            )
            corrected_nut, corrected_gammat, corrected_nut_diag, corrected_gammat_diag = corrected_closures

        center = float(record["metadata"]["relative_center_time"])
        if rank == 0:
            if orig_nut_diag is not None:
                closure_rows.append((center, corrected_nut_diag))
            if orig_gammat_diag is not None:
                scalar_closure_rows.append((center, corrected_gammat_diag))
            item = dict(record["metadata"])
            item["turbulent_kinetic_energy_global_mean"] = float(orig_tke)
            item["residual_turbulent_kinetic_energy_global_mean"] = float(resid_tke)
            window_metadata.append(item)
            averaging_diagnostic_rows.append({
                "center": center,
                "samples": record["metadata"]["sample_count"],
                "weight": record["weight"],
                "original_tke": orig_tke,
                "residual_tke": resid_tke,
                "trend_tke": trend_tke,
                "trend_fraction": variance_fraction,
                "original_scalar_variance": scalar_orig,
                "corrected_scalar_variance": scalar_resid,
                "original_nut_mean": (orig_nut_diag or {}).get("weighted_mean_coefficient"),
                "corrected_nut_mean": (corrected_nut_diag or {}).get("weighted_mean_coefficient"),
                "original_nut_max": (orig_nut_diag or {}).get("max_nut"),
                "corrected_nut_max": (corrected_nut_diag or {}).get("max_nut"),
                "original_nut_residual": (orig_nut_diag or {}).get("mean_fit_relative_residual"),
                "corrected_nut_residual": (corrected_nut_diag or {}).get("mean_fit_relative_residual"),
                "original_gammat_mean": (orig_gammat_diag or {}).get("weighted_mean_coefficient"),
                "corrected_gammat_mean": (corrected_gammat_diag or {}).get("weighted_mean_coefficient"),
                "original_gammat_max": (orig_gammat_diag or {}).get("max_gammat"),
                "corrected_gammat_max": (corrected_gammat_diag or {}).get("max_gammat"),
                "original_gammat_residual": (orig_gammat_diag or {}).get("mean_fit_relative_residual"),
                "corrected_gammat_residual": (corrected_gammat_diag or {}).get("mean_fit_relative_residual"),
            })

        if cfg.direct_closure_enabled:
            nut = corrected_nut if corrected_nut is not None else np.zeros_like(means[0])
            if cfg.include_scalar:
                kappa = corrected_gammat if corrected_gammat is not None else np.zeros_like(nut)
                closure_knots.append([np.array(nut, copy=True), np.array(kappa, copy=True)])
            else:
                closure_knots.append([np.array(nut, copy=True)])

    try:
        while True:
            if rank == 0:
                state = ctrl.read_state()
            else:
                state = (None, None, None, None)

            mode, phase, step, tcur = comm.bcast(state, root=0)

            if mode is None or mode == MODE_STOP:
                break

            if mode == MODE_FORWARD and phase == PHASE_FWD_INITIAL:
                if cfg.averaging_method != "piecewise_linear":
                    raise RuntimeError(
                        "unexpected per-forward initial-state event for constant averaging"
                    )
                if int(step) != 0 or abs(float(tcur)) > 1.0e-12:
                    raise RuntimeError(
                        "piecewise-linear initial-state event must identify t=0"
                    )
                current_initial_fields = recv_fields(
                    ds, cfg.n_input_fields, cfg.dtype
                )
                if piecewise_roller is not None or times:
                    raise RuntimeError(
                        "new forward initial state arrived before the previous POD run reset"
                    )
                piecewise_roller = PiecewiseWindowRoller(
                    np.stack(current_initial_fields), 0.0
                )
                initial_knot, initial_time = piecewise_roller.initial_snapshot()
                add_mean_knot(initial_knot, initial_time)
                continue

            if mode == MODE_FORWARD and phase == PHASE_FWD_RUNNING:
                rom_window = None
                if cfg.rom_mean_enabled or cfg.averaging_method == "piecewise_linear":
                    try:
                        rom_window = validate_rom_window_event(
                            step=int(step), centre_relative=float(tcur),
                            previous_step=previous_window_step,
                            sample_count=sample_count_per_window, dt=dt,
                            time_origin=time_origin,
                            duration=cfg.window_duration,
                            outer_design_id=outer_design_id,
                        )
                    except Exception as exc:
                        if rank == 0:
                            print(f"URANS ROM window validation failed: {exc}",
                                  file=sys.stderr, flush=True)
                        world.Abort(2)
                        raise
                statistics = recv_fields(ds, cfg.n_statistics_fields, cfg.dtype)
                legacy_field_count = (
                    cfg.n_input_fields + 6 + (4 if cfg.include_scalar else 0)
                )
                (means, reynolds, scalar_flux, scalar_variance,
                 tke_field) = unpack_window_statistics(
                     statistics[:legacy_field_count], cfg.include_scalar
                 )
                if cfg.averaging_method == "piecewise_linear":
                    alpha_fields = statistics[legacy_field_count:]
                    if len(alpha_fields) != cfg.n_input_fields:
                        raise RuntimeError(
                            "piecewise-linear statistics record has the wrong "
                            f"alpha cross-covariance count: {len(alpha_fields)}"
                        )
                    alpha_cross = np.asarray(alpha_fields)
                    mean_stack = np.stack(means)
                    covariance = _full_covariance(
                        reynolds, scalar_flux, scalar_variance
                    )
                    mean_alpha, variance_alpha = _alpha_moments(
                        rom_window["sample_count"]
                    )
                    record = {
                        "mean": mean_stack,
                        "covariance": covariance,
                        "alpha_cross": alpha_cross,
                        "mean_alpha": mean_alpha,
                        "variance_alpha": variance_alpha,
                        "weight": cfg.window_duration,
                        "metadata": rom_window,
                        "start_time": float(rom_window["relative_start_time"]),
                        "end_time": float(rom_window["relative_end_time"]),
                    }
                    if piecewise_roller is None:
                        raise RuntimeError(
                            "piecewise-linear statistics arrived before the "
                            "post-initialization initial-state event"
                        )
                    rolled = piecewise_roller.push(record)
                    if rolled is not None:
                        add_mean_knot(rolled["knot"], rolled["time"])
                        finish_piecewise_window(*rolled["completed"])
                    previous_window_step = int(step)
                    continue

                scalar_mean = means[3] if cfg.include_scalar else None
                local_volume = float(np.sum(coef.B, dtype=np.float64))
                global_volume = comm.allreduce(local_volume, op=MPI.SUM)
                local_k = float(np.sum(tke_field * coef.B, dtype=np.float64))
                global_k = comm.allreduce(float(local_k), op=MPI.SUM)
                global_mean_k = global_k / max(global_volume, np.finfo(float).tiny)
                pod_fields = (
                    [np.asarray(mean) - np.asarray(lift)
                     for mean, lift in zip(means, lift_fields)]
                    if cfg.rom_mean_enabled else list(means)
                )
                nut = None
                if cfg.closure_enabled:
                    gradients = get_gradient(mesh, coef, means[:3])
                    gradients = np.moveaxis(gradients, (-2, -1), (0, 1))
                    nut, nut_diag = fit_boussinesq_nut(
                        reynolds,
                        gradients + np.swapaxes(gradients, 0, 1),
                        regularisation=cfg.closure_regularisation,
                        maximum=cfg.closure_nut_max,
                        clip_negative=True,
                        weights=coef.B,
                        assemble_shared=(
                            lambda values: coef.urans_mesh_connectivity.dssum(
                                values, mesh, average=None
                            )
                        ),
                        strain_convention="deviatoric",
                    )
                    nut_diag = reduce_fit_diagnostics(comm, nut_diag)
                    if rank == 0:
                        closure_rows.append((float(tcur), nut_diag))

                if cfg.scalar_closure_enabled:
                    scalar_gradient = get_gradient(mesh, coef, [scalar_mean])
                    scalar_gradient = np.moveaxis(
                        scalar_gradient, (-2, -1), (0, 1)
                    )[0]
                    if cfg.scalar_closure == "flux_least_squares":
                        gammat, gammat_diag = fit_scalar_gammat(
                            scalar_flux,
                            scalar_gradient,
                            regularisation=cfg.gammat_regularisation,
                            maximum=cfg.gammat_max,
                            clip_negative=True,
                            weights=coef.B,
                            assemble_shared=(
                                lambda values: coef.urans_mesh_connectivity.dssum(
                                    values, mesh, average=None
                                )
                            ),
                        )
                        gammat_diag = reduce_fit_diagnostics(comm, gammat_diag)
                    else:
                        if nut is None:
                            raise RuntimeError(
                                "scalar_closure=schmidt requires fit_eddy_viscosity"
                            )
                        gammat = nut / cfg.turbulent_schmidt
                        gammat_diag = coefficient_only_diagnostics(
                            gammat,
                            weights=coef.B,
                            maximum_key="local_max_gammat",
                        )
                        gammat_diag = reduce_fit_diagnostics(comm, gammat_diag)
                    if rank == 0:
                        scalar_closure_rows.append((float(tcur), gammat_diag))

                add_snapshot(
                    comm,
                    pod,
                    ioh,
                    bm,
                    pod_fields,
                    tcur,
                    times,
                    energy,
                    cfg.pod_field_weights,
                )
                if rank == 0:
                    if cfg.rom_mean_enabled:
                        window_metadata.append(rom_window)
                        window_metadata[-1]["turbulent_kinetic_energy_global_mean"] = float(global_mean_k)
                    else:
                        window_metadata.append({
                            "window": len(window_metadata),
                            "center": float(tcur),
                            "end": float(tcur) + 0.5 * cfg.window_duration,
                            "turbulent_kinetic_energy_global_mean": float(global_mean_k),
                        })
                if cfg.direct_closure_enabled:
                    if nut is None:
                        nut = np.zeros_like(means[0])
                    if cfg.include_scalar:
                        kappa = gammat if cfg.scalar_closure_enabled else np.zeros_like(nut)
                        closure_knots.append([np.array(nut, copy=True),
                                              np.array(kappa, copy=True)])
                    else:
                        closure_knots.append([np.array(nut, copy=True)])
                previous_window_step = int(step)
                continue

            if mode == MODE_FORWARD and phase == PHASE_FWD_DONE:
                if cfg.averaging_method == "piecewise_linear" and current_initial_fields is None:
                    raise RuntimeError(
                        "piecewise-linear forward run ended without an initial-state event"
                    )
                if cfg.averaging_method == "piecewise_linear":
                    if piecewise_roller is None:
                        raise RuntimeError(
                            "piecewise-linear forward run ended without a rolling state"
                        )
                    rolled = piecewise_roller.finish()
                    if rolled is not None:
                        add_mean_knot(rolled["knot"], rolled["time"])
                        finish_piecewise_window(*rolled["completed"])
                if not times:
                    raise RuntimeError(
                        "URANS-POD produced no complete statistics windows."
                    )
                expected_closure_knots = total_windows if cfg.direct_closure_enabled else 0
                if (cfg.rom_mean_enabled or cfg.direct_closure_enabled) and (
                    int(step) != total_steps or previous_window_step != total_steps or
                    len(closure_knots) != expected_closure_knots
                ):
                    message = (
                        "URANS forward lifecycle did not produce the complete "
                        f"horizon: step={int(step)}/{total_steps}, "
                        f"statistics_step={previous_window_step}/{total_steps}, "
                        f"closure_knots={len(closure_knots)}/{expected_closure_knots}"
                    )
                    if rank == 0:
                        print(message, file=sys.stderr, flush=True)
                    world.Abort(2)
                    raise RuntimeError(message)
                diagnostics_file = (
                    f"temporal_averaging_diagnostics_outer_{outer_design_id:03d}.csv"
                    if cfg.averaging_method == "piecewise_linear" else None
                )
                if rank == 0:
                    with open("window_statistics_manifest.json", "w", encoding="utf-8") as handle:
                        json.dump(
                            {
                                "type": ("urans_rom_reference" if cfg.rom_basis_enabled
                                         else "urans_pod"),
                                "window_duration": cfg.window_duration,
                                "averaging_method": cfg.averaging_method,
                                "mean_snapshot_location": (
                                    "temporal_knots"
                                    if cfg.averaging_method == "piecewise_linear"
                                    else "window_centres"
                                ),
                                "mean_snapshot_times_relative": times,
                                "closure_times_relative": [
                                    item.get(
                                        "relative_center_time", item.get("center")
                                    )
                                    for item in window_metadata
                                ],
                                "temporal_averaging_diagnostics": diagnostics_file,
                                "design_id": case_cfg.get("design_id", None),
                                "outer_design_id": outer_design_id,
                                "objective_statistics": cfg.rom_objective_statistics,
                                "dtype": np.dtype(cfg.dtype).name,
                                "mesh": {
                                    "lx": int(mesh.lx), "ly": int(mesh.ly),
                                    "lz": int(mesh.lz), "nelv": int(mesh.nelv),
                                },
                                "mesh_layout_identity": {
                                    "algorithm": "sha256_x_y_z_shape_and_float64_bytes",
                                    "scope": "python_rank_local_ordering",
                                    "partition_independent": False,
                                    "bound_to_live_adios_stream": True,
                                    "python_rank_count": int(comm.Get_size()),
                                    "rank_fingerprints": rank_layout_fingerprints,
                                },
                                "field_mapping": [
                                    ("temporal_knot_mean_u" if cfg.averaging_method == "piecewise_linear" else "window_mean_u"),
                                    ("temporal_knot_mean_v" if cfg.averaging_method == "piecewise_linear" else "window_mean_v"),
                                    ("temporal_knot_mean_w" if cfg.averaging_method == "piecewise_linear" else "window_mean_w"),
                                    (("temporal_knot_mean_phi" if cfg.averaging_method == "piecewise_linear" else "window_mean_phi")
                                     if cfg.include_scalar else None),
                                ],
                                "closure_transport": ({
                                    "representation": cfg.rom_closure_representation,
                                    "fields_per_knot": 1 + int(cfg.include_scalar),
                                    "field_order": (["nu_t", "kappa_t"]
                                                    if cfg.include_scalar else ["nu_t"]),
                                    "sample_time_provenance": (
                                        "inferred_from_verified_fixed_step_save_callback"
                                    ),
                                    "outer_design_id": outer_design_id,
                                } if cfg.rom_closure_enabled else None),
                                "windows": window_metadata,
                            },
                            handle,
                            indent=2,
                        )
                    if cfg.averaging_method == "piecewise_linear":
                        diagnostic_columns = [
                            "center", "samples", "weight", "original_tke",
                            "residual_tke", "trend_tke", "trend_fraction",
                            "original_scalar_variance", "corrected_scalar_variance",
                            "original_nut_mean", "corrected_nut_mean",
                            "original_nut_max", "corrected_nut_max",
                            "original_nut_residual", "corrected_nut_residual",
                            "original_gammat_mean", "corrected_gammat_mean",
                            "original_gammat_max", "corrected_gammat_max",
                            "original_gammat_residual", "corrected_gammat_residual",
                        ]
                        with open(
                            diagnostics_file, "w", encoding="utf-8"
                        ) as handle:
                            handle.write(",".join(diagnostic_columns) + "\n")
                            for item in averaging_diagnostic_rows:
                                handle.write(",".join(
                                    "" if item.get(column) is None else
                                    f"{item[column]:.16e}"
                                    for column in diagnostic_columns
                                ) + "\n")
                    if closure_rows:
                        with open("closure_diagnostics.csv", "w", encoding="utf-8") as handle:
                            handle.write(
                                "center,valid_fraction,negative_fraction_raw,"
                                "clipped_fraction,mean_fit_relative_residual,min_nut,max_nut,"
                                "weighted_mean_nut,energy_production\n"
                            )
                            for center, diag in closure_rows:
                                handle.write(
                                    f"{center:.16e},{diag['valid_fraction']:.16e},"
                                    f"{diag['negative_fraction_raw']:.16e},"
                                    f"{diag['clipped_fraction']:.16e},"
                                    f"{diag['mean_fit_relative_residual']:.16e},"
                                    f"{diag['min_nut']:.16e},"
                                    f"{diag['max_nut']:.16e},"
                                    f"{diag['weighted_mean_coefficient']:.16e},"
                                    f"{diag['weighted_mean_energy_production']:.16e}\n"
                                )
                    if scalar_closure_rows:
                        with open("scalar_closure_diagnostics.csv", "w", encoding="utf-8") as handle:
                            handle.write(
                                "center,valid_fraction,negative_fraction_raw,"
                                "clipped_fraction,mean_fit_relative_residual,min_gammat,max_gammat,"
                                "weighted_mean_gammat\n"
                            )
                            for center, diag in scalar_closure_rows:
                                handle.write(
                                    f"{center:.16e},{diag['valid_fraction']:.16e},"
                                    f"{diag['negative_fraction_raw']:.16e},"
                                    f"{diag['clipped_fraction']:.16e},"
                                    f"{diag['mean_fit_relative_residual']:.16e},"
                                    f"{diag['min_gammat']:.16e},"
                                    f"{diag['max_gammat']:.16e},"
                                    f"{diag['weighted_mean_coefficient']:.16e}\n"
                                )
                flush_buffer(comm, pod, ioh)
                pod.scale_modes(comm, bm1sqrt=ioh.bm1sqrt, op="div")
                pod.rotate_local_modes_to_global(comm)

                coeffs, header, n_avail = build_time_coefficients(
                    comm, pod, cfg, times
                )
                if cfg.rom_basis_enabled:
                    write_rom_basis_shards(
                        comm, pod, cfg, n_avail, "forward", outer_design_id,
                        int(np.asarray(mesh.x).size),
                    )
                write_time_coefficients(comm, coeffs, header, cfg.write_modes)
                if cfg.trajectory_diagnostics_enabled:
                    diagnostic_outer = os.path.join(
                        "rom_output", f"outer_{outer_design_id:03d}"
                    )
                    os.makedirs(diagnostic_outer, exist_ok=True)
                    write_time_coefficients(
                        comm, coeffs, header, False,
                        file_name=os.path.join(diagnostic_outer,
                                               "forward_pod_coefficients.csv"),
                    )
                pod_iteration += 1
                write_singular_values(
                    comm,
                    pod,
                    cfg.keep_modes,
                    pod_iteration,
                    singular_value_history_new,
                )
                singular_value_history_new = False
                if rank == 0:
                    report_energy_capture(pod, energy, cfg.keep_modes)
                    ctrl.send_cmd(MODE_ADJOINT, PHASE_ADJ_RUNNING)

                stream_mode_fields(ds, ioh, pod, cfg, zero_field, n_avail)
                mode_output_index = write_modes_to_disk(
                    comm,
                    mesh,
                    ioh,
                    pod,
                    cfg,
                    zero_field,
                    n_avail,
                    mode_output_index,
                )
                if cfg.direct_closure_enabled:
                    stream_urans_closure_table(
                        comm, world, rank, ds, ctrl, mesh, cfg,
                        closure_knots, window_metadata, outer_design_id,
                        transport_bytes,
                    )
                if cfg.rom_basis_enabled and cfg.rom_adjoint_basis != "forward":
                    # The adjoint trajectory is a separate sample ensemble.
                    # It must not reuse or alias the forward window-mean POD.
                    adjoint_pod, adjoint_ioh = make_pod(comm, bm, cfg)
                    adjoint_times = []
                    adjoint_energy = EnergyState()
                    last_adjoint_sample = 0
                continue

            if mode == MODE_ADJOINT and phase == PHASE_ADJ_SNAPSHOT:
                if not cfg.rom_basis_enabled or cfg.rom_adjoint_basis == "forward":
                    # Explicit state_recovery.adjoint_stream can request the
                    # callback independently of ROM basis selection. Drain its
                    # fields even when no second basis is requested.
                    if cfg.debug and rank == 0:
                        print("URANS ROM: draining unrequested adjoint snapshot",
                              flush=True)
                    recv_fields(ds, cfg.n_input_fields, cfg.dtype)
                    continue
                if adjoint_pod is None or adjoint_ioh is None:
                    raise RuntimeError("adjoint snapshot arrived before adjoint POD initialization")
                sample_index = int(step)
                if sample_index <= last_adjoint_sample:
                    raise RuntimeError(
                        "adjoint snapshot indices must be strictly increasing: "
                        f"{sample_index} after {last_adjoint_sample}"
                    )
                if not np.isfinite(float(tcur)):
                    raise RuntimeError("adjoint snapshot time must be finite")
                fields = recv_fields(ds, cfg.n_input_fields, cfg.dtype)
                add_snapshot(
                    comm, adjoint_pod, adjoint_ioh, bm, fields, float(tcur),
                    adjoint_times, adjoint_energy, cfg.pod_field_weights,
                )
                last_adjoint_sample = sample_index
                if cfg.debug and rank == 0:
                    print(
                        f"URANS ROM: received adjoint snapshot index={sample_index} "
                        f"time={float(tcur):.16e}", flush=True
                    )
                continue

            if mode == MODE_ADJOINT and phase == PHASE_ADJ_DONE:
                if cfg.rom_basis_enabled:
                    adjoint_n_avail = 0
                    if cfg.rom_adjoint_basis != "forward":
                        if adjoint_pod is None or adjoint_ioh is None:
                            raise RuntimeError("E:E adjoint POD was not initialized at FWD_DONE")
                        if not adjoint_times:
                            raise RuntimeError("E:E adjoint POD received no snapshots")
                        flush_buffer(comm, adjoint_pod, adjoint_ioh)
                        adjoint_pod.scale_modes(
                            comm, bm1sqrt=adjoint_ioh.bm1sqrt, op="div"
                        )
                        adjoint_pod.rotate_local_modes_to_global(comm)
                        adjoint_n_avail = available_modes(adjoint_pod, cfg.keep_modes)
                        if adjoint_n_avail < 1:
                            raise RuntimeError("E:E adjoint POD produced no available modes")
                        write_rom_basis_shards(
                            comm, adjoint_pod, cfg, adjoint_n_avail, "adjoint",
                            outer_design_id, int(np.asarray(mesh.x).size),
                        )
                        adjoint_coeffs, adjoint_header, _ = build_time_coefficients(
                            comm, adjoint_pod, cfg, adjoint_times
                        )
                        output_tag = f"outer_{outer_design_id:03d}"
                        write_time_coefficients(
                            comm, adjoint_coeffs, adjoint_header, False,
                            file_name=f"adjoint_pod_time_coeffs_{output_tag}.csv",
                        )
                        if cfg.trajectory_diagnostics_enabled:
                            diagnostic_outer = os.path.join(
                                "rom_output", f"outer_{outer_design_id:03d}"
                            )
                            os.makedirs(diagnostic_outer, exist_ok=True)
                            write_time_coefficients(
                                comm, adjoint_coeffs, adjoint_header, False,
                                file_name=os.path.join(
                                    diagnostic_outer, "adjoint_pod_coefficients.csv",
                                ),
                            )
                        write_singular_values(
                            comm, adjoint_pod, cfg.keep_modes, outer_design_id,
                            False,
                            file_name=f"adjoint_pod_singular_values_{output_tag}.csv",
                        )
                        if rank == 0:
                            print(
                                f"URANS ROM: adjoint POD snapshots={len(adjoint_times)} "
                                f"modes={adjoint_n_avail} "
                                f"coefficients=adjoint_pod_time_coeffs_{output_tag}.csv "
                                f"accumulated_samples={adjoint_energy.count}",
                                flush=True,
                            )
                    stream_rom_reference(
                        comm, world, rank, ds, ctrl, mesh, ioh, pod, cfg,
                        n_avail, adjoint_pod, adjoint_n_avail,
                    )
                    outer_design_id += 1
                pod, ioh = make_pod(comm, bm, cfg)
                times = []
                energy = EnergyState()
                window_metadata = []
                closure_rows = []
                scalar_closure_rows = []
                averaging_diagnostic_rows = []
                closure_knots = []
                previous_window_step = 0
                current_initial_fields = None
                piecewise_roller = None
                adjoint_pod = None
                adjoint_ioh = None
                adjoint_times = []
                adjoint_energy = EnergyState()
                last_adjoint_sample = 0
                continue

            time.sleep(0.001)

    except Exception as exc:
        if cfg.rom_basis_enabled or cfg.direct_closure_enabled:
            if rank == 0:
                print(f"URANS ROM peer failed: {exc}", file=sys.stderr, flush=True)
            world.Abort(2)
        raise
    finally:
        if rank == 0 and ctrl is not None:
            ctrl.close()
        comm.Barrier()
        ds.finalize()


if __name__ == "__main__":
    main()
