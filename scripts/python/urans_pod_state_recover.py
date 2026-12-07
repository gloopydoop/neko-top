#!/usr/bin/env python3

import os
import sys
import time
import json

import numpy as np
from mpi4py import MPI

from pysemtools.datatypes.coef import Coef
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
from neko_communicator import PHASE_ADJ_DONE
from neko_communicator import PHASE_ADJ_RUNNING
from neko_communicator import PHASE_FWD_DONE
from neko_communicator import PHASE_FWD_RUNNING
from neko_communicator import get_peer_root
from neko_communicator import make_local_comm
from urans_pod_state_recover_tools import EnergyState
from urans_pod_state_recover_tools import PODConfig
from urans_pod_state_recover_tools import add_snapshot
from urans_pod_state_recover_tools import build_time_coefficients
from urans_pod_state_recover_tools import flush_buffer
from urans_pod_state_recover_tools import load_pod_config
from urans_pod_state_recover_tools import make_pod
from urans_pod_state_recover_tools import recv_field
from urans_pod_state_recover_tools import recv_fields
from urans_pod_state_recover_tools import report_energy_capture
from urans_pod_state_recover_tools import set_debug
from urans_pod_state_recover_tools import stream_mode_fields
from window_statistics import build_window_metadata, unpack_window_statistics
from urans_pod_state_recover_tools import write_modes_to_disk
from urans_pod_state_recover_tools import write_singular_values
from urans_pod_state_recover_tools import write_time_coefficients
from statistical_closure import fit_boussinesq_nut, fit_scalar_gammat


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
        if cfg.rom_closure_enabled else []
    )

    mesh = Mesh(comm, x=x, y=y, z=z, create_connectivity=False)
    coef = Coef(mesh, comm)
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
    if cfg.rom_closure_enabled:
        if dt <= 0.0 or time_end <= time_origin:
            raise ValueError("URANS ROM closure requires a positive fixed case time grid")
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
        if not cfg.closure_enabled:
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
    tol = min(
        max(128.0 * np.finfo(np.float64).eps * scale,
            8.0 * float(np.spacing(abs(end)))),
        1.0e-3 * dt,
    )
    if abs((time_origin + centre_relative + 0.5 * duration) - end) > tol:
        raise ValueError(
            "URANS ROM reported window centre does not match the fixed-step end time"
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


def stream_rom_reference(
    comm: MPI.Comm, world: MPI.Comm, rank: int, ds: DataStreamer,
    ctrl: CtrlClient | None, mesh: Mesh, ioh: IoHelp, pod: POD,
    cfg: PODConfig, zero_field: np.ndarray, n_avail: int,
    closure_knots: list[list[np.ndarray]], metadata: list[dict],
    outer_design_id: int, transport_bytes: int,
) -> None:
    """Send the physical mean basis, then its distinct direct closure knots."""
    field_size = int(np.asarray(mesh.x).size)
    n_fields = cfg.n_input_fields
    modes = np.asarray(getattr(pod, "u_1t", np.empty((0, 0))))
    local_error = int(modes.ndim != 2 or modes.shape[0] != n_fields * field_size)
    expected_knot_fields = 1 + int(cfg.include_scalar)
    local_error |= int(rank == 0 and len(closure_knots) != len(metadata))
    knot_count_min = comm.allreduce(len(closure_knots), op=MPI.MIN)
    knot_count_max = comm.allreduce(len(closure_knots), op=MPI.MAX)
    local_error |= int(knot_count_min != knot_count_max)
    expected_field_size = int(getattr(ds, "py2f_field_my_count", field_size))
    for knot in closure_knots:
        local_error |= int(len(knot) != expected_knot_fields)
        for field in knot:
            values = np.asarray(field)
            local_error |= int(values.size != expected_field_size)
            local_error |= int(not np.all(np.isfinite(values)) or np.any(values < 0.0))
    if comm.allreduce(local_error, op=MPI.MAX):
        message = "URANS ROM local basis/closure preflight failed before stream handoff"
        if rank == 0:
            print(message, file=sys.stderr, flush=True)
        world.Abort(2)
        raise RuntimeError(message)

    comm.Barrier()
    if rank == 0:
        assert ctrl is not None
        ctrl.send_basis_header(n_avail, n_fields)
    comm.Barrier()
    for mode_index in range(n_avail):
        for field in ioh.split_narray_to_1dfields(pod.u_1t[:, mode_index]):
            ds.stream(np.asarray(field).astype(cfg.dtype, copy=False))
    comm.Barrier()

    centers = [float(item["relative_center_time"]) for item in metadata] if rank == 0 else None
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

    comm.Barrier()
    for knot in closure_knots:
        for field in knot:
            ds.stream(np.asarray(field).ravel(order="F").astype(cfg.dtype, copy=False))
    comm.Barrier()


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
        if cfg.rom_closure_enabled and np.dtype(cfg.dtype).itemsize != transport_bytes:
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
    closure_knots = []
    previous_window_step = 0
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

    try:
        while True:
            if rank == 0:
                state = ctrl.read_state()
            else:
                state = (None, None, None, None)

            mode, phase, step, tcur = comm.bcast(state, root=0)

            if mode is None or mode == MODE_STOP:
                break

            if mode == MODE_FORWARD and phase == PHASE_FWD_RUNNING:
                rom_window = None
                if cfg.rom_closure_enabled:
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
                (means, reynolds, scalar_flux, scalar_variance,
                 tke_field) = unpack_window_statistics(
                     statistics, cfg.include_scalar
                 )
                scalar_mean = means[3] if cfg.include_scalar else None
                local_k = float(tke_field.sum())
                global_k = comm.allreduce(float(local_k), op=MPI.SUM)
                pod_fields = (
                    [np.asarray(mean) - np.asarray(lift)
                     for mean, lift in zip(means, lift_fields)]
                    if cfg.rom_closure_enabled else list(means)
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
                        strain_convention=(
                            "deviatoric" if cfg.rom_closure_enabled else "full"
                        ),
                    )
                    if not cfg.rom_closure_enabled:
                        pod_fields.append(nut * cfg.closure_field_scale)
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
                        )
                    else:
                        if nut is None:
                            raise RuntimeError(
                                "scalar_closure=schmidt requires fit_eddy_viscosity"
                            )
                        gammat = nut / cfg.turbulent_schmidt
                        gammat_diag = {
                            "negative_fraction_raw": 0.0,
                            "clipped_fraction": 0.0,
                            "valid_fraction": 1.0,
                            "mean_fit_relative_residual": 0.0,
                            "max_gammat": float(np.max(gammat)),
                        }
                    if not cfg.rom_closure_enabled:
                        pod_fields.append(gammat * cfg.gammat_field_scale)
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
                    if cfg.rom_closure_enabled:
                        window_metadata.append(rom_window)
                        window_metadata[-1]["turbulent_kinetic_energy_local_sum"] = float(global_k)
                    else:
                        window_metadata.append({
                            "window": len(window_metadata),
                            "center": float(tcur),
                            "end": float(tcur) + 0.5 * cfg.window_duration,
                            "turbulent_kinetic_energy_local_sum": float(global_k),
                        })
                if cfg.rom_closure_enabled:
                    if cfg.include_scalar:
                        kappa = gammat if cfg.scalar_closure_enabled else np.zeros_like(nut)
                        closure_knots.append([np.array(nut, copy=True),
                                              np.array(kappa, copy=True)])
                    else:
                        closure_knots.append([np.array(nut, copy=True)])
                    previous_window_step = int(step)
                continue

            if mode == MODE_FORWARD and phase == PHASE_FWD_DONE:
                if not times:
                    raise RuntimeError(
                        "URANS-POD produced no complete statistics windows."
                    )
                if cfg.rom_closure_enabled and (
                    int(step) != total_steps or len(closure_knots) != total_windows
                ):
                    message = (
                        "URANS ROM forward lifecycle did not produce the complete "
                        f"horizon: step={int(step)}/{total_steps}, "
                        f"windows={len(closure_knots)}/{total_windows}"
                    )
                    if rank == 0:
                        print(message, file=sys.stderr, flush=True)
                    world.Abort(2)
                    raise RuntimeError(message)
                if rank == 0:
                    with open("window_statistics_manifest.json", "w", encoding="utf-8") as handle:
                        json.dump(
                            {
                                "type": ("urans_rom_reference" if cfg.rom_closure_enabled
                                         else "urans_pod"),
                                "window_duration": cfg.window_duration,
                                "design_id": case_cfg.get("design_id", None),
                                "outer_design_id": outer_design_id,
                                "objective_statistics": cfg.rom_objective_statistics,
                                "dtype": np.dtype(cfg.dtype).name,
                                "mesh": {
                                    "lx": int(mesh.lx), "ly": int(mesh.ly),
                                    "lz": int(mesh.lz), "nelv": int(mesh.nelv),
                                },
                                "field_mapping": ([
                                    "window_mean_u", "window_mean_v", "window_mean_w",
                                    "window_mean_phi" if cfg.include_scalar else None,
                                ] if cfg.rom_closure_enabled else [
                                    "window_mean_u", "window_mean_v", "window_mean_w",
                                    "window_mean_phi" if cfg.include_scalar else None,
                                    "adjoint_nut" if cfg.closure_enabled else None,
                                    "adjoint_gammat" if cfg.scalar_closure_enabled else None,
                                ]),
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
                    if closure_rows:
                        with open("closure_diagnostics.csv", "w", encoding="utf-8") as handle:
                            handle.write(
                                "center,valid_fraction,negative_fraction_raw,"
                                "clipped_fraction,mean_fit_relative_residual,max_nut\n"
                            )
                            for center, diag in closure_rows:
                                handle.write(
                                    f"{center:.16e},{diag['valid_fraction']:.16e},"
                                    f"{diag['negative_fraction_raw']:.16e},"
                                    f"{diag['clipped_fraction']:.16e},"
                                    f"{diag['mean_fit_relative_residual']:.16e},"
                                    f"{diag['max_nut']:.16e}\n"
                                )
                    if scalar_closure_rows:
                        with open("scalar_closure_diagnostics.csv", "w", encoding="utf-8") as handle:
                            handle.write(
                                "center,valid_fraction,negative_fraction_raw,"
                                "clipped_fraction,mean_fit_relative_residual,max_gammat\n"
                            )
                            for center, diag in scalar_closure_rows:
                                handle.write(
                                    f"{center:.16e},{diag['valid_fraction']:.16e},"
                                    f"{diag['negative_fraction_raw']:.16e},"
                                    f"{diag['clipped_fraction']:.16e},"
                                    f"{diag['mean_fit_relative_residual']:.16e},"
                                    f"{diag['max_gammat']:.16e}\n"
                                )
                flush_buffer(comm, pod, ioh)
                pod.scale_modes(comm, bm1sqrt=ioh.bm1sqrt, op="div")
                pod.rotate_local_modes_to_global(comm)

                coeffs, header, n_avail = build_time_coefficients(
                    comm, pod, cfg, times
                )
                write_time_coefficients(comm, coeffs, header, cfg.write_modes)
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
                continue

            if mode == MODE_ADJOINT and phase == PHASE_ADJ_DONE:
                if cfg.rom_closure_enabled:
                    stream_rom_reference(
                        comm, world, rank, ds, ctrl, mesh, ioh, pod, cfg,
                        zero_field, n_avail, closure_knots, window_metadata,
                        outer_design_id, transport_bytes,
                    )
                    outer_design_id += 1
                pod, ioh = make_pod(comm, bm, cfg)
                times = []
                energy = EnergyState()
                window_metadata = []
                closure_rows = []
                scalar_closure_rows = []
                closure_knots = []
                previous_window_step = 0
                continue

            time.sleep(0.001)

    except Exception as exc:
        if cfg.rom_closure_enabled:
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
