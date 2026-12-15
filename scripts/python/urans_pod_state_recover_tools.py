#!/usr/bin/env python3

import json
import os
import re
from dataclasses import dataclass
from typing import Optional

import numpy as np

try:
    from statistical_closure import reynolds_stress, fit_scalar_gammat
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .statistical_closure import reynolds_stress, fit_scalar_gammat
try:
    from rom_config_tools import resolve_rom_config
except ModuleNotFoundError:  # imported as scripts.python.* from the repo root
    from .rom_config_tools import resolve_rom_config
from mpi4py import MPI

from pysemtools.datatypes.msh import Mesh
from pysemtools.io.adios2.stream import DataStreamer
from pysemtools.io.hdf.vtkhdf import VTKHDFFile
from pysemtools.io.utils import get_fld_from_ndarray
from pysemtools.io.wrappers import write_data
from pysemtools.rom.io_help import IoHelp
from pysemtools.rom.pod import POD

DEBUG = False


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
    dtype: type
    write_modes: bool
    mode_output_dtype: type
    mode_output_format: str
    mode_output_file_name: str
    include_scalar: bool
    debug: bool
    window_duration: float
    averaging_method: str = "constant"
    closure_enabled: bool = True
    closure_regularisation: float = 1.0e-12
    closure_nut_max: float | None = None
    closure_field_scale: float = 1.0
    scalar_closure: str = "flux_least_squares"
    gammat_regularisation: float = 1.0e-12
    gammat_max: float | None = None
    gammat_field_scale: float = 1.0
    turbulent_schmidt: float = 0.7
    closure_inner_product_weight: float = 0.0
    closure_inner_product_epsilon: float = 1.0e-12
    rom_closure_enabled: bool = False
    fom_closure_enabled: bool = False
    direct_closure_enabled: bool = False
    # Physical URANS POD always uses the same lift-removed mean convention.
    rom_mean_enabled: bool = False
    # Only this flag controls the optional optimizer basis protocol.
    rom_basis_enabled: bool = False
    rom_adjoint_basis: str = "forward"
    adjoint_stream_cadence: int = 1
    rom_closure_representation: str = "direct"
    rom_objective_statistics: str = "reference"
    rom_scalar_metric_weight: float = 1.0
    trajectory_diagnostics_enabled: bool = False

    @property
    def n_fields(self) -> int:
        # Closure fields are transported as direct time knots. They are
        # independent of the physical mean POD dictionary.
        return self.n_input_fields

    @property
    def n_input_fields(self) -> int:
        return 4 if self.include_scalar else 3

    @property
    def n_statistics_fields(self) -> int:
        # Means, six unique symmetric Reynolds stresses, three scalar fluxes,
        # and scalar variance when enabled. Piecewise-linear mode appends the
        # centered alpha cross-covariance for each input field.
        n_base = self.n_input_fields + 6 + (4 if self.include_scalar else 0)
        if self.averaging_method == "piecewise_linear":
            n_base += self.n_input_fields
        return n_base

    @property
    def pod_field_weights(self) -> list[float]:
        return [1.0] * self.n_input_fields

    @property
    def scalar_closure_enabled(self) -> bool:
        return self.include_scalar and self.scalar_closure != "off"


@dataclass
class EnergyState:
    total: float = 0.0
    count: int = 0

    def add(
        self,
        comm: MPI.Comm,
        fields: list[np.ndarray],
        bm: np.ndarray,
        field_weights: list[float] | None = None,
    ) -> None:
        local_energy = 0.0
        weights = field_weights if field_weights is not None else [1.0] * len(fields)
        for field, weight in zip(fields, weights):
            local_energy += float(weight) * np.sum(field * field * bm, dtype=np.float64)
        self.total += float(comm.allreduce(local_energy, op=MPI.SUM))
        self.count += 1


def load_pod_config(case_path: str) -> tuple[dict, PODConfig]:
    case = load_case_config(case_path)
    state_recovery = case.get("state_recovery", {})
    if not isinstance(state_recovery, dict):
        raise KeyError("case['state_recovery'] must be a dict")

    rom = case.get("optimization", {}).get("solver", {}).get("rom", {})
    if not isinstance(rom, dict):
        rom = {}
    rom_schema = resolve_rom_config(rom)
    closure_instances = rom_schema["closures"]
    urans_closures = [item for item in closure_instances if item["type"] == "urans"]
    urans_closure = urans_closures[0] if urans_closures else None
    rom_closure_enabled = urans_closure is not None
    objective_statistics = (
        urans_closure["objective_statistics"]
        if urans_closure is not None else "mean_only"
    )
    if objective_statistics not in ("reference", "mean_only"):
        raise ValueError("optimization.solver.rom.closures[].objective_statistics must be reference or mean_only")
    solver = case.get("optimization", {}).get("solver", {})
    rom_basis_enabled = isinstance(solver, dict) and str(solver.get("type", "")).strip() == "rom_mma"
    if rom_basis_enabled:
        if state_recovery.get("type") != "urans_pod":
            raise ValueError("ROM URANS recovery requires state_recovery.type=urans_pod")
        allowed_recovery = {
            "type", "forward_stream", "adjoint_stream", "debug", "averaging",
            "turbulent_transport",
        }
        unknown = set(state_recovery) - allowed_recovery
        if unknown:
            raise ValueError(f"unsupported state_recovery fields for ROM URANS: {sorted(unknown)}")
        averaging = state_recovery.get("averaging", {})
        transport = state_recovery.get("turbulent_transport", {})
        if not isinstance(averaging, dict):
            raise ValueError("state_recovery.averaging must be an object")
        if not isinstance(transport, dict):
            raise ValueError("state_recovery.turbulent_transport must be an object")
        unknown = set(averaging) - {"window_duration", "method"}
        if unknown:
            raise ValueError(f"unsupported state_recovery.averaging fields: {sorted(unknown)}")
        transport_fields = {
            "fit_eddy_viscosity", "strain_regularisation", "nut_max",
            "closure_field_scale", "scalar_closure", "gammat_regularisation",
            "gammat_max", "gammat_field_scale", "turbulent_schmidt",
            "closure_inner_product_weight", "closure_inner_product_epsilon",
        }
        unknown = set(transport) - transport_fields
        if unknown:
            raise ValueError(
                f"unsupported state_recovery.turbulent_transport fields: {sorted(unknown)}"
            )
        if "window_duration" not in averaging:
            raise ValueError("state_recovery.averaging.window_duration is required for URANS POD")
        if "fit_eddy_viscosity" in transport and not isinstance(
            transport["fit_eddy_viscosity"], bool
        ):
            raise ValueError(
                "state_recovery.turbulent_transport.fit_eddy_viscosity must be a JSON boolean"
            )
        if "debug" in state_recovery and not isinstance(state_recovery["debug"], bool):
            raise ValueError("state_recovery.debug must be a JSON boolean")
        window_duration = averaging["window_duration"]
        if (isinstance(window_duration, bool) or not isinstance(window_duration, (int, float))
                or not np.isfinite(float(window_duration)) or window_duration <= 0.0):
            raise ValueError("state_recovery.averaging.window_duration must be finite and positive")
        averaging_method = averaging.get("method", "constant")
        if averaging_method not in ("constant", "piecewise_linear"):
            raise ValueError(
                "state_recovery.averaging.method must be constant or piecewise_linear"
            )
        for key in transport_fields - {"fit_eddy_viscosity", "scalar_closure"}:
            value = transport.get(key)
            if value is not None and (
                isinstance(value, bool) or not isinstance(value, (int, float))
                or not np.isfinite(float(value))
            ):
                raise ValueError(
                    f"state_recovery.turbulent_transport.{key} must be a finite number"
                )
        if "scalar_closure" in transport and transport["scalar_closure"] not in (
            "off", "flux_least_squares", "schmidt"
        ):
            raise ValueError(
                "state_recovery.turbulent_transport.scalar_closure must be off, "
                "flux_least_squares, or schmidt"
            )
    else:
        # Preserve the existing flat non-ROM URANS recovery interface.
        averaging = state_recovery
        transport = state_recovery
    forward_stream = state_recovery.get("forward_stream")
    if forward_stream is None:
        if rom_basis_enabled:
            raise ValueError("ROM URANS recovery requires state_recovery.forward_stream")
        forward_stream = state_recovery
    if not isinstance(forward_stream, dict):
        raise ValueError("state_recovery.forward_stream must be an object")
    if rom_basis_enabled:
        allowed_forward = {
            "batch_size", "n_modes", "i_stream", "dtype", "write_modes",
            "internal_pod_rank", "output_reconstruction", "output_precision",
            "output_format", "output_file_name",
        }
        unknown = set(forward_stream) - allowed_forward
        if unknown:
            raise ValueError(f"unsupported state_recovery.forward_stream fields: {sorted(unknown)}")
        for key in ("write_modes", "output_reconstruction"):
            if key in forward_stream and not isinstance(forward_stream[key], bool):
                raise ValueError(f"state_recovery.forward_stream.{key} must be a JSON boolean")
        for key in ("batch_size", "n_modes", "i_stream", "internal_pod_rank"):
            if key in forward_stream and (isinstance(forward_stream[key], bool) or
                                          not isinstance(forward_stream[key], int) or
                                          forward_stream[key] < 1):
                raise ValueError(f"state_recovery.forward_stream.{key} must be a positive integer")
        if "dtype" in forward_stream and forward_stream["dtype"] not in ("single", "double"):
            raise ValueError("state_recovery.forward_stream.dtype must be single or double")
    adjoint_stream = state_recovery.get("adjoint_stream", {})
    if adjoint_stream is None:
        adjoint_stream = {}
    if not isinstance(adjoint_stream, dict):
        raise ValueError("state_recovery.adjoint_stream must be an object")
    if rom_basis_enabled:
        unknown = set(adjoint_stream) - {"batch_size", "n_modes", "i_stream", "dtype", "write_modes"}
        if unknown:
            raise ValueError(f"unsupported state_recovery.adjoint_stream fields: {sorted(unknown)}")
        for key in ("batch_size", "n_modes", "i_stream"):
            if key in adjoint_stream and (isinstance(adjoint_stream[key], bool) or
                                          not isinstance(adjoint_stream[key], int) or
                                          adjoint_stream[key] < 1):
                raise ValueError(f"state_recovery.adjoint_stream.{key} must be a positive integer")
        if "dtype" in adjoint_stream and adjoint_stream["dtype"] not in ("single", "double"):
            raise ValueError("state_recovery.adjoint_stream.dtype must be single or double")
        if "write_modes" in adjoint_stream and not isinstance(adjoint_stream["write_modes"], bool):
            raise ValueError("state_recovery.adjoint_stream.write_modes must be a JSON boolean")
    rom_mean_enabled = True
    adjoint_fluid = case.get("case", {}).get("adjoint_fluid", {})
    adjoint_scalar = case.get("case", {}).get("adjoint_scalar", {})
    fom_closure_enabled = bool(
        isinstance(adjoint_fluid, dict) and adjoint_fluid.get("nut_field")
    ) or bool(
        isinstance(adjoint_scalar, dict)
        and as_bool(adjoint_scalar.get("variable_material_properties"), False)
    )
    direct_closure_enabled = fom_closure_enabled or rom_closure_enabled
    rom_adjoint_basis = rom_schema["basis_adjoint"]
    if not rom_adjoint_basis:
        raise ValueError("optimization.solver.rom.basis.adjoint must be non-empty")
    inherited_stride = (forward_stream.get("i_stream", 1)
                        if "forward_stream" in state_recovery else 1)
    adjoint_stream_cadence = int(adjoint_stream.get("i_stream", inherited_stride))
    if adjoint_stream_cadence < 1:
        raise ValueError("state_recovery.adjoint_stream.i_stream must be >= 1")
    scalar_metric_weight = rom_schema["scalar_metric_weight"]
    if rom_closure_enabled:
        if objective_statistics == "reference":
            raise ValueError(
                "reference objective corrections require trace_R and scalar variance "
                "payload support; select mean_only explicitly"
            )
        if state_recovery.get("type") != "urans_pod":
            raise ValueError("URANS ROM closure requires state_recovery.type=urans_pod")
        if (rom_schema["basis_forward"], rom_schema["basis_adjoint"]) not in (
            ("forward", "forward"), ("enriched", "enriched")
        ):
            raise ValueError(
                "optimization.solver.rom.closures.urans supports only F:F and E:E"
            )
        # Supported basis family is selected by the Fortran ROM contract.
        # The Python window-statistics peer does not impose an F:F restriction.
        if any(item["type"] == "eddy_viscosity" for item in closure_instances):
            raise ValueError("URANS closure cannot be combined with eddy_viscosity")
        transform_type = rom_schema["basis_transform"]
        if transform_type != "none" or rom_schema["differentiate_basis"]:
            raise ValueError("URANS ROM closure does not support transformed/adaptive bases")
        history_depth = rom_schema["history_depth"]
        if history_depth != 1:
            raise ValueError("URANS ROM currently requires basis.history.depth=1")
        if not np.isfinite(scalar_metric_weight) or scalar_metric_weight <= 0.0:
            raise ValueError("URANS ROM scalar_metric_weight must be finite and positive")

    enabled_scalars = count_enabled_scalars(case)
    include_scalar = enabled_scalars > 0
    if enabled_scalars > 1:
        raise ValueError(
            "POD state recovery currently supports exactly one enabled "
            "scalar in the case."
        )

    dtype_name = str(forward_stream.get("dtype", "double")).strip().lower()
    if dtype_name == "single":
        dtype = np.float32
    elif dtype_name == "double":
        dtype = np.float64
    else:
        raise ValueError(f"Unsupported dtype '{dtype_name}'")

    output_precision = str(
        forward_stream.get("output_precision", "sp")
    ).strip().lower()
    if output_precision in ("sp", "single"):
        mode_output_dtype = np.float32
    elif output_precision in ("dp", "double"):
        mode_output_dtype = np.float64
    else:
        raise ValueError(
            f"Unsupported output_precision '{output_precision}'"
        )

    mode_output_format = str(
        forward_stream.get("output_format", "fld")
    ).strip().lower()
    mode_output_file_name = str(
        forward_stream.get("output_file_name", "POD_modes")
    ).strip()

    window_duration = float(
        averaging.get("window_duration", state_recovery.get("window_duration", 0.0))
    )
    averaging_method = str(
        averaging.get("method", state_recovery.get("averaging_method", "constant"))
    ).strip().lower()
    closure_enabled = as_bool(
        transport.get("fit_eddy_viscosity", state_recovery.get("fit_eddy_viscosity")),
        True,
    )
    closure_regularisation = float(
        transport.get(
            "strain_regularisation",
            state_recovery.get("strain_regularisation", 1.0e-12),
        )
    )
    closure_nut_max = transport.get("nut_max", state_recovery.get("nut_max"))
    closure_field_scale = float(
        transport.get("closure_field_scale", state_recovery.get("closure_field_scale", 1.0))
    )
    scalar_closure = str(
        transport.get(
            "scalar_closure", state_recovery.get("scalar_closure", "flux_least_squares")
        )
    ).lower()
    gammat_regularisation = float(
        transport.get(
            "gammat_regularisation",
            transport.get(
                "strain_regularisation",
                state_recovery.get(
                    "gammat_regularisation",
                    state_recovery.get("strain_regularisation", 1.0e-12),
                ),
            ),
        )
    )
    gammat_max = transport.get("gammat_max", state_recovery.get("gammat_max"))
    gammat_field_scale = float(
        transport.get("gammat_field_scale", state_recovery.get("gammat_field_scale", 1.0))
    )
    turbulent_schmidt = float(
        transport.get("turbulent_schmidt", state_recovery.get("turbulent_schmidt", 0.7))
    )
    closure_inner_product_weight = float(
        transport.get(
            "closure_inner_product_weight",
            state_recovery.get("closure_inner_product_weight", 0.0),
        )
    )
    closure_inner_product_epsilon = float(
        transport.get(
            "closure_inner_product_epsilon",
            state_recovery.get("closure_inner_product_epsilon", 1.0e-12),
        )
    )

    cfg = PODConfig(
        batch_size=int(forward_stream["batch_size"]),
        keep_modes=int(forward_stream["n_modes"]),
        dtype=dtype,
        write_modes=as_bool(forward_stream.get("write_modes")),
        mode_output_dtype=mode_output_dtype,
        mode_output_format=mode_output_format,
        mode_output_file_name=mode_output_file_name,
        include_scalar=include_scalar,
        debug=as_bool(state_recovery.get("debug")),
        window_duration=window_duration,
        averaging_method=averaging_method,
        closure_enabled=closure_enabled,
        closure_regularisation=closure_regularisation,
        closure_nut_max=(
            float(closure_nut_max) if closure_nut_max is not None else None
        ),
        closure_field_scale=closure_field_scale,
        scalar_closure=scalar_closure,
        gammat_regularisation=gammat_regularisation,
        gammat_max=(
            float(gammat_max) if gammat_max is not None else None
        ),
        gammat_field_scale=gammat_field_scale,
        turbulent_schmidt=turbulent_schmidt,
        closure_inner_product_weight=closure_inner_product_weight,
        closure_inner_product_epsilon=closure_inner_product_epsilon,
        rom_closure_enabled=rom_closure_enabled,
        fom_closure_enabled=fom_closure_enabled,
        direct_closure_enabled=direct_closure_enabled,
        rom_mean_enabled=rom_mean_enabled,
        rom_basis_enabled=rom_basis_enabled,
        rom_adjoint_basis=rom_adjoint_basis,
        adjoint_stream_cadence=adjoint_stream_cadence,
        rom_closure_representation="direct",
        rom_objective_statistics=objective_statistics,
        rom_scalar_metric_weight=scalar_metric_weight,
        trajectory_diagnostics_enabled=rom_schema["trajectory_diagnostics_enabled"],
    )
    if cfg.batch_size < 1:
        raise ValueError("batch_size must be at least 1")
    if cfg.keep_modes < 1:
        raise ValueError("n_modes must be at least 1")
    if cfg.scalar_closure not in ("off", "flux_least_squares", "schmidt"):
        raise ValueError("scalar_closure must be off, flux_least_squares, or schmidt")
    if cfg.scalar_closure == "schmidt" and not cfg.closure_enabled:
        raise ValueError("scalar_closure=schmidt requires fit_eddy_viscosity")
    if cfg.turbulent_schmidt <= 0.0:
        raise ValueError("turbulent_schmidt must be positive")
    if cfg.window_duration <= 0.0:
        raise ValueError("window_duration must be positive")
    if cfg.averaging_method not in ("constant", "piecewise_linear"):
        raise ValueError(
            "state_recovery.averaging_method must be constant or piecewise_linear"
        )
    if cfg.closure_inner_product_weight < 0.0:
        raise ValueError("closure_inner_product_weight must be non-negative")
    if cfg.closure_inner_product_epsilon <= 0.0:
        raise ValueError("closure_inner_product_epsilon must be positive")
    return case, cfg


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
    pod = POD(
        comm,
        number_of_modes_to_update=cfg.keep_modes,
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
    mass_fields = [
        np.copy(np.sqrt(bm * weight))
        for weight in cfg.pod_field_weights
    ]
    ioh.copy_fieldlist_to_xi(mass_fields)
    ioh.bm1sqrt[:, :] = np.copy(ioh.xi[:, :])
    return pod, ioh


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
    field_weights: list[float],
) -> None:
    if tcur is not None:
        times.append(float(tcur))

    energy.add(comm, fields, bm, field_weights)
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
            "URANS-POD record-time count "
            f"({len(times)}) does not match coefficient snapshot count "
            f"({n_snaps}); refusing to invent reconstruction times"
        )
    if not np.all(np.isfinite(time_vec)):
        raise ValueError("URANS-POD record times must all be finite")
    if time_vec.size > 1 and np.any(np.diff(time_vec) <= 0.0):
        raise ValueError("URANS-POD record times must be strictly increasing")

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
    rotate_existing: bool,
    file_name: str = "pod_time_coeffs.csv",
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
    rotate_existing: bool,
    file_name: str = "pod_singular_values.csv",
) -> None:
    if comm.Get_rank() != 0:
        return

    path = file_name
    if rotate_existing:
        rotated = rotate_existing_file(path)
        if rotated:
            log(comm, f"archived {path} -> {rotated}")

    mode = "w" if rotate_existing else "a"
    row = singular_value_row(pod, keep_modes, iteration)
    fmt = ["%d", "%.18e"] + ["%.18e"] * keep_modes

    with open(path, mode, encoding="utf-8") as handle:
        if rotate_existing:
            handle.write(singular_value_header(keep_modes) + "\n")
        np.savetxt(
            handle,
            row.reshape(1, -1),
            delimiter=",",
            fmt=fmt,
        )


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
    if closure_enabled or scalar_closure_enabled:
        n_per_mode = 3 + int(include_scalar) + int(closure_enabled) + int(scalar_closure_enabled)
        if n_total % n_per_mode:
            raise ValueError("closure POD field count is not mode-aligned")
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
                include_scalar=cfg.include_scalar,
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
