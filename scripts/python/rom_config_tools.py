"""Small, dependency-free ROM basis-pair configuration helpers."""

from __future__ import annotations

import math
from collections.abc import Mapping


SUPPORTED_BASIS_PAIRS = (
    ("forward", "forward"),
    ("forward", "adjoint"),
    ("forward", "enriched"),
    ("enriched", "enriched"),
)
SUPPORTED_BASIS_TRANSFORMS = ("none", "algebraic", "projected", "vector_potential")
ROM_CLOSURE_FIELDS = {
    "eddy_viscosity": {"type", "mode", "ratio", "max_ratio", "include_in_objective"},
    "memory": {"type", "tau", "relative_ridge", "use_history",
                "project_adjoint_closure"},
    "spatial": {"type", "relative_cutoff"},
    "urans": {"type", "objective_statistics"},
}


def validate_rom_closures(value: object) -> list[dict]:
    """Validate and resolve the canonical list of active ROM closures.

    Preserve instances in CASE order: closures with the same mathematical type
    can have independent parameters. Specialized closure capabilities that the
    current Python recovery path cannot compose remain rejected below.
    """

    if not isinstance(value, list):
        raise ValueError("optimization.solver.rom.closures must be an array")
    resolved: list[dict] = []

    def number(
        item: Mapping, path: str, key: str, default: float | None = None
    ) -> float:
        raw = item.get(key, default)
        if raw is None and key not in item:
            raise ValueError(f"{path}.{key} is required")
        if isinstance(raw, bool) or not isinstance(raw, (int, float)):
            raise ValueError(f"{path}.{key} must be a finite number")
        try:
            result = float(raw)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{path}.{key} must be a finite number") from exc
        if not math.isfinite(result):
            raise ValueError(f"{path}.{key} must be a finite number")
        return result

    for index, entry in enumerate(value):
        path = f"optimization.solver.rom.closures[{index}]"
        if not isinstance(entry, dict) or not isinstance(entry.get("type"), str):
            raise ValueError(f"{path}.type must be a string")
        kind = entry["type"].strip()
        if kind not in ROM_CLOSURE_FIELDS:
            raise ValueError(f"{path}.type has unsupported value {kind!r}")
        unknown = set(entry) - ROM_CLOSURE_FIELDS[kind]
        if unknown:
            raise ValueError(f"unsupported {path} fields: {sorted(unknown)}")
        item = dict(entry)
        if kind == "eddy_viscosity":
            mode = item.get("mode")
            if mode not in ("fixed", "fit"):
                raise ValueError(f"{path}.mode must be fixed or fit")
            if mode == "fixed":
                if "max_ratio" in item:
                    raise ValueError(f"{path} fixed mode accepts ratio and include_in_objective")
                ratio = number(item, path, "ratio")
                if ratio < 0:
                    raise ValueError(f"{path}.ratio must be nonnegative")
            else:
                if "ratio" in item:
                    raise ValueError(f"{path} fit mode does not accept ratio; use max_ratio")
                maximum = number(item, path, "max_ratio", 20.0)
                if maximum <= 0:
                    raise ValueError(f"{path}.max_ratio must be positive")
            if "include_in_objective" in item and not isinstance(item["include_in_objective"], bool):
                raise ValueError(f"{path}.include_in_objective must be a JSON boolean")
        elif kind == "memory":
            if number(item, path, "tau", 0.1) <= 0:
                raise ValueError(f"{path}.tau must be positive")
            if number(item, path, "relative_ridge", 0.01) < 0:
                raise ValueError(f"{path}.relative_ridge must be nonnegative")
            if "use_history" in item and not isinstance(item["use_history"], bool):
                raise ValueError(f"{path}.use_history must be a JSON boolean")
            if ("project_adjoint_closure" in item and
                    not isinstance(item["project_adjoint_closure"], bool)):
                raise ValueError(f"{path}.project_adjoint_closure must be a JSON boolean")
            if item.get("project_adjoint_closure", False) and item.get("use_history", True):
                raise ValueError(
                    f"{path}.project_adjoint_closure requires use_history=false"
                )
        elif kind == "spatial":
            if number(item, path, "relative_cutoff", 0.0) < 0:
                raise ValueError(f"{path}.relative_cutoff must be nonnegative")
        elif kind == "urans":
            statistics = item.get("objective_statistics", "mean_only")
            if statistics not in ("mean_only", "reference"):
                raise ValueError(f"{path}.objective_statistics must be mean_only or reference")
            item["objective_statistics"] = statistics
        resolved.append(item)

    active = {item["type"] for item in resolved}
    if len(active) > 1:
        raise ValueError(
            "optimization.solver.rom.closures has unsupported combination: "
            + ", ".join(sorted(active))
        )
    by_type: dict[str, list[dict]] = {}
    for item in resolved:
        by_type.setdefault(item["type"], []).append(item)
    for kind, instances in by_type.items():
        if len(instances) < 2:
            continue
        # The Python recovery peer currently has no instance-indexed streams
        # for these stateful/specialized closures. Plain fixed eddy-viscosity
        # corrections with no objective contribution are additive reduced
        # operators and need no Python-side closure payload.
        if kind != "eddy_viscosity" or any(
            item["mode"] != "fixed" or item.get("include_in_objective", True)
            for item in instances
        ):
            raise ValueError(
                "optimization.solver.rom.closures currently supports repeated "
                "instances only for fixed eddy_viscosity with "
                "include_in_objective=false"
            )
    return resolved


def _closure_instances(closures: list[dict], kind: str) -> list[dict]:
    return [item for item in closures if item["type"] == kind]


def derive_rom_basis_pair(forward: str, adjoint: str) -> tuple[str, str]:
    """Derive the existing ROM implementation from public basis names."""

    pair = (str(forward).strip(), str(adjoint).strip())
    implementation = {
        ("forward", "forward"): ("forward_galerkin", "exact_galerkin"),
        ("forward", "adjoint"): ("separate_pod", "projected_adjoint"),
        ("forward", "enriched"): (
            "forward_enriched_adjoint", "projected_adjoint"
        ),
        ("enriched", "enriched"): ("enriched_galerkin", "exact_galerkin"),
    }
    if pair not in implementation:
        supported = ", ".join(
            f"({left},{right})" for left, right in SUPPORTED_BASIS_PAIRS
        )
        raise ValueError(
            f"unsupported ROM basis pair ({pair[0]},{pair[1]}); "
            f"supported pairs are {supported}"
        )
    return implementation[pair]


def derive_rom_transform(
    rom_cfg: dict, forward: str, adjoint: str
) -> tuple[str, float, bool, str]:
    """Validate the two ROM mode/sensitivity choices and derive the source.

    Forward/adjoint space selection is handled independently by
    :func:`derive_rom_basis_pair`. This helper keeps transformed-POD source and
    legacy sensitivity variants out of the public configuration.
    """

    removed = {
        "basis_transform_model", "algebraic_sensitivity", "basis_pod_source",
        "formulation", "sensitivity_source", "rank_forward", "rank_adjoint",
        "rank_enriched", "rank_total_max",
    }.intersection(rom_cfg)
    if removed:
        raise ValueError(
            "removed ROM options: " + ", ".join(sorted(removed))
            + "; use basis.forward, basis.adjoint, state_recovery.n_modes, "
            "optimization.solver.rom.basis.transformation.type and "
            "optimization.solver.rom.basis.transformation.differentiate"
        )
    basis = rom_cfg.get("basis", {})
    if not isinstance(basis, dict):
        raise ValueError("optimization.solver.rom.basis must be an object")
    transform_cfg = basis.get("transformation", {})
    if not isinstance(transform_cfg, dict):
        raise ValueError("optimization.solver.rom.basis.transformation must be an object")
    allowed = {"type", "tau", "differentiate"}
    unknown = set(transform_cfg) - allowed
    if unknown:
        raise ValueError(f"unsupported basis.transformation fields: {sorted(unknown)}")
    transform_value = transform_cfg.get("type", "none")
    if not isinstance(transform_value, str):
        raise ValueError("optimization.solver.rom.basis.transformation.type must be a string")
    transform = transform_value.strip()
    if transform not in SUPPORTED_BASIS_TRANSFORMS:
        raise ValueError(
            "optimization.solver.rom.basis.transformation.type must be one of "
            "none, algebraic, projected, vector_potential"
        )
    if transform == "none" and ("tau" in transform_cfg or "differentiate" in transform_cfg):
        raise ValueError(
            "optimization.solver.rom.basis.transformation accepts only type "
            "when type is 'none'; tau and differentiate apply to adaptive transforms"
        )
    tau_raw = transform_cfg.get("tau", 1.0)
    if isinstance(tau_raw, bool) or not isinstance(tau_raw, (int, float)):
        raise ValueError("basis.transformation.tau must be finite and nonnegative")
    tau = float(tau_raw)
    if not math.isfinite(tau) or tau < 0.0:
        raise ValueError(
            "optimization.solver.rom.basis.transformation.tau must be finite and nonnegative"
        )
    differentiate = transform_cfg.get("differentiate", False)
    if not isinstance(differentiate, bool):
        raise ValueError("basis.transformation.differentiate must be a JSON boolean")

    pair = (str(forward).strip(), str(adjoint).strip())
    _, sensitivity = derive_rom_basis_pair(*pair)
    if transform == "projected" and pair != ("forward", "forward"):
        raise ValueError(
            "projected basis transformation currently requires forward:forward"
        )
    if transform == "algebraic":
        if differentiate:
            sensitivity = "exact_algebraic"
        elif pair in (("forward", "forward"), ("enriched", "enriched")):
            sensitivity = "lagged_basis"
    elif transform == "vector_potential":
        if differentiate:
            sensitivity = "exact_galerkin"
        elif pair in (("forward", "forward"), ("enriched", "enriched")):
            sensitivity = "lagged_basis"
    elif transform == "projected" and differentiate:
        # Always differentiate the forward Galerkin objective with its
        # consistent adjoint. Independent adjoint spaces remain diagnostic.
        sensitivity = "exact_galerkin"
    return transform, tau, differentiate, sensitivity


def resolve_rom_config(rom_cfg: object) -> dict:
    """Resolve shared ROM schema values consumed by POD and URANS peers."""

    if not isinstance(rom_cfg, dict):
        raise ValueError("optimization.solver.rom must be an object")
    allowed = {
        "inner_iterations", "dealias", "basis", "adjoint", "time_integration", "closures",
        "validation", "output", "diagnostics", "lift",
    }
    unknown = set(rom_cfg) - allowed
    if unknown:
        raise ValueError(f"unsupported optimization.solver.rom fields: {sorted(unknown)}")
    if "dealias" in rom_cfg and not isinstance(rom_cfg["dealias"], bool):
        raise ValueError("optimization.solver.rom.dealias must be a JSON boolean")
    inner_iterations = rom_cfg.get("inner_iterations", 3)
    if (isinstance(inner_iterations, bool) or not isinstance(inner_iterations, int) or
            inner_iterations < 0):
        raise ValueError(
            "optimization.solver.rom.inner_iterations must be a nonnegative integer"
        )
    closures = validate_rom_closures(rom_cfg.get("closures", []))

    def closure_path(kind: str) -> str:
        for index, entry in enumerate(rom_cfg.get("closures", [])):
            if isinstance(entry, dict) and entry.get("type", "").strip() == kind:
                return f"optimization.solver.rom.closures[{index}]"
        return "optimization.solver.rom.closures"

    basis = rom_cfg.get("basis", {})
    if not isinstance(basis, dict):
        raise ValueError("optimization.solver.rom.basis must be an object")
    basis_allowed = {
        "forward", "adjoint", "forward_modes", "adjoint_modes", "history",
        "transformation", "projection", "scalar_metric_weight", "variables",
        "scale_forward_adjoint_modes",
    }
    extra = set(basis) - basis_allowed
    if extra:
        raise ValueError(f"unsupported optimization.solver.rom.basis fields: {sorted(extra)}")
    for key in ("forward_modes", "adjoint_modes"):
        value = basis.get(key, 0)
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError(f"optimization.solver.rom.basis.{key} must be a nonnegative integer")
    forward_value = basis.get("forward", "forward")
    adjoint_value = basis.get("adjoint", "forward")
    if not isinstance(forward_value, str):
        raise ValueError("optimization.solver.rom.basis.forward must be a string")
    if not isinstance(adjoint_value, str):
        raise ValueError("optimization.solver.rom.basis.adjoint must be a string")
    forward = forward_value.strip()
    adjoint = adjoint_value.strip()
    formulation, sensitivity = derive_rom_basis_pair(forward, adjoint)
    basis_variables = basis.get("variables", "coupled")
    scale_forward_adjoint_modes = basis.get("scale_forward_adjoint_modes", False)
    if not isinstance(scale_forward_adjoint_modes, bool):
        raise ValueError("basis.scale_forward_adjoint_modes must be a JSON boolean")
    if scale_forward_adjoint_modes:
        if (forward, adjoint) != ("enriched", "enriched"):
            raise ValueError("basis.scale_forward_adjoint_modes requires E:E")
        if basis_variables != "coupled":
            raise ValueError("scaled E:E requires coupled velocity/scalar bases")
    if basis_variables not in ("coupled", "independent"):
        raise ValueError("optimization.solver.rom.basis.variables must be coupled or independent")
    if basis_variables == "independent":
        if (forward, adjoint) != ("enriched", "enriched"):
            raise ValueError("basis.variables=independent currently requires basis.forward=adjoint=enriched")
        if float(basis.get("scalar_metric_weight", 1.0)) != 1.0:
            raise ValueError("basis.variables=independent requires scalar_metric_weight=1")
        if basis.get("forward_modes", 0) or basis.get("adjoint_modes", 0):
            raise ValueError("basis.variables=independent does not support family rank caps")
        if closures:
            raise ValueError("basis.variables=independent currently supports the unclosed model only")
    transform, tau, differentiate, sensitivity = derive_rom_transform(
        rom_cfg, forward, adjoint
    )
    if scale_forward_adjoint_modes:
        if transform != "none" or differentiate:
            raise ValueError("scaled E:E requires fixed POD bases")
        if {item["type"] for item in closures} & {"urans", "spatial"}:
            raise ValueError("scaled E:E does not support URANS or spatial closures")
        sensitivity = "projected_adjoint"
    history = basis.get("history", {})
    if not isinstance(history, dict):
        raise ValueError("optimization.solver.rom.basis.history must be an object")
    if set(history) - {"type", "depth", "forgetting_factor", "forward_rank", "adjoint_rank"}:
        raise ValueError(
            "unsupported optimization.solver.rom.basis.history fields at "
            "optimization.solver.rom.basis.history"
        )
    history_type = history.get("type", "fixed_depth")
    if not isinstance(history_type, str):
        raise ValueError("optimization.solver.rom.basis.history.type must be a string")
    if history_type not in ("fixed_depth", "exponential"):
        raise ValueError(
            "optimization.solver.rom.basis.history.type must be fixed_depth or exponential"
        )
    if "forgetting_factor" in history:
        factor = history["forgetting_factor"]
        if (isinstance(factor, bool) or not isinstance(factor, (int, float)) or
                not math.isfinite(float(factor)) or not 0.0 <= float(factor) <= 1.0):
            raise ValueError("basis.history.forgetting_factor must be finite and in [0, 1]")
    closure_types = {item["type"] for item in closures}
    projected_memory = any(
        item["type"] == "memory" and item.get("project_adjoint_closure", False)
        for item in closures
    )
    if projected_memory:
        allowed_projected_pairs = {
            ("forward", "adjoint"), ("forward", "enriched")
        }
        if scale_forward_adjoint_modes:
            allowed_projected_pairs.add(("enriched", "enriched"))
        if (forward, adjoint) not in allowed_projected_pairs:
            raise ValueError(
                "projected memory residual closure requires F:A, F:E, or scaled E:E"
            )
        if transform != "none" or differentiate:
            raise ValueError("projected memory residual closure requires a fixed basis")
        if sensitivity != "projected_adjoint":
            raise ValueError("projected memory residual closure requires projected-adjoint sensitivity")
    default_depth = 1 if closure_types & {"urans", "memory", "spatial"} else 3
    depth = history.get("depth", default_depth)
    if isinstance(depth, bool) or not isinstance(depth, int) or depth < 1:
        raise ValueError("basis.history.depth must be a positive integer")
    if "memory" in closure_types or "spatial" in closure_types:
        closure = next(kind for kind in ("memory", "spatial") if kind in closure_types)
        path = closure_path(closure)
        valid_memory_projected = closure == "memory" and projected_memory
        if valid_memory_projected:
            valid_pair = (forward, adjoint) in allowed_projected_pairs
        else:
            valid_pair = (forward, adjoint) in (("forward", "forward"),
                                                ("enriched", "enriched"))
        if not valid_pair:
            raise ValueError(
                f"{path} ({closure}) supports only F:F and E:E"
            )
        if transform != "none" or differentiate:
            raise ValueError(
                f"{path} ({closure}) requires a fixed basis with "
                "basis.transformation.differentiate=false"
            )
        if depth != 1:
            raise ValueError(
                f"{path} ({closure}) requires "
                "optimization.solver.rom.basis.history.depth=1"
            )
    for eddy in _closure_instances(closures, "eddy_viscosity"):
        active = eddy["mode"] == "fit" or eddy.get("ratio", 0.0) != 0.0
        if active and transform != "none":
            raise ValueError(
                f"{closure_path('eddy_viscosity')} requires a fixed basis "
                "(optimization.solver.rom.basis.transformation.type=none)"
            )
    if "urans" in closure_types:
        path = closure_path("urans")
        if (forward, adjoint) not in (("forward", "forward"),
                                      ("enriched", "enriched")):
            raise ValueError(
                f"{path} (urans) supports only F:F and E:E"
            )
        if transform != "none" or differentiate:
            raise ValueError(
                f"{path} (urans) requires a fixed basis "
                "(optimization.solver.rom.basis.transformation.type=none)"
            )
        if depth != 1:
            raise ValueError(
                f"{path} (urans) requires "
                "optimization.solver.rom.basis.history.depth=1"
            )
    projection = basis.get("projection", {})
    if not isinstance(projection, dict):
        raise ValueError("optimization.solver.rom.basis.projection must be an object")
    unknown_projection = set(projection) - {"type", "tolerance", "strict", "solver"}
    if unknown_projection:
        raise ValueError(
            "unsupported optimization.solver.rom.basis.projection fields: "
            f"{sorted(unknown_projection)}"
        )
    projection_type = projection.get("type", "pressure")
    valid_projection_types = (
        "pressure", "direct_pod", "direct", "none", "legacy", "velocity_inlet_xmin"
    )
    if not isinstance(projection_type, str) or projection_type not in valid_projection_types:
        raise ValueError(
            "optimization.solver.rom.basis.projection.type must be one of "
            + ", ".join(valid_projection_types)
        )
    if basis_variables == "independent" and projection_type not in (
        "pressure", "legacy", "velocity_inlet_xmin", "direct_pod", "direct", "none"
    ):
        raise ValueError("unsupported independent basis projection")
    if "strict" in projection and not isinstance(projection["strict"], bool):
        raise ValueError("optimization.solver.rom.basis.projection.strict must be a JSON boolean")
    projection_tolerance = projection.get("tolerance", 1.0e-8)
    if (isinstance(projection_tolerance, bool) or
            not isinstance(projection_tolerance, (int, float)) or
            not math.isfinite(float(projection_tolerance)) or projection_tolerance <= 0.0):
        raise ValueError(
            "optimization.solver.rom.basis.projection.tolerance must be finite and positive"
        )
    projection_solver = projection.get("solver", {})
    if not isinstance(projection_solver, dict):
        raise ValueError("optimization.solver.rom.basis.projection.solver must be an object")
    projection_solver_allowed = {
        "absolute_tolerance", "relative_tolerance", "max_iterations", "outer_iterations"
    }
    if set(projection_solver) - projection_solver_allowed:
        raise ValueError(
            "unsupported optimization.solver.rom.basis.projection.solver fields: "
            f"{sorted(set(projection_solver) - projection_solver_allowed)}"
        )
    for key in ("absolute_tolerance", "relative_tolerance"):
        value = projection_solver.get(key)
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, (int, float)) or
            not math.isfinite(float(value)) or value < 0.0
        ):
            raise ValueError(
                f"optimization.solver.rom.basis.projection.solver.{key} "
                "must be finite and nonnegative"
            )
    for key in ("max_iterations", "outer_iterations"):
        value = projection_solver.get(key)
        if value is not None and (isinstance(value, bool) or not isinstance(value, int) or value < 1):
            raise ValueError(
                f"optimization.solver.rom.basis.projection.solver.{key} must be positive"
            )
    for key, predicate, description in (
        ("scalar_metric_weight", lambda value: value > 0.0, "finite and positive"),
    ):
        value = basis.get(key)
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, (int, float)) or
            not math.isfinite(float(value)) or not predicate(float(value))
        ):
            raise ValueError(
                f"optimization.solver.rom.basis.{key} must be {description}"
            )
    time_integration = rom_cfg.get("time_integration", {})
    if not isinstance(time_integration, dict) or set(time_integration) - {"substeps"}:
        raise ValueError("time_integration supports only substeps")
    substeps = time_integration.get("substeps", 1)
    if isinstance(substeps, bool) or not isinstance(substeps, int) or substeps < 1:
        raise ValueError("time_integration.substeps must be a positive integer")
    section_fields = {
        "adjoint": {"forward_state_modes"},
        "validation": {"full_order", "objective_tolerance", "gradient_tolerance"},
        "diagnostics": {"audit", "audit_exact_algebraic", "projection_file"},
        "lift": {"source"},
    }
    sections = {}
    for section, fields in section_fields.items():
        item = rom_cfg.get(section, {})
        if not isinstance(item, dict):
            raise ValueError(f"optimization.solver.rom.{section} must be an object")
        unknown_fields = set(item) - fields
        if unknown_fields:
            raise ValueError(
                f"unsupported optimization.solver.rom.{section} fields: "
                f"{sorted(unknown_fields)}"
            )
        sections[section] = item
    for section, fields in (
        ("validation", ("full_order",)),
        ("diagnostics", ("audit", "audit_exact_algebraic")),
    ):
        for key in fields:
            value = sections[section].get(key)
            if value is not None and not isinstance(value, bool):
                raise ValueError(
                    f"optimization.solver.rom.{section}.{key} must be a JSON boolean"
                )
    forward_state_modes = sections["adjoint"].get("forward_state_modes", 0)
    if (isinstance(forward_state_modes, bool) or
            not isinstance(forward_state_modes, int) or forward_state_modes < 0):
        raise ValueError(
            "optimization.solver.rom.adjoint.forward_state_modes must be a nonnegative integer"
        )
    for key in ("objective_tolerance", "gradient_tolerance"):
        value = sections["validation"].get(key)
        if value is not None and (
            isinstance(value, bool) or not isinstance(value, (int, float)) or
            not math.isfinite(float(value)) or value <= 0.0
        ):
            raise ValueError(
                f"optimization.solver.rom.validation.{key} must be finite and positive"
            )
    if "source" in sections["lift"]:
        source = sections["lift"]["source"]
        if not isinstance(source, str) or source not in (
            "initial_velocity", "reference_velocity"
        ):
            raise ValueError(
                "optimization.solver.rom.lift.source must be initial_velocity or reference_velocity"
            )
    output = rom_cfg.get("output", {})
    if not isinstance(output, dict) or set(output) - {
        "enabled", "trajectory", "reduced_system", "trajectory_diagnostics"
    }:
        raise ValueError("optimization.solver.rom.output has unsupported settings")
    trajectory = output.get("trajectory", {})
    reduced = output.get("reduced_system", {})
    trajectory_diagnostics = output.get("trajectory_diagnostics", {})
    if not isinstance(trajectory, dict) or set(trajectory) - {"fields", "interval"}:
        raise ValueError("optimization.solver.rom.output.trajectory has unsupported settings")
    if not isinstance(reduced, dict) or set(reduced) - {"enabled", "directory"}:
        raise ValueError("optimization.solver.rom.output.reduced_system has unsupported settings")
    if (not isinstance(trajectory_diagnostics, dict)
            or set(trajectory_diagnostics) - {"enabled"}):
        raise ValueError(
            "optimization.solver.rom.output.trajectory_diagnostics has unsupported settings"
        )
    for key, value in (
        ("enabled", output.get("enabled")),
        ("trajectory.fields", trajectory.get("fields")),
        ("reduced_system.enabled", reduced.get("enabled")),
        ("trajectory_diagnostics.enabled", trajectory_diagnostics.get("enabled")),
    ):
        if value is not None and not isinstance(value, bool):
            raise ValueError(f"optimization.solver.rom.output.{key} must be a JSON boolean")
    if "interval" in trajectory:
        value = trajectory["interval"]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(float(value)) or value <= 0.0:
            raise ValueError(
                "optimization.solver.rom.output.trajectory.interval must be finite and positive"
            )
    if "directory" in reduced and not isinstance(reduced["directory"], str):
        raise ValueError("optimization.solver.rom.output.reduced_system.directory must be a string")
    trajectory_diagnostics_enabled = bool(trajectory_diagnostics.get("enabled", False))
    if trajectory_diagnostics_enabled:
        if not bool(output.get("enabled", True)):
            raise ValueError(
                "trajectory diagnostics require optimization.solver.rom.output.enabled=true"
            )
        if not bool(reduced.get("enabled", False)):
            raise ValueError(
                "trajectory diagnostics require output.reduced_system.enabled=true "
                "to provide the active physical basis shards"
            )
        if basis_variables == "independent":
            raise ValueError(
                "trajectory diagnostics currently require coupled POD variables"
            )
    return {
        "closures": closures,
        "basis_forward": forward,
        "basis_adjoint": adjoint,
        "basis_variables": basis_variables,
        "scale_forward_adjoint_modes": scale_forward_adjoint_modes,
        "formulation": formulation,
        "sensitivity_source": sensitivity,
        "basis_transform": transform,
        "basis_transform_tau": tau,
        "differentiate_basis": differentiate,
        "history_type": history_type,
        "history_depth": depth,
        "substeps": substeps,
        "history_forgetting_factor": float(history.get("forgetting_factor", 0.7)),
        "projection_type": projection_type,
        "scalar_metric_weight": float(basis.get("scalar_metric_weight", 1.0)),
        "inner_iterations": inner_iterations,
        "sections": sections,
        "output": output,
        "trajectory_diagnostics_enabled": trajectory_diagnostics_enabled,
    }
