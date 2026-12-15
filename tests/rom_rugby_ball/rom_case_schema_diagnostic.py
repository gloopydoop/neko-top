#!/usr/bin/env python3
"""Lightweight ROM CASE schema parity checks without launching an MPMD job."""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "python"))
from rom_config_tools import (  # noqa: E402
    SUPPORTED_BASIS_PAIRS,
    SUPPORTED_BASIS_TRANSFORMS,
    derive_rom_basis_pair,
    derive_rom_transform,
    resolve_rom_config,
    validate_rom_closures,
)


def load_case(path: Path) -> dict:
    text = re.sub(r"//.*?$", "", path.read_text(encoding="utf-8"), flags=re.MULTILINE)
    text = re.sub(r",\s*([}\]])", r"\1", text)
    return json.loads(text)


def main() -> None:
    paths = sorted((path for path in (ROOT / "examples").rglob("*.case")
                    if load_case(path).get("optimization", {}).get("solver", {}).get("type")
                    == "rom_mma"))
    assert paths, "no ROM examples found"
    expected_types = {"eddy_viscosity", "memory", "spatial", "urans"}
    seen_closures: set[str] = set()
    for path in paths:
        case = load_case(path)
        solver = case["optimization"]["solver"]
        assert solver["type"] == "rom_mma"
        rom = solver["rom"]
        assert "enabled" not in rom
        assert not {"formulation", "sensitivity_source", "basis_transform",
                    "differentiate_basis", "history_outer_iterations",
                    "substeps", "eddy_viscosity", "memory_closure",
                    "spatial_closure", "urans_closure"}.intersection(rom)
        basis = rom["basis"]
        derive_rom_basis_pair(basis["forward"], basis["adjoint"])
        transform = basis.get("transformation", {"type": "none"})
        assert transform["type"] in SUPPORTED_BASIS_TRANSFORMS
        derive_rom_transform(rom, basis["forward"], basis["adjoint"])
        assert "substeps" in rom.get("time_integration", {"substeps": 1})
        closures = rom.get("closures", [])
        assert isinstance(closures, list)
        types = [entry["type"] for entry in closures]
        assert len(types) == len(set(types)), f"duplicate closure in {path}"
        assert set(types) <= expected_types
        for entry in closures:
            assert "enabled" not in entry
            seen_closures.add(entry["type"])
        recovery = case["state_recovery"]
        assert recovery["type"] in ("pod", "urans_pod")
        if recovery["type"] == "urans_pod":
            assert isinstance(recovery.get("forward_stream"), dict)
            assert isinstance(recovery.get("adjoint_stream", {}), dict)
            assert isinstance(recovery.get("averaging"), dict)
            assert isinstance(recovery.get("turbulent_transport"), dict)
            assert "window_duration" not in recovery
            assert "fit_eddy_viscosity" not in recovery
    assert set(SUPPORTED_BASIS_PAIRS) == {
        ("forward", "forward"), ("forward", "adjoint"),
        ("forward", "enriched"), ("enriched", "enriched"),
    }
    for pair in SUPPORTED_BASIS_PAIRS:
        derive_rom_basis_pair(*pair)
    defaults = resolve_rom_config({})
    assert defaults["basis_forward"] == defaults["basis_adjoint"] == "forward"
    assert defaults["basis_transform"] == "none" and defaults["history_depth"] == 3
    assert defaults["closures"] == [] and defaults["substeps"] == 1
    assert resolve_rom_config({"closures": [{"type": "urans"}]})["history_depth"] == 1
    assert resolve_rom_config({"closures": [{"type": "memory"}]})["history_depth"] == 1
    assert resolve_rom_config({"closures": [{"type": "spatial"}]})["history_depth"] == 1
    independent = resolve_rom_config({
        "basis": {"forward": "enriched", "adjoint": "enriched",
                  "variables": "independent"},
        "closures": [],
    })
    assert independent["basis_variables"] == "independent"
    scaled = resolve_rom_config({
        "basis": {"forward": "enriched", "adjoint": "enriched",
                  "scale_forward_adjoint_modes": True},
        "closures": [],
    })
    assert scaled["scale_forward_adjoint_modes"]
    assert scaled["sensitivity_source"] == "projected_adjoint"
    projected_memory = resolve_rom_config({
        "basis": {"forward": "forward", "adjoint": "enriched"},
        "closures": [{"type": "memory", "use_history": False,
                      "project_adjoint_closure": True}],
    })
    assert projected_memory["sensitivity_source"] == "projected_adjoint"
    for transform_type in SUPPORTED_BASIS_TRANSFORMS:
        resolved = resolve_rom_config({"basis": {"transformation": {"type": transform_type}}})
        assert resolved["basis_transform"] == transform_type
    assert "memory" in seen_closures and "urans" in seen_closures
    invalid_rom_configs = (
        {"enabled": True},
        {"basis_transform": "none"},
        {"memory_closure": {"enabled": False}},
        {"history_outer_iterations": 3},
        {"unknown_setting": 1},
        {"basis": {"forward": 1}},
        {"basis": {"forward": "Forward"}},
        {"basis": {"transformation": {"type": "none", "differentiate": False}}},
        {"basis": {"transformation": {"differentiate": "true"}}},
        {"dealias": "false"},
        {"closures": [{"type": "memory", "use_history": "true"}]},
        {"closures": [{"type": "memory"}],
         "basis": {"history": {"depth": 2}}},
        {"closures": [{"type": "urans"}],
         "basis": {"transformation": {"type": "algebraic"}}},
        {"basis": {"projection": {"solver": {"iterations": 2}}}},
        {"basis": {"forward": "forward", "adjoint": "forward",
                    "variables": "independent"}},
        {"basis": {"forward": "enriched", "adjoint": "enriched",
                    "variables": "independent"},
         "closures": [{"type": "memory"}]},
        {"basis": {"forward": "enriched", "adjoint": "enriched",
                    "scale_forward_adjoint_modes": True,
                    "transformation": {"type": "algebraic"}}},
        {"basis": {"forward": "enriched", "adjoint": "enriched",
                    "scale_forward_adjoint_modes": True},
         "closures": [{"type": "spatial"}]},
        {"basis": {"forward": "forward", "adjoint": "enriched"},
         "closures": [{"type": "memory", "project_adjoint_closure": True}]},
        {"output": {"trajectory": {"fields": "false"}}},
        {"validation": {"full_order": "true"}},
        {"diagnostics": {"audit": "false"}},
        {"lift": {"source": {"unexpected": "object"}}},
        {"time_integration": {"substeps": 0}},
    )
    for invalid in invalid_rom_configs:
        try:
            resolve_rom_config(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid ROM config accepted: {invalid}")
    for invalid in ({"type": "algebraic", "differentiate": "true"},
                    {"type": "unknown"}, {"type": "none", "tau": -1.0}):
        try:
            derive_rom_transform(
                {"basis": {"transformation": invalid}}, "forward", "forward"
            )
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid transformation accepted: {invalid}")
    closure_examples = (
        [{"type": "eddy_viscosity", "mode": "fixed", "ratio": 2.0}],
        [{"type": "eddy_viscosity", "mode": "fixed", "ratio": 2.0,
          "include_in_objective": False}],
        [{"type": "eddy_viscosity", "mode": "fixed", "ratio": 2.0,
          "include_in_objective": True}],
        [{"type": "eddy_viscosity", "mode": "fit", "max_ratio": 20.0,
          "include_in_objective": True}],
        [{"type": "memory", "tau": 0.1, "relative_ridge": 0.01,
          "use_history": True}],
        [{"type": "spatial", "relative_cutoff": 0.0}],
        [{"type": "urans"}],
    )
    assert [validate_rom_closures(value)[0]["type"] for value in closure_examples] == [
        "eddy_viscosity", "eddy_viscosity", "eddy_viscosity", "eddy_viscosity",
        "memory", "spatial", "urans"
    ]
    fixed_objective = validate_rom_closures([
        {"type": "eddy_viscosity", "mode": "fixed", "ratio": 2.0,
         "include_in_objective": True}
    ])[0]
    assert fixed_objective["include_in_objective"] is True
    repeated_fixed = validate_rom_closures([
        {"type": "eddy_viscosity", "mode": "fixed", "ratio": 0.1,
         "include_in_objective": False},
        {"type": "eddy_viscosity", "mode": "fixed", "ratio": 0.2,
         "include_in_objective": False},
    ])
    assert [item["ratio"] for item in repeated_fixed] == [0.1, 0.2]
    repeated_resolved = resolve_rom_config({"closures": repeated_fixed})
    assert [item["ratio"] for item in repeated_resolved["closures"]] == [0.1, 0.2]
    for invalid, expected_path in (
        ([{"type": "memory", "tau": "0.1"}],
         "optimization.solver.rom.closures[0].tau"),
        ([{"type": "eddy_viscosity", "mode": "fixed"}],
         "optimization.solver.rom.closures[0].ratio"),
    ):
        try:
            validate_rom_closures(invalid)
        except ValueError as exc:
            assert expected_path in str(exc), str(exc)
        else:
            raise AssertionError(f"invalid closure accepted: {invalid}")
    try:
        resolve_rom_config({
            "closures": [{"type": "memory"}],
            "basis": {"forward": "forward", "adjoint": "enriched"},
        })
    except ValueError as exc:
        assert "optimization.solver.rom.closures[0]" in str(exc), str(exc)
    else:
        raise AssertionError("memory closure accepted with an unsupported F:E basis")
    for invalid in (
        [{"type": "eddy_viscosity", "mode": "fit", "ratio": 2.0}],
        [{"type": "eddy_viscosity", "mode": "fixed", "ratio": "2.0"}],
        [{"type": "memory", "enabled": True}],
        [{"type": "urans"}, {"type": "spatial"}],
        [{"type": "eddy_viscosity", "mode": "fixed", "ratio": 0.1},
         {"type": "eddy_viscosity", "mode": "fixed", "ratio": 0.2}],
        [{"type": "eddy_viscosity", "mode": "fit", "max_ratio": 10.0,
         "include_in_objective": False},
         {"type": "eddy_viscosity", "mode": "fit", "max_ratio": 20.0,
         "include_in_objective": False}],
        [{"type": "spatial"}, {"type": "spatial"}],
    ):
        try:
            validate_rom_closures(invalid)
        except ValueError:
            pass
        else:
            raise AssertionError(f"invalid closure configuration accepted: {invalid}")
    print(f"PASS: canonical ROM CASE schema in {len(paths)} examples; "
          f"closures exercised: {', '.join(sorted(seen_closures))}")


if __name__ == "__main__":
    main()
