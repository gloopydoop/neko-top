#!/usr/bin/env python3
"""Exercise Python CASE resolution without importing streaming runtimes."""

from __future__ import annotations

import copy
import json
import re
import sys
import tempfile
import types
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "python"))


def install_import_stubs() -> None:
    mpi = types.ModuleType("mpi4py")
    mpi.MPI = types.SimpleNamespace(Comm=object, SUM=0, COMM_SELF=None)
    sys.modules["mpi4py"] = mpi
    modules = {
        "pysemtools.datatypes.msh": {"Mesh": object},
        "pysemtools.io.adios2.stream": {"DataStreamer": object},
        "pysemtools.io.hdf.vtkhdf": {"VTKHDFFile": object},
        "pysemtools.io.utils": {"get_fld_from_ndarray": lambda *args: None},
        "pysemtools.io.wrappers": {"write_data": lambda *args, **kwargs: None},
        "pysemtools.rom.io_help": {"IoHelp": object},
        "pysemtools.rom.pod": {"POD": object},
    }
    for name, attributes in modules.items():
        module = types.ModuleType(name)
        for key, value in attributes.items():
            setattr(module, key, value)
        sys.modules[name] = module


def load_case(path: Path) -> dict:
    text = re.sub(r"//.*?$", "", path.read_text(encoding="utf-8"), flags=re.MULTILINE)
    text = re.sub(r",\s*([}\]])", r"\1", text)
    return json.loads(text)


def main() -> None:
    install_import_stubs()
    from pod_state_recover_tools import load_pod_config
    from urans_pod_state_recover_tools import load_pod_config as load_urans_config

    examples = ROOT / "examples"
    pod_cases = (
        examples / "ROM_rugby_ball/ROM_rugby_ball.case",
        examples / "ROM_low_Re_mini_separate_pod/ROM_low_Re_mini_separate_pod.case",
        examples / "ROM_closure/ROM_closure.case",
    )
    for path in pod_cases:
        _, cfg = load_pod_config(str(path))
        assert cfg.basis_forward in ("forward", "enriched")
        assert cfg.basis_adjoint in ("forward", "adjoint", "enriched")

    # History ranks must be actual JSON integers within the recovered stream
    # rank; coercible strings and integer-valued floats are invalid.
    history_case = load_case(pod_cases[0])
    for bad_rank in ("4", 4.0, history_case["state_recovery"]["forward_stream"]["n_modes"] + 1):
        invalid = copy.deepcopy(history_case)
        invalid["optimization"]["solver"]["rom"]["basis"]["history"]["forward_rank"] = bad_rank
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "invalid_history.case"
            path.write_text(json.dumps(invalid), encoding="utf-8")
            try:
                load_pod_config(str(path))
            except ValueError:
                pass
            else:
                raise AssertionError(f"invalid history rank was accepted: {bad_rank!r}")

    urans_path = examples / "ROM_low_Re_mini/ROM_low_Re_mini.case"
    _, urans = load_urans_config(str(urans_path))
    assert urans.rom_basis_enabled and urans.rom_closure_enabled
    assert urans.rom_objective_statistics == "mean_only"
    assert urans.adjoint_stream_cadence == 80
    assert urans.window_duration == 0.05
    assert urans.averaging_method == "constant"
    assert urans.closure_regularisation == 1.0e-8
    assert urans.closure_nut_max == 1.0

    # Window-averaged URANS-POD recovery is independent of whether the ROM
    # requests turbulent transport closure fields.
    closure_free_urans = load_case(urans_path)
    closure_free_urans["optimization"]["solver"]["rom"]["closures"] = []
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "closure_free_urans.case"
        path.write_text(json.dumps(closure_free_urans), encoding="utf-8")
        _, cfg = load_urans_config(str(path))
        assert cfg.rom_basis_enabled and not cfg.rom_closure_enabled
        assert not cfg.direct_closure_enabled and cfg.rom_mean_enabled
        assert cfg.rom_objective_statistics == "mean_only"
        assert cfg.window_duration == 0.05 and cfg.averaging_method == "constant"

    invalid_urans = load_case(urans_path)
    invalid_urans["state_recovery"]["turbulent_transport"]["unknown"] = True
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "invalid_urans.case"
        path.write_text(json.dumps(invalid_urans), encoding="utf-8")
        try:
            load_urans_config(str(path))
        except ValueError:
            pass
        else:
            raise AssertionError("unknown URANS turbulent-transport setting was accepted")

    # An ordinary non-ROM POD case retains the previous flat recovery inputs.
    ordinary = load_case(pod_cases[0])
    ordinary["optimization"]["solver"]["type"] = "mma"
    ordinary["optimization"]["solver"].pop("rom", None)
    stream = ordinary["state_recovery"].pop("forward_stream")
    ordinary["state_recovery"].update({k: stream[k] for k in
        ("batch_size", "n_modes", "i_stream", "dtype")})
    ordinary["state_recovery"].pop("adjoint_stream", None)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ordinary.case"
        path.write_text(json.dumps(ordinary), encoding="utf-8")
        _, cfg = load_pod_config(str(path))
        assert cfg.keep_modes == stream["n_modes"]

    # Ordinary non-ROM URANS recovery also keeps its established flat stream
    # fields; only the ROM peer uses the canonical stream objects.
    ordinary_urans = load_case(urans_path)
    ordinary_urans["optimization"]["solver"]["type"] = "mma"
    ordinary_urans["optimization"]["solver"].pop("rom", None)
    recovery = ordinary_urans["state_recovery"]
    stream = recovery.pop("forward_stream")
    recovery.update({key: stream[key] for key in ("batch_size", "n_modes", "dtype")})
    recovery.pop("adjoint_stream", None)
    averaging = recovery.pop("averaging")
    recovery["window_duration"] = averaging["window_duration"]
    recovery["averaging_method"] = averaging["method"]
    recovery.update(recovery.pop("turbulent_transport"))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "ordinary_urans.case"
        path.write_text(json.dumps(ordinary_urans), encoding="utf-8")
        _, cfg = load_urans_config(str(path))
        assert not cfg.rom_basis_enabled and not cfg.rom_closure_enabled
        assert cfg.keep_modes == stream["n_modes"]

    print("PASS: Python POD/URANS CASE resolution, closure defaults, and "
          "non-ROM flat POD compatibility")


if __name__ == "__main__":
    main()
