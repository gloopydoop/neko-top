# ROM refactor phase ledger

## Current status

- Integration branch: `ROM_REFACTOR_LUNA`
- Baseline source SHA: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
- Neko source: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9,
  `dp`, CPU, with the pre-existing protected `data_streamer.F90` edit and
  untracked build logs described in the G0 manifest.
- First unfinished package: **P0 / G0** (limited independent P1C work is in progress; G0 is not passed)
- Evidence checkpoint commit: `34d9aa2c3b8ba1800199898a7e627280cacc9c9d`
- G0 overall: **UNVERIFIED**. Dense CPU baselines and the linked Neko API
  inventory pass. The user identified a full sibling CUDA E:E campaign; its
  committed source deltas are inactive/log-only for that configuration, but
  its `c9915d…-dirty` provenance prevents treating it as exact-source or CPU
  evidence. See
  [G0 manifest](../../.agents/evidence/g0-baseline/manifest.md).
- Production refactor packages: **NOT_STARTED**. No production source has
  changed.
- Backends: CPU compile/run available; HIP/LUMI and CUDA **UNVERIFIED**.

## Package and gate ledger

| Package/gate | Status | Base/integrated SHA | Evidence / result |
|---|---|---|---|
| P0 / G0 | UNVERIFIED | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Fresh Release builds and dense diagnostics pass. Corrected sibling campaign is qualified historical CUDA E:E evidence only; `c9915d…-dirty` prevents exact-source or CPU reference claims. One diagnostic target fails to compile against a missing pre-existing `rom_build_deviatoric_strains` symbol; the config script references absent sibling cases. |
| P1C | ACTIVE (limited scope) | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Dense algebra extraction compares against exact-source manufactured CPU tests and is independent of missing spatial evidence. This does not pass or waive G0; P1A/P1B remain gated. |
| P1A–P1B / G1 | NOT_STARTED | — | Await P1C and full G0/reference evidence. |
| P2A–P2C / G2 | NOT_STARTED | — | Depends on G1. |
| P3A–P3B / G3 | NOT_STARTED | — | Depends on G2. |
| P4A–P4C / G4 | NOT_STARTED | — | Depends on G3. |
| P5A–P5B / G5 | NOT_STARTED | — | Depends on G4. |
| P6A–P6B / G6 | NOT_STARTED | — | Depends on G5. |
| P7A–P7C / G7 | NOT_STARTED | — | Depends on G6. |
| P8 / G8 | NOT_STARTED | — | Depends on G7. |

## G0 evidence summary

- Fresh Release build with serial system HDF5: `cmake --build
  /tmp/neko-top-g0-baseline --target rom_model_smoke -j4`, exit 0.
- Fresh Release build with the available parallel HDF5 selected via
  `HDF5_ROOT`: `cmake --build /tmp/neko-top-g0-parallel-hdf5 --target
  rom_model_smoke -j4`, exit 0.
- One-rank smoke repeated twice; stdout byte-identical. Two-rank dense smoke
  exits 0; Open MPI emitted non-fatal interface-pairing warnings.
- Objective algebra, objective weighting, reduced BDF1 adjoint,
  nonorthogonal dictionary, and scalar transport diagnostics build/run on CPU
  with exit 0. Numerical errors and failed baseline probes are in the manifest.
- Root checked the exact linked Neko local/global contraction, projection,
  gradient, convection, strain, advection, and `ax_t` contracts. Inventory is
  [here](../../.agents/evidence/g0-baseline/native-api-inventory.md).

## Next action

Finish P1C against exact-source dense CPU tests while continuing P0 work only
where independent of the missing exact-source spatial baseline. The qualified
sibling CUDA artifact is supplemental evidence, not a G0 waiver. Keep P1A/P1B
and dependent packages gated until G0 is resolved or the workflow permits
another narrowly documented independent task.
