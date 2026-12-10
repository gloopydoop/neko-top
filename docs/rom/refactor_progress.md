# ROM refactor phase ledger

## Current status

- Integration branch: `ROM_REFACTOR_LUNA`
- Baseline source SHA: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
- Neko source: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9,
  `dp`, CPU, with the pre-existing protected `data_streamer.F90` edit and
  untracked build logs described in the G0 manifest.
- First unfinished package: **P0 / G0**
- Evidence checkpoint commit: `34d9aa2c3b8ba1800199898a7e627280cacc9c9d`
- G0 overall: **UNVERIFIED**. Dense CPU baselines and the linked Neko API
  inventory pass. A same-source streamed spatial ROM reference and POD modes
  are not available in this checkout. See
  [G0 manifest](../../.agents/evidence/g0-baseline/manifest.md).
- Production refactor packages: **NOT_STARTED**. No production source has
  changed.
- Backends: CPU compile/run available; HIP/LUMI and CUDA **UNVERIFIED**.

## Package and gate ledger

| Package/gate | Status | Base/integrated SHA | Evidence / result |
|---|---|---|---|
| P0 / G0 | UNVERIFIED | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Fresh Release builds and dense diagnostics pass. No valid current-source spatial stream fixture; historical sibling output is rejected because its recorded ROM source and case differ. One diagnostic target fails to compile against a missing pre-existing `rom_build_deviatoric_strains` symbol; the config script references absent sibling cases. |
| P1A–P1C / G1 | NOT_STARTED | — | Blocked by full G0. |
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

Obtain or locate prepared streamed F/A modes and an associated case/reference
from this exact source and dependency state, or an explicitly approved and
documented alternative source of reference data. Preserve it; record hashes,
provenance and commands, then run the available spatial baseline checks and
review G0. Do not start production packages until G0 is resolved.
