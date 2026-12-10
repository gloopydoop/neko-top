# ROM refactor phase ledger

## Current status

- Integration branch: `ROM_REFACTOR_LUNA`
- Baseline source SHA: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
- Neko source: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9,
  `dp`, CPU, with the pre-existing protected `data_streamer.F90` edit and
  untracked build logs described in the G0 manifest.
- First unfinished package: **P0/G0 spatial CPU reference and then G1** (P1B output ownership implementation is integrated; spatial runtime/reference evidence is still missing)
- Evidence checkpoint commit: `34d9aa2c3b8ba1800199898a7e627280cacc9c9d`; latest integrated implementation `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7`
- G0 overall: **UNVERIFIED**. Dense CPU baselines and the linked Neko API
  inventory pass. The user identified a full sibling CUDA E:E campaign; its
  committed source deltas are inactive/log-only for that configuration, but
  its `c9915d…-dirty` provenance prevents treating it as exact-source or CPU
  evidence. See
  [G0 manifest](../../.agents/evidence/g0-baseline/manifest.md).
- Production refactor packages: limited P1A facade, P1B model/problem exporter,
  and P1C dense-algebra slices are integrated. The broader refactor remains
  gated; no downstream numerical package has started.
- Backends: CPU compile/run available; HIP/LUMI and CUDA **UNVERIFIED**.

## Package and gate ledger

| Package/gate | Status | Base/integrated SHA | Evidence / result |
|---|---|---|---|
| P0 / G0 | UNVERIFIED | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Fresh Release builds and dense diagnostics pass. Corrected sibling campaign is qualified historical CUDA E:E evidence only; `c9915d…-dirty` prevents exact-source or CPU reference claims. One diagnostic target fails to compile against a missing pre-existing `rom_build_deviatoric_strains` symbol; the config script references absent sibling cases. |
| P1C | PASS (limited dense scope) | `93b1c03ef62ef8a344e8e5e99fe97d944fc0781d` | Moved legacy factor/solve routines to `rom_dense_algebra` with arithmetic retained; shared the identical typed quadratic value expression. CPU smoke output is byte-identical (SHA-256 `0794abaa…`); pivoted forward/transpose errors 0; nonsymmetric quadratic directional error `1.2016e-11`; shape rejection behaved as expected. P0/G0 remains UNVERIFIED; this limited result is not a gate waiver. |
| P1A | PASS (facade interface milestone) | `6bb1586d65e127cd39f169bcd05fd11fbed13ced` | Added compact evaluation, optimizer policy, and performance value views. Replaced matching optimizer reads and adaptive-freeze writes with named calls. Root verified full library+dense build, exact smoke hash, and identical performance packing order (24 fields). Output paths/lifecycle and audit's full-problem dependency are assigned to P1B. G0 remains UNVERIFIED and G1 is open. |
| P1B | UNVERIFIED (output ownership implementation integrated; spatial runtime/schema equivalence not exercised) | `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` | Model exporter and problem reduced-system/reference exporters are outside numerical model/problem routines. The field-output owner holds streams/wrappers, directories/indices and serializers; reconstruction and physical-adjoint conversion remain in `rom_problem`. Root and independent review confirmed exact ordered serialization literals/formats (metadata 68, forward coefficients 18, adjoint coefficients 18, diagnostics 24), root-only coefficient writes, all-rank field stream setup, and Neko sample's D2H behavior. CPU build, dense/model-export diagnostics and frozen smoke hash pass. Spatial output and export runtime, rank comparison, and representative replay remain UNVERIFIED. |
| G1 | NOT_STARTED | — | Await complete P1B output/diagnostic extraction, spatial P1C comparisons, and integrated checks. |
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
- The component lifecycle/access map at
  [ownership-inventory.md](../../.agents/evidence/g0-baseline/ownership-inventory.md)
  is pinned to pre-P1A source SHA `1ffb84bd…` and lists all 263 components,
  external direct readers, adjacent model/assembly/basis/closure owners, and
  current invalidation risks. Exact-source spatial run provenance remains the
  open P0/G0 limitation.
- The corrected sibling campaign's existing reduced-system replay diagnostic
  passed 15,000 steps (max absolute coefficient error `2.3531e-13`, relative
  L2 `9.2193e-14`). It is a replay self-check with dirty source provenance,
  not exact-source evidence or ROM/FOM validation.

## Next action

P1B output ownership source work is integrated at `1bcb50eb`; root and a
targeted independent reviewer found no blocking defect. The corrected sibling
campaign has the case and mesh but no replayable input streams: recovery reads
live ADIOS2 messages, and the archived `data/` directory is empty. A fresh
15,000-step CPU run is therefore needed to close spatial G0/G1; no such run has
been launched. Next assess and execute the isolated CPU baseline/candidate
campaign path without writing to the sibling checkout. Keep G0/G1 UNVERIFIED
until representative outputs/replay are compared. Do not start P2 while G1 is
open.
