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
| P0 / G0 | UNVERIFIED (CPU dense and five-step streamed E:E reference now available; full 15,000-step case and GPU/HIP remain open) | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Fresh Release builds and dense diagnostics pass. A five-step CPU E:E baseline at one and two Neko ranks is reproducible and is compared to the candidate below; it is a scratch-shortened case and does not replace the original full case reference. Corrected sibling campaign is qualified historical CUDA E:E evidence only; `c9915d…-dirty` prevents exact-source or CPU full-case claims. One diagnostic target fails to compile against a missing pre-existing `rom_build_deviatoric_strains` symbol; the config script references absent sibling cases. |
| P1C | PASS (limited dense scope) | `93b1c03ef62ef8a344e8e5e99fe97d944fc0781d` | Moved legacy factor/solve routines to `rom_dense_algebra` with arithmetic retained; shared the identical typed quadratic value expression. CPU smoke output is byte-identical (SHA-256 `0794abaa…`); pivoted forward/transpose errors 0; nonsymmetric quadratic directional error `1.2016e-11`; shape rejection behaved as expected. P0/G0 remains UNVERIFIED; this limited result is not a gate waiver. |
| P1A | PASS (facade interface milestone) | `6bb1586d65e127cd39f169bcd05fd11fbed13ced` | Added compact evaluation, optimizer policy, and performance value views. Replaced matching optimizer reads and adaptive-freeze writes with named calls. Root verified full library+dense build, exact smoke hash, and identical performance packing order (24 fields). Output paths/lifecycle and audit's full-problem dependency are assigned to P1B. G0 remains UNVERIFIED and G1 is open. |
| P1B | UNVERIFIED (source moves and short CPU output comparison pass; full case/replay gate open) | `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` | Model exporter and problem reduced-system/reference exporters are outside numerical model/problem routines. The field-output owner holds streams/wrappers, directories/indices and serializers; reconstruction and physical-adjoint conversion remain in `rom_problem`. Root and independent review confirmed exact serialization literals/formats; short E:E CPU baseline/candidate runs at one and two Neko ranks produced the same 133/138 files with zero normalized mismatches. Reduced BDF1 replay trajectories are byte-identical; replay error is max abs `8.67e-18`, relative L2 `5.13e-16`. The full 15,000-step CPU run is not complete; direct-POD continuity warning is retained and no accuracy claim is made. |
| G1 | UNVERIFIED (short representative E:E comparison passes; full case and broad matrix open) | `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` | Full CPU library/example builds pass; dense smoke remains byte-identical. Baseline/candidate short E:E outputs match across one/two Neko ranks after excluding only provenance and timer fields; reduced-system replay is exact. No full 15,000-step representative evaluation, all-basis-pair comparison, or GPU coverage. |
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
campaign has no replayable input streams; recovery reads live ADIOS2 messages,
and the archived `data/` directory is empty. A five-step CPU E:E run from the
same case and mesh was compared across the frozen source and candidate at one
and two Neko ranks; exact output/replay evidence is recorded in
`refactor_validation.md`. The original 15,000-step CPU run was started but
stopped after four steps when serial cost measured about two seconds per step;
two-rank cost was about one second per step. Next close full-case G0/G1 with a
15,000-step CPU baseline/candidate comparison when that several-hour run is
practical. Keep G0/G1 UNVERIFIED and do not start P2 meanwhile.
