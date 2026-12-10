# ROM refactor phase ledger

## Current status

- Integration branch: `ROM_REFACTOR_LUNA`
- Baseline source SHA: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
- Neko source: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9,
  `dp`, CPU, with the pre-existing protected `data_streamer.F90` edit and
  untracked build logs described in the G0 manifest.
- First unfinished package: **P2C lift/quadrature/revision ownership** (**BLOCKED at G2 acceptance** pending a scientifically admissible fixed-space fixture for same-object A→B→A/revision-key testing; P2B/P2C G2 acceptance remains open: direct refresh/reordering, repeated lifecycle and coverage remain; baseline projection/cotangent diagnostics have unresolved mathematical interpretation)
- Evidence checkpoint commit: `e5d2ce7`; latest production implementation `adba3b9`, diagnostic/test integration `df6bc02` (P2A remains at `99897a1bbc665670b5e34940d1d4944eed643711`)
- G0 CPU baseline: **PASS** for the frozen dense references, linked Neko API,
  compatibility/test inventories, and the available representative E:E CPU
  case. GPU/HIP and unexecuted compatibility-matrix entries remain
  **UNVERIFIED**. The user identified a full sibling CUDA E:E campaign; its
  committed source deltas are inactive/log-only for that configuration, but
  its `c9915d…-dirty` provenance prevents treating it as exact-source CPU
  evidence. See
  [G0 manifest](../../.agents/evidence/g0-baseline/manifest.md).
- Production refactor packages: limited P1A facade, P1B model/problem exporter,
  P1C dense-algebra slices, and P2A–P2C implementation slices are integrated.
  P2B/P2C acceptance and G2 remain open; dependent P3–P8 work has not started.
- Backends: CPU compile/run available; HIP/LUMI and CUDA **UNVERIFIED**.

## Package and gate ledger

| Package/gate | Status | Base/integrated SHA | Evidence / result |
|---|---|---|---|
| P0 / G0 | PASS (available CPU baseline and inventories; broader matrix/GPU entries explicitly UNVERIFIED) | `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` | Dense references, compatibility/test matrix, exact linked Neko inventory, and a 100-step ROM_low_Re_mini E:E/URANS baseline are recorded. The same 100-step case is compared against candidate below. The historical sibling CUDA campaign remains supplemental only (`c9915d…-dirty`). One diagnostic target fails against a missing pre-existing `rom_build_deviatoric_strains` symbol; the config script references absent sibling cases. |
| P1C | PASS (limited dense scope) | `93b1c03ef62ef8a344e8e5e99fe97d944fc0781d` | Moved legacy factor/solve routines to `rom_dense_algebra` with arithmetic retained; shared the identical typed quadratic value expression. CPU smoke output is byte-identical (SHA-256 `0794abaa…`); pivoted forward/transpose errors 0; nonsymmetric quadratic directional error `1.2016e-11`; shape rejection behaved as expected. The result remains scoped to dense algebra; it does not imply spatial or GPU coverage. |
| P1A | PASS (facade interface milestone) | `6bb1586d65e127cd39f169bcd05fd11fbed13ced` | Added compact evaluation, optimizer policy, and performance value views. Replaced matching optimizer reads and adaptive-freeze writes with named calls. Root verified full library+dense build, exact smoke hash, and identical performance packing order (24 fields). Output paths/lifecycle and audit's full-problem dependency were assigned to P1B. |
| P1B | PASS (mechanical extraction/output contract) | `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` | Model exporter and problem reduced-system/reference exporters are outside numerical model/problem routines. The field-output owner holds streams/wrappers, directories/indices and serializers; reconstruction and physical-adjoint conversion remain in `rom_problem`. Root and independent review confirmed exact serialization literals/formats. The 100-step E:E/URANS baseline/candidate run produced the same 107-file tree; 101 files are byte-identical, remaining CSV differences are timing columns, and nested checkpoint datasets/attributes match exactly. BDF1 reduced replay trajectories are byte-identical. See `refactor_validation.md`. |
| G1 | PASS (available CPU representative evaluation; broader configuration matrix remains open) | `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` | Full CPU build and manufactured dense tests pass. The 100-step ROM_low_Re_mini E:E/URANS case completed one iteration with `validated` status on both baseline and candidate; numerical objective/design/closure outputs and HDF5 checkpoint values match, apart from measured timing fields. Export trees and independent BDF1 replay are exact. Other legal basis pairs/transforms/closures and GPU remain unverified. |
| P2A | PASS (staged storage owner only) | `827ab5975ab9e862663ef3199b9def344b0d49a0` → `99897a1bbc665670b5e34940d1d4944eed643711` | Added `rom_basis_t` and moved current basis matrices, active/reference Neko vectors, ranks, family maps, scalar metric and provenance under its ownership. Role-specific materializations and all numerical loops remain unchanged. Root checked teardown order. Integrated CPU build and affected diagnostics compile; `rom_model_smoke` and objective-weight diagnostic pass. On the integrated SHA, the 100-step E:E/URANS run matches the frozen baseline's non-timing outputs and HDF5 logical state; BDF1 export replay trajectory is byte-identical. No E deduplication or G2 claim. |
| P2B | ACTIVE (implementation slices verified; full package/G2 acceptance open) | `99897a1bbc665670b5e34940d1d4944eed643711` → `dbadc84` → `28b571a` → `f7b97f9` → `1753db8` → `d74381e` → `62c3f42` → `587c751` → diagnostic at `adba3b9` | CPU build/smoke and 2+2-rank mini differential pass at `587c751`; output/HDF5/reduced replay checks match baseline. The no-KSP pairing and new tight-solver primal mass pairing pass with byte-identical baseline/candidate CSV. The transpose diagnostic fails the `1e-6` gate identically on frozen baseline and candidate (relative error `3.2554e-2`); the local `B*y` cotangent probe has a `9.9903e-2` error on both, while a diagnostic `GS_ADD(B*y)` probe matches at `3.3639e-15`. These are baseline observations, not accepted caller semantics; preserve production math. P2B/G2 remain open pending required checks and independent review. |
| P2C | ACTIVE (lift staging and projected-cache revision slices verified; direct same-rank refresh/GL lifecycle checks remain) | `587c751` → `793daaa` → `adba3b9` | GLL lift vector staging and gradients now belong to `rom_lift_t`; GL representations remain in `rom_overintegration_t`. Active basis value/storage revisions now key projected convection cache reuse, retaining rank/shape guards and existing invalidations. Fresh isolated build/smoke and exact `adba3b9` 2+2 mini differential pass. Non-timing outputs and HDF5 logical state match the preceding candidate; reduced-system files and 101-row replay match bytewise. Same-rank refresh behavior lacks a direct lightweight test. `initialize_from_basis` invalidates before reassembly and does not exercise the revision key. See D023–D024 and validation ledger. |
| G2 | UNVERIFIED | `adba3b9` | Independent review finds no candidate regression in reviewed slices. F:F reproduces a baseline full-order gradient validation failure (`7.2990e-2`). F:A and F:E have candidate/baseline-identical stable outputs and validation rows marked T, but both emit warnings that the admissibility scientific gate was not met; these are engineering-only comparisons. No pairwise probe passes G2. Direct same-rank refresh/reordering, A→B→A, repeated lifecycle, memory/device lifetime, broader supported configurations and GPU/HIP remain open. Projection-transpose and cotangent representation probes reproduce baseline behavior with unresolved scientific interpretation; see D022/D025–D029 and the review report. |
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

P2C has no lightweight existing diagnostic that refreshes one live problem
with a changed same-rank basis while retaining the projected-convection cache;
`initialize_from_basis` explicitly invalidates that cache before reassembly and
therefore cannot verify the revision-key path. The current supported production
refresh route must be traced before creating a test hook. Keep the P2C gate
open; do not treat repeated standalone mini runs as same-object lifecycle
coverage.

P2A storage ownership is integrated at `99897a1`; root reviewed the mechanical
member migration and teardown order. P2B reader (`dbadc84`) and projection
metrics (`28b571a`) slices are verified on the isolated CPU mini case. The
projection implementation is isolated in `rom_basis_projection` behind the
existing `rom_basis_handoff` API at `f7b97f9`; aggregate admissibility
reporting is extracted at `1753db8`. Scratch-field ownership is integrated at
`d74381e`; CPU build/smoke and the 2+2-rank mini differential pass. The 21
scratch fields and registry indices have one private owner, with zero-field
initialization performed by its acquire method at `62c3f42`. The exact-SHA
`62c3f42` build/smoke and mini differential pass. At `587c751`, per-column
staging, pressure/velocity action and norm checks are in `rom_project_basis_mode`
with a purpose-built result record; the moved body matches its base exactly
after normalizing result-field names. The integrated CPU build and smoke use
the cloned JSON Fortran package and temporary Neko metadata shim; the exact-SHA
2+2-rank mini differential passes. The 106-file scientific tree matches the
baseline; non-timing CSV columns and logical HDF5 state match, all 53 reduced
system files and 101-row BDF1 replay are byte-identical. The larger projection
transpose diagnostic has now been run at mini dimensions and reproduces its
failure on frozen baseline and candidate. The new cotangent probe also shows
baseline/candidate-identical local-vs-gathered representation behavior; neither
diagnostic authorizes a production math change.
A pressure-solve-only helper extraction stopped before edits because it
required broad parameters and obscured field lifetime (D019). Neither P2B nor
G2 is complete.

P2A verification at `99897a1`: integrated CPU build, dense smoke,
objective-weight diagnostic, and the 100-step baseline/candidate E:E/URANS
differential/replay passed. Role-specific spatial representations remain
materialized; P2B has established staged ownership and projection boundaries,
while safe selection-aware data flow and all G2 lifecycle checks remain open.
Keep non-E:E configurations and GPU/HIP evidence visible as unverified.

Additional G2 configuration probes at `adba3b9` completed on isolated `ROM_low_Re_mini` CPU cases. F:A and F:E pressure-projection runs exit 0 and reproduce candidate/baseline validation CSVs, stable optimization/performance columns and logical checkpoints. In both pairs, the projection diagnostics emit the same warning that the scientific admissibility gate was not met; the runs are engineering-only equivalence evidence and do not satisfy G2. F:F likewise reproduces its baseline validation failure (D027). Therefore these probes increase pairwise behavior coverage but do not close G2. Direct same-object refresh/order and lifecycle tests, other matrix cases, and GPU/HIP remain open. See D028–D029 and `refactor_validation.md`.

The two-outer-iteration F:E probe (D030) exercises two live same-rank basis handoffs on the candidate and frozen baseline. Raw streamed dimensions stay 8/1, each outer cycle records projected-tensor cache miss then hit, and all stable outputs/checkpoints match. Both cycles still emit admissibility-gate warnings and the intentionally two-iteration optimizer does not converge. This closes the repeated same-rank outer refresh equivalence probe only; revision-key mismatch injection, A→B→A ordering, repeated free/init, memory/device lifetime and other coverage remain open. It does not satisfy G2.

The independent Luna High G2 review confirms the limited repeated-refresh result recorded in D030: two changed F:E basis payloads at fixed 8/1 raw ranks match across baseline/candidate, along with projection diagnostics, rank provenance, stable outputs and checkpoints. It specifically confirms the revision-key comparison remains unisolated because refresh explicitly invalidates the cache first. G2 remains UNVERIFIED; selection ordering, repeated free/init, memory/device lifetime, broader matrix and GPU/HIP remain open (D031).

A bounded A→B→A diagnostic attempt under D032 stopped without edits. The existing production-gradient harness's one-basis initializer rejects F:E, while a F:F/direct-POD fixture emits the explicit nonzero-continuity/nonadmissibility warning; the scalar mini case also retains a scalar-mixing objective incompatible with its three-field supplied basis. This is not G2 evidence (D033). No test hook or production math change is justified without a scientifically admissible same-space fixture. The repeated live same-rank F:E handoff probe remains the available lifecycle evidence; revision-key predicate, reinitialization/free and other G2 gaps remain open.
