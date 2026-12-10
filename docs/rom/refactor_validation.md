# ROM refactor validation record

## Baseline identity

- Neko-TOP source: `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` on
  `ROM_REFACTOR_LUNA`.
- Linked Neko: `445b58032f946ff39eb0aea00192ff8e89da17b7`, version 1.99.9,
  precision `dp`, CPU backend. Preserve its pre-existing local
  `src/io/data_streamer.F90` edit and untracked build logs.
- Configure/build details, fixture search, source checksums, parser-derived
  compatibility matrix, frozen dense references, and raw logs are recorded
  in the [G0 manifest](../../.agents/evidence/g0-baseline/manifest.md).
The source ownership/access inventory covers all 263 pre-P1A
`rom_problem_t` components and the adjacent model, assembly, basis handoff and
closure owners at SHA `1ffb84bd26b156a53bf34775ce3db09ecc9684de`; see
[`ownership-inventory.md`](../../.agents/evidence/g0-baseline/ownership-inventory.md).

## Verified CPU baseline

| Check | Command / result | Status |
|---|---|---|
| Library + dense smoke, serial HDF5 | `cmake --build /tmp/neko-top-g0-baseline --target rom_model_smoke -j4`, exit 0 | PASS |
| Library + dense smoke, parallel HDF5 | Fresh configure using `-DHDF5_ROOT=/scratch/nobis/POSTDOC/NEKO_TOP/neko-top/external/hdf5`; `cmake --build /tmp/neko-top-g0-parallel-hdf5 --target rom_model_smoke -j4`, exit 0 | PASS |
| Dense smoke repeatability | Two runs; identical stdout SHA-256 `0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d` | PASS |
| Two-rank dense smoke | `OMP_NUM_THREADS=1 mpiexec -n 2 /tmp/neko-top-g0-parallel-hdf5/tests/rom_model_smoke`, exit 0; non-fatal Open MPI interface warnings | PASS for dense replicated model only |
| Objective algebra | `ROM_rugby_ball_objective_diagnostic`, exit 0 | PASS |
| Objective weighting | `ROM_rugby_ball_objective_weight_diagnostic`, exit 0 | PASS |
| Reduced BDF1 adjoint | `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic`, relative error `1.9272e-12`, exit 0 | PASS |
| Nonorthogonal dictionary | Trajectory `5.5511e-17`, objective `8.6736e-19`, sensitivity `1.0842e-19`, coordinate FD `5.2254e-13`, exit 0 | PASS |
| Scalar transport | Relative error `6.9389e-18`, exit 0 | PASS |

The dense smoke reference errors are `2.79803264e-12` for the initial-state
adjoint, `1.23873134e-12` for the design adjoint, and exactly zero for the
time-varying enriched BDF1 check. Its existing assertions are `2e-7` and
`3e-7` for the first two checks. These characterize this dense test only; they
are not spatial ROM tolerances.

## Known baseline failures and unavailable checks

- `ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` does not compile:
  `rom_build_deviatoric_strains` is absent from the live `rom_assembly` module.
  This is present before any refactor change. The dense smoke's time-varying
  BDF1 check passes.
- `formulation_configuration_diagnostic.py` fails because the three sibling
  basis-pair example case files it opens are absent from this checkout.
- No current-source streamed F/A modes or production spatial-ROM reference is
  available here. The historical sibling output records source
  `0abcb621…`, and that older mini-case is not accepted as a numerical
  reference. The user identified a separate sibling campaign at
  `examples/rom_campaign/production_20261209-171402_Ju6NHV/01_r4_none_i1_p1_f0`.
  It is a useful frozen CUDA E:E rank-4+4 artifact with reduced-system exports
  and basis snapshots. The four committed ROM-source deltas from its recorded
  `c9915d…` revision to this baseline are inactive or logging-only for its
  exact configuration (E:E, no transform, closures disabled, no scalar clip).
  However, its revision is stamped `c9915d…-dirty`, so uncommitted source
  provenance is unknowable. It is not an exact-source or CPU oracle, and its
  validation setting was disabled. The independent evidence and hashes are in
  `.agents/evidence/g0-baseline/sibling-run-review.md`.
  The existing `rom_reduced_system_diagnostics.py` replay on
  `outer_003/reduced_system` exited 0 over 15,000 BDF1 steps and matched its
  exported ROM trajectory to max absolute coefficient error `2.3531e-13` and
  relative L2 error `9.2193e-14`. `rom_archive_comparison.py` also parsed the
  campaign, but the archive contains no projected-FOM coordinate stream.
  This supports export/replay self-consistency only, not FOM accuracy.
- CPU basis projection/assembly on a nontrivial mesh, ROM optimization and
  output/replay, spatial two-rank checks, GPU/HIP, and CUDA are unverified.

No refactor comparisons have been made. Dense algebra can be compared against
exact-source manufactured CPU tests. Spatial E:E output/schema comparisons
may use the qualified sibling artifact with its provenance limitation stated;
no cross-backend numerical claim is allowed. Other basis pairs remain without
case-level references. No tolerance has been widened.

## P1C dense algebra extraction

Integrated commit `93b1c03ef62ef8a344e8e5e99fe97d944fc0781d` moved the legacy
pivoted dense factorization and solve routines into `rom_dense_algebra` without
changing their arithmetic, and factored the identical quadratic value
expression behind the existing typed objective entry points. No numerical
algorithm replacement was made.

| Check | Result | Status |
|---|---|---|
| `cmake --build /tmp/neko-top-g0-parallel-hdf5 --target rom_model_smoke rom_dense_algebra_diagnostic -j4` | Exit 0 | PASS |
| `/tmp/neko-top-g0-parallel-hdf5/tests/rom_model_smoke` | Output SHA-256 exactly matches frozen baseline `0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d` | PASS |
| `rom_dense_algebra_diagnostic` | Pivoted forward/transpose max error 0; nonsymmetric quadratic directional error `1.20163879e-11` (threshold `2e-10`) | PASS |
| `rom_dense_algebra_diagnostic --bad-objective-shape` | Exit 1; expected `ROM viscous objective value shape mismatch` | PASS (rejection) |
| Objective algebra, weighting, reduced BDF1 adjoint | Worker ran all; exit 0; reduced adjoint relative error `1.9272e-12` | PASS |

This closes P1C's dense component. The P1A facade interface is integrated in
three mechanical commits, ending at `6bb1586d65e127cd39f169bcd05fd11fbed13ced`:
compact evaluation, policy, and performance views replace matching optimizer
direct reads, while named diagnostic operations preserve adaptive freeze save
and restore.
`cmake --build /tmp/neko-top-g0-parallel-hdf5 --target neko-top rom_model_smoke
rom_dense_algebra_diagnostic -j4` exited 0; the smoke output SHA remains
exactly `0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d`.
The changed expressions and call order were reviewed; no numerical formula,
decision, or log column changed. The optimizer's remaining direct output path
access is P1B-owned. P1B, spatial P1C comparisons, representative spatial
optimizer behavior, and G0 remain open/UNVERIFIED.

The follow-up commit `6bb1586d65e127cd39f169bcd05fd11fbed13ced` adds a
read-only `rom_performance_metrics_t` snapshot for the scalar metrics/counters
written by the optimizer. Root independently rebuilt the full library and
dense targets and reran the smoke and dense diagnostic; the smoke hash remains
exact. A scripted old/new comparison found identical order for all 24 ROM
metric fields in `performance_values`; MPI reduction and CSV formatting are
unchanged. Output paths/lifecycle and the diagnostic audit's full-problem
dependency remain open for P1B.

## P1B BDF1 reduced-system exporter slice

Commit `b28616bec9c91467121df4b7e0ec291698584b35` moved the pre-integration
BDF1 reduced-system writer and its CSV/logical helpers to
`rom_model_export.f90`. The model no longer depends on output infrastructure;
`rom_problem` calls the exporter at the same pre-forward point, including for
the time-varying closure path. Writer body/order/format strings are retained;
closure shape validation now uses a narrow type-bound binding. Problem-owned
projection/reduced-system exports and output lifecycle remain in P1B.

| Check | Result | Status |
|---|---|---|
| Full build plus dense targets and focused `ROM_rugby_ball_reduced_system_export_diagnostic` | Exit 0 | PASS |
| `rom_model_smoke` | Output SHA equals frozen baseline `0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d` | PASS |
| `rom_dense_algebra_diagnostic` | Forward/transpose solve errors 0; quadratic directional error `1.2016e-11` | PASS |
| Focused reduced-system export | Six expected core files plus metadata; stage `pre_forward_bdf1`, 6 steps | PASS |
| `rom_reduced_system_diagnostics.py ... --method bdf1` on generated export | Exit 0, 6 steps, no metadata warnings; reference comparison absent because the tiny test has no integrated reference trajectory | PASS for parser/replay-input contract only |

The campaign's earlier 15,000-step reduced-system self-replay is a separate
historical artifact and is not an exact-source check of this writer. P1B/G1
and G0 remain open.
