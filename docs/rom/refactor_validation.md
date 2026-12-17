# ROM refactor validation record

## Problem-state encapsulation and current-source CPU MPMD (2026-12-15)

Made the ROM BDF1 integrators, equation operator container, spatial overintegration and scalar-diffusion storage, adaptive cotangent workspace, reduced adjoint model, initial state, and resolved configuration private members of `rom_problem_t`. Audit metadata now obtains `substeps` and the experimental formulation selection through `rom_optimizer_policy_t`. Existing diagnostics still use direct access to selected test fixtures (basis, functional lists, quadrature weights, lift, trajectory and adjoint accumulation arrays), so the production object surface is smaller but not yet minimal.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j3` — PASS (CPU).
- Clean CPU rebuild: `cmake --build build --target clean`, followed by `cmake --build build --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_reduced_system_export_diagnostic -j4` — PASS. Closure-list and operator-cache diagnostics, which are outside the aggregate target, were built separately and passed.
- Runtime `ROM_rugby_ball_objective_weight_diagnostic` — PASS; weighted/duplicate objective fixture reports raw values `1.523875`, `0.252875`, `0.15285`, weighted sum `6.51575`.
- Runtime test-only objective polymorphism — PASS.
- Runtime basis transform JVP/VJP diagnostic — PASS; relative error `3.4694e-18`; separate-module transform error `6.9389e-18`.
- Runtime reduced BDF1 adjoint finite-difference diagnostic — PASS; relative error `1.0598e-12`.
- Runtime rectangular sensitivity correlation/density diagnostic — PASS (`r=2`, `e=3`, 3 steps).
- Case-backed native objective definition and mapped design-only constraint diagnostic — PASS; three FOM definitions, mapped constraint pairing absolute error `7.53226246e-8`.
- Runtime operator-cache revision diagnostic — PASS; equal-space ownership and projected-cache revision checks passed.
- Runtime test-only closure list diagnostic with `ROM_low_Re_mini.case` — PASS.
- After a clean CPU rebuild, a current-source 2 Python + 2 Neko MPMD run completed in `/tmp/rom_polymorphic_design_mpmd_repeat_20261215/` (four `Normal end.` markers, one control `STOP`, two Neko control ranks finalized). Against matching reference, candidate, and FOM-validation records in `/tmp/rom_polymorphic_design_mpmd_20261215/`, all non-timing numerical fields match exactly (maximum absolute difference `0`). The first fresh current-source run in `/tmp/rom_polymorphic_design_mpmd_final_20261215/` instead differed by `2.48e-10` and `1.16e-10` in the ROM reference and candidate totals, while its candidate step matched; its FOM total differed by `2.06e-13`. The repeat establishes a passing frozen comparison, but the one non-reproducing first run remains unexplained.

The runtime used the existing `pySEMTools` Python 3.10 environment, its OpenMPI 5.0.9 binding, and ADIOS2 2.11 libraries already linked by the mini Neko executable. No project or global dependencies were installed or changed.

## Optimizer outer-step lifecycle extraction (2026-12-15)

Moved FOM objective-weight synchronization and reference-log capture, timer reset, simulation/design indexing, basis refresh, ROM policy/output initialization and delayed audit initialization into `rom_optimizer_prepare_outer_step`. The order and MMA/validation policy are unchanged. This makes the main step's setup boundary explicit; its audit-heavy inner and candidate-validation logic remains in the main routine.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j3` — PASS (CPU).
- Current-source 2 Python + 2 Neko MPMD after the extraction — PASS; four `Normal end.` markers, control `STOP`, two Neko control ranks finalized. Matching reference, candidate, and FOM-validation records compare exactly with the frozen fixture across all non-timing numerical fields (maximum absolute difference `0`). Artifacts: `/tmp/rom_optimizer_outer_setup_mpmd_20261215/`.

## URANS component-owned diagnostic output (2026-12-15)

URANS now supplies `ready`, received outer iteration, and knot count through
the closure diagnostic interface. The URANS F:F reference diagnostic reads
those fields from `rom_closure_list_t` rather than a concrete closure member on
`rom_problem_t`; it also no longer calls a removed ROM output setter. The
closure-list polymorphism diagnostic checks the generic headers and initial
lifecycle values.

- `cmake --build build --target ROM_rugby_ball_URANS_FF_reference_diagnostic -j2` — PASS.
- `cmake --build build --target ROM_rugby_ball_closure_list_polymorphism_diagnostic -j2` — PASS.
- `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — PASS.
- The URANS F:F MPMD reference runtime remains UNVERIFIED; the required external recovery fixture is unavailable.

## Grouped basis-transform policy ownership (2026-12-15)

Made the resolved transformation type, adaptive-mode switch, differentiation
switch, and `tau` private members of `rom_problem_t`. Added these values to its
existing `rom_optimizer_policy_t` snapshot and migrated the two diagnostics
that read them directly. Production numerical code remains inside the problem
owner and sees no policy change.

- `cmake --build build --target neko-top ROM_rugby_ball_vector_potential_rom_directional_diagnostic ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic -j3` — PASS.
- Runtime of those two executables remains UNVERIFIED in this checkout because their archived one-rank and coupled POD basis fixtures are not available in the active example directory.

## Separate reference-trajectory export view (2026-12-15)

Split trajectory CSV binding from the larger reduced-system export view. The
trajectory routine now receives only its output directory, state matrix, step
count, start time, and time step; it no longer binds basis dictionaries,
operators, objective/closure diagnostics, weights, lifts, or simulation data.

- `cmake --build build --target ROM_rugby_ball_reduced_system_export_diagnostic -j2` — PASS.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_reduced_system_export_diagnostic /tmp/rom-export-view-20261215` — PASS; trajectory CSV created and nonempty; final state `[1.56812111e-1, -2.29023982e-1]`.

The system-export view remains large because its metadata and binary outputs
consume the full basis/operator state. Further decomposition needs component
export interfaces and remains open.

## Polymorphic extension smoke diagnostics (2026-12-15)

- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS; a test-only reduced objective is attached and evaluated through the normal list interface.
- `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — PASS; a manufactured closure is attached through the normal list interface and empty-closure behavior is checked.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic JVP/VJP relative error `3.47e-18`; separate-module transformation error `6.94e-18`.

These are focused extension-point checks; they do not prove all composition
capabilities or projected/vector-potential production derivatives.

## Hide ROM implementation diagnostics behind snapshots (2026-12-15)

Made the adaptive projection audit counters and per-phase timing/solve counters
private members of `rom_problem_t`. Optimizer logging already reads these via
the grouped `rom_performance_metrics_t` snapshot, so no numerical or output
field changed; downstream code can no longer mutate this operational state.

- `cmake --build build --target neko-top ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_operator_cache_revision_diagnostic -j3` — PASS.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS; basis ownership and projected-cache revision checks passed.
- The native objective definition/constraint diagnostic also rebuilt successfully; its runtime was exercised in the preceding validation entry.

This narrows the public state surface but does not privatize the remaining ROM
configuration, workspace, and component members.

Also made the internal `rom_ready`, `objectives_ready`, and `backward_ready`
state flags private. The isolated objective diagnostic intentionally retains
access to `forward_ready` as a test seam because it constructs functional
accumulators without a full reduced forward solve.

- `cmake --build build --target ROM_rugby_ball_objective_weight_diagnostic neko-top -j3` — PASS.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` — PASS; objective accumulation and time-window checks unchanged.

## Filtered FOM objective continuation alignment (2026-12-15)

`rom_objective_list_sync_weights` now advances through the authoritative FOM
objective list while skipping auxiliary functionals, matching the filtering
used to construct ROM adapters. It also errors if the filtered list length
changes after ROM initialization. This fixes an index mismatch when auxiliary
FOM objectives are interleaved with ROM-supported objectives.

- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_objective_weight_diagnostic -j2` — PASS.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` — PASS; four independent objective instances retain their own windows, masks, and values.
- `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — PASS; native objective adapter initialization and mapped constraint pairing (`7.53e-8` absolute error).

The objective-definition diagnostic now explicitly invokes ROM weight
synchronization against its initialized FOM problem, and was rerun successfully.
Its fixture contains three non-auxiliary objectives, so it covers the refresh
operation but does not exercise an auxiliary objective interleaved in the list.

The native CASE has no interleaved auxiliary objective, so runtime verification
of that specific continuation ordering remains open. No continuation values
or objective mathematics were changed.

## Fixed eddy-viscosity objective option (2026-12-14)

The canonical CASE validators now permit `include_in_objective` for fixed as
well as fitted eddy viscosity; this flag is independent of whether the ratio
is prescribed or fitted. Existing default behavior remains `true`. Added
Python schema coverage and changed the Fortran objective diagnostic to pass
canonical fixed-mode JSON through `configure_from_json` for both true and
false values.

- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS (six ROM
  CASE files; fixed true/false and fit eddy viscosity exercised).
- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic -j2` — exit 0.
- Attempted to run that executable with `ROM_low_Re_mini.case`; it exited
  during Neko CASE initialization (`mesh_file` resolution), before the
  diagnostic assertions. The Fortran runtime assertion is therefore
  UNVERIFIED pending invocation through the supported harness.

## Closure-free URANS-POD recovery configuration (2026-12-14)

`rom_state_recover.py` previously rejected `state_recovery.type=urans_pod`
unless the ROM explicitly requested a URANS closure. The dispatcher now
selects the window-averaged URANS-POD implementation from the recovery type;
its existing `direct_closure_enabled` capability controls whether transport
fields are streamed. A parser regression removes the ROM URANS closure and
checks that the ROM basis remains enabled, no closure payload is enabled, and
mean-only averaging retains the configured 0.05 window and constant method.

- `python3 tests/rom_rugby_ball/rom_case_parser_diagnostic.py` — PASS.
- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS.
- Closure-free CPU MPMD handoff/trajectory equivalence — UNVERIFIED.

## Canonical URANS lift validation selection (2026-12-14)

`rom_lift_init` no longer consults the removed `urans_closure.mode` path when
state recovery initializes a lift without an explicit resolved closure flag.
It scans the canonical `optimization.solver.rom.closures` list for an active
`type: urans` entry and applies the existing fixed-velocity/scalar BC checks.
The closure-owner diagnostic now exercises this configuration-derived path.

- `cmake --build build --target ROM_rugby_ball_urans_closure_owner_diagnostic -j2` — exit 0.
- Ran the case-backed diagnostic from `/tmp/rom_config_closure_20261215` with a copied `box.nmsh` — PASS; fixed eddy `include_in_objective` true/false and canonical URANS lift validation passed (full-stress and projected operator errors `0.0`).

## Transformation-owned velocity operations (2026-12-14)

The transformation contract now dispatches velocity-column preparation,
velocity cotangent pullback, design pullback factors, and reference-cache
preparation/cleanup through the selected transform object. Projected and
vector-potential transforms override their operations; the basis no longer
branches on the concrete transform type for reference setup or teardown. The
projection and vector-potential low-level numerical routines and compatibility
gates remain unchanged.

- `cmake --build build --target ROM_rugby_ball_diagnostics -j2` — exit 0,
  complete CPU diagnostics aggregate.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic JVP/VJP relative error `3.4694e-18`.
- Projected and vector-potential tangent/transpose pairing — UNVERIFIED; the
  vector-potential diagnostic requires a CASE and trial-basis fixture.

## Objective coefficient ownership separation (2026-12-14)

Fixed viscous and scalar-mixing coefficient blocks (including enriched
test-by-trial blocks) are no longer members of `rom_operators_t`. The
functional owner allocates them only when their objective is active, manages
rank changes and releases them with objective lifecycle. Candidate Brinkman
objective blocks and centralized objective-kind evaluation remain for later
polymorphic-list work.

- `cmake --build build --target ROM_rugby_ball_diagnostics -j2` — exit 0.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` — PASS; reports unchanged raw objective values/weighted sum.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS; owner allocation reset/rank lifecycle and basis cache revision checks pass.
- Case-backed `ROM_rugby_ball_objective_definition_diagnostic` was attempted
  but Neko CASE initialization stopped at mesh keyword resolution before the
  assertions; this check is UNVERIFIED in the current shell invocation.

## Active closure capability aggregation (2026-12-14)

`rom_problem_closure_capabilities` now merges each active closure's capability
value directly and no longer allocates a fixed-size four-entry item/active
array. Compatibility values and the current set of concrete closure owners
are unchanged; a polymorphic closure list/factory is still required.

- `cmake --build build --target ROM_rugby_ball_diagnostics -j2` — exit 0.
- Closure combination runtime regression — not separately run in this package.

## Residual sensitivity independent of Brinkman objective (2026-12-14)

`rom_sensitivity_compute_density` now sizes its physical work vectors from the
lift's velocity layout. The residual sensitivity therefore exists with no
Brinkman objective or objective mask. The sensitivity correlation diagnostic
now checks this disabled-objective path against the manufactured residual-only
gradient, while retaining the existing exact and rectangular projected
Brinkman checks.

- `cmake --build build --target ROM_rugby_ball_sensitivity_correlation_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_sensitivity_correlation_diagnostic` — PASS; reports `r=2`, `e=3`, 3 steps and raw-density checks.

## Linearised adjoint absent-quadratic storage check (2026-12-14)

`rom_model_init_linearized_adjoint` now leaves `rom_model_t%quadratic`
unallocated instead of constructing and copying `n_state` zero matrices.
The model's explicit residual, mass-inverted RHS, state Jacobian and BDF1
system exporter handle the absent term. The ordinary initialized nonlinear
model still owns and evaluates its quadratic tensor.

- `cmake --build build --target ROM_rugby_ball_operator_cache_revision_diagnostic -j2` — exit 0 (CPU).
- `OMP_NUM_THREADS=1 /scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/CPU/neko-top/build/tests/rom_rugby_ball/ROM_rugby_ball_operator_cache_revision_diagnostic` — exit 0. Added a 1-state manufactured linear model check: quadratic storage absent, explicit residual 28, mass-inverted RHS `28/11`, residual Jacobian 14. Existing basis/cache lifecycle checks also pass.

This verifies the §5 linear-model storage requirement on CPU. It does not verify broader closure/integrator decoupling or a production linearized-adjoint export case.

## Native objective descriptor and inactive-mask checks (2026-12-14)

Extended `objective_rom_definition_t` with the initialized native objective
weight and Brinkman quadrature flags. ROM configuration now consumes those
resolved values instead of parsing each objective's weight/dealias fields a
second time. `rom_optimizer_step` refreshes ROM weights from the live FOM
functional list after continuation updates. `rom_objective_prepare_masks`
allocates a native-space mask only for active objective kinds; inactive
viscous/Brinkman mask applications produce zero work vectors for sensitivity
paths.

- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_operator_cache_revision_diagnostic -j2` — exit 0 (CPU).
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic examples/ROM_low_Re_mini/ROM_low_Re_mini.case` — exit 0; three initialized FOM objective descriptors match CASE weights/masks/windows/scalar reference, synthetic config weight changes are restored from FOM definitions, and inactive mask sizes are zero.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_operator_cache_revision_diagnostic` — exit 0.

The changes do not yet provide per-instance reduced objective ownership: duplicate objective kinds remain rejected, objective-specific matrices and moments remain centralized, and the optimizer still emits fixed objective columns. A multi-iteration CASE with changing objective continuation is not yet a tested integration case.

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

## P1B field-output owner and CPU differential smoke

Commit `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` adds `rom_output_t` for
Neko field streams/wrappers, output directories and iteration indices,
initialization/free lifecycle, metadata, sampling, coefficient CSVs, and
objective diagnostics. `rom_problem` retains reconstruction and
physical-adjoint conversion. Root review plus an independent Luna High review
found no blocking issue. The linked API is Neko 1.99.9's
`external/neko/src/io/field_output.f90`; `%sample` owns device-to-host copies.
Field outputs remain `sp`, initialize on every Neko rank, and use the same
sample arguments. Serialization literals/formats match in order: metadata
68/68, forward coefficients 18/18, adjoint coefficients 18/18, and diagnostics
24/24. The exact-source frozen dense smoke hash remains
`0794abaa27e3712e7e13ba9011effd1d4fe5a8418dc461dbbf91a1b3120a7d5d`.

A short E:E CPU differential run exercised the full field/reduced-system
output lifecycle against baseline source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
and candidate source `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7`:

- Baseline/candidate Release builds: `/tmp/neko-top-g1-baseline-build` and
  `/tmp/neko-top-g1-candidate`, targets `neko-top ROM_closure`, `-j8`, exit 0.
- Original case SHA-256 `34660d16972d1ba98f8f8363a7594398f3454d0843fdad8bfc90998c6887d055`
  and mesh SHA-256 `d64f58e7b390e93fa9406c14186196277e13323f73a9c8c4eacc845b0c2b6ec6`
  were copied read-only from the corrected sibling campaign into scratch.
  The scratch-only case (`c0e25c57363839716bd10e8a4d6c41351dacacbe149bb22ee0ce11fe59ef44a4`)
  uses `end_time=0.005`, `i_stream=1`, one optimizer iteration, and objective
  start time 0 so it can exercise a five-step streamed ROM without altering
  the original case.
- Runs used one CPU Neko rank, seven Python recovery ranks, Open MPI 5.0.9 and
  the existing pySEMTools Python 3.10 environment. Run directories:
  `/tmp/neko-top-g1-run-baseline-mini` and
  `/tmp/neko-top-g1-run-candidate-mini`. Both logs report Neko `Normal end`;
  both produced the same 133-file set.
- A scripted comparison found all 133 files identical after normalizing only
  provenance (`source_revision`) and measured wall-time columns. This includes
  all `.fld` outputs, design/sensitivity fields,
  coefficient CSVs, reduced-system shards and matrices, and numerical
  diagnostics. The frozen reduced-system replay trajectories are byte-identical
  (SHA-256 `ed130fd64bc494089afc70aa9a2ff8a351e69a4d550bcec7d358b9c91d8a86b3`).
  Replay of each five-step export matches its recorded ROM reference with max
  coefficient error `8.67e-18`, relative L2 `5.13e-16`, and no metadata
  warnings. This is an export/replay self-check, not an independent FOM or
  accuracy validation.
- Both short runs emit the case's existing warning that `direct_pod` has a
  nonzero assembled continuity residual. The output comparison establishes
  old/new behavior only; it does not certify that reduced basis as scientifically
  admissible. No configuration or scientific behavior was changed.

A second scratch-only differential used the same five-step case with two CPU
Neko ranks and seven Python recovery ranks. Baseline and candidate again
produced the same file paths (138 files) and zero normalized mismatches; only
provenance and measured time columns were excluded. Both logs report `Normal
end`. This covers output writer one/two-rank participation for this short E:E
case, not every decomposition or output mode.

The requested full 15,000-step case was not completed on CPU. An initial run
showed about two seconds per serial Neko timestep and about one second per step
with two Neko ranks, implying several hours for the full trajectory; it was
stopped after four timesteps before producing a reference. Therefore full-case
G0 and G1 remain **UNVERIFIED**. The short smoke does not close those gates or
authorize P2.

Build hygiene note: the `ROM_closure` CMake target writes its ignored executable
to `examples/ROM_closure/neko` in the source tree. The target replaced a
pre-existing ignored binary before that behavior was noticed. The candidate
executable was preserved at `/tmp/neko-top-g1-candidate-neko`, and the ignored
source-tree path was restored from the clean baseline build with SHA-256
`f1ba27bf64dbe8eff98b3c838f59f3e6157c27fd54586169b6b87f9f49fe9c28`. The
pre-build binary hash had not been recorded and could not be recovered; no
tracked files, external Neko files, or sibling campaign files were changed.

## ROM_low_Re_mini CPU differential on a separate dependency clone

At the user's direction, the old `neko-top-pod-restack` checkout was cloned
without hardlinks to `/tmp/neko-top-pod-restack-test`; the clone is clean and
the original checkout was only inspected. The test case and mesh were copied
from that clone into separate baseline/candidate scratch run directories. The
ROM source worktrees were the frozen baseline `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`
and candidate `1bcb50eb4dd8493ae1049284a3e6fb42bd37f3b7` (integration ledger
HEAD `422c368d2947b413c0893d9112bc1f4ff37eb8b4`). Both `ROM_low_Re_mini`
targets built in isolated output directories, exit 0. JSON Fortran resolves
to the cloned dependency at `/tmp/neko-top-pod-restack-test/external/json-fortran`.

The original mini case SHA-256 is
`18bf19375d49b152768aa4761ad2c002b026998ed9ba476fd55f26a6a86f2225` and its
mesh SHA-256 is
`e9ca2c0f104fa2a9ac85261fcb84a38a6a612a7da64a08de1f68dd21d91baef7`. The
mesh is 4x2x2 elements. Scratch case copies used `end_time=0.5` with the
original `dt=0.005` (100 steps), `max_iterations=1`, and
`inner_iterations=1`; other solver, recovery, closure, transform, output and
validation settings were retained. With `adjoint_stream.i_stream=80`, a
20-step trial was correctly rejected by the existing peer because it supplied
no adjoint snapshots. That failed setup attempt is retained at
`/tmp/neko-top-g1-rommini-20step-baseline`; it is not counted as a pass. The
100-step runs used two Neko ranks and two Python ranks with Open MPI 5.0.9 and
the existing pySEMTools Python 3.10 environment. Both exited 0, completed one
optimizer iteration with status `validated`, and reported the same objective,
closure, design and sensitivity values. Logs:
`/tmp/neko-top-g1-rommini-100step-baseline/rommini.log` and
`/tmp/neko-top-g1-rommini-100step-candidate/rommini.log`.

A recursive output comparison found the same 107 relative file paths. 101
files are byte-identical. The six byte-different files are the optimizer HDF5
checkpoint, `optimization_data.csv`, two objective-diagnostics CSVs,
`rom_performance.csv`, and the console log. Every non-timing CSV value is
exactly equal; the CSV differences are measured-time columns. The checkpoint's
complete HDF5 dataset values and attributes, including nested groups, are
exactly equal (the container bytes differ). The console-log differences are
timestamps and measured setup/step/communication timings. The exported
reduced-system trees are byte-identical. BDF1 diagnostics ran on both exports
with exit 0; resulting coefficient trajectories are byte-identical
(`rom_reduced_system_trajectory.csv`). Their summaries differ only in the
scratch directory path and report no metadata warnings. This is a reduced ODE
self-replay, not independent FOM accuracy evidence.

This gives a representative CPU E:E/URANS output and evaluation comparison for
the mechanical P1 changes. The horizon and optimizer iteration count are
shortened, and the other legal basis pairs, transforms, closure combinations,
rank layouts, and GPU backends were not exercised here. Those matrix entries
remain explicitly unverified; this result alone is not a full scientific
accuracy claim.

## P2A integrated basis-owner verification

P2A is integrated at `99897a1bbc665670b5e34940d1d4944eed643711` after root
review of both the storage move and teardown order. New `rom_basis_t` owns the
existing trial/test matrices, active/reference Neko vectors and gradients,
family maps, ranks, scalar metric weight, POD overlaps, and cross-mass
provenance. Existing role-specific materializations are intentionally
preserved for this stage; E has not been deduplicated and no selection-aware
projection or numerical kernel was introduced.

The integrated source was checked out to `/tmp/neko-top-p2a-integrated-src`.
Release configure used GNU 14.2 and OpenMPI 5.0.9, with Neko 1.99.9 at the
protected CPU dependency path and JSON Fortran from
`/tmp/neko-top-pod-restack-test/external/json-fortran`. Command:

```sh
cmake -S /tmp/neko-top-p2a-integrated-src \
  -B /tmp/neko-top-p2a-integrated-build-openmpi5 \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DNEKO_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/CPU/neko-top/external/neko \
  -DJSON_FORTRAN_DIR=/tmp/neko-top-pod-restack-test/external/json-fortran \
  -DADIOS2_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top/external/adios2 \
  -DHDF5_ROOT=/scratch/nobis/POSTDOC/NEKO_TOP/neko-top/external/hdf5
cmake --build /tmp/neko-top-p2a-integrated-build-openmpi5 \
  --target neko-top rom_model_smoke \
    ROM_rugby_ball_objective_weight_diagnostic \
    ROM_rugby_ball_production_rom_step_diagnostic \
    ROM_rugby_ball_vector_potential_rom_directional_diagnostic \
    ROM_low_Re_mini -j2
```

Configure and build exited 0. `rom_model_smoke` exited 0 and reported PASS
for initial-state BDF1 adjoint, design BDF1 adjoint, and time-varying enriched
BDF1 adjoint. `ROM_rugby_ball_objective_weight_diagnostic` exited 0. The other
two affected diagnostics compiled; their runtime requires external case/mode
fixtures not available in this checkout. An aggregate diagnostics target
remains blocked by the pre-existing missing `rom_build_deviatoric_strains`
symbol described above.

The integrated `ROM_low_Re_mini` executable then ran the same scratch-only
100-step case used in the P1 comparison, at two Neko/two Python ranks. Exit 0;
the one optimizer iteration reached `validated`. Against the frozen baseline,
the same 107 relative output paths were produced: 101 files were byte-identical;
all non-timing CSV values matched exactly; every nested HDF5 dataset and
attribute matched; the six byte-different files are the checkpoint container,
four timing-bearing CSVs, and console log. The reduced-system export tree was
byte-identical and the BDF1 replay coefficient trajectory matches the frozen
baseline byte-for-byte, with no metadata warnings. Artifacts:
`/tmp/neko-top-g1-rommini-100step-integrated-candidate/` and replay summary
`/tmp/neko-top-g1-rommini-100step-integrated-replay/`.

This verifies the ownership-only P2A stage for the available CPU E:E case.
G2 remains open: P2B/P2C must establish safe selections, projection/metric,
lift/quadrature/revision ownership and lifecycle evidence, followed by
independent review. Other basis pairs and GPU/HIP are still unverified.

## P2B stream reader slice

The first P2B slice is integrated at `dbadc84` (implementer commit
`2737c58df76de62c4d108ac0151826a12691c2c4`, based on `5ac51eb`). It moves the
existing `rom_receive_basis` and `rom_receive_petrov_bases` routines unchanged
into `rom_basis_reader`. `rom_basis_handoff` no longer imports
`state_recover`; `rom_problem` imports the reader. Header order, field payload
order, rank participation, reshape/layout, and all projection and
orthogonalization routines are unchanged. Root inspected the complete diff.

The integrated source worktree is `/tmp/neko-top-p2b-integrated-src` at
`dbadc84`. A Release CPU configure used GNU 14.2 and Open MPI 5.0.9:

```sh
cmake -S /tmp/neko-top-p2b-integrated-src \
  -B /tmp/neko-top-p2b-integrated-build \
  -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  -DCMAKE_C_COMPILER=/scratch/nobis/opt/openmpi-5.0.9/bin/mpicc \
  -DCMAKE_CXX_COMPILER=/scratch/nobis/opt/openmpi-5.0.9/bin/mpicxx \
  -DCMAKE_Fortran_COMPILER=/scratch/nobis/opt/openmpi-5.0.9/bin/mpifort \
  -DNEKO_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/CPU/neko-top/external/neko \
  -DJSON_FORTRAN_DIR=/tmp/neko-top-pod-restack-test/external/json-fortran \
  -DADIOS2_DIR=/scratch/nobis/POSTDOC/NEKO_TOP/MYFORK/neko-top/external/adios2 \
  -DHDF5_ROOT=/scratch/nobis/POSTDOC/NEKO_TOP/neko-top/external/hdf5
cmake --build /tmp/neko-top-p2b-integrated-build \
  --target neko-top rom_model_smoke ROM_low_Re_mini -j2
/tmp/neko-top-p2b-integrated-build/tests/rom_model_smoke
```

Configure, build, and smoke exited 0. The smoke passed the initial-state,
design, and time-varying enriched BDF1 adjoint checks. `ROM_low_Re_mini` was
run from the rebuilt executable using the clean dependency clone at
`/tmp/neko-top-pod-restack-test` for the case runner, Python driver, and JSON
Fortran dependency. Its mesh hash is the clone's original
`e9ca2c0f104fa2a9ac85261fcb84a38a6a612a7da64a08de1f68dd21d91baef7`; the
scratch-only 100-step case file is copied from the preceding frozen-baseline
comparison. The MPMD job used 2 Neko ranks and 2 Python ranks under Open MPI
5.0.9 and exited 0 with optimizer status `validated`.

Compared with the frozen baseline, the run produced 106 files versus 107;
the baseline's captured console log has no file counterpart in this run.
Among matching outputs, only five files differ bytewise: the HDF5 checkpoint
container, `optimization_data.csv`, two objective diagnostic CSVs, and
`rom_performance.csv`. Differences in the CSV files are timing columns;
objective, constraint, coefficient, design, closure, sensitivity, and status
values match. Every nested HDF5 dataset and attribute matches exactly. All 53
files in `rom_output/outer_000/reduced_system` have the same paths and bytes.
The baseline and candidate BDF1 replay trajectories (101 finite rows) are
byte-identical. The replay was performed directly with the diagnostic's
`read_export`, `replay`, and `write_trajectory` functions. A separate attempt
to run the diagnostic CLI completed the replay but then errored in its
eigenvalue serialization (`complex(value)` receives a matrix row); this does
not affect the direct replay comparison and is retained as a diagnostic-tool
limitation. Initial MPMD harness attempts stopped before launch due to
runtime-path configuration; the successful command used the shim at
`/tmp/neko-top-g2-adios-python` to join the existing ADIOS2 Python package and
its installed bindings without modifying dependencies.

This verifies the stream-reader move for the available CPU E:E/URANS path. It
does not complete P2B: pressure/velocity projection ownership and decomposition
remain to be done. P2C and the G2 independent review also remain open. Other
basis pairs, transforms, closure paths, and GPU/HIP remain unverified.

## P2B projection metrics slice

The next P2B slice is integrated at `28b571a` (implementer commit
`92ee9a6abada6f76a54fa77ba26896450e836617`, based on `4361cd2`). It moves
11 existing procedures into `rom_projection_metrics`: `rom_col2_B`,
`rom_col2_Binv`, `rom_weighted_norm`, `rom_apply_velocity_bc`,
`rom_divergence_norm`, `rom_bc_residual_norm`, `rom_weak_continuity_norm`,
`rom_record_rank_stage`, `rom_basis_diagnostics_path_for_outer`,
`rom_integer_string`, and `rom_basis_diagnostics_path`. Root independently
compared the procedure bodies to the base; all match byte-for-byte. The module
groups the shared mass/covector and BC helpers with the checks and reports that
use them, avoiding a dependency cycle or duplicate kernels. Linked Neko `div`,
field copy/add, and vector-BC APIs were inspected. No formulas, solver settings,
call order, output formats, or rank schedule changed.

The integrated source worktree `/tmp/neko-top-p2b-integrated-src` was moved to
`28b571a` and incrementally rebuilt in
`/tmp/neko-top-p2b-integrated-build`:

```sh
cmake --build /tmp/neko-top-p2b-integrated-build \
  --target neko-top rom_model_smoke ROM_low_Re_mini -j2
/tmp/neko-top-p2b-integrated-build/tests/rom_model_smoke
```

Build and smoke exited 0; all three BDF1 adjoint checks passed. The integrated
100-step `ROM_low_Re_mini` run used the same cloned case runner, JSON Fortran,
ADIOS2 Python bindings setup, 2 Neko ranks and 2 Python ranks recorded above.
Final case and mesh are under
`/tmp/neko-top-g2-p2b-projmetrics-finalstatus/`; `run.exit` contains `0`,
`mpmd_ROM_low_Re_mini.log` is retained, and the optimizer ended in `validated`
status. Compared with the frozen baseline, 106 output files were present
(baseline has 107 because its captured `rommini.log` has no file counterpart
in this run). Five comparable files differ bytewise: the HDF5 container,
`optimization_data.csv`, two objective-diagnostics CSVs, and
`rom_performance.csv`. The differing CSV cells are timing fields; all other
compared files are byte-identical. Every HDF5 group, dataset value, and
attribute matches. The 53 reduced-system export files have identical paths and
bytes, and independently replayed BDF1 trajectories (101 finite rows) match
byte-for-byte. This reproduces the reader-slice numerical evidence at the new
integrated SHA.

The focused `ROM_rugby_ball_projection_transpose_diagnostic` and pairing
diagnostic targets compiled. The transpose runtime was attempted with the
cloned mini case, but setup reported 1,536 elements and 331,776 GLL points. It
remained CPU-bound in a projection solve without diagnostic output for 4m25s
and was stopped; its runtime result is **UNVERIFIED**. The pairing diagnostic
was not run. The separate replay CLI also has the eigenvalue serialization
limitation documented above; direct replay functions passed.

This verifies the metrics extraction only. P2B still needs the main
pressure/velocity projection decomposition and ownership; P2C and G2 review
remain open. Other basis pairs, transforms, closure paths, and GPU/HIP are still
unverified.

## P2B projection module boundary

The solver-facing projection implementation is integrated at `f7b97f9`
(implementer commit `14a3a533aa113e1722239795296e9c03ecb21510`, based on
`8f4f57d`). `rom_basis_projection` owns the projection procedures and imports
`rom_projection_metrics`; it has no `state_recover` dependency. The existing
`rom_basis_handoff` is a compatibility facade re-exporting its 11 prior public
projection symbols and the reader's receive entry points. Root compared all 14
moved procedure bodies after stripping comments: no differences. Transport-
specific comments were generalized; rank-provenance output strings are
preserved.

Integrated Release configure/build in `/tmp/neko-top-p2b-integrated-build`
used the same CPU/Open MPI 5.0.9 and cloned JSON Fortran paths documented above:

```sh
cmake --build /tmp/neko-top-p2b-integrated-build \
  --target neko-top rom_model_smoke ROM_low_Re_mini -j2
/tmp/neko-top-p2b-integrated-build/tests/rom_model_smoke
```

Build and smoke exited 0; all three BDF1 adjoint checks passed. The captured
2+2-rank 100-step MPMD run used the same `ROM_low_Re_mini` case/mesh and cloned
runtime as the prior P2B run. Artifacts are under
`/tmp/neko-top-g2-p2b-projection-finalstatus/`; `run.exit` is `0`, and the
optimizer reports `validated`. Against the frozen baseline, the same
scientific file set is present except that baseline `rommini.log` has no
counterpart in this run. The same five output files differ bytewise: the HDF5
container, `optimization_data.csv`, two objective-diagnostics CSVs, and
`rom_performance.csv`; the differing CSV entries are timing values. HDF5
groups, datasets and attributes match exactly. All 53 reduced-system export
files have identical paths and bytes. The two exported BDF1 trajectories each
have 101 finite rows and are byte-identical.

This verifies the projection-module boundary and compatibility facade for the
available CPU E:E/URANS path. It does not complete the P2B algorithm split:
`project_rom_basis_pnpn` still combines workspace setup/lifetime, per-column
pressure/velocity action, checks and reporting. That decomposition is the next
P2B slice. P2C and G2 review remain open; other basis pairs, transforms,
closure paths and GPU/HIP remain unverified.

## P2B aggregate admissibility reporting

At `1753db8` (worker commit `9af115a1e6d6f5e59f3b0cae98a7f9848495665f`),
the aggregate post-continuity admissibility rank report was moved into private
`rom_projection_admissibility_report` in `rom_basis_projection`. The original
count expression, rank calls, reasons, order, and strict/fallback control flow
are unchanged. No metrics, mode loop, projection or orthogonalization formulas
changed.

Integrated `neko-top`, `rom_model_smoke`, and `ROM_low_Re_mini` build passed in
`/tmp/neko-top-p2b-integrated-build`; all three BDF1 smoke checks passed. The
captured 2+2-rank 100-step run is under
`/tmp/neko-top-g2-p2b-projreport-finalstatus/`, with `run.exit=0` and optimizer
status `validated`. Relative to the frozen baseline, the same scientific files
were produced except the baseline-only captured `rommini.log`. The same five
files differ bytewise: checkpoint container, optimization data, two objective
diagnostic CSVs, and performance CSV; their CSV differences are timings. HDF5
groups/datasets/attributes are logically identical, all 53 reduced-system
files match bytewise, and both 101-row BDF1 replay trajectories are finite and
byte-identical.

This verifies the aggregate reporting boundary only. `project_rom_basis_pnpn`
still owns scratch field acquisition/lifetime, the per-mode pressure/velocity
action, norm checks, and final orthogonalization/truncation/reporting. Those
stages remain the next P2B work; G2 is not passed.

## P2B scratch ownership at `d74381e`

Integrated the `rom_projection_scratch_t` owner and ran a fresh CPU build in
`/tmp/neko-top-p2b-integrated-build`, followed by
`/tmp/neko-top-p2b-integrated-build/tests/rom_model_smoke`; both passed. The
2+2-rank `ROM_low_Re_mini` run used the runner, Python, case, mesh and JSON
Fortran dependency from `/tmp/neko-top-pod-restack-test`; output is in
`/tmp/neko-top-g2-p2b-scratch-finalstatus/`, with `run.exit=0` and outer
optimizer status `validated`.

Against `/tmp/neko-top-g1-rommini-100step-baseline/`, the candidate has the
same 106 scientific files. Byte differences are limited to the checkpoint
container and four CSV files; all non-timing objective/design/closure values
match, while CSV timing fields differ as expected. Recursive HDF5 comparison
found all 11 datasets and attributes logically identical. All 53 reduced
system export files match bytewise. Independent BDF1 replay through
`rom_reduced_system_diagnostic.py` produced 101 finite rows at retained rank 9;
the trajectories match bytewise.

At `62c3f42`, zeroing `u_zero`, `v_zero`, and `w_zero` moved into
`rom_projection_scratch_acquire` immediately after the final field request.
The worker's normalized caller/acquire sequence matched the prior sequence;
its isolated `neko-top`, `rom_model_smoke`, and `ROM_low_Re_mini` build passed,
and the smoke checks passed. The exact-SHA integrated build/smoke also passed
in `/tmp/neko-top-p2b-integrated-build`. The exact-SHA 2+2-rank mini
differential completed in `/tmp/neko-top-g2-p2b-scratch-62c3f42/` with
`run.exit=0` and outer status `validated`. It produced the same 106 scientific
file paths as baseline. All non-timing CSV columns match; all 11 checkpoint
datasets/attributes match logically; all 53 reduced-system export files match
bytewise; and the 101-row, finite rank-9 BDF1 replay trajectory matches
bytewise. Byte-level differences are confined to the HDF5 container and four
CSV files; the CSV differences are timing columns. This verifies the scratch
ownership change at the integrated SHA.

The candidate test worktree, build and case outputs are isolated under `/tmp`;
the previous `/scratch/.../neko-top-pod-restack` checkout was not modified or
used as the case runner. The per-mode pressure solve remains in
`project_rom_basis_pnpn`: an extraction was rejected before edits because the
solve's scratch fields are reused by adjacent diagnostics and a helper would
require broad field/output arguments (D019). P2B and G2 remain open.

## P2B per-mode action at `587c751`

The private `rom_project_basis_mode` helper now owns one mode's staging,
continuity pressure/velocity action, projection-pass logging and norm checks;
the caller still owns aggregate admission, CSV rows, fallback, rank decisions
and final orthogonalization. The purpose-built diagnostics record contains
one mode's results. Root independently normalized the extracted body against
base `62c3f42` and found exact equality of all executable statements and call
order; no scientific changes.

The integrated CPU build used
`/tmp/neko-top-p2b-integrated-clone-build-587c`, with
`JSON_FORTRAN_DIR=/tmp/neko-top-pod-restack-test/external/json-fortran` and a
temporary `/tmp` Neko pkg-config shim redirecting only JSON metadata. CMake's
JSON cache and compile flags resolve to the clone. `ldd` resolves
`libjsonfortran.so.9.3` to that clone. Targets `neko-top`, `rom_model_smoke`,
and `ROM_low_Re_mini` built successfully; `rom_model_smoke` passed all three
BDF1 checks.

The 2+2-rank run used the case runner, Python, mesh and JSON dependency from
`/tmp/neko-top-pod-restack-test`; output is
`/tmp/neko-top-g2-p2b-mode-action-587c751/`, `run.exit=0`, outer status
`validated`. Against the frozen baseline, the same 106 scientific file paths
were produced. All non-timing CSV columns match; the only byte-different CSV
files contain timing values. HDF5 comparison found 11 datasets and attributes
logically identical. All 53 reduced-system files match bytewise. Independent
BDF1 replay has 101 finite rows at retained rank 9 and is byte-identical.
Only the checkpoint container and four timing-bearing CSV files differ
bytewise. This verifies the per-mode extraction on the integrated SHA.

The clone's `json-fortran.pc` had contained stale absolute paths copied from
the previous sibling checkout. Those paths were corrected inside the `/tmp`
test clone; the old checkout was not modified. The JSON shared-library bytes
at the stale and cloned paths were SHA-256 identical
(`fd2548de76c13fa6259fa57c5431c62498cf5915d2cae1e3f594e2838698fd97`). The
final `587c751` build and run used clone paths verified in CMake, compiler and
runtime resolution.


## P2B projection diagnostics at mini dimensions

To keep CPU diagnostic cost bounded, the projection diagnostics used an eight-element temporary mesh with the `ROM_low_Re_mini` case dimensions. Both the frozen source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` and candidate `587c751` builds were isolated. The transpose diagnostic exits 1 on each with the same numerical metrics: all three Krylov calls report convergence; idempotence error is `8.2463e-13`, BC residual is zero, and transpose relative error is `3.2554e-2` versus the `1e-6` threshold. The third solve's reported relative Schur residual is `9.5486e-1`; weak continuity remains `2.6268e-12`. The identical baseline result classifies this as a pre-existing diagnostic failure, not a regression. The transpose property remains an open G2 item; projection mathematics is unchanged pending a separate scientific decision.

The independent no-KSP pairing diagnostic passes on both baseline and candidate; the CSVs are byte-identical (SHA-256 `8316451055f4767e349a2c54556e59c9038ae2dbb4fa51485bc6e0719596c8ec`). Full logs, executable outputs, mesh and case are under `/tmp/neko-top-g2-p2b-projection-checks-mini/`; builds are under `/tmp/neko-top-p2b-integrated-clone-build-587c` and `/tmp/neko-top-g2-transpose-base-build`. Do not treat this failure as a pass.


## P2C lift staging ownership at `793daaa`

The GLL host vector staging copies for velocity lift, velocity gradients, scalar lift/reference and scalar gradients now belong to `rom_lift_t`. The native field-based lifts remain unchanged, and the distinct GL representations remain in `rom_overintegration_t`. The worker diff is byte-identical to the integrated source diff. At the original fixed-assembly refresh point, free/init/`field_to_vector` operations retain their sequence; the corresponding free calls remain at their original cleanup points. Consumer expressions are redirected mechanically, including the existing export view pointer targets. No formula, operator call or output schema changed.

A fresh isolated Release build of `neko-top`, `rom_model_smoke` and `ROM_low_Re_mini` passed at the exact source patch; `rom_model_smoke` passed its initial-state, design and enriched BDF1 adjoint checks. Build tree: `/tmp/neko-top-p2c-lift-stage-build2`; source: `/tmp/neko-top-p2c-lift-stage-src`.

The 2+2-rank `ROM_low_Re_mini` differential used the cloned runner/case and candidate executable from the isolated source tree. It exited 0 and reached `validated` in `/tmp/neko-top-g2-p2c-lift-stage-openmpi-587c751/`. Against the immediately preceding candidate at `587c751`, it produced the same 107 scientific files. Byte differences were the HDF5 checkpoint container, four timing-bearing CSV files, and the per-run log. All non-timing CSV values match. Recursive HDF5 comparison found 11 datasets and attributes logically identical; the reduced-system export files match bytewise. Independent replay wrote 101 rows, and the trajectory CSV is byte-identical. The replay script exits after writing the trajectory with a pre-existing eigenvalue-summary `TypeError` (`only length-1 arrays can be converted to Python scalars`); the trajectory artifact itself was compared successfully, and this script issue is not counted as a pass.

This verifies the lift staging ownership slice only. Revision-aware invalidation, same-rank changed-value refresh, selection ordering, candidate A→B→A, repeated initialization/free and memory/device lifetime measurements remain open for P2C/G2. The projection transpose diagnostic also remains a baseline failure as recorded in D022.


## P2C projected-cache revision key at `adba3b9`

The active basis owner now tracks 64-bit value and storage revisions. Fixed materialization and adaptive trial/test refresh advance value revision; rebuilt or released active storage advances storage revision. The fixed projected-convection cache captures and compares both revisions, while preserving its prior adaptive/dealias eligibility, rank checks, cache-shape guard and explicit invalidations. No spatial/operator expression changed. The isolated Release build of `neko-top`, `rom_model_smoke`, and `ROM_low_Re_mini` passed; smoke passed. Build tree `/tmp/neko-top-p2c-revision-build`, source `/tmp/neko-top-p2c-revision-src`.

No existing lightweight target reinitializes one live `rom_problem_t` with a different same-rank basis, so that direct invalidation case is not separately exercised. The exact-SHA differential is recorded below. P2C and G2 remain open.


The exact `adba3b9` 2+2-rank mini differential completed in `/tmp/neko-top-g2-p2c-revision-adba3b9/`; `runner.log` records launcher setup and `mpmd.log` retains full MPMD output. The case uses velocity and scalar fields, and exported metadata confirms `convection_dealias: true`, so this run exercises the GL velocity/scalar path with its existing single mass weighting. The outer optimization status is `validated`. Compared with `793daaa`, scientific output file paths match; byte differences are confined to the checkpoint container and four timing-bearing CSVs. All non-timing CSV columns match. Recursive checkpoint comparison found all 11 datasets/attributes logically identical. All reduced-system export files match bytewise. Independent replay produces 101 finite rows; `replayed_trajectory.csv` is byte-identical. The replay script emits its previously noted eigenvalue-summary `TypeError` after writing the trajectory; it is recorded separately and is not counted as a pass.

The P2C revision-key slice passes its integrated mini differential. It does not directly exercise a same-rank changed-value reinitialization on the same live problem object, because no lightweight existing target covers that lifecycle. The cache key and authoritative version updates are reviewed in the source; that dedicated refresh case remains unverified.


## P3 reduced-operator ownership and common assembly at `e187ffd`

`rom_operators_t` now owns reduced coefficient blocks and spatial cache state,
with one explicit-input assembly path shared by fixed and adaptive operators.
Spatial basis, quadrature and lift storage remain in their existing owners. A
first differential exposed a quadratic sign-order regression; the final
implementation negates velocity convection before adding scalar transport,
preserving the prior velocity/scalar sequence. Luna High's independent
boundary review confirmed the fixed and adaptive call ordering; review notes
are in `.agents/evidence/g3-review/p3-boundary-review.md`.

The focused cache-revision, objective-weight and scalar-transport diagnostics
pass. The exact integrated CPU build of `ROM_low_Re_mini` succeeds. The final
2+2-rank differential at source `e187ffd` used the G1 reference case and mesh
(SHA-256 `dc9f4200…` and `e9ca2c0f…`) under
`/tmp/neko-top-p3-operators-mini-candidate-final/`. Against
`/tmp/neko-top-g1-rommini-100step-baseline/`, all stable CSV values match;
all 53 reduced-system export files are byte-identical, including `Q.csv`
(`ac0d5430…`); all 27 logical HDF5 datasets/attributes match; and the full
output tree has only the same five timing/container byte differences as the
prior P1 comparison. `rom_validation.csv` is byte-identical
(`18e29720…`) and reports the same values. The run retains the known direct-POD
admissibility warnings and one-iteration optimizer nonconvergence present in
the reference; this is architectural equivalence evidence only. G2 remains
partial and is not a scientific pass. P3/G3 is accepted for this tested CPU
configuration; other configurations and GPU/HIP remain unverified.


## Independent P2A–P2C review at `adba3b9`

The Luna High read-only review found no candidate regression in the tested implementation slices, but recommends **G2 UNVERIFIED**. P2A storage, P2B projection refactor and P2C lift/revision-key slices pass within their exercised scope. Remaining checks include direct same-rank changed-basis refresh and selection reordering, A→B→A, repeated initialization/free, memory and device lifetime, broader supported configuration coverage and GPU/HIP. The projection-transpose diagnostic fails identically on frozen baseline and candidate and remains a known baseline failure; no scientific projection change is authorized by this refactor. Full findings are in `.agents/evidence/g2-review/p2a-p2c-independent-review.md` and D025.


## P2B cotangent pairing diagnostic at `adba3b9`

Added `ROM_rugby_ball_projection_cotangent_pairing_diagnostic` as a diagnostic-only test; production code and frozen references are unchanged. The test checks the primal mass pairing, then compares local `B*y` and `GS_ADD(B*y)` inputs to the expected local `B*P(y)` result. For the four diagnostic solves only, it saves the case pressure solver settings, uses `abs_tol=1e-12`, `rel_tol=0`, `max_iter=1600`, and restores the original values before exit. Only primal pairing is a hard assertion.

The test was built and run on identical eight-element `ROM_low_Re_mini`-dimension fixtures in candidate `adba3b9` and frozen baseline `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Both CSVs are byte-identical (SHA-256 `ec426100742e2fbe84e03d7670c692d285f4c7e339d435328b809dbe4fd065c7`). Primal mass pairing relative error is `3.2525e-13` (threshold `1e-6`); local `B*y` cotangent relative error is `9.9903e-2`; `GS_ADD(B*y)` relative error is `3.3639e-15`. All four Schur solves converged with true relative residuals between `2.07e-12` and `2.54e-12`. This establishes that the representation discrepancy is present in the frozen baseline and that the primal pairing passes under the tightened diagnostic solver; it does not determine the intended caller representation. Since the production caller supplies `cdtp`-weighted local contributions, the scientific interpretation remains open. No production correction is authorized under this refactor, and G2 remains **UNVERIFIED**.

Candidate build/run logs and both CSVs are in `/tmp/neko-top-g2-cotangent-diag-build.log`, `/tmp/neko-top-g2-cotangent-tight-run/`, and `/tmp/neko-top-g2-cotangent-baseline-build.log`. Baseline configure/build logs are `/tmp/neko-top-g2-cotangent-baseline-configure.log` and `/tmp/neko-top-g2-cotangent-baseline-build.log`; source worktree is `/tmp/neko-top-g2-transpose-base-src`. The case fixture is `/tmp/neko-top-g2-cotangent-mini-run/` and the candidate diagnostic worktree is `/tmp/neko-top-g2-cotangent-diag-src`.


## F:F CPU configuration probe at `adba3b9`

An isolated 2+2-rank F:F mini run used the eight-element `ROM_low_Re_mini` mesh, 100 time steps and identical candidate/frozen-baseline case JSON (SHA-256 `7191742794117d8808cc7326412c98a4a7b5bb84d73eded38be40a4999038bbc`). The case selected `basis.forward=forward`, `basis.adjoint=forward`, `admissibility_projection=pressure`, and kept all other run settings fixed between source revisions. Candidate run directory `/tmp/neko-top-g2-matrix-ff-pressure/`; baseline `/tmp/neko-top-g2-matrix-ff-pressure-base/`; source SHAs are `adba3b9` and `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` respectively. Both MPMD commands exited 0.

The two `rom_validation.csv` files are byte-identical (SHA-256 `328f81ec066537f9882731bca8dbf3af00d512daeaf2898c74d97af6a02f9ecb`). Both record `validation_passed=F`, objective error `1.5877396e-4`, and objective-gradient error `7.2990246e-2`; thus this test does not meet the full-order validation gate and is not a G2 pass. The four-row `optimization_data.csv` has no differences in its 16 non-timing columns; the two `rom_performance.csv` files match in their 12 non-timing columns. The ROM output trees each contain 66 files with identical paths; only `rom_forward_seconds`, `rom_adjoint_seconds`, and `mma_seconds` fields in two objective-diagnostics CSVs differ. All 18 checkpoint groups/datasets have identical values/attributes. This verifies candidate/baseline equivalence for this F:F probe while exposing a reproduced baseline validation failure. The separate `direct_pod` F:F attempt (without a baseline reproduction) is not accepted as evidence because it emitted the explicit nonadmissibility warning.

## F:A CPU configuration probe at `adba3b9`

An isolated 2+2-rank F:A mini run used the eight-element `ROM_low_Re_mini` mesh, 100 time steps and identical candidate/frozen-baseline case JSON (SHA-256 `ac09508d10cba89a739b41c35276d01e2301bbbd02d0f305cb1da73d9573aa2e`). The case selected `basis.forward=forward`, `basis.adjoint=enriched`, `admissibility_projection=pressure`, and disabled URANS/scalar closure. Candidate and baseline runs are in `/tmp/neko-top-g2-matrix-fa-candidate/` and `/tmp/neko-top-g2-matrix-fa-baseline/`; source SHAs are `adba3b9` and `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` respectively. Both MPMD commands exited 0.

The `rom_validation.csv` files are byte-identical (SHA-256 `cfd371508bf6d0abc48a63a975d9233be4fe55a7c66416cf0119f48f30049e3c`); both record `validation_passed=T`, objective error `3.957570051e-3`, and objective-gradient error `1.794349757e-2`. However, both runs emit forward and adjoint admissibility warnings stating that the scientific gate was not met and the ROM is not validated. Stable optimization/performance columns and all 18 checkpoint objects match. The ROM output trees each contain 66 files with identical paths; only three timing fields in two objective-diagnostics CSVs differ. This establishes candidate/baseline equivalence for this tested F:A path, not scientific validation or G2 passage.

## F:E CPU configuration probe at `adba3b9`

An isolated 2+2-rank F:E mini run used the eight-element `ROM_low_Re_mini` mesh, 100 time steps and identical candidate/frozen-baseline case JSON (SHA-256 `9c0a804a6d69095842d3b5f4853107323a1e94b3b78ea58386086f23924de764`). The case selected `basis.forward=forward`, `basis.adjoint=enriched`, `admissibility_projection=pressure`, and disabled URANS/scalar closure. Candidate and baseline runs are in `/tmp/neko-top-g2-matrix-fe-candidate/` and `/tmp/neko-top-g2-matrix-fe-baseline/`; source SHAs are `adba3b9` and `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` respectively. Both MPMD commands exited 0.

The `rom_validation.csv` files are byte-identical (SHA-256 `426508f9d32a13b43d41b8b618324d6ac78d80ae7f82a6afa5553c68c2b4a850`); both record `validation_passed=T`, objective error `3.874458246e-3`, and objective-gradient error `1.682448339e-2`. However, both runs emit forward and adjoint admissibility warnings stating that the scientific gate was not met and the ROM is not validated. Stable optimization/performance columns and all 17 checkpoint objects match. The ROM output trees each contain 66 files with identical paths; only three timing fields in two objective-diagnostics CSVs differ. This establishes candidate/baseline equivalence for this tested F:E path, not scientific validation or G2 passage.

## Repeated same-rank outer refresh probe at `adba3b9`

To exercise the live MPMD refresh path, the F:E pressure-projection mini case was run for two outer optimizer iterations on the eight-element mesh. Only `optimization.solver.max_iterations` changed from 1 to 2; the identical candidate/baseline case hash is `bb16c04324f5b657772089778b5c58dedd6582f25f9e92ca0c13428ba7f7178a`. Candidate and frozen baseline source SHAs are `adba3b9` and `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`. Runs are isolated in `/tmp/neko-top-g2-repeat-refresh-candidate/` and `/tmp/neko-top-g2-repeat-refresh-baseline/`.

Both logs show two streamed handoffs with raw forward/adjoint mode counts 8/1. `rom_performance.csv` records a projected-tensor cache miss followed by a hit in each outer iteration on both source revisions. The `rom_validation.csv` files are byte-identical (SHA-256 `53fb5052f6cb84c7a658f27b336e92f9539fffd9ed4bc7e2cbf6d244921df4fa`); both outer rows have `validation_passed=T`. However, both forward and adjoint projection warnings recur in both iterations, and the requested two-iteration optimizer exits without convergence, so the case remains engineering-only.

All non-timing columns in the seven-row optimization CSV and four-row performance CSV match. All ten streamed basis `.npy` files, POD singular-value and time-coefficient CSVs, validation CSV and gradient diagnostics match bytewise. Both checkpoint files contain 17 logically identical HDF5 objects, datasets and attributes. The 132-file `rom_output` trees have identical paths; only four objective-diagnostics CSV files differ, in timing values. This verifies candidate/baseline equivalence through repeated same-rank refresh and per-iteration cache miss/hit on CPU. It does not directly test revision-key mismatch after an unannounced in-place mutation, A→B→A selection ordering, repeated free/init, memory high-water or device lifetime. G2 remains UNVERIFIED.

## P4A/P4B reduced time and adjoint ownership

P4A is integrated at `54618b1`. `rom_time_scheme` owns BDF1 integration and the factor cache; `rom_trajectory_t` owns the sampled state/time arrays and model/basis value/storage revisions. The integrated Release CPU build and focused ownership, model smoke, objective-weight, reduced-system export, exact BDF1 adjoint, time-varying closure, and nonorthogonal-dictionary diagnostics pass. The ownership diagnostic verifies changed timestep/model generation factor refresh and stale basis provenance rejection. These are focused software/lifecycle checks, not a full scientific validation.

P4B moves the exact Euler/BDF1, time-varying closure, projected, and tensor adjoint recursions from `rom_model` into `rom_adjoint`, with model, stored trajectory, and optional integrator factor passed explicitly. The equations and production call order are unchanged. The same focused CPU diagnostics pass after extraction. A 2+2-rank `ROM_low_Re_mini` run on the frozen 100-step G1 case completed with Neko `Normal end`; comparison against `/tmp/neko-top-g1-rommini-100step-baseline/` found 107 identical file paths, all stable CSV values equal, the 53-file reduced-system export byte-identical, and the checkpoint datasets/attributes logically identical. `rom_validation.csv` is byte-identical (SHA-256 `18e29720e6d04980159ce6dfe2d18ee54b2cecf4a8c4b76515dc2774cd85ae2d`). Four timing-bearing CSVs and the run log differ in bytes. Both runs repeat the same direct-POD continuity warnings and one-iteration optimizer nonconvergence. This is CPU architectural-equivalence evidence only; it is not scientific admissibility or completion of G4. Other basis pairs, transforms, GPU/HIP, and projected cross-space equivalence remain unverified.

P4C is integrated at `f7d8389`. `rom_sensitivity` owns replicated temporal correlation sums/outer products, raw unweighted physical density assembly, and the Brinkman `map_backward` → `get_sensitivity` → average-SEM `project_sensitivity` adapter. `rom_problem` retains adaptive mode-motion density and lifecycle/timing. The focused CPU diagnostic passes exact `r=2` and projected `e=3,r=2` correlation shapes and raw density checks with a nonuniform mask. An independent P4A–P4C boundary review found no arithmetic/order, ownership, device-copy, or MPI-reduction regression; it identified that the new diagnostic was missing from the aggregate diagnostic target, which was corrected. Mapping and mapped-gradient checks remain part of broader application evidence.

The first P4C MPMD attempt used the isolated diagnostics build, which had HDF5 disabled; after the full application reached checkpoint writing it stopped with `optimizer: HDF5 support not enabled`. This run is not comparison evidence. Rebuilding the integrated application with the HDF5-enabled CPU Release build and rerunning in `/tmp/neko-top-p4c-sensitivity-hdf5-candidate/` completed with Neko `Normal end`. Against the frozen G1 baseline it produced the same 107 file paths, all stable CSV values, all 53 reduced-system export files bytewise, and logically identical checkpoint data. `rom_validation.csv` is byte-identical (SHA-256 `18e29720e6d04980159ce6dfe2d18ee54b2cecf4a8c4b76515dc2774cd85ae2d`); byte differences are four timing-bearing CSVs and the run log. The same direct-POD admissibility warnings and optimizer one-iteration nonconvergence reproduce. This establishes E:E CPU architectural equivalence only; G4 remains partial pending projected FA/FE mapped-gradient/covector and lifecycle coverage. GPU/HIP and broader configurations remain unverified.

A second 2+2-rank CPU check used the existing F:E pressure-projected mini fixture (case SHA-256 `9c0a804a6d69095842d3b5f4853107323a1e94b3b78ea58386086f23924de764`) and current P4C source, with output in `/tmp/neko-top-p4c-fe-candidate-current/`. Against `/tmp/neko-top-g2-matrix-fe-baseline/`, the validation CSV is byte-identical (SHA-256 `426508f9d32a13b43d41b8b618324d6ac78d80ae7f82a6afa5553c68c2b4a850`), all stable CSV columns match, the 46-file reduced-system export is byte-identical, and checkpoint datasets/attributes match logically. Four timing-bearing CSVs differ in bytes. The one-file inventory difference is the run wrapper/log naming (`run.sh` plus `mpmd_ROM_low_Re_mini.log` in the archived baseline versus `rommini.log` in the current output). Forward and adjoint pressure-projection gate warnings and one-iteration optimizer nonconvergence are identical. This supports projected cross-space CPU architectural equivalence for this case; the baseline itself says the ROM is not scientifically validated, so this is not a scientific pass or complete G4.

## P5A transform interface smoke

At `db9934d`, none/algebraic operations are represented by `rom_basis_transform_t`; the projected path still uses this algebraic scaling before its existing pressure projection. `ROM_rugby_ball_basis_transform_contract_diagnostic` passes its JVP/VJP pairing check (relative error `3.4694e-18`, threshold `100*epsilon`) plus reference immutability and A→B→A checks. The adaptive sensitivity smoke was run on one CPU rank with `ROM_low_Re_mini` dimensions, explicit dealiasing/URANS closure disablement, and an assembled full-domain eight-mode trial basis; it completed with objective `1.88349396E+01`. The run emits the existing warning that algebraic adaptive sensitivity is experimental/unverified. This smoke checks executable lifecycle and is not scientific validation. Build and case artifacts are in `/tmp/neko-top-p5a-transform-build/` and `/tmp/neko-top-p5a-algebraic-smoke/`.

## P5B unified transform operations and vector-potential ownership

Integrated at `56c7c77`. `rom_basis_transform_t` owns the reference design vector and exposes common column apply/pullback operations through runtime alternatives for none, algebraic, projected and vector-potential transforms. Projected operations retain the existing `rom_basis_handoff` projector. Vector-potential operations delegate to the native `rom_vector_potential_t` numerical implementation and own its potential cache, exact-dedup mode maps, and prepare/free lifecycle. `rom_problem` no longer owns duplicate reference potential/design state or the VP mapping arrays in `rom_basis`. Existing explicit invalidation remains conservative. No equations or discrete operators changed.

The exact integrated Release CPU build completed. The direct transform contract diagnostic passes its JVP/VJP pairing (relative error `3.4694e-18`) and immutability/A→B→A checks. The manufactured VP wrapper diagnostic reports zero forward and pullback error, preserves the existing reconstruction/gauge diagnostics, and retains three Poisson solves after repeated prepare/free. The `ROM_low_Re_mini`-dimension eight-mode adaptive smoke completes with objective `1.88349396E+01`; the existing experimental/unverified algebraic-sensitivity warning remains. These are focused software/lifecycle checks, not scientific validation. Projected full application still reaches the pre-existing continuity/cotangent gate; one VP production fixture stops during reference Poisson construction. Those fixture outcomes do not establish wrapper regressions, and G5 remains UNVERIFIED.

A current-source HDF5-enabled 2+2-rank E:E CPU run used the frozen G1 case and mesh (case SHA-256 `dc9f4200…`) in `/tmp/neko-top-p5b-e-e-candidate/`; a repeat from frozen source `ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` is in `/tmp/neko-top-p5b-e-e-baseline-repeat/`. Both completed normally with the same one-iteration optimizer nonconvergence. Against the frozen repeat, candidate objective/validation differences are at most `3.9e-13`, POD singular/time-coefficient differences about `2e-14`/`3.2e-15`, and logical checkpoint difference `7.58e-14`. Spatial POD basis max relative differences are `2.95e-11` and `9.12e-11`; frozen-source self-repeat differences are `5.91e-11` and `8.16e-11`. The candidate spread is within observed baseline repeat variability; the output is not byte-identical, and this run does not exercise adaptive transform alternatives. Baseline projection-transpose/admissibility issues remain explicitly unresolved. G2 is partial; G5 and GPU/HIP are unverified.

## P6A URANS closure owner and projection lifecycle

The URANS closure ownership slice is integrated at `6ab6477`; a root-found
knot-array alias defect was fixed at `94800cb`. `rom_urans_closure_t` in
`rom_closures.f90` owns the received reference fields and handoff metadata,
projection into its reduced knot operators/lifts, lifecycle, and time
interpolation. Projection reuses the established `rom_build_symmetric_strains`
and `rom_assemble_urans_closure` kernels. The BDF1 model, time scheme, adjoint,
and exporter consume this owner; a compatibility extension preserves the
existing manufactured diagnostic type. The projector copies owned knot times
before reinitializing the reduced representation, so the input remains valid
through the copy.

The integrated HDF5-enabled Release CPU build linked `neko-top` and
`ROM_low_Re_mini`; focused BDF1, adjoint, export, and nonorthogonal dictionary
targets compiled. The time-varying BDF1/NumPy oracle passes after the alias fix:
state, lambda, and adjoint errors `5.55e-17`, `1.39e-17`, and `1.74e-17`,
gradient relative error `3.28e-11`, with quadratic Taylor decrease. The reduced
BDF1 adjoint FD relative error is `1.9272e-12`; the nonorthogonal dictionary
trajectory/objective/sensitivity checks pass; reduced-system export passes.
`ROM_rugby_ball_urans_closure_owner_diagnostic` populates closure-owned
reference fields, calls the production `project` operation, and verifies all
three knot times and each reduced operator/lift against the unchanged assembly
kernels. It reports exactly zero errors and releases the received fields after
projection.

A full-horizon 2+2-rank CPU production attempt did not finish its ROM handoff
within the 300-second cap; it is not comparison evidence. A shortened 10-step
probe failed earlier because E:E adjoint POD had no snapshots. Mark full
production URANS handoff equivalence **UNVERIFIED**. These fixture limits do
not change the focused ownership result. Eddy-viscosity, memory, spatial-POD
closure ownership, functional reuse, G6, and GPU/HIP remain open.

## P6 boundary review and URANS streamed-field projection rerun

The focused independent P6 review found no blocking ownership, numerical
extraction, native objective/window, or native constraint defect. P6/G6 remains
partial: full production closure fitting, constrained optimizer equivalence,
and GPU/HIP behavior are not established. The review reran the memory owner,
spatial owner, and objective-weight diagnostics successfully.

The knot ownership hazard is fixed in `rom_urans_closure_project`: it copies
the received knot times before `init_reduced` replaces the destination's
owned array. The focused `ROM_rugby_ball_urans_closure_owner_diagnostic`
populates the owner's received-field storage, invokes the production `project`
path and checks every knot time, reduced operator and lift against the existing
assembly kernels. A rerun against the integrated source reports exactly zero
error for all three quantities. The first rerun attempt omitted the required
case mesh from its scratch directory and stopped before the test; the corrected
run used a copied `ROM_low_Re_mini` case and mesh under `/tmp` and passed.

## P7A shared LAPACK dense solves

The handwritten reduced LU factorization and vector/transpose/multiple-RHS
solves now use `lapack_interfaces` generic GETRF/GETRS wrappers for `sp` and
`dp`. The linked Neko reports `rp=dp`; the configured system LAPACK uses the
default LP64 integer ABI. Factors and pivots remain owned by the existing BDF1
cache, which continues to key them by model revision and `dt`. GETRS handles
normal, transpose and all matrix right-hand sides from one factorization. The
legacy absolute pivot cutoff and non-finite-input rejection remain.

Focused CPU evidence: the dense diagnostic passes pivot-requiring nonsymmetric
forward/transpose solves with zero error, multi-RHS with max error
`8.88e-16`, direct forward/transpose solves with zero error, and the existing
nonsymmetric quadratic derivative check (`1.20e-11`). Singular and
sub-epsilon pivot probes exit through the expected rejection. The factor-cache
revision/`dt` invalidation diagnostic passes. The time-varying BDF1/adjoint
diagnostic passes (`6.92e-11` FD gradient relative error,
`1.90e-11` state-dot relative error, quadratic Taylor decrease).

The fresh 2+2-rank CPU MPMD run used the same `ROM_low_Re_mini` case and mesh as
the P6 comparison, completed with `Normal end`, and retained the validation
pass decision. Relative path inventories match (103 non-log/non-input files).
Stable CSV numeric differences are at or below `5.92e-13`; reduced-system
trajectory differences are at most `5.56e-16`; checkpoint design differs by
`4.44e-16`; the POD basis relative norm difference is `1.29e-12` (largest
absolute entry difference `2.45e-10`). Timing and expected floating-point text
differences mean files are not byte-identical. `rom_validation.csv` retains the
same objectives and pass flag, with gradient-error difference `3.30e-16`.
The logged Neko total was `187.3291 s`, versus `184.7874 s` for the preceding
P6 run; this is an uncontrolled whole-run measurement dominated by SEM/MPMD
work, so it establishes no dense-kernel speedup. No GPU/HIP or `qp` build was
tested. The independent focused review passed for the linked CPU `dp` ABI.
Artifacts: `/tmp/neko-top-p7a-candidate/`,
`/tmp/neko-top-p7a-timevarying.log`, and `/tmp/neko-top-p7a-near-singular.log`.

## P6B native objective reuse (focused CPU scope)

ROM objective kind, mask, window, and scalar target are now read from the
initialized Neko-TOP `problem_t` objective objects through a narrow read-only
definition interface. Objective weights remain on the existing ROM JSON path
to preserve continuation behavior. The full-order and reduced time-window
membership now share `base_functional`'s endpoint predicate; its mixed dp/rp
helper retains the full-order comparison precision. The ROM time-window
measure uses the same predicate.

The Release CPU build of `neko-top`, `ROM_low_Re_mini`, and both focused
objective diagnostics passed. One-rank `ROM_rugby_ball_objective_definition_diagnostic`
exercised the actual `rom_problem%init_from_json` adapter and reported
`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. The one-rank
`ROM_rugby_ball_objective_weight_diagnostic` passed its existing raw-objective
checks plus exact and just-outside window endpoint checks. A current-source
2+2-rank E:E `ROM_low_Re_mini` run then completed the representative 100-step
CPU comparison. Compared with the frozen G1 baseline output, all 104
non-log/non-input output paths match; all stable CSV values, the 53-file
reduced-system export, and logical checkpoint objects match. Timing fields
were excluded from comparison. `rom_validation.csv` is byte-identical
(SHA-256 `18e29720e6d04980159ce6dfe2d18ee54b2cecf4a8c4b76515dc2774cd85ae2d`)
and both runs report validation passed. Candidate output is
`/tmp/neko-top-p6-cpu-differential-candidate/`; baseline output is
`/tmp/neko-top-g1-rommini-100step-baseline/`. This case is unconstrained and
has memory/spatial/URANS closure fitting disabled.

A `rom_memory_closure_t` owner
now retains the calibrated explicit/history operators and performs the
unchanged BDF1 defect fit; `rom_problem` coordinates reference recovery and
diagnostic export. The one-rank `ROM_rugby_ball_memory_closure_owner_diagnostic`
passes both history and temporal-only manufactured fits, reproducing the
known defect map to `1e-12` and verifying temporary fit storage is released
while runtime operators remain owned. The full streamed-reference fit and
candidate/baseline production comparison were not run for this closure. The
eddy-viscosity scalar contribution is also owned by
`rom_eddy_viscosity_closure_t`; shared methods add it to homogeneous implicit
blocks and compute homogeneous viscous objective energy for both ROM model
variants. Focused one-rank checks pass for matrix and energy contributions,
including the disabled case. Calibration still uses `rom_problem`'s streamed
reference/model search because it coordinates the ROM trajectory and fit
window. The weighted spatial POD fit, operator and fit diagnostics are now
owned together by `rom_spatial_closure_t`; ROM retains the recovery and
spatial snapshot assembly coordination. Its focused one-rank CPU diagnostic
recovers a manufactured forward-family operator exactly, checks the model
linear contribution, and writes the established three spatial fit CSV files.
ROM optimizer constraint evaluation now delegates to the initialized native
`problem_t` constraint list and its existing raw sensitivity getters. The
objective-definition diagnostic adds a native volume constraint and exercises
that value/sensitivity path. The E:E mini case has no production volume
constraint, so constrained optimizer equivalence remains unverified. Full
streamed-reference closure fits, G6 review, and GPU/HIP remain open.

## P7B operation-scoped device contraction tables

ROM assembly now keeps a private, non-owning device-address table alive for
each stable test-vector family during one operator assembly. The table reuses
Neko's `device_glsc3_many` kernel across trial columns; vector storage and all
host arithmetic remain unchanged. Table allocation/copy, each kernel call, and
release remain included in `rom_device_collective_seconds`; collective call
and element counters increment once per batch. Tables are freed before the
assembly routine returns, while their vectors are still alive.

The Release CPU build of `neko-top`, `ROM_low_Re_mini`, and the focused
assembly/closure diagnostics passed in `/tmp/neko-top-p5a-transform-build/`
(`/tmp/neko-top-p7b-build.log`). The scalar transport diagnostic checks the
existing scalar block plus the touched scalar-diffusion and rectangular
cross-transport paths against direct weighted formulas; maximum relative
errors are `6.94e-18`, `1.73e-18`, and `3.47e-18` respectively
(`/tmp/neko-top-p7b-scalar-1rank.log`). The time-varying URANS/BDF1 diagnostic
exercises the closure contraction at one and two ranks; assembly error is
`2.78e-17`, finite-difference gradient error `6.92e-11`, and state-dot error
`1.90e-11` (`/tmp/neko-top-p7b-urans-1rank.log`,
`/tmp/neko-top-p7b-urans-2rank.log`). Earlier one- and two-rank CPU assembly
comparisons cover the initial mass, Brinkman, diffusion, convection and
Petrov callsites before this final scalar/URANS extension.

The case-based URANS-owner and CPU assembly diagnostics were rebuilt, but a
fresh invocation stopped before entering their tested routines because the
loaded case object reported `case.mesh_file` absent. The previously recorded
URANS streamed-field `project()` test still passed with zero knot-time,
operator, and lift errors (D039); this failed rerun supplies no new numerical
evidence. GPU/HIP pointer-table execution and performance remain unverified,
so no accelerator speedup is claimed and G7 remains partial.

## P7C bounded CPU convection projection

For CPU `dp` and larger reduced ranks (`n>=1024`, `r>=16`, `e>=16`),
Petrov convection assembly packs weighted test modes and bounded trial
mode-pair panels, then calls Neko's linked `mxm_wrapper`. Temporary panel
storage is capped at 32 MiB and the existing packed `NEKO_COMM` reduction is
retained. Small-rank, device and non-`dp` calls keep the existing contraction
route. Native Neko `conv1`/`strain_rate` routines do not match this assembled
weighted tensor contract and derivative ownership semantics.

The Release CPU diagnostic uses `n=203401` local values (the mini-case local
DOF count), `r=e=16`, and compares production dispatch with the existing
local-contraction oracle. Relative tensor error is `8.760385e-15`, maximum
absolute error `6.957634e-11`; independent 1/2-rank checks pass. The latest
one-rank focused mean was `5.361394 s` for local contractions and `1.074482 s`
for the panel path (about `4.99x`). This measures the projected tensor kernel,
not end-to-end case performance. A separate rectangular production-dispatch
test uses `n=4096,e=17,r=16`; relative error is `1.935891e-15` at both one and
two ranks (max absolute errors `1.59e-11` and `3.18e-11`). Its direct array
oracle uses independent test/trial fields and reproduces the `(test,advect,
state)` tensor order before the packed MPI sum. A real case entering this
large-rank path remains untested. GPU/HIP and other precision execution remain
unverified; G7 is partial. Evidence: `/tmp/neko-top-p8-rectangular-run.log`,
`/tmp/neko-top-p8-rectangular-2rank.log` and the earlier mini-DOF log.

## P8 integrated CPU build and focused checks

At integrated P7C SHA `1eb90e2` plus the current P8 integration edits,
`neko-top` and `ROM_low_Re_mini` build in Release mode. The full
`ROM_rugby_ball_diagnostics` target also builds in parallel after assigning
each executable a private Fortran module directory; previously its shared
`user.mod` output raced across targets. The current vector-potential
directional diagnostic was updated to follow P5B's transform-owned members
and now compiles with the integrated API. Logs:
`/tmp/neko-top-p8-integrated-core-build.log`,
`/tmp/neko-top-p8-parallel-diagnostics-build.log`, and the post-rectangular
rebuild `/tmp/neko-top-p8-rectangular-fullbuild.log`.

Focused 1-rank CPU runs pass for operator-cache revision, reduced BDF1 adjoint,
basis-transform contract, scalar transport/diffusion/cross-transport,
blocked convection projection, nonorthogonal dictionary, memory closure owner
and spatial closure owner. The time-varying closure/BDF1 diagnostic passes on
one and two ranks. The blocked projection reports relative error
`8.760385e-15`; the latest mean timings are `5.361394 s` local and
`1.074482 s` blocked. Corresponding logs are `/tmp/neko-top-p8-ROM_rugby_ball_*`
and `/tmp/neko-top-p7c-bdf1-{1rank,2rank}.log`. `ctest -N` reports zero
registered tests; several integration diagnostics require explicit CASE and
streamed-data arguments and were not invoked without their fixtures.

This verifies integrated compilation and focused CPU contracts, not the full
G8 matrix. The correct runtime uses the installed Python 3.10 pySEMTools
environment, linked ADIOS2 2.11 modules, and matching OpenMPI 5.0.9 launcher;
earlier mixed OpenMPI/ADIOS2 launches exited before case output. The fresh
2+2-rank run in `/tmp/neko-top-p8-final-mini/` then completed with Neko
`Normal end` and the expected one-iteration optimizer nonconvergence warning.
The case SHA-256 matches frozen G1 (`dc9f4200…`). Relative to
`/tmp/neko-top-g1-rommini-100step-baseline/`, the non-input/non-log path
inventories match (104 paths). The maximum absolute non-timing CSV numeric
difference is `5.92e-13`; the maximum normalized basis difference is
`7.37e-11`; checkpoint
datasets number 11 on both sides and their maximum absolute difference is
`4.44e-16`. `rom_validation.csv` retains the same validation outcome; its
selected gradient error differs by `3.3e-16`. The candidate Neko elapsed time
was `186.19 s`, comparable to the prior `187.33 s` P7A run but uncontrolled;
no speedup is claimed. The detailed output scan was run by a one-off Python
comparison command because no general output-comparison utility is registered
in the repository.

CASE-driven refresh/closure/vector-potential alternatives, unsupported-config
matrix, output-toggle matrix, GPU/HIP builds and HPC performance remain
unverified. G2/G6/G7 remain partial for the baseline defects and coverage gaps
listed above; no scientific tolerance or reference changed. Independent P8
review found no blocking integration defect. The independent rectangular P7C
test review passed at one and two ranks; G8 remains partial because alternate
case configurations and GPU/HIP/HPC coverage remain unverified.

### P8 CASE configuration diagnostic repair

The checked-in configuration diagnostic previously required two absent mini
example directories and expected stale basis/objective settings for the two
CASE files that are present. It now reads the actual E:E and F:A CASE files,
checks their recorded objective weights, verifies all four parser-supported
basis-pair mappings and the rejected pairs, and retains the nonorthogonal
dictionary/history checks. The matching README now documents the two available
fixtures and their actual settings.

Command: `python3 tests/rom_rugby_ball/formulation_configuration_diagnostic.py`
exited 0. It reports two CASE files checked and four supported mappings
checked. This is configuration and finite-dimensional algebra coverage; it
does not launch any streamed CASE runtime and does not close the G8 alternate
runtime-configuration gap by itself. No production source, numerical
reference or tolerance changed.

A fresh Release build from the integrated checkout also succeeded:
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top
ROM_low_Re_mini -j4` (exit 0; log
`/tmp/neko-top-p8-g8-integrated-build.log`). It used linked CPU Neko 1.99.9,
OpenMPI 5.0.9 wrappers, ADIOS2 2.11 and parallel HDF5 2.0.0.

Initial manual Python-environment attempts did not launch the F:E case. The
user then directed use of the repository's `prepare.env`, which selects the
matching Python/ADIOS2 runtime; the F:E rerun and comparison are recorded in
the following subsection. The failed environment preflights remain in:
`/tmp/neko-top-p8-g8-python310-runtime-check.log` and
`/tmp/neko-top-p8-g8-python311-runtime-check.log`. No package was installed
and no external checkout was changed.

### P8 integrated F:E CPU MPMD comparison

At source checkout `216254b`, build targets `neko-top` and `ROM_low_Re_mini`
passed in the fresh Release build above. The F:E case/mesh were copied from
the established frozen baseline fixture into a clean temporary case directory
without edits. Their SHA-256 values match baseline and prior candidate:
case `9c0a804a6d69095842d3b5f4853107323a1e94b3b78ea58386086f23924de764`,
mesh `e9ca2c0f104fa2a9ac85261fcb84a38a6a612a7da64a08de1f68dd21d91baef7`.
The runtime used the user's requested `prepare.env`, exporting its shell
assignments for child processes, and ran two Python plus two Neko CPU ranks:

```bash
repo_dir=$PWD
cd /tmp/neko-top-p8-g8-fe-integrated
set -o pipefail
set -a
source "$repo_dir/prepare.env"
set +a
export MAIN_DIR="$repo_dir"
export NEKO_BIN="$repo_dir/examples/ROM_low_Re_mini/neko"
export NEKO_RANKS=2 PY_RANKS=2 OMP_NUM_THREADS=1
export LOG_FILE=mpmd_integrated.log
"$repo_dir/examples/ROM_low_Re_mini/run.sh" 2>&1 \
  | tee /tmp/neko-top-p8-g8-fe-integrated-launch.log
```

Neko logs four `Normal end` markers and
both control peers finalize; the launcher exit code was not retained. The
final F:E metadata has `Vf/Va/VE = 8/1/9`. Candidate log and comparison:
`/tmp/neko-top-p8-g8-fe-integrated/mpmd_integrated.log` and
`/tmp/neko-top-p8-g8-fe-integrated-comparison.txt`. The independent review
accepted this as integrated CPU equivalence evidence with no blocking
comparison flaw.

Compared with frozen F:E baseline output
`/tmp/neko-top-g2-matrix-fe-baseline/`, the 95 output artifact paths
(excluding CASE, mesh, launcher script and logs) match. The validation flags
are all `T` on both runs. The current
objective error is `3.874458246148251e-3` and gradient error is
`1.682448338906400e-2`; baseline/current validation CSV numeric differences
are at most `3.55e-15`, gradient diagnostic differences at most `1.07e-14`,
and the largest non-timing CSV difference is `1.41e-10` in projection
diagnostics. Retained basis arrays differ by at most `1.49e-12` relative L2;
the reduced tensor Q absolute difference is `2.14e-13`; 11 checkpoint
datasets differ by at most `5.55e-16`. The baseline and current logs both
contain forward and adjoint admissibility warnings, so this is engineering
equivalence only and does not establish scientific validation. Integrated
F:F runtime, GPU/HIP and HPC coverage remain UNVERIFIED; G8 remains partial.

## Post-P8 architecture continuation: closure fit and basis operations

At commit `8d1ff18`, the frozen eddy-viscosity trajectory fit moved from
`rom_problem` into `rom_eddy_viscosity_closure_t` in
`sources/rom/closures/rom_eddy_viscosity.f90`. The problem driver retains POD
recovery and objective-window selection; the closure receives those explicit
inputs and owns Gram solve, bounded ratio search, trial BDF1 trajectories,
fitted ratio/error state and calibration CSV output. The 9-point coarse grid,
12 golden-section refinements, mass metric, state limit, fit interval and
reported fields are unchanged. The closure-owner diagnostic recovers a known
grid-aligned ratio of `2.5` with zero relative fit error.

`rom_basis_t` now owns fixed-basis GLL derivative allocation/preparation and
trial, test and cross metric assembly. Derivative kernels and gradient reuse
conditions are unchanged from the former driver path. Metric methods call the
existing `rom_assemble_mass`, `rom_assemble_mass_coupled` and
`rom_assemble_cross_mass` kernels, preserving the nonorthogonal F:A metric and
scalar metric weight. No F/A orthogonalisation or storage aliasing was added
by this slice.

Checks on the integrated CPU build:

- `cmake --build build --target ROM_low_Re_mini -j4` — exit 0.
- `cmake --build build --target ROM_rugby_ball_nonorthogonal_dictionary_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; physical trajectory error `1.11e-16`, objective error `1.73e-18`, exact sensitivity error `1.08e-19`, finite-difference error `3.06e-13`. Its added basis-owned trial/test/cross metric check passes.
- `ROM_rugby_ball_memory_closure_owner_diagnostic` — exit 0; the fitted eddy ratio is `2.5` and its manufactured relative fit error is zero.
- A 2+2 F:F run using `prepare.env` exercised the gradient-preparation extraction. Compared with the immediately preceding integrated F:F run, all 93 output artifact paths match; stable CSVs, basis arrays and checkpoint datasets are identical. Both runs retain `validation_passed=F`, objective error `1.58773961329e-4` and gradient error `7.29902464475e-2`. This is engineering equivalence only and repeats the frozen F:F validation failure. The run preceded the final commit's basis metric wrapper additions; those wrappers are covered by the focused nonorthogonal dictionary diagnostic, while a full case rerun on `8d1ff18` has not been made.

F:F comparison details: `/tmp/neko-top-arch-basis-ff-comparison.txt`; run log:
`/tmp/neko-top-arch-basis-ff/mpmd_arch_basis.log`. G2/G6/G7 and G8 remain
partial. The next implementation work is basis dictionary sharing and
responsibility migration, closure-specific fit/config ownership, and narrow
decomposition of the listed `rom_problem` routines. GPU/HIP and HPC remain
unverified; no performance claim is made.

## Equal-space basis storage sharing (`d9cf05f`)

Active trial/test vector tables in `rom_basis_t` are now pointer views. The
fixed assembly path selects shared mode and gradient tables only for equal-rank
same-space CPU Galerkin construction. Petrov, constrained-enriched,
rank-mismatched and device paths keep distinct role storage. Adaptive mode
refresh avoids copying a shared trial table onto itself; basis teardown
nullifies aliased test views before releasing the owning trial vectors.

Focused check:

- `cmake --build build --target ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; the explicit shared mode/gradient owner lifecycle check passes. The nonorthogonal F:A oracle remains at trajectory/objective/sensitivity errors `1.11e-16`/`1.73e-18`/`1.08e-19`; finite-difference sensitivity error is `3.06e-13`.

Integrated boundary check: build `ROM_low_Re_mini` and run the preserved F:F
case with two Python and two Neko ranks under the user-designated
`prepare.env`. The run completed with four `Normal end` markers and both
control peers finalized. Against `/tmp/neko-top-g8-ff-integrated`, all 93
artifact paths match; stable CSV numeric values have zero differences, basis
arrays are bitwise identical, and all checkpoint numeric datasets are
identical. Both runs record `validation_checked=T`, `validation_passed=F`,
objective error `1.5877396132900871e-4`, and gradient error
`7.2990246447518559e-2`. This establishes CPU engineering equivalence for the
shared storage path and repeats the frozen F:F scientific validation failure.
It does not establish GPU/HIP behavior or a performance improvement.

Run directory: `/tmp/neko-top-shared-basis-ff/`; comparison was made against
the immediately preceding integrated F:F run. The Conda activation helper
reported an inaccessible user `.condarc` during the later offline comparison
attempt; the comparison then ran successfully using the environment's Python
executable directly. This did not affect the completed MPMD run.

## Basis-owned state reconstruction (`efba4de`)

`rom_basis_t` now owns trial/test velocity and scalar coefficient
reconstruction. The problem driver keeps the physical lift choice and conversion
from the resulting vector to a Neko field. Trial coefficients must match the
retained trial rank; test coefficients may use the existing enriched test rank.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; basis-owned trial and test velocity reconstruction each matches its original dictionary in the nonorthogonal F:A fixture. The BDF1/adjoint oracle remains at trajectory/objective/sensitivity errors `1.11e-16`/`1.73e-18`/`1.08e-19`; finite-difference sensitivity error is `3.06e-13`.

This extraction has focused coverage; no second full MPMD comparison was run
because the immediately preceding shared-storage boundary already completed
its integrated F:F comparison. GPU/HIP and broader scalar reconstruction paths
remain unverified.

## Memory closure evidence ownership (`0534a97`)

The memory closure now owns fit logging, calibration CSV export and cleanup of
its temporary training arrays. `rom_problem` keeps reference streaming,
recovery and retained-coordinate mass projection, then passes explicit outer
iteration, time origin, root/output policy and setup duration. The closure
retains the original forward-family index map so exported target headers keep
the same labels.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_memory_closure_owner_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_memory_closure_owner_diagnostic` — exit 0; fit evidence reporting on the non-root path clears fit arrays while retaining the operator. The manufactured fit residual is `3.88e-16`; eddy-viscosity calibration still recovers ratio `2.5` with zero error.

The root CSV-writing branch is structurally moved with filenames, field order,
precision and family-index labels preserved; it has not received a fresh full
production closure-fit comparison. No scientific fit rule changed.

## Spatial closure residual ownership (`bbe604c`)

`rom_spatial_closure_t%form_residual_targets` now owns the reduced spatial
closure defect equation. The problem driver still recovers each spatial POD
state, forms gradients and evaluates the high-order reduced convection. It
passes the sampled convection and lift contribution together with the existing
linear and quadratic ROM operators; the closure returns the target matrix
before its existing weighted SVD fit.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_spatial_closure_owner_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_spatial_closure_owner_diagnostic` — exit 0; a manufactured case with nonzero linear and quadratic reduced terms reconstructs the prescribed residual and the fitted operator has zero relative residual.

This keeps snapshot generation and output coordination with the problem
because they depend on streamed POD recovery, live Neko fields and the ROM
output context. No full spatial-closure production fit comparison was run.

## ROM volume-constraint definition ownership (`27feaeb`)

`rom_volume_constraint_t` under `rom_objectives` now owns the supported
constraint's JSON parser, disabled sentinel, max/min inequality and raw
gradient sign. `rom_problem` retains the Neko design contraction, SEM mask,
device transfer and MMA sensitivity staging. This removes its separate
constraint parser and duplicated value/sign branches while preserving the one
supported unmapped volume constraint and the existing raw sensitivity
convention.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini/` — exit 0; native objective definitions match the ROM adapter, and the ROM volume constraint verifies disabled, maximum and minimum signs.

No constrained full-order/ROM MPMD comparison was run; native constraint
sensitivity equivalence remains a separate open objective.

## ROM objective configuration ownership (`28f3720`)

`rom_objective_config_t` now owns ROM objective switches, weights, masks, time
windows and scalar reference value. Configuration reads objective kind, mask,
window and scalar reference from Neko's initialized native objective
definitions, then reads ROM-only weights and Brinkman dealias overrides from
case JSON. `rom_problem_t` no longer parses objective JSON or stores duplicate
objective switches/windows/masks. The diagnostic audit reads the new owner.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini/` — exit 0; reports `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.

No objective formula, weight, window or dealias policy changed.

## Adaptive basis reference lifecycle (`d3c26de`)

`rom_basis_t` now captures its immutable adaptive mode snapshot, the reference
design factor and transform-specific vector-potential reference cache as one
operation, and releases those resources through a matching owner method. The
problem driver supplies the selected transform, design field, quadrature
weights and only supplies the Pn/Pn fluid for vector-potential preparation.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic -j4` — exit 0.
- Build `ROM_rugby_ball_basis_transform_contract_diagnostic` and `ROM_rugby_ball_vector_potential_rom_directional_diagnostic` — exit 0.
- Objective-definition diagnostic on `ROM_low_Re_mini.case` — exit 0.
- `ROM_rugby_ball_basis_transform_contract_diagnostic` — exit 0; algebraic transform JVP/VJP relative error `3.4694e-18`.

The vector-potential directional diagnostic was built but not run. No transform
equation, mode ordering or reference policy changed.


## Eddy-viscosity fit-window ownership (`2325bf2`)

Move the union of configured objective windows, clipping to the simulation
interval, and the empty-window full-trajectory fallback into
`rom_eddy_viscosity_closure_t`. The problem driver still owns ordinary POD
reference recovery/projection and passes the closure an explicit interval.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic -j4` — exit 0.
- `ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini/` — exit 0; objective definitions pass, including clipped-window and empty-window fallback checks.

The closure's sampling and calibration equations are unchanged.


## ROM source organization (`998df25`)

Move the implementation sources into `basis/`, `operators/`, `schemes/`,
`closures/`, `objectives/`, `sensitivity/`, `math/` and `io/`. Update the
explicit CMake source list and the source-path citation in the Neko reuse note.
This was a mechanical relocation; module contents and APIs did not change.

Checks:

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_spatial_closure_owner_diagnostic -j4` — exit 0 after CMake regeneration.
- Objective-definition diagnostic — exit 0 (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`).
- Memory and spatial closure owner diagnostics from `/tmp` — exit 0; residuals `3.88345e-16` and `0`.


## Basis projection entry points (`a410180`)

Expose trial and test basis projection through distinct `rom_basis_t` methods
that delegate to the existing Neko-backed forward and adjoint projectors. Route
all local ordinary, constrained-enriched and Petrov handoffs through these
methods. The test projection remains a separate operation because its adjoint
boundary treatment differs.

Checks: CPU app, projection diagnostic and blocked projection diagnostic
targets build. The blocked CPU projection diagnostic passes at rectangular
`test_rank=17, trial_rank=16` and at the large rank-16 case. Direct case-based
projection remains unrun because the required mode-field fixture is absent.
No projector contract changed.

## Projected family metric ownership (`f8003c4`)

Move the GLL weighted coupled Gram check that determines whether each projected
family is already orthonormal into `rom_basis_t`. Keep the fast check CPU-only;
device inputs continue through the established backend orthogonalizer. Forward
and adjoint families are still checked independently.

Checks: CPU app and nonorthogonal dictionary diagnostic build; the diagnostic
passes the new family metric checks and the existing BDF1/objective/adjoint
coordinate-invariance regression (errors `1.11e-16`, `1.73e-18`, `1.08e-19`;
FD sensitivity error `3.06e-13`). No cross-family orthogonalization or metric
weighting changed.


## Shared quadratic state derivatives (`827ef10`)

Add the common reduced quadratic gradient operation in `rom_objectives` and use
it for viscous, Brinkman, scalar-mixing and enriched cross-space state
derivatives. It retains the existing `Q*x` matrix action, explicit denominator
choice, and fitted viscous multiplier.

Checks: CPU mini-app and objective-definition diagnostic build; objective
diagnostic passes its manufactured gradient assertion, and the nonorthogonal
dictionary trajectory/objective/adjoint regression passes (objective error
`1.73e-18`, exact sensitivity error `1.08e-19`, finite-difference error
`3.06e-13`).

## Closure runtime switch ownership (`5e0e48a`)

Move memory, spatial and URANS enable flags to their closure owners, and move
the spatial closure FD-check flag alongside its cutoff and fitted operator.
`rom_config` still validates cross-closure compatibility and unsupported
combinations; the problem driver no longer duplicates runtime closure flags.

Checks: CPU mini-app and memory/spatial/URANS closure owner diagnostic targets
build. Memory and spatial manufactured diagnostics pass with residuals
`3.88e-16` and `0`; the URANS owner projection diagnostic passes with three
zero errors.


## Molecular full-stress operator ownership (`ceaebd1`)

Move physical symmetric-strain construction and the reduced molecular
full-stress implicit/lift contributions from `rom_problem` into
`rom_operators_t`. The method reuses existing strain and URANS closure
assembly kernels, replaces the implicit molecular block as before, and
subtracts the lift contribution from the constant.

Checks: `ROM_low_Re_mini` and the URANS closure owner diagnostic build. The
owner diagnostic compares the new method against direct strain/kernel assembly
and passes; knot projection errors remain zero.

A build of `ROM_rugby_ball_urans_deviatoric_ax_diagnostic` is unavailable with
the linked Neko checkout because it does not export
`adjoint_fluid_pnpn::ax_helm_deviatoric_t`; this is recorded as an existing
diagnostic API mismatch and was not changed as part of this package.


## Adaptive transform candidate factors (`f0beebb`)

Move formation of `D=1+tau*chi`, `D_ref/D`, the optional vector-potential
`D_ref/D-1` factor, and the existing candidate projection threshold into the
common transform base. The problem driver retains scratch lifetime and applies
the selected transform to physical modes.

Checks: `ROM_low_Re_mini`, basis-transform contract and vector-potential
directional diagnostic targets build. The algebraic transform contract
diagnostic passes its factor checks and JVP/VJP pairing (`3.47e-18`). The
vector-potential directional diagnostic was built but not run. No transform
formula or threshold changed.

## Objective trajectory ownership (`80222d5`)

Move integration of configured objective windows, shared quadratic values,
Brinkman trajectory moments and reduced state-gradient assembly into
`rom_objective_config_t%evaluate_trajectory`. The problem driver retains
trajectory freshness checks, scratch allocation/release, the design-volume
constraint handoff and publication of the resulting objective fields.

Checks: `ROM_low_Re_mini` and the objective-definition diagnostic rebuild on
CPU. The diagnostic passes a manufactured one-dimensional objective value and
terminal gradient check, then reports
`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. The concurrent 2+2 mini-case in
`/tmp/neko-top-current-mini-e2e/` uses a pre-extraction executable and cannot
verify this change; its run remains in progress.

## Objective design-pullback moments (`ea2e368`)

Move reduced viscous and Brinkman first/second trajectory moments into
`rom_objective_config_t%pullback_moments`. These replicated coefficient-space
contractions do not require MPI reduction. Adaptive evolution moments and the
spatial mode cotangent contractions remain in `rom_problem`.

Checks: CPU mini-app plus objective-definition and nonorthogonal dictionary
diagnostics build. The objective diagnostic passes a manufactured first/second
moment check. The nonorthogonal physical trajectory/objective/exact sensitivity
errors are `1.11e-16`, `1.73e-18`, and `1.08e-19`; finite-difference error is
`3.06e-13`. No objective weighting or spatial derivative formula changed.

## Shared adaptive state-metric assembly (`adfec2e`)

At this historical integration, route adaptive trial and constrained-adjoint
test mass assembly through `rom_operators_t%assemble_state_mass`. This method
was later removed when metric ownership converged on `rom_basis_t` (see the
current implementation entry below).

Checks: CPU mini-app, URANS owner and objective diagnostics build. The objective
diagnostic compares manufactured uncached and cached coupled metrics; both
return `34` for the selected one-node data. The concurrent 2+2 FOM run is still
progressing but uses a pre-change executable and is not evidence for this
package.

## Fixed/adaptive basis-metric convergence (`2f1d20f`)

Move scalar-coupled trial/test metric construction, including validated cached
scalar mass contributions, into `rom_basis_t%assemble_trial_metric` and
`%assemble_test_metric`. Fixed setup and adaptive reassembly now use the same
basis owner. Remove `rom_operators_t%assemble_state_mass` as duplicate metric
ownership.

Checks: CPU mini-app, basis/operator ownership diagnostic (including cached
trial/test scalar metric values), scalar transport diagnostic, and
nonorthogonal BDF1/objective/sensitivity regression build and pass. Scalar
transport, diffusion and cross-transport relative errors remain
`6.94e-18/1.73e-18/3.47e-18`; nonorthogonal trajectory/objective/sensitivity
and finite-difference errors remain `1.11e-16/1.73e-18/1.08e-19/3.06e-13`.
Cache eligibility, scalar weights and local/global reduction semantics are
unchanged. No fresh integrated MPMD comparison was run for this package.

## Projected basis-family preparation (`92bc76d`)

Move the repeated family mass-orthonormality shortcut and the 3-field versus
coupled velocity/scalar orthonormalization dispatch into
`rom_basis_t%prepare_projected_family`. The constrained loader invokes it once
for each family and retains the established concatenation, append-only family
indices and provenance handling.

Checks: CPU mini-app, objective-definition and nonorthogonal dictionary targets
build. Objective/mass owner diagnostics and the nonorthogonal trajectory,
objective and sensitivity regression pass. A direct constrained local basis
runtime fixture is unavailable, so this call path is compile-verified but
runtime-unverified. Forward and adjoint families remain independent; there is
no cross-family orthogonalization.

## Adaptive derivative preparation reuse (`019acaa`)

Route adaptive velocity/scalar mode derivative preparation through the same
`rom_basis_t%prepare_gradients` method already used during fixed assembly.
`rom_problem` retains adaptive transformation, eligibility, timing and
revision lifecycle. Its transform scratch fields are returned before basis
work vectors are requested, then reacquired for the later diagnostics.

Checks: CPU mini-app, nonorthogonal dictionary and basis-transform contract
targets build. The nonorthogonal physical trajectory/objective/sensitivity
regression passes at `1.11e-16/1.73e-18/1.08e-19`; algebraic transform
JVP/VJP error is `3.47e-18`. A production adaptive mode update fixture is
unavailable, so runtime remains unverified for this call path.

## Adaptive BDF1 temporal pullback moments (`493f4ae`)

Move the reduced state/adjoint temporal contractions for adaptive mode-density
pullback into `rom_sensitivity_adaptive_bdf1_moments`. It returns replicated
coefficient-space mass, lambda, old/new state and quadratic moments and does
not perform MPI reductions. Spatial mode cotangent assembly stays in
`rom_problem`.

Checks: CPU mini-app and nonorthogonal dictionary diagnostic build. A
manufactured two-step test passes each moment; physical trajectory/objective/
exact sensitivity errors remain `1.11e-16/1.73e-18/1.08e-19`, and FD error is
`3.06e-13`. No BDF1 derivative formula changed.

## Spatial closure retained-coordinate projection (`8a90fe5`)

Move the retained-coordinate solve for streamed spatial-POD snapshots and the
high-minus-low velocity/scalar diffusion residual algebra into
`rom_spatial_closure_t%project_reference`. Snapshot reconstruction, Neko SEM
operator sampling, and fit scheduling remain in the problem driver.

Checks: CPU mini-app and spatial closure owner diagnostic build. The diagnostic
passes both its existing fit/residual case and new manufactured reduced
projection, velocity diffusion, scalar diffusion, and scalar-block correction
checks. The mass solve and all previous residual terms are unchanged.

## Memory closure reference projection (`fad1b21`)

Move the reduced trial-metric solve for the streamed memory-closure reference
into `rom_memory_closure_t%project_reference`. Streamed recovery, basis-family
selection and fit diagnostics remain in the problem driver.

Checks: CPU mini-app and memory/spatial owner diagnostics build and pass. The
memory diagnostic verifies a manufactured nonunit-mass projection before
running the unchanged temporal defect fit. No fit or SVD policy changed.

## Adaptive BDF1 linear mode cotangents (`6e29539`)

Move BDF1 mass, explicit lift diffusion and linear convection mode-cotangent
updates into `rom_sensitivity_accumulate_bdf1_linear_mode_cotangents`. The
sensitivity owner receives basis/lift data, replicated temporal moments and
caller-owned output/work vectors. These pointwise updates require no MPI
reductions; quadratic convection and transform transpose remain separately
owned.

Checks: CPU mini-app and nonorthogonal dictionary diagnostic build. A
manufactured one-state case checks the two mass occurrences; trajectory,
objective and sensitivity errors remain `1.11e-16/1.73e-18/1.08e-19`, with FD
error `3.06e-13`. No residual derivative formula changed.

## Memory closure runtime ownership (`82a91b3`)

Move the frozen memory runtime indices/operator/timescale and its forward
recurrence, explicit residual and exact adjoint recurrence into
`rom_memory_closure_t`. `rom_model_t` owns the closure object; the BDF1
integrator and adjoint delegate closure-specific updates. The URANS
(time-varying) closure remains a separate contract and the existing explicit
combination rejection stays in place. Model export obtains a read-only copy of
the closure runtime data.

Checks: CPU mini-app, memory closure owner and nonorthogonal dictionary targets
build. The memory diagnostic checks manufactured residual/update/adjoint
contributions and the actual two-step model forward-adjoint initial-state
finite-difference pair; the temporal fit residual remains `3.88e-16`. No
memory or BDF1 equation changed.

## Equal enriched-Galerkin basis storage (pending integration)

Use `rom_basis_storage_t%aliases_trial` as an owner/index selection for the
identical enriched-Galerkin test dictionary. Basis row-copy operations and
the short-lived export view resolve to the trial matrix; independent
forward-enriched-adjoint and Petrov spaces keep their own matrices. A
manufactured diagnostic confirms the selected values and absence of a second
matrix allocation. The CPU mini-app and nonorthogonal dictionary diagnostic
build; physical trajectory/objective/sensitivity errors are
`1.11e-16/1.73e-18/1.08e-19`, with FD error `3.06e-13`. A direct production
E:E assembly fixture is not available.

## Adaptive BDF1 mode convection pullback (pending integration)

Move the local velocity quadratic and scalar-advection mode cotangent
contractions into `rom_sensitivity`, alongside their replicated BDF1 temporal
moments. Preserve the CPU blocked-`mxm` path and the backend vector fallback;
the caller owns and reuses the work vector. Neither method performs MPI
reductions. The CPU mini-app and nonorthogonal dictionary diagnostic build.
Manufactured checks cover velocity value/gradient cotangents and scalar
lift/quadratic advection. The physical trajectory/objective/sensitivity errors
remain `1.11e-16/1.73e-18/1.08e-19`, FD `3.06e-13`. A fresh integrated MPMD
comparison remains pending.

## Adaptive initial projection pullback (pending integration)

Move the derivative of the initial coefficient projection through spatial
trial modes into `rom_sensitivity_accumulate_initial_projection_cotangents`.
The driver retains the ROM mass-transpose solve and supplies the homogeneous
full-order initial field plus reduced cotangent. The CPU mini-app and
nonorthogonal dictionary diagnostic build; a manufactured contraction check
and coordinate-invariance/sensitivity finite-difference regression pass. The
initial-condition and adjoint conventions are unchanged.

## Basis dictionary replacement and lifecycle (pending integration)

Centralize trial/test host matrix installation in
`rom_basis_t%set_mode_representations`. Ordinary F:F and supplied diagnostic
bases select one shared matrix; E:E selects the combined enriched matrix;
FE and Petrov paths retain separate matrices. The owner validates an alias
request against exact shape and values, handles prior storage teardown, and
advances the active storage revision. CPU app and nonorthogonal dictionary
diagnostic build; manufactured checks verify shared and independent lifecycle
paths, while coordinate-invariance and finite-difference errors remain
`1.11e-16/1.73e-18/1.08e-19` and `3.06e-13`. Projectors and BC handling are
unchanged.

## Basis teardown lifecycle (pending integration)

Route `rom_problem_free` through `rom_basis_t%free` after releasing the
transformer's adaptive reference state. Remove the driver's duplicate trial
and test matrix cleanup, including alias branching. CPU app and
nonorthogonal dictionary diagnostic build/pass; the manufactured lifecycle
check verifies both shared and independent matrix teardown. Transform
reference and revision behavior are unchanged.

## Initial state basis projection (pending integration)

Move the homogeneous velocity/scalar initial-state inner products and their
single global reduction into `rom_basis_t%project_initial_state`. The problem
driver retains the trial-mass solve. The CPU mini-app and nonorthogonal
diagnostic build/pass; no isolated Neko field fixture is available, so the
full initialization check is pending in the fresh MPMD mini-case. Lift
subtraction, scalar metric weight, and reduction ordering are preserved.

## Adaptive velocity transform application (pending integration)

Move transformed trial-mode application and independent/equal-space test-mode
handling into `rom_basis_t%apply_adaptive_velocity`. Preserve separate
vector-potential family maps and the constrained test projection role. The
problem driver retains design-factor preparation, field scratch, timing and
continuity diagnostics. CPU app, transform-contract and nonorthogonal
diagnostics build/pass; algebraic JVP/VJP error is `3.47e-18`, and physical
coordinate/sensitivity errors remain `1.11e-16/1.73e-18/1.08e-19`, FD
`3.06e-13`. A production adaptive update fixture remains unavailable.

## Shared fixed/adaptive initial projection (pending integration)

Adaptive operator reassembly now calls the same basis-owned initial-state
projection used by fixed assembly, removing its duplicate field-copy, lift
subtraction, weighted contraction and reduction loop. CPU app and
nonorthogonal diagnostic build/pass. The adaptive runtime path awaits the
fresh integrated mini-case; fixed/adaptive mass solve order and projection
weights are unchanged.

## Enriched POD provenance overlaps (pending integration)

Move enriched-to-forward and enriched-to-adjoint weighted metric overlaps
into `rom_basis_t%compute_pod_overlaps`, which owns both coefficient arrays
and their packed global reductions. Remove the duplicate helper from
`rom_problem`. CPU app and nonorthogonal diagnostic build/pass; manufactured
overlaps match explicit weighted products. Original POD coefficients and
metric weights are unchanged.

## Forward/adjoint family provenance (pending integration)

Move retained rank metadata and append-only F/A family maps into
`rom_basis_t%set_family_provenance`. Shared F:F maps both roles to the same
coordinates; distinct forward/adjoint families map the adjoint range after the
forward range. CPU app and nonorthogonal diagnostic build/pass; manufactured
checks cover both mapping policies. No family orthogonalization or cross-mass
convention changed.

## Adaptive BDF1 implicit/objective mode cotangents

Move the local implicit molecular/Brinkman and objective viscous/Brinkman
spatial cotangent contractions into `rom_sensitivity`. CPU `ROM_low_Re_mini`
and the nonorthogonal dictionary diagnostic build; the diagnostic exercises
manufactured value and gradient terms and passes. Physical trajectory,
objective, exact sensitivity, and finite-difference errors remain
`1.11e-16`, `1.73e-18`, `1.08e-19`, and `3.06e-13`. The contraction consumes
replicated temporal/objective moments locally and introduces no MPI reduction.

## Adaptive SEM gradient transpose

Move the device-aware `cdtp` application for spatial mode cotangents into
`rom_sensitivity_apply_sem_gradient_transpose`, keeping scratch ownership in
the problem driver and transform-column pullback in the transform component.
The CPU app and nonorthogonal diagnostic build/pass. The latter does not call
this mesh-dependent operator directly; fresh adaptive integrated CPU coverage
is pending. No derivative operator, weight ordering, or transform equation
changed.

## Shared forward block publication and basis metrics

Route common fixed/adaptive reduced forward block publication through
`rom_operators_t%set_forward_blocks`; retain each path's separate local
assembly flags and enriched test operators. Move active Gram SVD rank and
condition evaluation plus trial/test metadata into `rom_basis_t`, retaining
the existing caller tolerances. Move the Petrov cross-metric construction,
SVD evidence and rejection check to the basis owner, and move the packed F-to-A
cross-metric contraction there while leaving its exported matrix on the
operator owner. CPU app and focused diagnostics build/pass. Manufactured
checks cover forward-block replacement, active metric rank/condition, a
rank-2 identity cross metric, and the selected family cross mass. The
nonorthogonal trajectory/objective/sensitivity/FD errors remain
`1.11e-16/1.73e-18/1.08e-19/3.06e-13`. MPI reduction placement, metric
tolerances, and family ordering are unchanged.

## Direct enriched-family composition

Move append-only F/A dictionary composition into
`rom_basis_t%append_family_columns`, constructing full velocity/scalar rows
directly and removing separate intermediate velocity and scalar matrices.
Each family is still projected and rank prepared independently first. The
CPU app and focused diagnostics build/pass; a manufactured identical F/A
family pair remains duplicated exactly in the appended output. The operation
does not orthogonalize across families or alter boundary treatment.

## Objective result ownership

Store the return value of `rom_objective_config_t%evaluate_trajectory`
directly as the problem's objective result object. Remove duplicate objective,
component-value and total-cost fields; optimizer results, diagnostics and
sensitivity weighting read from the same result. CPU app, native objective
definition diagnostic (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`) and the
nonorthogonal trajectory/objective/sensitivity/FD regression pass. Objective
equations, configured windows and output values are unchanged.

## Transform reference lifecycle ownership

Store the selected polymorphic transform in `rom_basis_t` and route
configuration, immutable design/reference capture, adaptive mode application,
column pullback and teardown through the basis owner. The CPU app and basis
lifecycle diagnostic build/pass. The transform contract passes its algebraic
JVP/VJP check (`3.47e-18`); the vector-potential manufactured diagnostic
passes its Poisson, reference/free, and pullback checks. The user-level
transform selection and problem-owned scratch/timing policy are unchanged.

## Adaptive transform pullback factors

Move preparation of `tau/(1+tau*chi)^2` and the vector-potential
`D_reference/D_candidate - 1` factor into the selected transform implementation.
The expanded CPU transform contract checks both factors and retains the
algebraic JVP/VJP error `3.47e-18`; the nonorthogonal BDF1/objective/sensitivity
regression passes. The implementation preserves Neko's vector helper order,
and the problem driver no longer assembles these transform-specific factors.

## Basis transform operation boundary

Route adaptive reference-size queries, candidate design preparation, pullback
factor preparation and velocity-column pullback through `rom_basis_t`
operations. The adaptive problem driver now works through the basis contract
instead of reaching into the selected transform object. CPU app, transform
contract and basis/cache lifecycle diagnostics build; both focused diagnostics
pass, including the `3.47e-18` algebraic JVP/VJP check. This change only
clarifies ownership and does not change transform equations or scratch lifetime.

## Adaptive basis diagnostic ownership

Move the per-mode strong divergence, weak continuity and BC residual
calculations for adaptive velocity modes into `rom_basis_t`. The problem still
allocates reusable Neko scratch and publishes the maxima. The CPU app and basis
lifecycle diagnostic build/pass, and the nonorthogonal trajectory/objective/
sensitivity/FD regression retains errors `1.11e-16/1.73e-18/1.08e-19/3.06e-13`.
A mesh-specific fixture does not exercise this adaptive diagnostic method.

## Native GLL derivative ownership

Move the GLL vector derivative helper used for spatial closure snapshots into
`operators/rom_spatial_derivatives`. Preserve the device `grad` path and the
host rank-four element remap, with no field allocation or vector copy. CMake
reconfiguration and CPU app/operator diagnostic builds pass; the nonorthogonal
trajectory/objective/sensitivity/FD regression retains errors
`1.11e-16/1.73e-18/1.08e-19/3.06e-13`.

## Spatial closure fit ownership

Move streamed spatial-POD reference projection, high-rank block diffusion,
reconstructed-snapshot convection sampling, residual formation and fit
orchestration into `closures/rom_spatial_closure_fit`. The interface accepts
explicit simulation, basis, lift, weights, scalar, overintegration, reduced
operator and output context; it does not take the problem object. The CPU app,
spatial closure owner diagnostic (`SPATIAL_CLOSURE_OWNER_PASSED`) and
nonorthogonal BDF1/objective/sensitivity regression pass. The available mini
case has spatial closure disabled, so the complete streamed fitter was not
executed end to end. No fit equation or sampling policy changed.

## Constrained family installation ownership

Move independently orthonormalized F/A family installation, append-only E
composition, equal-space storage selection, enriched POD overlaps and family
provenance into `rom_basis_t%install_constrained_families`. The problem keeps
basis reception, mode caps, Neko projection and run metadata. A manufactured
E:E owner check exercises distinct F/A modes and confirms shared trial/test
storage; CPU app, operator/basis diagnostic and nonorthogonal
trajectory/objective/sensitivity/FD regression pass. Cross-family overlap and
rank conventions are unchanged.

## Active basis vector materialization

Move fixed-basis velocity/scalar vector allocation, ordered matrix-row
materialization, trial/test selection, equal-space aliasing and backend
publication into `rom_basis_t%materialize_active_modes`. Mesh weights and lift
staging remain at the problem/mesh boundary. The owner diagnostic checks
materialized values and equal-space pointer identity; CPU app and
nonorthogonal trajectory/objective/sensitivity/FD regression pass. Vector row
ordering and host/device copy behavior are unchanged.

## Fixed/adaptive forward assembly convergence

Combine fixed velocity and scalar operator construction in the shared forward
operator call when ordering permits, matching adaptive reassembly. Preserve a
separate velocity/full-stress/scalar sequence when the URANS full-stress
molecular replacement is active, and combine constrained test-space velocity
and scalar terms. CPU app, scalar transport diagnostic, spatial closure owner
diagnostic and nonorthogonal regression pass. A fresh integrated MPMD
comparison was not run for this package; production fixed assembly equivalence
remains open for an integrated CPU boundary. No discrete operator was changed.

## Compatibility facade removal

Delete the compatibility-only `rom_basis_handoff` module. Production and
focused diagnostic consumers now import the basis reader or projection owner
directly. Update the production gradient diagnostic to configure objective
flags through `rom_objective_config_t`. The CPU app and all affected projection,
production-step/gradient and transform targets build; the transform contract
retains its JVP/VJP error `3.47e-18`. No projection API or handoff behavior
changed.

## Sensitivity-owned initial projection preparation (`0a37170`)

The adaptive sensitivity smoke diagnostic exercises the new sensitivity-owned
homogeneous initial velocity preparation and initial projection cotangent on a
single CPU rank. The case and mesh are the preserved mini F:F fixture copied to
`/tmp/neko-top-adaptive-smoke-current`; the basis is the matching one-rank
8-mode, four-field input from `/tmp/neko-top-p5b-algebraic-smoke-root-final/`.
The diagnostic command, run from that temporary case directory, was:

```bash
/tmp/neko-top-g0-parallel-hdf5/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic \
  ROM_low_Re_mini.case trial_basis.bin
```

It exited 0 with `Adaptive exact sensitivity smoke completed, modes=8,
objective=1.88349396E+01`; finite objective, final state and density checks
passed. The existing experimental algebraic admissibility warning was emitted.
This verifies CPU runtime coverage of the field adapter, not scientific
acceptance of the exact algebraic adaptive model or GPU/HIP behavior.

## Diagnostic API alignment (`226d67a`)

The full `ROM_rugby_ball_diagnostics` aggregate target now builds on the CPU
Release tree. This repaired three stale test references: objective flags and
weights now use `rom_objective_config_t`, the test-only BDF1 closure alias is
removed from trajectory helpers, and vector-potential diagnostics reach the
transform through `rom_basis_t`. The objective-weight diagnostic passes with
raw viscous/Brinkman/scalar values `0.367875`/`0.252875`/`0.152850` and signed
total `42.64462`. The reduced-system export diagnostic exits 0 and emits its
JSON/CSV artifacts under `/tmp/neko-top-rom-export-diagnostic-current-20261212`.
The aggregate target was compiled; it was not run as a suite.

## Fixed/adaptive quadratic descriptor storage (`a94dc80`)

The local quadratic matrix descriptor arrays in fixed and adaptive assembly are
automatic arrays sized from the basis owner's configured trial rank. Individual
matrix allocations retain their existing initialization, assembly and teardown
lifecycle. CPU `ROM_low_Re_mini`, basis/cache revision, scalar transport and
one-rank adaptive exact-sensitivity smoke pass. Scalar transport/diffusion/
cross relative errors are `6.94e-18`/`1.73e-18`/`3.47e-18`; the adaptive smoke
objective is `1.88349396E+01`. This removes heap allocation of the descriptor
arrays only; no timing claim is made.

## Projected Jacobian descriptor storage (`b3233d4`)

The local array of enriched projected convection Jacobian slices is now
automatic, while the actual `e x e` matrices are still initialized only when
projected-adjoint work is selected. CPU app and exact BDF1/nonorthogonal
regressions pass. The standalone manufactured-gradient harness now disables streamed URANS in
its in-memory case because no Python recovery peer is present. It reaches
finite-difference checks but fails the existing map-pullback gate at all tested
step sizes; at `1e-6`, mapped-density pairing error is `1.107e-7` and optimizer
pairing gap is `2.069e-6`. Native admissibility warnings remain. This is not a
pass and does not verify projected-Jacobian runtime. Do not change formulas or
tolerances based on this run. The descriptor change preserves equations and
cache policy; no performance claim is made.

## Scalar transport cache ownership continuation

The scalar mass/diffusion cache builder now belongs to `rom_operators_t`. It
receives only quadrature weights, the scalar metric weight, diffusivity,
forward scalar modes/gradients, lift gradients, and optional constrained
adjoint scalar modes/gradients. The problem driver retains the adaptive CPU
eligibility branch; ineligible paths explicitly invalidate the operator cache.
This preserves the prior host/adaptive-only cache policy and invalidation
behavior.

On the Release CPU build `/tmp/neko-top-g0-parallel-hdf5`, the following pass:

- `cmake --build /tmp/neko-top-g0-parallel-hdf5 --target ROM_low_Re_mini ROM_rugby_ball_scalar_transport_diagnostic ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j2` — exit 0.
- `ROM_rugby_ball_scalar_transport_diagnostic` — exit 0; transport/diffusion/cross relative errors `6.9389e-18`/`1.7347e-18`/`3.4694e-18`.
- `ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; trajectory/objective/sensitivity errors `1.1102e-16`/`1.73e-18`/`1.0842e-19`; finite-difference error `3.0570e-13`.

This verifies operator arithmetic and adjacent basis/sensitivity behavior. It
does not claim an end-to-end streamed scalar-cache performance result or GPU
coverage.

## Constrained basis handoff ownership continuation

Move the constrained forward/adjoint basis handoff into
`rom_receive_constrained_bases`: ordered stream reception, raw provenance
retention, field/rank/shape checks, native trial/test admissibility projection,
weighted family installation, and retained-family reporting. The problem
routine now invalidates affected operator caches and passes only the simulation,
basis owner and relevant configuration; it receives the scalar-equation flag.
The operations retain their original ordering and arguments.

Release CPU `ROM_low_Re_mini` builds successfully. The basis transform contract
diagnostic passes with algebraic JVP/VJP relative error `3.4694e-18`; the
nonorthogonal dictionary diagnostic passes with trajectory/objective/sensitivity
errors `1.1102e-16`/`1.7347e-18`/`1.0842e-19` and FD error `3.0570e-13`.
The available fixtures do not exercise the streamed constrained-basis handoff,
so that production path remains unverified at this change.

The full `ROM_rugby_ball_diagnostics` aggregate target also builds successfully
on the same Release CPU tree after the constrained basis-reader extraction.
This was a compile integration check only; the aggregate was not executed as a
suite. No new streamed constrained-basis runtime evidence is available.

## Adaptive reduced-model replacement lifecycle

Remove the explicit `rom%free()` immediately before `rom%init()` in adaptive
operator reassembly. `rom_model_init` already begins by freeing its prior
containers, so the extra call duplicated the same teardown. The Release CPU
mini-app builds, and the nonorthogonal BDF1/objective/sensitivity regression
passes at the established errors (`1.1102e-16`, `1.7347e-18`, `1.0842e-19`; FD
`3.0570e-13`). No model contents or initialization order changed.

## Batched contraction pointer descriptor storage

In the three `rom_glsc3_many_*` wrappers, replace per-call heap allocation of
short host `c_ptr` descriptor arrays with automatic arrays whose extent matches
the contraction batch. The device pointer copy remains synchronous and the
Neko batch kernel and its global-reduction semantics are unchanged. The CPU
fallback still performs local contractions followed by the existing packed
reduction; CPU diagnostics cannot verify the device-only pointer-table branch.

The Release CPU build of `ROM_low_Re_mini`, scalar transport and CPU assembly
regression targets passes. The scalar diagnostic reports relative errors
`6.9389e-18`/`1.7347e-18`/`3.4694e-18`. The one-rank CPU assembly regression
passes at tolerance `5.0e-13`; maximum relative Frobenius errors are `0` for
mass, `7.13e-18` diffusion, `7.58e-18` Brinkman, `9.23e-17` convection,
`0` for the four scalar blocks, and at most `4.24e-16` across Petrov terms.
The diagnostic required a temporary case with checkpoint state recovery because
the original URANS case opens an ADIOS2 SST writer and waits for a Python peer;
no production case or thresholds were changed. GPU/HIP behavior remains
unverified, and no performance claim is made.

Follow-up inspection found `rom_glsc3_many_gradient_modes` had no callsites and
was a duplicate of the scalar/vector batched fallbacks. Remove that private
production routine; the snapshot projector continues using its operation-scoped
cached device tables and existing local CPU fallback. The full scalar and CPU
assembly regressions above were rerun after removal and pass unchanged.

Follow-up allocation audit also changed the temporary host pointer arrays in
`rom_snapshot_projector_init` and `rom_device_mode_table_init` to automatic
arrays scoped to their synchronous copy operations. CPU mini-app, scalar
transport and one-rank CPU assembly equivalence checks pass again. The device
pointer-table initialization path still requires GPU/HIP verification.

After the contraction descriptor and unused fallback changes, both
`ROM_low_Re_mini` and the full `ROM_rugby_ball_diagnostics` aggregate target
build successfully on the Release CPU tree. The diagnostics aggregate was
compiled but not executed as a suite.

## Objective trajectory temporary ownership

Move the temporary reduced state, state-gradient and optional enriched-gradient
vectors into `rom_objective_config_t%evaluate_trajectory`; the objective owner
now requests and relinquishes these vectors internally. The problem driver
retains trajectory freshness/readiness checks and passes only persistent
objective-gradient accumulators and model/configuration data. The objective
definition diagnostic passes on a temporary CPU case with streamed URANS
recovery disabled (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`). The
nonorthogonal BDF1 path passes with trajectory/objective/sensitivity errors
`1.1102e-16`/`1.7347e-18`/`1.0842e-19` and FD error `3.0570e-13`. Objective
windows, weights, formulas and gradient accumulation are unchanged.

After objective scratch ownership, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate target rebuild successfully on the
Release CPU tree. This verifies integrated API consumers compile; the aggregate
was not run as a suite.

## Uncached snapshot-projector contraction fallback

Remove the transient `rom_glsc3_many_ptrs` device allocator. The snapshot
projector already owns persistent mode-address tables for device batches in
the supported 2–1024 range. When a table is unavailable, the fallback now uses
`rom_glsc3_local` per mode: on device this calls Neko's globally reducing
`vector_glsc3`; on host it computes rank-local values followed by the existing
packed reduction. The snapshot projector continues to skip host MPI reduction
on device, so no second global reduction is introduced. There is no change to
the normal persistent batch-kernel path.

CPU mini-app, scalar transport and one-rank CPU assembly equivalence tests
pass. The assembly regression remains below `5.0e-13`, with maximum reported
relative errors `3.47e-16` across Petrov terms. GPU/HIP fallback and persistent
table runtime remain unverified; no performance claim is made.

A two-rank run of the same CPU assembly regression also completes successfully
with `OMP_NUM_THREADS=1` and the temporary checkpoint-recovery case. It reports
`ranks=2` and all packed-versus-legacy comparisons below `5.0e-13`; the
Petrov cross-mass relative error is `1.79e-16`, Petrov Brinkman is `1.70e-16`,
and Petrov Brinkman-lift is `1.28e-16`. The output CSV is
`/tmp/rom_cpu_assembly_regression_2rank.csv`. This checks the host-local
contractions plus packed global reduction on multiple ranks; it is not GPU
coverage.

## Adaptive initial-state container reuse

Remove the explicit `initial_state%free()` before `initial_state%init(r)` during
adaptive operator reassembly. Linked Neko `vector_t%init` reuses a same-size
allocation, frees and reallocates only when the size changes, and zeroes the
contents; the explicit free forced a new allocation at every fixed-rank
candidate. The CPU mini-app builds and the nonorthogonal BDF1/objective/
sensitivity regression passes with trajectory/objective/sensitivity errors
`1.1102e-16`/`1.7347e-18`/`1.0842e-19` and FD error `3.0570e-13`.

## Scalar diffusivity field copy

Use Neko `field_invcol3(diffusivity, lambda_tot, rho_cp)` to form
`lambda_tot/(rho*cp)` directly in the diffusivity scratch field. This removes
the full-field copy of `lambda_tot` before division; the `rho*cp` product,
division ordering, vector conversion and reduced scalar operators are
unchanged. Linked Neko `field_invcol3` implements elementwise `a=b/c` on CPU
and device. `ROM_low_Re_mini` builds, and scalar transport plus nonorthogonal
BDF1/objective/sensitivity diagnostics pass at their recorded roundoff errors.
No performance claim; the field operation is API-reviewed but the streamed
production setup path was not run in this diagnostic.

The CPU assembly diagnostic now directly compares `field_invcol3(lambda_tot,
rho*cp)` with the prior copy-then-`field_invcol2` sequence using the live
scalar fields. On one rank the field relative error is exactly `0.0`; the full
assembly regression exits 0 below its `5.0e-13` tolerance.

The direct scalar-diffusivity field equivalence assertion and full packed-vs-
legacy assembly diagnostic also pass on two CPU ranks with `OMP_NUM_THREADS=1`:
field relative error `0.0`, comparison tolerance `5.0e-13`, exit code 0. Output
CSV and filtered log are `/tmp/rom_cpu_assembly_field_invcol3_2rank.csv` and
`/tmp/rom_cpu_assembly_field_invcol3_2rank.log`.

## URANS closure owner access

The URANS F:F reference diagnostic now reads closure enablement, readiness,
outer id and knot times from `rom_problem%urans_closure`, the component that
owns those values. The `neko-top` library and
`ROM_rugby_ball_URANS_FF_reference_diagnostic` compile on the Release CPU
tree. The MPMD diagnostic was not run because the existing local 2+2 SST job
still occupies the CPU resources; no runtime comparison is claimed here.

## Active basis metric validation ownership

Move active trial/test metric evaluation, rank/condition reporting and
rank-deficiency rejection into `rom_basis_t%check_active_metric`. The problem
driver now selects the active mass and supplies only the role-specific
tolerance and same-trial/test policy. The Release CPU library and assembly
regression target build, and the one-rank regression exits 0: scalar field
error `0.0`; packed-versus-legacy relative errors stay below `5.0e-13` (largest
reported `4.23e-16`). The metric log and rank rejection behavior are unchanged.

## Adaptive mode update scratch ownership

The algebraic/vector-potential candidate update now requests only the three
fields consumed by `rom_basis%apply_adaptive_velocity`. Scratch fields used by
the strong-divergence, weak-continuity and boundary diagnostics are requested
only when those diagnostics run. The modified `neko-top` target and the
one-rank `ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic` build on the
Release CPU tree; the smoke exits 0 and reports objective `1.88349396E+01` for
8 modes. It emits the existing experimental algebraic warning, so this checks
the candidate-update/sensitivity lifecycle and finite output only. It does
not verify the experimental derivative or establish a performance claim.

## Shared volume-constraint gradient scale

`rom_volume_constraint_t%gradient_scale(domain)` now owns the raw MMA density
scale used by both the optional standalone constraint-density output and the
production constraint sensitivity matrix. This removes two local copies of
the sign/domain formula without changing the later Brinkman design projection
or its avg-B convention. The objective-definition diagnostic builds and
passes with exact checks for disabled, maximum and minimum constraint scales;
it reports `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.

## Reuse same-rank reduced operator storage

`rom_operators_t%set_forward_blocks` now keeps reduced mass, linear, implicit
and quadratic matrix allocations when their shapes already match the active
rank. It rebuilds storage only when dimensions change; the constant vector
continues through Neko's same-size-reusing `vector_t%init`. The adaptive CPU
smoke retains objective `1.88349396E+01`; the assembly regression exits 0
under `5.0e-13` with largest relative error `4.23e-16`. This establishes
numerical equivalence only; no allocation or timing measurement is claimed.
The operator-cache ownership diagnostic also passes after publishing new
same-rank values and after changing rank from two to one; it verifies both
in-place value replacement and shape-triggered storage rebuild.
Adaptive operator reassembly no longer frees the existing common reduced
blocks before publishing the replacement. Its one-rank smoke still exits 0
with the same objective and the explicit experimental-algebraic limitation.

The independent enriched test-space mass, linear and implicit blocks now use
`rom_operators_t%set_enriched_blocks` from both fixed assembly and adaptive
reassembly. Same-rank storage is reused and shape changes are rebuilt. The
operator ownership diagnostic covers equal-rank replacement and a 2-to-1 rank
change; the adaptive smoke remains numerically unchanged.

## Closure-local configuration validation

Move closure-local value checks for the eddy-viscosity ratio/bound, memory
history time/ridge, and spatial cutoff/FD-enable dependency into the matching
closure `configure` methods. `rom_config` retains cross-closure, basis,
recovery and time-scheme compatibility checks, which need the whole selected
configuration. The integrated Release CPU `neko-top` target and objective
definition diagnostic build; the one-rank diagnostic exits 0 with
`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.

## Candidate operator block ownership

`rom_operators_t%prepare_candidate_blocks` now owns shape-aware preparation and
zeroing of forward/enriched Brinkman and objective blocks for each design
candidate. The operator ownership diagnostic verifies prior candidate values
are cleared at the same rank and forward/enriched shapes rebuild after a rank
change. The adaptive smoke exits 0 with objective `1.88349396E+01`; the
experimental algebraic scientific limitation is unchanged.

The focused closure owner diagnostics also pass on CPU: `MEMORY_CLOSURE_OWNER_PASSED`,
`SPATIAL_CLOSURE_OWNER_PASSED`, and URANS knot projection errors are exactly
zero. These exercise component mathematics, not streamed production closure
fitting or full optimizer equivalence.

## Integrated CPU build after operator/closure continuation

The Release CPU build of `neko-top`, `ROM_low_Re_mini`, and the complete
`ROM_rugby_ball_diagnostics` aggregate succeeds. The aggregate was compiled,
not executed as a suite. The nonorthogonal BDF1/objective/sensitivity
diagnostic also exits 0: trajectory/objective/sensitivity relative errors are
`1.1102e-16`/`1.7347e-18`/`1.0842e-19`, and the finite-difference error is
`3.0570e-13`. The previously running 2+2 MPMD job remains active, so no new
full streamed comparison is claimed.
The focused CPU assembly regression also passes on two ranks (`OMP_NUM_THREADS=1`)
after these changes: scalar diffusivity field error is `0.0`, packed-vs-legacy
relative errors are below `5.0e-13`, and the largest reported value is
`2.06e-16`. CSV output is `/tmp/rom_cpu_assembly_storage_reuse_2rank.csv`.

## Projected convection cache storage reuse

`rom_operators_t%store_projected_tensor` now validates incoming dimensions,
retains its matrix allocations when forward and adjoint ranks are unchanged,
and only rebuilds storage when either shape changes. The cache revision
diagnostic verifies same-shape value replacement, reuse eligibility and a
2-to-1 rank rebuild. Release CPU build and one-rank diagnostic pass; output
ends with `ROM basis ownership and projected-cache revision checks passed`.
No contraction formula, cache key or backend policy changed.

## Volume constraint evaluation ownership

The volume constraint now owns its masked raw-design integral and inequality
evaluation. Both candidate objective assembly and MMA constraint evaluation
call the same `rom_volume_constraint_t%evaluate` method, which uses Neko's
global `vector_glsc3` contraction exactly once. The Release CPU target builds,
and the one-rank objective-definition diagnostic passes disabled, maximum and
minimum evaluation checks (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`). The
raw unfiltered design, mask, SEM weights and existing MMA gradient scaling
remain unchanged.

## Reuse same-shape Brinkman output storage

The Brinkman and Brinkman-objective assembly paths now call `init` only when
an output's dimensions change. Same-shape calls clear and refill the existing
host reduced blocks. The redundant candidate-output `init` calls in
`rom_problem_assemble_candidate` were removed because the operator owner already
prepares those dimensions. Test adapters now reassemble into the same result
objects after setting the coefficient to zero, assert that no prior values
remain, then restore the coefficient and return the original result. Release
CPU build passes; `ROM_rugby_ball_objective_diagnostic` exits 0. The one-rank
packed-vs-legacy CPU assembly regression using
`/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case` exits 0 with all
reported errors below `5.0e-13` (largest relative error `4.24e-16`). The
original streaming case blocked at its standalone ADIOS2 SST writer while the
separate MPMD run was active, so this check used the preserved checkpoint
fixture; no production case was modified. These checks do not claim GPU
allocation or timing evidence.
The rebuilt one-rank adaptive exact-sensitivity smoke also exits 0 on the
preserved eight-mode fixture with objective `1.88349396E+01`; the existing
experimental algebraic admissibility warning remains.

## Candidate block lifetime across trajectories

`rom_problem_free_trajectories` no longer releases candidate operator blocks.
It is called before each candidate evaluation, while `rom_operators_t` owns
those blocks and releases them during full problem teardown. This allows its
shape-aware candidate storage to survive between optimizer evaluations. The
rebuilt Release CPU mini-app target and one-rank adaptive sensitivity smoke
pass; the smoke objective remains `1.88349396E+01` with the known experimental
algebraic warning. No storage crosses basis-rank changes without the operator
owner's shape check.

## Adaptive mode cotangent workspace ownership

The exact adaptive sensitivity path previously allocated and freed three
velocity mode-value vectors and nine mode-gradient vectors per retained mode
on every evaluation. `rom_sensitivity` now owns a reusable workspace that
retains those spatial vectors for equal local point count and rank, clears
values before each accumulation, and rebuilds on shape change. `rom_problem`
passes those arrays to the existing sensitivity kernels and releases them at
its full array teardown. Release CPU smoke passes with objective
`1.88349396E+01`; the operator/cache diagnostic verifies same-shape reset,
rank-change rebuild and repeated free lifecycle. No pullback formula changed.
Workspace reset uses Neko `vector_cfill` so the
host and device mirrors follow the same zeroing contract; GPU runtime remains
unverified.

## Reduced model operator storage reuse

`rom_model_t%init` now retains its mass, linear, implicit and quadratic dense
containers when the state rank is unchanged, replaces their values, clears
runtime memory-closure state and advances the model revision. Shape changes
rebuild all model arrays. The one-rank operator/cache diagnostic passes same
rank replacement and 2-to-1 shape checks. The nonorthogonal BDF1/objective/
sensitivity regression passes at `1.11e-16`/`1.73e-18`/`1.08e-19` with FD
error `3.06e-13`; the adaptive smoke retains objective `1.88349396E+01`.
The URANS BDF1/adjoint diagnostic exits 0 with FD error `6.92e-11`, state-dot
error `1.90e-11` and Taylor residuals from `2.07e-10` to `3.24e-12`. The memory
closure owner diagnostic also passes. Model equations, closure state reset,
and host/device ownership are unchanged.

## Fresh integrated build and closure/basis owner checks at `9232762`

The Release CPU build at source `9232762` completed successfully for
`neko-top`, `ROM_low_Re_mini`, and the complete
`ROM_rugby_ball_diagnostics` target aggregate:

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final \
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
```

The aggregate is compile evidence only. Against that build,
`ROM_rugby_ball_spatial_closure_owner_diagnostic ROM_low_Re_mini.case`,
`ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case`,
`ROM_rugby_ball_urans_closure_owner_diagnostic ROM_low_Re_mini.case`, and
`ROM_rugby_ball_operator_cache_revision_diagnostic` all exit 0 with
`OMP_NUM_THREADS=1`. Spatial fitting reports `SPATIAL_CLOSURE_OWNER_PASSED`
for both scalar-enabled and scalar-free setup; memory fitting reports
`MEMORY_CLOSURE_OWNER_PASSED` with relative residual `3.88345e-16`; URANS knot
projection reports zero errors for knot times, reduced operators and lifts;
the basis/cache diagnostic reports its ownership and revision checks passed.
The diagnostics were run from `examples/ROM_low_Re_mini` using the local
Release binaries. These results validate owner-level CPU behavior only; they
do not establish streamed production fitting, accelerator behavior or a full
MPMD comparison. The older MPMD job was still active during these checks.

## Direct physical-density output at `06c1d8c`

`rom_problem_compute_sensitivity` now computes the raw physical density
directly into the caller's `vector_t`, removing one mesh-sized scratch vector
and a full pointwise vector copy per sensitivity evaluation. The existing
`rom_sensitivity_compute_density` owner already initializes a wrong-sized
destination and clears it before assembly; the adaptive mode-motion
contribution is accumulated into that same output. Optional legacy
`constraint_density` behavior and sensitivity timing boundaries are
unchanged.

The Release CPU build of `neko-top`, the adaptive smoke and the nonorthogonal
dictionary diagnostic succeeds. The nonorthogonal trajectory/objective/
sensitivity errors remain `1.1102e-16`/`1.7347e-18`/`1.0842e-19`; its
finite-difference error is `3.0570e-13`. The adaptive eight-mode sensitivity
smoke exits 0 with objective `1.88349396E+01`; its existing experimental
algebraic admissibility warning remains, so this is not derivative acceptance.
No GPU behavior or performance claim is made.

## Reuse same-rank projected initial state at `54d92b1`

Both fixed and adaptive assembly no longer call `initial_state%init(r)` before
the mass solve. `rom_dense_solve` already initializes a solution only when its
size differs from the RHS and writes every solution entry. Same-rank operator
reassembly therefore reuses the existing initial-state vector, while rank
changes still resize through the solver owner. The Release CPU builds of
`neko-top`, the adaptive smoke and nonorthogonal dictionary diagnostic pass.
The nonorthogonal trajectory/objective/sensitivity errors remain
`1.1102e-16`/`1.7347e-18`/`1.0842e-19` with finite-difference error
`3.0570e-13`; the adaptive smoke exits 0 with its previous objective
`1.88349396E+01` and existing experimental algebraic warning. No basis
projection or solve behavior changed.

A fresh incremental Release CPU build after this package completed for
`neko-top`, `ROM_low_Re_mini` and the full `ROM_rugby_ball_diagnostics`
target aggregate (exit 0). This confirms current integrated compilation; the
aggregate was not executed as a suite.

## Vector-potential correction workspace ownership at `5966516`

`rom_basis_t` now retains the three vector-potential curl-correction vectors
used while transforming trial and test modes. `rom_problem` no longer
initializes and frees three mesh-sized vectors on every candidate update;
`rom_vector_potential_t%apply` prepares the vectors on first use and rebuilds
them if the local size changes. Basis teardown releases this workspace.
Transform, BC and curl order are unchanged. This removes repeated full-field
allocation on this path; no measured performance claim is made.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
diagnostic aggregate passes. The basis transform contract diagnostic passes
with algebraic JVP/VJP error `3.4694e-18`. The manufactured vector-potential
diagnostic exits 0: native curl reconstruction error `3.1970e-8`, divergence
ratio `2.9931e-8`, zero normal-boundary residual, and three construct/free
cycles. Its third Poisson relative residual is `3.3906e-2`; the diagnostic
does not assert a threshold on that reported quantity. The full ROM
vector-potential directional diagnostic remains **UNVERIFIED**: the available
fixture first rejected its enabled URANS closure, and an isolated copy with
URANS disabled and ROM dealiasing off then stopped at the pre-existing
vector-potential Poisson nonconvergence before candidate mode update. GPU
runtime remains unverified.

## Vector-potential apply workspace reuse at `bdc76bc`

`rom_vector_potential_t%apply` now retains the three potential-product vectors,
three input fields, three curl outputs and two curl work fields. They are
prepared on first application, reused by later modes/candidates and freed with
the owning potential object; a changed local size rebuilds them. The basis
transform's apply operation is now `intent(inout)` to express this workspace
lifecycle. Curl inputs, operation order, boundary projection and correction
values are unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
diagnostic aggregate passes. The manufactured vector-potential diagnostic
exits 0 after applying the transform repeatedly: runtime reference and
pullback errors are both zero, curl reconstruction error is `3.1970e-8`, and
the normal-boundary residual is zero. The same diagnostic reports a third
Poisson relative residual of `3.3906e-2` without asserting it. No GPU runtime
or performance result is claimed; the full ROM directional fixture remains
unverified as noted above.

## Current two-rank CPU assembly comparison at `bdc76bc`

Using the preserved checkpoint fixture
`/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case`, the current
Release binary passes the two-rank CPU assembly regression with
`OMP_NUM_THREADS=1`. Scalar diffusivity field error is zero. Packed-versus-
legacy maximum relative Frobenius errors are: mass `1.27e-16`, diffusion
`1.87e-16`, Brinkman `9.71e-17`, Brinkman lift `2.06e-16`, convection
`1.62e-16`, scalar linear `0`, scalar constant `7.48e-17`, scalar quadratic
`0`, scalar implicit `5.74e-18`, Petrov cross mass `1.79e-16`, Petrov
Brinkman `1.70e-16`, and Petrov Brinkman lift `1.28e-16`; the predeclared
comparison tolerance is `5e-13`. Command:

```bash
mpirun -n 2 env OMP_NUM_THREADS=1 \
  /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_cpu_assembly_regression_diagnostic \
  ROM_cpu_assembly.case /tmp/rom_cpu_assembly_after_vp_workspace.csv
```

This verifies the current linked CPU contraction/assembly path on two ranks;
it is not a full MPMD comparison or accelerator result.

## Adaptive transform cotangent workspace reuse (D149, `d7c908c`)

The adaptive sensitivity workspace now retains the three spatial vectors used
as vector-potential transform cotangents. It clears them on each evaluation,
reuses storage when the local point count is unchanged, rebuilds for a changed
local size, and releases them when the transform is not vector-potential or
when the workspace is freed. Pullback operations and reduction behavior are
unchanged.

Against the Release CPU build at `/tmp/neko-top-p8-g8-integrated-build-final`:

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_operator_cache_revision_diagnostic ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_operator_cache_revision_diagnostic` — exit 0; same-shape zeroing, 4-to-5 local-size rebuild, disabled-transform release and repeated teardown pass.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; physical trajectory/objective/sensitivity errors `1.1102e-16`/`1.7347e-18`/`1.0842e-19`; finite-difference error `3.0570e-13`.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin`, from a fresh copy at `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` — exit 0; 8 modes and objective `1.88349396E+01`. The existing experimental algebraic sensitivity warning remains.

These are CPU lifecycle and execution checks. The adaptive smoke does not
establish derivative acceptance; GPU and full vector-potential ROM sensitivity
remain unverified. No performance claim is made.

## Retained host reduction conversion and packing workspaces (D150/D151, `38de3e9`)

`rom_reduce_buffer` now retains its extended-precision conversion array in the
ROM assembly module and grows the allocation only when the packed reduction is
larger than the existing capacity. Conversion precision, MPI datatype, packed
element count and reduction ordering are unchanged. Device-global contraction
results still bypass this host collective path unless the existing explicit
`force_host` option is set.

The Release CPU build and `ROM_rugby_ball_cpu_assembly_regression_diagnostic`
pass. With fixture `/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case`
and tolerance `5e-13`:

- One rank, `OMP_NUM_THREADS=1`: maximum packed-versus-legacy relative
  Frobenius error `4.24e-16`; scalar diffusivity field error `0`.
- Two ranks, `OMP_NUM_THREADS=1`: maximum error `2.07e-16`; scalar
  diffusivity field error `0`.

Artifacts: `/tmp/rom_cpu_assembly_reused_reduce_1rank.csv` and
`/tmp/rom_cpu_assembly_reused_reduce_2rank.csv`. This verifies CPU equivalence
and rank behavior only. GPU coverage and performance measurement are not
claimed. The retained buffer follows the existing serial host assembly path.

The same owner now also retains one `rp` packing workspace used by host matrix,
matrix-plus-vector, and matrix-tensor reductions. Each helper grows capacity
only when its packed shape exceeds the current allocation, and continues to
pack/unpack in the original matrix/vector order. Rebuilt
`ROM_rugby_ball_cpu_assembly_regression_diagnostic` at the same Release CPU
build and reran the same fixture at one and two ranks. Both runs exit 0 with
maximum relative errors `4.24e-16` and `2.07e-16`, respectively, against
`5e-13`; artifacts are `/tmp/rom_cpu_assembly_reused_pack_1rank.csv` and
`/tmp/rom_cpu_assembly_reused_pack_2rank.csv`. This is CPU equivalence only;
GPU behavior and performance are unverified.

## Memory closure fit-state ownership (`90b9d92`)

The problem driver now queries `rom_memory_closure_t%is_fitted()` instead of
inspecting whether the closure's explicit operator array is allocated. The
owner reports fitted only when its explicit and history operators are both
installed; the fit initializes both even when history dynamics are disabled.
The Release CPU build of `neko-top` and
`ROM_rugby_ball_memory_closure_owner_diagnostic` succeeds; the diagnostic exits
0 with relative fit residual `3.88345e-16` and confirms the fitted-state query
survives diagnostics export and clears on closure teardown. No fit or runtime
equations changed.

## Eddy-viscosity fit selection ownership (`e52227d`)

The closure now owns the one-time choice between an already calibrated ratio,
a configured fixed ratio, and a requested POD fit. `rom_problem` calls the
existing streamed reference fitter only when `prepare_calibration` reports a
fit request. The closure owner diagnostic verifies the fixed ratio marks itself
calibrated without fitting, while ratio `-1` requests the fit and remains
uncalibrated until the existing calibration method runs. The Release CPU
`neko-top` build and memory/eddy closure owner diagnostic exit 0; its memory fit
residual remains `3.88345e-16`. No calibration equations or timing boundary
changed. Production streamed fitting remains unverified.

## Memory closure explicit operator ownership (`a7f65dc`)

`rom_memory_closure_t%add_explicit_operator` validates fit state and matrix
shape before adding the owned explicit operator to the reduced linear block.
The problem driver no longer reads that closure array directly for this step.
The CPU owner diagnostic builds and exits 0; a unit contribution test checks
that a fitted `1` operator adds to a `2` matrix entry to produce `3`. The
temporal defect, memory recurrence and adjoint derivative remain unchanged.

## Integrated CPU compile after closure and reduction-owner updates

At integrated source/doc SHA `c8981b7`, the Release CPU aggregate command

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final \
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
```

exits 0. This verifies compilation of the mini app and complete diagnostic
aggregate after the retained reduction workspaces and memory/eddy closure
ownership changes. The aggregate target is compile evidence only; focused
runtime evidence and still-open gates are listed separately.

## Equal and independent trial/test storage selection (`63187db`)

Active trial/test vector-table sharing is now keyed to the basis owner's
`aliases_trial` selection rather than backend or rank equality alone. Equal
Galerkin dictionaries share active vectors and gradients on host or device;
independent same-rank test dictionaries remain separate and are materialized
from their own selected rows. The CPU lifecycle diagnostic checks equal-space
aliasing and an independent equal-rank test mode. The nonorthogonal F:A
regression passes with trajectory/objective/sensitivity errors
`1.1102e-16`/`1.7347e-18`/`1.0842e-19` and finite-difference error
`3.0570e-13`. GPU runtime remains unverified.

At source `63187db`, the Release CPU aggregate also exits 0:

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final \
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
```

This compiles the mini app and complete diagnostic aggregate after the basis
selection update; it does not execute the aggregate as a suite.

## Shared immutable trial/test reference snapshots (working tree after `63187db`)

When active trial and test mode arrays are the same ordered representation,
`rom_basis_t%save_reference` now stores one immutable mode snapshot and marks
the test reference as using that snapshot. A distinct test representation,
even with the same rank, still receives its own snapshot. Adaptive transform
reapplication and vector-potential reference preparation select the shared or
separate snapshot through this basis-owned state; transform call options and
math are unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate succeeds. The focused basis/operator
lifecycle diagnostic checks both shared and independent reference storage and
exits 0. The nonorthogonal F:A regression exits 0 with trajectory/objective/
exact-sensitivity errors `1.1102e-16`/`1.7347e-18`/`1.0842e-19` and maximum
BDF1 sensitivity finite-difference error `3.0570e-13`. GPU execution remains
unverified; no performance claim is made.

## Shared reduced quadratic objective evaluation (`5bc54d8`)

Removed the three production value wrappers for viscous, scalar-mixing and
Brinkman objectives. All now use `rom_quadratic_value`, which owns the common
lift-expanded value and checks state, linear-vector and quadratic-matrix
shapes. The objective-specific FOM definitions, time-window policies and
objective-gradient paths are unchanged. Test adapters call the same evaluator.

Release CPU builds of `neko-top`, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate succeed. Focused diagnostics pass:
`rom_dense_algebra_diagnostic` (nonsymmetric quadratic directional error
`1.2016e-11`), its bad-shape invocation exits 1 with the expected shared shape
error, `ROM_rugby_ball_objective_diagnostic`, and the native objective
definition diagnostic (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`). The scalar
objective equivalence diagnostic passes with ROM/Neko value error
`4.857226e-16` and reduced derivative FD discrepancy `1.311363e-9`. This checks
CPU algebra and objective compatibility only; no accelerator or performance
claim is made.

## Common fixed-linear closure contribution (`432c961`)

The shared closure contract now includes an abstract contribution method for
the fixed reduced explicit and implicit linear blocks. The memory closure
adds its fitted explicit operator, while the eddy-viscosity closure adds its
scaled molecular operator to the BDF1 implicit block. The forward-constrained
enriched eddy path uses the enriched molecular block through the same method.
These blocks are the residual and exact-derivative representation consumed by
the reduced model. Memory's auxiliary-state residual/adjoint and URANS's
time-knot operator/lift stay closure-specific; spatial POD remains fit-only.

The CPU aggregate build and explicit owner targets pass:
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_urans_closure_owner_diagnostic ROM_rugby_ball_timevarying_closure_bdf1_diagnostic -j2`.
The memory owner diagnostic passes with fit residual `3.88345e-16`; the URANS
owner reports zero full-stress and projection errors. The time-varying BDF1
finite-difference and state-dot discrepancies remain `6.92e-11` and
`1.90e-11`. The adaptive CPU smoke exits 0 with 8 modes and objective
`1.88349396e+01`, retaining its pre-existing experimental algebraic warning.
Independent Terra review confirms operator placement, sign and derivative
semantics. Streamed production closure fitting and constrained optimizer
equivalence remain unverified.

## Operator-owned forward spatial blocks (`b45ad54`)

Fixed and adaptive forward assembly now writes linear, implicit and constant
blocks directly into the persistent `rom_operators_t` fields, alongside the
quadratic tensor. This removes the three forward scratch containers and the
fixed-path copy. Same-shape matrix/vector storage is retained and cleared
before each assembly; lift convection, molecular diffusion and scalar
diffusion now initialize only when dimensions change. Enriched test-space
blocks remain separate because they use an independent test rank.

The integrated CPU aggregate build passes:
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_operator_cache_revision_diagnostic -j2`.
The operator cache revision diagnostic passes. One- and two-rank CPU assembly
comparisons exit 0 under `5e-13`; convection relative errors are
`9.23e-17` / `1.62e-16`, scalar quadratic error is zero, and rectangular
Petrov errors are `1.07e-16` / `5.46e-17`. The final adaptive sensitivity smoke
exits 0 with 8 modes and objective `1.88349396e+01`, retaining its pre-existing
experimental algebraic warning. Independent Terra review finds no alias,
reset-order or lifecycle blocker. GPU matrix-mirror behavior and constrained
enriched production assembly remain unverified; no performance claim is made.

## Adaptive velocity update ownership (`9569b24`)

`rom_basis_t%update_adaptive_velocity` now applies the candidate transform to
the active velocity representations and prepares the matching velocity and
optional scalar derivatives through the basis owner. The problem driver still
chooses candidate projection and trial/test sharing policy, owns scratch fields
and diagnostic checks, and accumulates the separate apply/gradient timings.
The existing transform-factor path remains optional for vector-potential
transforms. No transform, projection or derivative formula changed.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate succeeds. The basis transform contract
diagnostic passes with JVP/VJP error `3.4694e-18`. The adaptive sensitivity
smoke passes on a copied fixture with 8 modes and objective
`1.88349396e+01`; it retains its pre-existing experimental algebraic warning.
This verifies CPU algebraic adaptive execution only. Vector-potential runtime
and GPU execution remain unverified.

## Memory closure fit-request ownership (`2d23073`)

`rom_memory_closure_t%needs_fit()` now owns the enabled/unfitted decision.
`rom_problem` invokes the streamed fitter only when that query requests it and
always calls the closure's explicit-operator contribution method; the method
returns without modifying the model when the closure is disabled. The owner
diagnostic checks enabled/unfitted, fitted, and disabled contribution paths.
Fit and reduced operator mathematics are unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate succeeds. The memory/eddy closure owner
diagnostic exits 0 with the existing memory fit residual `3.88345e-16` and
reports `MEMORY_CLOSURE_OWNER_PASSED`. Production streamed fitting remains
unverified; no accelerator or performance claim is made.

## Objective and volume mask ownership (`7dfb8ba`)

`rom_objective_config_t` now owns viscous, Brinkman and scalar-mixing masks,
their globally reduced domain measures, validation and mask teardown.
`rom_volume_constraint_t` owns its zone mask and domain measure, as well as
inequality evaluation and gradient scaling. `rom_problem` delegates setup and
uses those owner values in objective assembly, trajectory evaluation and
sensitivity. The point-zone mask builder now has one implementation. Each
measure still uses one Neko global `vector_glsc2`; the raw-design volume integral
still uses its single global `vector_glsc3`. Device mask upload/readback
boundaries and the full-order MMA constant-average gradient convention are
unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
`ROM_rugby_ball_diagnostics` aggregate succeeds. The objective-weight
diagnostic passes with its existing totals; the objective algebra and native
objective-definition diagnostics pass, reporting
`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. Owner tests verify full-mask
measures and disabled/maximum/minimum volume behavior. This is CPU evidence;
GPU execution remains unverified.

## Objective owner reconfiguration lifecycle (`dd7220b`)

Repeated objective or volume-constraint configuration now releases any mask
and domain state from the prior configuration before reading new settings. The
full Release CPU aggregate and the focused objective-weight, objective-algebra
and native objective-definition checks pass after the lifecycle reset.

## Spatial closure enable-policy ownership (`2127505`)

The fixed assembly driver now invokes the spatial POD fit interface directly;
the fit owner already returns immediately when disabled. This removes the
problem driver's duplicate check and keeps that policy with the closure fit
implementation. The CPU spatial closure owner diagnostic passes with both
fitting configurations (rank `1/1`, residual `0`); the integrated app and full
diagnostic aggregate compile. Production streamed spatial fitting remains
unverified.

## Volume constraint gradient ownership (`3c04e26`)

`rom_volume_constraint_t%write_gradient` now writes the masked constant-average
MMA derivative row, including the disabled zero row, through its owner. The
problem driver retains design extraction and delegates both value and gradient
work. The CPU objective definition diagnostic checks disabled, maximum and
minimum rows against `[0.5, 0.25]` and `[-0.5, -0.25]` for the two-point
fixture. Objective-weight and native objective-definition checks pass, and the
Release CPU app and complete diagnostic aggregate compile. The existing
constant-average convention and single raw-design global integration are
unchanged; GPU execution is unverified.

## Post-objective-owner CPU assembly comparison (`3c04e26`)

Rebuilt `ROM_rugby_ball_cpu_assembly_regression_diagnostic` at the current
Release CPU build and ran it with `OMP_NUM_THREADS=1` from
`/tmp/rom_adaptive_scratch_regression` using the preserved
`ROM_cpu_assembly.case` fixture. The one-rank run exits 0 at tolerance
`5e-13`; maximum reported relative error is Petrov Brinkman-lift
`4.2325e-16`, and scalar diffusivity field error is `0`. Output CSV:
`/tmp/rom_cpu_assembly_post_objective_1rank.csv`. This refreshes one-rank CPU
equivalence only; it does not replace the earlier two-rank evidence or verify
GPU behavior.

After the volume-gradient ownership package, the one-rank CPU nonorthogonal F:A
trajectory/objective/sensitivity regression again passes (`1.1102e-16`,
`1.7347e-18`, `1.0842e-19`; BDF1 finite-difference error `3.0570e-13`). Memory
and spatial closure owner diagnostics pass with residuals `3.88345e-16` and
`0`, respectively. These are focused CPU checks, not production streamed-fit
or constrained F/A integrated comparisons.

## URANS closure receive ownership (`f31d4a9`)

Move the ordered URANS knot receive, replacement of prior reference storage,
and received-field metadata binding into `rom_urans_closure_t%receive`. The
problem driver now delegates this closure lifecycle through the existing
`state_recover_t%receive_urans_rom_closure` API. Remove the now-unused private
problem-level product helper and its imports. The Release CPU app and complete
diagnostic aggregate build; one-rank URANS owner projection/assembly reports
zero errors, memory-fit residual is `3.88345e-16`, spatial-fit residual is
zero, and the time-varying closure BDF1/adjoint diagnostic passes with its
existing finite-difference and Taylor checks. No live streamed receive was
exercised because the existing 2+2 MPMD job remains active; the transport
message path is therefore still an integration check, not newly verified
runtime evidence.

## Objective operator assembly ownership (`bcbe561`)

Move viscous, scalar-mixing and enriched cross-objective assembly, including
the existing scalar-mixing cache validity/rank rules, into
`rom_objective_config_t%assemble_operators`. The problem driver delegates and
continues to accumulate the existing assembly timer. Extend the native
objective-definition diagnostic with a one-point manufactured viscous case;
the owner produces constant/linear/quadratic values `3`, `12`, and `48`, then
reports a CPU cache hit on the repeated call. The Release CPU app and
diagnostic aggregate compile, and the objective-definition diagnostic exits
0 with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. Objective algebra and
weight diagnostics pass. The scalar ROM/Neko check reports value error
`4.857226e-16` and reduced derivative FD discrepancy `1.311363e-9`. The
one-rank CPU assembly comparison exits 0 at `5e-13`, with maximum reported
relative assembly error `4.2325e-16`; that comparison does not itself execute
the objective-owner path. No GPU or performance claim.

## Brinkman objective assembly ownership (`1f6e3e2`)

Move regular and enriched cross Brinkman objective assembly into
`rom_objective_config_t`, leaving the design-dependent PDE Brinkman operator
and its timing in the problem driver. The CPU objective-definition diagnostic
checks manufactured constant/lift-linear/quadratic terms `3`, `12`, `48` and
enriched cross/lift terms `24`, `6`. The Release CPU app and complete
diagnostic aggregate build, and the objective-definition diagnostic passes
with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. The live constrained
optimizer comparison remains open.

## Petrov basis handoff ownership (`695c69c`)

Move ordered Petrov trial/test reception, independent native admissibility
projection, adjoint velocity BC verification, common retained-rank handling,
and independent representation installation into
`rom_receive_petrov_basis_spaces`. The problem driver only invalidates caches
and supplies the basis/simulation settings. The Release CPU app and complete
diagnostic aggregate compile. The direct streamed Petrov handoff was not
executed because the existing MPMD job is still active; that runtime comparison
remains open.

## Coupled scalar basis restriction storage (`1c4ea3e`)

Change scalar boundary restriction to operate on the coupled basis matrix's
scalar row range in place, avoiding a separate mesh-sized scalar basis block
and copy-back. Preserve the existing standalone scalar-basis call path. The
native objective-definition diagnostic compares coupled in-place projection
with standalone projection and verifies all velocity rows remain unchanged;
it passes on the Release CPU build. Accelerator execution remains unverified.

## Ordinary basis handoff ownership (`72477c3`)

Move the ordinary shared trial/test handoff into
`rom_receive_standard_basis`, including field validation, basis projection,
retained forward snapshot, ranks, selection report and shared representation
storage. The problem driver retains branch dispatch, cache invalidation and
the following URANS closure message order. The Release CPU app and complete
diagnostic aggregate compile, and the objective-definition diagnostic passes
its coupled scalar projection comparison. The live Python/MPMD basis stream
was not exercised; streaming remains unverified.

## URANS projection dispatch ownership (`cb78aa8`)

Move scalar-aware selection of the URANS reference projection into
`rom_urans_closure_t%project_basis`, which consumes only the active basis and
lift owners. The problem driver no longer branches on scalar presence for this
closure. The Release CPU app and aggregate build, and the updated one-rank
URANS closure owner diagnostic reports zero knot/operator/lift errors. The
time-varying BDF1/adjoint check passes with FD error `6.9215e-11` and Taylor
remainders decreasing quadratically. Streamed receive and GPU execution remain
unverified.

## Optimizer output-path facade (`e0c02df`)

Expose output-root and outer-output-directory values through the
`rom_problem_t` facade and remove optimizer reads through
`rom_problem%output`. The Release CPU app and diagnostic aggregate compile;
the native objective-definition diagnostic passes. Path values and writer
lifecycle are unchanged.

## Canonical optimizer controls (`055b80f`)

Move validation and audit controls through the existing optimizer-policy
snapshot, and parse `audit_exact_algebraic` in the canonical ROM config so the
optimizer no longer reparses ROM JSON. The Release CPU app and complete
ROM diagnostic aggregate build; the objective-definition diagnostic passes
with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. Defaults and JSON paths are
unchanged.

## Physical adjoint coefficient conversion (`634594d`)

Move the multi-right-hand-side transpose mass solve from `rom_problem` into
`rom_adjoint_physical_coefficients`; the problem retains active trial/test
mass selection and rank validation. Extend the reduced BDF1 adjoint diagnostic
with a nonsymmetric manufactured mass matrix and verify
`H^T z = p` to `2e-14`. The target CPU build passes, the transpose residual
check passes, and the existing BDF1 finite-difference diagnostic reports
relative error `1.0598e-12`. No scientific convention changed.

## Output teardown ownership (`73ea370`)

Remove the problem-level `free_outputs` pass-through; `rom_problem_free`
releases streams directly through `rom_output_t`. `neko-top` Release CPU target
build passes. No output order or file behavior changes.

## GPU contraction contract review (read-only)

Inspection of `rom_assembly` confirms the existing reduction split: CPU
`rom_glsc2_local`/`rom_glsc3_local` accumulate rank-local products in `xp`,
then reduced matrices/vectors/tensors are packed into host MPI collectives.
Device calls use Neko's globally reducing `vector_glsc*` and
`device_glsc3_many`; `rom_reduce_matrix*` and the default device path of
`rom_reduce_buffer` return without a second MPI reduction. Device timing and
communication counters are separate. Pointer tables are operation-scoped and
non-owning. No GPU execution or performance measurement was available, so no
accelerator change or performance claim follows from this inspection.

## Current CPU owner diagnostics (`73ea370`)

Serial one-rank checks on the integrated Release build pass: nonorthogonal
dictionary trajectory/objective/sensitivity relative errors
`1.1102e-16` / `1.7347e-18` / `1.0842e-19`, coordinate sensitivity FD
`3.0570e-13`; algebraic transform JVP/VJP error `3.4694e-18`; memory
closure residual `3.88345e-16`; spatial closure residual `0`; URANS owner
projection errors `0,0,0`; and time-varying BDF1/adjoint FD error
`6.9215e-11` with decreasing quadratic Taylor remainders. These checks cover
owner contracts only and do not close streamed production, GPU, constrained
optimizer or final integrated gates.

## IO, objectives, operators and basis owner checks (`73ea370`)

The reduced-system export diagnostic passes in
`/tmp/rom_refactor_p1b_export_recheck/`, emitting `metadata.json`, `H.csv`,
`Q.csv`, `a0.csv`, `b.csv`, `linear_explicit.csv`, and `linear_implicit.csv`.
Metadata preserves the pre-forward BDF1 stage, rank/iteration fields, reduced
coefficient layout and Q indexing description. Additional serial CPU checks
pass: objective algebra; objective zero-weight behavior; scalar transport
errors `6.9389e-18`, `1.7347e-18`, `3.4694e-18`; and basis/cache revision
ownership. These are focused diagnostic checks, not full output replay or
streamed optimizer equivalence.

## Integrated Release CPU aggregate (`73ea370`)

After the configuration, adjoint, facade and output-lifecycle packages were
integrated, this command passed:

```text
cmake --build /tmp/neko-top-p8-g8-integrated-build-final \
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
```

This confirms the application and full diagnostic aggregate compile on CPU;
it is not execution of every diagnostic or the full streamed MPMD comparison.

## Closure capability contract (`0d71085`)

Add a shared declarative capability value for reference fitting/frozen
calibration, explicit residual, implicit step matrix, lift/constant, auxiliary
state, time-varying references, objective contribution, exact/projected
adjoint, basis-transform and quadrature support, streamed recovery, and
fit-only diagnostics. The four closure owners report their own supported
capabilities; their residual and derivative implementations keep separate
mathematical signatures. `rom_problem` now derives projected-adjoint
availability from those owner declarations and rejects an explicitly
requested unsupported path. Memory/eddy, spatial and case-backed URANS owner
diagnostics check their declarations. The Release CPU app and full diagnostic
aggregate build; memory and spatial owners pass, URANS reports projection
errors `0,0,0`, and the time-varying BDF1/adjoint check remains at FD error
`6.9215e-11`. No fitting formula or supported configuration was changed.
Streamed closure fitting and integrated optimizer compatibility remain open.

## Candidate scratch reuse (`27069f3`)

The constrained-enriched candidate path now requests its temporary implicit
matrix from `neko_scratch_registry`, fills the same dense values, passes it to
`init_linearized_adjoint`, then relinquishes it. This replaces a per-evaluation
matrix allocation/free with the established shape-aware scratch lifecycle;
the operator arithmetic and lifetime through model initialization are
unchanged.

The Release CPU build command below exits 0 for all three requested targets:

```text
cmake --build /tmp/neko-top-p8-g8-integrated-build-final \
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
```

This verifies compilation only. The live constrained candidate runtime is not
covered by this build, and no allocation-performance claim is made.

## Adaptive candidate workspace reuse (`34a8ac2`)

`rom_transform_prepare_candidate_design` now builds `D=1+tau*chi` in the
reference-difference vector, computes the ratio, and overwrites that same
vector with `|D-D_ref|`. The problem driver no longer requests a third
design-sized vector for this intermediate. The denominator validity checks,
ratio values, optional vector-potential factor and projection-change decision
are preserved. The transform API and its CPU contract diagnostic were updated
together.

Checks on the CPU:

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_basis_transform_contract_diagnostic ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_basis_transform_contract_diagnostic` — exit 0; JVP/VJP relative error `3.4694e-18`.
- `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin`, working directory `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` — exit 0; 8 modes, objective `1.88349396e+01`. The existing experimental algebraic warning remains.
- Full CPU `neko-top`, `ROM_low_Re_mini`, and `ROM_rugby_ball_diagnostics` aggregate build — exit 0.

No performance claim is made; GPU execution and the scientific admissibility
of the experimental algebraic path remain unverified.

## Current one/two-rank CPU operator comparison (`34a8ac2`)

The current integrated CPU executable passes the packed-versus-legacy
assembly regression on the temporary checkpoint-recovery case at one and two
MPI ranks. Both runs include mass, diffusion, Brinkman, convection, scalar,
and Petrov cross-mass/Brinkman terms, and both use the established `5e-13`
relative Frobenius tolerance.

Commands (run from `/tmp/rom_adaptive_scratch_regression`):

```bash
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_cpu_assembly_regression_diagnostic ROM_cpu_assembly.case /tmp/rom_cpu_assembly_post_workspace_1rank.csv
mpirun -n 2 env OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_cpu_assembly_regression_diagnostic ROM_cpu_assembly.case /tmp/rom_cpu_assembly_post_workspace_2rank.csv
```

At one rank, the largest relative error is `4.23e-16` (Petrov Brinkman
lift); at two ranks it is `2.07e-16` (mass). This validates CPU local
contractions and packed global reduction on the current build. It does not
exercise a streamed constrained ROM evaluation, and it is not GPU coverage.

## Closure capability composition (`5b75623`)

Move the descriptor merge rules to `rom_closure_capabilities_t%merge`: active
contribution support is combined by union, while exact/projected adjoint
support is combined by intersection. The problem driver now selects active
closure owners and delegates the contract composition; closure-specific
residual and derivative methods remain distinct. The Release CPU app and
diagnostic aggregate build successfully. The merge is a mechanical ownership
move and does not change configuration compatibility decisions or closure
math.

Focused merge assertions were added to
`ROM_rugby_ball_memory_closure_owner_diagnostic`; the current executable passes
with `MEMORY_CLOSURE_OWNER_PASSED` and memory-fit relative residual
`3.88345e-16`. Command, from `examples/ROM_low_Re_mini`:

```bash
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case
```

## Available formulation/configuration compatibility check

The Python formulation diagnostic passes using the project's `pySEMTools`
environment: two case files, four supported basis pairs and unsupported-pair
rejection. It reports separate-basis overlap norm `1.190321`, forward rank 2
and enriched rank 4. The system `python3` attempt failed at import because its
`mpi4py` package lacks the `MPI` binding; it is not counted as a test failure.

```bash
/scratch/nobis/POSTDOC/PYSEMTOOLS/miniconda3/.conda/envs/pySEMTools/bin/python3 tests/rom_rugby_ball/formulation_configuration_diagnostic.py
```

This verifies the Python basis-pair mapping and fixture contract; it does not
exercise Fortran closure configuration or streamed basis reception.

## Adaptive reference lifecycle ownership (`1ca3365`)

Remove the redundant `rom_problem_free_reference_basis` pass-through. Problem
teardown and fixed-basis reassembly now release the saved adaptive reference
directly through `rom_basis_t%free_adaptive_reference`, while the problem
resets its own potential timing counters. The Release CPU app and full
diagnostic aggregate build pass. The focused cache/basis lifecycle diagnostic
also passes:

```bash
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_operator_cache_revision_diagnostic
```

It reports that basis ownership and projected-cache revision checks passed.

## Direct URANS closure receive dispatch (`7f61099`)

Remove the problem-level `rom_problem_receive_urans_closure` wrapper, which
accepted the full problem object only to forward three stream fields. The
three basis-handoff branches now call the URANS closure owner directly when
enabled, preserving post-basis receive order and the recovery protocol. The
Release CPU app and full diagnostic aggregate build pass. The case-backed
URANS closure owner diagnostic reports projection errors `0,0,0`; this does
not exercise live streamed receive.

```bash
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_urans_closure_owner_diagnostic ROM_low_Re_mini.case
```

## Reusable physical-adjoint output workspace (`4a3acf0`)

The adjoint owner now retains the transposed mass matrix, multi-RHS coefficient
matrix, and LAPACK pivot array in `rom_adjoint_output_workspace_t`. The problem
keeps that workspace across output calls and frees it at teardown. Same-shape
candidate outputs reuse storage; changed ranks or trajectory lengths rebuild
only the incompatible containers. The existing allocating conversion entry
point remains as an adapter for diagnostics. The solve and physical/covector
mapping are unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the full diagnostic
aggregate passes. The reduced BDF1 adjoint diagnostic also passes the
nonsymmetric transpose solve, same-shape workspace check, and finite-difference
check (relative error `1.0598e-12`):

```bash
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic
```

No timing claim is made; GPU runtime remains unverified.

At `2c10c82`, the reduced BDF1 diagnostic also changes the workspace from a
2-by-2 solve with two RHS columns to a 1-by-1 solve. It passes the changed-rank
rebuild check as well as the same-shape reuse and transpose/FD checks. The
diagnostic target rebuild and run both exit 0.

## Current nonorthogonal F:A CPU regression (`2c10c82`)

Rebuild and run the existing nonorthogonal dictionary diagnostic on the
current CPU source. It passes with physical trajectory/objective/sensitivity
relative errors `1.1102e-16`, `1.7347e-18`, and `1.0842e-19`; maximum
coordinate BDF1 sensitivity FD relative error is `3.0570e-13`.

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j2
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_nonorthogonal_dictionary_diagnostic
```

This continues to verify nonorthogonal F:A coordinate behavior. It does not
resolve the baseline-reproducing F:F/projection-transpose findings or streamed
constrained handoff.

## Adaptive mode pullback ownership (`49beeb5`)

Move the complete frozen-basis adaptive mode-density pullback from
`rom_problem_add_adaptive_mode_density` into `rom_sensitivity`. The problem
keeps adaptive/Petrov/reference/simulation guards, selects the Pn/Pn fluid and
Brinkman field, packages scalar policy, and adds returned timing increments.
The sensitivity owner receives explicit basis, lift, objective, reduced
model, state and adjoint histories, initial state, fluid, weights and design
field; it owns the BDF1/objective moments, initial projection cotangent,
spatial pullback, transform pullback, and scratch lifecycle. Exact versus
constrained-enriched initial adjoint selection stays inside that owner. No
formula or supported configuration changed.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
diagnostic aggregate passes. The one-rank adaptive smoke completes with 8 modes
and objective `1.88349396E+01`; the existing experimental algebraic warning is
unchanged. The algebraic transform JVP/VJP relative error is `3.4694e-18`.

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
cd /tmp/rom_adaptive_cotangent_workspace_smoke_20261213
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_basis_transform_contract_diagnostic
```

These are focused CPU checks, not the integrated constrained optimizer or
vector-potential gates. The production mapped pullback and projected-adjoint
findings remain open.

## Closure fit-selection ownership (`03c9f84`)

The eddy-viscosity fit module now owns the configured one-time calibration
decision and its streamed POD fit dispatch. The memory fit module likewise
owns its enabled/unfitted dispatch. `rom_problem` supplies each owner only the
specific simulation, basis, lift, operators, and trajectory controls required
for that closure. The closure mathematics and calibration/fitting criteria are
unchanged.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the diagnostic
aggregate passes. The memory/eddy owner check passes with memory fit residual
`3.88345e-16`, fitted eddy ratio `2.5`, and zero manufactured eddy fit error.
The spatial closure owner diagnostic also passes with zero manufactured
residual. These owner checks do not exercise streamed production fitting.

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
cd examples/ROM_low_Re_mini
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_spatial_closure_owner_diagnostic ROM_low_Re_mini.case
```

## Candidate Brinkman assembly ownership (`bac6ab0`)

Move forward and constrained enriched PDE Brinkman candidate assembly into
`rom_operators_t`. The owner allocates shape-aware dense scratch through
Neko's registry, applies the existing Galerkin/Petrov kernels, and writes its
candidate blocks. `rom_problem_assemble_candidate` now sequences that owner,
objective-owned Brinkman assembly and volume constraint evaluation without
passing aliases to operator-owned candidate fields. Forward and enriched
assembly timing increments retain their separate performance counters.

The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
diagnostic aggregate passes. The adaptive candidate smoke retains 8 modes and
objective `1.88349396E+01`. The one-rank packed-vs-legacy assembly check
passes at tolerance `5e-13`; its largest reported relative error is
`4.23e-16`. The current nonorthogonal F:A regression passes with trajectory,
objective, sensitivity errors `1.1102e-16`, `1.7347e-18`, `1.0842e-19`, and FD
error `3.0570e-13`.

```bash
cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2
cd /tmp/rom_adaptive_cotangent_workspace_smoke_20261213
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin
cd /tmp/rom_adaptive_scratch_regression
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_cpu_assembly_regression_diagnostic ROM_cpu_assembly.case /tmp/rom_cpu_assembly_after_candidate_owner.csv
OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_nonorthogonal_dictionary_diagnostic
```

The algebraic PDE and objective formulae are unchanged. This package does not
complete P3B: fixed/adaptive spatial assembly, selective invalidation, and
constrained enriched integration still need coverage.

## Reusable Brinkman contraction storage (`9c923e6`)

The operator owner now retains the reduced result vector used by forward and
constrained enriched Brinkman contractions. `rom_assemble_brinkman_petrov`
accepts an optional caller-owned workspace; existing callers without one keep
the previous local allocation lifecycle. The operator workspace grows to the
largest observed test rank and is freed with `rom_operators_t`. This is a
storage ownership change only; no timing or performance claim is made.

The integrated Release CPU app and diagnostic aggregate build pass. The
adaptive candidate smoke completes with objective `1.88349396E+01`; the
one-rank packed-vs-legacy assembly check passes at tolerance `5e-13`, with
maximum relative error `4.23e-16`. The nonorthogonal F:A test passes with the
same trajectory/objective/sensitivity errors and `3.0570e-13` FD error
recorded above.

## Brinkman test-table lifetime (`ab62655`)

The operator-owned Brinkman workspace now also retains its three non-owning
test-vector device address tables. It keys those tables by active basis storage
revision and test rank, so in-place mode-value changes retain valid addresses
while storage rebuilds refresh them. Both the contraction result vector and
the tables are released with `rom_operators_t`. Existing direct callers keep
their call-local table lifecycle. The Release CPU aggregate, adaptive
candidate smoke (`1.88349396E+01` objective) and one-rank assembly equivalence
(`5e-13` tolerance, maximum relative error `4.23e-16`) pass. Device pointer
table behavior remains unverified without GPU hardware; no performance claim
is made.

At `f093d54`, the operator cache revision diagnostic also exercises the
workspace against direct Brinkman kernels, an in-place test-mode value update
at constant storage revision, and a changed storage revision. The owner and
direct results agree within `1e-12`; the diagnostic exits 0. The full Release
CPU app and diagnostic aggregate rebuild succeeds after adding the check.

At `5bd9b39`, the forward and enriched equations receive distinct retained
table workspaces. This prevents equal-rank spaces at the same owner revision
from sharing addresses across roles. The cache diagnostic now uses distinct,
equal-rank trial and enriched test vectors and verifies both outputs against
direct kernels before and after in-place updates and a revision change. It
passes within `1e-12`; the Release CPU app and full diagnostic aggregate build
pass. GPU pointer execution remains unverified.

## Volume constraint design evaluation ownership (working tree)

`rom_volume_constraint_t%evaluate_design` now retrieves the raw Brinkman
design and evaluates the configured constraint in one owner call. Candidate
assembly and the public constraint path use this operation, preserving the
unmapped design and each caller's disabled-constraint result. The integrated
Release CPU app and diagnostics aggregate build succeeds. Runtime coverage was
added to `ROM_rugby_ball_objective_definition_diagnostic`: on the mini case,
`evaluate_design` matches evaluation of the same explicitly fetched raw design
to within `10*epsilon(rp)`, and the diagnostic exits 0. Its target builds
successfully.

## Scalar transport cache rank ownership (working tree)

Adaptive operator reassembly now asks `rom_operators_t` whether the forward
cache rank matches and, separately, whether the constrained-test cache rank
matches. CPU eligibility remains in the problem driver, and an unavailable
test rank still disables only constrained-test reuse. The operator cache
revision diagnostic checks valid/invalid forward and test ranks and exits 0.
The integrated Release CPU app and diagnostic aggregate build succeeds.

Scalar-mixing cache keys and invalidation are also private to the operator
owner. `ROM_rugby_ball_operator_cache_revision_diagnostic` checks matching,
mismatched and invalidated keys alongside the real scalar transport cache
workspace checks; it exits 0. The integrated CPU build succeeds.

After both cache ownership changes, the nonorthogonal F:A regression passes:
trajectory, objective and exact-sensitivity relative errors are
`1.1102e-16`, `1.7347e-18` and `1.0842e-19`; maximum coordinate BDF1 finite
difference error is `3.0570e-13`. One-rank packed-vs-legacy CPU assembly passes
the declared `5e-13` tolerance; the largest reported relative error is
`4.23e-16`. The objective algebra diagnostic exits 0.

## Shared initial coefficient projection (working tree)

Fixed and adaptive assembly now call `rom_project_initial_coefficients` for
the canonical Neko initial fields. The component uses the basis projection and
solves directly with the supplied trial mass matrix, without swapping the
model's retained mass block. It owns the field/vector scratch leases and avoids
the separate full-field difference vector previously leased by both callers.
The Release CPU app and diagnostics aggregate build pass. The adaptive smoke
passes with 8 modes and objective `1.88349396E+01`; the F:A regression and
one-rank packed-vs-legacy assembly comparison pass at the values/tolerances
recorded above. No performance claim is made.

## Volume gradient array ownership (working tree)

The legacy host-array sensitivity adapter now calls
`rom_volume_constraint_t%write_gradient_array`, which owns disabled handling,
device-to-host mask transfer and gradient scaling. The CPU objective-definition
diagnostic verifies maximum and minimum gradient signs/scales in both the
matrix and array interfaces and exits 0.
The public optimizer-facing volume evaluation now delegates its disabled
sentinel to `evaluate_design`; the same mini-case diagnostic checks that path.

## Adaptive basis diagnostic scratch ownership (working tree)

The basis owner now acquires and releases the fields used for active-mode
continuity and boundary diagnostics. The problem driver keeps only its
diagnostic gating and metric publication. The adaptive smoke exits 0 with 8
modes and objective `1.88349396E+01`; scratch-registry teardown succeeds.

Cache-hit counters are private to the operator owner. The cache revision
diagnostic verifies scalar cache counter record, read and reset operations;
the full Release CPU app and diagnostic aggregate build pass.

## Scalar transport metric cache ownership (working tree)

Adaptive reassembly now asks `rom_operators_t` to assemble trial and test
metrics with its retained scalar mass blocks. Cache eligibility and rank checks
stay inside the operator owner, and the retained build-time metric is exposed
through a read method. The CPU app and full diagnostic aggregate build pass;
the operator cache revision diagnostic exits 0 and the adaptive sensitivity
smoke exits 0 with 8 modes and objective `1.88349396E+01`. No numerical
performance claim is made.

## Scalar cache dependency invalidation (working tree)

The cache key now includes scalar-mode value and storage revisions in addition
to trial/test ranks. The first implementation used the combined active-basis
revisions; the adaptive smoke correctly caught that this disabled scalar cache
reuse after velocity-only updates. `rom_basis_t` now tracks scalar revisions
when scalar modes are materialized, and the cache compares those revisions.
The cache diagnostic checks matching ranks/revisions and rejects same-rank
value or storage revision changes. The Release CPU app and targeted diagnostic
build; the cache diagnostic exits 0 and adaptive smoke exits 0 with 8 modes and
objective `1.88349396E+01`. No performance claim is made.

## Objective domain configuration ownership (working tree)

`rom_objective_config_t%evaluate_trajectory` now reads the three configured
domain measures from its own state instead of receiving duplicate copies from
`rom_problem`. No objective formulas or configuration values changed. The
Release CPU app and diagnostics aggregate build pass. The objective algebra
diagnostic exits 0, the mini-case objective definition diagnostic reports all
three native objective definitions passed, and the adaptive smoke exits 0 with
8 modes and objective `1.88349396E+01`.

## URANS closure configuration ownership (working tree)

URANS activation and the existing molecular full-stress selection now live in
`rom_urans_closure_t%configure`. The adjoint full-stress setting, fluid fallback,
and nut-field override retain their previous precedence. The Release CPU app and
diagnostics aggregate build pass. `ROM_rugby_ball_urans_closure_owner_diagnostic`
passes from the mini-case mesh directory and exercises default, explicit
full-stress and disabled activation states. An initial run from the closure
example directory could not find its relative `box.nmsh`; rerunning from the
available mini-case mesh directory completed with zero projection errors.

## Sensitivity reuse of objective configuration (working tree)

`rom_sensitivity_compute_density` now consumes the objective configuration
owner for Brinkman enablement, mask and domain normalization instead of
receiving duplicate values. The integrated CPU app and diagnostic aggregate
build pass. `ROM_rugby_ball_sensitivity_correlation_diagnostic` passes both
exact and projected raw-density checks; adaptive smoke exits 0 with 8 modes and
objective `1.88349396E+01`.

## Scalar-mixing cache dependency invalidation (working tree)

The scalar-mixing objective cache now includes scalar-mode value and storage
revisions with its forward/test ranks. The cache owner diagnostic rejects
same-rank revision changes; the adaptive smoke confirms that velocity-only
candidate updates retain the cache path. The Release CPU app and full diagnostic
aggregate build pass; cache diagnostic exits 0 and adaptive smoke exits 0 with
8 modes and objective `1.88349396E+01`.

## Scalar-lift cache dependency invalidation (working tree)

`rom_lift_t` advances a scalar staging revision whenever scalar lift vectors and
gradients are refreshed. Scalar transport and scalar-mixing cache keys include
that revision; cached scalar metric blocks use only basis revisions because
they contain no lift contribution. The operator cache diagnostic rejects a
same-basis lift revision change. The integrated CPU app and diagnostics
aggregate build pass; cache diagnostic exits 0 and adaptive smoke exits 0 with
8 modes and objective `1.88349396E+01`.

## Scalar diffusivity preparation ownership (working tree)

`rom_operators_t%prepare_scalar_diffusivity` now owns the scratch fields and
Neko-native `field_col3`, `field_invcol3` and vector publication previously
performed inside fixed problem assembly. The integrated CPU app and diagnostics
aggregate build pass. The one-rank CPU packed-vs-legacy regression exits 0:
diffusivity field relative error is `0.0`, all reduced blocks are within the
declared `5e-13` tolerance, and adaptive smoke exits 0 with 8 modes and objective
`1.88349396E+01`.

## Same-rank Brinkman design refresh (working tree)

The operator cache revision diagnostic now changes the mapped Brinkman design
while retaining the same forward/test basis storage and assembly workspace. It
compares forward, enriched-test and lift blocks against fresh direct-kernel
assembly at `1e-12`; the diagnostic exits 0. This verifies candidate design
updates do not reuse stale Brinkman values.

The scalar diffusivity preparation extraction also passes the two-rank CPU
assembly regression (`mpirun -n 2`): diffusivity relative error is `0.0`, and
the largest packed-vs-legacy relative error is `2.06e-16` against the
`5e-13` tolerance.

## Rectangular Petrov convection contraction

The CPU assembly diagnostic now covers the production `rom_assemble_convection_petrov`
path with test rank 2 and trial rank 3. It compares against the direct
pointwise local oracle with the established packed global reduction. The
diagnostic target builds in `/tmp/neko-top-p8-g8-integrated-build-final`.
One-rank run exits 0 at relative Frobenius error `1.0707715512780278e-16`;
two-rank run exits 0 at `5.4563332294194593e-17`. Both are within the existing
`5e-13` tolerance. This tests the unequal-rank operator contract; it does not
replace the still-open constrained production trajectory comparison.

## Fixed full-stress composition ownership

`rom_operators_t%assemble_forward_spatial` now owns the fixed-path composition
of velocity convection, optional molecular full stress and optional scalar
transport. This removes the policy branch and second spatial-kernel dispatch
from `rom_problem_assemble_fixed`. The URANS owner diagnostic compares the
composed result with the former explicit sequence on the mini CPU mesh; all
reduced linear, constant, implicit and quadratic block differences are exactly
zero. The Release CPU app and full ROM diagnostic aggregate build pass. The
2+2 streamed case remains on an older executable and does not verify this
source change end to end.

## Eddy-viscosity configuration ownership

`rom_eddy_viscosity_closure_t%configure` now reads `max_ratio` and
`include_in_objective` from the closure's JSON subtree. `rom_config_t` no
longer duplicates these closure-only values; it retains the requested ratio
because other existing formulation checks depend on that setting. The CPU
aggregate build passes. The closure-owner diagnostic verifies defaults
(`max_ratio=20`, objective enabled) and explicit overrides (`4.5`, objective
disabled) with no change to the requested `-1` fit mode.
The adaptive CPU sensitivity smoke also exits 0 with 8 modes and objective
`1.88349396E+01`; its existing experimental algebraic admissibility warning
remains.

## Adaptive reference storage encapsulation

The immutable trial/test reference arrays and saved/share flags are private to
`rom_basis_t`. Consumers use rank/state queries and a borrowed trial-column
view for the duration of a call; no spatial vector copy was added. The Release
CPU app and full ROM diagnostic aggregate build pass. The operator cache
revision diagnostic verifies shared and independent reference lifecycle,
accessor values, and teardown. Adaptive sensitivity smoke exits 0 with 8 modes
and objective `1.88349396E+01`.

The one-rank `ROM_rugby_ball_vector_potential_rom_directional_diagnostic`
using `ROM_low_Re_mini.case trial_basis.bin` with URANS disabled and ROM
dealiasing disabled exits 1 during vector-potential Poisson initialization:
`Vector-potential Poisson solve did not converge`. It does not reach the
directional comparison; this is recorded as an open G5 runtime limitation and
is not attributed to the reference accessor.

## Adaptive operator assembly ownership extraction

Adaptive local reduced-block construction now lives in
`rom_operators_t%assemble_adaptive_spatial_blocks`. The problem routine retains
cache eligibility, lifecycle sequencing, counters and candidate initial-state
projection. The moved operator owner acquires/releases its dense scratch,
assembles the trial metric and forward blocks, and refreshes independently
constrained test blocks using the existing scalar-cache decisions. No formula,
collective or assembly ordering changed.

The integrated CPU `neko-top`, `ROM_low_Re_mini` and ROM diagnostics aggregate
build passes. `ROM_rugby_ball_operator_cache_revision_diagnostic` passes. The
adaptive scalar smoke exits 0 with 8 modes and objective `1.88349396E+01`
after the extraction. An independent review found no blocking correctness
issue and confirmed the exercised smoke result. That smoke uses a same-space
forward basis; it does not exercise the constrained enriched branch or close
the required production comparison. G3 remains PARTIAL.

## Fixed basis metric and spatial assembly ownership

Fixed trial/Petrov metric preparation and fixed spatial block construction now
belong to `rom_operators_t`. `rom_problem_assemble_fixed` retains basis/lift
preparation, GL setup, physical coefficient and scalar-cache policy, closure
fitting, and initial-state projection. The split preserves metric validation
after GL initialization and before coefficient/scalar-cache setup. The
operator owner publishes fixed metrics first and the matching convection,
stress, scalar, and optional constrained-test blocks afterward. The spatial
closure continues to update the published linear operator before ROM
initialization.

The integrated CPU app and diagnostics aggregate build pass. The adaptive
scalar smoke exits 0 with 8 modes and objective `1.88349396E+01`; an
independent review verified the restored setup order and ownership. The smoke
does not cover fixed full-stress or constrained E-space production equivalence;
those G3 comparisons remain open.

## Basis-owned field output reconstruction

`rom_problem_write_outputs` now routes velocity and scalar field expansion
through the existing `rom_basis_t` reconstruction operations, matching the
other output and trajectory paths. This removes its separate manual loop over
spatial modes; output sampling order and lift inclusion are unchanged. The CPU
app builds and the adaptive scalar smoke exits 0 with the established 8-mode
objective `1.88349396E+01`. The smoke validates the common basis/output
reconstruction path but is not a full serialized-output schema comparison.

## Active trial/test mode sharing policy

`rom_basis_t%active_modes_can_share` now owns the policy for aliasing active
trial/test vector storage. Both materialization and adaptive update sequencing
query that predicate; the problem driver no longer inspects basis storage
metadata to recreate the rule. The operator cache revision diagnostic covers
equal Galerkin storage sharing and the Petrov/constrained cases where sharing
is disallowed. The CPU app and diagnostic target build; the diagnostic exits 0
with the existing basis ownership/cache checks.

## Test dictionary storage encapsulation

`rom_basis_t` now keeps its test-role storage descriptor private. Production
callers query test rank/row count, ask whether the basis owns a separate test
matrix, or bind a short-lived borrowed matrix view for export. The basis keeps
the alias resolution and independent-storage lifetime internally. Reader,
objective, audit and problem paths no longer inspect the descriptor directly;
the nonorthogonal diagnostic still checks that equal E:E has no second matrix
and that distinct test data is retained. The integrated CPU application and
the nonorthogonal dictionary and operator-cache diagnostics build. The
nonorthogonal trajectory/objective/sensitivity errors remain
`1.1102e-16`, `1.7347e-18`, and `1.0842e-19`; its coordinate finite-difference
error is `3.0570e-13`. The operator-cache basis-ownership diagnostic passes.
No projection, rank-selection, export, or sharing policy changed.

## Trial dictionary storage encapsulation

The host trial matrix is now private to `rom_basis_t` as well. Test and trial
dictionary export use short-lived borrowed matrix views, streamed memory and
eddy-viscosity fitters project directly from the borrowed trial view without
copying it, and diagnostics use basis row-copy operations. The scalar BC
restriction is invoked through the basis owner, which records the host
representation value revision before active modes are materialized. It calls
the existing `rom_restrict_scalar_basis` projection unchanged. The integrated
CPU app and full ROM diagnostics aggregate build pass. Nonorthogonal dictionary,
operator-cache ownership and scalar transport diagnostics pass; their measured
errors are unchanged at roundoff scale. The adaptive scalar sensitivity smoke
also exits 0 with 8 modes and objective `1.88349396E+01`; the established
experimental algebraic warning remains. No dictionary copy was added and no
projection or scalar boundary mathematics changed.

## Closure configuration ownership

`rom_config_t` now holds shared ROM controls only. Memory, spatial POD,
URANS, and eddy-viscosity owners parse their own JSON settings and validate
their supported combinations against a small closure compatibility record.
The validation rules and error conditions for basis pairs, recovery modes,
history, transforms, objectives, and cross-closure combinations were moved
without changing the accepted combination set. The lift retains its early
URANS-mode query because it must enforce native fixed-boundary requirements
before closure initialization.

The Release CPU build of `neko-top`, `ROM_low_Re_mini`, the diagnostics
aggregate, and all three closure owner diagnostics passes. Memory and spatial
owner diagnostics exercise their JSON configuration and valid compatibility
path; the URANS diagnostic exercises off/eddy configuration, `mean_only`
validation, full-stress composition, and basis projection. Their fit errors
remain `3.88345e-16`, `0`, and `0`, respectively. The Python formulation
configuration diagnostic passes for all four supported basis pairs. Full
streamed production closure fitting remains unverified under G6.

## Adaptive basis update ownership (`56703e0`)

`rom_basis_t%update_from_design` now owns the full candidate design transform
setup, reusable scratch fields/vectors, active mode application, gradient
rebuild, optional diagnostics, and active value revision update. The problem
passes fluid fields, maps, weights and transform policy, and continues to own
only sequence and performance counter aggregation. Scalar and no-scalar calls
retain separate optional data paths; vector-potential retains its transform
factor and diagnostic path.

The Release CPU build command
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini -j2`
passes. The full diagnostic aggregate command
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2`
also passes. The one-rank adaptive smoke command
`OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin`
from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` exits 0 with 8
modes and objective `1.88349396E+01`. Its pre-existing experimental algebraic
warning remains; this smoke does not verify that sensitivity scientifically.
The vector-potential production runtime remains unverified because its existing
fixture stops at the Poisson convergence gate. An initial invocation from the
repository root could not locate the relative `box.nmsh`; rerunning from the
established case workspace passed as above. Independent Terra review of
`56703e0` found no blocking issue and independently reproduced the smoke result.
Its source-path review covers the scalar algebraic branch; the no-scalar,
projected and vector-potential runtime paths remain unverified.

## Shared FOM/ROM volume constraint definitions (`81b8796`)

The native `volume_constraint` module now owns the scalar inequality formula
and raw design density sign. Both its FOM constraint and the ROM volume owner
call these definitions. Existing FOM mapping/mask handling, ROM mask and
normalization, disabled sentinel, and ROM mapping rejection remain separate
and unchanged. The objective-definition diagnostic was stale against the
current trajectory evaluator and private operator cache API; it now uses the
current signatures/accessor and supplies the reduced test's domain value.

The CPU app and objective-definition diagnostic build with
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_diagnostics -j2`.
The objective-definition diagnostic was built directly after repairing its
stale API calls. From `examples/ROM_low_Re_mini`,
`OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case`
exits 0 with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. Independent Terra
review reran the diagnostic and confirmed min/max signs and preserved mapping
and mask contracts. This is a focused scalar check, not full optimizer or
streamed-closure validation.

## Eddy-viscosity objective contribution ownership (`b3a0157`)

The objective evaluator now calls the closure-owned energy and quadratic
derivative-scale methods. The fit-window selector moved from the closure core
to the fit module, removing its dependency on objective configuration and
allowing the objective layer to depend on the closure without a cycle. The
closure breakdown continues reporting the fitted energy even when the flag
excludes it from the weighted objective, matching prior behavior.

`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_diagnostics -j2`
passes. The objective-definition diagnostic exits 0 with
`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`; it checks ratio zero, ratio two
included and ratio two excluded, including values and terminal gradients. The
memory/eddy closure owner diagnostic exits 0 with fit residual `3.88345e-16`
and fitted ratio `2.5`. Independent Terra review of the focused contract passes
and independently reruns the objective-definition diagnostic. Full streamed
closure fitting and optimizer equivalence remain open.

## Shared volume constraint JSON attributes (`4814b03`)

The native constraint module now reads the common volume name, mask name,
`is_max`, required `limit` and mapping-presence flag. The FOM initializer and
ROM parser share this helper. The ROM continues checking the `volume` type and
rejecting a mapping; the FOM still initializes and applies its mapping handler.
The existing objective-definition diagnostic was independently rerun and
passed with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. The CPU app and
diagnostic target build, and the Terra review found no blocker.

## Uniform physical coefficient validation ownership (`bd79603`)

The weighted uniformity check for scalar-stored viscosity and density moved
from `rom_problem` into `rom_operators_t`. The weighted mean, residual
variance, `1e-12` relative-variation threshold, device-aware field transfer,
global reductions, scratch cleanup and rejection message are unchanged. Fixed
assembly still checks viscosity then density after fixed metric preparation
and before scalar diffusivity/cache setup.

The CPU aggregate command
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2`
passes. From `examples/ROM_low_Re_mini`, the objective-definition diagnostic
exits 0 with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`. The adaptive scalar
smoke from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` exits 0 with
8 modes and objective `1.88349396E+01`; it traverses fixed assembly and the
moved coefficient checks, while retaining the existing experimental
algebraic warning. Independent Terra review confirms source equivalence and
unchanged call ordering; the objective-definition diagnostic alone does not
assert coefficient uniformity. `git diff --check` passes. The long 2+2 MPMD
case remains on its pre-change executable and is not evidence for this SHA.

## Adaptive scalar cache policy ownership (`76ed50c`)

`rom_operators_t%assemble_adaptive_spatial_blocks` now decides whether its
forward and enriched-test scalar transport blocks can be reused. It retains
the former CPU-only guard, associated scalar mode requirements, value/storage
revision keys, scalar lift staging revision and conditional test-rank check.
The problem driver no longer reads or reconstructs that cache policy. The
checks add no collective and feed the same reuse flags into metric and spatial
assembly.

The CPU aggregate build
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2`
passes. `ROM_rugby_ball_operator_cache_revision_diagnostic` exits 0 with
`ROM basis ownership and projected-cache revision checks passed`. The adaptive
scalar smoke exits 0 with 8 modes and objective `1.88349396E+01`; its existing
experimental algebraic warning remains. Independent Terra review confirms
eligibility and ordering preservation. The smoke does not exercise constrained
enriched cache reuse; that production path and GPU runtime remain unverified.

## Fixed scalar cache setup ownership (`13449ff`)

The operator owner now handles fixed scalar transport cache invalidation or
preparation, including the adaptive CPU eligibility branch and optional
constrained enriched-test blocks. It receives the basis, lift, weights and
diffusivity explicitly; cache revisions and storage remain owned by
`rom_operators_t`. The fixed problem driver calls this after scalar
diffusivity preparation and before fixed spatial assembly. Basis/lift data,
cache ordering, and the CPU/device policy are unchanged.

The integrated CPU aggregate build passes. The operator cache revision
diagnostic exits 0; the adaptive scalar smoke exits 0 with 8 modes and
objective `1.88349396E+01`, retaining its established experimental algebraic
warning. Independent Terra review confirms the branch, inputs, and order match
the former implementation and found no dependency cycle. The same-space smoke
does not verify constrained enriched production reuse; that path and GPU
remain unverified.

## Basis-dependent operator cache invalidation (`b5fd260`)

The operator owner now exposes one basis-reception invalidation operation.
Standard streamed reception clears the projected-tensor and scalar-mixing
validity keys but retains scalar-transport allocations for revision-keyed
replacement. Petrov and constrained reception also invalidate scalar
transport. The dispatcher no longer resets the same caches before entering
those specialized readers, so each path reaches the same invalid state once.

The integrated CPU aggregate build passes. The operator cache revision
diagnostic and adaptive scalar smoke pass; the latter completes with 8 modes
and objective `1.88349396E+01` with its existing experimental algebraic
warning. `git diff --check` passes. These checks cover owner/cache lifecycle;
live streamed Petrov and constrained receive remain unverified.

## Non-ROM CPU optimizer smoke (`b5fd260`)

Built the native `mma` example against the integrated ROM refactor library
using `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target mma -j2`.
Ran one MPI rank with `OMP_NUM_THREADS=1` from
`/tmp/neko-top-native-mma-smoke`; that isolated directory contains the checked
`examples/mma/mma.case` and the existing mini `box.nmsh`. The run exited 0,
initialized the native FOM problem, and reported successful MMA convergence
after 15 iterations (0.244 s optimizer time). This is a non-ROM API/optimizer
smoke, not a FOM/ROM objective equivalence comparison or G8 completion.


## Separate concrete closure owners (`9b106fa`)

Split the former `rom_closures` module into `rom_closure_contract`,
`rom_urans_closure`, `rom_memory_closure`, and `rom_spatial_closure`. Updated
CMake and direct imports in the ROM problem, model, time scheme, adjoint,
export, fitters and closure diagnostics. A procedure-body comparison against
the parent source found all 46 original procedures present with identical
bodies and no missing or changed procedure. The existing eddy-viscosity owner
continues to consume the shared capability contract.

The integrated CPU command
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_urans_closure_owner_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_spatial_closure_owner_diagnostic -j2`
passes. With `OMP_NUM_THREADS=1` from `examples/ROM_low_Re_mini`, the URANS
owner diagnostic exits 0 and reports zero full-stress policy and projection
errors; memory and spatial owner diagnostics report their `*_PASSED` markers.
The time-varying BDF1 diagnostic reports finite-difference relative discrepancy
`6.92e-11`, state-dot relative discrepancy `1.90e-11`, and zero-closure error
`0.0`. Terra review passes the module split and narrowed imports, finding no
missing symbols or dependency cycle. These checks do not establish the pending
shared residual/derivative contract or streamed production closure fits; G6
remains partial.


## Shared closure capability aggregation (`631bfd8`)

`rom_closure_contract::rom_combine_closure_capabilities` now owns the common
active-capability combination rule. The problem driver gathers declarations
from active closure owners and passes a fixed-size list plus its active mask.
The contract unions contribution capabilities and intersects exact/projected
adjoint support. With no active closure, both adjoint paths remain supported.
The memory closure owner diagnostic now checks active, inactive, unsupported
and empty selections. The integrated CPU application/diagnostic aggregate build
and the focused diagnostic pass; Terra review confirms the prior semantics.
No residual/derivative method signatures or equations changed.

## Operator-owned quadratic tensor (`16e242a`)

Fixed and adaptive spatial assembly now pass `rom_operators_t%quadratic`
directly to the shared forward assembly procedure. The full local tensor and
publication copy are removed. A shape-aware preparation operation frees and
rebuilds on rank change, retains same-rank matrices, and zeros values before
assembly. The convection kernel also skips `matrix_t%init` when each matrix
already has the required shape; scalar transport continues adding to the
preceding velocity contribution. The forward shared procedure takes sibling
cache values explicitly and no longer receives the operator parent, avoiding
parent/component dummy aliasing. Fixed/adaptive publication validates the
operator-owned tensor instead of copying it.

The integrated CPU command
`cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_operator_cache_revision_diagnostic -j2`
passes. The cache revision diagnostic passes. One- and two-rank CPU assembly
regressions exit 0 under `5e-13`; convection relative errors are
`9.23e-17` and `1.62e-16`, rectangular Petrov convection remains at
`1.07e-16` and `5.46e-17`, and scalar quadratic difference is zero. Adaptive
sensitivity smoke exits 0 with 8 modes and objective `1.88349396e+01`, retaining
its existing experimental algebraic warning. Terra review found no CPU lifecycle,
ordering, or aliasing blocker. Reused `matrix_t` host/device mirror coherence
remains unverified without accelerator runtime coverage; no GPU or performance
claim is made.

## Fixed objective block lifecycle (`5d6e92e`)

`rom_operators_t%prepare_objective_blocks(rank)` now owns the three fixed
viscous objective reduced matrices. It retains and zeroes same-rank storage,
and frees/rebuilds when the rank changes. `rom_problem_assemble_fixed` delegates
this lifecycle after closure fitting instead of allocating the arrays itself.
The operator cache revision diagnostic exercises same-rank reset and rank
change. The integrated CPU application/diagnostic aggregate build and the
adaptive scalar smoke pass (8 modes, objective `1.88349396E+01`). GPU mirror
coherence remains unverified.

## Basis-owned streamed reference projection (`a4701ec`)

The basis now provides `project_reference_trajectory`, which selects its trial
matrix, stages the native SEM weights to host for POD recovery, and projects
ordinary streamed states with the basis scalar metric and lift. Eddy-viscosity
and memory fitters call this shared operation; their calibration window,
forward-family rank validation, memory projection, fitting and diagnostics stay
closure-owned. The integrated CPU application plus diagnostic aggregate build
passes. The memory closure owner diagnostic exits 0 (relative fit residual
`3.88345e-16`), and the operator cache revision diagnostic exits 0. The
adaptive scalar smoke exits 0 with 8 modes and objective `1.88349396E+01`.
That smoke uses the algebraic adaptive fixture and does not invoke a streamed
closure fit; production streamed fitting remains an open G6 check.

## Shared fixed/adaptive initial-state projection (`c5531fa`)

`rom_project_simulation_initial_state` now selects the scalar-aware or
velocity-only projection and delegates to the existing basis projection and
reduced Gram solve. Both fixed assembly and adaptive operator reassembly call
this adapter, removing duplicate dispatch and preserving the same reset Neko
fields and lift subtraction. The integrated CPU application and diagnostic
aggregate builds pass. The operator cache revision diagnostic passes; the
adaptive sensitivity smoke exits 0 with 8 modes and objective
`1.88349396E+01` (experimental algebraic warning unchanged).

## Review repair and objective-window cleanup (`89390de`, `18711df`)

Terra review identified a Fortran lifetime ambiguity from retaining a borrowed
trial-dictionary pointer through the new basis reference projection. The basis
now passes its owned matrix directly into POD recovery and validates that the
matrix is allocated. The CPU application build passes after the repair. The
review confirmed that the shared fixed/adaptive initial projection preserves
its prior operands and that streamed reference projection preserves host weight
staging, scalar weighting, memory rank validation and the recovery reduction;
streamed production fit execution remains unverified.

The unreferenced `rom_problem` objective window wrapper and its unused import
were removed, leaving the objective owner as the sole production implementation.
The CPU `neko-top` and `ROM_low_Re_mini` targets build successfully.

## Closure-owned URANS lift policy (`87723ca`)

Production `rom_problem` lift construction now supplies the configured URANS
closure state to `rom_lift_init`, removing the second production read of
`urans_closure.mode`. Standalone lift callers preserve their former JSON-derived
behavior when the optional argument is absent. The CPU application and
aggregate diagnostics build passes. From `examples/ROM_low_Re_mini`, the lift
weak-decomposition diagnostic exits 0 and the URANS owner diagnostic reports
full-stress policy error `0.0` and projection errors `0.0` for all three
components.
After `87723ca`, the adaptive scalar smoke also exits 0 from
`/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` with 8 modes and objective
`1.88349396E+01`; the existing experimental algebraic warning is unchanged.

## Integrated one-rank operator equivalence after `87723ca`

Using the maintained fixture `/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case`,
run from that fixture directory:

`OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_cpu_assembly_regression_diagnostic ROM_cpu_assembly.case /tmp/rom_cpu_assembly_latest.csv`

The current integrated CPU executable exits 0 at the declared `5e-13`
tolerance. Reported relative Frobenius errors are mass `0`, diffusion
`1.54e-16`, Brinkman `2.08e-16`, Brinkman lift `1.13e-16`, convection
`9.23e-17`, scalar linear/constant/quadratic/implicit all `0`, Petrov cross
mass `3.47e-16`, Petrov Brinkman `2.81e-16`, Petrov Brinkman lift
`4.23e-16`, and rectangular Petrov convection (test rank 2, trial rank 3)
`1.07e-16`.

The URANS owner diagnostic now explicitly tests the policy argument: its case
JSON remains `urans_closure.mode=off`, its configured closure owner is enabled,
and it passes that owner state to `rom_lift_init`. The diagnostic passes,
covering the production ownership path distinct from standalone JSON fallback.

## Eddy-viscosity calibration lifecycle (`222bddc`)

`rom_eddy_viscosity_closure_t%reset_calibration` now owns clearing only the
runtime calibration state (`calibrated`, effective ratio, fit error), preserving
requested ratio, maximum ratio and objective inclusion. `rom_problem_free_arrays`
uses this method instead of writing closure fields. The integrated CPU
application/diagnostic aggregate build passes. The memory/eddy closure owner
diagnostic exits 0, retains the expected fit residual `3.88345e-16`, and checks
that closure policy is unchanged by reset.
After `222bddc`, the adaptive scalar smoke exits 0 from
`/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` with 8 modes and objective
`1.88349396E+01`; the existing experimental algebraic warning remains.

## URANS closure state query boundary (`0476237`)

The activation, received-readiness, and molecular full-stress policy fields in
`rom_urans_closure_t` are private. `rom_problem` and the URANS diagnostics query
these values through side-effect-free owner bindings. The closure contract and
operator policy are unchanged. The CPU application and diagnostic aggregate
compiled; the first combined build stopped at the explicitly requested owner
diagnostic because that test still accessed the newly private fields. Updating
the test to use the query methods fixed the compile error, and the targeted
owner diagnostic rebuilt and exited 0 with full-stress and projection errors
all zero. The adaptive CPU sensitivity smoke also exited 0 with 8 modes and
objective `1.88349396E+01`. Independent Terra review passed this access-boundary
change. Streamed production fitting and constrained optimizer equivalence
remain unverified.

## Memory closure configuration query boundary (`fcdd816`)

The enable, history-state and timescale configuration components of
`rom_memory_closure_t` are private. `rom_problem` reads these through owner
queries; the standalone linear/history diagnostic cases now configure them via
the closure's `configure` method. The CPU application and diagnostic aggregate
compile. The focused memory closure owner diagnostic exits 0 with relative fit
residual `3.88345e-16` and `MEMORY_CLOSURE_OWNER_PASSED`. Independent Terra
review confirms the same configuration and runtime branching. No recurrence,
fit, adjoint, compatibility or MPI behavior changed. Streamed production
fitting remains unverified.

## Spatial closure configuration query boundary (`636e0f3`)

The enabled and finite-difference-check settings in `rom_spatial_closure_t` are
private. `rom_problem`, the streamed-fit owner and the closure diagnostic use
side-effect-free closure queries. The CPU application and diagnostic aggregate
build pass. The focused spatial owner diagnostic exits 0 with retained SVD
rank 1/1, zero relative residual, and `SPATIAL_CLOSURE_OWNER_PASSED`.
Independent Terra review found no change to activation, compatibility, fit,
residual or finite-difference policy. The production streamed fit remains
unverified.

## Eddy-viscosity policy and calibration query boundary (`82e256f`)

The requested/effective/max ratios, fit error, objective inclusion and
calibration status in `rom_eddy_viscosity_closure_t` are private. `rom_problem`
uses owner queries for compatibility, export and diagnostic values, and the
objective evaluator queries objective inclusion from the closure. The memory
closure diagnostic now configures fixed/fit policy and uses owner methods for
calibration and reset checks; the objective diagnostic also configures the
owner instead of writing closure state directly. The integrated CPU application
and diagnostic aggregate build pass. The memory closure owner diagnostic exits
0 with fit residual `3.88345e-16`; the objective-definition diagnostic exits 0
with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`; the URANS owner diagnostic
reports zero stress-policy and projection errors. Independent Terra review
passes. Streamed eddy-viscosity calibration remains unverified.

## Remove duplicate problem objective scalars (`16c573d`)

Removed the unused `rom_problem_t%viscous_molecular_value` and
`%viscous_closure_value` fields. The objective evaluator's single
`rom_objective_values_t` remains the source for diagnostics and output. A
repository-wide reference search confirmed the deleted problem fields had no
readers or writers. The CPU `neko-top` target rebuilds successfully. Output
schema and objective values are unchanged.

## Volume constraint policy ownership (`b8938fc`)

The enabled, maximum/minimum and limit fields in `rom_volume_constraint_t` are
private. `rom_problem` uses owner queries for candidate volume dispatch and
optimizer policy; the native JSON configuration and the diagnostic use the
same typed policy operation. Changing max/min retains the prepared mask and
measure; disabling or transitioning enabled state clears the mask lifecycle.
The CPU application and diagnostic aggregate build pass. The objective
definition diagnostic exits 0 with `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`;
its maximum and minimum value/gradient sign checks pass. Independent Terra
review found no change to inequalities, mask weighting or normalization.

## URANS step-time interpolation ownership (`5b2925f`)

`rom_urans_closure_t%integration_start_rel` is private. The closure now owns
one-based BDF1 step-to-knot time conversion through `interpolate_step`; forward
and adjoint drivers pass the same step and timestep, and the duplicate exported
`rom_bdf1_closure_interpolate` wrapper is removed. CPU `neko-top`, mini-app,
time-varying closure diagnostic and diagnostic aggregate builds pass. The
manufactured URANS diagnostic exits 0: finite-difference error `6.9215e-11`,
state-dot error `1.9003e-11`, Taylor remainder from `2.0732e-10` to
`3.2394e-12`, and zero-closure max error 0. The independent NumPy oracle
passes with state/lambda/adjoint maximum errors `2.776e-17`/`1.388e-17`/
`1.735e-17` and Taylor ratios near 4. Independent Terra review confirms the
exact prior time expression and unchanged forward/transpose equations.

## URANS reduced export ownership (`24900a7`)

Reduced knot operators/lifts and received outer-iteration metadata are private to `rom_urans_closure_t`. The closure exposes knot/outer queries and copies its reduced-size time/operator/lift data into a host snapshot for the existing standalone exporter. CSV names, time-origin addition, and knot/i/j order are preserved. CPU app and full diagnostic aggregate builds pass; the closure owner diagnostic reports all projection/time/operator/lift errors as zero. The reduced-system export diagnostic passes with manufactured two-knot data and emits shifted times 0.1/0.3 and expected operator/lift rows. Independent Terra review reran that diagnostic and passed. Knot-time storage and full-space received fields remain public and need later encapsulation.

## Objective-kind flag ownership (`9470206`)

The viscous, Brinkman and scalar-mixing presence flags are private to `rom_objective_config_t`; problem/sensitivity/eddy-fit consumers use read-only queries. Synthetic diagnostics use a typed presence setter. Configuration parsing still rejects an empty objective list. CPU app, mini-app and full diagnostics aggregate builds pass. Objective weight, sensitivity-correlation, objective algebra and native objective-definition diagnostics pass; the native adapter still recognizes all three definitions. Independent Terra review passes and confirms no objective formula, time window or weight change.

## Objective-owned eddy-fit interval (`77d46c5`)

The objective configuration now selects the reference eddy-viscosity fit window, owning the existing objective interval union, trajectory clipping and full-trajectory fallback. `rom_eddy_viscosity_fit` calls that method and the duplicate free helper is removed. CPU app, mini-app and full diagnostics aggregate builds pass; native objective-definition diagnostic exits 0 with all 3 definitions. Independent Terra review confirms the old interval logic is preserved. No calibration policy changed.

## URANS reference-payload lifecycle (`ef6872d`)

Knot times, streamed fields and fields-per-knot are private. `receive` now uses local recovery buffers then transfers them through `adopt_reference_payload`; the owner validates metadata/count, copies times and move_allocs field storage. `mark_received` is private. CPU app, mini-app and URANS owner/FF diagnostic targets build; the owner diagnostic exits 0 with full-stress policy and time/operator/lift projection errors all zero. Independent Terra review confirms protocol and scientific behavior unchanged. Production recovery/downstream validation still covers finite/order and field-layout constraints; adoption only checks metadata/count. Streamed production-fit evidence is still unverified.

## URANS payload time/field ownership (`ef6872d`)

`rom_urans_closure_t` now privately owns knot times, streamed reference fields and fields-per-knot. Recovery fills local buffers and the closure adopts the payload through a validated metadata/count operation and `move_alloc`; received marking is private. CPU app, mini-app, and URANS owner/FF diagnostic targets compile. The owner diagnostic passes with zero full-stress and time/operator/lift projection errors. Independent Terra review confirms the existing recovery protocol, payload and projection are preserved. Time ordering/finiteness and DOF checks remain in existing production recovery/projection validation; the adoption boundary checks metadata/count.

## Fitted memory history operator ownership (`0219817`)

The fitted memory history matrix is private. The closure exposes presence/copy operations; the problem driver delegates one-copy installation into the model runtime, which increments model revision once as before. The reduced-system export view receives an allocatable snapshot only for enabled history mode with a fitted matrix, preserving export selection and lifetime. CPU app, mini-app and diagnostics aggregate builds pass; the memory owner diagnostic exits 0 with residual `3.88345e-16` and `MEMORY_CLOSURE_OWNER_PASSED`. Independent Terra review confirms no runtime/export or scientific change. Production streamed-fit integration remains unverified.

## Spatial closure fit-state ownership (`11495d6`)

Spatial closure configuration and fit-result storage are private. The owner exposes the cutoff query and a result snapshot used only by the focused diagnostic; production consumers have no added copy path. CPU app, mini-app, spatial owner diagnostic and diagnostics aggregate build pass. The diagnostic exits 0 with retained rank 1/1, zero residual and `SPATIAL_CLOSURE_OWNER_PASSED`. Independent Terra review confirms no formula or lifecycle change. Production streamed-fit integration remains unverified.

## Memory closure fit-state ownership (`3e99f8b`)

Fit configuration/results and work buffers are private: ridge/error/rank, explicit operator, indices, SVD values, fit times/reference/target/prediction. The owner exposes a diagnostic snapshot and fit-sample lifecycle query. CPU app, mini-app and diagnostics aggregate build pass; the memory owner diagnostic exits 0 with residual `3.88345e-16` and `MEMORY_CLOSURE_OWNER_PASSED`. Independent Terra review confirms no external direct field use or change to fit/report behavior. Production streamed-fit integration remains unverified.

## Memory closure fit-state privacy (`3e99f8b`)

All retained fit configuration/results/work buffers are private to the memory closure. The owner diagnostic now checks through `copy_fit_result` and `has_fit_samples`; production fit, contribution and report routines remain unchanged. CPU app, mini-app and full diagnostics aggregate builds pass; memory diagnostic exits 0 at residual `3.88345e-16`. Independent Terra review confirms no external direct field references or behavior change. Streamed production-fit integration remains unverified.

## Objective scalar-policy ownership (`82205e0`)

Objective weights and window endpoints are private to `rom_objective_config_t`.
The objective owner provides typed weight/window configuration methods and
read-only scalar queries; `rom_problem`, audit serialization and diagnostic
drivers no longer access these fields directly. The formula, objective
registration order, configured values, interval endpoints, and audit keys/order
are unchanged. Repository-wide Fortran search found no external direct field
references.

Checks on the CPU build at `82205e0`:

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j2` — exit 0.
- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_production_rom_gradient_diagnostic ROM_rugby_ball_objective_weight_diagnostic ROM_rugby_ball_objective_definition_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_weight_diagnostic` — exit 0; reports raw values `3.678750e-1`, `2.528750e-1`, `1.528500e-1` and signed total `4.264462e+1`.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — exit 0; `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.
- Independent Terra review — PASS. No G6 claim follows from these focused ownership checks; streamed closure fits, constrained optimizer comparison, and the non-ROM regression remain open.

## Objective spatial-mask ownership (`e372e07`)

`rom_objective_config_t` now privately owns all objective masks and their
measures. Adaptive sensitivity applies viscous and Brinkman masks through
owner methods into its existing work vectors; measure queries use the same
values prepared by the existing weighted global contractions. Mask placement,
operand order, normalization, local/global reduction boundaries and formulas
are unchanged. Synthetic diagnostics install already-prepared masks and
measures through an owner method. Repository search finds no direct external
mask/domain field access.

Checks on the CPU build at `e372e07`:

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_sensitivity_correlation_diagnostic ROM_rugby_ball_objective_weight_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_sensitivity_correlation_diagnostic` — exit 0; `r=2`, `e=3`, 3 steps; raw density verifies masked Brinkman with exact `r x r` and projected `e x r` correlations.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_weight_diagnostic` — exit 0; prior raw values and signed weighted total unchanged.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — exit 0; reports `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.
- Independent Terra review — PASS after fixing the synthetic fixture to initialize `assembly_mask` before installation. Device-side fixture synchronization remains unverified.
- One-rank adaptive production sensitivity smoke at `e372e07`: from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213`, run `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin` — exit 0; 8 modes, objective `1.88349396e+01`. The fixture reports the existing warning that algebraic adaptive sensitivity is experimental/unverified. This is a lifecycle smoke, not scientific validation.

## ROM output-policy facade (`42f4eec`)

`rom_problem_t%enable_output` is private and the optimizer plus URANS FF
reference diagnostic use `set_output_enabled`. The default, JSON-derived
setting, optimizer override point, and output lifecycle are unchanged.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini -j2` — exit 0.
- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_URANS_FF_reference_diagnostic -j2` — exit 0.
- An initial build command used the target name with incorrect lowercase spelling and exited 2 with “No rule to make target”; correcting the target spelling rebuilt the intended diagnostic successfully.

## Volume-constraint mask ownership (`21418bf`)

`rom_volume_constraint_t` now privately owns its prepared spatial mask and
domain measure. Production preparation retains its weighted global measure;
synthetic fixtures install a deep-copied prepared mask and measure. Native
inequality/sign operations and design/gradient scaling are unchanged.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_objective_definition_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — exit 0; `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.
- Independent Terra review — PASS. Device-side fixture synchronization remains unverified.

## Objective configuration privacy (`d4bbb59`)

Objective mask names and scalar-mixing reference value are private to
`rom_objective_config_t`; the diagnostic reads the scalar value through a
typed query. Configuration parsing and all objective formulas are unchanged.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_objective_definition_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — exit 0; `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.

## Shared fixed/adaptive forward spatial assembly (`4a2203c`)

The operator owner now routes fixed and adaptive forward-space physical
assembly through one helper. Their separate metric, cache and enriched-test
lifecycle remains in the respective entry points. The helper receives the
explicit scalar-enable flag and preserves the existing optional scalar,
overintegration and scalar-cache behavior, including the fixed full-stress and
dealiasing flags.

- CPU build of `neko-top`, `ROM_rugby_ball_diagnostics`, and the two focused diagnostics — exit 0.
- One-rank CPU assembly regression — exit 0; largest relative Frobenius error `4.23e-16`, predeclared tolerance `5e-13`.
- Operator cache revision diagnostic — exit 0.
- Adaptive sensitivity smoke — exit 0; 8 modes, objective `1.88349396e+01`, existing experimental algebraic warning retained.
- Independent Terra review — PASS after adding explicit `has_scalar` forwarding, including the false-with-scalar-inputs edge case. GPU verification remains unavailable.

## Shared enriched-test spatial assembly (`92050b9`)

Fixed and adaptive constrained-enriched test blocks now use a common operator
owner helper. The fixed path retains its dealiasing and overintegration
arguments; adaptive retains its absent overintegration path and scalar cache
reuse flag. The selected test velocity/scalar vectors and assembly order are
unchanged.

- CPU build of `neko-top`, `ROM_rugby_ball_diagnostics`, and focused diagnostics — exit 0.
- One-rank CPU assembly equivalence — exit 0; maximum relative Frobenius error `4.23e-16` versus `5e-13` tolerance.
- Two-rank CPU assembly equivalence — exit 0; maximum relative Frobenius error `1.79e-16` versus `5e-13` tolerance.
- Operator cache revision diagnostic — exit 0.
- Adaptive scalar sensitivity smoke — exit 0; 8 modes, objective `1.88349396e+01`, existing experimental warning retained.
- Independent Terra review — PASS for the bounded extraction. Full G3 formulation, MPI and GPU coverage remains unverified.

## Current closure owner diagnostics (`92050b9`)

Rebuilt and ran the focused memory, spatial, and URANS owner diagnostics against
the current integrated library. Memory fit residual is `3.88345e-16`; spatial
retained rank is `1/1` with zero residual; URANS full-stress policy and owner
projection errors are zero. These synthetic owner checks do not replace the
still-open streamed production-fit and constrained optimizer comparisons.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_spatial_closure_owner_diagnostic ROM_rugby_ball_urans_closure_owner_diagnostic -j2` — exit 0.
- All three diagnostics from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` with `OMP_NUM_THREADS=1` — exit 0.

## Current supported-formulation and transform checks (`92050b9`)

- `/scratch/nobis/POSTDOC/PYSEMTOOLS/miniconda3/.conda/envs/pySEMTools/bin/python3 tests/rom_rugby_ball/formulation_configuration_diagnostic.py` — exit 0; both available cases, all four supported basis pairs, and invalid-pair rejection checked.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_basis_transform_contract_diagnostic` — exit 0; algebraic transform JVP/VJP relative error `3.4694e-18`.

These do not close the open production mapped-pullback, projected-adjoint, vector-potential runtime, or constrained optimizer gates.

## Production mapped-design pullback step-resolution check (working tree after `92050b9`)

The manufactured production-gradient diagnostic now tests steps
`[2e-3, 1e-3, 1e-4, 1e-5, 1e-6]` and requires both mapped-chi and
design-pullback pairings to pass their existing tolerance at two or more step
sizes. No tolerance, production formula, or optimizer policy changed. The new
two-point minimum guards against acceptance at one isolated step.

- Build: `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_production_rom_gradient_diagnostic -j2` — exit 0.
- Run from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213`: `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_production_rom_gradient_diagnostic ROM_low_Re_mini.case unused viscous manufactured` — exit 0; full log `/tmp/rom_gradient_pullback_current.log`.
- At `2e-3`, mapped-chi/design errors are `1.094e-13`/`1.084e-13`; at `1e-3`, `2.197e-13`/`2.194e-13`, against unchanged `4.188e-12` tolerances. The finite-difference estimates differ by about `1.1e-13`; smaller steps show increasing cancellation error. Best scaled errors are `0.02612`/`0.02588`.
- Independent Terra source/log review — PASS for the diagnostic change and two-point guard. The manufactured basis still emits its existing failed admissibility-projection warning, and optimizer pairing gap (`3.748e-7`) remains outside this test's acceptance; G4–G5 remain partial.

## Nonorthogonal dictionary diagnostic API repair (`e1d4fc6`)

Updated the synthetic BDF1 mode-cotangent fixture to provide its viscous and
Brinkman masks through `rom_objective_config_t`, matching the current
sensitivity-owner contract. The expected arrays and contraction formulas are
unchanged.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_nonorthogonal_dictionary_diagnostic` — exit 0; physical trajectory error `1.1102e-16`, objective error `1.7347e-18`, exact sensitivity error `1.0842e-19`, maximum BDF1 sensitivity FD error `3.0570e-13`.

## Adaptive sensitivity pullback dispatch ownership (`bd5d1c2`)

`rom_sensitivity_compute_density` now returns the adaptive mode-motion
dispatch decision after its existing source/combinations validation. The
problem coordinator consumes this result; its duplicated source/tau predicate
is removed. The predicate is unchanged: adaptive transform enabled, source
`exact_galerkin` or `exact_algebraic`, and `abs(tau) > 10*epsilon(rp)`.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_sensitivity_correlation_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_sensitivity_correlation_diagnostic` from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` — exit 0; raw density and correlation checks pass. The diagnostic checks all 16 combinations of four sources, adaptive enabled/disabled, and zero/nonzero tau.
- Rebuilt and ran `ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin` on the integrated source — exit 0; 8 modes, objective `1.88349396E+01`; existing experimental algebraic warning retained.
- Terra review — PASS; source policy and prior validation ordering are equivalent, callers are updated, and G4–G5 remain open.
- A separate production-step probe did not provide regression evidence. The source mini case requests user initial conditions and stops at Neko's dummy callback. A disposable `/tmp` copy with uniform initial conditions progresses through initialization/projection, then exits at the existing `ROM scalar objective shape mismatch`. No source fixture or production code was changed by these probes.

## Basis-owned enriched test rank (`70e7235`)

`rom_basis_materialize_active_modes` now publishes the active enriched adjoint
test rank when the constrained-enriched representation is materialized. The
problem's fixed-assembly and adaptive-reassembly rank assignments are removed.
Adaptive transformations retain the same rank, so this preserves the previous
value while making basis metadata lifecycle basis-owned.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_operator_cache_revision_diagnostic -j2` — exit 0.
- `OMP_NUM_THREADS=1 /tmp/neko-top-p8-g8-integrated-build-final/tests/rom_rugby_ball/ROM_rugby_ball_operator_cache_revision_diagnostic` from `/tmp/rom_adaptive_cotangent_workspace_smoke_20261213` — exit 0; `ROM basis ownership and projected-cache revision checks passed`. The lifecycle check materializes trial rank 2/test rank 3 twice.
- Independent Terra review reran the same diagnostic in the integrated build — exit 0; no ownership, rank-lifecycle, or adaptive-reassembly blocker.
- Terra's targeted review of `rom_problem_assemble_fixed` found it coordinates existing basis, lift, operator, closure-fit and initial-projection owners. Moving the whole sequence would only relocate orchestration and create an overly broad context, so no such extraction was made.

After the preceding sensitivity package, the integrated CPU aggregate targets
`ROM_rugby_ball_diagnostics` and `ROM_low_Re_mini` also build successfully. The
aggregate was built before `70e7235`; only the affected operator-cache target
was rebuilt after this metadata change.

## Enriched adjoint rank encapsulation (`a49f80b`)

The basis now keeps its active enriched test rank private and exposes a
read-only query. All production consumers use the query. The synthetic
sensitivity diagnostic creates its unequal trial/test dictionaries through
`set_mode_representations` and `materialize_active_modes`, then tears them down
through `rom_basis_t%free`.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_diagnostics -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_operator_cache_revision_diagnostic` — exit 0; rank 2/3 repeated-materialization and cache checks pass.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_sensitivity_correlation_diagnostic` — exit 0; 16-case dispatch matrix, raw density, and exact/projected correlations pass.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin` — exit 0; 8 modes, objective `1.88349396E+01`; existing experimental algebraic warning retained.
- Independent Terra review confirms all production field reads use the getter, the exported JSON field/value are unchanged, and adaptive reassembly retains the published rank.

## Current integrated CPU rebuild and closure oracles (`a49f80b`)

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_diagnostics -j2` — exit 0.
- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target ROM_low_Re_mini -j2` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case` — exit 0; fit residual `3.88345e-16`, frozen eddy-viscosity fit error `0`.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_spatial_closure_owner_diagnostic ROM_low_Re_mini.case` — exit 0; both manufactured fits retain rank `1/1` with zero residual.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_urans_closure_owner_diagnostic ROM_low_Re_mini.case` — exit 0; full-stress policy and all three projection errors are zero.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — exit 0; assembly error `2.7756e-17`, FD error `6.9215e-11`, state-dot error `1.9004e-11`, and BDF1 Taylor residual decreases by a factor of four per halved step.

These are current-source CPU owner/manufactured checks. The production 2+2
URANS stream in `/tmp/neko-top-current-mini-e2e/` remains a separate active
historical-executable run and is not evidence for the current-source comparison.

## Adaptive sensitivity reduced-moment storage (`bf665e2`)

The adaptive cotangent workspace now owns the reduced BDF1 temporal moments and
objective pullback moments across same-rank candidate evaluations. Each prepare
zeros all entries, reallocating only when rank/shape changes; workspace teardown
releases both bundles. No contraction order or formula changed.

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j2` — exit 0.
- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --target neko-top ROM_rugby_ball_nonorthogonal_dictionary_diagnostic ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic -j2` — exit 0.
- Nonorthogonal dictionary diagnostic — exit 0; trajectory/objective/sensitivity errors `1.1102e-16`, `1.7347e-18`, `1.0842e-19`; BDF1 FD error `3.0570e-13`. Repeated same-shape temporal moment preparation is checked.
- Objective-definition diagnostic — exit 0; all 3 native definitions reported, repeated same-shape objective-moment preparation checked.
- Adaptive sensitivity smoke — exit 0; 8 modes, objective `1.88349396E+01`; existing experimental algebraic warning retained.
- Independent Terra review reran the three diagnostics and passed. The smoke invokes one production pullback per run; GPU behavior and performance are unverified, and no performance claim is made.

## Canonical ROM CASE schema and recovery parity (`77f4dec`)

Implemented the ROM-only public CASE redesign without changing ordinary
non-ROM state recovery: ROM MMA is selected by
`optimization.solver.type = "rom_mma"`; ROM basis, history, transform,
projection, reduced integration, closure list, validation, output and
diagnostics live under `optimization.solver.rom`. Python resolution is shared
by POD and URANS stream consumers. Fortran closure implementations receive
individual objects from the same list. Old ROM parser aliases and the
`state_recovery.type = "rom"` factory alias are removed. Adjoint POD
normalization retains its existing default of zero. URANS objective statistics
default to supported `mean_only`; history defaults to depth one for URANS,
memory and spatial closures and three otherwise.

- Python `py_compile` for the four recovery/configuration modules and both new
  diagnostics — exit 0.
- `rom_case_schema_diagnostic.py` — PASS across six ROM examples, all four
  basis pairs, transforms/defaults, closure objects and invalid configuration
  cases.
- `rom_case_parser_diagnostic.py` — PASS for common POD/URANS stream settings,
  inherited settings/defaults and ordinary flat non-ROM POD/URANS parsing.
- `formulation_configuration_diagnostic.py` — PASS; all four supported basis
  pairs.
- Incremental integrated CPU build of `neko-top`, `ROM_low_Re_mini` and the
  affected closure/objective diagnostics — exit 0. Prior clean-first build of
  the same targets passed before the final Python-only schema refinements.
- Final executable provenance: source revision `77f4dec`; the repository's
  `examples/ROM_low_Re_mini/neko` executable SHA-256 is
  `3f4217293c57aa682ed7824b613f4196d2c15d1277ae3c570b379fcd4081d357`.
- Current integrated lifecycle diagnostic — PASS for basis ownership and
  projected-cache revisions. Current-source memory and spatial closure owner
  diagnostics pass; memory fit residual `3.88345e-16`, spatial rank `1/1`
  with zero residual. URANS owner diagnostic passes with zero reported policy
  and projection errors. The nonorthogonal dictionary binary was not present
  in the integrated build directory; its earlier result remains historical
  evidence and was not rerun here.
- `git diff --check` — PASS.

The existing 2+2-rank production URANS MPMD process remains active in
`/tmp/neko-top-current-mini-e2e` (PID 3587476 launcher, 3587479 Python streamer,
3587481 Neko; over one day elapsed at last check). No competing production MPMD
case was launched. Therefore a final-source, canonical-CASE end-to-end
comparison is still UNVERIFIED. GPU/HIP hardware is unavailable; no GPU result
or performance claim is made. The configuration change does not alter the
previously recorded scientific baseline discrepancies.

## Clean final-source CPU rebuild and focused regression rerun (`c3ce05e`)

- `cmake --build /tmp/neko-top-p8-g8-integrated-build-final --clean-first
  --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics
  ROM_rugby_ball_objective_definition_diagnostic
  ROM_rugby_ball_urans_closure_owner_diagnostic
  ROM_rugby_ball_memory_closure_owner_diagnostic
  ROM_rugby_ball_spatial_closure_owner_diagnostic -j2` — exit 0.
- Built the nonorthogonal dictionary, reduced BDF1 adjoint, and time-varying
  closure diagnostics after the clean pass — exit 0.
- On the rebuilt binaries: basis lifecycle/cache revision passes;
  nonorthogonal trajectory/objective/sensitivity relative errors are
  `1.1102e-16`, `1.7347e-18`, `1.0842e-19`; BDF1 sensitivity FD error is
  `3.0570e-13`; reduced BDF1 adjoint relative error is `1.0598e-12`;
  time-varying closure assembly error is `2.7756e-17`, FD error is
  `6.9215e-11`, and state-dot error is `1.9003e-11`.
- Current-source objective definition diagnostic passes (3 native definitions).
  Memory closure fit residual is `3.88345e-16`; spatial fit rank is `1/1`
  with zero residual; URANS policy and projection errors are zero.
- Rebuilt `examples/ROM_low_Re_mini/neko` SHA-256 remains
  `3f4217293c57aa682ed7824b613f4196d2c15d1277ae3c570b379fcd4081d357`.

The 2+2-rank production URANS run remains active (PIDs 3587476, 3587479,
3587481; elapsed over one day). No final-source MPMD comparison has been
launched while it is active. The CPU integration gate therefore remains open;
GPU/HIP execution remains unavailable and unverified.

## History-rank schema tightening (`a0e0881`)

Python POD recovery now requires `basis.history.forward_rank` and
`adjoint_rank` to be positive JSON integers no larger than their corresponding
recovered stream ranks. The focused parser diagnostic rejects numeric strings,
integer-valued floats, and above-stream ranks. Schema and ordinary non-ROM
POD/URANS parser diagnostics pass.

Additional non-streaming rebuilt diagnostics pass: objective algebra/weight,
scalar transport (assembly/diffusion/cross errors `6.9389e-18`, `1.7347e-18`,
`3.4694e-18`), sensitivity correlation/raw density, reduced BDF1 adjoint, and
time-varying closure. The full CPU assembly regression requires a live ADIOS2
stream; its standalone attempt waited at SST open and was interrupted, so that
case is UNVERIFIED. The existing production stream is still active, and no new
MPMD comparison was launched.

## Velocity/scalar basis teardown matrix (`25cca21`)

Expanded `ROM_rugby_ball_operator_cache_revision_diagnostic` lifecycle coverage
to exercise velocity modes before gradients exist, shared and independent
trial/test ownership with and without gradients, repeated scalar materialization
before gradient preparation, scalar-disabled materialization, reference capture,
and idempotent teardown. The rebuilt diagnostic passes after the additions.
CPU ownership is verified; GPU device-pointer lifetime remains unverified.

## URANS recovery hierarchy (`315fcc6`)

ROM URANS recovery now groups the averaging window/method under
`state_recovery.averaging` and POD transport fitting settings under
`state_recovery.turbulent_transport`. Python and Fortran read those groups;
unknown fields and invalid types are rejected by the Python ROM preflight.
Ordinary non-ROM Python and Fortran paths retain flat recovery settings.
The two URANS ROM CASEs and the authoritative examples were updated without
changing sample cadence, averaging algorithm, transport fit values, or ROM
closure policy.

- Python module compilation, six-example schema validation, POD/URANS parser
  parity and non-ROM flat compatibility — PASS.
- Clean-first CPU build of `neko-top`, `ROM_low_Re_mini`, the full diagnostic
  aggregate and closure/objective owner targets — exit 0.
- Current-source URANS closure owner diagnostic on the nested CASE — exit 0;
  policy and projection errors are zero.
- `ROM_low_Re_mini/neko` SHA-256 after this clean build:
  `de2417254c12039bd59b3af367fab31b019e0f5ce3603ad496911fe1d6fce817`.

The existing historical-source MPMD process remains active, now at Neko step
1348 in its log. It is not final-source equivalence evidence; the canonical
CASE end-to-end comparison remains UNVERIFIED. GPU/HIP remains unverified.

## ROM closure campaign CASE generator (working tree)

Updated `examples/ROM_closure/rom_campaign_v4.sh` to consume the canonical POD
CASE and emit nested history/transformation/validation/output settings plus a
closure list. Its former `memory_closure`, top-level transform fields,
`state_recovery.type = "rom"`, and binary marker checks were removed. The
campaign's former `linear` label now generates the supported fixed
eddy-viscosity closure (ratio 1.0). Removed the redundant recovered-rank field
from the template CASE and rewrote its README to describe the actual example.

- `DRY_RUN=1 CASE_IDS='01 04 07' bash rom_campaign_v4.sh smoke` — PASS;
  generated none, fixed eddy-viscosity, and memory cases.
- Full 16-case dry-run campaign — PASS; every generated CASE resolved through
  `resolve_rom_config` with the expected none, eddy-viscosity, or memory list.
  The former `linear` entries (including case 15) are fixed eddy-viscosity
  cases, and post-run checks expect a memory-fit diagnostic only for memory
  closures.
- `rom_case_schema_diagnostic.py` — PASS across six tracked ROM examples.
- `rom_case_parser_diagnostic.py` — PASS, including ordinary non-ROM POD
  compatibility.
- Generated campaign CASEs were discarded after validation.

This example cleanup does not change the active MPMD status: the existing
historical-executable run remains in progress and a final-source production
comparison remains UNVERIFIED. GPU/HIP remains UNVERIFIED.

## ROM parser error paths and non-ROM isolation (working tree)

Corrected obsolete-option diagnostics to point to the canonical nested basis
and transformation paths. ROM-specific obsolete rank/history checks now run
only for ROM-MMA recovery, keeping ordinary POD recovery outside the stricter
ROM contract. The schema diagnostic explicitly rejects representative removed
fields (`basis_transform`, `memory_closure`, and
`history_outer_iterations`).

- Python module compilation — PASS.
- `rom_case_schema_diagnostic.py` — PASS across six tracked ROM examples.
- `rom_case_parser_diagnostic.py` — PASS, including ordinary non-ROM flat POD
  compatibility.
- `git diff --check` — PASS.

The existing historical MPMD job completed its 3,000-step forward stream and
entered the 3,000-step adjoint pass. It remains active; final-source canonical
E:E/F:E comparisons are still UNVERIFIED and no overlapping production run was
started.

## Closure compatibility reference and path-complete diagnostics (working tree)

The authoritative configuration reference now states the implemented
recovery/basis/history/transformation limits for each closure and the current
URANS-POD dependency. Closure scalar/type errors include the exact list index
and nested configuration path, and incompatible closure/basis combinations
identify the offending list entry (for example,
`optimization.solver.rom.closures[0]`).

- Python module compilation — PASS.
- Schema diagnostic — PASS, including invalid closure-path assertions.
- POD/URANS parser diagnostic and non-ROM flat compatibility — PASS.
- `git diff --check` — PASS.

The prepared F:E candidate is an ordinary-POD, no-closure run. The available
frozen F:E fixture used URANS-POD with its URANS closure disabled, a pairing
the canonical interface explicitly rejects; therefore that run cannot serve as
an apples-to-apples frozen reference after the configuration redesign. The
canonical F:E run remains useful as end-to-end execution coverage, with this
method difference recorded.

## Fixed-transformation option cleanup (working tree)

Removed no-op `tau` and `differentiate: false` fields from fixed (`none`)
transformations in three ROM CASEs. The shared schema now accepts only the
transformation type for `none`; adaptive transform parameters retain their
existing defaults and meanings. Both prepared canonical E:E/F:E cases now omit
the entire transformation object when fixed.

- Schema diagnostic rejects irrelevant fixed-transform parameters — PASS.
- Six-example CASE schema and Python POD/URANS parser diagnostics — PASS.
- Non-ROM flat POD compatibility — PASS.
- `git diff --check` — PASS.

## Fixed-transformation Python/Fortran schema parity and clean CPU build

The Fortran ROM parser now checks whether `basis.transformation.tau` or
`basis.transformation.differentiate` was explicitly supplied before inserting
internal defaults. A fixed `type: none` transformation rejects either
irrelevant field, matching the Python resolver. This preserves the adaptive
transformation defaults while avoiding JSON default insertion masking the
user's original CASE fields.

- Clean-first build of `neko-top`, `ROM_low_Re_mini`,
  `ROM_rugby_ball_diagnostics`, and objective/memory/spatial/URANS closure owner
  diagnostics — exit 0.
- Basis ownership/cache revision diagnostic — PASS; repeated materialization
  and shared/independent trial/test storage checks.
- Reduced BDF1 adjoint diagnostic — PASS; relative error `1.0598e-12`.
- Time-varying closure BDF1 diagnostic — PASS; assembly error `2.7756e-17`,
  finite-difference error `6.9215e-11`, state-dot error `1.9003e-11`.
- Memory, spatial and URANS closure owner diagnostics — PASS; memory fit
  residual `3.88345e-16`, spatial retained rank `1/1` with zero residual, and
  URANS full-stress/projection checks at zero error.
- Native objective-definition diagnostic — PASS; three definitions.
- `git diff --check` — PASS.
- Clean-built `examples/ROM_low_Re_mini/neko` SHA-256:
  `5bbc59491c1e9567ac2462b33314e5e714042eb37965f8b2de11e187dc19afe5`.

The previously launched historical-source 2+2 MPMD job remains active and is
not final-source comparison evidence. No canonical production case was started
while it owns the CPU/streaming resources. Final-source E:E comparison remains
queued; GPU/HIP remains unverified.

## Final-source CPU comparison and rectangular F:E objective fix (`fb360e0`)

The final clean build exposed two issues through short canonical CASEs. POD
state-recovery defaulting inserted a fixed-transform `tau` into the shared CASE
JSON and caused the ROM parser to mistake that default for an explicitly
supplied option. Defaults are now read from an isolated ROM sub-object. The
shared quadratic objective-gradient evaluator also rejected legal rectangular
test-by-trial matrices; its shape contract now matches the Petrov-Galerkin
dimensions and has a focused 3-by-2 check.

- Clean-first build of `neko-top`, `ROM_low_Re_mini`,
  `ROM_rugby_ball_diagnostics`, and objective/memory/spatial/URANS closure owner
  diagnostics — exit 0. Final executable SHA-256:
  `32c35b65d2e9415f1a7cd4218fa1b35fe2adf1929eac8fff19da4c445f139dc1`.
- Canonical ROM schema and parser diagnostics — PASS; ordinary non-ROM flat POD
  parsing remains covered. The four-pair formulation diagnostic — PASS when run
  with the configured pySEMTools Python environment.
- Basis ownership/cache lifecycle diagnostic — PASS, including partial scalar
  preparation, repeated materialization, shared and independent spaces, and
  cache invalidation. Objective-definition diagnostic — PASS, including the
  rectangular gradient action. Memory, spatial, and URANS closure owner
  diagnostics — PASS; reported memory fit residual `3.88345e-16`, spatial rank
  `1/1` with zero residual, URANS policy/projection errors zero.
- Final executable 2+2-rank E:E MPMD run in
  `/tmp/neko-top-final-canonical-ee-final-exe-mini/`: 100 time steps, one outer
  and one inner optimizer iteration, using canonical URANS-POD and the URANS
  closure. Exit 0; `validation_passed=T`, `candidate_kept=T`, objective error
  `4.0569823780597734e-3`, objective-gradient error
  `2.1362985821075396e-2`. The direct-POD admissibility warnings match the
  existing frozen-run limitation.
- Against `/tmp/neko-top-g1-rommini-100step-baseline/`, the E:E run's stable
  optimization fields differ by at most `3.6e-15` absolute (`1.1e-15`
  relative); objective/validation outputs differ by at most `3.9e-15` absolute;
  POD singular values and time coefficients differ by at most `1.8e-15` and
  `3.9e-16`; closure diagnostics differ by at most `5.3e-14`; the four rank
  basis files have relative L2 differences at most `1.8e-13`; and all 11
  optimizer-checkpoint datasets differ by at most `2.0e-15`. Timing columns
  were excluded. These are refactoring-equivalence results, not an independent
  scientific validation.
- Final-executable 2+2-rank F:E MPMD run in
  `/tmp/neko-top-final-canonical-fe-e2e-rerun/`: 100 time steps, one outer and
  one inner iteration, ordinary POD and no closure. Exit 0;
  `validation_passed=T`, `candidate_kept=T`, objective error
  `3.9904479316399226e-3`, objective-gradient error `1.8369140215715240e-2`.
  This is execution coverage; the available frozen F:E fixture uses a different
  recovery/closure pairing, so it is not an apples-to-apples baseline compare.

Both MPMD cases were bounded to one optimizer outer iteration. The E:E case
also performs its requested 100-step full-order candidate validation. A short
ordinary-POD E:E memory-closure run completed under
`/tmp/neko-top-final-memory-mini-rank2/` using 100 time steps and one outer and
inner iteration. Its production fit wrote 100 samples, feature rank 4, and
relative residual `9.8974882479646786e-1`; the optimizer exited normally but
did not converge in its single allowed iteration, and full-order validation
was disabled. This confirms streamed fit execution only; fit quality and
scientific behaviour are not validated. An initial eight-mode trial stopped
at the closure's recovery-rank guard after boundary projection reduced the ROM
forward rank to 7; the two-mode trial kept recovered and ROM ranks aligned.
GPU/HIP remains UNVERIFIED; deployment commands and known scientific
limitations remain in `docs/rom/configuration.md`.

## Production streamed spatial-closure path

The final-executable ordinary-POD E:E mini CASE in
`/tmp/neko-top-final-spatial-mini/` completed with exit 0 using 100 time steps,
one optimizer outer/inner iteration, eight recovered forward POD modes, and
two retained forward ROM modes. The production spatial fit emitted 101
reference samples, coefficient rank 2, ROM rank 3, retained SVD rank 2, and
relative residual `9.9645519684042938e-1`. The fit and optimizer path executed;
the high residual and unchecked one-iteration optimizer mean this is not
evidence of useful closure accuracy or scientific validation. No frozen output
baseline uses this active closure.

## Production streamed fitted-eddy-viscosity path

The final-executable ordinary-POD E:E mini CASE in
`/tmp/neko-top-final-eddy-fit-mini/` completed with exit 0 using 100 time
steps and one optimizer outer/inner iteration. Its production calibration
artifact reports fitted ratio `0.0` (the allowed lower bound), relative fit
error `1.805264786515785e-2`, and a `0.0024 s` calibration. The optimizer did
not converge in its single allowed iteration; full-order validation was
disabled. This confirms streamed calibration and optimization-path execution,
not closure quality or scientific correctness. No frozen output baseline uses
this active closure. The run used final executable SHA-256
`32c35b65d2e9415f1a7cd4218fa1b35fe2adf1929eac8fff19da4c445f139dc1` from
source revision `fb360e0`.

## Assembly contraction naming and backend contract (working tree)

The linked Neko sources were inspected before changing the ROM interface:
`vector_math::vector_glsc3` reaches device kernels that include MPI reduction,
while the host ROM fallback sums only local entries. The ROM helper API no
longer calls either routine `_local`; it names them as assembly contributions
and documents that host values are packed then reduced by `rom_reduce_buffer`,
while device values are already global and the packed reducer is a no-op.
This avoids a false locality claim and explains the existing single-reduction
behavior, but the underlying backend communication differs. A genuinely
rank-local device contraction is not currently exposed by the linked Neko
kernel path, so strict backend-uniform locality remains open pending an
appropriate native primitive and CPU/GPU equivalence evidence.

The renamed code compiles in `ROM_rugby_ball_cpu_assembly_regression_diagnostic`.
A standalone run using `examples/ROM_low_Re_mini/ROM_low_Re_mini.case` stalled
in ADIOS2/Neko initialization for more than four minutes without diagnostic
output and was interrupted. The maintained fixture
`/tmp/rom_adaptive_scratch_regression/ROM_cpu_assembly.case` was unavailable;
therefore this change has build evidence only, not a fresh numerical assembly
comparison. No frozen tolerance or output was changed.

## Brinkman functional coefficient ownership

ROM Brinkman objective reduced coefficients (including the enriched rectangular
cross derivative), the constant term, and the scalar objective cache key/hit
indicator now live in `rom_objective_config_t`. `rom_operators_t` owns only the
PDE Brinkman matrices/lifts and no longer contains objective-specific coefficient
or cache fields. The basis/PDE enriched Brinkman lift has its own governing
operator storage. Objective trajectory evaluation no longer takes the governing
operator container as an argument. Inactive Brinkman assembly returns after
releasing its reduced coefficient storage.

CPU build and focused `ROM_rugby_ball_objective_weight_diagnostic` and
`ROM_rugby_ball_operator_cache_revision_diagnostic` runs pass. Raw values remain
`3.678750e-1`, `2.528750e-1`, and `1.528500e-1`; signed weighted total remains
`4.264462e+1`. The lifecycle diagnostic passes the moved objective cache key
rank/revision checks, reduced-data reset, and PDE Brinkman workspace lifecycle.
The polymorphic objective list, duplicate objective support, objective-owned
sensitivity contributions, and final-source end-to-end comparisons remain open.

## Objective-owned adaptive and direct sensitivity contributions

The general sensitivity accumulator now asks the objective owner to add direct
design-density and adaptive basis-cotangent contributions. The BDF1 implicit
cotangent kernel contains only governing residual diffusion and Brinkman terms;
its objective-specific mask loops were removed. The objective owner applies the
same viscous/Brinkman masks to the existing replicated temporal moments. The
existing mapped sensitivity signs and SEM gradient transpose are unchanged.

CPU builds of the sensitivity correlation and nonorthogonal dictionary
diagnostics pass. The correlation diagnostic passes its exact and rectangular
projected-adjoint checks and the no-objectives residual-only density check. The
nonorthogonal manufactured trajectory, objective, exact sensitivity, and
maximum-coordinate BDF1 finite difference pass; maximum relative sensitivity
FD error is `3.0570e-13`, unchanged tolerance. This does not complete the
objective abstraction: moment storage and other driver/output APIs still name
individual scientific objective kinds.

## Closure-owned memory reference preparation (2026-12-14)

Moved the memory closure's streamed-POD projection/fit orchestration into its
owner and dispatched the optional `prepare_reference` lifecycle operation
through the closure list's base interface. Removed the memory fit wrapper
module and unused accessors exposing concrete closure pointers. This does not
alter the memory fit algorithm; other specialized eddy, spatial and URANS
reference operations remain in the list.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_closure_list_polymorphism_diagnostic -j4` — exit 0.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_low_Re_mini.case` — PASS; manufactured override called once by generic list dispatch.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case` — PASS; fit relative residual `3.88345e-16`.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` — PASS; relative FD error `1.0598e-12`.
- `OMP_NUM_THREADS=1 .../ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — PASS; FD relative error `6.9215e-11`, zero-closure max error `0`.

## Streamed-reference closure capability dispatch (2026-12-14)

Added `rom_streamed_reference_closure_t` for closures that receive a
time-varying reference from state recovery, expose readiness/stress policy,
and project the reference against the active basis. The closure list now calls
that interface; it no longer imports or selects `rom_urans_closure_t` for
these operations. URANS remains the only production implementation. Eddy
calibration and spatial fitting still have concrete list dispatch and are
explicitly open.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_closure_list_polymorphism_diagnostic -j4` — PASS.
- `cmake --build build --target ROM_rugby_ball_urans_closure_owner_diagnostic -j4` — PASS.
- From `examples/ROM_low_Re_mini`: closure-list polymorphism diagnostic — PASS; URANS owner diagnostic — PASS, full-stress-policy error `0`, projection errors `0, 0, 0`.
- `OMP_NUM_THREADS=1 build/tests/rom_rugby_ball/ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — PASS; URANS adjoint finite-difference relative error `6.9215022119873648e-11`, state-dot error `1.9003422497858973e-11`, zero-closure max error `0`.

## ROM example CASE presentation

Reindented the nested canonical `optimization.solver.rom` objects in the four
ROM example CASE files that had content aligned at the root level. Removed
trailing commas from the separate-POD and rugby-ball files and obsolete
commented JSON fragments from separate-POD so those examples are strict JSON;
active settings were preserved.

- Python `json.loads` on `ROM_low_Re_mini.case`, `ROM_low_Re_mini_separate_pod.case`, `ROM_rugby_ball.case`, and `ROM_closure.case` — PASS.
- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS; schema checks six examples, memory and URANS closures exercised.
- `python3 tests/rom_rugby_ball/rom_case_parser_diagnostic.py` — PASS; POD/URANS resolution, defaults and non-ROM compatibility.

## Closure-owned eddy-viscosity calibration dispatch

The eddy-viscosity streamed projection/calibration wrapper now implements the
base closure `calibrate_reference` lifecycle hook in its owner module. The
closure list resolves the objective fit-window union once and invokes the hook
polymorphically, removing its concrete eddy-viscosity calibration type switch
and the redundant `rom_eddy_viscosity_fit` wrapper module. The bounded fit
algorithm and time-window policy are unchanged. Spatial POD fitting and
eddy-specific scale diagnostics still have concrete list dispatch.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics -j4` — PASS.
- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_timevarying_closure_bdf1_diagnostic -j4` — PASS.
- From `examples/ROM_low_Re_mini`: closure-list polymorphism diagnostic — PASS; test-only closure receives the generic calibration call and full fallback fit window `[1,4]`.
- From `examples/ROM_low_Re_mini`: memory closure owner diagnostic — PASS; fit residual `3.88345e-16`. Time-varying BDF1/adjoint diagnostic — PASS; finite-difference relative error `6.9215e-11`, state-dot error `1.9003e-11`, zero-closure max error `0`.
- Isolated short 2+2-rank CPU MPMD attempt with a fitted eddy closure — UNVERIFIED for calibration: FOM and adjoint streaming completed, but ROM setup stopped with `ROM reference projection requires streamed POD state recovery`. The mini CASE selects direct POD recovery, while fitted eddy calibration requires streamed POD snapshots. No calibration result was produced; this is a fixture incompatibility, not a pass.

## Closure-free window-averaged URANS recovery

Ran the mini CASE on the clean CPU executable with a temporary 0.05-time
configuration, `state_recovery.type=urans_pod`, an empty ROM closure list,
one MMA iteration, and 2 Python + 2 Neko ranks. The Python peer selected the
window-averaged URANS-POD path, streamed forward and adjoint POD data without
closure fields, and the ROM completed its adjoint and optimizer checkpoint.
The run reported `closures=none` and `ROM outer 0, inner 1: objective=2.1518e+01`.
This verifies the recovery/closure separation and MPMD protocol only; the short
E:E fixture is not a frozen-baseline numerical comparison.

- `source prepare.env; export ADIOS2_DIR; NEKO_RANKS=2 PY_RANKS=2 .../examples/ROM_low_Re_mini/run.sh ROM_urans_no_closure.case` from `/tmp/rom_urans_no_closure_check` — PASS; optimizer emitted `Optimizer converged successfully after 1 iterations` and sent `STOP` to the Python peer.
- Output and temporary CASE are isolated under `/tmp/rom_urans_no_closure_check`.

## Polymorphic objective definition initialization

The viscous, Brinkman and scalar-mixing reduced adapters now each override
initialization from Neko-TOP's `objective_rom_definition_t`. The factory still
selects the adapter, while adapter initialization configures its authoritative
FOM fields; the shared config's `configure_from_definition` type switch has
been removed. The shared `rom_objective_config_t` still owns kind-specific
coefficient/cache state and kind-dependent assembly, so objective
mathematics is not yet locally implemented.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_objective_polymorphism_diagnostic -j4` — PASS.
- From `examples/ROM_low_Re_mini`: objective polymorphism diagnostic — PASS; objective weight diagnostic — PASS with raw values `1.523875`, `0.252875`, `0.15285` and weighted total `6.51575`; objective algebra diagnostic — PASS.
- Scalar objective FOM/ROM value and derivative equivalence diagnostic — PASS; value absolute error `4.857226e-16`, derivative absolute error `1.311363e-09`.
- The separate `ROM_rugby_ball_objective_definition_diagnostic` target remains stale against removed APIs and fails compilation (`objective_config` and per-kind value fields); it is excluded from the current diagnostic aggregate. No tolerances or baselines were modified.

## Production streamed eddy-viscosity calibration

The first attempt used the mini example's default URANS-specific peer with an
ordinary `pod` CASE and aborted during peer validation before the FOM run.
Retrying with the supported `rom_state_recover.py` dispatcher completed a
2+2-rank CPU MPMD run on a temporary 0.05-time mini CASE, `pod` state recovery,
fitted eddy closure, one MMA iteration and one validation trajectory. The new
closure-owned calibration lifecycle ran and the optimizer sent `STOP`.

- `ROM_eddy_calibration.case` under `/tmp/rom_eddy_calibration_check2`, launched with `examples/ROM_low_Re_mini/run.sh CASE scripts/python/rom_state_recover.py` — PASS for protocol/hook execution.
- Logged fit: ratio `15.2014`, relative fit error `0.724902`; ROM objective `22.068`.
- The engineering direct-POD E:E basis emitted its existing nonzero-continuity warning. This run does not establish basis admissibility, fit quality, or frozen-baseline equivalence.

## Transformation capability dispatch (2026-12-14)

Adaptive basis and sensitivity orchestration no longer compares the selected
transformation string with `vector_potential` to decide whether to allocate
factor workspaces, run velocity diagnostics, or prepare the reference. These
requirements are queried from the active transform; reference preparation is
dispatched through the transform owner and receives the native fluid object
for method-specific validation. This is a bounded dispatch cleanup, not proof
that the full transformation ownership review is complete.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_basis_transform_contract_diagnostic -j4` — PASS.
- `OMP_NUM_THREADS=1 build/tests/rom_rugby_ball/ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic JVP/VJP relative error `3.4694e-18`; none/algebraic/vector-potential capability checks pass.
- `OMP_NUM_THREADS=1 build/tests/rom_rugby_ball/ROM_rugby_ball_sensitivity_correlation_diagnostic` — PASS; exact and rectangular sensitivity correlations and residual-only density check pass.
- Adaptive sensitivity smoke — UNVERIFIED: required external trial-basis fixture was not available. Projected and vector-potential candidate/pullback runtime remains unverified.

## Spatial POD closure capability dispatch (2026-12-14)

Introduced `rom_spatial_pod_fit_closure_t` for reference projection, residual
target formation and fit ownership. The spatial closure implements that
contract; the closure list dispatches by capability and the snapshot fitting
kernel accepts the contract rather than `rom_spatial_closure_t`. The fitting
equations and snapshot workflow are unchanged.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_spatial_closure_owner_diagnostic -j4` — PASS.
- From `examples/ROM_low_Re_mini`: `ROM_rugby_ball_spatial_closure_owner_diagnostic ROM_low_Re_mini.case` — PASS; manufactured fit residual `0.0` and `SPATIAL_CLOSURE_OWNER_PASSED`.
- Production streamed spatial-closure fitting remains UNVERIFIED; this diagnostic checks owner mathematics, not list-driven MPMD fitting.

## Component-driven closure export metadata (2026-12-14)

Removed the closure-list eddy-viscosity-specific scale accessors. The generic
reduced-system descriptor now records closure diagnostic headers and values
from the closure list. The legacy `eddy_viscosity_ratio` and
`linear_implicit_definition` JSON keys remain as compatibility aliases, with
the ratio populated from the component diagnostic value. The exported
assembled operator remains numerically unchanged.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_reduced_system_export_diagnostic -j4` — PASS.
- `ROM_rugby_ball_reduced_system_export_diagnostic /tmp/rom_export_owner_check_20261214` — PASS; final state `[1.56812111e-1, -2.29023982e-1]`.
- First invocation omitted an existing output directory and failed to open the matrix export; rerun with the directory created passed. This diagnostic exercises the reduced model exporter, not the higher-level `rom_problem` JSON descriptor path; that end-to-end metadata path remains UNVERIFIED.

## Remove the unused duplicate ROM volume constraint (2026-12-14)

The production ROM already evaluates design-only constraints through
Neko-TOP's `problem%evaluate_constraints` and its mapped constraint list. Removed
the remaining unused `rom_volume_constraint_t`, CASE parser, masked value
evaluation and gradient implementation from `rom_objectives`; no production
ROM-specific volume-constraint implementation remains.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_production_rom_gradient_diagnostic -j4` — PASS.
- From `examples/ROM_low_Re_mini`: objective polymorphism, weighted objective and exact/projected sensitivity-correlation diagnostics — PASS; weighted raw values `1.523875`, `0.252875`, `0.15285`, total `6.51575`.
- Native mapped constraint value/gradient end-to-end and non-ROM runtime comparisons remain UNVERIFIED. `ctest` has no registered tests in this build.

## Final-linked CPU MPMD check (2026-12-14)

Relinked `ROM_low_Re_mini` after the closure export and duplicate-constraint
changes, then ran the preserved 0.05-second closure-free URANS-POD CASE with
2 Python and 2 Neko ranks. The CASE and mesh were isolated under
`/tmp/rom_final_current_e2e2_20261214`; `prepare.env` and the existing run
wrapper were used. This confirms the final linked executable and generic
empty-closure export path, not a frozen-source comparison.

- `cmake --build build --target ROM_low_Re_mini -j4` — PASS.
- `examples/ROM_low_Re_mini/run.sh ROM_urans_no_closure.case` with
  `NEKO_RANKS=2 PY_RANKS=2 OMP_NUM_THREADS=1` — execution evidence: four
  `Normal end.` markers, optimizer convergence after one iteration, objective
  `2.1518e+01`, `closures=none`, and the peer received `STOP`. The captured
  launcher exit status was not available after the session closed.
- Exported `rom_output/outer_000/reduced_system/metadata.json` parses as JSON;
  `closure_diagnostics` is `{}`, and `eddy_viscosity_ratio` plus
  `linear_implicit_definition` remain present as legacy aliases.
- Compared with the preserved earlier run of the identical CASE at
  `/tmp/rom_urans_no_closure_check`: actual validation objective is identical;
  objective diagnostic maximum absolute difference is `3.55e-15`; reduced H,
  Q, fixed-linear and implicit matrices differ by at most `6.43e-13`. This
  supports repeatability across the last architectural packages, not frozen
  baseline equivalence. Fresh long-horizon frozen-source MPMD comparison,
  mapped production constraint execution and GPU/HIP remain open.
- An initial full 15-second attempt was stopped after inspecting its 3000-step
  cost. A shortened copy of the ordinary mini CASE then failed because it did
  not select `state_recovery.type=urans_pod`; neither attempt is counted as a
  pass. The successful run used the preserved correct URANS-POD CASE.

## Clean integrated CPU build and focused checks (2026-12-14)

After the final source edits in this continuation, removed build outputs and
rebuilt `neko-top`, `ROM_low_Re_mini`, and `ROM_rugby_ball_diagnostics`.
The focused checks below were then run from the rebuilt diagnostics directory:

- `cmake --build build --target clean` followed by
  `cmake --build build --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j4`
  — PASS.
- `ROM_rugby_ball_objective_diagnostic` — PASS (quadratic value/derivative
  algebra); `ROM_rugby_ball_objective_weight_diagnostic` — PASS (raw values
  `1.523875`, `0.252875`, `0.15285`, weighted total `6.51575`).
- `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS for test-only
  objective dispatch; `ROM_rugby_ball_operator_cache_revision_diagnostic` —
  PASS for basis/cache revision.
- `ROM_rugby_ball_sensitivity_correlation_diagnostic` — PASS for exact rank
  2 and independently projected rank 3 contributions.
- `ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — PASS; URANS adjoint
  finite-difference relative error `6.9215e-11`, zero-closure max error `0`.

These are focused CPU checks, not a demonstration of all listed objective
windows, adaptive basis cotangents, mapped production constraints or GPU paths.

## Frozen-source CPU MPMD comparison (2026-12-14)

Rebuilt the frozen source at
`ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` in the isolated worktree
`/tmp/rom_refactor_frozen_ca42fea`, using a separate build directory and the
same installed Neko 1.99.9, OpenMPI 5, ADIOS2, HDF5 and JSON-Fortran
dependencies as the candidate build. Both executables then ran in separate
directories with the corresponding CASE file, `box.nmsh`, the existing
`urans_pod_state_recover.py` peer and `NEKO_RANKS=2 PY_RANKS=2
OMP_NUM_THREADS=1`. The frozen CASE was expressed in its supported legacy
syntax; the candidate CASE used the current canonical syntax. The two had the
same 0.05-second horizon, ten-step forward and adjoint windows, direct-POD
projection, enriched forward/adjoint selections, three objective definitions
with the same masks and weights, and one outer/five inner optimizer iterations.
The original CASE uses adjoint snapshot stride 80 for its 15-second horizon.
That stride yields no adjoint samples in a shortened ten-step run, so both
isolated CASE copies used stride 1 to provide the same ten snapshots. No
repository CASE or baseline was changed.

- Frozen build: clean CMake configuration in the detached worktree followed
  by `cmake --build build --target ROM_low_Re_mini -j4` — PASS. All language
  wrappers were set to the same OpenMPI 5 installation.
- Frozen run: the worktree's existing `examples/ROM_low_Re_mini/run.sh` with
  `NEKO_BIN` set to its isolated executable — PASS, exit code 0, four Neko
  `Normal end.` markers, optimizer `STOP` after one outer iteration.
- Candidate run: the current checkout's already clean-built executable and
  existing `examples/ROM_low_Re_mini/run.sh` — PASS, exit code 0, four Neko
  `Normal end.` markers, optimizer `STOP` after one outer iteration.
- FOM reference objective and validated first-candidate objective match
  exactly. The reference ROM objective differs by `1.07e-14`; each of five
  inner objective totals differs by at most `7.11e-15`, and the three raw
  objective values differ by at most `1.39e-17`.
- 73 matching reduced-system CSV files were compared. Maximum absolute
  difference: `4.45e-16`. H, Q, trial mass, fixed constant/linear/implicit,
  explicit/implicit, Brinkman operator and Brinkman lift files match exactly;
  reference trajectory maximum absolute difference is `1.94e-16`.
- The direct-POD basis reports its existing nonzero continuity-residual
  admissibility warning in both runs. These results establish parity for the
  controlled engineering fixture; they do not establish scientific
  admissibility or cover other basis/projection configurations. The initial
  shortened-horizon attempts with stride 80 are excluded from the passing
  comparison.
## Concrete objective cotangent ownership

On the current CPU source, `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` completed successfully. From `examples/ROM_low_Re_mini`, `ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` passed and reported `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`; `ROM_rugby_ball_sensitivity_correlation_diagnostic` passed exact `r x r` and projected `e x r` raw-density checks. Objective algebra, duplicate-weight, and test-only polymorphism diagnostics also passed. The adaptive sensitivity smoke was not rerun: the recorded `trial_basis.bin` fixture and temporary directory are not present in this checkout. This evidence does not establish adaptive cotangent finite-difference correctness.
## Scalar objective reference ownership

After moving the scalar reference value into `rom_scalar_mixing_objective_t`, `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` passed. The mini CASE native objective-definition diagnostic passed (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`). The scalar FOM/ROM diagnostic reported objective absolute error `4.857226e-16`, reduced derivative error `1.311363e-09`, and direct mapped-design derivative error `0`. No tolerances or reference values changed.

## Objective weight and time-window ownership

Objective weight and start/end window state moved to `rom_objective_t`; objective adapters pass those values to trajectory evaluation and sensitivity-moment preparation. `rom_objective_list_t` retains the union of per-instance fitting windows. On this source, `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` passed. Runtime checks passed: objective weight/window (raw values `1.523875`, `0.252875`, `0.15285`, weighted total `6.51575`), test-only objective polymorphism, algebra, exact/projected sensitivity correlation (`r=2`, `e=3`), native objective-definition/constraint diagnostic (3 definitions), scalar objective equivalence (value error `4.857226e-16`, derivative error `1.311363e-09`), exact BDF1 adjoint FD (`1.0598e-12`), and URANS BDF1 FD (`6.9215e-11`). The changes preserve objective formulas and the native continuation synchronization path. Adaptive basis cotangent finite-difference verification and mapped production constraint sensitivity remain open.

## Objective mask and measure ownership

On source commit `ca19e09`, the active CPU build and the objective weight,
algebra, test-only polymorphism, exact/projected sensitivity correlation,
native objective-definition, and scalar ROM/FOM diagnostics passed. Objective
mask names, mask vectors and reduced domain measures now live on each adapter;
the shared coefficient/configuration owner retains reduced coefficients and
objective-specific kernels. A fresh 2+2 CPU MPMD run with an empty closure list
completed with four Neko `Normal end.` markers and optimizer `STOP`. Against
the previously completed equivalent no-closure run, objective component
differences were at most `2.09e-17`, total objective differences at most
`3.56e-15`, constraint and normalized volume values matched exactly, and design
change differed by at most `8.89e-16`; timing fields differed and were excluded.
This verifies the current no-closure URANS-POD plumbing and objective parity on
that fixture, not the remaining architectural acceptance criteria.
After also removing unused JSON/design imports from the shared objective
kernel module, the full `neko-top`, `ROM_rugby_ball_diagnostics`, and
`ROM_low_Re_mini` build passed; objective-weight, test-only polymorphism, and
exact/projected sensitivity-correlation diagnostics passed again.

## Objective coefficient ownership and governing-operator separation

Reduced coefficients now live in a lazily prepared
`rom_quadratic_objective_data_t` on each objective adapter. The bundle stores
the constant, linear, square quadratic, and optional rectangular
test-by-trial terms. The shared `rom_objective_kernels_t` has no per-kind
coefficient fields or presence flags, and `assemble_reduced` no longer accepts
`rom_operators_t`. The nonorthogonal-dictionary regression now exercises the
actual viscous and Brinkman adapters for adaptive basis cotangents.

`cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_nonorthogonal_dictionary_diagnostic ROM_low_Re_mini -j4` passed. Weighted duplicate-instance values, test-only objective polymorphism, exact/projected rectangular sensitivity correlation, objective cache revision, scalar objective FOM/ROM value/derivative checks, and nonorthogonal trajectory/objective/sensitivity/FD checks passed. The nonorthogonal errors were `1.11e-16`, `1.73e-18`, `1.08e-19`, and `3.06e-13`, respectively. Case-backed objective-definition diagnostics still report 3 native definitions, and the scalar objective errors remain `4.857226e-16` (value) and `1.311363e-09` (derivative).

A fresh 2+2 CPU MPMD run after this change completed with four Neko
`Normal end.` markers and optimizer `STOP`. Compared with the equivalent
previous no-closure URANS-POD run, objective totals differ by at most
`3.56e-15`, individual objective values by at most `2.09e-17`, constraint and
normalized volume values match exactly, and design change differs by at most
`8.89e-16`; timing fields differ. This is parity on that fixture, not final
architectural acceptance.


## Stateless objective kernels

Removed the state-free `rom_objective_kernels_t` wrapper. Per-instance
quadratic coefficient set/get operations now belong to
`rom_quadratic_objective_data_t`; stateless assembly, trajectory, and temporal
moment formulas are module procedures called by the polymorphic objective
adapters. This is a narrow ownership cleanup: the spatial formulas remain
shared module procedures and this does not by itself satisfy local
implementation of all scientific objective behavior.

`cmake --build build --target neko-top ROM_rugby_ball_diagnostics
ROM_rugby_ball_nonorthogonal_dictionary_diagnostic ROM_low_Re_mini -j4`
passed. Objective-weight, test-only objective-polymorphism, exact/projected
sensitivity-correlation, operator-cache-revision, and nonorthogonal-dictionary
diagnostics passed. Nonorthogonal trajectory, objective, exact sensitivity,
and coordinate finite-difference errors were `1.1102e-16`, `1.7347e-18`,
`1.0842e-19`, and `3.0570e-13`, respectively.


## Objective list interface cleanup

Removed an unused `window_start(kind)` query that scanned objective kinds and
returned a combined window. Active numerical paths already consume the window
from each individual objective; only the per-instance accessor remains.
`cmake --build build --target neko-top ROM_rugby_ball_diagnostics
ROM_low_Re_mini -j4` passed after this removal.


## Closure capability-owned history default

Removed the `rom_config` scan that recognized `urans`, `memory`, and `spatial`
by concrete type name to select `basis.history.depth`. Active closures now
report a required default through the capability aggregate; the ROM problem
applies it only when the user has not supplied an explicit depth. The prior
default remains 1 when those active closure capabilities require it and 3
when none does.

`cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini
-j4` passed. Memory closure owner, URANS closure owner, spatial closure owner, test-only closure-list polymorphism, canonical Python CASE schema, and native objective-definition/design-only constraint reuse diagnostics passed on CPU. Objective-weighting, objective polymorphism, rectangular sensitivity correlation, exact BDF1 adjoint (`1.0598e-12`), time-varying closure FD (`6.9215e-11`), and algebraic transform pairing (`3.4694e-18`) also passed. The native objective diagnostic
confirmed three FOM objective definitions and unchanged constraint values and
mapped raw gradients across ROM initialization.


## Separate-module basis transform extensibility

Extended the transform contract diagnostic with a manufactured transform type
in its own test module. It is allocated through the abstract
`rom_basis_transform_t` interface and dispatches its own forward map and
transpose, without modifying production concrete transformations. The
separate-module JVP/VJP relative error is `6.9389e-18`; the existing
algebraic-transform pairing remains `3.4694e-18`. The contract diagnostic
build and run pass on CPU. This verifies local implementation against the
base mathematical actions; registration of a production transform remains a
factory edit, as intended. Projected and vector-potential full candidate
runtime remains unverified.


## Objective-specific sensitivity workspace ownership

Moved basis pullback moments out of the abstract objective base and into the
viscous and Brinkman adapters. Brinkman-only direct design-density moments
now live on its adapter and are recorded through a polymorphic hook; scalar
objectives no longer carry an unused velocity cotangent workspace. Each
concrete adapter frees its own workspaces while the base owns common value,
mask, and quadratic-data lifecycle.

The full CPU targets `neko-top`, `ROM_rugby_ball_diagnostics`, and
`ROM_low_Re_mini` built. Objective algebra, duplicate weighted objective,
test-only polymorphism, exact/projected rectangular sensitivity correlation,
operator cache revision, nonorthogonal dictionary trajectory/objective/FD,
and reduced BDF1 adjoint diagnostics passed. Nonorthogonal errors were
`1.1102e-16` (trajectory), `1.7347e-18` (objective), `1.0842e-19` (exact
sensitivity), and `3.0570e-13` (coordinate FD); BDF1 adjoint FD error was
`1.0598e-12`. The CASE-backed scalar FOM/ROM diagnostic also passed with value
error `4.857226e-16` and reduced derivative error `1.311363e-09`. Shared
objective-specific spatial assembly/evaluation procedures remain and overall
objective extensibility remains open.

The CASE-backed objective-definition diagnostic now also prepares basis
cotangent moments and verifies that viscous and Brinkman instances own their
two temporal moment arrays while the scalar instance allocates none. That
diagnostic passes with all three native objective definitions and preserves
the unchanged Neko-TOP constraint values and mapped gradients.


## Basis dictionary staging release

Added an explicit basis-owner operation that frees host trial and independent
test-dictionary matrices after ROM forward evaluation, objective evaluation,
 and backward sensitivity work have completed. Active GLL vector/gradient
representations and basis provenance remain owned for inner candidates. A
 focused operator-cache/basis lifecycle diagnostic verified that staging is
 present before release, absent after release, and that active velocity vectors
 retain their values. The `neko-top`, `ROM_rugby_ball_diagnostics`,
 `ROM_low_Re_mini`, and nonorthogonal-dictionary targets built; the basis/cache
 lifecycle diagnostic and nonorthogonal trajectory/objective/sensitivity
 diagnostics passed. A short 2+2 CPU MPMD run with a 0.05-second horizon
 completed ROM validation and optimizer shutdown after the release; it emitted
 six Neko `Normal end` markers and no error. Its candidate failed full-order
 validation and was retained by the existing policy, so this run verifies
 lifecycle integration but is not a candidate-validation or baseline-equivalence
 result. The host/device matrix lifecycle was checked against linked Neko's
 `matrix_t%free` implementation, which unmaps device storage and releases host
 storage; this change releases host dictionary matrices only.


## Objective list constructed from initialized Neko-TOP definitions

Removed the ROM objective list's separate read of `optimization.objectives`.
It now reads the initialized `problem_t` definitions directly. Neko-TOP adds
an internal augmented-Lagrangian functional after the configured CASE
objectives, so `objective_rom_definition_t` now explicitly marks auxiliary
functionals; the ROM list skips that auxiliary term and still rejects any
unsupported CASE objective. This preserves the three initialized physical
objectives and the existing design-only constraint path.

`cmake --build build --target neko-top ROM_rugby_ball_diagnostics
ROM_low_Re_mini -j4` passed. The CASE-backed objective definition diagnostic
reported `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`; objective-weight,
test-only polymorphism, basis/cache lifecycle, and canonical CASE schema
diagnostics passed. An initial run before the auxiliary marker was added
failed because it attempted to adapt Neko-TOP's internally appended
augmented-Lagrangian term; the explicit descriptor contract fixed that case.


## Component-driven closure diagnostics in problem exports

Removed the ROM problem's scan for `eddy_viscosity.effective_scale` and the
legacy `eddy_viscosity_ratio`/eddy-specific implicit formula fields from its
export view. The implicit reduced operator description now refers to closure
corrections generically; closure values and headers continue to be emitted
through the closure list. `cmake --build build --target neko-top
ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` passed, and the focused reduced
system exporter diagnostic passed with final state
`[1.56812111e-1, -2.29023982e-1]`. Memory-specific metadata is still emitted
by the general exporter and remains an open component-ownership item.

## Clean final-source verification after lifecycle and export changes

The fresh 2 Neko + 2 Python rank mini-case MPMD run after dictionary-staging release, native objective-list construction, and generic export cleanup exited with status 0. Both outer steps reached candidate validation; both candidates failed the configured full-order validation and were retained by the existing policy. The optimizer reported nonconvergence at its deliberately limited two-iteration setting. Six Neko `Normal end` markers and the controller STOP were present. This confirms workflow/lifecycle execution only; it is not candidate-validation success or frozen-baseline evidence.

A clean rebuild (`cmake --build build --target clean`, followed by `cmake --build build --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics ROM_rugby_ball_reduced_system_export_diagnostic -j4`) passed. Focused diagnostics run against the rebuilt binaries passed: objective algebra, weighted/duplicate objective values, test-only objective polymorphism, basis/cache revision and staging release, transformation JVP/VJP (algebraic relative error `3.4694e-18`, separate-module implementation `6.9389e-18`), reduced BDF1 adjoint FD (`1.0598e-12`), time-varying closure FD (`6.9215e-11`), rectangular sensitivity correlation/density, native FOM objective-list and design-only constraint definition diagnostic (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`), and reduced-system export. Python canonical schema and parser diagnostics passed. Adaptive cotangent end-to-end, mapped constraint end-to-end, final-source frozen comparison, successful candidate validation, and GPU/HIP/OpenCL execution remain unverified.

The same final-source MPMD output emitted eight ROM JSON metadata files under `rom_output`; Python's standard JSON parser loaded all eight successfully. This confirms valid metadata syntax for the exercised closure-free configuration. It does not resolve the memory-specific metadata/export branches or verify metadata for memory, fitted eddy-viscosity, spatial, or URANS closures.

## Closure capability cardinality guard

The closure list's BDF1 capability queries now skip inactive instances. Before configuration validation succeeds, the list counts active instances of its singleton auxiliary-state, time-varying, and objective-contribution interfaces and reports a specific compatibility error if more than one claims the same interface. This closes the prior silent-first-instance behavior; it does not add composition for auxiliary or time-varying state updates. Ordinary fixed linear residual contributions continue to accumulate through the list.

The test-only closure list diagnostic now checks a single objective-capable instance and verifies that attaching a second instance makes the cardinality query false. `cmake --build build --target neko-top ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_rugby_ball_memory_closure_owner_diagnostic ROM_rugby_ball_urans_closure_owner_diagnostic -j4` passed. The closure-list polymorphism diagnostic, memory closure owner diagnostic (fit relative residual `3.88345e-16`), and URANS closure owner diagnostic passed; the latter also reports zero projection pairing errors. A subsequent `ROM_rugby_ball_diagnostics ROM_low_Re_mini` build passed after clarifying the compatibility error. Multiple auxiliary/time-varying mathematical composition remains an explicit architectural limitation.

The closure-list diagnostic was extended once more to attach an inactive objective-capable manufactured instance; `capability_cardinality_valid()` remains true and `objective_contribution()` returns no instance for it. Rebuilding and running `ROM_rugby_ball_closure_list_polymorphism_diagnostic` passed on the updated final source.

## Clean-built final-source closure-free URANS-POD MPMD smoke

After the closure-capability cardinality guard, the clean-built current executable ran the existing canonical mini URANS-POD case as 2 Neko + 2 Python ranks with a temporary 0.05-second horizon, adjoint stream stride 1, empty closure list, and one MMA iteration. Exit status was 0, with four Neko `Normal end.` markers, controller STOP, and `Optimizer converged successfully after 1 iterations`. The output reported `ROM outer 0, inner 1: objective=2.1518e+01`, and all four emitted ROM JSON metadata files parsed successfully. `rom_validation.csv` records `validation_checked=F`, so this smoke did not run candidate FOM validation. The direct-POD continuity/admissibility warning appeared for forward and adjoint bases; this remains a pressure-free engineering approximation and is not claimed scientifically admissible or baseline-equivalent.

The first two launch attempts did not start the simulation: the standard environment check selected `/usr/bin/python3`, then Conda activation read an inaccessible `/home/mech/.condarc` and left the Python path invalid. The successful launch set the already documented pySEMTools interpreter, OpenMPI, ADIOS2 bindings, HDF5 and JSON-Fortran paths explicitly; it changed no user configuration.

## ROM functional log facade

The production optimizer now obtains ordered objective headers and values
through `rom_problem_t%get_objective_log`; it no longer reads the objective
list directly for history initialization or per-evaluation logging. The full
CPU build of `neko-top`, `ROM_rugby_ball_diagnostics`, and `ROM_low_Re_mini`
passed. The objective polymorphism diagnostic passed, and the weighted
duplicate-instance diagnostic retained values `1.523875`, `0.252875`,
`0.15285` and weighted total `6.51575`. This removes one optimizer reach-through
but does not complete the optimizer simplification or public-interface review.
The latest executable also completed a 2+2-rank, 0.05-second closure-free
URANS-POD MPMD run with one ROM update and clean optimizer STOP. Its
`optimization_data.csv` had 19 aligned columns across all four rows and all
four output JSON files parsed. Full-order candidate validation was disabled;
this checks logger integration only.

## Active auxiliary closure problem-level export follow-up

On the current build, `ROM_rugby_ball_reduced_system_export_diagnostic` passed
and emitted parseable `metadata.json` and `auxiliary_state.json`; the
closure-list polymorphism diagnostic passed with the mini CASE. This confirms
the reduced-system owner path only. Three isolated 2+2-rank streamed-POD
problem-level attempts did not reach active-memory export: the first two
selected E:E dictionaries (ROM ranks 15 and 29) that differed from streamed
POD ranks 8 and 15, respectively, and were rejected by the memory closure's
equal-rank compatibility check; the shortened F:F attempt stopped earlier
with `ROM basis rows do not match local velocity fields`. No CASE, baseline,
or source was modified. Problem-level active auxiliary export remains
UNVERIFIED; the next useful fixture needs a recovery layout compatible with
the memory closure's F:F rank and local field-row contract.

## Shared optimizer candidate evaluation

`rom_optimizer_step` now calls one `rom_optimizer_evaluate_rom_state`
operation for both the outer ROM reference and every updated design. It owns
the unchanged forward, objective-log, adjoint, native-constraint, and mapped
sensitivity sequence, reducing duplicate evaluation code in the step routine.
The CPU app and diagnostics targets rebuilt. A fresh 2+2-rank, 0.05-second
closure-free URANS-POD run completed reference FOM, POD recovery, ROM
reference, one MMA update, final ROM evaluation, and optimizer STOP. It
emitted four `Normal end` markers; `optimization_data.csv` had 19 aligned
columns across four rows and all four JSON files parsed. Full-order candidate
validation was disabled for this workflow smoke.
An exploratory CSV comparison against the earlier independent short logger
run differed by at most `2.09e-8` in non-timing objective values; this
cross-run observation is not used as a tolerance or equivalence claim.

## ROM optimizer candidate-evaluation extraction (2026-12-15)

`rom_optimizer_step` now delegates the full-order candidate validation cycle to
`rom_optimizer_evaluate_full_order_candidate`: FOM forward solve, objective and
constraint collection, FOM adjoint/sensitivity, design projection, output, and
optional audit captures. The optimizer still owns the MMA/acceptance policy;
this extraction does not alter it.

- `cmake --build build --target neko-top ROM_low_Re_mini -j4` — PASS (CPU).
- A one-inner-iteration, 0.05-second canonical mini CASE ran through the
  existing 2 Python + 2 Neko CPU MPMD launcher with the rebuilt executable —
  PASS, four Neko `Normal end.` markers and control `STOP`; isolated output is
  `/tmp/rom_full_order_helper_mpmd_one/`.
- The full-order validation row reports objective error `2.1587816e-2`,
  objective-gradient error `1.4070887e-1`, zero constraint error, and
  `validation_passed=F`, `candidate_kept=T`. The retained candidate is the
  specified behavior when the optional validation policy fails; this run
  verifies that the extraction retains the existing policy, not scientific
  validation of this short E:E fixture.
- An earlier same-source short MPMD run with five inner iterations completed
  before the final optional audit-argument call cleanup. Its objective values
  differ from the preserved current-source run at the 1e-6 to 1e-5 scale due
  streamed POD sensitivity; this is not used as a frozen-reference claim. The
  established frozen-source comparison above remains the controlled numerical
  comparison. No tolerance or reference was changed.

## Final-source CPU frozen comparison after optimizer extraction (2026-12-15)

The rebuilt executable at `6ed4686` was run with the canonical 0.05-second
mini CASE using 2 Python + 2 Neko ranks. The frozen executable at
`ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e` has five inner iterations while
this focused candidate run has one; the shared reference and first MMA update
records were compared. The full CASE and environment are preserved under
`/tmp/rom_full_order_helper_mpmd_one/`; the frozen outputs are under
`/tmp/rom_frozen_compare_final_20261214/`.

- Both runs have identical full-order reference objective and individual
  objective values. The ROM reference total differs by `1.86e-11`; the first
  candidate total differs by `5.33e-12`. Maximum raw objective component
  differences are `3.91e-14` for the ROM reference and `6.80e-14` for the first
  candidate. The constraint value matches exactly. Timing fields were excluded.
- The current run completed with four Neko `Normal end.` markers. Its final
  one-iteration candidate fails the configured short-case validation policy
  but is retained as required; that independent acceptance observation is
  recorded in the optimizer extraction section above.

This supports source-frozen parity for the common reference and first update
on this short engineering fixture. It does not cover later MMA iterations or
broader scientific admissibility.

The comparison was repeated on the post-optimizer-formulation and CASE-
formatting source (`1d92d42`; executable SHA-256
`daf648cb3fb438ea68baea50a52471037c5e1e54bc90a6e5027eea8507975411`) using
the same 2 Python + 2 Neko ranks and one-inner-iteration case. The completed
run is `/tmp/rom_current_frozen_compare_20261215/`; the comparison reference
is `/tmp/rom_frozen_compare_final_20261214/`. The full-order reference
objective and components match exactly. ROM reference total differs by
`1.07e-14`; first-candidate total differs by `3.55e-15` (under CSV's rounded
printed precision for the latter). Objective component values match to the
same printed precision. Timing columns differ and are excluded. The candidate
again fails the configured short-case validation and is retained; this is
parity evidence, not a validation success. The executable completed with four
Neko `Normal end.` markers and control `STOP`.

## Objective continuation identity guard (2026-12-15)

Weight refresh now verifies that each reduced adapter still corresponds to
the same authoritative FOM definition by kind, source name, mask, and time
window before applying a continuation-updated weight. This closes the prior
case where a same-kind objective reorder could silently exchange weights
between instances. The definition remains FOM-owned; the ROM does not parse a
second copy of these settings.

- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_objective_weight_diagnostic -j2` — PASS.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` — PASS; independent repeated viscous objectives retain distinct masks, windows, reduced coefficients, values, and weights.
- `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case` from `examples/ROM_low_Re_mini` — PASS; native definitions and mapped constraint pairing unchanged.
- The repeated-objective diagnostic now directly checks that swapping two same-kind definitions with distinct masks and windows fails the adapter identity match; PASS.

A synthetic reordered-FOM-list runtime fixture is not present, so the specific
new mismatch error branch is compile-verified but not directly exercised.

## Polymorphic design sensitivity metric (2026-12-15)

Moved mapped-sensitivity retrieval, optimization-metric projection, and
directional-derivative conversion behind `design_t` type-bound operations.
The base design supplies identity behavior; Brinkman overrides the same
operations with its existing filtered sensitivity and SEM mass conventions.
ROM sensitivity projection and native constraint-Jacobian preparation now
call these design operations without selecting a concrete design type. The
ROM optimizer still selects Brinkman when retrieving its specialized full-
order objective sensitivity, because the generic `problem_t` logging API and
the Brinkman design's stored adjoint sensitivity remain distinct contracts.

- `cmake --build build --target neko-top mma ROM_low_Re_mini ROM_rugby_ball_objective_definition_diagnostic ROM_rugby_ball_sensitivity_correlation_diagnostic ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic -j3` — PASS (CPU).
- The non-ROM `examples/mma` executable target also rebuilt successfully.
- `ROM_rugby_ball_sensitivity_correlation_diagnostic` — PASS; exact `r x r` and projected `e x r` Brinkman density checks pass.
- `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` — PASS; relative FD error `1.0598e-12`.
- The native objective/constraint definition diagnostic — PASS; mapped constraint pairing remains `7.53e-8` absolute error.
- Current-source 2 Python + 2 Neko MPMD with candidate validation disabled — PASS; four `Normal end.` markers, control `STOP`. Common reference and first-candidate objective records match the frozen output to at most `1.07e-14` after excluding timing columns. Artifacts: `/tmp/rom_polymorphic_design_mpmd_20261215/`.

No non-ROM optimizer run was made. Existing identity design methods do not
change their mapping or sensitivity data; a full end-to-end non-ROM run is
still part of the final integration evidence.

A same-source validation-enabled MPMD was attempted first. It completed the
ROM reference and candidate update, then MPI-aborted (error code 2) during the
second time step of full-order candidate validation, without a preceding
diagnostic in the captured log. This is recorded as a failed run and remains
unresolved; the validation-disabled rerun does not cover that FOM path.

## Closure-free URANS-POD recovery (2026-12-15)

Ran the same 0.05-second mini case with `rom.closures=[]` and only disabled
full-order candidate validation. Python selected URANS-POD from the recovery
configuration, exchanged the reference forward/adjoint trajectory, and
completed basis handoff; Neko reported `closures=none`, assembled the reduced
model, advanced the ROM/MMA candidate, and stopped normally. The active-
closure comparison is the same one-inner case in
`/tmp/rom_polymorphic_design_mpmd_20261215/` (its later full-order validation
attempt failed as recorded above).

- 2 Python + 2 Neko ranks; four `Normal end.` markers and control `STOP` — PASS.
- Forward and adjoint basis files compare bit-for-bit between closure-free and
  active-closure runs: both forward ranks (shape `663552 x 1`) and both
  adjoint ranks (shape `663552 x 8`) have maximum absolute difference `0`.
- The closure-free run's optimizer record reports the expected one-step
  nonconvergence; no closure calibration or transport contribution is claimed.
- Artifacts: `/tmp/rom_closure_free_urans_mpmd_20261215/`.

This verifies the supported recovery distinction on this CPU fixture: the
window-averaged URANS-POD trajectory and resulting basis do not require a
reduced turbulent-transport closure. It does not establish accuracy of the
closure-free ROM trajectory.

## Native design-only constraint sensitivity mapping (2026-12-15)

The ROM candidate workflow previously evaluated native Neko-TOP constraint
objects but passed their Brinkman Jacobian directly to MMA without the final
`brinkman_design_t%project_sensitivity` operation used by `mma_optimizer` and
by the FOM candidate sensitivity path. `rom_optimizer_evaluate_rom_state` now
applies that same projection after `problem%evaluate_constraints`; the native
constraint list still owns value evaluation and design-map derivatives.

- `cmake --build build --target neko-top ROM_low_Re_mini -j4` — PASS (CPU).
- A one-inner-iteration, 0.05-second mini CASE with the existing native volume
  constraint (`mask_name=optimization_domain`, `limit=0.01`, `is_max=false`)
  completed through 2 Python + 2 Neko ranks with four `Normal end.` markers and
  control `STOP`; isolated output is
  `/tmp/rom_native_constraint_projected_mpmd/`.
- The initial constraint residual is `-4.9322267e-2`; predicted and FOM
  candidate residuals match exactly (`-4.5344459e-2`). The normalized
  constraint-gradient discrepancy is exactly `0`, confirming the same mapped
  Jacobian is used in the ROM and FOM candidate paths.
- This short CASE's objective and objective-gradient errors are `2.18e-2` and
  `1.42e-1`, so the overall ROM validation fails. The candidate is retained
  under the configured policy. This is evidence for constraint reuse/mapping,
  not a scientific validation pass. Two earlier temporary runs used infeasible
  minimum-volume limits and stopped at the expected native feasibility check;
  they were not treated as passing runs.

## Optimizer output suppression (2026-12-15)

Full-order validation and gradient-diagnostic calculations remain active when
`optimization.solver.enable_output=false`, but their CSV writers are now gated
by that same output setting. This avoids diagnostic file IO without changing
validation, acceptance, or sensitivity calculations.

- `cmake --build build --target neko-top ROM_low_Re_mini -j4` — PASS (CPU).
- A final-source, output-disabled, 2+2 CPU MPMD run of the 0.05-second,
one-inner mini CASE completed with four Neko `Normal end.` markers and
control `STOP`; log: `/tmp/rom_output_disabled_final_mpmd/`.
  `rom_validation.csv`, `rom_gradient_diagnostics.csv`, and
  `optimization_data.csv` were not created.
- Paired output-on/off full-precision validation and gradient records from
  before the write-only guard change differed by at most `4.58e-13` in
  validation objective error and `3.44e-12` in objective-gradient error; ROM
  candidate objective differed by `9.95e-12`. The final-source guard only
  skips these writes; its disabled run reports the same 4-significant-digit
  candidate objective `2.1517e+01` and design change `7.2000e-02`.

## Optimizer candidate assessment extraction (2026-12-15)

The final ROM/FOM comparison metrics and existing validation status policy are
now handled by `rom_optimizer_assess_candidate`, called from the MMA step.
It retains the existing relative-error definitions and policy of reporting a
failed validation while keeping the candidate. A zero-constraint vector is
handled explicitly as a zero constraint discrepancy.

- `cmake --build build --target neko-top ROM_low_Re_mini -j4` — PASS (CPU).
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_validation_diagnostic`
  — PASS.
- The saved 0.05-second, one-inner mini CASE was run with 2 Python + 2 Neko
  CPU ranks against the rebuilt executable from
  `/tmp/rom_optimizer_assess_candidate_mpmd2/`. It completed four Neko
  `Normal end.` markers and control `STOP`, and exercised the extracted
  assessment after the ROM update and FOM candidate solve. Its configured ROM
  validation failed and the candidate was retained, matching policy; this is
  not a scientific validation pass. A first disposable attempt modified the
  15-second CASE without updating its adjoint stream and was rejected by the
  peer for receiving no E:E adjoint snapshots; it is excluded from pass
  evidence.

## Native spatial contraction contract audit (2026-12-15)

Source inspection of the linked Neko implementation confirms the remaining
device contract gap. Host `glsc2`/`glsc3` call `MPI_Allreduce`, while the ROM
CPU assembly helper uses explicit rank-local extended-precision loops and
reduces its packed buffers later. Neko's device `device_glsc3` and
`device_glsc3_many` wrappers perform a communicator reduction when device MPI
is unavailable; the corresponding `device_vlsc3` operation is rank-local.
There is no `device_vlsc2` pair counterpart. The ROM's reusable mode-pointer
table currently feeds `device_glsc3_many`, so a uniform rank-local conversion
must account for both the missing local pair operation and this batched path.
This remains open pending an implementation that preserves the numerical
reduction contract and the reusable table's intended role; no GPU execution is
claimed.

## ROM objective state facade (2026-12-15)

`rom_problem_t` no longer exposes its mutable aggregate `objective_values`
workspace. The diagnostic that read it now uses `get_evaluation_result`, the
same per-instance result facade used by the optimiser. The test explicitly
sums the two independent viscous instances when checking their aggregate,
preserving the distinction between per-instance logging and total values.

- `cmake --build build --target neko-top ROM_rugby_ball_objective_weight_diagnostic -j4`
  — PASS (CPU).
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic`
  — PASS; raw aggregate values `1.523875`, `0.252875`, `0.15285`, weighted
  total `6.51575`.

## ROM time-grid ownership

`rom_problem_t` now keeps `time_start`, `time_end`, `dt`, and `n_steps`
private. Supplied-basis diagnostics bind the four related values through
`set_time_grid`, which validates finite increasing bounds and positive `dt`;
`get_time_grid` returns the complete resolved interval as one snapshot. The
diagnostic audit copies that grouped snapshot into its own export record. This
removes direct external reads/writes of the problem's time-grid storage without
changing the production CASE initialization path.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics
  ROM_low_Re_mini -j4` — PASS (CPU).
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic`
  — PASS; its setter/getter check returned `[0, 1]`, `dt=0.5`, and `2` steps,
  with raw objective values `1.523875`, `0.252875`, `0.15285` and weighted
  total `6.51575`.
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_validation_diagnostic`
  — PASS.
- `rg` across `sources` and `tests/rom_rugby_ball` found no remaining direct
  `rom_problem` time-grid member access. Adaptive and vector-potential
  diagnostics were updated and compile in the diagnostic build; their runtime
  paths were not rerun in this package.

## Adaptive algebraic sensitivity mismatch reproduction (2026-12-15)

Ran the actual production gradient diagnostic on the current source with its
manufactured basis, first for all objectives and then for viscous dissipation
alone. Both runs fail the existing mapped-chi directional derivative gate; no
source formula or tolerance was changed. The all-objective result has its best
mapped-chi absolute error `8.62e-9` at `epsilon=1e-3` (gate approximately
`1.57e-11`). The viscous-only run reports FD `-2.106448e-6` and mapped-chi
pairing `-1.731491e-6` at `epsilon=1e-5`. The manufactured two-mode basis also
fails its pressure/admissibility projection diagnostic and triggers the
explicit `exact_algebraic` experimental warning, so neither result is
scientific acceptance evidence. The runs establish the numerical mismatch is
present in the experimental production path and that the viscous-only result
does not pass; they do not establish a correctable objective formula defect.
The earlier attempt passing `trial_basis.bin` as the diagnostic's FOM mode
file failed on the unsupported `.bin` format and is excluded. No valid
admissible FOM `.fld` basis was present in the temporary fixtures, so isolating
the exact cotangent source on an accepted basis remains open.

## Independent viscous and Brinkman objective mode-cotangent finite differences

Extended the existing nonorthogonal dictionary diagnostic with independent
directional checks of the active viscous and Brinkman objective adapters. The
test perturbs the corresponding physical mode gradients or values directly,
evaluates the normalized masked quadratic objective at both perturbations,
and pairs the finite difference against the adapter's basis cotangent using
the spatial weights. The local two-point fixture is explicitly sized and
avoids invoking the full ROM residual or experimental algebraic transform.

- `cmake --build build --target ROM_rugby_ball_nonorthogonal_dictionary_diagnostic -j4`
  — PASS (CPU).
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_nonorthogonal_dictionary_diagnostic`
  — PASS. Viscous cotangent/FD: `8.4240000000000013` /
  `8.4240000006730043`; Brinkman cotangent/FD: `1.0502800000000001` /
  `1.0502800001921386`. Existing nonorthogonal trajectory, objective,
  exact-sensitivity, and BDF1 coordinate-FD errors remain `1.1102e-16`,
  `1.7347e-18`, `1.0842e-19`, and `3.0570e-13`.
- This validates each objective's isolated basis cotangent. It does not repair
  or pass the failed integrated adaptive design derivative documented above.

## Optimizer output control interface (2026-12-15)

Made the optimizer's output toggle private and exposed `set_output_enabled` as
the operational switch used by diagnostics. The control affects write paths;
the candidate evaluation and sensitivity calls remain unconditional. Updated
the URANS reference and production-step diagnostics to use the setter.

- `cmake --build build --target ROM_rugby_ball_URANS_FF_reference_diagnostic
  ROM_rugby_ball_production_rom_step_diagnostic -j2` — PASS (CPU).
- Runtime equivalence was not rerun here. The URANS MPMD fixture remains
  unavailable as noted in the closure validation record; the production-step
  target compiled but its full MPMD run was not part of this bounded change.

## Objective-list log contract (2026-12-15)

Moved FOM/ROM objective-log header ordering validation into
`rom_objective_list_t`. The optimizer now delegates this functional contract
and continues to consume ordered headers and values through the generic list
interface; objective names and kinds remain absent from its logging logic.

- `cmake --build build --target ROM_rugby_ball_production_rom_step_diagnostic
  ROM_rugby_ball_objective_definition_diagnostic -j2` — PASS (CPU).
- From `examples/ROM_low_Re_mini`,
  `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case`
  — PASS; three initialized FOM objective definitions matched the ROM list,
  and mapped constraint pairing error was `7.53226246e-8`.

## Private formulation and sensitivity-source selections

Moved the resolved `formulation` and `sensitivity_source` fields behind
`rom_problem_get_optimizer_policy`. The diagnostic audit and two policy
diagnostics now consume the grouped snapshot instead of reading those problem
components directly. This narrows the public state surface without changing
configuration resolution or sensitivity selection.

- `cmake --build build --target ROM_rugby_ball_diagnostics ROM_low_Re_mini -j2`
  — PASS (CPU).
- `OMP_NUM_THREADS=1 ./build/tests/rom_rugby_ball/ROM_rugby_ball_validation_diagnostic`
  — PASS.
- From `examples/ROM_low_Re_mini`,
  `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case`
  — PASS; three initialized FOM objective definitions and native constraint
  pairing check passed. The adaptive and vector-potential diagnostics compiled
  in the aggregate target; their required basis fixtures are not present for
  runtime checks.

## Formulation-derived state cleanup (2026-12-15)

Removed stored `forward_galerkin`, `separate_pod`, `forward_enriched_adjoint`,
`enriched_galerkin`, and `uses_dual_basis` flags from the ROM problem and
reduced-system export view. Branches and exported metadata now derive these
properties from the resolved `formulation` string; constrained enrichment
remains an explicit property because it is a separate forward-basis condition.

- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_diagnostics
  ROM_rugby_ball_reduced_system_export_diagnostic -j2` — PASS (CPU).
- `OMP_NUM_THREADS=1
  ./build/tests/rom_rugby_ball/ROM_rugby_ball_reduced_system_export_diagnostic
  /tmp/rom_reduced_export_flag_check` — PASS. Exported system and trajectory
  checks completed; final state was `[1.56812111e-1, -2.29023982e-1]`.
- The Python formulation-configuration diagnostic remains unverified because
  the environment's `mpi4py` does not export `MPI` (`ImportError`); no Python
  configuration behavior was changed in this package.

## Latest-source formulation cleanup MPMD execution (2026-12-15)

The current executable built from source commit `7189160` completed a fresh
0.05-second, one-inner-iteration `ROM_low_Re_mini` run on two Python plus two
Neko CPU ranks. All four Neko ranks reported `Normal end.` and the Python
controller received `STOP`. The existing validation policy reported a failed
ROM candidate and retained it; MMA did not converge in its single allowed
iteration. Thus this confirms the canonical formulation-derived branch paths
execute through the current-source MPMD workflow, not a scientific validation
pass or a new frozen-baseline comparison. The short CASE was copied into a new
temporary directory, and the original output artifacts were not modified.

- Run directory: `/tmp/rom_current_formulation_mpmd/`.
- Executable SHA-256: `daf648cb3fb438ea68baea50a52471037c5e1e54bc90a6e5027eea8507975411`.
- The output-disabled CASE produced no `optimization_data.csv`,
  `rom_validation.csv`, or `rom_gradient_diagnostics.csv`.
- The FOM/POD and reduced-system artifacts differ from an earlier output-
  disabled run by expected floating-point roundoff; this is recorded as a
  current-source workflow execution, not as an equivalence comparison.

The current-source `ROM_rugby_ball_objective_weight_diagnostic` also rebuilds
and passes. It exercises two independent viscous instances with different
weights, masks, windows, reduced coefficients, log identities, and active
basis-cotangent workspaces, alongside the viscous, Brinkman, and scalar
weighted-sum cases. The diagnostic remains a manufactured reduced-objective
test; an integrated CASE with multiple windows and masks remains open.

## Example CASE ROM subtree presentation (2026-12-15)

Corrected indentation of the canonical `optimization.solver.rom` subtree in
`examples/ROM_closure/ROM_closure.case`, `examples/big_boy/big_boy.case`,
`examples/ROM_rugby_ball/ROM_rugby_ball.case`, and
`examples/URANS_EE_production/URANS_EE_production.case`. The changes are
whitespace-only and leave all keys and values unchanged. The other ROM example
CASEs already use the correct nesting and were left alone.

- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS; all six
  ROM CASE examples parse and satisfy the canonical hierarchy.
- `OMP_NUM_THREADS=1
  ./build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic
  examples/URANS_EE_production/URANS_EE_production.case` — PASS; the
  reformatted URANS CASE constructs and dispatches its closure list.
- `git diff --check` — PASS.

## Closure capability cardinality and non-ROM MMA regression availability (2026-12-15)

Rebuilt and reran `ROM_rugby_ball_closure_list_polymorphism_diagnostic` on
both `examples/URANS_EE_production/URANS_EE_production.case` and
`examples/ROM_low_Re_mini/ROM_low_Re_mini.case`; both passed. The test attaches
a manufactured objective-capable closure through the normal list owner,
verifies duplicate active specialized capability rejection, and confirms an
inactive closure does not count toward singleton capability limits. The
configuration validator also rejects multiple active auxiliary-state,
time-varying, and objective-contribution capabilities before their singular
runtime pointers are requested. These checks do not establish composability;
the current BDF1 and objective paths still support only one of each specialized
capability.

- `cmake --build build --target ROM_rugby_ball_closure_list_polymorphism_diagnostic -j2` — PASS (CPU).
- Both case-backed diagnostic invocations above — PASS.
- Attempted to enable the repository's non-ROM MMA regression target with
  `cmake -S . -B build -DBUILD_TESTING=ON`; CMake stopped because `PFUNIT` is
  not installed (`PFUNITConfig.cmake` / `pfunit-config.cmake` unavailable).
  Restored `BUILD_TESTING=OFF` and reconfigured successfully. The non-ROM MMA
  regression is UNVERIFIED; no reference files were touched.

## Generic optimizer FOM sensitivity retrieval (2026-12-15)

Removed the optimizer's remaining `select type (brinkman_design_t)` sensitivity
retrievals. It now obtains the generic Neko-TOP objective sensitivity as the
identity-design fallback and dispatches through `design_t%get_sensitivity`;
Brinkman overrides that method with its existing mapped sensitivity. The same
dispatch supplies the raw diagnostic gradient before metric projection. This
keeps the existing FOM and mapping operations while removing a concrete design
class dependency from the optimizer.

- `cmake --build build --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_objective_definition_diagnostic
  ROM_rugby_ball_sensitivity_correlation_diagnostic
  ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic -j3` — PASS (CPU).
- Sensitivity-correlation diagnostic — PASS (`r=2`, `e=3`, 3 steps).
- Reduced BDF1 adjoint finite-difference diagnostic — PASS (relative error
  `1.0598e-12`).
- CASE-backed objective-definition/constraint-mapping diagnostic — PASS when
  launched from `examples/ROM_low_Re_mini` so `box.nmsh` resolves.
- Fresh 2 Python + 2 Neko MPMD rerun — UNVERIFIED: the system Python lacks
  `adios2`/`pysemtools`; the available Conda Python has an unusable
  `mpi4py.MPI` import. The run stopped in the runtime validator before MPI
  launch. No candidate results were produced. The earlier saved MPMD comparison
  predates this source change and is not used as verification for it.

The diagnostic audit's raw-to-directional gradient conversion also no longer
selects `brinkman_design_t`; after `design%map_backward`, it uses the same
polymorphic `get_sensitivity` and `convert_to_directional_derivative`
operations. It seeds the destination from the post-map density first, matching
the base design method's identity-preserving contract while allowing Brinkman
to overwrite it with its stored mapped sensitivity. `ROM_rugby_ball_diagnostics`
rebuilt successfully after this change. The case-backed objective-definition,
closure-list, and validation diagnostics were rerun successfully; their mapped
constraint pairing error was `7.53226246e-8`.

## Design-owned reduced coefficient mapping (2026-12-15)

Added the generic `design_t%get_mapped_values` contract. Its default fails
closed so a design must explicitly opt into the Brinkman ROM coefficient
contract; `brinkman_design_t` keeps its existing mapped-field implementation.
`rom_problem_assemble_candidate` now requests the operator
coefficient through this interface instead of selecting the Brinkman class.
This preserves the current Brinkman coefficient path while moving mapping
ownership behind the existing design abstraction.

- `cmake --build build --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_objective_definition_diagnostic
  ROM_rugby_ball_sensitivity_correlation_diagnostic -j3` — PASS (CPU).
- Case-backed `ROM_rugby_ball_objective_definition_diagnostic` — PASS; three
  initialized FOM objective adapters and mapped-constraint pairing error
  `7.53226246e-8`.
- Runtime verification of the full candidate-assembly path is UNVERIFIED
  because the current Python MPI runtime validation fails before MPMD launch,
  as recorded above. Non-ROM pFUnit regressions are also unavailable because
  pFUnit is not installed.

## Design-owned ROM field-output binding (2026-12-15)

Moved the design/sensitivity field binding operation onto `design_t`, with a
clear unsupported-design error in its default and the existing Brinkman field
lists in the Brinkman override. `rom_output_t` now asks the selected design to
bind those streams and no longer imports or selects `brinkman_design_t`.

- `cmake --build build --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_diagnostics -j3` — PASS (CPU).
- Runtime verification of the full ROM output initialization is UNVERIFIED;
  the current-source 2+2 MPMD run is blocked before launch by Python runtime
  validation, as recorded above.

The `design_t%get_mapped_values` base implementation was tightened to fail
clearly instead of assuming identity mapping. This preserves the prior
Brinkman-ROM compatibility boundary for existing non-Brinkman designs;
`brinkman_design_t` remains the explicit implementation that opts into the
reduced operator coefficient contract. The mini CASE objective-definition
diagnostic passed after this adjustment.

## Objective continuation provenance and CPU assembly regression (2026-12-15)

The ROM objective list now records the initialized FOM-position-to-adapter
map, with zero entries for auxiliary FOM functionals. This retains the exact
relationship when auxiliary functionals are omitted from the reduced list.
Weight refresh validates the saved FOM count, every mapped objective identity,
and that every unmapped FOM slot remains auxiliary before applying current
continuation weights. Directly configured test lists retain the identity
search fallback; appending an objective invalidates any saved mapping.

- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic
  ROM_rugby_ball_objective_weight_diagnostic
  ROM_rugby_ball_objective_polymorphism_diagnostic -j3` — PASS (CPU).
- Case-backed `ROM_rugby_ball_objective_definition_diagnostic` — PASS; three
  initialized FOM objective adapters, including the FOM auxiliary objective,
  and mapped-constraint pairing error `7.53226246e-8`.
- `ROM_rugby_ball_objective_weight_diagnostic` — PASS; duplicate-instance
  weights, masks, windows, reduced coefficients, values, and cotangent
  workspaces remain independent.
- `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS with its
  test-only functional implementation.
- `ROM_rugby_ball_overintegration_ownership_diagnostic` with
  `ROM_low_Re_mini.case` — PASS (`ROM_OVERINTEGRATION_OWNERSHIP_PASSED`).
- The CPU assembly regression passed on one rank with the same mini-case mesh
  and a temporary checkpoint-recovery CASE (no source CASE was modified):
  packed-versus-legacy relative errors were at most `3.47e-16`, below the
  diagnostic tolerance `5e-13`, including rectangular Petrov assembly. The
  original URANS-POD CASE starts an SST stream and is not a standalone input
  for this diagnostic. The two-rank case remains covered by the existing
  frozen regression record, not rerun in this package.
- A runtime fixture with an auxiliary FOM objective between two supported
  CASE objectives remains unavailable: the current `problem_read_objectives`
  appends the augmented-Lagrangian auxiliary after the CASE objective loop.
  The stored index mapping supports such gaps, but that exact order is not
  demonstrated by a production runtime fixture.

## Optimizer objective-log facade (2026-12-15)

Added `rom_problem_t%validate_objective_log(problem)` alongside the existing
ordered objective-log getter. Optimizer history setup now validates the FOM
and ROM functional headers through the problem interface rather than reaching
through `rom_problem%objectives`. The objective list remains available to
diagnostic fixtures, so this is a production dependency reduction rather
than a claim that the full public ROM problem surface has been closed.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics
  ROM_low_Re_mini -j3` — PASS (CPU).
- Case-backed `ROM_rugby_ball_objective_definition_diagnostic` — PASS;
  three initialized FOM definitions, mapped-constraint pairing error
  `7.53226246e-8`.
- Current-source 2 Python + 2 Neko CPU MPMD in
  `/tmp/rom_objective_facade_mpmd_retry_20261215/` — PASS; four `Normal end.`
  markers, control `STOP`, and an aligned five-row optimizer log. The matched
  fixture in `/tmp/rom_polymorphic_design_mpmd_repeat_20261215/` has identical
  objective, design-change, and constraint records to roundoff (largest
  objective-value difference `2.78e-17`); timing columns differ as expected.
  This run exercises optimizer log validation through the new facade, but
  candidate validation is disabled in this smoke fixture.
- The first launch picked system OpenMPI 5.0.7 against an executable linked
  with OpenMPI 5.0.9 and segfaulted before producing records. The successful
  retry prepended the matching `/scratch/nobis/opt/openmpi-5.0.9/bin` and
  `lib` paths; the failed attempt was preserved separately.

## Independent linear closure composition diagnostic (2026-12-15)

Extended the test-only polymorphism fixture with a second implementation of
the linear-operator closure capability. Both independently configured list
instances contribute different explicit and implicit blocks; the diagnostic
checks their summed results and confirms the existing one-objective-capability
compatibility rule still accepts one objective closure plus a linear-only
closure. No production closure combination or new scientific model was added.

- `cmake --build build --target
  ROM_rugby_ball_closure_list_polymorphism_diagnostic -j2` — PASS (CPU).
- `OMP_NUM_THREADS=1
  ./build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic
  examples/ROM_low_Re_mini/ROM_low_Re_mini.case` — PASS; output
  `ROM test-only closure polymorphism passed`.

Canonical CASE and legacy-path checks on the same source:

- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS (six
  examples).
- `python3 tests/rom_rugby_ball/rom_case_parser_diagnostic.py` — PASS,
  including non-ROM flat POD compatibility.
- Source scan found no `urans_closure.mode`, obsolete `petrov_galerkin`
  branches, or objective-name enumeration in `rom_problem`, `rom_operators`,
  ROM sensitivity, optimizer, ROM output, and diagnostic audit modules.

## Identity-preserving design fallback in diagnostic audit (2026-12-15)

Before dispatching `design%get_sensitivity`, the audit now copies the
post-`map_backward` density into its output buffer. This preserves the base
design's documented identity behavior and lets mapped designs replace it with
their owned sensitivity. Brinkman still overwrites from its native mapped
sensitivity field.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics -j3` — PASS (CPU).
- The Brinkman case-backed objective-definition mapping diagnostic passed
  after this source change in the preceding validation run. The audit's
  production `local-B` runtime path remains UNVERIFIED because its accepted
  basis fixture is unavailable.

## Hide ROM output owner from the public problem state (2026-12-15)

Made `rom_problem_t%output` private. The component is initialized and consumed
inside the ROM problem owner; source search found no external `rom_problem%output`
accesses. This keeps field stream storage behind the problem lifecycle without
changing output scheduling.

- `cmake --build build --target neko-top ROM_rugby_ball_diagnostics
  ROM_low_Re_mini -j3` — PASS (CPU).
- Runtime output initialization remains UNVERIFIED pending a supported MPMD
  Python runtime.

## Clean-build final-current focused validation (2026-12-15)

Rebuilt the integrated CPU targets from a clean build directory state and ran
focused diagnostics against that source. This verifies adapter provenance,
multiple objective instances, independent closure composition, transformation
dispatch, linear-model storage, equal-space/cache ownership, and packed CPU
assembly. The existing final architecture gaps remain open; this evidence does
not close them by inference.

- `cmake --build build --target clean` — PASS; then
  `cmake --build build --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_diagnostics ROM_rugby_ball_reduced_system_export_diagnostic
  -j4` — PASS (CPU).
- Case-backed objective definition and objective weight diagnostics — PASS;
  the FOM-to-adapter provenance map includes all initialized FOM objective
  slots and the duplicate-objective test retains independent masks/windows.
- `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS; two test-only
  instances dispatch and log independently.
- `ROM_rugby_ball_closure_list_polymorphism_diagnostic` — PASS; two linear
  closure implementations compose explicit/implicit terms through the list.
- `ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic
  JVP/VJP error `3.4694e-18`, separate-module implementation error
  `6.9389e-18`.
- `ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS; linearized
  adjoint has no allocated quadratic storage, and equal-space/cache revision
  checks pass.
- `ROM_rugby_ball_overintegration_ownership_diagnostic` — PASS.
- BDF1 time-varying closure/adjoint diagnostic — PASS; objective derivative error `6.92e-11`, state-dot error `1.90e-11`, and zero-closure trajectory/adjoint errors `0`.
- Case-backed memory closure owner diagnostic — PASS; fit relative residual `3.88e-16`.
- Nonorthogonal dictionary diagnostic — PASS; viscous and Brinkman cotangent finite differences, exact sensitivity, and BDF1 coordinate checks all remain within their existing tolerances.
- `ROM_rugby_ball_cpu_assembly_regression_diagnostic` — PASS on one CPU rank
  using the preserved temporary checkpoint CASE; max relative error
  `3.4741e-16` against `5e-13`, including rectangular Petrov blocks.
- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS for six
  example CASEs and fixed eddy-viscosity objective inclusion.
- Current clean-built mini executable, 2 Python + 2 Neko CPU MPMD in
  `/tmp/rom_final_current_mpmd_20261215/` — PASS; four `Normal end.` markers,
  one control `STOP`, four optimizer data rows. Compared to the prior passing
  fixture, all non-timing objective/design/constraint fields differ by at most
  `2.78e-17`. Validation was disabled in this smoke CASE. The first launch
  failed preflight due to an incorrect Python/ADIOS2 environment; the second
  launch with the installed Python 3.10, matching OpenMPI 5.0.9 and ADIOS2
  libraries completed. The first launch failed runtime preflight because an incorrect `PYTHONPATH` shadowed installed packages; the later retry reused this disposable directory, so the intermediate failed-launch files are not treated as preserved evidence.

The `§§6–7`, `§§16–17` and `§19` checklist items remain partial/open for the
separate source ownership/provenance review, unexplained adaptive mapped
sensitivity mismatch, broader numerical comparisons and final source audit.

## Closure-list-owned reduced-system export (2026-12-15)

The reduced-system writer no longer borrows a concrete auxiliary closure or
copied diagnostic arrays from `rom_problem_t`. Its short-lived view borrows the
closure list; the list delegates auxiliary runtime payloads to the active
auxiliary-state component and supplies the generic diagnostic fields. The
writer still owns JSON formatting and file IO. The large export view itself is
still open for a broader ownership refactor.

- `cmake --build build --target clean`, followed by
  `cmake --build build --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_diagnostics ROM_rugby_ball_reduced_system_export_diagnostic
  -j4` — PASS (clean CPU rebuild). Closure-list and operator-cache
  diagnostics were separately built and run after the clean.
- Case-backed closure-list polymorphism and operator-cache revision diagnostics
  — PASS; generic list composition and basis revision checks.
- Current clean-built 2 Python + 2 Neko CPU MPMD with reduced-system export in
  `/tmp/rom_final_clean_export_mpmd_20261215/` — PASS; four `Normal end.`
  markers, control `STOP`, four optimizer rows. Exported `metadata.json`
  parses, and its closure diagnostic object contains `urans.ready`,
  `urans.received_outer`, and `urans.knots`. No auxiliary-state payload is
  emitted because this fixture has URANS but no auxiliary-state closure.
  Against the prior passing MPMD fixture, non-timing objective/design/
  constraint records differ by at most `2.78e-17`.
- Current two-rank CPU packed-versus-legacy assembly check — PASS; maximum
  relative error `2.06e-16`, within `5e-13`, including rectangular Petrov
  contractions.

## Private objective and closure list components (2026-12-15)

Made the objective and closure list components private on `rom_problem_t` and
provided two owner-level borrowed accessors for diagnostics that need list
operations. The objective-definition, objective-weight, production-gradient,
and URANS reference diagnostics now use those accessors rather than naming the
problem components. The diagnostic fixture asserts that an omitted closure
list produces zero runtime instances. Borrowed pointers remain valid only
while their owning ROM problem is alive; this package does not claim that the
remaining public basis and numerical work arrays are encapsulated.

- `cmake --build build --target ROM_rugby_ball_objective_definition_diagnostic
  ROM_rugby_ball_objective_weight_diagnostic
  ROM_rugby_ball_production_rom_gradient_diagnostic
  ROM_rugby_ball_URANS_FF_reference_diagnostic -j4` — PASS (CPU).
- `cmake --build build --target ROM_rugby_ball_diagnostics -j4` — PASS; all
  ROM diagnostic targets compiled against the private owner components.
- No-argument objective polymorphism, basis-transform contract, time-varying
  BDF1 closure, and reduced BDF1 adjoint diagnostics — PASS. Duplicate objective
  dispatch passed; transform JVP/VJP errors were `3.47e-18` and `6.94e-18`;
  closure gradient FD error was `6.92e-11`; reduced adjoint FD error was
  `1.06e-12`.
- From `examples/ROM_low_Re_mini`,
  `OMP_NUM_THREADS=1 ../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_definition_diagnostic ROM_low_Re_mini.case`
  — PASS; three initialized FOM objective definitions and native constraint
  pairing check passed, and the empty closure-list assertion passed.
- `../../build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic`
  — PASS; independent duplicate viscous objective windows/masks/weights and
  weighted accumulator checks completed.
- Runtime checks of the active-closure getter through the full URANS
  reference diagnostic were not rerun: its paired streamed FOM/POD fixture is
  unavailable. The closure-list polymorphism diagnostic was adapted to borrow
  the owner through `rom_problem_t`; from `examples/ROM_low_Re_mini`, it passed
  with both the CASE-created URANS instance and manufactured linear/objective
  closures attached to that owner.

## Reduced-system export view owner references (2026-12-15)

`rom_problem_export_view_t` now borrows the basis, governing operators and lift
owners rather than copying their many metadata, matrix and vector members into
a second flattened snapshot. The exporter still borrows materialized trial and
test dictionaries through the basis API and keeps only export-specific settings
and required problem state in its view.

- `git diff --check` — PASS for the changed Fortran sources.
- `cmake --build build --target ROM_low_Re_mini ROM_rugby_ball_diagnostics -j4` — PASS; current app and full diagnostics aggregate built.
- `ROM_rugby_ball_reduced_system_export_diagnostic /tmp/rom_export_owner_diagnostic_20261215` — PASS; final state `(1.56812111e-1, -2.29023982e-1)`.
- Fresh isolated 2 Python + 2 Neko CPU MPMD using the rebuilt executable — completed with optimizer checkpoint, control STOP and no runtime error. Metadata JSON schemas match the prior passing fixture. Exported reference/evaluation H, Q and b differ by at most `2.01e-13`; objective, design and constraint records agree within `1e-12` after excluding elapsed-time columns. Direct-POD continuity and one-iteration optimizer non-convergence warnings are present in both fixture classes and remain unrelated/open.

The large exporter view is smaller and references cohesive owners, but some
problem configuration and initial-state data remain in it; full output and
public-state ownership review remains open.

## Closure cardinality from active capabilities (2026-12-15)

Singleton-composition validation now counts the active instances' declared
`auxiliary_state`, `time_varying_reference` and `objective_contribution`
capabilities. It no longer enumerates the corresponding specialized closure
base classes just to determine whether a composition is supported. Existing
specialized operation interfaces still dispatch the actual mathematical terms,
and the current cardinality limits remain unchanged pending multi-instance
BDF1/adjoint support.

- `cmake --build build --target ROM_rugby_ball_closure_list_polymorphism_diagnostic ROM_rugby_ball_diagnostics -j4` — PASS.
- `OMP_NUM_THREADS=1 build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic examples/ROM_low_Re_mini/ROM_low_Re_mini.case` — PASS, including composition of an objective-capable and independent linear closure, rejection of duplicate objective capability, and ignoring inactive instances.


## Current focused functional acceptance rerun (2026-12-15)

Against the current integrated source after the exporter and closure capability
changes, the existing focused suite passed in isolated `/tmp` working
directories:

- Objective weight/duplicate instance diagnostic — PASS; raw viscous, Brinkman
  and scalar values reported, including independent duplicate masks/windows.
- Test-only polymorphic objective — PASS.
- Test-only closure-list polymorphism — PASS.
- Basis transformation JVP/VJP contract — PASS (`3.47e-18`; separate-module
  transform pairing `6.94e-18`).
- Time-varying closure BDF1 — PASS (Taylor error `3.24e-12`; zero-closure max
  error `0`).
- Reduced BDF1 adjoint finite-difference — PASS (relative error `1.06e-12`).
- Canonical schema diagnostic — PASS for six examples.
- URANS closure-owner configuration and lift diagnostic — PASS when run with
  the case mesh copied into its temporary working directory.

These focused checks do not close integrated adaptive-basis sensitivity,
closure-composition or device-backend acceptance gaps listed in the checklist.

## Clean integrated CPU build and MPMD (source SHA `3c9d921`, 2026-12-15)

A separate Release build tree was configured with the linked Neko 1.99.9,
ADIOS2 2.11.0, JSON-Fortran 9.3.1, HDF5 2.0.0, and matching OpenMPI 5.0.9
C, C++ and Fortran wrappers. The initial temporary configuration omitted the
C++ wrapper and selected system OpenMPI; diagnostics then failed to link with
unresolved `opal_common_*` symbols. The corrected clean configuration used all
three matching MPI wrappers and passed.

- `cmake --build /tmp/rom_clean_build_final_20261215 --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS from a fresh configure/build tree.
- Built the separate `ROM_rugby_ball_closure_list_polymorphism_diagnostic` and `ROM_rugby_ball_urans_closure_owner_diagnostic` targets from that same clean tree — PASS.
- Clean-tree focused objective duplicate/polymorphism, closure-list, transform JVP/VJP, time-varying BDF1, exact BDF1 adjoint, reduced-system export, fixed eddy inclusion, URANS lift, and six-example CASE-schema checks — PASS.
- Fresh 2 Python + 2 Neko CPU MPMD with the clean-tree linked executable — PASS: four Neko `Normal end.` markers, optimizer control `STOP`, metadata schemas identical, stable objective/design/constraint records within `1e-12`, and exported H/Q/b within `2.01e-13` of the preceding fixture.

This confirms the current source in a clean CPU build and representative
end-to-end run. It does not close GPU/HIP/OpenCL, the integrated adaptive
cotangent mismatch on the inadmissible manufactured basis, or the remaining
architecture review items.

## Mapped sensitivity facade for the optimizer (2026-12-15)

Added `rom_problem_t%compute_mapped_sensitivity` to return the raw ROM density
and the design-mapped gradient from one operation. It retains separate timing
for spatial sensitivity and design mapping. The normal optimizer evaluation,
fixed-basis evaluation and URANS directional check now use this cohesive
operation; audit paths that explicitly compare exact and projected sources
continue to request those raw densities independently.

- `git diff --check` — PASS.
- Incremental rebuild in the clean tree: `cmake --build /tmp/rom_clean_build_final_20261215 --target ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS.
- Fresh 2 Python + 2 Neko CPU MPMD using the updated executable — PASS, four Neko `Normal end.` markers and control `STOP`. Objective/design/constraint records match the preceding clean-source run within `1e-12` after excluding timing columns.

This reduces optimizer dependence on separate low-level ROM density and
projection calls. Raw density access remains public for the explicit audit
comparisons and still needs broader public-interface review.

The diagnostic audit's exact-source and projected-adjoint comparisons now use
the same mapped-sensitivity operation, while retaining each raw density for
the local-B directional comparison. The former unused selected-source density
computation was removed. The full diagnostics aggregate and application rebuilt
successfully after this follow-up; the audit-enabled end-to-end branch itself
was not run because the available case uses an inadmissible direct-POD basis.

## Final-source clean build and MPMD (source SHA `d4f13d8`, 2026-12-15)

After the mapped-sensitivity API and audit conversion, a second fresh Release
build tree was configured with matching OpenMPI 5.0.9 wrappers, Neko 1.99.9,
ADIOS2 2.11.0, JSON-Fortran 9.3.1, and HDF5 2.0.0.

- `cmake --build /tmp/rom_clean_build_integrated_d4f13d8 --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS from empty build tree.
- 2 Python + 2 Neko CPU MPMD with the freshly linked executable — PASS: four Neko `Normal end.` markers and control `STOP`.
- Against the preceding clean MPMD fixture, metadata schemas match; exported H/Q/b are bit-identical; objective, design and constraint rows are identical after excluding timing columns.

The available production run still reports the established direct-POD continuity
warning and one-iteration optimizer warning. The separate projection cotangent
pairing diagnostic was attempted from a one-rank CASE invocation but remained
in mesh/operator initialization after 4 minutes 15 seconds at about 1.6 GB RSS;
it was interrupted as resource-heavy. Its runtime result remains UNVERIFIED.

## Public sensitivity surface follow-up

The unused row-wise design-mapping wrapper was removed from the public ROM
problem and sensitivity module APIs. Raw sensitivity computation and the
Dirichlet reconstruction checker are now private problem operations. The
adaptive sensitivity smoke diagnostic uses the public
`compute_mapped_sensitivity` operation and checks both raw density and mapped
gradient for finite values.

- Incremental build of `ROM_rugby_ball_diagnostics` and `ROM_low_Re_mini` in
  `/tmp/rom_clean_build_integrated_d4f13d8` — PASS.
- `ROM_rugby_ball_objective_weight_diagnostic` — PASS.
- `ROM_rugby_ball_sensitivity_correlation_diagnostic` — PASS (exact and
  rectangular projected density checks).
- An initial direct invocation of `ROM_rugby_ball_objective_definition_diagnostic`
  omitted its required CASE argument and exited with its usage error; it is not
  counted as a test result. The earlier CASE-backed result remains recorded.
- `git diff --check` — PASS.

This changes API visibility and diagnostics only; no numerical kernels or
optimization behavior changed. The clean MPMD result at `d4f13d8` remains the
latest integrated end-to-end verification.

After fixing the smoke diagnostic to create its optional transformation fields
when they are absent, it ran on an unmodified `ROM_low_Re_mini.case`. Its
8-mode basis was reconstructed in `/tmp` from the two rank-local shards of the
passing `rom_clean_final_mpmd_20261215` export; no repository fixtures were
modified.

- `cmake --build /tmp/rom_clean_build_integrated_d4f13d8 --target ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic -j4` — PASS.
- One-rank `ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic ROM_low_Re_mini.case trial_basis.bin` — PASS; objective `2.31852092e+01`, raw density and mapped gradient finite.
- The run emitted the existing warning that algebraic adaptive sensitivity is experimental/unverified. This is a lifecycle smoke, not admissibility, derivative-accuracy or scientific validation.

## Independent same-kind objective cotangents

Extended `objective_weight_diagnostic.f90` to exercise the objective-list
adaptive basis cotangent interface for two viscous objective instances. Their
weights, masks, reduced terms and windows differ. The diagnostic evaluates the
combined list and each instance alone, checks the combined cotangent against
the isolated sum (`1e-12` absolute tolerance), and confirms both isolated
contributions are nonzero and distinct (`1e-10` separation threshold).

- `cmake --build /tmp/rom_clean_build_integrated_d4f13d8 --target ROM_rugby_ball_objective_weight_diagnostic -j4` — PASS.
- `ROM_rugby_ball_objective_weight_diagnostic` — PASS.
- `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS.
- `git diff --check` — PASS.

## Fresh clean verification of source `b59e30f` (2026-12-15)

A new Release build was configured in an empty build tree with the linked
OpenMPI 5.0.9 wrappers, Neko 1.99.9, ADIOS2 2.11.0, JSON-Fortran 9.3.1, and
the HDF5 2.0.0 wrapper. The first configure attempt used `BUILD_TESTING=ON`
and stopped because pFUnit is unavailable; the supported ROM-diagnostics
configuration uses `BUILD_TESTING=OFF` and `BUILD_ROM_RUGBY_BALL_DIAGNOSTICS=ON`.

- `cmake --build /tmp/rom_clean_build_b59e30f --target neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS from the fresh tree.
- Fresh-tree objective-weight and objective-polymorphism diagnostics — PASS; duplicate viscous and Brinkman instances retain independent values and direct/cotangent contributions.
- Fresh-tree sensitivity-correlation diagnostic — PASS for exact and rectangular projected densities.
- Fresh-tree transformation contract — PASS; JVP/VJP errors `3.4694e-18` and separate-module extension error `6.9389e-18`.
- Fresh-tree closure-list polymorphism diagnostic — PASS with `ROM_low_Re_mini.case`.
- Fresh-tree operator-cache diagnostic — PASS, including a linearized adjoint with no allocated quadratic storage.
- Fresh-tree exact BDF1 adjoint diagnostic — PASS, relative finite-difference error `1.0598e-12`.
- Fresh-tree time-varying closure BDF1 diagnostic — PASS; closure derivative error `6.9215e-11`, state-dot error `1.9003e-11`, Taylor error `3.2394e-12`, and zero-closure trajectory error `0`.
- Fresh-tree FOM objective-definition/design-constraint diagnostic — PASS; mapped constraint pairing error `7.53226246e-8`.
- Fresh-tree reduced-system exporter diagnostic — PASS when supplied an existing temporary output directory.
- Canonical CASE schema diagnostic — PASS for six examples.

The current-source 2 Python + 2 Neko MPMD remains UNVERIFIED. The runtime
validator stops before launch because `/scratch/nobis/miniconda3/bin/python3`
cannot import `mpi4py.MPI`; the available ParaView Python runtimes have MPICH,
while the linked Neko executable uses OpenMPI. The last passing clean MPMD at
`d4f13d8` predates the current source, and is not used as final-source evidence.

This verifies independent list-level basis cotangents in the manufactured
reduced setup. It does not replace the open integrated full sensitivity and
adaptive mapped-gradient checks.

The same diagnostic also adds a second Brinkman instance with its own local
mask and time window. It evaluates direct design density with both instances
and each one alone, verifies superposition to `1e-12`, and checks that both
isolated contributions are nonzero and distinct by more than `1e-10`.
Consequently, the focused duplicate-instance fixture now covers both adaptive
basis cotangents and direct design sensitivities for same-kind objectives.

- Rebuilt `ROM_rugby_ball_objective_weight_diagnostic` — PASS.
- `ROM_rugby_ball_objective_weight_diagnostic` — PASS with both duplicate
  viscous and duplicate Brinkman instances active in turn.
- `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS.

## Manufactured adaptive gradient fixture is explicitly inconclusive (2026-12-15)

The production gradient diagnostic no longer calls its manufactured basis
admissible based on retained rank. Its projection may continue through the
documented engineering fallback, so adaptive algebraic results from that path
are explicitly labeled as an inconclusive fixture. A Terra read-only trace
confirmed that the existing mismatch cannot establish an error in the
admissible adaptive method. `rom_project_basis` now optionally returns the
actual scientific gate result from its native pressure and direct-POD paths;
the diagnostic skips its finite-difference loop only when that gate fails.

- Clean Release build of `neko-top`, the production gradient diagnostic, and
  the basis-transform contract diagnostic — PASS.
- `cmake --build /tmp/rom_clean_build_b59e30f --target ROM_rugby_ball_diagnostics -j4`
  — PASS; all diagnostic executables rebuilt against the extended optional
  projection result.
- `OMP_NUM_THREADS=1 ROM_rugby_ball_production_rom_gradient_diagnostic
  ROM_low_Re_mini.case unused viscous manufactured adaptive` from
  `/tmp/rom_gradient_gate_check` — exit 0 after the pressure fallback warning
  and explicit `INCONCLUSIVE` message; no derivative was calculated.
- Basis-transform contract diagnostic — PASS; JVP/VJP error `3.4694e-18`,
  separate-module extension error `6.9389e-18`.

An admissible integrated fixture and directional check remain open.

## Private problem-owned basis and borrowed owner access (2026-12-15)

Made `rom_problem_t%basis` private. Specialized diagnostics and the audit now
borrow the basis through `basis_owner()`; the problem retains lifecycle
ownership, and callers must not retain the pointer across reinitialization or
teardown.

- `cmake --build /tmp/rom_clean_build_b59e30f --target neko-top ROM_rugby_ball_diagnostics -j4`
  — PASS; all diagnostic executables rebuilt.
- Objective-weight/duplicate-instance diagnostic — PASS; raw objective values
  and weighted total unchanged.
- Basis-transform contract diagnostic — PASS; JVP/VJP error `3.4694e-18`,
  separate-module extension error `6.9389e-18`.

This reduces direct state exposure but still provides diagnostic owners mutable
access to basis internals. Remaining public problem state and the large
optimizer step are open.
## Private problem-owned lift, trajectory and reduced model (2026-12-15)

The ROM problem now keeps its lift and current trajectory components private
and exposes borrowed owner accessors for specialized diagnostics. The borrowed
trajectory is valid only until the next problem run; both borrowed references
are scoped to the lifetime of their owning problem. The reduced model itself is
private; the synthetic trajectory test obtains only its current revision
through the problem API. Migrated the objective-weight diagnostic away from
direct access to these problem components.

- `cmake --build /tmp/rom_clean_build_b59e30f --target
  ROM_rugby_ball_diagnostics -j4` — PASS (current working tree).
- `ROM_rugby_ball_objective_weight_diagnostic` — PASS; raw values remain
  `1.523875`, `1.206875`, `0.1528500`, weighted total `6.515750`.
- `ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic
  JVP/VJP error `3.4694e-18`, separate-module implementation error
  `6.9389e-18`.
- `git diff --check` — PASS.

Making the model component private initially exposed a default-kind mismatch in
the new revision accessor. The accessor now preserves `integer(i8)`, matching
`rom_model_t%revision`; the final rebuild and runtime diagnostic passed.

## Fresh clean build at source `70ed5fd` and MPMD environment check

Configured and built a detached worktree from the committed source so the
ignored example executable in the shared checkout was not overwritten.

- `cmake --build /tmp/rom_final_build_70ed5fd --target neko-top
  ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS from an empty build
  tree; the executable was linked at
  `/tmp/rom_final_worktree_70ed5fd/examples/ROM_low_Re_mini/neko`.
- Fresh-tree objective-weight runtime diagnostic — PASS; raw values
  `1.523875`, `1.206875`, `0.1528500`, weighted total `6.515750`.
- Fresh-tree basis-transform contract diagnostic — PASS; JVP/VJP error
  `3.4694e-18`, separate-module implementation error `6.9389e-18`.
- A temporary ADIOS2 2.11 Python 3.13 wheel plus system OpenMPI `mpi4py`
  passed the runtime preflight when paired with pySEMTools. It is serial-only,
  however; its ADIOS constructor rejects the `mpi4py` communicator required by
  state recovery. The installed MPI-enabled ADIOS2 Python bindings target
  Python 3.10, where no compatible `mpi4py` is available. Two isolated MPMD
  attempts therefore stopped before numerical work and were terminated. No
  dependencies or shared CASE files were changed.

At the time of this entry, final-source 2 Python + 2 Neko MPMD remained
UNVERIFIED. The runtime gap was resolved by building an isolated MPI-enabled
ADIOS2 Python binding and selecting the parallel HDF5 wrapper; results follow.

## Fresh clean parallel-HDF5 build and final-source CPU MPMD (source `70ed5fd`)

Rebuilt the committed source in an empty detached worktree. The first
configuration found serial system HDF5; a short MPMD run reached the
optimizer's HDF5 checkpoint guard and exited before optimization. Reconfigured
a second empty build tree to use the linked parallel HDF5 2.0.0 install
(`HDF5_ROOT` and its `h5fc` wrapper), then rebuilt the application and full
ROM diagnostics aggregate.

- Clean Release build of `neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini`
  — PASS; source SHA `70ed5fd4a3b15ed2f0c95635d77fe02aa3d99f75`, build tree
  `/tmp/rom_final_build_hdf5_70ed5fd`.
- Fresh objective-weight diagnostic — PASS; raw values
  `1.523875`, `1.206875`, `0.1528500`, weighted total `6.515750`.
- Fresh test-only objective polymorphism — PASS.
- Fresh basis transformation contract — PASS; JVP/VJP error
  `3.4694e-18`, separate-module implementation error `6.9389e-18`.
- Fresh operator-cache revision diagnostic — PASS; equal-space ownership and
  projected-cache revision checks passed.
- Fresh CASE-backed objective-definition/design-constraint diagnostic — PASS;
  three FOM definitions, mapped constraint pairing error `7.53226246e-8`.
- Fresh exact reduced BDF1 adjoint — PASS; FD relative error `1.0598e-12`.
- Fresh rectangular sensitivity-correlation diagnostic — PASS (`r=2`, `e=3`,
  three steps).
- Fresh test-only closure-list diagnostic with `ROM_low_Re_mini.case` — PASS.
- Fresh time-varying BDF1 closure derivative diagnostic — PASS; closure
  derivative relative error `6.9215e-11`, state-dot error `1.9003e-11`,
  Taylor error `3.2394e-12`, and zero-closure trajectory error `0`.
- Fresh linearized-model/cache diagnostic — PASS; equal-space ownership and
  projected-cache revision checks passed, including absence of allocated
  quadratic storage for the linearized adjoint model.
- Fresh 2 Python + 2 Neko CPU MPMD on the 0.05-second mini case — PASS:
  four Neko `Normal end.` markers, one control `STOP`, and both Neko control
  ranks finalized. Artifacts: `/tmp/rom_final_mpmd_hdf5.SdkRFR/`.
- Compared `optimization_data.csv` against the matching current-source fixture
  `/tmp/rom_clean_final_mpmd_20261215/`: all non-timing numerical fields match
  within `1e-12`; the only non-numerical mismatch is candidate status
  (`kept_unvalidated` versus the fixture's `unchecked`). The existing one-iteration
  optimizer warning/retain-candidate policy remains visible.

The first long production-window (15-second) MPMD attempt was stopped at 5.6%
because it would have taken substantially longer than the short representative
case; it is not counted as a run. A separate short run with the serial-HDF5
binary is also not counted. GPU/HIP/OpenCL execution remains unverified.

A fresh one-/two-rank `ROM_rugby_ball_cpu_assembly_regression_diagnostic`
rerun was attempted from this build. The initial concurrent invocations shared
a CASE directory and were stopped. A subsequent isolated one-rank invocation
completed Neko initialization but remained blocked without new log output for
2:38; it was stopped before the two-rank rerun. These attempts are not counted
as passes or failures. The earlier recorded one-/two-rank CPU assembly
comparisons remain the available evidence; this rerun did not clarify the
device-local versus device-global contraction limitation.

## ROM spatial-weight owner encapsulation

- Changed `rom_problem_t%weights` to private. Added the cohesive operations
  `local_spatial_size()` and `weighted_density_pairing_local()`; the latter
  explicitly returns a rank-local mass-weighted density pairing, including on
  device builds by synchronizing the owned measure to host. The audit and
  production gradient diagnostic now use these operations, and the isolated
  objective diagnostic owns its own prepared mask instead of mutating the
  problem's integration measure.
- `cmake --build build --target ROM_rugby_ball_diagnostics -j4` — PASS on the
  live checkout; this recompiled `neko-top` and all diagnostic executables.
- `build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` —
  PASS; raw values `1.523875`, `1.206875`, `0.1528500` and weighted sum
  `6.515750` are unchanged.
- This change narrows public state exposure but does not close §13: other
  sensitivity accumulators remain public for test seams, the export view is
  still broad, and the optimizer step remains large. The device pairing path
  compiles but has not been run on a device backend.
- After the owner change, the built current-checkout diagnostics also passed:
  `ROM_rugby_ball_basis_transform_contract_diagnostic` (JVP/VJP errors
  `3.4694e-18`, separate-module dispatch error `6.9389e-18`),
  `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` (relative FD error
  `1.0598e-12`), `ROM_rugby_ball_objective_polymorphism_diagnostic`, and
  `ROM_rugby_ball_closure_list_polymorphism_diagnostic` against a temporary
  copy of `ROM_low_Re_mini.case` and its mesh. The objective weight test was
  run directly from the current `build` tree as listed above. The aggregate
  target compiles the remaining diagnostics but does not register them with
  CTest in this configuration.

## Duplicate objective log identity and integrated CASE verification

The focused duplicate-instance MPMD exposed a real adapter defect: reduced
objective log headers were suffixed to make repeated instances unique, while
the initialized Neko-TOP objective list intentionally emitted the same
functional label for each instance. This caused
`FOM and ROM objective log ordering differs` before candidate evaluation.
Internal `instance_name` remains unique for the reduced value map; public log
headers now use the authoritative `source_name`, preserving the existing FOM
header contract. The list diagnostic now checks repeated labels together
with independent per-instance log values and weights.

- `cmake --build build --target ROM_rugby_ball_diagnostics -j4` — PASS after
  the source fix.
- `build/tests/rom_rugby_ball/ROM_rugby_ball_objective_weight_diagnostic` —
  PASS; raw values `1.523875`, `1.206875`, `0.1528500`, weighted sum
  `6.515750`.
- `build/tests/rom_rugby_ball/ROM_rugby_ball_objective_polymorphism_diagnostic`
  — PASS; duplicate labels and separate values/weights.
- From a temporary CASE directory copied from `ROM_low_Re_mini.case`,
  `OMP_NUM_THREADS=1 .../ROM_rugby_ball_objective_definition_diagnostic
  ROM_low_Re_mini.case` — PASS; `NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`.
- Current-library 2 Python + 2 Neko CPU MPMD — PASS. Temporary CASE used
  `time.end_time=0.05`, two viscous instances (weights 150 and 40; second uses
  `objective_domain` and ends at 0.025), two Brinkman instances (weights 150
  and 20; second uses `objective_domain` and ends at 0.035), and an adjoint
  stream interval of 1 so the short enriched basis is nonempty. The optimizer
  limit was set to one iteration. Log:
  `/tmp/rom_current_mpmd_duplicate_2x2_max1/mpmd.log`; generated
  `optimization_data.csv` has separate columns/values for both repeated
  objective kinds with the exact repeated labels from the FOM logger. Four
  `Normal end.` markers were present; the existing failed-validation
  candidate-retention and one-iteration warning remained unchanged.
- Two bounded fixture attempts are not passes: 1+1 and 2+2 at the default
  `i_stream=80` reached FOM completion but had no enriched-adjoint snapshots
  in 10 steps. The first unbounded CASE also retained `max_iterations=100`;
  it was stopped after confirming the log-order fix and rerun successfully
  with the one-iteration limit. No source baselines or example CASE files
  were modified.

## Repeated same-type closure instances

- Removed the closure-list configuration rule that rejected repeated closure
  type names. Factory construction now retains each CASE entry as an
  independent instance; existing capability cardinality validation remains
  in force for auxiliary-state, time-varying, and objective-contribution
  capabilities that their current consumers cannot compose.
- Extended the test-only polymorphism diagnostic to attach two independent
  manufactured linear closures of the same type. Their explicit and implicit
  reduced residual contributions sum to `20` and `-12`, respectively; the
  separate objective-capable test instance remains valid.
- `cmake --build build --target ROM_rugby_ball_diagnostics -j4` — PASS.
- `build/tests/rom_rugby_ball/ROM_rugby_ball_closure_list_polymorphism_diagnostic
  examples/ROM_low_Re_mini/ROM_low_Re_mini.case` — PASS.
- This removes an artificial type-level restriction but does not close
  auxiliary-state or time-varying closure composition, nor does the test yet
  exercise duplicate built-in closures from CASE configuration.
- The closure diagnostic now also configures two fixed eddy-viscosity entries
  through a minimal canonical CASE JSON value (scales `0.1` and `0.2`, each
  excluded from the objective). Factory-created list diagnostics retain both
  scales independently. The repeated-type factory test passes along with the
  list-level repeated manufactured-linear residual test.
- After this addition, the focused closure/BDF1-adjoint/transformation/objective
  rerun passed: closure list `ROM test-only closure polymorphism passed`;
  URANS BDF1 finite-difference error `6.92e-11`; exact reduced BDF1 adjoint
  relative error `1.06e-12`; transformation JVP/VJP error `3.47e-18` and
  separate-module dispatch error `6.94e-18`; objective polymorphism passed;
  objective-weight raw values and weighted sum remained unchanged.

## Fresh clean build and current-source duplicate-objective MPMD (HEAD `026c25c`)

- Configured an empty Release tree at `/tmp/rom_current_clean_c698fc3` with
  linked Neko 1.99.9, JSON-Fortran 9.3.1, ADIOS2 2.11.0, parallel HDF5 2.0.0,
  and OpenMPI. The command completed successfully with the Python MPMD
  runtime dependency available. `cmake --build
  /tmp/rom_current_clean_c698fc3 --target neko-top
  ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS. The separately
  attached closure-list diagnostic target was then built — PASS.
- Fresh binaries passed the repeated same-type closure factory/list
  polymorphism diagnostic, objective polymorphism, objective-weight values
  (`1.523875`, `1.206875`, `0.1528500`, weighted sum `6.515750`), exact BDF1
  adjoint (relative FD error `1.0598e-12`), and transform contract (JVP/VJP
  `3.4694e-18`, separate-module dispatch `6.9389e-18`).
- Relinked the fresh mini executable to `/tmp/rom_current_clean_c698fc3/neko`
  because this repository's example target writes its executable into the
  source example directory even with an out-of-tree build. The source-tree
  ignored executable was restored from the previously isolated
  `/tmp/rom_current_mpmd_duplicate/neko`; no tracked file was changed.
- Fresh-binary 2 Python + 2 Neko CPU MPMD with the duplicate-objective CASE
  completed the FOM, ROM, candidate-validation, and control-finalization
  paths. Log `/tmp/rom_current_clean_c698fc3_mpmd/mpmd.log` has four
  `Normal end.` markers and the controller STOP. `optimization_data.csv`
  contains 23 columns including repeated viscous and Brinkman labels; the
  one-iteration candidate follows the existing failed-validation retention
  policy. Comparing the complete CSV row arrays (including both duplicate
  columns) against `/tmp/rom_current_mpmd_duplicate_2x2_max1/` gives zero
  difference in all 19 non-timing columns across four records.
- This confirms CPU behavior for the objective duplicates against a fresh
  executable. It does not close adaptive mapped-gradient, multi-capability
  closure, full spatial ownership, device/MPI, or broad baseline-equivalence
  requirements.
- Additional diagnostics built and run from the same fresh tree: native
  objective-definition and design-constraint mapping — PASS (three FOM
  definitions; pairing error `7.53226246e-8`); URANS closure owner — PASS
  (full-stress policy error and both projection errors `0`); memory closure
  owner — PASS (fit relative residual `3.88345e-16`); spatial closure owner
  — PASS (both retained-rank fit checks passed).
- Remaining fresh-tree focused checks: time-varying BDF1 closure passed with
  derivative relative error `6.9215e-11`, state-dot error `1.9003e-11`, Taylor
  error `3.2394e-12`, and zero-closure trajectory error `0`; basis ownership
  and same-rank operator-cache invalidation passed; rectangular sensitivity
  correlation/density passed (`r=2`, `e=3`, 3 steps); scalar objective
  equivalence passed with ROM/Neko value error `4.86e-16` and reduced-derivative
  error `1.31e-9`.

## Python closure-list configuration consistency

- Changed the Python canonical resolver to preserve closure instances in CASE
  order instead of converting them into a type-keyed map. Callers now query the
  list by capability/type and retain all same-type configuration entries.
- The Python recovery path deliberately retains its existing compatibility
  limits: it accepts repeated fixed eddy-viscosity entries only when every
  entry sets `include_in_objective=false`; it still rejects mixed closure types,
  repeated fitted/objective-contributing eddy closures, and repeated
  stateful/specialized closures because the stream/recovery path does not own
  per-instance payloads for those cases. Fortran list composition remains the
  authoritative ROM numerical path.
- `PYTHONPATH=scripts/python python3
  tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS (six canonical
  CASE files, repeated fixed entries retain independent `0.1` and `0.2` ratios,
  and unsupported combinations remain rejected).
- `python3 -m py_compile` on the resolver, both recovery callers, and schema
  diagnostic — PASS. No Python state-recovery numerical algorithm changed.

## Equal-space GL staging ownership

- Rebuilt and ran `ROM_rugby_ball_overintegration_ownership_diagnostic` from
  `/tmp/rom_current_clean_c698fc3` against `ROM_low_Re_mini.case`, from the
  example directory required by its relative mesh path — PASS
  (`ROM_OVERINTEGRATION_OWNERSHIP_PASSED`). The test checks velocity/scalar GL
  modes and gradients alias for equal trial/test spaces, and do not alias when
  independent test data are supplied.
- An initial invocation from the repository root failed only because the CASE
  resolves `box.nmsh` relative to the example directory; rerunning in the
  correct directory completed the diagnostic. This verifies GL sharing, but
  does not close the broader GLL/reference/staging ownership review.

## Built-in repeated closure composition through CPU MPMD

- Ran a fresh-build 2 Python + 2 Neko MPMD in
  `/tmp/rom_duplicate_fixed_eddy_mpmd_current/` with two fixed closure entries
  (`ratio=0.1` and `0.2`, both `include_in_objective=false`), then a control in
  `/tmp/rom_single_equivalent_eddy_mpmd_current/` with one fixed entry at
  `ratio=0.3`. Both runs completed with four `Normal end.` markers, controller
  STOP, and four CSV records.
- The CASEs used the same short URANS-POD reference window and the same
  pressure-free `direct_pod` engineering basis fixture, which reports its
  existing continuity-admissibility warning. This is a closure-list and
  residual-assembly equivalence check only, not a scientific validation of
  that basis or an adjoint-gradient check.
- Comparing `optimization_data.csv` row by row across all non-timing columns
  found only six roundoff-level differences, maximum absolute difference
  `6.94e-18`. This exercises repeated built-in closure construction, Python
  CASE resolution, residual summation, and objective exclusion in the
  integrated CPU workflow.

## Restack feature integration on `ROM_REFACTOR_LUNA`

- Integrated source tree: same tracked tree as feature candidate `7b73ea6`
  (tree `af104bba87a6de6b6a25ccfe520b2cb008ddb469`) after cherry-picking the
  independent velocity/scalar POD, deviatoric URANS projection, scaled E:E,
  and projected memory-residual commits. The final tracked source was built
  in the main worktree, not only in the feature worktree.
- `cmake --build build --parallel 8 --target neko-top ROM_low_Re_mini
  ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — PASS. After correcting
  the synthetic `install_constrained_families` call for its new
  `same_family` argument, `cmake --build build --parallel 8 --target
  ROM_rugby_ball_diagnostics` — PASS.
- The current `timevarying_closure_bdf1_diagnostic` exits 0: URANS assembly
  max error `2.7756e-17`, finite-difference gradient error `6.9215e-11`,
  state-dot error `1.9003e-11`, and zero-closure max error `0`.
- Focused diagnostics pass: objective polymorphism; closure-list polymorphism
  with `examples/ROM_low_Re_mini/ROM_low_Re_mini.case`; basis-transform
  tangent/transpose pairing (`3.4694e-18`, separate-module dispatch
  `6.9389e-18`); and basis ownership/cache revision.
- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` passes for six
  examples. `py_compile` passes for the modified recovery/configuration,
  reduced-system diagnostic and plotting scripts.
- Fresh input-only 1 Python + 1 Neko MPMDs using the main-worktree executable
  all complete with four `Normal end.` markers: projected memory residual
  (`/tmp/rom_final_projected_memory_fresh_1456`, objective `1.6658e+01`),
  scaled E:E (`/tmp/rom_final_scaled_ee_1510`, objective `1.6635e+01`,
  effective source `projected_adjoint`, forward scalar/velocity ratio
  `4.337902e-02`), and independent velocity/scalar POD
  (`/tmp/rom_final_independent_ee_1510`, objective `2.2788e+01`). The short
  runs warn that MMA did not converge in one iteration, as configured; this is
  not a numerical failure. A first projected-memory retry was rejected by the
  restart preflight because its copied directory contained previous output;
  the fresh input-only rerun passed.
- These runs verify the imported feature paths on CPU. They do not replace the
  remaining clean final-source 2+2 baseline comparison, broader gradient and
  closure-composition acceptance, or unavailable GPU/HIP verification.

## Clean-build final-source independent-POD MPMD

- Built `ROM_REFACTOR_LUNA` at source `d7db0a8e646e8ccd0bf7bf18461b9c2b17ec80e9`
  from a fresh Release build directory
  `/tmp/neko-top-rom-final-clean-d7db0a8-openmpi5b` using OpenMPI 5.0.9,
  Neko 1.99.9, ADIOS2 2.11, JSON-Fortran 9.3.1, and parallel HDF5 2.0.0.
  Targets `neko-top`, `ROM_low_Re_mini`, `ROM_rugby_ball_diagnostics`, and
  `ROM_rugby_ball_closure_list_polymorphism_diagnostic` built successfully.
  The clean-build objective-polymorphism, transformation-contract,
  operator-cache-revision, time-varying BDF1 closure, and closure-list
  polymorphism diagnostics passed. See the preceding clean-build record for
  commands and numerical errors.
- Ran a fresh 2 Python + 2 Neko CPU MPMD with the clean-built executable and
  the independent velocity/scalar POD CASE in
  `/tmp/rom_final_clean_build_independent_2p2_20261215/`. The matching
  `pod_state_recover.py` driver completed; all four MPI ranks reported
  `Normal end.`. `independent_basis_metadata.json` records independent
  velocity and scalar components for both forward and adjoint bases (rank 2
  each), and separate velocity/scalar reference exports were written. The
  existing one-inner-iteration MMA limit was reached as configured. The
  candidate ROM objective was `2.2793450503971723e+01`, FOM candidate
  objective `2.2761966580115303e+01`; this short run exercises the feature
  handoff and recovery path, not gradient accuracy or baseline equivalence.
- An initial launch paired this `urans_pod` CASE with `urans_pod_state_recover.py`
  and was rejected by the startup type guard before solver computation. The
  rerun with the CASE-matched `pod_state_recover.py` passed. This is a runner
  selection correction, not a source change.
- This adds a final-source 2+2 integrated check for the restack independent
  POD feature. A same-configuration final-source comparison against the
  frozen baseline, other imported feature paths at 2+2 ranks, broader
  scientific gradient coverage, and GPU/HIP execution remain open.

## Explicit rank-local versus already-global reduction contract

- `rom_reduce_buffer` now requires `already_global` from each caller; its
  behavior no longer infers whether to reduce from the selected backend.
  Production callers mark host-local packed contributions for MPI reduction
  and Neko device-kernel results as already global. The latter preserve the
  existing `device_glsc3_many` pointer-table path and avoid a second reduction.
  Test adapters use the same explicit contract.
- Added `ROM_rugby_ball_reduction_contract_diagnostic` to the ROM diagnostic
  aggregate. A fresh incremental Release build of `neko-top` and the complete
  `ROM_rugby_ball_diagnostics` target passed. Direct `mpirun -n 1` and
  `mpirun -n 2` invocations both report
  `ROM reduction communication contract passed`; the test checks a known
  rank-local sum and verifies a replicated already-global value is unchanged.
- The time-varying BDF1 closure diagnostic passes under both one and two CPU
  ranks. Both runs report URANS assembly max error `2.7756e-17`, finite
  difference error `6.9215e-11`, state-dot error `1.9003e-11`, and zero-closure
  error 0. The objective-polymorphism diagnostic also passes after the change.
- After the reduction-scope change, rebuilt `neko-top`, `ROM_low_Re_mini`,
  and the complete diagnostics target, then reran the independent velocity /
  scalar POD case with the newly linked example executable at 2+2 ranks in
  `/tmp/rom_final_clean_build_independent_2p2_aac8eaf/`. All four ranks report
  `Normal end.`; the output records independent variables and separate
  rank-2 forward/adjoint velocity and scalar components. The ROM and FOM
  candidate objectives exactly reproduce the prior clean-build run at
  `2.2793450503971723e+01` and `2.2761966580115303e+01` respectively.
- A separate attempt to run the full CPU spatial assembly regression on the
  1536-element example stopped after 2:29 idle in Neko pressure-preconditioner
  setup, before reaching the assembly checks. It is not counted as a pass or
  numerical failure. Existing CPU one-/two-rank assembly evidence remains in
  the preceding ledger. GPU/HIP/OpenCL execution is unavailable and remains
  unverified; this change makes reduction state explicit but does not add
  backend-specific local device kernels.
- A separate current-versus-`70ed5fd` common-CASE comparison attempt used the
  short 0.05 s canonical URANS fixture and the `aac8eaf` example executable in
  `/tmp/rom_final_common_case_candidate_aac8eaf/`. Neko reached adjoint output
  setup and continued consuming CPU, but produced no further log progress in
  five minutes. It was interrupted before any `Normal end.` marker; the
  baseline run was not started. This comparison is UNVERIFIED, not a numerical
  failure, and does not replace the completed feature MPMD or earlier frozen
  comparisons listed above.
- A closure-free 0.01 s E:E variant of the same comparison was then run at
  `/tmp/rom_final_common_short_candidate_aac8eaf/`; it likewise remained at
  adjoint output setup while consuming CPU and was interrupted after three
  minutes. It is also UNVERIFIED, not a numerical failure; its baseline run was
  not started.

## Duplicate objective state-gradient finite differences

- Extended `objective_weight_diagnostic.f90` to perturb both reduced state
  coordinates at the first state time (covered by both viscous instances) and
  the second state time (covered only by the full-window instance). The
  instances retain separate weights, masks, windows, and quadratic data.
- Rebuilt `ROM_rugby_ball_objective_weight_diagnostic` in the fresh Release
  build at `/tmp/neko-top-rom-final-clean-d7db0a8-openmpi5b` — PASS.
- Rebuilt the complete `ROM_rugby_ball_diagnostics` target in the same build
  tree — PASS.
- Ran the diagnostic with `OMP_NUM_THREADS=1` — PASS. All centered finite
  differences matched the summed running/terminal state gradients within
  `2e-8 * max(1, |gradient|)`; existing raw objective values remain
  `1.523875`, `1.206875`, `0.1528500`, with weighted total `6.515750`.
- `git diff --check` — PASS.

## Restack feature import spot check

- Compared the checked-in restack-side feature history at common ancestor
  `ca42fea` with the feature commits already present on `ROM_REFACTOR_LUNA`:
  independent velocity/scalar POD (`38aa10d`), deviatoric URANS projection
  (`c938fd0`), scaled E:E trial modes (`c883e7d`), projected memory residual
  support (`7b73ea6`), and the Python streamed/reduced-system diagnostics and
  projection/plotting additions (`3a4fca9`). These are integrated on the
  refactor branch; no cherry-pick or history preservation is needed.
- `python3 tests/rom_rugby_ball/rom_case_schema_diagnostic.py` — PASS for six
  examples, including independent POD, scaled E:E, and projected-memory
  settings.
- A direct manufactured Python check of deviatoric viscosity recovery and
  zero-strain handling — PASS. The equivalent pytest module could not be run
  because this environment's Python installation has no `pytest` package; no
  pytest result is claimed.
- End-to-end independent velocity/scalar POD verification at 2+2 CPU MPMD and
  the clean build are recorded above. Scaled E:E and projected memory each
  have current-source 1+1 CPU MPMD evidence in the earlier feature record;
  all feature additions still lack same-configuration frozen-baseline
  comparisons.

## Current-checkout basis representation and revision checks

- Ran `ROM_rugby_ball_overintegration_ownership_diagnostic ROM_low_Re_mini.case`
  from the example directory — PASS. Equal trial/test velocity and scalar
  GL modes/gradients share their pointer tables; independent spaces retain
  separate tables. Neko initialized the 1536-element CPU CASE successfully.
- Ran `ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS. It reports
  the two-mode cross-mass SVD and completes basis ownership and projected-cache
  revision checks, including rank-preserving value changes.
- The first overintegration diagnostic invocation omitted its required CASE
  argument and returned the documented usage error; it is not counted as a
  test result. The subsequent CASE-backed invocation passed.

## Closure-free auxiliary trajectory storage

- Extended `memory_closure_owner_diagnostic.f90` with a zero-closure BDF1
  trajectory assertion: the generic auxiliary-state flag remains false and
  no auxiliary matrix is allocated when no auxiliary rank is requested.
- Rebuilt `ROM_rugby_ball_memory_closure_owner_diagnostic` — PASS.
- The first no-argument invocation stopped at its usage guard. Ran the
  diagnostic with `ROM_low_Re_mini.case` from the example directory — PASS;
  it reports `MEMORY_CLOSURE_OWNER_PASSED`, preserving the existing active
  memory update and exact discrete-adjoint finite-difference check.

## Remove unused reduced forward-Euler path

- Removed `rom_model_t%forward_euler` and its implementation from
  `sources/rom/schemes/rom_model.f90`. A full `sources` and `tests` search
  found no callers; production advances through the concrete BDF1 integrator.
- `git diff --check` and the `forward_euler(` caller search — PASS (no
  remaining declarations or references).
- Rebuilt `neko-top` and the complete `ROM_rugby_ball_diagnostics` target in
  `/tmp/neko-top-rom-final-clean-d7db0a8-openmpi5b` — PASS.
- Reduced exact BDF1 adjoint diagnostic — PASS, relative FD error
  `1.0598e-12`. Time-varying BDF1 closure diagnostic — PASS, assembly error
  `2.7756e-17`, FD error `6.9215e-11`, state-dot error `1.9003e-11`, and
  zero-closure trajectory error 0. Basis/cache revision diagnostic — PASS.
- Rebuilt and ran `memory_closure_owner_diagnostic` with
  `ROM_low_Re_mini.case` after relinking — PASS, including closure-free
  auxiliary-storage absence and active memory forward/adjoint checks.


## Remove unreferenced Euler adjoint path

- Removed the unused `rom_adjoint_euler` routine and public export. A full
  `sources` and `tests` search found no call sites; the production time scheme
  and adjoints use BDF1.
- Rebuilt `neko-top` and `ROM_rugby_ball_diagnostics` in
  `/tmp/neko-top-rom-final-clean-d7db0a8-openmpi5b` — PASS.
- `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` — PASS; relative FD error
  `1.0598e-12`. `ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS.
  `ROM_rugby_ball_objective_polymorphism_diagnostic` — PASS.


## Reduced model coefficient ownership and BDF1 operations

- Made `rom_model_t` coefficient matrices, vectors, dimensions, revision and
  optional quadratic storage private. The integrator and adjoint now use
  model-owned mass action, BDF1 matrix assembly, factor preparation, and
  revision/dimension operations; export asks the model to write H/b/linear/Q.
  Shared CSV formatting is in `rom_numeric_csv`; the metadata and closure
  export remains in `rom_model_export`. No consumer outside `rom_model.f90`
  reads the coefficient members.
- Rebuilt `neko-top` and `ROM_rugby_ball_diagnostics` — PASS in
  `/tmp/neko-top-rom-final-clean-d7db0a8-openmpi5b`.
- `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic` — PASS; relative FD error
  `1.0598e-12`. `ROM_rugby_ball_timevarying_closure_bdf1_diagnostic` — PASS;
  assembly error `2.7756e-17`, gradient FD `6.9215e-11`, state-dot error
  `1.9003e-11`, zero-closure trajectory error 0.
- `ROM_rugby_ball_operator_cache_revision_diagnostic` — PASS, including
  same-rank residual refresh, rank reduction and absent quadratic storage in a
  linearised adjoint. `ROM_rugby_ball_reduced_system_export_diagnostic` — PASS
  using output directory `/tmp/rom_model_private_export_diagnostic_f4a853a`.
- `ROM_rugby_ball_memory_closure_owner_diagnostic ROM_low_Re_mini.case` from
  `/tmp/rom_model_private_memory_diag_f4a853a` — PASS; fitted residual
  `3.88345e-16`, active memory path and closure-free auxiliary storage check.
- Source search confirms no model coefficient access outside `rom_model.f90`;
  `git diff --check` — PASS. No discrete equation or numerical tolerance
  changed. End-to-end MPMD comparison for this package remains to be run.
  `python3 scripts/python/validate_mpmd_runtime.py` — BLOCKED before launch:
  the configured Python at `/scratch/nobis/miniconda3/bin/python3` imports a
  namespace-only `mpi4py` package and fails `from mpi4py import MPI`; related
  pysemtools imports fail for the same missing extension. No MPMD execution is
  claimed for this package.


## Fresh CPU Release build after model ownership change (source `2ae7ebe`)

- Configured a new build directory `/tmp/neko-top-rom-model-private-2ae7ebe-clean`
  with GNU 14.2, OpenMPI 5.0.9, Neko 1.99.9, CPU backend, ADIOS2 2.11,
  JSON Fortran 9.3.1, and HDF5 2.0.0.
- `cmake --build /tmp/neko-top-rom-model-private-2ae7ebe-clean --target
  neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` — PASS from a fresh
  configure/compile.
- Clean-built `ROM_rugby_ball_operator_cache_revision_diagnostic`,
  `ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic`,
  `ROM_rugby_ball_timevarying_closure_bdf1_diagnostic`,
  `ROM_rugby_ball_objective_polymorphism_diagnostic`,
  `ROM_rugby_ball_basis_transform_contract_diagnostic`, and
  `ROM_rugby_ball_reduced_system_export_diagnostic` — PASS. Numeric errors
  remained at `1.0598e-12` (adjoint FD), `6.9215e-11` (time-varying FD),
  `1.9003e-11` (state-dot), `3.4694e-18` (algebraic JVP/VJP), and `6.9389e-18`
  (separate-module transform).
- This is a fresh CPU build plus focused component checks, not a clean-built
  final-source MPMD comparison. The configured Python runtime lacks the
  `mpi4py.MPI` extension as recorded above; MPMD and frozen-baseline checks
  remain open.
- The closure-list and memory-owner diagnostics are separate targets and are
  not dependencies of the diagnostics aggregate. Built both explicitly from
  the clean tree and ran each with `ROM_low_Re_mini.case` — PASS. The closure
  diagnostic reports test-only same-type instance composition; the memory
  owner reports fitted residual `3.88345e-16` and passes its closure-free
  storage check.
- Checked `/usr/bin/python3` as an already-installed alternative. Its
  `mpi4py.MPI` imports, but `pysemtools` is unavailable; the configured
  Miniconda Python has neither the compiled `mpi4py.MPI` module nor working
  pysemtools imports. No available interpreter can run the Python side of the
  MPMD harness without modifying/installing dependencies, so final-source
  MPMD and baseline comparisons remain unverified.


## MPMD runtime preflight correction and final-source retry

- The initial alternate-interpreter search found an environment with NumPy,
  `mpi4py`, and pySEMTools, but `adios2` resolved only to an inaccessible
  namespace package. `validate_mpmd_runtime.py` previously checked
  `import adios2.bindings`, which accepted that false positive. The preflight
  now imports the required `ADIOS` binding and `is_built_with_mpi`; a
  namespace-only or serial ADIOS Python package fails before launch.
- The Python 3.11.7 runtime
  `/scratch/nobis/miniconda3/.conda/envs/tpython3-3.11.7/bin/python` now
  correctly fails preflight because `ADIOS` cannot be imported from its
  namespace-only binding. It had reported success before this correction.
- The pySEMTools Python 3.10 environment reports OpenMPI 5.0.9, but the
  available ADIOS2 2.10 extension requires unavailable `libhdf5_serial.so.103`
  and incompatible C++ runtime symbols. It also fails preflight.
- Retried the 2+2 repeated-objective MPMD from a fresh input-only copy using
  the Python 3.11.7 environment and current final executable. The helper
  selected `/usr/bin/mpirun` OpenMPI 5.0.7 while the Neko executable links
  OpenMPI 5.0.9; `mpirun` segfaulted before solver startup. This run is a
  failed environment attempt and is not numerical evidence. A valid matching
  Python ADIOS2/MPI runtime and launcher are still required for final-source
  MPMD and frozen-baseline comparisons.


## Separate basis transformation contract from built-in implementations

- Reduced `rom_basis_transform.f90` to the abstract transformation contract
  and shared design/velocity-column operations. Moved all existing none,
  algebraic, projected and vector-potential concrete types and their unchanged
  numerical procedures into `rom_builtin_basis_transforms.f90`. The factory
  imports these built-ins separately. Concrete type definitions are no longer
  exported by the abstract module; tests that inspect vector-potential state
  now import the built-in implementation module explicitly.
- A procedure-body comparison between the pre-change source at `2ae7ebe` and
  the two final modules confirms all 16 moved concrete procedures are
  byte-identical. No transform equations or compatibility conditions changed.
- `rom_basis_t` and all transform dispatch call sites continue to use only
  `rom_basis_transform_t`; the manufactured test-only transform remains in its
  own module. A future transform can implement the base contract in a new
  module and add only factory registration, with no edit to existing concrete
  types or the basis owner.
- CPU Release build of `neko-top`, `ROM_low_Re_mini` and the complete
  `ROM_rugby_ball_diagnostics` target in
  `/tmp/neko-top-rom-model-private-2ae7ebe-clean` — PASS.
- `ROM_rugby_ball_basis_transform_contract_diagnostic` — PASS; algebraic
  JVP/VJP relative error `3.4694e-18`, separate-module transform error
  `6.9389e-18`. Rebuilt and ran
  `ROM_rugby_ball_vector_potential_manufactured_diagnostic ROM_low_Re_mini.case`
  — PASS; runtime reference and pullback errors both `0.0`, with the existing
  Poisson/curl diagnostics unchanged. The projected runtime directional test
  retains its existing initialization convergence limitation; this package
  did not attempt to alter that numerical method.


## Clean integrated build after transformation split (Fortran source `c08ab10`)

- Configured an empty CPU Release build at
  `/tmp/neko-top-rom-final-c08ab10-clean`, using GNU 14.2, OpenMPI 5.0.9
  wrappers, Neko 1.99.9, ADIOS2 2.11.0, JSON-Fortran 9.3.1 and parallel HDF5
  2.0.0. The Python-only preflight change at `36bbad5` does not affect the
  built Fortran source.
- Built `neko-top`, `ROM_low_Re_mini`, the full
  `ROM_rugby_ball_diagnostics` target, plus separate closure-list, memory-owner
  and vector-potential manufactured diagnostic targets — PASS from the clean
  configure/build.
- Clean-built transform contract — PASS, algebraic JVP/VJP `3.4694e-18`,
  separate-module transform `6.9389e-18`. Clean-built cache-revision — PASS.
  Exact BDF1 adjoint finite-difference relative error `1.0598e-12`.
- Time-varying BDF1 closure diagnostic — PASS: assembly `2.7756e-17`,
  finite-difference `6.9215e-11`, state-dot `1.9003e-11`, Taylor remainder
  `3.2394e-12` at the smallest step, and zero-closure trajectory error 0.
- Test-only closure-list polymorphism — PASS. Memory closure owner — PASS,
  fitted residual `3.88345e-16`, including no auxiliary storage without an
  active auxiliary closure. Vector-potential manufactured diagnostic — PASS,
  runtime reference and pullback errors both 0.0; the existing manufactured
  Poisson/curl diagnostics are unchanged.
- This clean CPU build and focused checks are not a successful final-source
  MPMD run. The available Python/ADIOS/MPI combinations and the failed launcher
  attempt are detailed above; MPMD and frozen-baseline comparisons remain
  unverified.

## Rank-local GPU ROM contractions and packed MPI reductions (2026-12-15)

Neko-TOP commit `76a063c26eb2572723132078ddd4d0adcfc6a0fa` now requests
rank-local results from Neko device contractions and uses the existing packed
MPI reductions consistently for operator, basis, and objective assembly.
Linked Neko commit `4597eb8cf72f4ad88284cdd23637303277300874` adds an optional
`global` argument to `device_glsc2`, `device_glsc3`, and `device_glsc3_many`;
its default remains global for source compatibility. CUDA and HIP local modes
reuse the existing device `xp` reduction kernels and avoid communicator/global
reductions. Batched contractions transfer their results to host once per batch.
No numerical method or physical weighting changed.

CUDA verification ran on an NVIDIA GeForce RTX 3060, driver 550.163, CUDA
12.4, with `prepare.env` sourced and Neko's CUDA `dp`, `sm_80` build. The
operator diagnostic compared the frozen legacy assembly path against packed
assembly at one and two MPI ranks (331,776 and 165,888 local points), with
predeclared tolerance `5e-13`. Maximum relative Petrov convection errors were
`1.3249985904313247e-14` (one rank, before and after), `4.7208110975865156e-15`
(two ranks before), and `4.7397934884044600e-15` (two ranks after). Other
operator comparisons were at roundoff scale. Logs:
`/tmp/rom-gpu-before-operator-n1.log`,
`/tmp/rom-gpu-before-operator-n2.log`,
`/tmp/rom-gpu-after-operator-n1.log`, and
`/tmp/rom-gpu-after-operator-n2.log`.

Five-repeat assembly timings (mean seconds, before -> after):

| Ranks | Mass | Diffusion | Brinkman | Convection | Scalar transport |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.01108138 -> 0.01107814 | 0.03178838 -> 0.03156572 | 0.02143165 -> 0.02131881 | 0.04474201 -> 0.04460166 | 0.06017306 -> 0.05917636 |
| 2 | 0.01081404 -> 0.01039685 | 0.03406442 -> 0.03297110 | 0.02563112 -> 0.02563217 | 0.04463635 -> 0.04434433 | 0.06330366 -> 0.06253762 |

These focused measurements show no material assembly regression; timing
variability is of comparable scale to the changes. The test adapter now
initializes device vectors through `vector_cfill`, and its host-only oracle
explicitly performs the MPI reduction. An independent source review found no
blocking findings and confirmed caller coverage and CUDA/HIP signature parity.

CPU verification status: UNVERIFIED pending an isolated CPU build against the
same linked Neko source revision. HIP compile/runtime status: UNVERIFIED; source
parity was reviewed, but this machine has no HIP toolchain/device. Broader
frozen, projected, and exact-adjoint workflows are outside this focused
operator diagnostic.

The linked Neko source was also configured as CPU in an isolated worktree at
`4597eb8cf72f4ad88284cdd23637303277300874` and installed under
`/tmp/neko-ranklocal-cpu-install`; optional ADIOS2 was disabled for this
focused build after its C++ library link failed with unresolved C++ ABI
symbols. Neko-TOP then configured against that CPU install and built both
`ROM_rugby_ball_reduction_contract_diagnostic` and
`ROM_rugby_ball_cpu_assembly_regression_diagnostic` in
`/tmp/neko-top-cpu-after`. The one- and two-rank reduction contract passed.
The CPU operator comparison passed at `5e-13`: maximum relative Petrov
convection error was `1.3249985904313247e-14` (one rank) and
`4.7397934884044600e-15` (two ranks); all other operator errors were at
roundoff scale. Logs are `/tmp/rom-cpu-after-reduction-n{1,2}.log` and
`/tmp/rom-cpu-after-assembly-n{1,2}.log`. This verifies the default CPU API
path at the same linked Neko source revision. The isolated first Neko configure
with ADIOS2 enabled failed only at final link due to unresolved ADIOS2/C++ ABI
symbols; no ADIOS2 files or environment were modified.

## POD–ROM trajectory diagnostics (2026-12-15)

Implemented an opt-in `rom.output.trajectory_diagnostics.enabled` path. It
reuses the existing active physical basis/weight/lift shards and the existing
Python POD factors for exact original-to-active overlap products. The URANS
path reuses its pre-existing unprocessed family mode shards rather than writing
a second spatial mode export. POD-to-ROM maps are solved coordinate maps;
`*_mass_weighted_overlap.csv` contains the raw overlap. Forward lift offset
files distinguish raw `d_f` from `G_f^{-1}d_f`. Adjoint POD times are mapped from
the actual streamed adjoint solver clock as `T_FOM - t_adjoint`; coefficient
rows remain associated with their saved times. The scale `1/T_FOM` comes from
the accumulated FOM runtime passed from `problem_t`.

Verification on the NVIDIA GeForce RTX 3060 (CUDA 12.4, driver 550.163.01,
Neko accelerator backend CUDA), with `prepare.env` and the configured pySEMTools
environment:

- CUDA `neko-top` and `ROM_low_Re_mini` builds — PASS.
- `scripts.python.test_rom_trajectory_diagnostics` — PASS, 8 tests covering
  nonorthogonal projection, affine lift differences, sign/permutation/rotation
  invariance, projection orthogonality, error decomposition, non-composable
  truncated overlap maps, physical adjoint time mapping, and a synthetic
  rank-local two-family export.
- `tests/rom_rugby_ball/rom_case_parser_diagnostic.py` — PASS.
- Short 2-Python + 2-Neko rank MPMD runs with diagnostics disabled and enabled
  (`ROM_low_Re_mini`, E:E, URANS closure, 0.2 s, one optimizer iteration) — both
  completed. For the common inner-000 trajectory, reconstructed physical
  forward and adjoint fields differed by at most `5.45e-12` and `1.13e-10`.
  The ROM objective differed by `3.55e-15`; scalar mixing matched exactly and
  viscous/Brinkman terms differed by `1.39e-17`. Exported sensitivity fields
  matched exactly; updated designs differed by at most `1.43e-14`. URANS
  closure diagnostics differed by at most `1.08e-15` (velocity) and
  `3.34e-16` (scalar). The active 12-mode trial subspaces have principal
  correlations in `[0.9999999999999994, 1.0000000000000002]`. Raw ROM
  coefficients differ because independent POD runs can choose different mode
  signs, as expected; the physical fields and objectives remain invariant.
- Running `pod_state_recover_tools.py` on the enabled run — PASS; 12-dimensional
  active E:E spaces, 4 forward POD snapshots and 40 adjoint POD snapshots were
  projected. The maximum forward representation error was 0; the adjoint
  maximum was `3.38e-7`. Gram matrices were positive definite (minimum
  eigenvalue `2.92e-1`). The URANS `.npy` shard fallback was exercised after
  moving the duplicate test `.npz` inputs aside. The plotting script generated
  `trajectory_diagnostics_inner_000.png` successfully.

The intentionally short run emitted the existing full-order validation
warning, so this is diagnostics-path and enabled/disabled invariance evidence,
not a scientific validation pass. Only E:E was integrated here; F:F, F:A, F:E,
independent velocity/scalar recovery, adaptive-basis revisions, and differing
POD/ROM lift sources remain unverified. The diagnostic parser explicitly
requires coupled POD variables; `basis.variables=independent` diagnostics are
not implemented. F:F without an adjoint POD is reported unavailable rather
than synthesized. The current supported ROM state recovery
uses the same configured case lift on both paths; the affine projection helper
was checked with distinct manufactured lifts. HIP remains untested. Logs and
outputs are under `/tmp/rom-traj-disabled-20261215` and
`/tmp/rom-traj-enabled-final-20261215`.

## MPMD Python runtime recheck with the configured environment (2026-12-15)

After sourcing `prepare.env`, the repository MPMD helper added the matching
ADIOS2 library path and the Python runtime preflight passed. Command:
`set -a; source ./prepare.env; set +a; source scripts/mpmd_run_helpers.sh; mpmd_configure_local_runtime "$PWD"; mpmd_validate_python_runtime "$PWD"; mpmd_validate_neko_adios2`. It selected the configured pySEMTools Python 3.10, imported MPI-enabled ADIOS2 bindings and pySEMTools, and confirmed the linked Neko build includes ADIOS2. A direct validator call without the helper's library-path setup failed to locate `libadios2_core_mpi.so.2.11`; that is not a failure of the configured MPMD path. A new final-source MPMD run has not yet been performed.

## Additional formulation probes (2026-12-15)

An F:F URANS mini-case retry passed Python recovery and then stopped in the
existing `rom_basis_reader` check with `ROM basis rows do not match local
velocity fields`; this is not evidence about the diagnostic projection. A
separate-POD F:A short run stopped in the existing objective-window warning
formatter (`sources/problem/problem.f90:594`, Fortran `End of record`) because
the shortened run did not sample the Scalar Mixing objective. Neither
configuration is marked verified. These probes are under
`/tmp/rom-traj-FF-retry-20261215` and `/tmp/rom-traj-FA-pod-20261215`.

The URANS diagnostic coefficient writer now creates `rom_output/outer_NNN`
before writing its optional coefficient CSVs, since that directory may not
exist when those are the first diagnostic artifacts. This does not alter POD
processing or the ROM basis.

## Truncated forward ROM state for adjoint evaluation (2026-12-16)

Added `optimization.solver.rom.adjoint.forward_state_modes`; zero (default)
retains full-rank behavior. A positive value builds an adjoint-only copy of the
stored reduced trajectory, retaining the leading active forward coordinates
and zeroing the suffix. Exact and projected BDF1 adjoints, residual sensitivity
correlations, adaptive mode pullback, and objective forcing/state-dependent
sensitivity moments use this view. The forward integration and its reported
objective scalar/log remain full rank. The sensitivity is intentionally an
approximation to the full-trajectory ROM objective gradient when truncation is
active.

Verification used the CUDA-configured `ROM_low_Re_mini` executable (NVIDIA
GeForce RTX 3060, CUDA 12.4) and matching pySEMTools Python 3.10/ADIOS2 runtime.
The paired 2-Python + 2-Neko E:E URANS-POD runs used a 0.2 s case and one
optimizer iteration. The full-rank case completed with four `Normal end`
markers. A final-binary case with `adjoint.forward_state_modes=4` also completed
with four markers and logged `ROM adjoint forward-state truncation=4/12`.
Their initial ROM objective values match exactly at the CSV precision
(`1.9981304800397652e+01`); after the resulting adjoint sensitivities update the
design, candidate objective values differ (`1.9308680906359420e+01` full rank,
`1.9680559521586808e+01` truncated). The full-rank initial objective and
trajectory remain the untruncated forward ROM evaluation. Runs:
`/tmp/rom-adjoint-state-full-20261216` and
`/tmp/rom-adjoint-state-truncated-final-20261216`.

The CUDA build of `neko-top` and `ROM_low_Re_mini` passes. Focused Python
configuration/projection tests pass 9/9, including positive, negative, boolean,
and non-integer truncation-rank configuration checks. Only the E:E URANS-POD
integrated path was exercised; F:F, F:A, F:E and adaptive-basis integration
remain unverified. HIP remains unavailable and untested.

## GPU reductions against unmodified Neko (2026-12-17)

Replaced Neko's private `global=.false.` reduction arguments with its pre-existing
rank-local `device_vlsc3` API for individual contractions. Two-vector products
use a scratch-registry vector filled with ones. For batched local products,
Neko-TOP's existing CUDA/HIP extension layer now provides a local batch kernel:
it returns all mode contractions in one device-to-host transfer without MPI.
Operation-scoped pointer tables are uploaded once and reused; packed coefficient
buffers still use one Neko-TOP MPI reduction. This avoids both the globally
reducing Neko batch routine and per-mode scalar synchronization.

Verification:

- Built unmodified Neko parent `4597eb8^` (revision
  `445b58032f946ff39eb0aea00192ff8e89da17b7` at the time of this check) from an isolated `/tmp` source archive,
  installed under `/tmp/neko-unmodified-install`, then configured and built
  Neko-TOP `neko-top` plus `ROM_rugby_ball_cpu_assembly_regression_diagnostic`
  against that CPU install. Both builds exited 0. No external dependency files
  in the checkout were changed; the pre-existing modification to
  `external/neko/src/io/data_streamer.F90` was left untouched.
- CUDA build against the current linked Neko built the ROM library and assembly
  diagnostic. On an RTX 3060, the one-rank and two-rank packed-vs-legacy
  assembly diagnostics passed at the `5e-13` tolerance. Largest relative
  Petrov-convection errors were `1.3249985904313247e-14` (one rank) and
  `4.7397934884044600e-15`
  (two ranks); all other reported errors were at roundoff scale. The fixture
  covers 331,776 global GLL points, 165,888 local points on two ranks. Logs:
  `/tmp/rom-gpu-local-batch-final-n1.log` and
  `/tmp/rom-gpu-local-batch-final-n2.log`.
- The assembly diagnostic also passed against unmodified CPU Neko at one rank;
  log: `/tmp/rom-cpu-unmodified-batch-final.log`. The complete synthetic CPU
  objective algebra diagnostic passed at
  `/tmp/rom-cpu-unmodified-objective-batch-final.log`.
- The CUDA objective-algebra diagnostic passed its Brinkman objective value
  comparison (which includes the two-vector constant term), then failed later
  at its Brinkman density finite-difference check. The full diagnostic passes
  with the unmodified CPU Neko build; GPU density-FD behavior is not established
  by this reduction fix. CUDA log:
  `/tmp/rom-gpu-objective-batch-final.log`.
- `git diff --check` passes. HIP/LUMI compilation and runtime are unavailable in
  this environment. The implementation has a HIP kernel matching the tested
  CUDA kernel and uses Neko's HIP-enabled `device_vlsc3` for scalar contractions;
  HIP remains **UNVERIFIED**.
- An additional combined build command that also requested `rom_model_smoke`
  failed while compiling that unrelated fixture: it imports missing
  `rom_bdf1_closure_t` and accesses private `rom_model_t%revision`. The library
  and both focused reduction/objective diagnostics build successfully against
  unmodified Neko; this pre-existing smoke-fixture mismatch is not repaired here.

The performance CSV now labels these counters `device_local_contraction_*` and
keeps host MPI collectives in the separate `host_collective_*` columns. Device
elements count points contracted and result bytes count values returned to the
host, not a purported MPI payload. The version selector keeps prior CSV headers
intact and chooses the next available performance-log filename for the updated
header.
