# ROM refactor progress ledger

## Active specification checklist

Authoritative requirements: [`FINAL_ARCHITECTURAL_REFACTOR.md`](FINAL_ARCHITECTURAL_REFACTOR.md). Status reflects the actual live source; items remain open until the architectural outcome and required verification are both demonstrated.

- [ ] §§2–3, 8–10: Initialized FOM objective definitions construct a factory-created polymorphic adapter list owned by `rom_problem_t`; duplicate same-kind instances, independent weights/windows/masks/reduced coefficients and lazy per-instance workspaces are supported. Weights and time windows now live on each adapter; trajectory evaluation, moment preparation and calibration-window aggregation consume per-instance values, and continuation synchronization updates weights from initialized FOM definitions. Test-only objective attachment, weighted duplicate values, objective algebra, exact/projected sensitivity correlation, and scalar FOM/ROM value/derivative checks pass. The three concrete adapters override initialization from `objective_rom_definition_t`; the central `configure_from_definition` kind switch is removed. `rom_objective_list_t` now builds from the initialized Neko-TOP objective definitions without reparsing CASE paths; the internally appended augmented-Lagrangian term is tagged as auxiliary and omitted, while unsupported user objectives remain a compatibility error. Reduced assembly, trajectory value/state-gradient evaluation, adaptive basis cotangent accumulation and time-moment preparation dispatch through concrete objective overrides, reusing shared quadratic/spatial kernels. Direct design density has a Brinkman implementation and explicit viscous/scalar no-op operations. Scalar mixing reduced-operator cache key, eligibility, hit tracking, and invalidation now live in the scalar objective's cache owner and dispatch through its objective instance; cache revision/lifecycle, objective algebra/weighting/polymorphism and rectangular sensitivity diagnostics pass after the change. Brinkman direct design-density spatial contraction now lives in the Brinkman adapter and reuses vector and scratch kernels; its direct cost moments are accumulated by the shared objective trajectory path. The dedicated `objective_definition_diagnostic` builds and passes with the mini CASE using initialized FOM definitions and the ROM polymorphic list. It verifies independently initialized weights/windows, lazy workspace ownership, and that Neko-TOP design-only constraint values/raw mapped gradients remain identical before and after ROM initialization. It now constructs a native volume constraint with a RAMP mapping and the same optimization-domain mask as the Brinkman design; the mass-weighted mapped sensitivity direction pairs with central FD at `5.10204089` versus `5.10204082` (absolute error `7.53e-8`). This checks the native mapped constraint chain rule, not the full optimizer's candidate-gradient comparison. The first unmodified CASE run blocked in external ADIOS SST because no MPMD reader was active; the focused diagnostic uses checkpoint recovery and an empty closure list while preserving objectives. Objective adapters own independent masks/domain measures, weights, time windows and reduced quadratic data including rectangular test-by-trial terms. Viscous/Brinkman temporal cotangent moments and Brinkman direct-design moments live on their adapters; scalar has no unrelated cotangent workspace. Objective-specific numerical assembly/evaluation formulas remain ordinary module procedures and objective assembly no longer receives the governing operator container. The objective list owns logging, cache lifecycle, scalar-state and basis-cotangent dispatch; the general sensitivity driver does not enumerate scientific objectives. **OPEN:** independent ownership of remaining per-kind storage/sensitivity operations; adaptive-cotangent end-to-end evidence. The two-rank manufactured adaptive diagnostic was rerun with viscous and Brinkman objectives independently; both showed stable FD values across the existing step sweep but failed mapped-chi pairing (viscous FD `2.7228e-6` vs analytic `1.8108e-6`; Brinkman FD `6.7654e-5` vs analytic `6.8200e-5`). An exploratory symmetric-quadratic factor change did not repair the check and was reverted; tolerances and reference tests were unchanged. Adaptive differentiation remains a reproduced numerical failure requiring further diagnosis, not an accepted result.
- [ ] §4: closure instances are list-owned and constructed from the canonical CASE array through a separate factory; the list aggregates capabilities, validates configured instances, and dispatches fixed residual contributions. `rom_problem_t` stores abstract auxiliary-state, objective-contribution and time-varying interfaces; fit/calibration, streamed reference reception, spatial fitting and URANS export data use list operations. Manufactured closure attachment and generic calibration dispatch tests pass. A 2+2 CPU MPMD run using ordinary streamed POD and fitted eddy viscosity completed calibration (`ratio=15.2014`, relative fit error `0.724902`), candidate validation and optimizer shutdown; this is plumbing evidence on the direct-POD E:E engineering fixture, not a scientific baseline comparison. URANS owner/adjoint checks pass. The list derives compatibility from active capabilities, and optimizer policy uses generic traits. The default history depth is now contributed by active closure capabilities rather than a `rom_config` enumeration of `urans`, `memory`, and `spatial`; explicit CASE depth still takes precedence, with existing depth 1 for those closure capabilities and depth 3 when none is required. Memory, URANS, spatial owner, schema, and native objective/constraint reuse diagnostics pass after this change. Memory history, streamed URANS operations and spatial POD fit dispatch use specialized capabilities. Closure diagnostic columns are exported from list-provided headers/values. Capability lookup now ignores inactive instances and validation rejects multiple active auxiliary-state, time-varying, or objective-contribution instances before the single-instance BDF1/adjoint interfaces can silently drop later list entries; a manufactured duplicate objective-capability diagnostic passes the cardinality check. Linear operator contributions remain list-aggregated. This is an explicit current composition limit, not implementation of multiple auxiliary/time-varying closure composition. The reduced-model exporter now delegates auxiliary runtime serialization through the auxiliary-state capability; its generic metadata no longer writes memory-specific keys, and the memory owner writes the existing `memory_D.csv`/`memory_indices.csv` files plus a closure-owned `auxiliary_state.json`. The focused exporter diagnostic verifies those outputs and a no-auxiliary export produces no auxiliary file or metadata entry. The separate problem metadata exporter now borrows the active auxiliary-state capability and delegates auxiliary files to the closure owner; it no longer extracts memory matrices or writes memory-specific JSON fields. The full CPU build and reduced-system exporter diagnostic pass after this source change. An end-to-end problem-level export containing an active auxiliary closure has not yet been rerun, so that exact output path remains unverified. `neko-top`, full diagnostics aggregate, spatial closure owner and reduced-system exporter diagnostics pass. **OPEN:** eddy molecular/modelled objective subcomponent columns are not yet generic; further fit-capable closure composition remains unverified; the problem-level auxiliary export path still needs an end-to-end active-closure metadata check. The earlier final-source mini MPMD emitted eight JSON metadata files and all parsed successfully, which verifies syntax but not component-driven metadata ownership. A fresh 80-step 2+2 CPU MPMD on the current executable completed reference FOM forward/adjoint, URANS-POD recovery, one ROM inner step, and candidate FOM validation; `rom_validation.csv` records `validation_checked=T`, `validation_passed=T`, and `candidate_kept=T`, while `optimization_data.csv` reports `validated`. All three generated reduced-system JSON files parsed, with no auxiliary-state or memory-specific metadata for the active time-varying URANS closure. This validates integrated CPU output and the existing candidate policy, but does not exercise active auxiliary-state export or compare against a frozen baseline. A prior 20-step scratch attempt correctly failed because `i_stream=80` produced no adjoint snapshots; it was rerun with 80 steps without changing source settings.
- [ ] §5: BDF1, exact adjoint and reduced-system export now consume abstract auxiliary-state/time-varying capabilities; trajectory storage is generic. Empty closure lists omit auxiliary storage and optional closure arguments in forward/export/adjoint calls. Memory adjoint FD error `1.0598e-12`; URANS derivative FD error `6.9215e-11`; zero-closure max error `0`. A 2+2-rank CPU MPMD run with `state_recovery.type=urans_pod` and `closures=[]` completed window-mean recovery, ROM adjoint and one-iteration optimization (`closures=none`); this is protocol/smoke evidence, not a frozen-baseline comparison. Existing memory/URANS composition restrictions remain. **PARTIAL**
- [x] §5: linearised adjoint represents absent quadratic terms without cubic zero storage; model residual/Jacobian and exporter handle absence. CPU build and operator/cache diagnostic pass on this source. **COMPLETE**
- [ ] §§6–7: transformation application, complete velocity-column preparation, tangent/transpose and pullback dispatch through type-bound operations; concrete `select type` branches on transformation objects are absent (fluid type checks remain for native solver APIs). Runtime construction now lives in a separate factory module, so a new transformation can be defined in its own module and registered without changing existing concrete methods. General basis/problem/sensitivity orchestration no longer compares the selected transform name to `vector_potential`; workspace and diagnostic requirements come from transform capabilities, and adaptive reference setup is delegated polymorphically with the native fluid passed to the transform owner. A test-only transform implemented in a separate module overrides the public mathematical actions and passes through the same abstract contract (JVP/VJP relative error `6.9389e-18`) without editing existing concrete transforms. Algebraic JVP/VJP contract diagnostic passes (relative error `3.4694e-18`); capability selection checks for algebraic, none and vector-potential pass. The vector-potential manufactured diagnostic now builds after correcting its factory import to the current factory module and exits 0 on the mini CASE; it reports runtime reference and pullback errors of zero, while its curl reconstruction/gauge indicators remain nonzero. The projected cotangent diagnostic was attempted but remained CPU-bound in adjoint-fluid initialization for 5 minutes without reaching its probes; it was stopped, and projected runtime pairing remains UNVERIFIED. Identical trial/test GL modes and gradients share storage under the basis owner's equal-space decision; CASE-backed alias/separation/lifecycle diagnostic passes. Basis host dictionary staging is explicitly released after forward/objective/backward work while active GLL vectors, gradients, rank and provenance remain; the operator-cache diagnostic verifies staging release preserves active vectors. Remaining projection/recycling provenance and complete copy review are open. Projected transform runtime pairing and full candidate runtime remain unverified. **PARTIAL**
- [ ] §§11–13: canonical configuration ownership and listed defects corrected; optimizer, diagnostics and output are partially component-driven; public interfaces and configuration ownership remain open. `petrov_galerkin` and obsolete regular-forward paths are removed while the constrained-enriched test-space path remains. Canonical schema/parser diagnostics pass. Evaluation results and optimizer objective handling use named collections; objective headers/values and closure headers/values drive inner diagnostic CSV columns. At `611c1a4`, optimizer and audit output obtain ordered functional headers/values from the FOM and ROM functional lists, verify matching count/order, and remove scalar-mixing-specific performance output; the test-only two-instance objective polymorphism diagnostic passes. Commit `af69b03` makes optimizer history write the ordered constraint vector with generated `constraint_N` columns, using native problem values for outer records and the MMA vector for inner records; volume-specific log lookup was removed. The inner objective CSV no longer calls its constraint `volume_constraint`: it receives the complete vector and writes generated `constraint_N` headers/values. `ROM_rugby_ball_objective_definition_diagnostic` writes a manufactured two-constraint row and asserts both columns/values and absence of the old hardcoded label. CPU build of `neko-top` and `ROM_rugby_ball_diagnostics`, objective polymorphism diagnostic, and a fresh 2+2 CPU closure-free URANS-POD optimizer smoke passed; `optimization_data.csv` had 19 fields on its header and each of four records, including the native dummy constraint row. `rom_validation.csv` reports `validation_checked=F`; the MPMD is output-path evidence only. The problem export delegates active auxiliary serialization to closure owners and no longer writes memory-specific metadata; active auxiliary problem-level export remains unverified after three isolated fixture incompatibilities. The optimizer consumes ordered objective-log headers and values through the `rom_problem_t` facade, while `rom_optimizer_step` remains large and concrete objective configuration remains partly centralized. **OPEN**
- [ ] §14: packed assembly calls are named/documented as contributions, not “local” contractions. Linked Neko source confirms host `glsc2/glsc3` are global reductions, host `vlsc2/vlsc3` are local, device `glsc2/glsc3` reduce, and `device_vlsc3` is local for HIP/CUDA but routes through global OpenCL kernels; no device-local pair contraction exists. Thus ROM host loops are rank-local and packed once, while device scalar contractions are globally reduced and the packed reducer skips another collective. A backend-uniform contract needs a correct local device pair kernel (and OpenCL implementation); replacing with global Neko contractions or forcing device-to-host copies would add collectives or alter performance/ownership without equivalent evidence. CPU-focused assembly evidence remains passing; GPU/HIP/OpenCL execution is UNVERIFIED. **OPEN, technical dependency precisely identified**
- [ ] §§16–17: final acceptance and numerical evidence remain incomplete. Earlier frozen/final CPU comparisons are recorded in the ledger, but a final-source frozen comparison after the latest objective/lifecycle/export changes is still required. A fresh clean CPU build passed for `neko-top`, `ROM_low_Re_mini`, `ROM_rugby_ball_diagnostics`, and `ROM_rugby_ball_reduced_system_export_diagnostic`. Against those binaries, objective algebra, weighted objective, test-only objective polymorphism, basis/cache revision, transform JVP/VJP (`3.4694e-18`; separate-module test `6.9389e-18`), reduced BDF1 exact-adjoint FD (`1.0598e-12`), time-varying closure FD (`6.9215e-11`), rectangular sensitivity correlation/density, native objective definition/constraint (`NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED 3`), exporter and Python schema/parser diagnostics pass. The CASE-backed native mapped-volume sensitivity diagnostic now also passes mass-weighted central FD with error `7.53e-8`, and confirms values/raw gradients are unchanged by ROM initialization. The optimizer history writer also passed a fresh 2+2 CPU closure-free URANS-POD MPMD: four Neko `Normal end` markers, optimizer STOP after one update, aligned CSV columns/rows, and `validation_checked=F`. A subsequent current-source 80-step 2+2 CPU URANS-POD run completed the full one-update optimizer lifecycle with candidate validation enabled and passed (`validation_checked=T`, `validation_passed=T`, status `validated`); three output metadata files parsed as JSON. This is final-source integration evidence, not a frozen-baseline comparison. This verifies the changed output path only, not scientific equivalence. A separate initial attempt using a copied optimizer checkpoint exited after writing valid rows because the fixture checkpoint already existed and overwrite was false; the fresh run used an empty temporary checkpoint directory. Earlier 2+2 CPU MPMD after dictionary staging/objective/export updates completed two outer steps with six `Normal end` markers and STOP; both candidates failed configured full-order validation and were retained under policy, and the optimizer reported nonconvergence at the deliberately limited two-iteration setting. This is workflow/lifecycle smoke only, not a baseline comparison or successful candidate validation. The closure-capability-guard MPMD ran closure-free URANS-POD and reported convergence, but `rom_validation.csv` recorded `validation_checked=F`; it repeated the direct-POD continuity/admissibility warning. The temporary initial launch attempts failed environment validation before simulation because Conda resolved an inaccessible `/home/mech/.condarc`; the successful runs used documented MPI/ADIOS2/pySEMTools paths directly without changing user config. Adaptive cotangent end-to-end, optimizer-level mapped-constraint validation, final-source frozen comparison, successful candidate validation and device execution remain open. **OPEN**
- [ ] §19: final design-review questions answered against final source with exact limitations, source references and test evidence. **OPEN**

First implementation package (ACTIVE, partial): native objective descriptors supply resolved settings; a polymorphic adapter list/factory own independently configured instances; a manufactured duplicate-viscous case checks independent weights, windows, masks/domains, reduced forms, and values. The quadratic base dispatches trajectory evaluation and objective direct/adaptive sensitivities. CPU app and diagnostics aggregate build, weighted duplicate-instance diagnostic, exact/projected sensitivity diagnostic, objective algebra diagnostic, and scalar FOM/ROM value/derivative comparison pass. Remaining work includes further localizing objective-specific assembly and sensitivity behavior, completing mapped constraint/adaptive-cotangent verification, and integrated acceptance coverage. Preserve all unrelated untracked assets.

Functional assembly progress: fixed viscous and scalar-mixing reduced quadratic coefficients are now allocated, assembled, evaluated and released by the functional owner instead of `rom_operators_t`; inactive forms have no allocations. Functional coefficient test APIs support focused diagnostics. General candidate Brinkman objective blocks, static kind flags/value columns, sensitivity and optimizer branches remain, and the owner is not yet a polymorphic list.

Configuration defect evidence: fixed eddy viscosity accepts the independent `include_in_objective` option in both Python and Fortran canonical CASE validation, retaining the existing default. The Python schema diagnostic passes. `ROM_rugby_ball_urans_closure_owner_diagnostic` now checks both true and false fixed-mode settings and passes when run from `examples/ROM_low_Re_mini` with its CASE argument.

URANS recovery correction: `state_recovery.type=urans_pod` selects the existing window-averaged URANS-POD algorithm even when the ROM closure list is empty; transport field handoff remains conditional on active closure capabilities. Python parser tests and the closure-free MPMD smoke verify this distinction.

URANS lift configuration detects the `urans` closure in the canonical list when recovery initializes the lift without a resolved optimizer closure instance. The obsolete single-entry mode path is gone; the case-backed closure-owner diagnostic calls lift initialization without an explicit mode and passes. `rom_state_recover.py` selects window-averaged URANS-POD recovery from `state_recovery.type` independently of closure activation, while the streamer conditionally emits closure tables only when direct closure data are enabled. Closure-free 2+2 MPMD smoke completed on 2026-12-14; numerical baseline equivalence remains unverified.

Transformation work in progress (§6): candidate velocity application and pullback, design pullback factors, optional transform-reference preparation, and reference cleanup are now type-bound methods. Projected and vector-potential transforms override their required operations; `rom_basis_t` invokes reference preparation/cleanup polymorphically with no concrete transformation branch. Existing mathematical kernels are retained. The CPU diagnostics aggregate builds; algebraic tangent/transpose pairing and the vector-potential manufactured runtime reference/pullback checks pass. Projected transform runtime pairing remains unverified; its diagnostic did not progress beyond adjoint-fluid initialization within five minutes.

Closure capability aggregation no longer uses fixed `items(4)`/`active(4)` storage. It merges capabilities from each active current closure owner incrementally. This removes the fixed-size capability array only; concrete problem members, CASE selection branches, and closure-specific integrator/adjoint coupling remain open.

Sensitivity correction: residual density spatial size now comes from the lift velocity layout, independent of active objective masks. A manufactured sensitivity diagnostic with all objectives disabled verifies the physical vector shape and residual-only value while existing masked Brinkman exact/projected-adjoint checks still pass.

Closure/integrator decoupling (partial): `rom_model_t` no longer owns closure state. BDF1 and exact adjoint receive optional mathematical closure capabilities and the trajectory owns generic auxiliary state. The exporter now accepts the same abstract time-varying contract as BDF1. `rom_problem_t` delegates calibration, fit, residual contribution, temporal reference receive/project, and fit diagnostics to its closure list. Test-only generic operator dispatch, canonical URANS construction, owner diagnostics, closure adjoint FD checks, `neko-top`, and the diagnostics aggregate build pass. Closure-free production MPMD integration and compatibility policy cleanup remain open.

Objective result storage now represents named functional values through a generic collection instead of explicit viscous/Brinkman/scalar fields. The CPU app and production-gradient diagnostic build; the weighted-objective diagnostic passes with component values `3.678750e-01`, `2.528750e-01`, `1.528500e-01` and weighted total `4.264462e+01`. This is a result-interface cleanup only; it does not demonstrate a polymorphic objective instance/list, independent duplicate objectives, or kind-independent assembly/sensitivity.

Obsolete Petrov formulation cleanup: remove the always-false `petrov_galerkin` field and its branches from the problem coordinator, basis-sharing decision, and regular forward operator API; remove the corresponding tolerance from canonical Fortran/Python parsing and the config reference. Keep rectangular constrained-enriched test assembly and generic Petrov contraction kernels used for unequal test/trial blocks. CPU mini-app and diagnostics aggregate build pass. Operator-cache lifecycle, sensitivity correlation/rectangular-adjoint, and basis-transform pairing diagnostics pass. Canonical schema/parser diagnostics pass; formulation diagnostic is UNVERIFIED because the environment's `mpi4py` has no importable `MPI`. Final MPMD equivalence remains open.

State: **ACTIVE**. Integration branch: `ROM_REFACTOR_LUNA`. Preserve all unrelated and untracked files. Latest work includes the objective-instance lifecycle correction and its integrated 2+2 CPU MPMD verification; numerical baseline equivalence and the remaining open package criteria are still outstanding.
The immediately preceding ownership change (`3fd244c`) also passes its GL
ownership diagnostic and the aggregate diagnostics build.
The immediately preceding numerical implementation was adaptive sensitivity reduced moment-buffer reuse, shared assembly, pullback diagnostic, nonorthogonal test API,
sensitivity-owned adaptive pullback dispatch, and encapsulated basis-owned enriched test rank);
latest architecture commit recorded in `.agents/DECISIONS.md`. Frozen baseline:
`ca42fea14a1d79455ecf469fd4e4c3b0f3e1776e`.
The CPU checkout and `/tmp` hold current builds and diagnostics. User-provided
untracked instructions, archives and closure CSVs are preserved.

Adaptive gradient diagnostic follow-up: the optional fifth `adaptive` argument
now supplies a four-field velocity/scalar basis and explicitly passes its field
count through the native projection API. The focused build passes. A fresh
mini-CASE run reaches the objective FD sweep but fails the unchanged mapped
design pullback criterion at every step (best absolute difference
`3.69e-7` at `1e-6`); the run also reports the known pressure-admissibility
warning. Evidence is `/tmp/rom_adaptive_check.vJrFuK/adaptive.log`. Treat this
as a reproduced open sensitivity discrepancy; no tolerance or acceptance
policy was changed.

Generic constraint diagnostic output: `rom_output_write_inner_diagnostics`
and the problem forwarding API now accept a constraint vector and serialize
`constraint_N` columns; the optimizer passes its full ordered MMA vector and
copies the initial device vector to host before output. The objective-definition
diagnostic passes on CPU and wrote two columns with values `0.125` and `-0.25`,
without a `volume_constraint` field. A short 2+2 MPMD output attempt reached ROM
basis construction but stopped at the pre-existing `ROM basis rows do not
match local velocity fields` handoff; it did not reach this diagnostic writer.

## Phase and gate status

| Phase / gate | State | Current evidence and remaining work |
|---|---|---|
| G0–G1 | PASS, available representative CPU scope | Frozen baseline and representative comparisons are documented in [refactor_validation.md](refactor_validation.md). |
| G2 basis | PARTIAL | Basis owns storage, role/index sharing, projection, reconstruction, metrics, transforms and references. Equal-space sharing and nonorthogonal F:A coordinate tests pass. Baseline-reproducing F:F validation failure, F:A/F:E admissibility warnings and projection-transpose/cotangent discrepancies remain unresolved. Constrained streamed handoff still lacks an integrated production comparison. |
| G3 operators | PASS, exercised E:E scope | Shared fixed/adaptive spatial operator calls, operator-owned reduced blocks, cache ownership, LAPACK/mxm paths and CPU local/global contractions are in place. Forward linear, implicit and constant blocks now reuse same-rank operator storage. Scalar and 1/2-rank packed-vs-legacy CPU assembly checks pass at roundoff scale. GPU matrix-mirror coherence for reused host-owned reduced blocks remains unverified. Production constrained F/A and a real case entering the largest convection path need integrated comparisons. |
| G4–G5 time, adjoint, transforms and sensitivity | PARTIAL / UNVERIFIED | Reduced BDF1 and nonorthogonal exact-adjoint/sensitivity regressions pass. The manufactured mapped-density and design-pullback checks now pass at two finite-difference steps with unchanged tolerance, but the basis still fails its admissibility projection gate and the optimizer-gradient dot-product gap remains; projected-adjoint runtime is unverified. Adaptive exact-sensitivity smoke passes with its existing experimental algebraic admissibility warning. An optional end-to-end adaptive mode was added to `production_rom_gradient_diagnostic`; the CPU run reaches the FD sweep but fails the existing mapped-density/design-pullback tolerance at every step (best absolute gap `3.69e-7`, step `1e-6`). The same run warns that the manufactured basis misses the pressure-admissibility gate. A velocity-only control fails earlier because the scalar objective's reduced form requires the four-field basis even at zero weight, so the diagnostic correctly retains the scalar field block. This is a reproduced failure, not adaptive cotangent verification; diagnosing the mismatch without changing tolerances or admissibility policy remains open. |
| G6 closures and objectives | PARTIAL | URANS, memory and spatial POD have separate concrete owner modules behind the shared capability/compatibility contract; their procedures and equations are preserved. Fixed explicit/implicit linear contributions now share an abstract method for memory and eddy viscosity; model residual/derivative blocks retain the original placement. Memory auxiliary state and URANS time-varying terms remain specialized. Objective/constraint definitions are owned and native objective-definition checks pass. Streamed production memory/eddy/spatial fitting and constrained optimizer equivalence remain unverified. |
| G7 native reuse | PARTIAL | CPU `dp` LAPACK and bounded `mxm` paths have focused equivalence evidence. Host contraction and allocation cleanups pass 1/2-rank CPU assembly equivalence. Persistent device table ownership is retained, but GPU/HIP kernels, allocation lifetimes and accelerator timing are unverified. Native SEM replacement remains optional absent equivalence/performance evidence. |
| G8 integration and final review | PARTIAL | `neko-top`, `ROM_low_Re_mini` and the complete diagnostic aggregate compile on CPU. Focused diagnostics and a one-rank non-ROM MMA optimizer smoke pass; the aggregate is not an executable suite. Final integrated scientific comparisons and independent final review remain open. HPC remains unverified and is not submitted without established permission. |

## Current implementation

The canonical CASE interface is documented in
[configuration.md](configuration.md). Python schema and POD/URANS parser
diagnostics pass, as do the current incremental CPU build, basis lifecycle
diagnostic and memory/spatial/URANS closure-owner diagnostics. The final-source
production CPU MPMD comparison remains open while the existing historical
2+2-rank URANS run is still active; GPU/HIP remains unverified.

The production source is grouped under `basis/`, `operators/`, `schemes/`,
`closures/`, `objectives/`, `sensitivity/`, `math/` and `io/`. Basis, closure,
objective, sensitivity, dense algebra and output responsibilities have
meaningful owners. Fixed and adaptive paths share low-level forward spatial
assembly and basis metric operations. No scientific formula, weighting,
normalization, admissibility threshold, closure calibration or optimizer policy
was changed in the continuation after P8.

Recent CPU architecture work moved constrained basis reception/projection/
provenance installation into `rom_basis_reader`, scalar cache rank/lifecycle
into `rom_operators_t`, initial coefficient projection into a narrow basis
projection component shared by fixed/adaptive assembly, and all volume value
and gradient representation handling into `rom_volume_constraint_t`. It also
removed redundant assembly fallbacks and repeated descriptor/state allocation.
Latest focused CPU evidence is recorded in
[refactor_validation.md](refactor_validation.md); interface and rationale
choices are in [DECISIONS.md](../../.agents/DECISIONS.md).
Adaptive mode updates now acquire only fields consumed by the transform or
the enabled diagnostics. The one-rank smoke passes, with its experimental
algebraic scientific limitation retained.
Closure-local value validation now resides in each closure owner, active basis
metric checks are basis-owned, and volume constraint gradient scaling is
constraint-owned. Adaptive reduced blocks reuse same-rank storage across
reassembly; candidate and enriched blocks now use the same operator-owner
storage lifecycle. CPU smoke and owner diagnostics pass. Projected convection
cache refresh retains same-rank storage and rebuilds on shape changes; the
cache revision diagnostic passes for value replacement and a 2-to-1 rank
rebuild.
Volume constraint evaluation now also owns the masked raw-design global
integral shared by candidate assembly and constraint evaluation; its focused
CPU diagnostic passes disabled, maximum and minimum cases.
Same-shape Brinkman and Brinkman-objective reduced outputs also reuse storage;
the CPU assembly adapters explicitly test zero-and-refill on the same objects.
Candidate blocks now also survive per-candidate trajectory cleanup and remain
owned until `rom_operators_t` teardown, so the existing shape-aware reuse is
effective across optimizer evaluations.
Adaptive mode-value and mode-gradient cotangent storage is now owned by a
shape-aware sensitivity workspace and reused across same-rank evaluations;
its targeted CPU smoke and lifecycle diagnostic pass.
`rom_model_t` likewise retains same-rank reduced operator storage, clears
runtime memory state and advances revisions, with rank changes rebuilding its
containers. Nonorthogonal, adaptive, URANS BDF1/adjoint and memory-closure CPU
diagnostics pass.
Identical active trial/test representations now share both working mode
storage and one immutable reference snapshot. Independent test dictionaries
retain separate storage and snapshots even when their ranks match. CPU
lifecycle and nonorthogonal F:A checks pass; GPU runtime remains unverified.
Viscous, scalar-mixing and Brinkman value evaluation now uses one
shape-validating reduced quadratic evaluator. The redundant production value
wrappers are removed; the native FOM objective definitions and gradient paths
remain. CPU objective-definition and scalar ROM/Neko comparison diagnostics
pass.
The adaptive velocity update and matching derivative preparation are now one
narrow basis-owned operation. `rom_problem` retains candidate projection and
sharing policy, scratch-field scope, diagnostics and timing accumulation.
CPU basis-transform and adaptive smoke evidence is recorded in the validation
ledger; vector-potential execution remains unverified.
The memory closure now owns fit-request selection and disabled-safe explicit
operator contribution. Its CPU owner diagnostic and integrated aggregate
build pass; streamed production fitting remains unverified.
Objective configuration and volume constraint now own their zone masks,
domain measures and lifecycle. The problem driver delegates setup, while the
same single global measure reductions, raw-design integration and MMA gradient
convention remain. CPU objective-weight, objective-algebra and native objective
definition diagnostics pass.
Objective and volume owners now clear mask state before reconfiguration. The
spatial closure's enabled branch is also owned by its fit implementation,
removing a duplicate decision from `rom_problem`. CPU objective and spatial
closure diagnostics and integrated compilation pass; production streamed
spatial fitting remains unverified.
The volume constraint now owns its masked derivative-row write as well as
mask, domain, inequality and scaling. The problem driver delegates both value
and gradient evaluation. CPU disabled/maximum/minimum gradient checks and
objective diagnostics pass; the full constant-average MMA convention remains.

The URANS closure now owns replacement of its streamed reference payload and
the associated received-field metadata binding through the existing recovery
interface. The problem driver delegates that lifecycle. CPU closure owner and
time-varying BDF1 diagnostics pass; live streamed receive remains unverified
while the existing MPMD job is active.

Objective configuration now also owns reduced viscous, scalar-mixing and
enriched cross-operator assembly, together with scalar objective cache
validity. A manufactured CPU objective-owner check verifies the viscous
constant/linear/quadratic terms and repeat-call cache hit. The existing
objective-definition diagnostic passes; integrated streaming and GPU gates
remain open.

Regular and enriched Brinkman objective assembly now also belongs to the
objective configuration owner; mapped PDE Brinkman assembly stays in the
problem/operator path. The objective-definition diagnostic checks manufactured
standard and enriched terms. Petrov basis reception, projection, adjoint BC
verification, rank matching and installation now form one basis-reader
operation. The coupled scalar restriction now acts in place on its row range,
with a standalone-vs-coupled projection comparison. CPU builds and targeted
diagnostics pass; direct Petrov streaming and accelerator paths remain
unverified.

Ordinary shared trial/test reception now also owns its projection, provenance,
rank and representation installation in the basis reader. The problem driver
keeps dispatch and cache invalidation; its subsequent URANS message order is
unchanged. CPU aggregate compilation passes, while live Python/MPMD reception
remains unverified.

URANS closure projection now selects its scalar or velocity-only path from the
active basis representation inside the closure owner. The owner diagnostic
exercises this contract and reports zero projection errors; the time-varying
BDF1/adjoint check passes. Stream reception remains unverified.

The host packed-reduction path also retains its `xp` conversion workspace and
grows it only for larger buffers. One- and two-rank CPU assembly equivalence
passes after the change; the device globally reducing path remains separate.

The CPU assembly diagnostic now also compares the production rectangular
Petrov convection contraction against a direct pointwise oracle for test rank
2 and trial rank 3. It passes on one and two MPI ranks at relative Frobenius
errors `1.0708e-16` and `5.4563e-17`, respectively, within the existing
`5e-13` tolerance. This verifies the local contraction and its single packed
global reduction for an unequal-rank Petrov block; the constrained production
case comparison remains open.

Fixed full-stress composition now belongs to `rom_operators_t` alongside its
spatial kernels. `rom_problem` submits the selected stress policy and scalar
terms in one call; the owner preserves velocity, full-stress and scalar order.
The URANS owner diagnostic compares composed and explicit operator blocks and
reports zero error. Integrated CPU build and constrained production comparison
remain separate open work.

Eddy-viscosity maximum calibration ratio and objective-inclusion settings now
parse inside the closure owner. The shared ROM config retains the requested
ratio needed for formulation validation. CPU aggregate build and closure-owner
defaults/explicit-override checks pass.

Adaptive reference mode arrays and alias/lifecycle flags are now private to
`rom_basis_t`. The basis provides rank/state queries and a borrowed read-only
trial-column accessor, so sensitivity and diagnostics do not copy spatial
modes or inspect owner storage. The full CPU build, reference/cache lifecycle
diagnostic and adaptive sensitivity smoke pass. The available vector-potential
runtime fixture still exits at its existing Poisson non-convergence gate;
G5 remains open.

Objective weights, time windows, mask names, masks, normalization measures and reduced quadratic coefficients are now owned per objective adapter. Shared objective-specific spatial kernels remain in the stateless kernel module. Adaptive sensitivity asks each owner to apply its mask into existing work vectors and retains the same normalization and reduction boundaries. After moving masks/domain measures out of the shared config, the CPU build, objective weighting/algebra/polymorphism, exact/projected sensitivity correlation, initialized FOM objective-definition diagnostic, and scalar ROM/FOM value/derivative diagnostic pass. Accelerator paths remain unverified.

## First unfinished package

URANS payload, fitted memory history/fit state, spatial fit state/results,
objective weights/windows, objective masks/measures/names and scalar reference,
and volume constraint mask/measure are private to their owners. ROM output policy is private to the
problem driver and exposed through its optimizer facade. Fixed and adaptive
forward-space contractions and constrained-enriched test contractions share
operator-owned implementations. One- and two-rank CPU assembly equivalence,
cache revision and adaptive scalar smoke checks pass.

Terra's targeted review finds `rom_problem_add_adaptive_mode_density` and
`rom_problem_assemble_fixed` are appropriate coordinators: BDF1 cotangents,
transforms, basis preparation, operators, closure fitting and initial
projection already have mathematical owners. The one identified metadata leak
is fixed at `70e7235`: active enriched test rank is published by basis mode
materialization, and duplicate problem-level writes are removed. Do not move
the whole fixed assembler into another context object.

First continue the open CPU integration work: the existing 2+2 CPU MPMD job is
still active in `/tmp/neko-top-current-mini-e2e`; after it finishes, compare its
outputs, then run a fresh integrated-source comparison and streamed closure
fits when the fixture supports them. Do not launch a competing production case.
G2, G4–G6, G7 and G8 remain partial or unverified as recorded above; GPU/HIP
remains unverified.

The adaptive pullback dispatch decision is now returned by `rom_sensitivity`
and consumed by the problem coordinator (integrated at `bd5d1c2`). The
16-case source/adaptive/tau policy diagnostic, raw-density diagnostic and
current-source one-rank adaptive smoke pass. Terra review confirms the prior
decision condition and validation order are preserved. Next, review whether
`rom_problem_assemble_fixed` still contains mathematical ownership or is a
legitimate coordinator before making further extractions. A bounded production
step smoke remains unavailable with the current mini fixture: the original
user-initial-condition case hits Neko's dummy callback, and a disposable
uniform-condition copy reaches the existing `ROM scalar objective shape
mismatch`. Neither run is counted as regression evidence.

Enriched adjoint rank is now published during basis active-mode materialization
and the fixed/adaptive problem-level writes are removed (`70e7235`). The CPU
operator-cache/lifecycle diagnostic checks trial rank 2 against test rank 3
and repeats same-shape constrained-enriched materialization. The targeted
`neko-top` and diagnostic build and diagnostic run pass. Independent Terra
review also reran the diagnostic successfully. Fixed/adaptive problem
assembly remain coordinators; no equations or supported combinations changed.

The enriched adjoint rank is now private to the basis and read through a
typed query (`a49f80b`). Problem, sensitivity and audit consumers no longer
inspect basis storage directly; export writes the same field and value. The
ROM diagnostic aggregate build, operator-cache lifecycle, sensitivity density,
and adaptive sensitivity smoke pass, with independent Terra review. The
synthetic sensitivity fixture now initializes and frees basis representations
through the owner lifecycle.

Identical trial/test selections now share GL overintegration modes and gradients as well as GLL basis storage. `rom_overintegration_t` aliases only when the basis reports aliased trial/test spaces, equal ranks and non-constrained-enriched roles; otherwise it retains independent GL arrays. A focused CASE-backed diagnostic verifies shared pointer identity, independent storage and clean release. `ROM_rugby_ball_diagnostics` builds and the diagnostic passes on CPU. Device execution and end-to-end numerical equivalence remain unverified; §7 remains open for spatial staging lifetime/provenance review.


Constraint ownership update: removed the duplicate production volume-constraint configuration, mask/value/gradient evaluation and optional constraint outputs from `rom_problem_t`. The optimizer's inner CSV obtains the native constraint's current diagnostic value through Neko-TOP functional logs, without rerunning the FOM flow. The fixed-basis ROM diagnostic helper now receives `problem_t` and calls its existing `evaluate_constraints` interface. The leftover unused `rom_volume_constraint_t` class and 200 lines of duplicated math have now also been removed from `rom_objectives`; production now has no ROM-specific design-only constraint implementation. The integrated CPU build and objective/sensitivity diagnostics passed after removal. `ctest` has no registered tests in this build. Native constraint gradient/value end-to-end regression and non-ROM runtime compatibility remain unverified.


Configuration defect verification: `ROM_rugby_ball_urans_closure_owner_diagnostic` passed from the CASE directory, including fixed eddy-viscosity objective inclusion/exclusion, default behavior, and canonical-list URANS lift initialization. `rom_case_schema_diagnostic.py` and `rom_case_parser_diagnostic.py` passed. Closure-free mean-only URANS-POD is supported by the Python selection/configuration paths inspected, but no end-to-end MPMD execution was run in this package.


Transformation factory extraction: moved name-to-type construction from `rom_basis_transform` into `rom_basis_transform_factory`; the basis owner consumes the factory interface and the existing concrete transform module no longer owns registration. This permits an additional implementation module to extend the abstract contract and be imported only by the factory. `cmake --build build --target neko-top ROM_rugby_ball_basis_transform_contract_diagnostic -j4` passed; the algebraic tangent/transpose diagnostic passed at relative error `3.4694e-18`. Full projected/vector-potential candidate and pullback execution remains unverified.


Integrated CPU verification update: rebuilt `neko-top` and the complete `ROM_rugby_ball_diagnostics` target after the constraint and factory changes. The test-only objective weight and polymorphism checks passed. The scalar FOM/ROM diagnostic passed with value error `4.857226e-16` and reduced derivative error `1.311363e-09`. Reduced BDF1 exact-adjoint FD relative error was `1.0598e-12`; time-varying URANS closure FD relative error was `6.9215e-11`; cache-revision and overintegration ownership diagnostics passed; transform JVP/VJP error was `3.4694e-18`. The field-trajectory CPU MPMD script was attempted with an isolated `/tmp` output directory and 2 ranks, but stopped before execution because its script links `${ROOT}/box.nmsh`, which is absent in this checkout; its log is `/tmp/rom_arch_constraints.OdZBvI/mpmd_ROM_rugby_ball_field_trajectory.log`. Therefore native constraint value/gradient MPMD comparison remains UNVERIFIED. `ctest` has no registered tests in this build.


Objective-list generic dispatch update: moved basis-cotangent moment preparation and scalar cache-hit retrieval behind per-objective operations. The list no longer calls `includes_scalar_mixing` or passes viscous/Brinkman domains into the shared cotangent kernel. Domain normalization remains owned by each configured functional instance, preserving its active mask/domain and time-window behavior. Build `neko-top ROM_rugby_ball_diagnostics` passed. Runtime checks passed: objective weight/duplicate-instance diagnostics, test-only objective polymorphism, reduced BDF1 exact-adjoint FD relative error `1.0598e-12`, and exact/projected sensitivity correlation/density diagnostics.


Objective lifecycle integration check: moved objective-list teardown from `rom_problem_free_arrays` to full `rom_problem_free`, so `rom_problem_assemble_fixed` no longer destroys initialized FOM-derived objective adapters. `cmake --build build --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j4` passed. Test-only objective polymorphism, weighted duplicate objective and sensitivity correlation diagnostics passed. A fresh 2 Neko + 2 Python rank `ROM_low_Re_mini` MPMD run completed; `objective_diagnostics_inner_000.csv` contains the three configured objective headers/weights and live values, with ROM total `2.3213734592574639e+01`. The job reported the direct-POD continuity residual and retained the candidate unvalidated, so this is integration/plumbing evidence and not a baseline comparison.


Closure reference-preparation dispatch: moved the memory streamed-reference projection/fit orchestration into `rom_memory_closure_t%prepare_reference`; the closure list invokes the base hook for each active instance, and the memory-only fit wrapper module and four unused concrete-closure accessors are removed. A test-only closure overrides the hook and the list-dispatch assertion passes. `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_closure_list_polymorphism_diagnostic -j4` passed. Closure-list polymorphism, memory owner fitting (relative residual `3.88345e-16`), exact BDF1 adjoint FD (`1.0598e-12`), and time-varying BDF1 FD (`6.9215e-11`) pass on CPU. Fitting arithmetic/order is unchanged. Eddy calibration, spatial fit and URANS streamed recovery still use concrete list branches; this package only removes memory fit dispatch.

Objective reduced-assembly dispatch: replaced the concrete base `assemble_operators` implementation with a deferred objective operation and viscous, Brinkman, and scalar overrides. The existing per-kind reduced assembly and scalar revision cache now run through each active instance, retaining the shared quadratic numerical kernels. The test-only manufactured objective implements the same interface, and its normal list attachment continues to pass. `cmake --build build --target ROM_rugby_ball_diagnostics ROM_low_Re_mini -j4` passed; objective algebra, test-only objective polymorphism, duplicate-instance weighted values, and basis/cache revision diagnostics passed. This does not yet move masks, coefficients or sensitivity contractions out of `rom_objective_config_t`; objective extensibility remains open.

Objective trajectory evaluation dispatch: replaced the shared all-objective trajectory evaluator with viscous, Brinkman, and scalar-mixing evaluation operations bound by their concrete adapters. Each calculates its own time window, value columns and state derivative terms; Brinkman retains its direct-design temporal moments. Shared input validation, scratch lifecycle, gradient accumulation, and quadratic kernels remain common routines. The full diagnostics and application targets build. Objective algebra, duplicate objective weights/windows, cache revision, exact BDF1 adjoint (`1.0598e-12`), sensitivity correlation/density, scalar FOM/ROM value (`4.857226e-16`) and derivative (`1.311363e-09`) equivalence, time-varying closure FD (`6.9215e-11`), and transform pairing (`3.4694e-18`) pass on CPU. Masks, reduced coefficients and direct/adaptive cotangent accumulation now belong to adapters; shared objective-specific spatial contraction formulas remain in the kernel module. This is a partial ownership improvement, not completion of objective extensibility.

Objective sensitivity dispatch: the shared quadratic base no longer implements kind-dependent adaptive basis cotangents. Viscous and Brinkman adapters call separate contribution routines; scalar mixing explicitly contributes no velocity-basis cotangent. Direct design density is bound to Brinkman, with explicit no-op implementations for the other existing objectives. Shared sensitivity correlation checks preserve rectangular `e x r` projected contributions and pass alongside objective algebra, weighted objective, cache-revision diagnostics and the complete `neko-top ROM_rugby_ball_diagnostics ROM_low_Re_mini` build. The CASE-backed adaptive sensitivity smoke was not rerun because it requires a basis file not present in the fixture; adaptive cotangent end-to-end verification remains open. Shared configuration ownership of masks/coefficient data and Brinkman direct derivative implementation remains.

Objective basis-moment preparation now dispatches through viscous and Brinkman objective methods into a shared quadratic temporal-moment kernel; scalar mixing explicitly releases this velocity-basis workspace. The previous mixed viscous/Brinkman flag branch is removed. `neko-top`, full diagnostics aggregate and application build pass; objective algebra/weight, BDF1 exact-adjoint (`1.0598e-12`) and rectangular sensitivity-correlation diagnostics pass. No adaptive basis fixture exists in the checkout, so no adaptive cotangent finite-difference claim is made. Per-kind masks/coefficient storage and Brinkman direct density remain in the shared configuration module.

The scalar reference value has been removed from the shared configuration and is now retained by each `rom_scalar_mixing_objective_t`; that instance supplies the value when its reduced coefficients are assembled. The full CPU build and the native definition-list diagnostic pass. Scalar ROM/FOM comparison reports objective absolute error `4.857226e-16`, reduced derivative error `1.311363e-09`, and direct mapped-design derivative error `0`. Reduced quadratic storage has since moved to each adapter; shared objective-specific assembly and value kernels remain, and the objective checklist remains open.

Objective weights and time windows now live on each polymorphic adapter, initialized from the native `objective_rom_definition_t`. Runtime evaluation and viscous/Brinkman basis-moment preparation receive the instance values; objective-list fit-window union gathers the independently configured intervals. `neko-top`, `ROM_rugby_ball_diagnostics` and `ROM_low_Re_mini` build, objective weighting/window and polymorphism checks, native objective-definition/constraint diagnostic, scalar FOM/ROM value/derivative comparison, exact BDF1 adjoint, time-varying closure FD and rectangular sensitivity-correlation diagnostics passed on CPU. The FOM definition diagnostic retained all three objective instances. This removes settings ownership from `rom_objective_config_t`, but masks, domain measures, reduced coefficient storage, and most kind-specific kernels remain centralized; no overall objective acceptance check is marked complete.

Concrete adaptive basis cotangent accumulation now runs in the viscous and Brinkman adapters themselves; each adapter owns its mask and reduced data, while shared quadratic moment accumulation remains in reusable numerical kernels. `rom_operators_t` documentation now explicitly distinguishes governing Brinkman blocks from objective-owned dissipation forms. The full CPU build, objective-definition diagnostic (three FOM definitions and matching ROM adapters), rectangular density/sensitivity correlation check, and objective algebra/weight/polymorphism checks pass. The adaptive sensitivity smoke could not run from this checkout because `trial_basis.bin` and its recorded temporary fixture directory are absent; no adaptive cotangent end-to-end pass is claimed. Remaining objective state/configuration ownership is still shared, and the objective architecture checklist stays open.


Auxiliary-state export ownership: the abstract auxiliary-state capability now
owns a deferred runtime-export operation. `rom_model_export` writes only the
generic runtime flag/reference in its metadata and invokes that operation;
the memory closure writes its existing operator/index CSVs and a closure-owned
JSON descriptor. `ROM_rugby_ball_reduced_system_export_diagnostic` passed for
both an active memory state and a no-closure export. The complete CPU target
build (`neko-top`, diagnostics aggregate, and `ROM_low_Re_mini`) passed, and
Python parsed both generated metadata JSON files. The reduced trajectory
diagnostic still reports final state `[1.56812111e-1, -2.29023982e-1]`.
