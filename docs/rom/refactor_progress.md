# ROM refactor progress ledger

## Active specification checklist

Authoritative requirements: [`FINAL_ARCHITECTURAL_REFACTOR.md`](FINAL_ARCHITECTURAL_REFACTOR.md). Status reflects the actual live source; items remain open until the architectural outcome and required verification are both demonstrated.

- [ ] §§2–3, 8–10: initialized FOM objective definitions now construct a factory-created polymorphic adapter list owned by `rom_problem_t`; duplicate same-kind instances are accepted. Each item has independent resolved weight/window, mask/domain, reduced coefficients, evaluated values and cached direct/adaptive sensitivity moments. A test-only objective is attached by ownership transfer through the normal list API and evaluated by generic list dispatch without edits to the problem, operators, optimizer or sensitivity driver; its independent log columns, duplicate raw values and weights pass `ROM_rugby_ball_objective_polymorphism_diagnostic`, including an evaluation with no closure argument. Objective evaluation consumes the abstract `rom_objective_contribution_closure_t` capability rather than importing eddy viscosity directly. Inactive objective cotangent moments now allocate only the required per-instance vectors/matrices (scalar mixing allocates none); the weighted-objective diagnostic checks the allocation count alongside duplicate values, masks, windows and weights. Trajectory evaluation, direct design sensitivity and adaptive basis cotangent dispatch through the shared quadratic objective base; the general sensitivity driver no longer names viscous or Brinkman moments. The objective list also aggregates basis-cotangent preparation and scalar-cache diagnostics through per-instance operations, with domain normalization read by the functional owner rather than passed as kind-specific list arguments. Full problem teardown now frees objective instances; operator/workspace rebuild preserves them. Objective adapters expose per-instance headers/values using the FOM functional name and value/weight convention; component-driven CSV output consumes those interfaces. The abstract objective/base and built-in adapters now live in `rom_objective_components`, the factory registration is isolated in `rom_objective_factory`, and the generic list imports only the base contract. A new component can be implemented in its own module and registered without modifying the list, problem, operators, optimizer or sensitivity driver; test-only list attachment continues through the normal owner API. The list no longer contains concrete objective-kind dispatch. `rom_problem` now asks the objective list whether any instance requires scalar state, and summary value/weight collections are obtained by list dispatch without a concrete-kind enumeration. The problem-level performance metrics no longer expose a scalar-mixing-specific cache field; remaining scalar-mixing cache bookkeeping is an objective-owned diagnostic path. `rom_operators_t` has no objective coefficient members; residual density layout is independent of active objective masks. CPU diagnostics aggregate build after objective module split and generic problem-metric cleanup; weighted duplicate-instance, test-only objective polymorphism, exact/projected sensitivity-correlation and objective algebra diagnostics pass; a 2+2 CPU MPMD run now reports dynamic ROM columns and nonzero ROM values for all three configured objectives after assembly (direct-POD continuity warning means plumbing evidence only); scalar FOM/ROM value/derivative comparison passes on `ROM_low_Re_mini.case` (value error `4.857226e-16`, derivative error `1.311363e-09`). **OPEN:** the shared quadratic base still delegates to a legacy all-kinds config/kernel that remains in `rom_objectives`; several objective-specific reduced assembly/pullback and optimizer/reporting paths still expose kind knowledge. Adaptive production cotangent runtime check is UNVERIFIED because its external basis fixture is unavailable. The production duplicate ROM volume constraint has now been removed from `rom_problem_t`; optimizer MMA evaluation/logging uses the existing Neko-TOP constraint list and dynamic logs, and fixed-basis diagnostic evaluation calls `problem%evaluate_constraints`. The ROM-specific volume helper remains only in legacy objective-definition diagnostic code, not in the production optimizer path. The current build verifies the API integration; end-to-end constraint values/mapped sensitivities remain unverified. Full objective extensibility remains open. A separate legacy objective-definition diagnostic is stale against current APIs and is not included in the aggregate.
- [ ] §4: closure instances are list-owned and constructed from the canonical CASE array through a separate factory; the list aggregates capabilities, validates configured instances, and dispatches fixed residual contributions. `rom_problem_t` stores only borrowed abstract auxiliary-state, objective-contribution, and time-varying interfaces; fit/calibration, streamed reference reception, spatial fitting, and URANS export data dispatch through list operations. A manufactured closure attaches through the normal API and changes reduced explicit/implicit blocks without general algorithm edits; canonical URANS construction passes. Owner diagnostics pass. The list now derives pairwise compatibility from active-instance capabilities, and optimizer policy consumes generic frozen-basis, directional-FD and time-varying-reference traits; the optimizer no longer branches on spatial/URANS closure names. Component-owned optional diagnostics now aggregate through the base/list interface, and eddy calibration values enter output as dynamic named columns. Focused closure list, owner and BDF1 discrete-adjoint diagnostics pass after this change. The closure-list polymorphism diagnostic passes with construction isolated from list ownership. A new `rom_history_operator_closure_t` capability now owns the fitted-history queries, runtime installation and history-operator export calls; the list no longer identifies the memory closure to perform those operations. Memory reference preparation dispatches through the base lifecycle hook and its streamed-POD fitting is owned by `rom_memory_closure_t`. Streamed URANS receive/readiness/stress policy/basis projection now dispatch through `rom_streamed_reference_closure_t`; `rom_closure_list` no longer imports the concrete URANS class for those operations. **OPEN:** eddy calibration and spatial fit still use concrete closure dispatch; these fitting operations are specialized but need owner-level capability interfaces to eliminate list edits for a new fit-capable closure. Previous eddy-viscosity output had molecular/modelled objective subcomponent columns; these are not yet supplied through the generic objective logging contract.
- [ ] §5: BDF1, exact adjoint and reduced-system export now consume abstract auxiliary-state/time-varying capabilities; trajectory storage is generic. Empty closure lists omit auxiliary storage and optional closure arguments in forward/export/adjoint calls. Memory adjoint FD error `1.0598e-12`; URANS derivative FD error `6.9215e-11`; zero-closure max error `0`. End-to-end closure-free ROM execution is still UNVERIFIED; existing memory/URANS composition restrictions remain. **PARTIAL**
- [x] §5: linearised adjoint represents absent quadratic terms without cubic zero storage; model residual/Jacobian and exporter handle absence. CPU build and operator/cache diagnostic pass on this source. **COMPLETE**
- [ ] §§6–7: transformation application, complete velocity-column preparation, tangent/transpose and pullback dispatch through type-bound operations; concrete `select type` branches on transformation objects are absent (fluid type checks remain for native solver APIs). Runtime construction now lives in a separate factory module, so a new transformation can be defined in its own module and registered without changing existing concrete methods. General basis/problem/sensitivity orchestration no longer compares the selected transform name to `vector_potential`; workspace and diagnostic requirements come from transform capabilities, and adaptive reference setup is delegated polymorphically with the native fluid passed to the transform owner. Algebraic JVP/VJP contract diagnostic passes (relative error `3.4694e-18`); capability selection checks for algebraic, none and vector-potential pass. Identical trial/test GL modes and gradients share storage under the basis owner's equal-space decision; CASE-backed alias/separation/lifecycle diagnostic passes. Remaining spatial staging/provenance/copy review and module-local reference/candidate lifecycle verification remain open. Projected/vector-potential operation pairing and candidate runtime remain unverified. **PARTIAL**
- [ ] §§11–13: canonical configuration ownership and listed defects corrected; optimizer, diagnostics and output are component-driven and generic; public interfaces are cohesive. The always-false `petrov_galerkin` problem/configuration flag, regular-forward branches and Petrov basis reader are removed; the distinct constrained-enriched test-space path remains. Canonical schema/parser diagnostics pass. The four ROM example CASE files with misindented `optimization.solver.rom` content now follow the enclosing hierarchy; the separate-POD and rugby-ball examples also have invalid trailing commas removed, and commented JSON-like fields in separate-POD were deleted without changing active settings. All four modified examples parse as strict JSON. Evaluation results now carry named value/weight collections, and the optimizer reads named objective values rather than fixed result fields. The weighted-objective diagnostic checks copied values and weights under distinct per-instance names, including duplicate same-kind definitions; objective summaries no longer collapse same-kind values or weights. Design-dependent candidate assembly now dispatches through one objective-list interface, with the Brinkman adapter owning square versus rectangular enriched assembly; the test objective exercises the default generic hook. Inner diagnostic CSV objective and closure columns now come from the component headers/values, not a fixed enumeration. Kind-specific reduced configuration and some output/export paths remain; list-level kind-based weight aggregation helpers have been removed and the diagnostic now sets individual instances through index dispatch. **OPEN**
- [ ] §14: packed assembly calls are named/documented as contributions, not “local” contractions. Linked Neko source confirms host `glsc2/glsc3` are global reductions, host `vlsc2/vlsc3` are local, device `glsc2/glsc3` reduce, and `device_vlsc3` is local for HIP/CUDA but routes through global OpenCL kernels; no device-local pair contraction exists. Thus ROM host loops are rank-local and packed once, while device scalar contractions are globally reduced and the packed reducer skips another collective. A backend-uniform contract needs a correct local device pair kernel (and OpenCL implementation); replacing with global Neko contractions or forcing device-to-host copies would add collectives or alter performance/ownership without equivalent evidence. CPU-focused assembly evidence remains passing; GPU/HIP/OpenCL execution is UNVERIFIED. **OPEN, technical dependency precisely identified**
- [ ] §§16–17: each architectural acceptance test is demonstrated on final source; preserved numerical contracts pass focused and integrated verification. A clean CPU rebuild (`cmake --build build --target clean`, then `neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics`) passed and removed a stale duplicate `rom_output` archive member from incremental history. A 2+2-rank MPMD run with a temporary 0.05-time case and one MMA iteration completed the FOM/POD/ROM/validation protocol on that clean executable. The shortened `direct_pod` E:E fixture emitted its existing scientific admissibility warning, ROM objective/constraint outputs were zero/initial, and full-order validation retained the candidate; this is plumbing evidence only, not a frozen-baseline comparison. Its inner diagnostic CSV had the new generic static columns but no active objective/closure diagnostic columns, so runtime dispatch of the new per-instance output arrays remains unverified. The first 0.05 run with adjoint stride 80 stopped at the expected “E:E adjoint POD received no snapshots”; the one-step stride retry completed. Earlier full 15-time run was stopped at about step 10 as too long. **OPEN:** final representative baseline comparisons, production mapped constraints, closure-free URANS, full objective logging/output, and all unverified GPU paths.
- [ ] §19: final design-review questions answered against final source with exact limitations, source references and test evidence. **OPEN**

First implementation package (ACTIVE, partial): native objective descriptors supply resolved settings; a polymorphic adapter list/factory own independently configured instances; a manufactured duplicate-viscous case checks independent weights, windows, masks/domains, reduced forms, and values. The quadratic base dispatches trajectory evaluation and objective direct/adaptive sensitivities. CPU app and diagnostics aggregate build, weighted duplicate-instance diagnostic, exact/projected sensitivity diagnostic, objective algebra diagnostic, and scalar FOM/ROM value/derivative comparison pass. Remaining work includes moving kind-specific reduced assembly/pullback and storage out of the all-kinds configuration, making logging/optimizer consume instances, and reusing the existing constraint list. Preserve all unrelated untracked assets.

Functional assembly progress: fixed viscous and scalar-mixing reduced quadratic coefficients are now allocated, assembled, evaluated and released by the functional owner instead of `rom_operators_t`; inactive forms have no allocations. Functional coefficient test APIs support focused diagnostics. General candidate Brinkman objective blocks, static kind flags/value columns, sensitivity and optimizer branches remain, and the owner is not yet a polymorphic list.

Configuration defect evidence: fixed eddy viscosity accepts the independent `include_in_objective` option in both Python and Fortran canonical CASE validation, retaining the existing default. The Python schema diagnostic passes. `ROM_rugby_ball_urans_closure_owner_diagnostic` now checks both true and false fixed-mode settings and passes when run from `examples/ROM_low_Re_mini` with its CASE argument.

URANS recovery correction: `state_recovery.type=urans_pod` now selects the existing window-averaged URANS-POD algorithm even when the ROM closure list is empty; transport field handoff remains conditional on actual FOM/ROM closure capabilities. Python parser tests verify closure-free mean-only recovery preserves averaging configuration. No MPMD run of this combination has yet been performed.

URANS lift configuration detects the `urans` closure in the canonical list when recovery initializes the lift without a resolved optimizer closure instance. The obsolete single-entry mode path is gone; the case-backed closure-owner diagnostic calls lift initialization without an explicit mode and passes. `rom_state_recover.py` selects window-averaged URANS-POD recovery from `state_recovery.type` independently of closure activation, while the streamer conditionally emits closure tables only when direct closure data are enabled. Mean-only closure-free end-to-end MPMD recovery remains unverified.

Transformation work in progress (§6): candidate velocity application and pullback, design pullback factors, optional transform-reference preparation, and reference cleanup are now type-bound methods. Projected and vector-potential transforms override their required operations; `rom_basis_t` invokes reference preparation/cleanup polymorphically with no concrete transformation branch. Existing mathematical kernels are retained. The CPU diagnostics aggregate builds and algebraic tangent/transpose check passes; projected/vector-potential operation pairing is still unverified.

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

## Phase and gate status

| Phase / gate | State | Current evidence and remaining work |
|---|---|---|
| G0–G1 | PASS, available representative CPU scope | Frozen baseline and representative comparisons are documented in [refactor_validation.md](refactor_validation.md). |
| G2 basis | PARTIAL | Basis owns storage, role/index sharing, projection, reconstruction, metrics, transforms and references. Equal-space sharing and nonorthogonal F:A coordinate tests pass. Baseline-reproducing F:F validation failure, F:A/F:E admissibility warnings and projection-transpose/cotangent discrepancies remain unresolved. Constrained streamed handoff still lacks an integrated production comparison. |
| G3 operators | PASS, exercised E:E scope | Shared fixed/adaptive spatial operator calls, operator-owned reduced blocks, cache ownership, LAPACK/mxm paths and CPU local/global contractions are in place. Forward linear, implicit and constant blocks now reuse same-rank operator storage. Scalar and 1/2-rank packed-vs-legacy CPU assembly checks pass at roundoff scale. GPU matrix-mirror coherence for reused host-owned reduced blocks remains unverified. Production constrained F/A and a real case entering the largest convection path need integrated comparisons. |
| G4–G5 time, adjoint, transforms and sensitivity | PARTIAL / UNVERIFIED | Reduced BDF1 and nonorthogonal exact-adjoint/sensitivity regressions pass. The manufactured mapped-density and design-pullback checks now pass at two finite-difference steps with unchanged tolerance, but the basis still fails its admissibility projection gate and the optimizer-gradient dot-product gap remains; projected-adjoint runtime is unverified. Adaptive exact-sensitivity smoke passes with its existing experimental algebraic admissibility warning. |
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

Objective weights and time windows, masks and normalization measures are now private to the objective owner. Adaptive sensitivity asks the owner to apply the local objective masks into its existing work vectors and retains the same normalization and reduction boundaries. CPU builds and focused objective/sensitivity diagnostics pass; accelerator paths remain unverified.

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


Constraint ownership update: removed the duplicate production volume-constraint configuration, mask/value/gradient evaluation and optional constraint outputs from `rom_problem_t`. The optimizer's inner CSV obtains the native constraint's current diagnostic value through Neko-TOP functional logs, without rerunning the FOM flow. The fixed-basis ROM diagnostic helper now receives `problem_t` and calls its existing `evaluate_constraints` interface. `cmake --build build --target neko-top ROM_rugby_ball_diagnostics -j4` passed; `ROM_rugby_ball_objective_weight_diagnostic` and `ROM_rugby_ball_objective_polymorphism_diagnostic` passed. `ctest` has no registered tests in this build. Native constraint gradient/value end-to-end regression and non-ROM compatibility remain unverified.


Configuration defect verification: `ROM_rugby_ball_urans_closure_owner_diagnostic` passed from the CASE directory, including fixed eddy-viscosity objective inclusion/exclusion, default behavior, and canonical-list URANS lift initialization. `rom_case_schema_diagnostic.py` and `rom_case_parser_diagnostic.py` passed. Closure-free mean-only URANS-POD is supported by the Python selection/configuration paths inspected, but no end-to-end MPMD execution was run in this package.


Transformation factory extraction: moved name-to-type construction from `rom_basis_transform` into `rom_basis_transform_factory`; the basis owner consumes the factory interface and the existing concrete transform module no longer owns registration. This permits an additional implementation module to extend the abstract contract and be imported only by the factory. `cmake --build build --target neko-top ROM_rugby_ball_basis_transform_contract_diagnostic -j4` passed; the algebraic tangent/transpose diagnostic passed at relative error `3.4694e-18`. Full projected/vector-potential candidate and pullback execution remains unverified.


Integrated CPU verification update: rebuilt `neko-top` and the complete `ROM_rugby_ball_diagnostics` target after the constraint and factory changes. The test-only objective weight and polymorphism checks passed. The scalar FOM/ROM diagnostic passed with value error `4.857226e-16` and reduced derivative error `1.311363e-09`. Reduced BDF1 exact-adjoint FD relative error was `1.0598e-12`; time-varying URANS closure FD relative error was `6.9215e-11`; cache-revision and overintegration ownership diagnostics passed; transform JVP/VJP error was `3.4694e-18`. The field-trajectory CPU MPMD script was attempted with an isolated `/tmp` output directory and 2 ranks, but stopped before execution because its script links `${ROOT}/box.nmsh`, which is absent in this checkout; its log is `/tmp/rom_arch_constraints.OdZBvI/mpmd_ROM_rugby_ball_field_trajectory.log`. Therefore native constraint value/gradient MPMD comparison remains UNVERIFIED. `ctest` has no registered tests in this build.


Objective-list generic dispatch update: moved basis-cotangent moment preparation and scalar cache-hit retrieval behind per-objective operations. The list no longer calls `includes_scalar_mixing` or passes viscous/Brinkman domains into the shared cotangent kernel. Domain normalization remains owned by each configured functional instance, preserving its active mask/domain and time-window behavior. Build `neko-top ROM_rugby_ball_diagnostics` passed. Runtime checks passed: objective weight/duplicate-instance diagnostics, test-only objective polymorphism, reduced BDF1 exact-adjoint FD relative error `1.0598e-12`, and exact/projected sensitivity correlation/density diagnostics.


Objective lifecycle integration check: moved objective-list teardown from `rom_problem_free_arrays` to full `rom_problem_free`, so `rom_problem_assemble_fixed` no longer destroys initialized FOM-derived objective adapters. `cmake --build build --target neko-top ROM_low_Re_mini ROM_rugby_ball_diagnostics -j4` passed. Test-only objective polymorphism, weighted duplicate objective and sensitivity correlation diagnostics passed. A fresh 2 Neko + 2 Python rank `ROM_low_Re_mini` MPMD run completed; `objective_diagnostics_inner_000.csv` contains the three configured objective headers/weights and live values, with ROM total `2.3213734592574639e+01`. The job reported the direct-POD continuity residual and retained the candidate unvalidated, so this is integration/plumbing evidence and not a baseline comparison.


Closure reference-preparation dispatch: moved the memory streamed-reference projection/fit orchestration into `rom_memory_closure_t%prepare_reference`; the closure list invokes the base hook for each active instance, and the memory-only fit wrapper module and four unused concrete-closure accessors are removed. A test-only closure overrides the hook and the list-dispatch assertion passes. `cmake --build build --target neko-top ROM_rugby_ball_diagnostics ROM_rugby_ball_closure_list_polymorphism_diagnostic -j4` passed. Closure-list polymorphism, memory owner fitting (relative residual `3.88345e-16`), exact BDF1 adjoint FD (`1.0598e-12`), and time-varying BDF1 FD (`6.9215e-11`) pass on CPU. Fitting arithmetic/order is unchanged. Eddy calibration, spatial fit and URANS streamed recovery still use concrete list branches; this package only removes memory fit dispatch.
