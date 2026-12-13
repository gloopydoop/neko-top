# Resume pointer

Active task: complete the Neko-TOP ROM refactor after P8, preserving existing
scientific behavior. The canonical phase/gate ledger is
[docs/rom/refactor_progress.md](../docs/rom/refactor_progress.md); detailed
commands and numerical evidence are in `docs/rom/refactor_validation.md`, and
accepted interface decisions are in this file's sibling `DECISIONS.md`.

Current branch: `ROM_REFACTOR_LUNA`. Latest source implementation: `87723ca`.
Working tree adds a rectangular Petrov convection comparison (test rank 2,
trial rank 3) to the CPU assembly diagnostic. It passes at relative errors
`1.0708e-16` on one rank and `5.4563e-17` on two ranks. This is operator-level
evidence; constrained production integration and G2/G3/G6/G8 gates remain
open. The older 2+2 streamed case is still active, so continue with independent
CPU work and do not launch a competing MPMD comparison.
Fixed full-stress composition now lives in the spatial operator owner; its
URANS owner diagnostic reports exact equality with the explicit reference
composition. Integrated CPU build passes. Continue with G2 basis, G3
constrained production, G6 streamed closure, G7 accelerator and G8 integrated
review requirements.
Adaptive reference arrays and lifecycle flags are private to the basis owner;
rank/state accessors and a borrowed trial-column view preserve zero-copy use.
The operator cache lifecycle and adaptive sensitivity smoke pass. The CPU
vector-potential fixture still stops at its Poisson convergence gate (G5 open).
The fixed/adaptive assembly review found their shared basis metrics and spatial
kernel are already owned by components; the remaining branches encode distinct
policies. Closure value checks, active basis metric validation, volume
constraint scaling and adaptive reduced-block storage now reside with their
owners. Continue targeted CPU closure/operator owner diagnostics and the open
G2/G3/G6/G8 integration evidence. Keep working serially in the existing
CPU checkout; preserve all untracked user artifacts. Current gate states and
open integration resources are in the canonical ledger. Do not repeat a full
regression after mechanical changes; use targeted CPU checks and integrated
comparisons at major boundaries.

- Architecture continuation, integrated through `2aff0b1`: linked Neko `field_invcol3` forms scalar diffusivity without a copy; host packed reductions retain the extended-precision conversion workspace. CPU scalar and 1/2-rank assembly comparisons pass. Streamed setup runtime and performance remain unverified.

Latest bounded source change: `field_invcol3` now forms the scalar diffusivity field without copying `lambda_tot`; see the validation ledger. Continue with the first unfinished package in `docs/rom/refactor_progress.md`.

Latest working-tree source package moves adaptive local reduced spatial-block
construction and scratch lifecycle into `rom_operators_t`; the integrated CPU
build, cache diagnostic and adaptive scalar smoke pass. Independent review
found no blocker. Constrained enriched production equivalence remains open.

Latest bounded source change: scalar transport cache reuse is keyed by scalar
mode value/storage revisions as well as ranks. The cache diagnostic rejects
same-rank revision changes; adaptive smoke preserves scalar-cache reuse across
velocity-only updates. CPU app and diagnostics aggregate build pass at
`7e3951c`. At `c839f1b`, objective trajectory normalization reads directly
from the objective owner; the CPU aggregate and objective/adaptive diagnostics
pass. At `9baabe0`, URANS activation/full-stress configuration moved to its
closure owner; default, explicit and disabled states pass its owner diagnostic.
At `0143427`, physical sensitivity consumes objective-owned Brinkman
configuration; exact/projected density checks and adaptive smoke pass. At
`46a172a`, scalar-mixing cache keys also include scalar value/storage revisions;
its diagnostic and adaptive smoke pass. Resume with lift/design invalidation
and remaining streamed closure evidence; gates remain open.

At `c19a9c2`, scalar transport and scalar-mixing cache keys also include the
scalar lift staging revision. Metric cache reuse stays independent of lift
state. The operator cache diagnostic, adaptive smoke and integrated CPU
aggregate build pass. Resume with remaining P3B candidate design invalidation
and integrated constrained coverage; gates remain open.

At `c2a68fd`, scalar diffusivity preparation and its scratch leases moved into
the operator owner. The one-rank CPU assembly regression reports zero field
error and stays within `5e-13`; adaptive smoke passes. P3B candidate design and
constrained integration checks remain open.

The scalar diffusivity field operation now has direct regression coverage in `ROM_rugby_ball_cpu_assembly_regression_diagnostic`: on the one-rank CPU fixture `field_invcol3` vs copy/`field_invcol2` relative error is `0.0`; full assembly equivalence exits 0 under `5e-13`.

The scalar diffusivity field assertion and full CPU assembly regression also pass on two ranks (`OMP_NUM_THREADS=1`): field relative error `0.0`, packed-vs-legacy tolerance `5e-13`, exit 0. Output artifacts are under `/tmp/rom_cpu_assembly_field_invcol3_2rank.*`.

Volume constraint integration is now owned by `rom_volume_constraint_t%evaluate`; candidate Brinkman and objective assembly retain same-shape reduced storage. Focused one-rank CPU objective and assembly regressions pass; details are in the canonical validation ledger.
Reduced model operators, adaptive cotangents and vector-potential products, curl fields and correction vectors now retain reusable storage. Physical density writes directly into the caller's vector, and fixed/adaptive assembly reuses same-rank initial-state storage. Nonorthogonal sensitivity, adaptive algebraic smoke and vector-potential owner diagnostics pass; ROM vector-potential directional execution remains unverified because its available fixture fails during Poisson setup.

Adaptive candidate updates no longer request the unused fourth transform field
or diagnostic fields when diagnostics are disabled. The modified `neko-top`
target and adaptive smoke diagnostic build; the one-rank smoke exits 0 with 8
modes and objective `1.88349396E+01`. The existing experimental algebraic
warning remains; this is not derivative verification.

Adaptive operator reassembly retains same-rank reduced blocks until the
operator owner replaces them. One-rank smoke output is unchanged, and the
operator owner diagnostic passes same-rank replacement and rank-change checks.

Candidate forward/enriched Brinkman and objective matrices now share one
shape-aware preparation API with value reset. The operator owner diagnostic
and adaptive smoke pass; closure owner diagnostics pass for memory, spatial,
and URANS projections.
Projected convection cache refresh retains same-rank storage and its diagnostic verifies value replacement and rank-change rebuild.

Vector-potential adaptive sensitivity now retains its three transform cotangent
vectors in the sensitivity workspace. CPU lifecycle, nonorthogonal F:A and
adaptive smoke checks pass; GPU and full vector-potential ROM sensitivity remain
unverified. Continue from the canonical ledger's first unfinished integration
evidence; do not close G2/G4–G8.

Host packed reductions now retain the extended-precision conversion buffer in
the ROM assembly owner (`2aff0b1`). One- and two-rank CPU assembly comparisons
pass within `5e-13`; GPU coverage and performance measurement are not claimed.

The host matrix/vector/tensor reduction packers now also share a retained `rp`
staging workspace (`38de3e9`). One- and two-rank packed-vs-legacy comparisons
pass; no performance claim is made.

The memory closure now reports its fitted state through an owner method instead
of having the problem driver inspect its operator allocation. The CPU owner
diagnostic passes; remaining closure configuration and streamed fit integration
gates remain open.

Eddy-viscosity fixed-versus-fit selection is now closure-owned as well. The
owner diagnostic passes both configured branches; production streamed fitting
remains an open G6 integration check.

The memory closure now owns adding its fitted explicit operator to the reduced
linear block and checks its fitted state and shape. Its CPU owner diagnostic
passes; the streamed production fit remains unverified.

Equal trial/test mode tables now share storage across backends only when the
basis owner marks them identical. Independent equal-rank test representations
retain separate data. CPU basis lifecycle and nonorthogonal F:A regressions
pass; GPU execution remains unverified.

Identical active trial/test representations now also share one immutable
reference-mode snapshot; distinct equal-rank test dictionaries keep their own
snapshot. The CPU basis/operator lifecycle check and nonorthogonal F:A
regression pass, and the complete diagnostic aggregate compiles. Resume with
independent architecture work while G2/G4–G8 integration evidence remains
open.

Viscous, scalar-mixing and Brinkman reduced objective values now use the
single shape-validating quadratic evaluator; redundant production wrappers
were removed. CPU objective, native-definition and scalar ROM/Neko comparison
diagnostics pass. Continue implementation work; substantial integration gates
remain open.

Adaptive transform application and velocity/scalar derivative preparation now
run through a narrow basis-owned update. The problem driver retains policy,
diagnostic fields and timing accumulation. CPU transform and adaptive smoke
diagnostics pass; the algebraic smoke retains its experimental warning.

Memory closure fit selection and disabled operator behavior are now closure
owned. CPU owner and integrated aggregate builds pass; streamed production
closure fitting remains unverified.

Objective configuration and volume constraint now own their masks, measures
and lifecycle; problem-level setup delegates to them. CPU objective-weight,
objective-algebra and native-definition checks pass, and the integrated CPU
aggregate builds. Continue with the remaining substantive architecture and
open G2/G3/G6/G8 evidence.

Objective/constraint owners clear masks on reconfiguration. The problem driver
also no longer duplicates the spatial closure's enabled check; the fit owner
handles that policy. CPU objective and spatial-closure diagnostics and the
integrated CPU build pass. Streamed spatial fitting remains unverified.

The volume constraint owner now writes its value derivative, including the
disabled zero row. CPU constraint, objective and aggregate checks pass. The
constant-average MMA derivative rule is preserved; GPU remains unverified.

Latest source package `cb78aa8` moves URANS projection dispatch into the
closure owner; its CPU owner diagnostic reports zero errors. Ordinary and
Petrov basis handoffs now live in the basis reader, and coupled scalar
restriction is in-place with a standalone comparison. CPU app and diagnostic
aggregate build; objective and time-varying closure checks pass. Direct
standard/Petrov streaming, URANS streamed receive, GPU and integrated
constrained optimizer equivalence remain unverified. Continue with the first unfinished item in
`docs/rom/refactor_progress.md`; the active 2+2 MPMD job still limits integrated
streaming comparisons.

Latest integrated sources: `73ea370`. Optimizer output paths now pass through
its problem facade; canonical validation/audit controls are parsed once and
returned through optimizer policy; the physical adjoint mass-transpose solve
is owned by `rom_adjoint`. CPU aggregate and objective-definition diagnostics
pass; the nonsymmetric multi-RHS transpose check and reduced BDF1 adjoint FD
pass. P1B output/export implementation is complete; G1 passes for the
representative CPU scope. Continue remaining G2/G3/G6/G8 evidence, beginning
with a CPU integration comparison that does not compete with the active 2+2
MPMD job. See
`docs/rom/refactor_progress.md` and `docs/rom/refactor_validation.md`.

P1B output/export implementation is complete: file writing and serializers are
owned by IO modules, adjoint coordinate conversion by the adjoint owner, and
basis reconstruction by the basis owner. The driver sequences these owners
and supplies narrow snapshots/views; broader schema/replay coverage remains
under G8. Read-only inspection reconfirmed local-host versus global
device contraction semantics and no second device MPI reduction. GPU remains
unverified. Latest source package `73ea370`.

Current Release CPU owner checks also pass at source `73ea370`: nonorthogonal
trajectory/objective/sensitivity and FD, basis-transform JVP/VJP, memory and
spatial closure fitting, case-backed URANS basis projection, and time-varying
BDF1/adjoint FD/Taylor checks. Full G2/G3/G6/G8 integrated coverage is still
open; see the canonical validation ledger for measured values and limits.

Additional current CPU checks pass for reduced-system export schema, objective
algebra/zero-weight behavior, scalar transport, and basis/operator cache
revision. The export artifacts are under `/tmp/rom_refactor_p1b_export_recheck/`.
The focused checks do not replace full replay or streamed optimizer
comparisons; G2/G3/G6/G8 remain open.

The integrated Release CPU build at `73ea370` passes for `neko-top`,
`ROM_low_Re_mini` and the complete diagnostics aggregate. This is compile
evidence only; the remaining G2/G3/G6/G8 runs and final review remain open.

Latest source package `0d71085` adds a common declarative closure capability
contract while preserving the distinct closure residual/derivative APIs. The
problem derives projected-adjoint availability from owner declarations.
Memory/eddy, spatial and case-backed URANS capability diagnostics and the
integrated Release CPU build pass. Streamed fitting and constrained optimizer
compatibility remain open. Continue with remaining G2/G3/G6/G8 integration
evidence; the old 2+2 MPMD run still holds four CPUs.

At `27069f3`, the constrained-enriched candidate's temporary implicit matrix
uses the Neko scratch registry instead of allocate/free on every evaluation.
The Release CPU build of `neko-top`, `ROM_low_Re_mini` and the complete
diagnostics aggregate passes. Constrained runtime and performance are not
claimed. Continue open G2/G3/G6/G8 work; the old 2+2 MPMD job remains active.

At `34a8ac2`, adaptive candidate transform setup reuses its existing
reference-difference vector for the temporary design field and removes one
design-sized scratch vector. The transform JVP/VJP diagnostic, one-rank
adaptive smoke, and full CPU diagnostic aggregate build pass. Scientific
admissibility of the experimental algebraic path remains open.

At `5b75623`, closure capability union/intersection semantics now belong to
the descriptor type; `rom_problem` only selects active owners and merges their
declarations. The Release CPU app and diagnostic aggregate build pass. This
does not close streamed closure or constrained optimizer integration.

At `9ef73e0`, the memory/eddy closure owner diagnostic tests capability
composition explicitly and passes with fit residual `3.88345e-16`.

At `1ca3365`, the problem-level adaptive-reference teardown pass-through is
removed; teardown calls the basis owner directly. The full CPU build and
basis/cache lifecycle diagnostic pass.

At `7f61099`, the whole-problem URANS receive wrapper is removed and the
basis handoff branches call the closure owner directly. The full CPU build
and case-backed URANS projection diagnostic pass; streamed receive remains
unverified.

At `4a3acf0`, physical-adjoint output conversion retains same-shape dense
workspace storage across writes. The Release CPU app/diagnostic aggregate and
the reduced BDF1 transpose/FD diagnostic pass; GPU runtime remains unverified.

At `2c10c82`, the reduced adjoint diagnostic also verifies workspace rebuild
when reduced rank/RHS dimensions change; it passes with FD relative error
`1.0598e-12`.

Current one-rank CPU F:A regression also passes at `2c10c82`: trajectory,
objective, sensitivity errors `1.1102e-16`/`1.7347e-18`/`1.0842e-19`; FD
error `3.0570e-13`. G2 remains partial for its distinct F:F, projection
transpose, and streamed constrained handoff findings.

At `49beeb5`, the full adaptive mode-density pullback and scratch lifecycle
move into `rom_sensitivity`; the problem wrapper retains guards, policy,
owner lookup and timing aggregation. The Release CPU app and diagnostic
aggregate build pass; adaptive smoke retains 8 modes/objective
`1.88349396E+01`, and transform JVP/VJP error is `3.4694e-18`. Continue with
shared fixed/adaptive assembly and closure fitting ownership; see the
canonical ledger and validation record for exact commands and remaining gates.

At `03c9f84`, eddy calibration selection and memory fit eligibility now live
in their closure fitting modules. CPU app and diagnostic aggregate build;
memory/eddy and spatial owner diagnostics pass (memory residual
`3.88345e-16`, fitted eddy ratio `2.5`, manufactured eddy/spatial residuals
zero). Streamed production fits are still unverified. Next continue with the
remaining problem-owned closure configuration and substantive basis/operator
work; full G2/G3/G6/G8 gates remain open.

At `bac6ab0`, forward/constrained enriched candidate PDE Brinkman assembly
moves into `rom_operators_t`. CPU aggregate build, adaptive candidate smoke,
one-rank assembly equivalence (max relative error `4.23e-16`) and nonorthogonal
F:A trajectory/objective/sensitivity plus FD checks pass. Continue P3B with
fixed/adaptive spatial assembly and cache invalidation; constrained enriched
integration remains unverified.

At `9c923e6`, the operator owner retains the Brinkman contraction result
workspace at high-water rank while preserving the original local-allocation
path for other callers. CPU aggregate build, adaptive smoke, one-rank assembly
equivalence (maximum relative error `4.23e-16`) and nonorthogonal F:A
regression pass. No performance claim; GPU unavailable. Continue fixed/adaptive
spatial assembly and cache invalidation within P3B.

At `ab62655`, it also retains non-owning test address tables keyed by active
basis storage revision and rank. CPU aggregate build, adaptive smoke and
one-rank assembly comparison pass. GPU pointer-table execution remains
unverified; no performance claim. Continue with fixed/adaptive spatial
assembly and invalidation under P3B.

At `f093d54`, the operator cache revision diagnostic now checks forward and
enriched workspace outputs against direct kernels, in-place test-mode value
changes, and storage-revision invalidation. It passes within `1e-12`; the full
Release CPU app and diagnostics aggregate build passes. GPU pointer execution
remains unverified.

At `5bd9b39`, forward and enriched Brinkman address tables now have separate
workspaces to avoid same-rank cross-role cache reuse. The operator diagnostic
checks distinct equal-rank spaces, in-place value changes and revision refresh
against direct kernels within `1e-12`; full CPU aggregate builds pass. GPU
execution remains unverified.
Resume at the current working tree: `rom_volume_constraint_t%evaluate_design`
owns raw Brinkman design retrieval plus volume evaluation, replacing duplicate
fetch logic in `rom_problem`. Aggregate Release CPU app/diagnostic build passes;
runtime check and commit remain. Then continue fixed/adaptive assembly and
other substantive incomplete architecture packages. See
`docs/rom/refactor_progress.md` and `docs/rom/refactor_validation.md` for gate
status and evidence.
Scalar transport cache compatibility is now owned by `rom_operators_t`; its
validity flag and rank keys are private. `rom_problem` keeps CPU eligibility
and calls owner invalidation/reuse methods. The Release CPU app and diagnostics
aggregate build pass; `ROM_rugby_ball_operator_cache_revision_diagnostic`
passes real one-rank forward/test cache rank checks. Continue with the next
substantive assembly/basis ownership gap; G2/G3/G6/G8 remain open.

Scalar-mixing objective cache state is now private to `rom_operators_t` too.
Objective assembly uses owner methods for cache reuse/publication, and problem
reinitialization uses owner invalidation. The same operator cache diagnostic
passes matching, mismatched and invalidated key checks.

Fixed/adaptive canonical initial projection is centralized in
`rom_initial_projection.f90`, with scratch leases and trial-Gram solve owned
by the projection component. CPU app/aggregate build, adaptive smoke (8 modes,
objective `1.88349396E+01`), F:A regression and one-rank assembly comparison
pass. Continue the fixed/adaptive operator ownership work and outstanding
G2/G3/G6/G8 gates.

`rom_volume_constraint_t%write_gradient_array` now owns the legacy host-array
gradient path as well as transfer/scaling policy. Its CPU diagnostic covers
max/min signs and scales in matrix and array representations and passes.
The public disabled volume evaluation also routes through the owner and keeps
the `-1` sentinel; the same mini-case diagnostic passes.

Active velocity-basis diagnostics now own their Neko scratch fields in
`rom_basis_t`. The adaptive smoke exits 0 at 8 modes/objective
`1.88349396E+01`, with clean scratch teardown.

Operator cache-hit counters are now private too; problem and objective modules
use owner methods. The CPU aggregate build and cache owner diagnostic pass.

At `5f120d3`, fixed metric preparation and spatial-block publication joined
adaptive spatial assembly in `rom_operators_t`. The CPU aggregate and adaptive
scalar smoke pass. Independent review confirms metric validation remains
before coefficient/cache setup. Fixed full-stress and constrained E-space
production comparisons remain open.
At `62b2c73`, candidate field output uses basis-owned velocity/scalar
reconstruction. The CPU app and adaptive scalar smoke pass; full schema/replay
validation remains open under G8.
At `5a1676a`, the active trial/test storage-sharing rule is queried from the
basis owner by both materialization and adaptive updates; the basis/cache
diagnostic passes.

Latest active source package: test-role dictionary storage is private to
`rom_basis_t`; reader/objective/audit/problem callers use basis-owned rank,
row-count and borrowed export-view operations. The CPU application and
nonorthogonal and operator-cache diagnostics build/pass, including the
nonorthogonal trajectory/objective/sensitivity checks. The constrained
production comparison remains the first unfinished integration package.

Follow-on source package makes the trial matrix private too. Export and
streamed closure fitting bind borrowed basis-owned views; scalar boundary
projection is now a basis operation. The CPU application and diagnostics
aggregate build, nonorthogonal/cache/scalar transport diagnostics and adaptive
scalar smoke pass. The constrained CPU production comparison remains open.

At `2630dd8`, closure JSON parsing and compatibility validation moved into the
memory, spatial POD, URANS and eddy-viscosity owners. The CPU aggregate and
closure owner diagnostics passed as recorded; independent source review found
no blocker, but could not rerun diagnostics because this environment's
`mpi4py` cannot import `MPI`. Multi-invalid configuration error precedence can
change. The constrained CPU production comparison and streamed closure
production fitting remain open. Continue with a substantive architecture item
while the prior 2+2 streamed case runs; do not launch a competing MPMD job.

At `56703e0`, the basis now owns the full adaptive design update, including
candidate transform scratch, mode application, derivative rebuild, optional
mode diagnostics, and revision advancement. The problem retains only sequence
and timing aggregation. The CPU app and diagnostic aggregate compile; the
adaptive sensitivity smoke passes at the established 8-mode objective. Terra
interface review passes with no blocker; non-scalar and alternate transform
paths remain unverified. Continue substantive architecture work;
constrained production, streamed closure, accelerator and final integration
gates remain open.

At `81b8796`, FOM and ROM volume constraints share the native inequality and
raw density-sign definitions. The objective-definition diagnostic was updated
to the current evaluator/cache APIs and now explicitly sets its viscous domain;
the CPU diagnostic passes and Terra G6 review found no blocker. Continue with
remaining closure/objective and problem-driver ownership gaps; the constrained
production and streamed-closure cases remain open.

At `4814b03`, FOM and ROM volume-constraint JSON attributes now use one native
reader while retaining separate mapping policy. CPU app and objective
diagnostic pass; Terra review found no blocker. Remaining objective/closure
integration and the large production comparisons are still open.

At `b3a0157`, eddy-viscosity energy and derivative scaling now come from the
closure owner; fit-window selection is in the fitting module, removing the
objective/closure dependency cycle. The ratio 0/2 included/excluded diagnostic
passes, as do the CPU app and full diagnostic aggregate build. Terra G6 review
passes. Continue with the remaining problem-driver decomposition; the fixed
assembly routine is still the largest direct orchestration block.

At `bd79603`, weighted uniform-coefficient validation moved into the operator
owner with its formula and call order unchanged. CPU aggregate build,
objective-definition diagnostic and adaptive scalar smoke pass; Terra review
found no blocker. The fixed assembly orchestration and constrained/streamed
integration gates remain open. The existing 2+2 MPMD case still runs on an
older executable; do not start a competing production case.

At `76ed50c`, adaptive scalar cache eligibility moved into the operator owner.
CPU aggregate build, cache revision diagnostic and adaptive scalar smoke pass;
Terra review found no blocker. Enriched constrained production reuse and GPU
remain unverified. Continue the remaining problem-driver ownership and open
CPU integration work without launching a second MPMD case.

At `13449ff`, fixed adaptive scalar transport cache setup/invalidation also
moved to the operator owner. CPU aggregate build, cache diagnostic and
adaptive scalar smoke pass; Terra review found no blocker. Constrained
enriched production reuse remains unverified; proceed with other ready driver
ownership tasks while the prior MPMD case runs.

At `b5fd260`, basis-reception cache invalidation is centralized in the
operator owner and duplicate resets were removed from the dispatcher. CPU
aggregate build, cache diagnostic and adaptive scalar smoke pass; streamed
Petrov/constrained receives remain unverified. Continue ready architecture
and CPU integration work while the existing MPMD run proceeds.

The current integrated library also builds the non-ROM `mma` example. Its
one-rank CPU smoke in `/tmp/neko-top-native-mma-smoke` exits 0 and converges
after 15 iterations. This establishes a native FOM/optimizer smoke only;
integrated ROM comparisons and G8 remain open.

At `9b106fa`, the combined URANS/memory/spatial closure module is split into
one shared capability/compatibility contract and three concrete closure
owners. Procedure bodies are unchanged. The CPU application and diagnostic
aggregate build; URANS full-stress/projection, memory-fit, spatial-fit and
time-varying BDF1 diagnostics pass. Terra review found no missing symbols or
dependency cycle. A common residual/derivative contribution contract and
streamed production closure comparisons remain open.

At `631bfd8`, closure capability union/intersection moved from `rom_problem`
into the shared closure contract. The memory-owner diagnostic checks active,
inactive, unsupported, and closure-free cases; CPU build and diagnostic pass;
Terra review confirms the former defaults and intersection rules. At
`16e242a`, fixed/adaptive assembly writes the quadratic tensor directly into
operator-owned storage, removes the temporary full tensor and copy, and keeps
same-rank matrix allocations across adaptive updates. CPU assembly equivalence
passes at 1 and 2 ranks; Terra review passes CPU lifecycle and equation-order
checks. GPU mirror behavior remains unverified.

Latest source package `b45ad54` extends operator-owned reuse to fixed/adaptive
forward linear, implicit and constant blocks, removes their scratch containers
and fixed publication copy, and makes same-shape lift/diffusion kernels
allocation-aware. The aggregate CPU build, cache diagnostic, 1/2-rank assembly
comparisons, and adaptive smoke pass; Terra review found no alias/lifecycle
blocker. The common closure residual/derivative contract, constrained enriched
production comparison, GPU path, and integrated G8 remain open. Continue with
the first unfinished package in the canonical ledger.

Latest source package `432c961` unifies compatible fixed explicit/implicit
linear closure contributions for memory and eddy viscosity behind one
abstract method; their resulting model blocks remain the exact residual and
derivative terms. Memory auxiliary-state and URANS time-varying paths stay
specialized. CPU owner and BDF1 diagnostics plus the adaptive smoke pass, and
Terra review found no sign/placement issue. The first unfinished package is
the remaining fixed-assembly ownership review; G2/G3/G6/G8 are still partial.

Latest source package `5d6e92e` moves fixed objective block storage preparation
into the operator owner. CPU aggregate build, cache revision diagnostic and
adaptive smoke pass. Continue CPU architecture work on production closure-fit
integration and basis role storage; G2/G3/G6/G8 remain open.

Latest source package `a4701ec` moved ordinary streamed reference projection into the basis owner and removed duplicate recovery/weight-staging code from eddy-viscosity and memory fitters. Terra review found a borrowed-pointer lifetime ambiguity, repaired at `89390de` by passing the owned matrix directly. CPU app build passes; no production streamed closure fit was run, so G6 stays open.

At `c5531fa`, fixed and adaptive assembly share the simulation initial-state projection adapter; CPU aggregate build, cache lifecycle diagnostic and adaptive smoke pass. The latest source is `c5531fa`; G2/G3/G6/G8 remain open.

Terra review of `a4701ec`/`c5531fa` found a borrowed-pointer lifetime ambiguity; `89390de` now passes the owned dictionary directly and the CPU app builds. The unused driver objective-window wrapper was removed at `18711df`; CPU app/example builds pass. At `87723ca`, production lift validation consumes the configured URANS owner policy; CPU aggregate build, lift decomposition and URANS owner diagnostics pass. Streamed production closure fit remains unverified.

At `87723ca`, production lift validation consumes the already configured URANS owner state instead of reparsing its JSON mode; standalone lift behavior remains. CPU aggregate build, lift decomposition and URANS owner diagnostics pass. Latest source: `87723ca`.
