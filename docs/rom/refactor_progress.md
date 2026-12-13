# ROM refactor progress ledger

State: **ACTIVE**. Integration branch: `ROM_REFACTOR_LUNA`. Latest source
implementation: `222bddc` (closure-owned calibration lifecycle);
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
| G4–G5 time, adjoint, transforms and sensitivity | PARTIAL / UNVERIFIED | Reduced BDF1 and nonorthogonal exact-adjoint/sensitivity regressions pass. The production mapped pullback diagnostic still fails its existing pairing gate; projected-adjoint runtime remains unverified. Adaptive exact-sensitivity smoke passes with the existing experimental algebraic admissibility warning. |
| G6 closures and objectives | PARTIAL | URANS, memory and spatial POD have separate concrete owner modules behind the shared capability/compatibility contract; their procedures and equations are preserved. Fixed explicit/implicit linear contributions now share an abstract method for memory and eddy viscosity; model residual/derivative blocks retain the original placement. Memory auxiliary state and URANS time-varying terms remain specialized. Objective/constraint definitions are owned and native objective-definition checks pass. Streamed production memory/eddy/spatial fitting and constrained optimizer equivalence remain unverified. |
| G7 native reuse | PARTIAL | CPU `dp` LAPACK and bounded `mxm` paths have focused equivalence evidence. Host contraction and allocation cleanups pass 1/2-rank CPU assembly equivalence. Persistent device table ownership is retained, but GPU/HIP kernels, allocation lifetimes and accelerator timing are unverified. Native SEM replacement remains optional absent equivalence/performance evidence. |
| G8 integration and final review | PARTIAL | `neko-top`, `ROM_low_Re_mini` and the complete diagnostic aggregate compile on CPU. Focused diagnostics and a one-rank non-ROM MMA optimizer smoke pass; the aggregate is not an executable suite. Final integrated scientific comparisons and independent final review remain open. HPC remains unverified and is not submitted without established permission. |

## Current implementation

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

## First unfinished package

Continue CPU architecture work after encapsulating the URANS, memory, spatial
POD and eddy-viscosity closure configuration/calibration fields behind owner
methods (`0476237` through `82e256f`). Next inspect whether the remaining
objective/constraint configuration flags and closure fitting orchestration
have narrow owner APIs that remove duplicate production behavior. Do not move
`rom_problem_assemble_fixed` wholesale: it already delegates basis preparation,
metrics, spatial assembly, objective-block lifecycle, projection and closure
fitting. Preserve the specialized memory state and time-varying URANS paths.
Production streamed closure fits and constrained optimizer equivalence remain
unverified. G2/G3/G6/G8 remain partial.

At `2630dd8`, closure JSON configuration and compatibility checks moved into
the concrete memory, spatial POD, URANS and eddy-viscosity owners. The closure
owner CPU diagnostics and aggregate build passed as recorded. Independent
review found no blocking source issue, while noting that first-error precedence
may differ when multiple independent settings are invalid. The independent
diagnostic rerun could not execute because system `mpi4py` cannot import
`MPI`; streamed production closure fitting remains unverified.

At `56703e0`, `rom_basis_t%update_from_design` takes ownership of candidate
transform setup, scratch lifecycle, active mode application, derivative
preparation, optional diagnostics, and basis revision advancement. The problem
driver now supplies mesh fields/maps and policy, then accumulates the returned
timings. CPU app and diagnostic aggregate builds pass; the adaptive sensitivity
smoke exits with its established 8-mode objective of `1.88349396E+01`. The
experimental algebraic warning remains, and vector-potential runtime
convergence is still unverified. Independent Terra review passed with no
blocking finding and reproduced the scalar algebraic smoke. No-scalar,
projected and vector-potential runtime paths remain open.

Adaptive local spatial-block construction has now moved to
`rom_operators_t%assemble_adaptive_spatial_blocks`; the driver retains only
lifecycle/cache policy, timing accumulation and state reprojection. Aggregate
CPU build, cache lifecycle diagnostic and adaptive scalar smoke pass. The
constrained enriched production comparison remains the next G3 check; the
available smoke does not cover that branch. G2/G3/G6/G8 remain partial.

P1B output and export responsibilities now live in explicit IO modules;
`rom_problem` retains only sequencing, basis reconstruction, metadata/value
snapshot preparation, and export-view binding. Physical adjoint coefficient
conversion belongs to `rom_adjoint`, and teardown calls the output owner
directly. P1B implementation is complete. G1 passes for the available
representative CPU scope; broader schema/replay coverage remains part of final
G8 integration. Continue with the remaining G2/G3/G6/G8 evidence. The active 2+2
`ROM_low_Re_mini`/Python SST run still uses an older executable and holds four
CPUs; as of 2026-12-13 it was at step 874 of 1233 (70.87%). It is not evidence
for the current source. Avoid a competing full MPMD run while it remains active;
keep doing independent CPU architecture work and focused checks. At `27069f3`,
the per-candidate enriched implicit matrix now
uses the Neko scratch registry instead of allocating and freeing a dense
matrix each evaluation. The Release CPU app and diagnostics aggregate compile;
the live constrained candidate runtime is not exercised by this compile.
At `34a8ac2`, adaptive candidate preparation reuses its reference-difference
vector as the temporary D field, removing one design-sized scratch vector.
Transform JVP/VJP, the CPU adaptive smoke and the full diagnostic aggregate
build pass; the smoke retains the experimental algebraic warning.
At `5b75623`, capability union/intersection composition moved to the closure
contract type. The integrated Release CPU app and diagnostic aggregate build
pass; no closure support flags or mathematical behavior changed.
At `9ef73e0`, the existing memory/eddy closure owner diagnostic also checks
capability union and fail-closed adjoint intersection; it passes with the
recorded memory-fit residual.
At `1ca3365`, the redundant problem reference-free wrapper is removed; basis
teardown now goes directly through the basis owner. The CPU basis/cache
lifecycle diagnostic passes.
At `7f61099`, the URANS receive pass-through that accepted the full problem is
removed. Case-backed owner projection errors remain zero; streamed receive is
still unverified.
At `4a3acf0`, physical-adjoint output conversion reuses its dense solve and
RHS storage across same-shape writes. The reduced BDF1 transpose/FD diagnostic
and full CPU aggregate build pass.
At `2c10c82`, that diagnostic also exercises rebuilding the workspace for a
changed reduced rank and RHS shape; the check passes.

At `49beeb5`, `rom_problem_add_adaptive_mode_density` delegates its full
mathematical pullback and scratch lifecycle to `rom_sensitivity`, keeping only
guards, owner lookup, scalar policy construction and timing aggregation. The
Release CPU app and full diagnostic aggregate build pass. The adaptive smoke
retains 8 modes and objective `1.88349396E+01`; transform JVP/VJP error is
`3.4694e-18`. Exact commands and scope limits are in
[refactor_validation.md](refactor_validation.md). Next continue with shared
fixed/adaptive assembly and remaining closure fitting ownership. G2 and the
integrated G3/G6/G8 gates remain partial.

At `03c9f84`, eddy-viscosity calibration selection and memory fit eligibility
move into their respective closure fitting modules. The problem passes narrow
owner inputs; closure mathematics and fit criteria are unchanged. The CPU app
and diagnostics aggregate build pass. Memory/eddy and spatial owner
diagnostics pass, with memory residual `3.88345e-16`, eddy ratio `2.5`, and
zero manufactured eddy/spatial residuals. Streamed production fits remain
unverified. Continue with any remaining problem-owned closure configuration
or the next substantive basis/operator ownership item; The new shared reference projection has only compile and adjacent diagnostic coverage; streamed production fitting remains unverified. G2/G3/G6/G8 remain
partial.

At `bac6ab0`, forward and constrained enriched candidate PDE Brinkman
assembly now belongs to `rom_operators_t`, including reusable scratch and
distinct forward/test timing. `rom_problem` sequences operator, objective and
volume owners without candidate-output aliases. The Release CPU app and
diagnostic aggregate compile; adaptive candidate smoke, one-rank assembly
equivalence and nonorthogonal F:A regression pass. P3B remains partial: unify
fixed/adaptive spatial assembly and verify selective invalidation and
constrained enriched integration. G2/G3/G6/G8 remain partial.

At `9c923e6`, the operator owner retains a high-water result workspace for
forward and enriched Brinkman contractions; legacy callers retain the
allocating adapter. This keeps workspace ownership with candidate operators
and changes no arithmetic. The Release CPU app/diagnostic aggregate build,
adaptive smoke, one-rank assembly comparison and nonorthogonal F:A regression
pass. No performance claim is made. Continue P3B with fixed/adaptive spatial
assembly and invalidation; G2/G3/G6/G8 remain partial.

At `ab62655`, the same owner retains Brinkman test-vector address tables and
refreshes them by active storage revision and test rank. The CPU aggregate,
adaptive smoke and one-rank assembly comparison pass. GPU pointer-table
execution remains unverified and no performance claim is made. Continue P3B
with fixed/adaptive spatial assembly and invalidation; The new shared reference projection has only compile and adjacent diagnostic coverage; streamed production fitting remains unverified. G2/G3/G6/G8 remain
partial.

At `f093d54`, the operator cache revision diagnostic compares workspace
forward/enriched blocks against direct kernels, updates test values in place,
and changes the storage revision. All comparisons pass within `1e-12`; the
diagnostic and full Release CPU aggregate build pass. Device pointer execution
remains unverified.

At `5bd9b39`, the operator owner separates forward and enriched retained
address tables to avoid cross-role cache reuse for equal ranks. The diagnostic
exercises distinct equal-rank test spaces, in-place value changes and storage
revision refresh against direct kernels; it passes within `1e-12`. The CPU
aggregate builds. Device pointer execution remains unverified.

At the current volume-constraint ownership package, raw design retrieval and
evaluation are consolidated in `rom_volume_constraint_t%evaluate_design`.
Candidate assembly and the optimizer-facing constraint path now share that
owner operation; unmapped design values and their existing disabled-constraint
results are preserved. The Release CPU app and diagnostics aggregate build;
`ROM_rugby_ball_objective_definition_diagnostic` verifies equivalence with
raw-vector evaluation on the mini case and exits 0. Continue reducing remaining
problem-owned fixed/adaptive assembly; G2/G3/G6/G8 remain partial.

At the scalar-transport cache package, adaptive reassembly no longer reads
cache validity or cached ranks directly. `rom_operators_t` now decides forward
and constrained-test rank compatibility independently, while the problem
retains the CPU/backend eligibility policy. The CPU aggregate build and
operator cache lifecycle diagnostic pass. Continue with substantive assembly
and basis ownership gaps; G2/G3/G6/G8 remain partial.

The cache-valid flag and rank keys are now private to `rom_operators_t`, and
all problem-side invalidation goes through the owner method. The diagnostic
builds actual one-rank forward/test cache blocks, checks matching and mismatched
ranks, and passes. No arithmetic or cache eligibility changed.

The scalar-mixing objective cache is now private to the same owner. Objective
assembly delegates rank checks and cache-key publication; the problem driver
uses the owner invalidation method. The aggregate CPU build and operator cache
diagnostic pass with matching, mismatched and invalidated key checks.

Fixed and adaptive assembly now share `rom_project_initial_coefficients` in
the basis projection components. It owns the scratch leases, basis projection,
and trial-Gram solve; callers retain simulation and lifecycle sequencing. The
CPU app and diagnostic aggregate build, adaptive smoke (8 modes, objective
`1.88349396E+01`), F:A regression, and one-rank assembly comparison pass.
Continue with remaining fixed/adaptive operator assembly ownership and open
G2/G3/G6/G8 gates.

The legacy host-array volume-gradient adapter now delegates mask transfer and
gradient scaling to `rom_volume_constraint_t`, matching the production matrix
path's ownership. The objective-definition diagnostic checks both maximum and
minimum gradient arrays on CPU and passes; integrated G2/G3/G6/G8 remain open.
The optimizer-facing volume evaluation now delegates disabled-sentinel handling
to the same owner method; the mini-case diagnostic verifies that sentinel.

Adaptive velocity-basis diagnostics now lease their own Neko fields inside the
basis owner. `rom_problem_update_adaptive_modes` retains the diagnostic policy
and publishes the three resulting metrics; the redundant problem-side field
leases are removed. The adaptive smoke exits 0 with 8 modes and objective
`1.88349396E+01`, and scratch teardown is clean.

Operator cache-hit counters are private to `rom_operators_t`. The problem uses
owner reset/read/record methods, and objective assembly records its scalar
cache decision through the owner. The CPU aggregate build and cache lifecycle
diagnostic pass, including metric reset/read checks.

Scalar transport metric cache storage is private to the operator owner too.
Adaptive reassembly delegates cached trial/test metric construction and build
time reads to that owner. The Release CPU app and diagnostics aggregate build,
the operator cache revision diagnostic, and adaptive sensitivity smoke pass.
Continue with remaining closure/basis ownership and P3B invalidation work;
G2/G3/G6/G8 remain partial.

P3B invalidation now keys scalar transport blocks by scalar-mode value and
storage revisions as well as ranks. A first broad active-basis key caused the
adaptive smoke's scalar-cache assertion to fail after velocity-only updates;
the corrected scalar-specific revisions preserve that reuse while rejecting
same-rank scalar changes. CPU app and targeted build, cache revision diagnostic,
and adaptive smoke pass. Lift/design invalidation paths and integrated P3B
coverage remain open; G2/G3/G6/G8 remain partial.

Objective trajectory evaluation now reads its configured spatial domain measures
from `rom_objective_config_t`, removing duplicate configuration plumbing through
`rom_problem`. No formula changed. The CPU app and diagnostics aggregate build,
objective algebra diagnostic, native objective-definition diagnostic, and
adaptive smoke pass. Continue P3B dependency invalidation and remaining closure
integration; G2/G3/G6/G8 remain partial.

Physical sensitivity now consumes the objective owner for Brinkman activation,
mask and normalization. Exact/projected raw-density checks and adaptive smoke
pass after the interface change. The objective and URANS configuration
ownership changes compile in the integrated CPU aggregate. Continue with P3B
lift/design invalidation and remaining streamed closure integration; G2/G3/G6/G8
remain partial.

Scalar-mixing objective cache reuse now also checks scalar-mode value/storage
revisions, closing the second same-rank scalar cache invalidation path. The
operator cache diagnostic and adaptive smoke pass; CPU app and diagnostics
aggregate build pass. Continue P3B lift/design invalidation paths and integrated
constrained coverage; G2/G3/G6/G8 remain partial.

URANS activation and molecular full-stress selection now belong to the URANS
closure owner, preserving adjoint/fluid fallback and nut-field override
precedence. The integrated CPU aggregate builds; its owner diagnostic exercises
default, explicit full-stress and disabled states and passes with zero projection
errors. Continue P3B lift/design invalidation and remaining streamed closure
integration; G2/G3/G6/G8 remain partial.

Scalar transport and scalar-mixing cache keys now also include the scalar lift
staging revision. Metric-only cache reuse remains basis-keyed because those
blocks contain no lift. The cache revision diagnostic and adaptive smoke pass;
the full CPU aggregate builds. Continue P3B candidate design invalidation and
integrated constrained coverage; G2/G3/G6/G8 remain partial.

Scalar diffusivity field preparation and its scratch leases now belong to the
operator owner, using the same Neko field kernels and vector publication path.
The one-rank CPU assembly comparison and adaptive smoke pass after extraction;
P3B design invalidation and constrained integration remain open.

The operator cache diagnostic now changes mapped design at fixed ranks and
storage revision and compares forward/enriched Brinkman and lift outputs to
direct kernels within `1e-12`; it passes. Continue constrained candidate
integration and any remaining invalidation edges; G2/G3/G6/G8 remain partial.

The scalar diffusivity owner extraction also passes the two-rank CPU assembly
comparison. Diffusivity field error is zero and the largest packed-vs-legacy
relative error is `2.06e-16`, within `5e-13`. Constrained candidate integration
remains open.

## Resume and records

`.agents/PROGRESS.md` is the short resume pointer. `.agents/DECISIONS.md`
records accepted interface choices and rationale. This ledger summarizes phase
gates; exact commands, fixture changes, outputs, tolerances and failures are in
[refactor_validation.md](refactor_validation.md). No completion claim is made
while required gates or substantive packages remain open.

Fixed metric preparation and spatial-block construction now use the same
operator owner and shared forward spatial kernel. The fixed path keeps its GL,
full-stress, scalar-cache, and constrained-test policies; the problem driver
keeps setup and lifecycle sequencing. CPU aggregate and adaptive scalar smoke
pass, with an independent ordering/ownership review. Full-stress and
constrained E-space production comparisons remain unverified.

The candidate field-output path now uses the basis owner's velocity and scalar
reconstruction operations rather than duplicating mode expansion in the
problem driver. CPU app build and adaptive scalar smoke pass; full output
schema/replay validation remains in G8.

The basis now answers whether active trial/test vector tables may share
storage; materialization and adaptive updates use the same owner predicate.
The cache/basis ownership diagnostic passes, including Galerkin sharing and
Petrov/constrained rejection cases. G2's larger transpose/admissibility and
constrained handoff checks remain open.

Test-role dictionary metadata and independent matrix storage are now private
to `rom_basis_t`. Reader, objective, audit and problem code use basis-owned
rank/row queries and a borrowed matrix view for export. The CPU application,
nonorthogonal dictionary diagnostic and operator-cache ownership diagnostic
build and pass. The constrained production comparison remains the first
unfinished integration package.

The host trial matrix is now private to the same basis owner. Export and
streamed closure fitters use borrowed views, diagnostics copy only selected
rows, and scalar BC restriction is a basis operation. The aggregate CPU build,
nonorthogonal/cache/scalar transport diagnostics and adaptive scalar smoke
pass. The constrained production comparison remains open.

At `81b8796`, FOM and ROM volume constraints share the native inequality and
raw density-sign definitions. The focused objective-definition diagnostic
passes and independent Terra review confirms the scalar contracts match. ROM
mapping rejection and the FOM's mapping/mask path are unchanged. Streamed
closure and full optimizer comparisons remain open.

At `4814b03`, both paths also read the common volume constraint name, mask,
limit, min/max flag and mapping presence through one native JSON helper. ROM
keeps its explicit mapping rejection and the FOM keeps its mapping handler.
The focused CPU diagnostic and independent review pass.

At `b3a0157`, the eddy-viscosity closure owns the energy and derivative scale
used by the ROM viscous objective. Fit-window selection now sits with the fit
implementation, removing the objective/closure module cycle. The objective
diagnostic verifies ratio zero, ratio two included, and ratio two excluded
value/gradient paths; the CPU app and full diagnostic aggregate build pass.
Independent Terra review found no blocker. Streamed fitting and integrated
optimizer comparisons remain open.

At `bd79603`, fixed assembly delegates weighted uniform viscosity/density
validation to `rom_operators_t`; the formula, reduction, threshold, scratch
lifecycle and call order are unchanged. The CPU aggregate build,
native objective-definition diagnostic and adaptive scalar smoke pass.
Independent Terra review passes the ownership move. Continue the ready
architecture and CPU comparison work; G2/G3/G4–G8 remain partial as listed
above.

At `76ed50c`, adaptive scalar cache eligibility now resides with the operator
owner and retains the CPU/backend and revision-key checks. The CPU aggregate,
cache revision diagnostic and adaptive scalar smoke pass; Terra review found
no blocker. Constrained enriched production reuse and GPU remain unverified.

At `13449ff`, fixed scalar cache setup and invalidation also moved to the
operator owner. CPU aggregate, cache revision diagnostic and adaptive smoke
pass; Terra review found no blocker or dependency cycle. Constrained enriched
production reuse and GPU remain unverified.

At `b5fd260`, basis-reception cache invalidation now has one operator-owned
lifecycle entry point, preserving standard-path scalar storage reuse and the
Petrov/constrained invalidation distinction. CPU aggregate, cache diagnostic
and adaptive scalar smoke pass. Streamed receive coverage remains open.

The former 1,444-line closure module is now separated into a shared contract
and concrete URANS, memory and spatial POD owners. Their declarations and all
46 procedure bodies match the former module exactly. CMake and consumers use
the owning modules directly; no compatibility umbrella remains. CPU aggregate
build and focused closure diagnostics pass, and Terra review found no module
cycle. This source-ownership package does not by itself complete the common
residual/derivative contract or the G6 production-fit comparisons.

The shared closure contract now combines active capabilities using the prior
union/intersection rules; the problem driver only gathers active declarations.
The closure-free exact/projected-adjoint defaults and active/inactive/unsupported
combinations pass the memory-owner diagnostic. The reduced quadratic tensor is
now assembled in its operator-owned storage, removing the per-assembly local
tensor and copy. Same-rank adaptive assembly retains matrix allocations. One-
and two-rank CPU assembly comparisons and the adaptive smoke pass. Terra
reviews found no blocking issue. GPU tensor mirror behavior remains
unverified; G3/G6/G8 and broader residual/derivative contract work remain open.

At `b45ad54`, fixed and adaptive forward linear, implicit and constant blocks
join the quadratic tensor in operator-owned storage. Same-rank storage is
retained and reset; fixed/adaptive local scratch and fixed publication copies
are removed. The CPU aggregate build, cache lifecycle diagnostic, 1/2-rank
assembly checks and adaptive smoke pass. Independent Terra review finds no
alias or lifecycle blocker. GPU matrix-mirror behavior and constrained
enriched production assembly remain unverified.


Closure configuration access is now owned by the URANS and memory closure
components, with the spatial closure query boundary validated and under
integration. The focused closure owner diagnostics pass; streamed production
fitting and constrained optimizer equivalence remain unverified. Continue with
remaining closure fitting/operator ownership and shared objective/constraint
simplification rather than moving the problem coordinator wholesale.

Eddy-viscosity configuration/calibration state now also has a validated owner
query boundary; production diagnostics and objective evaluation read through
closure methods. Focused owner/objective diagnostics pass. Production streamed
calibration and the remaining constrained production comparisons remain open.

The volume constraint now owns its enabled/max-min/limit policy behind typed
configuration and query methods. Objective configuration, constraint value and
gradient paths continue to share native definitions. Focused max/min objective
diagnostics pass. Remaining G6 work is the production streamed closure-fit and
constrained optimizer integration evidence; the active older MPMD job still
occupies four CPU ranks.
