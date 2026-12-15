# ROM architecture

## Runtime ownership and data flow

`rom_problem_t` coordinates the runtime problem: it owns/configures the active
basis and operators, streamed reference lifecycle, reduced model, objective
and constraints, sensitivity/optimiser integration, diagnostics and output.
It is a coordinator, not a second solver framework. The numerical components
have narrower owners:

- `rom_basis_t` owns working/reference basis vectors, family metadata and
  revision tracking, configured rank selection, trial/test metric assembly,
  orthogonalisation, projection, transform and family handoff. Adaptive
  velocity transform application and velocity/scalar derivative preparation
  are one narrow basis-owned update. Detailed basis operations are separated
  into `rom_basis_*` modules.
- `rom_lift_t` owns GLL lift vectors and gradients; `rom_overintegration_t`
  owns GL coefficients, interpolation and Neko dealiasing state.
- `rom_operators_t` owns reduced fixed operators and projected tensors.
  `rom_assembly` provides spatial operator kernels. Fixed and adaptive
  assembly use the same basis-owned trial/test metrics and operator kernels;
  revisions remain explicit and conservative invalidation is retained where
  equivalence is unresolved.
- `rom_model_t` privately owns reduced coefficients and exposes residual/Jacobian,
  mass-action, BDF1 step-matrix/factor and operator-export operations.
  `rom_time_scheme` owns BDF1 integration/trajectory state and `rom_adjoint`
  owns discrete reverse propagation. Dense factors live with the model's BDF1
  factor owner; the integrator and adjoint do not read model matrices directly.
- `rom_closure_list_t` owns the active memory, spatial, eddy-viscosity and
  streamed URANS closure instances; each concrete closure owns its calibration
  and runtime data. The list exposes narrow operator, objective-contribution,
  auxiliary-state, time-varying-reference, spatial-fit and diagnostic
  capabilities. The spatial closure's numerical POD fit remains in
  `rom_spatial_closure_fit`.
- `rom_objective_list_t` owns polymorphic reduced objective instances.
  `rom_objective_components` contains the common quadratic kernels and
  instance-owned mask, reduced coefficient, logging, direct-density and basis
  cotangent state. Objective definitions are adapted from initialized FOM
  objective definitions. Production design-only constraints are evaluated
  through the initialized Neko-TOP `problem_t` constraint list and its design
  mapping; ROM does not own a duplicate volume constraint.
- `rom_projection_operator` implements Neko's `ax_t` integration point and
  uses linked KSP/PC, coefficient, gather-scatter, BC and scratch-registry
  infrastructure. `rom_sensitivity`, `rom_vector_potential` and
  `rom_model_export` own sensitivity/transformation/export contracts.

Data flow is: streamed references and basis/lift/overintegration owners feed
spatial assembly; governing reduced operators and closure contributions feed
the reduced model; the BDF1 scheme produces trajectories consumed by the
objective list and adjoint; objective and residual derivatives are accumulated
and mapped through the existing design and constraint machinery. Full-order
fields are not reconstructed at every reduced step.

## Numerical and backend contracts

Spatial weights, weak derivatives, continuity/BC projection, lift terms,
closure calibration, objective windows and optimizer mappings retain their
existing discrete definitions. `rom_glsc*_assembly_contribution` returns
rank-local values on the host and Neko-global values on the device; callers
declare this state through the required `already_global` argument to
`rom_reduce_buffer`. Host-local reductions are packed before the communicator
reduction, and already-global device contractions bypass it explicitly. A
one-/two-rank contract diagnostic checks both paths. No additional device
mirror is introduced for host-only dense algebra. The CPU `dp` large-rank convection branch reuses linked Neko
`mxm_wrapper` with bounded temporary panels; device, small-rank and unsupported
precision execution retains the prior contraction path.

## Open integration and science work

Several long `rom_problem` routines still coordinate substantial work,
especially adaptive mode sensitivity and fixed/adaptive operator refresh.
Constrained basis reception, objective mask setup and adaptive basis derivative
preparation already route through their owners. CPU focused checks cover these
owners; production streamed closure-fit and constrained F/A equivalence still
need integrated comparisons.

G2 remains partial: the observed projection-transpose and admissibility
failures are documented baseline defects, and operator-cache lifecycle/science
is not claimed as a complete pass. G6 lacks production closure-fit and
constrained optimizer equivalence. G7's blocked convection path has focused
CPU evidence but distinct Petrov ranks, representative case timing, GPU/HIP
and other precision are unverified. These gaps and the available regression
matrix are tracked in [validation](refactor_validation.md); architectural
choices are recorded in `.agents/DECISIONS.md`.

## §19 design review against the current source

This is a source review, not a claim that the acceptance checklist is closed.

| Review question | Current source and evidence | Remaining limitation |
|---|---|---|
| Where are large allocations owned? | GLL trial/test/reference modes, gradients, rank/provenance metadata and revision keys are in `rom_basis_t` (`sources/rom/basis/rom_basis.f90`). GL interpolation and dealias storage is in `rom_overintegration_t`. Governing reduced matrices, tensors and their caches are in `rom_operators_t` (`sources/rom/operators/rom_operators.f90`). Objective masks/quadratic terms and concrete derivative workspaces are owned by objective instances (`sources/rom/objectives/rom_objective_components.f90`). Closure calibration/runtime state is owned by instances in `rom_closure_list_t`. The BDF1 trajectory and factorization live with the integrator/model. | `rom_problem_t` still owns extensive orchestration workspaces, matrices, configuration and audit metrics. `rom_problem_export_view_t` remains a broad borrowed view. Not every temporary/full-dimensional staging allocation has been shown necessary or removed. |
| Can objectives be added locally? | The objective list stores polymorphic wrappers and dispatches assembly, evaluation, direct density, basis cotangent and logging without naming concrete production objectives (`rom_objective_list.f90`). A test-only objective attaches through that interface. Same-kind viscous and Brinkman instances pass isolated list-level weight/mask/window and superposition checks. | Production adapters register through `rom_objective_factory` and build registration; full-model multi-window/mask sensitivity and integrated adaptive cotangent checks remain incomplete. |
| Can closures be added locally? | Concrete instances are factory-created into the closure list. Consumers use linear, objective, auxiliary, time-varying and fitting capability contracts (`rom_closure_contract.f90`). Two same-type fixed eddy-viscosity CASE instances retain separate scales, and two test-only linear instances compose in the governing residual. | `rom_closure_list.f90` still uses capability `select type` dispatch and enforces singleton cardinality for auxiliary/time-varying/objective capabilities because BDF1/adjoint consumers do not support multiple instances. A new specialized capability can require list/consumer edits, so complete local extensibility is not demonstrated. |
| Can transformations be added locally? | The minimal abstract contract and shared velocity-column helpers live in `rom_basis_transform.f90`; built-ins are isolated in `rom_builtin_basis_transforms.f90`, while the runtime factory is separate. A new transform can define its type and methods in an independent module, then register that module in the factory without editing the basis owner or existing concrete types. Projected and vector-potential operations use overrides, not transform-type branches in the base contract. The separate-module manufactured extension and JVP/VJP pairing pass. | Projected/vector-potential production derivative runs and some transformation-specific compatibility paths remain unverified. |
| Do generic algorithms use mathematical interfaces? | The objective list is consumed by generic sensitivity and logging paths; closures contribute through residual/capability interfaces; the time scheme and adjoint consume reduced residual/auxiliary-state operations. The optimizer no longer enumerates objective or closure names. | `rom_problem_t` still keeps borrowed pointers for selected singleton closure capabilities and resolves many policies/configuration fields itself. `rom_optimizer_step` remains audit-heavy and long. |
| Are FOM objectives and constraints reused? | Reduced objective initialization consumes each initialized FOM `objective_rom_definition_t`; objective log order is validated. The optimizer calls `problem%evaluate_constraints` and uses Neko-TOP mapping/sensitivity machinery. The case-backed diagnostic passes three objective definitions and constraint mapping. | The interleaved auxiliary-objective definition fixture is unavailable; Neko-TOP's current constructor appends that auxiliary functional after CASE objectives. Non-ROM constraint regression coverage is not part of this final-source run. |
| Are trial/test representations shared safely? | Equal-space basis storage aliases trial/test data when rank and constrained-boundary requirements prove identity. The ownership diagnostic checks GL alias identity in the shared case and non-aliasing for independent spaces. Cache keys include basis value/storage and lift revisions; same-rank changes invalidate data. | Full spatial staging lifetime, recycling/projection provenance and every GLL/GL duplicate have not received a complete allocation-by-allocation proof. |
| Are communication and weighting clear? | CPU spatial contributions are rank-local, accumulated in extended precision and reduced once in a packed collective. The reducer requires an explicit already-global declaration; device reductions use the linked Neko global kernels and bypass a second collective. Mass weighting remains in spatial contraction inputs. New rank-local/global contract diagnostics pass on one and two ranks, and the two-rank time-varying BDF1 closure check passes. | Device local/global kernel scopes still follow the linked backend implementations; uniform rank-local device contractions and GPU/HIP/OpenCL execution remain unverified. |
| Which duplicated implementations were removed? | Objective quadratic evaluation/differentiation is shared; fixed/adaptive spatial assembly shares kernels; CPU blocked convection reuses linked BLAS; BDF1 dense solves use LAPACK; production ROM volume constraint duplication was removed. | Device-local contraction, some fixed/adaptive lifecycle duplication and output/export binding remain. |
| Is the public ROM problem API small? | Owned basis, objective/closure lists, lift, trajectory and reduced model are private; callers use evaluation results, mapped sensitivity and a few borrowed owner accessors. | `forward_ready` and selected diagnostic workspaces remain public, borrowed mutable access is available to specialized consumers, and the export view carries many raw component pointers/settings. |
| Did complexity genuinely decrease? | Concrete objective/closure/transform state moved to mathematical owners; production constraint mapping is reused; optimizer setup, evaluation, candidate validation and assessment are explicit workflow helpers. | The core workflow still spans large `rom_problem` and optimizer routines. The export view is still a broad state-transfer record. The current source therefore demonstrates real ownership and polymorphism improvements, but not a fully minimized public surface or a uniformly local extension cost. |

The focused checks and clean CPU MPMD are listed in
[`refactor_validation.md`](refactor_validation.md). The open integrated
scientific checks, device communication contract and final acceptance gaps
remain in [`refactor_progress.md`](refactor_progress.md).
