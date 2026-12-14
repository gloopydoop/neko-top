# Complete the Neko-TOP ROM architectural refactor

## 1. Context and fundamental problem

Read the original `NEKO_TOP_ROM_CODEX_REFACTOR.md`, the existing progress ledger, the current Git state, and the actual implementation on `ROM_REFACTOR_LUNA`.

An independent review of the latest source snapshot (`so_far7.zip`, commit `be2c5a0`) has identified substantial shortcomings in the refactor.

Although the code has been separated into more modules and `rom_problem.f90` has decreased from approximately 7,384 to 2,410 lines, many of the original architectural problems remain.

The implementation has frequently confused **encapsulation with abstraction**. Moving hardcoded variables and procedural routines into another type or module does not constitute a satisfactory refactor.

The objective was to make the ROM follow the design philosophy of Neko and Neko-TOP:

- Cohesive mathematical objects with meaningful ownership.
- Polymorphism and factories for runtime-selectable components.
- Lists of independent objectives, constraints and closures.
- Reuse of existing numerical infrastructure.
- Generic algorithms that do not depend on concrete scientific implementations.
- High-level code that clearly expresses the numerical workflow.

The current implementation does not sufficiently achieve this.

Do not restart from the original code. Preserve the valuable work already completed, but correct the architectural deficiencies described below.

**The primary measure of success is how many unrelated modules must be modified when a new mathematical component is introduced, not the number of files or lines in `rom_problem.f90`.**

## 2. Inspect existing Neko and Neko-TOP architecture

Before implementing each component, inspect how the corresponding functionality is structured in the actual linked Neko and Neko-TOP implementations.

In particular, examine:

- `base_functional_t`, `objective_t` and `constraint_t`.
- Objective and constraint wrappers, lists and factories.
- `problem_t` and its functional evaluation interfaces.
- Existing design mappings and sensitivity accumulation.
- Runtime-selectable numerical components in Neko.
- Existing field, vector, matrix and tensor containers.
- Scratch registries, device memory management and numerical operators.

Use these as the starting point for the ROM architecture.

Do not invent a parallel infrastructure where an appropriate implementation already exists.

The ROM does not need to inherit directly from every corresponding FOM type. Reduced functional adapters may be more appropriate where inheriting from a full-order implementation would introduce unnecessary spatial reconstruction or computational expense.

## 3. Objectives: implement genuine polymorphic functional objects

This is the highest-priority architectural correction.

Currently, `rom_objective_config_t` contains hardcoded flags, weights, masks and time windows for viscous dissipation, Brinkman dissipation and scalar mixing.

Similarly, `rom_objective_values_t` explicitly stores values for these individual objectives.

The general `rom_operators_t` owns objective-specific matrices and vectors. The sensitivity machinery explicitly handles particular objective types. The optimiser and diagnostic code extract individual objectives by name.

This is fundamentally inconsistent with the existing Neko-TOP objective architecture.

### Required architecture

Introduce a genuine list of polymorphic reduced objective instances, following the existing Neko-TOP wrapper and factory pattern.

For example, conceptually:

```fortran
type :: rom_objective_wrapper_t
   class(rom_objective_t), allocatable :: objective
end type
```

The ROM should own a list of these instances, either directly or through a cohesive functional-list owner.

The abstract objective interface should support the operations genuinely required by the reduced problem, including:

- Initialisation from the authoritative FOM objective definition.
- Reduced operator assembly.
- Objective evaluation.
- State derivative contributions.
- Independently projected adjoint contributions.
- Direct design sensitivity contributions.
- Adaptive basis cotangent contributions.
- Logging and output.
- Lifecycle and cache invalidation.

Determine appropriate interfaces from the actual discrete equations. Do not blindly implement the illustrative procedure names.

Implement independent concrete objectives for the existing viscous, Brinkman and scalar mixing objectives.

### Reuse existing FOM definitions

The CASE file must define each physical objective only once, through the existing Neko-TOP objective list.

Construct the corresponding reduced objective adapters from the initialised FOM functional instances or authoritative shared descriptors.

Reuse existing machinery for:

- Weights and continuation.
- Masks and domain measures.
- Time windows.
- Normalisation.
- Physical coefficients.
- Reference values.
- Functional logging.

Investigate the existing `objective_rom_definition_t` and `get_rom_objective_definition()` interfaces and extend or replace them where necessary.

Do not independently parse the same objective settings again inside the ROM.

Preserve the actual continuation behaviour. If an existing discrepancy prevents reuse, identify and resolve it explicitly rather than silently changing the optimisation mathematics.

### Share quadratic numerical machinery

The existing objectives have a common reduced quadratic representation:

`J(a) = c + b^T a + a^T Q a`

Reuse the successful shared quadratic evaluation and differentiation kernels.

Consider a shared quadratic objective implementation from which the concrete objectives derive, if this provides genuine simplification.

Each concrete objective should own its particular reduced coefficients, masks, caches and derivative contributions.

Preserve rectangular test-by-trial derivatives for independently projected adjoints. Do not assume that all derivatives are square Galerkin derivatives.

### Remove objective-specific knowledge from general modules

Remove hardcoded viscous, Brinkman and scalar mixing objective members from:

- `rom_problem`
- `rom_operators`
- `rom_sensitivity`
- `rom_optimizer`
- General diagnostic and export machinery.

Distinguish objective-specific operators from governing-equation operators.

For example, the momentum equations legitimately require Brinkman damping and viscous diffusion. Those physical operators belong in the governing model. The corresponding objective matrices belong in the objective instances.

An inactive objective must not allocate its masks, matrices or derivative workspaces.

Multiple objectives of the same type, with different weights, masks or time windows, should be independently representable. Remove architectural restrictions such as `duplicate viscous objective` where the underlying mathematics supports multiple instances.

Unsupported FOM objective types should produce a clear ROM compatibility error.

## 4. Closures: make the internal architecture match the CASE interface

The user-facing closure list is now satisfactory, but internally it is largely cosmetic.

`rom_problem_t` still explicitly owns:

```fortran
type(rom_memory_closure_t) :: memory_closure
type(rom_eddy_viscosity_closure_t) :: eddy_viscosity
type(rom_spatial_closure_t) :: spatial_closure
type(rom_urans_closure_t) :: urans_closure
```

It manually selects concrete closures while reading the CASE file and uses hardcoded arrays such as `items(4)` and `active(4)` when determining capabilities.

This must be replaced with a genuine list of active polymorphic closure instances constructed through a factory.

The existing canonical CASE interface must be retained:

```json
"closures": [
    {
        "type": "eddy_viscosity",
        "mode": "fit"
    }
]
```

An omitted or empty list means no active closure.

### Mathematical closure interfaces

The closure abstraction must accommodate genuinely different mathematical contributions:

- Constant forcing.
- Explicit and implicit linear corrections.
- Quadratic corrections.
- Time-dependent operators.
- Auxiliary state dynamics.
- State Jacobians and transpose actions.
- Direct design derivatives.
- Adaptive basis derivatives.
- Closure calibration and reference-data requirements.
- Objective contributions where physically appropriate.

Do not force all closures into an inappropriate linear-operator interface.

A common base type with narrowly scoped specialised capabilities may be preferable to one enormous interface.

Simple closures should still be absorbed into the existing reduced matrices and tensors when appropriate. Do not introduce expensive dynamic dispatch inside elementary contractions.

Retain the existing fitting algorithms and numerical kernels.

### Compatibility

Preserve the existing scientifically supported combinations and compatibility restrictions.

The internal list must support future composition, but this task does not require implementing new closure combinations or new closure mathematics.

In particular, do not introduce quadratic closures during the refactor merely to demonstrate extensibility.

Use the capabilities of the actual active instances to determine compatibility. Do not maintain a central hardcoded enumeration of all possible closure types.

Adding another closure should principally require implementing its mathematical contributions and registering it in the factory.

## 5. Decouple the reduced model, integrator and adjoint from concrete closures

The current `rom_model_t` directly owns `rom_memory_closure_t`.

Similarly, `rom_trajectory_t` explicitly contains `memory_states` and `has_memory`, while the time integrator and adjoint depend directly on memory and URANS closure implementations.

These dependencies defeat the purpose of the closure abstraction.

The general reduced model should describe the reduced residual and its derivatives, rather than know which concrete closure produced a contribution.

The time integrator should operate on the explicit and implicit mathematical terms required by the existing discretisation.

The exact discrete adjoint should differentiate the actual discrete residual, including any auxiliary state update.

Introduce generic auxiliary-state storage where appropriate, rather than hardcoding one trajectory member for each possible closure.

Preserve:

- The existing BDF1 discretisation.
- Explicit/implicit splitting.
- Memory-state update timing.
- URANS temporal interpolation.
- Exact discrete adjoint treatment.
- Independently projected adjoints.
- Existing factorisation reuse.

Do not introduce a general hierarchy of time integrators merely for architectural symmetry. BDF1 can remain a concrete numerical scheme.

### Eliminate the cubic zero tensor

The original specification explicitly prohibited allocating a zero quadratic tensor for a linearised adjoint.

Nevertheless, `rom_model_init_linearized_adjoint` still allocates `zero_quadratic(n)`, constructs n zero matrices of size n by n, and copies them into the model.

Remove this unnecessary cubic allocation.

Represent absent quadratic terms explicitly and ensure all numerical consumers correctly handle a linear model.

Preserve the actual projected Jacobian tensors where they are mathematically required.

This is especially important now that larger retained ROM ranks are being used.

## 6. Complete basis transformation polymorphism

The existing abstract transformation interface is a useful starting point, but its implementation still contains concrete-type branching.

For example, `rom_transform_apply_velocity_column` and related pullback routines contain `select type` branches for projected and vector-potential transformations.

The projected transformation extends the algebraic transformation but does not meaningfully override its operations. Instead, general routines identify the concrete type and implement its special behaviour.

This is the wrong direction of dependency.

Each concrete transformation should own its corresponding mathematical operations:

- Reference preparation.
- Candidate preparation.
- Transformation of complete physical modes.
- Required projections or vector-potential operations.
- Derivative preparation.
- Tangent and transpose actions.
- Pullback.
- Reference-state cleanup.

The basis owner must not need to know whether a transformation constructs a vector potential, solves a pressure projection or performs pointwise algebraic scaling.

Use type-bound overrides and shared low-level numerical kernels appropriately.

Preserve the existing algebraic, projected and vector-potential methods, including all current compatibility restrictions.

Do not silently change their mathematics or attempt to repair unrelated projection consistency issues during this architectural task.

A new transformation should be implementable through its own module and factory registration without modifying existing concrete transformations.

This is a particularly important requirement because design-dependent differentiable basis functions will be a major research direction after the refactor.

## 7. Basis ownership and spatial memory

Retain the successful shared trial/test storage for mathematically identical representations and the corrected lifecycle management.

However, the implementation still maintains numerous overlapping representations:

- Host POD dictionaries.
- Materialised physical modes.
- Independent or aliased test modes.
- Spatial gradients.
- Reference modes and gradients.
- GLL representations.
- GL overintegration representations.

Complete the original ownership review.

Determine the authoritative representation of each physical quantity, which copies are required, and which can safely be shared or eliminated.

In particular:

- Share identical trial/test GL representations where safe.
- Avoid retaining full spatial staging data throughout the inner optimisation unless needed.
- Preserve separate representations where projection, boundary treatment or transformation makes them genuinely different.
- Preserve coefficient provenance during basis recycling, projection and rank reduction.
- Maintain correct cache invalidation when the basis changes without changing rank.
- Avoid unnecessary full-dimensional allocations and copies.

Inspect actual Neko host/device semantics before modifying ownership.

Do not introduce unsafe pointer aliasing or sacrifice numerical correctness merely to eliminate copies.

Preserve the non-orthogonal enriched dictionary E = [F,A]. Do not orthogonalise A against F.

## 8. Separate governing-equation assembly from functional assembly

`rom_operators_t` should own the operators describing the governing reduced equations.

This includes mass, convection, diffusion, Brinkman damping, scalar transport and relevant lift terms.

It should not own specific objective matrices, objective caches or particular functional derivative workspaces.

Move those into the corresponding functional objects.

Similarly, closure-owned data should remain with the closure unless it has been assembled into the governing reduced model.

Preserve the successful shared fixed/adaptive assembly kernels, CPU blocked matrix multiplication implementation and reusable workspaces.

Check whether any remaining duplication between fixed and adaptive assembly can be eliminated through common mathematical interfaces.

Do not create a second large context type that simply mirrors all the state formerly owned by `rom_problem_t`.

## 9. Separate objective and residual sensitivities

The general sensitivity machinery still explicitly depends on particular objectives.

For example, `rom_sensitivity_compute_density` obtains its spatial size from the Brinkman dissipation objective mask.

This dependency is architecturally incorrect: governing-equation sensitivities exist whether or not Brinkman dissipation is an active objective.

The sensitivity workflow should instead aggregate:

1. Direct design derivatives from the active objective instances.
2. Adjoint-weighted residual derivatives from the governing model.
3. Corresponding objective and residual contributions to basis cotangents.
4. The basis transformation pullback where differentiation is enabled.
5. Existing Neko-TOP design mapping and constraint machinery.

The general sensitivity accumulator must not enumerate viscous, Brinkman and scalar mixing objectives.

Retain efficient temporal moment accumulation and spatial contractions as shared kernels.

Preserve the exact discrete mathematics, mass weighting, signs, transpose conventions and time-window behaviour.

Maintain the distinction between:

- Exact discrete Galerkin adjoints.
- Independently projected adjoints.
- Fixed basis differentiation.
- Frozen adaptive basis differentiation.
- Differentiation through the adaptive basis.

Do not change the mathematical method merely to simplify its software representation.

## 10. Remove duplicate constraint implementations

The production ROM optimiser already calls:

```fortran
call problem%evaluate_constraints(design, fval, dfdx)
```

This is the correct approach for design-only constraints.

Nevertheless, the ROM still owns a separate `rom_volume_constraint_t`, including duplicated configuration, masks, domain measures, evaluation and gradient operations.

Its configuration also restricts the number and types of constraints independently of the existing Neko-TOP constraint list.

Remove the duplicate production constraint implementation.

Reuse existing constraint objects and mapping machinery.

If an existing constraint lacks a suitable evaluation interface, extract a shared narrowly scoped operation rather than duplicating its mathematics.

Design-only constraints do not require a reduced flow model.

Future state-dependent constraints can use reduced functional adapters analogous to the reduced objectives, but implementing new state-dependent constraints is outside this refactor.

Verify that existing non-ROM constraint behaviour is unchanged.

## 11. Configuration ownership and obsolete implementation paths

Retain the new canonical CASE hierarchy, including:

- Forward and adjoint basis selections.
- Nested transformation and history settings.
- List-based closures.
- Separate time integration, validation, output and diagnostics settings.

Backwards compatibility with obsolete ROM syntax and implementations is explicitly NOT required.

Backwards compatibility with the rest of Neko-TOP IS required.

Avoid repeatedly parsing the same configuration inside different Fortran components. Establish clear ownership of resolved settings.

Concrete objective and closure objects should own their particular configuration. General ROM configuration should not become a collection of every possible concrete component's parameters.

Remove redundant internal formulation flags and unreachable legacy algorithm pathways.

For example, `petrov_galerkin` is explicitly set to false for compatibility, but branches depending on it remain throughout the implementation.

Inspect their consumers and remove genuinely obsolete pathways.

Do not remove the mathematically meaningful rectangular assembly or independently projected adjoint functionality.

### Correct concrete configuration defects

The latest audit identified the following issues:

**URANS lift configuration**

`rom_lift.f90` still reads the obsolete path `urans_closure.mode`, although the canonical CASE interface now uses a closure list.

The URANS state recovery path can initialise the lift without an explicit mode, potentially bypassing URANS-specific boundary-condition validation.

Correct this and inspect other configuration consumers for obsolete ROM paths.

**Fixed eddy-viscosity objective treatment**

The canonical parser rejects `include_in_objective` for fixed eddy viscosity.

Whether eddy viscosity contributes to the dissipation objective is a meaningful modelling choice independent of whether the viscosity is prescribed or fitted.

Restore this capability consistently in Python and Fortran configuration validation, preserving the existing default.

**URANS recovery without closure**

Investigate the new unconditional requirement that URANS POD must activate an URANS closure.

We need to distinguish the effect of using a window-averaged reference trajectory from the effect of turbulent transport closure contributions.

Where the existing numerical methods support it, permit controlled closure-free URANS recovery experiments. Do not invent a new approximation to enable an incompatible configuration.

**CASE presentation**

Correct the indentation and presentation of the actual example CASE files. Keep them concise and consistent with Neko-TOP conventions.

## 12. Simplify the optimiser

`rom_optimizer.f90` remains approximately as large as before the refactor, with a roughly 695-line main step routine.

More importantly, it still contains concrete objective and closure knowledge.

The optimiser should operate on:

- Objective values.
- Objective gradients.
- Constraint vectors and Jacobians.
- Candidate designs.
- Validation results.
- Acceptance and rejection decisions.
- Optimisation history.

It should not know whether the underlying scientific objective is viscous dissipation, scalar mixing or another functional.

Reuse Neko-TOP's existing dynamic functional logging interfaces.

Separate cohesive responsibilities within the outer/inner optimisation workflow where this genuinely improves readability.

The high-level algorithm should clearly express:

1. Evaluate the FOM reference.
2. Construct or refresh the ROM.
3. Evaluate the reference ROM.
4. Perform inner optimisation.
5. Validate candidate designs.
6. Accept or reject according to the existing policy.
7. Update the optimisation state.

Preserve the current MMA and validation policies.

Do not implement trust-region methods or other new optimisation algorithms during this task, but make the resulting architecture suitable for their future implementation.

## 13. Output, diagnostics and public interfaces

The ROM currently exposes too much implementation state through public components and large export-view structures.

Make owned state private where appropriate.

Provide cohesive mathematical and operational interfaces, rather than adding individual getters for every member.

Use component-driven output:

- Objective instances provide their own diagnostic values and headers.
- Closure instances provide calibration diagnostics.
- The basis provides basis metadata and field representations.
- The reduced model provides operator and trajectory exports.
- The optimiser provides convergence and acceptance information.

General output routines should handle formatting and file IO without enumerating every possible objective or closure.

Preserve useful existing diagnostic capabilities and export formats where practical.

Remove unnecessary compatibility output that only exists to support obsolete ROM implementations.

Disabling diagnostics or output must not change numerical results.

## 14. Native Neko reuse and MPI semantics

Preserve the successful LAPACK integration, native gradient helpers, blocked CPU contractions and reusable device pointer tables.

However, correct misleading mathematical interfaces.

In particular, `rom_glsc2_local` and `rom_glsc3_local` currently perform rank-local operations on the CPU but globally reducing operations on the device backend.

The implementation compensates for this in the subsequent reduction path, but the interface is fragile and misleading.

Establish clear and consistent contracts for:

- Rank-local spatial contractions.
- Globally assembled contractions.
- Replicated reduced algebra.

A routine described as local must not silently change its communication semantics according to the backend.

Inspect actual linked Neko functionality before replacing implementations.

Do not introduce double MPI reductions, change mass weighting or make unverified GPU performance claims.

Further GPU kernel optimisation can remain a separate task if the necessary hardware is unavailable. Correct ownership and communication contracts are architectural requirements regardless of hardware availability.

## 15. Desired high-level architecture

The following is conceptual rather than a mandatory list of class names.

```text
ROM optimiser
    |
ROM problem
    |
    +-- Basis and basis selections
    +-- Polymorphic basis transformation
    +-- Governing-equation operators
    +-- Polymorphic objective list
    +-- Polymorphic closure list
    +-- Reduced residual and model
    +-- Time integration and adjoint
    +-- Sensitivity accumulation
    |
Existing Neko-TOP functionality
    |
Existing Neko numerical infrastructure
```

The high-level candidate evaluation should read approximately like a sequence of mathematical operations:

```fortran
call basis%update(design)

call operators%assemble(...)

call objectives%assemble(...)

call closures%prepare(...)

call model%update(...)

call integrator%forward(model, trajectory)

call objectives%evaluate(trajectory, value)
```

The sensitivity workflow should similarly express the mathematical algorithm rather than contain concrete objective, closure or transformation branches.

The exact interfaces and ordering must respect the actual discrete mathematics and lifecycle dependencies.

Do not force every component into an unnecessary abstraction. Use polymorphism where there are genuine runtime alternatives. Use ordinary numerical kernels for stateless mathematical operations.

The goal is simpler code, not maximal object orientation.

## 16. Architectural acceptance tests

These are mandatory acceptance criteria. Demonstrate them against the final implementation, rather than merely describing intended capabilities.

| Test | Required outcome |
|---|---|
| Add a new objective | No modification to the general ROM problem, governing operator container, optimiser or sensitivity driver |
| Instantiate two objectives of the same type | Independent weights, masks, time windows and reduced data |
| Remove an objective | No unnecessary allocation of its matrices, masks or workspaces |
| Add a new closure | Implement its mathematical contributions and register it in the factory |
| Remove all closures | No unnecessary closure instances or auxiliary state allocations |
| Add a new basis transformation | No modification of existing concrete transformations |
| Construct a linearised adjoint model | No cubic zero-tensor allocation |
| Evaluate design-only constraints | Reuse existing Neko-TOP functional machinery |
| Change basis without changing rank | Correct cache invalidation |
| Select identical trial/test spaces | Shared physical representations where safe |
| Disable output | Identical numerical results |
| Read canonical CASE | No obsolete ROM parsing paths or competing defaults |

Use small manufactured or test-only implementations where useful to demonstrate extensibility.

For example, a test-only reduced objective or closure should be attachable through the normal interface without changing general numerical algorithms.

Do not implement a collection of new production scientific methods solely to demonstrate the architecture.

If a particular extensibility criterion cannot be achieved without compromising correctness or introducing excessive complexity, document the exact limitation and justify the remaining dependency.

Do not claim that a component is polymorphic merely because an abstract type exists somewhere in the implementation.

## 17. Preserve numerical correctness

Retain the existing frozen baselines and successful regression infrastructure.

The previous refactor produced valuable improvements that must not be lost:

- LAPACK factorisation and transpose solves.
- CPU blocked convection assembly.
- Shared equal-space basis storage.
- Basis revision tracking.
- Corrected partial-initialisation lifecycle.
- Existing closure fitting algorithms.
- Shared quadratic objective kernels.
- Rectangular objective-gradient correction.
- Canonical CASE hierarchy.
- Existing numerical regression tests.

Preserve F:F, F:A, F:E and E:E, non-orthogonal enrichment, existing basis transformations, exact and projected adjoints, closure mathematics, time integration, objective normalisation and constraint mapping.

Run focused tests during each substantive implementation package.

Specifically verify:

- Individual objectives and weighted sums.
- Multiple objectives with different time windows and masks.
- Objective state derivatives and direct design derivatives.
- Adaptive basis objective cotangents.
- Rectangular projected-adjoint contributions.
- Closure calibration, trajectories and discrete derivatives.
- Time-dependent and auxiliary-state contributions.
- Linearised models without quadratic storage.
- Basis transformation tangent/transpose pairing.
- Constraint values and mapped sensitivities.
- Lifecycle, cache invalidation and repeated initialisation.
- Canonical configuration and non-ROM compatibility.

After integration, perform a clean build and representative end-to-end CPU MPMD comparisons using the actual final executable.

Compare against the existing frozen baseline where equivalent configurations are available.

Do not weaken tolerances or modify reference outputs merely to pass tests.

Distinguish architectural refactoring from scientific corrections. Isolate intentional corrections in separate coherent commits with appropriate tests.

Do not spend substantial resources investigating unrelated pre-existing projection, admissibility or vector-potential convergence defects.

Prepare reproducible GPU/HIP verification where possible. Clearly distinguish verified execution from untested deployment.

## 18. Scope and execution strategy

The Python architectural refactor is explicitly deferred.

Do not reorganise the Python state recovery package or undertake a broad Python cleanup. Make only the Python changes required for configuration consistency, communication compatibility or verification of the Fortran implementation.

Do not implement new scientific functionality such as quadratic closures, new basis transformations, hyper-reduction, ensemble optimisation or trust-region optimisation.

These are subsequent research tasks that the architecture should make easier.

Use one primary implementation agent, preferably Luna High. Delegate only substantial independent implementation packages when useful.

Avoid automatically commissioning Terra or Sol reviews.

Do not repeat the previous pattern of excessive administrative commits, progress documents, independent reviews of trivial changes and prolonged acceptance-gate discussions.

Proceed through substantial coherent work packages:

1. Objective abstraction, functional ownership and constraint reuse.
2. Closure abstraction and reduced residual/integrator decoupling.
3. Complete basis transformation polymorphism and ownership.
4. General sensitivity, optimiser, configuration and output simplification.
5. Native infrastructure cleanup and elimination of unnecessary allocations.
6. Integrated numerical verification and final architectural review.

These packages are not rigid serial gates. Adjust their order where implementation dependencies require it.

Use existing tests and documentation infrastructure.

## 19. Final completion criteria

The original specification's Section 15 design review questions must be answered against the actual final source.

In particular:

- Where is each large allocation owned?
- Can new objectives, closures and transformations be implemented locally?
- Do the general numerical algorithms depend only on appropriate mathematical interfaces?
- Are FOM objective definitions and constraint mapping genuinely reused?
- Are trial/test representations shared where safe?
- Are communication and mass-weighting semantics clear?
- Which duplicated numerical implementations have actually been removed?
- Is the public ROM problem interface small and meaningful?
- Can a new developer understand the scientific workflow without tracing numerous implementation-specific flags?
- Has the complexity genuinely decreased, rather than moved into new context, handler or configuration types?

Provide a concise final report with concrete source references, remaining dependencies, numerical test results and genuine unresolved limitations.

Do not declare success based on module counts, line counts, abstract type declarations or completed administrative phases.

The current refactor has achieved useful decomposition, but the objective was a genuinely extensible implementation following the established Neko and Neko-TOP architecture.

Complete that objective.

**Read the actual implementation carefully and begin making substantive architectural changes. Do not return another general implementation plan.**
