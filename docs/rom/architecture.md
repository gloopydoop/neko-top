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
- `rom_model_t` owns reduced RHS/Jacobian semantics, while `rom_time_scheme`
  owns BDF1 integration/trajectory state and `rom_adjoint` owns discrete
  reverse propagation. Dense factors live with the model's BDF1 factor owner.
- `rom_closures` owns memory, spatial and streamed URANS closure state;
  `rom_eddy_viscosity` owns the eddy-viscosity state and its calibration
  lifecycle. Closures prepare their own streamed reference and fitting work
  through the list's generic lifecycle hooks; the spatial closure's numerical
  POD fit remains in `rom_spatial_closure_fit`. These closures keep specialized
  runtime contracts for operator, auxiliary-history and time-knot contributions. Objective and
  constraint definitions, zone masks, domain measures, reduced value
  evaluation and the volume MMA derivative live in `rom_objectives`; the
  problem driver delegates those operations while retaining design extraction
  and optimizer integration.
- `rom_projection_operator` implements Neko's `ax_t` integration point and
  uses linked KSP/PC, coefficient, gather-scatter, BC and scratch-registry
  infrastructure. `rom_sensitivity`, `rom_vector_potential` and
  `rom_model_export` own sensitivity/transformation/export contracts.

Data flow is: streamed references and basis/lift/overintegration owners feed
spatial assembly; assembled reduced operators plus closure contributions feed
the reduced model; the time scheme produces trajectories consumed by
objectives and adjoints; mapped sensitivities feed the existing optimizer and
constraints. Full-order fields are not reconstructed at every reduced step.

## Numerical and backend contracts

Spatial weights, weak derivatives, continuity/BC projection, lift terms,
closure calibration, objective windows and optimizer mappings retain their
existing discrete definitions. Host-local reductions are packed before the
existing communicator reduction; device global contractions are not reduced
a second time. No additional device mirror is introduced for host-only dense
algebra. The CPU `dp` large-rank convection branch reuses linked Neko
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
