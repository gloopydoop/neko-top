# ROM ownership inventory at the P1A pre-edit base

## Snapshot and method

Inventory source SHA: `1ffb84bd26b156a53bf34775ce3db09ecc9684de`
(`Record ROM dense extraction validation`), the exact pre-edit base identified
by the orchestrator. SHA-256 of
`sources/rom/rom_problem.f90` at this commit is
`3cb7f59ff7da7923d0cdf32f45c92810684416eb814c13b3d3f893c17288a435`.
During capture the live worktree already had P1A's uncommitted 32-line
evaluation-result facade added to that file; this document describes the
`git show 1ffb...:<path>` snapshot and excludes those additions. Production
files and central ledgers were not edited.

Read-only commands used:

```sh
git show 1ffb84bd26b156a53bf34775ce3db09ecc9684de:sources/rom/rom_problem.f90
git show 1ffb84bd26b156a53bf34775ce3db09ecc9684de:sources/rom/rom_model.f90
git show 1ffb84bd26b156a53bf34775ce3db09ecc9684de:sources/rom/rom_assembly.f90
git show 1ffb84bd26b156a53bf34775ce3db09ecc9684de:sources/rom/rom_basis_handoff.f90
git grep -n -E 'this%rom_problem%|optimizer%rom_problem%|opt%rom_problem%' \
  1ffb84bd26b156a53bf34775ce3db09ecc9684de -- sources/optimizer/rom_optimizer.f90 tests/rom_rugby_ball
```

Source checksums for the extracted implementation modules:

| Source | SHA-256 |
|---|---|
| `rom_problem.f90` | `3cb7f59ff7da7923d0cdf32f45c92810684416eb814c13b3d3f893c17288a435` |
| `rom_model.f90` | `98b48e707d90f830aed82e920f5c7f8b3bccd0f37a8d9d9a65a1812ab8c9dc76` |
| `rom_assembly.f90` | `1706233bd19a93e74da33100c619784499222b69ff858b52b581647a9b9a3061` |
| `rom_basis_handoff.f90` | `2d493e95c48d1f49f5cf021da595beea6ed9e7bb84e9d1aa65c10178104d9f65` |

## Top-level ownership and lifecycle

`rom_problem_t` is a public type whose components are also public: the type
declaration has no `private` component section. It owns configuration mirrors,
spatial vectors/gradients, reduced operators, closure state, candidate data,
trajectories, diagnostics and output wrappers. Its optimizer is a separate
type, but the optimizer and tests reach directly into these implementation
components. `rom_problem` therefore remains the dominant ownership boundary
and its public component contract is larger than its public method list.

| Stage / source lines at snapshot | Writer / refresh / free | Readers and data contract |
|---|---|---|
| JSON policy: `rom_problem_init_from_json` 431–522 | Calls `free`, reads `rom_config_t`, objective and constraint parsers; assigns formulation, basis, closure, transform, output and objective settings. | `initialize`, load/assembly, candidate construction, forward/backward, sensitivity, diagnostics and optimizer. Config is replicated scalar/character data; no spatial authority. Intended owners: config/formulation P2, closure P6, objective/constraint P6, output P1B, optimizer facade P1A. |
| FOM handoff/time grid: `rom_problem_initialize` 524–582 | Retains a pointer to `simulation_t`; constructs the spatial lift; runs initialization FOM and adjoint; establishes `time_start/end`, `n_steps`, `dt`; resets simulation. | Basis reception and assembly use the current Neko case, fields, coefficients, DOF, scalar and BCs. The pointer is borrowed; caller owns simulation lifetime. Intended stage P2/P3. |
| Basis handoff and fixed spatial model: `rom_problem_refresh` 3881–3891; `rom_problem_load_local_basis` 3894 onward; `rom_problem_assemble_fixed` 4492–5122 | Refresh receives basis/closure, invalidates caches, rebuilds modes, metrics, gradients, GL cache, fixed operators and initial state. `initialize_from_basis` 655–718 is a test/diagnostic supplied-basis route. | Forward and projected adjoint assembly, objective assembly, sensitivity, transforms and export. Host packed matrix is staging; retained local `vector_t` modes are uploaded and used by native Neko vector/SEM operations. Intended split: P2 basis dictionary/lift, P3 operators, P5 transform. |
| Per-candidate state: `compute` 719–765; `rom_problem_assemble_candidate` 5683–6040; `run_forward_unsteady` 884–1065 | Candidate routine updates Brinkman/objective/volume terms and reduced model; allocates state and running/terminal arrays; initializes `rom_model_t`; optional memory closure attached. | Forward BDF1 and objective evaluators; exact/projected backward path. Dense reduced data are host replicated, not spatial vectors. Intended owner P3 operators/P4 model trajectory/P6 functionals. |
| Reverse and physical gradient: `run_backward_unsteady` 2733–3009; `compute_sensitivity` 766–816; `compute_density` 3010–3880 | Rebuilds adjoint/gradient/correlation histories for each run, computes objective-adjoint histories and physical density. | Optimizer obtains density and applies mapping through `project_density`; F:A/F:E projected paths and exact F/E paths remain distinct. Dense histories are replicated host data; spatial density is rank-local and follows Neko vector/mapping semantics. Intended P4 adjoint, P4C sensitivity. |
| Objective/constraint: `setup_masks` 5208–5301; `assemble_objective_operators` 5302–5447; `compute_objectives` 2552–2732; `compute_volume_constraint` 817–883 | Masks and objective coefficients are built from Neko design/objective definitions; values are refreshed on `compute`; volume path uses physical mapped design and mask. | Optimizer objective, line search/diagnostic rows and MMA constraint; test diagnostics write objective values/weights directly. Spatial masks/vectors local; reduced objective coefficients host. Intended P6B functional adapters. |
| Output lifecycle: `initialize_outputs` 6371–6499; `write_*` 6500–6936; `free_outputs` 6937–6960 | Output wrappers/directories initialized by optimizer at outer-cycle boundaries, written from candidate state, then explicitly freed. | Neko field output and external Python/replay consumers. Output temporaries are Neko fields/wrappers, rank-local with backend-managed host/device state. Intended P1B. |
| Teardown: `free` 584–601 calls URANS, reference basis, arrays, outputs, trajectories and lift frees | Frees child owners, pointer association and readiness/export flags. | Re-init begins by calling `free`; array-level `free_arrays` has an optional family-index preservation path. Intended all package lifecycle owners, one owner per allocation. |

## `rom_problem_t` component inventory

The following lists every component in the `1ffb...` declaration. Grouping is
only by common lifecycle or semantic owner. “Read/write path” refers to the
procedure groups above; supporting code is under `sources/rom/rom_problem.f90`
unless another file is named.

| Owner / intended stage | Components | Writers, readers, lifetime, authority and dependencies |
|---|---|---|
| Reduced model and basis containers / P2, P4 | `rom`, `basis`, `test_basis` | `rom` is a `rom_model_t` owner initialized from reduced matrices per candidate (`assemble_candidate`) and freed by problem teardown. `basis` and `test_basis` are host `matrix_t` handoff/staging views; loaded in basis reception or initialized by the diagnostic route, restricted to retained ranks, then freed/replaced on refresh. The actual spatial calculations use `velocity_modes` etc below; matrix assignment alone is not the device authority. |
| Basis and closure configuration / P2, P5, P6 | `basis_forward`, `basis_adjoint`, `basis_forward_modes`, `basis_adjoint_modes`, `formulation`, `sensitivity_source`, `petrov_galerkin`, `forward_constrained_enriched`, `forward_galerkin`, `separate_pod`, `forward_enriched_adjoint`, `enriched_galerkin`, `uses_dual_basis`, `basis_transform_adaptive`, `basis_transform`, `differentiate_basis`, `experimental_algebraic`, `adaptive_modes_frozen`, `diagnostic_audit`, `basis_transform_tau`, `dealias`, `dealias_gl_order`, `inner_iterations`, `history_outer_iterations`, `scalar_metric_weight`, `admissibility_tolerance` | Set from `rom_config_t` in `init_from_json` (except runtime diagnostic freeze); shape selection and basis loading read them; assembly reads dealias/order/scalar metric; sensitivity reads transform and derivative policy; optimizer reads selected flags, transform and diagnostic freeze. Replicated host metadata. These are currently mirrors of one config policy; intended single policy owner P2/P5/P6. |
| Closure configuration/scalars / P6 | `memory_closure_enabled`, `memory_closure_use_history`, `memory_closure_tau`, `memory_closure_relative_ridge`, `spatial_closure_enabled`, `spatial_closure_fd_check`, `spatial_closure_relative_cutoff`, `urans_closure_enabled`, `urans_full_stress_molecular`, `eddy_viscosity_requested`, `eddy_viscosity_max_ratio`, `eddy_viscosity_ratio`, `eddy_viscosity_fit_error`, `eddy_viscosity_objective`, `eddy_viscosity_calibrated`, `viscous_molecular_value`, `viscous_closure_value` | Parser initializes config; fitting routines set memory/eddy values; `assemble_candidate`, objective evaluation, exact/independent-adjoint guards and optimizer consult closure flags. Scalars are host replicated. Memory fitted coefficients live in `memory_A/D`; URANS spatial snapshots have their own arrays. Intended distinct closure owner P6A. |
| Basis ranks and provenance / P2 | `rank_forward`, `rank_adjoint`, `rank_enriched`, `forward_family_indices`, `adjoint_family_indices`, `dictionary_n_forward`, `dictionary_n_adjoint`, `dictionary_numerical_rank`, `dictionary_mass_condition`, `dictionary_cross_mass_condition`, `active_trial_mass_rank`, `active_test_mass_rank`, `active_trial_mass_condition`, `active_test_mass_condition`, `cross_mass_sigma_min`, `cross_mass_sigma_max`, `cross_mass_condition`, `petrov_svd_relative_tolerance`, `cross_mass_retained_rank`, `cross_mass_singular_values`, `pod_overlap_forward`, `pod_overlap_adjoint`, `enriched_adjoint_rank` | Basis handoff writes family maps/ranks/overlaps and validation diagnostics; assembly/adjoint select by family indices and ranks; output writes basis metadata. Maps and overlaps are small replicated host arrays; singular values and condition diagnostics are host metadata. Maps are allocated/replaced on handoff and freed in `free_arrays` (overlap arrays are replaced in enriched handoff). Intended cohesive basis dictionary/provenance owner P2. |
| Borrowed simulation and full-order closure support / P2, P6 | `simulation`, `urans_closure_times`, `urans_closure_fields`, `urans_bdf1_closure`, `urans_closure_operator`, `urans_closure_lift`, `urans_closure_fields_per_knot`, `urans_closure_outer_id`, `urans_closure_ready` | `simulation` is a borrowed pointer set in initialize/refresh and nullified on free. URANS payload is received in `receive_urans_closure`; times are host arrays, fields are Neko distributed fields, reduced matrices/vectors are host dense closure coefficients; `rom_bdf1_closure_t` owns relative knots and per-knot reduced matrices/lifts. `free_urans_closure` releases all. Readers are candidate/forward/adjoint and URANS diagnostics. Intended P2 receive/provenance and P6 closure runtime owners. |
| Runtime/output policy and ranks / P1A, P1B | `enable_output`, `rom_ready`, `write_trajectory_fields`, `trajectory_output_interval`, `export_reduced_system`, `reduced_system_export_directory`, `reduced_system_exported`, `reduced_system_export_count`, `reference_trajectory_exported`, `substeps`, `n_steps`, `dt`, `time_start`, `time_end`, `viscosity`, `density`, `urans_full_stress_molecular` | Config/time-grid setup writes; initialization/refresh and candidate operations update readiness/export counts; output and reduced model read. Time/settings are host replicated. `viscosity` and `density` are validated uniform scalar coefficients. `simulation` retains actual distributed full-order data. Intended narrow result/output interface P1A/P1B; time integration P4. |
| Objective selection, weighting and masks / P6B | `has_viscous`, `has_brinkman`, `has_scalar`, `has_scalar_mixing`, `viscous_weight`, `brinkman_weight`, `scalar_mixing_weight`, `viscous_start`, `viscous_end`, `brinkman_start`, `brinkman_end`, `scalar_mixing_start`, `scalar_mixing_end`, `viscous_mask_name`, `brinkman_mask_name`, `scalar_mixing_mask_name`, `volume_mask_name`, `has_volume_constraint`, `volume_is_max`, `volume_limit`, `volume_domain`, `viscous_domain`, `brinkman_domain`, `scalar_mixing_domain`, `scalar_reference_value` | `read_rom_objectives`/`read_rom_constraint` parse; `setup_masks` binds spatial data; objective assembly and evaluator read masks, active windows, weights and scaling. Optimizer reads constraint sign/limit and objective terms. Names/scalars are replicated host; masks and `weights` below are local SEM vectors. Intended shared functional/mapping definitions P6B. |
| GLL/GL quadrature, masks and basis modes / P2, P3, P7 | `convection_gl`, `weights`, `viscous_mask`, `brinkman_mask`, `scalar_mixing_mask`, `volume_mask`, `velocity_modes`, `velocity_gradients`, `test_velocity_modes`, `test_velocity_gradients`, `scalar_modes`, `scalar_gradients`, `test_scalar_modes`, `test_scalar_gradients` | Allocated and filled in `assemble_fixed` / `rom_overintegration_t%init`; invalidated/rebuilt on basis refresh and adaptive assembly; `free_arrays` calls each vector free before deallocating arrays. Rank-local `vector_t` follows Neko backend mirror rules; CPU host and GPU device data can diverge unless explicit copy/sync is called. Current assembly is their main writer/reader. Test vectors are separate W/test roles; no cross-family orthogonalization. `convection_gl` owns Neko advection/GL DOF map, gather-scatter, coefficients, weights and its mapped GL copies. Intended basis storage/cache P2 and operator/contract owner P3. |
| Lift and scalar physical references / P2 | `scalar_diffusivity`, `scalar_lift`, `scalar_reference`, `scalar_lift_gradients`, `lift`, `lift_gradients`, `lift_velocity` | `lift` is a dedicated `rom_lift_t`; initialized from case BC/IC once in initialize, and freed by problem free. Vector lifts/gradients and scalar references are copied to rank-local Neko vectors for ROM contractions and freed in `free_arrays`. Fixed unless the accepted outer reference changes. `scalar_reference` is used for initial projection; `scalar_lift` and lift gradients enter scalar transport/advection and objectives. Intended single lift owner P2. |
| Fixed and family reduced operators / P3 | `mass`, `trial_mass`, `fixed_linear`, `fixed_implicit`, `enriched_mass`, `enriched_fixed_linear`, `enriched_fixed_implicit`, `family_cross_mass`, `fixed_constant`, `quadratic`, `candidate_enriched_brinkman`, `enriched_adjoint_model`, `enriched_adjoint_rank`, `enriched_viscous_linear`, `enriched_viscous_cross`, `enriched_scalar_mixing_linear`, `enriched_scalar_mixing_cross`, `candidate_objective_enriched_lift`, `candidate_objective_enriched_cross`, `viscous_constant`, `viscous_linear`, `viscous_quadratic`, `scalar_mixing_constant`, `scalar_mixing_linear`, `scalar_mixing_quadratic`, `initial_state` | `assemble_fixed`/family cross mass/objective assembly create host reduced coefficients from local weighted contractions and communicator reductions. `assemble_candidate` updates design-dependent Brinkman/objective/lift terms, solves initial projection and copies selected operators into host-owned `rom_model_t`. `enriched_adjoint_model` is a separate host dense linearized-adjoint model initialized for projected adjoints and freed with arrays; `enriched_adjoint_rank` tracks its coefficient dimension. `compute_objectives`, `rom` and adjoint/sensitivity read. Matrices and vectors are host replicated small dense data after reductions. Fixed terms rebuild on spatial revision; candidate terms rebuild on design. Intended `rom_operators_t` P3 and functional adapter P6B. |
| Candidate reduced terms and volume / P3, P6B | `candidate_brinkman`, `candidate_objective_brinkman`, `candidate_brinkman_lift`, `candidate_objective_lift`, `candidate_objective_constant`, `candidate_volume` | Allocated/assigned by `assemble_candidate` per design; copied into `rom_model`, objective evaluation, constraint and output; freed/replaced by trajectory free or later candidate initialization. Dense reduced tensors are host replicated; volume is scalar. Intended operator and functional owners P3/P6B. |
| Memory fit state / P6A | `memory_A`, `memory_D` | Host allocatable matrices produced by `fit_memory_dense` when memory closure is enabled, frozen across inner candidates, released by `free_arrays`. `memory_A` is folded into the reduced linear term; `memory_D` plus family indices/tau initializes the model's memory state. Not spatial/device data. Intended closure-fit owner P6A; runtime memory dynamics P4 model. |
| Cached projected operators / P3, P7 | `projected_tensor_cache_hit`, `projected_tensor_cache_valid`, `projected_tensor_cache_forward_rank`, `projected_tensor_cache_adjoint_rank`, `projected_convection_cache`, `scalar_mixing_cache_valid`, `scalar_mixing_cache_forward_rank`, `scalar_mixing_cache_adjoint_rank`, `scalar_mixing_cache_hit`, `scalar_transport_cache_valid`, `scalar_transport_cache_forward_rank`, `scalar_transport_cache_adjoint_rank`, `scalar_mass_cache`, `scalar_adjoint_mass_cache`, `scalar_diffusion_cache`, `scalar_adjoint_diffusion_cache`, `scalar_diffusion_lift_cache`, `scalar_adjoint_diffusion_lift_cache`, `scalar_transport_cache_hit`, `scalar_transport_cache_build_seconds` | Built/read by `run_backward_unsteady`, objective assembly and `assemble_candidate`; invalid flags cleared during `free_arrays`, refresh, basis reception and reference save. Rank values are reuse keys; there is no single explicit basis-generation counter/key in this snapshot. Same-rank refresh therefore depends on every mutation path invalidating the booleans. Reduced cached matrices are host; underlying basis/vector data are local. Intended explicit operator revision/invalidation P3, persistent backend workspace P7. |
| Trajectories/adjoint and objective accumulators / P4 | `states`, `adjoint`, `lambda_history`, `running_gradient`, `correlation`, `cost_sum_aa`, `terminal_gradient`, `lambda_sum`, `cost_sum_a`, `enriched_running_gradient`, `exact_adjoint`, `enriched_correlation`, `enriched_terminal_gradient`, `enriched_lambda_sum`, `cost_total`, `objective_value`, `viscous_value`, `brinkman_value`, `scalar_mixing_value`, `forward_ready`, `objectives_ready`, `backward_ready` | Forward candidate allocates states and objective terminal/running arrays; backward owns adjoint and correlation history; `free_trajectories` releases all and clears readiness flags. All are reduced coefficient-space host `matrix_t`/`vector_t`/scalar values; do not use globally reducing Neko operations on replicated coefficient data. Values are read by optimizer and diagnostics directly. Intended `rom_trajectory_t`/forward and adjoint result owners P4; compact objective result facade P1A. |
| Adaptive reference state / P5 | `reference_velocity_modes`, `reference_test_velocity_modes`, `reference_velocity_gradients`, `reference_forward_potential`, `reference_potential_forward_map`, `reference_potential_test_map`, `reference_chi`, `reference_D`, `reference_modes_saved` | `save_reference_basis` allocates immutable velocity and test velocity copies, reference design factor/field, and maps; vector-potential branch constructs a shared potential set and maps trial/test columns. `free_reference_basis` releases those copies/maps/potential and resets the flag. Candidate transforms and exact pullback read this reference. `reference_velocity_gradients` is declared but has no read, write, allocation or free site in this snapshot. Spatial vectors are rank-local Neko `vector_t`; mappings and `reference_modes_saved` are host metadata. Intended one reference-basis owner and transformation policy P5. |
| Phase timings and transform counters / P7 diagnostics | `adaptive_strong_divergence`, `adaptive_weak_continuity`, `adaptive_boundary_residual`, `adaptive_mass_condition`, `exact_adjoint_seconds`, `projected_tensor_assembly_seconds`, `projected_adjoint_integration_seconds`, `temporal_correlation_seconds`, `basis_adaptation_seconds`, `spatial_mode_derivatives_seconds`, `forward_local_operator_assembly_seconds`, `adjoint_local_operator_assembly_seconds`, `objective_operator_assembly_seconds`, `initial_state_projection_seconds`, `forward_ode_seconds`, `spatial_sensitivity_seconds`, `velocity_mode_cotangent_seconds`, `scalar_mode_cotangent_seconds`, `derivative_transpose_seconds`, `basis_transform_pullback_seconds`, `potential_construction_seconds`, `potential_poisson_solves`, `potential_transform_seconds`, `potential_transpose_seconds` | Written in their corresponding numerical stage, zeroed per compute or reference initialization; optimizer packs/reduces timing diagnostics, and transformation diagnostic reads rank/mass/curl/BC results. Host scalar rank-local timers/counters. Intended diagnostics/performance report P1A/P7. |
| Output containers and indices / P1B | `rom_forward_output`, `rom_design_output`, `rom_sensitivity_output`, `rom_forward_trajectory_output`, `rom_adjoint_trajectory_output`, `rom_velocity`, `rom_scalar`, `rom_adjoint_velocity`, `rom_adjoint_scalar`, `rom_output_root`, `rom_outer_directory`, `rom_inner_directory`, `output_outer_iteration`, `output_inner_iteration`, `rom_outputs_initialized` | Initialized and freed only in `initialize_outputs`/`free_outputs`; write routines populate Neko fields/wrappers from current coefficient state and physical density. Directories/indexes are replicated host strings/integers; field/output memory is local Neko-owned host/device state. Intended output owner P1B. |

`forward_ready`, `objectives_ready`, and `backward_ready` are independent
validity flags rather than a single model/basis revision stamp. `rom_ready`
and export booleans/counters are separate outer lifecycle flags. The snapshot
contains several rank-keyed caches plus manual invalidation, so same-rank basis
refresh is a critical P2/P3 lifecycle test.

## Public bindings and direct external component access

Public type-bound methods at base SHA:

`init_from_json`, `free`, `initialize`, `initialize_from_basis`, `compute`,
`compute_sensitivity`, `run_forward_unsteady`, `run_backward_unsteady`,
`refresh`, `project_density`, `project_density_row`, `initialize_outputs`,
`write_forward_output`, `write_outputs`, `write_inner_diagnostics`,
`compute_objectives`, `compute_density`, `compute_volume_constraint`,
`verify_dirichlet_reconstruction`.

The optimizer calls lifecycle/compute/sensitivity/density/refresh/output
bindings directly. It also directly reads/writes these public components
(`sources/optimizer/rom_optimizer.f90`, source lines 142–1507):

- Status/config/control: `inner_iterations`, `enable_output`,
  `adaptive_modes_frozen`, `spatial_closure_enabled`,
  `spatial_closure_fd_check`, `forward_constrained_enriched`,
  `experimental_algebraic`, `sensitivity_source`, `urans_closure_enabled`.
- Objective/output: `scalar_mixing_value`, `viscous_value`, `brinkman_value`,
  `scalar_mixing_weight`, `viscous_weight`, `brinkman_weight`,
  `rom_output_root`, `rom_outer_directory`.
- Constraint convention: `volume_is_max`, `volume_limit`.
- Timing/cache/performance export: `basis_adaptation_seconds`,
  `spatial_mode_derivatives_seconds`, `forward_local_operator_assembly_seconds`,
  `adjoint_local_operator_assembly_seconds`, `objective_operator_assembly_seconds`,
  `initial_state_projection_seconds`, `forward_ode_seconds`,
  `exact_adjoint_seconds`, `projected_tensor_assembly_seconds`,
  `projected_adjoint_integration_seconds`, `temporal_correlation_seconds`,
  `spatial_sensitivity_seconds`, `velocity_mode_cotangent_seconds`,
  `scalar_mode_cotangent_seconds`, `derivative_transpose_seconds`,
  `basis_transform_pullback_seconds`, `projected_tensor_cache_hit`,
  `scalar_mixing_cache_hit`, `scalar_transport_cache_hit`,
  `scalar_transport_cache_build_seconds`, `potential_construction_seconds`,
  `potential_poisson_solves`, `potential_transform_seconds`,
  `potential_transpose_seconds`.

Direct diagnostic/test references include (all in `tests/rom_rugby_ball/`):

- Adaptive smoke: `time_start`, `time_end`, `dt`, `n_steps`,
  `experimental_algebraic`, `differentiate_basis`, `sensitivity_source`,
  `scalar_transport_cache_hit`.
- Production objective/gradient: `has_brinkman`, `brinkman_weight`,
  `has_scalar_mixing`, `scalar_mixing_weight`, `has_viscous`, `viscous_weight`,
  `time_start`, `time_end`, `dt`, `n_steps`, `weights`.
- Production step: `rank_forward`, `rank_adjoint`, `rank_enriched`,
  `time_start`, `time_end`, `dt`, `n_steps`.
- URANS reference: `enable_output`, `refresh`, `urans_closure_enabled`,
  `urans_closure_ready`, `urans_closure_outer_id`, `urans_closure_times`.
- Vector potential directional tests: `time_start`, `time_end`, `dt`, `n_steps`,
  `basis_forward`, `basis_adjoint`, `basis_transform`,
  `differentiate_basis`, `sensitivity_source`, `basis_transform_tau`,
  `reference_velocity_modes`, `reference_forward_potential`,
  `reference_potential_forward_map`, `reference_D`, `velocity_modes`.
- `objective_weight_diagnostic` constructs `rom_problem_t` directly. Other
  ROM diagnostics generally access it through `rom_optimizer_t%rom_problem`.

This is a demonstrated coupling, not an exhaustive external API guarantee;
`git grep` scope was optimizer and ROM integration diagnostics, as requested.

## Similar cohesive owners in the adjacent ROM modules

### `rom_model_t` and BDF1 closure

At the same source revision, `rom_model_t` owns host-replicated dense reduced
state: `n_state`, `memory_indices`, `memory_operator`, `memory_tau`, `mass`,
`constant`, `linear`, `implicit_linear`, `bdf1_lu`, `bdf1_pivots`,
`bdf1_factor_dt`, `bdf1_factor_valid`, `quadratic`. `init` copies host `x`
arrays and explicitly avoids accelerator mirrors; `free` releases each
container and invalidates factors. `set_memory` installs frozen temporal
closure coordinates/operators. The factor key is the step dt plus model state;
callers must reinit/invalidate when candidate matrix or closure changes.
Methods expose RHS, state/residual Jacobian, BDF1/Euler forward, exact BDF1
adjoint (including time-varying closure/tensor variants), and mass/transpose
solves. `rom_bdf1_export_context_t` is a call-scoped value object containing
path/design/outer/inner/evaluation, ranks and start time.

`rom_bdf1_closure_t` owns `integration_start_rel`, allocatable `knot_times`,
`reduced_operator(:)` and `lift(:)`; `init/free` bound allocation to its
lifetime. The time-varying path interpolates these reduced host coefficients.
At this base its types/components are public, so “owner” is by convention,
not enforced by component privacy.

### `rom_assembly` and snapshot projection

Assembly routines are module procedures with explicit `vector_t` inputs and
small `matrix_t`/tensor outputs: mass/cross mass, Brinkman, lift convection,
diffusion, convection/Jacobians, scalar transport/diffusion and URANS stress.
They do not own persistent physical mode arrays. `rom_snapshot_projector_t`
is the sole stateful helper: private device pointer tables `pointers_d(4)` and
`n_tests`; it borrows stable test `vector_t` addresses, is initialized for a
closure-fit batch and freed before those basis vectors. Module-level
collective counters are saved globals. `rom_glsc*_local` accumulates local
contractions and `rom_reduce_buffer` performs the packed MPI reduction; local
vs global semantics and device sync remain part of the call contract. The
module SHA-256 is listed above.

### `rom_basis_handoff` and admissibility

`rom_basis_handoff` is stateless: it owns no persistent basis type. Receive
procedures create host allocatable staging arrays; projection/admissibility
uses Neko fields/vectors, native `rom_projection_ax_t extends(ax_t)`, KSP,
BC projectors, gather-scatter and mass orthogonalization. Caller takes
ownership of the returned host basis matrix and later creates retained local
mode `vector_t`s. Device orthogonalization explicitly uploads temporary
vectors and weights, copies accepted columns back to host and frees the
temporaries in the same routine. Distinct test/trial paths use separate
arguments; there is no cross-family orthogonalizer in this module. The module
SHA-256 is listed above.

### Related caches and closures

- `rom_overintegration_t` owns `adv_dealias_t`, GL dofmap/GS/coefs/weights,
  GL copies/gradients for trial and test velocity/scalar modes, and lift
  copies. `init` receives and maps the fixed GLL basis/lift to GL; `free`
  releases it. This duplicates some categories already stored on
  `rom_problem_t`; revision/key synchronization is managed by explicit calls,
  not one common basis owner. P2/P3 must reconcile ownership and quadrature
  weighting.
- `rom_vector_potential_t` owns reference potentials, `coef_t`, polymorphic
  `ax_t`/KSP/PC, scalar and velocity BC projectors, solve diagnostics and
  persistent element-layout metric views/device pointers. It borrows the
  velocity BC projector pointer; `construct` builds at accepted outer basis,
  `apply`/`pullback` reuse it for candidate transformation/sensitivity,
  `free` releases it. The device metric pointers are owned by this object and
  reused for exact pullback; they must not outlive the basis/coeff layout.
- Eddy viscosity is a calibrated scalar ratio/error/flag in the problem;
  memory fit uses host `memory_A/D` and model-owned reduced temporal state;
  spatial closure fits blockwise from reference snapshots and holds no
  persistent closure object; URANS owns received local fields plus host
  reduced knot operators/lifts and a BDF1 interpolation adapter. All four
  branches currently meet through `rom_problem_t` orchestration; P6 is the
  intended capability/closure owner boundary.

## Inventory limits and follow-up

This is source-based ownership mapping, not a runtime allocation/profile.
Host/device synchronization and local/global behavior are described where
visible from the Neko container calls and comments; actual GPU allocation
high-water marks remain unmeasured. Neko-TOP public components are not
compiler-enforced private APIs, direct test/optimizer references extend beyond
the public type-bound methods, and rank-based cache reuse has no common
revision identifier. Exact linked dependency for this G0 was Neko
`445b58032f946ff39eb0aea00192ff8e89da17b7`, dirty source with the
`data_streamer.F90` timeout passed by value, CPU/double precision; see the
baseline manifest for build and native API inventory status.
