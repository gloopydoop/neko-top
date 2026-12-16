!> Reduced optimization problem for the Neko velocity equations.
!!
!! This type owns construction of the reduced operators, forward/adjoint
!! unsteady integration, objective evaluation and physical design sensitivity.
!! MMA and full-order trust decisions remain in rom_optimizer.
module rom_problem
  use problem, only: problem_t
  use design, only: design_t
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use field, only: field_t, field_wrapper_t
  use field_math, only: field_add2s2, field_copy, field_sub3
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t
  use rom_closure_list, only: rom_closure_list_t
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t, rom_auxiliary_state_closure_t, &
       rom_time_varying_closure_t, rom_objective_contribution_closure_t
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_adjoint, only: rom_adjoint_bdf1, rom_adjoint_bdf1_tensor, &
       rom_adjoint_output_workspace_t
  use rom_sensitivity, only: rom_sensitivity_accumulate_correlations, &
       rom_sensitivity_compute_density, rom_sensitivity_project_density, &
       rom_adaptive_mode_cotangent_workspace_t, &
       rom_adaptive_sensitivity_options_t, rom_adaptive_sensitivity_timing_t, &
       rom_sensitivity_add_adaptive_mode_density
  use rom_model_export, only: rom_bdf1_export_context_t, &
       rom_model_export_bdf1_system
  use rom_problem_export, only: rom_problem_export_view_t, &
       rom_reference_trajectory_export_view_t, &
       rom_problem_export_reduced_system, rom_problem_export_reference_trajectory
  use rom_output, only: rom_output_t, rom_output_metadata_t, &
       rom_output_diagnostics_t
  use rom_basis, only: rom_basis_t
  use rom_config, only: rom_config_t
  use rom_lift, only: rom_lift_t
  use rom_assembly, only: rom_assemble_scalar_transport, &
       rom_assemble_lift_convection, rom_assemble_diffusion, &
       rom_assemble_convection, rom_assemble_cross_mass, &
       rom_assemble_linearized_convection_tensor, rom_assemble_scalar_mass, &
       rom_snapshot_projector_t
  use rom_objectives, only: rom_objective_values_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_basis_reader, only: rom_receive_standard_basis, rom_receive_constrained_bases
  use rom_initial_projection, only: rom_project_simulation_initial_state
  use operators, only: cdtp
  use rom_overintegration, only: rom_overintegration_t
  use rom_operators, only: rom_operators_t
  use num_types, only: rp, dp, i8
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_get_or_lookup, &
       json_get_or_lookup_or_default, json_extract_item
  use vector, only: vector_t
  use device, only: DEVICE_TO_HOST
  use scratch_registry, only: neko_scratch_registry
  use vector_math, only: vector_glsc2, vector_glsc3, vector_add2, &
       vector_add2s2, vector_copy, &
       vector_sub3, vector_absval, vector_glmax, vector_rzero, vector_cadd, &
       vector_invcol2, vector_col2
  use device_math, only: device_copy
  use neko_ext, only: field_to_vector, vector_to_field
  use registry, only: neko_registry
  use neko_config, only: NEKO_BCKND_DEVICE
  use comm, only: pe_rank, pe_size, NEKO_COMM
  use mpi_f08, only: MPI_WTIME, MPI_Barrier
  use utils, only: neko_error, filename_path
  use logger, only: neko_log
  use lapack_interfaces, only: dsyev
  implicit none
  private

  public :: rom_problem_t
  public :: rom_evaluation_result_t
  public :: rom_optimizer_policy_t
  public :: rom_performance_metrics_t

  !> Small scalar summary of the most recently evaluated ROM objective.
  !! Trajectories, sensitivities and spatial fields remain owned by
  !! rom_problem_t; this value object is only for optimizer diagnostics.
  type :: rom_evaluation_result_t
     real(kind=rp) :: objective = 0.0_rp
     type(rom_objective_values_t) :: objective_values
     type(rom_objective_values_t) :: objective_weights
     character(len=32) :: sensitivity_source = 'exact_galerkin'
  end type rom_evaluation_result_t

  !> Resolved ROM choices consumed at optimizer and audit boundaries.
  !! This snapshot contains scalar configuration only; mutable workspaces,
  !! output state and performance measurements remain with their owners.
  type :: rom_optimizer_policy_t
     integer :: inner_iterations = 1
     integer :: substeps = 1
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     logical :: forward_constrained_enriched = .false.
     logical :: experimental_algebraic = .false.
     logical :: basis_transform_adaptive = .false.
     logical :: differentiate_basis = .false.
     character(len=32) :: basis_transform = 'none'
     real(kind=rp) :: basis_transform_tau = 1.0_rp
     logical :: closure_frozen_basis_only = .false.
     logical :: closure_directional_fd_check = .false.
     logical :: closure_time_varying_reference = .false.
     logical :: validate_full_order = .true.
     logical :: diagnostic_audit = .false.
     logical :: audit_exact_algebraic = .false.
     real(kind=rp) :: validation_tolerance = 5.0e-2_rp
     real(kind=rp) :: validation_gradient_tolerance = 5.0e-2_rp
  end type rom_optimizer_policy_t

  !> Scalar timings, cache indicators and solve counts reported per candidate.
  !! This snapshot is a read-only value at the optimizer boundary; ownership
  !! and updates stay with rom_problem_t and its numerical components.
  type :: rom_performance_metrics_t
     real(kind=rp) :: basis_adaptation_seconds = 0.0_rp
     real(kind=rp) :: spatial_mode_derivatives_seconds = 0.0_rp
     real(kind=rp) :: forward_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: adjoint_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: objective_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: initial_state_projection_seconds = 0.0_rp
     real(kind=rp) :: forward_ode_seconds = 0.0_rp
     real(kind=rp) :: exact_adjoint_seconds = 0.0_rp
     real(kind=rp) :: projected_tensor_assembly_seconds = 0.0_rp
     real(kind=rp) :: projected_adjoint_integration_seconds = 0.0_rp
     real(kind=rp) :: temporal_correlation_seconds = 0.0_rp
     real(kind=rp) :: spatial_sensitivity_seconds = 0.0_rp
     real(kind=rp) :: velocity_mode_cotangent_seconds = 0.0_rp
     real(kind=rp) :: scalar_mode_cotangent_seconds = 0.0_rp
     real(kind=rp) :: derivative_transpose_seconds = 0.0_rp
     real(kind=rp) :: basis_transform_pullback_seconds = 0.0_rp
     real(kind=rp) :: projected_tensor_cache_hit = 0.0_rp
     real(kind=rp) :: scalar_transport_cache_hit = 0.0_rp
     real(kind=rp) :: scalar_transport_cache_build_seconds = 0.0_rp
     real(kind=rp) :: potential_construction_seconds = 0.0_rp
     real(kind=rp) :: potential_poisson_solves = 0.0_rp
     real(kind=rp) :: potential_transform_seconds = 0.0_rp
     real(kind=rp) :: potential_transpose_seconds = 0.0_rp
  end type rom_performance_metrics_t

  type :: rom_problem_t
     type(rom_model_t), private :: rom
     type(rom_adjoint_output_workspace_t), private :: adjoint_output_workspace
     type(rom_bdf1_integrator_t), private :: time_scheme, enriched_time_scheme
     type(rom_trajectory_t), private :: trajectory
     type(rom_basis_t), private :: basis
     ! Frozen across inner iterations, cleared when the fixed basis is rebuilt.
     type(rom_closure_list_t), private :: closures
     ! Borrowed mathematical capabilities for BDF1 and functional evaluation.
     ! Lifetime and CASE construction belong to `closures`.
     class(rom_auxiliary_state_closure_t), pointer, private :: auxiliary_closure => null()
     class(rom_objective_contribution_closure_t), pointer, private :: objective_closure => null()
     character(len=64), private :: formulation = 'forward_galerkin'
     character(len=32), private :: sensitivity_source = 'exact_galerkin'
     logical, private :: dealias = .false.
     integer, private :: dealias_gl_order = 0
     logical, private :: forward_constrained_enriched = .false.
     logical, private :: scale_forward_adjoint_modes = .false.
     ! Opt-in design-dependent physical velocity modes.  Reference modes are
     ! retained separately so each candidate is re-anchored to the accepted
     ! outer basis rather than compounded from the previous candidate.
     logical, private :: basis_transform_adaptive = .false.
     character(len=32), private :: basis_transform = 'none'
     logical, private :: differentiate_basis = .false.
     logical, private :: experimental_algebraic = .false.
     ! Diagnostic mode: evaluate candidate design terms with spatial modes held
     ! fixed at the current candidate, then resume adaptation when cleared.
     logical, private :: adaptive_modes_frozen = .false.
     logical, private :: diagnostic_audit = .false.
     logical, private :: audit_exact_algebraic = .false.
     logical, private :: validate_full_order = .true.
     real(kind=rp), private :: validation_tolerance = 5.0e-2_rp
     real(kind=rp), private :: validation_gradient_tolerance = 5.0e-2_rp
     real(kind=rp), private :: basis_transform_tau = 1.0_rp
     ! Reference vector potentials are constructed once at the outer basis
     ! handoff and reused for every candidate in that inner cycle.
     type(simulation_t), pointer, private :: simulation => null()

     integer, private :: inner_iterations = 1
     ! Actual ranks after the received POD blocks have been projected and
     ! orthonormalised.
     integer, private :: history_outer_iterations = 3
     real(kind=rp), private :: admissibility_tolerance = 1.0e-8_rp
     logical, private :: enable_output = .true.
     logical, private :: rom_ready = .false.
     logical, private :: write_trajectory_fields = .false.
     logical, private :: write_trajectory_diagnostics = .false.
     real(kind=rp), private :: trajectory_output_interval = 0.5_rp
     logical, private :: export_reduced_system = .false.
     character(len=:), allocatable, private :: reduced_system_export_directory
     logical, private :: reduced_system_exported = .false.
     integer, private :: reduced_system_export_count = 0
     logical, private :: reference_trajectory_exported = .false.

     integer, private :: substeps = 1
     integer, private :: n_steps = 0
     integer, private :: adjoint_forward_state_modes = 0
     real(kind=rp), private :: dt = 0.0_rp
     real(kind=rp), private :: time_start = 0.0_rp
     real(kind=rp), private :: time_end = 0.0_rp
     real(kind=rp), private :: viscosity = 0.0_rp
     real(kind=rp), private :: density = 1.0_rp

     logical, private :: has_scalar = .false.
     type(rom_objective_list_t), private :: objectives

     type(rom_overintegration_t), private :: convection_gl
     type(vector_t), private :: weights
     type(vector_t), private :: scalar_diffusivity
     type(rom_lift_t), private :: lift
     type(rom_operators_t), private :: operators
     type(rom_adaptive_mode_cotangent_workspace_t), private :: adaptive_mode_cotangents
     ! Global overlap contractions from the processed E basis to the original
     ! streamed POD families.  These compact matrices preserve coefficient
     ! provenance without reconstructing Neko's distributed spatial layout.
     type(rom_model_t), private :: enriched_adjoint_model
     type(vector_t), private :: initial_state
     class(rom_time_varying_closure_t), pointer, private :: time_varying_closure => null()

     ! Diagnostics for the explicitly selected algebraic experimental ROM.
     real(kind=rp), private :: adaptive_strong_divergence = 0.0_rp
     real(kind=rp), private :: adaptive_weak_continuity = 0.0_rp
     real(kind=rp), private :: adaptive_boundary_residual = 0.0_rp
     real(kind=rp), private :: adaptive_mass_condition = 1.0_rp
     ! Rank-local wall times for enriched/projected adjoint phases. The
     ! optimizer packs these with other phase timings before one max reduction.
     real(kind=rp), private :: exact_adjoint_seconds = 0.0_rp
     real(kind=rp), private :: projected_tensor_assembly_seconds = 0.0_rp
     real(kind=rp), private :: projected_adjoint_integration_seconds = 0.0_rp
     real(kind=rp), private :: temporal_correlation_seconds = 0.0_rp
     real(kind=rp), private :: basis_adaptation_seconds = 0.0_rp
     real(kind=rp), private :: spatial_mode_derivatives_seconds = 0.0_rp
     real(kind=rp), private :: forward_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp), private :: adjoint_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp), private :: objective_operator_assembly_seconds = 0.0_rp
     real(kind=rp), private :: initial_state_projection_seconds = 0.0_rp
     real(kind=rp), private :: forward_ode_seconds = 0.0_rp
     real(kind=rp), private :: spatial_sensitivity_seconds = 0.0_rp
     real(kind=rp), private :: velocity_mode_cotangent_seconds = 0.0_rp
     real(kind=rp), private :: scalar_mode_cotangent_seconds = 0.0_rp
     real(kind=rp), private :: derivative_transpose_seconds = 0.0_rp
     real(kind=rp), private :: basis_transform_pullback_seconds = 0.0_rp
     ! Vector-potential work is split by lifecycle: construction belongs to
     ! the accepted outer basis, while transformation and pullback accumulate
     ! over candidate evaluations in the corresponding inner cycle.
     real(kind=rp), private :: potential_construction_seconds = 0.0_rp
     real(kind=rp), private :: potential_poisson_solves = 0.0_rp
     real(kind=rp), private :: potential_transform_seconds = 0.0_rp
     real(kind=rp), private :: potential_transpose_seconds = 0.0_rp
     type(matrix_t), private :: adjoint, lambda_history
     type(matrix_t) :: running_gradient, correlation, cost_sum_aa
     type(vector_t) :: terminal_gradient, lambda_sum, cost_sum_a
     type(matrix_t), private :: enriched_running_gradient, exact_adjoint, enriched_correlation
     type(vector_t), private :: enriched_terminal_gradient, enriched_lambda_sum
     type(rom_objective_values_t), private :: objective_values
     ! A direct test seam remains for isolated objective diagnostics that
     ! construct a ROM without running its forward state machine.
     logical :: forward_ready = .false.
     logical, private :: objectives_ready = .false.
     logical, private :: backward_ready = .false.

     type(rom_output_t), private :: output
   contains
     procedure, pass(this), public :: init_from_json => rom_problem_init_from_json
     procedure, pass(this), public :: free => rom_problem_free
     procedure, pass(this), public :: initialize => rom_problem_initialize
     procedure, pass(this), public :: initialize_from_basis => &
          rom_problem_initialize_from_basis
     procedure, pass(this), public :: compute => rom_problem_compute
     procedure, pass(this), public :: get_evaluation_result => &
          rom_problem_get_evaluation_result
     procedure, pass(this), public :: get_objective_log => &
          rom_problem_get_objective_log
     procedure, pass(this), public :: objective_functions => &
          rom_problem_objective_functions
     procedure, pass(this), public :: basis_owner => rom_problem_basis_owner
     procedure, pass(this), public :: lift_owner => rom_problem_lift_owner
     procedure, pass(this), public :: trajectory_owner => rom_problem_trajectory_owner
     procedure, pass(this), public :: get_model_revision => &
          rom_problem_get_model_revision
     procedure, pass(this), public :: closure_components => &
          rom_problem_closure_components
     procedure, pass(this), public :: validate_objective_log => &
          rom_problem_validate_objective_log
     procedure, pass(this), public :: get_optimizer_policy => &
          rom_problem_get_optimizer_policy
     procedure, pass(this), public :: get_performance_metrics => &
          rom_problem_get_performance_metrics
     procedure, pass(this), public :: set_time_grid => rom_problem_set_time_grid
     procedure, pass(this), public :: get_time_grid => rom_problem_get_time_grid
     procedure, pass(this), public :: local_spatial_size => &
          rom_problem_local_spatial_size
     procedure, pass(this), public :: weighted_density_pairing_local => &
          rom_problem_weighted_density_pairing_local
     procedure, pass(this), public :: get_output_root => rom_problem_get_output_root
     procedure, pass(this), public :: get_outer_output_directory => &
          rom_problem_get_outer_output_directory
     procedure, pass(this), private :: bind_reference_trajectory_export_view => &
          rom_problem_bind_reference_trajectory_export_view
     procedure, pass(this), public :: begin_basis_fd_diagnostic => &
          rom_problem_begin_basis_fd_diagnostic
     procedure, pass(this), public :: freeze_basis_fd_diagnostic => &
          rom_problem_freeze_basis_fd_diagnostic
     procedure, pass(this), public :: end_basis_fd_diagnostic => &
          rom_problem_end_basis_fd_diagnostic
     procedure, pass(this), private :: compute_sensitivity => &
          rom_problem_compute_sensitivity
     procedure, pass(this), public :: compute_mapped_sensitivity => &
          rom_problem_compute_mapped_sensitivity
     procedure, pass(this), public :: run_forward_unsteady => &
          rom_problem_run_forward_unsteady
     procedure, pass(this), public :: run_backward_unsteady => &
          rom_problem_run_backward_unsteady
     procedure, pass(this), public :: refresh => rom_problem_refresh
     procedure, pass(this), public :: project_density => rom_problem_project_density
     procedure, pass(this), public :: initialize_outputs => &
          rom_problem_initialize_outputs
     !> Write the initial reduced forward field, corresponding to
     !! simulation%write_forward(0) in the full-order optimizer.
     procedure, pass(this), public :: write_forward_output => &
          rom_problem_write_forward_output
     procedure, pass(this), public :: write_outputs => rom_problem_write_outputs
     procedure, pass(this), public :: write_inner_diagnostics => &
          rom_problem_write_inner_diagnostics
     procedure, pass(this), public :: compute_objectives => rom_problem_compute_objectives
     procedure, pass(this), public :: sync_objective_weights => &
          rom_problem_sync_objective_weights
     procedure, pass(this), public :: compute_density => rom_problem_compute_density
     procedure, pass(this), private :: verify_dirichlet_reconstruction => &
          rom_problem_verify_dirichlet_reconstruction
  end type rom_problem_t

contains

  !> Borrow the cohesive objective-list owner while this problem remains alive.
  !! Direct component access is private; diagnostics that need list-level
  !! inspection use this single functional-owner interface.
  function rom_problem_objective_functions(this) result(functionals)
    class(rom_problem_t), target, intent(inout) :: this
    type(rom_objective_list_t), pointer :: functionals
    functionals => this%objectives
  end function rom_problem_objective_functions

  !> Borrow the problem-owned basis for diagnostics and specialized adapters.
  !! The problem retains lifetime ownership; callers must not retain this
  !! pointer across problem reinitialization or teardown.
  function rom_problem_basis_owner(this) result(owner)
    class(rom_problem_t), target, intent(inout) :: this
    type(rom_basis_t), pointer :: owner
    owner => this%basis
  end function rom_problem_basis_owner

  !> Borrow problem-owned lift storage for diagnostics and specialized adapters.
  function rom_problem_lift_owner(this) result(owner)
    class(rom_problem_t), target, intent(inout) :: this
    type(rom_lift_t), pointer :: owner
    owner => this%lift
  end function rom_problem_lift_owner

  !> Borrow the current trajectory for diagnostics; invalidated by the next run.
  function rom_problem_trajectory_owner(this) result(owner)
    class(rom_problem_t), target, intent(inout) :: this
    type(rom_trajectory_t), pointer :: owner
    owner => this%trajectory
  end function rom_problem_trajectory_owner

  !> Report the revision used to validate the current reduced trajectory.
  integer(i8) function rom_problem_get_model_revision(this)
    class(rom_problem_t), intent(in) :: this
    rom_problem_get_model_revision = this%rom%get_revision()
  end function rom_problem_get_model_revision

  !> Borrow the cohesive closure-list owner while this problem remains alive.
  function rom_problem_closure_components(this) result(components)
    class(rom_problem_t), target, intent(inout) :: this
    type(rom_closure_list_t), pointer :: components
    components => this%closures
  end function rom_problem_closure_components

  !> Bind a supplied discrete time interval for reduced workflow diagnostics.
  !! Production initialisation resolves this once from the CASE file.
  subroutine rom_problem_set_time_grid(this, time_start, time_end, dt)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: time_start, time_end, dt
    if (.not. ieee_is_finite(time_start) .or. .not. ieee_is_finite(time_end) .or. &
         .not. ieee_is_finite(dt) .or. dt <= 0.0_rp .or. time_end <= time_start) &
         call neko_error('ROM time grid requires finite increasing bounds and positive dt')
    this%time_start = time_start
    this%time_end = time_end
    this%dt = dt
    this%n_steps = nint((time_end-time_start)/dt)
    if (this%n_steps < 1) call neko_error('ROM time grid has no time steps')
  end subroutine rom_problem_set_time_grid

  !> Return the interval as one cohesive value for numerical diagnostics.
  subroutine rom_problem_get_time_grid(this, time_start, time_end, dt, n_steps)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), intent(out) :: time_start, time_end, dt
    integer, intent(out) :: n_steps
    time_start = this%time_start
    time_end = this%time_end
    dt = this%dt
    n_steps = this%n_steps
  end subroutine rom_problem_get_time_grid

  !> Number of spatial quadrature entries owned on this MPI rank.
  pure function rom_problem_local_spatial_size(this) result(n)
    class(rom_problem_t), intent(in) :: this
    integer :: n
    n = this%weights%size()
  end function rom_problem_local_spatial_size

  !> Rank-local mass-weighted pairing used by sensitivity diagnostics.
  !! The caller performs the communicator reduction, matching the explicit
  !! local/global contract used by the ROM spatial assembly kernels.
  function rom_problem_weighted_density_pairing_local(this, gradient, direction) &
       result(value)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: gradient(:), direction(:)
    real(kind=rp) :: value
    integer :: n

    n = this%weights%size()
    if (size(gradient) /= n .or. size(direction) /= n) &
         call neko_error('ROM weighted density pairing has inconsistent local sizes')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call this%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
    value = sum(this%weights%x * gradient * direction)
  end function rom_problem_weighted_density_pairing_local

  !> Return ordered functional headers and values from the objective owner.
  !! The optimizer consumes this interface without reaching into the list.
  subroutine rom_problem_get_objective_log(this, headers, values)
    class(rom_problem_t), intent(in) :: this
    character(len=256), allocatable, intent(out) :: headers(:)
    real(kind=rp), allocatable, intent(out) :: values(:)

    allocate(headers(this%objectives%get_log_size()), &
         values(this%objectives%get_log_size()))
    call this%objectives%get_log_headers(headers)
    call this%objectives%get_log_values(values)
  end subroutine rom_problem_get_objective_log

  !> Check ROM functional headers against the initialized Neko-TOP objective
  !! list without exposing the reduced objective owner to the optimizer.
  subroutine rom_problem_validate_objective_log(this, problem)
    class(rom_problem_t), intent(in) :: this
    class(problem_t), intent(in) :: problem
    call this%objectives%validate_fom_log(problem)
  end subroutine rom_problem_validate_objective_log

  !> Expose output paths through the problem facade without exposing its writer.
  function rom_problem_get_output_root(this) result(path)
    class(rom_problem_t), intent(in) :: this
    character(len=:), allocatable :: path
    path = this%output%get_output_root()
  end function rom_problem_get_output_root

  function rom_problem_get_outer_output_directory(this) result(path)
    class(rom_problem_t), intent(in) :: this
    character(len=:), allocatable :: path
    path = this%output%get_outer_directory()
  end function rom_problem_get_outer_output_directory

  !> Gather active closure declarations for shared compatibility decisions.
  subroutine rom_problem_closure_capabilities(this, combined)
    class(rom_problem_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: combined
    call this%closures%capabilities(combined)
  end subroutine rom_problem_closure_capabilities

  !> Read ROM time-integration, rank, objective and admissibility settings.
  subroutine rom_problem_init_from_json(this, parameters, problem)
    class(rom_problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(problem_t), intent(in) :: problem
    type(rom_config_t) :: config
    type(rom_closure_compatibility_t) :: closure_compatibility
    type(rom_closure_capabilities_t) :: closure_capabilities
    type(json_file) :: numerics_parameters
    logical :: variable_dt
    integer :: time_order, polynomial_order
    integer :: stream_forward_rank, stream_adjoint_rank, stream_forward_stride
    integer :: stream_adjoint_stride, stream_forward_batch, stream_adjoint_batch
    character(len=:), allocatable :: stream_dtype
    character(len=128) :: closure_summary
    character(len=256) :: effective_message

    call this%free()
    call config%init(parameters)
    call this%closures%configure(parameters, config%basis_transform)
    call this%closures%capabilities(closure_capabilities)
    if (.not. config%history_depth_explicit .and. &
         closure_capabilities%required_history_outer_iterations > 0) &
         config%history_outer_iterations = &
         closure_capabilities%required_history_outer_iterations
    this%basis%basis_forward = trim(config%basis_forward)
    this%basis%basis_adjoint = trim(config%basis_adjoint)
    this%basis%basis_forward_modes = config%basis_forward_modes
    this%basis%basis_adjoint_modes = config%basis_adjoint_modes
    this%formulation = trim(config%formulation)
    this%sensitivity_source = trim(config%sensitivity_source)
    this%inner_iterations = config%inner_iterations
    this%history_outer_iterations = config%history_outer_iterations
    call this%closures%objective_contribution(this%objective_closure)
    call this%closures%auxiliary_state(this%auxiliary_closure)
    call this%closures%time_varying(this%time_varying_closure)
    closure_compatibility%basis_forward = config%basis_forward
    closure_compatibility%basis_adjoint = config%basis_adjoint
    closure_compatibility%formulation = config%formulation
    closure_compatibility%basis_transform = config%basis_transform
    closure_compatibility%sensitivity_source = config%sensitivity_source
    closure_compatibility%time_scheme = config%time_scheme
    closure_compatibility%differentiate_basis = config%differentiate_basis
    closure_compatibility%scale_forward_adjoint_modes = &
         config%scale_forward_adjoint_modes
    closure_compatibility%diagnostic_audit = config%diagnostic_audit
    closure_compatibility%history_outer_iterations = config%history_outer_iterations
    closure_compatibility%inner_iterations = config%inner_iterations
    closure_compatibility%basis_forward_modes = config%basis_forward_modes
    call this%closures%validate_configuration(closure_compatibility,parameters)
    this%basis%rank_forward = 0
    this%basis%rank_adjoint = 0
    this%basis%rank_enriched = 0
    this%substeps = config%substeps
    this%adjoint_forward_state_modes = config%adjoint_forward_state_modes
    this%basis%scalar_metric_weight = config%scalar_metric_weight
    this%admissibility_tolerance = config%admissibility_tolerance
    this%enable_output = config%enable_output
    this%write_trajectory_fields = config%enable_output .and. &
         config%write_trajectory_fields
    this%write_trajectory_diagnostics = config%enable_output .and. &
         config%trajectory_diagnostics
    this%trajectory_output_interval = config%trajectory_output_interval
    this%export_reduced_system = config%enable_output .and. &
         config%export_reduced_system
    this%reduced_system_export_directory = config%reduced_system_export_directory
    this%forward_constrained_enriched = this%formulation == 'separate_pod' .or. &
         this%formulation == 'forward_enriched_adjoint' .or. &
         config%scale_forward_adjoint_modes
    this%scale_forward_adjoint_modes = config%scale_forward_adjoint_modes
    this%basis_transform = trim(config%basis_transform)
    this%basis_transform_adaptive = trim(config%basis_transform) /= 'none'
    call this%basis%configure_transform(this%basis_transform)
    this%dealias = config%dealias
    if (this%dealias .and. this%basis_transform_adaptive) call neko_error( &
         'ROM dealiasing currently requires a fixed basis (basis_transform=none)')
    this%dealias_gl_order = 0
    if (this%dealias) then
       call json_get(parameters, 'case.numerics', numerics_parameters)
       call json_get_or_lookup(numerics_parameters, 'polynomial_order', polynomial_order)
       call json_get_or_lookup_or_default(numerics_parameters, 'dealiased_polynomial_order', &
            this%dealias_gl_order, (3 * (polynomial_order + 1)) / 2)
    end if
    this%differentiate_basis = config%differentiate_basis
    this%experimental_algebraic = config%experimental_algebraic
    this%basis_transform_tau = config%basis_transform_tau
    this%diagnostic_audit = config%diagnostic_audit
    this%audit_exact_algebraic = config%audit_exact_algebraic
    this%validate_full_order = config%validate_full_order
    this%validation_tolerance = config%validation_tolerance
    this%validation_gradient_tolerance = config%validation_gradient_tolerance
    closure_summary = this%closures%summary()
    stream_forward_rank = 0; stream_adjoint_rank = 0
    stream_forward_stride = 1; stream_adjoint_stride = 1
    stream_forward_batch = 0; stream_adjoint_batch = 0
    stream_dtype = 'double'
    call json_get_or_default(parameters, 'state_recovery.forward_stream.dtype', &
         stream_dtype, 'double')
    call json_get_or_default(parameters, 'state_recovery.forward_stream.n_modes', &
         stream_forward_rank, 0)
    call json_get_or_default(parameters, 'state_recovery.adjoint_stream.n_modes', &
         stream_adjoint_rank, stream_forward_rank)
    call json_get_or_default(parameters, 'state_recovery.forward_stream.i_stream', &
         stream_forward_stride, 1)
    call json_get_or_default(parameters, 'state_recovery.adjoint_stream.i_stream', &
         stream_adjoint_stride, stream_forward_stride)
    call json_get_or_default(parameters, 'state_recovery.forward_stream.batch_size', &
         stream_forward_batch, 0)
    call json_get_or_default(parameters, 'state_recovery.adjoint_stream.batch_size', &
         stream_adjoint_batch, stream_forward_batch)
    call neko_log%message('ROM spaces forward='//trim(config%basis_forward)// &
         ', adjoint='//trim(config%basis_adjoint))
    write(effective_message,'(A,I0,A,I0,A,I0,A,I0,A)') &
         'ROM retained rank requests=',config%basis_forward_modes,'/', &
         config%basis_adjoint_modes,'; POD streams=',stream_forward_rank,'/', &
         stream_adjoint_rank,' (rank 0 uses recovered rank)'
    call neko_log%message(trim(effective_message))
    write(effective_message,'(A,I0,A,I0,A,I0,A,I0)') &
         'ROM stream strides=',stream_forward_stride,'/',stream_adjoint_stride, &
         '; history depth=',config%history_outer_iterations, &
         '; reduced substeps=',config%substeps
    call neko_log%message(trim(effective_message))
    write(effective_message,'(A,A,A,ES12.4,A,A,A,A,A)') &
         'ROM transformation=',trim(config%basis_transform),', tau=', &
         config%basis_transform_tau,', differentiate=', &
         merge('true ','false',config%differentiate_basis),'; dealias=', &
         merge('true ','false',config%dealias),'; closures='
    call neko_log%message(trim(effective_message)//trim(closure_summary))
    write(effective_message,'(A,I0,A,I0,A,I0,A,I0,A,A)') &
         'ROM stream batch=',stream_forward_batch,'/',stream_adjoint_batch, &
         '; stride=',stream_forward_stride,'/',stream_adjoint_stride, &
         '; dtype=',trim(stream_dtype)
    call neko_log%message(trim(effective_message))
    call neko_log%message('ROM effective sensitivity source: '// &
         trim(this%sensitivity_source))
    ! Canonical formulations use Galerkin forward dynamics. Independent test
    ! spaces are handled by the explicit constrained-enriched formulation.
    call json_get_or_lookup(parameters, 'case.numerics.time_order', time_order)
    if (time_order /= 1) call neko_error('rom_mma currently requires case.numerics.time_order=1')
    call json_get_or_default(parameters, 'case.time.variable_timestep', &
         variable_dt, .false.)
    if (variable_dt) call neko_error('rom_mma does not support variable timestep yet')
    call this%objectives%configure(problem)
  end subroutine rom_problem_init_from_json

  !> Initialise the ROM time grid and problem-dependent physical metadata.
  subroutine rom_problem_initialize(this, problem, design, simulation)
    class(rom_problem_t), intent(inout) :: this
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), target, intent(inout) :: simulation
    integer :: dns_steps
    real(kind=rp) :: dns_dt
    this%simulation => simulation
    ! Use the pointer association, since simulation_t's legacy convenience
    ! flag is not populated by every Neko scalar initialisation path.
    this%has_scalar = associated(simulation%scalars)
    if (this%has_scalar) then
       if (.not. allocated(simulation%scalars%scalar_fields) .or. &
            size(simulation%scalars%scalar_fields) /= 1) then
          call neko_error('rom_mma supports exactly one passive scalar')
       end if
    end if
    if (this%objectives%requires_scalar_state() .and. .not. this%has_scalar) then
       call neko_error('an active ROM objective requires one passive scalar')
    end if
    ! Reset Neko before constructing the lift so its retained reference fields
    ! are taken from the same canonical initial-condition path used by the
    ! forward solver, including user-defined fluid and scalar ICs.
    call simulation%reset()
    ! Construct the lift before the full-order run starts.  State recovery has
    ! already used the same ROM-local construction for its initial stream.
    call this%lift%init(simulation%neko_case, &
         urans_eddy_mode=associated(this%time_varying_closure))
    if (.not. this%lift%enabled) call neko_error( &
         'ROM requires a spatial lift constructed from the case velocity BCs')
    call problem%compute(design, simulation)
    ! The ROM optimizer uses this existing full-order initialization solve to
    ! establish the time grid and objective state.  Mirror mma_optimizer's
    ! iteration-zero forward output while those physical fields are current.
    if (this%enable_output) call simulation%write_forward(0)
    call problem%compute_sensitivity(design, simulation)
    if (this%enable_output) then
       call simulation%write_adjoint(0)
    end if
    dns_steps = simulation%n_timesteps
    dns_dt = real(simulation%neko_case%time%dt, rp)
    this%time_start = real(simulation%neko_case%time%start_time, rp)
    this%time_end = real(simulation%neko_case%time%end_time, rp)
    if (dns_steps < 1 .or. dns_dt <= 0.0_rp) call neko_error('invalid Neko ROM time grid')
    if (abs(this%time_start + dns_dt * real(dns_steps, rp) - this%time_end) &
         > 100.0_rp * epsilon(this%time_end) * max(1.0_rp, abs(this%time_end))) then
       call neko_error('rom_mma requires a fixed timestep ending exactly at case.time.end_time')
    end if
    ! Refine only the reduced time grid.  The full-order/DNS timestep and
    ! simulation timestep count remain unchanged for the surrounding Neko
    ! lifecycle; every ROM step uses the same BDF1 map with dt/substeps.
    this%n_steps = dns_steps * this%substeps
    this%dt = dns_dt / real(this%substeps, rp)
    if (abs(this%time_start + this%dt * real(this%n_steps, rp) - this%time_end) &
         > 1000.0_rp * epsilon(this%time_end) * max(1.0_rp, abs(this%time_end))) then
       call neko_error('ROM substepping does not preserve the configured physical time interval')
    end if
    call simulation%reset()
  end subroutine rom_problem_initialize

  !> Release ROM operators, trajectories, outputs and basis storage.
  subroutine rom_problem_free(this)
    class(rom_problem_t), intent(inout) :: this
    call this%rom%free()
    call this%adjoint_output_workspace%free()
    call this%closures%free()
    nullify(this%auxiliary_closure, this%objective_closure, &
         this%time_varying_closure)
    call this%basis%free_adaptive_reference()
    this%potential_construction_seconds = 0.0_rp
    this%potential_poisson_solves = 0.0_rp
    call this%basis%free()
    call rom_problem_free_arrays(this)
    call this%objectives%free()
    call this%output%free()
    call rom_problem_free_trajectories(this)
    call this%lift%free()
    nullify(this%simulation)
    this%rom_ready = .false.
    this%reduced_system_exported = .false.
    this%reference_trajectory_exported = .false.
  end subroutine rom_problem_free

  !> Release only forward and adjoint trajectory storage.
  subroutine rom_problem_free_trajectories(this)
    class(rom_problem_t), intent(inout) :: this
    call this%trajectory%free(); call this%time_scheme%free(); call this%enriched_time_scheme%free(); call this%adjoint%free(); call this%lambda_history%free()
    call this%exact_adjoint%free()
    call this%running_gradient%free(); call this%terminal_gradient%free()
    call this%enriched_running_gradient%free()
    call this%enriched_terminal_gradient%free()
    call this%lambda_sum%free(); call this%correlation%free()
    call this%enriched_lambda_sum%free(); call this%enriched_correlation%free()
    call this%cost_sum_a%free(); call this%cost_sum_aa%free()
    this%forward_ready = .false.
    this%objectives_ready = .false.
    this%backward_ready = .false.
  end subroutine rom_problem_free_trajectories

  !> Load a common velocity basis and assemble all fixed reduced operators.
  subroutine rom_problem_initialize_from_basis(this, basis, n_modes, &
       n_fields, simulation)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: basis(:, :)
    integer, intent(in) :: n_modes, n_fields
    type(simulation_t), target, intent(inout) :: simulation
    integer :: expected_rows
    call this%operators%invalidate_projected_tensor()
    call this%objectives%invalidate_cache()
    call this%operators%invalidate_scalar_transport_cache()
    this%simulation => simulation
    if (this%formulation /= 'forward_galerkin') call neko_error( &
         'This ROM formulation requires separate streamed forward and adjoint bases')
    if (n_modes < 1 .or. size(basis, 2) /= n_modes .or. &
         (n_fields /= 3 .and. n_fields /= 4)) then
       call neko_error('ROM diagnostic basis must contain velocity or velocity/scalar fields')
    end if
    expected_rows = 3 * simulation%fluid%u%dof%size()
    if (n_fields == 4) expected_rows = 4 * simulation%fluid%u%dof%size()
    if (size(basis, 1) /= expected_rows) then
       call neko_error('ROM diagnostic basis rows do not match the velocity fields')
    end if
    ! The supplied-basis path can be entered without rom_problem_initialize.
    ! Reset the live Neko case explicitly so the initial-state projection below
    ! uses the case-defined IC rather than whatever fields a previous caller
    ! left in the simulation object.
    call simulation%reset()
    if (.not. this%lift%enabled) call this%lift%init(simulation%neko_case, &
         urans_eddy_mode=associated(this%time_varying_closure))
    if (.not. this%lift%enabled) call neko_error( &
         'ROM diagnostic basis requires a spatial velocity lift')
    call this%basis%set_mode_representations(basis,basis,n_fields,.true.)
    call this%basis%set_family_provenance(n_modes,n_modes,n_modes,.true.)
    if (n_fields == 4) call this%basis%restrict_scalar_representation( &
         simulation,n_modes,3*simulation%fluid%u%dof%size())
    ! This matrix remains host staging.  assemble_fixed performs the one
    ! basis-refresh upload for each retained mesh mode vector; a second device
    ! copy of the complete basis would duplicate transfer and storage.
    this%has_scalar = n_fields == 4
    if (this%has_scalar .and. .not. associated(simulation%scalars)) then
       call neko_error('scalar ROM basis supplied to a scalar-free simulation')
    end if
    call rom_problem_assemble_fixed(this, simulation)
    call rom_problem_setup_masks(this, simulation)
    call rom_problem_assemble_objective_operators(this)
  end subroutine rom_problem_initialize_from_basis

  !> Run the ROM forward/adjoint lifecycle and return objective data.
  subroutine rom_problem_compute(this, design, objective, final_state)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    real(kind=rp), intent(out) :: objective
    real(kind=rp), allocatable, intent(out) :: final_state(:)
    integer :: r
    this%basis_adaptation_seconds = 0.0_rp
    this%spatial_mode_derivatives_seconds = 0.0_rp
    this%forward_local_operator_assembly_seconds = 0.0_rp
    this%adjoint_local_operator_assembly_seconds = 0.0_rp
    this%objective_operator_assembly_seconds = 0.0_rp
    this%initial_state_projection_seconds = 0.0_rp
    this%forward_ode_seconds = 0.0_rp
    this%exact_adjoint_seconds = 0.0_rp
    this%projected_tensor_assembly_seconds = 0.0_rp
    this%projected_adjoint_integration_seconds = 0.0_rp
    this%temporal_correlation_seconds = 0.0_rp
    this%spatial_sensitivity_seconds = 0.0_rp
    this%velocity_mode_cotangent_seconds = 0.0_rp
    this%scalar_mode_cotangent_seconds = 0.0_rp
    this%derivative_transpose_seconds = 0.0_rp
    this%basis_transform_pullback_seconds = 0.0_rp
    this%potential_transform_seconds = 0.0_rp
    this%potential_transpose_seconds = 0.0_rp
    call this%operators%reset_cache_hit_metrics()
    call this%objectives%reset_scalar_cache_hit()
    call this%run_forward_unsteady(design)
    call this%compute_objectives(objective)
    call this%run_backward_unsteady()
    ! The host dictionaries have served reference projection and closure
    ! preparation by this point. Keep only the active GLL vectors/gradients for
    ! inner candidates; the next outer refresh installs a new dictionary.
    call this%basis%release_dictionary_staging()
    r = this%trajectory%states%get_nrows()
    allocate(final_state(r))
    final_state = this%trajectory%states%x(:, this%n_steps + 1)
  end subroutine rom_problem_compute

  !> Copy compact scalar diagnostics for the most recent ROM evaluation.
  !! The optimizer owns its logging and never receives ROM spatial storage.
  subroutine rom_problem_get_evaluation_result(this, result)
    class(rom_problem_t), intent(in) :: this
    type(rom_evaluation_result_t), intent(out) :: result
    result%objective = this%objective_values%objective
    call this%objectives%get_evaluation_result( &
         result%objective_values,result%objective_weights)
    result%objective_values%objective = result%objective
    result%sensitivity_source = this%sensitivity_source
  end subroutine rom_problem_get_evaluation_result

  !> Pull continuation-updated weights from the authoritative FOM objectives.
  subroutine rom_problem_sync_objective_weights(this, problem)
    class(rom_problem_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    call this%objectives%sync_weights(problem)
  end subroutine rom_problem_sync_objective_weights

  !> Copy the small configuration-derived control surface for ROM-MMA.
  subroutine rom_problem_get_optimizer_policy(this, policy)
    class(rom_problem_t), intent(in) :: this
    type(rom_optimizer_policy_t), intent(out) :: policy
    policy%inner_iterations = this%inner_iterations
    policy%substeps = this%substeps
    policy%formulation = this%formulation
    policy%sensitivity_source = this%sensitivity_source
    policy%forward_constrained_enriched = this%forward_constrained_enriched
    policy%experimental_algebraic = this%experimental_algebraic
    policy%basis_transform_adaptive = this%basis_transform_adaptive
    policy%basis_transform = this%basis_transform
    policy%differentiate_basis = this%differentiate_basis
    policy%basis_transform_tau = this%basis_transform_tau
    block
      type(rom_closure_capabilities_t) :: closure_capabilities
      call this%closures%capabilities(closure_capabilities)
      policy%closure_frozen_basis_only = closure_capabilities%frozen_basis_only
      policy%closure_directional_fd_check = closure_capabilities%directional_fd_check
      policy%closure_time_varying_reference = &
           closure_capabilities%time_varying_reference
    end block
    policy%validate_full_order = this%validate_full_order
    policy%diagnostic_audit = this%diagnostic_audit
    policy%audit_exact_algebraic = this%audit_exact_algebraic
    policy%validation_tolerance = this%validation_tolerance
    policy%validation_gradient_tolerance = this%validation_gradient_tolerance
  end subroutine rom_problem_get_optimizer_policy

  !> Copy the scalar performance values currently owned by this ROM problem.
  subroutine rom_problem_get_performance_metrics(this, metrics)
    class(rom_problem_t), intent(in) :: this
    type(rom_performance_metrics_t), intent(out) :: metrics
    real(kind=rp) :: projected_hit, scalar_transport_hit
    call this%operators%get_cache_hit_metrics(projected_hit,scalar_transport_hit)
    metrics%basis_adaptation_seconds = this%basis_adaptation_seconds
    metrics%spatial_mode_derivatives_seconds = this%spatial_mode_derivatives_seconds
    metrics%forward_local_operator_assembly_seconds = &
         this%forward_local_operator_assembly_seconds
    metrics%adjoint_local_operator_assembly_seconds = &
         this%adjoint_local_operator_assembly_seconds
    metrics%objective_operator_assembly_seconds = &
         this%objective_operator_assembly_seconds
    metrics%initial_state_projection_seconds = this%initial_state_projection_seconds
    metrics%forward_ode_seconds = this%forward_ode_seconds
    metrics%exact_adjoint_seconds = this%exact_adjoint_seconds
    metrics%projected_tensor_assembly_seconds = this%projected_tensor_assembly_seconds
    metrics%projected_adjoint_integration_seconds = &
         this%projected_adjoint_integration_seconds
    metrics%temporal_correlation_seconds = this%temporal_correlation_seconds
    metrics%spatial_sensitivity_seconds = this%spatial_sensitivity_seconds
    metrics%velocity_mode_cotangent_seconds = this%velocity_mode_cotangent_seconds
    metrics%scalar_mode_cotangent_seconds = this%scalar_mode_cotangent_seconds
    metrics%derivative_transpose_seconds = this%derivative_transpose_seconds
    metrics%basis_transform_pullback_seconds = this%basis_transform_pullback_seconds
    metrics%projected_tensor_cache_hit = projected_hit
    metrics%scalar_transport_cache_hit = scalar_transport_hit
    metrics%scalar_transport_cache_build_seconds = &
         this%operators%get_scalar_transport_cache_build_seconds()
    metrics%potential_construction_seconds = this%potential_construction_seconds
    metrics%potential_poisson_solves = this%potential_poisson_solves
    metrics%potential_transform_seconds = this%potential_transform_seconds
    metrics%potential_transpose_seconds = this%potential_transpose_seconds
  end subroutine rom_problem_get_performance_metrics

  !> Save adaptive-basis state before a directional FD diagnostic.
  subroutine rom_problem_begin_basis_fd_diagnostic(this, saved_adaptive)
    class(rom_problem_t), intent(inout) :: this
    logical, intent(out) :: saved_adaptive
    saved_adaptive = this%adaptive_modes_frozen
  end subroutine rom_problem_begin_basis_fd_diagnostic

  !> Freeze candidate basis adaptation for the frozen finite-difference probe.
  subroutine rom_problem_freeze_basis_fd_diagnostic(this)
    class(rom_problem_t), intent(inout) :: this
    this%adaptive_modes_frozen = .true.
  end subroutine rom_problem_freeze_basis_fd_diagnostic

  !> Restore the adaptive-basis state saved at diagnostic entry.
  subroutine rom_problem_end_basis_fd_diagnostic(this, saved_adaptive)
    class(rom_problem_t), intent(inout) :: this
    logical, intent(in) :: saved_adaptive
    this%adaptive_modes_frozen = saved_adaptive
  end subroutine rom_problem_end_basis_fd_diagnostic

  !> Form the full-dimensional ROM objective design sensitivity.
  subroutine rom_problem_compute_sensitivity(this, density)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: density
    real(kind=rp) :: timer_start
    if (.not. this%backward_ready) call neko_error( &
         'ROM sensitivity requested before run_backward_unsteady')
    timer_start = real(MPI_WTIME(),rp)
    call this%compute_density(density)
    this%spatial_sensitivity_seconds = real(MPI_WTIME(),rp) - timer_start
  end subroutine rom_problem_compute_sensitivity

  !> Compute the raw ROM density and map it through the active Neko design.
  !! Optimizer workflows receive both forms from one cohesive operation while
  !! retaining separate timing for the spatial adjoint and design mapping.
  subroutine rom_problem_compute_mapped_sensitivity(this, design, density, &
       gradient, source, density_seconds, mapping_seconds)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(vector_t), intent(inout) :: density, gradient
    character(len=*), intent(in), optional :: source
    real(kind=rp), intent(out), optional :: density_seconds, mapping_seconds
    real(kind=rp) :: started, density_elapsed, mapping_elapsed

    started = real(MPI_WTIME(),rp)
    if (present(source)) then
       if (.not. this%backward_ready) call neko_error( &
            'ROM sensitivity requested before run_backward_unsteady')
       call this%compute_density(density,source)
       this%spatial_sensitivity_seconds = real(MPI_WTIME(),rp)-started
    else
       call this%compute_sensitivity(density)
    end if
    density_elapsed = real(MPI_WTIME(),rp)-started

    started = real(MPI_WTIME(),rp)
    call this%project_density(design,density,gradient)
    mapping_elapsed = real(MPI_WTIME(),rp)-started
    if (present(density_seconds)) density_seconds = density_elapsed
    if (present(mapping_seconds)) mapping_seconds = mapping_elapsed
  end subroutine rom_problem_compute_mapped_sensitivity



  !> Integrate the reduced forward equations through the configured time grid.
  subroutine rom_problem_run_forward_unsteady(this, design)
    class(rom_problem_t), intent(inout), target :: this
    type(vector_t), pointer :: candidate_constant
    type(matrix_t), pointer :: candidate_linear
    type(matrix_t), pointer :: candidate_implicit
    type(matrix_t), pointer :: enriched_implicit
    type(rom_bdf1_export_context_t) :: export_context
    type(rom_problem_export_view_t) :: export_view
    type(rom_reference_trajectory_export_view_t) :: trajectory_export_view
    integer :: candidate_constant_index, candidate_linear_index
    integer :: candidate_implicit_index
    integer :: enriched_implicit_index
    integer :: export_inner
    character(len=32) :: export_inner_name
    character(len=32) :: export_eval_name
    class(design_t), intent(inout) :: design
    integer :: r, e
    real(kind=rp) :: timer_start
    real(kind=rp) :: export_cross_mass_condition
    character(len=128) :: effective_message
    call rom_problem_free_trajectories(this)
    r = this%operators%mass%get_nrows()
    if (this%adjoint_forward_state_modes > r) call neko_error( &
         'ROM adjoint.forward_state_modes exceeds the active forward ROM rank')
    if (this%adjoint_forward_state_modes > 0) then
       write(effective_message,'(A,I0,A,I0)') &
            'ROM adjoint forward-state truncation=', &
            this%adjoint_forward_state_modes,'/',r
       call neko_log%message(trim(effective_message))
    end if
    e = r
    if (this%forward_constrained_enriched) e = this%basis%get_enriched_adjoint_rank()
    call this%operators%prepare_candidate_blocks(r,e, &
         this%forward_constrained_enriched)
    call rom_problem_assemble_candidate(this,design)
    call neko_scratch_registry%request_vector(candidate_constant, candidate_constant_index, &
         r, .true.)
    call neko_scratch_registry%request_matrix(candidate_linear, candidate_linear_index, &
         r, r, .true.)
    call neko_scratch_registry%request_matrix(candidate_implicit, candidate_implicit_index, &
         r, r, .true.)
    ! Reduced operators are host-owned dense algebra.  Do not use matrix/vector
    ! container assignment here: on an accelerator it copies the device mirror,
    ! while assembly intentionally populated the host mirror with scalar
    ! contractions.
    candidate_constant%x = this%operators%fixed_constant%x - this%operators%candidate_brinkman_lift%x
    candidate_linear%x = this%operators%fixed_linear%x
    ! Brinkman damping is part of the implicit BDF1 operator.  The positive
    ! assembled damping matrix therefore enters with a minus sign in the
    ! residual operator, so M - dt*(I_fixed - B) adds +dt*B to the solved
    ! step matrix.
    candidate_implicit%x = this%operators%fixed_implicit%x - this%operators%candidate_brinkman%x
    ! fixed_implicit contains only homogeneous molecular momentum/scalar
    ! diffusion.  The lift forcing and design-dependent Brinkman damping
    ! must not be scaled. Fit once at the reference design, freeze for MMA.
    call this%closures%calibrate_reference(this%simulation,this%basis, &
         this%weights,this%lift,this%objectives,this%operators%mass, &
         this%operators%trial_mass,candidate_constant,candidate_linear, &
         candidate_implicit,this%operators%fixed_implicit, &
         this%operators%quadratic,this%initial_state,this%dt,this%n_steps, &
         this%time_start,this%time_end,this%output%get_outer_directory(), &
         pe_rank == 0)
    call this%closures%prepare_reference(this%simulation,this%basis, &
         this%weights,this%lift,this%operators%mass,this%operators%trial_mass, &
         candidate_constant,candidate_linear,candidate_implicit, &
         this%operators%quadratic,this%initial_state,this%dt,this%n_steps, &
         this%time_start,this%output%get_outer_iteration(), &
         this%export_reduced_system,pe_rank == 0)
    call this%closures%add_operator_contributions(this%operators%fixed_implicit, &
         candidate_linear,candidate_implicit)
    if (this%export_reduced_system .and. .not. this%reduced_system_exported) then
       call rom_problem_bind_export_view(this, export_view)
       call rom_problem_export_reduced_system(export_view, candidate_constant, &
            candidate_linear, candidate_implicit, export_cross_mass_condition)
       this%basis%dictionary_cross_mass_condition = export_cross_mass_condition
       this%reduced_system_exported = .true.
    end if
    call this%rom%init(this%operators%mass, candidate_constant, candidate_linear, &
         this%operators%quadratic, candidate_implicit)
    call this%closures%prepare_memory_runtime(this%basis%forward_family_indices)
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%request_matrix(enriched_implicit, &
            enriched_implicit_index, e, e, .true.)
       enriched_implicit%x = this%operators%enriched_fixed_implicit%x - &
            this%operators%candidate_enriched_brinkman%x
       if (associated(this%objective_closure)) call this%objective_closure%add_operator_contribution( &
            this%operators%enriched_fixed_implicit, &
            this%operators%enriched_fixed_linear,enriched_implicit)
       call this%enriched_adjoint_model%init_linearized_adjoint( &
            this%operators%enriched_mass, enriched_implicit)
       call neko_scratch_registry%relinquish_matrix(enriched_implicit_index)
       nullify(enriched_implicit)
       call this%enriched_time_scheme%prepare(this%enriched_adjoint_model, this%dt)
    end if
    if (associated(this%auxiliary_closure)) then
       if (this%auxiliary_closure%has_runtime()) then
       call this%trajectory%init(r, this%n_steps, this%rom%get_revision(), &
            this%basis%active_value_revision, this%time_start, this%dt, &
            auxiliary_state_rank=this%auxiliary_closure%runtime_size(), &
            basis_storage_revision=this%basis%active_storage_revision)
       else
       call this%trajectory%init(r, this%n_steps, this%rom%get_revision(), &
            this%basis%active_value_revision, this%time_start, this%dt, &
            basis_storage_revision=this%basis%active_storage_revision)
       end if
    else
       call this%trajectory%init(r, this%n_steps, this%rom%get_revision(), &
            this%basis%active_value_revision, this%time_start, this%dt, &
            basis_storage_revision=this%basis%active_storage_revision)
    end if
    call this%running_gradient%init(r, this%n_steps)
    call this%terminal_gradient%init(r)
    if (this%forward_constrained_enriched) then
       call this%enriched_running_gradient%init(e, this%n_steps)
       call this%enriched_terminal_gradient%init(e)
    end if
    call this%cost_sum_a%init(r)
    call this%cost_sum_aa%init(r,r)
    timer_start = real(MPI_WTIME(),rp)
    if (this%export_reduced_system) then
       export_context%directory = trim(this%reduced_system_export_directory)
       export_context%outer_iteration = this%output%get_outer_iteration()
       export_context%basis_forward = trim(this%basis%basis_forward)
       export_context%basis_adjoint = trim(this%basis%basis_adjoint)
       export_context%trial_basis_rank = r
       export_context%test_basis_rank = r
       if (this%formulation /= 'forward_galerkin') &
            export_context%test_basis_rank = this%basis%test_rank()
       export_context%forward_basis_rank = this%basis%n_modes
       export_context%adjoint_basis_rank = this%basis%test_rank()
       export_context%enriched_basis_rank = this%basis%get_enriched_adjoint_rank()
       export_context%time_start = this%time_start
       export_context%evaluation_index = this%reduced_system_export_count
       if (this%output%is_initialized() .and. this%output%get_inner_iteration() < 0) then
          export_context%directory = trim(export_context%directory)//'/reference'
          export_context%design_id = 'reference'
          export_context%inner_iteration = -1
       else if (this%output%is_initialized()) then
          ! The previous output sample is the current optimizer iterate. The
          ! forward call evaluates the next candidate, recorded after this
          ! integration by write_outputs.
          export_inner = this%output%get_inner_iteration() + 1
          write(export_inner_name, '("inner_",I3.3)') export_inner
          export_context%directory = trim(export_context%directory)//'/'// &
               trim(export_inner_name)
          export_context%design_id = trim(export_inner_name)
          export_context%inner_iteration = export_inner
       else
          export_inner = this%reduced_system_export_count
          write(export_inner_name, '("evaluation_",I3.3)') export_inner
          export_context%directory = trim(export_context%directory)//'/'// &
               trim(export_inner_name)
          export_context%design_id = trim(export_inner_name)
          export_context%outer_iteration = -1
          export_context%inner_iteration = -1
       end if
       if (this%output%is_initialized() .and. &
            this%reduced_system_export_count > 0) then
          write(export_eval_name, '("evaluation_",I3.3)') &
               this%reduced_system_export_count
          export_context%directory = trim(export_context%directory)//'/'// &
               trim(export_eval_name)
       end if
       call rom_problem_forward_run(this, export_context)
       this%reduced_system_export_count = this%reduced_system_export_count + 1
    else
       call rom_problem_forward_run(this)
    end if
    this%forward_ode_seconds = this%forward_ode_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    call neko_scratch_registry%relinquish_vector(candidate_constant_index)
    call neko_scratch_registry%relinquish_matrix(candidate_linear_index)
    call neko_scratch_registry%relinquish_matrix(candidate_implicit_index)
    nullify(candidate_constant); nullify(candidate_linear); nullify(candidate_implicit)
    this%forward_ready = .true.
    if (this%export_reduced_system .and. .not. this%reference_trajectory_exported) then
       call this%bind_reference_trajectory_export_view(trajectory_export_view)
       call rom_problem_export_reference_trajectory(trajectory_export_view)
       this%reference_trajectory_exported = .true.
    end if
    if (this%write_trajectory_fields .and. this%output%is_initialized()) &
         call rom_problem_write_forward_trajectory(this)
  end subroutine rom_problem_run_forward_unsteady

  !> Bind only the closure capabilities selected by the factory for a BDF1
  !! forward solve. Empty closure lists pass no auxiliary or time-varying
  !! object, so the trajectory allocates no closure state.
  subroutine rom_problem_forward_run(this, export_context)
    class(rom_problem_t), intent(inout) :: this
    type(rom_bdf1_export_context_t), intent(in), optional :: export_context
    logical :: has_urans
    has_urans = associated(this%time_varying_closure)
    if (present(export_context)) then
       if (has_urans) then
          if (associated(this%auxiliary_closure)) then
             call rom_model_export_bdf1_system(this%rom,this%initial_state, &
                  this%dt,this%n_steps,export_context, &
                  closure=this%time_varying_closure,auxiliary=this%auxiliary_closure)
          else
             call rom_model_export_bdf1_system(this%rom,this%initial_state, &
                  this%dt,this%n_steps,export_context,closure=this%time_varying_closure)
          end if
       else if (associated(this%auxiliary_closure)) then
          call rom_model_export_bdf1_system(this%rom,this%initial_state, &
               this%dt,this%n_steps,export_context,auxiliary=this%auxiliary_closure)
       else
          call rom_model_export_bdf1_system(this%rom,this%initial_state, &
               this%dt,this%n_steps,export_context)
       end if
    end if
    if (has_urans) then
       if (associated(this%auxiliary_closure)) then
          call this%time_scheme%forward(this%rom,this%initial_state,this%dt, &
               this%trajectory,closure=this%time_varying_closure, &
               basis_revision=this%basis%active_value_revision, &
               basis_storage_revision=this%basis%active_storage_revision, &
               auxiliary=this%auxiliary_closure)
       else
          call this%time_scheme%forward(this%rom,this%initial_state,this%dt, &
               this%trajectory,closure=this%time_varying_closure, &
               basis_revision=this%basis%active_value_revision, &
               basis_storage_revision=this%basis%active_storage_revision)
       end if
    else if (associated(this%auxiliary_closure)) then
       call this%time_scheme%forward(this%rom,this%initial_state,this%dt, &
            this%trajectory,basis_revision=this%basis%active_value_revision, &
            basis_storage_revision=this%basis%active_storage_revision, &
            auxiliary=this%auxiliary_closure)
    else
       call this%time_scheme%forward(this%rom,this%initial_state,this%dt, &
            this%trajectory,basis_revision=this%basis%active_value_revision, &
            basis_storage_revision=this%basis%active_storage_revision)
    end if
  end subroutine rom_problem_forward_run

  !> Bind a short-lived, read-only view over the live problem-owned export
  !! data. The owner remains in scope through both export calls; no pointers
  !! are retained by the output module.
  subroutine rom_problem_bind_export_view(this, view)
    class(rom_problem_t), intent(inout), target :: this
    type(rom_problem_export_view_t), intent(out) :: view

    view%reduced_system_export_directory = this%reduced_system_export_directory
    if (associated(this%simulation)) view%simulation => this%simulation
    view%basis => this%basis
    view%operators => this%operators
    view%lift => this%lift
    call this%basis%bind_trial_dictionary(view%basis_modes)
    call this%basis%bind_test_dictionary(view%test_basis_modes)
    view%initial_state => this%initial_state
    view%weights => this%weights
    view%closures => this%closures
    view%forward_constrained_enriched = this%forward_constrained_enriched
    view%has_scalar = this%has_scalar
    view%dealias = this%dealias
    view%differentiate_basis = this%differentiate_basis
    view%dealias_gl_order = this%dealias_gl_order
    view%n_steps = this%n_steps
    view%substeps = this%substeps
    view%time_start = this%time_start
    view%time_end = this%time_end
    view%dt = this%dt
    view%viscosity = this%viscosity
    view%density = this%density
    view%basis_transform_tau = this%basis_transform_tau
    view%admissibility_tolerance = this%admissibility_tolerance
    view%basis_transform = this%basis_transform
    view%formulation = this%formulation
    view%sensitivity_source = this%sensitivity_source
  end subroutine rom_problem_bind_export_view

  !> Bind only the state and time-grid data needed by the trajectory CSV.
  subroutine rom_problem_bind_reference_trajectory_export_view(this, view)
    class(rom_problem_t), intent(inout), target :: this
    type(rom_reference_trajectory_export_view_t), intent(out) :: view
    view%directory = this%reduced_system_export_directory
    view%states => this%trajectory%states
    view%n_steps = this%n_steps
    view%time_start = this%time_start
    view%dt = this%dt
  end subroutine rom_problem_bind_reference_trajectory_export_view




  !> Evaluate time-integrated ROM objectives and their state derivatives.
  subroutine rom_problem_compute_objectives(this, objective)
    class(rom_problem_t), target, intent(inout) :: this
    type(matrix_t), target :: truncated_states
    type(matrix_t), pointer :: adjoint_states
    type(rom_objective_values_t) :: truncated_values
    real(kind=rp), intent(out) :: objective

    if (.not. this%forward_ready) call neko_error( &
         'ROM objectives requested before run_forward_unsteady')
    if (.not. this%trajectory%is_current(this%rom%get_revision(), &
         this%basis%active_value_revision, this%basis%active_storage_revision)) &
         error stop 'ROM trajectory has stale model/basis revision'
    if (associated(this%objective_closure)) then
    call this%objectives%evaluate_trajectory(this%trajectory%states, &
         this%time_start, this%time_end, this%dt, &
         this%n_steps, this%objective_closure, &
         this%forward_constrained_enriched, this%running_gradient, &
         this%terminal_gradient, this%enriched_running_gradient, &
         this%enriched_terminal_gradient, this%cost_sum_a, this%cost_sum_aa, &
         this%objective_values)
    else
    call this%objectives%evaluate_trajectory(this%trajectory%states, &
         this%time_start, this%time_end, this%dt, this%n_steps, &
         enriched=this%forward_constrained_enriched, &
         running_gradient=this%running_gradient, &
         terminal_gradient=this%terminal_gradient, &
         enriched_running_gradient=this%enriched_running_gradient, &
         enriched_terminal_gradient=this%enriched_terminal_gradient, &
         cost_sum_a=this%cost_sum_a, cost_sum_aa=this%cost_sum_aa, &
         values=this%objective_values)
    end if
    if (this%adjoint_forward_state_modes > 0) then
       call rom_problem_make_adjoint_state_view(this,this%trajectory%states, &
            truncated_states,adjoint_states)
       if (associated(this%objective_closure)) then
          call this%objectives%evaluate_trajectory(adjoint_states, &
               this%time_start,this%time_end,this%dt,this%n_steps, &
               this%objective_closure,this%forward_constrained_enriched, &
               this%running_gradient,this%terminal_gradient, &
               this%enriched_running_gradient,this%enriched_terminal_gradient, &
               this%cost_sum_a,this%cost_sum_aa,truncated_values, &
               record_values=.false.)
       else
          call this%objectives%evaluate_trajectory(adjoint_states, &
               this%time_start,this%time_end,this%dt,this%n_steps, &
               enriched=this%forward_constrained_enriched, &
               running_gradient=this%running_gradient, &
               terminal_gradient=this%terminal_gradient, &
               enriched_running_gradient=this%enriched_running_gradient, &
               enriched_terminal_gradient=this%enriched_terminal_gradient, &
               cost_sum_a=this%cost_sum_a,cost_sum_aa=this%cost_sum_aa, &
               values=truncated_values,record_values=.false.)
       end if
    end if
    objective = this%objective_values%objective
    this%objectives_ready = .true.
  end subroutine rom_problem_compute_objectives

  !> Integrate the reduced discrete adjoint backward through stored states.
  subroutine rom_problem_run_backward_unsteady(this)
    class(rom_problem_t), target, intent(inout) :: this
    type(matrix_t), target :: truncated_states
    type(matrix_t), pointer :: adjoint_states
    real(kind=rp) :: timer_start
    if (.not. this%objectives_ready) call neko_error( &
         'ROM adjoint requested before compute_objectives')
    if (.not. this%trajectory%is_current(this%rom%get_revision(), &
         this%basis%active_value_revision, this%basis%active_storage_revision)) &
         error stop 'ROM trajectory has stale model/basis revision'
    if (this%forward_constrained_enriched) then
       call rom_problem_run_enriched_backward(this)
       return
    end if
    call this%adjoint%free(); call this%lambda_sum%free(); call this%correlation%free()
    call this%adjoint%init(this%trajectory%states%get_nrows(), this%n_steps + 1)
    call this%lambda_sum%init(this%trajectory%states%get_nrows())
    call this%correlation%init(this%trajectory%states%get_nrows(), this%trajectory%states%get_nrows())
    call rom_problem_make_adjoint_state_view(this,this%trajectory%states, &
         truncated_states,adjoint_states)
    timer_start = real(MPI_WTIME(),rp)
    call rom_problem_exact_adjoint(this, adjoint_states, this%adjoint)
    this%exact_adjoint_seconds = this%exact_adjoint_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    timer_start = real(MPI_WTIME(),rp)
    this%lambda_sum%x = 0.0_rp
    this%correlation%x = 0.0_rp
    call rom_sensitivity_accumulate_correlations(adjoint_states, this%n_steps, &
         exact_lambda_history=this%lambda_history, exact_lambda_sum=this%lambda_sum, &
         exact_correlation=this%correlation)
    this%temporal_correlation_seconds = this%temporal_correlation_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    this%backward_ready = .true.
    if (this%write_trajectory_fields .and. this%output%is_initialized()) &
         call rom_problem_write_adjoint_trajectory(this)
  end subroutine rom_problem_run_backward_unsteady

  !> Apply the exact discrete adjoint with the optional closure contracts
  !! selected by the active closure list.
  subroutine rom_problem_exact_adjoint(this, states, adjoint)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    type(matrix_t), intent(inout) :: adjoint
    logical :: has_urans
    has_urans = associated(this%time_varying_closure)
    if (has_urans) then
       if (associated(this%auxiliary_closure)) then
          call rom_adjoint_bdf1(this%rom,states,this%dt, &
               this%running_gradient,this%terminal_gradient,adjoint, &
               this%lambda_history,closure=this%time_varying_closure, &
               auxiliary=this%auxiliary_closure)
       else
          call rom_adjoint_bdf1(this%rom,states,this%dt, &
               this%running_gradient,this%terminal_gradient,adjoint, &
               this%lambda_history,closure=this%time_varying_closure)
       end if
    else if (associated(this%auxiliary_closure)) then
       call rom_adjoint_bdf1(this%rom,states,this%dt, &
            this%running_gradient,this%terminal_gradient,adjoint, &
            this%lambda_history,auxiliary=this%auxiliary_closure, &
            step_factor=this%time_scheme%factor_cache)
    else
       call rom_adjoint_bdf1(this%rom,states,this%dt, &
            this%running_gradient,this%terminal_gradient,adjoint, &
            this%lambda_history,step_factor=this%time_scheme%factor_cache)
    end if
  end subroutine rom_problem_exact_adjoint

  !> Select the full forward coefficient trajectory or a zero-padded leading
  !! coordinate truncation for adjoint residual linearisation. The forward
  !! trajectory retained for objective values and output is never modified.
  subroutine rom_problem_make_adjoint_state_view(this, full_states, &
       truncated_states, states)
    class(rom_problem_t), target, intent(inout) :: this
    type(matrix_t), intent(in) :: full_states
    type(matrix_t), target, intent(inout) :: truncated_states
    type(matrix_t), pointer, intent(out) :: states
    integer :: retained

    states => this%trajectory%states
    retained = this%adjoint_forward_state_modes
    if (retained == 0) return
    if (retained > full_states%get_nrows()) call neko_error( &
         'ROM adjoint forward-state truncation rank exceeds active rank')
    if (retained == full_states%get_nrows()) return
    call truncated_states%init(full_states%get_nrows(),full_states%get_ncols())
    truncated_states%x = full_states%x
    truncated_states%x(retained+1:,:) = 0.0_rp
    states => truncated_states
  end subroutine rom_problem_make_adjoint_state_view

  !> Run both enriched and exact reference adjoints on the stored trajectory.
  !! `adjoint` is the independently restricted adjoint-POD solve used when
  !! `sensitivity_source=projected_adjoint`; `exact_adjoint` remains the
  !! exact discrete adjoint of the forward Galerkin ROM for diagnostics and
  !! the selectable `exact_galerkin` sensitivity source.
  subroutine rom_problem_run_enriched_backward(this)
    class(rom_problem_t), target, intent(inout) :: this
    type(matrix_t), target :: truncated_states
    type(matrix_t), pointer :: adjoint_states
    type(matrix_t) :: convection_jacobian(size(this%trajectory%states%x,1))
    type(matrix_t) :: projected_lambda_history
    type(matrix_t) :: projected_linear, projected_cross_mass
    type(rom_closure_capabilities_t) :: closure_capabilities
    integer :: e, r, k
    logical :: need_exact_adjoint, need_projected_adjoint
    logical :: need_projected_correlations
    logical :: can_reuse_tensor
    real(kind=rp) :: timer_start

    e = this%basis%get_enriched_adjoint_rank()
    r = this%trajectory%states%get_nrows()
    call rom_problem_make_adjoint_state_view(this,this%trajectory%states, &
         truncated_states,adjoint_states)
    call rom_problem_closure_capabilities(this,closure_capabilities)
    if (.not. closure_capabilities%exact_discrete_adjoint .and. &
         (this%sensitivity_source == 'exact_galerkin' .or. &
          this%sensitivity_source == 'exact_algebraic')) &
       call neko_error('active ROM closure does not provide an exact discrete adjoint')
    if (.not. closure_capabilities%projected_adjoint .and. &
         (this%sensitivity_source == 'projected_adjoint' .or. this%diagnostic_audit)) &
       call neko_error('active ROM closure does not support projected-adjoint diagnostics')
    call this%adjoint%free(); call this%exact_adjoint%free()
    call this%enriched_lambda_sum%free(); call this%enriched_correlation%free()
    call this%lambda_sum%free(); call this%correlation%free()
    need_exact_adjoint = closure_capabilities%exact_discrete_adjoint .and. &
         (associated(this%time_varying_closure) .or. this%diagnostic_audit .or. &
         this%sensitivity_source == 'exact_algebraic' .or. &
         this%sensitivity_source == 'exact_galerkin')
    ! The enriched projected path has no closure term in its discrete
    ! Jacobian. Avoid producing projected-adjoint outputs for closure-enabled
    ! runs unless explicitly selected, in which case fail closed above.
    need_projected_adjoint = closure_capabilities%projected_adjoint .and. &
         (this%diagnostic_audit .or. &
         this%sensitivity_source == 'projected_adjoint' .or. &
         this%write_trajectory_fields .or. this%enable_output)
    need_projected_correlations = closure_capabilities%projected_adjoint .and. &
         (this%diagnostic_audit .or. &
         this%sensitivity_source == 'projected_adjoint')
    this%exact_adjoint_seconds = 0.0_rp
    this%projected_tensor_assembly_seconds = 0.0_rp
    call this%operators%reset_projected_tensor_cache_hit()
    this%projected_adjoint_integration_seconds = 0.0_rp
    this%temporal_correlation_seconds = 0.0_rp
    if (need_exact_adjoint) then
       call this%exact_adjoint%init(r, this%n_steps + 1)
       timer_start = real(MPI_WTIME(),rp)
       call rom_problem_exact_adjoint(this, adjoint_states, this%exact_adjoint)
       this%exact_adjoint_seconds = real(MPI_WTIME(),rp) - timer_start
       call this%lambda_sum%free(); call this%correlation%free()
       call this%lambda_sum%init(r)
       call this%correlation%init(r, r)
    end if

    if (need_projected_adjoint) then
       call this%adjoint%init(e, this%n_steps + 1)
       if (this%closures%has_projected_residual_adjoint()) then
          call projected_linear%init(e,e)
          projected_linear%x = this%operators%enriched_fixed_linear%x
          if (this%has_scalar) then
             call rom_assemble_cross_mass(this%weights, &
                  this%basis%test_velocity_modes,this%basis%velocity_modes, &
                  projected_cross_mass, &
                  scalar_trial_modes=this%basis%test_scalar_modes, &
                  scalar_test_modes=this%basis%scalar_modes, &
                  scalar_weight=this%basis%scalar_metric_weight)
          else
             call rom_assemble_cross_mass(this%weights, &
                  this%basis%test_velocity_modes,this%basis%velocity_modes, &
                  projected_cross_mass)
          end if
          if (projected_cross_mass%get_nrows() /= r .or. &
               projected_cross_mass%get_ncols() /= e) call neko_error( &
               'projected closure cross mass must have trial-by-test orientation')
          call this%closures%add_projected_residual_adjoint( &
               this%operators%trial_mass,projected_cross_mass,projected_linear)
          call projected_cross_mass%free()
       end if
       if (need_projected_correlations) then
          call this%enriched_lambda_sum%init(e)
          call this%enriched_correlation%init(e, r)
       end if

       ! Assemble each dynamic Jacobian slice C_k directly. The helper forms
       ! every (forward mode k, adjoint perturbation j) field once and reduces
       ! the complete packed tensor. Lift-linearized terms remain in the
       ! fixed E-space linear operator.
       do k = 1, r
          call convection_jacobian(k)%init(e,e)
       end do
       can_reuse_tensor = this%operators%can_reuse_projected_tensor( &
            r, e, this%basis%active_value_revision, &
            this%basis%active_storage_revision, this%basis_transform_adaptive, &
            this%dealias, NEKO_BCKND_DEVICE)
       if (can_reuse_tensor) then
          call this%operators%copy_projected_tensor(convection_jacobian)
          call this%operators%record_projected_tensor_cache_hit(.true.)
       else
          call this%operators%invalidate_projected_tensor()
          timer_start = real(MPI_WTIME(),rp)
          if (this%dealias) then
             if (this%has_scalar) then
                call rom_assemble_linearized_convection_tensor( &
                     this%convection_gl%weights, this%convection_gl%velocity_modes, &
                     this%convection_gl%velocity_gradients, this%convection_gl%scalar_modes, &
                     this%convection_gl%scalar_gradients, this%convection_gl%test_velocity_modes, &
                     this%convection_gl%test_velocity_gradients, this%convection_gl%test_scalar_modes, &
                     this%convection_gl%test_scalar_gradients, this%basis%scalar_metric_weight, &
                     convection_jacobian)
             else
                call rom_assemble_linearized_convection_tensor( &
                     this%convection_gl%weights, this%convection_gl%velocity_modes, &
                     this%convection_gl%velocity_gradients, &
                     adjoint_velocity_modes=this%convection_gl%test_velocity_modes, &
                     adjoint_velocity_gradients=this%convection_gl%test_velocity_gradients, &
                     scalar_weight=this%basis%scalar_metric_weight, tensor=convection_jacobian)
             end if
          else
             if (this%has_scalar) then
                call rom_assemble_linearized_convection_tensor( &
                     this%weights, this%basis%velocity_modes, this%basis%velocity_gradients, &
                     this%basis%scalar_modes, this%basis%scalar_gradients, this%basis%test_velocity_modes, &
                     this%basis%test_velocity_gradients, this%basis%test_scalar_modes, &
                     this%basis%test_scalar_gradients, this%basis%scalar_metric_weight, &
                     convection_jacobian)
             else
                call rom_assemble_linearized_convection_tensor( &
                     this%weights, this%basis%velocity_modes, this%basis%velocity_gradients, &
                     adjoint_velocity_modes=this%basis%test_velocity_modes, &
                     adjoint_velocity_gradients=this%basis%test_velocity_gradients, &
                     scalar_weight=this%basis%scalar_metric_weight, tensor=convection_jacobian)
             end if
          end if
          this%projected_tensor_assembly_seconds = real(MPI_WTIME(),rp) - timer_start
          if (.not. this%basis_transform_adaptive .and. &
               (NEKO_BCKND_DEVICE .eq. 0 .or. this%dealias)) then
             call this%operators%store_projected_tensor(convection_jacobian, r, e, &
                  this%basis%active_value_revision, this%basis%active_storage_revision)
          end if
       end if

       ! Integrate without retaining Nt dense Jacobians. Keep residual
       ! multipliers only when projected sensitivity or audit needs them.
       timer_start = real(MPI_WTIME(),rp)
       if (need_projected_correlations) then
          if (allocated(projected_linear%x)) then
             call rom_adjoint_bdf1_tensor(this%enriched_adjoint_model,  &
                  adjoint_states, this%dt, this%enriched_running_gradient, &
                  this%enriched_terminal_gradient, projected_linear, &
                  convection_jacobian, this%adjoint, projected_lambda_history, &
                  this%enriched_time_scheme%factor_cache)
          else
             call rom_adjoint_bdf1_tensor(this%enriched_adjoint_model,  &
                  adjoint_states, this%dt, this%enriched_running_gradient, &
                  this%enriched_terminal_gradient, this%operators%enriched_fixed_linear, &
                  convection_jacobian, this%adjoint, projected_lambda_history, &
                  this%enriched_time_scheme%factor_cache)
          end if
       else
          if (allocated(projected_linear%x)) then
             call rom_adjoint_bdf1_tensor(this%enriched_adjoint_model,  &
                  adjoint_states, this%dt, this%enriched_running_gradient, &
                  this%enriched_terminal_gradient, projected_linear, &
                  convection_jacobian, this%adjoint, step_factor=this%enriched_time_scheme%factor_cache)
          else
             call rom_adjoint_bdf1_tensor(this%enriched_adjoint_model,  &
                  adjoint_states, this%dt, this%enriched_running_gradient, &
                  this%enriched_terminal_gradient, this%operators%enriched_fixed_linear, &
                  convection_jacobian, this%adjoint, step_factor=this%enriched_time_scheme%factor_cache)
          end if
       end if
       call projected_linear%free()
       this%projected_adjoint_integration_seconds = real(MPI_WTIME(),rp) - timer_start
    end if

    if (need_projected_correlations .or. need_exact_adjoint) then
       timer_start = real(MPI_WTIME(),rp)
       if (need_projected_correlations) then
          this%enriched_lambda_sum%x = 0.0_rp
          this%enriched_correlation%x = 0.0_rp
       end if
       if (need_exact_adjoint) then
          this%lambda_sum%x = 0.0_rp
          this%correlation%x = 0.0_rp
       end if
       if (need_projected_correlations .and. need_exact_adjoint) then
          call rom_sensitivity_accumulate_correlations(adjoint_states, this%n_steps, &
               exact_lambda_history=this%lambda_history, exact_lambda_sum=this%lambda_sum, &
               exact_correlation=this%correlation, &
               projected_lambda_history=projected_lambda_history, &
               projected_lambda_sum=this%enriched_lambda_sum, &
               projected_correlation=this%enriched_correlation)
       else if (need_projected_correlations) then
          call rom_sensitivity_accumulate_correlations(adjoint_states, this%n_steps, &
               projected_lambda_history=projected_lambda_history, &
               projected_lambda_sum=this%enriched_lambda_sum, &
               projected_correlation=this%enriched_correlation)
       else
          call rom_sensitivity_accumulate_correlations(adjoint_states, this%n_steps, &
               exact_lambda_history=this%lambda_history, exact_lambda_sum=this%lambda_sum, &
               exact_correlation=this%correlation)
       end if
       this%temporal_correlation_seconds = real(MPI_WTIME(),rp) - timer_start
    end if
    this%backward_ready = .true.
    if (this%write_trajectory_fields .and. this%output%is_initialized()) &
         call rom_problem_write_adjoint_trajectory(this)
    if (need_projected_adjoint) then
       do k = 1, size(convection_jacobian)
          call convection_jacobian(k)%free()
       end do
    end if
    call projected_lambda_history%free()
  end subroutine rom_problem_run_enriched_backward

  !> Assemble raw physical density and add the adaptive basis derivative.
  !! Brinkman mapping and the optimiser's average SEM weighting are separate
  !! stages owned by rom_sensitivity_project_density.
  subroutine rom_problem_compute_density(this, density, source)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: density
    character(len=*), intent(in), optional :: source
    character(len=32) :: source_name
    logical :: add_mode_pullback

    source_name = this%sensitivity_source
    if (present(source)) source_name = trim(source)
    call rom_sensitivity_compute_density(this%basis, this%lift, this%objectives, &
         this%objective_values%cost_total, this%cost_sum_a, &
         this%cost_sum_aa, this%lambda_sum, this%correlation, &
         this%enriched_lambda_sum, this%enriched_correlation, this%dt, &
         this%forward_constrained_enriched, this%experimental_algebraic, &
         this%basis_transform_adaptive, this%basis_transform_tau, source_name, &
         add_mode_pullback, density)
    if (add_mode_pullback) then
       call rom_problem_add_adaptive_mode_density(this, density)
    end if
  end subroutine rom_problem_compute_density

  !> Add the exact frozen-basis mode-motion contribution to the mapped design
  !! density for the design-dependent Galerkin path.
  !!
  !! The reduced adjoint supplies the cotangents of the BDF1 residual.  This
  !! routine reverse-assembles those cotangents first with respect to the
  !! physical velocity modes and their SEM gradients, then applies the selected
  !! transformation's exact discrete transpose after the native weighted
  !! derivative transpose.
  !!
  !! The transformed POD factors are frozen.  No SVD or reorthogonalisation is
  !! differentiated here. In mixed basis selections this uses the exact
  !! forward-ROM adjoint, independently of the projected-adjoint search path.
  subroutine rom_problem_add_adaptive_mode_density(this, density)
    class(rom_problem_t), target, intent(inout) :: this
    type(vector_t), intent(inout) :: density
    type(matrix_t), target :: truncated_states
    type(matrix_t), pointer :: adjoint_states
    type(field_t), pointer :: chi_field
    type(fluid_pnpn_t), pointer :: fluid
    type(rom_adaptive_sensitivity_options_t) :: options
    type(rom_adaptive_sensitivity_timing_t) :: timing
    integer :: r

    if (.not. this%basis_transform_adaptive) return
    if (.not. this%basis%has_reference()) call neko_error( &
         'adaptive mode pullback has no immutable reference modes')
    if (.not. associated(this%simulation)) call neko_error( &
         'adaptive mode pullback has no bound simulation')

    select type (fluid_in => this%simulation%fluid)
    type is (fluid_pnpn_t)
       fluid => fluid_in
    class default
       call neko_error('adaptive mode pullback requires a Pn/Pn fluid')
    end select
    r = this%operators%mass%get_nrows()
    if (size(this%basis%velocity_modes, 2) /= r .or. &
         this%basis%reference_trial_rank() /= r .or. &
         (size(this%basis%test_velocity_modes,2) /= r .and. &
         .not. this%forward_constrained_enriched)) &
         call neko_error('adaptive mode pullback rank mismatch')

    chi_field => neko_registry%get_field('brinkman_amplitude')
    call rom_problem_make_adjoint_state_view(this,this%trajectory%states, &
         truncated_states,adjoint_states)
    options%n_steps = this%n_steps
    options%time_start = this%time_start
    options%dt = this%dt
    options%viscosity = this%viscosity
    options%nu = this%viscosity / this%density
    options%tau = this%basis_transform_tau
    options%admissibility_tolerance = this%admissibility_tolerance
    options%experimental_algebraic = this%experimental_algebraic
    options%forward_constrained_enriched = this%forward_constrained_enriched
    options%has_scalar = this%has_scalar
    call rom_sensitivity_add_adaptive_mode_density( &
         this%adaptive_mode_cotangents,this%basis,this%lift,this%objectives, &
         this%rom,adjoint_states,this%lambda_history,this%adjoint, &
         this%exact_adjoint,this%initial_state,fluid,this%weights,chi_field, &
         options,density,timing)
    this%velocity_mode_cotangent_seconds = this%velocity_mode_cotangent_seconds + &
         timing%velocity_mode_cotangent
    this%scalar_mode_cotangent_seconds = this%scalar_mode_cotangent_seconds + &
         timing%scalar_mode_cotangent
    this%derivative_transpose_seconds = this%derivative_transpose_seconds + &
         timing%derivative_transpose
    this%basis_transform_pullback_seconds = this%basis_transform_pullback_seconds + &
         timing%basis_transform_pullback
    this%potential_transpose_seconds = this%potential_transpose_seconds + &
         timing%potential_transpose
    nullify(chi_field)
    nullify(fluid)
  end subroutine rom_problem_add_adaptive_mode_density

  !> Rebuild basis and fixed operators after a full-order refresh.
  subroutine rom_problem_refresh(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), target, intent(inout) :: simulation
    this%simulation => simulation
    call rom_problem_load_local_basis(this, simulation)
    call rom_problem_assemble_fixed(this, simulation)
    call rom_problem_setup_masks(this, simulation)
    call rom_problem_assemble_objective_operators(this)
    if (associated(this%time_varying_closure)) then
       if (.not. this%closures%time_varying_ready()) call neko_error( &
            'URANS closure was received but has no assembled ROM consumer; refusing a legacy ROM solve')
    end if
  end subroutine rom_problem_refresh

  !> Receive and construct the selected forward/adjoint basis spaces.
  subroutine rom_problem_load_local_basis(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    if (this%formulation /= 'forward_galerkin') then
       call rom_problem_load_local_forward_constrained_basis(this, simulation)
       call this%closures%receive_reference(simulation%state_recover, &
            simulation%current_design_iteration,this%has_scalar)
       return
    end if
    call this%operators%invalidate_basis_dependent_caches(.false.)
    call this%objectives%invalidate_cache()
    call rom_receive_standard_basis(simulation%state_recover,simulation, &
         this%basis,this%has_scalar)
    call this%closures%receive_reference(simulation%state_recover, &
         simulation%current_design_iteration,this%has_scalar)
    ! The received matrix is host staging.  Retained mode vectors are uploaded
    ! once by assemble_fixed at the basis-refresh boundary.
  end subroutine rom_problem_load_local_basis

  !> Receive forward and adjoint POD spaces and construct
  !! the forward POD space V_f and the independently streamed adjoint POD
  !! space V_a.  The selected formulation then chooses between V_f, V_a and
  !! V_E = orth_M([V_f,V_a]) without allowing adjoint modes into a restricted
  !! forward trajectory.
  !!
  !! The forward and adjoint POD blocks are mass-orthonormalised
  !! independently.  `separate_pod` retains those two spaces.  The enriched
  !! formulations additionally build V_E from their concatenation.  The
  !! original V_a overlap is retained in the span; it is not replaced by an
  !! orthogonal-complement-only construction.
  subroutine rom_problem_load_local_forward_constrained_basis(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    call this%operators%invalidate_basis_dependent_caches(.true.)
    call this%objectives%invalidate_cache()
    call rom_receive_constrained_bases(simulation%state_recover, simulation, this%basis, &
         this%basis%basis_forward, this%basis%basis_adjoint, &
         this%formulation == 'enriched_galerkin', &
         this%formulation == 'forward_enriched_adjoint', &
         this%scale_forward_adjoint_modes, &
         this%admissibility_tolerance, this%has_scalar)
  end subroutine rom_problem_load_local_forward_constrained_basis

  !> Assemble mass, lift, convection and diffusion operators independent of design.
  subroutine rom_problem_assemble_fixed(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: n, r
    real(kind=rp) :: nu
    logical :: shared_trial_test_modes, urans_full_stress

    if (this%basis_transform_adaptive) then
       call this%basis%free_adaptive_reference()
       this%potential_construction_seconds = 0.0_rp
       this%potential_poisson_solves = 0.0_rp
    end if
    call rom_problem_free_arrays(this, preserve_family_indices=.true.)
    n = simulation%fluid%u%dof%size()
    r = this%basis%n_modes
    if (r < 1) call neko_error('ROM basis contains no retained trial/test modes')
    call this%weights%init(n)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_copy(this%weights%x_d, simulation%fluid%c_Xh%B_d, n)
    else
       this%weights%x = reshape(simulation%fluid%c_Xh%B, [n])
    end if
    if (this%has_scalar) call this%lift%refresh_scalar_staging()
    call this%lift%refresh_velocity_staging()
    call this%basis%materialize_active_modes(n,this%has_scalar, &
         this%forward_constrained_enriched,shared_trial_test_modes)

    ! Diagnose the active cross mass before any gradients or reduced operators
    ! are formed.  The diagnostic preserves the original family coordinates.
    if (allocated(this%basis%forward_family_indices) .and. &
         allocated(this%basis%adjoint_family_indices)) &
         call rom_problem_assemble_family_cross_mass(this)
    r = size(this%basis%velocity_modes, 2)
    if (this%has_scalar) then
       call this%basis%prepare_gradients(simulation%fluid%u%dof, simulation%fluid%c_Xh, &
            scalar_dof=simulation%scalars%scalar_fields(1)%scalar%s%dof, &
            scalar_coefs=simulation%scalars%scalar_fields(1)%scalar%c_Xh, &
            share_trial_test=shared_trial_test_modes)
    else
       call this%basis%prepare_gradients(simulation%fluid%u%dof, simulation%fluid%c_Xh, &
            share_trial_test=shared_trial_test_modes)
    end if

    if (this%dealias) then
       if (this%has_scalar) then
          call this%convection_gl%init(simulation%fluid%c_Xh,this%dealias_gl_order, &
               this%basis%velocity_modes,this%basis%test_velocity_modes, &
               this%lift%velocity_vectors,scalar_modes=this%basis%scalar_modes, &
               test_scalar_modes=this%basis%test_scalar_modes, &
               scalar_lift=this%lift%scalar_vector, &
               shared_trial_test_modes=shared_trial_test_modes)
       else
          call this%convection_gl%init(simulation%fluid%c_Xh,this%dealias_gl_order, &
               this%basis%velocity_modes,this%basis%test_velocity_modes, &
               this%lift%velocity_vectors, &
               shared_trial_test_modes=shared_trial_test_modes)
       end if
    end if
    call this%operators%prepare_fixed_metrics(this%basis,this%weights, &
         this%forward_constrained_enriched, &
         this%admissibility_tolerance)
    call this%operators%uniform_coefficient(simulation%fluid%mu,this%weights, &
         'viscosity',this%viscosity)
    call this%operators%uniform_coefficient(simulation%fluid%rho,this%weights, &
         'density',this%density)
    nu = this%viscosity/this%density
    urans_full_stress = this%closures%molecular_full_stress()
    if (this%has_scalar) then
       call this%operators%prepare_scalar_diffusivity( &
            simulation%scalars%scalar_fields(1)%scalar%rho, &
            simulation%scalars%scalar_fields(1)%scalar%cp, &
            simulation%scalars%scalar_fields(1)%scalar%lambda_tot,this%scalar_diffusivity)
       call this%operators%prepare_fixed_scalar_transport_cache(this%basis, &
            this%weights,this%lift,this%scalar_diffusivity, &
            this%basis_transform_adaptive,this%forward_constrained_enriched)
    end if

    ! The operator owner constructs metrics and the shared fixed spatial blocks.
    if (this%has_scalar) then
       call this%operators%assemble_fixed_spatial_blocks(this%basis,this%weights, &
            this%lift%velocity_vectors,this%lift%gradient_vectors,nu, &
            this%dealias, &
            urans_full_stress,this%forward_constrained_enriched, &
            this%admissibility_tolerance,.true.,this%convection_gl, &
            scalar_diffusivity=this%scalar_diffusivity, &
            lift_scalar=this%lift%scalar_vector, &
            lift_scalar_gradients=this%lift%scalar_gradient_vectors)
    else
       call this%operators%assemble_fixed_spatial_blocks(this%basis,this%weights, &
            this%lift%velocity_vectors,this%lift%gradient_vectors,nu, &
            this%dealias, &
            urans_full_stress,this%forward_constrained_enriched, &
            this%admissibility_tolerance,.false.,this%convection_gl)
    end if
    call this%closures%fit_spatial_reference(simulation,this%basis,this%weights, &
         this%lift,this%scalar_diffusivity,this%convection_gl,this%has_scalar, &
         this%dealias,nu,this%operators%trial_mass,this%operators%fixed_linear, &
         this%operators%fixed_implicit,this%operators%quadratic, &
         max(0,this%output%get_outer_iteration()),pe_rank==0)
    ! Project Neko's canonical initial condition after subtracting the same
    ! spatial lift used to homogenise the streamed POD snapshots.  The fields
    ! are read from the reset Neko case itself rather than from a cached lift
    ! reference, so user-defined and scalar initial conditions are identical
    ! to those used by the forward solver.
    call this%rom%init(this%operators%mass, this%operators%fixed_constant, this%operators%fixed_linear, &
         this%operators%quadratic, this%operators%fixed_implicit)
    call rom_project_simulation_initial_state(this%basis,this%weights, &
         this%operators%trial_mass,this%lift,simulation,this%has_scalar, &
         this%initial_state)
    call this%closures%project_reference_basis(this%weights,this%basis,this%lift)
    this%rom_ready = .true.
    if (this%basis_transform_adaptive) then
       call rom_problem_save_reference_basis(this)
       if (this%experimental_algebraic) then
          if (this%sensitivity_source == 'exact_algebraic') then
             call neko_log%warning('EXPERIMENTAL ALGEBRAIC ADAPTIVE ROM selected: '&
                  //'candidate modes are not pressure projected; exact_algebraic '&
                  //'sensitivity is UNVERIFIED and must not be treated as accepted')
          else
             call neko_log%warning('EXPERIMENTAL ALGEBRAIC ADAPTIVE ROM selected: '&
                  //'candidate velocity modes are not pressure projected; '&
                  //'sensitivity_source=lagged_basis is an approximate search direction')
          end if
       else if (this%basis%requires_velocity_diagnostics()) then
          call neko_log%message('vector-potential ROM basis saved; candidates use the '// &
               'native gathered curl and homogeneous velocity boundary projector; '// &
               'discrete continuity residuals are measured and not presumed zero')
       else
          call neko_log%warning('design-dependent ROM reference basis saved; '&
               //'candidate admissibility projection and exact mode pullback remain '&
               //'a guarded scientific gate')
       end if
    end if
  end subroutine rom_problem_assemble_fixed

  !> Resolve objective and constraint point-zone masks on the SEM mesh.
  subroutine rom_problem_setup_masks(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: n
    call this%objectives%invalidate_cache()
    n = simulation%fluid%u%dof%size()
    call this%objectives%prepare_masks(this%weights,n)
  end subroutine rom_problem_setup_masks

  !> Ask each active functional instance to assemble its own reduced data.
  subroutine rom_problem_assemble_objective_operators(this)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp) :: timer_start
    timer_start = real(MPI_WTIME(),rp)
    call this%objectives%assemble_reduced(this%basis, &
         this%weights, this%lift, this%viscosity, &
         this%forward_constrained_enriched)
    this%objective_operator_assembly_seconds = &
         this%objective_operator_assembly_seconds + real(MPI_WTIME(),rp) - timer_start
  end subroutine rom_problem_assemble_objective_operators

  !> Assemble C=V^T M A once at the basis-refresh boundary, with one packed
  !! host reduction. Existing vector_glsc3 remains the device-global kernel.
  subroutine rom_problem_assemble_family_cross_mass(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: nf, na, offset_a

    nf = this%basis%dictionary_n_forward
    na = this%basis%dictionary_n_adjoint
    if (nf < 1) return
    ! A forward-only selection shares V on both sides; it has no independent
    ! adjoint family and therefore no V^T M A diagnostic block to export.
    if (this%basis%basis_adjoint == 'forward' .or. na < 1) return
    if (this%basis%basis_adjoint == 'adjoint' .and. &
         this%formulation /= 'forward_enriched_adjoint' .and. &
         this%formulation /= 'enriched_galerkin') then
       offset_a = 0
    else
       offset_a = nf
    end if
    call this%basis%compute_family_cross_mass(this%weights,offset_a, &
         this%operators%family_cross_mass)
  end subroutine rom_problem_assemble_family_cross_mass

  !> Check the prescribed velocity trace of an arbitrary ROM reconstruction.
  !!
  !! A copy of the reconstructed field is passed through Neko's actual
  !! velocity BC list and compared with the unmodified reconstruction.  Since
  !! the homogeneous modes are restricted by `rom_project_basis`, a zero
  !! difference is a direct boundary-trace check rather than a check against a
  !! separately recreated mask.
  !! @param[in] this ROM problem containing the spatial lift and modes.
  !! @param[inout] simulation Neko simulation carrying the native BC list.
  !! @param[in] coefficients Arbitrary reduced coefficients.
  !! @param[out] residual Global maximum boundary correction.
  subroutine rom_problem_verify_dirichlet_reconstruction(this, simulation, &
       coefficients, residual)
    class(rom_problem_t), intent(in) :: this
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), intent(in) :: coefficients(:)
    real(kind=rp), intent(out) :: residual
    type(field_t), pointer :: candidate_u, candidate_v, candidate_w
    type(field_t), pointer :: corrected_u, corrected_v, corrected_w, mode_field
    type(vector_t), pointer :: difference_u, difference_v, difference_w
    integer :: indices(10), i, n
    integer :: difference_indices(3)
    real(kind=rp) :: local_residual

    if (.not. this%lift%enabled) call neko_error( &
         'Cannot verify ROM BCs before constructing the spatial lift')
    if (size(coefficients) /= this%basis%n_modes) call neko_error( &
         'ROM BC verification coefficient count does not match the basis')
    n = this%weights%size()
    call neko_scratch_registry%request_field(candidate_u, indices(1), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(candidate_v, indices(2), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(candidate_w, indices(3), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(corrected_u, indices(4), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(corrected_v, indices(5), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(corrected_w, indices(6), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(mode_field, indices(7), &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_vector(difference_u, difference_indices(1), n, .true.)
    call neko_scratch_registry%request_vector(difference_v, difference_indices(2), n, .true.)
    call neko_scratch_registry%request_vector(difference_w, difference_indices(3), n, .true.)
    call field_copy(candidate_u, this%lift%velocity(1))
    call field_copy(candidate_v, this%lift%velocity(2))
    call field_copy(candidate_w, this%lift%velocity(3))
       do i = 1, size(coefficients)
          call vector_to_field(mode_field, this%basis%velocity_modes(1,i))
          call field_add2s2(candidate_u, mode_field, coefficients(i), n)
          call vector_to_field(mode_field, this%basis%velocity_modes(2,i))
          call field_add2s2(candidate_v, mode_field, coefficients(i), n)
          call vector_to_field(mode_field, this%basis%velocity_modes(3,i))
          call field_add2s2(candidate_w, mode_field, coefficients(i), n)
    end do
    call field_copy(corrected_u, candidate_u)
    call field_copy(corrected_v, candidate_v)
    call field_copy(corrected_w, candidate_w)
    call simulation%fluid%bcs_vel%apply(corrected_u, corrected_v, corrected_w, &
         time = simulation%neko_case%time, strong = .true.)
    call field_sub3(corrected_u, corrected_u, candidate_u, n)
    call field_sub3(corrected_v, corrected_v, candidate_v, n)
    call field_sub3(corrected_w, corrected_w, candidate_w, n)
    call field_to_vector(difference_u, corrected_u)
    call field_to_vector(difference_v, corrected_v)
    call field_to_vector(difference_w, corrected_w)
    call vector_absval(difference_u)
    call vector_absval(difference_v)
    call vector_absval(difference_w)
    local_residual = max(vector_glmax(difference_u), max(vector_glmax(difference_v), &
         vector_glmax(difference_w)))
    ! vector_glmax already performs the global Neko reduction.
    residual = local_residual
    call neko_scratch_registry%relinquish_field(indices)
    call neko_scratch_registry%relinquish_vector(difference_indices)
    nullify(candidate_u); nullify(candidate_v); nullify(candidate_w)
    nullify(corrected_u); nullify(corrected_v); nullify(corrected_w); nullify(mode_field)
    nullify(difference_u); nullify(difference_v); nullify(difference_w)
  end subroutine rom_problem_verify_dirichlet_reconstruction

  !> Map one design and assemble its reduced Brinkman operators.
  subroutine rom_problem_assemble_candidate(this, design)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(vector_t), pointer :: mapped
    integer :: mapped_index
    integer :: n
    real(kind=rp) :: timer_start, forward_seconds, test_seconds

    n = design%size()
    if (n /= this%weights%size()) call neko_error('ROM/design local size mismatch')
    call neko_scratch_registry%request_vector(mapped, mapped_index, n, .true.)
    call design%get_mapped_values(mapped)
    if (this%basis_transform_adaptive .and. .not. this%adaptive_modes_frozen) then
       call rom_problem_update_adaptive_modes(this, mapped)
       call rom_problem_reassemble_adaptive_operators(this)
       call rom_problem_assemble_objective_operators(this)
    end if
    call this%operators%assemble_candidate_brinkman(this%weights,mapped, &
         this%basis%velocity_modes,this%basis%test_velocity_modes, &
         this%lift%velocity_vectors, &
         this%forward_constrained_enriched,this%basis%active_storage_revision, &
         forward_seconds,test_seconds)
    this%forward_local_operator_assembly_seconds = &
         this%forward_local_operator_assembly_seconds + forward_seconds
    if (this%forward_constrained_enriched) &
         this%adjoint_local_operator_assembly_seconds = &
         this%adjoint_local_operator_assembly_seconds + test_seconds
    timer_start = real(MPI_WTIME(),rp)
    call this%objectives%assemble_design_dependent(this%weights,mapped, &
         this%basis,this%lift,this%forward_constrained_enriched)
    this%objective_operator_assembly_seconds = &
         this%objective_operator_assembly_seconds + real(MPI_WTIME(),rp) - timer_start
    call neko_scratch_registry%relinquish_vector(mapped_index)
    nullify(mapped)
  end subroutine rom_problem_assemble_candidate

  !> Reassemble all reduced Galerkin operators after a candidate mode update.
  !! Dense reduced arrays are rebuilt on the host from Neko's backend-aware
  !! contractions; mesh-sized mode and gradient data remain in vector_t
  !! containers. Independent-adjoint configurations refresh their E-space
  !! tangent operators separately from the F-space forward model.
  subroutine rom_problem_reassemble_adaptive_operators(this)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp) :: nu, timer_start, mass_condition
    real(kind=rp) :: forward_assembly_seconds, adjoint_assembly_seconds

    if (.not. associated(this%simulation)) call neko_error( &
         'adaptive ROM operator reassembly has no simulation')
    call this%operators%invalidate_projected_tensor()
    nu = this%viscosity / this%density
    call this%operators%assemble_adaptive_spatial_blocks(this%basis,this%weights, &
         this%lift%velocity_vectors,this%lift%gradient_vectors,nu,this%has_scalar, &
         this%forward_constrained_enriched,this%lift%scalar_staging_revision, &
         scalar_diffusivity=this%scalar_diffusivity, &
         lift_scalar=this%lift%scalar_vector, &
         lift_scalar_gradients=this%lift%scalar_gradient_vectors, &
         forward_seconds=forward_assembly_seconds, &
         adjoint_seconds=adjoint_assembly_seconds,mass_condition=mass_condition)
    this%adaptive_mass_condition = mass_condition
    this%forward_local_operator_assembly_seconds = &
         this%forward_local_operator_assembly_seconds + forward_assembly_seconds
    this%adjoint_local_operator_assembly_seconds = &
         this%adjoint_local_operator_assembly_seconds + adjoint_assembly_seconds

    ! Reproject the canonical Neko initial state using the candidate Gram
    ! matrix. The live simulation is reset by the surrounding lifecycle.
    timer_start = real(MPI_WTIME(),rp)
    call this%rom%init(this%operators%mass,this%operators%fixed_constant, &
         this%operators%fixed_linear,this%operators%quadratic, &
         this%operators%fixed_implicit)
    call rom_project_simulation_initial_state(this%basis,this%weights, &
         this%operators%trial_mass,this%lift,this%simulation,this%has_scalar, &
         this%initial_state)
    this%initial_state_projection_seconds = this%initial_state_projection_seconds + &
         real(MPI_WTIME(),rp)-timer_start
  end subroutine rom_problem_reassemble_adaptive_operators

  !> Update physical trial modes from the immutable transformed reference.
  !!
  !! This is the device-resident algebraic part of the design-dependent map:
  !! W=D(chi)^{-1}D(chi_ref)V0.  It intentionally does not re-SVD or change
  !! the retained rank.  The current implementation exposes the unprojected
  !! map as an engineering diagnostic; the pressure/admissibility projector
  !! and its transpose are a separate fail-closed scientific gate.
  subroutine rom_problem_update_adaptive_modes(this, mapped)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(in) :: mapped
    real(kind=rp) :: apply_seconds, gradient_seconds

    if (.not. associated(this%simulation)) call neko_error( &
         'design-dependent ROM has no bound simulation mesh')
    if (this%has_scalar) then
       call this%basis%update_from_design(this%simulation%fluid,mapped, &
            this%weights,this%simulation%fluid%u,this%simulation%fluid%v, &
            this%simulation%fluid%w,this%simulation%fluid%u%dof, &
            this%simulation%fluid%c_Xh, &
            this%basis_transform_tau,this%admissibility_tolerance, &
            this%forward_constrained_enriched, &
            this%experimental_algebraic .or. &
            this%basis%requires_velocity_diagnostics(),apply_seconds, &
            gradient_seconds,this%adaptive_strong_divergence, &
            this%adaptive_weak_continuity,this%adaptive_boundary_residual, &
            scalar_dof=this%simulation%scalars%scalar_fields(1)%scalar%s%dof, &
            scalar_coefs=this%simulation%scalars%scalar_fields(1)%scalar%c_Xh)
    else
       call this%basis%update_from_design(this%simulation%fluid,mapped, &
            this%weights,this%simulation%fluid%u,this%simulation%fluid%v, &
            this%simulation%fluid%w,this%simulation%fluid%u%dof, &
            this%simulation%fluid%c_Xh, &
            this%basis_transform_tau,this%admissibility_tolerance, &
            this%forward_constrained_enriched, &
            this%experimental_algebraic .or. &
            this%basis%requires_velocity_diagnostics(),apply_seconds, &
            gradient_seconds,this%adaptive_strong_divergence, &
            this%adaptive_weak_continuity,this%adaptive_boundary_residual)
    end if
    if (this%basis%requires_transform_factor()) then
       this%potential_transform_seconds = this%potential_transform_seconds + &
            apply_seconds
    end if
    this%basis_adaptation_seconds = this%basis_adaptation_seconds + apply_seconds
    this%spatial_mode_derivatives_seconds = &
         this%spatial_mode_derivatives_seconds + gradient_seconds
  end subroutine rom_problem_update_adaptive_modes

  !> Project a reduced density onto the physical design representation.
  subroutine rom_problem_project_density(this, design, density, output)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(vector_t), intent(in) :: density
    type(vector_t), intent(inout) :: output
    call rom_sensitivity_project_density(design, density, output)
  end subroutine rom_problem_project_density

  !> Initialise ROM field-output streams for a candidate iteration.
  subroutine rom_problem_initialize_outputs(this, design, simulation, iter, &
       fom_reference_runtime)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: iter
    real(kind=rp), intent(in) :: fom_reference_runtime
    type(rom_output_metadata_t) :: metadata

    this%reduced_system_export_count = 0
    this%reduced_system_exported = .false.
    this%reference_trajectory_exported = .false.
    if (.not. this%enable_output) return
    metadata%dealias = this%dealias
    metadata%dealias_gl_order = this%dealias_gl_order
    metadata%basis_forward = this%basis%basis_forward
    metadata%basis_adjoint = this%basis%basis_adjoint
    metadata%formulation = this%formulation
    metadata%sensitivity_source = this%sensitivity_source
    metadata%basis_transform = this%basis_transform
    metadata%differentiate_basis = this%differentiate_basis
    metadata%rank_forward = this%basis%rank_forward
    metadata%rank_adjoint = this%basis%rank_adjoint
    metadata%rank_enriched = this%basis%rank_enriched
    metadata%history_outer_iterations = this%history_outer_iterations
    metadata%time_start = this%time_start
    metadata%time_end = this%time_end
    metadata%dt = this%dt
    metadata%n_steps = this%n_steps
    metadata%substeps = this%substeps
    metadata%trajectory_diagnostics = this%write_trajectory_diagnostics
    metadata%fom_reference_runtime = fom_reference_runtime
    if (this%write_trajectory_diagnostics) then
       if (.not. ieee_is_finite(fom_reference_runtime) .or. &
            fom_reference_runtime <= 0.0_rp) call neko_error( &
            'trajectory diagnostics require a positive accumulated FOM runtime')
       metadata%adjoint_reference_scale = 1.0_rp/fom_reference_runtime
    end if
    metadata%adjoint_output_space = 'trial'
    if (this%forward_constrained_enriched .and. &
         .not. associated(this%time_varying_closure)) &
         metadata%adjoint_output_space = 'test'
    call this%output%initialize(design, simulation, iter, this%has_scalar, &
         this%write_trajectory_fields, metadata)
    if (this%export_reduced_system) this%reduced_system_export_directory = &
         trim(this%output%get_outer_directory())//'/reduced_system'
  end subroutine rom_problem_initialize_outputs

  !> Write the reduced forward field at the initial MMA output sample.
  !!
  !! The full-order MMA optimizer writes the current forward solution with
  !! iteration zero immediately after its initial forward solve and before
  !! the adjoint solve.  Keep the ROM output stream aligned with that lifecycle
  !! without sampling the design or sensitivity streams before the adjoint
  !! sensitivity has been computed.
  !! @param[inout] this ROM problem with initialized output streams.
  !! @param[inout] simulation Neko simulation providing the field layout.
  !! @param[in] inner Output sample index; the initial call uses zero.
  !! @param[in] state Final reduced forward state to reconstruct.
  subroutine rom_problem_write_forward_output(this, simulation, inner, state)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: inner
    real(kind=rp), intent(in) :: state(:)

    if (.not. this%output%is_initialized()) return
    ! This entry point is retained for callers that only have the initial
    ! forward state.  The complete candidate lifecycle is written by
    ! rom_problem_write_outputs below.
    call rom_problem_reconstruct_velocity(this, state, this%output%velocity, .true.)
    if (this%has_scalar) call rom_problem_reconstruct_scalar(this, state, &
         this%output%scalar, .true.)
    if (this%output%get_inner_iteration() /= inner) then
       ! A design is required only for the complete output path.  The
       ! initial-forward compatibility path therefore uses the already
       ! initialised stream when available.
       if (this%output%get_inner_iteration() < 0) return
    end if
    call this%output%sample_forward(inner)
  end subroutine rom_problem_write_forward_output

  !> Write reconstructed ROM velocity, design and sensitivity fields.
  subroutine rom_problem_write_outputs(this, design, simulation, inner, state)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: inner
    real(kind=rp), intent(in) :: state(:)
    if (.not. this%output%is_initialized()) return
    call this%output%prepare_inner(inner)
    call rom_problem_reconstruct_velocity(this,state,this%output%velocity,.true.)
    if (this%has_scalar) call rom_problem_reconstruct_scalar(this,state, &
         this%output%scalar,.true.)
    call this%output%sample_forward(inner)
    call this%output%sample_design(inner)
    call this%output%sample_sensitivity(inner)
    call rom_problem_write_coefficients(this, inner)
  end subroutine rom_problem_write_outputs

  !> Write reduced forward and adjoint coefficient histories for one inner step.
  !! The field trajectory is the physical inspection output; these compact CSV
  !! files expose the exact common-basis coordinates used to produce it,
  !! including the scalar contribution when a four-field basis is active.
  subroutine rom_problem_write_coefficients(this, inner)
    class(rom_problem_t), intent(inout) :: this
    integer, intent(in) :: inner

    if (pe_rank /= 0 .or. len_trim(this%output%get_inner_directory()) == 0) return
    call this%output%write_forward_coefficients(inner, this%n_steps, &
         this%time_start, this%dt, this%trajectory%states%x)
    if (.not. this%backward_ready) then
       return
    end if
    if (associated(this%time_varying_closure) .and. allocated(this%exact_adjoint%x)) then
       call rom_problem_physical_adjoint_trajectory(this, this%exact_adjoint%x, &
            .false.)
    else
       call rom_problem_physical_adjoint_trajectory(this, this%adjoint%x, &
            this%forward_constrained_enriched)
    end if
    call this%output%write_adjoint_coefficients(inner, this%n_steps, &
         this%time_start, this%dt, this%adjoint_output_workspace%coefficients%x)
  end subroutine rom_problem_write_coefficients

  !> Convert a trajectory of discrete coefficient covectors p to physical
  !! basis expansion coordinates z=H^{-T}p for output/reconstruction only.
  !! A single DGESV call factors the mass matrix once for all time samples.
  !! Sensitivity recursions continue to use their original covector p.
  subroutine rom_problem_physical_adjoint_trajectory(this, covectors, test_space)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: covectors(:, :)
    logical, intent(in) :: test_space
    integer :: n

    n = size(covectors,1)
    if (n < 1 .or. size(covectors,2) < 1) call neko_error( &
         'physical adjoint conversion received an empty coefficient trajectory')
    if (test_space .and. this%forward_constrained_enriched) then
       if (this%operators%enriched_mass%get_nrows() /= n) call neko_error( &
            'physical adjoint conversion does not match active test mass')
       call this%adjoint_output_workspace%convert(this%operators%enriched_mass,covectors)
    else
       if (this%operators%mass%get_nrows() /= n) call neko_error( &
            'physical adjoint conversion does not match active trial mass')
       call this%adjoint_output_workspace%convert(this%operators%mass,covectors)
    end if
  end subroutine rom_problem_physical_adjoint_trajectory

  !> Write the scalar ROM diagnostics for one candidate design.
  !! @param[in] outer Outer optimization index.
  !! @param[in] inner Inner candidate index, zero for the reference design.
  !! @param[in] objective Weighted ROM objective.
  !! @param[in] constraint ROM constraint value.
  !! @param[in] rom_forward_seconds Forward wall time.
  !! @param[in] rom_adjoint_seconds Adjoint/sensitivity wall time.
  !! @param[in] mma_seconds MMA wall time.
  subroutine rom_problem_write_inner_diagnostics(this, outer, inner, objective, &
       constraints, rom_forward_seconds, rom_adjoint_seconds, mma_seconds)
    class(rom_problem_t), intent(in) :: this
    integer, intent(in) :: outer, inner
    real(kind=rp), intent(in) :: objective, constraints(:)
    real(kind=rp), intent(in) :: rom_forward_seconds, rom_adjoint_seconds
    real(kind=rp), intent(in) :: mma_seconds
    type(rom_output_diagnostics_t) :: diagnostics
    integer :: objective_log_size, closure_diagnostic_size

    objective_log_size = this%objectives%get_log_size()
    allocate(diagnostics%objective_headers(objective_log_size), &
         diagnostics%objective_values(objective_log_size))
    call this%objectives%get_log_headers(diagnostics%objective_headers)
    call this%objectives%get_log_values(diagnostics%objective_values)
    closure_diagnostic_size = this%closures%diagnostic_size()
    allocate(diagnostics%closure_headers(closure_diagnostic_size), &
         diagnostics%closure_values(closure_diagnostic_size))
    call this%closures%diagnostic_headers(diagnostics%closure_headers)
    call this%closures%diagnostic_values(diagnostics%closure_values)
    diagnostics%adaptive_strong_divergence = this%adaptive_strong_divergence
    diagnostics%adaptive_weak_continuity = this%adaptive_weak_continuity
    diagnostics%adaptive_boundary_residual = this%adaptive_boundary_residual
    diagnostics%adaptive_mass_condition = this%adaptive_mass_condition
    diagnostics%sensitivity_source = this%sensitivity_source
    call this%output%write_inner_diagnostics(outer, inner, objective, constraints, &
         rom_forward_seconds, rom_adjoint_seconds, mma_seconds, diagnostics)
  end subroutine rom_problem_write_inner_diagnostics

  !> Reconstruct a three-component physical velocity from ROM coefficients.
  !! @param this ROM problem containing the common basis and lift.
  !! @param coefficients Reduced coefficients to reconstruct.
  !! @param fields Destination field wrappers for the three velocity components.
  !! @param include_lift Whether to add the inhomogeneous forward lift.
  subroutine rom_problem_reconstruct_velocity(this, coefficients, fields, &
       include_lift, test_space)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:)
    type(field_wrapper_t), intent(inout) :: fields(3)
    logical, intent(in) :: include_lift
    logical, intent(in), optional :: test_space
    type(vector_t), pointer :: reconstruction
    integer :: reconstruction_index
    integer :: n, r, c, i
    logical :: use_test

    use_test = .false.
    if (present(test_space)) use_test = test_space

    r = size(coefficients)
    n = this%weights%size()
    if (use_test) then
       if (r > this%basis%test_rank()) call neko_error( &
            'ROM adjoint coefficient count exceeds the enriched basis')
    else if (r /= this%operators%mass%get_nrows()) then
       call neko_error('ROM trajectory coefficient count does not match the retained basis')
    end if
    call neko_scratch_registry%request_vector(reconstruction, &
         reconstruction_index, n, .true.)
    do c = 1, 3
       call this%basis%reconstruct_velocity(coefficients, c, reconstruction, &
            this%lift%velocity_vectors, include_lift, use_test)
       call vector_to_field(fields(c)%field, reconstruction)
    end do
    call neko_scratch_registry%relinquish_vector(reconstruction_index)
    nullify(reconstruction)
  end subroutine rom_problem_reconstruct_velocity

  !> Reconstruct the scalar component from common ROM coefficients.
  subroutine rom_problem_reconstruct_scalar(this, coefficients, field, include_lift, &
       test_space)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:)
    type(field_wrapper_t), intent(inout) :: field
    logical, intent(in) :: include_lift
    logical, intent(in), optional :: test_space
    type(vector_t), pointer :: reconstruction
    integer :: reconstruction_index, n, r
    logical :: use_test

    use_test = .false.
    if (present(test_space)) use_test = test_space

    if (.not. this%has_scalar) return
    r = size(coefficients); n = this%weights%size()
    if (use_test) then
       if (r > this%basis%test_rank()) call neko_error( &
            'ROM adjoint scalar coefficient count exceeds the enriched basis')
    else if (r /= this%operators%mass%get_nrows()) then
       call neko_error('ROM scalar coefficient count does not match the retained basis')
    end if
    call neko_scratch_registry%request_vector(reconstruction, &
         reconstruction_index, n, .true.)
    call this%basis%reconstruct_scalar(coefficients, reconstruction, &
         this%lift%scalar_vector, include_lift, use_test)
    call vector_to_field(field%field, reconstruction)
    call neko_scratch_registry%relinquish_vector(reconstruction_index)
    nullify(reconstruction)
  end subroutine rom_problem_reconstruct_scalar

  !> Write the reconstructed ROM forward trajectory at physical-time samples.
  subroutine rom_problem_write_forward_trajectory(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: stride, step
    real(kind=rp) :: sample_time, tolerance

    stride = nint(this%trajectory_output_interval / this%dt)
    tolerance = 1.0e-8_rp * max(1.0_rp, this%trajectory_output_interval)
    if (stride < 1 .or. abs(real(stride, rp) * this%dt - &
         this%trajectory_output_interval) > tolerance) call neko_error( &
         'ROM trajectory output interval is not an integer multiple of dt')
    do step = 0, this%n_steps
       if (mod(step, stride) == 0 .or. step == this%n_steps) then
          call rom_problem_reconstruct_velocity(this, &
               this%trajectory%states%x(:,step+1), this%output%velocity, .true.)
          if (this%has_scalar) call rom_problem_reconstruct_scalar(this, &
               this%trajectory%states%x(:,step+1), this%output%scalar, .true.)
          sample_time = this%time_start + real(step, rp) * this%dt
          call this%output%sample_forward_trajectory(real(sample_time, kind=dp))
       end if
    end do
  end subroutine rom_problem_write_forward_trajectory

  !> Write the reconstructed ROM adjoint trajectory at physical-time samples.
  !! The reduced adjoint matrix is stored in ascending physical-time index;
  !! the integration that produced it runs backward through that matrix.
  subroutine rom_problem_write_adjoint_trajectory(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: stride, step
    real(kind=rp) :: sample_time, tolerance
    logical :: use_test

    stride = nint(this%trajectory_output_interval / this%dt)
    tolerance = 1.0e-8_rp * max(1.0_rp, this%trajectory_output_interval)
    if (stride < 1 .or. abs(real(stride, rp) * this%dt - &
         this%trajectory_output_interval) > tolerance) call neko_error( &
         'ROM trajectory output interval is not an integer multiple of dt')
    use_test = this%forward_constrained_enriched
    if (associated(this%time_varying_closure) .and. allocated(this%exact_adjoint%x)) then
       use_test = .false.
       call rom_problem_physical_adjoint_trajectory(this, this%exact_adjoint%x, &
            use_test)
    else
       call rom_problem_physical_adjoint_trajectory(this, this%adjoint%x, &
            use_test)
    end if
    do step = 0, this%n_steps
       if (mod(step, stride) == 0 .or. step == this%n_steps) then
          call rom_problem_reconstruct_velocity(this, &
               this%adjoint_output_workspace%coefficients%x(:,step+1), &
               this%output%adjoint_velocity, .false., use_test)
          if (this%has_scalar) call rom_problem_reconstruct_scalar(this, &
               this%adjoint_output_workspace%coefficients%x(:,step+1), &
               this%output%adjoint_scalar, .false., use_test)
          sample_time = this%time_start + real(step, rp) * this%dt
          call this%output%sample_adjoint_trajectory(real(sample_time, kind=dp))
       end if
    end do
  end subroutine rom_problem_write_adjoint_trajectory

  !> Preserve the accepted physical reference velocity basis for adaptation.
  !! The copy is made only at the outer basis handoff.  Candidate evaluations
  !! always start from this immutable reference, preventing compounded
  !! D(chi)-division across inner iterations.
  subroutine rom_problem_save_reference_basis(this)
    class(rom_problem_t), intent(inout) :: this
    type(field_t), pointer :: chi_field
    integer :: solve_count

    call this%operators%invalidate_projected_tensor()
    call this%objectives%invalidate_cache()
    if (.not. this%basis_transform_adaptive) return
    this%potential_construction_seconds = 0.0_rp
    this%potential_poisson_solves = 0.0_rp
    chi_field => neko_registry%get_field('brinkman_amplitude')
    call this%basis%capture_adaptive_reference(chi_field, &
         this%basis_transform_tau, this%weights, &
         this%potential_construction_seconds, solve_count, this%simulation%fluid)
    this%potential_poisson_solves = real(solve_count,rp)
    nullify(chi_field)
  end subroutine rom_problem_save_reference_basis



  !> Release vector and matrix containers owned by the ROM problem.
  subroutine rom_problem_free_arrays(this, preserve_family_indices)
    class(rom_problem_t), intent(inout) :: this
    logical, intent(in), optional :: preserve_family_indices
    integer :: i, j, k
    logical :: preserve_indices

    call this%convection_gl%free()
    preserve_indices = .false.
    if (present(preserve_family_indices)) preserve_indices = preserve_family_indices
    call this%operators%free()
    call this%adaptive_mode_cotangents%free()
    call this%weights%free()
    call this%basis%free_working_velocity()
    call this%lift%free_velocity_staging()
    call this%basis%free_working_scalar()
    call this%scalar_diffusivity%free()
    call this%lift%free_scalar_staging()
    call this%enriched_adjoint_model%free()
    call this%initial_state%free()
    call this%basis%free_working_metadata(preserve_family_indices=preserve_indices)
  end subroutine rom_problem_free_arrays

end module rom_problem
