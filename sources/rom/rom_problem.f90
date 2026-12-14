!> Reduced optimization problem for the Neko velocity equations.
!!
!! This type owns construction of the reduced operators, forward/adjoint
!! unsteady integration, objective evaluation and physical design sensitivity.
!! MMA and full-order trust decisions remain in rom_optimizer.
module rom_problem
  use problem, only: problem_t
  use design, only: design_t
  use brinkman_design, only: brinkman_design_t
  use simulation_m, only: simulation_t
  use simulation_POD_state_recover, only: POD_state_recover_t
  use fluid_pnpn, only: fluid_pnpn_t
  use adjoint_fluid_pnpn, only: adjoint_fluid_pnpn_t
  use field_output, only: field_output_t
  use field, only: field_t, field_wrapper_t
  use field_math, only: field_add2s2, field_copy, field_col3, field_invcol2, &
       field_sub3, field_rzero
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t, rom_bdf1_export_context_t, &
       rom_bdf1_closure_t
  use rom_config, only: rom_config_t
  use rom_lift, only: rom_lift_t
  use rom_vector_potential, only: rom_vector_potential_t
       use rom_assembly, only: rom_assemble_mass, rom_assemble_brinkman, &
       rom_assemble_mass_coupled, rom_assemble_scalar_transport, &
       rom_assemble_lift_convection, rom_assemble_diffusion, &
       rom_assemble_convection, rom_assemble_cross_mass, &
       rom_assemble_brinkman_petrov, rom_assemble_lift_convection_petrov, &
       rom_assemble_diffusion_petrov, rom_assemble_convection_petrov, &
       rom_assemble_scalar_transport_petrov, rom_assemble_linearized_convection_tensor, &
       rom_assemble_scalar_mass, rom_assemble_scalar_diffusion_petrov, &
       rom_snapshot_projector_t, &
       rom_assemble_urans_closure, rom_build_deviatoric_strains, &
       rom_glsc3_local, rom_reduce_buffer
  use rom_objectives, only: rom_assemble_viscous_terms, &
       rom_assemble_viscous_cross_terms, rom_assemble_brinkman_objective, &
       rom_assemble_brinkman_objective_cross, rom_assemble_scalar_mixing_terms, &
       rom_assemble_scalar_mixing_cross_terms, &
       rom_viscous_value, rom_scalar_mixing_value, rom_brinkman_value
  use rom_basis_handoff, only: rom_receive_basis, rom_receive_petrov_bases, &
       rom_project_basis, rom_project_test_basis, rom_restrict_scalar_basis, &
       rom_orthonormalize_projected_device, &
       rom_orthonormalize_projected_coupled_device, &
       rom_project_velocity_column, rom_project_velocity_cotangent, &
       rom_divergence_norm, rom_bc_residual_norm, rom_weak_continuity_norm
  use operators, only: grad, opgrad, cdtp
  use coefs, only: coef_t
  use rom_overintegration, only: rom_overintegration_t
  use num_types, only: rp, sp, dp
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_get_or_lookup, &
       json_extract_item, json_get_or_lookup_or_default
  use vector, only: vector_t, vector_ptr_t
  use scratch_registry, only: neko_scratch_registry
  use vector_math, only: vector_glsc2, vector_glsc3, vector_col3, vector_add2, &
       vector_add2s2, vector_cmult, vector_cmult2, vector_vdot3, vector_copy, &
       vector_sub3, vector_absval, vector_glmax, vector_rzero, vector_cadd, &
       vector_glmin, vector_invcol2, vector_col2, vector_cfill
  use device, only: DEVICE_TO_HOST, HOST_TO_DEVICE
  use device_math, only: device_copy
  use neko_ext, only: field_to_vector, vector_to_field
  use registry, only: neko_registry
  use neko_config, only: NEKO_BCKND_DEVICE, NEKO_BCKND_XSMM
  use comm, only: pe_rank, pe_size, NEKO_COMM, MPI_REAL_PRECISION
  use mpi_f08, only: MPI_WTIME, MPI_Barrier, MPI_Allreduce, MPI_SUM
  use point_zone, only: point_zone_t
  use point_zone_registry, only: neko_point_zone_registry
  use utils, only: neko_error, filename_path, mkdir
  use logger, only: neko_log
  use lapack_interfaces, only: dgesv, dgesvd, dsyev
  use mxm_wrapper, only: mxm
  use, intrinsic :: iso_c_binding, only: c_ptr, C_NULL_PTR
  implicit none
  private

  public :: rom_problem_t

  type :: rom_basis_storage_t
     integer :: n_rows = 0
     integer :: n_modes = 0
     integer :: n_fields = 0
     type(matrix_t) :: modes
  end type rom_basis_storage_t

  type :: rom_problem_t
     type(rom_model_t) :: rom
     type(rom_basis_storage_t) :: basis
     type(rom_basis_storage_t) :: test_basis

     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     logical :: independent_variables = .false.
     logical :: scale_forward_adjoint_modes = .false.
     integer :: basis_forward_modes = 0
     integer :: basis_adjoint_modes = 0
     logical :: memory_closure_enabled = .false.
     logical :: memory_closure_use_history = .true.
     real(kind=rp) :: memory_closure_tau = 0.1_rp
     real(kind=rp) :: memory_closure_relative_ridge = 0.01_rp
     ! Frozen across inner iterations, cleared when the fixed basis is rebuilt.
     real(kind=rp), allocatable :: memory_A(:,:), memory_D(:,:)
     logical :: spatial_closure_enabled = .false.
     logical :: project_adjoint_closure = .false.
     logical :: spatial_closure_fd_check = .false.
     real(kind=rp) :: spatial_closure_relative_cutoff = 0.0_rp
     type(matrix_t) :: spatial_closure_operator
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     logical :: petrov_galerkin = .false.
     logical :: dealias = .false.
     real(kind=rp) :: eddy_viscosity_requested = 0.0_rp
     real(kind=rp) :: eddy_viscosity_max_ratio = 20.0_rp
     real(kind=rp) :: eddy_viscosity_ratio = 0.0_rp
     real(kind=rp) :: eddy_viscosity_fit_error = -1.0_rp
     logical :: eddy_viscosity_objective = .true.
     logical :: eddy_viscosity_calibrated = .false.
     real(kind=rp) :: viscous_molecular_value = 0.0_rp
     real(kind=rp) :: viscous_closure_value = 0.0_rp
     integer :: dealias_gl_order = 0
     logical :: forward_constrained_enriched = .false.
     logical :: forward_galerkin = .true.
     logical :: separate_pod = .false.
     logical :: forward_enriched_adjoint = .false.
     logical :: enriched_galerkin = .false.
     logical :: uses_dual_basis = .false.
     ! Opt-in design-dependent physical velocity modes.  Reference modes are
     ! retained separately so each candidate is re-anchored to the accepted
     ! outer basis rather than compounded from the previous candidate.
     logical :: basis_transform_adaptive = .false.
     character(len=32) :: basis_transform = 'none'
     logical :: differentiate_basis = .false.
     logical :: experimental_algebraic = .false.
     ! Diagnostic mode: evaluate candidate design terms with spatial modes held
     ! fixed at the current candidate, then resume adaptation when cleared.
     logical :: adaptive_modes_frozen = .false.
     logical :: diagnostic_audit = .false.
     real(kind=rp) :: basis_transform_tau = 1.0_rp
     type(vector_t), allocatable :: reference_velocity_modes(:, :)
     type(vector_t), allocatable :: reference_test_velocity_modes(:, :)
     type(vector_t), allocatable :: reference_velocity_gradients(:, :, :)
     ! Reference vector potentials are constructed once at the outer basis
     ! handoff and reused for every candidate in that inner cycle.
     type(rom_vector_potential_t) :: reference_forward_potential
     integer, allocatable :: reference_potential_forward_map(:)
     integer, allocatable :: reference_potential_test_map(:)
     type(vector_t) :: reference_chi, reference_D
     logical :: reference_modes_saved = .false.
     type(simulation_t), pointer :: simulation => null()

     integer :: inner_iterations = 1
     ! Actual ranks after the received POD blocks have been projected and
     ! orthonormalised.
     integer :: rank_forward = 0
     integer :: rank_adjoint = 0
     integer :: rank_enriched = 0
     ! Column maps into the append-only family dictionary E=[V,A].  For
     ! non-enriched selections these still identify the corresponding family
     ! positions in the conceptual common dictionary.
     integer, allocatable :: forward_family_indices(:), adjoint_family_indices(:)
     integer :: dictionary_n_forward = 0
     integer :: dictionary_n_adjoint = 0
     integer :: dictionary_numerical_rank = 0
     real(kind=rp) :: dictionary_mass_condition = huge(0.0_rp)
     real(kind=rp) :: dictionary_cross_mass_condition = huge(0.0_rp)
     integer :: active_trial_mass_rank = 0
     integer :: active_test_mass_rank = 0
     real(kind=rp) :: active_trial_mass_condition = huge(0.0_rp)
     real(kind=rp) :: active_test_mass_condition = huge(0.0_rp)
     integer :: history_outer_iterations = 3
     real(kind=rp) :: scalar_metric_weight = 1.0_rp
     logical :: urans_closure_enabled = .false.
     logical :: urans_full_stress_molecular = .false.
     real(kind=rp) :: admissibility_tolerance = 1.0e-8_rp
     logical :: enable_output = .true.
     logical :: rom_ready = .false.
     logical :: write_trajectory_fields = .false.
     real(kind=rp) :: trajectory_output_interval = 0.5_rp
     logical :: export_reduced_system = .false.
     character(len=:), allocatable :: reduced_system_export_directory
     logical :: reduced_system_exported = .false.
     integer :: reduced_system_export_count = 0
     logical :: reference_trajectory_exported = .false.

     integer :: substeps = 1
     integer :: n_steps = 0
     real(kind=rp) :: dt = 0.0_rp
     real(kind=rp) :: time_start = 0.0_rp
     real(kind=rp) :: time_end = 0.0_rp
     real(kind=rp) :: viscosity = 0.0_rp
     real(kind=rp) :: density = 1.0_rp

     logical :: has_viscous = .false.
     logical :: has_brinkman = .false.
     logical :: has_scalar = .false.
     logical :: has_scalar_mixing = .false.
     real(kind=rp) :: viscous_weight = 0.0_rp
     real(kind=rp) :: brinkman_weight = 0.0_rp
     real(kind=rp) :: scalar_mixing_weight = 0.0_rp
     real(kind=rp) :: viscous_start = 0.0_rp
     real(kind=rp) :: viscous_end = huge(0.0_rp)
     real(kind=rp) :: brinkman_start = 0.0_rp
     real(kind=rp) :: brinkman_end = huge(0.0_rp)
     real(kind=rp) :: scalar_mixing_start = 0.0_rp
     real(kind=rp) :: scalar_mixing_end = huge(0.0_rp)
     character(len=80) :: viscous_mask_name = ''
     character(len=80) :: brinkman_mask_name = ''
     character(len=80) :: scalar_mixing_mask_name = ''
     character(len=80) :: volume_mask_name = ''
     logical :: has_volume_constraint = .false.
     logical :: volume_is_max = .false.
     real(kind=rp) :: volume_limit = 0.0_rp
     real(kind=rp) :: volume_domain = 0.0_rp
     real(kind=rp) :: viscous_domain = 0.0_rp
     real(kind=rp) :: brinkman_domain = 0.0_rp
     real(kind=rp) :: scalar_mixing_domain = 0.0_rp
     real(kind=rp) :: scalar_reference_value = 0.5_rp

     type(rom_overintegration_t) :: convection_gl
     type(vector_t) :: weights, viscous_mask, brinkman_mask, scalar_mixing_mask, volume_mask
     type(vector_t), allocatable :: velocity_modes(:, :)
     type(vector_t), allocatable :: velocity_gradients(:, :, :)
     type(vector_t), allocatable :: test_velocity_modes(:, :)
     type(vector_t), allocatable :: test_velocity_gradients(:, :, :)
     type(vector_t), allocatable :: scalar_modes(:)
     type(vector_t), allocatable :: scalar_gradients(:, :)
     type(vector_t), allocatable :: test_scalar_modes(:)
     type(vector_t), allocatable :: test_scalar_gradients(:, :)
     type(vector_t) :: scalar_diffusivity
     type(vector_t) :: scalar_lift, scalar_reference
     type(vector_t) :: scalar_lift_gradients(3)
     type(rom_lift_t) :: lift
     type(vector_t) :: lift_gradients(3,3)
     type(vector_t) :: lift_velocity(3)
     type(matrix_t) :: mass, trial_mass, fixed_linear, fixed_implicit
     type(matrix_t) :: enriched_mass, enriched_fixed_linear, enriched_fixed_implicit
     type(matrix_t) :: family_cross_mass
     ! Global overlap contractions from the processed E basis to the original
     ! streamed POD families.  These compact matrices preserve coefficient
     ! provenance without reconstructing Neko's distributed spatial layout.
     real(kind=rp), allocatable :: pod_overlap_forward(:, :), pod_overlap_adjoint(:, :)
     type(matrix_t) :: candidate_enriched_brinkman
     type(rom_model_t) :: enriched_adjoint_model
     integer :: enriched_adjoint_rank = 0
     real(kind=rp) :: cross_mass_sigma_min = 0.0_rp
     real(kind=rp) :: cross_mass_sigma_max = 0.0_rp
     real(kind=rp) :: cross_mass_condition = huge(0.0_rp)
     real(kind=rp) :: petrov_svd_relative_tolerance = 1.0e-8_rp
     integer :: cross_mass_retained_rank = 0
     real(kind=rp), allocatable :: cross_mass_singular_values(:)
     type(vector_t) :: fixed_constant
     type(matrix_t), allocatable :: quadratic(:)
     type(vector_t) :: enriched_viscous_linear
     type(matrix_t) :: enriched_viscous_cross
     type(vector_t) :: enriched_scalar_mixing_linear
     type(matrix_t) :: enriched_scalar_mixing_cross
     type(vector_t) :: candidate_objective_enriched_lift
     type(matrix_t) :: candidate_objective_enriched_cross
     type(vector_t) :: viscous_constant, viscous_linear
     type(matrix_t) :: viscous_quadratic
     type(vector_t) :: scalar_mixing_constant, scalar_mixing_linear
     type(matrix_t) :: scalar_mixing_quadratic
     type(vector_t) :: initial_state
     ! Direct URANS closure knots received on the same live reverse stream as
     ! the fixed physical ROM basis.  These remain separate from POD modes.
     real(kind=rp), allocatable :: urans_closure_times(:)
     type(field_t), allocatable :: urans_closure_fields(:)
     type(rom_bdf1_closure_t) :: urans_bdf1_closure
     integer :: urans_closure_fields_per_knot = 0
     integer :: urans_closure_outer_id = -1
     logical :: urans_closure_ready = .false.

     type(matrix_t) :: candidate_brinkman, candidate_objective_brinkman
     type(vector_t) :: candidate_brinkman_lift, candidate_objective_lift
     real(kind=rp) :: candidate_objective_constant = 0.0_rp
     real(kind=rp) :: candidate_volume = 0.0_rp
     ! Diagnostics for the explicitly selected algebraic experimental ROM.
     real(kind=rp) :: adaptive_strong_divergence = 0.0_rp
     real(kind=rp) :: adaptive_weak_continuity = 0.0_rp
     real(kind=rp) :: adaptive_boundary_residual = 0.0_rp
     real(kind=rp) :: adaptive_mass_condition = 1.0_rp
     ! Rank-local wall times for enriched/projected adjoint phases. The
     ! optimizer packs these with other phase timings before one max reduction.
     real(kind=rp) :: exact_adjoint_seconds = 0.0_rp
     real(kind=rp) :: projected_tensor_assembly_seconds = 0.0_rp
     real(kind=rp) :: projected_adjoint_integration_seconds = 0.0_rp
     real(kind=rp) :: temporal_correlation_seconds = 0.0_rp
     real(kind=rp) :: basis_adaptation_seconds = 0.0_rp
     real(kind=rp) :: spatial_mode_derivatives_seconds = 0.0_rp
     real(kind=rp) :: forward_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: adjoint_local_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: objective_operator_assembly_seconds = 0.0_rp
     real(kind=rp) :: initial_state_projection_seconds = 0.0_rp
     real(kind=rp) :: forward_ode_seconds = 0.0_rp
     real(kind=rp) :: spatial_sensitivity_seconds = 0.0_rp
     real(kind=rp) :: velocity_mode_cotangent_seconds = 0.0_rp
     real(kind=rp) :: scalar_mode_cotangent_seconds = 0.0_rp
     real(kind=rp) :: derivative_transpose_seconds = 0.0_rp
     real(kind=rp) :: basis_transform_pullback_seconds = 0.0_rp
     ! Vector-potential work is split by lifecycle: construction belongs to
     ! the accepted outer basis, while transformation and pullback accumulate
     ! over candidate evaluations in the corresponding inner cycle.
     real(kind=rp) :: potential_construction_seconds = 0.0_rp
     real(kind=rp) :: potential_poisson_solves = 0.0_rp
     real(kind=rp) :: potential_transform_seconds = 0.0_rp
     real(kind=rp) :: potential_transpose_seconds = 0.0_rp
     real(kind=rp) :: projected_tensor_cache_hit = 0.0_rp
     logical :: projected_tensor_cache_valid = .false.
     integer :: projected_tensor_cache_forward_rank = 0
     integer :: projected_tensor_cache_adjoint_rank = 0
     type(matrix_t), allocatable :: projected_convection_cache(:)
     logical :: scalar_mixing_cache_valid = .false.
     integer :: scalar_mixing_cache_forward_rank = 0
     integer :: scalar_mixing_cache_adjoint_rank = 0
     real(kind=rp) :: scalar_mixing_cache_hit = 0.0_rp
     logical :: scalar_transport_cache_valid = .false.
     integer :: scalar_transport_cache_forward_rank = 0
     integer :: scalar_transport_cache_adjoint_rank = 0
     type(matrix_t) :: scalar_mass_cache, scalar_adjoint_mass_cache
     type(matrix_t) :: scalar_diffusion_cache, scalar_adjoint_diffusion_cache
     type(vector_t) :: scalar_diffusion_lift_cache, scalar_adjoint_diffusion_lift_cache
     real(kind=rp) :: scalar_transport_cache_hit = 0.0_rp
     real(kind=rp) :: scalar_transport_cache_build_seconds = 0.0_rp
     type(matrix_t) :: states, adjoint, lambda_history, running_gradient, correlation, cost_sum_aa
     type(vector_t) :: terminal_gradient, lambda_sum, cost_sum_a
     type(matrix_t) :: enriched_running_gradient, exact_adjoint, enriched_correlation
     type(vector_t) :: enriched_terminal_gradient, enriched_lambda_sum
     real(kind=rp) :: cost_total = 0.0_rp
     real(kind=rp) :: objective_value = 0.0_rp
     real(kind=rp) :: viscous_value = 0.0_rp
     real(kind=rp) :: brinkman_value = 0.0_rp
     real(kind=rp) :: scalar_mixing_value = 0.0_rp
     logical :: forward_ready = .false.
     logical :: objectives_ready = .false.
     logical :: backward_ready = .false.

     type(field_output_t) :: rom_forward_output
     type(field_output_t) :: rom_design_output
     type(field_output_t) :: rom_sensitivity_output
     type(field_output_t) :: rom_forward_trajectory_output
     type(field_output_t) :: rom_adjoint_trajectory_output
     type(field_wrapper_t) :: rom_velocity(3)
     type(field_wrapper_t) :: rom_scalar
     type(field_wrapper_t) :: rom_adjoint_velocity(3)
     type(field_wrapper_t) :: rom_adjoint_scalar
     character(len=:), allocatable :: rom_output_root
     character(len=:), allocatable :: rom_outer_directory
     character(len=:), allocatable :: rom_inner_directory
     integer :: output_outer_iteration = -1
     integer :: output_inner_iteration = -1
     logical :: rom_outputs_initialized = .false.
   contains
     procedure, pass(this), public :: init_from_json => rom_problem_init_from_json
     procedure, pass(this), public :: free => rom_problem_free
     procedure, pass(this), public :: initialize => rom_problem_initialize
     procedure, pass(this), public :: initialize_from_basis => &
          rom_problem_initialize_from_basis
     procedure, pass(this), public :: compute => rom_problem_compute
     procedure, pass(this), public :: compute_sensitivity => &
          rom_problem_compute_sensitivity
     procedure, pass(this), public :: run_forward_unsteady => &
          rom_problem_run_forward_unsteady
     procedure, pass(this), public :: run_backward_unsteady => &
          rom_problem_run_backward_unsteady
     procedure, pass(this), public :: refresh => rom_problem_refresh
     procedure, pass(this), public :: project_density => rom_problem_project_density
     procedure, pass(this), public :: project_density_row => &
          rom_problem_project_density_row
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
     procedure, pass(this), public :: compute_density => rom_problem_compute_density
     procedure, pass(this), public :: compute_volume_constraint => &
          rom_problem_compute_volume_constraint
     procedure, pass(this), public :: verify_dirichlet_reconstruction => &
          rom_problem_verify_dirichlet_reconstruction
  end type rom_problem_t

contains

  !> Read a spatially uniform physical coefficient without using a stale host
  !! mirror on an accelerator backend.
  !!
  !! The reduced equations currently store viscosity and density as scalars.
  !! This helper therefore validates that the corresponding Neko field is
  !! actually uniform, while doing the validation with the same
  !! device-resident weighted contractions used by ROM assembly.  A
  !! nonuniform field is rejected explicitly rather than silently sampling
  !! its first host entry.
  subroutine rom_uniform_coefficient(field, weights, name, value)
    type(field_t), intent(in) :: field
    type(vector_t), intent(in) :: weights
    character(len=*), intent(in) :: name
    real(kind=rp), intent(out) :: value
    type(vector_t), pointer :: values, ones, residual
    integer :: values_index, ones_index, residual_index, n
    real(kind=rp) :: measure, mean_square, relative_variation

    n = weights%size()
    call neko_scratch_registry%request_vector(values, values_index, n, .true.)
    call neko_scratch_registry%request_vector(ones, ones_index, n, .true.)
    call neko_scratch_registry%request_vector(residual, residual_index, n, .true.)
    call field_to_vector(values, field)
    ones = 1.0_rp
    measure = vector_glsc2(weights, ones)
    if (measure <= 0.0_rp) then
       call neko_scratch_registry%relinquish_vector([values_index, ones_index, residual_index])
       nullify(values); nullify(ones); nullify(residual)
       call neko_error('ROM coefficient check encountered a zero SEM measure')
    end if
    value = vector_glsc3(values, weights, ones) / measure
    call vector_copy(residual, values)
    call vector_add2s2(residual, ones, -value)
    mean_square = vector_glsc3(residual, weights, residual)
    relative_variation = sqrt(max(0.0_rp, mean_square)) / &
         max(abs(value) * sqrt(measure), sqrt(tiny(1.0_rp)))
    call neko_scratch_registry%relinquish_vector([values_index, ones_index, residual_index])
    nullify(values); nullify(ones); nullify(residual)
    if (relative_variation > 1.0e-12_rp) then
       call neko_error('ROM requires spatially uniform '//trim(name)// &
            '; use a coefficient-aware ROM formulation for nonuniform fields')
    end if
  end subroutine rom_uniform_coefficient

  !> Read ROM time-integration, rank, objective and admissibility settings.
  subroutine rom_problem_init_from_json(this, parameters, problem)
    class(rom_problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(problem_t), intent(in) :: problem
    type(rom_config_t) :: config
    type(json_file) :: numerics_parameters
    logical :: dealias, variable_dt
    integer :: time_order, polynomial_order

    call this%free()
    call config%init(parameters)
    this%basis_forward = trim(config%basis_forward)
    this%basis_adjoint = trim(config%basis_adjoint)
    this%independent_variables = config%independent_variables
    this%scale_forward_adjoint_modes = config%scale_forward_adjoint_modes
    this%basis_forward_modes = config%basis_forward_modes
    this%basis_adjoint_modes = config%basis_adjoint_modes
    this%memory_closure_enabled = config%memory_closure_enabled
    this%memory_closure_use_history = config%memory_closure_use_history
    this%memory_closure_tau = config%memory_closure_tau
    this%memory_closure_relative_ridge = config%memory_closure_relative_ridge
    this%spatial_closure_enabled = config%spatial_closure_enabled
    this%project_adjoint_closure = config%project_adjoint_closure
    this%spatial_closure_fd_check = config%spatial_closure_fd_check
    this%spatial_closure_relative_cutoff = config%spatial_closure_relative_cutoff
    this%formulation = trim(config%formulation)
    this%sensitivity_source = trim(config%sensitivity_source)
    this%inner_iterations = config%inner_iterations
    this%history_outer_iterations = config%history_outer_iterations
    this%urans_closure_enabled = config%urans_closure_enabled
    call json_get_or_default(parameters, &
         'case.adjoint_fluid.full_stress_formulation', &
         this%urans_full_stress_molecular, .false.)
    if (.not. this%urans_full_stress_molecular .and. &
         parameters%valid_path('case.fluid.full_stress_formulation')) then
       call json_get(parameters, 'case.fluid.full_stress_formulation', &
            this%urans_full_stress_molecular)
    end if
    if (parameters%valid_path('case.adjoint_fluid.nut_field')) &
         this%urans_full_stress_molecular = .true.
    this%rank_forward = 0
    this%rank_adjoint = 0
    this%rank_enriched = 0
    this%substeps = config%substeps
    this%scalar_metric_weight = config%scalar_metric_weight
    this%admissibility_tolerance = config%admissibility_tolerance
    this%petrov_svd_relative_tolerance = config%petrov_svd_relative_tolerance
    this%enable_output = config%enable_output
    this%write_trajectory_fields = config%write_trajectory_fields
    this%trajectory_output_interval = config%trajectory_output_interval
    this%export_reduced_system = config%export_reduced_system
    this%reduced_system_export_directory = config%reduced_system_export_directory
    this%forward_galerkin = this%formulation == 'forward_galerkin'
    this%separate_pod = this%formulation == 'separate_pod'
    this%forward_enriched_adjoint = this%formulation == 'forward_enriched_adjoint'
    this%enriched_galerkin = this%formulation == 'enriched_galerkin'
    this%forward_constrained_enriched = this%separate_pod .or. &
         this%forward_enriched_adjoint .or. this%scale_forward_adjoint_modes
    this%uses_dual_basis = this%separate_pod .or. &
         this%forward_enriched_adjoint .or. this%enriched_galerkin
    this%basis_transform = trim(config%basis_transform)
    this%basis_transform_adaptive = trim(config%basis_transform) /= 'none'
    this%dealias = config%dealias
    this%eddy_viscosity_requested = config%eddy_viscosity_ratio
    this%eddy_viscosity_max_ratio = config%eddy_viscosity_max_ratio
    this%eddy_viscosity_objective = config%eddy_viscosity_objective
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
    call neko_log%message('ROM effective sensitivity source: '// &
         trim(this%sensitivity_source))
    ! Canonical formulations use Galerkin forward dynamics.  The old flag is
    ! retained only as a compatibility field for diagnostics; no new case
    ! silently selects a Petrov forward operator.
    this%petrov_galerkin = .false.
    call json_get(parameters, 'case.numerics.dealias', dealias)
    call json_get_or_lookup(parameters, 'case.numerics.time_order', time_order)
    if (time_order /= 1) call neko_error('rom_mma currently requires case.numerics.time_order=1')
    call json_get_or_default(parameters, 'case.time.variable_timestep', &
         variable_dt, .false.)
    if (variable_dt) call neko_error('rom_mma does not support variable timestep yet')
    call read_rom_objectives(this, parameters, dealias)
    call read_rom_constraint(this, parameters)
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
    if (this%has_scalar_mixing .and. .not. this%has_scalar) then
       call neko_error('scalar_mixing objective requires one passive scalar')
    end if
    ! Reset Neko before constructing the lift so its retained reference fields
    ! are taken from the same canonical initial-condition path used by the
    ! forward solver, including user-defined fluid and scalar ICs.
    call simulation%reset()
    ! Construct the lift before the full-order run starts.  State recovery has
    ! already used the same ROM-local construction for its initial stream.
    call this%lift%init(simulation%neko_case)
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
    call this%basis%modes%free()
    call this%test_basis%modes%free()
    call rom_problem_free_urans_closure(this)
    call rom_problem_free_reference_basis(this)
    call rom_problem_free_arrays(this)
    call rom_problem_free_outputs(this)
    call rom_problem_free_trajectories(this)
    call this%lift%free()
    nullify(this%simulation)
    this%rom_ready = .false.
    this%reduced_system_exported = .false.
    this%reference_trajectory_exported = .false.
  end subroutine rom_problem_free

  !> Release direct URANS reference knots after their ROM consumer finishes.
  subroutine rom_problem_free_urans_closure(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: i

    call this%urans_bdf1_closure%free()
    if (allocated(this%urans_closure_fields)) then
       do i = 1, size(this%urans_closure_fields)
          call this%urans_closure_fields(i)%free()
       end do
       deallocate(this%urans_closure_fields)
    end if
    if (allocated(this%urans_closure_times)) deallocate(this%urans_closure_times)
    this%urans_closure_fields_per_knot = 0
    this%urans_closure_outer_id = -1
    this%urans_closure_ready = .false.
  end subroutine rom_problem_free_urans_closure

  !> Release only forward and adjoint trajectory storage.
  subroutine rom_problem_free_trajectories(this)
    class(rom_problem_t), intent(inout) :: this
    call this%candidate_brinkman%free()
    call this%candidate_enriched_brinkman%free()
    call this%candidate_brinkman_lift%free()
    call this%candidate_objective_brinkman%free()
    call this%candidate_objective_lift%free()
    call this%candidate_objective_enriched_lift%free()
    call this%candidate_objective_enriched_cross%free()
    call this%states%free(); call this%adjoint%free(); call this%lambda_history%free()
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
    integer :: expected_rows, i
    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    this%scalar_transport_cache_valid = .false.
    this%simulation => simulation
    if (this%uses_dual_basis) call neko_error( &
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
    if (.not. this%lift%enabled) call this%lift%init(simulation%neko_case)
    if (.not. this%lift%enabled) call neko_error( &
         'ROM diagnostic basis requires a spatial velocity lift')
    call this%basis%modes%free()
    call this%test_basis%modes%free()
    this%basis%n_rows = size(basis, 1)
    this%basis%n_modes = n_modes
    this%basis%n_fields = n_fields
    this%rank_forward = n_modes
    this%rank_adjoint = n_modes
    this%rank_enriched = n_modes
    this%dictionary_n_forward = n_modes
    this%dictionary_n_adjoint = 0
    if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
    if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)
    allocate(this%forward_family_indices(n_modes), this%adjoint_family_indices(n_modes))
    this%forward_family_indices = [(i, i=1,n_modes)]
    this%adjoint_family_indices = this%forward_family_indices
    call this%basis%modes%init(size(basis,1), size(basis,2))
    this%basis%modes%x = basis
    call rom_problem_restrict_scalar_basis(this, simulation)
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
  !! The optional constraint output is retained for standalone ROM diagnostics.
  !! The production ROM-MMA path omits it and obtains the design-only volume
  !! constraint from the live full-order problem_t.
  subroutine rom_problem_compute(this, design, objective, constraints, final_state)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    real(kind=rp), intent(out) :: objective
    real(kind=rp), intent(out), optional :: constraints(:)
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
    this%projected_tensor_cache_hit = 0.0_rp
    this%scalar_mixing_cache_hit = 0.0_rp
    this%scalar_transport_cache_hit = 0.0_rp
    if (present(constraints)) then
       call this%run_forward_unsteady(design, .true.)
    else
       call this%run_forward_unsteady(design, .false.)
    end if
    if (present(constraints)) then
       call this%compute_objectives(objective, constraints)
    else
       call this%compute_objectives(objective)
    end if
    call this%run_backward_unsteady()
    r = this%states%get_nrows()
    allocate(final_state(r))
    final_state = this%states%x(:, this%n_steps + 1)
  end subroutine rom_problem_compute

  !> Form the full-dimensional ROM objective design sensitivity.
  !! The optional constraint density is retained only for standalone reduced
  !! diagnostics; production ROM-MMA obtains it from problem_t.
  subroutine rom_problem_compute_sensitivity(this, density, constraint_density)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: density
    real(kind=rp), intent(out), optional :: constraint_density(:, :)
    type(vector_t), pointer :: density_vector
    integer :: density_index
    real(kind=rp) :: timer_start
    if (.not. this%backward_ready) call neko_error( &
         'ROM sensitivity requested before run_backward_unsteady')
    call neko_scratch_registry%request_vector(density_vector, density_index, &
         this%weights%size(), .true.)
    timer_start = real(MPI_WTIME(),rp)
    call this%compute_density(density_vector)
    this%spatial_sensitivity_seconds = real(MPI_WTIME(),rp) - timer_start
    call vector_copy(density, density_vector)
    if (present(constraint_density)) then
       if (.not. this%has_volume_constraint) then
          constraint_density = 0.0_rp
       else
          ! This legacy array output is a standalone diagnostic adapter, not
          ! part of the production MMA path. Its host-array contract requires
          ! one explicit readback; production callers use the device matrix
          ! assembled by compute_volume_constraint below.
          if (NEKO_BCKND_DEVICE .eq. 1) call this%volume_mask%copy_from( &
               DEVICE_TO_HOST, sync = .true.)
          if (this%volume_is_max) then
             constraint_density(1,:) = this%volume_mask%x / this%volume_domain
          else
             constraint_density(1,:) = -this%volume_mask%x / this%volume_domain
          end if
       end if
    end if
    call neko_scratch_registry%relinquish_vector(density_index)
    nullify(density_vector)
  end subroutine rom_problem_compute_sensitivity

  !> Evaluate the design-only volume constraint and its MMA derivative.
  !!
  !! The full-order volume constraint is defined on the unfiltered design
  !! variable returned by `design%get_values`.  The mapped Brinkman amplitude
  !! is used by the flow operators, but it is not the volume constraint unless
  !! a separate constraint mapping is explicitly configured.  The ROM
  !! implementation currently supports the same unmapped volume constraint as
  !! the production ROM case.  The returned derivative is the raw constant
  !! sensitivity (with the optimization-domain mask).  The ROM optimizer then
  !! applies brinkman_design_t%project_sensitivity, matching the production
  !! MMA convention that uses the constant average SEM weight avg_B.
  !! @param[in] this The ROM problem.
  !! @param[in] design The current unfiltered design.
  !! @param[out] value The volume constraint value.
  !! @param[inout] sensitivity The one-row MMA constraint derivative.
  subroutine rom_problem_compute_volume_constraint(this, design, value, &
       sensitivity)
    class(rom_problem_t), intent(in) :: this
    class(design_t), intent(in) :: design
    real(kind=rp), intent(out) :: value
    type(matrix_t), intent(inout) :: sensitivity
    type(vector_t), pointer :: raw_design, derivative
    integer :: raw_index, derivative_index, n
    real(kind=rp) :: volume

    if (.not. this%has_volume_constraint) then
       value = -1.0_rp
       ! This is a host-small dummy return.  Keep its host mirror explicit;
       ! the unconstrained MMA path never consumes a device derivative row.
       sensitivity%x = 0.0_rp
       return
    end if

    n = this%weights%size()
    if (sensitivity%get_nrows() /= 1 .or. sensitivity%get_ncols() /= n) then
       call neko_error('ROM volume constraint sensitivity has wrong shape')
    end if

    select type (design)
    type is (brinkman_design_t)
       call neko_scratch_registry%request_vector(raw_design, raw_index, n, .true.)
       call design%get_values(raw_design)
    class default
       call neko_error('ROM volume constraint requires a Brinkman design')
    end select

    ! vector_glsc3 is already a global Neko contraction.
    volume = vector_glsc3(this%weights, this%volume_mask, raw_design)
    if (this%volume_is_max) then
       value = volume / this%volume_domain - this%volume_limit
    else
       value = this%volume_limit - volume / this%volume_domain
    end if

    call neko_scratch_registry%request_vector(derivative, derivative_index, &
         n, .true.)
    ! Match the production volume_constraint_t representation.  Its
    ! sensitivity is a constant function over the optimization domain; the
    ! standard MMA path subsequently applies brinkman_design_t%project_sensitivity
    ! and therefore multiplies it by the constant average SEM weight avg_B.
    ! Do not insert the local SEM diagonal here: that would make the ROM use
    ! the mathematically exact quadrature derivative while the full-order MMA
    ! path intentionally uses the smoothed constant-weight convention.
    call vector_copy(derivative, this%volume_mask)
    if (this%volume_is_max) then
       call vector_cmult(derivative, 1.0_rp / this%volume_domain)
    else
       call vector_cmult(derivative, -1.0_rp / this%volume_domain)
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) then
       ! The ROM currently exposes one design-only volume constraint.  The
       ! one-row matrix is contiguous, so this is a direct device copy.
       call device_copy(sensitivity%x_d, derivative%x_d, n)
    else
       sensitivity%x(1,:) = derivative%x
    end if

    call neko_scratch_registry%relinquish_vector([raw_index, derivative_index])
    nullify(raw_design); nullify(derivative)
  end subroutine rom_problem_compute_volume_constraint

  !> Integrate the reduced forward equations through the configured time grid.
  subroutine rom_problem_run_forward_unsteady(this, design, compute_constraint)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), pointer :: candidate_constant
    type(matrix_t), pointer :: candidate_linear
    type(matrix_t), pointer :: candidate_implicit
    type(matrix_t) :: enriched_implicit
    type(rom_bdf1_export_context_t) :: export_context
    integer :: candidate_constant_index, candidate_linear_index
    integer :: candidate_implicit_index
    integer :: export_inner
    character(len=32) :: export_inner_name
    character(len=32) :: export_eval_name
    class(design_t), intent(inout) :: design
    logical, intent(in), optional :: compute_constraint
    integer :: r, e
    real(kind=rp) :: timer_start
    logical :: need_constraint
    need_constraint = .false.
    if (present(compute_constraint)) need_constraint = compute_constraint
    call rom_problem_free_trajectories(this)
    r = this%mass%get_nrows()
    e = r
    if (this%forward_constrained_enriched) e = this%enriched_adjoint_rank
    call this%candidate_brinkman%init(r,r)
    call this%candidate_brinkman_lift%init(r)
    call this%candidate_objective_brinkman%init(r,r)
    call this%candidate_objective_lift%init(r)
    if (this%forward_constrained_enriched) then
       call this%candidate_enriched_brinkman%init(e,e)
       call this%candidate_objective_enriched_cross%init(e,r)
       call this%candidate_objective_enriched_lift%init(e)
    end if
    if (need_constraint) then
       call rom_problem_assemble_candidate(this, design, this%candidate_brinkman, &
            this%candidate_brinkman_lift, this%candidate_objective_brinkman, &
            this%candidate_objective_lift, this%candidate_objective_constant, &
            this%candidate_enriched_brinkman, this%candidate_objective_enriched_cross, &
            this%candidate_objective_enriched_lift, this%candidate_volume)
    else
       call rom_problem_assemble_candidate(this, design, this%candidate_brinkman, &
            this%candidate_brinkman_lift, this%candidate_objective_brinkman, &
            this%candidate_objective_lift, this%candidate_objective_constant, &
            this%candidate_enriched_brinkman, this%candidate_objective_enriched_cross, &
            this%candidate_objective_enriched_lift)
    end if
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
    candidate_constant%x = this%fixed_constant%x - this%candidate_brinkman_lift%x
    candidate_linear%x = this%fixed_linear%x
    ! Brinkman damping is part of the implicit BDF1 operator.  The positive
    ! assembled damping matrix therefore enters with a minus sign in the
    ! residual operator, so M - dt*(I_fixed - B) adds +dt*B to the solved
    ! step matrix.
    candidate_implicit%x = this%fixed_implicit%x - this%candidate_brinkman%x
    ! fixed_implicit contains only homogeneous molecular momentum/scalar
    ! diffusion.  The lift forcing and design-dependent Brinkman damping
    ! must not be scaled. Fit once at the reference design, freeze for MMA.
    if (.not. this%eddy_viscosity_calibrated) then
       this%eddy_viscosity_ratio = this%eddy_viscosity_requested
       if (this%eddy_viscosity_requested == -1.0_rp) &
            call rom_problem_fit_eddy_viscosity(this, candidate_constant, &
                 candidate_linear, candidate_implicit)
       this%eddy_viscosity_calibrated = .true.
    end if
    if (this%eddy_viscosity_ratio > 0.0_rp) candidate_implicit%x = &
         candidate_implicit%x + this%eddy_viscosity_ratio * this%fixed_implicit%x
    if (this%memory_closure_enabled) then
       if (.not. allocated(this%memory_A)) call rom_problem_fit_memory(this, &
            candidate_constant, candidate_linear, candidate_implicit)
       candidate_linear%x = candidate_linear%x + this%memory_A
    end if
    if (this%export_reduced_system .and. .not. this%reduced_system_exported) then
       call rom_problem_export_reduced_system(this, candidate_constant, &
            candidate_linear, candidate_implicit)
       this%reduced_system_exported = .true.
    end if
    call this%rom%init(this%mass, candidate_constant, candidate_linear, &
         this%quadratic, candidate_implicit)
    if (this%memory_closure_enabled .and. this%memory_closure_use_history) &
         call this%rom%set_memory( &
         this%forward_family_indices, this%memory_D, this%memory_closure_tau)
    if (this%forward_constrained_enriched) then
       call enriched_implicit%init(e,e)
       enriched_implicit%x = this%enriched_fixed_implicit%x - &
            this%candidate_enriched_brinkman%x
       if (this%eddy_viscosity_ratio > 0.0_rp) enriched_implicit%x = &
            enriched_implicit%x + this%eddy_viscosity_ratio * this%enriched_fixed_implicit%x
       call this%enriched_adjoint_model%init_linearized_adjoint( &
            this%enriched_mass, enriched_implicit)
       call enriched_implicit%free()
    end if
    call this%states%init(r, this%n_steps + 1)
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
       export_context%outer_iteration = this%output_outer_iteration
       export_context%basis_forward = trim(this%basis_forward)
       export_context%basis_adjoint = trim(this%basis_adjoint)
       export_context%trial_basis_rank = r
       export_context%test_basis_rank = r
       if (this%uses_dual_basis) &
            export_context%test_basis_rank = this%test_basis%n_modes
       export_context%forward_basis_rank = this%basis%n_modes
       export_context%adjoint_basis_rank = this%test_basis%n_modes
       export_context%enriched_basis_rank = this%enriched_adjoint_rank
       export_context%time_start = this%time_start
       export_context%evaluation_index = this%reduced_system_export_count
       if (this%rom_outputs_initialized .and. this%output_inner_iteration < 0) then
          export_context%directory = trim(export_context%directory)//'/reference'
          export_context%design_id = 'reference'
          export_context%inner_iteration = -1
       else if (this%rom_outputs_initialized) then
          ! The previous output sample is the current optimizer iterate. The
          ! forward call evaluates the next candidate, recorded after this
          ! integration by write_outputs.
          export_inner = this%output_inner_iteration + 1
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
       if (this%rom_outputs_initialized .and. &
            this%reduced_system_export_count > 0) then
          write(export_eval_name, '("evaluation_",I3.3)') &
               this%reduced_system_export_count
          export_context%directory = trim(export_context%directory)//'/'// &
               trim(export_eval_name)
       end if
       if (this%urans_closure_enabled) then
          call this%rom%forward_bdf1(this%initial_state, this%dt, this%states, &
               export_context=export_context, closure=this%urans_bdf1_closure)
       else
          call this%rom%forward_bdf1(this%initial_state, this%dt, this%states, &
               export_context)
       end if
       this%reduced_system_export_count = this%reduced_system_export_count + 1
    else if (this%urans_closure_enabled) then
       call this%rom%forward_bdf1(this%initial_state, this%dt, this%states, &
            closure=this%urans_bdf1_closure)
    else
       call this%rom%forward_bdf1(this%initial_state, this%dt, this%states)
    end if
    this%forward_ode_seconds = this%forward_ode_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    call neko_scratch_registry%relinquish_vector(candidate_constant_index)
    call neko_scratch_registry%relinquish_matrix(candidate_linear_index)
    call neko_scratch_registry%relinquish_matrix(candidate_implicit_index)
    nullify(candidate_constant); nullify(candidate_linear); nullify(candidate_implicit)
    this%forward_ready = .true.
    if (this%export_reduced_system .and. .not. this%reference_trajectory_exported) then
       call rom_problem_export_reference_trajectory(this)
       this%reference_trajectory_exported = .true.
    end if
    if (this%write_trajectory_fields .and. this%rom_outputs_initialized) &
         call rom_problem_write_forward_trajectory(this)
  end subroutine rom_problem_run_forward_unsteady

  !> Weighted least-squares fit of projected spatial transport residuals.
  !! `coefficients` and `targets` are (ROM rank, sample) matrices, with targets
  !! assembled from native convection/scalar transport operators only.
  subroutine rom_problem_fit_spatial_matrix(this, times, coefficients, targets, &
       diffusion, linear, other_diffusion, other_scalar_diffusion)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: times(:), coefficients(:, :), targets(:, :)
    type(matrix_t), intent(in) :: diffusion
    type(matrix_t), intent(inout) :: linear
    real(kind=rp), intent(in) :: other_diffusion(:, :), other_scalar_diffusion(:, :)
    real(kind=rp), allocatable :: quadrature(:), xw(:, :), cw(:, :), singular(:)
    real(kind=rp), allocatable :: u(:, :), vt(:, :), work(:), eigen_work(:), operator(:, :)
    real(kind=rp), allocatable :: symmetric(:, :), antisymmetric(:, :), eigenvalues(:)
    real(kind=rp), allocatable :: predicted(:, :), residual(:, :), temp(:)
    real(kind=rp) :: cutoff, relative_cutoff, sigma_max, condition, norm_res, norm_target
    real(kind=rp) :: relative_residual, anti_norm, actual_energy, predicted_energy
    real(kind=rp) :: other_diffusion_norm, other_scalar_diffusion_norm
    real(kind=rp) :: cosine, scale, norm_a, norm_d, dot_ad, query
    integer :: r, rf, nt, i, j, k, retained, info, lwork, unit, a_unit, ierr, outer_id
    integer, allocatable :: f_indices(:)
    character(len=256) :: filename, a_filename, message

    r = size(coefficients,1); nt = size(times)
    if (r < 1 .or. nt < r .or. size(coefficients,2) /= nt .or. &
         any(shape(targets) /= shape(coefficients)) .or. &
         any(shape(other_diffusion) /= shape(coefficients)) .or. &
         any(shape(other_scalar_diffusion) /= shape(coefficients)) .or. &
         linear%get_nrows() /= r .or. linear%get_ncols() /= r .or. &
         diffusion%get_nrows() /= r .or. diffusion%get_ncols() /= r) &
         call neko_error('spatial POD closure fit received inconsistent dimensions')
    if (any(.not. ieee_is_finite(times)) .or. any(times(2:nt) <= times(1:nt-1))) &
         call neko_error('spatial POD closure fit times must be finite and increasing')
    ! Fit only the forward-family block. The adjoint-family directions of
    ! an enriched dictionary are not reliably excited by forward POD data.
    ! Keep the full Galerkin operator, with all other closure blocks zero.
    if (.not. allocated(this%forward_family_indices)) call neko_error( &
         'spatial POD closure requires forward-family indices')
    f_indices = this%forward_family_indices
    rf = size(f_indices)
    if (rf < 1 .or. rf > r .or. any(f_indices < 1) .or. any(f_indices > r)) &
         call neko_error('spatial POD closure has invalid forward-family indices')
    do i = 1, rf
       if (count(f_indices == f_indices(i)) /= 1) call neko_error( &
            'spatial POD closure has duplicate forward-family indices')
    end do
    allocate(quadrature(nt), xw(rf,nt), cw(rf,nt), singular(rf), u(rf,rf), vt(rf,nt))
    quadrature(1) = 0.5_rp*(times(2)-times(1))
    quadrature(nt) = 0.5_rp*(times(nt)-times(nt-1))
    do i = 2, nt-1
       quadrature(i) = 0.5_rp*(times(i+1)-times(i-1))
    end do
    quadrature = quadrature / sum(quadrature)
    other_diffusion_norm = sqrt(sum(other_diffusion**2*spread(quadrature,1,r)))
    other_scalar_diffusion_norm = sqrt(sum(other_scalar_diffusion**2*spread(quadrature,1,r)))
    do i = 1, nt
       xw(:,i) = sqrt(quadrature(i))*coefficients(f_indices,i)
       cw(:,i) = sqrt(quadrature(i))*targets(f_indices,i)
    end do
    lwork = -1
    allocate(work(1))
    call dgesvd('A','S',rf,nt,xw,rf,singular,u,rf,vt,rf,work,lwork,info)
    if (info /= 0 .or. .not. ieee_is_finite(work(1))) call neko_error( &
         'spatial POD closure SVD workspace query failed')
    lwork = max(1, ceiling(work(1)))
    deallocate(work); allocate(work(lwork))
    call dgesvd('A','S',rf,nt,xw,rf,singular,u,rf,vt,rf,work,lwork,info)
    if (info /= 0) call neko_error('spatial POD closure weighted SVD failed')
    relative_cutoff = this%spatial_closure_relative_cutoff
    if (relative_cutoff == 0.0_rp) relative_cutoff = epsilon(1.0_rp)*real(max(rf,nt),rp)
    sigma_max = singular(1); cutoff = relative_cutoff*sigma_max
    retained = count(singular > cutoff)
    if (retained < 1) call neko_error('spatial POD closure coefficient matrix has zero rank')
    condition = singular(1)/singular(retained)
    allocate(operator(r,r),temp(rf)); operator = 0.0_rp
    do k = 1, retained
       temp = matmul(cw,vt(k,:))/singular(k)
       do j = 1, rf
          operator(f_indices,f_indices(j)) = &
               operator(f_indices,f_indices(j)) + temp*u(j,k)
       end do
    end do
    allocate(predicted(r,nt),residual(r,nt))
    predicted = matmul(operator,coefficients)
    residual = targets-predicted
    norm_res = sqrt(sum(residual**2*spread(quadrature,1,r)))
    norm_target = sqrt(sum(targets**2*spread(quadrature,1,r)))
    relative_residual = norm_res
    if (norm_target > 0.0_rp) relative_residual = norm_res/norm_target
    allocate(symmetric(r,r),antisymmetric(r,r),eigenvalues(r))
    symmetric = 0.5_rp*(operator+transpose(operator))
    antisymmetric = 0.5_rp*(operator-transpose(operator))
    anti_norm = sqrt(sum(antisymmetric**2))
    ! Compare the fitted symmetric operator to molecular diffusion before
    ! DSYEV overwrites its input matrix with eigenvectors.
    norm_a = sqrt(sum(symmetric**2))
    norm_d = sqrt(sum((0.5_rp*(diffusion%x+transpose(diffusion%x)))**2))
    dot_ad = sum(symmetric*0.5_rp*(diffusion%x+transpose(diffusion%x)))
    cosine = 0.0_rp; scale = 0.0_rp
    if (norm_a*norm_d > 0.0_rp) cosine = dot_ad/(norm_a*norm_d)
    if (norm_d > 0.0_rp) scale = dot_ad/(norm_d*norm_d)
    allocate(eigen_work(max(1,3*r-1)))
    call dsyev('N','U',r,symmetric,r,eigenvalues,eigen_work,size(eigen_work),info)
    if (info /= 0) call neko_error('spatial POD closure symmetric eigensolve failed')
    actual_energy = 0.0_rp; predicted_energy = 0.0_rp
    do i = 1, nt
       actual_energy = actual_energy + quadrature(i)* &
            dot_product(coefficients(:,i),targets(:,i))
       predicted_energy = predicted_energy + quadrature(i)* &
            dot_product(coefficients(:,i),predicted(:,i))
    end do
    ! Store the exact residual-form contribution added to the forward linear
    ! operator. The F:A/F:E projected adjoint uses this C directly in
    ! B^T H_F^{-1} C H_F^{-1} B.
    call this%spatial_closure_operator%init(r,r)
    this%spatial_closure_operator%x = operator
    linear%x = linear%x+operator
    write(message,'(A,I0,A,I0)') 'Retained SVD rank : ',retained,' / ',rf
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Fit condition     : ',condition
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Relative residual : ',relative_residual
    call neko_log%message(trim(message))
    outer_id = max(0,this%output_outer_iteration)
    write(filename,'("rom_spatial_closure_outer_",I4.4,".csv")') outer_id
    if (pe_rank == 0) then
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
    if (ierr == 0) then
       write(unit,'(A)') 'record,index,value'
       write(unit,'(A,I0)') 'sample_count,0,',nt
       write(unit,'(A,I0)') 'coefficient_rank,0,',rf
       write(unit,'(A,I0)') 'rom_rank,0,',r
       write(unit,'(A,I0)') 'retained_svd_rank,0,',retained
       write(unit,'(A,ES24.16)') 'relative_cutoff,0,',relative_cutoff
       write(unit,'(A,ES24.16)') 'absolute_cutoff,0,',cutoff
       write(unit,'(A,ES24.16)') 'retained_condition_number,0,',condition
       write(unit,'(A,ES24.16)') 'weighted_residual_norm,0,',norm_res
       write(unit,'(A,ES24.16)') 'relative_residual,0,',relative_residual
       write(unit,'(A,ES24.16)') 'omitted_molecular_velocity_diffusion_residual_norm,0,', &
            other_diffusion_norm
       write(unit,'(A,ES24.16)') 'omitted_molecular_scalar_diffusion_residual_norm,0,', &
            other_scalar_diffusion_norm
       write(unit,'(A,ES24.16)') 'antisymmetric_frobenius_norm,0,',anti_norm
       write(unit,'(A,ES24.16)') 'energy_transfer_actual,0,',actual_energy
       write(unit,'(A,ES24.16)') 'energy_transfer_predicted,0,',predicted_energy
       write(unit,'(A,ES24.16)') 'diffusion_similarity_cosine,0,',cosine
       write(unit,'(A,ES24.16)') 'diffusion_similarity_scale,0,',scale
       do i = 1, rf
          write(unit,'(A,I0,A,ES24.16)') 'singular_value,',i,',',singular(i)
       end do
       do i = 1, r
          write(unit,'(A,I0,A,ES24.16)') 'symmetric_eigenvalue,',i,',',eigenvalues(i)
       end do
       close(unit)
    else
       call neko_error('could not write spatial POD closure diagnostics')
    end if
    write(a_filename,'("rom_spatial_closure_A_outer_",I4.4,".csv")') outer_id
    open(newunit=a_unit,file=trim(a_filename),status='replace',action='write',iostat=ierr)
    if (ierr == 0) then
       write(a_unit,'(A)') 'row,column,value'
       do i = 1, r
          do j = 1, r
             write(a_unit,'(I0,A,I0,A,ES24.16)') i,',',j,',',operator(i,j)
          end do
       end do
       close(a_unit)
    else
       call neko_error('could not write spatial POD closure matrix')
    end if
    ! Export projected training coefficients and spatial targets before mass inversion.
    write(filename,'("rom_spatial_closure_samples_outer_",I4.4,".csv")') outer_id
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
    if (ierr /= 0) call neko_error('could not write spatial POD closure samples')
    write(unit,'(A)',advance='no') 'time,weight'
    do j = 1, r
       write(unit,'(A,I0)',advance='no') ',a_',j
    end do
    do j = 1, r
       write(unit,'(A,I0)',advance='no') ',C_',j
    end do
    do j = 1, r
       write(unit,'(A,I0)',advance='no') ',R_',j
    end do
    write(unit,'(A)') ''
    do i = 1, nt
       write(unit,'(ES24.16,A,ES24.16)',advance='no') times(i),',',quadrature(i)
       do j = 1, r
          write(unit,'(A,ES24.16)',advance='no') ',',coefficients(j,i)
       end do
       do j = 1, r
          write(unit,'(A,ES24.16)',advance='no') ',',targets(j,i)
       end do
       do j = 1, r
          write(unit,'(A,ES24.16)',advance='no') ',',residual(j,i)
       end do
       write(unit,'(A)') ''
    end do
    close(unit)
    end if
    deallocate(quadrature,xw,cw,singular,u,vt,work,eigen_work,operator,temp,predicted, &
         residual,symmetric,antisymmetric,eigenvalues)
  end subroutine rom_problem_fit_spatial_matrix

  !> Differentiate a GLL vector using the same physical-gradient path as
  !! ordinary fixed-basis Galerkin assembly (not the weighted GL opgrad).
  subroutine rom_spatial_gll_gradient(coef, state, gradient_x, gradient_y, gradient_z)
    type(coef_t), intent(in) :: coef
    type(vector_t), target, intent(in) :: state
    type(vector_t), target, intent(inout) :: gradient_x, gradient_y, gradient_z
    real(kind=rp), pointer, contiguous :: u(:,:,:,:), gx(:,:,:,:), gy(:,:,:,:), gz(:,:,:,:)
    integer :: lx, ly, lz, nel
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call grad(gradient_x%x_d,gradient_y%x_d,gradient_z%x_d,state%x_d,coef)
    else
       ! grad's host interface expects the rank-four element layout.
       ! Remap the vectors without allocating/copying a field.
       lx = coef%Xh%lx; ly = coef%Xh%ly; lz = coef%Xh%lz; nel = coef%msh%nelv
       u(1:lx,1:ly,1:lz,1:nel) => state%x
       gx(1:lx,1:ly,1:lz,1:nel) => gradient_x%x
       gy(1:lx,1:ly,1:lz,1:nel) => gradient_y%x
       gz(1:lx,1:ly,1:lz,1:nel) => gradient_z%x
       call grad(gx,gy,gz,u,coef)
    end if
  end subroutine rom_spatial_gll_gradient

  !> Fit the same spatial truncation target as the mixed-rank tensor, but
  !! evaluate it directly at the available POD timestamps. The existing
  !! GL grid/test modes and the already assembled low-order linear and
  !! quadratic operators are reused. Only one reconstructed spatial state
  !! and a bounded block of modes for the linear diagnostics are needed.
  subroutine rom_problem_fit_spatial_closure(this, simulation, trial_mass, linear, diffusion, low_q)
    class(rom_problem_t), target, intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(matrix_t), intent(in) :: trial_mass, diffusion, low_q(:)
    type(matrix_t), intent(inout) :: linear
    type(rom_snapshot_projector_t) :: projector
    type(matrix_t) :: block_overlap, block_diffusion, block_scalar_diffusion, low_scalar_diffusion
    type(vector_t) :: block_scalar_lift, low_scalar_lift
    type(vector_t), allocatable :: high_velocity(:,:), high_gradients(:,:,:)
    type(vector_t), allocatable :: high_scalar(:), high_scalar_gradients(:,:)
    type(vector_t), target :: snapshot_velocity(3), gl_velocity(3), snapshot_scalar, gl_scalar
    type(vector_t) :: snapshot_gradients(3,3), snapshot_scalar_gradients(3)
    type(vector_t), pointer :: state_velocity(:), state_scalar, state_weights
    type(vector_t), pointer :: test_velocity(:,:), test_scalar(:)
    real(kind=rp), allocatable :: times(:), high_coefficients(:,:), overlap(:,:), selector(:)
    real(kind=rp), allocatable :: reduced_coefficients(:,:), targets(:,:), system(:,:)
    real(kind=rp), allocatable :: high_diffusion(:,:), high_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: other_diffusion(:,:), other_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: lift_convection(:), high_convection(:)
    integer, allocatable :: pivots(:)
    integer, parameter :: block_capacity = 4
    integer :: n, nf, m, r, nt, mode, c, i, k, info, base, b, elem, n_eval, capacity
    logical :: has_scalar
    real(kind=rp) :: started, linear_done, samples_done
    character(len=256) :: message

    if (.not. this%spatial_closure_enabled) return
    if (.not. allocated(simulation%state_recover)) call neko_error( &
         'spatial POD closure requires ordinary POD state recovery')
    started = real(MPI_WTIME(),rp)
    nf = 3
    if (this%has_scalar) nf = 4
    select type (recovery => simulation%state_recover)
    type is (POD_state_recover_t)
    call recovery%get_spatial_pod_reference(times=times,coefficients=high_coefficients,has_scalar=has_scalar)
    if (has_scalar .neqv. this%has_scalar) call neko_error( &
         'spatial POD closure reference scalar state does not match the ROM')
    n = simulation%fluid%u%dof%size()
    m = size(high_coefficients,2); nt = size(times); r = this%basis%n_modes
    if (size(high_coefficients,1) /= nt .or. m < 1 .or. nt < r .or. &
         size(this%velocity_modes,2) /= r .or. size(low_q) /= r) &
         call neko_error('spatial POD closure reference and retained basis dimensions are inconsistent')
    if (has_scalar) then
       if (size(this%scalar_modes) /= r) call neko_error('spatial POD closure scalar trial rank mismatch')
    end if
    if (any(.not. ieee_is_finite(times)) .or. any(times(2:nt) <= times(1:nt-1))) &
         call neko_error('spatial POD closure reference times must increase strictly')
    if (any(.not. ieee_is_finite(high_coefficients))) call neko_error('nonfinite spatial POD coefficients')
    call neko_log%section('Spatial closure')
    call neko_log%message('Method            : Direct snapshot evaluation')
    write(message,'(A,I0)') 'Recovery modes    : ',m
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Reference samples : ',nt
    call neko_log%message(trim(message))

    allocate(overlap(r,m), high_diffusion(r,m), high_scalar_diffusion(r,m),selector(m))
    high_scalar_diffusion = 0.0_rp; selector = 0.0_rp
    capacity = min(block_capacity,m)
    allocate(high_velocity(3,capacity),high_gradients(3,capacity,3), &
         high_scalar(capacity),high_scalar_gradients(capacity,3))
    do mode = 1, capacity
       do c = 1, 3
          call high_velocity(c,mode)%init(n)
          do i = 1, 3
             call high_gradients(c,mode,i)%init(n)
          end do
       end do
       if (has_scalar) then
          call high_scalar(mode)%init(n)
          do i = 1, 3
             call high_scalar_gradients(mode,i)%init(n)
          end do
       end if
    end do

    ! Mass projection and omitted linear diffusion diagnostics only scale
    ! with the recovery rank. Keep the work vectors allocated across blocks.
    ! Shared affine-lift diffusion cancels in the high-minus-low difference.
    do base = 1, m, capacity
       b = min(capacity,m-base+1)
       do mode = 1, b
          selector(base+mode-1) = 1.0_rp
          if (has_scalar) then
             call recovery%combine_spatial_pod_modes(selector,high_velocity(:,mode),high_scalar(mode))
          else
             call recovery%combine_spatial_pod_modes(selector,high_velocity(:,mode))
          end if
          selector(base+mode-1) = 0.0_rp
          do c = 1, 3
             call rom_spatial_gll_gradient(simulation%fluid%c_Xh,high_velocity(c,mode), &
                  high_gradients(c,mode,1),high_gradients(c,mode,2),high_gradients(c,mode,3))
          end do
          if (has_scalar) call rom_spatial_gll_gradient(simulation%scalars%scalar_fields(1)%scalar%c_Xh, &
               high_scalar(mode),high_scalar_gradients(mode,1), &
               high_scalar_gradients(mode,2),high_scalar_gradients(mode,3))
       end do
       if (has_scalar) then
          call rom_assemble_cross_mass(this%weights,high_velocity(:,1:b),this%velocity_modes, &
               block_overlap,scalar_trial_modes=high_scalar(1:b), &
               scalar_test_modes=this%scalar_modes,scalar_weight=this%scalar_metric_weight)
       else
          call rom_assemble_cross_mass(this%weights,high_velocity(:,1:b),this%velocity_modes,block_overlap)
       end if
       overlap(:,base:base+b-1) = block_overlap%x
       call rom_assemble_diffusion_petrov(this%weights,this%viscosity/this%density, &
            this%velocity_gradients,high_gradients(:,1:b,:),block_diffusion)
       high_diffusion(:,base:base+b-1) = block_diffusion%x
       if (has_scalar) then
          call rom_assemble_scalar_diffusion_petrov(this%weights,this%scalar_metric_weight, &
               this%scalar_diffusivity,this%scalar_gradients,high_scalar_gradients(1:b,:), &
               this%scalar_lift_gradients,block_scalar_diffusion,block_scalar_lift)
          high_scalar_diffusion(:,base:base+b-1) = block_scalar_diffusion%x
          call block_scalar_diffusion%free(); call block_scalar_lift%free()
       end if
       call block_overlap%free(); call block_diffusion%free()
    end do
    do mode = 1, capacity
       do c = 1, 3
          call high_velocity(c,mode)%free()
          do i = 1, 3
             call high_gradients(c,mode,i)%free()
          end do
       end do
       if (has_scalar) then
          call high_scalar(mode)%free()
          do i = 1, 3
             call high_scalar_gradients(mode,i)%free()
          end do
       end if
    end do
    deallocate(high_velocity,high_gradients,high_scalar,high_scalar_gradients)

    allocate(reduced_coefficients(r,nt),system(r,r),pivots(r),targets(r,nt), &
         other_diffusion(r,nt),other_scalar_diffusion(r,nt),lift_convection(r),high_convection(r))
    reduced_coefficients = matmul(overlap,transpose(high_coefficients))
    system = trial_mass%x
    call dgesv(r,nt,system,r,pivots,reduced_coefficients,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reduced_coefficients))) call neko_error( &
         'spatial POD closure retained-coordinate mass projection failed')
    other_diffusion = matmul(high_diffusion,transpose(high_coefficients))- &
         matmul(diffusion%x,reduced_coefficients)
    other_scalar_diffusion = 0.0_rp
    if (has_scalar) then
       call rom_assemble_scalar_diffusion_petrov(this%weights,this%scalar_metric_weight, &
            this%scalar_diffusivity,this%scalar_gradients,this%scalar_gradients, &
            this%scalar_lift_gradients,low_scalar_diffusion,low_scalar_lift)
       other_scalar_diffusion = matmul(high_scalar_diffusion,transpose(high_coefficients))- &
            matmul(low_scalar_diffusion%x,reduced_coefficients)
       ! The supplied implicit diffusion includes the scalar block. Remove
       ! that block from the velocity-only diagnostic (neither enters the fit).
       other_diffusion = other_diffusion+matmul(low_scalar_diffusion%x,reduced_coefficients)
       call low_scalar_diffusion%free(); call low_scalar_lift%free()
    end if
    linear_done = real(MPI_WTIME(),rp)

    ! Reuse the ordinary ROM GL grid. No per-block GL initialisations,
    ! high-rank tensor, or duplicate low-rank nonlinear assembly.
    elem = simulation%fluid%c_Xh%msh%nelv
    if (this%dealias) then
       if (.not. this%convection_gl%initialized) call neko_error('spatial closure GL workspace not initialised')
       state_weights => this%convection_gl%weights
       test_velocity => this%convection_gl%velocity_modes
       if (has_scalar) test_scalar => this%convection_gl%scalar_modes
       state_velocity => gl_velocity
       if (has_scalar) state_scalar => gl_scalar
    else
       state_weights => this%weights
       test_velocity => this%velocity_modes
       if (has_scalar) test_scalar => this%scalar_modes
       state_velocity => snapshot_velocity
       if (has_scalar) state_scalar => snapshot_scalar
    end if
    n_eval = state_weights%size()
    do c = 1, 3
       call snapshot_velocity(c)%init(n)
       if (this%dealias) call gl_velocity(c)%init(n_eval)
       do i = 1, 3
          call snapshot_gradients(c,i)%init(n_eval)
       end do
    end do
    if (has_scalar) then
       call snapshot_scalar%init(n)
       if (this%dealias) call gl_scalar%init(n_eval)
       do i = 1, 3
          call snapshot_scalar_gradients(i)%init(n_eval)
       end do
       call projector%init(test_velocity,test_scalar)
    else
       call projector%init(test_velocity)
    end if

    ! The low-order constant also contains diffusion of the lift. Evaluate
    ! only the common convective lift constant once, and subtract it along
    ! with the already available low-order convection L and Q.
    if (this%dealias) then
       if (has_scalar) then
          call projector%evaluate(state_weights,this%convection_gl%lift_velocity, &
               this%convection_gl%lift_gradients,test_velocity,lift_convection, &
               this%scalar_metric_weight,this%convection_gl%scalar_lift_gradients,test_scalar)
       else
          call projector%evaluate(state_weights,this%convection_gl%lift_velocity, &
               this%convection_gl%lift_gradients,test_velocity,lift_convection)
       end if
    else
       if (has_scalar) then
          call projector%evaluate(state_weights,this%lift_velocity,this%lift_gradients, &
               test_velocity,lift_convection,this%scalar_metric_weight,this%scalar_lift_gradients,test_scalar)
       else
          call projector%evaluate(state_weights,this%lift_velocity,this%lift_gradients,test_velocity,lift_convection)
       end if
    end if
    do k = 1, nt
       if (has_scalar) then
          call recovery%combine_spatial_pod_modes(high_coefficients(k,:),snapshot_velocity,snapshot_scalar)
          call vector_add2(snapshot_scalar,this%scalar_lift)
       else
          call recovery%combine_spatial_pod_modes(high_coefficients(k,:),snapshot_velocity)
       end if
       do c = 1, 3
          call vector_add2(snapshot_velocity(c),this%lift_velocity(c))
          if (this%dealias) then
             call this%convection_gl%adv%GLL_to_GL%map(gl_velocity(c)%x,snapshot_velocity(c)%x, &
                  elem,this%convection_gl%adv%Xh_GL)
             call opgrad(snapshot_gradients(c,1)%x,snapshot_gradients(c,2)%x,snapshot_gradients(c,3)%x, &
                  gl_velocity(c)%x,this%convection_gl%adv%coef_GL)
          else
             call rom_spatial_gll_gradient(simulation%fluid%c_Xh,snapshot_velocity(c), &
                  snapshot_gradients(c,1),snapshot_gradients(c,2),snapshot_gradients(c,3))
          end if
       end do
       if (has_scalar) then
          if (this%dealias) then
             call this%convection_gl%adv%GLL_to_GL%map(gl_scalar%x,snapshot_scalar%x,elem,this%convection_gl%adv%Xh_GL)
             call opgrad(snapshot_scalar_gradients(1)%x,snapshot_scalar_gradients(2)%x, &
                  snapshot_scalar_gradients(3)%x,gl_scalar%x,this%convection_gl%adv%coef_GL)
          else
             call rom_spatial_gll_gradient(simulation%scalars%scalar_fields(1)%scalar%c_Xh,snapshot_scalar, &
                  snapshot_scalar_gradients(1),snapshot_scalar_gradients(2),snapshot_scalar_gradients(3))
          end if
          call projector%evaluate(state_weights,state_velocity,snapshot_gradients,test_velocity,high_convection, &
               this%scalar_metric_weight,snapshot_scalar_gradients,test_scalar)
       else
          call projector%evaluate(state_weights,state_velocity,snapshot_gradients,test_velocity,high_convection)
       end if
       targets(:,k) = high_convection-lift_convection-matmul(linear%x,reduced_coefficients(:,k))
       do i = 1, r
          targets(i,k) = targets(i,k)-dot_product(reduced_coefficients(:,k), &
               matmul(low_q(i)%x,reduced_coefficients(:,k)))
       end do
    end do
    samples_done = real(MPI_WTIME(),rp)
    if (any(.not. ieee_is_finite(targets))) call neko_error('nonfinite spatial closure targets')
    call rom_problem_fit_spatial_matrix(this,times,reduced_coefficients,targets, &
         diffusion,linear,other_diffusion,other_scalar_diffusion)
    write(message,'(A,F12.4)') 'Projection (s)    : ',linear_done-started
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Snapshots (s)     : ',samples_done-linear_done
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Fit/export (s)    : ',real(MPI_WTIME(),rp)-samples_done
    call neko_log%message(trim(message))
    call neko_log%end_section()
    call projector%free()
    nullify(state_velocity,state_scalar,state_weights,test_velocity,test_scalar)
    do c = 1, 3
       call snapshot_velocity(c)%free()
       if (this%dealias) call gl_velocity(c)%free()
       do i = 1, 3
          call snapshot_gradients(c,i)%free()
       end do
    end do
    if (has_scalar) then
       call snapshot_scalar%free()
       if (this%dealias) call gl_scalar%free()
       do i = 1, 3
          call snapshot_scalar_gradients(i)%free()
       end do
    end if
    class default
       call neko_error('spatial POD closure requires ordinary instantaneous POD data')
    end select
  end subroutine rom_problem_fit_spatial_closure

  !> Project the forward residual closure into an independent test family.
  !! With B=V^T M T and H_F=V^T M V, this gives
  !! C_A=B^T H_F^{-1} C H_F^{-1} B. The discrete adjoint routine
  !! transposes the resulting residual operator itself.
  subroutine rom_problem_project_adjoint_residual_operator(this, trial_mass, &
       residual_operator, adjoint_linear)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t), intent(in) :: trial_mass
    real(kind=rp), intent(in) :: residual_operator(:,:)
    type(matrix_t), intent(inout) :: adjoint_linear
    type(matrix_t) :: overlap
    real(kind=rp), allocatable :: h(:,:), x(:,:), y(:,:), closure_x(:,:)
    integer, allocatable :: pivots(:)
    integer :: r, e, info

    if (.not. this%forward_constrained_enriched) call neko_error( &
         'projected residual closure requires an F:A or F:E reduced system')
    r = trial_mass%get_nrows()
    e = size(this%test_velocity_modes,2)
    if (r < 1 .or. e < 1 .or. trial_mass%get_ncols() /= r .or. &
         any(shape(residual_operator) /= [r,r]) .or. &
         any(.not. ieee_is_finite(residual_operator)) .or. &
         adjoint_linear%get_nrows() /= e .or. adjoint_linear%get_ncols() /= e) &
         call neko_error('projected residual closure received inconsistent operator dimensions')
    if (this%has_scalar) then
       if (size(this%test_scalar_modes) /= e .or. size(this%scalar_modes) /= r) &
            call neko_error('projected residual closure scalar family ranks are inconsistent')
    end if

    ! rom_assemble_cross_mass returns test-by-trial, hence this orientation is
    ! B=V^T M T (r-by-e), with the coupled scalar mass included when present.
    if (this%has_scalar) then
       call rom_assemble_cross_mass(this%weights,this%test_velocity_modes, &
            this%velocity_modes,overlap,scalar_trial_modes=this%test_scalar_modes, &
            scalar_test_modes=this%scalar_modes,scalar_weight=this%scalar_metric_weight)
    else
       call rom_assemble_cross_mass(this%weights,this%test_velocity_modes, &
            this%velocity_modes,overlap)
    end if
    if (overlap%get_nrows() /= r .or. overlap%get_ncols() /= e) &
         call neko_error('projected residual closure cross-mass orientation is invalid')

    allocate(h(r,r),x(r,e),y(r,e),closure_x(r,e),pivots(r))
    h = trial_mass%x
    x = overlap%x
    call dgesv(r,e,h,r,pivots,x,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(x))) call neko_error( &
         'projected residual closure forward mass solve failed')
    closure_x = matmul(residual_operator,x)
    h = trial_mass%x
    y = closure_x
    call dgesv(r,e,h,r,pivots,y,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(y))) call neko_error( &
         'projected residual closure second forward mass solve failed')
    adjoint_linear%x = adjoint_linear%x+matmul(transpose(overlap%x),y)
    call overlap%free()
    deallocate(h,x,y,closure_x,pivots)
  end subroutine rom_problem_project_adjoint_residual_operator

  !> Fit the ordinary POD trajectory defect, once per frozen ROM basis/design.
  !! Uses the existing retained forward recovery modes and their time coefficients.
  !! This does not evaluate missing spatial interactions or use a high-rank POD.
  subroutine rom_problem_fit_memory(this, constant, linear, implicit_linear)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(in) :: constant
    type(matrix_t), intent(in) :: linear, implicit_linear
    real(kind=rp), allocatable :: times(:), reference(:,:), system(:,:), singular(:)
    real(kind=rp), allocatable :: fit_times(:), fit_reference(:,:), target(:,:), predicted(:,:)
    integer, allocatable :: pivots(:), indices(:)
    integer :: r, rf, nt, info, i, j, unit, ios, retained
    real(kind=rp) :: rel_error, timer
    character(len=256) :: message, filename

    timer = real(MPI_WTIME(),rp)
    r = this%mass%get_nrows()
    if (.not. allocated(this%forward_family_indices)) &
         call neko_error('memory closure requires forward-family indices')
    indices = this%forward_family_indices
    rf = size(indices)
    if (.not. allocated(this%simulation%state_recover)) &
         call neko_error('memory closure requires ordinary POD state recovery')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call this%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
    select type (recovery => this%simulation%state_recover)
    type is (POD_state_recover_t)
       ! The mode count in the received reference must equal the forward ROM
       ! family rank. There is no reason to retain or stream extra modes here.
       call recovery%project_rom_reference(this%basis%modes%x, this%weights%x, &
            this%scalar_metric_weight, this%lift, times, reference, expected_rank=rf)
    class default
       call neko_error('memory closure requires ordinary streamed POD state recovery')
    end select
    nt = size(times)
    allocate(system(r,r), pivots(r))
    system = this%trial_mass%x
    call dgesv(r, nt, system, r, pivots, reference, r, info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reference)) .or. &
         any(.not. ieee_is_finite(times))) call neko_error('invalid memory closure reference projection')
    call rom_problem_fit_memory_dense(this%mass%x, constant%x, linear%x, &
         implicit_linear%x, this%quadratic, this%initial_state%x, &
         this%dt, this%n_steps, times, reference, indices, this%memory_closure_tau, &
         this%memory_closure_relative_ridge, this%memory_closure_use_history, &
         this%memory_A, this%memory_D, &
         singular, retained, rel_error, fit_times, fit_reference, target, predicted)
    if (this%memory_closure_use_history) then
       call neko_log%section('Memory closure')
    else
       call neko_log%section('Temporal linear closure')
    end if
    write(message,'(A,I0)') 'Reference samples : ',nt
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Fit samples       : ',size(fit_times)-1
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Memory variables  : ',merge(rf,0,this%memory_closure_use_history)
    call neko_log%message(trim(message))
    write(message,'(A,I0,A,I0)') 'Feature rank      : ',retained,' / ',size(singular)
    call neko_log%message(trim(message))
    if (this%memory_closure_use_history) then
       write(message,'(A,ES13.5)') 'Memory timescale  : ',this%memory_closure_tau
       call neko_log%message(trim(message))
    end if
    write(message,'(A,ES13.5)') 'Relative ridge    : ',this%memory_closure_relative_ridge
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Relative residual : ',rel_error
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Fit setup (s)     : ',real(MPI_WTIME(),rp)-timer
    call neko_log%message(trim(message))
    call neko_log%end_section()
    if (pe_rank /= 0) return
    write(filename,'("rom_memory_fit_outer_",I4.4,".csv")') max(0,this%output_outer_iteration)
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not write memory fit diagnostics')
    write(unit,'(A)') 'record,index,value'
    write(unit,'(A,I0)') 'sample_count,0,',size(fit_times)-1
    write(unit,'(A,I0)') 'feature_rank,0,',retained
    write(unit,'(A,I0)') 'use_history,0,',merge(1,0,this%memory_closure_use_history)
    if (this%memory_closure_use_history) &
         write(unit,'(A,ES27.16E3)') 'tau,0,',this%memory_closure_tau
    write(unit,'(A,ES27.16E3)') 'relative_ridge,0,',this%memory_closure_relative_ridge
    write(unit,'(A,ES27.16E3)') 'relative_residual,0,',rel_error
    do i=1,size(singular)
       write(unit,'(A,I0,A,ES27.16E3)') 'singular,',i,',',singular(i)
    end do
    close(unit)
    write(filename,'("rom_memory_A_outer_",I4.4,".csv")') max(0,this%output_outer_iteration)
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not write memory A')
    do i=1,r
       write(unit,'(*(ES27.16E3,:,","))') this%memory_A(i,:)
    end do
    close(unit)
    write(filename,'("rom_memory_D_outer_",I4.4,".csv")') max(0,this%output_outer_iteration)
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not write memory D')
    do i=1,r
       write(unit,'(*(ES27.16E3,:,","))') this%memory_D(i,:)
    end do
    close(unit)
    if (this%export_reduced_system) then
       write(filename,'("rom_memory_reference_outer_",I4.4,".csv")') max(0,this%output_outer_iteration)
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not write memory reference')
       write(unit,'(A)',advance='no') 't'
       do i=1,r
          write(unit,'(A,I0)',advance='no') ',a',i
       end do
       write(unit,'(A)') ''
       do j=1,size(fit_times)
          write(unit,'(*(ES27.16E3,:,","))') fit_times(j)+this%time_start,fit_reference(:,j)
       end do
       close(unit)
       write(filename,'("rom_memory_samples_outer_",I4.4,".csv")') max(0,this%output_outer_iteration)
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not write memory residual samples')
       write(unit,'(A)',advance='no') 't'
       do i=1,rf
          write(unit,'(A,I0)',advance='no') ',target_',indices(i)
       end do
       do i=1,rf
          write(unit,'(A,I0)',advance='no') ',fit_',indices(i)
       end do
       write(unit,'(A)') ''
       do j=1,size(target,2)
          write(unit,'(*(ES27.16E3,:,","))') fit_times(j)+this%time_start,target(:,j),predicted(:,j)
       end do
       close(unit)
    end if
  end subroutine rom_problem_fit_memory

  !> Dense, mesh-independent regression for the exact existing IMEX BDF1 map.
  !! Interpolate sampled POD coefficients to ROM steps, without extrapolating.
  !! K*a_next-M*a = dt*(b+L*a+Q(a,a)+A*a+D*(z-S*a)).
  !! Without history, regress only on S*a and do not evolve z.
  !! In E:E only the forward residual rows and forward state columns are fitted.
  !! Unresolved adjoint-family dynamics must not be inferred from forward data.
  subroutine rom_problem_fit_memory_dense(mass, constant, linear, implicit_linear, &
       quadratic, initial, dt, n_steps, times, reference, indices, tau, ridge, use_history, &
       a_fit, d_fit, singular, retained, rel_error, fit_times, fit_reference, target, predicted)
    real(kind=rp), intent(in) :: mass(:,:), constant(:), linear(:,:), implicit_linear(:,:)
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: initial(:), dt, times(:), reference(:,:), tau, ridge
    integer, intent(in) :: n_steps, indices(:)
    logical, intent(in) :: use_history
    real(kind=rp), allocatable, intent(out) :: a_fit(:,:), d_fit(:,:), singular(:)
    real(kind=rp), allocatable, intent(out) :: fit_times(:), fit_reference(:,:), target(:,:), predicted(:,:)
    integer, intent(out) :: retained
    real(kind=rp), intent(out) :: rel_error
    real(kind=rp), allocatable :: x(:,:), x_svd(:,:), u(:,:), vt(:,:), work(:)
    real(kind=rp), allocatable :: z(:), residual(:), defect(:), step_matrix(:,:), fitted(:,:), coeff(:)
    real(kind=rp) :: alpha, beta, t, frac, tol, sigma, factor, denominator
    integer :: r, rf, nf, nt, ns, k, i, j, q, info, lwork

    r=size(constant); rf=size(indices); nf=merge(2*rf,rf,use_history); nt=size(times)
    if (r<1 .or. rf<1 .or. nt<2 .or. n_steps<1 .or. dt<=0.0_rp .or. &
         .not. ieee_is_finite(ridge) .or. ridge<0.0_rp .or. &
         any(indices<1) .or. any(indices>r) .or. &
         any(shape(reference)/=[r,nt])) call neko_error('invalid memory regression dimensions')
    if (use_history) then
       if (.not. ieee_is_finite(tau) .or. tau<=0.0_rp) &
            call neko_error('invalid memory regression timescale')
    end if
    do i=1,rf
       if (count(indices==indices(i))/=1) call neko_error('duplicate memory regression index')
    end do
    if (any(times(2:nt)<=times(1:nt-1))) call neko_error('memory reference times must increase')
    ! Recovery times are elapsed physical times; the initial snapshot is sent at t=0.
    tol=max(100.0_rp*epsilon(1.0_rp)*max(1.0_rp,abs(times(nt))),1.0e-6_rp*dt)
    if (abs(times(1))>tol) call neko_error('memory fit requires an initial POD snapshot at t=0')
    ns=min(n_steps,int((times(nt)+tol)/dt))
    if (ns<nf .or. nt<nf+1) call neko_error('insufficient POD samples for memory regression')
    allocate(fit_times(ns+1),fit_reference(r,ns+1),target(rf,ns),predicted(rf,ns))
    allocate(x(nf,ns),x_svd(nf,ns),u(nf,nf),vt(nf,ns),singular(nf),work(1))
    allocate(residual(r),defect(r),step_matrix(r,r),fitted(rf,nf),coeff(rf))
    if (use_history) then
       allocate(z(rf))
       alpha=tau/(tau+dt); beta=dt/(tau+dt)
       z=initial(indices)
    end if
    ! Reproduce runtime initialisation even if projection introduces tiny roundoff.
    fit_times(1)=0.0_rp; fit_reference(:,1)=initial
    j=1
    do k=2,ns+1
       t=real(k-1,rp)*dt
       do while (j<nt-1)
          if (times(j+1)>=t) exit
          j=j+1
       end do
       frac=max(0.0_rp,min(1.0_rp,(t-times(j))/(times(j+1)-times(j))))
       fit_times(k)=t
       fit_reference(:,k)=(1.0_rp-frac)*reference(:,j)+frac*reference(:,j+1)
    end do
    step_matrix=mass-dt*implicit_linear
    do k=1,ns
       x(1:rf,k)=fit_reference(indices,k)
       if (use_history) x(rf+1:nf,k)=z-fit_reference(indices,k)
       residual=constant+matmul(linear,fit_reference(:,k))
       do i=1,r
          residual(i)=residual(i)+dot_product(fit_reference(:,k), &
               matmul(quadratic(i)%x,fit_reference(:,k)))
       end do
       defect=(matmul(step_matrix,fit_reference(:,k+1))- &
            matmul(mass,fit_reference(:,k)))/dt-residual
       target(:,k)=defect(indices)
       if (use_history) z=alpha*z+beta*fit_reference(indices,k+1)
    end do
    if (any(.not. ieee_is_finite(x)) .or. any(.not. ieee_is_finite(target))) &
         call neko_error('non-finite memory training data')
    x_svd=x
    lwork=-1
    call dgesvd('A','S',nf,ns,x_svd,nf,singular,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. .not. ieee_is_finite(work(1))) call neko_error('memory SVD query failed')
    lwork=max(1,ceiling(work(1)))
    deallocate(work); allocate(work(lwork))
    x_svd=x
    call dgesvd('A','S',nf,ns,x_svd,nf,singular,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. any(.not. ieee_is_finite(singular))) call neko_error('memory SVD failed')
    sigma=singular(1)
    if (sigma<=tiny(1.0_rp)) call neko_error('zero memory feature rank')
    tol=epsilon(1.0_rp)*real(max(nf,ns),rp)*sigma
    retained=count(singular>tol)
    fitted=0.0_rp
    do q=1,retained
       ! Tikhonov filter: sigma_i/(sigma_i^2+(ridge*sigma_max)^2).
       factor=(singular(q)/sigma)/((singular(q)/sigma)**2+ridge**2)/sigma
       coeff=factor*matmul(target,vt(q,:))
       do j=1,nf
          fitted(:,j)=fitted(:,j)+coeff*u(j,q)
       end do
    end do
    allocate(a_fit(r,r),d_fit(r,rf)); a_fit=0.0_rp; d_fit=0.0_rp
    do j=1,rf
       a_fit(indices,indices(j))=fitted(:,j)
       if (use_history) d_fit(indices,j)=fitted(:,rf+j)
    end do
    predicted=matmul(fitted,x)
    denominator=sqrt(sum(target**2))
    rel_error=sqrt(sum((target-predicted)**2))
    if (denominator>0.0_rp) rel_error=rel_error/denominator
    if (any(.not. ieee_is_finite(a_fit)) .or. any(.not. ieee_is_finite(d_fit))) &
         call neko_error('non-finite fitted memory closure')
  end subroutine rom_problem_fit_memory_dense

  !> Calibrate a single nonnegative molecular-diffusion multiplier against
  !! the current FOM POD reconstruction, in the final Galerkin coordinates.
  !! A small coarse search plus bounded golden-section refinement avoids
  !! assuming that the trajectory error is globally unimodal.  Neither the
  !! actual candidate trajectory nor the objective cache is touched.
  subroutine rom_problem_fit_eddy_viscosity(this, constant, linear, implicit_linear)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(in) :: constant
    type(matrix_t), intent(in) :: linear, implicit_linear
    type(rom_model_t) :: fit_model
    type(matrix_t) :: fit_implicit, fit_states
    real(kind=rp), allocatable :: times(:), reference(:,:), system(:,:), sample_weights(:)
    real(kind=rp), allocatable :: errors(:), samples(:)
    integer, allocatable :: pivots(:)
    integer :: r, nt, info, j, lo, hi, best_index, i, unit, ios
    real(kind=rp) :: fit_start, fit_end, denom, best, best_ratio, a, b, x, y, fx, fy
    real(kind=rp) :: state_limit, ratio_max, zero_error, timer
    real(kind=rp), parameter :: golden = 0.6180339887498948482_rp
    integer, parameter :: ngrid = 9, nrefine = 12
    character(len=256) :: message

    timer = real(MPI_WTIME(),rp)
    r = this%mass%get_nrows()
    if (.not. allocated(this%simulation%state_recover)) &
         call neko_error('ROM eddy viscosity fit requires POD state recovery')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call this%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
    select type (recovery => this%simulation%state_recover)
    type is (POD_state_recover_t)
       call recovery%project_rom_reference(this%basis%modes%x, this%weights%x, &
            this%scalar_metric_weight, this%lift, times, reference)
    class default
       call neko_error('ROM eddy viscosity fit requires streamed POD state recovery')
    end select
    nt = size(times)
    allocate(system(r,r), pivots(r), sample_weights(nt))
    system = this%trial_mass%x
    call dgesv(r, nt, system, r, pivots, reference, r, info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reference)) .or. &
         any(.not. ieee_is_finite(times))) call neko_error('invalid ROM eddy viscosity reference')
    if (any(times(2:nt) <= times(1:nt-1))) &
         call neko_error('ROM eddy viscosity reference times must increase')
    ! The POD CSV stores elapsed time, exactly as in the FOM restore path.
    times = times + this%time_start
    fit_start = this%time_end
    fit_end = this%time_start
    if (this%has_scalar_mixing) then
       fit_start = min(fit_start, this%scalar_mixing_start)
       fit_end = max(fit_end, this%scalar_mixing_end)
    end if
    if (this%has_viscous) then
       fit_start = min(fit_start, this%viscous_start)
       fit_end = max(fit_end, this%viscous_end)
    end if
    if (this%has_brinkman) then
       fit_start = min(fit_start, this%brinkman_start)
       fit_end = max(fit_end, this%brinkman_end)
    end if
    if (fit_end <= fit_start) then
       fit_start = this%time_start
       fit_end = this%time_end
    end if
    fit_start = max(fit_start, this%time_start)
    fit_end = min(fit_end, this%time_end)
    ! Integrate only the available POD samples within the objective window.
    ! No extrapolated end snapshot or time-derivative approximation.
    sample_weights = 0.0_rp
    do j = 1, nt-1
       if (times(j) < fit_start .or. times(j+1) > fit_end) cycle
       sample_weights(j:j+1) = sample_weights(j:j+1) + &
            0.5_rp * (times(j+1)-times(j))
    end do
    if (sum(sample_weights) <= 0.0_rp) &
         call neko_error('ROM eddy viscosity fit window has fewer than two POD samples')
    denom = 0.0_rp
    do j = 1, nt
       denom = denom + sample_weights(j) * dot_product(reference(:,j), &
            matmul(this%trial_mass%x, reference(:,j)))
    end do
    if (denom <= tiny(1.0_rp) .or. .not. ieee_is_finite(denom)) &
         call neko_error('ROM eddy viscosity fit reference has zero or invalid norm')
    state_limit = 1.0e6_rp * max(1.0_rp, maxval(abs(reference)), &
         maxval(abs(this%initial_state%x)))
    ratio_max = this%eddy_viscosity_max_ratio
    call fit_implicit%init(r,r)
    call fit_states%init(r,this%n_steps+1)
    allocate(samples(ngrid),errors(ngrid))
    best = huge(1.0_rp); best_ratio = 0.0_rp; best_index = 1
    do i = 1, ngrid
       samples(i) = ratio_max * real(i-1,rp) / real(ngrid-1,rp)
       errors(i) = fit_error(samples(i))
       if (errors(i) < best) then
          best = errors(i); best_ratio = samples(i); best_index = i
       end if
    end do
    zero_error = errors(1)
    lo = max(1,best_index-1); hi = min(ngrid,best_index+1)
    a = samples(lo); b = samples(hi)
    x = b - golden*(b-a); y = a + golden*(b-a)
    fx = fit_error(x); fy = fit_error(y)
    call consider(x,fx); call consider(y,fy)
    do i = 1, nrefine
       if (fx <= fy) then
          b = y; y = x; fy = fx
          x = b - golden*(b-a); fx = fit_error(x)
          call consider(x,fx)
       else
          a = x; x = y; fx = fy
          y = a + golden*(b-a); fy = fit_error(y)
          call consider(y,fy)
       end if
    end do
    if (best >= huge(1.0_rp)) &
         call neko_error('ROM eddy viscosity fit failed for all trial viscosities')
    this%eddy_viscosity_ratio = best_ratio
    this%eddy_viscosity_fit_error = sqrt(max(0.0_rp,best))
    write(message,'(A,ES13.5,A,ES13.5,A,F9.3,A)') &
         'ROM eddy viscosity ratio=', best_ratio, ', relative fit error=', &
         this%eddy_viscosity_fit_error, ', calibration seconds=', &
         real(MPI_WTIME(),rp)-timer, ' (frozen for inner iterations)'
    call neko_log%message(trim(message))
    if (pe_rank == 0 .and. allocated(this%rom_outer_directory)) then
       open(newunit=unit, file=trim(this%rom_outer_directory)//'/eddy_viscosity_fit.csv', &
            status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('cannot write ROM eddy viscosity fit')
       write(unit,'(A)') 'ratio,relative_error,zero_ratio_error,fit_start,fit_end,seconds,max_ratio'
       write(unit,'(*(G0,:,","))') best_ratio, this%eddy_viscosity_fit_error, &
            sqrt(max(0.0_rp,zero_error)), fit_start, fit_end, real(MPI_WTIME(),rp)-timer, ratio_max
       close(unit)
       open(newunit=unit, file=trim(this%rom_outer_directory)//'/eddy_viscosity_reference.csv', &
            status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('cannot write ROM eddy viscosity reference')
       write(unit,'(A)',advance='no') 'time,fit_weight'
       do i = 1, r
          write(unit,'(A,I0)',advance='no') ',a_',i
       end do
       write(unit,'(A)') ''
       do j = 1, nt
          write(unit,'(*(G0,:,","))') times(j),sample_weights(j),reference(:,j)
       end do
       close(unit)
    end if
    call fit_model%free()
    call fit_states%free(); call fit_implicit%free()
  contains
    subroutine consider(ratio, error)
      real(kind=rp), intent(in) :: ratio, error
      if (error < best) then
         best = error; best_ratio = ratio
      end if
    end subroutine consider

    function fit_error(ratio) result(value)
      real(kind=rp), intent(in) :: ratio
      real(kind=rp) :: value, t, fraction, delta(r)
      integer :: sample, k
      logical :: success
      fit_implicit%x = implicit_linear%x + ratio*this%fixed_implicit%x
      call fit_model%init(this%mass, constant, linear, this%quadratic, fit_implicit)
      call fit_model%forward_bdf1(this%initial_state, this%dt, fit_states, &
           success=success, state_limit=state_limit)
      value = huge(1.0_rp)
      if (.not. success) return
      value = 0.0_rp
      do sample = 1, nt
         if (sample_weights(sample) <= 0.0_rp) cycle
         t = max(0.0_rp,min(real(this%n_steps,rp), &
              (times(sample)-this%time_start)/this%dt))
         k = min(this%n_steps-1,int(t))
         fraction = t-real(k,rp)
         delta = (1.0_rp-fraction)*fit_states%x(:,k+1) + &
              fraction*fit_states%x(:,k+2) - reference(:,sample)
         value = value + sample_weights(sample) * &
              dot_product(delta,matmul(this%trial_mass%x,delta))
      end do
      value = value/denom
      if (.not. ieee_is_finite(value)) value = huge(1.0_rp)
    end function fit_error
  end subroutine rom_problem_fit_eddy_viscosity

  !> Export the exact reduced operators used by the current BDF1 solve.
  !!
  !! This is a reference-design inspection boundary.  It writes host-owned
  !! reduced arrays only; it does not alter any operator or trajectory.  The
  !! exported equation is
  !!
  !!   (H-dt*L_i) a_(n+1) = H a_n + dt*(b+L_e a_n+q(a_n)),
  !!
  !! with q_i(a) = a^T Q_i a.  `b`, `L_e` and `L_i` are the actual candidate
  !! objects passed to rom_model_t, including the reference-design Brinkman
  !! lift and damping contributions.
  !> Write element-local projection data on every rank, keyed by global
  !! element ID.  The basis matrix row order is already the native contiguous
  !! GLL order for each field and local element, so no spatial gather or
  !! reorientation is needed.
  subroutine rom_problem_export_projection_shard(this)
    class(rom_problem_t), intent(inout) :: this
    type(fluid_pnpn_t), pointer :: fluid
    real(kind=dp), allocatable :: local_lift(:, :, :, :, :), basis64(:, :), weights64(:)
    integer :: unit, el, npts, nfields, nx, ny, nz
    character(len=6) :: rank_string
    character(len=512) :: filename

    if (.not. associated(this%simulation)) &
         call neko_error('projection shard export has no bound simulation')
    select type (fluid_in => this%simulation%fluid)
    type is (fluid_pnpn_t)
       fluid => fluid_in
    class default
       call neko_error('projection shard export requires a Pn/Pn fluid')
    end select

    write(rank_string, '(I6.6)') pe_rank
    nx = fluid%u%Xh%lx
    ny = fluid%u%Xh%ly
    nz = fluid%u%Xh%lz
    npts = fluid%u%dof%size()
    nfields = this%basis%n_fields
    if (nfields < 3 .or. nfields > 4 .or. &
         this%basis%n_rows /= nfields*npts .or. &
         npts /= nx*ny*nz*fluid%msh%nelv) then
       call neko_error('projection shard basis rows do not match local Neko fields')
    end if

    filename = trim(this%reduced_system_export_directory)// &
         '/elements_rank'//rank_string//'.csv'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') 'local_element_index,global_element_id'
    do el = 1, fluid%msh%nelv
       write(unit, '(I0,A,I0)') el, ',', fluid%msh%elements(el)%e%id()
    end do
    close(unit)

    filename = trim(this%reduced_system_export_directory)// &
         '/trial_basis_rank'//rank_string//'.bin'
    basis64 = real(this%basis%modes%x, kind=dp)
    call rom_problem_write_matrix_binary_dp(trim(filename), basis64)
    filename = trim(this%reduced_system_export_directory)// &
         '/test_basis_rank'//rank_string//'.bin'
    if (this%uses_dual_basis) then
       basis64 = real(this%test_basis%modes%x, kind=dp)
    else
       basis64 = real(this%basis%modes%x, kind=dp)
    end if
    call rom_problem_write_matrix_binary_dp(trim(filename), basis64)
    deallocate(basis64)

    ! `weights` is the same local GLL Jacobian/quadrature measure used by the
    ! native ROM assembly contractions, including their metric convention.
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call this%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
       do el = 1, 3
          call this%lift_velocity(el)%copy_from(DEVICE_TO_HOST, sync=.true.)
       end do
       if (this%has_scalar) &
            call this%scalar_lift%copy_from(DEVICE_TO_HOST, sync=.true.)
    end if
    filename = trim(this%reduced_system_export_directory)// &
         '/weights_rank'//rank_string//'.bin'
    weights64 = real(this%weights%x, kind=dp)
    call rom_problem_write_vector_binary_dp(trim(filename), weights64)
    deallocate(weights64)

    allocate(local_lift(nx, ny, nz, fluid%msh%nelv, nfields))
    do el = 1, 3
       local_lift(:, :, :, :, el) = real(reshape(this%lift_velocity(el)%x, &
            [nx, ny, nz, fluid%msh%nelv]), kind=dp)
    end do
    if (nfields == 4) local_lift(:, :, :, :, 4) = real(reshape(this%scalar_lift%x, &
         [nx, ny, nz, fluid%msh%nelv]), kind=dp)
    filename = trim(this%reduced_system_export_directory)// &
         '/lift_rank'//rank_string//'.bin'
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) local_lift
    close(unit)
    deallocate(local_lift)
  end subroutine rom_problem_export_projection_shard

  !> Projection shards have a stable interchange precision independent of
  !! the precision selected for the linked Neko build.
  subroutine rom_problem_write_matrix_binary_dp(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: values(:, :)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_matrix_binary_dp

  subroutine rom_problem_write_vector_binary_dp(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: values(:)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_vector_binary_dp

  subroutine rom_problem_export_reduced_system(this, constant, linear, implicit_linear)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: constant
    type(matrix_t), intent(in) :: linear, implicit_linear
    integer :: unit, unit_map
    integer :: r, trial_rank, test_rank, i
    character(len=512) :: filename
    character(len=32) :: logical_string
    real(kind=rp), allocatable :: cross_mass(:, :), system(:, :), coordinates(:, :)
    integer, allocatable :: pivots(:)
    integer :: ierr
    integer :: info

    ! Reduced operators remain root-owned, while spatial basis shards are
    ! written independently by every Neko rank.  Establish the directory
    ! before any rank opens its shard files.
    if (pe_rank == 0) call mkdir(trim(this%reduced_system_export_directory))
    call MPI_Barrier(NEKO_COMM, ierr)
    call rom_problem_export_projection_shard(this)
    if (pe_rank /= 0) return
    r = this%mass%get_nrows()
    trial_rank = this%basis%n_modes
    test_rank = trial_rank
    if (this%uses_dual_basis) &
         test_rank = this%test_basis%n_modes

    filename = trim(this%reduced_system_export_directory)//'/H.csv'
    call rom_problem_write_matrix_csv(trim(filename), this%mass%x)
    if (allocated(this%pod_overlap_forward) .and. &
         allocated(this%pod_overlap_adjoint)) then
       if (size(this%pod_overlap_forward,1) /= r .or. &
            size(this%pod_overlap_adjoint,1) /= r) call neko_error( &
            'POD coordinate maps do not match the enriched mass matrix')
       allocate(system(r,r), pivots(r))
       system = this%mass%x
       coordinates = this%pod_overlap_forward
       call dgesv(r, size(coordinates,2), system, r, pivots, coordinates, &
            r, info)
       if (info /= 0 .or. any(.not. ieee_is_finite(coordinates))) call neko_error( &
            'failed to solve forward POD coordinate map')
       filename = trim(this%reduced_system_export_directory)//'/T_F.csv'
       call rom_problem_write_matrix_csv(trim(filename), coordinates)
       deallocate(coordinates)
       system = this%mass%x
       coordinates = this%pod_overlap_adjoint
       call dgesv(r, size(coordinates,2), system, r, pivots, coordinates, &
            r, info)
       if (info /= 0 .or. any(.not. ieee_is_finite(coordinates))) call neko_error( &
            'failed to solve adjoint POD coordinate map')
       filename = trim(this%reduced_system_export_directory)//'/T_A.csv'
       call rom_problem_write_matrix_csv(trim(filename), coordinates)
       deallocate(system, coordinates, pivots)
    end if
    if (this%forward_constrained_enriched) then
       filename = trim(this%reduced_system_export_directory)//'/test_H.csv'
       call rom_problem_write_matrix_csv(trim(filename), this%enriched_mass%x)
    end if
    filename = trim(this%reduced_system_export_directory)//'/trial_mass.csv'
    call rom_problem_write_matrix_csv(trim(filename), this%trial_mass%x)
    filename = trim(this%reduced_system_export_directory)//'/b.csv'
    call rom_problem_write_vector_csv(trim(filename), constant%x)
    filename = trim(this%reduced_system_export_directory)//'/linear_explicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), linear%x)
    filename = trim(this%reduced_system_export_directory)//'/linear_implicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), implicit_linear%x)
    filename = trim(this%reduced_system_export_directory)//'/Q.csv'
    call rom_problem_write_quadratic_csv(trim(filename), this%quadratic)
    filename = trim(this%reduced_system_export_directory)//'/a0.csv'
    call rom_problem_write_vector_csv(trim(filename), this%initial_state%x)
    if (this%memory_closure_enabled .and. this%memory_closure_use_history) then
       call rom_problem_write_matrix_csv(trim(this%reduced_system_export_directory)//'/memory_D.csv', &
            this%memory_D)
       call rom_problem_write_vector_csv(trim(this%reduced_system_export_directory)//'/memory_indices.csv', &
            real(this%forward_family_indices,rp))
    end if

    if (allocated(this%forward_family_indices) .and. &
         allocated(this%adjoint_family_indices)) then
       filename = trim(this%reduced_system_export_directory)//'/family_indices.csv'
       open(newunit=unit_map, file=trim(filename), status='replace', action='write')
       write(unit_map, '(A)') 'family,family_index,dictionary_index'
       do i = 1, size(this%forward_family_indices)
          write(unit_map, '(A,",",I0,",",I0)') 'forward', i, &
               this%forward_family_indices(i)
       end do
       do i = 1, size(this%adjoint_family_indices)
          write(unit_map, '(A,",",I0,",",I0)') 'adjoint', i, &
               this%adjoint_family_indices(i)
       end do
       close(unit_map)
       if (allocated(this%family_cross_mass%x)) then
          cross_mass = this%family_cross_mass%x
       else
          allocate(cross_mass(0,0))
       end if
       if (size(cross_mass,1) > 0 .and. size(cross_mass,2) > 0) then
          call rom_problem_check_dictionary_cross_mass(this, cross_mass)
          filename = trim(this%reduced_system_export_directory)//'/cross_mass.csv'
          call rom_problem_write_matrix_csv(trim(filename), cross_mass)
       end if
       if (allocated(cross_mass)) deallocate(cross_mass)
    end if

    ! These split files make the lift and design-dependent pieces inspectable
    ! without changing the compact runtime files above.
    filename = trim(this%reduced_system_export_directory)//'/fixed_constant.csv'
    call rom_problem_write_vector_csv(trim(filename), this%fixed_constant%x)
    filename = trim(this%reduced_system_export_directory)//'/brinkman_lift.csv'
    call rom_problem_write_vector_csv(trim(filename), this%candidate_brinkman_lift%x)
    filename = trim(this%reduced_system_export_directory)//'/fixed_linear.csv'
    call rom_problem_write_matrix_csv(trim(filename), this%fixed_linear%x)
    filename = trim(this%reduced_system_export_directory)//'/fixed_implicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), this%fixed_implicit%x)
    filename = trim(this%reduced_system_export_directory)//'/brinkman_operator.csv'
    call rom_problem_write_matrix_csv(trim(filename), this%candidate_brinkman%x)

    ! The final paired bases are written in Fortran column-major order.  The
    ! metadata records the shape and layout for numpy.reshape(order='F').
    filename = trim(this%reduced_system_export_directory)//'/trial_basis.bin'
    call rom_problem_write_matrix_binary(trim(filename), this%basis%modes%x)
    if (this%uses_dual_basis) then
       filename = trim(this%reduced_system_export_directory)//'/test_basis.bin'
       call rom_problem_write_matrix_binary(trim(filename), this%test_basis%modes%x)
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call this%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
       do i = 1, 3
          call this%lift_velocity(i)%copy_from(DEVICE_TO_HOST, sync=.true.)
       end do
       if (this%has_scalar) call this%scalar_lift%copy_from(DEVICE_TO_HOST, sync=.true.)
    end if
    filename = trim(this%reduced_system_export_directory)//'/weights.bin'
    call rom_problem_write_vector_binary(trim(filename), this%weights%x)
    filename = trim(this%reduced_system_export_directory)//'/lift_velocity.bin'
    call rom_problem_write_vector_matrix_binary(trim(filename), this%lift_velocity)
    if (this%has_scalar) then
       filename = trim(this%reduced_system_export_directory)//'/scalar_lift.bin'
       call rom_problem_write_vector_binary(trim(filename), this%scalar_lift%x)
    end if

    filename = trim(this%reduced_system_export_directory)//'/metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') '{'
    logical_string = rom_problem_json_logical(this%dealias)
    write(unit, '(A,A,A)') '  "convection_dealias": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "convection_gl_points_per_direction": ', this%dealias_gl_order, ','
    write(unit, '(A,I0,A)') '  "n_state": ', r, ','
    write(unit, '(A,I0,A)') '  "retained_rank": ', r, ','
    write(unit, '(A,I0,A)') '  "trial_basis_rank": ', trial_rank, ','
    write(unit, '(A,I0,A)') '  "test_basis_rank": ', test_rank, ','
    write(unit, '(A,I0,A)') '  "enriched_adjoint_rank": ', &
         this%enriched_adjoint_rank, ','
    write(unit, '(A,A,A)') '  "basis_forward": "', &
         trim(this%basis_forward), '",'
    write(unit, '(A,A,A)') '  "basis_adjoint": "', &
         trim(this%basis_adjoint), '",'
    write(unit, '(A,I0,A)') '  "forward_retained_rank": ', &
         this%rank_forward, ','
    write(unit, '(A,I0,A)') '  "adjoint_retained_rank": ', &
         this%rank_adjoint, ','
    write(unit, '(A,I0,A)') '  "enriched_retained_rank": ', &
         this%rank_enriched, ','
    write(unit, '(A,I0,A)') '  "dictionary_forward_family_rank": ', &
         this%dictionary_n_forward, ','
    write(unit, '(A,I0,A)') '  "dictionary_adjoint_family_rank": ', &
         this%dictionary_n_adjoint, ','
    write(unit, '(A,I0,A)') '  "dictionary_mass_numerical_rank": ', &
         this%dictionary_numerical_rank, ','
    if (this%dictionary_numerical_rank > 0) then
       write(unit, '(A,ES26.16E3,A)') '  "dictionary_mass_condition": ', &
            this%dictionary_mass_condition, ','
    else
       write(unit, '(A)') '  "dictionary_mass_condition": null,'
    end if
    if (allocated(this%family_cross_mass%x)) then
       write(unit, '(A,ES26.16E3,A)') '  "dictionary_cross_mass_condition": ', &
            this%dictionary_cross_mass_condition, ','
    else
       write(unit, '(A)') '  "dictionary_cross_mass_condition": null,'
    end if
    write(unit, '(A,I0,A)') '  "active_trial_mass_rank": ', &
         this%active_trial_mass_rank, ','
    write(unit, '(A,I0,A)') '  "active_test_mass_rank": ', &
         this%active_test_mass_rank, ','
    write(unit, '(A,ES26.16E3,A)') '  "active_trial_mass_condition": ', &
         this%active_trial_mass_condition, ','
    write(unit, '(A,ES26.16E3,A)') '  "active_test_mass_condition": ', &
         this%active_test_mass_condition, ','
    write(unit, '(A)') '  "family_indices_file": "family_indices.csv",'
    if (allocated(this%family_cross_mass%x)) then
       write(unit, '(A)') '  "cross_mass_file": "cross_mass.csv",'
    else
       write(unit, '(A)') '  "cross_mass_file": null,'
    end if
    write(unit, '(A,I0,A)') '  "trial_basis_rows": ', this%basis%n_rows, ','
    write(unit, '(A)') '  "projection_shard_schema": "neko_element_local_gll_v1",'
    write(unit, '(A)') '  "projection_shards": {'
    write(unit, '(A)') '    "trial_basis_pattern": "trial_basis_rank%06d.bin",'
    write(unit, '(A)') '    "test_basis_pattern": "test_basis_rank%06d.bin",'
    write(unit, '(A)') '    "lift_pattern": "lift_rank%06d.bin",'
    write(unit, '(A)') '    "weights_pattern": "weights_rank%06d.bin",'
    write(unit, '(A)') '    "element_ids_pattern": "elements_rank%06d.csv",'
    write(unit, '(A)') '    "basis_layout": "[nx,ny,nz,nel_local,n_fields,n_modes] Fortran order",'
    write(unit, '(A)') '    "lift_layout": "[nx,ny,nz,nel_local,n_fields] Fortran order",'
    write(unit, '(A)') '    "weights_layout": "[nx,ny,nz,nel_local] Fortran order",'
    if (this%basis%n_fields == 4) then
       write(unit, '(A)') '    "field_order": ["u", "v", "w", "scalar"],'
    else
       write(unit, '(A)') '    "field_order": ["u", "v", "w"],'
    end if
    write(unit, '(A,I0,A)') '    "n_fields": ', this%basis%n_fields, ','
    if (this%basis%n_fields == 4 .and. associated(this%simulation%scalars)) then
       if (allocated(this%simulation%scalars%scalar_fields)) then
          if (size(this%simulation%scalars%scalar_fields) > 0) then
             if (allocated(this%simulation%scalars%scalar_fields(1)%scalar%name)) then
                write(unit, '(A,A,A)') '    "scalar_field_name": "', &
                     trim(this%simulation%scalars%scalar_fields(1)%scalar%name), '",'
             end if
          end if
       end if
    end if
    write(unit, '(A,I0,A)') '    "nx": ', this%simulation%fluid%u%Xh%lx, ','
    write(unit, '(A,I0,A)') '    "ny": ', this%simulation%fluid%u%Xh%ly, ','
    write(unit, '(A,I0,A)') '    "nz": ', this%simulation%fluid%u%Xh%lz, ','
    write(unit, '(A,I0,A)') '    "neko_shard_count": ', pe_size, ','
    write(unit, '(A,ES24.16,A)') '    "scalar_metric_weight": ', &
         this%scalar_metric_weight, ','
    write(unit, '(A)') '    "precision": "float64"'
    write(unit, '(A)') '  },'
    write(unit, '(A,I0,A)') '  "test_basis_rows": ', this%test_basis%n_rows, ','
    write(unit, '(A,A,A)') '  "formulation": "', trim(this%formulation), '",'
    write(unit, '(A,A,A)') '  "sensitivity_source": "', &
         trim(this%sensitivity_source), '",'
    write(unit, '(A,A,A)') '  "basis_transform": "', &
         trim(this%basis_transform), '",'
    logical_string = rom_problem_json_logical(this%differentiate_basis)
    write(unit, '(A,A,A)') '  "differentiate_basis": ', trim(logical_string), ','
    write(unit, '(A,ES24.16,A)') '  "basis_transform_tau": ', &
         this%basis_transform_tau, ','
    logical_string = rom_problem_json_logical(this%petrov_galerkin)
    write(unit, '(A,A,A)') '  "petrov_galerkin": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%forward_constrained_enriched)
    write(unit, '(A,A,A)') '  "forward_constrained_enriched": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%forward_galerkin)
    write(unit, '(A,A,A)') '  "forward_galerkin": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%separate_pod)
    write(unit, '(A,A,A)') '  "separate_pod": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%forward_enriched_adjoint)
    write(unit, '(A,A,A)') '  "forward_enriched_adjoint": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%enriched_galerkin)
    write(unit, '(A,A,A)') '  "enriched_galerkin": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(this%has_scalar)
    write(unit, '(A,A,A)') '  "has_scalar": ', trim(logical_string), ','
    write(unit, '(A,ES24.16,A)') '  "scalar_metric_weight": ', &
         this%scalar_metric_weight, ','
    write(unit, '(A,ES24.16,A)') '  "time_start": ', this%time_start, ','
    write(unit, '(A,ES24.16,A)') '  "time_end": ', this%time_end, ','
    write(unit, '(A,ES24.16,A)') '  "dt": ', this%dt, ','
    write(unit, '(A,I0,A)') '  "n_steps": ', this%n_steps, ','
    write(unit, '(A,I0,A)') '  "substeps": ', this%substeps, ','
    write(unit, '(A,ES24.16,A)') '  "viscosity": ', this%viscosity, ','
    write(unit, '(A,ES24.16,A)') '  "density": ', this%density, ','
    write(unit, '(A,ES24.16,A)') '  "cross_mass_sigma_min": ', &
         this%cross_mass_sigma_min, ','
    write(unit, '(A,ES24.16,A)') '  "cross_mass_sigma_max": ', &
         this%cross_mass_sigma_max, ','
    write(unit, '(A,ES26.16E3,A)') '  "cross_mass_condition": ', &
         this%cross_mass_condition, ','
    write(unit, '(A,I0,A)') '  "cross_mass_retained_rank": ', &
         this%cross_mass_retained_rank, ','
    write(unit, '(A)', advance='no') '  "cross_mass_singular_values": ['
    if (allocated(this%cross_mass_singular_values)) then
       do i = 1, size(this%cross_mass_singular_values)
          if (i > 1) write(unit, '(A)', advance='no') ', '
          write(unit, '(ES24.16)', advance='no') this%cross_mass_singular_values(i)
       end do
    end if
    write(unit, '(A)') '],'
    write(unit, '(A)') '  "basis_layout": "field-major, column-major float64 binary",'
    write(unit, '(A)') '  "q_indexing": "Q[i,j,k] = sum_jk coefficient for residual i",'
    write(unit, '(A)') '  "b_definition": "fixed_constant - candidate_brinkman_lift",'
    if (this%memory_closure_enabled) then
       write(unit, '(A)') '  "linear_explicit_definition": "fixed_linear + memory_A",'
       if (this%memory_closure_use_history) then
          write(unit, '(A)') '  "temporal_closure_type": "memory",'
          write(unit, '(A,ES27.16E3,A)') '  "memory_tau": ', this%memory_closure_tau, ','
          write(unit, '(A)') '  "memory_initialisation": "z0=S*a0",'
          write(unit, '(A)') '  "memory_update": "explicit D*(z-S*a), backward Euler z",'
          write(unit, '(A)') '  "memory_D_file": "memory_D.csv",'
          write(unit, '(A)') '  "memory_indices_file": "memory_indices.csv",'
       else
          write(unit, '(A)') '  "temporal_closure_type": "linear",'
       end if
    else
       write(unit, '(A)') '  "linear_explicit_definition": "fixed_linear",'
    end if
    write(unit, '(A,ES24.16,A)') '  "eddy_viscosity_ratio": ', this%eddy_viscosity_ratio, ','
    write(unit, '(A)') '  "linear_implicit_definition": '// &
         '"(1 + eddy_viscosity_ratio) * fixed_implicit - candidate_brinkman",'
    write(unit, '(A)') '  "files": {'
    write(unit, '(A)') '    "H": "H.csv", "trial_mass": "trial_mass.csv",'
    write(unit, '(A)') '    "b": "b.csv", "linear_explicit": "linear_explicit.csv",'
    write(unit, '(A)') '    "linear_implicit": "linear_implicit.csv", "Q": "Q.csv",'
    write(unit, '(A)') '    "a0": "a0.csv", "trial_basis": "trial_basis.bin",'
    if (this%uses_dual_basis) then
       write(unit, '(A)') '    "test_basis": "test_basis.bin",'
    end if
    write(unit, '(A)') '    "weights": "weights.bin", "lift_velocity": "lift_velocity.bin",'
    if (this%has_scalar) then
       write(unit, '(A)') '    "scalar_lift": "scalar_lift.bin",'
    end if
    write(unit, '(A)') '    "reference_trajectory": "reference_trajectory.csv"'
    write(unit, '(A)') '  }'
    write(unit, '(A)') '}'
    close(unit)
  end subroutine rom_problem_export_reduced_system

  !> Export the trajectory produced by the same reduced BDF1 call.
  subroutine rom_problem_export_reference_trajectory(this)
    class(rom_problem_t), intent(in) :: this
    integer :: unit, step, mode, r
    character(len=512) :: filename
    if (pe_rank /= 0) return
    r = this%states%get_nrows()
    filename = trim(this%reduced_system_export_directory)//'/reference_trajectory.csv'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, r
       write(unit, '(A,I0)', advance='no') ',a_', mode
    end do
    write(unit, '(A)') ''
    do step = 0, this%n_steps
       write(unit, '(I0,A,ES24.16)', advance='no') step, ',', &
            this%time_start + real(step, rp) * this%dt
       do mode = 1, r
          write(unit, '(A,ES24.16)', advance='no') ',', this%states%x(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_problem_export_reference_trajectory

  !> Write a dense reduced matrix as comma-separated rows.
  subroutine rom_problem_write_matrix_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:, :)
    integer :: unit, i, j
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    do i = 1, size(values,1)
       do j = 1, size(values,2)
          if (j > 1) write(unit, '(A)', advance='no') ','
          write(unit, '(ES24.16)', advance='no') values(i,j)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_problem_write_matrix_csv

  !> Write a reduced vector as one value per CSV row.
  subroutine rom_problem_write_vector_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit, i
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    do i = 1, size(values)
       write(unit, '(ES24.16)') values(i)
    end do
    close(unit)
  end subroutine rom_problem_write_vector_csv

  !> Write the residual-row quadratic tensor as i,j,k,value CSV records.
  subroutine rom_problem_write_quadratic_csv(filename, values)
    character(len=*), intent(in) :: filename
    type(matrix_t), intent(in) :: values(:)
    integer :: unit, i, j, k
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') 'i,j,k,value'
    do i = 1, size(values)
       do j = 1, values(i)%get_nrows()
          do k = 1, values(i)%get_ncols()
             write(unit, '(I0,A,I0,A,I0,A,ES24.16)') i, ',', j, ',', k, ',', &
                  values(i)%x(j,k)
          end do
       end do
    end do
    close(unit)
  end subroutine rom_problem_write_quadratic_csv

  !> Write a dense matrix in raw Fortran column-major float64 form.
  subroutine rom_problem_write_matrix_binary(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:, :)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_matrix_binary

  !> Write a reduced vector in raw float64 form.
  subroutine rom_problem_write_vector_binary(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_vector_binary

  !> Write three mesh vectors consecutively in component-major raw form.
  subroutine rom_problem_write_vector_matrix_binary(filename, values)
    character(len=*), intent(in) :: filename
    type(vector_t), intent(in) :: values(:)
    integer :: unit, i
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    do i = 1, size(values)
       write(unit) values(i)%x
    end do
    close(unit)
  end subroutine rom_problem_write_vector_matrix_binary

  !> Return a JSON-compatible lowercase logical literal.
  function rom_problem_json_logical(value) result(string)
    logical, intent(in) :: value
    character(len=5) :: string
    if (value) then
       string = 'true '
    else
       string = 'false'
    end if
  end function rom_problem_json_logical

  !> Evaluate time-integrated ROM objectives and their state derivatives.
  subroutine rom_problem_compute_objectives(this, objective, constraints)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(out) :: objective
    real(kind=rp), intent(out), optional :: constraints(:)
    type(vector_t), pointer :: state, state_gradient, enriched_state_gradient
    integer :: state_index, state_gradient_index, enriched_state_gradient_index
    integer :: step
    real(kind=rp) :: state_cost, wv, wb, ws, viscous_time_weight
    real(kind=rp) :: molecular_cost, closure_cost, objective_ratio
    real(kind=rp) :: brinkman_time_weight, scalar_mixing_time_weight
    real(kind=rp) :: viscous_volume, brinkman_volume, scalar_mixing_volume, time_value
    if (.not. this%forward_ready) call neko_error( &
         'ROM objectives requested before run_forward_unsteady')
    this%running_gradient%x = 0.0_rp
    this%terminal_gradient%x = 0.0_rp
    if (this%forward_constrained_enriched) then
       this%enriched_running_gradient%x = 0.0_rp
       this%enriched_terminal_gradient%x = 0.0_rp
    end if
    this%cost_sum_a%x = 0.0_rp
    this%cost_sum_aa%x = 0.0_rp
    this%cost_total = 0.0_rp
    this%objective_value = 0.0_rp
    this%viscous_value = 0.0_rp
    this%viscous_molecular_value = 0.0_rp
    this%viscous_closure_value = 0.0_rp
    objective_ratio = 0.0_rp
    if (this%eddy_viscosity_objective) objective_ratio = this%eddy_viscosity_ratio
    this%brinkman_value = 0.0_rp
    this%scalar_mixing_value = 0.0_rp
    viscous_volume = window_measure(this, this%viscous_start, this%viscous_end)
    brinkman_volume = window_measure(this, this%brinkman_start, this%brinkman_end)
    scalar_mixing_volume = window_measure(this, this%scalar_mixing_start, &
         this%scalar_mixing_end)
    if (this%has_viscous .and. viscous_volume <= 0.0_rp) call neko_error( &
         'ROM viscous objective time window contains no timestep')
    if (this%has_brinkman .and. brinkman_volume <= 0.0_rp) call neko_error( &
         'ROM Brinkman objective time window contains no timestep')
    if (this%has_scalar_mixing .and. scalar_mixing_volume <= 0.0_rp) &
         call neko_error('ROM scalar mixing objective time window contains no timestep')
    call neko_scratch_registry%request_vector(state, state_index, &
         this%states%get_nrows(), .true.)
    call neko_scratch_registry%request_vector(state_gradient, state_gradient_index, &
         this%states%get_nrows(), .true.)
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%request_vector(enriched_state_gradient, &
            enriched_state_gradient_index, this%enriched_adjoint_rank, .true.)
    end if
    do step = 1, this%n_steps
       state%x = this%states%x(:,step+1)
       time_value = this%time_start + real(step, rp) * this%dt
       viscous_time_weight = 0.0_rp
       brinkman_time_weight = 0.0_rp
       scalar_mixing_time_weight = 0.0_rp
       if (this%has_viscous) viscous_time_weight = objective_time_weight( &
            this%viscous_start, this%viscous_end, time_value, viscous_volume, &
            this%dt)
       if (this%has_brinkman) brinkman_time_weight = objective_time_weight( &
            this%brinkman_start, this%brinkman_end, time_value, brinkman_volume, &
            this%dt)
       if (this%has_scalar_mixing) scalar_mixing_time_weight = objective_time_weight( &
            this%scalar_mixing_start, this%scalar_mixing_end, time_value, &
            scalar_mixing_volume, this%dt)
       wv = viscous_time_weight * this%viscous_weight
       wb = brinkman_time_weight * this%brinkman_weight
       ws = scalar_mixing_time_weight * this%scalar_mixing_weight
       if (this%has_viscous) then
          molecular_cost = rom_viscous_value(state, &
               this%viscous_constant%x(1), this%viscous_linear, &
               this%viscous_quadratic, this%viscous_domain)
          ! Modelled unresolved dissipation only on the homogeneous velocity
          ! modes, with the original viscous objective mask/normalisation.
          ! Do not include scalar diffusion or the lift in this objective.
          closure_cost = 0.0_rp
          if (this%eddy_viscosity_ratio > 0.0_rp) closure_cost = &
               0.5_rp*this%eddy_viscosity_ratio*dot_product(state%x, &
               matmul(this%viscous_quadratic%x,state%x)) / &
               max(this%viscous_domain,tiny(1.0_rp))
          state_cost = molecular_cost
          if (this%eddy_viscosity_objective) state_cost = state_cost + closure_cost
          this%viscous_molecular_value = this%viscous_molecular_value + &
               this%dt*viscous_time_weight*molecular_cost
          this%viscous_closure_value = this%viscous_closure_value + &
               this%dt*viscous_time_weight*closure_cost
          this%viscous_value = this%viscous_value + this%dt * &
               viscous_time_weight * state_cost
          this%objective_value = this%objective_value + this%dt * wv * state_cost
          state_gradient%x = (this%viscous_linear%x + &
               (1.0_rp+objective_ratio)*matmul(this%viscous_quadratic%x, state%x)) / &
               max(this%viscous_domain, tiny(1.0_rp))
          if (this%forward_constrained_enriched) then
             enriched_state_gradient%x = (this%enriched_viscous_linear%x + &
                  (1.0_rp+objective_ratio)*matmul(this%enriched_viscous_cross%x, state%x)) / &
                  max(this%viscous_domain, tiny(1.0_rp))
             if (step < this%n_steps) this%enriched_running_gradient%x(:,step+1) = &
                  this%enriched_running_gradient%x(:,step+1) + wv * &
                  enriched_state_gradient%x
             if (step == this%n_steps) this%enriched_terminal_gradient%x = &
                  this%enriched_terminal_gradient%x + this%dt * wv * &
                  enriched_state_gradient%x
          end if
          if (step < this%n_steps) this%running_gradient%x(:,step+1) = &
               this%running_gradient%x(:,step+1) + wv * state_gradient%x
          if (step == this%n_steps) this%terminal_gradient%x = &
               this%terminal_gradient%x + this%dt * wv * state_gradient%x
       end if
       if (this%has_brinkman) then
          state_cost = rom_brinkman_value(state, &
               this%candidate_objective_constant, this%candidate_objective_lift, &
               this%candidate_objective_brinkman, this%brinkman_domain)
          this%brinkman_value = this%brinkman_value + this%dt * &
               brinkman_time_weight * state_cost
          this%objective_value = this%objective_value + this%dt * wb * state_cost
          state_gradient%x = (this%candidate_objective_lift%x + &
               matmul(this%candidate_objective_brinkman%x, state%x)) / &
               this%brinkman_domain
          if (this%forward_constrained_enriched) then
             enriched_state_gradient%x = (this%candidate_objective_enriched_lift%x + &
                  matmul(this%candidate_objective_enriched_cross%x, state%x)) / &
                  this%brinkman_domain
             if (step < this%n_steps) this%enriched_running_gradient%x(:,step+1) = &
                  this%enriched_running_gradient%x(:,step+1) + wb * &
                  enriched_state_gradient%x
             if (step == this%n_steps) this%enriched_terminal_gradient%x = &
                  this%enriched_terminal_gradient%x + this%dt * wb * &
                  enriched_state_gradient%x
          end if
          if (step < this%n_steps) this%running_gradient%x(:,step+1) = &
               this%running_gradient%x(:,step+1) + wb * state_gradient%x
          if (step == this%n_steps) this%terminal_gradient%x = &
               this%terminal_gradient%x + this%dt * wb * state_gradient%x
          this%cost_sum_a%x = this%cost_sum_a%x + this%dt * wb * state%x
          call add_outer_product(this%cost_sum_aa, state, state, this%dt * wb)
          this%cost_total = this%cost_total + this%dt * wb
       end if
       if (this%has_scalar_mixing) then
          state_cost = rom_scalar_mixing_value(state, this%scalar_mixing_constant%x(1), &
               this%scalar_mixing_linear, this%scalar_mixing_quadratic, &
               this%scalar_mixing_domain)
          this%scalar_mixing_value = this%scalar_mixing_value + this%dt * &
               scalar_mixing_time_weight * state_cost
          this%objective_value = this%objective_value + this%dt * ws * state_cost
          state_gradient%x = (this%scalar_mixing_linear%x + &
               matmul(this%scalar_mixing_quadratic%x, state%x)) / &
               max(this%scalar_mixing_domain, tiny(1.0_rp))
          if (this%forward_constrained_enriched) then
             enriched_state_gradient%x = (this%enriched_scalar_mixing_linear%x + &
                  matmul(this%enriched_scalar_mixing_cross%x, state%x)) / &
                  max(this%scalar_mixing_domain, tiny(1.0_rp))
             if (step < this%n_steps) this%enriched_running_gradient%x(:,step+1) = &
                  this%enriched_running_gradient%x(:,step+1) + ws * &
                  enriched_state_gradient%x
             if (step == this%n_steps) this%enriched_terminal_gradient%x = &
                  this%enriched_terminal_gradient%x + this%dt * ws * &
                  enriched_state_gradient%x
          end if
          if (step < this%n_steps) this%running_gradient%x(:,step+1) = &
               this%running_gradient%x(:,step+1) + ws * state_gradient%x
          if (step == this%n_steps) this%terminal_gradient%x = &
               this%terminal_gradient%x + this%dt * ws * state_gradient%x
       end if
    end do
    if (present(constraints)) then
       if (.not. this%has_volume_constraint) then
          constraints(1) = -1.0_rp
       else if (this%volume_is_max) then
          constraints(1) = this%candidate_volume / this%volume_domain - this%volume_limit
       else
          constraints(1) = this%volume_limit - this%candidate_volume / this%volume_domain
       end if
    end if
    objective = this%objective_value
    this%objectives_ready = .true.
    call neko_scratch_registry%relinquish_vector([state_index, state_gradient_index])
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%relinquish_vector(enriched_state_gradient_index)
    end if
    nullify(state); nullify(state_gradient); nullify(enriched_state_gradient)
  end subroutine rom_problem_compute_objectives

  !> Integrate the reduced discrete adjoint backward through stored states.
  subroutine rom_problem_run_backward_unsteady(this)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), pointer :: lambda, state
    integer :: lambda_index, state_index
    integer :: step
    real(kind=rp) :: timer_start
    if (.not. this%objectives_ready) call neko_error( &
         'ROM adjoint requested before compute_objectives')
    if (this%forward_constrained_enriched) then
       call rom_problem_run_enriched_backward(this)
       return
    end if
    call this%adjoint%free(); call this%lambda_sum%free(); call this%correlation%free()
    call this%adjoint%init(this%states%get_nrows(), this%n_steps + 1)
    call this%lambda_sum%init(this%states%get_nrows())
    call this%correlation%init(this%states%get_nrows(), this%states%get_nrows())
    timer_start = real(MPI_WTIME(),rp)
    if (this%urans_closure_enabled) then
       call this%rom%discrete_adjoint_bdf1(this%states, this%dt, &
            this%running_gradient, this%terminal_gradient, this%adjoint, &
            this%lambda_history, closure=this%urans_bdf1_closure)
    else
       call this%rom%discrete_adjoint_bdf1(this%states, this%dt, &
            this%running_gradient, this%terminal_gradient, this%adjoint, &
            this%lambda_history)
    end if
    this%exact_adjoint_seconds = this%exact_adjoint_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    timer_start = real(MPI_WTIME(),rp)
    this%lambda_sum%x = 0.0_rp
    this%correlation%x = 0.0_rp
    do step = 1, this%n_steps
       if (step == 1) then
          call neko_scratch_registry%request_vector(lambda, lambda_index, &
               this%states%get_nrows(), .true.)
          call neko_scratch_registry%request_vector(state, state_index, &
               this%states%get_nrows(), .true.)
       end if
       ! Reuse the transpose-solve vector accumulated during the backward
       ! recursion; this is the coefficient in the implicit design derivative.
       state%x = this%states%x(:,step+1)
       lambda%x = this%lambda_history%x(:,step)
       this%lambda_sum%x = this%lambda_sum%x + lambda%x
       call add_outer_product(this%correlation, lambda, state, 1.0_rp)
    end do
    this%temporal_correlation_seconds = this%temporal_correlation_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    this%backward_ready = .true.
    if (this%write_trajectory_fields .and. this%rom_outputs_initialized) &
         call rom_problem_write_adjoint_trajectory(this)
    call neko_scratch_registry%relinquish_vector([lambda_index, state_index])
    nullify(lambda); nullify(state)
  end subroutine rom_problem_run_backward_unsteady

  !> Run both enriched and exact reference adjoints on the stored trajectory.
  !! `adjoint` is the independently restricted adjoint-POD solve used when
  !! `sensitivity_source=projected_adjoint`; `exact_adjoint` remains the
  !! exact discrete adjoint of the forward Galerkin ROM for diagnostics and
  !! the selectable `exact_galerkin` sensitivity source.
  subroutine rom_problem_run_enriched_backward(this)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t), allocatable :: convection_jacobian(:)
    type(matrix_t) :: projected_lambda_history, projected_linear
    type(vector_t), pointer :: lambda, state
    type(vector_t), pointer :: exact_lambda
    integer :: lambda_index, state_index, exact_lambda_index
    integer :: step, e, r, k
    logical :: need_exact_adjoint, need_projected_adjoint
    logical :: need_projected_correlations
    logical :: can_reuse_tensor
    real(kind=rp) :: timer_start

    e = this%enriched_adjoint_rank
    r = this%states%get_nrows()
    if (this%urans_closure_enabled .and. &
         (this%sensitivity_source == 'projected_adjoint' .or. &
          this%diagnostic_audit)) then
       call neko_error('URANS frozen-closure sensitivity supports exact_galerkin; '// &
            'projected_adjoint and diagnostic_audit omit the time-varying closure')
    end if
    call this%adjoint%free(); call this%exact_adjoint%free()
    call this%enriched_lambda_sum%free(); call this%enriched_correlation%free()
    call this%lambda_sum%free(); call this%correlation%free()
    need_exact_adjoint = this%urans_closure_enabled .or. this%diagnostic_audit .or. &
         this%sensitivity_source == 'exact_algebraic' .or. &
         this%sensitivity_source == 'exact_galerkin'
    ! F:F and E:E keep their exact Galerkin adjoints with memory history.
    ! F:A and F:E use the projected path. Memory history is omitted from this
    ! approximation; an instantaneous memory_A is included only when the
    ! explicit project_adjoint_closure option is selected.
    need_projected_adjoint = .not. this%urans_closure_enabled .and. &
         (.not. this%spatial_closure_enabled .or. this%forward_constrained_enriched) .and. &
         (.not. this%memory_closure_enabled .or. this%forward_constrained_enriched) .and. &
         (this%diagnostic_audit .or. &
         this%sensitivity_source == 'projected_adjoint' .or. &
         this%write_trajectory_fields .or. this%enable_output)
    need_projected_correlations = .not. this%urans_closure_enabled .and. &
         (.not. this%spatial_closure_enabled .or. this%forward_constrained_enriched) .and. &
         (.not. this%memory_closure_enabled .or. this%forward_constrained_enriched) .and. &
         (this%diagnostic_audit .or. &
         this%sensitivity_source == 'projected_adjoint')
    this%exact_adjoint_seconds = 0.0_rp
    this%projected_tensor_assembly_seconds = 0.0_rp
    this%projected_tensor_cache_hit = 0.0_rp
    this%projected_adjoint_integration_seconds = 0.0_rp
    this%temporal_correlation_seconds = 0.0_rp
    if (need_exact_adjoint) then
       call this%exact_adjoint%init(r, this%n_steps + 1)
       timer_start = real(MPI_WTIME(),rp)
       if (this%urans_closure_enabled) then
          call this%rom%discrete_adjoint_bdf1(this%states, this%dt, &
               this%running_gradient, this%terminal_gradient, this%exact_adjoint, &
               this%lambda_history, closure=this%urans_bdf1_closure)
       else
          call this%rom%discrete_adjoint_bdf1(this%states, this%dt, &
               this%running_gradient, this%terminal_gradient, this%exact_adjoint, &
               this%lambda_history)
       end if
       this%exact_adjoint_seconds = real(MPI_WTIME(),rp) - timer_start
       call this%lambda_sum%free(); call this%correlation%free()
       call this%lambda_sum%init(r)
       call this%correlation%init(r, r)
    end if

    if (need_projected_adjoint) then
       call this%adjoint%init(e, this%n_steps + 1)
       call projected_linear%init(e,e)
       projected_linear%x = this%enriched_fixed_linear%x
       if (this%memory_closure_enabled .and. this%project_adjoint_closure) then
          if (this%memory_closure_use_history) call neko_error( &
               'projected memory closure requires use_history=false')
          if (.not. allocated(this%memory_A)) call neko_error( &
               'projected memory closure operator has not been fitted')
          call rom_problem_project_adjoint_residual_operator( &
               this, this%trial_mass, this%memory_A, projected_linear)
       end if
       if (need_projected_correlations) then
          call this%enriched_lambda_sum%init(e)
          call this%enriched_correlation%init(e, r)
       end if

       ! Assemble each dynamic Jacobian slice C_k directly. The helper forms
       ! every (forward mode k, adjoint perturbation j) field once and reduces
       ! the complete packed tensor. Lift-linearized terms remain in the
       ! fixed E-space linear operator.
       allocate(convection_jacobian(r))
       do k = 1, r
          call convection_jacobian(k)%init(e,e)
       end do
       can_reuse_tensor = this%projected_tensor_cache_valid .and. &
            .not. this%basis_transform_adaptive .and. &
            (NEKO_BCKND_DEVICE .eq. 0 .or. this%dealias) .and. &
            this%projected_tensor_cache_forward_rank == r .and. &
            this%projected_tensor_cache_adjoint_rank == e
       if (can_reuse_tensor) then
          if (allocated(this%projected_convection_cache)) then
             can_reuse_tensor = size(this%projected_convection_cache) == r
          else
             can_reuse_tensor = .false.
          end if
       end if
       if (can_reuse_tensor) then
          do k = 1, r
             convection_jacobian(k)%x = this%projected_convection_cache(k)%x
          end do
          this%projected_tensor_cache_hit = 1.0_rp
       else
          this%projected_tensor_cache_valid = .false.
          timer_start = real(MPI_WTIME(),rp)
          if (this%dealias) then
             if (this%has_scalar) then
                call rom_assemble_linearized_convection_tensor( &
                     this%convection_gl%weights, this%convection_gl%velocity_modes, &
                     this%convection_gl%velocity_gradients, this%convection_gl%scalar_modes, &
                     this%convection_gl%scalar_gradients, this%convection_gl%test_velocity_modes, &
                     this%convection_gl%test_velocity_gradients, this%convection_gl%test_scalar_modes, &
                     this%convection_gl%test_scalar_gradients, this%scalar_metric_weight, &
                     convection_jacobian)
             else
                call rom_assemble_linearized_convection_tensor( &
                     this%convection_gl%weights, this%convection_gl%velocity_modes, &
                     this%convection_gl%velocity_gradients, &
                     adjoint_velocity_modes=this%convection_gl%test_velocity_modes, &
                     adjoint_velocity_gradients=this%convection_gl%test_velocity_gradients, &
                     scalar_weight=this%scalar_metric_weight, tensor=convection_jacobian)
             end if
          else
             if (this%has_scalar) then
                call rom_assemble_linearized_convection_tensor( &
                     this%weights, this%velocity_modes, this%velocity_gradients, &
                     this%scalar_modes, this%scalar_gradients, this%test_velocity_modes, &
                     this%test_velocity_gradients, this%test_scalar_modes, &
                     this%test_scalar_gradients, this%scalar_metric_weight, &
                     convection_jacobian)
             else
                call rom_assemble_linearized_convection_tensor( &
                     this%weights, this%velocity_modes, this%velocity_gradients, &
                     adjoint_velocity_modes=this%test_velocity_modes, &
                     adjoint_velocity_gradients=this%test_velocity_gradients, &
                     scalar_weight=this%scalar_metric_weight, tensor=convection_jacobian)
             end if
          end if
          this%projected_tensor_assembly_seconds = real(MPI_WTIME(),rp) - timer_start
          if (.not. this%basis_transform_adaptive .and. &
               (NEKO_BCKND_DEVICE .eq. 0 .or. this%dealias)) then
             if (allocated(this%projected_convection_cache)) then
                do k = 1, size(this%projected_convection_cache)
                   call this%projected_convection_cache(k)%free()
                end do
                deallocate(this%projected_convection_cache)
             end if
             allocate(this%projected_convection_cache(r))
             do k = 1, r
                call this%projected_convection_cache(k)%init(e,e)
                this%projected_convection_cache(k)%x = convection_jacobian(k)%x
             end do
             this%projected_tensor_cache_forward_rank = r
             this%projected_tensor_cache_adjoint_rank = e
             this%projected_tensor_cache_valid = .true.
          end if
       end if

       ! Integrate without retaining Nt dense Jacobians. Keep residual
       ! multipliers only when projected sensitivity or audit needs them.
       timer_start = real(MPI_WTIME(),rp)
       if (need_projected_correlations) then
          call this%enriched_adjoint_model%discrete_adjoint_bdf1_tensor( &
               this%states, this%dt, this%enriched_running_gradient, &
               this%enriched_terminal_gradient, projected_linear, &
               convection_jacobian, this%adjoint, projected_lambda_history)
       else
          call this%enriched_adjoint_model%discrete_adjoint_bdf1_tensor( &
               this%states, this%dt, this%enriched_running_gradient, &
               this%enriched_terminal_gradient, projected_linear, &
               convection_jacobian, this%adjoint)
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
       if (this%n_steps > 0) then
          if (need_projected_correlations) &
               call neko_scratch_registry%request_vector(lambda, lambda_index, e, .true.)
          call neko_scratch_registry%request_vector(state, state_index, r, .true.)
          if (need_exact_adjoint) call neko_scratch_registry%request_vector( &
               exact_lambda, exact_lambda_index, r, .true.)
       end if
       do step = 1, this%n_steps
          state%x = this%states%x(:,step+1)
          if (need_projected_correlations) then
             lambda%x = projected_lambda_history%x(:,step)
             this%enriched_lambda_sum%x = this%enriched_lambda_sum%x + lambda%x
             call add_outer_product(this%enriched_correlation, lambda, state, 1.0_rp)
          end if
          if (need_exact_adjoint) then
             exact_lambda%x = this%lambda_history%x(:,step)
             this%lambda_sum%x = this%lambda_sum%x + exact_lambda%x
             call add_outer_product(this%correlation, exact_lambda, state, 1.0_rp)
          end if
       end do
       if (this%n_steps > 0) then
          if (need_projected_correlations) &
               call neko_scratch_registry%relinquish_vector(lambda_index)
          if (need_exact_adjoint) then
             call neko_scratch_registry%relinquish_vector([state_index, exact_lambda_index])
          else
             call neko_scratch_registry%relinquish_vector(state_index)
          end if
       end if
       nullify(lambda); nullify(state); nullify(exact_lambda)
       this%temporal_correlation_seconds = real(MPI_WTIME(),rp) - timer_start
    end if
    this%backward_ready = .true.
    if (this%write_trajectory_fields .and. this%rom_outputs_initialized) &
         call rom_problem_write_adjoint_trajectory(this)
    if (allocated(convection_jacobian)) then
       do k = 1, size(convection_jacobian)
          call convection_jacobian(k)%free()
       end do
       deallocate(convection_jacobian)
    end if
    call projected_lambda_history%free()
  end subroutine rom_problem_run_enriched_backward

  !> Assemble the mapped full-dimensional ROM design sensitivity density.
  subroutine rom_problem_compute_density(this, density, source)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: density
    character(len=*), intent(in), optional :: source
    type(vector_t), pointer :: lift_square, direct, masked_direct, product, component_sum
    type(vector_ptr_t) :: mode_sum(3)
    integer :: lift_square_index, direct_index, masked_direct_index, product_index
    integer :: component_sum_index, mode_sum_index(3)
    integer :: i, j, c, r, e, n
    logical :: use_projected
    character(len=32) :: source_name

    source_name = this%sensitivity_source
    if (present(source)) source_name = trim(source)
    if (source_name /= 'exact_galerkin' .and. source_name /= 'projected_adjoint' .and. &
         source_name /= 'lagged_basis' .and. source_name /= 'exact_algebraic') &
         call neko_error('unknown ROM sensitivity source')
    if (source_name == 'exact_algebraic' .and. &
         (.not. this%experimental_algebraic .or. .not. this%basis_transform_adaptive)) &
         call neko_error('exact_algebraic sensitivity requires algebraic adaptive modes')
    use_projected = this%forward_constrained_enriched .and. &
         source_name == 'projected_adjoint'
    if (source_name == 'projected_adjoint' .and. .not. this%forward_constrained_enriched) &
         call neko_error('projected_adjoint requires independent forward and adjoint spaces')
    if (source_name == 'lagged_basis' .and. this%forward_constrained_enriched) &
         call neko_error('lagged_basis is unavailable for independently projected adjoints')
    if (this%experimental_algebraic .and. source_name == 'exact_galerkin') &
         call neko_error('adaptive Galerkin sensitivities must select exact_algebraic or lagged_basis')
    r = this%mass%get_nrows(); n = this%weights%size()
    e = this%enriched_adjoint_rank
    if (use_projected) then
       if (this%enriched_lambda_sum%size() /= e .or. &
            this%enriched_correlation%get_nrows() /= e .or. &
            this%enriched_correlation%get_ncols() /= r) call neko_error( &
            'projected-adjoint ROM sensitivity has inconsistent reduced shapes')
    end if
    if (density%size() /= n) call density%init(n)
       call vector_cmult(density, 0.0_rp)
    mode_sum_index = 0
    call neko_scratch_registry%request_vector(lift_square, lift_square_index, n, .true.)
    call neko_scratch_registry%request_vector(direct, direct_index, n, .true.)
    call neko_scratch_registry%request_vector(masked_direct, masked_direct_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    call neko_scratch_registry%request_vector(component_sum, component_sum_index, n, .true.)
    call vector_vdot3(lift_square, this%lift_velocity(1), this%lift_velocity(2), &
         this%lift_velocity(3), this%lift_velocity(1), this%lift_velocity(2), &
         this%lift_velocity(3))
    direct = 0.0_rp
    if (this%has_brinkman) then
       call vector_cmult2(direct, lift_square, this%cost_total)
       do c = 1, 3
          call neko_scratch_registry%request_vector(mode_sum(c)%ptr, mode_sum_index(c), &
               n, .true.)
          mode_sum(c)%ptr = 0.0_rp
          do j = 1, r
             call vector_add2s2(mode_sum(c)%ptr, this%velocity_modes(c,j), &
                  this%cost_sum_a%x(j))
          end do
          call vector_col3(component_sum, this%lift_velocity(c), mode_sum(c)%ptr)
          call vector_add2s2(direct, component_sum, 2.0_rp)
       end do
       do j = 1, r
          do c = 1, r
             component_sum = 0.0_rp
             call vector_col3(component_sum, this%velocity_modes(1,j), &
                  this%velocity_modes(1,c))
             call vector_col3(product, this%velocity_modes(2,j), this%velocity_modes(2,c))
             call vector_add2(component_sum, product)
             call vector_col3(product, this%velocity_modes(3,j), this%velocity_modes(3,c))
             call vector_add2(component_sum, product)
             call vector_add2s2(direct, component_sum, this%cost_sum_aa%x(j,c))
          end do
       end do
       call vector_col3(masked_direct, this%brinkman_mask, direct)
       call vector_cmult(masked_direct, 0.5_rp / &
            max(this%brinkman_domain, tiny(1.0_rp)))
       density = masked_direct
    end if
    ! The state-dependent design term is differentiated through the selected
    ! reduced adjoint.  The exact branch uses the adjoint of the restricted
    ! forward Galerkin map.  The projected branch contracts the independently
    ! integrated V_a adjoint against the V_a--V_f Brinkman cross terms.
    if (use_projected) then
       do i = 1, e
          component_sum = 0.0_rp
          do c = 1, 3
             call vector_col3(product, this%test_velocity_modes(c,i), &
                  this%lift_velocity(c))
             call vector_add2(component_sum, product)
          end do
          call vector_add2s2(density, component_sum, -this%dt * &
               this%enriched_lambda_sum%x(i))
          do j = 1, r
             component_sum = 0.0_rp
             do c = 1, 3
                call vector_col3(product, this%test_velocity_modes(c,i), &
                     this%velocity_modes(c,j))
                call vector_add2(component_sum, product)
             end do
             call vector_add2s2(density, component_sum, -this%dt * &
                  this%enriched_correlation%x(i,j))
          end do
       end do
    else
       do j = 1, r
          component_sum = 0.0_rp
          do c = 1, 3
             if (this%forward_constrained_enriched) then
                call vector_col3(product, this%velocity_modes(c,j), &
                     this%lift_velocity(c))
             else
                call vector_col3(product, this%test_velocity_modes(c,j), &
                     this%lift_velocity(c))
             end if
             call vector_add2(component_sum, product)
          end do
          call vector_add2s2(density, component_sum, -this%dt * this%lambda_sum%x(j))
          do c = 1, r
             component_sum = 0.0_rp
             do n = 1, 3
                if (this%forward_constrained_enriched) then
                   call vector_col3(product, this%velocity_modes(n,j), &
                        this%velocity_modes(n,c))
                else
                   call vector_col3(product, this%test_velocity_modes(n,j), &
                        this%velocity_modes(n,c))
                end if
                call vector_add2(component_sum, product)
             end do
             call vector_add2s2(density, component_sum, -this%dt * &
                  this%correlation%x(j,c))
          end do
       end do
    end if
    if (this%basis_transform_adaptive .and. &
         (source_name == 'exact_galerkin' .or. source_name == 'exact_algebraic') .and. &
         abs(this%basis_transform_tau) > &
         10.0_rp * epsilon(1.0_rp)) then
       call rom_problem_add_adaptive_mode_density(this, density)
    end if
    do c = 1, 3
       if (mode_sum_index(c) > 0) then
          call neko_scratch_registry%relinquish_vector(mode_sum_index(c))
          call mode_sum(c)%free()
       end if
    end do
    call neko_scratch_registry%relinquish_vector([lift_square_index, direct_index, &
         masked_direct_index, product_index, component_sum_index])
    nullify(lift_square); nullify(direct); nullify(masked_direct)
    nullify(product); nullify(component_sum)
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
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), intent(inout) :: density
    type(vector_t), allocatable :: mode_value(:, :), mode_gradient(:, :, :)
    type(vector_t), allocatable :: initial_hom(:)
    real(kind=rp), allocatable :: mass_moment(:, :), lambda_moment(:), old_moment(:, :)
    real(kind=rp), allocatable :: quadratic_moment(:, :, :), new_moment(:, :)
    real(kind=rp), allocatable :: viscous_first(:), viscous_second(:, :)
    real(kind=rp), allocatable :: brinkman_first(:), brinkman_second(:, :)
    real(kind=rp), allocatable :: velocity_panel(:, :, :), scalar_panel(:, :)
    real(kind=rp), allocatable :: test_panel(:, :, :), advect_panel(:, :, :)
    real(kind=rp), allocatable :: scalar_contract_panel(:, :)
    real(kind=rp), allocatable :: k_panel(:, :), kt_panel(:, :)
    type(vector_t), pointer :: lambda, state_old, state_new, delta_state
    type(vector_t), pointer :: adjoint_initial, initial_cotangent
    type(vector_t), pointer :: product, product_two, current_chi, candidate_D, inv_D2
    type(vector_t), pointer :: total, projected_cotangent, transform_factor
    type(vector_t), pointer :: factor_cotangent
    type(vector_t) :: correction_cotangent(3)
    type(field_t), pointer :: field_work, transpose_work, cot_x, cot_y, cot_z
    type(field_t), pointer :: chi_field
    type(fluid_pnpn_t), pointer :: fluid
    integer :: n, r, c, d, i, j, k, p, pp, nb, panel_start, step
    integer :: lambda_index, state_old_index, state_new_index
    integer :: delta_state_index, adjoint_initial_index, initial_cotangent_index
    integer :: product_index, product_two_index, current_chi_index, candidate_D_index
    integer :: inv_D2_index, total_index, projected_cotangent_index
    integer :: transform_factor_index, field_work_index, transpose_work_index
    integer :: factor_cotangent_index
    integer :: cot_x_index, cot_y_index, cot_z_index
    real(kind=rp) :: nu, dt_step, timer_start, scalar_contract
    real(kind=rp) :: viscous_volume, brinkman_volume, viscous_time_weight
    real(kind=rp) :: brinkman_time_weight, wv, wb
    real(kind=rp) :: projection_residual, projection_linear_residual
    integer :: projection_iterations
    logical :: projection_converged
    logical :: cpu_contractions
    integer, parameter :: contraction_block = 256

    if (.not. this%basis_transform_adaptive) return
    if (this%petrov_galerkin) &
         call neko_error('exact adaptive pullback requires an equal-space Galerkin forward model')
    if (.not. this%reference_modes_saved) call neko_error( &
         'adaptive mode pullback has no immutable reference modes')
    if (.not. associated(this%simulation)) call neko_error( &
         'adaptive mode pullback has no bound simulation')

    select type (fluid_in => this%simulation%fluid)
    type is (fluid_pnpn_t)
       fluid => fluid_in
    class default
       call neko_error('adaptive mode pullback requires a Pn/Pn fluid')
    end select
    n = this%weights%size()
    r = this%mass%get_nrows()
    ! mxm_wrapper dispatches through LIBXSMM when Neko was configured with the
    ! XSMM backend. Use the packed BLAS path only when that backend is absent;
    ! the native vector path below remains the safe fallback otherwise.
    cpu_contractions = (NEKO_BCKND_DEVICE .eq. 0) .and. &
         (NEKO_BCKND_XSMM .eq. 0) .and. (rp == sp .or. rp == dp)
    if (size(this%velocity_modes, 2) /= r .or. &
         size(this%reference_velocity_modes, 2) /= r .or. &
         (size(this%test_velocity_modes,2) /= r .and. &
         .not. this%forward_constrained_enriched)) &
         call neko_error('adaptive mode pullback rank mismatch')

    nu = this%viscosity / this%density
    allocate(mode_value(3,r), mode_gradient(3,r,3), initial_hom(3))
    allocate(mass_moment(r,r), lambda_moment(r), old_moment(r,r), &
         quadratic_moment(r,r,r), new_moment(r,r), viscous_first(r), &
         viscous_second(r,r), brinkman_first(r), brinkman_second(r,r))
    mass_moment = 0.0_rp
    lambda_moment = 0.0_rp
    old_moment = 0.0_rp
    quadratic_moment = 0.0_rp
    new_moment = 0.0_rp
    viscous_first = 0.0_rp
    viscous_second = 0.0_rp
    brinkman_first = 0.0_rp
    brinkman_second = 0.0_rp
    do i = 1, r
       do c = 1, 3
          call mode_value(c,i)%init(n); mode_value(c,i) = 0.0_rp
          do d = 1, 3
             call mode_gradient(c,i,d)%init(n)
             mode_gradient(c,i,d) = 0.0_rp
          end do
       end do
    end do
    do c = 1, 3; call initial_hom(c)%init(n); end do

    call neko_scratch_registry%request_vector(lambda, lambda_index, r, .true.)
    call neko_scratch_registry%request_vector(state_old, state_old_index, r, .true.)
    call neko_scratch_registry%request_vector(state_new, state_new_index, r, .true.)
    call neko_scratch_registry%request_vector(delta_state, delta_state_index, r, .true.)
    call neko_scratch_registry%request_vector(adjoint_initial, adjoint_initial_index, r, .true.)
    call neko_scratch_registry%request_vector(initial_cotangent, initial_cotangent_index, r, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    call neko_scratch_registry%request_vector(product_two, product_two_index, n, .true.)
    call neko_scratch_registry%request_vector(current_chi, current_chi_index, n, .true.)
    call neko_scratch_registry%request_vector(candidate_D, candidate_D_index, n, .true.)
    call neko_scratch_registry%request_vector(inv_D2, inv_D2_index, n, .true.)
    call neko_scratch_registry%request_vector(total, total_index, n, .true.)
    call neko_scratch_registry%request_vector(projected_cotangent, projected_cotangent_index, n, .true.)
    call neko_scratch_registry%request_vector(transform_factor, transform_factor_index, n, .true.)
    if (this%basis_transform == 'vector_potential') &
         call neko_scratch_registry%request_vector(factor_cotangent, &
         factor_cotangent_index, n, .true.)
    if (this%basis_transform == 'vector_potential') then
       do c = 1, 3
          call correction_cotangent(c)%init(n)
       end do
    end if
    call neko_scratch_registry%request_field(field_work, field_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(transpose_work, transpose_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_x, cot_x_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_y, cot_y_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_z, cot_z_index, fluid%dm_Xh, .true.)

    chi_field => neko_registry%get_field('brinkman_amplitude')
    call field_to_vector(current_chi, chi_field)
    call vector_cmult2(candidate_D, current_chi, this%basis_transform_tau)
    call vector_cadd(candidate_D, 1.0_rp)
    inv_D2 = 1.0_rp
    product = 1.0_rp
    call vector_col2(product, candidate_D)
    call vector_col2(product, candidate_D)
    call vector_invcol2(inv_D2, product)
    call vector_cmult(inv_D2, this%basis_transform_tau)
    if (this%basis_transform == 'vector_potential') then
       call vector_copy(transform_factor, this%reference_D)
       call vector_invcol2(transform_factor, candidate_D)
       call vector_cadd(transform_factor, -1.0_rp)
    end if
    nullify(chi_field)

    ! The canonical initial condition is the same Neko field used for the
    ! reference reduced projection.  Only its homogeneous velocity part enters
    ! the velocity-mode pullback.
    do c = 1, 3
       select case (c)
       case (1); call field_copy(field_work, fluid%u)
       case (2); call field_copy(field_work, fluid%v)
       case (3); call field_copy(field_work, fluid%w)
       end select
       call field_add2s2(field_work, this%lift%velocity(c), -1.0_rp, n)
       call field_to_vector(initial_hom(c), field_work)
    end do
    ! With an independently selected adjoint basis, use the separately stored
    ! exact forward-ROM adjoint. Equal-space FF and E:E run that exact adjoint
    ! in `adjoint` directly.
    if (this%forward_constrained_enriched) then
       adjoint_initial%x = this%exact_adjoint%x(:,1)
    else
       adjoint_initial%x = this%adjoint%x(:,1)
    end if
    call this%rom%solve_mass_transpose(adjoint_initial, initial_cotangent)
    do i = 1, r
       do c = 1, 3
          call vector_add2s2(mode_value(c,i), initial_hom(c), initial_cotangent%x(i))
          do j = 1, r
             call vector_add2s2(mode_value(c,i), this%velocity_modes(c,j), &
                  -initial_cotangent%x(i) * this%initial_state%x(j))
             call vector_add2s2(mode_value(c,i), this%velocity_modes(c,j), &
                  -this%initial_state%x(i) * initial_cotangent%x(j))
          end do
       end do
    end do

    viscous_volume = window_measure(this, this%viscous_start, this%viscous_end)
    brinkman_volume = window_measure(this, this%brinkman_start, this%brinkman_end)
    ! Accumulate only reduced temporal moments in this sweep.  The adjoint and
    ! ROM states are reduced vectors, so no mesh-sized vector operation belongs
    ! in this loop.  The spatial cotangents below apply these moments once.
    do step = 1, this%n_steps
       state_old%x = this%states%x(:,step)
       state_new%x = this%states%x(:,step+1)
       delta_state%x = state_new%x - state_old%x
       lambda%x = this%lambda_history%x(:,step)

       do i = 1, r
          lambda_moment(i) = lambda_moment(i) + lambda%x(i)
          do j = 1, r
             mass_moment(i,j) = mass_moment(i,j) + lambda%x(i) * delta_state%x(j)
             old_moment(i,j) = old_moment(i,j) + lambda%x(i) * state_old%x(j)
             new_moment(i,j) = new_moment(i,j) + lambda%x(i) * state_new%x(j)
             do k = 1, r
                quadratic_moment(i,j,k) = quadratic_moment(i,j,k) + &
                     lambda%x(i) * state_old%x(j) * state_old%x(k)
             end do
          end do
       end do

       dt_step = this%time_start + real(step, rp) * this%dt
       viscous_time_weight = 0.0_rp
       brinkman_time_weight = 0.0_rp
       if (this%has_viscous) viscous_time_weight = objective_time_weight( &
            this%viscous_start, this%viscous_end, dt_step, viscous_volume, this%dt)
       if (this%has_brinkman) brinkman_time_weight = objective_time_weight( &
            this%brinkman_start, this%brinkman_end, dt_step, brinkman_volume, this%dt)
       wv = this%dt * viscous_time_weight * this%viscous_weight * this%viscosity / &
            max(this%viscous_domain, tiny(1.0_rp))
       wb = this%dt * brinkman_time_weight * this%brinkman_weight / &
            max(this%brinkman_domain, tiny(1.0_rp))
       if (this%has_viscous) then
          do i = 1, r
             viscous_first(i) = viscous_first(i) + wv * state_new%x(i)
             do j = 1, r
                viscous_second(i,j) = viscous_second(i,j) + &
                     wv * state_new%x(i) * state_new%x(j)
             end do
          end do
       end if
       if (this%has_brinkman) then
          do i = 1, r
             brinkman_first(i) = brinkman_first(i) + wb * state_new%x(i)
             do j = 1, r
                brinkman_second(i,j) = brinkman_second(i,j) + &
                     wb * state_new%x(i) * state_new%x(j)
             end do
          end do
       end if
    end do

    ! BDF mass matrix dependence: both test and trial mode occurrences.
    do i = 1, r
       do j = 1, r
          do c = 1, 3
             call vector_add2s2(mode_value(c,i), this%velocity_modes(c,j), -mass_moment(i,j))
             call vector_add2s2(mode_value(c,j), this%velocity_modes(c,i), -mass_moment(i,j))
          end do
       end do
    end do

    ! Explicit velocity lift convection and diffusion.
    do i = 1, r
       do c = 1, 3
          do d = 1, 3
             call rom_problem_add_product(mode_value(c,i), this%lift_velocity(d), &
                  this%lift_gradients(c,d), -this%dt * lambda_moment(i), product)
             call vector_add2s2(mode_gradient(c,i,d), this%lift_gradients(c,d), &
                  -this%dt * lambda_moment(i) * nu)
          end do
       end do
    end do
    do i = 1, r
       do j = 1, r
          do c = 1, 3
             do d = 1, 3
                call rom_problem_add_product(mode_value(c,i), this%lift_velocity(d), &
                     this%velocity_gradients(c,j,d), -this%dt * old_moment(i,j), product)
                call rom_problem_add_product(mode_value(c,i), this%velocity_modes(d,j), &
                     this%lift_gradients(c,d), -this%dt * old_moment(i,j), product)
                call rom_problem_add_product(mode_value(d,j), this%velocity_modes(c,i), &
                     this%lift_gradients(c,d), -this%dt * old_moment(i,j), product)
                call rom_problem_add_product(mode_gradient(c,j,d), this%velocity_modes(c,i), &
                     this%lift_velocity(d), -this%dt * old_moment(i,j), product)
             end do
          end do
       end do
    end do

    ! Quadratic velocity convection, contracted over time before spatial work.
    ! On CPU, fuse the three exact mode cotangents into one node-local reduced
    ! contraction. This avoids issuing three mesh-vector product/update pairs
    ! for every (i,j,k,c,d), while retaining all test, advecting and transported
    ! mode terms. The device path keeps the existing backend-aware vector ops.
    timer_start = real(MPI_WTIME(),rp)
    if (cpu_contractions) then
       allocate(velocity_panel(r,contraction_block,3), &
            test_panel(r,contraction_block,3), advect_panel(r,contraction_block,3), &
            k_panel(r,r), kt_panel(r,r))
       do panel_start = 1, n, contraction_block
          nb = min(contraction_block, n-panel_start+1)
          do d = 1, 3
             do j = 1, r
                do pp = 1, nb
                   p = panel_start + pp - 1
                   velocity_panel(j,pp,d) = this%velocity_modes(d,j)%x(p)
                end do
             end do
          end do
          do k = 1, r
             k_panel = quadratic_moment(:,:,k)
             kt_panel = transpose(k_panel)
             do d = 1, 3
                call mxm(k_panel, r, velocity_panel(:,:,d), r, test_panel(:,:,d), nb)
             end do
             do c = 1, 3
                call mxm(kt_panel, r, velocity_panel(:,:,c), r, advect_panel(:,:,c), nb)
             end do
             do c = 1, 3
                do d = 1, 3
                   ! K_k V_d and K_k^T V_c are shared across the other
                   ! component index, so each bounded panel GEMM is formed once.
                   do pp = 1, nb
                      p = panel_start + pp - 1
                      do i = 1, r
                         mode_value(c,i)%x(p) = mode_value(c,i)%x(p) - this%dt * &
                              this%velocity_gradients(c,k,d)%x(p) * test_panel(i,pp,d)
                      end do
                      do j = 1, r
                         mode_value(d,j)%x(p) = mode_value(d,j)%x(p) - this%dt * &
                              this%velocity_gradients(c,k,d)%x(p) * advect_panel(j,pp,c)
                      end do
                      scalar_contract = 0.0_rp
                      do j = 1, r
                         scalar_contract = scalar_contract + &
                              velocity_panel(j,pp,d) * advect_panel(j,pp,c)
                      end do
                      mode_gradient(c,k,d)%x(p) = mode_gradient(c,k,d)%x(p) - &
                           this%dt * scalar_contract
                   end do
                end do
             end do
          end do
       end do
       deallocate(velocity_panel, test_panel, advect_panel, k_panel, kt_panel)
    else
       do i = 1, r
          do j = 1, r
             do k = 1, r
                do c = 1, 3
                   do d = 1, 3
                      call rom_problem_add_product(mode_value(c,i), this%velocity_modes(d,j), &
                           this%velocity_gradients(c,k,d), -this%dt * quadratic_moment(i,j,k), product)
                      call rom_problem_add_product(mode_value(d,j), this%velocity_modes(c,i), &
                           this%velocity_gradients(c,k,d), -this%dt * quadratic_moment(i,j,k), product)
                      call rom_problem_add_product(mode_gradient(c,k,d), this%velocity_modes(c,i), &
                           this%velocity_modes(d,j), -this%dt * quadratic_moment(i,j,k), product)
                   end do
                end do
             end do
          end do
       end do
    end if
    this%velocity_mode_cotangent_seconds = this%velocity_mode_cotangent_seconds + &
         real(MPI_WTIME(),rp) - timer_start

    ! Implicit viscous and Brinkman terms at the new BDF1 state.
    do i = 1, r
       do j = 1, r
          do c = 1, 3
             do d = 1, 3
                call vector_add2s2(mode_gradient(c,i,d), this%velocity_gradients(c,j,d), &
                     -this%dt * nu * new_moment(i,j))
                call vector_add2s2(mode_gradient(c,j,d), this%velocity_gradients(c,i,d), &
                     -this%dt * nu * new_moment(i,j))
             end do
             call vector_col3(product, current_chi, this%velocity_modes(c,j))
             call vector_add2s2(mode_value(c,i), product, -this%dt * new_moment(i,j))
             call vector_col3(product, current_chi, this%velocity_modes(c,i))
             call vector_add2s2(mode_value(c,j), product, -this%dt * new_moment(i,j))
          end do
       end do
    end do
    do i = 1, r
       do c = 1, 3
          call vector_col3(product, current_chi, this%lift_velocity(c))
          call vector_add2s2(mode_value(c,i), product, -this%dt * lambda_moment(i))
       end do
    end do

    ! Windowed objective moments, applied once to each spatial mode.
    do i = 1, r
       do c = 1, 3
          do d = 1, 3
             call vector_col3(product, this%viscous_mask, this%lift_gradients(c,d))
             call vector_add2s2(mode_gradient(c,i,d), product, viscous_first(i))
             do j = 1, r
                call vector_col3(product, this%viscous_mask, this%velocity_gradients(c,j,d))
                call vector_add2s2(mode_gradient(c,i,d), product, viscous_second(i,j))
             end do
          end do
          call vector_col3(product, current_chi, this%lift_velocity(c))
          call vector_col3(product_two, this%brinkman_mask, product)
          call vector_add2s2(mode_value(c,i), product_two, brinkman_first(i))
          do j = 1, r
             call vector_col3(product, current_chi, this%velocity_modes(c,j))
             call vector_col3(product_two, this%brinkman_mask, product)
             call vector_add2s2(mode_value(c,i), product_two, brinkman_second(i,j))
          end do
       end do
    end do

    ! Scalar advection depends on velocity modes but not their gradients.
    if (this%has_scalar) then
       timer_start = real(MPI_WTIME(),rp)
       do i = 1, r
          do j = 1, r
             do d = 1, 3
                call rom_problem_add_product(mode_value(d,j), this%scalar_modes(i), &
                     this%scalar_lift_gradients(d), -this%dt * this%scalar_metric_weight * &
                     old_moment(i,j), product)
             end do
          end do
       end do
       if (cpu_contractions) then
          allocate(scalar_panel(r,contraction_block), &
               scalar_contract_panel(r,contraction_block), k_panel(r,r), kt_panel(r,r))
          do panel_start = 1, n, contraction_block
             nb = min(contraction_block, n-panel_start+1)
             do i = 1, r
                do pp = 1, nb
                   scalar_panel(i,pp) = this%scalar_modes(i)%x(panel_start+pp-1)
                end do
             end do
             do j = 1, r
                do i = 1, r
                   do k = 1, r
                      k_panel(i,k) = quadratic_moment(i,j,k)
                   end do
                end do
                kt_panel = transpose(k_panel)
                call mxm(kt_panel, r, scalar_panel, r, scalar_contract_panel, nb)
                do d = 1, 3
                   do pp = 1, nb
                      p = panel_start + pp - 1
                      scalar_contract = 0.0_rp
                      do k = 1, r
                         scalar_contract = scalar_contract + scalar_contract_panel(k,pp) * &
                              this%scalar_gradients(k,d)%x(p)
                      end do
                      mode_value(d,j)%x(p) = mode_value(d,j)%x(p) - this%dt * &
                           this%scalar_metric_weight * scalar_contract
                   end do
                end do
             end do
          end do
          deallocate(scalar_panel, scalar_contract_panel, k_panel, kt_panel)
       else
          do i = 1, r
             do j = 1, r
                do d = 1, 3
                   do k = 1, r
                      call rom_problem_add_product(mode_value(d,j), this%scalar_modes(i), &
                           this%scalar_gradients(k,d), -this%dt * this%scalar_metric_weight * &
                           quadratic_moment(i,j,k), product)
                   end do
                end do
             end do
          end do
       end if
       this%scalar_mode_cotangent_seconds = this%scalar_mode_cotangent_seconds + &
            real(MPI_WTIME(),rp) - timer_start
    end if

    ! Reverse the SEM gradient.  cdtp is Neko's device-aware transpose of the
    ! elemental derivative and includes the SEM quadrature weight used by the
    ! reduced contractions.
    do i = 1, r
       timer_start = real(MPI_WTIME(),rp)
       do c = 1, 3
          total = 0.0_rp
          call vector_col3(product, this%weights, mode_value(c,i))
          call vector_copy(total, product)
          do d = 1, 3
             call vector_to_field(field_work, mode_gradient(c,i,d))
             if (d == 1) then
                call cdtp(transpose_work%x, field_work%x, fluid%c_Xh%drdx, &
                     fluid%c_Xh%dsdx, fluid%c_Xh%dtdx, fluid%c_Xh)
             else if (d == 2) then
                call cdtp(transpose_work%x, field_work%x, fluid%c_Xh%drdy, &
                     fluid%c_Xh%dsdy, fluid%c_Xh%dtdy, fluid%c_Xh)
             else
                call cdtp(transpose_work%x, field_work%x, fluid%c_Xh%drdz, &
                     fluid%c_Xh%dsdz, fluid%c_Xh%dtdz, fluid%c_Xh)
             end if
             call field_to_vector(product, transpose_work)
             call vector_add2(total, product)
          end do
          select case (c)
          case (1); call vector_to_field(cot_x, total)
          case (2); call vector_to_field(cot_y, total)
          case (3); call vector_to_field(cot_z, total)
          end select
       end do
       this%derivative_transpose_seconds = this%derivative_transpose_seconds + &
            real(MPI_WTIME(),rp) - timer_start
       timer_start = real(MPI_WTIME(),rp)
       if (this%basis_transform == 'projected') then
          call rom_project_velocity_cotangent(fluid, cot_x, cot_y, cot_z, &
               projection_residual, linear_residual = projection_linear_residual, &
               iterations = projection_iterations, converged = projection_converged)
          if (projection_residual > this%admissibility_tolerance .or. &
               .not. projection_converged) then
             call neko_error('adaptive mode pullback projection failed its continuity gate')
          end if
       end if
       if (this%basis_transform == 'vector_potential') then
          call field_to_vector(correction_cotangent(1), cot_x)
          call field_to_vector(correction_cotangent(2), cot_y)
          call field_to_vector(correction_cotangent(3), cot_z)
          factor_cotangent = 0.0_rp
          call this%reference_forward_potential%pullback( &
               this%reference_potential_forward_map(i), transform_factor, &
               correction_cotangent, factor_cotangent)
          call vector_col3(total, factor_cotangent, inv_D2)
          call vector_col3(total, total, this%reference_D)
          call vector_invcol2(total, this%weights)
          call vector_add2s2(density, total, -1.0_rp)
       else
          call vector_cmult2(transform_factor, this%reference_D, 1.0_rp)
          do c = 1, 3
             select case (c)
             case (1); call field_to_vector(projected_cotangent, cot_x)
             case (2); call field_to_vector(projected_cotangent, cot_y)
             case (3); call field_to_vector(projected_cotangent, cot_z)
             end select
             call vector_col3(product, transform_factor, this%reference_velocity_modes(c,i))
             call vector_col3(product_two, product, inv_D2)
             call vector_col3(total, product_two, projected_cotangent)
             if (this%experimental_algebraic) then
                ! The design mapping consumes a pointwise sensitivity density.
                ! The accumulated spatial cotangent is the assembled Euclidean
                ! covector, so remove one SEM weight here; map_backward then
                ! applies its metric once, matching the direct design derivative.
                call vector_invcol2(total, this%weights)
             end if
             call vector_add2s2(density, total, -1.0_rp)
          end do
       end if
       if (this%basis_transform == 'vector_potential') then
          this%potential_transpose_seconds = this%potential_transpose_seconds + &
               real(MPI_WTIME(),rp) - timer_start
       end if
       this%basis_transform_pullback_seconds = &
            this%basis_transform_pullback_seconds + real(MPI_WTIME(),rp) - timer_start
    end do

    call neko_scratch_registry%relinquish_field([field_work_index, transpose_work_index, &
         cot_x_index, cot_y_index, cot_z_index])
    call neko_scratch_registry%relinquish_vector([lambda_index, &
         state_old_index, state_new_index, delta_state_index, adjoint_initial_index, &
         initial_cotangent_index, product_index, product_two_index, current_chi_index, &
         candidate_D_index, inv_D2_index, total_index, projected_cotangent_index, &
         transform_factor_index])
    if (this%basis_transform == 'vector_potential') &
         call neko_scratch_registry%relinquish_vector(factor_cotangent_index)
    if (this%basis_transform == 'vector_potential') then
       do c = 1, 3
          call correction_cotangent(c)%free()
       end do
    end if
    do i = 1, r
       do c = 1, 3
          call mode_value(c,i)%free()
          do d = 1, 3; call mode_gradient(c,i,d)%free(); end do
       end do
    end do
    do c = 1, 3
       call initial_hom(c)%free()
    end do
    deallocate(mode_value, mode_gradient, initial_hom)
    nullify(lambda); nullify(state_old); nullify(state_new)
    nullify(delta_state); nullify(adjoint_initial); nullify(initial_cotangent)
    nullify(product); nullify(product_two); nullify(current_chi); nullify(candidate_D)
    nullify(inv_D2); nullify(total); nullify(projected_cotangent); nullify(transform_factor)
    nullify(factor_cotangent)
    nullify(field_work); nullify(transpose_work); nullify(cot_x); nullify(cot_y); nullify(cot_z)
    nullify(fluid)
  end subroutine rom_problem_add_adaptive_mode_density

  !> Add a scaled pointwise product to a mesh-sized mode cotangent.
  subroutine rom_problem_add_product(target, left, right, scale, work)
    type(vector_t), intent(inout) :: target
    type(vector_t), intent(in) :: left, right
    real(kind=rp), intent(in) :: scale
    type(vector_t), intent(inout) :: work
    if (abs(scale) <= tiny(1.0_rp)) return
    call vector_col3(work, left, right)
    call vector_add2s2(target, work, scale)
  end subroutine rom_problem_add_product

  !> Measure the configured objective time window on the ROM time grid.
  real(kind=rp) function window_measure(this, start_time, end_time) result(value)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), intent(in) :: start_time, end_time
    integer :: step
    real(kind=rp) :: t
    value = 0.0_rp
    do step = 1, this%n_steps
       t = this%time_start + real(step, rp) * this%dt
       if (t >= start_time - 1.0e-6_rp*this%dt .and. &
            t <= min(end_time, this%time_end) + 1.0e-6_rp*this%dt) &
            value = value + this%dt
    end do
  end function window_measure

  !> Return the normalised quadrature weight at one objective time.
  real(kind=rp) function objective_time_weight(start_time, end_time, &
       time_value, measure, dt) result(value)
    real(kind=rp), intent(in) :: start_time, end_time, time_value, measure, dt
    real(kind=rp) :: tolerance
    value = 0.0_rp
    tolerance = 1.0e-6_rp * dt
    if (measure > 0.0_rp .and. time_value >= start_time - tolerance .and. &
         time_value <= end_time + tolerance) value = 1.0_rp / measure
  end function objective_time_weight

  !> Parse the supported viscous and Brinkman objective configurations.
  subroutine read_rom_objectives(this, parameters, dealias_fallback)
    class(rom_problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    logical, intent(in) :: dealias_fallback
    type(json_file) :: item
    character(len=:), allocatable :: typ, mask_name
    real(kind=rp) :: weight, start_time, end_time
    integer :: n_items, i

    this%has_viscous = .false.
    this%has_brinkman = .false.
    this%has_scalar_mixing = .false.
    if (.not. parameters%valid_path('optimization.objectives')) then
       call neko_error('rom_mma requires a supported objective')
    end if
    call parameters%info('optimization.objectives', n_children = n_items)
    do i = 1, n_items
       call json_extract_item(parameters, 'optimization.objectives', i, item)
       call json_get(item, 'type', typ)
       call json_get_or_default(item, 'weight', weight, 1.0_rp)
       call json_get_or_default(item, 'mask_name', mask_name, '')
       call json_get_or_default(item, 'start_time', start_time, 0.0_rp)
       call json_get_or_default(item, 'end_time', end_time, huge(0.0_rp))
       select case (trim(typ))
       case ('viscous_dissipation')
          if (this%has_viscous) call neko_error('duplicate viscous objective')
          this%has_viscous = .true.
          this%viscous_weight = weight
          this%viscous_start = start_time
          this%viscous_end = end_time
          this%viscous_mask_name = trim(mask_name)
       case ('brinkman_dissipation')
          if (this%has_brinkman) call neko_error('duplicate Brinkman objective')
          this%has_brinkman = .true.
          this%brinkman_weight = weight
          this%brinkman_start = start_time
          this%brinkman_end = end_time
          this%brinkman_mask_name = trim(mask_name)
          block
             logical :: dealias_sensitivity, dealias_forcing
             ! Match the full-order objective's actual defaults.  With
             ! dealiased DNS convection, explicitly disable both options
             ! to retain the native-GLL Brinkman objective.
             call json_get_or_default(item, 'dealias_sensitivity', &
                  dealias_sensitivity, dealias_fallback)
             call json_get_or_default(item, 'dealias_forcing', &
                  dealias_forcing, dealias_fallback)
             if (dealias_sensitivity .or. dealias_forcing .or. &
                  dealias_sensitivity .neqv. dealias_forcing) then
                call neko_error('ROM Brinkman objective requires identical '&
                     //'native-GLL dealias_sensitivity=false and '&
                     //'dealias_forcing=false')
             end if
          end block
       case ('scalar_mixing')
          if (this%has_scalar_mixing) call neko_error('duplicate scalar mixing objective')
          this%has_scalar_mixing = .true.
          this%scalar_mixing_weight = weight
          this%scalar_mixing_start = start_time
          this%scalar_mixing_end = end_time
          this%scalar_mixing_mask_name = trim(mask_name)
          call json_get_or_default(item, 'target_concentration', &
               this%scalar_reference_value, 0.5_rp)
       case default
          call neko_error('unsupported objective in rom_mma: ' // trim(typ))
       end select
    end do
    if (.not. this%has_viscous .and. .not. this%has_brinkman .and. &
         .not. this%has_scalar_mixing) then
       call neko_error('rom_mma found no supported objective')
    end if
  end subroutine read_rom_objectives

  !> Parse the optional supported volume constraint configuration.
  subroutine read_rom_constraint(this, parameters)
    class(rom_problem_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    type(json_file) :: item
    character(len=:), allocatable :: typ, mask_name
    logical :: is_max
    real(kind=rp) :: limit
    integer :: n_items

    this%has_volume_constraint = .false.
    this%volume_mask_name = ''
    this%volume_limit = 0.0_rp
    this%volume_is_max = .false.
    if (.not. parameters%valid_path('optimization.constraints')) return
    call parameters%info('optimization.constraints', n_children = n_items)
    if (n_items == 0) return
    if (n_items /= 1) call neko_error('rom_mma requires one volume constraint')
    call json_extract_item(parameters, 'optimization.constraints', 1, item)
    call json_get(item, 'type', typ)
    if (trim(typ) /= 'volume') call neko_error('rom_mma only supports a volume constraint')
    call json_get_or_default(item, 'mask_name', mask_name, '')
    call json_get(item, 'limit', limit)
    call json_get_or_default(item, 'is_max', is_max, .false.)
    if ('mapping' .in. item) call neko_error( &
         'ROM volume constraint does not support a separate mapping')
    this%volume_mask_name = trim(mask_name)
    this%volume_limit = limit
    this%volume_is_max = is_max
    this%has_volume_constraint = .true.
  end subroutine read_rom_constraint

  !> Rebuild basis and fixed operators after a full-order refresh.
  subroutine rom_problem_refresh(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), target, intent(inout) :: simulation
    this%simulation => simulation
    call rom_problem_load_local_basis(this, simulation)
    call rom_problem_assemble_fixed(this, simulation)
    call rom_problem_setup_masks(this, simulation)
    call rom_problem_assemble_objective_operators(this)
    if (this%urans_closure_enabled .and. .not. this%urans_closure_ready) &
         call neko_error('URANS closure was received but has no assembled ROM consumer; refusing a legacy ROM solve')
  end subroutine rom_problem_refresh

  !> Receive and construct the selected forward/adjoint basis spaces.
  subroutine rom_problem_load_local_basis(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: n_modes, n_fields, i
    real(kind=rp), allocatable :: local_basis(:, :)
    character(len=256) :: log_message
    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    if (this%uses_dual_basis) then
       call rom_problem_load_local_forward_constrained_basis(this, simulation)
       call rom_problem_receive_urans_closure(this, simulation)
       return
    end if
    if (this%petrov_galerkin) then
       call rom_problem_load_local_petrov_basis(this, simulation)
       call rom_problem_receive_urans_closure(this, simulation)
       return
    end if
    call rom_receive_basis(simulation%state_recover, simulation%fluid%u%x, &
         local_basis, n_modes, n_fields)
    call rom_problem_receive_urans_closure(this, simulation)
    if ((n_fields /= 3 .and. n_fields /= 4) .or. &
         (n_fields == 4 .and. .not. associated(simulation%scalars))) then
       call neko_error('ROM basis fields do not match the configured simulation')
    end if
    call rom_project_basis(simulation, local_basis, n_modes, n_fields)
    if (this%basis_forward_modes > 0) then
       if (this%basis_forward_modes > n_modes) call neko_error( &
            'basis.forward_modes exceeds the recovered POD rank')
       local_basis = local_basis(:,1:this%basis_forward_modes)
       n_modes = this%basis_forward_modes
    end if
    this%basis%n_fields = n_fields
    if (n_modes < 1) call neko_error('Python ROM peer returned an empty basis')
    this%basis%n_rows = size(local_basis, 1)
    this%basis%n_modes = n_modes
    this%rank_forward = n_modes
    this%rank_adjoint = n_modes
    this%rank_enriched = n_modes
    write(log_message, '("ROM basis selection: forward=",A,", adjoint=",A,", retained forward rank=",I0)') &
         trim(this%basis_forward), trim(this%basis_adjoint), this%rank_forward
    call neko_log%message(trim(log_message))
    if (this%basis%n_rows /= n_fields * simulation%fluid%u%dof%size()) then
       call neko_error('ROM basis rows do not match local velocity fields')
    end if
    call this%basis%modes%free()
    call this%basis%modes%init(size(local_basis,1), size(local_basis,2))
    this%basis%modes%x = local_basis
    ! The received matrix is host staging.  Retained mode vectors are uploaded
    ! once by assemble_fixed at the basis-refresh boundary.
    deallocate(local_basis)
  end subroutine rom_problem_load_local_basis

  !> Receive direct closure data after the selected physical basis payload.
  !! The order is shared by F:F and equal-space E:E basis handoffs.
  subroutine rom_problem_receive_urans_closure(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    if (.not. this%urans_closure_enabled) return
    call rom_problem_free_urans_closure(this)
    call simulation%state_recover%receive_urans_rom_closure( &
         simulation%current_design_iteration, this%has_scalar, &
         this%urans_closure_times, this%urans_closure_fields)
    this%urans_closure_fields_per_knot = 1 + merge(1, 0, this%has_scalar)
    this%urans_closure_outer_id = simulation%current_design_iteration
  end subroutine rom_problem_receive_urans_closure

  !> Check a handoff family with Neko's weighted native contractions.  This
  !! avoids rerunning within-family MGS when CPU input modes remain orthonormal
  !! after boundary projection.  Device builds deliberately use the existing
  !! backend orthonormalizer, which owns its transfers and collective rules.
  logical function rom_problem_family_mass_orthonormal(basis, n, mass, &
       scalar_weight, tolerance) result(is_orthonormal)
    real(kind=rp), intent(in) :: basis(:, :), mass(:), scalar_weight, tolerance
    integer, intent(in) :: n
    type(vector_t), allocatable :: modes(:, :)
    type(vector_t) :: weights
    real(kind=rp), allocatable :: local(:)
    integer :: r, n_fields, i, j, c, index
    real(kind=rp) :: error, value

    is_orthonormal = .false.
    if (NEKO_BCKND_DEVICE .eq. 1 .or. n < 1) return
    r = size(basis,2); n_fields = size(basis,1)/n
    if (r < 1 .or. size(basis,1) /= n*n_fields .or. &
         (n_fields /= 3 .and. n_fields /= 4) .or. size(mass) < n) return
    allocate(modes(n_fields,r), local(r*r))
    call weights%init(n)
    weights%x = mass(1:n)
    do j = 1, r
       do c = 1, n_fields
          call modes(c,j)%init(n)
          modes(c,j)%x = basis((c-1)*n+1:c*n,j)
       end do
    end do
    do j = 1, r
       do i = 1, r
          value = 0.0_rp
          do c = 1, 3
             value = value + rom_glsc3_local(modes(c,i), weights, modes(c,j))
          end do
          if (n_fields == 4) value = value + scalar_weight * &
               rom_glsc3_local(modes(4,i), weights, modes(4,j))
          index = i + (j-1)*r
          local(index) = value
       end do
    end do
    call rom_reduce_buffer(local)
    error = 0.0_rp
    do j = 1, r
       do i = 1, r
          if (i == j) then
             error = max(error, abs(local(i+(j-1)*r)-1.0_rp))
          else
             error = max(error, abs(local(i+(j-1)*r)))
          end if
       end do
    end do
    is_orthonormal = error <= tolerance
    do j = 1, r
       do c = 1, n_fields
          call modes(c,j)%free()
       end do
    end do
    call weights%free()
    deallocate(modes, local)
  end function rom_problem_family_mass_orthonormal

  !> Assemble only the small E-to-POD overlap matrices.  The streamed modes
  !! and retained E modes share Neko's local GLL decomposition here, so each
  !! rank forms its quadrature contraction and the native MPI reduction
  !! combines those small matrices.  No Python rank ordering or spatial shard
  !! reconstruction is involved.
  subroutine rom_problem_pod_overlaps(enriched, forward, adjoint, n, fields, &
       mass, scalar_weight, overlap_forward, overlap_adjoint)
    real(kind=rp), intent(in) :: enriched(:, :), forward(:, :), adjoint(:, :)
    integer, intent(in) :: n, fields
    real(kind=rp), intent(in) :: mass(:), scalar_weight
    real(kind=rp), allocatable, intent(out) :: overlap_forward(:, :), overlap_adjoint(:, :)
    real(kind=rp), allocatable :: local_forward(:), local_adjoint(:)
    integer :: re, rf, ra, i, j, c, q, k
    real(kind=rp) :: value

    re = size(enriched, 2); rf = size(forward, 2); ra = size(adjoint, 2)
    if (n < 1 .or. size(mass) < n .or. fields < 3 .or. fields > 4 .or. &
         size(enriched,1) /= n*fields .or. size(forward,1) /= n*fields .or. &
         size(adjoint,1) /= n*fields) call neko_error( &
         'POD coordinate overlap received inconsistent basis dimensions')
    allocate(overlap_forward(re,rf), overlap_adjoint(re,ra), &
         local_forward(re*rf), local_adjoint(re*ra))
    do j = 1, rf
       do i = 1, re
          value = 0.0_rp
          do c = 1, 3
             do q = 1, n
                value = value + mass(q)*enriched((c-1)*n+q,i)*forward((c-1)*n+q,j)
             end do
          end do
          if (fields == 4) then
             do q = 1, n
                value = value + scalar_weight*mass(q)*enriched(3*n+q,i)*forward(3*n+q,j)
             end do
          end if
          k = i + (j-1)*re
          local_forward(k) = value
       end do
    end do
    do j = 1, ra
       do i = 1, re
          value = 0.0_rp
          do c = 1, 3
             do q = 1, n
                value = value + mass(q)*enriched((c-1)*n+q,i)*adjoint((c-1)*n+q,j)
             end do
          end do
          if (fields == 4) then
             do q = 1, n
                value = value + scalar_weight*mass(q)*enriched(3*n+q,i)*adjoint(3*n+q,j)
             end do
          end if
          k = i + (j-1)*re
          local_adjoint(k) = value
       end do
    end do
    call rom_reduce_buffer(local_forward, force_host=.true.)
    call rom_reduce_buffer(local_adjoint, force_host=.true.)
    overlap_forward = reshape(local_forward, shape(overlap_forward))
    overlap_adjoint = reshape(local_adjoint, shape(overlap_adjoint))
    deallocate(local_forward, local_adjoint)
  end subroutine rom_problem_pod_overlaps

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
    integer :: trial_modes, trial_fields, adjoint_modes, adjoint_fields, i
    integer :: n, trial_retained, adjoint_retained, enriched_retained, fields
    integer :: enriched_input_modes, trial_use, adjoint_use, enriched_use
    integer, allocatable :: trial_mode_index(:), adjoint_mode_index(:)
    real(kind=rp), allocatable :: trial_basis(:, :), adjoint_basis(:, :)
    real(kind=rp), allocatable :: raw_trial_basis(:, :), raw_adjoint_basis(:, :)
    real(kind=rp), allocatable :: trial_velocity(:, :), adjoint_velocity(:, :)
    real(kind=rp), allocatable :: trial_scalar(:,:), adjoint_scalar(:,:), mass(:)
    real(kind=rp), allocatable :: enriched_velocity(:, :), enriched_scalar(:,:)
    real(kind=rp), allocatable :: trial_norms(:), trial_crosses(:)
    real(kind=rp), allocatable :: adjoint_norms(:), adjoint_crosses(:)
    real(kind=rp) :: scalar_weight, tolerance
    logical :: trial_ok, adjoint_ok, enriched_ok
    character(len=256) :: log_message
    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    this%scalar_transport_cache_valid = .false.

    call rom_receive_petrov_bases(simulation%state_recover, simulation%fluid%u%x, &
         trial_basis, trial_modes, trial_fields, adjoint_basis, adjoint_modes, &
         adjoint_fields)
    raw_trial_basis = trial_basis
    raw_adjoint_basis = adjoint_basis
    if (trial_fields /= adjoint_fields .or. &
         (trial_fields /= 3 .and. trial_fields /= 4)) call neko_error( &
         'forward_constrained_enriched basis field counts do not match')
    if (trial_modes < 1 .or. adjoint_modes < 1) call neko_error( &
         'forward_constrained_enriched requires nonempty forward and adjoint POD spaces')
    if (trial_fields == 4 .and. .not. associated(simulation%scalars)) call neko_error( &
         'forward_constrained_enriched scalar basis supplied to a scalar-free simulation')
    n = simulation%fluid%u%dof%size(); fields = trial_fields
    if (size(trial_basis, 1) /= fields*n .or. size(adjoint_basis, 1) /= fields*n .or. &
         size(trial_basis, 2) /= trial_modes .or. size(adjoint_basis, 2) /= adjoint_modes) &
         call neko_error('forward_constrained_enriched received inconsistent basis shapes')
    if (this%basis_forward_modes > 0) then
       if (this%basis_forward_modes > trial_modes) call neko_error( &
            'basis.forward_modes exceeds the recovered forward POD rank')
       trial_basis = trial_basis(:,1:this%basis_forward_modes)
       trial_modes = this%basis_forward_modes
    end if
    if (this%basis_adjoint_modes > 0) then
       if (this%basis_adjoint_modes > adjoint_modes) call neko_error( &
            'basis.adjoint_modes exceeds the recovered adjoint POD rank')
       adjoint_basis = adjoint_basis(:,1:this%basis_adjoint_modes)
       adjoint_modes = this%basis_adjoint_modes
    end if
    call rom_project_basis(simulation, trial_basis, trial_modes, trial_fields)
    call rom_project_test_basis(simulation, adjoint_basis, adjoint_modes, adjoint_fields)
    if (trial_modes < 1 .or. adjoint_modes < 1) call neko_error( &
         'forward_constrained_enriched admissibility processing removed every basis mode')
    if (size(trial_basis, 1) /= fields*n .or. size(adjoint_basis, 1) /= fields*n .or. &
         size(trial_basis, 2) /= trial_modes .or. size(adjoint_basis, 2) /= adjoint_modes) &
         call neko_error('forward_constrained_enriched projection changed basis shapes')

    scalar_weight = this%scalar_metric_weight
    tolerance = this%admissibility_tolerance
    if (scalar_weight <= 0.0_rp) call neko_error( &
         'ROM scalar_metric_weight must be positive')
    allocate(mass(n), trial_mode_index(trial_modes), &
         adjoint_mode_index(trial_modes + adjoint_modes), &
         trial_norms(trial_modes), trial_crosses(trial_modes), &
         adjoint_norms(trial_modes + adjoint_modes), &
         adjoint_crosses(trial_modes + adjoint_modes))
    mass = reshape(simulation%fluid%c_Xh%B, [n])
    ! The streamed forward and adjoint POD blocks define two subspaces of the
    ! same enriched physical space V_E = span([V_f,V_a]).  Orthonormalise each
    ! block independently; do not replace V_a by its complement to V_f.
    if (fields == 4) then
       allocate(trial_velocity(3*n,trial_modes), adjoint_velocity(3*n,adjoint_modes), &
            trial_scalar(n,trial_modes), adjoint_scalar(n,adjoint_modes))
       if (size(trial_scalar,1) /= n .or. size(adjoint_scalar,1) /= n) &
            call neko_error('forward_constrained_enriched scalar workspace shape mismatch')
       trial_velocity = trial_basis(1:3*n,:)
       adjoint_velocity = adjoint_basis(1:3*n,:)
       trial_scalar = trial_basis(3*n+1:4*n,:)
       adjoint_scalar = adjoint_basis(3*n+1:4*n,:)
       if (rom_problem_family_mass_orthonormal(trial_basis, n, mass, &
            scalar_weight, tolerance)) then
          trial_retained = trial_modes; trial_ok = .true.
          trial_mode_index(1:trial_modes) = [(i, i=1,trial_modes)]
          trial_norms(1:trial_modes) = 1.0_rp; trial_crosses(1:trial_modes) = 0.0_rp
       else
          call rom_orthonormalize_projected_coupled_device(trial_velocity, trial_scalar, n, &
               trial_modes, mass, scalar_weight, tolerance, trial_retained, &
               trial_mode_index, trial_norms, trial_crosses, trial_ok)
       end if
       if (rom_problem_family_mass_orthonormal(adjoint_basis, n, mass, &
            scalar_weight, tolerance)) then
          adjoint_retained = adjoint_modes; adjoint_ok = .true.
          adjoint_mode_index(1:adjoint_modes) = [(i, i=1,adjoint_modes)]
          adjoint_norms(1:adjoint_modes) = 1.0_rp
          adjoint_crosses(1:adjoint_modes) = 0.0_rp
       else
          call rom_orthonormalize_projected_coupled_device(adjoint_velocity, adjoint_scalar, n, &
               adjoint_modes, mass, scalar_weight, tolerance, adjoint_retained, &
               adjoint_mode_index(1:adjoint_modes), adjoint_norms(1:adjoint_modes), &
               adjoint_crosses(1:adjoint_modes), adjoint_ok)
       end if
       trial_basis(1:3*n,1:trial_retained) = trial_velocity
       adjoint_basis(1:3*n,1:adjoint_retained) = adjoint_velocity
       trial_basis(3*n+1:4*n,1:trial_retained) = trial_scalar
       adjoint_basis(3*n+1:4*n,1:adjoint_retained) = adjoint_scalar
    else
       if (rom_problem_family_mass_orthonormal(trial_basis, n, mass, &
            scalar_weight, tolerance)) then
          trial_retained = trial_modes; trial_ok = .true.
          trial_mode_index(1:trial_modes) = [(i, i=1,trial_modes)]
          trial_norms(1:trial_modes) = 1.0_rp; trial_crosses(1:trial_modes) = 0.0_rp
       else
          call rom_orthonormalize_projected_device(trial_basis, n, trial_modes, mass, &
               tolerance, trial_retained, trial_mode_index, trial_norms, trial_crosses, trial_ok)
       end if
       if (rom_problem_family_mass_orthonormal(adjoint_basis, n, mass, &
            scalar_weight, tolerance)) then
          adjoint_retained = adjoint_modes; adjoint_ok = .true.
          adjoint_mode_index(1:adjoint_modes) = [(i, i=1,adjoint_modes)]
          adjoint_norms(1:adjoint_modes) = 1.0_rp
          adjoint_crosses(1:adjoint_modes) = 0.0_rp
       else
          call rom_orthonormalize_projected_device(adjoint_basis, n, adjoint_modes, mass, &
               tolerance, adjoint_retained, adjoint_mode_index(1:adjoint_modes), &
               adjoint_norms(1:adjoint_modes), adjoint_crosses(1:adjoint_modes), &
               adjoint_ok)
       end if
    end if
    if (.not. trial_ok .or. .not. adjoint_ok .or. trial_retained < 1 .or. &
         adjoint_retained < 1) call neko_error( &
         'forward_constrained_enriched failed independent coupled mass orthonormalisation')
    if (size(trial_basis,1) /= fields*n .or. size(adjoint_basis,1) /= fields*n .or. &
         size(trial_basis,2) < trial_retained .or. size(adjoint_basis,2) < adjoint_retained) &
         call neko_error('forward_constrained_enriched independent basis shape mismatch')
    trial_use = trial_retained
    adjoint_use = adjoint_retained
    if (trial_use < 1 .or. adjoint_use < 1) call neko_error( &
         'ROM numerical rank removed every forward or adjoint mode')
    trial_modes = trial_use
    adjoint_modes = adjoint_use
    trial_basis = trial_basis(:,1:trial_modes)
    adjoint_basis = adjoint_basis(:,1:adjoint_modes)
    if (fields == 4) then
       trial_scalar = trial_scalar(:,1:trial_modes)
       adjoint_scalar = adjoint_scalar(:,1:adjoint_modes)
    end if

    ! Build the common dictionary in append-only family order.  V and A have
    ! already received their own boundary treatment and within-family rank
    ! handling above.  Do not orthogonalise one family against the other:
    ! cross-family overlap is represented by the general reduced mass matrix.
    if (this%forward_enriched_adjoint .or. this%enriched_galerkin) then
       enriched_input_modes = trial_modes + adjoint_modes
       allocate(enriched_velocity(3*n,enriched_input_modes))
       enriched_velocity(:,1:trial_modes) = trial_basis(1:3*n,:)
       enriched_velocity(:,trial_modes+1:enriched_input_modes) = &
            adjoint_basis(1:3*n,:)
       if (fields == 4) then
          allocate(enriched_scalar(n,enriched_input_modes))
          enriched_scalar(:,1:trial_modes) = trial_scalar
          enriched_scalar(:,trial_modes+1:enriched_input_modes) = adjoint_scalar
       end if
       enriched_retained = enriched_input_modes
       enriched_use = enriched_input_modes
    else
       enriched_use = 0
    end if

    call this%basis%modes%free(); call this%test_basis%modes%free()
    if (this%enriched_galerkin) then
       this%basis%n_rows = fields*n; this%basis%n_modes = enriched_use
       this%test_basis%n_rows = fields*n; this%test_basis%n_modes = enriched_use
    else if (this%forward_enriched_adjoint) then
       this%basis%n_rows = fields*n; this%basis%n_modes = trial_modes
       this%test_basis%n_rows = fields*n; this%test_basis%n_modes = enriched_use
    else
       this%basis%n_rows = fields*n; this%basis%n_modes = trial_modes
       this%test_basis%n_rows = fields*n; this%test_basis%n_modes = adjoint_modes
    end if
    this%basis%n_fields = fields
    this%test_basis%n_fields = fields
    call this%basis%modes%init(fields*n, this%basis%n_modes)
    call this%test_basis%modes%init(fields*n, this%test_basis%n_modes)
    if (size(this%basis%modes%x,1) /= fields*n .or. &
         size(this%test_basis%modes%x,1) /= fields*n) call neko_error( &
         'forward_constrained_enriched output basis shape mismatch')
    if (this%enriched_galerkin) then
       this%basis%modes%x(1:3*n,:) = enriched_velocity(:,1:enriched_use)
       this%test_basis%modes%x(1:3*n,:) = enriched_velocity(:,1:enriched_use)
       if (fields == 4) then
          this%basis%modes%x(3*n+1:4*n,:) = enriched_scalar(:,1:enriched_use)
          this%test_basis%modes%x(3*n+1:4*n,:) = enriched_scalar(:,1:enriched_use)
          if (this%scale_forward_adjoint_modes) &
               call rom_problem_scale_forward_adjoint_modes(this%basis%modes%x, &
               trial_modes, adjoint_modes, n, mass)
       else if (this%scale_forward_adjoint_modes) then
          call neko_error('scaled E:E requires a passive scalar')
       end if
    else if (this%forward_enriched_adjoint) then
       this%basis%modes%x = trial_basis
       this%test_basis%modes%x(1:3*n,:) = enriched_velocity(:,1:enriched_use)
       if (fields == 4) this%test_basis%modes%x(3*n+1:4*n,:) = &
            enriched_scalar(:,1:enriched_use)
    else
       this%basis%modes%x = trial_basis
       this%test_basis%modes%x = adjoint_basis
    end if
    this%has_scalar = fields == 4
    if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
    if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
    if (this%enriched_galerkin) then
       call rom_problem_pod_overlaps(this%basis%modes%x, raw_trial_basis, &
            raw_adjoint_basis, n, fields, mass, scalar_weight, &
            this%pod_overlap_forward, this%pod_overlap_adjoint)
    end if
    this%rank_forward = trial_modes
    this%rank_adjoint = adjoint_modes
    this%rank_enriched = enriched_use
    this%dictionary_n_forward = trial_modes
    this%dictionary_n_adjoint = adjoint_modes
    if (this%basis_forward == 'forward' .and. this%basis_adjoint == 'forward') &
         this%dictionary_n_adjoint = 0
    if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
    if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)
    allocate(this%forward_family_indices(trial_modes), &
         this%adjoint_family_indices(adjoint_modes))
    this%forward_family_indices = [(i, i=1, trial_modes)]
    if (this%basis_forward == 'forward' .and. this%basis_adjoint == 'forward') then
       this%adjoint_family_indices = this%forward_family_indices
    else
       this%adjoint_family_indices = [(i, i=trial_modes+1, &
            trial_modes+adjoint_modes)]
    end if
    this%enriched_adjoint_rank = this%test_basis%n_modes
    write(log_message, '("ROM basis selection: forward=",A,", adjoint=",A,", retained Vf/Va/VE=",I0,"/",I0,"/",I0)') &
         trim(this%basis_forward), trim(this%basis_adjoint), this%rank_forward, &
         this%rank_adjoint, this%rank_enriched
    call neko_log%message(trim(log_message))

    deallocate(trial_basis, adjoint_basis, raw_trial_basis, raw_adjoint_basis, &
         mass, trial_mode_index, adjoint_mode_index, &
         trial_norms, trial_crosses, adjoint_norms, adjoint_crosses)
    if (fields == 4) deallocate(trial_velocity, adjoint_velocity, trial_scalar, adjoint_scalar)
    if (allocated(enriched_velocity)) deallocate(enriched_velocity)
    if (allocated(enriched_scalar)) deallocate(enriched_scalar)
  end subroutine rom_problem_load_local_forward_constrained_basis

  !> Scale only the scalar parts of adjoint-derived forward columns.
  !! The unscaled test dictionary and the physical mass metric stay unchanged.
  subroutine rom_problem_scale_forward_adjoint_modes(basis, nf, na, n, mass)
    real(kind=rp), intent(inout) :: basis(:,:)
    integer, intent(in) :: nf, na, n
    real(kind=rp), intent(in) :: mass(:)
    real(kind=rp), allocatable :: local_norm(:,:), norms(:,:), ratios(:), sorted(:)
    real(kind=rp) :: velocity_norm, scalar_norm, median, alpha, key
    integer :: i, j, c, ierr
    character(len=256) :: message

    allocate(local_norm(2,nf+na), norms(2,nf+na), ratios(nf+na), sorted(nf))
    local_norm = 0.0_rp
    do i = 1, nf+na
       do c = 1, 3
          local_norm(1,i) = local_norm(1,i) + &
               sum(mass * basis((c-1)*n+1:c*n,i)**2)
       end do
       local_norm(2,i) = sum(mass * basis(3*n+1:4*n,i)**2)
    end do
    call MPI_Allreduce(local_norm,norms,2*(nf+na),MPI_REAL_PRECISION, &
         MPI_SUM,NEKO_COMM,ierr)
    do i = 1, nf+na
       velocity_norm = sqrt(max(0.0_rp,norms(1,i)))
       scalar_norm = sqrt(max(0.0_rp,norms(2,i)))
       if (scalar_norm == 0.0_rp) then
          ratios(i) = 0.0_rp
       else if (velocity_norm == 0.0_rp .or. &
            velocity_norm < scalar_norm / huge(1.0_rp)) then
          ratios(i) = huge(1.0_rp)
       else
          ratios(i) = scalar_norm / velocity_norm
       end if
    end do
    sorted = ratios(1:nf)
    do i = 2, nf
       key = sorted(i); j = i-1
       do while (j >= 1)
          if (sorted(j) <= key) exit
          sorted(j+1) = sorted(j); j = j-1
       end do
       sorted(j+1) = key
    end do
    if (mod(nf,2) == 1) then
       median = sorted((nf+1)/2)
    else
       median = 0.5_rp*sorted(nf/2) + 0.5_rp*sorted(nf/2+1)
    end if
    write(message,'(A,ES14.6)') 'Scaled E:E forward median scalar/velocity ratio: ', median
    call neko_log%message(trim(message))
    do i = 1, na
       alpha = 1.0_rp
       if (ratios(nf+i) > median) alpha = median / ratios(nf+i)
       basis(3*n+1:4*n,nf+i) = alpha * basis(3*n+1:4*n,nf+i)
       write(message,'(A,I0,A,ES14.6)') 'Scaled E:E adjoint mode ',i,' scalar factor: ',alpha
       call neko_log%message(trim(message))
    end do
    deallocate(local_norm,norms,ratios,sorted)
  end subroutine rom_problem_scale_forward_adjoint_modes

  !> Receive and independently prepare the forward trial and adjoint test
  !! bases used by the Petrov--Galerkin formulation.
  subroutine rom_problem_load_local_petrov_basis(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: trial_modes, trial_fields, test_modes, test_fields, common_modes
    integer :: n
    real(kind=rp), allocatable :: trial_basis(:, :), test_basis(:, :)

    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    this%scalar_transport_cache_valid = .false.
    ! Petrov bases carry independent trial/test coordinates, not the shared
    ! forward/adjoint dictionary maps used by enriched Galerkin selections.
    if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
    if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)

    call rom_receive_petrov_bases(simulation%state_recover, simulation%fluid%u%x, &
         trial_basis, trial_modes, trial_fields, test_basis, test_modes, test_fields)
    if (trial_fields /= test_fields .or. (trial_fields /= 3 .and. trial_fields /= 4)) &
         call neko_error('Petrov trial/test basis field counts do not match')
    if (trial_modes /= test_modes) call neko_error( &
         'Petrov trial/test basis ranks must match before admissibility processing')
    if (trial_fields == 4 .and. .not. associated(simulation%scalars)) then
       call neko_error('Petrov scalar basis supplied to a scalar-free simulation')
    end if
    if (this%basis_forward_modes > 0) then
       if (this%basis_forward_modes > trial_modes) call neko_error( &
            'basis.forward_modes exceeds the recovered trial POD rank')
       trial_basis = trial_basis(:,1:this%basis_forward_modes)
       trial_modes = this%basis_forward_modes
    end if
    if (this%basis_adjoint_modes > 0) then
       if (this%basis_adjoint_modes > test_modes) call neko_error( &
            'basis.adjoint_modes exceeds the recovered test POD rank')
       test_basis = test_basis(:,1:this%basis_adjoint_modes)
       test_modes = this%basis_adjoint_modes
    end if
    call rom_project_basis(simulation, trial_basis, trial_modes, trial_fields)
    call rom_project_test_basis(simulation, test_basis, test_modes, test_fields)
    call rom_problem_verify_adjoint_basis_bc(this, simulation, test_basis, test_modes)
    ! The independent admissibility operators can reject different numbers of
    ! nearly dependent columns.  Petrov assembly requires equal trial/test
    ! dimensions, so retain their common leading subspace rather than
    ! aborting after a valid basis handoff.  The spaces remain independent;
    ! this only enforces the rectangular dimensions required by the reduced
    ! cross mass.
    common_modes = min(trial_modes, test_modes)
    if (common_modes < 1) call neko_error( &
         'independent Petrov admissibility processing removed every common mode')
    if (trial_modes /= common_modes) then
       trial_basis = trial_basis(:, 1:common_modes)
       trial_modes = common_modes
    end if
    if (test_modes /= common_modes) then
       test_basis = test_basis(:, 1:common_modes)
       test_modes = common_modes
    end if
    n = simulation%fluid%u%dof%size()
    if (size(trial_basis,1) /= trial_fields*n .or. size(test_basis,1) /= test_fields*n) &
         call neko_error('Petrov basis rows do not match local velocity fields')
    call this%basis%modes%free(); call this%test_basis%modes%free()
    this%basis%n_rows = size(trial_basis,1)
    this%basis%n_modes = trial_modes
    this%basis%n_fields = trial_fields
    this%test_basis%n_rows = size(test_basis,1)
    this%test_basis%n_modes = test_modes
    this%test_basis%n_fields = test_fields
    this%rank_forward = trial_modes
    this%rank_adjoint = test_modes
    this%rank_enriched = max(trial_modes, test_modes)
    call this%basis%modes%init(size(trial_basis,1), trial_modes)
    call this%test_basis%modes%init(size(test_basis,1), test_modes)
    this%basis%modes%x = trial_basis
    this%test_basis%modes%x = test_basis
    this%has_scalar = trial_fields == 4
    deallocate(trial_basis, test_basis)
  end subroutine rom_problem_load_local_petrov_basis

  !> Verify that independently received adjoint test modes satisfy Neko's
  !! actual homogeneous adjoint velocity restriction.  This is a reception
  !! boundary check; it is deliberately not repeated during ROM integration.
  subroutine rom_problem_verify_adjoint_basis_bc(this, simulation, basis, n_modes)
    class(rom_problem_t), intent(in) :: this
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), intent(in) :: basis(:, :)
    integer, intent(in) :: n_modes
    type(field_t), pointer :: u, v, w, uc, vc, wc
    integer :: indices(6), n, mode
    real(kind=rp) :: residual

    if (.not. allocated(simulation%adjoint_case%fluid_adj)) call neko_error( &
         'Petrov test-basis BC check requires an initialized adjoint fluid')
    n = simulation%fluid%u%dof%size()
    call neko_scratch_registry%request_field(u, indices(1), simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(v, indices(2), simulation%fluid%v%dof, .true.)
    call neko_scratch_registry%request_field(w, indices(3), simulation%fluid%w%dof, .true.)
    call neko_scratch_registry%request_field(uc, indices(4), simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(vc, indices(5), simulation%fluid%v%dof, .true.)
    call neko_scratch_registry%request_field(wc, indices(6), simulation%fluid%w%dof, .true.)
    select type (adjoint_fluid => simulation%adjoint_case%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       do mode = 1, n_modes
          u%x = reshape(basis(1:n,mode), shape(u%x))
          v%x = reshape(basis(n+1:2*n,mode), shape(v%x))
          w%x = reshape(basis(2*n+1:3*n,mode), shape(w%x))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call u%copy_from(HOST_TO_DEVICE, sync=.true.)
             call v%copy_from(HOST_TO_DEVICE, sync=.true.)
             call w%copy_from(HOST_TO_DEVICE, sync=.true.)
          end if
          ! Copy only after the source mirror is current.  On an accelerator
          ! field_copy is device-aware; copying before the H2D update would
          ! preserve a stale device source and then overwrite the projected
          ! check field with stale host data.
          call field_copy(uc, u); call field_copy(vc, v); call field_copy(wc, w)
          call adjoint_fluid%bcs_vel_projector%apply(uc%x, vc%x, wc%x, n)
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call uc%copy_from(DEVICE_TO_HOST, sync=.true.)
             call vc%copy_from(DEVICE_TO_HOST, sync=.true.)
             call wc%copy_from(DEVICE_TO_HOST, sync=.true.)
          end if
          residual = max(maxval(abs(uc%x-u%x)), max(maxval(abs(vc%x-v%x)), &
               maxval(abs(wc%x-w%x))))
          if (residual > this%admissibility_tolerance) call neko_error( &
               'Petrov adjoint test basis violates homogeneous adjoint velocity BCs')
       end do
    class default
       call neko_error('Petrov test-basis BC check requires adjoint_fluid_pnpn')
    end select
    call neko_scratch_registry%relinquish_field(indices)
    nullify(u); nullify(v); nullify(w); nullify(uc); nullify(vc); nullify(wc)
  end subroutine rom_problem_verify_adjoint_basis_bc

  !> Apply scalar boundary restrictions to the owned basis matrix.
  subroutine rom_problem_restrict_scalar_basis(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable :: scalar_basis(:, :)
    integer :: n_velocity, n_scalar
    if (this%basis%n_fields /= 4) return
    if (.not. associated(simulation%scalars)) call neko_error( &
         'scalar ROM basis supplied to a scalar-free simulation')
    n_velocity = simulation%fluid%u%dof%size()
    n_scalar = simulation%scalars%scalar_fields(1)%scalar%s%dof%size()
    if (n_scalar /= n_velocity) call neko_error( &
         'coupled ROM basis requires matching velocity and scalar local sizes')
    allocate(scalar_basis(n_scalar, this%basis%n_modes))
    scalar_basis = this%basis%modes%x(3*n_velocity+1:4*n_velocity, :)
    call rom_restrict_scalar_basis(simulation, scalar_basis, this%basis%n_modes)
    this%basis%modes%x(3*n_velocity+1:4*n_velocity, :) = scalar_basis
  end subroutine rom_problem_restrict_scalar_basis

  !> Assemble mass, lift, convection and diffusion operators independent of design.
  subroutine rom_problem_assemble_fixed(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: n, r, e, i, c, d, offset
    type(matrix_t), pointer :: mass_local, trial_mass_local, linear_local, implicit_local
    type(matrix_t), pointer :: enriched_mass_local, enriched_linear_local, enriched_implicit_local
    type(matrix_t), allocatable :: quad_local(:)
    type(matrix_t) :: gl_scalar_diffusion
    type(vector_t) :: gl_scalar_diffusion_lift
    type(vector_t), pointer :: rhs_local, constant_local, enriched_constant_local, initial_difference
    type(field_t), pointer :: field, gx, gy, gz
    type(field_t), pointer :: scalar_field, scalar_gx, scalar_gy, scalar_gz
    type(field_t), pointer :: scalar_diff_field, scalar_rho_cp
    integer :: mass_local_index, trial_mass_local_index, linear_local_index, implicit_local_index
    integer :: enriched_mass_local_index, enriched_linear_local_index
    integer :: enriched_implicit_local_index
    integer :: rhs_local_index, constant_local_index, enriched_constant_local_index
    integer :: initial_difference_index
    integer :: field_index, gx_index, gy_index, gz_index
    integer :: scalar_field_index, scalar_gx_index, scalar_gy_index, scalar_gz_index
    integer :: scalar_diff_index, scalar_rho_cp_index
    real(kind=rp) :: nu
    logical :: shared_trial_test_modes

    if (this%basis_transform_adaptive) call rom_problem_free_reference_basis(this)
    call rom_problem_free_arrays(this, preserve_family_indices=.true.)
    n = simulation%fluid%u%dof%size()
    if (this%enriched_galerkin) then
       r = this%basis%n_modes
    else
       r = this%basis%n_modes
    end if
    e = r
    if (this%separate_pod) e = this%test_basis%n_modes
    if (this%forward_enriched_adjoint .or. this%enriched_galerkin) then
       e = this%test_basis%n_modes
    end if
    if (r < 1) call neko_error('ROM basis contains no retained trial/test modes')
    ! In the equal-space Galerkin paths, test modes are explicitly copied from
    ! the trial modes above. Reuse their derivatives rather than applying the
    ! same native SEM grad operator a second time. Mixed/enriched spaces are
    ! left independent unless identity is guaranteed by that construction.
    shared_trial_test_modes = NEKO_BCKND_DEVICE .eq. 0 .and. &
         .not. this%petrov_galerkin .and. &
         .not. this%forward_constrained_enriched
    call this%weights%init(n)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_copy(this%weights%x_d, simulation%fluid%c_Xh%B_d, n)
    else
       this%weights%x = reshape(simulation%fluid%c_Xh%B, [n])
    end if
    allocate(this%velocity_modes(3,r))
    allocate(this%test_velocity_modes(3,e))
    do i = 1, r
       do c = 1, 3
          call this%velocity_modes(c,i)%init(n)
          if (.not. this%forward_constrained_enriched) then
             call this%test_velocity_modes(c,i)%init(n)
          end if
       end do
    end do
    if (this%forward_constrained_enriched) then
       do i = 1, e
          do c = 1, 3
             call this%test_velocity_modes(c,i)%init(n)
          end do
       end do
    end if
    if (this%has_scalar) then
       allocate(this%scalar_modes(r))
       allocate(this%test_scalar_modes(e))
       do i = 1, r
          call this%scalar_modes(i)%init(n)
          if (.not. this%forward_constrained_enriched) call this%test_scalar_modes(i)%init(n)
       end do
       if (this%forward_constrained_enriched) then
          do i = 1, e
             call this%test_scalar_modes(i)%init(n)
          end do
       end if
       call this%scalar_lift%free(); call this%scalar_reference%free()
       call this%lift%copy_scalar(this%scalar_lift)
       call this%scalar_reference%init(n)
       call field_to_vector(this%scalar_reference, this%lift%scalar_reference)
       do d = 1, 3
          call this%scalar_lift_gradients(d)%free()
          call this%scalar_lift_gradients(d)%init(n)
          call field_to_vector(this%scalar_lift_gradients(d), &
               this%lift%scalar_gradient(d))
       end do
    end if
    do c = 1, 3
       call this%lift_velocity(c)%free()
    end do
    call this%lift%copy_velocity(this%lift_velocity)
    do c = 1, 3
       do d = 1, 3
          call this%lift_gradients(c,d)%init(n)
          call field_to_vector(this%lift_gradients(c,d), &
               this%lift%gradient(c,d))
       end do
    end do
    do i = 1, r
       do c = 1, 3
          offset = (c - 1) * n
          this%velocity_modes(c, i)%x = &
               this%basis%modes%x(offset + 1:offset + n, i)
          if (.not. this%forward_constrained_enriched) then
             if (this%petrov_galerkin) then
                this%test_velocity_modes(c, i)%x = &
                     this%test_basis%modes%x(offset + 1:offset + n, i)
             else
                this%test_velocity_modes(c, i)%x = this%velocity_modes(c, i)%x
             end if
          end if
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call this%velocity_modes(c, i)%copy_from(HOST_TO_DEVICE, sync = .true.)
             if (.not. this%forward_constrained_enriched) then
                call this%test_velocity_modes(c, i)%copy_from(HOST_TO_DEVICE, sync = .true.)
             end if
          end if
       end do
    end do
    if (this%forward_constrained_enriched) then
       do i = 1, e
          do c = 1, 3
             offset = (c - 1) * n
             this%test_velocity_modes(c,i)%x = this%test_basis%modes%x( &
                  offset + 1:offset + n, i)
             if (NEKO_BCKND_DEVICE .eq. 1) call this%test_velocity_modes(c,i)%copy_from( &
                  HOST_TO_DEVICE, sync = .true.)
          end do
       end do
    end if
    if (this%has_scalar) then
       do i = 1, r
          this%scalar_modes(i)%x = this%basis%modes%x(3*n+1:4*n, i)
          if (.not. this%forward_constrained_enriched) then
             if (this%petrov_galerkin) then
                this%test_scalar_modes(i)%x = this%test_basis%modes%x(3*n+1:4*n, i)
             else
                this%test_scalar_modes(i)%x = this%scalar_modes(i)%x
             end if
          end if
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call this%scalar_modes(i)%copy_from(HOST_TO_DEVICE, sync = .true.)
             if (.not. this%forward_constrained_enriched) call this%test_scalar_modes(i)%copy_from( &
                  HOST_TO_DEVICE, sync = .true.)
          end if
       end do
       if (this%forward_constrained_enriched) then
          do i = 1, e
             this%test_scalar_modes(i)%x = this%test_basis%modes%x(3*n+1:4*n, i)
             if (NEKO_BCKND_DEVICE .eq. 1) call this%test_scalar_modes(i)%copy_from( &
                  HOST_TO_DEVICE, sync = .true.)
          end do
       end if
    end if

    ! Diagnose the active cross mass before any gradients or reduced operators
    ! are formed.  The diagnostic preserves the original family coordinates.
    if (this%petrov_galerkin) call rom_problem_check_cross_mass(this)
    if (allocated(this%forward_family_indices) .and. &
         allocated(this%adjoint_family_indices)) &
         call rom_problem_assemble_family_cross_mass(this)
    r = size(this%velocity_modes, 2)
    allocate(this%velocity_gradients(3,r,3))
    allocate(this%test_velocity_gradients(3,e,3))
    do i = 1, r
       do c = 1, 3
          do d = 1, 3
             call this%velocity_gradients(c,i,d)%init(n)
          end do
       end do
    end do
    do i = 1, e
       do c = 1, 3
          do d = 1, 3
             call this%test_velocity_gradients(c,i,d)%init(n)
          end do
       end do
    end do
    if (this%has_scalar) then
       allocate(this%scalar_gradients(r,3))
       allocate(this%test_scalar_gradients(e,3))
       do i = 1, r
          do d = 1, 3
             call this%scalar_gradients(i,d)%init(n)
          end do
       end do
       do i = 1, e
          do d = 1, 3
             call this%test_scalar_gradients(i,d)%init(n)
          end do
       end do
    end if

    call neko_scratch_registry%request_field(field, field_index, &
         simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gx, gx_index, simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gy, gy_index, simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gz, gz_index, simulation%fluid%u%dof, .true.)
    if (this%has_scalar) then
       call neko_scratch_registry%request_field(scalar_field, scalar_field_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call neko_scratch_registry%request_field(scalar_gx, scalar_gx_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call neko_scratch_registry%request_field(scalar_gy, scalar_gy_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call neko_scratch_registry%request_field(scalar_gz, scalar_gz_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
    end if
    do i = 1, r
       do c = 1, 3
          call vector_to_field(field, this%velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d, gy%x_d, gz%x_d, field%x_d, simulation%fluid%c_Xh)
          else
             call grad(gx%x, gy%x, gz%x, field%x, simulation%fluid%c_Xh)
          end if
          call field_to_vector(this%velocity_gradients(c,i,1), gx)
          call field_to_vector(this%velocity_gradients(c,i,2), gy)
          call field_to_vector(this%velocity_gradients(c,i,3), gz)
      end do
   end do
    do i = 1, e
       if (shared_trial_test_modes .and. i <= r) then
          do c = 1, 3
             do d = 1, 3
                call vector_copy(this%test_velocity_gradients(c,i,d), &
                     this%velocity_gradients(c,i,d))
             end do
          end do
          cycle
       end if
       do c = 1, 3
          call vector_to_field(field, this%test_velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d, gy%x_d, gz%x_d, field%x_d, simulation%fluid%c_Xh)
          else
             call grad(gx%x, gy%x, gz%x, field%x, simulation%fluid%c_Xh)
          end if
          call field_to_vector(this%test_velocity_gradients(c,i,1), gx)
          call field_to_vector(this%test_velocity_gradients(c,i,2), gy)
          call field_to_vector(this%test_velocity_gradients(c,i,3), gz)
       end do
    end do
    if (this%has_scalar) then
       do i = 1, r
          call vector_to_field(scalar_field, this%scalar_modes(i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(scalar_gx%x_d, scalar_gy%x_d, scalar_gz%x_d, &
                  scalar_field%x_d, simulation%scalars%scalar_fields(1)%scalar%c_Xh)
          else
             call grad(scalar_gx%x, scalar_gy%x, scalar_gz%x, scalar_field%x, &
                  simulation%scalars%scalar_fields(1)%scalar%c_Xh)
          end if
          call field_to_vector(this%scalar_gradients(i,1), scalar_gx)
          call field_to_vector(this%scalar_gradients(i,2), scalar_gy)
          call field_to_vector(this%scalar_gradients(i,3), scalar_gz)
       end do
       do i = 1, e
          if (shared_trial_test_modes .and. i <= r) then
             do d = 1, 3
                call vector_copy(this%test_scalar_gradients(i,d), &
                     this%scalar_gradients(i,d))
             end do
             cycle
          end if
          call vector_to_field(scalar_field, this%test_scalar_modes(i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(scalar_gx%x_d, scalar_gy%x_d, scalar_gz%x_d, &
                  scalar_field%x_d, simulation%scalars%scalar_fields(1)%scalar%c_Xh)
          else
             call grad(scalar_gx%x, scalar_gy%x, scalar_gz%x, scalar_field%x, &
                  simulation%scalars%scalar_fields(1)%scalar%c_Xh)
          end if
          call field_to_vector(this%test_scalar_gradients(i,1), scalar_gx)
          call field_to_vector(this%test_scalar_gradients(i,2), scalar_gy)
          call field_to_vector(this%test_scalar_gradients(i,3), scalar_gz)
       end do
    end if

    call neko_scratch_registry%request_matrix(mass_local, mass_local_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(trial_mass_local, trial_mass_local_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(linear_local, linear_local_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(implicit_local, implicit_local_index, &
         r, r, .true.)
    call neko_scratch_registry%request_vector(constant_local, constant_local_index, &
         r, .true.)
    allocate(quad_local(r))
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%request_matrix(enriched_mass_local, enriched_mass_local_index, &
            e, e, .true.)
       call neko_scratch_registry%request_matrix(enriched_linear_local, enriched_linear_local_index, &
            e, e, .true.)
       call neko_scratch_registry%request_matrix(enriched_implicit_local, &
            enriched_implicit_local_index, e, e, .true.)
       call neko_scratch_registry%request_vector(enriched_constant_local, &
            enriched_constant_local_index, e, .true.)
    end if
    if (this%has_scalar) then
       call rom_assemble_mass_coupled(this%weights, this%velocity_modes, &
            this%scalar_modes, this%scalar_metric_weight, trial_mass_local)
       if (this%petrov_galerkin) then
          call rom_assemble_cross_mass(this%weights, this%velocity_modes, &
               this%test_velocity_modes, mass_local, this%scalar_modes, &
               this%test_scalar_modes, this%scalar_metric_weight)
       else
          mass_local%x = trial_mass_local%x
       end if
    else
       call rom_assemble_mass(this%weights, this%velocity_modes, trial_mass_local)
       if (this%petrov_galerkin) then
          call rom_assemble_cross_mass(this%weights, this%velocity_modes, &
               this%test_velocity_modes, mass_local)
       else
          mass_local%x = trial_mass_local%x
       end if
    end if
    if (this%dealias) then
       if (this%has_scalar) then
          call this%convection_gl%init(simulation%fluid%c_Xh, this%dealias_gl_order, &
               this%velocity_modes, this%test_velocity_modes, this%lift_velocity, &
               scalar_modes=this%scalar_modes, test_scalar_modes=this%test_scalar_modes, &
               scalar_lift=this%scalar_lift)
       else
          call this%convection_gl%init(simulation%fluid%c_Xh, this%dealias_gl_order, &
               this%velocity_modes, this%test_velocity_modes, this%lift_velocity)
       end if
    end if
    call rom_problem_check_active_dictionary_mass(this, trial_mass_local, 'trial')
    call rom_uniform_coefficient(simulation%fluid%mu, this%weights, &
         'viscosity', this%viscosity)
    call rom_uniform_coefficient(simulation%fluid%rho, this%weights, &
         'density', this%density)
    nu = this%viscosity / this%density
    if (this%dealias) then
       call rom_assemble_lift_convection_petrov(this%convection_gl%weights, &
            this%convection_gl%velocity_modes, this%convection_gl%velocity_gradients, &
            this%convection_gl%velocity_modes, this%convection_gl%lift_velocity, &
            this%convection_gl%lift_gradients, linear_local, constant_local)
       if (.not. this%urans_full_stress_molecular) &
            call rom_assemble_diffusion(this%weights, nu, this%velocity_gradients, &
            implicit_local, this%lift_gradients, constant_local)
       call rom_assemble_convection_petrov(this%convection_gl%weights, &
            this%convection_gl%velocity_modes, this%convection_gl%velocity_modes, &
            this%convection_gl%velocity_gradients, quad_local)
    else
       if (this%petrov_galerkin) then
          call rom_assemble_lift_convection_petrov(this%weights, this%velocity_modes, &
               this%velocity_gradients, this%test_velocity_modes, this%lift_velocity, &
               this%lift_gradients, linear_local, constant_local)
          if (.not. this%urans_full_stress_molecular) &
               call rom_assemble_diffusion_petrov(this%weights, nu, this%test_velocity_gradients, &
               this%velocity_gradients, implicit_local, this%lift_gradients, constant_local)
          call rom_assemble_convection_petrov(this%weights, this%test_velocity_modes, &
               this%velocity_modes, this%velocity_gradients, quad_local)
       else
          call rom_assemble_lift_convection(this%weights, this%velocity_modes, &
               this%velocity_gradients, this%lift_velocity, this%lift_gradients, &
               linear_local, constant_local)
          if (.not. this%urans_full_stress_molecular) &
               call rom_assemble_diffusion(this%weights, nu, this%velocity_gradients, &
               implicit_local, this%lift_gradients, constant_local)
          call rom_assemble_convection(this%weights, this%velocity_modes, &
               this%velocity_gradients, quad_local)
       end if
    end if
    if (this%urans_full_stress_molecular) &
         call rom_problem_add_molecular_full_stress(this, nu, implicit_local, &
         constant_local)
    if (this%forward_constrained_enriched) then
       if (this%has_scalar) then
          call rom_assemble_mass_coupled(this%weights, this%test_velocity_modes, &
               this%test_scalar_modes, this%scalar_metric_weight, enriched_mass_local)
       else
          call rom_assemble_mass(this%weights, this%test_velocity_modes, enriched_mass_local)
       end if
       call rom_problem_check_active_dictionary_mass(this, enriched_mass_local, 'test')
       if (this%dealias) then
          call rom_assemble_lift_convection_petrov(this%convection_gl%weights, &
               this%convection_gl%test_velocity_modes, this%convection_gl%test_velocity_gradients, &
               this%convection_gl%test_velocity_modes, this%convection_gl%lift_velocity, &
               this%convection_gl%lift_gradients, enriched_linear_local, enriched_constant_local)
       else
          call rom_assemble_lift_convection_petrov(this%weights, this%test_velocity_modes, &
               this%test_velocity_gradients, this%test_velocity_modes, this%lift_velocity, &
               this%lift_gradients, enriched_linear_local, enriched_constant_local)
       end if
       call rom_assemble_diffusion_petrov(this%weights, nu, this%test_velocity_gradients, &
            this%test_velocity_gradients, enriched_implicit_local, this%lift_gradients, &
            enriched_constant_local)
    end if
    do i = 1, r
       quad_local(i)%x = -quad_local(i)%x
    end do
    if (this%has_scalar) then
       call neko_scratch_registry%request_field(scalar_diff_field, scalar_diff_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call neko_scratch_registry%request_field(scalar_rho_cp, scalar_rho_cp_index, &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call field_col3(scalar_rho_cp, &
            simulation%scalars%scalar_fields(1)%scalar%rho, &
            simulation%scalars%scalar_fields(1)%scalar%cp)
       call field_copy(scalar_diff_field, &
            simulation%scalars%scalar_fields(1)%scalar%lambda_tot)
       call field_invcol2(scalar_diff_field, scalar_rho_cp)
       call this%scalar_diffusivity%init(n)
       call field_to_vector(this%scalar_diffusivity, scalar_diff_field)
       call rom_problem_build_scalar_transport_cache(this)
       if (this%dealias) then
          ! Scalar diffusion retains the native GLL rule; only advection uses GL.
          call rom_assemble_scalar_diffusion_petrov(this%weights, this%scalar_metric_weight, &
               this%scalar_diffusivity, this%scalar_gradients, this%scalar_gradients, &
               this%scalar_lift_gradients, gl_scalar_diffusion, gl_scalar_diffusion_lift)
          implicit_local%x = implicit_local%x + gl_scalar_diffusion%x
          constant_local%x = constant_local%x + gl_scalar_diffusion_lift%x
          call gl_scalar_diffusion%free(); call gl_scalar_diffusion_lift%free()
          call rom_assemble_scalar_transport_petrov(this%convection_gl%weights, &
               this%scalar_metric_weight, this%convection_gl%velocity_modes, &
               this%convection_gl%scalar_modes, this%convection_gl%velocity_gradients, &
               this%convection_gl%scalar_gradients, this%convection_gl%scalar_modes, &
               this%convection_gl%scalar_gradients, this%convection_gl%lift_velocity, &
               this%convection_gl%scalar_lift, this%convection_gl%scalar_lift_gradients, &
               this%convection_gl%weights, linear_local, constant_local, quad_local, &
               implicit_local, include_diffusion=.false.)
          if (this%forward_constrained_enriched) then
             call rom_assemble_scalar_diffusion_petrov(this%weights, this%scalar_metric_weight, &
                  this%scalar_diffusivity, this%test_scalar_gradients, this%test_scalar_gradients, &
                  this%scalar_lift_gradients, gl_scalar_diffusion, gl_scalar_diffusion_lift)
             enriched_implicit_local%x = enriched_implicit_local%x + gl_scalar_diffusion%x
             enriched_constant_local%x = enriched_constant_local%x + gl_scalar_diffusion_lift%x
             call gl_scalar_diffusion%free(); call gl_scalar_diffusion_lift%free()
             call rom_assemble_scalar_transport_petrov(this%convection_gl%weights, &
                  this%scalar_metric_weight, this%convection_gl%test_velocity_modes, &
                  this%convection_gl%test_scalar_modes, this%convection_gl%test_velocity_gradients, &
                  this%convection_gl%test_scalar_gradients, this%convection_gl%test_scalar_modes, &
                  this%convection_gl%test_scalar_gradients, this%convection_gl%lift_velocity, &
                  this%convection_gl%scalar_lift, this%convection_gl%scalar_lift_gradients, &
                  this%convection_gl%weights, enriched_linear_local, enriched_constant_local, &
                  implicit_linear=enriched_implicit_local, include_diffusion=.false.)
          end if
       else
          if (this%petrov_galerkin) then
             call rom_assemble_scalar_transport_petrov(this%weights, this%scalar_metric_weight, &
                  this%velocity_modes, this%scalar_modes, this%velocity_gradients, &
                  this%scalar_gradients, this%test_scalar_modes, this%test_scalar_gradients, &
                  this%lift_velocity, this%scalar_lift, this%scalar_lift_gradients, &
                  this%scalar_diffusivity, linear_local, constant_local, quad_local, implicit_local)
          else
             call rom_assemble_scalar_transport(this%weights, this%scalar_metric_weight, &
                  this%velocity_modes, this%scalar_modes, this%velocity_gradients, &
                  this%scalar_gradients, this%lift_velocity, &
                  this%scalar_lift, this%scalar_lift_gradients, this%scalar_diffusivity, &
                  linear_local, constant_local, quad_local, implicit_local)
          end if
          if (this%forward_constrained_enriched) then
             call rom_assemble_scalar_transport_petrov(this%weights, this%scalar_metric_weight, &
                  this%test_velocity_modes, this%test_scalar_modes, this%test_velocity_gradients, &
                  this%test_scalar_gradients, this%test_scalar_modes, this%test_scalar_gradients, &
                  this%lift_velocity, this%scalar_lift, this%scalar_lift_gradients, &
                  this%scalar_diffusivity, enriched_linear_local, enriched_constant_local, &
                  implicit_linear=enriched_implicit_local)
          end if
       end if
    end if
    if (this%spatial_closure_enabled) call rom_problem_fit_spatial_closure( &
         this, simulation, trial_mass_local, linear_local, implicit_local, quad_local)
    if (this%project_adjoint_closure .and. this%spatial_closure_enabled) &
         call rom_problem_project_adjoint_residual_operator( &
         this, trial_mass_local, this%spatial_closure_operator%x, enriched_linear_local)
    call this%mass%init(r,r); call this%trial_mass%init(r,r)
    call this%fixed_linear%init(r,r)
    call this%fixed_implicit%init(r,r); call this%fixed_constant%init(r)
    ! The reduced operators are host-owned dense data.  Keep the host mirror
    ! authoritative instead of assigning the (unused) device mirrors.
    this%mass%x = mass_local%x
    this%trial_mass%x = trial_mass_local%x
    this%fixed_linear%x = linear_local%x
    this%fixed_implicit%x = implicit_local%x
    this%fixed_constant%x = constant_local%x
    if (this%forward_constrained_enriched) then
       call this%enriched_mass%init(e,e)
       call this%enriched_fixed_linear%init(e,e)
       call this%enriched_fixed_implicit%init(e,e)
       this%enriched_mass%x = enriched_mass_local%x
       this%enriched_fixed_linear%x = enriched_linear_local%x
       this%enriched_fixed_implicit%x = enriched_implicit_local%x
       this%enriched_adjoint_rank = e
    end if
    allocate(this%quadratic(r))
    do i = 1, r
       call this%quadratic(i)%init(r,r)
       this%quadratic(i)%x = quad_local(i)%x
    end do
    call this%viscous_constant%init(r); call this%viscous_linear%init(r)
    call this%viscous_quadratic%init(r,r); this%viscous_constant%x = 0.0_rp
    this%viscous_linear%x = 0.0_rp; this%viscous_quadratic%x = 0.0_rp
    ! Project Neko's canonical initial condition after subtracting the same
    ! spatial lift used to homogenise the streamed POD snapshots.  The fields
    ! are read from the reset Neko case itself rather than from a cached lift
    ! reference, so user-defined and scalar initial conditions are identical
    ! to those used by the forward solver.
    call neko_scratch_registry%request_vector(rhs_local, rhs_local_index, r, .true.)
    call neko_scratch_registry%request_vector(initial_difference, &
         initial_difference_index, n, .true.)
    rhs_local%x = 0.0_rp
    do c = 1, 3
       select case (c)
       case (1)
          call field_copy(field, simulation%fluid%u)
       case (2)
          call field_copy(field, simulation%fluid%v)
       case (3)
          call field_copy(field, simulation%fluid%w)
       end select
       call field_add2s2(field, this%lift%velocity(c), -1.0_rp, n)
       call field_to_vector(initial_difference, field)
       do i = 1, r
          rhs_local%x(i) = rhs_local%x(i) + rom_glsc3_local( &
               this%velocity_modes(c,i), this%weights, initial_difference)
       end do
    end do
    if (this%has_scalar) then
       call field_copy(scalar_field, simulation%scalars%scalar_fields(1)%scalar%s)
       call field_add2s2(scalar_field, this%lift%scalar, -1.0_rp, n)
       call field_to_vector(initial_difference, scalar_field)
       do i = 1, r
          rhs_local%x(i) = rhs_local%x(i) + this%scalar_metric_weight * &
               rom_glsc3_local(this%scalar_modes(i), this%weights, initial_difference)
       end do
    end if
    call rom_reduce_buffer(rhs_local%x)
    call this%initial_state%init(r)
    call this%rom%init(this%mass, this%fixed_constant, this%fixed_linear, &
         this%quadratic, this%fixed_implicit)
    this%rom%mass%x = this%trial_mass%x
    call this%rom%solve_mass(rhs_local, this%initial_state)
    this%rom%mass%x = this%mass%x
    if (this%urans_closure_enabled .and. &
         allocated(this%urans_closure_fields)) &
         call rom_problem_assemble_urans_closure(this)
    this%rom_ready = .true.
    call neko_scratch_registry%relinquish_field([field_index, gx_index, gy_index, gz_index])
    if (this%has_scalar) call neko_scratch_registry%relinquish_field([ &
         scalar_field_index, scalar_gx_index, scalar_gy_index, scalar_gz_index, &
         scalar_diff_index, scalar_rho_cp_index])
    nullify(field); nullify(gx); nullify(gy); nullify(gz)
    nullify(scalar_field); nullify(scalar_gx); nullify(scalar_gy); nullify(scalar_gz)
    nullify(scalar_diff_field); nullify(scalar_rho_cp)
    call neko_scratch_registry%relinquish_matrix([mass_local_index, trial_mass_local_index, &
         linear_local_index, implicit_local_index])
    nullify(mass_local); nullify(linear_local); nullify(implicit_local)
    do i = 1, r; call quad_local(i)%free(); end do
    deallocate(quad_local)
    call neko_scratch_registry%relinquish_vector(rhs_local_index)
    call neko_scratch_registry%relinquish_vector([constant_local_index, &
         initial_difference_index])
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%relinquish_matrix([enriched_mass_local_index, &
            enriched_linear_local_index, enriched_implicit_local_index])
       call neko_scratch_registry%relinquish_vector(enriched_constant_local_index)
       nullify(enriched_mass_local); nullify(enriched_linear_local)
       nullify(enriched_implicit_local); nullify(enriched_constant_local)
    end if
    nullify(rhs_local); nullify(constant_local); nullify(initial_difference)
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
       else if (this%basis_transform == 'vector_potential') then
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

  !> Assemble the explicitly selected full-stress molecular diffusion used
  !! alongside Neko's full-stress turbulent closure operator.
  subroutine rom_problem_add_molecular_full_stress(this, nu, implicit, constant)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: nu
    type(matrix_t), intent(inout) :: implicit
    type(vector_t), intent(inout) :: constant
    type(vector_t), allocatable :: strain_modes(:,:), lift_strain(:)
    type(vector_t) :: nu_field, lift
    type(matrix_t) :: operator
    integer :: r, n, c, i

    r = this%basis%n_modes
    n = this%weights%size()
    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1, 6
       call lift_strain(c)%init(n)
       do i = 1, r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_deviatoric_strains(this%velocity_gradients, &
         this%lift_gradients, strain_modes, lift_strain)
    call nu_field%init(n)
    call vector_cfill(nu_field, nu)
    call rom_assemble_urans_closure(this%weights, nu_field, strain_modes, &
         lift_strain, operator, lift)
    call implicit%init(r,r)
    implicit%x = -operator%x
    constant%x = constant%x - lift%x
    call operator%free()
    call lift%free()
    call nu_field%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes, lift_strain)
  end subroutine rom_problem_add_molecular_full_stress

  !> Project direct full-space closure knots onto the final F:F basis.
  subroutine rom_problem_assemble_urans_closure(this)
    class(rom_problem_t), intent(inout) :: this
    type(vector_t), allocatable :: strain_modes(:,:), lift_strain(:)
    type(vector_t) :: nut, kappa
    type(matrix_t) :: closure_operator
    type(vector_t) :: closure_lift
    real(kind=rp), allocatable :: reduced_operators(:,:,:), reduced_lifts(:,:)
    integer :: r, n, n_knots, knot, i, c, field_index, n_fields

    if (.not. allocated(this%urans_closure_fields)) return
    n = this%weights%size()
    r = this%basis%n_modes
    n_knots = size(this%urans_closure_times)
    n_fields = this%urans_closure_fields_per_knot
    if (n_knots < 1 .or. n_fields /= 1 + merge(1, 0, this%has_scalar) .or. &
         size(this%urans_closure_fields) /= n_knots*n_fields .or. &
         this%urans_closure_outer_id < 0) &
         call neko_error('URANS closure handoff metadata changed before projection')
    if (r < 1 .or. n < 1) call neko_error('URANS closure projection has an empty basis/layout')

    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1, 6
       call lift_strain(c)%init(n)
       do i = 1, r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_deviatoric_strains(this%velocity_gradients, &
         this%lift_gradients, strain_modes, lift_strain)

    allocate(reduced_operators(r,r,n_knots), reduced_lifts(r,n_knots))
    call nut%init(n)
    if (this%has_scalar) call kappa%init(n)
    do knot = 1, n_knots
       field_index = (knot - 1) * n_fields + 1
       if (NEKO_BCKND_DEVICE .eq. 1) call &
            this%urans_closure_fields(field_index)%copy_from( &
            HOST_TO_DEVICE, sync=.true.)
       call field_to_vector(nut, this%urans_closure_fields(field_index))
       if (this%has_scalar) then
          if (NEKO_BCKND_DEVICE .eq. 1) call &
               this%urans_closure_fields(field_index + 1)%copy_from( &
               HOST_TO_DEVICE, sync=.true.)
          call field_to_vector(kappa, this%urans_closure_fields(field_index + 1))
          call rom_assemble_urans_closure(this%weights, nut, strain_modes, &
               lift_strain, closure_operator, closure_lift, kappa, &
               this%scalar_gradients, this%scalar_lift_gradients, &
               this%scalar_metric_weight)
       else
          call rom_assemble_urans_closure(this%weights, nut, strain_modes, &
               lift_strain, closure_operator, closure_lift)
       end if
       reduced_operators(:,:,knot) = closure_operator%x
       reduced_lifts(:,knot) = closure_lift%x
       call closure_operator%free()
       call closure_lift%free()
    end do
    call this%urans_bdf1_closure%init(0.0_rp, this%urans_closure_times, &
         reduced_operators, reduced_lifts)
    this%urans_closure_ready = .true.

    ! The reduced knot operators are now the only ROM consumer of the large
    ! direct fields. Release their full-space storage after projection.
    do i = 1, size(this%urans_closure_fields)
       call this%urans_closure_fields(i)%free()
    end do
    deallocate(this%urans_closure_fields)
    call nut%free()
    if (this%has_scalar) call kappa%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes, lift_strain, reduced_operators, reduced_lifts)
  end subroutine rom_problem_assemble_urans_closure

  !> Resolve objective and constraint point-zone masks on the SEM mesh.
  subroutine rom_problem_setup_masks(this, simulation)
    class(rom_problem_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer :: n
    this%scalar_mixing_cache_valid = .false.
    n = simulation%fluid%u%dof%size()
    call get_zone_mask(this%viscous_mask_name, n, this%viscous_mask)
    call get_zone_mask(this%brinkman_mask_name, n, this%brinkman_mask)
    call get_zone_mask(this%scalar_mixing_mask_name, n, this%scalar_mixing_mask)
    this%viscous_domain = vector_glsc2(this%weights, this%viscous_mask)
    this%brinkman_domain = vector_glsc2(this%weights, this%brinkman_mask)
    this%scalar_mixing_domain = vector_glsc2(this%weights, this%scalar_mixing_mask)
    ! vector_glsc2 performs the global MPI reduction internally.
    if (this%has_volume_constraint) then
       call get_zone_mask(this%volume_mask_name, n, this%volume_mask)
       this%volume_domain = vector_glsc2(this%weights, this%volume_mask)
       if (this%volume_domain <= 0.0_rp) call neko_error('ROM volume mask has zero measure')
    else
       call this%volume_mask%free()
       this%volume_domain = 0.0_rp
    end if
    if (this%has_viscous .and. this%viscous_domain <= 0.0_rp) &
         call neko_error('ROM viscous objective mask has zero measure')
    if (this%has_brinkman .and. this%brinkman_domain <= 0.0_rp) &
         call neko_error('ROM Brinkman objective mask has zero measure')
    if (this%has_scalar_mixing .and. this%scalar_mixing_domain <= 0.0_rp) &
         call neko_error('ROM scalar mixing objective mask has zero measure')
  end subroutine rom_problem_setup_masks

  !> Cache scalar metric and diffusion operators for adaptive CPU candidates.
  !! These terms depend on the accepted scalar basis, scalar metric, diffusivity
  !! and scalar lift, all of which are fixed throughout the inner candidate
  !! loop. Candidate scalar transport assembly then computes advection only.
  subroutine rom_problem_build_scalar_transport_cache(this)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp) :: timer_start

    this%scalar_transport_cache_valid = .false.
    this%scalar_transport_cache_forward_rank = 0
    this%scalar_transport_cache_adjoint_rank = 0
    this%scalar_transport_cache_build_seconds = 0.0_rp
    call this%scalar_mass_cache%free()
    call this%scalar_adjoint_mass_cache%free()
    call this%scalar_diffusion_cache%free()
    call this%scalar_adjoint_diffusion_cache%free()
    call this%scalar_diffusion_lift_cache%free()
    call this%scalar_adjoint_diffusion_lift_cache%free()
    if (.not. this%has_scalar .or. .not. this%basis_transform_adaptive .or. &
         NEKO_BCKND_DEVICE /= 0) return

    timer_start = real(MPI_WTIME(), rp)
    call rom_assemble_scalar_mass(this%weights, this%scalar_metric_weight, &
         this%scalar_modes, this%scalar_modes, this%scalar_mass_cache)
    call rom_assemble_scalar_diffusion_petrov(this%weights, &
         this%scalar_metric_weight, this%scalar_diffusivity, &
         this%scalar_gradients, this%scalar_gradients, &
         this%scalar_lift_gradients, this%scalar_diffusion_cache, &
         this%scalar_diffusion_lift_cache)
    if (this%forward_constrained_enriched) then
       call rom_assemble_scalar_mass(this%weights, this%scalar_metric_weight, &
            this%test_scalar_modes, this%test_scalar_modes, &
            this%scalar_adjoint_mass_cache)
       call rom_assemble_scalar_diffusion_petrov(this%weights, &
            this%scalar_metric_weight, this%scalar_diffusivity, &
            this%test_scalar_gradients, this%test_scalar_gradients, &
            this%scalar_lift_gradients, this%scalar_adjoint_diffusion_cache, &
            this%scalar_adjoint_diffusion_lift_cache)
       this%scalar_transport_cache_adjoint_rank = size(this%test_scalar_modes)
    end if
    this%scalar_transport_cache_forward_rank = size(this%scalar_modes)
    this%scalar_transport_cache_valid = .true.
    this%scalar_transport_cache_build_seconds = &
         real(MPI_WTIME(), rp) - timer_start
  end subroutine rom_problem_build_scalar_transport_cache

  !> Convert a registered point zone into a binary local vector mask.
  subroutine get_zone_mask(name, n, mask)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    type(vector_t), intent(inout) :: mask
    class(point_zone_t), pointer :: zone
    call mask%init(n); mask = 1.0_rp
    if (len_trim(name) == 0) return
    zone => neko_point_zone_registry%get_point_zone(trim(name))
    mask = 0.0_rp
    mask%x(zone%mask%get()) = 1.0_rp
    if (NEKO_BCKND_DEVICE .eq. 1) then
       ! Point-zone masks are assembled from host index lists once per basis
       ! refresh, not in the ROM inner loop.
       call mask%copy_from(HOST_TO_DEVICE, sync = .true.)
    end if
  end subroutine get_zone_mask

  !> Assemble reduced viscous and design-dependent objective operators.
  subroutine rom_problem_assemble_objective_operators(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: r
    real(kind=rp) :: timer_start
    logical :: reuse_scalar
    timer_start = real(MPI_WTIME(),rp)
    r = this%mass%get_nrows()
    reuse_scalar = (NEKO_BCKND_DEVICE .eq. 0) .and. &
         this%scalar_mixing_cache_valid .and. &
         this%scalar_mixing_cache_forward_rank == r .and. &
         this%scalar_mixing_cache_adjoint_rank == merge(this%test_basis%n_modes, 0, &
         this%forward_constrained_enriched)
    this%scalar_mixing_cache_hit = merge(1.0_rp, 0.0_rp, reuse_scalar)
    call this%viscous_constant%init(1)
    call this%viscous_linear%init(r)
    call this%viscous_quadratic%init(r,r)
    this%viscous_constant%x = 0.0_rp
    this%viscous_linear%x = 0.0_rp
    this%viscous_quadratic%x = 0.0_rp
    if (.not. reuse_scalar) then
       call this%scalar_mixing_constant%free()
       call this%scalar_mixing_linear%free()
       call this%scalar_mixing_quadratic%free()
       call this%scalar_mixing_constant%init(1)
       call this%scalar_mixing_linear%init(r)
       call this%scalar_mixing_quadratic%init(r,r)
       this%scalar_mixing_constant%x = 0.0_rp
       this%scalar_mixing_linear%x = 0.0_rp
       this%scalar_mixing_quadratic%x = 0.0_rp
    end if
    if (this%has_viscous) then
       call rom_assemble_viscous_terms(this%weights, this%viscous_mask, &
            this%viscosity, this%velocity_gradients, this%lift_gradients, &
            this%viscous_constant, this%viscous_linear, this%viscous_quadratic)
    end if
    if (this%has_scalar_mixing .and. .not. reuse_scalar) then
       call rom_assemble_scalar_mixing_terms(this%weights, this%scalar_mixing_mask, &
            this%scalar_lift, this%scalar_modes, this%scalar_reference_value, &
            this%scalar_mixing_constant, this%scalar_mixing_linear, &
            this%scalar_mixing_quadratic)
    end if
    if (this%forward_constrained_enriched) then
       call this%enriched_viscous_linear%free()
       call this%enriched_viscous_cross%free()
       call this%enriched_viscous_linear%init(this%test_basis%n_modes)
       call this%enriched_viscous_cross%init(this%test_basis%n_modes, &
            this%mass%get_nrows())
       if (.not. reuse_scalar) then
          call this%enriched_scalar_mixing_linear%free()
          call this%enriched_scalar_mixing_cross%free()
          call this%enriched_scalar_mixing_linear%init(this%test_basis%n_modes)
          call this%enriched_scalar_mixing_cross%init(this%test_basis%n_modes, &
               this%mass%get_nrows())
       end if
       if (this%has_viscous) then
          call rom_assemble_viscous_cross_terms(this%weights, this%viscous_mask, &
               this%viscosity, this%test_velocity_gradients, this%velocity_gradients, &
               this%lift_gradients, this%enriched_viscous_linear, &
               this%enriched_viscous_cross)
       else
          this%enriched_viscous_linear%x = 0.0_rp
          this%enriched_viscous_cross%x = 0.0_rp
       end if
       if (this%has_scalar_mixing .and. .not. reuse_scalar) then
          call rom_assemble_scalar_mixing_cross_terms(this%weights, &
               this%scalar_mixing_mask, this%scalar_lift, this%scalar_modes, &
               this%test_scalar_modes, this%scalar_reference_value, &
               this%enriched_scalar_mixing_linear, this%enriched_scalar_mixing_cross)
       else if (.not. reuse_scalar) then
          this%enriched_scalar_mixing_linear%x = 0.0_rp
          this%enriched_scalar_mixing_cross%x = 0.0_rp
       end if
    end if
    this%scalar_mixing_cache_valid = NEKO_BCKND_DEVICE .eq. 0
    this%scalar_mixing_cache_forward_rank = r
    this%scalar_mixing_cache_adjoint_rank = merge(this%test_basis%n_modes, 0, &
         this%forward_constrained_enriched)
    ! rom_assemble_viscous_terms is globally assembled through vector_glsc3.
    this%objective_operator_assembly_seconds = &
         this%objective_operator_assembly_seconds + real(MPI_WTIME(),rp) - timer_start
  end subroutine rom_problem_assemble_objective_operators

  !> Diagnose the active Petrov cross mass without modifying either family.
  !! The original selected V and A coordinates are preserved.  If their
  !! square cross mass is rank deficient, the configuration is rejected
  !! explicitly instead of rotating or silently truncating family columns.
  subroutine rom_problem_check_cross_mass(this)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t) :: cross_mass
    real(kind=rp), allocatable :: h(:, :), singular(:), u(:, :), vt(:, :), work(:)
    integer :: r, k, i, info, lwork
    real(kind=rp) :: threshold

    if (.not. allocated(this%velocity_modes) .or. &
         .not. allocated(this%test_velocity_modes)) call neko_error( &
         'Petrov cross mass requested before trial/test modes were loaded')
    r = size(this%velocity_modes, 2)
    if (r < 1 .or. size(this%test_velocity_modes, 2) /= r) call neko_error( &
         'Petrov cross mass requires equal trial/test ranks')
    allocate(h(r,r), singular(r), u(1,1), vt(1,1))
    if (this%has_scalar) then
       call rom_assemble_cross_mass(this%weights, this%velocity_modes, &
            this%test_velocity_modes, cross_mass, this%scalar_modes, &
            this%test_scalar_modes, this%scalar_metric_weight)
    else
       call rom_assemble_cross_mass(this%weights, this%velocity_modes, &
            this%test_velocity_modes, cross_mass)
    end if
    h = cross_mass%x
    call cross_mass%free()
    lwork = max(1, 5*r)
    allocate(work(lwork))
    call dgesvd('N', 'N', r, r, h, r, singular, u, 1, vt, 1, work, lwork, info)
    if (info /= 0) call neko_error('LAPACK failed while checking Petrov cross mass')
    if (singular(1) <= 0.0_rp) call neko_error( &
         'Petrov cross mass has no nonzero singular direction')
    threshold = this%petrov_svd_relative_tolerance * singular(1)
    k = count(singular >= threshold)
    if (k < 1) call neko_error( &
         'Petrov cross mass has no singular direction above its relative threshold')

    if (allocated(this%cross_mass_singular_values)) &
         deallocate(this%cross_mass_singular_values)
    allocate(this%cross_mass_singular_values(r))
    this%cross_mass_singular_values = singular
    this%cross_mass_retained_rank = k
    this%cross_mass_sigma_max = singular(1)
    this%cross_mass_sigma_min = singular(k)
    this%cross_mass_condition = singular(1) / max(singular(k), tiny(1.0_rp))
    call neko_log%message('ROM Petrov cross-mass SVD: relative threshold='// &
         trim(real_to_string(threshold))//', retained rank='// &
         trim(int_to_string(k))//'/'//trim(int_to_string(r))//', condition='// &
         trim(real_to_string(this%cross_mass_condition)))
    do i = 1, r
       call neko_log%message('ROM Petrov cross-mass singular value '// &
            trim(int_to_string(i))//'='//trim(real_to_string(singular(i))))
    end do
    if (k < r) then
       call neko_error('Petrov cross mass is rank deficient in the original '&
            //'forward/adjoint coordinates; family columns are preserved')
    end if
    deallocate(h, singular, u, vt, work)
  end subroutine rom_problem_check_cross_mass

  !> Assemble C=V^T M A once at the basis-refresh boundary, with one packed
  !! host reduction. Existing vector_glsc3 remains the device-global kernel.
  subroutine rom_problem_assemble_family_cross_mass(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: nf, na, offset_a, i, j, c, n, index
    real(kind=rp), allocatable :: local(:)
    real(kind=rp) :: value

    nf = this%dictionary_n_forward
    na = this%dictionary_n_adjoint
    if (nf < 1) return
    ! A forward-only selection shares V on both sides; it has no independent
    ! adjoint family and therefore no V^T M A diagnostic block to export.
    if (this%basis_adjoint == 'forward' .or. na < 1) return
    if (this%basis_adjoint == 'adjoint' .and. &
         .not. this%forward_enriched_adjoint .and. .not. this%enriched_galerkin) then
       offset_a = 0
    else
       offset_a = nf
    end if
    if (offset_a + na > size(this%test_velocity_modes,2)) call neko_error( &
         'ROM family cross-mass indices exceed the active test dictionary')
    call this%family_cross_mass%free()
    call this%family_cross_mass%init(nf,na)
    allocate(local(nf*na)); local = 0.0_rp
    do j = 1, na
       do i = 1, nf
          value = 0.0_rp
          do c = 1, 3
             value = value + rom_glsc3_local(this%velocity_modes(c,i), &
                  this%weights, this%test_velocity_modes(c,offset_a+j))
          end do
          if (this%has_scalar) value = value + this%scalar_metric_weight * &
               rom_glsc3_local(this%scalar_modes(i), this%weights, &
               this%test_scalar_modes(offset_a+j))
          index = i + (j-1)*nf
          local(index) = value
       end do
    end do
    if (NEKO_BCKND_DEVICE .eq. 0) call rom_reduce_buffer(local)
    this%family_cross_mass%x = reshape(local, [nf,na])
    deallocate(local)
  end subroutine rom_problem_assemble_family_cross_mass

  !> Report the numerical rank/condition of an active enriched Gram matrix.
  !! This check is applied to each actual selected trial/test Gram matrix.
  !! No inactive concatenated dictionary is formed for F:F or F:A.
  subroutine rom_problem_check_active_dictionary_mass(this, mass, role)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass
    character(len=*), intent(in) :: role
    real(kind=rp), allocatable :: a(:, :), singular(:), u(:, :), vt(:, :), work(:)
    integer :: n, info, lwork, numerical_rank
    real(kind=rp) :: threshold, condition

    n = mass%get_nrows()
    if (n < 1 .or. mass%get_ncols() /= n) call neko_error( &
         'ROM selected '//trim(role)//' Gram matrix is not square and nonempty')
    allocate(a(n,n), singular(n), u(n,n), vt(n,n))
    a = mass%x
    lwork = max(1,5*n)
    allocate(work(lwork))
    call dgesvd('N', 'N', n, n, a, n, singular, u, n, vt, n, work, lwork, info)
    if (info /= 0 .or. singular(1) <= 0.0_rp) call neko_error( &
         'ROM selected '//trim(role)//' Gram matrix SVD failed or has zero rank')
    threshold = max(this%admissibility_tolerance, &
         100.0_rp*epsilon(1.0_rp)) * singular(1)
    numerical_rank = count(singular > threshold)
    condition = singular(1) / max(singular(n), tiny(1.0_rp))
    if (trim(role) == 'trial') then
       this%active_trial_mass_rank = numerical_rank
       this%active_trial_mass_condition = condition
       if (.not. this%petrov_galerkin .and. .not. this%forward_constrained_enriched) then
          ! Standard Galerkin uses the same active space on both sides, so H
          ! is also the test-space Gram matrix.
          this%active_test_mass_rank = numerical_rank
          this%active_test_mass_condition = condition
       end if
       if (this%basis_forward == 'enriched') then
          this%dictionary_numerical_rank = numerical_rank
          this%dictionary_mass_condition = condition
       end if
    else
       this%active_test_mass_rank = numerical_rank
       this%active_test_mass_condition = condition
       if (this%basis_adjoint == 'enriched') then
          this%dictionary_numerical_rank = numerical_rank
          this%dictionary_mass_condition = condition
       end if
    end if
    call neko_log%message('ROM selected '//trim(role)//' mass: numerical rank='// &
         trim(int_to_string(numerical_rank))//'/'//trim(int_to_string(n))// &
         ', condition='//trim(real_to_string(condition)))
    if (numerical_rank < n) call neko_error('ROM selected '//trim(role)// &
         ' reduced mass is numerically rank deficient; original family modes are '&
         //'preserved and no cross-family mode was removed')
    deallocate(a, singular, u, vt, work)
  end subroutine rom_problem_check_active_dictionary_mass

  !> Estimate numerical rank/condition for the exported V^T M A block.
  !! This diagnostic never changes either family or the active dictionary.
  subroutine rom_problem_check_dictionary_cross_mass(this, cross_mass)
    class(rom_problem_t), intent(inout) :: this
    real(kind=rp), intent(in) :: cross_mass(:, :)
    real(kind=rp), allocatable :: a(:, :), singular(:), u(:, :), vt(:, :), work(:)
    integer :: m, n, k, info, lwork
    real(kind=rp) :: threshold

    m = size(cross_mass,1); n = size(cross_mass,2); k = min(m,n)
    if (k < 1) then
       this%dictionary_cross_mass_condition = huge(0.0_rp)
       return
    end if
    allocate(a(m,n), singular(k), u(1,1), vt(1,1))
    a = cross_mass
    ! For rectangular matrices the DGESVD minimum workspace also depends on
    ! the larger dimension.  Query LAPACK rather than assuming a square-matrix
    ! workspace proportional only to min(m,n).
    lwork = -1
    allocate(work(1))
    call dgesvd('N', 'N', m, n, a, m, singular, u, 1, vt, 1, work, lwork, info)
    if (info /= 0 .or. .not. ieee_is_finite(work(1))) call neko_error( &
         'ROM family cross-mass SVD workspace query failed')
    lwork = max(1, ceiling(work(1)))
    deallocate(work)
    allocate(work(lwork))
    call dgesvd('N', 'N', m, n, a, m, singular, u, 1, vt, 1, work, lwork, info)
    if (info /= 0 .or. singular(1) <= 0.0_rp) then
       this%dictionary_cross_mass_condition = huge(0.0_rp)
    else
       threshold = max(this%admissibility_tolerance, &
            100.0_rp*epsilon(1.0_rp)) * singular(1)
       k = count(singular > threshold)
       this%dictionary_cross_mass_condition = singular(1) / &
            max(singular(max(1,k)), tiny(1.0_rp))
    end if
    deallocate(a, singular, u, vt, work)
  end subroutine rom_problem_check_dictionary_cross_mass

  !> Format a reduced diagnostic scalar without introducing a mesh-sized I/O
  !! dependency into the Petrov assembly path.
  function real_to_string(value) result(string)
    real(kind=rp), intent(in) :: value
    character(len=32) :: string
    write(string, '(ES12.5)') value
  end function real_to_string

  !> Format a reduced diagnostic integer without introducing an I/O dependency.
  function int_to_string(value) result(string)
    integer, intent(in) :: value
    character(len=32) :: string
    write(string, '(I0)') value
  end function int_to_string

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
          call vector_to_field(mode_field, this%velocity_modes(1,i))
          call field_add2s2(candidate_u, mode_field, coefficients(i), n)
          call vector_to_field(mode_field, this%velocity_modes(2,i))
          call field_add2s2(candidate_v, mode_field, coefficients(i), n)
          call vector_to_field(mode_field, this%velocity_modes(3,i))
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
  subroutine rom_problem_assemble_candidate(this, design, brinkman, brinkman_lift, &
       objective_brinkman, objective_lift, objective_constant, enriched_brinkman, &
       enriched_objective_cross, enriched_objective_lift, volume)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(matrix_t), intent(inout) :: brinkman, objective_brinkman
    type(vector_t), intent(inout) :: brinkman_lift, objective_lift
    type(matrix_t), intent(inout) :: enriched_brinkman, enriched_objective_cross
    type(vector_t), intent(inout) :: enriched_objective_lift
    real(kind=rp), intent(out) :: objective_constant
    real(kind=rp), intent(out), optional :: volume
    type(vector_t), pointer :: mapped, raw_design, local_lift
    type(matrix_t), pointer :: local
    integer :: mapped_index, raw_design_index, local_index, local_lift_index
    integer :: n, r
    real(kind=rp) :: timer_start

    select type (des => design)
    type is (brinkman_design_t)
       n = des%size()
       if (n /= this%weights%size()) call neko_error('ROM/design local size mismatch')
       call neko_scratch_registry%request_vector(mapped, mapped_index, n, .true.)
       call des%get_mapped_values(mapped)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
    if (this%basis_transform_adaptive .and. .not. this%adaptive_modes_frozen) then
       call rom_problem_update_adaptive_modes(this, mapped)
       call rom_problem_reassemble_adaptive_operators(this)
       call rom_problem_assemble_objective_operators(this)
    end if
    r = this%mass%get_nrows()
    call neko_scratch_registry%request_matrix(local, local_index, r, r, .true.)
    call neko_scratch_registry%request_vector(local_lift, local_lift_index, r, .true.)
    timer_start = real(MPI_WTIME(),rp)
    if (this%petrov_galerkin) then
       call rom_assemble_brinkman_petrov(this%weights, mapped, this%velocity_modes, &
            this%test_velocity_modes, this%lift_velocity, local, local_lift)
    else
       call rom_assemble_brinkman(this%weights, mapped, this%velocity_modes, &
            this%lift_velocity, local, local_lift)
    end if
    this%forward_local_operator_assembly_seconds = &
         this%forward_local_operator_assembly_seconds + real(MPI_WTIME(),rp) - timer_start
    call brinkman%init(r,r); call brinkman_lift%init(r)
    brinkman%x = local%x
    brinkman_lift%x = local_lift%x
    timer_start = real(MPI_WTIME(),rp)
    call rom_assemble_brinkman_objective(this%weights, this%brinkman_mask, mapped, &
         this%velocity_modes, this%lift_velocity, local, local_lift, objective_constant)
    this%objective_operator_assembly_seconds = &
         this%objective_operator_assembly_seconds + real(MPI_WTIME(),rp) - timer_start
    call objective_brinkman%init(r,r); call objective_lift%init(r)
    objective_brinkman%x = local%x
    objective_lift%x = local_lift%x
    if (this%forward_constrained_enriched) then
       timer_start = real(MPI_WTIME(),rp)
       call rom_assemble_brinkman_petrov(this%weights, mapped, this%test_velocity_modes, &
            this%test_velocity_modes, this%lift_velocity, enriched_brinkman, &
            enriched_objective_lift)
       this%adjoint_local_operator_assembly_seconds = &
            this%adjoint_local_operator_assembly_seconds + &
            real(MPI_WTIME(),rp) - timer_start
       timer_start = real(MPI_WTIME(),rp)
       call rom_assemble_brinkman_objective_cross(this%weights, this%brinkman_mask, &
            mapped, this%velocity_modes, this%test_velocity_modes, this%lift_velocity, &
            enriched_objective_cross, enriched_objective_lift)
       this%objective_operator_assembly_seconds = &
            this%objective_operator_assembly_seconds + &
            real(MPI_WTIME(),rp) - timer_start
    end if
    if (present(volume)) then
       ! The production volume constraint integrates the unfiltered design
       ! variable, not the mapped Brinkman coefficient used by the PDE.
       if (this%has_volume_constraint) then
          call neko_scratch_registry%request_vector(raw_design, raw_design_index, &
               n, .true.)
          call design%get_values(raw_design)
          volume = vector_glsc3(this%weights, this%volume_mask, raw_design)
          call neko_scratch_registry%relinquish_vector(raw_design_index)
          nullify(raw_design)
       else
          volume = 0.0_rp
       end if
    end if
    call neko_scratch_registry%relinquish_vector(mapped_index)
    call neko_scratch_registry%relinquish_matrix(local_index)
    call neko_scratch_registry%relinquish_vector(local_lift_index)
    nullify(mapped); nullify(raw_design); nullify(local); nullify(local_lift)
  end subroutine rom_problem_assemble_candidate

  !> Reassemble all reduced Galerkin operators after a candidate mode update.
  !! Dense reduced arrays are rebuilt on the host from Neko's backend-aware
  !! contractions; mesh-sized mode and gradient data remain in vector_t
  !! containers. Independent-adjoint configurations refresh their E-space
  !! tangent operators separately from the F-space forward model.
  subroutine rom_problem_reassemble_adaptive_operators(this)
    class(rom_problem_t), intent(inout) :: this
    type(matrix_t), pointer :: mass_local, trial_mass_local, linear_local, implicit_local
    type(matrix_t), pointer :: e_mass_local, e_linear_local, e_implicit_local
    type(matrix_t), allocatable :: quad_local(:)
    type(vector_t), pointer :: constant_local, rhs_local, initial_difference
    type(vector_t), pointer :: e_constant_local
    type(field_t), pointer :: field, scalar_field
    integer :: mass_index, trial_mass_index, linear_index, implicit_index
    integer :: constant_index, rhs_index, initial_difference_index
    integer :: field_index, scalar_field_index
    real(kind=rp), allocatable :: mass_svd(:, :), mass_singular(:), mass_u(:, :), &
         mass_vt(:, :), mass_work(:)
    integer :: n, r, e, i, c, d
    integer :: e_mass_index, e_linear_index, e_implicit_index, e_constant_index
    integer :: svd_info, svd_lwork
    logical :: use_scalar_cache, use_scalar_adjoint_cache
    real(kind=rp) :: nu, timer_start

    if (.not. associated(this%simulation)) call neko_error( &
         'adaptive ROM operator reassembly has no simulation')
    if (this%petrov_galerkin) call neko_error( &
         'adaptive algebraic reassembly does not support Petrov forward dynamics')
    ! All candidate velocity modes and their gradients may have changed.
    this%projected_tensor_cache_valid = .false.
    n = this%weights%size()
    r = size(this%velocity_modes, 2)
    e = size(this%test_velocity_modes, 2)
    nu = this%viscosity / this%density
    use_scalar_cache = .false.
    use_scalar_adjoint_cache = .false.
    if (this%has_scalar .and. NEKO_BCKND_DEVICE == 0 .and. &
         this%scalar_transport_cache_valid) then
       if (allocated(this%scalar_modes)) then
          if (this%scalar_transport_cache_forward_rank == size(this%scalar_modes)) &
               use_scalar_cache = .true.
       end if
    end if
    if (use_scalar_cache .and. this%forward_constrained_enriched) then
       if (allocated(this%test_scalar_modes)) then
          if (this%scalar_transport_cache_adjoint_rank == size(this%test_scalar_modes)) &
               use_scalar_adjoint_cache = .true.
       end if
    end if

    call this%mass%free(); call this%trial_mass%free()
    call this%fixed_linear%free(); call this%fixed_implicit%free()
    call this%fixed_constant%free()
    if (allocated(this%quadratic)) then
       do i = 1, size(this%quadratic); call this%quadratic(i)%free(); end do
       deallocate(this%quadratic)
    end if
    call neko_scratch_registry%request_matrix(mass_local, mass_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(trial_mass_local, trial_mass_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(linear_local, linear_index, r, r, .true.)
    call neko_scratch_registry%request_matrix(implicit_local, implicit_index, r, r, .true.)
    call neko_scratch_registry%request_vector(constant_local, constant_index, r, .true.)
    allocate(quad_local(r))

    timer_start = real(MPI_WTIME(),rp)
    if (this%has_scalar) then
       if (use_scalar_cache) then
          call rom_assemble_mass(this%weights, this%velocity_modes, trial_mass_local)
          trial_mass_local%x = trial_mass_local%x + this%scalar_mass_cache%x
       else
          call rom_assemble_mass_coupled(this%weights, this%velocity_modes, &
               this%scalar_modes, this%scalar_metric_weight, trial_mass_local)
       end if
    else
       call rom_assemble_mass(this%weights, this%velocity_modes, trial_mass_local)
    end if
    mass_local%x = trial_mass_local%x
    ! Retain an explicit condition estimate for each adapted candidate.  This
    ! is a diagnostic and rejects only a numerically singular Gram matrix.
    allocate(mass_svd(r,r), mass_singular(r), mass_u(r,r), mass_vt(r,r))
    mass_svd = trial_mass_local%x
    svd_lwork = max(1,5*r)
    allocate(mass_work(svd_lwork))
    call dgesvd('A', 'A', r, r, mass_svd, r, mass_singular, mass_u, r, &
         mass_vt, r, mass_work, svd_lwork, svd_info)
    if (svd_info /= 0 .or. mass_singular(1) <= 0.0_rp .or. &
         mass_singular(r) <= 100.0_rp * epsilon(1.0_rp) * mass_singular(1)) &
         call neko_error( &
         'adaptive ROM candidate mass matrix is singular')
    this%adaptive_mass_condition = mass_singular(1) / mass_singular(r)
    deallocate(mass_svd, mass_singular, mass_u, mass_vt, mass_work)
    call rom_assemble_lift_convection(this%weights, this%velocity_modes, &
         this%velocity_gradients, this%lift_velocity, this%lift_gradients, &
         linear_local, constant_local)
    call rom_assemble_diffusion(this%weights, nu, this%velocity_gradients, &
         implicit_local, this%lift_gradients, constant_local)
    call rom_assemble_convection(this%weights, this%velocity_modes, &
         this%velocity_gradients, quad_local)
    do i = 1, r; quad_local(i)%x = -quad_local(i)%x; end do

    if (this%has_scalar) then
       if (use_scalar_cache) then
          call rom_assemble_scalar_transport_petrov(this%weights, &
               this%scalar_metric_weight, this%velocity_modes, this%scalar_modes, &
               this%velocity_gradients, this%scalar_gradients, this%scalar_modes, &
               this%scalar_gradients, this%lift_velocity, this%scalar_lift, &
               this%scalar_lift_gradients, this%scalar_diffusivity, linear_local, &
               constant_local, quad_local, implicit_local, include_diffusion=.false.)
          implicit_local%x = implicit_local%x + this%scalar_diffusion_cache%x
          constant_local%x = constant_local%x + this%scalar_diffusion_lift_cache%x
          this%scalar_transport_cache_hit = 1.0_rp
       else
          call rom_assemble_scalar_transport(this%weights, this%scalar_metric_weight, &
               this%velocity_modes, this%scalar_modes, this%velocity_gradients, &
               this%scalar_gradients, this%lift_velocity, this%scalar_lift, &
               this%scalar_lift_gradients, this%scalar_diffusivity, linear_local, &
               constant_local, quad_local, implicit_local)
       end if
    end if
    this%forward_local_operator_assembly_seconds = &
         this%forward_local_operator_assembly_seconds + &
         real(MPI_WTIME(),rp) - timer_start

    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%request_matrix(e_mass_local, e_mass_index, e, e, .true.)
       call neko_scratch_registry%request_matrix(e_linear_local, e_linear_index, e, e, .true.)
       call neko_scratch_registry%request_matrix(e_implicit_local, e_implicit_index, e, e, .true.)
       call neko_scratch_registry%request_vector(e_constant_local, e_constant_index, e, .true.)
       timer_start = real(MPI_WTIME(),rp)
       if (this%has_scalar) then
          if (use_scalar_adjoint_cache) then
             call rom_assemble_mass(this%weights, this%test_velocity_modes, e_mass_local)
             e_mass_local%x = e_mass_local%x + this%scalar_adjoint_mass_cache%x
          else
             call rom_assemble_mass_coupled(this%weights, this%test_velocity_modes, &
                  this%test_scalar_modes, this%scalar_metric_weight, e_mass_local)
          end if
       else
          call rom_assemble_mass(this%weights, this%test_velocity_modes, e_mass_local)
       end if
       call rom_assemble_lift_convection_petrov(this%weights, this%test_velocity_modes, &
            this%test_velocity_gradients, this%test_velocity_modes, this%lift_velocity, &
            this%lift_gradients, e_linear_local, e_constant_local)
       call rom_assemble_diffusion_petrov(this%weights, nu, this%test_velocity_gradients, &
            this%test_velocity_gradients, e_implicit_local, this%lift_gradients, &
            e_constant_local)
       if (this%has_scalar) then
          if (use_scalar_adjoint_cache) then
             call rom_assemble_scalar_transport_petrov(this%weights, &
                  this%scalar_metric_weight, this%test_velocity_modes, &
                  this%test_scalar_modes, this%test_velocity_gradients, &
                  this%test_scalar_gradients, this%test_scalar_modes, &
                  this%test_scalar_gradients, this%lift_velocity, this%scalar_lift, &
                  this%scalar_lift_gradients, this%scalar_diffusivity, e_linear_local, &
                  e_constant_local, implicit_linear=e_implicit_local, &
                  include_diffusion=.false.)
             e_implicit_local%x = e_implicit_local%x + &
                  this%scalar_adjoint_diffusion_cache%x
             e_constant_local%x = e_constant_local%x + &
                  this%scalar_adjoint_diffusion_lift_cache%x
             this%scalar_transport_cache_hit = 1.0_rp
          else
             call rom_assemble_scalar_transport_petrov(this%weights, &
                  this%scalar_metric_weight, this%test_velocity_modes, &
                  this%test_scalar_modes, this%test_velocity_gradients, &
                  this%test_scalar_gradients, this%test_scalar_modes, &
                  this%test_scalar_gradients, this%lift_velocity, this%scalar_lift, &
                  this%scalar_lift_gradients, this%scalar_diffusivity, &
                  e_linear_local, e_constant_local, implicit_linear=e_implicit_local)
          end if
       end if
       this%adjoint_local_operator_assembly_seconds = &
            this%adjoint_local_operator_assembly_seconds + &
            real(MPI_WTIME(),rp) - timer_start
       call this%enriched_mass%free()
       call this%enriched_fixed_linear%free()
       call this%enriched_fixed_implicit%free()
       call this%enriched_mass%init(e,e)
       call this%enriched_fixed_linear%init(e,e)
       call this%enriched_fixed_implicit%init(e,e)
       this%enriched_mass%x = e_mass_local%x
       this%enriched_fixed_linear%x = e_linear_local%x
       this%enriched_fixed_implicit%x = e_implicit_local%x
       this%enriched_adjoint_rank = e
    end if

    call this%mass%init(r,r); call this%trial_mass%init(r,r)
    call this%fixed_linear%init(r,r); call this%fixed_implicit%init(r,r)
    call this%fixed_constant%init(r)
    this%mass%x = mass_local%x; this%trial_mass%x = trial_mass_local%x
    this%fixed_linear%x = linear_local%x
    this%fixed_implicit%x = implicit_local%x
    this%fixed_constant%x = constant_local%x
    allocate(this%quadratic(r))
    do i = 1, r
       call this%quadratic(i)%init(r,r)
       this%quadratic(i)%x = quad_local(i)%x
    end do

    ! Reproject the canonical Neko initial state using the candidate Gram
    ! matrix.  The live simulation is reset by the surrounding lifecycle, so
    ! this reads the same prescribed initial condition as the reference path.
    timer_start = real(MPI_WTIME(),rp)
    call neko_scratch_registry%request_vector(rhs_local, rhs_index, r, .true.)
    call neko_scratch_registry%request_vector(initial_difference, &
         initial_difference_index, n, .true.)
    call neko_scratch_registry%request_field(field, field_index, &
         this%simulation%fluid%u%dof, .true.)
    rhs_local%x = 0.0_rp
    do c = 1, 3
       select case (c)
       case (1); call field_copy(field, this%simulation%fluid%u)
       case (2); call field_copy(field, this%simulation%fluid%v)
       case (3); call field_copy(field, this%simulation%fluid%w)
       end select
       call field_add2s2(field, this%lift%velocity(c), -1.0_rp, n)
       call field_to_vector(initial_difference, field)
       do i = 1, r
          rhs_local%x(i) = rhs_local%x(i) + rom_glsc3_local( &
               this%velocity_modes(c,i), this%weights, initial_difference)
       end do
    end do
    if (this%has_scalar) then
       call neko_scratch_registry%request_field(scalar_field, scalar_field_index, &
            this%simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
       call field_copy(scalar_field, this%simulation%scalars%scalar_fields(1)%scalar%s)
       call field_add2s2(scalar_field, this%lift%scalar, -1.0_rp, n)
       call field_to_vector(initial_difference, scalar_field)
       do i = 1, r
          rhs_local%x(i) = rhs_local%x(i) + this%scalar_metric_weight * &
               rom_glsc3_local(this%scalar_modes(i), this%weights, initial_difference)
       end do
    end if
    call rom_reduce_buffer(rhs_local%x)
    call this%initial_state%free(); call this%initial_state%init(r)
    call this%rom%free()
    call this%rom%init(this%mass, this%fixed_constant, this%fixed_linear, &
         this%quadratic, this%fixed_implicit)
    this%rom%mass%x = this%trial_mass%x
    call this%rom%solve_mass(rhs_local, this%initial_state)
    this%rom%mass%x = this%mass%x
    this%initial_state_projection_seconds = this%initial_state_projection_seconds + &
         real(MPI_WTIME(),rp) - timer_start

    call neko_scratch_registry%relinquish_field(field_index)
    if (this%has_scalar) call neko_scratch_registry%relinquish_field(scalar_field_index)
    call neko_scratch_registry%relinquish_vector([constant_index, rhs_index, &
         initial_difference_index])
    call neko_scratch_registry%relinquish_matrix([mass_index, trial_mass_index, &
         linear_index, implicit_index])
    if (this%forward_constrained_enriched) then
       call neko_scratch_registry%relinquish_matrix([e_mass_index, e_linear_index, &
            e_implicit_index])
       call neko_scratch_registry%relinquish_vector(e_constant_index)
    end if
    do i = 1, r; call quad_local(i)%free(); end do
    deallocate(quad_local)
    nullify(mass_local, trial_mass_local, linear_local, implicit_local)
    nullify(e_mass_local, e_linear_local, e_implicit_local, e_constant_local)
    nullify(constant_local, rhs_local, initial_difference, field, scalar_field)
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
    type(vector_t), pointer :: candidate_D, ratio
    type(vector_t), pointer :: reference_difference
    type(vector_t), pointer :: transform_factor
    type(vector_t) :: potential_correction(3)
    type(field_t), pointer :: field, gx, gy, gz
    type(field_t), pointer :: p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, w_zero
    integer :: candidate_D_index, ratio_index, reference_difference_index
    integer :: transform_factor_index
    integer :: field_index, gx_index, gy_index, gz_index
    integer :: diagnostic_field_indices(8)
    integer :: n, r, e, i, c, d
    real(kind=rp) :: projection_residual, projection_linear_residual
    real(kind=rp) :: reference_difference_norm
    real(kind=rp) :: candidate_D_min, candidate_D_max
    real(kind=rp) :: divergence_norm, velocity_norm
    real(kind=rp) :: weak_norm, boundary_norm
    real(kind=rp) :: timer_start
    type(c_ptr) :: event
    integer :: projection_iterations
    logical :: projection_converged
    logical :: shared_trial_test_modes

    if (.not. this%reference_modes_saved) call neko_error( &
         'design-dependent ROM reference modes are not available')
    if (.not. associated(this%simulation)) call neko_error( &
         'design-dependent ROM has no bound simulation mesh')
    n = mapped%size()
    r = size(this%velocity_modes, 2)
    e = size(this%test_velocity_modes, 2)
    shared_trial_test_modes = NEKO_BCKND_DEVICE .eq. 0 .and. &
         .not. this%petrov_galerkin .and. &
         .not. this%forward_constrained_enriched
    if (n /= this%reference_D%size()) call neko_error( &
         'design-dependent ROM mapped field has the wrong size')
    call neko_scratch_registry%request_vector(candidate_D, candidate_D_index, n, .true.)
    call neko_scratch_registry%request_vector(ratio, ratio_index, n, .true.)
    call neko_scratch_registry%request_vector(reference_difference, &
         reference_difference_index, n, .true.)
    if (this%basis_transform == 'vector_potential') &
         call neko_scratch_registry%request_vector(transform_factor, &
         transform_factor_index, n, .true.)
    timer_start = real(MPI_WTIME(),rp)
    call vector_copy(candidate_D, mapped)
    call vector_cmult(candidate_D, this%basis_transform_tau)
    call vector_cadd(candidate_D, 1.0_rp)
    candidate_D_min = vector_glmin(candidate_D)
    candidate_D_max = vector_glmax(candidate_D)
    if (.not. (candidate_D_min > 0.0_rp) .or. .not. (candidate_D_max < huge(1.0_rp))) then
       call neko_error('design-dependent ROM produced an invalid D=1+tau*chi field')
    end if
    call vector_copy(ratio, this%reference_D)
    call vector_invcol2(ratio, candidate_D)
    if (this%basis_transform == 'vector_potential') then
       call vector_copy(transform_factor, ratio)
       call vector_cadd(transform_factor, -1.0_rp)
       do c = 1, 3
          call potential_correction(c)%init(n)
       end do
    end if
    call vector_copy(reference_difference, candidate_D)
    call vector_add2s2(reference_difference, this%reference_D, -1.0_rp)
    call vector_absval(reference_difference)
    reference_difference_norm = vector_glmax(reference_difference)

    timer_start = real(MPI_WTIME(),rp)
    do i = 1, r
       do c = 1, 3
          call vector_copy(this%velocity_modes(c,i), &
               this%reference_velocity_modes(c,i))
       end do
       if (this%basis_transform == 'vector_potential') then
          call this%reference_forward_potential%apply( &
               this%reference_potential_forward_map(i), transform_factor, &
               potential_correction)
          do c = 1, 3
             call vector_add2(this%velocity_modes(c,i), potential_correction(c))
          end do
       else
          do c = 1, 3
             call vector_col2(this%velocity_modes(c,i), ratio)
          end do
       end if
    end do
    if (this%forward_constrained_enriched) then
       do i = 1, e
          do c = 1, 3
             call vector_copy(this%test_velocity_modes(c,i), &
                  this%reference_test_velocity_modes(c,i))
          end do
          if (this%basis_transform == 'vector_potential') then
             call this%reference_forward_potential%apply( &
                  this%reference_potential_test_map(i), transform_factor, &
                  potential_correction)
             do c = 1, 3
                call vector_add2(this%test_velocity_modes(c,i), &
                     potential_correction(c))
             end do
          else
             do c = 1, 3
                call vector_col2(this%test_velocity_modes(c,i), ratio)
             end do
          end if
       end do
    else
       if (e /= r) call neko_error( &
            'adaptive Galerkin basis requires identical forward and adjoint ranks')
       do i = 1, r
          do c = 1, 3
             call vector_copy(this%test_velocity_modes(c,i), this%velocity_modes(c,i))
          end do
       end do
    end if
    if (this%basis_transform == 'vector_potential') then
       this%potential_transform_seconds = this%potential_transform_seconds + &
            real(MPI_WTIME(),rp) - timer_start
       do c = 1, 3
          call potential_correction(c)%free()
       end do
    end if
    call neko_scratch_registry%request_field(field, field_index, &
         this%simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gx, gx_index, &
         this%simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gy, gy_index, &
         this%simulation%fluid%u%dof, .true.)
    call neko_scratch_registry%request_field(gz, gz_index, &
         this%simulation%fluid%u%dof, .true.)
    if (this%basis_transform == 'projected' .and. &
         reference_difference_norm > 100.0_rp * epsilon(1.0_rp) * &
         max(1.0_rp, vector_glmax(candidate_D))) then
       select type (fluid => this%simulation%fluid)
       type is (fluid_pnpn_t)
          do i = 1, r
             call vector_to_field(field, this%velocity_modes(1,i))
             call vector_to_field(gx, this%velocity_modes(2,i))
             call vector_to_field(gy, this%velocity_modes(3,i))
             call rom_project_velocity_column(fluid, field, gx, gy, &
                  projection_residual, linear_residual = projection_linear_residual, &
                  iterations = projection_iterations, converged = projection_converged)
             call field_to_vector(this%velocity_modes(1,i), field)
             call field_to_vector(this%velocity_modes(2,i), gx)
             call field_to_vector(this%velocity_modes(3,i), gy)
             if (.not. this%forward_constrained_enriched) then
                call vector_copy(this%test_velocity_modes(1,i), this%velocity_modes(1,i))
                call vector_copy(this%test_velocity_modes(2,i), this%velocity_modes(2,i))
                call vector_copy(this%test_velocity_modes(3,i), this%velocity_modes(3,i))
             end if
             if (projection_residual > this%admissibility_tolerance .or. &
                  .not. projection_converged) call neko_error( &
                  'adaptive ROM candidate mode failed the weak-continuity gate')
          end do
       class default
          call neko_error('adaptive ROM requires a Pn/Pn fluid')
       end select
    end if
    this%basis_adaptation_seconds = this%basis_adaptation_seconds + &
         real(MPI_WTIME(),rp) - timer_start
    timer_start = real(MPI_WTIME(),rp)
    do i = 1, r
       do c = 1, 3
          call vector_to_field(field, this%velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d, gy%x_d, gz%x_d, field%x_d, &
                  this%simulation%fluid%c_Xh)
          else
             call grad(gx%x, gy%x, gz%x, field%x, this%simulation%fluid%c_Xh)
          end if
          call field_to_vector(this%velocity_gradients(c,i,1), gx)
          call field_to_vector(this%velocity_gradients(c,i,2), gy)
          call field_to_vector(this%velocity_gradients(c,i,3), gz)
       end do
    end do
    do i = 1, e
       if (shared_trial_test_modes .and. i <= r) then
          do c = 1, 3
             do d = 1, 3
                call vector_copy(this%test_velocity_gradients(c,i,d), &
                     this%velocity_gradients(c,i,d))
             end do
          end do
          cycle
       end if
       do c = 1, 3
          call vector_to_field(field, this%test_velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d, gy%x_d, gz%x_d, field%x_d, &
                  this%simulation%fluid%c_Xh)
          else
             call grad(gx%x, gy%x, gz%x, field%x, this%simulation%fluid%c_Xh)
          end if
          call field_to_vector(this%test_velocity_gradients(c,i,1), gx)
          call field_to_vector(this%test_velocity_gradients(c,i,2), gy)
          call field_to_vector(this%test_velocity_gradients(c,i,3), gz)
       end do
    end do
    this%spatial_mode_derivatives_seconds = &
         this%spatial_mode_derivatives_seconds + real(MPI_WTIME(),rp) - timer_start
    this%adaptive_strong_divergence = 0.0_rp
    this%adaptive_weak_continuity = 0.0_rp
    this%adaptive_boundary_residual = 0.0_rp
    if (this%experimental_algebraic .or. &
         this%basis_transform == 'vector_potential') then
       ! Use the same backend-aware discrete diagnostics as basis handoff.
       ! The weak residual uses Neko's pressure residual operator, but performs
       ! no pressure solve or velocity projection.
       call neko_scratch_registry%request_field(p_work, diagnostic_field_indices(1), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(p_rhs, diagnostic_field_indices(2), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(f_x, diagnostic_field_indices(3), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(f_y, diagnostic_field_indices(4), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(f_z, diagnostic_field_indices(5), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(u_zero, diagnostic_field_indices(6), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(v_zero, diagnostic_field_indices(7), &
            this%simulation%fluid%u%dof, .true.)
       call neko_scratch_registry%request_field(w_zero, diagnostic_field_indices(8), &
            this%simulation%fluid%u%dof, .true.)
       call field_rzero(u_zero); call field_rzero(v_zero); call field_rzero(w_zero)
       event = C_NULL_PTR
       select type (fluid => this%simulation%fluid)
       type is (fluid_pnpn_t)
          do i = 1, r
             call vector_to_field(field, this%velocity_modes(1,i))
             call vector_to_field(gx, this%velocity_modes(2,i))
             call vector_to_field(gy, this%velocity_modes(3,i))
             call rom_divergence_norm(fluid, field, gx, gy, gz, n, divergence_norm)
             velocity_norm = sqrt(max(0.0_rp, &
                  vector_glsc3(this%velocity_modes(1,i), this%weights, &
                  this%velocity_modes(1,i)) + &
                  vector_glsc3(this%velocity_modes(2,i), this%weights, &
                  this%velocity_modes(2,i)) + &
                  vector_glsc3(this%velocity_modes(3,i), this%weights, &
                  this%velocity_modes(3,i))))
             this%adaptive_strong_divergence = max( &
                  this%adaptive_strong_divergence, &
                  divergence_norm / max(velocity_norm, tiny(1.0_rp)))
             call rom_weak_continuity_norm(fluid, field, gx, gy, p_work, p_rhs, &
                  f_x, f_y, f_z, u_zero, v_zero, w_zero, event, n, weak_norm)
             this%adaptive_weak_continuity = max( &
                  this%adaptive_weak_continuity, weak_norm)
             call rom_bc_residual_norm(fluid, field, gx, gy, p_work, p_rhs, &
                  f_x, n, boundary_norm)
             this%adaptive_boundary_residual = max( &
                  this%adaptive_boundary_residual, boundary_norm)
          end do
       class default
          call neko_error('adaptive ROM diagnostics require a Pn/Pn fluid')
       end select
       call neko_scratch_registry%relinquish_field(diagnostic_field_indices)
       nullify(p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, w_zero)
    end if
    call neko_scratch_registry%relinquish_field([field_index, gx_index, gy_index, gz_index])
    nullify(field, gx, gy, gz)
    call neko_scratch_registry%relinquish_vector([candidate_D_index, ratio_index, &
         reference_difference_index])
    if (this%basis_transform == 'vector_potential') &
         call neko_scratch_registry%relinquish_vector(transform_factor_index)
    nullify(candidate_D, ratio, reference_difference)
    nullify(transform_factor)
  end subroutine rom_problem_update_adaptive_modes

  !> Project a reduced density onto the physical design representation.
  subroutine rom_problem_project_density(this, design, density, output)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(vector_t), intent(in) :: density
    type(vector_t), intent(inout) :: output
    call vector_copy(output, density)
    call design%map_backward(output)
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_sensitivity(output)
       ! Match the production MMA convention.  The mapping cascade produces
       ! the pointwise sensitivity first; project_sensitivity then applies the
       ! constant average SEM weight used by the full-order optimizer.
       call des%project_sensitivity(output)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
  end subroutine rom_problem_project_density

  !> Project one sensitivity row through the design mapping.
  subroutine rom_problem_project_density_row(this, design, density, output)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    real(kind=rp), intent(in) :: density(:)
    real(kind=rp), intent(out) :: output(:)
    type(vector_t), pointer :: input, result
    integer :: input_index, result_index
    call neko_scratch_registry%request_vector(input, input_index, size(density), .true.)
    call neko_scratch_registry%request_vector(result, result_index, size(density), .true.)
    input%x = density
    if (NEKO_BCKND_DEVICE .eq. 1) call input%copy_from(HOST_TO_DEVICE, sync = .true.)
    call design%map_backward(input)
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_sensitivity(result)
       call des%project_sensitivity(result)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
    if (NEKO_BCKND_DEVICE .eq. 1) call result%copy_from(DEVICE_TO_HOST, sync = .true.)
    output = result%x
    call neko_scratch_registry%relinquish_vector([input_index, result_index])
    nullify(input); nullify(result)
  end subroutine rom_problem_project_density_row

  !> Accumulate a scaled outer product into a reduced matrix.
  subroutine add_outer_product(target, left, right, scale)
    type(matrix_t), intent(inout) :: target
    type(vector_t), intent(in) :: left, right
    real(kind=rp), intent(in) :: scale
    integer :: i, j
    do i = 1, left%size()
       do j = 1, right%size()
          target%x(i,j) = target%x(i,j) + scale * left%x(i) * right%x(j)
       end do
    end do
  end subroutine add_outer_product

  !> Initialise ROM field-output streams for a candidate iteration.
  subroutine rom_problem_initialize_outputs(this, design, simulation, iter)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: iter
    character(len=1024) :: trajectory_path
    integer :: n_output_fields
    call rom_problem_free_outputs(this)
    ! ROM outputs are deliberately independent of Neko's generic field-output
    ! directory.  Every basis/optimization design gets a permanent outer
    ! directory.  The field_output_t streams below stay open for the whole
    ! outer iteration, so Neko supplies the normal f00000, f00001, ...
    ! counters for successive inner samples.
    this%rom_output_root = 'rom_output'
    write(trajectory_path, '("",A,"/outer_",I3.3)') &
         trim(this%rom_output_root), iter
    this%rom_outer_directory = trim(trajectory_path)
    call mkdir(trim(this%rom_output_root))
    call mkdir(trim(this%rom_outer_directory))
    this%output_outer_iteration = iter
    this%output_inner_iteration = -1
    this%rom_inner_directory = ''
    this%reduced_system_export_count = 0
    ! These exports describe one outer iteration's active dictionary.  The
    ! output directory changes above, so permit a fresh basis/mass and FOM
    ! trajectory export for each new outer iteration.
    this%reduced_system_exported = .false.
    this%reference_trajectory_exported = .false.

    ! The reduced system export is tied to the basis and design of this outer
    ! iteration.  The configured root name remains a compatibility setting,
    ! while each permanent copy is stored below the outer directory.
    if (this%export_reduced_system) then
       this%reduced_system_export_directory = trim(this%rom_outer_directory)// &
            '/reduced_system'
    end if

    call this%rom_velocity(1)%init(simulation%fluid%u%dof, 'ROM_u')
    call this%rom_velocity(2)%init(simulation%fluid%v%dof, 'ROM_v')
    call this%rom_velocity(3)%init(simulation%fluid%w%dof, 'ROM_w')
    n_output_fields = 3
    if (this%has_scalar) then
       call this%rom_scalar%init(simulation%scalars%scalar_fields(1)%scalar%s%dof, &
            'ROM_scalar')
       n_output_fields = 4
    end if
    ! Keep one standard Neko fld output stream per field family for the
    ! complete outer iteration.  Each sample advances Neko's normal fld
    ! counter, producing e.g.
    !   outer_000/forward_fields0.f00000
    !   outer_000/forward_fields0.f00001
    ! without inventing an inner-iteration directory or filename scheme.
    call this%rom_forward_output%init('forward_fields', n_output_fields, &
         precision=sp, path=trim(this%rom_outer_directory)//'/', format='fld')
    call this%rom_forward_output%fields%assign(1, this%rom_velocity(1)%field)
    call this%rom_forward_output%fields%assign(2, this%rom_velocity(2)%field)
    call this%rom_forward_output%fields%assign(3, this%rom_velocity(3)%field)
    if (this%has_scalar) call this%rom_forward_output%fields%assign(4, &
         this%rom_scalar%field)
    call this%rom_design_output%init('design', 1, precision=sp, &
         path=trim(this%rom_outer_directory)//'/', format='fld')
    call this%rom_sensitivity_output%init('sensitivity', 1, precision=sp, &
         path=trim(this%rom_outer_directory)//'/', format='fld')
    select type (des => design)
    type is (brinkman_design_t)
       call des%configure_rom_outputs(this%rom_design_output, &
            this%rom_sensitivity_output)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
    if (this%write_trajectory_fields) then
       call this%rom_adjoint_velocity(1)%init(simulation%fluid%u%dof, 'ROM_adj_u')
       call this%rom_adjoint_velocity(2)%init(simulation%fluid%v%dof, 'ROM_adj_v')
       call this%rom_adjoint_velocity(3)%init(simulation%fluid%w%dof, 'ROM_adj_w')
       if (this%has_scalar) call this%rom_adjoint_scalar%init( &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, 'ROM_adj_scalar')
    end if
    if (this%write_trajectory_fields) then
       trajectory_path = trim(this%rom_outer_directory)//'/trajectory/'
       call mkdir(trim(trajectory_path))
       call this%rom_forward_trajectory_output%init( &
            'forward_trajectory', n_output_fields, &
            precision=sp, &
            path=trim(trajectory_path), format='fld')
       call this%rom_forward_trajectory_output%fields%assign(1, &
            this%rom_velocity(1)%field)
       call this%rom_forward_trajectory_output%fields%assign(2, &
            this%rom_velocity(2)%field)
       call this%rom_forward_trajectory_output%fields%assign(3, &
            this%rom_velocity(3)%field)
       if (this%has_scalar) call this%rom_forward_trajectory_output%fields%assign(4, &
            this%rom_scalar%field)
       call this%rom_adjoint_trajectory_output%init( &
            'adjoint_trajectory', n_output_fields, &
            precision=sp, &
            path=trim(trajectory_path), format='fld')
       call this%rom_adjoint_trajectory_output%fields%assign(1, &
            this%rom_adjoint_velocity(1)%field)
       call this%rom_adjoint_trajectory_output%fields%assign(2, &
            this%rom_adjoint_velocity(2)%field)
       call this%rom_adjoint_trajectory_output%fields%assign(3, &
            this%rom_adjoint_velocity(3)%field)
       if (this%has_scalar) call this%rom_adjoint_trajectory_output%fields%assign(4, &
            this%rom_adjoint_scalar%field)
    end if
    this%rom_outputs_initialized = .true.
    call rom_problem_write_outer_metadata(this)
  end subroutine rom_problem_initialize_outputs

  !> Select the current inner sample of the outer field-output streams.
  !! @param[inout] this ROM problem owning the outer output directory.
  !! @param[inout] design Design object used to attach design/sensitivity fields.
  !! @param[in] inner ROM candidate index, with zero reserved for the reference.
  subroutine rom_problem_prepare_inner_outputs(this, design, inner)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    integer, intent(in) :: inner
    if (.not. this%rom_outputs_initialized) return
    ! The field_output_t streams are initialized once per outer iteration and
    ! use Neko's standard counter to distinguish inner samples.  Keep the
    ! outer directory as the CSV destination as well; no inner directory is
    ! created.
    this%rom_inner_directory = trim(this%rom_outer_directory)//'/'
    this%output_inner_iteration = inner
  end subroutine rom_problem_prepare_inner_outputs

  !> Write immutable Fortran-side provenance for one ROM outer iteration.
  !! Python writes the complementary basis_metadata.json after the streamed
  !! POD blocks have been assembled.
  subroutine rom_problem_write_outer_metadata(this)
    class(rom_problem_t), intent(in) :: this
    integer :: unit, ios
    character(len=1024) :: filename
    character(len=8) :: logical_string

    if (pe_rank /= 0 .or. .not. allocated(this%rom_outer_directory)) return
    filename = trim(this%rom_outer_directory)//'/rom_metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write', &
         iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM outer metadata')
    write(unit, '(A)') '{'
    write(unit, '(A,I0,A)') '  "outer_iteration": ', &
         this%output_outer_iteration, ','
    logical_string = rom_problem_json_logical(this%dealias)
    write(unit, '(A,A,A)') '  "convection_dealias": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "convection_gl_points_per_direction": ', this%dealias_gl_order, ','
    write(unit, '(A,A,A)') '  "basis_forward": "', trim(this%basis_forward), '",'
    write(unit, '(A,A,A)') '  "basis_adjoint": "', trim(this%basis_adjoint), '",'
    write(unit, '(A,A,A)') '  "formulation": "', trim(this%formulation), '",'
    write(unit, '(A,A,A)') '  "sensitivity_source": "', &
         trim(this%sensitivity_source), '",'
    write(unit, '(A,A,A)') '  "basis_transform": "', &
         trim(this%basis_transform), '",'
    logical_string = rom_problem_json_logical(this%differentiate_basis)
    write(unit, '(A,A,A)') '  "differentiate_basis": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "forward_retained_rank": ', this%rank_forward, ','
    write(unit, '(A,I0,A)') '  "adjoint_retained_rank": ', this%rank_adjoint, ','
    write(unit, '(A,I0,A)') '  "enriched_retained_rank": ', this%rank_enriched, ','
    write(unit, '(A,I0,A)') '  "history_outer_iterations": ', &
         this%history_outer_iterations, ','
    write(unit, '(A,ES24.16,A)') '  "time_start": ', this%time_start, ','
    write(unit, '(A,ES24.16,A)') '  "time_end": ', this%time_end, ','
    write(unit, '(A,ES24.16,A)') '  "dt": ', this%dt, ','
    write(unit, '(A,I0,A)') '  "n_steps": ', this%n_steps, ','
    write(unit, '(A,I0,A)') '  "substeps": ', this%substeps, ','
    write(unit, '(A)') '  "source_revision": "not_available_in_fortran",'
    write(unit, '(A)') '  "output_layout": "outer_NNN with standard fld counters and flat inner-indexed CSV files",'
    write(unit, '(A)') '  "latest_aliases": "root-level aliases are optional and explicit"'
    write(unit, '(A)') '}'
    close(unit)
  end subroutine rom_problem_write_outer_metadata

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

    if (.not. this%rom_outputs_initialized) return
    ! This entry point is retained for callers that only have the initial
    ! forward state.  The complete candidate lifecycle is written by
    ! rom_problem_write_outputs below.
    call rom_problem_reconstruct_velocity(this, state, this%rom_velocity, .true.)
    if (this%has_scalar) call rom_problem_reconstruct_scalar(this, state, &
         this%rom_scalar, .true.)
    if (this%output_inner_iteration /= inner) then
       ! A design is required only for the complete output path.  The
       ! initial-forward compatibility path therefore uses the already
       ! initialised stream when available.
       if (this%output_inner_iteration < 0) return
    end if
    call this%rom_forward_output%sample(real(inner, kind=dp))
  end subroutine rom_problem_write_forward_output

  !> Write reconstructed ROM velocity, design and sensitivity fields.
  subroutine rom_problem_write_outputs(this, design, simulation, inner, state)
    class(rom_problem_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: inner
    real(kind=rp), intent(in) :: state(:)
    type(vector_t), pointer :: state_vector, reconstruction
    integer :: state_index, reconstruction_index
    integer :: n, r, c, i
    if (.not. this%rom_outputs_initialized) return
    call rom_problem_prepare_inner_outputs(this, design, inner)
    n = simulation%fluid%u%dof%size(); r = size(state)
    call neko_scratch_registry%request_vector(state_vector, state_index, r, .true.)
    state_vector%x = state
    call neko_scratch_registry%request_vector(reconstruction, reconstruction_index, n, .true.)
    do c = 1, 3
       reconstruction = this%lift_velocity(c)
       do i = 1, r
          call vector_add2s2(reconstruction, this%velocity_modes(c,i), state_vector%x(i))
       end do
       call vector_to_field(this%rom_velocity(c)%field, reconstruction)
    end do
    if (this%has_scalar) then
       reconstruction = this%scalar_lift
       do i = 1, r
          call vector_add2s2(reconstruction, this%scalar_modes(i), &
               state_vector%x(i))
       end do
       call vector_to_field(this%rom_scalar%field, reconstruction)
    end if
    call this%rom_forward_output%sample(real(inner, kind=dp))
    call this%rom_design_output%sample(real(inner, kind=dp))
    call this%rom_sensitivity_output%sample(real(inner, kind=dp))
    call rom_problem_write_coefficients(this, inner)
    call neko_scratch_registry%relinquish_vector([state_index, reconstruction_index])
    nullify(state_vector); nullify(reconstruction)
  end subroutine rom_problem_write_outputs

  !> Export the actual post-projection field/family coordinate map used by ROM
  !! forward and adjoint coefficient CSVs.  This is computed from Neko's final
  !! dictionary after admissibility projection and rank removal.
  subroutine rom_problem_write_independent_coordinate_map(this)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), allocatable :: local_norm(:, :), global_norm(:, :)
    real(kind=rp) :: threshold
    integer :: r, n, i, c, first, last, family_index, ierr, unit
    character(len=16) :: family, variable
    character(len=512) :: filename

    if (.not. this%independent_variables .or. .not. this%has_scalar) return
    if (.not. allocated(this%rom_outer_directory)) return
    if (this%basis%n_fields /= 4) call neko_error( &
         'independent coordinate export requires a four-field basis')
    r = this%basis%n_modes
    n = this%simulation%fluid%u%dof%size()
    if (r < 1 .or. size(this%basis%modes%x,1) /= 4*n) call neko_error( &
         'independent coordinate export received an invalid dictionary')
    allocate(local_norm(2,r), global_norm(2,r))
    local_norm = 0.0_rp
    do i = 1, r
       do c = 1, 3
          first = (c-1)*n + 1
          last = c*n
          local_norm(1,i) = local_norm(1,i) + sum(this%weights%x * &
               this%basis%modes%x(first:last,i)**2)
       end do
       local_norm(2,i) = sum(this%weights%x * &
            this%basis%modes%x(3*n+1:4*n,i)**2)
    end do
    call MPI_Allreduce(local_norm, global_norm, 2*r, MPI_REAL_PRECISION, &
         MPI_SUM, NEKO_COMM, ierr)
    filename = trim(this%rom_outer_directory)//'/independent_rom_coordinate_map.csv'
    if (pe_rank == 0) then
       open(newunit=unit, file=trim(filename), status='replace', action='write')
       write(unit, '(A)') &
            'dictionary_index,family,family_index,variable,velocity_mass_norm,scalar_mass_norm'
       do i = 1, r
          family = 'unknown'; family_index = i
          if (allocated(this%forward_family_indices)) then
             do c = 1, size(this%forward_family_indices)
                if (this%forward_family_indices(c) == i) then
                   family = 'forward'; family_index = c
                end if
             end do
          end if
          if (allocated(this%adjoint_family_indices)) then
             do c = 1, size(this%adjoint_family_indices)
                if (this%adjoint_family_indices(c) == i) then
                   family = 'adjoint'; family_index = c
                end if
             end do
          end if
          threshold = 100.0_rp * epsilon(1.0_rp) * &
               max(1.0_rp, maxval(global_norm(:,i)))
          if (global_norm(1,i) > threshold .and. &
               global_norm(2,i) <= threshold) then
             variable = 'velocity'
          else if (global_norm(2,i) > threshold .and. &
               global_norm(1,i) <= threshold) then
             variable = 'scalar'
          else
             close(unit)
             call neko_error('independent ROM dictionary contains a mixed or zero coordinate')
          end if
          write(unit, '(I0,",",A,",",I0,",",A,",",ES24.16,",",ES24.16)') &
               i, trim(family), family_index, trim(variable), &
               sqrt(max(0.0_rp,global_norm(1,i))), &
               sqrt(max(0.0_rp,global_norm(2,i)))
       end do
       close(unit)
    end if
    deallocate(local_norm, global_norm)
  end subroutine rom_problem_write_independent_coordinate_map

  !> Write reduced forward and adjoint coefficient histories for one inner step.
  !! The field trajectory is the physical inspection output; these compact CSV
  !! files expose the exact common-basis coordinates used to produce it,
  !! including the scalar contribution when a four-field basis is active.
  subroutine rom_problem_write_coefficients(this, inner)
    class(rom_problem_t), intent(in) :: this
    integer, intent(in) :: inner
    integer :: unit, step, mode, r, ra
    character(len=128) :: mode_name
    real(kind=rp), allocatable :: physical_adjoint(:, :)

    ! The reduced trajectory is replicated on all ranks, but this is one
    ! shared CSV per candidate.  Restrict the write to Neko's root rank.
    call rom_problem_write_independent_coordinate_map(this)
    if (pe_rank /= 0 .or. .not. allocated(this%rom_inner_directory)) return
    r = this%states%get_nrows()
    if (this%urans_closure_enabled .and. allocated(this%exact_adjoint%x)) then
       ra = this%exact_adjoint%get_nrows()
    else
       ! The ordinary E:E path stores its exact discrete adjoint directly in
       ! `adjoint`; `exact_adjoint` is reserved for the forward-constrained
       ! enriched branch.
       ra = this%adjoint%get_nrows()
    end if
    write(mode_name, '("forward_coefficients_inner_",I3.3,".csv")') inner
    open(newunit=unit, file=trim(this%rom_inner_directory)//trim(mode_name), &
         status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, r
       write(mode_name, '(A,I0)') ',a_', mode
       write(unit, '(A)', advance='no') trim(mode_name)
    end do
    write(unit, '(A)') ''
    do step = 0, this%n_steps
       write(unit, '(I0,",",ES24.16)', advance='no') step, &
            this%time_start + real(step, rp) * this%dt
       do mode = 1, r
          write(unit, '(",",ES24.16)', advance='no') this%states%x(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)

    if (.not. this%backward_ready) return
    if (this%urans_closure_enabled .and. allocated(this%exact_adjoint%x)) then
       call rom_problem_physical_adjoint_trajectory(this, this%exact_adjoint%x, &
            physical_adjoint, .false.)
    else
       call rom_problem_physical_adjoint_trajectory(this, this%adjoint%x, &
            physical_adjoint, this%forward_constrained_enriched)
    end if
    write(mode_name, '("adjoint_coefficients_inner_",I3.3,".csv")') inner
    open(newunit=unit, file=trim(this%rom_inner_directory)//trim(mode_name), &
         status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, ra
       write(mode_name, '(A,I0)') ',lambda_', mode
       write(unit, '(A)', advance='no') trim(mode_name)
    end do
    write(unit, '(A)') ''
    do step = 0, this%n_steps
       write(unit, '(I0,",",ES24.16)', advance='no') step, &
            this%time_start + real(step, rp) * this%dt
       do mode = 1, ra
          write(unit, '(",",ES24.16)', advance='no') physical_adjoint(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
    deallocate(physical_adjoint)
  end subroutine rom_problem_write_coefficients

  !> Convert a trajectory of discrete coefficient covectors p to physical
  !! basis expansion coordinates z=H^{-T}p for output/reconstruction only.
  !! A single DGESV call factors the mass matrix once for all time samples.
  !! Sensitivity recursions continue to use their original covector p.
  subroutine rom_problem_physical_adjoint_trajectory(this, covectors, coefficients, &
       test_space)
    class(rom_problem_t), intent(in) :: this
    real(kind=rp), intent(in) :: covectors(:, :)
    real(kind=rp), allocatable, intent(out) :: coefficients(:, :)
    logical, intent(in) :: test_space
    real(kind=rp), allocatable :: system(:, :), rhs(:, :)
    integer, allocatable :: pivots(:)
    integer :: n, nrhs, info

    n = size(covectors,1); nrhs = size(covectors,2)
    if (n < 1 .or. nrhs < 1) call neko_error( &
         'physical adjoint conversion received an empty coefficient trajectory')
    allocate(system(n,n), rhs(n,nrhs), pivots(n), coefficients(n,nrhs))
    if (test_space .and. this%forward_constrained_enriched) then
       if (this%enriched_mass%get_nrows() /= n) call neko_error( &
            'physical adjoint conversion does not match active test mass')
       system = transpose(this%enriched_mass%x)
    else
       if (this%mass%get_nrows() /= n) call neko_error( &
            'physical adjoint conversion does not match active trial mass')
       system = transpose(this%mass%x)
    end if
    rhs = covectors
    call dgesv(n, nrhs, system, n, pivots, rhs, n, info)
    coefficients = rhs
    if (info /= 0 .or. any(.not. ieee_is_finite(coefficients))) call neko_error( &
         'failed to convert ROM adjoint covector to physical expansion coefficients')
    deallocate(system, rhs, pivots)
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
       constraint, rom_forward_seconds, rom_adjoint_seconds, mma_seconds)
    class(rom_problem_t), intent(in) :: this
    integer, intent(in) :: outer, inner
    real(kind=rp), intent(in) :: objective, constraint
    real(kind=rp), intent(in) :: rom_forward_seconds, rom_adjoint_seconds
    real(kind=rp), intent(in) :: mma_seconds
    integer :: unit, ios
    character(len=1024) :: filename
    character(len=128) :: diagnostics_file, design_file
    character(len=128) :: forward_file, adjoint_coeff_file

    if (pe_rank /= 0 .or. .not. allocated(this%rom_inner_directory)) return
    write(diagnostics_file, '("objective_diagnostics_inner_",I3.3,".csv")') inner
    filename = trim(this%rom_inner_directory)//trim(diagnostics_file)
    open(newunit=unit, file=trim(filename), status='replace', action='write', &
         iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM objective diagnostics')
    write(design_file, '("design0.f",I5.5)') inner
    write(forward_file, '("forward_coefficients_inner_",I3.3,".csv")') inner
    write(adjoint_coeff_file, '("adjoint_coefficients_inner_",I3.3,".csv")') inner
    write(unit, '(A)') 'outer_iteration,inner_iteration,objective,'// &
         'scalar_mixing,viscous_dissipation,brinkman_dissipation,'// &
         'volume_constraint,rom_forward_seconds,rom_adjoint_seconds,'// &
         'mma_seconds,adaptive_strong_divergence,adaptive_weak_continuity,'// &
         'adaptive_boundary_residual,adaptive_mass_condition,'// &
         'sensitivity_source,design_file,'// &
         'forward_coefficients,adjoint_coefficients,update_status'
    write(unit, '(I0,",",I0,12(",",ES24.16),",",A,",",A,",",A,",",A,",",A)') &
         outer, inner, &
         objective, this%scalar_mixing_value, this%viscous_value, &
         this%brinkman_value, constraint, rom_forward_seconds, &
         rom_adjoint_seconds, mma_seconds, this%adaptive_strong_divergence, &
         this%adaptive_weak_continuity, this%adaptive_boundary_residual, &
         this%adaptive_mass_condition, trim(this%sensitivity_source), &
         trim(design_file), trim(forward_file), trim(adjoint_coeff_file), &
         'accepted'
    close(unit)
    if (this%eddy_viscosity_requested /= 0.0_rp) then
       write(diagnostics_file, '("eddy_viscosity_inner_",I3.3,".csv")') inner
       filename = trim(this%rom_inner_directory)//trim(diagnostics_file)
       open(newunit=unit, file=trim(filename), status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not open ROM eddy viscosity objective diagnostics')
       write(unit,'(A)') 'outer,inner,ratio,fit_error,molecular,modelled,effective,used_in_objective'
       write(unit,'(*(G0,:,","))') outer, inner, this%eddy_viscosity_ratio, &
            this%eddy_viscosity_fit_error, this%viscous_molecular_value, &
            this%viscous_closure_value, this%viscous_molecular_value+this%viscous_closure_value, &
            this%viscous_value
       close(unit)
    end if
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
       if (r > this%test_basis%n_modes) call neko_error( &
            'ROM adjoint coefficient count exceeds the enriched basis')
    else if (r /= this%mass%get_nrows()) then
       call neko_error('ROM trajectory coefficient count does not match the retained basis')
    end if
    call neko_scratch_registry%request_vector(reconstruction, &
         reconstruction_index, n, .true.)
    do c = 1, 3
       if (include_lift) then
          reconstruction = this%lift_velocity(c)
       else
          reconstruction = 0.0_rp
       end if
       do i = 1, r
          if (use_test) then
             call vector_add2s2(reconstruction, this%test_velocity_modes(c,i), &
                  coefficients(i))
          else
             call vector_add2s2(reconstruction, this%velocity_modes(c,i), &
                  coefficients(i))
          end if
       end do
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
    integer :: reconstruction_index, n, r, i
    logical :: use_test

    use_test = .false.
    if (present(test_space)) use_test = test_space

    if (.not. this%has_scalar) return
    r = size(coefficients); n = this%weights%size()
    if (use_test) then
       if (r > this%test_basis%n_modes) call neko_error( &
            'ROM adjoint scalar coefficient count exceeds the enriched basis')
    else if (r /= this%mass%get_nrows()) then
       call neko_error('ROM scalar coefficient count does not match the retained basis')
    end if
    call neko_scratch_registry%request_vector(reconstruction, &
         reconstruction_index, n, .true.)
    if (include_lift) then
       reconstruction = this%scalar_lift
    else
       reconstruction = 0.0_rp
    end if
    do i = 1, r
       if (use_test) then
          call vector_add2s2(reconstruction, this%test_scalar_modes(i), coefficients(i))
       else
          call vector_add2s2(reconstruction, this%scalar_modes(i), coefficients(i))
       end if
    end do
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
               this%states%x(:,step+1), this%rom_velocity, .true.)
          if (this%has_scalar) call rom_problem_reconstruct_scalar(this, &
               this%states%x(:,step+1), this%rom_scalar, .true.)
          sample_time = this%time_start + real(step, rp) * this%dt
          call this%rom_forward_trajectory_output%sample( &
               real(sample_time, kind=dp))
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
    real(kind=rp), allocatable :: physical_adjoint(:, :)
    logical :: use_test

    stride = nint(this%trajectory_output_interval / this%dt)
    tolerance = 1.0e-8_rp * max(1.0_rp, this%trajectory_output_interval)
    if (stride < 1 .or. abs(real(stride, rp) * this%dt - &
         this%trajectory_output_interval) > tolerance) call neko_error( &
         'ROM trajectory output interval is not an integer multiple of dt')
    use_test = this%petrov_galerkin .or. this%forward_constrained_enriched
    if (this%urans_closure_enabled .and. allocated(this%exact_adjoint%x)) then
       use_test = .false.
       call rom_problem_physical_adjoint_trajectory(this, this%exact_adjoint%x, &
            physical_adjoint, use_test)
    else
       call rom_problem_physical_adjoint_trajectory(this, this%adjoint%x, &
            physical_adjoint, use_test)
    end if
    do step = 0, this%n_steps
       if (mod(step, stride) == 0 .or. step == this%n_steps) then
          call rom_problem_reconstruct_velocity(this, &
               physical_adjoint(:,step+1), this%rom_adjoint_velocity, .false., use_test)
          if (this%has_scalar) call rom_problem_reconstruct_scalar(this, &
               physical_adjoint(:,step+1), this%rom_adjoint_scalar, .false., use_test)
          sample_time = this%time_start + real(step, rp) * this%dt
          call this%rom_adjoint_trajectory_output%sample( &
               real(sample_time, kind=dp))
       end if
    end do
    deallocate(physical_adjoint)
  end subroutine rom_problem_write_adjoint_trajectory

  !> Close and release ROM field-output streams.
  subroutine rom_problem_free_outputs(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: i
    call this%rom_forward_output%free(); call this%rom_design_output%free()
    call this%rom_sensitivity_output%free()
    call this%rom_forward_trajectory_output%free()
    call this%rom_adjoint_trajectory_output%free()
    do i = 1, 3
       call this%rom_velocity(i)%free()
       call this%rom_adjoint_velocity(i)%free()
    end do
    call this%rom_scalar%free(); call this%rom_adjoint_scalar%free()
    if (allocated(this%rom_inner_directory)) deallocate(this%rom_inner_directory)
    if (allocated(this%rom_outer_directory)) deallocate(this%rom_outer_directory)
    if (allocated(this%rom_output_root)) deallocate(this%rom_output_root)
    this%output_outer_iteration = -1
    this%output_inner_iteration = -1
    this%rom_outputs_initialized = .false.
  end subroutine rom_problem_free_outputs

  !> Preserve the accepted physical reference velocity basis for adaptation.
  !! The copy is made only at the outer basis handoff.  Candidate evaluations
  !! always start from this immutable reference, preventing compounded
  !! D(chi)-division across inner iterations.
  subroutine rom_problem_save_reference_basis(this)
    class(rom_problem_t), intent(inout) :: this
    type(field_t), pointer :: chi_field
    type(field_t) :: potential_field, grad_x, grad_y, grad_z
    type(vector_t), allocatable :: unique_modes(:,:)
    type(vector_t) :: diagnostic_factor, diagnostic_correction(3)
    type(vector_t) :: diagnostic_difference, diagnostic_divergence
    integer :: n, r, e, c, i, j, k, n_unique
    integer :: source_mode, source_family
    real(kind=rp) :: timer_start
    real(kind=rp) :: reconstruction_error, gauge_residual, reference_norm
    logical :: found
    character(len=256) :: diagnostic_message

    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    if (.not. this%basis_transform_adaptive) return
    this%potential_construction_seconds = 0.0_rp
    this%potential_poisson_solves = 0.0_rp
    n = this%weights%size()
    r = size(this%velocity_modes, 2)
    e = size(this%test_velocity_modes, 2)
    allocate(this%reference_velocity_modes(3, r))
    allocate(this%reference_test_velocity_modes(3, e))
    do i = 1, r
       do c = 1, 3
          call this%reference_velocity_modes(c, i)%init(n)
          call vector_copy(this%reference_velocity_modes(c, i), &
               this%velocity_modes(c, i))
       end do
    end do
    do i = 1, e
       do c = 1, 3
          call this%reference_test_velocity_modes(c, i)%init(n)
          call vector_copy(this%reference_test_velocity_modes(c, i), &
               this%test_velocity_modes(c, i))
       end do
    end do
    call this%reference_chi%init(n)
    call this%reference_D%init(n)
    chi_field => neko_registry%get_field('brinkman_amplitude')
    call field_to_vector(this%reference_chi, chi_field)
    call vector_copy(this%reference_D, this%reference_chi)
    call vector_cmult(this%reference_D, this%basis_transform_tau)
    call vector_cadd(this%reference_D, 1.0_rp)
    nullify(chi_field)
    if (this%basis_transform == 'vector_potential') then
       ! One shared solve set covers forward and independently selected test
       ! directions. Exact duplicates (including an enriched prefix) share the
       ! same stored potential and index.
       allocate(unique_modes(3, r + e))
       allocate(this%reference_potential_forward_map(r), &
            this%reference_potential_test_map(e))
       n_unique = 0
       do i = 1, r
          found = .false.
          do j = 1, n_unique
             if (rom_problem_velocity_modes_equal( &
                  this%reference_velocity_modes(:,i), unique_modes(:,j))) then
                this%reference_potential_forward_map(i) = j
                found = .true.
                exit
             end if
          end do
          if (.not. found) then
             n_unique = n_unique + 1
             do c = 1, 3
                call unique_modes(c,n_unique)%init(n)
                call vector_copy(unique_modes(c,n_unique), &
                     this%reference_velocity_modes(c,i))
             end do
             this%reference_potential_forward_map(i) = n_unique
          end if
       end do
       do i = 1, e
          found = .false.
          do j = 1, n_unique
             if (rom_problem_velocity_modes_equal( &
                  this%reference_test_velocity_modes(:,i), unique_modes(:,j))) then
                this%reference_potential_test_map(i) = j
                found = .true.
                exit
             end if
          end do
          if (.not. found) then
             n_unique = n_unique + 1
             do c = 1, 3
                call unique_modes(c,n_unique)%init(n)
                call vector_copy(unique_modes(c,n_unique), &
                     this%reference_test_velocity_modes(c,i))
             end do
             this%reference_potential_test_map(i) = n_unique
          end if
       end do
       timer_start = real(MPI_WTIME(),rp)
       select type (fluid => this%simulation%fluid)
       type is (fluid_pnpn_t)
          call this%reference_forward_potential%construct( &
               fluid%c_Xh, unique_modes(:,1:n_unique), &
               fluid%bcs_vel_projector, 1.0e-10_rp, 500)
       class default
          call neko_error('vector-potential ROM requires a Pn/Pn fluid')
       end select
       this%potential_construction_seconds = real(MPI_WTIME(),rp) - timer_start
       this%potential_poisson_solves = &
            real(this%reference_forward_potential%solve_count,rp)
       ! Outer-basis diagnostics use the exact candidate correction operator:
       ! native gathered curl followed by the homogeneous velocity projector.
       ! The scalar Poisson gauge is also measured rather than presumed.
       call diagnostic_factor%init(n)
       diagnostic_factor = 1.0_rp
       call diagnostic_difference%init(n)
       call diagnostic_divergence%init(n)
       do c = 1, 3
          call diagnostic_correction(c)%init(n)
       end do
       call potential_field%init(this%simulation%fluid%u%dof, 'vp_diag_potential')
       call grad_x%init(this%simulation%fluid%u%dof, 'vp_diag_grad_x')
       call grad_y%init(this%simulation%fluid%u%dof, 'vp_diag_grad_y')
       call grad_z%init(this%simulation%fluid%u%dof, 'vp_diag_grad_z')
       do j = 1, n_unique
          source_family = 0
          source_mode = 0
          do i = 1, r
             if (this%reference_potential_forward_map(i) == j) then
                source_family = 1
                source_mode = i
                exit
             end if
          end do
          if (source_family == 0) then
             do i = 1, e
                if (this%reference_potential_test_map(i) == j) then
                   source_family = 2
                   source_mode = i
                   exit
                end if
             end do
          end if
          if (source_family == 0) call neko_error( &
               'Vector-potential direction has no reference velocity mode')
          call this%reference_forward_potential%apply( &
               j, diagnostic_factor, diagnostic_correction)
          reference_norm = 0.0_rp
          do c = 1, 3
             if (source_family == 1) then
                call vector_copy(diagnostic_difference, diagnostic_correction(c))
                call vector_add2s2(diagnostic_difference, &
                     this%reference_velocity_modes(c,source_mode), -1.0_rp)
                reference_norm = reference_norm + vector_glsc3( &
                     this%reference_velocity_modes(c,source_mode), this%weights, &
                     this%reference_velocity_modes(c,source_mode))
             else
                call vector_copy(diagnostic_difference, diagnostic_correction(c))
                call vector_add2s2(diagnostic_difference, &
                     this%reference_test_velocity_modes(c,source_mode), -1.0_rp)
                reference_norm = reference_norm + vector_glsc3( &
                     this%reference_test_velocity_modes(c,source_mode), this%weights, &
                     this%reference_test_velocity_modes(c,source_mode))
             end if
             if (c == 1) then
                call vector_to_field(potential_field, &
                     this%reference_forward_potential%potential(c,j))
                if (NEKO_BCKND_DEVICE .eq. 1) then
                   call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, &
                        potential_field%x_d, this%simulation%fluid%c_Xh)
                else
                   call grad(grad_x%x, grad_y%x, grad_z%x, potential_field%x, &
                        this%simulation%fluid%c_Xh)
                end if
                call field_to_vector(diagnostic_divergence, grad_x)
             else if (c == 2) then
                call vector_to_field(potential_field, &
                     this%reference_forward_potential%potential(c,j))
                if (NEKO_BCKND_DEVICE .eq. 1) then
                   call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, &
                        potential_field%x_d, this%simulation%fluid%c_Xh)
                else
                   call grad(grad_x%x, grad_y%x, grad_z%x, potential_field%x, &
                        this%simulation%fluid%c_Xh)
                end if
                call field_to_vector(diagnostic_difference, grad_y)
                call vector_add2(diagnostic_divergence, diagnostic_difference)
             else
                call vector_to_field(potential_field, &
                     this%reference_forward_potential%potential(c,j))
                if (NEKO_BCKND_DEVICE .eq. 1) then
                   call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, &
                        potential_field%x_d, this%simulation%fluid%c_Xh)
                else
                   call grad(grad_x%x, grad_y%x, grad_z%x, potential_field%x, &
                        this%simulation%fluid%c_Xh)
                end if
                call field_to_vector(diagnostic_difference, grad_z)
                call vector_add2(diagnostic_divergence, diagnostic_difference)
             end if
          end do
          ! Compute the full vector reconstruction after the gauge derivative
          ! loop reused the difference scratch.
          reconstruction_error = 0.0_rp
          do c = 1, 3
             call vector_copy(diagnostic_difference, diagnostic_correction(c))
             if (source_family == 1) then
                call vector_add2s2(diagnostic_difference, &
                     this%reference_velocity_modes(c,source_mode), -1.0_rp)
             else
                call vector_add2s2(diagnostic_difference, &
                     this%reference_test_velocity_modes(c,source_mode), -1.0_rp)
             end if
             reconstruction_error = reconstruction_error + vector_glsc3( &
                  diagnostic_difference, this%weights, diagnostic_difference)
          end do
          reconstruction_error = sqrt(max(0.0_rp,reconstruction_error)) / &
               max(sqrt(max(0.0_rp,reference_norm)),tiny(1.0_rp))
          gauge_residual = sqrt(max(0.0_rp,vector_glsc3( &
               diagnostic_divergence,this%weights,diagnostic_divergence)))
          write(diagnostic_message, '(A,I0,A,ES12.4,A,ES12.4)') &
               'VP reference mode ', j, ' assembled-curl reconstruction error=', &
               reconstruction_error, ' Coulomb-gauge residual=', gauge_residual
          call neko_log%message(trim(diagnostic_message))
       end do
       do c = 1, 3
          call diagnostic_correction(c)%free()
       end do
       call diagnostic_factor%free()
       call diagnostic_difference%free()
       call diagnostic_divergence%free()
       call potential_field%free()
       call grad_x%free(); call grad_y%free(); call grad_z%free()
       do j = 1, n_unique
          do c = 1, 3
             call unique_modes(c,j)%free()
          end do
       end do
       deallocate(unique_modes)
    end if
    this%reference_modes_saved = .true.
  end subroutine rom_problem_save_reference_basis

  !> Exact equality is used only to identify vectors that can share a linear
  !! reference-potential solve. Near-duplicate POD directions remain distinct.
  logical function rom_problem_velocity_modes_equal(left, right)
    type(vector_t), intent(in) :: left(3), right(3)
    type(vector_t) :: difference
    integer :: c, n
    rom_problem_velocity_modes_equal = .true.
    n = left(1)%size()
    do c = 1, 3
       if (left(c)%size() /= n .or. right(c)%size() /= n) then
          rom_problem_velocity_modes_equal = .false.
          return
       end if
    end do
    call difference%init(3*n)
    do c = 1, 3
       difference%x((c-1)*n+1:c*n) = left(c)%x - right(c)%x
    end do
    call vector_absval(difference)
    rom_problem_velocity_modes_equal = vector_glmax(difference) == 0.0_rp
    call difference%free()
  end function rom_problem_velocity_modes_equal

  !> Release the immutable adaptive reference basis and its design field.
  subroutine rom_problem_free_reference_basis(this)
    class(rom_problem_t), intent(inout) :: this
    integer :: i, c
    call this%reference_forward_potential%free()
    if (allocated(this%reference_potential_forward_map)) &
         deallocate(this%reference_potential_forward_map)
    if (allocated(this%reference_potential_test_map)) &
         deallocate(this%reference_potential_test_map)
    if (allocated(this%reference_velocity_modes)) then
       do i = 1, size(this%reference_velocity_modes, 2)
          do c = 1, size(this%reference_velocity_modes, 1)
             call this%reference_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_velocity_modes)
    end if
    if (allocated(this%reference_test_velocity_modes)) then
       do i = 1, size(this%reference_test_velocity_modes, 2)
          do c = 1, size(this%reference_test_velocity_modes, 1)
             call this%reference_test_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_test_velocity_modes)
    end if
    call this%reference_chi%free()
    call this%reference_D%free()
    this%reference_modes_saved = .false.
    this%potential_construction_seconds = 0.0_rp
    this%potential_poisson_solves = 0.0_rp
  end subroutine rom_problem_free_reference_basis

  !> Release vector and matrix containers owned by the ROM problem.
  subroutine rom_problem_free_arrays(this, preserve_family_indices)
    class(rom_problem_t), intent(inout) :: this
    logical, intent(in), optional :: preserve_family_indices
    integer :: i, j, k
    logical :: preserve_indices

    call this%convection_gl%free()
    if (allocated(this%memory_A)) deallocate(this%memory_A)
    if (allocated(this%memory_D)) deallocate(this%memory_D)
    this%eddy_viscosity_calibrated = .false.
    this%eddy_viscosity_ratio = 0.0_rp
    this%eddy_viscosity_fit_error = -1.0_rp
    preserve_indices = .false.
    if (present(preserve_family_indices)) preserve_indices = preserve_family_indices
    if (allocated(this%projected_convection_cache)) then
       do i = 1, size(this%projected_convection_cache)
          call this%projected_convection_cache(i)%free()
       end do
       deallocate(this%projected_convection_cache)
    end if
    this%projected_tensor_cache_valid = .false.
    this%scalar_mixing_cache_valid = .false.
    this%scalar_transport_cache_valid = .false.
    call this%scalar_mass_cache%free()
    call this%scalar_adjoint_mass_cache%free()
    call this%scalar_diffusion_cache%free()
    call this%scalar_adjoint_diffusion_cache%free()
    call this%scalar_diffusion_lift_cache%free()
    call this%scalar_adjoint_diffusion_lift_cache%free()
    call this%weights%free(); call this%viscous_mask%free()
    call this%brinkman_mask%free(); call this%scalar_mixing_mask%free()
    call this%volume_mask%free()
    if (allocated(this%velocity_modes)) then
       do i = 1, size(this%velocity_modes,1)
          do j = 1, size(this%velocity_modes,2)
             call this%velocity_modes(i,j)%free()
          end do
       end do
       deallocate(this%velocity_modes)
    end if
    if (allocated(this%velocity_gradients)) then
       do i = 1, size(this%velocity_gradients,1)
          do j = 1, size(this%velocity_gradients,2)
             do k = 1, size(this%velocity_gradients,3)
                call this%velocity_gradients(i,j,k)%free()
             end do
          end do
       end do
       deallocate(this%velocity_gradients)
    end if
    if (allocated(this%test_velocity_modes)) then
       do i = 1, size(this%test_velocity_modes,1)
          do j = 1, size(this%test_velocity_modes,2)
             call this%test_velocity_modes(i,j)%free()
          end do
       end do
       deallocate(this%test_velocity_modes)
    end if
    if (allocated(this%test_velocity_gradients)) then
       do i = 1, size(this%test_velocity_gradients,1)
          do j = 1, size(this%test_velocity_gradients,2)
             do k = 1, size(this%test_velocity_gradients,3)
                call this%test_velocity_gradients(i,j,k)%free()
             end do
          end do
       end do
       deallocate(this%test_velocity_gradients)
    end if
    do i = 1, 3; call this%lift_velocity(i)%free(); end do
    do i = 1, 3
       do j = 1, 3
          call this%lift_gradients(i,j)%free()
       end do
    end do
    if (allocated(this%scalar_modes)) then
       do i = 1, size(this%scalar_modes)
          call this%scalar_modes(i)%free()
          do j = 1, size(this%scalar_gradients,2)
             call this%scalar_gradients(i,j)%free()
          end do
       end do
       deallocate(this%scalar_modes, this%scalar_gradients)
    end if
    if (allocated(this%test_scalar_modes)) then
       do i = 1, size(this%test_scalar_modes)
          call this%test_scalar_modes(i)%free()
          do j = 1, size(this%test_scalar_gradients,2)
             call this%test_scalar_gradients(i,j)%free()
          end do
       end do
       deallocate(this%test_scalar_modes, this%test_scalar_gradients)
    end if
    call this%scalar_diffusivity%free(); call this%scalar_lift%free()
    call this%scalar_reference%free()
    do i = 1, 3; call this%scalar_lift_gradients(i)%free(); end do
    call this%mass%free(); call this%trial_mass%free(); call this%fixed_constant%free()
    call this%fixed_linear%free(); call this%fixed_implicit%free()
    call this%enriched_mass%free(); call this%enriched_fixed_linear%free()
    call this%family_cross_mass%free()
    call this%enriched_fixed_implicit%free()
    call this%spatial_closure_operator%free()
    call this%candidate_enriched_brinkman%free()
    call this%enriched_adjoint_model%free()
    if (allocated(this%quadratic)) then
       do i = 1, size(this%quadratic); call this%quadratic(i)%free(); end do
       deallocate(this%quadratic)
    end if
    call this%viscous_constant%free(); call this%viscous_linear%free()
    call this%viscous_quadratic%free(); call this%initial_state%free()
    call this%enriched_viscous_linear%free(); call this%enriched_viscous_cross%free()
    call this%enriched_scalar_mixing_linear%free()
    call this%enriched_scalar_mixing_cross%free()
    call this%candidate_objective_enriched_lift%free()
    call this%candidate_objective_enriched_cross%free()
    call this%scalar_mixing_constant%free(); call this%scalar_mixing_linear%free()
    call this%scalar_mixing_quadratic%free()
    if (allocated(this%cross_mass_singular_values)) &
         deallocate(this%cross_mass_singular_values)
    if (.not. preserve_indices) then
       if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
       if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)
    end if
    this%cross_mass_retained_rank = 0
    this%cross_mass_sigma_min = 0.0_rp
    this%cross_mass_sigma_max = 0.0_rp
    this%cross_mass_condition = huge(0.0_rp)
    this%enriched_adjoint_rank = 0
  end subroutine rom_problem_free_arrays

end module rom_problem
