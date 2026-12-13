!> Runtime owner for the frozen URANS closure contribution to the reduced ROM.
!! Reference fields are held only between stream reception and projection.
!! Reduced knot operators and lifts then remain owned here for the BDF1
!! integrator and its exact discrete adjoint.
module rom_closures
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use num_types, only: rp
  use field, only: field_t
  use device, only: HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE
  use vector, only: vector_t
  use matrix, only: matrix_t
  use lapack_interfaces, only: dgesvd, dsyev, dgesv
  use logger, only: neko_log
  use utils, only: neko_error
  use state_recover, only: state_recover_t
  use neko_ext, only: field_to_vector
  use rom_assembly, only: rom_build_symmetric_strains, rom_assemble_urans_closure
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  !> Declarative closure contract. The flags describe supported contribution
  !! classes; each owner keeps its mathematically specific residual/derivative
  !! methods rather than implementing a forced common call signature.
  type, public :: rom_closure_capabilities_t
     logical :: fits_reference_trajectory = .false.
     logical :: frozen_between_candidates = .false.
     logical :: explicit_residual = .false.
     logical :: implicit_step_matrix = .false.
     logical :: lift_or_constant = .false.
     logical :: auxiliary_state = .false.
     logical :: time_varying_reference = .false.
     logical :: objective_contribution = .false.
     logical :: exact_discrete_adjoint = .false.
     logical :: projected_adjoint = .false.
     logical :: adaptive_basis_transform = .false.
     logical :: overintegrated_quadrature = .false.
     logical :: streamed_recovery = .false.
     logical :: diagnostic_fit_only = .false.
   contains
     procedure, public :: merge => rom_closure_capabilities_merge
  end type rom_closure_capabilities_t

  !> Shared ROM settings consumed only by closure compatibility checks.
  !! This record deliberately excludes runtime problem state and fit data.
  type, public :: rom_closure_compatibility_t
     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: basis_transform = 'none'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     character(len=32) :: time_scheme = 'bdf1'
     logical :: differentiate_basis = .false.
     logical :: diagnostic_audit = .false.
     logical :: spatial_closure_enabled = .false.
     logical :: urans_closure_enabled = .false.
     integer :: history_outer_iterations = 1
     integer :: inner_iterations = 1
     integer :: basis_forward_modes = 0
     real(kind=rp) :: eddy_viscosity_ratio = 0.0_rp
  end type rom_closure_compatibility_t

  type, public :: rom_urans_closure_t
     logical :: enabled = .false.
     logical :: molecular_full_stress = .false.
     character(len=16), private :: representation = 'direct'
     character(len=16), private :: objective_statistics = 'reference'
     real(kind=rp) :: integration_start_rel = 0.0_rp
     real(kind=rp), allocatable :: knot_times(:)
     type(matrix_t), allocatable :: reduced_operator(:)
     type(vector_t), allocatable :: lift(:)
     type(field_t), allocatable :: reference_fields(:)
     integer :: fields_per_knot = 0
     integer :: outer_id = -1
     logical :: ready = .false.
   contains
     procedure, public :: configure => rom_urans_closure_configure
     procedure, public :: configure_from_json => &
          rom_urans_closure_configure_from_json
     procedure, public :: validate_configuration => &
          rom_urans_closure_validate_configuration
     procedure, public :: init_reduced => rom_urans_closure_init_reduced
     procedure, public :: init => rom_urans_closure_init_reduced
     procedure, public :: free => rom_urans_closure_free
     procedure, public :: validate_shape => rom_urans_closure_validate_shape
     procedure, public :: interpolate => rom_urans_closure_interpolate
     procedure, public :: has_reference => rom_urans_closure_has_reference
     procedure, public :: mark_received => rom_urans_closure_mark_received
     procedure, public :: receive => rom_urans_closure_receive
     procedure, public :: project => rom_urans_closure_project
     procedure, public :: project_basis => rom_urans_closure_project_basis
     procedure, public :: capabilities => rom_urans_closure_capabilities
  end type rom_urans_closure_t

  !> Calibrated temporal defect contribution and its fitting evidence.
  !! The online ROM consumes explicit_operator and (when enabled)
  !! history_operator; fitting arrays live here only until diagnostics export.
  type, public :: rom_memory_closure_t
     logical :: enabled = .false.
     logical :: use_history = .true.
     real(kind=rp) :: tau = 0.1_rp
     real(kind=rp) :: relative_ridge = 0.01_rp
     real(kind=rp) :: relative_error = 0.0_rp
     integer :: retained_rank = 0
     real(kind=rp), allocatable :: explicit_operator(:,:), history_operator(:,:)
     integer, allocatable :: fit_indices(:)
     real(kind=rp), allocatable :: singular_values(:), fit_times(:)
     real(kind=rp), allocatable :: fit_reference(:,:), target(:,:), predicted(:,:)
     logical, private :: runtime_enabled = .false.
     integer, allocatable, private :: runtime_indices(:)
     real(kind=rp), allocatable, private :: runtime_operator(:,:)
     real(kind=rp), private :: runtime_tau = 0.0_rp
   contains
     procedure, public :: configure => rom_memory_closure_configure
     procedure, public :: configure_from_json => &
          rom_memory_closure_configure_from_json
     procedure, public :: validate_configuration => &
          rom_memory_closure_validate_configuration
     procedure, public :: fit => rom_memory_closure_fit
     procedure, public :: project_reference => rom_memory_closure_project_reference
     procedure, public :: set_runtime => rom_memory_closure_set_runtime
     procedure, public :: clear_runtime => rom_memory_closure_clear_runtime
     procedure, public :: has_runtime => rom_memory_closure_has_runtime
     procedure, public :: runtime_size => rom_memory_closure_runtime_size
     procedure, public :: copy_runtime => rom_memory_closure_copy_runtime
     procedure, public :: is_fitted => rom_memory_closure_is_fitted
     procedure, public :: needs_fit => rom_memory_closure_needs_fit
     procedure, public :: add_explicit_operator => &
          rom_memory_closure_add_explicit_operator
     procedure, public :: memory_alpha => rom_memory_closure_alpha
     procedure, public :: memory_beta => rom_memory_closure_beta
     procedure, public :: init_memory_state => rom_memory_closure_init_state
     procedure, public :: add_explicit_residual => rom_memory_closure_add_residual
     procedure, public :: advance_memory_state => rom_memory_closure_advance_state
     procedure, public :: add_future_adjoint => rom_memory_closure_add_future_adjoint
     procedure, public :: add_current_adjoint => rom_memory_closure_add_current_adjoint
     procedure, public :: write_fit_diagnostics => rom_memory_closure_write_fit_diagnostics
     procedure, public :: clear_fit_data => rom_memory_closure_clear_fit_data
     procedure, public :: capabilities => rom_memory_closure_capabilities
     procedure, public :: free => rom_memory_closure_free
  end type rom_memory_closure_t

  !> Weighted spatial POD residual fit and its owned reduced contribution.
  type, public :: rom_spatial_closure_t
     logical :: enabled = .false.
     logical :: fd_check = .false.
     real(kind=rp) :: relative_cutoff = 0.0_rp
     real(kind=rp), allocatable :: operator(:,:), singular_values(:), eigenvalues(:)
     real(kind=rp), allocatable :: quadrature(:), predicted(:,:), residual(:,:)
     integer :: retained_rank = 0
     real(kind=rp) :: absolute_cutoff = 0.0_rp, condition = 0.0_rp
     real(kind=rp) :: residual_norm = 0.0_rp, relative_residual = 0.0_rp
     real(kind=rp) :: antisymmetric_norm = 0.0_rp
     real(kind=rp) :: other_velocity_diffusion_norm = 0.0_rp
     real(kind=rp) :: other_scalar_diffusion_norm = 0.0_rp
     real(kind=rp) :: actual_energy = 0.0_rp, predicted_energy = 0.0_rp
     real(kind=rp) :: diffusion_cosine = 0.0_rp, diffusion_scale = 0.0_rp
   contains
     procedure, public :: configure => rom_spatial_closure_configure
     procedure, public :: configure_from_json => &
          rom_spatial_closure_configure_from_json
     procedure, public :: validate_configuration => &
          rom_spatial_closure_validate_configuration
     procedure, public :: fit => rom_spatial_closure_fit
     procedure, public :: form_residual_targets => rom_spatial_closure_form_residual_targets
     procedure, public :: project_reference => rom_spatial_closure_project_reference
     procedure, public :: capabilities => rom_spatial_closure_capabilities
     procedure, public :: free => rom_spatial_closure_free
  end type rom_spatial_closure_t

contains

  !> Configure closure activation and its molecular stress assembly policy.
  !! The adjoint Neko setting takes precedence; the fluid setting is the
  !! legacy fallback, and a nut field requires the full-stress path.
  subroutine rom_urans_closure_configure(this, enabled, parameters)
    class(rom_urans_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled
    type(json_file), intent(inout) :: parameters
    this%enabled = enabled
    call json_get_or_default(parameters, &
         'case.adjoint_fluid.full_stress_formulation', &
         this%molecular_full_stress, .false.)
    if (.not. this%molecular_full_stress .and. &
         parameters%valid_path('case.fluid.full_stress_formulation')) then
       call json_get(parameters, 'case.fluid.full_stress_formulation', &
            this%molecular_full_stress)
    end if
    if (parameters%valid_path('case.adjoint_fluid.nut_field')) &
         this%molecular_full_stress = .true.
  end subroutine rom_urans_closure_configure

  subroutine rom_urans_closure_configure_from_json(this, parameters)
    class(rom_urans_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: mode, representation, statistics
    logical :: enabled
    call json_get_or_default(parameters,'optimization.solver.rom.urans_closure.mode', &
         mode,'off')
    mode = trim(adjustl(mode))
    select case (mode)
    case ('off')
       enabled = .false.
    case ('eddy')
       enabled = .true.
    case default
       call neko_error('optimization.solver.rom.urans_closure.mode must be off or eddy')
    end select
    call json_get_or_default(parameters, &
         'optimization.solver.rom.urans_closure.representation',representation,'direct')
    representation = trim(adjustl(representation))
    if (representation /= 'direct') call neko_error( &
         'optimization.solver.rom.urans_closure.representation must be direct')
    call json_get_or_default(parameters, &
         'optimization.solver.rom.urans_closure.objective_statistics',statistics, &
         'reference')
    statistics = trim(adjustl(statistics))
    if (statistics /= 'reference' .and. statistics /= 'mean_only') &
         call neko_error('urans_closure.objective_statistics must be reference or mean_only')
    call this%configure(enabled,parameters)
    this%representation = representation
    this%objective_statistics = statistics
  end subroutine rom_urans_closure_configure_from_json

  subroutine rom_urans_closure_validate_configuration(this, compatibility, &
       parameters)
    class(rom_urans_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    if (.not. this%enabled) return
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'urans_pod') call neko_error( &
         'URANS ROM closure requires state_recovery.type=urans_pod')
    if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
         trim(compatibility%basis_adjoint) == 'forward') .or. &
         (trim(compatibility%basis_forward) == 'enriched' .and. &
         trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
         'URANS ROM closure currently supports only equal-space F:F or E:E bases')
    if (compatibility%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
         'URANS ROM closure cannot be combined with legacy eddy_viscosity.ratio')
    if (this%objective_statistics == 'reference') call neko_error( &
         'URANS ROM reference objective requires trace_R and scalar variance '// &
         'payload support; select mean_only explicitly')
    if (trim(compatibility%basis_transform) /= 'none') call neko_error( &
         'URANS ROM closure does not support adaptive or transformed bases')
    if (compatibility%history_outer_iterations /= 1) call neko_error( &
         'URANS ROM currently requires history_outer_iterations=1')
  end subroutine rom_urans_closure_validate_configuration

  subroutine rom_memory_closure_validate_configuration(this, compatibility, parameters)
    class(rom_memory_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    integer :: stream_rank
    if (.not. this%enabled) return
    if (compatibility%spatial_closure_enabled .or. &
         compatibility%urans_closure_enabled .or. &
         compatibility%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
         'memory_closure is independent of spatial/URANS/eddy viscosity closures')
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'pod' .and. trim(recovery_type) /= 'rom') &
         call neko_error('memory_closure requires ordinary streamed POD recovery')
    call json_get(parameters,'state_recovery.forward_stream.n_modes',stream_rank)
    if (compatibility%basis_forward_modes > 0 .and. &
         stream_rank /= compatibility%basis_forward_modes) call neko_error( &
         'memory_closure requires matching forward recovery and ROM ranks')
    if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
         trim(compatibility%basis_adjoint) == 'forward') .or. &
         (trim(compatibility%basis_forward) == 'enriched' .and. &
         trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
         'memory_closure supports only F:F and E:E')
    if (trim(compatibility%formulation) /= 'forward_galerkin' .and. &
         trim(compatibility%formulation) /= 'enriched_galerkin') call neko_error( &
         'memory_closure requires a square matching Galerkin basis')
    if (trim(compatibility%basis_transform) /= 'none' .or. &
         compatibility%differentiate_basis .or. &
         compatibility%history_outer_iterations /= 1 .or. &
         compatibility%diagnostic_audit .or. &
         trim(compatibility%sensitivity_source) /= 'exact_galerkin' .or. &
         trim(compatibility%time_scheme) /= 'bdf1') call neko_error( &
         'memory_closure requires fixed basis, history=1, exact BDF1 adjoint')
  end subroutine rom_memory_closure_validate_configuration

  subroutine rom_spatial_closure_validate_configuration(this, compatibility, parameters)
    class(rom_spatial_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    if (.not. this%enabled) return
    if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
         trim(compatibility%basis_adjoint) == 'forward') .or. &
         (trim(compatibility%basis_forward) == 'enriched' .and. &
         trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
         'spatial POD closure currently supports only F:F or E:E bases')
    if (trim(compatibility%formulation) /= 'forward_galerkin' .and. &
         trim(compatibility%formulation) /= 'enriched_galerkin') call neko_error( &
         'spatial POD closure requires a square Galerkin trial/test family')
    if (compatibility%history_outer_iterations /= 1) call neko_error( &
         'spatial POD closure requires history_outer_iterations=1')
    if (trim(compatibility%basis_transform) /= 'none' .or. &
         compatibility%differentiate_basis) call neko_error( &
         'spatial POD closure requires basis_transform=none and '// &
         'differentiate_basis=false')
    if (trim(compatibility%sensitivity_source) /= 'exact_galerkin') &
         call neko_error('spatial POD closure requires sensitivity_source=exact_galerkin')
    if (compatibility%diagnostic_audit) call neko_error( &
         'spatial POD closure does not support diagnostic_audit; use exact_galerkin sensitivity')
    if (trim(compatibility%time_scheme) /= 'bdf1') call neko_error( &
         'spatial POD closure currently requires time_scheme=bdf1')
    if (this%fd_check .and. compatibility%inner_iterations < 1) &
         call neko_error('spatial closure frozen directional FD check requires '// &
         'at least one MMA inner iteration')
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'pod' .and. trim(recovery_type) /= 'rom') &
         call neko_error('spatial POD closure requires ordinary POD/ROM state recovery')
    if (compatibility%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
         'spatial POD closure cannot be combined with molecular eddy_viscosity')
  end subroutine rom_spatial_closure_validate_configuration

  !> Combine active closure declarations: contribution support is a union,
  !! while a requested adjoint path must be supported by every active owner.
  subroutine rom_closure_capabilities_merge(this, item)
    class(rom_closure_capabilities_t), intent(inout) :: this
    type(rom_closure_capabilities_t), intent(in) :: item
    this%fits_reference_trajectory = this%fits_reference_trajectory .or. &
         item%fits_reference_trajectory
    this%frozen_between_candidates = this%frozen_between_candidates .or. &
         item%frozen_between_candidates
    this%explicit_residual = this%explicit_residual .or. item%explicit_residual
    this%implicit_step_matrix = this%implicit_step_matrix .or. item%implicit_step_matrix
    this%lift_or_constant = this%lift_or_constant .or. item%lift_or_constant
    this%auxiliary_state = this%auxiliary_state .or. item%auxiliary_state
    this%time_varying_reference = this%time_varying_reference .or. &
         item%time_varying_reference
    this%objective_contribution = this%objective_contribution .or. &
         item%objective_contribution
    this%exact_discrete_adjoint = this%exact_discrete_adjoint .and. &
         item%exact_discrete_adjoint
    this%projected_adjoint = this%projected_adjoint .and. item%projected_adjoint
    this%adaptive_basis_transform = this%adaptive_basis_transform .or. &
         item%adaptive_basis_transform
    this%overintegrated_quadrature = this%overintegrated_quadrature .or. &
         item%overintegrated_quadrature
    this%streamed_recovery = this%streamed_recovery .or. item%streamed_recovery
    this%diagnostic_fit_only = this%diagnostic_fit_only .or. item%diagnostic_fit_only
  end subroutine rom_closure_capabilities_merge

  subroutine rom_urans_closure_capabilities(this, capabilities)
    class(rom_urans_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%frozen_between_candidates = .true.
    capabilities%implicit_step_matrix = .true.
    capabilities%lift_or_constant = .true.
    capabilities%time_varying_reference = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%streamed_recovery = .true.
    capabilities%overintegrated_quadrature = .true.
  end subroutine rom_urans_closure_capabilities

  subroutine rom_memory_closure_capabilities(this, capabilities)
    class(rom_memory_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%fits_reference_trajectory = .true.
    capabilities%frozen_between_candidates = .true.
    capabilities%explicit_residual = .true.
    capabilities%auxiliary_state = this%use_history
    capabilities%exact_discrete_adjoint = .true.
    capabilities%streamed_recovery = .true.
    capabilities%overintegrated_quadrature = .true.
  end subroutine rom_memory_closure_capabilities

  subroutine rom_spatial_closure_capabilities(this, capabilities)
    class(rom_spatial_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%fits_reference_trajectory = .true.
    capabilities%frozen_between_candidates = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%overintegrated_quadrature = .true.
    capabilities%streamed_recovery = .true.
    capabilities%diagnostic_fit_only = .true.
  end subroutine rom_spatial_closure_capabilities

  !> Project the streamed closure using the active basis/lift representation.
  subroutine rom_urans_closure_project_basis(this, weights, basis, lift)
    class(rom_urans_closure_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    if (associated(basis%scalar_modes)) then
       call this%project(weights,basis%velocity_gradients,lift%gradient_vectors, &
            basis%scalar_gradients,lift%scalar_gradient_vectors, &
            basis%scalar_metric_weight)
    else
       call this%project(weights,basis%velocity_gradients,lift%gradient_vectors)
    end if
  end subroutine rom_urans_closure_project_basis

  !> Replace the streamed reference payload through the existing recovery API.
  !! The closure owner binds transport data to its metadata and lifecycle.
  subroutine rom_urans_closure_receive(this, recovery, expected_outer, has_scalar)
    class(rom_urans_closure_t), intent(inout) :: this
    class(state_recover_t), intent(inout) :: recovery
    integer, intent(in) :: expected_outer
    logical, intent(in) :: has_scalar
    call this%free()
    call recovery%receive_urans_rom_closure(expected_outer, has_scalar, &
         this%knot_times, this%reference_fields)
    call this%mark_received(1 + merge(1, 0, has_scalar), expected_outer)
  end subroutine rom_urans_closure_receive

  subroutine rom_memory_closure_configure(this, enabled, use_history, tau, relative_ridge)
    class(rom_memory_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled, use_history
    real(kind=rp), intent(in) :: tau, relative_ridge
    if (enabled .and. use_history) then
       if (.not. ieee_is_finite(tau) .or. tau <= 0.0_rp) &
            call neko_error('memory_closure history requires positive finite tau')
    end if
    if (enabled .and. (.not. ieee_is_finite(relative_ridge) .or. &
         relative_ridge < 0.0_rp)) &
         call neko_error('memory_closure requires nonnegative finite ridge')
    this%enabled = enabled
    this%use_history = use_history
    this%tau = tau
    this%relative_ridge = relative_ridge
  end subroutine rom_memory_closure_configure

  subroutine rom_memory_closure_configure_from_json(this, parameters)
    class(rom_memory_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    logical :: enabled, use_history
    real(kind=rp) :: tau, relative_ridge
    call json_get_or_default(parameters,'optimization.solver.rom.memory_closure.enabled', &
         enabled,.false.)
    call json_get_or_default(parameters, &
         'optimization.solver.rom.memory_closure.use_history',use_history,.true.)
    call json_get_or_default(parameters,'optimization.solver.rom.memory_closure.tau', &
         tau,0.1_rp)
    call json_get_or_default(parameters, &
         'optimization.solver.rom.memory_closure.relative_ridge',relative_ridge,0.01_rp)
    call this%configure(enabled,use_history,tau,relative_ridge)
  end subroutine rom_memory_closure_configure_from_json

  subroutine rom_spatial_closure_configure(this, enabled, fd_check, relative_cutoff)
    class(rom_spatial_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled, fd_check
    real(kind=rp), intent(in) :: relative_cutoff
    if (relative_cutoff < 0.0_rp) call neko_error( &
         'ROM spatial_closure.relative_cutoff must be nonnegative')
    if (fd_check .and. .not. enabled) call neko_error( &
         'spatial closure frozen directional FD check requires '// &
         'spatial_closure.enabled=true')
    this%enabled = enabled
    this%fd_check = fd_check
    this%relative_cutoff = relative_cutoff
  end subroutine rom_spatial_closure_configure

  subroutine rom_spatial_closure_configure_from_json(this, parameters)
    class(rom_spatial_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    logical :: enabled, fd_check
    real(kind=rp) :: relative_cutoff
    call json_get_or_default(parameters,'optimization.solver.rom.spatial_closure.enabled', &
         enabled,.false.)
    call json_get_or_default(parameters, &
         'optimization.solver.rom.spatial_closure.frozen_directional_fd_check', &
         fd_check,.false.)
    call json_get_or_default(parameters, &
         'optimization.solver.rom.spatial_closure.relative_cutoff', &
         relative_cutoff,0.0_rp)
    call this%configure(enabled,fd_check,relative_cutoff)
  end subroutine rom_spatial_closure_configure_from_json

  !> Store the runtime part of the frozen temporal memory closure.
  subroutine rom_memory_closure_set_runtime(this, indices, operator, tau)
    class(rom_memory_closure_t), intent(inout) :: this
    integer, intent(in) :: indices(:)
    real(kind=rp), intent(in) :: operator(:,:), tau
    integer :: i
    if (size(indices) < 1 .or. size(operator,1) < 1 .or. &
         size(operator,2) /= size(indices) .or. any(indices < 1) .or. &
         any(indices > size(operator,1)) .or. .not. ieee_is_finite(tau) .or. tau <= 0.0_rp .or. &
         any(.not. ieee_is_finite(operator))) &
         call neko_error('invalid ROM memory closure runtime data')
    do i = 1,size(indices)
       if (count(indices == indices(i)) /= 1) &
            call neko_error('duplicate ROM memory closure state index')
    end do
    this%runtime_indices = indices
    this%runtime_operator = operator
    this%runtime_tau = tau
    this%runtime_enabled = .true.
  end subroutine rom_memory_closure_set_runtime

  subroutine rom_memory_closure_clear_runtime(this)
    class(rom_memory_closure_t), intent(inout) :: this
    if (allocated(this%runtime_indices)) deallocate(this%runtime_indices)
    if (allocated(this%runtime_operator)) deallocate(this%runtime_operator)
    this%runtime_tau = 0.0_rp
    this%runtime_enabled = .false.
  end subroutine rom_memory_closure_clear_runtime

  logical function rom_memory_closure_has_runtime(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_has_runtime = this%runtime_enabled
  end function rom_memory_closure_has_runtime

  integer function rom_memory_closure_runtime_size(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_runtime_size = 0
    if (this%runtime_enabled) rom_memory_closure_runtime_size = size(this%runtime_indices)
  end function rom_memory_closure_runtime_size

  !> Report whether the online reduced closure operators are installed.
  logical function rom_memory_closure_is_fitted(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_is_fitted = allocated(this%explicit_operator) .and. &
         allocated(this%history_operator)
  end function rom_memory_closure_is_fitted

  !> Report whether the enabled closure still needs its one-time reference fit.
  logical function rom_memory_closure_needs_fit(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_needs_fit = this%enabled .and. .not. this%is_fitted()
  end function rom_memory_closure_needs_fit

  !> Add the fitted explicit-memory residual operator to a model linear block.
  subroutine rom_memory_closure_add_explicit_operator(this, linear)
    class(rom_memory_closure_t), intent(in) :: this
    type(matrix_t), intent(inout) :: linear
    if (.not. this%enabled) return
    if (.not. this%is_fitted()) call neko_error( &
         'memory closure explicit operator requested before fitting')
    if (linear%get_nrows() /= size(this%explicit_operator,1) .or. &
         linear%get_ncols() /= size(this%explicit_operator,2)) &
         call neko_error('memory closure explicit operator has incompatible shape')
    linear%x = linear%x + this%explicit_operator
  end subroutine rom_memory_closure_add_explicit_operator

  subroutine rom_memory_closure_copy_runtime(this, indices, operator, tau)
    class(rom_memory_closure_t), intent(in) :: this
    integer, allocatable, intent(out) :: indices(:)
    real(kind=rp), allocatable, intent(out) :: operator(:,:)
    real(kind=rp), intent(out) :: tau
    if (.not. this%runtime_enabled) then
       tau = 0.0_rp
       return
    end if
    indices = this%runtime_indices
    operator = this%runtime_operator
    tau = this%runtime_tau
  end subroutine rom_memory_closure_copy_runtime

  real(kind=rp) function rom_memory_closure_alpha(this, dt) result(alpha)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: dt
    if (.not. this%runtime_enabled .or. .not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         call neko_error('invalid ROM memory closure time integration')
    alpha = this%runtime_tau/(this%runtime_tau+dt)
  end function rom_memory_closure_alpha

  real(kind=rp) function rom_memory_closure_beta(this, dt) result(beta)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: dt
    if (.not. this%runtime_enabled .or. .not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         call neko_error('invalid ROM memory closure time integration')
    beta = dt/(this%runtime_tau+dt)
  end function rom_memory_closure_beta

  subroutine rom_memory_closure_init_state(this, initial, memory_state)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: initial(:)
    real(kind=rp), intent(out) :: memory_state(:)
    if (.not. this%runtime_enabled .or. size(initial) /= size(this%runtime_operator,1) .or. &
         size(memory_state) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure initial state shape mismatch')
    memory_state = initial(this%runtime_indices)
  end subroutine rom_memory_closure_init_state

  subroutine rom_memory_closure_add_residual(this, state, memory_state, residual)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), memory_state(:)
    real(kind=rp), intent(inout) :: residual(:)
    if (.not. this%runtime_enabled .or. size(state) /= size(this%runtime_operator,1) .or. &
         size(memory_state) /= size(this%runtime_indices) .or. size(residual) /= size(state)) &
         call neko_error('ROM memory closure residual shape mismatch')
    residual = residual+matmul(this%runtime_operator, &
         memory_state-state(this%runtime_indices))
  end subroutine rom_memory_closure_add_residual

  subroutine rom_memory_closure_advance_state(this, state, memory_state, dt)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), dt
    real(kind=rp), intent(inout) :: memory_state(:)
    if (.not. this%runtime_enabled .or. size(state) /= size(this%runtime_operator,1) .or. &
         size(memory_state) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure update shape mismatch')
    memory_state = this%memory_alpha(dt)*memory_state+ &
         this%memory_beta(dt)*state(this%runtime_indices)
  end subroutine rom_memory_closure_advance_state

  subroutine rom_memory_closure_add_future_adjoint(this, next_adjoint, pz, dt)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(inout) :: next_adjoint(:)
    real(kind=rp), intent(in) :: pz(:), dt
    if (.not. this%runtime_enabled .or. size(next_adjoint) /= size(this%runtime_operator,1) .or. &
         size(pz) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure future adjoint shape mismatch')
    next_adjoint(this%runtime_indices) = next_adjoint(this%runtime_indices)+ &
         this%memory_beta(dt)*pz
  end subroutine rom_memory_closure_add_future_adjoint

  subroutine rom_memory_closure_add_current_adjoint(this, current_adjoint, lambda, &
       pz, memory_pullback, dt, step)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(inout) :: current_adjoint(:), pz(:)
    real(kind=rp), intent(in) :: lambda(:), dt
    real(kind=rp), intent(out) :: memory_pullback(:)
    integer, intent(in) :: step
    if (.not. this%runtime_enabled .or. size(current_adjoint) /= size(this%runtime_operator,1) .or. &
         size(lambda) /= size(current_adjoint) .or. size(pz) /= size(this%runtime_indices) .or. &
         size(memory_pullback) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure adjoint shape mismatch')
    memory_pullback = dt*matmul(transpose(this%runtime_operator),lambda)
    current_adjoint(this%runtime_indices) = &
         current_adjoint(this%runtime_indices)-memory_pullback
    pz = this%memory_alpha(dt)*pz+memory_pullback
    if (step == 1) current_adjoint(this%runtime_indices) = &
         current_adjoint(this%runtime_indices)+pz
  end subroutine rom_memory_closure_add_current_adjoint

  !> Project streamed high-order memory-closure states into retained ROM
  !! coordinates using the trial state metric.
  subroutine rom_memory_closure_project_reference(this, trial_mass, reference)
    class(rom_memory_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: trial_mass
    real(kind=rp), intent(inout) :: reference(:,:)
    real(kind=rp), allocatable :: system(:,:)
    integer, allocatable :: pivots(:)
    integer :: r, nt, info

    r = size(reference,1); nt = size(reference,2)
    if (r < 1 .or. nt < 1 .or. trial_mass%get_nrows() /= r .or. &
         trial_mass%get_ncols() /= r) &
         call neko_error('memory closure reference projection dimensions are inconsistent')
    allocate(system(r,r),pivots(r)); system = trial_mass%x
    call dgesv(r,nt,system,r,pivots,reference,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reference))) &
         call neko_error('invalid memory closure reference projection')
  end subroutine rom_memory_closure_project_reference

  !> Project streamed high-order states into retained coordinates and form
  !! the closure-owned high-minus-low diffusion residual diagnostics.
  subroutine rom_spatial_closure_project_reference(this, overlap, coefficients, &
       trial_mass, high_diffusion, low_diffusion, reduced_coefficients, &
       other_diffusion, high_scalar_diffusion, low_scalar_diffusion, &
       other_scalar_diffusion)
    class(rom_spatial_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: overlap(:,:), coefficients(:,:), high_diffusion(:,:)
    type(matrix_t), intent(in) :: trial_mass, low_diffusion
    real(kind=rp), intent(inout) :: reduced_coefficients(:,:), other_diffusion(:,:)
    real(kind=rp), intent(in), optional :: high_scalar_diffusion(:,:)
    type(matrix_t), intent(in), optional :: low_scalar_diffusion
    real(kind=rp), intent(inout), optional :: other_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: system(:,:)
    integer, allocatable :: pivots(:)
    integer :: r, m, nt, info

    r = size(overlap,1); m = size(overlap,2); nt = size(coefficients,1)
    if (r < 1 .or. m < 1 .or. nt < r .or. &
         size(coefficients,2) /= m .or. size(high_diffusion,1) /= r .or. &
         size(high_diffusion,2) /= m .or. trial_mass%get_nrows() /= r .or. &
         trial_mass%get_ncols() /= r .or. low_diffusion%get_nrows() /= r .or. &
         low_diffusion%get_ncols() /= r .or. &
         any(shape(reduced_coefficients) /= [r,nt]) .or. &
         any(shape(other_diffusion) /= [r,nt])) &
         call neko_error('spatial closure projection dimensions are inconsistent')
    if ((present(high_scalar_diffusion) .neqv. present(low_scalar_diffusion)) .or. &
         (present(high_scalar_diffusion) .neqv. present(other_scalar_diffusion))) &
         call neko_error('spatial closure scalar diffusion inputs are incomplete')
    reduced_coefficients = matmul(overlap,transpose(coefficients))
    allocate(system(r,r),pivots(r)); system = trial_mass%x
    call dgesv(r,nt,system,r,pivots,reduced_coefficients,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reduced_coefficients))) &
         call neko_error('spatial closure retained-coordinate mass projection failed')
    other_diffusion = matmul(high_diffusion,transpose(coefficients))- &
         matmul(low_diffusion%x,reduced_coefficients)
    if (present(high_scalar_diffusion)) then
       if (any(shape(high_scalar_diffusion) /= [r,m]) .or. &
            low_scalar_diffusion%get_nrows() /= r .or. &
            low_scalar_diffusion%get_ncols() /= r .or. &
            any(shape(other_scalar_diffusion) /= [r,nt])) &
            call neko_error('spatial closure scalar diffusion dimensions are inconsistent')
       other_scalar_diffusion = matmul(high_scalar_diffusion,transpose(coefficients))- &
            matmul(low_scalar_diffusion%x,reduced_coefficients)
       ! The supplied implicit diffusion includes the scalar block. Remove
       ! that block from the velocity-only diagnostic (neither enters the fit).
       other_diffusion = other_diffusion+matmul(low_scalar_diffusion%x,reduced_coefficients)
    end if
  end subroutine rom_spatial_closure_project_reference

  !> Fit the existing IMEX-BDF1 temporal defect on the projected reference.
  !! This is the same truncated-SVD/Tikhonov calculation previously held in
  !! rom_problem; the owner now retains both runtime operators and diagnostics.
  subroutine rom_memory_closure_fit(this, mass, constant, linear, implicit_linear, &
       quadratic, initial, dt, n_steps, times, reference, indices)
    class(rom_memory_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: mass(:,:), constant(:), linear(:,:), implicit_linear(:,:)
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: initial(:), dt, times(:), reference(:,:)
    integer, intent(in) :: n_steps, indices(:)
    real(kind=rp), allocatable :: x(:,:), x_svd(:,:), u(:,:), vt(:,:), work(:)
    real(kind=rp), allocatable :: z(:), residual(:), defect(:), step_matrix(:,:), fitted(:,:), coeff(:)
    real(kind=rp) :: alpha, beta, t, frac, tol, sigma, factor, denominator
    integer :: r, rf, nf, nt, ns, k, i, j, q, info, lwork

    call this%free()
    r=size(constant); rf=size(indices); nf=merge(2*rf,rf,this%use_history); nt=size(times)
    if (r<1 .or. size(mass,1)/=r .or. size(mass,2)/=r .or. &
         size(linear,1)/=r .or. size(linear,2)/=r .or. &
         size(implicit_linear,1)/=r .or. size(implicit_linear,2)/=r .or. &
         size(initial)/=r .or. size(quadratic)/=r .or. rf<1 .or. nt<2 .or. &
         n_steps<1 .or. dt<=0.0_rp .or. .not. ieee_is_finite(this%relative_ridge) .or. &
         this%relative_ridge<0.0_rp .or. any(indices<1) .or. any(indices>r) .or. &
         any(shape(reference)/=[r,nt])) call neko_error('invalid memory regression dimensions')
    if (this%use_history) then
       if (.not. ieee_is_finite(this%tau) .or. this%tau<=0.0_rp) &
            call neko_error('invalid memory regression timescale')
    end if
    do i=1,rf
       if (count(indices==indices(i))/=1) call neko_error('duplicate memory regression index')
    end do
    if (any(times(2:nt)<=times(1:nt-1))) call neko_error('memory reference times must increase')
    tol=max(100.0_rp*epsilon(1.0_rp)*max(1.0_rp,abs(times(nt))),1.0e-6_rp*dt)
    if (abs(times(1))>tol) call neko_error('memory fit requires an initial POD snapshot at t=0')
    ns=min(n_steps,int((times(nt)+tol)/dt))
    if (ns<nf .or. nt<nf+1) call neko_error('insufficient POD samples for memory regression')
    allocate(this%fit_times(ns+1),this%fit_reference(r,ns+1), &
         this%target(rf,ns),this%predicted(rf,ns))
    this%fit_indices = indices
    allocate(x(nf,ns),x_svd(nf,ns),u(nf,nf),vt(nf,ns), &
         this%singular_values(nf),work(1))
    allocate(residual(r),defect(r),step_matrix(r,r),fitted(rf,nf),coeff(rf))
    if (this%use_history) then
       allocate(z(rf))
       alpha=this%tau/(this%tau+dt); beta=dt/(this%tau+dt)
       z=initial(indices)
    end if
    this%fit_times(1)=0.0_rp; this%fit_reference(:,1)=initial
    j=1
    do k=2,ns+1
       t=real(k-1,rp)*dt
       do while (j<nt-1)
          if (times(j+1)>=t) exit
          j=j+1
       end do
       frac=max(0.0_rp,min(1.0_rp,(t-times(j))/(times(j+1)-times(j))))
       this%fit_times(k)=t
       this%fit_reference(:,k)=(1.0_rp-frac)*reference(:,j)+frac*reference(:,j+1)
    end do
    step_matrix=mass-dt*implicit_linear
    do k=1,ns
       x(1:rf,k)=this%fit_reference(indices,k)
       if (this%use_history) x(rf+1:nf,k)=z-this%fit_reference(indices,k)
       residual=constant+matmul(linear,this%fit_reference(:,k))
       do i=1,r
          residual(i)=residual(i)+dot_product(this%fit_reference(:,k), &
               matmul(quadratic(i)%x,this%fit_reference(:,k)))
       end do
       defect=(matmul(step_matrix,this%fit_reference(:,k+1))- &
            matmul(mass,this%fit_reference(:,k)))/dt-residual
       this%target(:,k)=defect(indices)
       if (this%use_history) z=alpha*z+beta*this%fit_reference(indices,k+1)
    end do
    if (any(.not. ieee_is_finite(x)) .or. any(.not. ieee_is_finite(this%target))) &
         call neko_error('non-finite memory training data')
    x_svd=x; lwork=-1
    call dgesvd('A','S',nf,ns,x_svd,nf,this%singular_values,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. .not. ieee_is_finite(work(1))) call neko_error('memory SVD query failed')
    lwork=max(1,ceiling(work(1))); deallocate(work); allocate(work(lwork))
    x_svd=x
    call dgesvd('A','S',nf,ns,x_svd,nf,this%singular_values,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. any(.not. ieee_is_finite(this%singular_values))) &
         call neko_error('memory SVD failed')
    sigma=this%singular_values(1)
    if (sigma<=tiny(1.0_rp)) call neko_error('zero memory feature rank')
    tol=epsilon(1.0_rp)*real(max(nf,ns),rp)*sigma
    this%retained_rank=count(this%singular_values>tol)
    fitted=0.0_rp
    do q=1,this%retained_rank
       factor=(this%singular_values(q)/sigma)/ &
            ((this%singular_values(q)/sigma)**2+this%relative_ridge**2)/sigma
       coeff=factor*matmul(this%target,vt(q,:))
       do j=1,nf
          fitted(:,j)=fitted(:,j)+coeff*u(j,q)
       end do
    end do
    allocate(this%explicit_operator(r,r),this%history_operator(r,rf))
    this%explicit_operator=0.0_rp; this%history_operator=0.0_rp
    do j=1,rf
       this%explicit_operator(indices,indices(j))=fitted(:,j)
       if (this%use_history) this%history_operator(indices,j)=fitted(:,rf+j)
    end do
    this%predicted=matmul(fitted,x)
    denominator=sqrt(sum(this%target**2))
    this%relative_error=sqrt(sum((this%target-this%predicted)**2))
    if (denominator>0.0_rp) this%relative_error=this%relative_error/denominator
    if (any(.not. ieee_is_finite(this%explicit_operator)) .or. &
         any(.not. ieee_is_finite(this%history_operator))) &
         call neko_error('non-finite fitted memory closure')
  end subroutine rom_memory_closure_fit

  !> Report and export the fitting evidence owned by this closure.
  !! The problem driver supplies only run identity and output policy; streamed
  !! state recovery and retained-coordinate projection remain outside here.
  subroutine rom_memory_closure_write_fit_diagnostics(this, reference_count, &
       time_offset, outer_id, export_reference, is_root, setup_seconds)
    class(rom_memory_closure_t), intent(inout) :: this
    integer, intent(in) :: reference_count, outer_id
    real(kind=rp), intent(in) :: time_offset, setup_seconds
    logical, intent(in) :: export_reference, is_root
    integer :: i, j, unit, ios, r, rf
    character(len=256) :: message, filename

    if (.not. allocated(this%fit_times) .or. &
         .not. allocated(this%fit_reference) .or. &
         .not. allocated(this%target) .or. &
         .not. allocated(this%predicted) .or. &
         .not. allocated(this%fit_indices) .or. &
         .not. allocated(this%singular_values) .or. &
         .not. allocated(this%explicit_operator) .or. &
         .not. allocated(this%history_operator)) &
         call neko_error('memory closure diagnostics requested before fit')
    r = size(this%explicit_operator,1)
    rf = size(this%target,1)
    if (this%use_history) then
       call neko_log%section('Memory closure')
    else
       call neko_log%section('Temporal linear closure')
    end if
    write(message,'(A,I0)') 'Reference samples : ',reference_count
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Fit samples       : ',size(this%fit_times)-1
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Memory variables  : ',merge(rf,0,this%use_history)
    call neko_log%message(trim(message))
    write(message,'(A,I0,A,I0)') 'Feature rank      : ', &
         this%retained_rank,' / ',size(this%singular_values)
    call neko_log%message(trim(message))
    if (this%use_history) then
       write(message,'(A,ES13.5)') 'Memory timescale  : ',this%tau
       call neko_log%message(trim(message))
    end if
    write(message,'(A,ES13.5)') 'Relative ridge    : ',this%relative_ridge
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Relative residual : ',this%relative_error
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Fit setup (s)     : ',setup_seconds
    call neko_log%message(trim(message))
    call neko_log%end_section()

    if (is_root) then
       write(filename,'("rom_memory_fit_outer_",I4.4,".csv")') outer_id
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not write memory fit diagnostics')
       write(unit,'(A)') 'record,index,value'
       write(unit,'(A,I0)') 'sample_count,0,',size(this%fit_times)-1
       write(unit,'(A,I0)') 'feature_rank,0,',this%retained_rank
       write(unit,'(A,I0)') 'use_history,0,',merge(1,0,this%use_history)
       if (this%use_history) write(unit,'(A,ES27.16E3)') 'tau,0,',this%tau
       write(unit,'(A,ES27.16E3)') 'relative_ridge,0,',this%relative_ridge
       write(unit,'(A,ES27.16E3)') 'relative_residual,0,',this%relative_error
       do i=1,size(this%singular_values)
          write(unit,'(A,I0,A,ES27.16E3)') 'singular,',i,',',this%singular_values(i)
       end do
       close(unit)
       write(filename,'("rom_memory_A_outer_",I4.4,".csv")') outer_id
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not write memory A')
       do i=1,r
          write(unit,'(*(ES27.16E3,:,","))') this%explicit_operator(i,:)
       end do
       close(unit)
       write(filename,'("rom_memory_D_outer_",I4.4,".csv")') outer_id
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('could not write memory D')
       do i=1,r
          write(unit,'(*(ES27.16E3,:,","))') this%history_operator(i,:)
       end do
       close(unit)
       if (export_reference) then
          write(filename,'("rom_memory_reference_outer_",I4.4,".csv")') outer_id
          open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
          if (ios /= 0) call neko_error('could not write memory reference')
          write(unit,'(A)',advance='no') 't'
          do i=1,r
             write(unit,'(A,I0)',advance='no') ',a',i
          end do
          write(unit,'(A)') ''
          do j=1,size(this%fit_times)
             write(unit,'(*(ES27.16E3,:,","))') &
                  this%fit_times(j)+time_offset,this%fit_reference(:,j)
          end do
          close(unit)
          write(filename,'("rom_memory_samples_outer_",I4.4,".csv")') outer_id
          open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
          if (ios /= 0) call neko_error('could not write memory residual samples')
          write(unit,'(A)',advance='no') 't'
          do i=1,rf
             write(unit,'(A,I0)',advance='no') ',target_',this%fit_indices(i)
          end do
          do i=1,rf
             write(unit,'(A,I0)',advance='no') ',fit_',i
          end do
          write(unit,'(A)') ''
          do j=1,size(this%target,2)
             write(unit,'(*(ES27.16E3,:,","))') &
                  this%fit_times(j)+time_offset,this%target(:,j),this%predicted(:,j)
          end do
          close(unit)
       end if
    end if
    call this%clear_fit_data()
  end subroutine rom_memory_closure_write_fit_diagnostics

  subroutine rom_memory_closure_clear_fit_data(this)
    class(rom_memory_closure_t), intent(inout) :: this
    if (allocated(this%singular_values)) deallocate(this%singular_values)
    if (allocated(this%fit_times)) deallocate(this%fit_times)
    if (allocated(this%fit_reference)) deallocate(this%fit_reference)
    if (allocated(this%target)) deallocate(this%target)
    if (allocated(this%predicted)) deallocate(this%predicted)
    if (allocated(this%fit_indices)) deallocate(this%fit_indices)
  end subroutine rom_memory_closure_clear_fit_data

  subroutine rom_memory_closure_free(this)
    class(rom_memory_closure_t), intent(inout) :: this
    call this%clear_fit_data()
    call this%clear_runtime()
    if (allocated(this%explicit_operator)) deallocate(this%explicit_operator)
    if (allocated(this%history_operator)) deallocate(this%history_operator)
    this%relative_error=0.0_rp
    this%retained_rank=0
  end subroutine rom_memory_closure_free

  !> Fit the spatial transport residual on the observed forward-family block.
  !! The fitted operator and its sample-space evidence remain closure-owned.
  subroutine rom_spatial_closure_fit(this, times, coefficients, targets, &
       diffusion, linear, other_diffusion, other_scalar_diffusion, &
       forward_indices, is_root, outer_id)
    class(rom_spatial_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: times(:), coefficients(:,:), targets(:,:)
    type(matrix_t), intent(in) :: diffusion
    type(matrix_t), intent(inout) :: linear
    real(kind=rp), intent(in) :: other_diffusion(:,:)
    real(kind=rp), intent(in), optional :: other_scalar_diffusion(:,:)
    integer, intent(in) :: forward_indices(:), outer_id
    logical, intent(in) :: is_root
    real(kind=rp), allocatable :: xw(:,:), cw(:,:), u(:,:), vt(:,:), work(:), eigen_work(:)
    real(kind=rp), allocatable :: symmetric(:,:), antisymmetric(:,:), temp(:)
    real(kind=rp) :: sigma_max, norm_target, norm_a, norm_d, dot_ad
    real(kind=rp) :: relative_cutoff, cutoff
    real(kind=rp) :: cosine, scale, query
    integer :: r, rf, nt, i, j, k, info, lwork, unit, a_unit, ierr
    character(len=256) :: filename, a_filename, message

    call this%free()
    r=size(coefficients,1); nt=size(times); rf=size(forward_indices)
    if (r<1 .or. nt<r .or. size(coefficients,2)/=nt .or. &
         any(shape(targets)/=shape(coefficients)) .or. &
         any(shape(other_diffusion)/=shape(coefficients)) .or. &
         linear%get_nrows()/=r .or. linear%get_ncols()/=r .or. &
         diffusion%get_nrows()/=r .or. diffusion%get_ncols()/=r) &
         call neko_error('spatial POD closure fit received inconsistent dimensions')
    if (present(other_scalar_diffusion)) then
       if (any(shape(other_scalar_diffusion)/=shape(coefficients))) &
            call neko_error('spatial POD closure scalar diffusion dimensions are inconsistent')
    end if
    if (any(.not.ieee_is_finite(times)) .or. any(times(2:nt)<=times(1:nt-1))) &
         call neko_error('spatial POD closure fit times must be finite and increasing')
    if (rf<1 .or. rf>r .or. any(forward_indices<1) .or. any(forward_indices>r)) &
         call neko_error('spatial POD closure has invalid forward-family indices')
    do i=1,rf
       if (count(forward_indices==forward_indices(i))/=1) &
            call neko_error('spatial POD closure has duplicate forward-family indices')
    end do

    allocate(this%quadrature(nt),xw(rf,nt),cw(rf,nt),this%singular_values(rf), &
         u(rf,rf),vt(rf,nt))
    this%quadrature(1)=0.5_rp*(times(2)-times(1))
    this%quadrature(nt)=0.5_rp*(times(nt)-times(nt-1))
    do i=2,nt-1
       this%quadrature(i)=0.5_rp*(times(i+1)-times(i-1))
    end do
    this%quadrature=this%quadrature/sum(this%quadrature)
    this%other_velocity_diffusion_norm=sqrt(sum(other_diffusion**2* &
         spread(this%quadrature,1,r)))
    this%other_scalar_diffusion_norm=0.0_rp
    if (present(other_scalar_diffusion)) this%other_scalar_diffusion_norm= &
         sqrt(sum(other_scalar_diffusion**2*spread(this%quadrature,1,r)))
    do i=1,nt
       xw(:,i)=sqrt(this%quadrature(i))*coefficients(forward_indices,i)
       cw(:,i)=sqrt(this%quadrature(i))*targets(forward_indices,i)
    end do
    lwork=-1; allocate(work(1))
    call dgesvd('A','S',rf,nt,xw,rf,this%singular_values,u,rf,vt,rf,work,lwork,info)
    if (info/=0 .or. .not.ieee_is_finite(work(1))) &
         call neko_error('spatial POD closure SVD workspace query failed')
    lwork=max(1,ceiling(work(1))); deallocate(work); allocate(work(lwork))
    call dgesvd('A','S',rf,nt,xw,rf,this%singular_values,u,rf,vt,rf,work,lwork,info)
    if (info/=0) call neko_error('spatial POD closure weighted SVD failed')
    relative_cutoff=this%relative_cutoff
    if (relative_cutoff==0.0_rp) &
         relative_cutoff=epsilon(1.0_rp)*real(max(rf,nt),rp)
    sigma_max=this%singular_values(1)
    cutoff=relative_cutoff*sigma_max
    this%absolute_cutoff=cutoff
    this%retained_rank=count(this%singular_values>cutoff)
    if (this%retained_rank<1) &
         call neko_error('spatial POD closure coefficient matrix has zero rank')
    this%condition=this%singular_values(1)/this%singular_values(this%retained_rank)
    allocate(this%operator(r,r),temp(rf)); this%operator=0.0_rp
    do k=1,this%retained_rank
       temp=matmul(cw,vt(k,:))/this%singular_values(k)
       do j=1,rf
          this%operator(forward_indices,forward_indices(j))= &
               this%operator(forward_indices,forward_indices(j))+temp*u(j,k)
       end do
    end do
    allocate(this%predicted(r,nt),this%residual(r,nt))
    this%predicted=matmul(this%operator,coefficients)
    this%residual=targets-this%predicted
    this%residual_norm=sqrt(sum(this%residual**2*spread(this%quadrature,1,r)))
    norm_target=sqrt(sum(targets**2*spread(this%quadrature,1,r)))
    this%relative_residual=this%residual_norm
    if (norm_target>0.0_rp) this%relative_residual=this%residual_norm/norm_target
    allocate(symmetric(r,r),antisymmetric(r,r),this%eigenvalues(r))
    symmetric=0.5_rp*(this%operator+transpose(this%operator))
    antisymmetric=0.5_rp*(this%operator-transpose(this%operator))
    this%antisymmetric_norm=sqrt(sum(antisymmetric**2))
    norm_a=sqrt(sum(symmetric**2))
    norm_d=sqrt(sum((0.5_rp*(diffusion%x+transpose(diffusion%x)))**2))
    dot_ad=sum(symmetric*0.5_rp*(diffusion%x+transpose(diffusion%x)))
    cosine=0.0_rp; scale=0.0_rp
    if (norm_a*norm_d>0.0_rp) cosine=dot_ad/(norm_a*norm_d)
    if (norm_d>0.0_rp) scale=dot_ad/(norm_d*norm_d)
    this%diffusion_cosine=cosine; this%diffusion_scale=scale
    allocate(eigen_work(max(1,3*r-1)))
    call dsyev('N','U',r,symmetric,r,this%eigenvalues,eigen_work,size(eigen_work),info)
    if (info/=0) call neko_error('spatial POD closure symmetric eigensolve failed')
    this%actual_energy=0.0_rp; this%predicted_energy=0.0_rp
    do i=1,nt
       this%actual_energy=this%actual_energy+this%quadrature(i)* &
            dot_product(coefficients(:,i),targets(:,i))
       this%predicted_energy=this%predicted_energy+this%quadrature(i)* &
            dot_product(coefficients(:,i),this%predicted(:,i))
    end do
    linear%x=linear%x+this%operator
    write(message,'(A,I0,A,I0)') 'Retained SVD rank : ',this%retained_rank,' / ',rf
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Fit condition     : ',this%condition
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Relative residual : ',this%relative_residual
    call neko_log%message(trim(message))
    write(filename,'("rom_spatial_closure_outer_",I4.4,".csv")') outer_id
    if (is_root) then
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure diagnostics')
       write(unit,'(A)') 'record,index,value'
       write(unit,'(A,I0)') 'sample_count,0,',nt
       write(unit,'(A,I0)') 'coefficient_rank,0,',rf
       write(unit,'(A,I0)') 'rom_rank,0,',r
       write(unit,'(A,I0)') 'retained_svd_rank,0,',this%retained_rank
       write(unit,'(A,ES24.16)') 'relative_cutoff,0,',relative_cutoff
       write(unit,'(A,ES24.16)') 'absolute_cutoff,0,',this%absolute_cutoff
       write(unit,'(A,ES24.16)') 'retained_condition_number,0,',this%condition
       write(unit,'(A,ES24.16)') 'weighted_residual_norm,0,',this%residual_norm
       write(unit,'(A,ES24.16)') 'relative_residual,0,',this%relative_residual
       write(unit,'(A,ES24.16)') 'omitted_molecular_velocity_diffusion_residual_norm,0,', &
            this%other_velocity_diffusion_norm
       write(unit,'(A,ES24.16)') 'omitted_molecular_scalar_diffusion_residual_norm,0,', &
            this%other_scalar_diffusion_norm
       write(unit,'(A,ES24.16)') 'antisymmetric_frobenius_norm,0,',this%antisymmetric_norm
       write(unit,'(A,ES24.16)') 'energy_transfer_actual,0,',this%actual_energy
       write(unit,'(A,ES24.16)') 'energy_transfer_predicted,0,',this%predicted_energy
       write(unit,'(A,ES24.16)') 'diffusion_similarity_cosine,0,',cosine
       write(unit,'(A,ES24.16)') 'diffusion_similarity_scale,0,',scale
       do i=1,rf
          write(unit,'(A,I0,A,ES24.16)') 'singular_value,',i,',',this%singular_values(i)
       end do
       do i=1,r
          write(unit,'(A,I0,A,ES24.16)') 'symmetric_eigenvalue,',i,',',this%eigenvalues(i)
       end do
       close(unit)
       write(a_filename,'("rom_spatial_closure_A_outer_",I4.4,".csv")') outer_id
       open(newunit=a_unit,file=trim(a_filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure matrix')
       write(a_unit,'(A)') 'row,column,value'
       do i=1,r
          do j=1,r
             write(a_unit,'(I0,A,I0,A,ES24.16)') i,',',j,',',this%operator(i,j)
          end do
       end do
       close(a_unit)
       write(filename,'("rom_spatial_closure_samples_outer_",I4.4,".csv")') outer_id
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure samples')
       write(unit,'(A)',advance='no') 'time,weight'
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',a_',j
       end do
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',C_',j
       end do
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',R_',j
       end do
       write(unit,'(A)') ''
       do i=1,nt
          write(unit,'(ES24.16,A,ES24.16)',advance='no') times(i),',',this%quadrature(i)
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',coefficients(j,i)
          end do
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',targets(j,i)
          end do
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',this%residual(j,i)
          end do
          write(unit,'(A)') ''
       end do
       close(unit)
    end if
    deallocate(xw,cw,u,vt,work,eigen_work,symmetric,antisymmetric,temp)
  end subroutine rom_spatial_closure_fit

  !> Form the closure defect after subtracting the low-order ROM terms.
  !! The snapshot assembler supplies sampled high-order convection, the lift
  !! convection and existing reduced operators; this owner applies the
  !! spatial closure's residual definition consistently for velocity/scalar
  !! blocks and each time sample.
  subroutine rom_spatial_closure_form_residual_targets(this, coefficients, &
       high_convection, lift_convection, linear, quadratic, targets)
    class(rom_spatial_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:,:), high_convection(:,:), lift_convection(:)
    type(matrix_t), intent(in) :: linear, quadratic(:)
    real(kind=rp), intent(out) :: targets(:,:)
    integer :: r, nt, i, k

    r = size(coefficients,1); nt = size(coefficients,2)
    if (r < 1 .or. nt < 1 .or. size(high_convection,1) /= r .or. &
         size(high_convection,2) /= nt .or. size(lift_convection) /= r .or. &
         size(targets,1) /= r .or. size(targets,2) /= nt .or. &
         size(quadratic) /= r .or. linear%get_nrows() /= r .or. &
         linear%get_ncols() /= r) &
         call neko_error('spatial closure residual dimensions are inconsistent')
    do i = 1, r
       if (quadratic(i)%get_nrows() /= r .or. quadratic(i)%get_ncols() /= r) &
            call neko_error('spatial closure quadratic block dimensions are inconsistent')
    end do
    do k = 1, nt
       targets(:,k) = high_convection(:,k)-lift_convection- &
            matmul(linear%x,coefficients(:,k))
       do i = 1, r
          targets(i,k) = targets(i,k)-dot_product(coefficients(:,k), &
               matmul(quadratic(i)%x,coefficients(:,k)))
       end do
    end do
  end subroutine rom_spatial_closure_form_residual_targets

  subroutine rom_spatial_closure_free(this)
    class(rom_spatial_closure_t), intent(inout) :: this
    if (allocated(this%operator)) deallocate(this%operator)
    if (allocated(this%singular_values)) deallocate(this%singular_values)
    if (allocated(this%eigenvalues)) deallocate(this%eigenvalues)
    if (allocated(this%quadrature)) deallocate(this%quadrature)
    if (allocated(this%predicted)) deallocate(this%predicted)
    if (allocated(this%residual)) deallocate(this%residual)
    this%retained_rank=0
    this%absolute_cutoff=0.0_rp
    this%condition=0.0_rp
    this%residual_norm=0.0_rp
    this%relative_residual=0.0_rp
    this%antisymmetric_norm=0.0_rp
    this%other_velocity_diffusion_norm=0.0_rp
    this%other_scalar_diffusion_norm=0.0_rp
    this%actual_energy=0.0_rp
    this%predicted_energy=0.0_rp
    this%diffusion_cosine=0.0_rp
    this%diffusion_scale=0.0_rp
  end subroutine rom_spatial_closure_free

  !> Copy reduced operators and lifts into closure-owned host containers.
  subroutine rom_urans_closure_init_reduced(this, integration_start_rel, knot_times, &
       reduced_operator, lift)
    class(rom_urans_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: integration_start_rel, knot_times(:)
    real(kind=rp), intent(in) :: reduced_operator(:,:,:), lift(:,:)
    integer :: n, n_knots, knot

    n = size(reduced_operator, 1)
    n_knots = size(knot_times)
    if (n < 1 .or. size(reduced_operator, 2) /= n .or. n_knots < 1 .or. &
         size(reduced_operator, 3) /= n_knots .or. &
         size(lift, 1) /= n .or. size(lift, 2) /= n_knots) &
         error stop 'ROM URANS closure data has inconsistent dimensions'
    if (allocated(this%reduced_operator)) then
       do knot = 1, size(this%reduced_operator)
          call this%reduced_operator(knot)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do knot = 1, size(this%lift)
          call this%lift(knot)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = integration_start_rel
    this%knot_times = knot_times
    allocate(this%reduced_operator(n_knots), this%lift(n_knots))
    do knot = 1, n_knots
       call this%reduced_operator(knot)%init(n, n)
       call this%lift(knot)%init(n)
       this%reduced_operator(knot)%x = reduced_operator(:,:,knot)
       this%lift(knot)%x = lift(:,knot)
    end do
    call this%validate_shape(n)
    this%ready = .true.
  end subroutine rom_urans_closure_init_reduced

  !> Release both pending full-space data and reduced closure contributions.
  subroutine rom_urans_closure_free(this)
    class(rom_urans_closure_t), intent(inout) :: this
    integer :: i
    if (allocated(this%reduced_operator)) then
       do i = 1, size(this%reduced_operator)
          call this%reduced_operator(i)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do i = 1, size(this%lift)
          call this%lift(i)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%reference_fields)) then
       do i = 1, size(this%reference_fields)
          call this%reference_fields(i)%free()
       end do
       deallocate(this%reference_fields)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = 0.0_rp
    this%fields_per_knot = 0
    this%outer_id = -1
    this%ready = .false.
  end subroutine rom_urans_closure_free

  !> Validate frozen reduced knot dimensions, ordering and finite values.
  subroutine rom_urans_closure_validate_shape(this, n_state)
    class(rom_urans_closure_t), intent(in) :: this
    integer, intent(in) :: n_state
    integer :: n_knots, knot

    if (.not. ieee_is_finite(this%integration_start_rel)) &
         error stop 'non-finite ROM BDF1 closure integration start'
    if (.not. allocated(this%knot_times) .or. &
         .not. allocated(this%reduced_operator) .or. .not. allocated(this%lift)) &
         error stop 'ROM BDF1 closure is not initialized'
    n_knots = size(this%knot_times)
    if (n_knots < 1 .or. size(this%reduced_operator) /= n_knots .or. &
         size(this%lift) /= n_knots) error stop 'ROM BDF1 closure knot count mismatch'
    if (any(.not. ieee_is_finite(this%knot_times))) &
         error stop 'non-finite ROM BDF1 closure knot time'
    do knot = 1, n_knots
       if (knot > 1) then
          if (this%knot_times(knot) <= this%knot_times(knot-1)) &
               error stop 'ROM BDF1 closure knot times must be strictly increasing'
       end if
       if (this%reduced_operator(knot)%get_nrows() /= n_state .or. &
            this%reduced_operator(knot)%get_ncols() /= n_state .or. &
            this%lift(knot)%size() /= n_state) &
            error stop 'ROM BDF1 closure operator dimensions mismatch'
       if (any(.not. ieee_is_finite(this%reduced_operator(knot)%x)) .or. &
            any(.not. ieee_is_finite(this%lift(knot)%x))) &
            error stop 'non-finite ROM BDF1 closure operator or lift'
    end do
  end subroutine rom_urans_closure_validate_shape

  !> Interpolate with endpoint holds at physical time relative to integration start.
  subroutine rom_urans_closure_interpolate(this, time_rel, reduced_operator, lift)
    class(rom_urans_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_rel
    real(kind=rp), intent(out) :: reduced_operator(:,:), lift(:)
    integer :: n_knots, lower, upper, middle
    real(kind=rp) :: fraction

    if (.not. ieee_is_finite(time_rel)) error stop 'non-finite ROM BDF1 closure query time'
    n_knots = size(this%knot_times)
    if (time_rel <= this%knot_times(1)) then
       reduced_operator = this%reduced_operator(1)%x
       lift = this%lift(1)%x
       return
    else if (time_rel >= this%knot_times(n_knots)) then
       reduced_operator = this%reduced_operator(n_knots)%x
       lift = this%lift(n_knots)%x
       return
    end if
    lower = 1
    upper = n_knots
    do while (upper - lower > 1)
       middle = lower + (upper - lower) / 2
       if (this%knot_times(middle) <= time_rel) then
          lower = middle
       else
          upper = middle
       end if
    end do
    fraction = (time_rel - this%knot_times(lower)) / &
         (this%knot_times(upper) - this%knot_times(lower))
    reduced_operator = (1.0_rp - fraction) * this%reduced_operator(lower)%x + &
         fraction * this%reduced_operator(upper)%x
    lift = (1.0_rp - fraction) * this%lift(lower)%x + &
         fraction * this%lift(upper)%x
  end subroutine rom_urans_closure_interpolate

  logical function rom_urans_closure_has_reference(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_has_reference = allocated(this%reference_fields)
  end function rom_urans_closure_has_reference

  !> Bind metadata to fields received through the existing recovery adapter.
  subroutine rom_urans_closure_mark_received(this, fields_per_knot, outer_id)
    class(rom_urans_closure_t), intent(inout) :: this
    integer, intent(in) :: fields_per_knot, outer_id
    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure metadata set before reference reception'
    if (fields_per_knot < 1 .or. size(this%reference_fields) /= &
         size(this%knot_times)*fields_per_knot .or. outer_id < 0) &
         error stop 'URANS closure received-field metadata is inconsistent'
    this%fields_per_knot = fields_per_knot
    this%outer_id = outer_id
    this%ready = .false.
  end subroutine rom_urans_closure_mark_received

  !> Project streamed coefficient fields onto the fixed basis and own the knots.
  subroutine rom_urans_closure_project(this, weights, velocity_gradients, &
       lift_gradients, scalar_gradients, lift_scalar_gradients, scalar_weight)
    class(rom_urans_closure_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(in), optional :: scalar_gradients(:, :), lift_scalar_gradients(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    type(vector_t), allocatable :: strain_modes(:, :), lift_strain(:)
    type(vector_t) :: nut, kappa, closure_lift
    type(matrix_t) :: closure_operator
    real(kind=rp), allocatable :: reduced_operators(:, :, :), reduced_lifts(:, :)
    real(kind=rp), allocatable :: knot_times_copy(:)
    integer :: r, n, n_knots, knot, i, c, field_index, expected_fields
    logical :: has_scalar

    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure projection has no received reference fields'
    n = weights%size()
    r = size(velocity_gradients, 2)
    n_knots = size(this%knot_times)
    expected_fields = 1 + merge(1, 0, present(scalar_gradients))
    has_scalar = present(scalar_gradients) .or. present(lift_scalar_gradients) .or. &
         present(scalar_weight)
    if (n_knots < 1 .or. this%fields_per_knot /= expected_fields .or. &
         size(this%reference_fields) /= n_knots*expected_fields .or. this%outer_id < 0) &
         error stop 'URANS closure handoff metadata changed before projection'
    if (r < 1 .or. n < 1) error stop 'URANS closure projection has an empty basis/layout'
    if (has_scalar .and. (.not. present(scalar_gradients) .or. &
         .not. present(lift_scalar_gradients) .or. .not. present(scalar_weight))) &
         error stop 'URANS scalar closure projection arguments must be supplied together'

    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1, 6
       call lift_strain(c)%init(n)
       do i = 1, r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)

    allocate(reduced_operators(r,r,n_knots), reduced_lifts(r,n_knots))
    call nut%init(n)
    if (has_scalar) call kappa%init(n)
    do knot = 1, n_knots
       field_index = (knot - 1) * expected_fields + 1
       if (NEKO_BCKND_DEVICE .eq. 1) call &
            this%reference_fields(field_index)%copy_from(HOST_TO_DEVICE, sync=.true.)
       call field_to_vector(nut, this%reference_fields(field_index))
       if (has_scalar) then
          if (NEKO_BCKND_DEVICE .eq. 1) call &
               this%reference_fields(field_index + 1)%copy_from(HOST_TO_DEVICE, sync=.true.)
          call field_to_vector(kappa, this%reference_fields(field_index + 1))
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift, kappa, scalar_gradients, &
               lift_scalar_gradients, scalar_weight)
       else
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift)
       end if
       reduced_operators(:,:,knot) = closure_operator%x
       reduced_lifts(:,knot) = closure_lift%x
       call closure_operator%free()
       call closure_lift%free()
    end do
    ! init_reduced replaces this%knot_times, so never pass the owned array as
    ! its own input. Keep the streamed time coordinates alive through the copy.
    knot_times_copy = this%knot_times
    call this%init_reduced(0.0_rp, knot_times_copy, reduced_operators, reduced_lifts)

    ! The reduced knot operators are now the only ROM consumer of these fields.
    do i = 1, size(this%reference_fields)
       call this%reference_fields(i)%free()
    end do
    deallocate(this%reference_fields)
    call nut%free()
    if (has_scalar) call kappa%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes, lift_strain, reduced_operators, reduced_lifts, knot_times_copy)
  end subroutine rom_urans_closure_project

end module rom_closures
