!> Concrete ROM closure owner and its configuration, fitting, runtime, and lifecycle operations.
module rom_memory_closure
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use mpi_f08, only: MPI_WTIME
  use lapack_interfaces, only: dgesvd, dgesv
  use logger, only: neko_log
  use utils, only: neko_error
  use rom_numeric_csv, only: rom_model_write_matrix_csv => rom_write_matrix_csv, &
       rom_model_write_vector_csv => rom_write_vector_csv
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use rom_closure_contract, only: rom_history_operator_closure_t, &
       rom_closure_capabilities_t, &
       rom_closure_compatibility_t

  implicit none
  private
  type, extends(rom_history_operator_closure_t), public :: rom_memory_closure_t
     logical, private :: enabled = .false.
     logical, private :: use_history = .true.
     logical, private :: project_adjoint_closure = .false.
     real(kind=rp), private :: tau = 0.1_rp
     real(kind=rp), private :: relative_ridge = 0.01_rp
     real(kind=rp), private :: relative_error = 0.0_rp
     integer, private :: retained_rank = 0
     real(kind=rp), allocatable, private :: explicit_operator(:,:)
     real(kind=rp), allocatable, private :: history_operator(:,:)
     integer, allocatable, private :: fit_indices(:)
     real(kind=rp), allocatable, private :: singular_values(:), fit_times(:)
     real(kind=rp), allocatable, private :: fit_reference(:,:), target(:,:), predicted(:,:)
     logical, private :: runtime_enabled = .false.
     integer, allocatable, private :: runtime_indices(:)
     real(kind=rp), allocatable, private :: runtime_operator(:,:)
     real(kind=rp), private :: runtime_tau = 0.0_rp
   contains
     procedure, public :: closure_type => rom_memory_closure_type
     procedure, public :: is_active => rom_memory_closure_is_enabled
     procedure, public :: configure => rom_memory_closure_configure
     procedure, public :: prepare_reference => rom_memory_closure_prepare_reference
     procedure, public :: configure_from_json => &
          rom_memory_closure_configure_from_json
     procedure, public :: is_enabled => rom_memory_closure_is_enabled
     procedure, public :: uses_history => rom_memory_closure_uses_history
     procedure, public :: has_projected_residual_adjoint => &
          rom_memory_closure_has_projected_residual_adjoint
     procedure, public :: add_projected_residual_adjoint => &
          rom_memory_closure_add_projected_residual_adjoint
     procedure, public :: history_timescale => rom_memory_closure_history_timescale
     procedure, public :: validate_configuration => &
          rom_memory_closure_validate_configuration
     procedure, public :: fit => rom_memory_closure_fit
     procedure, public :: project_reference => rom_memory_closure_project_reference
     procedure, public :: set_runtime => rom_memory_closure_set_runtime
     procedure, public :: set_runtime_from_history => &
          rom_memory_closure_set_runtime_from_history
     procedure, public :: clear_runtime => rom_memory_closure_clear_runtime
     procedure, public :: has_runtime => rom_memory_closure_has_runtime
     procedure, public :: runtime_size => rom_memory_closure_runtime_size
     procedure, public :: write_runtime_export => rom_memory_closure_write_runtime_export
     procedure, public :: is_fitted => rom_memory_closure_is_fitted
     procedure, public :: has_history_operator => rom_memory_closure_has_history_operator
     procedure, public :: copy_history_operator => rom_memory_closure_copy_history_operator
     procedure, public :: copy_fit_result => rom_memory_closure_copy_fit_result
     procedure, public :: has_fit_samples => rom_memory_closure_has_fit_samples
     procedure, public :: needs_fit => rom_memory_closure_needs_fit
     procedure, public :: add_operator_contribution => &
          rom_memory_closure_add_operator_contribution
     procedure, public :: memory_alpha => rom_memory_closure_alpha
     procedure, public :: memory_beta => rom_memory_closure_beta
     procedure, public :: init_state => rom_memory_closure_init_state
     procedure, public :: add_explicit_residual => rom_memory_closure_add_residual
     procedure, public :: advance_state => rom_memory_closure_advance_state
     procedure, public :: add_future_adjoint => rom_memory_closure_add_future_adjoint
     procedure, public :: add_current_adjoint => rom_memory_closure_add_current_adjoint
     procedure, public :: write_fit_diagnostics => rom_memory_closure_write_fit_diagnostics
     procedure, public :: clear_fit_data => rom_memory_closure_clear_fit_data
     procedure, public :: capabilities => rom_memory_closure_capabilities
     procedure, public :: free => rom_memory_closure_free
  end type rom_memory_closure_t

contains
  function rom_memory_closure_type(this) result(name)
    class(rom_memory_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'memory'
  end function rom_memory_closure_type

  logical function rom_memory_closure_is_enabled(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_is_enabled = this%enabled
  end function rom_memory_closure_is_enabled

  logical function rom_memory_closure_uses_history(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_uses_history = this%use_history
  end function rom_memory_closure_uses_history

  real(kind=rp) function rom_memory_closure_history_timescale(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_history_timescale = this%tau
  end function rom_memory_closure_history_timescale

  subroutine rom_memory_closure_validate_configuration(this, compatibility, parameters)
    class(rom_memory_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    integer :: stream_rank
    if (.not. this%enabled) return
    if (compatibility%other_closures%diagnostic_fit_only .or. &
         compatibility%other_closures%time_varying_reference .or. &
         compatibility%other_closures%molecular_diffusion_correction) &
         call neko_error( &
         'memory_closure is independent of spatial/URANS/eddy viscosity closures')
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'pod') &
         call neko_error('memory closure requires state_recovery.type=pod')
    call json_get(parameters,'state_recovery.forward_stream.n_modes',stream_rank)
    if (compatibility%basis_forward_modes > 0 .and. &
         stream_rank /= compatibility%basis_forward_modes) call neko_error( &
         'memory_closure requires matching forward recovery and ROM ranks')
    if (this%project_adjoint_closure) then
       if (this%use_history) call neko_error( &
            'projected memory residual closure requires use_history=false')
       if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
            (trim(compatibility%basis_adjoint) == 'adjoint' .or. &
             trim(compatibility%basis_adjoint) == 'enriched')) .or. &
            (trim(compatibility%basis_forward) == 'enriched' .and. &
             trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
            'projected memory residual supports F:A, F:E and E:E')
       if (trim(compatibility%sensitivity_source) /= 'projected_adjoint') &
            call neko_error('projected memory residual requires projected_adjoint sensitivity')
    else
       if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
            trim(compatibility%basis_adjoint) == 'forward') .or. &
            (trim(compatibility%basis_forward) == 'enriched' .and. &
             trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
            'memory_closure supports only F:F and E:E without projected residual mode')
       if (.not. compatibility%scale_forward_adjoint_modes .and. &
            trim(compatibility%formulation) /= 'forward_galerkin' .and. &
            trim(compatibility%formulation) /= 'enriched_galerkin') call neko_error( &
            'memory_closure requires a square matching Galerkin basis')
    end if
    if (trim(compatibility%basis_transform) /= 'none' .or. &
         compatibility%differentiate_basis .or. &
         compatibility%history_outer_iterations /= 1 .or. &
         compatibility%diagnostic_audit .or. &
         (trim(compatibility%sensitivity_source) /= 'exact_galerkin' .and. &
          .not. compatibility%scale_forward_adjoint_modes .and. &
          .not. this%project_adjoint_closure) .or. &
         trim(compatibility%time_scheme) /= 'bdf1') call neko_error( &
         'memory_closure requires fixed basis, history=1, exact BDF1 adjoint')
  end subroutine rom_memory_closure_validate_configuration

  subroutine rom_memory_closure_capabilities(this, capabilities)
    class(rom_memory_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%fits_reference_trajectory = .true.
    capabilities%frozen_between_candidates = .true.
    capabilities%explicit_residual = .true.
    capabilities%auxiliary_state = this%use_history
    capabilities%exact_discrete_adjoint = .true.
    capabilities%projected_adjoint = this%project_adjoint_closure
    capabilities%streamed_recovery = .true.
    capabilities%overintegrated_quadrature = .true.
    capabilities%required_history_outer_iterations = 1
  end subroutine rom_memory_closure_capabilities

  subroutine rom_memory_closure_configure(this, enabled, use_history, tau, relative_ridge, &
       project_adjoint_closure)
    class(rom_memory_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled, use_history
    real(kind=rp), intent(in) :: tau, relative_ridge
    logical, intent(in), optional :: project_adjoint_closure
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
    this%project_adjoint_closure = .false.
    if (present(project_adjoint_closure)) &
         this%project_adjoint_closure = project_adjoint_closure
    if (this%enabled .and. this%project_adjoint_closure .and. use_history) &
         call neko_error('projected memory residual closure requires use_history=false')
  end subroutine rom_memory_closure_configure

  subroutine rom_memory_closure_configure_from_json(this, parameters)
    class(rom_memory_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    logical :: enabled, use_history, project_adjoint_closure
    real(kind=rp) :: tau, relative_ridge
    if (parameters%valid_path('enabled')) call neko_error( &
         'closures[].enabled is not used; presence activates the memory closure')
    enabled = .true.
    call json_get_or_default(parameters, 'use_history',use_history,.true.)
    call json_get_or_default(parameters,'project_adjoint_closure', &
         project_adjoint_closure,.false.)
    call json_get_or_default(parameters, 'tau',tau,0.1_rp)
    call json_get_or_default(parameters, 'relative_ridge',relative_ridge,0.01_rp)
    call this%configure(enabled,use_history,tau,relative_ridge, &
         project_adjoint_closure)
  end subroutine rom_memory_closure_configure_from_json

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

  subroutine rom_memory_closure_set_runtime_from_history(this, indices, tau)
    class(rom_memory_closure_t), intent(inout) :: this
    integer, intent(in) :: indices(:)
    real(kind=rp), intent(in) :: tau
    if (.not. allocated(this%history_operator)) &
         call neko_error('ROM memory history runtime requested before fitting')
    call this%set_runtime(indices,this%history_operator,tau)
  end subroutine rom_memory_closure_set_runtime_from_history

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

  logical function rom_memory_closure_has_fit_samples(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_has_fit_samples = allocated(this%target)
  end function rom_memory_closure_has_fit_samples

  subroutine rom_memory_closure_copy_fit_result(this, explicit_operator, &
       history_operator, target, predicted, retained_rank, relative_error)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), allocatable, intent(out) :: explicit_operator(:,:), history_operator(:,:)
    real(kind=rp), allocatable, intent(out) :: target(:,:), predicted(:,:)
    integer, intent(out) :: retained_rank
    real(kind=rp), intent(out) :: relative_error
    if (.not. this%is_fitted() .or. .not. allocated(this%target) .or. &
         .not. allocated(this%predicted)) &
         error stop 'ROM memory fit result requested before fitting'
    explicit_operator = this%explicit_operator
    history_operator = this%history_operator
    target = this%target
    predicted = this%predicted
    retained_rank = this%retained_rank
    relative_error = this%relative_error
  end subroutine rom_memory_closure_copy_fit_result

  logical function rom_memory_closure_has_history_operator(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_has_history_operator = allocated(this%history_operator)
  end function rom_memory_closure_has_history_operator

  subroutine rom_memory_closure_copy_history_operator(this, operator)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), allocatable, intent(out) :: operator(:,:)
    if (.not. allocated(this%history_operator)) &
         error stop 'ROM memory history operator requested before fitting'
    operator = this%history_operator
  end subroutine rom_memory_closure_copy_history_operator

  logical function rom_memory_closure_has_projected_residual_adjoint(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_has_projected_residual_adjoint = &
         this%enabled .and. this%project_adjoint_closure
  end function rom_memory_closure_has_projected_residual_adjoint

  !> Add B^T H^-1 C H^-1 B to the projected-adjoint residual Jacobian.
  !! H is the trial mass, B is trial-by-test, and C is the fitted explicit
  !! residual operator owned by this closure. Projected residual use is
  !! restricted to use_history=false during configuration.
  subroutine rom_memory_closure_add_projected_residual_adjoint(this, &
       trial_mass, cross_mass, adjoint_linear)
    class(rom_memory_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: trial_mass, cross_mass
    type(matrix_t), intent(inout) :: adjoint_linear
    real(kind=rp), allocatable :: h(:,:), x(:,:), y(:,:)
    integer, allocatable :: pivots(:)
    integer :: r, e, info

    if (.not. this%has_projected_residual_adjoint() .or. &
         .not. allocated(this%explicit_operator)) call neko_error( &
         'projected memory residual requested before closure fitting')
    r = size(this%explicit_operator,1)
    e = cross_mass%get_ncols()
    if (r < 1 .or. size(this%explicit_operator,2) /= r .or. &
         trial_mass%get_nrows() /= r .or. trial_mass%get_ncols() /= r .or. &
         cross_mass%get_nrows() /= r .or. e < 1 .or. &
         adjoint_linear%get_nrows() /= e .or. &
         adjoint_linear%get_ncols() /= e .or. &
         any(.not. ieee_is_finite(trial_mass%x)) .or. &
         any(.not. ieee_is_finite(cross_mass%x)) .or. &
         any(.not. ieee_is_finite(this%explicit_operator))) &
         call neko_error('projected memory residual received inconsistent operators')
    allocate(h(r,r),x(r,e),y(r,e),pivots(r))
    h = trial_mass%x
    x = cross_mass%x
    call dgesv(r,e,h,r,pivots,x,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(x))) call neko_error( &
         'projected memory residual first trial-mass solve failed')
    y = matmul(this%explicit_operator,x)
    h = trial_mass%x
    call dgesv(r,e,h,r,pivots,y,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(y))) call neko_error( &
         'projected memory residual second trial-mass solve failed')
    adjoint_linear%x = adjoint_linear%x + matmul(transpose(cross_mass%x),y)
    deallocate(h,x,y,pivots)
  end subroutine rom_memory_closure_add_projected_residual_adjoint

  !> Report whether the enabled closure still needs its one-time reference fit.
  logical function rom_memory_closure_needs_fit(this)
    class(rom_memory_closure_t), intent(in) :: this
    rom_memory_closure_needs_fit = this%enabled .and. .not. this%is_fitted()
  end function rom_memory_closure_needs_fit

  !> Add the memory closure's fixed explicit residual and derivative block.
  !! Its auxiliary-state residual and derivatives remain in dedicated methods.
  subroutine rom_memory_closure_add_operator_contribution(this, molecular, &
       explicit_linear, implicit_linear)
    class(rom_memory_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
    if (.not. this%enabled) return
    if (.not. this%is_fitted()) call neko_error( &
         'memory closure explicit operator requested before fitting')
    if (explicit_linear%get_nrows() /= size(this%explicit_operator,1) .or. &
         explicit_linear%get_ncols() /= size(this%explicit_operator,2)) &
         call neko_error('memory closure explicit operator has incompatible shape')
    explicit_linear%x = explicit_linear%x + this%explicit_operator
  end subroutine rom_memory_closure_add_operator_contribution

  subroutine rom_memory_closure_write_runtime_export(this, directory)
    class(rom_memory_closure_t), intent(in) :: this
    character(len=*), intent(in) :: directory
    integer :: unit, ios
    character(len=1024) :: filename

    if (.not. this%runtime_enabled) return
    call rom_model_write_matrix_csv(trim(directory)//'/memory_D.csv', &
         this%runtime_operator)
    call rom_model_write_vector_csv(trim(directory)//'/memory_indices.csv', &
         real(this%runtime_indices,rp))
    filename = trim(directory)//'/auxiliary_state.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open memory auxiliary-state export')
    write(unit, '(A)') '{'
    write(unit, '(A)') '  "closure_type": "memory",'
    write(unit, '(A,ES27.16E3,A)') '  "timescale": ', this%runtime_tau, ','
    write(unit, '(A)') '  "initialization": "z0=S*a0",'
    write(unit, '(A)') '  "update": "explicit D*(z-S*a), backward Euler z",'
    write(unit, '(A)') '  "operator_file": "memory_D.csv",'
    write(unit, '(A)') '  "state_indices_file": "memory_indices.csv"'
    write(unit, '(A)') '}'
    close(unit)
  end subroutine rom_memory_closure_write_runtime_export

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

  subroutine rom_memory_closure_init_state(this, initial, state)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: initial(:)
    real(kind=rp), intent(out) :: state(:)
    if (.not. this%runtime_enabled .or. size(initial) /= size(this%runtime_operator,1) .or. &
         size(state) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure initial state shape mismatch')
    state = initial(this%runtime_indices)
  end subroutine rom_memory_closure_init_state

  subroutine rom_memory_closure_add_residual(this, state, auxiliary, residual)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), auxiliary(:)
    real(kind=rp), intent(inout) :: residual(:)
    if (.not. this%runtime_enabled .or. size(state) /= size(this%runtime_operator,1) .or. &
         size(auxiliary) /= size(this%runtime_indices) .or. size(residual) /= size(state)) &
         call neko_error('ROM memory closure residual shape mismatch')
    residual = residual+matmul(this%runtime_operator, &
         auxiliary-state(this%runtime_indices))
  end subroutine rom_memory_closure_add_residual

  subroutine rom_memory_closure_advance_state(this, state, auxiliary, dt)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), dt
    real(kind=rp), intent(inout) :: auxiliary(:)
    if (.not. this%runtime_enabled .or. size(state) /= size(this%runtime_operator,1) .or. &
         size(auxiliary) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure update shape mismatch')
    auxiliary = this%memory_alpha(dt)*auxiliary+ &
         this%memory_beta(dt)*state(this%runtime_indices)
  end subroutine rom_memory_closure_advance_state

  subroutine rom_memory_closure_add_future_adjoint(this, next_adjoint, auxiliary_adjoint, dt)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(inout) :: next_adjoint(:)
    real(kind=rp), intent(in) :: auxiliary_adjoint(:), dt
    if (.not. this%runtime_enabled .or. size(next_adjoint) /= size(this%runtime_operator,1) .or. &
         size(auxiliary_adjoint) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure future adjoint shape mismatch')
    next_adjoint(this%runtime_indices) = next_adjoint(this%runtime_indices)+ &
         this%memory_beta(dt)*auxiliary_adjoint
  end subroutine rom_memory_closure_add_future_adjoint

  subroutine rom_memory_closure_add_current_adjoint(this, current_adjoint, lambda, &
       auxiliary_adjoint, pullback, dt, step)
    class(rom_memory_closure_t), intent(in) :: this
    real(kind=rp), intent(inout) :: current_adjoint(:), auxiliary_adjoint(:)
    real(kind=rp), intent(in) :: lambda(:), dt
    real(kind=rp), intent(out) :: pullback(:)
    integer, intent(in) :: step
    if (.not. this%runtime_enabled .or. size(current_adjoint) /= size(this%runtime_operator,1) .or. &
         size(lambda) /= size(current_adjoint) .or. &
         size(auxiliary_adjoint) /= size(this%runtime_indices) .or. &
         size(pullback) /= size(this%runtime_indices)) &
         call neko_error('ROM memory closure adjoint shape mismatch')
    pullback = dt*matmul(transpose(this%runtime_operator),lambda)
    current_adjoint(this%runtime_indices) = &
         current_adjoint(this%runtime_indices)-pullback
    auxiliary_adjoint = this%memory_alpha(dt)*auxiliary_adjoint+pullback
    if (step == 1) current_adjoint(this%runtime_indices) = &
         current_adjoint(this%runtime_indices)+auxiliary_adjoint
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

  subroutine rom_memory_closure_prepare_reference(this, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
       dt, n_steps, time_offset, outer_id, export_reference, is_root)
    class(rom_memory_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_offset
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root
    real(kind=rp), allocatable :: times(:), reference(:,:)
    integer, allocatable :: indices(:)
    integer :: rf, nt
    real(kind=rp) :: started

    if (.not. this%needs_fit()) return
    started = real(MPI_WTIME(),rp)
    if (.not. allocated(basis%forward_family_indices)) &
         call neko_error('memory closure requires forward-family indices')
    indices = basis%forward_family_indices
    rf = size(indices)
    ! Project every streamed recovery mode into the active trial basis. The
    ! retained ROM rank may be smaller after boundary/admissibility projection;
    ! its coordinates are still a valid reference for the fitted residual.
    call basis%project_reference_trajectory(simulation,weights,lift,times,reference)
    nt = size(times)
    call this%project_reference(trial_mass,reference)
    if (any(.not. ieee_is_finite(times))) &
         call neko_error('memory closure reference times are nonfinite')
    call this%fit(mass%x,constant%x,linear%x,implicit_linear%x,quadratic, &
         initial_state%x,dt,n_steps,times,reference,indices)
    call this%write_fit_diagnostics(reference_count=nt,time_offset=time_offset, &
         outer_id=max(0,outer_id),export_reference=export_reference,is_root=is_root, &
         setup_seconds=real(MPI_WTIME(),rp)-started)
  end subroutine rom_memory_closure_prepare_reference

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

end module rom_memory_closure
