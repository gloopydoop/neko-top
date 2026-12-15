!> Frozen scalar eddy-viscosity closure and its reference calibration.
!! The ROM problem supplies the projected reference trajectory and objective
!! window. This component owns the bounded trajectory fit, fitted ratio and
!! calibration evidence; no candidate trajectory is modified during fitting.
module rom_eddy_viscosity
  use num_types, only: rp, i8
  use matrix, only: matrix_t
  use vector, only: vector_t
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_model, only: rom_model_t
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t, &
       rom_closure_capabilities_t, rom_closure_compatibility_t
  use json_module, only: json_file
  use json_utils, only: json_get_or_default
  use lapack_interfaces, only: dgesv
  use logger, only: neko_log
  use utils, only: neko_error
  use mpi_f08, only: MPI_WTIME
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: rom_eddy_viscosity_closure_t

  type, extends(rom_objective_contribution_closure_t), public :: rom_eddy_viscosity_closure_t
     real(kind=rp), private :: requested_ratio = 0.0_rp
     real(kind=rp), private :: max_ratio = 20.0_rp
     real(kind=rp), private :: ratio = 0.0_rp
     real(kind=rp), private :: fit_error = -1.0_rp
     logical, private :: contributes_to_objective = .true.
     logical, private :: calibrated = .false.
   contains
     procedure, public :: closure_type => rom_eddy_closure_type
     procedure, public :: is_active => rom_eddy_is_active
     procedure, public :: configure => rom_eddy_viscosity_configure
     procedure, public :: configure_from_json => &
          rom_eddy_viscosity_configure_from_json
     procedure, public :: requested_scale => rom_eddy_viscosity_requested_scale
     procedure, public :: effective_scale => rom_eddy_viscosity_effective_scale
     procedure, public :: maximum_scale => rom_eddy_viscosity_maximum_scale
     procedure, public :: calibration_error => rom_eddy_viscosity_calibration_error
     procedure, public :: includes_objective => rom_eddy_viscosity_includes_objective
     procedure, public :: objective_energy => rom_eddy_viscosity_energy
     procedure, public :: objective_quadratic_scale => &
          rom_eddy_viscosity_objective_quadratic_scale
     procedure, public :: is_calibrated => rom_eddy_viscosity_is_calibrated
     procedure, public :: reset_calibration => &
          rom_eddy_viscosity_reset_calibration
     procedure, public :: free => rom_eddy_viscosity_free
     procedure, public :: prepare_calibration => rom_eddy_viscosity_prepare_calibration
     procedure, public :: calibrate_reference => &
          rom_eddy_viscosity_calibrate_reference
     procedure, public :: calibrate => rom_eddy_viscosity_calibrate
     procedure, public :: add_operator_contribution => &
          rom_eddy_viscosity_add_operator_contribution
     procedure, public :: energy => rom_eddy_viscosity_energy
     procedure, public :: capabilities => rom_eddy_viscosity_capabilities
     procedure, public :: validate_configuration => rom_eddy_validate_configuration
     procedure, public :: diagnostic_size => rom_eddy_diagnostic_size
     procedure, public :: diagnostic_headers => rom_eddy_diagnostic_headers
     procedure, public :: diagnostic_values => rom_eddy_diagnostic_values
  end type rom_eddy_viscosity_closure_t

contains
  integer function rom_eddy_diagnostic_size(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_diagnostic_size = 4
  end function rom_eddy_diagnostic_size

  subroutine rom_eddy_diagnostic_headers(this, headers)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    if (size(headers) > 0) headers(1) = 'eddy_viscosity.requested_scale'
    if (size(headers) > 1) headers(2) = 'eddy_viscosity.effective_scale'
    if (size(headers) > 2) headers(3) = 'eddy_viscosity.calibration_error'
    if (size(headers) > 3) headers(4) = 'eddy_viscosity.include_in_objective'
  end subroutine rom_eddy_diagnostic_headers

  subroutine rom_eddy_diagnostic_values(this, values)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    if (size(values) > 0) values(1) = this%requested_ratio
    if (size(values) > 1) values(2) = this%ratio
    if (size(values) > 2) values(3) = this%fit_error
    if (size(values) > 3) values(4) = merge(1.0_rp,0.0_rp,this%contributes_to_objective)
  end subroutine rom_eddy_diagnostic_values

  function rom_eddy_closure_type(this) result(name)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'eddy_viscosity'
  end function rom_eddy_closure_type

  logical function rom_eddy_is_active(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_is_active = this%requested_ratio /= 0.0_rp
  end function rom_eddy_is_active

  real(kind=rp) function rom_eddy_viscosity_requested_scale(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_requested_scale = this%requested_ratio
  end function rom_eddy_viscosity_requested_scale

  real(kind=rp) function rom_eddy_viscosity_effective_scale(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_effective_scale = this%ratio
  end function rom_eddy_viscosity_effective_scale

  real(kind=rp) function rom_eddy_viscosity_maximum_scale(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_maximum_scale = this%max_ratio
  end function rom_eddy_viscosity_maximum_scale

  real(kind=rp) function rom_eddy_viscosity_calibration_error(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_calibration_error = this%fit_error
  end function rom_eddy_viscosity_calibration_error

  logical function rom_eddy_viscosity_includes_objective(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_includes_objective = this%contributes_to_objective
  end function rom_eddy_viscosity_includes_objective

  logical function rom_eddy_viscosity_is_calibrated(this)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    rom_eddy_viscosity_is_calibrated = this%calibrated
  end function rom_eddy_viscosity_is_calibrated


  !> Clear only candidate/reference calibration state; keep user policy.
  subroutine rom_eddy_viscosity_reset_calibration(this)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    this%calibrated = .false.
    this%ratio = 0.0_rp
    this%fit_error = -1.0_rp
  end subroutine rom_eddy_viscosity_reset_calibration

  subroutine rom_eddy_viscosity_free(this)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    call this%reset_calibration()
    this%requested_ratio = 0.0_rp
    this%max_ratio = 20.0_rp
    this%contributes_to_objective = .true.
  end subroutine rom_eddy_viscosity_free

  subroutine rom_eddy_viscosity_capabilities(this, capabilities)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%fits_reference_trajectory = .true.
    capabilities%frozen_between_candidates = .true.
    capabilities%implicit_step_matrix = .true.
    capabilities%objective_contribution = this%contributes_to_objective
    capabilities%molecular_diffusion_correction = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%projected_adjoint = .true.
    capabilities%streamed_recovery = .true.
    capabilities%overintegrated_quadrature = .true.
  end subroutine rom_eddy_viscosity_capabilities

  subroutine rom_eddy_validate_configuration(this, compatibility, parameters)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    ! All eddy-specific ranges and mode choices are resolved by configure().
  end subroutine rom_eddy_validate_configuration

  subroutine rom_eddy_viscosity_configure(this, requested_ratio, basis_transform, parameters)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: requested_ratio
    character(len=*), intent(in) :: basis_transform
    type(json_file), intent(inout) :: parameters
    real(kind=rp) :: max_ratio
    logical :: contributes_to_objective
    call json_get_or_default(parameters, 'max_ratio',max_ratio,20.0_rp)
    call json_get_or_default(parameters, 'include_in_objective', &
         contributes_to_objective,.true.)
    if (requested_ratio < 0.0_rp .and. requested_ratio /= -1.0_rp) &
         call neko_error('closures[].ratio must be nonnegative for a fixed eddy_viscosity closure')
    if (max_ratio <= 0.0_rp) &
         call neko_error('ROM eddy_viscosity.max_ratio must be positive')
    if (requested_ratio /= 0.0_rp .and. trim(basis_transform) /= 'none') &
         call neko_error('ROM eddy viscosity currently requires a fixed basis')
    this%requested_ratio = requested_ratio
    this%max_ratio = max_ratio
    this%contributes_to_objective = contributes_to_objective
  end subroutine rom_eddy_viscosity_configure

  subroutine rom_eddy_viscosity_configure_from_json(this, basis_transform, parameters)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    character(len=*), intent(in) :: basis_transform
    type(json_file), intent(inout) :: parameters
    real(kind=rp) :: requested_ratio
    character(len=:), allocatable :: mode
    if (parameters%valid_path('enabled')) call neko_error( &
         'closures[].enabled is not used; presence activates eddy_viscosity')
    call json_get_or_default(parameters, 'mode', mode, '')
    mode = trim(adjustl(mode))
    select case (mode)
    case ('fixed')
       if (parameters%valid_path('max_ratio')) call neko_error( &
            'fixed eddy_viscosity accepts ratio and include_in_objective, not max_ratio')
       call json_get_or_default(parameters, 'ratio', requested_ratio, -1.0_rp)
       if (requested_ratio < 0.0_rp) call neko_error( &
            'closures[].ratio is required and nonnegative for fixed eddy_viscosity')
    case ('fit')
       if (parameters%valid_path('ratio')) call neko_error( &
            'fit eddy_viscosity uses max_ratio, not ratio')
       requested_ratio = -1.0_rp
    case default
       call neko_error('closures[].mode for eddy_viscosity must be fixed or fit')
    end select
    call this%configure(requested_ratio,basis_transform,parameters)
  end subroutine rom_eddy_viscosity_configure_from_json

  !> Select the configured fixed ratio or request the reference fit once.
  subroutine rom_eddy_viscosity_prepare_calibration(this, fit_required)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    logical, intent(out) :: fit_required
    fit_required = .false.
    if (this%calibrated) return
    this%ratio = this%requested_ratio
    fit_required = this%requested_ratio == -1.0_rp
    if (.not. fit_required) this%calibrated = .true.
  end subroutine rom_eddy_viscosity_prepare_calibration

  !> Project the streamed FOM trajectory and fit this closure once at the
  !! reference design. The objective list supplies its already-resolved fit
  !! window through the generic closure lifecycle contract.
  subroutine rom_eddy_viscosity_calibrate_reference(this, simulation, basis, &
       weights, lift, mass, trial_mass, constant, linear, implicit_linear, &
       molecular, quadratic, initial_state, dt, n_steps, time_start, time_end, &
       fit_start, fit_end, output_directory, is_root)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear
    type(matrix_t), intent(in) :: molecular, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_start, time_end, fit_start, fit_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    real(kind=rp), allocatable :: times(:), reference(:,:)
    logical :: fit_required

    call this%prepare_calibration(fit_required)
    if (.not. fit_required) return
    call basis%project_reference_trajectory(simulation,weights,lift,times,reference)
    call this%calibrate(mass,trial_mass,constant,linear,implicit_linear, &
         molecular,quadratic,initial_state,dt,n_steps,time_start,times,reference, &
         fit_start,fit_end,output_directory,is_root)
  end subroutine rom_eddy_viscosity_calibrate_reference

  !> Calibrate the frozen multiplier from projected POD states.
  !! `reference` is the weighted projection RHS in trial coordinates, as
  !! returned by POD_state_recover_t; this routine solves the trial Gram
  !! system before comparing reconstructed coefficient trajectories.
  subroutine rom_eddy_viscosity_calibrate(this, mass, trial_mass, constant, linear, &
       implicit_linear, molecular, quadratic, initial, dt, n_steps, time_start, &
       times, reference, fit_start, fit_end, output_directory, is_root)
    class(rom_eddy_viscosity_closure_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, molecular
    type(vector_t), intent(in) :: constant, initial
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: dt, time_start, times(:), reference(:,:)
    integer, intent(in) :: n_steps
    real(kind=rp), intent(in) :: fit_start, fit_end
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    type(rom_model_t) :: fit_model
    type(rom_bdf1_integrator_t) :: fit_scheme
    type(rom_trajectory_t) :: fit_trajectory
    type(matrix_t) :: fit_implicit, fit_states
    real(kind=rp), allocatable :: sample_times(:), reference_states(:,:), system(:,:)
    real(kind=rp), allocatable :: sample_weights(:), errors(:), samples(:)
    integer, allocatable :: pivots(:)
    integer :: r, nt, info, j, lo, hi, best_index, i, unit, ios
    real(kind=rp) :: denom, best, best_ratio, a, b, x, y, fx, fy
    real(kind=rp) :: state_limit, zero_error, timer
    real(kind=rp), parameter :: golden = 0.6180339887498948482_rp
    integer, parameter :: ngrid = 9, nrefine = 12
    character(len=256) :: message

    timer = real(MPI_WTIME(),rp)
    r = mass%get_nrows(); nt = size(times)
    if (r < 1 .or. mass%get_ncols() /= r .or. trial_mass%get_nrows() /= r .or. &
         trial_mass%get_ncols() /= r .or. constant%size() /= r .or. initial%size() /= r .or. &
         size(quadratic) /= r .or. size(reference,1) /= r .or. size(reference,2) /= nt .or. &
         linear%get_nrows() /= r .or. linear%get_ncols() /= r .or. &
         implicit_linear%get_nrows() /= r .or. implicit_linear%get_ncols() /= r .or. &
         molecular%get_nrows() /= r .or. molecular%get_ncols() /= r .or. nt < 2 .or. &
         dt <= 0.0_rp .or. n_steps < 1 .or. this%max_ratio <= 0.0_rp) &
         call neko_error('invalid ROM eddy-viscosity fit dimensions or settings')
    if (any(.not. ieee_is_finite(times)) .or. any(.not. ieee_is_finite(reference)) .or. &
         any(.not. ieee_is_finite(initial%x)) .or. any(times(2:nt) <= times(1:nt-1))) &
         call neko_error('invalid ROM eddy-viscosity reference trajectory')

    allocate(sample_times(nt), reference_states(r,nt), system(r,r), pivots(r), &
         sample_weights(nt))
    sample_times = times + time_start
    reference_states = reference
    system = trial_mass%x
    call dgesv(r,nt,system,r,pivots,reference_states,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reference_states))) &
         call neko_error('invalid ROM eddy-viscosity reference projection')
    if (any(sample_times(2:nt) <= sample_times(1:nt-1))) &
         call neko_error('ROM eddy-viscosity reference times must increase')

    sample_weights = 0.0_rp
    do j = 1, nt-1
       if (sample_times(j) < fit_start .or. sample_times(j+1) > fit_end) cycle
       sample_weights(j:j+1) = sample_weights(j:j+1) + &
            0.5_rp * (sample_times(j+1)-sample_times(j))
    end do
    if (sum(sample_weights) <= 0.0_rp) &
         call neko_error('ROM eddy viscosity fit window has fewer than two POD samples')
    denom = 0.0_rp
    do j = 1, nt
       denom = denom + sample_weights(j) * dot_product(reference_states(:,j), &
            matmul(trial_mass%x,reference_states(:,j)))
    end do
    if (denom <= tiny(1.0_rp) .or. .not. ieee_is_finite(denom)) &
         call neko_error('ROM eddy viscosity fit reference has zero or invalid norm')

    state_limit = 1.0e6_rp * max(1.0_rp,maxval(abs(reference_states)),maxval(abs(initial%x)))
    call fit_implicit%init(r,r)
    call fit_states%init(r,n_steps+1)
    allocate(samples(ngrid),errors(ngrid))
    best = huge(1.0_rp); best_ratio = 0.0_rp; best_index = 1
    do i = 1, ngrid
       samples(i) = this%max_ratio * real(i-1,rp) / real(ngrid-1,rp)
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
    this%ratio = best_ratio
    this%fit_error = sqrt(max(0.0_rp,best))
    this%calibrated = .true.
    write(message,'(A,ES13.5,A,ES13.5,A,F9.3,A)') &
         'ROM eddy viscosity ratio=', best_ratio, ', relative fit error=', &
         this%fit_error, ', calibration seconds=', real(MPI_WTIME(),rp)-timer, &
         ' (frozen for inner iterations)'
    call neko_log%message(trim(message))
    if (is_root .and. len_trim(output_directory) > 0) then
       open(newunit=unit,file=trim(output_directory)//'/eddy_viscosity_fit.csv', &
            status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('cannot write ROM eddy viscosity fit')
       write(unit,'(A)') 'ratio,relative_error,zero_ratio_error,fit_start,fit_end,seconds,max_ratio'
       write(unit,'(*(G0,:,","))') best_ratio,this%fit_error, &
            sqrt(max(0.0_rp,zero_error)),fit_start,fit_end, &
            real(MPI_WTIME(),rp)-timer,this%max_ratio
       close(unit)
       open(newunit=unit,file=trim(output_directory)//'/eddy_viscosity_reference.csv', &
            status='replace',action='write',iostat=ios)
       if (ios /= 0) call neko_error('cannot write ROM eddy viscosity reference')
       write(unit,'(A)',advance='no') 'time,fit_weight'
       do i = 1, r
          write(unit,'(A,I0)',advance='no') ',a_',i
       end do
       write(unit,'(A)') ''
       do j = 1, nt
          write(unit,'(*(G0,:,","))') sample_times(j),sample_weights(j),reference_states(:,j)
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
      fit_implicit%x = implicit_linear%x + ratio*molecular%x
      call fit_model%init(mass,constant,linear,quadratic,fit_implicit)
      call fit_trajectory%init(r,n_steps,fit_model%get_revision(),0_i8,time_start,dt)
      call fit_scheme%forward(fit_model,initial,dt,fit_trajectory, &
           success=success,state_limit=state_limit)
      fit_states%x = fit_trajectory%states%x
      call fit_trajectory%free()
      value = huge(1.0_rp)
      if (.not. success) return
      value = 0.0_rp
      do sample = 1, nt
         if (sample_weights(sample) <= 0.0_rp) cycle
         t = max(0.0_rp,min(real(n_steps,rp),(sample_times(sample)-time_start)/dt))
         k = min(n_steps-1,int(t))
         fraction = t-real(k,rp)
         delta = (1.0_rp-fraction)*fit_states%x(:,k+1) + &
              fraction*fit_states%x(:,k+2) - reference_states(:,sample)
         value = value + sample_weights(sample) * &
              dot_product(delta,matmul(trial_mass%x,delta))
      end do
      value = value/denom
      if (.not. ieee_is_finite(value)) value = huge(1.0_rp)
    end function fit_error
  end subroutine rom_eddy_viscosity_calibrate

  !> Add the frozen eddy-viscosity residual/Jacobian to the BDF1 implicit block.
  subroutine rom_eddy_viscosity_add_operator_contribution(this,molecular, &
       explicit_linear, implicit_linear)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
    if (any(shape(molecular%x) /= shape(implicit_linear%x))) &
         error stop 'ROM eddy-viscosity operator shape mismatch'
    if (this%ratio > 0.0_rp) &
         implicit_linear%x = implicit_linear%x + this%ratio*molecular%x
  end subroutine rom_eddy_viscosity_add_operator_contribution

  !> Return the modeled homogeneous viscous energy in the objective norm.
  pure function rom_eddy_viscosity_energy(this,state,viscous_quadratic,domain) result(value)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:),viscous_quadratic(:,:),domain
    real(kind=rp) :: value
    value = 0.0_rp
    if (this%ratio > 0.0_rp) value = 0.5_rp*this%ratio * &
         dot_product(state,matmul(viscous_quadratic,state))/max(domain,tiny(1.0_rp))
  end function rom_eddy_viscosity_energy

  !> Scale for the quadratic part of the molecular viscous objective.
  pure function rom_eddy_viscosity_objective_quadratic_scale(this) result(scale)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    real(kind=rp) :: scale
    scale = 1.0_rp
    if (this%contributes_to_objective) scale = scale+this%ratio
  end function rom_eddy_viscosity_objective_quadratic_scale

end module rom_eddy_viscosity
