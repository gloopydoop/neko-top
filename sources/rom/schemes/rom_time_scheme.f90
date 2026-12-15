!> BDF1 integration and reduced-trajectory ownership.
!!
!! The model supplies the explicit reduced residual. This component owns the
!! BDF1 step-factor cache and time-indexed states; it performs only replicated
!! host-dense operations and never calls globally reducing Neko vector norms.
module rom_time_scheme
  use num_types, only: rp, i8
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_model, only: rom_model_t, rom_bdf1_factor_t
  use rom_closure_contract, only: rom_auxiliary_state_closure_t, &
       rom_time_varying_closure_t
  use rom_dense_algebra, only: rom_dense_lu_factorize, rom_dense_lu_solve
  use scratch_registry, only: neko_scratch_registry
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: rom_trajectory_t, rom_bdf1_integrator_t

  type, public :: rom_trajectory_t
     type(matrix_t) :: states
     type(matrix_t) :: auxiliary_states
     real(kind=rp), allocatable :: times(:)
     real(kind=rp), allocatable :: relative_times(:)
     integer(i8) :: model_revision = -1_i8
     integer(i8) :: basis_revision = -1_i8
     integer(i8) :: basis_storage_revision = -1_i8
     logical :: has_auxiliary_state = .false.
   contains
     procedure :: init => rom_trajectory_init
     procedure :: free => rom_trajectory_free
     procedure :: is_current => rom_trajectory_is_current
  end type rom_trajectory_t

  type, public :: rom_bdf1_integrator_t
     ! Public read access lets the exact discrete adjoint reuse the factor
     ! produced by the forward BDF1 solve. Mutation stays in prepare/forward.
     type(rom_bdf1_factor_t) :: factor_cache
   contains
     procedure :: prepare => rom_bdf1_integrator_prepare
     procedure :: forward => rom_bdf1_integrator_forward
     procedure :: free => rom_bdf1_integrator_free
  end type rom_bdf1_integrator_t

contains

  subroutine rom_trajectory_init(this, n_state, n_steps, model_revision, &
       basis_revision, time_start, dt, auxiliary_state_rank, basis_storage_revision)
    class(rom_trajectory_t), intent(inout) :: this
    integer, intent(in) :: n_state, n_steps
    integer(i8), intent(in) :: model_revision, basis_revision
    real(kind=rp), intent(in) :: time_start, dt
    integer, intent(in), optional :: auxiliary_state_rank
    integer(i8), intent(in), optional :: basis_storage_revision
    integer :: k, auxiliary_size

    auxiliary_size = 0
    if (present(auxiliary_state_rank)) auxiliary_size = auxiliary_state_rank
    if (n_state < 1 .or. n_steps < 0 .or. auxiliary_size < 0 .or. &
         .not. ieee_is_finite(time_start) .or. .not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         error stop 'invalid ROM trajectory dimensions or time grid'
    call this%free()
    call this%states%init(n_state, n_steps + 1)
    if (auxiliary_size > 0) then
       call this%auxiliary_states%init(auxiliary_size, n_steps + 1)
       this%has_auxiliary_state = .true.
    end if
    allocate(this%times(n_steps + 1), this%relative_times(n_steps + 1))
    do k = 0, n_steps
       this%times(k+1) = time_start + real(k, rp) * dt
       this%relative_times(k+1) = real(k, rp) * dt
    end do
    this%model_revision = model_revision
    this%basis_revision = basis_revision
    if (present(basis_storage_revision)) &
         this%basis_storage_revision = basis_storage_revision
  end subroutine rom_trajectory_init

  subroutine rom_trajectory_free(this)
    class(rom_trajectory_t), intent(inout) :: this
    call this%states%free()
    call this%auxiliary_states%free()
    if (allocated(this%times)) deallocate(this%times)
    if (allocated(this%relative_times)) deallocate(this%relative_times)
    this%model_revision = -1_i8
    this%basis_revision = -1_i8
    this%basis_storage_revision = -1_i8
    this%has_auxiliary_state = .false.
  end subroutine rom_trajectory_free

  logical function rom_trajectory_is_current(this, model_revision, basis_revision, &
       basis_storage_revision)
    class(rom_trajectory_t), intent(in) :: this
    integer(i8), intent(in) :: model_revision, basis_revision
    integer(i8), intent(in), optional :: basis_storage_revision
    rom_trajectory_is_current = this%model_revision == model_revision .and. &
         this%basis_revision == basis_revision .and. allocated(this%times) .and. &
         allocated(this%relative_times)
    if (present(basis_storage_revision)) &
         rom_trajectory_is_current = rom_trajectory_is_current .and. &
              this%basis_storage_revision == basis_storage_revision
  end function rom_trajectory_is_current

  subroutine rom_bdf1_integrator_prepare(this, model, dt)
    class(rom_bdf1_integrator_t), intent(inout) :: this
    class(rom_model_t), intent(in) :: model
    real(kind=rp), intent(in) :: dt
    call model%prepare_bdf1_factor(this%factor_cache,dt)
  end subroutine rom_bdf1_integrator_prepare

  subroutine rom_bdf1_integrator_forward(this, model, initial_state, dt, &
       trajectory, success, state_limit, closure, auxiliary, basis_revision, &
       basis_storage_revision)
    class(rom_bdf1_integrator_t), intent(inout) :: this
    class(rom_model_t), intent(inout) :: model
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: dt
    type(rom_trajectory_t), intent(inout) :: trajectory
    logical, intent(out), optional :: success
    real(kind=rp), intent(in), optional :: state_limit
    class(rom_time_varying_closure_t), intent(in), optional :: closure
    class(rom_auxiliary_state_closure_t), intent(in), optional :: auxiliary
    integer(i8), intent(in), optional :: basis_revision, basis_storage_revision
    type(vector_t), pointer :: state, residual, rhs
    integer :: state_index, residual_index, rhs_index
    integer :: n_steps, step
    real(kind=rp), allocatable :: auxiliary_state(:)

    if (present(success)) success = .false.
    n_steps = trajectory%states%get_ncols() - 1
    if (trajectory%states%get_nrows() /= model%get_n_state() .or. &
         initial_state%size() /= model%get_n_state() .or. n_steps < 0) &
         error stop 'ROM BDF1 trajectory size mismatch'
    if (trajectory%model_revision /= model%get_revision() .or. &
         .not. allocated(trajectory%times) .or. .not. allocated(trajectory%relative_times)) &
         error stop 'ROM BDF1 trajectory has a stale model revision'
    if (present(basis_revision)) then
       if (trajectory%basis_revision /= basis_revision) &
            error stop 'ROM BDF1 trajectory has a stale basis revision'
    end if
    if (present(basis_storage_revision)) then
       if (trajectory%basis_storage_revision /= basis_storage_revision) &
            error stop 'ROM BDF1 trajectory has a stale basis-storage revision'
    end if
    if (.not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         error stop 'ROM BDF1 timestep must be finite and positive'
    if (present(state_limit)) then
       if (.not. ieee_is_finite(state_limit) .or. state_limit <= 0.0_rp) &
            error stop 'invalid ROM BDF1 state limit'
    end if
    if (present(closure)) then
       if (present(auxiliary)) then
          if (auxiliary%has_runtime()) &
               error stop 'auxiliary state and time-varying closure are exclusive'
       end if
       call rom_bdf1_integrate_timevarying(model, initial_state, dt, trajectory, &
            closure, success, state_limit)
       return
    end if

    call neko_scratch_registry%request_vector(state, state_index, model%get_n_state(), .true.)
    call neko_scratch_registry%request_vector(residual, residual_index, model%get_n_state(), .true.)
    call neko_scratch_registry%request_vector(rhs, rhs_index, model%get_n_state(), .true.)
    call this%prepare(model, dt)
    trajectory%states%x(:,1) = initial_state%x
    if (present(auxiliary)) then
       if (auxiliary%has_runtime()) then
          if (.not. trajectory%has_auxiliary_state .or. &
               trajectory%auxiliary_states%get_nrows() /= auxiliary%runtime_size() .or. &
               trajectory%auxiliary_states%get_ncols() /= n_steps + 1) &
               error stop 'ROM auxiliary-state trajectory shape mismatch'
          allocate(auxiliary_state(auxiliary%runtime_size()))
          call auxiliary%init_state(initial_state%x,auxiliary_state)
          trajectory%auxiliary_states%x(:,1) = auxiliary_state
       else if (trajectory%has_auxiliary_state) then
          error stop 'ROM trajectory has unexpected auxiliary state'
       end if
    else if (trajectory%has_auxiliary_state) then
       error stop 'ROM trajectory has unbound auxiliary state'
    end if
    if (any(.not. ieee_is_finite(trajectory%states%x(:,1)))) then
       if (present(success)) then
          call neko_scratch_registry%relinquish_vector([state_index, residual_index, rhs_index])
          return
       end if
       write(*,'(A)') 'ROM BDF1 failure: non-finite initial reduced state'
       error stop 'non-finite ROM BDF1 initial state'
    end if
    do step = 1, n_steps
       state%x = trajectory%states%x(:,step)
       call model%explicit_residual(state, residual)
       if (allocated(auxiliary_state)) call auxiliary%add_explicit_residual( &
            state%x,auxiliary_state,residual%x)
       if (any(.not. ieee_is_finite(residual%x))) then
          if (present(success)) exit
          write(*,'(A,I0,A,ES14.6)') 'ROM BDF1 failure: non-finite residual at step ', &
               step, ', max_abs_state=', maxval(abs(state%x))
          error stop 'non-finite ROM BDF1 residual'
       end if
       call model%apply_mass(state,rhs)
       rhs%x = rhs%x + dt * residual%x
       if (any(.not. ieee_is_finite(rhs%x))) then
          if (present(success)) exit
          write(*,'(A,I0)') 'ROM BDF1 failure: non-finite right-hand side at step ', step
          error stop 'non-finite ROM BDF1 right-hand side'
       end if
       call this%factor_cache%solve(rhs, state)
       if (any(.not. ieee_is_finite(state%x))) then
          if (present(success)) exit
          write(*,'(A,I0)') 'ROM BDF1 failure: non-finite state at step ', step
          error stop 'non-finite ROM BDF1 state'
       end if
       if (present(state_limit)) then
          if (maxval(abs(state%x)) > state_limit) then
             if (present(success)) exit
             error stop 'ROM BDF1 state exceeded specified limit'
          end if
       end if
       trajectory%states%x(:,step+1) = state%x
       if (allocated(auxiliary_state)) then
          call auxiliary%advance_state(state%x,auxiliary_state,dt)
          trajectory%auxiliary_states%x(:,step+1) = auxiliary_state
       end if
    end do
    if (present(success)) success = step > n_steps
    call neko_scratch_registry%relinquish_vector([state_index, residual_index, rhs_index])
    nullify(state); nullify(residual); nullify(rhs)
  end subroutine rom_bdf1_integrator_forward

  subroutine rom_bdf1_integrator_free(this)
    class(rom_bdf1_integrator_t), intent(inout) :: this
    call this%factor_cache%free()
  end subroutine rom_bdf1_integrator_free

  subroutine rom_bdf1_integrate_timevarying(model, initial_state, dt, trajectory, &
       closure, success, state_limit)
    class(rom_model_t), intent(inout) :: model
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: dt
    type(rom_trajectory_t), intent(inout) :: trajectory
    class(rom_time_varying_closure_t), intent(in) :: closure
    logical, intent(out), optional :: success
    real(kind=rp), intent(in), optional :: state_limit
    type(vector_t) :: state, residual, rhs, closure_lift
    type(matrix_t) :: closure_operator, step_lu
    integer, allocatable :: pivots(:)
    integer :: n_steps, step

    if (present(success)) success = .false.
    n_steps = trajectory%states%get_ncols() - 1
    if (trajectory%states%get_nrows() /= model%get_n_state() .or. &
         initial_state%size() /= model%get_n_state() .or. n_steps < 0) &
         error stop 'ROM time-varying BDF1 trajectory size mismatch'
    if (.not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         error stop 'ROM time-varying BDF1 timestep must be finite and positive'
    call closure%validate_shape(model%get_n_state())
    if (present(state_limit)) then
       if (.not. ieee_is_finite(state_limit) .or. state_limit <= 0.0_rp) &
            error stop 'invalid ROM time-varying BDF1 state limit'
    end if
    call state%init(model%get_n_state()); call residual%init(model%get_n_state())
    call rhs%init(model%get_n_state()); call closure_lift%init(model%get_n_state())
    call closure_operator%init(model%get_n_state(), model%get_n_state())
    call step_lu%init(model%get_n_state(), model%get_n_state())
    trajectory%states%x(:,1) = initial_state%x
    if (any(.not. ieee_is_finite(trajectory%states%x(:,1)))) then
       if (present(success)) then
          call state%free(); call residual%free(); call rhs%free()
          call closure_lift%free(); call closure_operator%free(); call step_lu%free()
          return
       end if
       error stop 'non-finite ROM time-varying BDF1 initial state'
    end if
    do step = 1, n_steps
       call closure%interpolate_step(step,dt,closure_operator%x,closure_lift%x)
       call model%assemble_bdf1_matrix(dt,step_lu,closure_operator)
       if (any(.not. ieee_is_finite(step_lu%x))) error stop &
            'non-finite ROM time-varying BDF1 step matrix'
       call rom_dense_lu_factorize(step_lu, pivots)
       state%x = trajectory%states%x(:,step)
       call model%explicit_residual(state, residual)
       if (any(.not. ieee_is_finite(residual%x))) then
          if (present(success)) exit
          error stop 'non-finite ROM time-varying BDF1 residual'
       end if
       call model%apply_mass(state,rhs)
       rhs%x = rhs%x + dt * (residual%x - closure_lift%x)
       if (any(.not. ieee_is_finite(rhs%x))) then
          if (present(success)) exit
          error stop 'non-finite ROM time-varying BDF1 right-hand side'
       end if
       call rom_dense_lu_solve(step_lu, pivots, rhs, state)
       if (any(.not. ieee_is_finite(state%x))) then
          if (present(success)) exit
          error stop 'non-finite ROM time-varying BDF1 state'
       end if
       if (present(state_limit)) then
          if (maxval(abs(state%x)) > state_limit) then
             if (present(success)) exit
             error stop 'ROM time-varying BDF1 state exceeded specified limit'
          end if
       end if
       trajectory%states%x(:,step+1) = state%x
    end do
    if (present(success)) success = step > n_steps
    call state%free(); call residual%free(); call rhs%free()
    call closure_lift%free(); call closure_operator%free(); call step_lu%free()
    if (allocated(pivots)) deallocate(pivots)
  end subroutine rom_bdf1_integrate_timevarying


end module rom_time_scheme
