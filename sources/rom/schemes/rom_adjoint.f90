!> Discrete adjoints for reduced Euler and BDF1 trajectories.
!! Exact forward-space and independent projected recursions share dense solve
!! and model derivative primitives, while retaining distinct equations.
module rom_adjoint
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t, rom_bdf1_factor_t
  use rom_closure_contract, only: rom_auxiliary_state_closure_t, &
       rom_time_varying_closure_t
  use rom_dense_algebra, only: rom_dense_lu_factorize, rom_dense_lu_solve_transpose
  use scratch_registry, only: neko_scratch_registry
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use lapack_interfaces, only: dgesv
  use utils, only: neko_error
  implicit none
  private
  public :: rom_adjoint_euler, rom_adjoint_bdf1, rom_adjoint_bdf1_projected, &
       rom_adjoint_bdf1_tensor, rom_adjoint_physical_coefficients, &
       rom_adjoint_output_workspace_t

  !> Reusable dense storage for output-only covector-to-coefficient solves.
  type, public :: rom_adjoint_output_workspace_t
     type(matrix_t) :: system, coefficients
     integer, allocatable :: pivots(:)
   contains
     procedure, public :: convert => rom_adjoint_output_convert
     procedure, public :: free => rom_adjoint_output_free
  end type rom_adjoint_output_workspace_t

contains
  !> Convert discrete covectors p to physical expansion coefficients z by
  !! solving H^T z = p for all trajectory samples.
  subroutine rom_adjoint_physical_coefficients(mass, covectors, coefficients)
    type(matrix_t), intent(in) :: mass
    real(kind=rp), intent(in) :: covectors(:, :)
    real(kind=rp), allocatable, intent(out) :: coefficients(:, :)
    type(rom_adjoint_output_workspace_t) :: workspace

    call workspace%convert(mass,covectors)
    allocate(coefficients(size(covectors,1),size(covectors,2)))
    coefficients = workspace%coefficients%x
    call workspace%free()
  end subroutine rom_adjoint_physical_coefficients

  subroutine rom_adjoint_output_convert(this, mass, covectors)
    class(rom_adjoint_output_workspace_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass
    real(kind=rp), intent(in) :: covectors(:, :)
    integer :: n, nrhs, info

    n = size(covectors,1)
    nrhs = size(covectors,2)
    if (n < 1 .or. nrhs < 1 .or. any(mass%get_dims() /= [n,n])) &
         call neko_error('physical adjoint conversion received incompatible dimensions')
    if (any(this%system%get_dims() /= [n,n])) call this%system%init(n,n)
    if (any(this%coefficients%get_dims() /= [n,nrhs])) &
         call this%coefficients%init(n,nrhs)
    if (allocated(this%pivots)) then
       if (size(this%pivots) /= n) deallocate(this%pivots)
    end if
    if (.not. allocated(this%pivots)) allocate(this%pivots(n))
    this%system%x = transpose(mass%x)
    this%coefficients%x = covectors
    call dgesv(n,nrhs,this%system%x,n,this%pivots,this%coefficients%x,n,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(this%coefficients%x))) &
         call neko_error('failed to convert ROM adjoint covector to physical expansion coefficients')
  end subroutine rom_adjoint_output_convert

  subroutine rom_adjoint_output_free(this)
    class(rom_adjoint_output_workspace_t), intent(inout) :: this
    call this%system%free()
    call this%coefficients%free()
    if (allocated(this%pivots)) deallocate(this%pivots)
  end subroutine rom_adjoint_output_free

  subroutine rom_adjoint_euler(this, states, dt, &
       running_state_gradient, terminal_state_gradient, adjoint)
    class(rom_model_t), intent(in) :: this
    type(matrix_t), intent(in) :: states, running_state_gradient
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(in) :: terminal_state_gradient
    type(matrix_t), intent(inout) :: adjoint
    type(vector_t), pointer :: state, running, terminal, next_adjoint, current_adjoint
    type(matrix_t), pointer :: jacobian, transition
    integer :: state_index, running_index, terminal_index, next_index, current_index
    integer :: jacobian_index, transition_index
    integer :: n_steps, step, i

    n_steps = states%get_ncols() - 1
    if (states%get_nrows() /= this%n_state .or. &
         running_state_gradient%get_nrows() /= this%n_state .or. &
         running_state_gradient%get_ncols() /= n_steps .or. &
         terminal_state_gradient%size() /= this%n_state) then
       error stop 'ROM adjoint state size mismatch'
    end if
    if (any(adjoint%get_dims() /= [this%n_state, n_steps + 1])) &
         call adjoint%init(this%n_state, n_steps + 1)
    call neko_scratch_registry%request_vector(state, state_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(running, running_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(next_adjoint, next_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(current_adjoint, current_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(terminal, terminal_index, this%n_state, .true.)
    terminal%x = terminal_state_gradient%x
    adjoint%x(:,n_steps+1) = terminal%x
    if (any(.not. ieee_is_finite(adjoint%x(:,n_steps+1)))) then
       error stop 'non-finite ROM adjoint terminal state'
    end if
    call neko_scratch_registry%request_matrix(jacobian, jacobian_index, &
         this%n_state, this%n_state, .true.)
    call neko_scratch_registry%request_matrix(transition, transition_index, &
         this%n_state, this%n_state, .true.)
    do step = n_steps, 1, -1
       state%x = states%x(:,step)
       next_adjoint%x = adjoint%x(:,step+1)
       running%x = running_state_gradient%x(:,step)
       call this%jacobian_state(state, jacobian)
       transition%x = dt * jacobian%x
       do i = 1, this%n_state
          transition%x(i,i) = transition%x(i,i) + 1.0_rp
       end do
       current_adjoint%x = matmul(transpose(transition%x), next_adjoint%x) + dt * running%x
       adjoint%x(:,step) = current_adjoint%x
    end do
    call neko_scratch_registry%relinquish_vector([state_index, running_index, &
         terminal_index, next_index, current_index])
    call neko_scratch_registry%relinquish_matrix([jacobian_index, transition_index])
    nullify(state); nullify(running); nullify(terminal); nullify(next_adjoint)
    nullify(current_adjoint); nullify(jacobian); nullify(transition)
  end subroutine rom_adjoint_euler

  !> Discrete adjoint of the first-order Neko Pn/Pn BDF1 map.
  !! P4A keeps this exact recursion at the existing P4B interface boundary;
  !! P4B owns its later separation from projected recursions. The optional
  !! factor comes from the BDF1 owner.
  subroutine rom_adjoint_bdf1(this, states, dt, &
       running_state_gradient, terminal_state_gradient, adjoint, lambda_history, &
       closure, auxiliary, step_factor)
    class(rom_model_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states, running_state_gradient
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(in) :: terminal_state_gradient
    type(matrix_t), intent(inout) :: adjoint
    type(matrix_t), intent(inout), optional :: lambda_history
    class(rom_time_varying_closure_t), intent(in), optional :: closure
    class(rom_auxiliary_state_closure_t), intent(in), optional :: auxiliary
    type(rom_bdf1_factor_t), intent(in), optional :: step_factor
    type(vector_t), pointer :: state, running, terminal, next_adjoint, current_adjoint
    type(vector_t), pointer :: lambda, mass_adjoint
    type(matrix_t), pointer :: residual_jacobian
    integer :: state_index, running_index, terminal_index, next_index, current_index
    integer :: lambda_index, mass_adjoint_index, jacobian_index
    integer :: n_steps, step
    real(kind=rp), allocatable :: auxiliary_adjoint(:), auxiliary_pullback(:)

    if (present(step_factor)) then
       if (.not. step_factor%matches(dt, this%revision)) &
            error stop 'stale ROM BDF1 factor passed to exact adjoint'
    end if
    if (present(closure)) then
       if (present(auxiliary)) then
          if (auxiliary%has_runtime()) &
               error stop 'auxiliary state and time-varying closure are exclusive'
       end if
       call rom_adjoint_bdf1_timevarying_closure(this, states, dt, &
            running_state_gradient, terminal_state_gradient, adjoint, lambda_history, closure)
       return
    end if

    n_steps = states%get_ncols() - 1
    if (states%get_nrows() /= this%n_state .or. &
         running_state_gradient%get_nrows() /= this%n_state .or. &
         running_state_gradient%get_ncols() /= n_steps .or. &
         terminal_state_gradient%size() /= this%n_state) then
       error stop 'ROM BDF1 adjoint state size mismatch'
    end if
    if (any(adjoint%get_dims() /= [this%n_state, n_steps + 1])) &
         call adjoint%init(this%n_state, n_steps + 1)
    if (present(lambda_history)) then
       if (any(lambda_history%get_dims() /= [this%n_state, n_steps])) &
            call lambda_history%init(this%n_state, n_steps)
    end if
    call neko_scratch_registry%request_vector(state, state_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(running, running_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(terminal, terminal_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(next_adjoint, next_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(current_adjoint, current_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(lambda, lambda_index, this%n_state, .true.)
    call neko_scratch_registry%request_vector(mass_adjoint, mass_adjoint_index, &
         this%n_state, .true.)
    ! Reverse the actual split update and its auxiliary-state transition.
    if (present(auxiliary)) then
       if (auxiliary%has_runtime()) then
          allocate(auxiliary_adjoint(auxiliary%runtime_size()), &
               auxiliary_pullback(auxiliary%runtime_size()))
          auxiliary_adjoint = 0.0_rp
       end if
    end if
    terminal%x = terminal_state_gradient%x
    adjoint%x(:,n_steps+1) = terminal%x
    if (any(.not. ieee_is_finite(adjoint%x(:,n_steps+1)))) then
       error stop 'non-finite ROM BDF1 adjoint terminal state'
    end if
    call neko_scratch_registry%request_matrix(residual_jacobian, jacobian_index, &
         this%n_state, this%n_state, .true.)
    do step = n_steps, 1, -1
       state%x = states%x(:,step)
       next_adjoint%x = adjoint%x(:,step+1)
       running%x = running_state_gradient%x(:,step)
       call this%jacobian_residual_state(state, residual_jacobian)
       if (allocated(auxiliary_adjoint)) call auxiliary%add_future_adjoint( &
            next_adjoint%x,auxiliary_adjoint,dt)
       if (present(step_factor)) then
          call step_factor%solve_transpose(next_adjoint, lambda)
       else
          call this%solve_step_transpose(dt, next_adjoint, lambda)
       end if
       if (present(lambda_history)) lambda_history%x(:,step) = lambda%x
       mass_adjoint%x = matmul(transpose(this%mass%x), lambda%x)
       current_adjoint%x = mass_adjoint%x + dt * &
            matmul(transpose(residual_jacobian%x), lambda%x) + dt * running%x
       if (allocated(auxiliary_adjoint)) then
          call auxiliary%add_current_adjoint(current_adjoint%x, &
               lambda%x,auxiliary_adjoint,auxiliary_pullback,dt,step)
          if (any(.not. ieee_is_finite(auxiliary_adjoint))) &
               error stop 'non-finite ROM auxiliary adjoint'
       end if
       if (any(.not. ieee_is_finite(current_adjoint%x))) then
          error stop 'non-finite ROM BDF1 adjoint state'
       end if
       adjoint%x(:,step) = current_adjoint%x
    end do
    call neko_scratch_registry%relinquish_vector([state_index, running_index, &
         terminal_index, next_index, current_index])
    call neko_scratch_registry%relinquish_vector([lambda_index, mass_adjoint_index])
    call neko_scratch_registry%relinquish_matrix(jacobian_index)
    nullify(state); nullify(running); nullify(terminal); nullify(next_adjoint)
    nullify(current_adjoint); nullify(lambda); nullify(mass_adjoint)
    nullify(residual_jacobian)
  end subroutine rom_adjoint_bdf1

  !> Exact transpose recursion for the frozen time-varying BDF1 operator.
  subroutine rom_adjoint_bdf1_timevarying_closure(this, states, dt, &
       running_state_gradient, terminal_state_gradient, adjoint, lambda_history, closure)
    class(rom_model_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states, running_state_gradient
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(in) :: terminal_state_gradient
    type(matrix_t), intent(inout) :: adjoint
    type(matrix_t), intent(inout), optional :: lambda_history
    class(rom_time_varying_closure_t), intent(in) :: closure
    type(vector_t) :: state, running, next_adjoint, current_adjoint, lambda
    type(vector_t) :: closure_lift
    type(matrix_t) :: closure_operator, step_lu, residual_jacobian
    integer, allocatable :: pivots(:)
    integer :: n_steps, step

    n_steps = states%get_ncols() - 1
    if (states%get_nrows() /= this%n_state .or. n_steps < 0 .or. &
         running_state_gradient%get_nrows() /= this%n_state .or. &
         running_state_gradient%get_ncols() /= n_steps .or. &
         terminal_state_gradient%size() /= this%n_state) &
         error stop 'ROM time-varying BDF1 adjoint state size mismatch'
    if (.not. ieee_is_finite(dt) .or. dt <= 0.0_rp) &
         error stop 'ROM time-varying BDF1 adjoint timestep must be finite and positive'
    call closure%validate_shape(this%n_state)
    if (any(adjoint%get_dims() /= [this%n_state, n_steps + 1])) &
         call adjoint%init(this%n_state, n_steps + 1)
    if (present(lambda_history)) then
       if (any(lambda_history%get_dims() /= [this%n_state, n_steps])) &
            call lambda_history%init(this%n_state, n_steps)
    end if
    call state%init(this%n_state); call running%init(this%n_state)
    call next_adjoint%init(this%n_state); call current_adjoint%init(this%n_state)
    call lambda%init(this%n_state); call closure_lift%init(this%n_state)
    call closure_operator%init(this%n_state, this%n_state)
    call step_lu%init(this%n_state, this%n_state)
    call residual_jacobian%init(this%n_state, this%n_state)
    adjoint%x(:,n_steps+1) = terminal_state_gradient%x
    if (any(.not. ieee_is_finite(adjoint%x(:,n_steps+1)))) &
         error stop 'non-finite ROM time-varying BDF1 terminal adjoint'
    do step = n_steps, 1, -1
       call closure%interpolate_step(step,dt,closure_operator%x,closure_lift%x)
       step_lu%x = this%mass%x - dt * this%implicit_linear%x + dt * closure_operator%x
       if (any(.not. ieee_is_finite(step_lu%x))) error stop &
            'non-finite ROM time-varying BDF1 adjoint step matrix'
       call rom_dense_lu_factorize(step_lu, pivots)
       next_adjoint%x = adjoint%x(:,step+1)
       call rom_dense_lu_solve_transpose(step_lu, pivots, next_adjoint, lambda)
       if (present(lambda_history)) lambda_history%x(:,step) = lambda%x
       state%x = states%x(:,step)
       running%x = running_state_gradient%x(:,step)
       call this%jacobian_residual_state(state, residual_jacobian)
       current_adjoint%x = matmul(transpose(this%mass%x), lambda%x) + dt * &
            matmul(transpose(residual_jacobian%x), lambda%x) + dt * running%x
       if (any(.not. ieee_is_finite(current_adjoint%x))) &
            error stop 'non-finite ROM time-varying BDF1 adjoint state'
       adjoint%x(:,step) = current_adjoint%x
    end do
    call state%free(); call running%free(); call next_adjoint%free()
    call current_adjoint%free(); call lambda%free(); call closure_lift%free()
    call closure_operator%free(); call step_lu%free(); call residual_jacobian%free()
    if (allocated(pivots)) deallocate(pivots)
  end subroutine rom_adjoint_bdf1_timevarying_closure

  !> Integrate an enriched adjoint with a time-dependent projected Jacobian.
  !!
  !! For the BDF1/IMEX map represented by this model, the supplied
  !! `time_jacobian(step)` is the explicit residual Jacobian projected onto
  !! the enriched basis at the stored forward state at `step`.  The backward
  !! map is therefore formed as
  !!
  !!   S^T lambda_n = (H + dt J_n)^T lambda_(n+1) + dt g_n,
  !!
  !! where `S = H - dt*implicit_linear`.  This keeps the adjoint timestep
  !! consistent with the forward BDF1 split while allowing the forward state
  !! and the adjoint basis to have different dimensions.
  subroutine rom_adjoint_bdf1_projected(this, dt, &
       running_state_gradient, terminal_state_gradient, time_jacobian, adjoint, step_factor)
    class(rom_model_t), intent(inout) :: this
    real(kind=rp), intent(in) :: dt
    type(matrix_t), intent(in) :: running_state_gradient
    type(vector_t), intent(in) :: terminal_state_gradient
    type(matrix_t), intent(in) :: time_jacobian(:)
    type(matrix_t), intent(inout) :: adjoint
    type(rom_bdf1_factor_t), intent(in), optional :: step_factor
    type(vector_t), pointer :: running, next_adjoint, current_adjoint, lambda
    integer :: running_index, next_index, current_index, lambda_index
    integer :: n_steps, step

    if (present(step_factor)) then
       if (.not. step_factor%matches(dt, this%revision)) &
            error stop 'stale ROM BDF1 factor passed to projected adjoint'
    end if
    n_steps = running_state_gradient%get_ncols()
    if (running_state_gradient%get_nrows() /= this%n_state .or. &
         terminal_state_gradient%size() /= this%n_state .or. &
         size(time_jacobian) /= n_steps) then
       error stop 'ROM time-varying adjoint state size mismatch'
    end if
    if (any(adjoint%get_dims() /= [this%n_state, n_steps + 1])) &
         call adjoint%init(this%n_state, n_steps + 1)

    call neko_scratch_registry%request_vector(running, running_index, &
         this%n_state, .true.)
    call neko_scratch_registry%request_vector(next_adjoint, next_index, &
         this%n_state, .true.)
    call neko_scratch_registry%request_vector(current_adjoint, current_index, &
         this%n_state, .true.)
    call neko_scratch_registry%request_vector(lambda, lambda_index, this%n_state, .true.)
    adjoint%x(:,n_steps+1) = terminal_state_gradient%x
    if (any(.not. ieee_is_finite(adjoint%x(:,n_steps+1)))) then
       write(*,'(A)') 'ROM time-varying adjoint failure: non-finite terminal gradient'
       error stop 'non-finite ROM time-varying adjoint terminal state'
    end if
    do step = n_steps, 1, -1
       next_adjoint%x = adjoint%x(:,step+1)
       running%x = running_state_gradient%x(:,step)
       if (present(step_factor)) then
          call step_factor%solve_transpose(next_adjoint, lambda)
       else
          call this%solve_step_transpose(dt, next_adjoint, lambda)
       end if
       current_adjoint%x = matmul(transpose(this%mass%x), lambda%x) + &
            dt * matmul(transpose(time_jacobian(step)%x), lambda%x) + dt * running%x
       if (any(.not. ieee_is_finite(current_adjoint%x))) then
          write(*,'(A,I0)') 'ROM time-varying adjoint failure: non-finite state at step ', step
          error stop 'non-finite ROM time-varying adjoint state'
       end if
       adjoint%x(:,step) = current_adjoint%x
    end do

    call neko_scratch_registry%relinquish_vector([running_index, next_index, &
         current_index])
    call neko_scratch_registry%relinquish_vector(lambda_index)
    nullify(running); nullify(next_adjoint); nullify(current_adjoint)
    nullify(lambda)
  end subroutine rom_adjoint_bdf1_projected

  !> Integrate a BDF1 discrete adjoint using a preassembled affine Jacobian
  !! tensor without retaining one dense Jacobian per time step.
  !!
  !! `linearized_tensor(k)` is the reduced matrix C_k in
  !! J_n = fixed_linear + sum_k a_(n,k) C_k.  The forward coefficients are
  !! read from `states(:,n)`. If requested, `residual_multipliers(:,n)` stores
  !! lambda_n = (H-dt*L_i)^(-T) p_(n+1) for subsequent spatial correlations.
  subroutine rom_adjoint_bdf1_tensor(this, states, dt, &
       running_state_gradient, terminal_state_gradient, fixed_linear, &
       linearized_tensor, adjoint, residual_multipliers, step_factor)
    class(rom_model_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states, running_state_gradient, fixed_linear
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(in) :: terminal_state_gradient
    type(matrix_t), intent(in) :: linearized_tensor(:)
    type(matrix_t), intent(inout) :: adjoint
    type(matrix_t), intent(inout), optional :: residual_multipliers
    type(rom_bdf1_factor_t), intent(in), optional :: step_factor
    type(vector_t), pointer :: running, next_adjoint, current_adjoint, lambda
    integer :: running_index, next_index, current_index, lambda_index
    integer :: n_steps, n_forward, step, k, e

    if (present(step_factor)) then
       if (.not. step_factor%matches(dt, this%revision)) &
            error stop 'stale ROM BDF1 factor passed to tensor adjoint'
    end if
    n_steps = running_state_gradient%get_ncols()
    e = this%n_state
    n_forward = states%get_nrows()
    if (states%get_ncols() /= n_steps + 1 .or. &
         running_state_gradient%get_nrows() /= e .or. &
         terminal_state_gradient%size() /= e .or. &
         fixed_linear%get_nrows() /= e .or. fixed_linear%get_ncols() /= e .or. &
         size(linearized_tensor) /= n_forward) &
         error stop 'ROM tensor adjoint state size mismatch'
    do k = 1, n_forward
       if (linearized_tensor(k)%get_nrows() /= e .or. &
            linearized_tensor(k)%get_ncols() /= e) &
            error stop 'ROM tensor adjoint Jacobian shape mismatch'
    end do
    if (any(adjoint%get_dims() /= [e, n_steps + 1])) &
         call adjoint%init(e, n_steps + 1)
    if (present(residual_multipliers)) then
       if (any(residual_multipliers%get_dims() /= [e, n_steps])) &
            call residual_multipliers%init(e, n_steps)
       residual_multipliers%x = 0.0_rp
    end if

    call neko_scratch_registry%request_vector(running, running_index, e, .true.)
    call neko_scratch_registry%request_vector(next_adjoint, next_index, e, .true.)
    call neko_scratch_registry%request_vector(current_adjoint, current_index, e, .true.)
    call neko_scratch_registry%request_vector(lambda, lambda_index, e, .true.)
    adjoint%x(:,n_steps+1) = terminal_state_gradient%x
    if (any(.not. ieee_is_finite(adjoint%x(:,n_steps+1)))) &
         error stop 'non-finite ROM tensor-adjoint terminal state'

    do step = n_steps, 1, -1
       next_adjoint%x = adjoint%x(:,step+1)
       running%x = running_state_gradient%x(:,step)
       if (present(step_factor)) then
          call step_factor%solve_transpose(next_adjoint, lambda)
       else
          call this%solve_step_transpose(dt, next_adjoint, lambda)
       end if
       current_adjoint%x = matmul(transpose(this%mass%x), lambda%x) + &
            dt * matmul(transpose(fixed_linear%x), lambda%x) + dt * running%x
       do k = 1, n_forward
          current_adjoint%x = current_adjoint%x + dt * states%x(k,step) * &
               matmul(transpose(linearized_tensor(k)%x), lambda%x)
       end do
       if (any(.not. ieee_is_finite(current_adjoint%x))) &
            error stop 'non-finite ROM tensor-adjoint state'
       adjoint%x(:,step) = current_adjoint%x
       if (present(residual_multipliers)) &
            residual_multipliers%x(:,step) = lambda%x
    end do

    call neko_scratch_registry%relinquish_vector([running_index, next_index, &
         current_index, lambda_index])
    nullify(running); nullify(next_adjoint); nullify(current_adjoint); nullify(lambda)
  end subroutine rom_adjoint_bdf1_tensor

end module rom_adjoint
