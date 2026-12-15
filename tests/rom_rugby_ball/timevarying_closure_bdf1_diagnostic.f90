!> Manufactured exactness test for the frozen time-varying BDF1 closure map.
program rom_timevarying_closure_bdf1_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, i8
  use num_types, only: xp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_model, only: rom_model_t
  use rom_urans_closure, only: rom_urans_closure_t
  use rom_memory_closure, only: rom_memory_closure_t
  use rom_adjoint, only: rom_adjoint_bdf1
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_assembly, only: rom_assemble_urans_closure
  use rom_assembly, only: rom_build_symmetric_strains, &
       rom_build_deviatoric_strains
  use comm, only: NEKO_COMM, pe_rank, MPI_EXTRA_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_COMM_SIZE, MPI_SUM
  use device, only: HOST_TO_DEVICE
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  integer, parameter :: n = 2, n_steps = 5, n_knots = 3
  real(kind=rp), parameter :: dt = 0.07_rp, dt_alt = 0.11_rp, chi = 0.23_rp
  real(kind=rp), parameter :: t_start = 0.31_rp, fd_h = 2.0e-5_rp
  real(kind=rp) :: knot_times(n_knots), knot_k(n,n,n_knots), knot_lift(n,n_knots)
  real(kind=rp) :: predicted, objective, objective_plus, objective_minus, fd, rel_error
  real(kind=rp) :: state_fd, state_pairing, state_pairing_error
  real(kind=rp) :: h, remainder, previous_remainder
  real(kind=rp) :: direction(n), dot_h
  real(kind=rp) :: zero_k(n,n,n_knots), zero_lift(n,n_knots)
  type(rom_model_t) :: model
  type(rom_urans_closure_t) :: closure
  type(matrix_t) :: states, adjoint, lambda_history, running_gradient
  type(matrix_t) :: legacy_states, zero_closure_states
  type(matrix_t) :: alternate_substep_states
  type(matrix_t) :: legacy_adjoint, zero_closure_adjoint
  type(matrix_t) :: legacy_lambda, zero_closure_lambda
  type(matrix_t) :: mass, linear, implicit_linear
  type(matrix_t), allocatable :: quadratic(:)
  type(vector_t) :: constant, initial_state, terminal_gradient
  type(rom_urans_closure_t) :: zero_closure
  integer :: i, step

  call neko_init()
  call check_deviatoric_strain_builder()
  call check_projected_memory_residual()
  call check_urans_closure_assembly()
  call make_closure_data(knot_times, knot_k, knot_lift)
  call closure%init_reduced(t_start, knot_times, knot_k, knot_lift)
  call make_fixed_operators(mass, linear, quadratic)
  call constant%init(n); call implicit_linear%init(n,n)
  call initial_state%init(n); initial_state%x = [0.17_rp, -0.11_rp]

  call parameterized_model(chi, mass, linear, quadratic, constant, implicit_linear, model)
  call states%init(n, n_steps+1)
  call integrate_model(model, initial_state, dt, states, closure=closure)
  call running_gradient%init(n,n_steps)
  call terminal_gradient%init(n)
  call build_objective_gradients(states, running_gradient, terminal_gradient)
  call adjoint%init(n,n_steps+1)
  call lambda_history%init(n,n_steps)
  call rom_adjoint_bdf1(model, states, dt, running_gradient, terminal_gradient, &
       adjoint, lambda_history, closure)
  predicted = design_gradient(lambda_history, states)
  objective = objective_value(states)
  write(*,'(A,1X,ES24.16)') 'OBJECTIVE', objective
  write(*,'(A,1X,ES24.16)') 'PREDICTED_GRADIENT', predicted
  do step = 1, n_steps+1
     write(*,'(A,1X,I0,2(1X,ES24.16))') 'STATE', step, states%x(:,step)
  end do
  do step = 1, n_steps
     write(*,'(A,1X,I0,2(1X,ES24.16))') 'LAMBDA', step, lambda_history%x(:,step)
  end do
  do step = 1, n_steps+1
     write(*,'(A,1X,I0,2(1X,ES24.16))') 'ADJOINT', step, adjoint%x(:,step)
  end do
  call alternate_substep_states%init(n,n_steps+1)
  call integrate_model(model, initial_state, dt_alt, alternate_substep_states, closure=closure)
  do step = 1, n_steps+1
     write(*,'(A,1X,I0,2(1X,ES24.16))') 'ALT_STATE', step, &
          alternate_substep_states%x(:,step)
  end do

  call evaluate(chi + fd_h, objective_plus)
  call evaluate(chi - fd_h, objective_minus)
  fd = (objective_plus - objective_minus) / (2.0_rp * fd_h)
  rel_error = abs(fd - predicted) / max(tiny(1.0_rp), abs(fd))
  write(*,'(A,3(1X,ES24.16))') 'FD_CHECK', fd, predicted, rel_error
  if (rel_error > 2.0e-8_rp) call neko_error( &
       'time-varying closure BDF1 discrete gradient finite-difference check failed')

  ! Full-map transpose pairing: dJ/da0 from the Fortran adjoint equals the
  ! centred directional derivative of the same Fortran forward map.
  direction = [0.37_rp,-0.29_rp]; dot_h = 1.0e-6_rp
  call evaluate_initial(initial_state%x + dot_h * direction, objective_plus)
  call evaluate_initial(initial_state%x - dot_h * direction, objective_minus)
  state_fd = (objective_plus - objective_minus) / (2.0_rp * dot_h)
  state_pairing = dot_product(adjoint%x(:,1), direction)
  state_pairing_error = abs(state_fd-state_pairing) / max(tiny(1.0_rp),abs(state_fd))
  write(*,'(A,3(1X,ES24.16))') 'STATE_DOT_CHECK', &
       state_fd, state_pairing, state_pairing_error
  if (state_pairing_error > 2.0e-8_rp) call neko_error( &
       'time-varying closure BDF1 transpose pairing check failed')

  previous_remainder = -1.0_rp
  do i = 1, 4
     h = 2.0e-3_rp / 2.0_rp**(i-1)
     call evaluate(chi + h, objective_plus)
     remainder = abs(objective_plus - objective - h * predicted)
     write(*,'(A,2(1X,ES24.16))') 'TAYLOR', h, remainder
     if (previous_remainder > 0.0_rp) then
        if (remainder >= 0.35_rp * previous_remainder) call neko_error( &
             'time-varying closure BDF1 Taylor remainder did not decrease quadratically')
     end if
     previous_remainder = remainder
  end do

  ! Zero closure must reproduce the exact legacy primal and transpose maps.
  zero_k = 0.0_rp; zero_lift = 0.0_rp
  call zero_closure%init_reduced(t_start, knot_times, zero_k, zero_lift)
  call legacy_states%init(n,n_steps+1)
  call zero_closure_states%init(n,n_steps+1)
  call integrate_model(model, initial_state, dt, legacy_states)
  call integrate_model(model, initial_state, dt, zero_closure_states, closure=zero_closure)
  if (maxval(abs(legacy_states%x-zero_closure_states%x)) > 2.0e-14_rp) &
       call neko_error('zero URANS closure changed the legacy BDF1 trajectory')
  call build_objective_gradients(legacy_states, running_gradient, terminal_gradient)
  call legacy_adjoint%init(n,n_steps+1); call zero_closure_adjoint%init(n,n_steps+1)
  call legacy_lambda%init(n,n_steps); call zero_closure_lambda%init(n,n_steps)
  call rom_adjoint_bdf1(model, legacy_states, dt, running_gradient, &
       terminal_gradient, legacy_adjoint, legacy_lambda)
  call rom_adjoint_bdf1(model, legacy_states, dt, running_gradient, &
       terminal_gradient, zero_closure_adjoint, zero_closure_lambda, zero_closure)
  if (maxval(abs(legacy_adjoint%x-zero_closure_adjoint%x)) > 2.0e-14_rp .or. &
       maxval(abs(legacy_lambda%x-zero_closure_lambda%x)) > 2.0e-14_rp) &
       call neko_error('zero URANS closure changed the legacy BDF1 adjoint')
  write(*,'(A,1X,ES12.4)') 'ZERO_CLOSURE_MAX_ERROR', &
       max(maxval(abs(legacy_states%x-zero_closure_states%x)), &
       maxval(abs(legacy_lambda%x-zero_closure_lambda%x)))
  call model%free(); call closure%free()
  call zero_closure%free()
  call states%free(); call adjoint%free(); call lambda_history%free()
  call alternate_substep_states%free()
  call legacy_states%free(); call zero_closure_states%free()
  call legacy_adjoint%free(); call zero_closure_adjoint%free()
  call legacy_lambda%free(); call zero_closure_lambda%free()
  call running_gradient%free(); call terminal_gradient%free()
  call mass%free(); call linear%free(); call implicit_linear%free()
  call constant%free(); call initial_state%free()
  do i = 1, n; call quadratic(i)%free(); end do
  deallocate(quadratic)
  call neko_finalize()

contains

  subroutine check_projected_memory_residual()
    type(rom_memory_closure_t) :: memory
    type(matrix_t) :: trial_mass, cross_mass, adjoint_linear
    type(matrix_t) :: mass, linear, implicit_linear, quadratic(2)
    type(vector_t) :: constant
    real(kind=rp), allocatable :: explicit_operator(:,:), history_operator(:,:)
    real(kind=rp), allocatable :: target(:,:), predicted_samples(:,:)
    real(kind=rp) :: times(3), reference(2,3), initial(2), expected
    real(kind=rp) :: h(2,2), b(2,1), x(2,1), y(2,1), z(2), det
    integer :: indices(1), retained, i
    real(kind=rp) :: relative_error

    call memory%configure(.true.,.false.,0.2_rp,0.0_rp,.true.)
    call mass%init(2,2); call linear%init(2,2)
    call implicit_linear%init(2,2); call constant%init(2)
    do i = 1,2
       call quadratic(i)%init(2,2)
       quadratic(i)%x = 0.0_rp
    end do
    mass%x = reshape([2.0_rp,0.2_rp,0.2_rp,1.5_rp],[2,2])
    linear%x = reshape([-0.7_rp,0.1_rp,0.2_rp,-0.4_rp],[2,2])
    implicit_linear%x = 0.0_rp
    constant%x = [0.03_rp,-0.02_rp]
    times = [0.0_rp,0.1_rp,0.2_rp]
    reference(:,1) = [0.0_rp,0.0_rp]
    reference(:,2) = [0.1_rp,0.04_rp]
    reference(:,3) = [0.19_rp,0.09_rp]
    initial = reference(:,1)
    indices = [1]
    call memory%fit(mass%x,constant%x,linear%x,implicit_linear%x, &
         quadratic,initial,0.1_rp,2,times,reference,indices)
    call memory%copy_fit_result(explicit_operator,history_operator,target, &
         predicted_samples,retained,relative_error)
    call trial_mass%init(2,2); trial_mass%x = mass%x
    call cross_mass%init(2,1); cross_mass%x(:,1) = [0.7_rp,-0.25_rp]
    call adjoint_linear%init(1,1); adjoint_linear%x = 0.0_rp
    call memory%add_projected_residual_adjoint( &
         trial_mass,cross_mass,adjoint_linear)

    h = mass%x
    b = cross_mass%x
    det = h(1,1)*h(2,2)-h(1,2)*h(2,1)
    x(1,1) = (h(2,2)*b(1,1)-h(1,2)*b(2,1))/det
    x(2,1) = (-h(2,1)*b(1,1)+h(1,1)*b(2,1))/det
    z = matmul(explicit_operator,x(:,1))
    y(1,1) = (h(2,2)*z(1)-h(1,2)*z(2))/det
    y(2,1) = (-h(2,1)*z(1)+h(1,1)*z(2))/det
    expected = dot_product(b(:,1),y(:,1))
    if (.not. ieee_is_finite(expected) .or. &
         abs(adjoint_linear%x(1,1)-expected) > &
         1.0e-12_rp*max(1.0_rp,abs(expected))) call neko_error( &
         'projected memory residual does not match B^T H^-1 C H^-1 B')
    call memory%free()
    call trial_mass%free(); call cross_mass%free(); call adjoint_linear%free()
    call mass%free(); call linear%free(); call implicit_linear%free()
    call constant%free()
    do i = 1,2
       call quadratic(i)%free()
    end do
  end subroutine check_projected_memory_residual

  subroutine check_deviatoric_strain_builder()
    integer, parameter :: nq = 2
    type(vector_t) :: gradients(3,1,3), lift_gradients(3,3)
    type(vector_t) :: strains(6,1), lift_strains(6)
    integer :: component, direction

    do component = 1, 3
       do direction = 1, 3
          call gradients(component,1,direction)%init(nq)
          call lift_gradients(component,direction)%init(nq)
          gradients(component,1,direction)%x = 0.0_rp
          lift_gradients(component,direction)%x = 0.0_rp
       end do
    end do
    do component = 1, 6
       call strains(component,1)%init(nq)
       call lift_strains(component)%init(nq)
    end do
    gradients(1,1,1)%x = 1.0_rp
    gradients(2,1,2)%x = 2.0_rp
    gradients(3,1,3)%x = 3.0_rp
    gradients(1,1,2)%x = 2.0_rp
    lift_gradients(1,1)%x = 2.0_rp
    lift_gradients(2,2)%x = 1.0_rp
    lift_gradients(3,3)%x = 0.0_rp
    call rom_build_deviatoric_strains(gradients, lift_gradients, strains, lift_strains)
    if (maxval(abs(strains(1,1)%x + 1.0_rp)) > 1.0e-14_rp .or. &
         maxval(abs(strains(2,1)%x)) > 1.0e-14_rp .or. &
         maxval(abs(strains(3,1)%x - 1.0_rp)) > 1.0e-14_rp .or. &
         maxval(abs(lift_strains(1)%x - 1.0_rp)) > 1.0e-14_rp .or. &
         maxval(abs(lift_strains(2)%x)) > 1.0e-14_rp .or. &
         maxval(abs(lift_strains(3)%x + 1.0_rp)) > 1.0e-14_rp .or. &
         maxval(abs(strains(4,1)%x - 1.0_rp)) > 1.0e-14_rp) &
         call neko_error('ROM deviatoric strain builder has an incorrect trace-free result')
    do component = 1, 3
       do direction = 1, 3
          call gradients(component,1,direction)%free()
          call lift_gradients(component,direction)%free()
       end do
    end do
    do component = 1, 6
       call strains(component,1)%free()
       call lift_strains(component)%free()
    end do
  end subroutine check_deviatoric_strain_builder

  subroutine check_urans_closure_assembly()
    integer, parameter :: nq = 5, nmode = 2
    real(kind=rp), parameter :: scalar_metric = 2.4_rp, tolerance = 2.0e-12_rp
    type(vector_t) :: weights, nut, nut_zero, kappa, kappa_zero
    type(vector_t) :: strain_modes(6,nmode), lift_strain(6)
    type(vector_t) :: velocity_gradients(3,nmode,3), lift_velocity_gradients(3,3)
    type(vector_t) :: scalar_gradients(nmode,3), lift_scalar_gradient(3)
    type(matrix_t) :: total_k, velocity_k, scalar_k
    type(vector_t) :: total_lift, velocity_lift, scalar_lift
    real(kind=rp) :: w_data(nq), nut_data(nq), kappa_data(nq)
    real(kind=rp) :: strains(6,nmode,nq), lift_strains(6,nq)
    real(kind=rp) :: raw_velocity_gradients(3,nmode,3,nq)
    real(kind=rp) :: raw_lift_velocity_gradients(3,3,nq)
    real(kind=rp) :: gradients(nmode,3,nq), lift_gradients(3,nq)
    real(kind=xp) :: expected_velocity(nmode,nmode), expected_scalar(nmode,nmode)
    real(kind=xp) :: expected_velocity_lift(nmode), expected_scalar_lift(nmode)
    real(kind=rp) :: error_scale, determinant
    integer :: p, i, j, c, d, ierr, rank_count

    call weights%init(nq); call nut%init(nq); call nut_zero%init(nq)
    call kappa%init(nq); call kappa_zero%init(nq)
    do c = 1, 6
       call lift_strain(c)%init(nq)
       do i = 1, nmode
          call strain_modes(c,i)%init(nq)
       end do
    end do
    do c = 1, 3
       do d = 1, 3
          call lift_velocity_gradients(c,d)%init(nq)
       end do
       do i = 1, nmode
          do d = 1, 3; call velocity_gradients(c,i,d)%init(nq); end do
       end do
    end do
    do i = 1, nmode
       do c = 1, 3
          call scalar_gradients(i,c)%init(nq)
       end do
    end do
    do c = 1, 3; call lift_scalar_gradient(c)%init(nq); end do

    do p = 1, nq
       w_data(p) = 0.8_rp + 0.15_rp*real(p,rp) + 0.07_rp*real(pe_rank,rp)
       nut_data(p) = 0.12_rp + 0.03_rp*real(mod(p+pe_rank,3),rp)
       kappa_data(p) = 0.04_rp + 0.01_rp*real(p+pe_rank,rp)
       do i = 1, nmode
          raw_velocity_gradients(1,i,1,p) = &
               0.031_rp*real(p+i+pe_rank,rp)
          raw_velocity_gradients(2,i,2,p) = &
               -0.014_rp*real(2*p+i,rp)
          raw_velocity_gradients(3,i,3,p) = &
               0.009_rp*real(p+2*i+pe_rank,rp)
          raw_velocity_gradients(1,i,2,p) = 0.008_rp*real(p+i+pe_rank,rp)
          raw_velocity_gradients(2,i,1,p) = -0.003_rp*real(p+2*i,rp)
          raw_velocity_gradients(2,i,3,p) = 0.006_rp*real(p+i,rp)
          raw_velocity_gradients(3,i,2,p) = -0.002_rp*real(2*p+i+pe_rank,rp)
          raw_velocity_gradients(1,i,3,p) = 0.004_rp*real(p+3*i,rp)
          raw_velocity_gradients(3,i,1,p) = 0.001_rp*real(p+i+pe_rank,rp)
          do c = 1, 3
             gradients(i,c,p) = 0.01_rp*real(p+i+2*c+pe_rank,rp)
          end do
          block
            real(kind=rp) :: div
            div = raw_velocity_gradients(1,i,1,p) + &
                 raw_velocity_gradients(2,i,2,p) + raw_velocity_gradients(3,i,3,p)
            strains(1,i,p) = raw_velocity_gradients(1,i,1,p) - div/3.0_rp
            strains(2,i,p) = raw_velocity_gradients(2,i,2,p) - div/3.0_rp
            strains(3,i,p) = raw_velocity_gradients(3,i,3,p) - div/3.0_rp
            strains(4,i,p) = 0.5_rp*(raw_velocity_gradients(1,i,2,p) + &
                 raw_velocity_gradients(2,i,1,p))
            strains(5,i,p) = 0.5_rp*(raw_velocity_gradients(2,i,3,p) + &
                 raw_velocity_gradients(3,i,2,p))
            strains(6,i,p) = 0.5_rp*(raw_velocity_gradients(1,i,3,p) + &
                 raw_velocity_gradients(3,i,1,p))
          end block
       end do
       raw_lift_velocity_gradients(1,1,p) = 0.022_rp*real(p+pe_rank,rp)
       raw_lift_velocity_gradients(2,2,p) = -0.011_rp*real(2*p+pe_rank,rp)
       raw_lift_velocity_gradients(3,3,p) = 0.007_rp*real(p+3+pe_rank,rp)
       raw_lift_velocity_gradients(1,2,p) = 0.005_rp*real(p+1,rp)
       raw_lift_velocity_gradients(2,1,p) = -0.004_rp*real(p+2,rp)
       raw_lift_velocity_gradients(2,3,p) = 0.006_rp*real(p+pe_rank,rp)
       raw_lift_velocity_gradients(3,2,p) = -0.003_rp*real(p+2,rp)
       raw_lift_velocity_gradients(1,3,p) = 0.002_rp*real(p+3,rp)
       raw_lift_velocity_gradients(3,1,p) = 0.004_rp*real(p+pe_rank,rp)
       block
         real(kind=rp) :: div
         div = raw_lift_velocity_gradients(1,1,p) + &
              raw_lift_velocity_gradients(2,2,p) + raw_lift_velocity_gradients(3,3,p)
         lift_strains(1,p) = raw_lift_velocity_gradients(1,1,p) - div/3.0_rp
         lift_strains(2,p) = raw_lift_velocity_gradients(2,2,p) - div/3.0_rp
         lift_strains(3,p) = raw_lift_velocity_gradients(3,3,p) - div/3.0_rp
         lift_strains(4,p) = 0.5_rp*(raw_lift_velocity_gradients(1,2,p) + &
              raw_lift_velocity_gradients(2,1,p))
         lift_strains(5,p) = 0.5_rp*(raw_lift_velocity_gradients(2,3,p) + &
              raw_lift_velocity_gradients(3,2,p))
         lift_strains(6,p) = 0.5_rp*(raw_lift_velocity_gradients(1,3,p) + &
              raw_lift_velocity_gradients(3,1,p))
       end block
       do c = 1, 3
          lift_gradients(c,p) = 0.017_rp*real(p+2*c+pe_rank,rp)
       end do
    end do
    weights%x = w_data; nut%x = nut_data; nut_zero%x = 0.0_rp
    kappa%x = kappa_data; kappa_zero%x = 0.0_rp
    call weights%copy_from(HOST_TO_DEVICE,.true.)
    call nut%copy_from(HOST_TO_DEVICE,.true.)
    call nut_zero%copy_from(HOST_TO_DEVICE,.true.)
    call kappa%copy_from(HOST_TO_DEVICE,.true.)
    call kappa_zero%copy_from(HOST_TO_DEVICE,.true.)
    do c = 1, 3
       do d = 1, 3
          lift_velocity_gradients(c,d)%x = raw_lift_velocity_gradients(c,d,:)
          call lift_velocity_gradients(c,d)%copy_from(HOST_TO_DEVICE,.true.)
          do i = 1, nmode
             velocity_gradients(c,i,d)%x = raw_velocity_gradients(c,i,d,:)
             call velocity_gradients(c,i,d)%copy_from(HOST_TO_DEVICE,.true.)
          end do
       end do
    end do
    call build_deviatoric_strains(velocity_gradients, lift_velocity_gradients, &
         strain_modes, lift_strain)
    do i = 1, nmode
       do c = 1, 3
          scalar_gradients(i,c)%x = gradients(i,c,:)
          call scalar_gradients(i,c)%copy_from(HOST_TO_DEVICE,.true.)
       end do
    end do
    do c = 1, 3
       lift_scalar_gradient(c)%x = lift_gradients(c,:)
       call lift_scalar_gradient(c)%copy_from(HOST_TO_DEVICE,.true.)
    end do

    expected_velocity = 0.0_xp; expected_scalar = 0.0_xp
    expected_velocity_lift = 0.0_xp; expected_scalar_lift = 0.0_xp
    do p = 1, nq
       do i = 1, nmode
          do j = 1, nmode
             expected_velocity(i,j) = expected_velocity(i,j) + &
                  real(w_data(p)*nut_data(p),xp) * &
                  real(2.0_rp*(strains(1,i,p)*strains(1,j,p) + &
                  strains(2,i,p)*strains(2,j,p) + strains(3,i,p)*strains(3,j,p)) + &
                  4.0_rp*(strains(4,i,p)*strains(4,j,p) + &
                  strains(5,i,p)*strains(5,j,p) + strains(6,i,p)*strains(6,j,p)),xp)
             expected_scalar(i,j) = expected_scalar(i,j) + &
                  real(scalar_metric*w_data(p)*kappa_data(p),xp) * &
                  real(sum(gradients(i,:,p)*gradients(j,:,p)),xp)
          end do
          expected_velocity_lift(i) = expected_velocity_lift(i) + &
               real(w_data(p)*nut_data(p),xp) * &
               real(2.0_rp*(strains(1,i,p)*lift_strains(1,p) + &
               strains(2,i,p)*lift_strains(2,p) + strains(3,i,p)*lift_strains(3,p)) + &
               4.0_rp*(strains(4,i,p)*lift_strains(4,p) + &
               strains(5,i,p)*lift_strains(5,p) + strains(6,i,p)*lift_strains(6,p)),xp)
          expected_scalar_lift(i) = expected_scalar_lift(i) + &
               real(scalar_metric*w_data(p)*kappa_data(p),xp) * &
               real(sum(gradients(i,:,p)*lift_gradients(:,p)),xp)
       end do
    end do
    call MPI_COMM_SIZE(NEKO_COMM, rank_count, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, expected_velocity, nmode*nmode, &
         MPI_EXTRA_PRECISION, MPI_SUM, NEKO_COMM, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, expected_scalar, nmode*nmode, &
         MPI_EXTRA_PRECISION, MPI_SUM, NEKO_COMM, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, expected_velocity_lift, nmode, &
         MPI_EXTRA_PRECISION, MPI_SUM, NEKO_COMM, ierr)
    call MPI_Allreduce(MPI_IN_PLACE, expected_scalar_lift, nmode, &
         MPI_EXTRA_PRECISION, MPI_SUM, NEKO_COMM, ierr)

    call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
         total_k, total_lift, kappa, scalar_gradients, lift_scalar_gradient, scalar_metric)
    call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
         velocity_k, velocity_lift)
    call rom_assemble_urans_closure(weights, nut_zero, strain_modes, lift_strain, &
         scalar_k, scalar_lift, kappa, scalar_gradients, lift_scalar_gradient, scalar_metric)
    error_scale = max(1.0_rp, maxval(abs(real(expected_velocity+expected_scalar,rp))))
    if (maxval(abs(total_k%x-real(expected_velocity+expected_scalar,rp))) > &
         tolerance*error_scale) call neko_error('URANS closure direct quadrature K mismatch')
    if (maxval(abs(total_lift%x-real(expected_velocity_lift+expected_scalar_lift,rp))) > &
         tolerance*error_scale) call neko_error('URANS closure direct quadrature lift mismatch')
    if (maxval(abs(velocity_k%x-real(expected_velocity,rp))) > tolerance*error_scale .or. &
         maxval(abs(scalar_k%x-real(expected_scalar,rp))) > tolerance*error_scale) &
         call neko_error('URANS velocity/scalar closure block isolation failed')
    if (maxval(abs(total_k%x-velocity_k%x-scalar_k%x)) > tolerance*error_scale .or. &
         maxval(abs(total_lift%x-velocity_lift%x-scalar_lift%x)) > tolerance*error_scale) &
         call neko_error('URANS closure velocity/scalar additivity failed')
    if (maxval(abs(total_k%x-transpose(total_k%x))) > tolerance*error_scale .or. &
         minval([(total_k%x(i,i),i=1,nmode)]) < -tolerance*error_scale) &
         call neko_error('URANS closure operator symmetry/positivity failed')
    determinant = total_k%x(1,1)*total_k%x(2,2)-total_k%x(1,2)*total_k%x(2,1)
    if (determinant < -tolerance*error_scale**2) &
         call neko_error('URANS closure operator is not positive semidefinite')
    call rom_assemble_urans_closure(weights, nut_zero, strain_modes, lift_strain, &
         velocity_k, velocity_lift, kappa_zero, scalar_gradients, &
         lift_scalar_gradient, scalar_metric)
    if (maxval(abs(velocity_k%x)) > tolerance .or. maxval(abs(velocity_lift%x)) > tolerance) &
         call neko_error('zero URANS closure did not produce zero reduced operators')
    write(*,'(A,1X,I0,A,ES12.4)') 'URANS_ASSEMBLY_MPI_RANKS', rank_count, &
         ' max_error=', max(maxval(abs(total_k%x-real(expected_velocity+expected_scalar,rp))), &
         maxval(abs(total_lift%x-real(expected_velocity_lift+expected_scalar_lift,rp))))

    call weights%free(); call nut%free(); call nut_zero%free()
    call kappa%free(); call kappa_zero%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, nmode; call strain_modes(c,i)%free(); end do
    end do
    do c = 1, 3
       do d = 1, 3
          call lift_velocity_gradients(c,d)%free()
          do i = 1, nmode; call velocity_gradients(c,i,d)%free(); end do
       end do
    end do
    do i = 1, nmode
       do c = 1, 3; call scalar_gradients(i,c)%free(); end do
    end do
    do c = 1, 3; call lift_scalar_gradient(c)%free(); end do
    call total_k%free(); call velocity_k%free(); call scalar_k%free()
    call total_lift%free(); call velocity_lift%free(); call scalar_lift%free()
  end subroutine check_urans_closure_assembly

  subroutine make_closure_data(times, operators, lifts)
    real(kind=rp), intent(out) :: times(:), operators(:,:,:), lifts(:,:)
    times = [0.42_rp, 0.52_rp, 0.60_rp]
    operators(:,:,1) = reshape([0.45_rp,0.04_rp,0.04_rp,0.25_rp],[n,n])
    operators(:,:,2) = reshape([0.50_rp,0.06_rp,0.06_rp,0.32_rp],[n,n])
    operators(:,:,3) = reshape([0.55_rp,0.03_rp,0.03_rp,0.34_rp],[n,n])
    lifts(:,1) = [0.12_rp,-0.07_rp]
    lifts(:,2) = [0.04_rp,0.09_rp]
    lifts(:,3) = [-0.05_rp,0.08_rp]
  end subroutine make_closure_data

  subroutine make_fixed_operators(local_mass, local_linear, local_quadratic)
    type(matrix_t), intent(inout) :: local_mass, local_linear
    type(matrix_t), allocatable, intent(out) :: local_quadratic(:)
    integer :: row
    call local_mass%init(n,n); call local_linear%init(n,n)
    local_mass%x = reshape([1.4_rp,0.15_rp,0.15_rp,1.1_rp],[n,n])
    local_linear%x = reshape([0.08_rp,-0.04_rp,0.03_rp,0.06_rp],[n,n])
    allocate(local_quadratic(n))
    do row = 1, n
       call local_quadratic(row)%init(n,n)
       local_quadratic(row)%x = 0.0_rp
    end do
    local_quadratic(1)%x = reshape([0.010_rp,0.004_rp,0.004_rp,-0.006_rp],[n,n])
    local_quadratic(2)%x = reshape([-0.005_rp,0.003_rp,0.003_rp,0.008_rp],[n,n])
  end subroutine make_fixed_operators

  subroutine parameterized_model(parameter, local_mass, local_linear, local_quadratic, &
       local_constant, local_implicit, local_model)
    real(kind=rp), intent(in) :: parameter
    type(matrix_t), intent(in) :: local_mass, local_linear
    type(matrix_t), intent(in) :: local_quadratic(:)
    type(vector_t), intent(inout) :: local_constant
    type(matrix_t), intent(inout) :: local_implicit
    type(rom_model_t), intent(inout) :: local_model
    local_constant%x = [0.18_rp,-0.13_rp] + parameter * [0.09_rp,-0.06_rp]
    local_implicit%x = reshape([-0.24_rp,0.025_rp,0.015_rp,-0.18_rp],[n,n]) + &
         parameter * reshape([-0.07_rp,0.02_rp,-0.01_rp,0.04_rp],[n,n])
    call local_model%init(local_mass, local_constant, local_linear, local_quadratic, &
         local_implicit)
  end subroutine parameterized_model

  subroutine evaluate(parameter, value)
    real(kind=rp), intent(in) :: parameter
    real(kind=rp), intent(out) :: value
    type(rom_model_t) :: local_model
    type(matrix_t) :: local_states
    type(vector_t) :: local_constant
    type(matrix_t) :: local_implicit
    call local_constant%init(n); call local_implicit%init(n,n)
    call parameterized_model(parameter, mass, linear, quadratic, local_constant, &
         local_implicit, local_model)
    call local_states%init(n,n_steps+1)
    call integrate_model(local_model, initial_state, dt, local_states, closure=closure)
    value = objective_value(local_states)
    call local_model%free(); call local_states%free()
    call local_constant%free(); call local_implicit%free()
  end subroutine evaluate

  subroutine evaluate_initial(start_state, value)
    real(kind=rp), intent(in) :: start_state(:)
    real(kind=rp), intent(out) :: value
    type(rom_model_t) :: local_model
    type(matrix_t) :: local_states, local_implicit
    type(vector_t) :: local_constant, local_initial
    call local_constant%init(n); call local_implicit%init(n,n)
    call local_initial%init(n); local_initial%x = start_state
    call parameterized_model(chi, mass, linear, quadratic, local_constant, &
         local_implicit, local_model)
    call local_states%init(n,n_steps+1)
    call integrate_model(local_model, local_initial, dt, local_states, closure=closure)
    value = objective_value(local_states)
    call local_model%free(); call local_states%free()
    call local_constant%free(); call local_implicit%free(); call local_initial%free()
  end subroutine evaluate_initial

  real(kind=rp) function objective_value(trajectory)
    type(matrix_t), intent(in) :: trajectory
    real(kind=rp) :: q(n,n)
    integer :: k
    objective_value = 0.0_rp
    do k = 1, n_steps
       q = objective_matrix(k)
       objective_value = objective_value + 0.5_rp * dt * &
            dot_product(trajectory%x(:,k), matmul(q, trajectory%x(:,k)))
    end do
    q = objective_matrix(n_steps+1)
    objective_value = objective_value + 0.5_rp * dt * &
         dot_product(trajectory%x(:,n_steps+1), matmul(q, trajectory%x(:,n_steps+1)))
  end function objective_value

  subroutine build_objective_gradients(trajectory, running, terminal)
    type(matrix_t), intent(in) :: trajectory
    type(matrix_t), intent(inout) :: running
    type(vector_t), intent(inout) :: terminal
    integer :: k
    do k = 1, n_steps
       running%x(:,k) = matmul(objective_matrix(k), trajectory%x(:,k))
    end do
    terminal%x = dt * matmul(objective_matrix(n_steps+1), trajectory%x(:,n_steps+1))
  end subroutine build_objective_gradients

  function objective_matrix(knot) result(q)
    integer, intent(in) :: knot
    real(kind=rp) :: q(n,n)
    real(kind=rp) :: scale
    scale = 1.0_rp + 0.08_rp * real(knot-1, kind=rp)
    q = scale * reshape([0.9_rp,0.12_rp,0.12_rp,0.65_rp],[n,n])
  end function objective_matrix

  real(kind=rp) function design_gradient(lambdas, trajectory)
    type(matrix_t), intent(in) :: lambdas, trajectory
    real(kind=rp) :: implicit_direction(n,n), constant_direction(n)
    integer :: k
    implicit_direction = reshape([-0.07_rp,0.02_rp,-0.01_rp,0.04_rp],[n,n])
    constant_direction = [0.09_rp,-0.06_rp]
    design_gradient = 0.0_rp
    do k = 1, n_steps
       design_gradient = design_gradient + dt * dot_product(lambdas%x(:,k), &
            matmul(implicit_direction, trajectory%x(:,k+1)) + constant_direction)
    end do
  end function design_gradient


  subroutine build_deviatoric_strains(velocity_gradients, lift_gradients, &
       strain_modes, lift_strain)
    type(vector_t), intent(in) :: velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(inout) :: strain_modes(:, :), lift_strain(:)
    integer :: mode, n_modes, k
    real(kind=rp) :: divergence
    call rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)
    n_modes = size(velocity_gradients,2)
    do mode = 1, n_modes
       do k = 1, strain_modes(1,mode)%size()
          divergence = velocity_gradients(1,mode,1)%x(k) + &
               velocity_gradients(2,mode,2)%x(k) + velocity_gradients(3,mode,3)%x(k)
          strain_modes(1,mode)%x(k) = strain_modes(1,mode)%x(k) - divergence/3.0_rp
          strain_modes(2,mode)%x(k) = strain_modes(2,mode)%x(k) - divergence/3.0_rp
          strain_modes(3,mode)%x(k) = strain_modes(3,mode)%x(k) - divergence/3.0_rp
       end do
       call strain_modes(1,mode)%copy_from(HOST_TO_DEVICE,.true.)
       call strain_modes(2,mode)%copy_from(HOST_TO_DEVICE,.true.)
       call strain_modes(3,mode)%copy_from(HOST_TO_DEVICE,.true.)
    end do
    do k = 1, lift_strain(1)%size()
       divergence = lift_gradients(1,1)%x(k) + lift_gradients(2,2)%x(k) + lift_gradients(3,3)%x(k)
       lift_strain(1)%x(k) = lift_strain(1)%x(k) - divergence/3.0_rp
       lift_strain(2)%x(k) = lift_strain(2)%x(k) - divergence/3.0_rp
       lift_strain(3)%x(k) = lift_strain(3)%x(k) - divergence/3.0_rp
    end do
    do k = 1, 3
       call lift_strain(k)%copy_from(HOST_TO_DEVICE,.true.)
    end do
  end subroutine build_deviatoric_strains

  subroutine integrate_model(local_model, initial_state, timestep, output_states, &
       closure, success, state_limit)
    type(rom_model_t), intent(inout) :: local_model
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: timestep
    type(matrix_t), intent(inout) :: output_states
    type(rom_urans_closure_t), intent(in), optional :: closure
    logical, intent(out), optional :: success
    real(kind=rp), intent(in), optional :: state_limit
    type(rom_bdf1_integrator_t) :: integrator
    type(rom_trajectory_t) :: trajectory
    integer :: steps
    steps = output_states%get_ncols()-1
    call trajectory%init(output_states%get_nrows(), steps, local_model%get_revision(), &
         0_i8, 0.0_rp, timestep)
    if (present(closure)) then
       call integrator%forward(local_model, initial_state, timestep, trajectory, &
            closure=closure, success=success, state_limit=state_limit)
    else
       call integrator%forward(local_model, initial_state, timestep, trajectory, &
            success=success, state_limit=state_limit)
    end if
    output_states%x = trajectory%states%x
    call trajectory%free()
    call integrator%free()
  end subroutine integrate_model

end program rom_timevarying_closure_bdf1_diagnostic
