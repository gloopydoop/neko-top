!> Regression for general reduced mass matrices in an unmodified dictionary.
!!
!! The same physical four-dimensional subspace is represented by (i) an
!! orthonormal basis Q and (ii) E=[V,A], where V and A are each internally
!! orthonormal but have nonzero cross overlap. The BDF1 trajectories,
!! objective, and exact discrete-adjoint parameter derivative must agree
!! after mapping both coefficient histories to physical fields.
program rom_nonorthogonal_dictionary_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, dp, i8
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_model, only: rom_model_t
  use rom_basis, only: rom_basis_t
  use rom_adjoint, only: rom_adjoint_bdf1
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_sensitivity, only: rom_adaptive_bdf1_moments_t, &
       rom_sensitivity_adaptive_bdf1_moments, &
       rom_sensitivity_accumulate_bdf1_linear_mode_cotangents, &
       rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents, &
       rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents, &
       rom_sensitivity_accumulate_initial_projection_cotangents, &
       rom_sensitivity_accumulate_bdf1_implicit_residual_cotangents
  use objective, only: objective_rom_definition_t
  use rom_objective_components, only: rom_viscous_objective_t, &
       rom_brinkman_objective_t
  use rom_lift, only: rom_lift_t
  use utils, only: neko_error
  implicit none

  integer, parameter :: n = 4, n_steps = 7
  real(kind=rp), parameter :: dt = 0.035_rp, p0 = 0.37_rp, eps = 2.0e-6_rp
  real(kind=rp), parameter :: tol = 2.0e-10_rp
  type(matrix_t) :: v, a, e, cross, gram, rfac, q
  type(matrix_t) :: qstates, estates, qadj, eadj
  real(kind=rp) :: trajectory_error, objective_error, sensitivity_error
  real(kind=rp) :: qobjective, eobjective, qsensitivity, esensitivity
  real(kind=rp) :: qplus, qminus, eplus, eminus, finite_difference, efd, fd_error
  real(kind=rp) :: unused_sensitivity
  type(matrix_t) :: scratch_states, scratch_adjoint
  type(rom_basis_t) :: metric_basis, shared_basis
  type(matrix_t) :: basis_trial_metric, basis_test_metric, basis_cross_metric
  type(vector_t) :: basis_weights
  real(kind=rp), parameter :: metric(n) = [0.8_rp,1.3_rp,1.1_rp,1.7_rp]
  integer :: i, k

  call neko_init()
  block
    type(matrix_t) :: moments_states, moments_lambda
    type(rom_adaptive_bdf1_moments_t) :: moments
    call moments_states%init(1,3); call moments_lambda%init(1,2)
    moments_states%x(1,:) = [2.0_rp,3.0_rp,4.0_rp]
    moments_lambda%x(1,:) = [0.5_rp,-1.0_rp]
    call rom_sensitivity_adaptive_bdf1_moments(moments_states, &
         moments_lambda,2,moments)
    call rom_sensitivity_adaptive_bdf1_moments(moments_states, &
         moments_lambda,2,moments)
    if (abs(moments%mass(1,1)+0.5_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(moments%lambda(1)+0.5_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(moments%old_state(1,1)+2.0_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(moments%new_state(1,1)+2.5_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(moments%quadratic(1,1,1)+7.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('adaptive BDF1 sensitivity moments changed their contractions')
    call moments_states%free(); call moments_lambda%free()
  end block
  block
    type(rom_basis_t) :: sensitivity_basis
    type(rom_lift_t) :: sensitivity_lift
    type(rom_adaptive_bdf1_moments_t) :: moments
    type(vector_t) :: mode_value(3,1), mode_gradient(3,1,3), product
    integer :: c, d
    allocate(sensitivity_basis%velocity_modes(3,1), &
         sensitivity_basis%velocity_gradients(3,1,3))
    do c = 1,3
       call sensitivity_basis%velocity_modes(c,1)%init(1)
       sensitivity_basis%velocity_modes(c,1)%x = real(c,rp)
       do d = 1,3
          call sensitivity_basis%velocity_gradients(c,1,d)%init(1)
          sensitivity_basis%velocity_gradients(c,1,d)%x = 0.0_rp
          call mode_gradient(c,1,d)%init(1); mode_gradient(c,1,d)%x = 0.0_rp
          call sensitivity_lift%gradient_vectors(c,d)%init(1)
          sensitivity_lift%gradient_vectors(c,d)%x = 0.0_rp
       end do
       call mode_value(c,1)%init(1); mode_value(c,1)%x = 0.0_rp
       call sensitivity_lift%velocity_vectors(c)%init(1)
       sensitivity_lift%velocity_vectors(c)%x = 0.0_rp
    end do
    call product%init(1)
    allocate(moments%mass(1,1),moments%lambda(1),moments%old_state(1,1))
    moments%mass = 2.0_rp; moments%lambda = 0.0_rp; moments%old_state = 0.0_rp
    call rom_sensitivity_accumulate_bdf1_linear_mode_cotangents( &
         sensitivity_basis,sensitivity_lift,moments,0.1_rp,0.3_rp, &
         mode_value,mode_gradient,product)
    do c = 1,3
       if (abs(mode_value(c,1)%x(1)+4.0_rp*real(c,rp)) > &
            10.0_rp*epsilon(1.0_rp)) &
            call neko_error('BDF1 mode mass cotangent changed trial/test occurrences')
    end do
    do c = 1,3
       call sensitivity_basis%velocity_modes(c,1)%free()
       call sensitivity_lift%velocity_vectors(c)%free()
       call mode_value(c,1)%free()
       do d = 1,3
          call sensitivity_basis%velocity_gradients(c,1,d)%free()
          call sensitivity_lift%gradient_vectors(c,d)%free()
          call mode_gradient(c,1,d)%free()
       end do
    end do
    deallocate(sensitivity_basis%velocity_modes, &
         sensitivity_basis%velocity_gradients)
    call product%free()
  end block
  call build_dictionary()
  call check_family_and_cross_gram()
  call check_basis_owned_metrics()
  call check_quadratic_mode_cotangents()
  call build_coordinate_map()

  call evaluate_and_sensitivity(.false., p0, qobjective, qstates, qsensitivity, qadj)
  call evaluate_and_sensitivity(.true., p0, eobjective, estates, esensitivity, eadj)
  ! evaluate_and_sensitivity returns both histories in the orthonormal
  ! coordinates, so the E history has already been mapped through R.
  trajectory_error = maxval(abs(qstates%x - estates%x)) / &
       max(1.0_rp, maxval(abs(qstates%x)))
  objective_error = abs(qobjective-eobjective) / max(1.0_rp,abs(qobjective))
  sensitivity_error = abs(qsensitivity-esensitivity) / max(1.0_rp,abs(qsensitivity))
  call evaluate_and_sensitivity(.false., p0+eps, qplus, scratch_states, &
       unused_sensitivity, scratch_adjoint)
  call scratch_states%free(); call scratch_adjoint%free()
  call evaluate_and_sensitivity(.false., p0-eps, qminus, scratch_states, &
       unused_sensitivity, scratch_adjoint)
  call scratch_states%free(); call scratch_adjoint%free()
  finite_difference=(qplus-qminus)/(2.0_rp*eps)
  call evaluate_and_sensitivity(.true., p0+eps, eplus, scratch_states, &
       unused_sensitivity, scratch_adjoint)
  call scratch_states%free(); call scratch_adjoint%free()
  call evaluate_and_sensitivity(.true., p0-eps, eminus, scratch_states, &
       unused_sensitivity, scratch_adjoint)
  call scratch_states%free(); call scratch_adjoint%free()
  efd=(eplus-eminus)/(2.0_rp*eps)
  fd_error=max(abs(finite_difference-qsensitivity)/max(1.0_rp,abs(finite_difference)), &
       abs(efd-esensitivity)/max(1.0_rp,abs(efd)))
  write(*,'(A,ES12.4)') 'nonorthogonal physical trajectory relative error = ', trajectory_error
  write(*,'(A,ES12.4)') 'nonorthogonal objective relative error = ', objective_error
  write(*,'(A,ES12.4)') 'nonorthogonal exact sensitivity relative error = ', sensitivity_error
  write(*,'(A,ES12.4)') 'max coordinate BDF1 sensitivity FD relative error = ', fd_error
  write(*,'(A,3(ES16.8,1X))') 'Q sensitivity / FD / E sensitivity = ', &
       qsensitivity, finite_difference, esensitivity
  if (max(trajectory_error,objective_error,sensitivity_error,fd_error) > tol) &
       call neko_error('nonorthogonal dictionary coordinate-invariance gate failed')

  call qstates%free(); call estates%free(); call qadj%free(); call eadj%free()
  call v%free(); call a%free(); call e%free(); call cross%free(); call gram%free()
  call rfac%free(); call q%free()
  call neko_finalize()

contains

  subroutine check_quadratic_mode_cotangents()
    integer, parameter :: n_local = 2
    type(rom_basis_t) :: basis
    type(rom_lift_t) :: lift
    type(rom_adaptive_bdf1_moments_t) :: moments
    type(rom_viscous_objective_t) :: viscous_objective
    type(rom_brinkman_objective_t) :: brinkman_objective
    type(objective_rom_definition_t) :: objective_definition
    type(matrix_t) :: viscous_states, brinkman_states
    type(vector_t) :: values(3,1), gradients(3,1,3), product, product_two
    type(vector_t) :: viscous_only_values(3,1), viscous_only_gradients(3,1,3)
    type(vector_t) :: brinkman_only_values(3,1)
    type(vector_t) :: initial_homogeneous(3), initial_state, initial_cotangent
    type(vector_t) :: chi, viscous_mask, brinkman_mask
    real(kind=rp) :: expected_values(3,n_local), expected_gradients(3,3,n_local)
    real(kind=rp) :: viscous_first(1), viscous_second(1,1)
    real(kind=rp) :: brinkman_first(1), brinkman_second(1,1)
    real(kind=rp) :: direction_mode_gradient(3,3,n_local), spatial_weights(n_local)
    real(kind=rp) :: direction_mode_value(3,n_local)
    real(kind=rp) :: cotangent_pairing, objective_plus, objective_minus
    real(kind=rp) :: brinkman_pairing, brinkman_plus, brinkman_minus
    real(kind=rp) :: viscous_fd, brinkman_fd
    real(kind=rp) :: epsilon_fd, perturbed_gradient_plus, perturbed_gradient_minus
    real(kind=rp), parameter :: local_dt = 0.25_rp, scalar_weight = 1.7_rp
    integer :: c, d, p

    allocate(basis%velocity_modes(3,1),basis%velocity_gradients(3,1,3), &
         basis%scalar_modes(1),basis%scalar_gradients(1,3))
    do c = 1,3
       call basis%velocity_modes(c,1)%init(n_local)
       basis%velocity_modes(c,1)%x = real(c,rp)*[1.0_rp,0.5_rp]
       call values(c,1)%init(n_local); values(c,1)%x = 0.0_rp
       do d = 1,3
          call basis%velocity_gradients(c,1,d)%init(n_local)
          basis%velocity_gradients(c,1,d)%x = real(c+d,rp)*[0.4_rp,0.8_rp]
          call gradients(c,1,d)%init(n_local); gradients(c,1,d)%x = 0.0_rp
          call lift%scalar_gradient_vectors(d)%init(n_local)
          call lift%gradient_vectors(c,d)%init(n_local)
          lift%gradient_vectors(c,d)%x = real(c+d,rp)*[0.15_rp,0.35_rp]
       end do
    end do
    call basis%scalar_modes(1)%init(n_local)
    basis%scalar_modes(1)%x = [0.3_rp,0.7_rp]
    do d = 1,3
       call basis%scalar_gradients(1,d)%init(n_local)
       basis%scalar_gradients(1,d)%x = real(d,rp)*[0.2_rp,0.6_rp]
       lift%scalar_gradient_vectors(d)%x = real(d,rp)*[0.5_rp,0.25_rp]
       call initial_homogeneous(d)%init(n_local)
       initial_homogeneous(d)%x = real(d,rp)*[0.3_rp,0.9_rp]
       call lift%velocity_vectors(d)%init(n_local)
       lift%velocity_vectors(d)%x = real(d,rp)*[0.4_rp,0.2_rp]
    end do
    call chi%init(n_local); chi%x = [0.8_rp,0.6_rp]
    call viscous_mask%init(n_local); viscous_mask%x = [1.0_rp,0.5_rp]
    call brinkman_mask%init(n_local); brinkman_mask%x = [0.25_rp,1.0_rp]
    call initial_state%init(1); initial_state%x(1) = 0.7_rp
    call initial_cotangent%init(1); initial_cotangent%x(1) = 0.8_rp
    allocate(moments%quadratic(1,1,1),moments%old_state(1,1), &
         moments%new_state(1,1),moments%lambda(1))
    moments%quadratic = 2.0_rp; moments%old_state = 3.0_rp
    moments%new_state = 1.2_rp; moments%lambda = 0.6_rp
    viscous_first = 0.4_rp; viscous_second = 0.2_rp
    brinkman_first = 0.3_rp; brinkman_second = 0.5_rp
    objective_definition%supported = .true.
    objective_definition%weight = 2.0_rp
    objective_definition%start_time = 0.0_dp
    objective_definition%end_time = 2.0_dp
    objective_definition%kind = 'viscous_dissipation'
    call viscous_objective%initialize(objective_definition)
    call viscous_objective%set_prepared_mask(viscous_mask,1.0_rp)
    objective_definition%kind = 'brinkman_dissipation'
    call brinkman_objective%initialize(objective_definition)
    call brinkman_objective%set_prepared_mask(brinkman_mask,1.0_rp)
    call viscous_states%init(1,3); call brinkman_states%init(1,3)
    viscous_states%x = reshape([0.0_rp, &
         0.5_rp*(viscous_first(1)+sqrt(2.0_rp*viscous_second(1,1)- &
         viscous_first(1)**2)), &
         0.5_rp*(viscous_first(1)-sqrt(2.0_rp*viscous_second(1,1)- &
         viscous_first(1)**2))],[1,3])
    brinkman_states%x = reshape([0.0_rp, &
         0.5_rp*(brinkman_first(1)+sqrt(2.0_rp*brinkman_second(1,1)- &
         brinkman_first(1)**2)), &
         0.5_rp*(brinkman_first(1)-sqrt(2.0_rp*brinkman_second(1,1)- &
         brinkman_first(1)**2))],[1,3])
    call viscous_objective%prepare_basis_cotangents( &
         viscous_states,0.0_rp,1.0_rp,2,1.0_rp)
    call brinkman_objective%prepare_basis_cotangents( &
         brinkman_states,0.0_rp,1.0_rp,2,1.0_rp)
    call product%init(n_local); call product_two%init(n_local)
    spatial_weights = [0.5_rp,1.0_rp]
    epsilon_fd = 1.0e-6_rp
    direction_mode_gradient = 0.0_rp
    do c = 1,3
       do p = 1,n_local
          direction_mode_value(c,p) = 0.11_rp*real(2*c+p,rp)
       end do
       do d = 1,3
          do p = 1,n_local
             direction_mode_gradient(c,d,p) = 0.13_rp*real(c+2*d+p,rp)
          end do
          call viscous_only_values(c,1)%init(n_local)
          viscous_only_values(c,1)%x = 0.0_rp
          call viscous_only_gradients(c,1,d)%init(n_local)
          viscous_only_gradients(c,1,d)%x = 0.0_rp
       end do
    end do
    call viscous_objective%accumulate_basis_cotangent(basis,lift,chi, &
         viscous_only_values,viscous_only_gradients,product,product_two)
    cotangent_pairing = 0.0_rp
    do c = 1,3
       do d = 1,3
          do p = 1,n_local
             cotangent_pairing = cotangent_pairing + spatial_weights(p)* &
                  viscous_only_gradients(c,1,d)%x(p)*direction_mode_gradient(c,d,p)
          end do
       end do
    end do
    objective_plus = 0.0_rp; objective_minus = 0.0_rp
    do p = 1,2
       do c = 1,3
          do d = 1,3
             do k = 1,n_local
                perturbed_gradient_plus = lift%gradient_vectors(c,d)%x(k) + &
                     (basis%velocity_gradients(c,1,d)%x(k) + &
                     epsilon_fd*direction_mode_gradient(c,d,k))* &
                     viscous_states%x(1,p+1)
                perturbed_gradient_minus = lift%gradient_vectors(c,d)%x(k) + &
                     (basis%velocity_gradients(c,1,d)%x(k) - &
                     epsilon_fd*direction_mode_gradient(c,d,k))* &
                     viscous_states%x(1,p+1)
                objective_plus = objective_plus + 0.5_rp*spatial_weights(k)* &
                     viscous_mask%x(k)*perturbed_gradient_plus**2
                objective_minus = objective_minus + 0.5_rp*spatial_weights(k)* &
                     viscous_mask%x(k)*perturbed_gradient_minus**2
             end do
          end do
       end do
    end do
    ! dt/window normalization and objective weight are one here: dt=1,
    ! window measure=2, weight=2. Check the adapter's basis cotangent against
    ! a direct perturbation of its physical gradient argument.
    viscous_fd = (objective_plus-objective_minus)/(2.0_rp*epsilon_fd)
    write(*,'(A,2ES24.16)') 'viscous objective mode cotangent / FD = ', &
         cotangent_pairing,viscous_fd
    if (abs(viscous_fd - &
         cotangent_pairing) > 2.0e-8_rp*max(1.0_rp,abs(cotangent_pairing))) &
         call neko_error('viscous objective basis cotangent failed directional FD')
    do c = 1,3
       call brinkman_only_values(c,1)%init(n_local)
       brinkman_only_values(c,1)%x = 0.0_rp
    end do
    call brinkman_objective%accumulate_basis_cotangent(basis,lift,chi, &
         brinkman_only_values,viscous_only_gradients,product,product_two)
    brinkman_pairing = 0.0_rp
    do c = 1,3
       do p = 1,n_local
          brinkman_pairing = brinkman_pairing + spatial_weights(p)* &
               brinkman_only_values(c,1)%x(p)*direction_mode_value(c,p)
       end do
    end do
    brinkman_plus = 0.0_rp; brinkman_minus = 0.0_rp
    do p = 1,2
       do c = 1,3
          do k = 1,n_local
             perturbed_gradient_plus = lift%velocity_vectors(c)%x(k) + &
                  (basis%velocity_modes(c,1)%x(k) + &
                  epsilon_fd*direction_mode_value(c,k))* &
                  brinkman_states%x(1,p+1)
             perturbed_gradient_minus = lift%velocity_vectors(c)%x(k) + &
                  (basis%velocity_modes(c,1)%x(k) - &
                  epsilon_fd*direction_mode_value(c,k))* &
                  brinkman_states%x(1,p+1)
             brinkman_plus = brinkman_plus + 0.5_rp*spatial_weights(k)* &
                  brinkman_mask%x(k)*chi%x(k)*perturbed_gradient_plus**2
             brinkman_minus = brinkman_minus + 0.5_rp*spatial_weights(k)* &
                  brinkman_mask%x(k)*chi%x(k)*perturbed_gradient_minus**2
          end do
       end do
    end do
    brinkman_fd = (brinkman_plus-brinkman_minus)/(2.0_rp*epsilon_fd)
    write(*,'(A,2ES24.16)') 'Brinkman objective mode cotangent / FD = ', &
         brinkman_pairing,brinkman_fd
    if (abs(brinkman_fd - &
         brinkman_pairing) > 2.0e-8_rp*max(1.0_rp,abs(brinkman_pairing))) &
         call neko_error('Brinkman objective basis cotangent failed directional FD')
    call rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents( &
         basis,moments,local_dt,values,gradients,product)
    expected_values = 0.0_rp; expected_gradients = 0.0_rp
    do c = 1,3
       do d = 1,3
          do p = 1,n_local
             expected_values(c,p) = expected_values(c,p)-local_dt*2.0_rp* &
                  basis%velocity_modes(d,1)%x(p)*basis%velocity_gradients(c,1,d)%x(p)
             expected_values(d,p) = expected_values(d,p)-local_dt*2.0_rp* &
                  basis%velocity_modes(c,1)%x(p)*basis%velocity_gradients(c,1,d)%x(p)
             expected_gradients(c,d,p) = expected_gradients(c,d,p)-local_dt*2.0_rp* &
                  basis%velocity_modes(c,1)%x(p)*basis%velocity_modes(d,1)%x(p)
          end do
       end do
    end do
    call rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents( &
         basis,lift,moments,local_dt,scalar_weight,values,product)
    do d = 1,3
       do p = 1,n_local
          expected_values(d,p) = expected_values(d,p)-local_dt*scalar_weight*( &
               3.0_rp*basis%scalar_modes(1)%x(p)*lift%scalar_gradient_vectors(d)%x(p)+ &
               2.0_rp*basis%scalar_modes(1)%x(p)*basis%scalar_gradients(1,d)%x(p))
       end do
    end do
    call rom_sensitivity_accumulate_initial_projection_cotangents( &
         basis,initial_state,initial_homogeneous,initial_cotangent,values)
    do c = 1,3
       do p = 1,n_local
          expected_values(c,p) = expected_values(c,p)+0.8_rp* &
               initial_homogeneous(c)%x(p)-2.0_rp*0.8_rp*0.7_rp* &
               basis%velocity_modes(c,1)%x(p)
       end do
    end do
    do c = 1,3
       do d = 1,3
          do p = 1,n_local
             expected_gradients(c,d,p) = expected_gradients(c,d,p)- &
                  2.0_rp*local_dt*0.9_rp*1.2_rp* &
                  basis%velocity_gradients(c,1,d)%x(p)+ &
                  viscous_mask%x(p)*(0.4_rp*lift%gradient_vectors(c,d)%x(p)+ &
                  0.2_rp*basis%velocity_gradients(c,1,d)%x(p))
          end do
       end do
       do p = 1,n_local
          expected_values(c,p) = expected_values(c,p)- &
               2.0_rp*local_dt*1.2_rp*chi%x(p)*basis%velocity_modes(c,1)%x(p)- &
               local_dt*0.6_rp*chi%x(p)*lift%velocity_vectors(c)%x(p)+ &
               chi%x(p)*brinkman_mask%x(p)*(0.3_rp*lift%velocity_vectors(c)%x(p)+ &
               0.5_rp*basis%velocity_modes(c,1)%x(p))
       end do
    end do
    call rom_sensitivity_accumulate_bdf1_implicit_residual_cotangents( &
         basis,lift,moments,local_dt,0.9_rp,chi,values,gradients,product)
    call viscous_objective%accumulate_basis_cotangent(basis,lift,chi, &
         values,gradients,product,product_two)
    call brinkman_objective%accumulate_basis_cotangent(basis,lift,chi, &
         values,gradients,product,product_two)
    do c = 1,3
       if (maxval(abs(values(c,1)%x-expected_values(c,:))) > tol) &
            call neko_error('BDF1 velocity/scalar quadratic mode cotangent changed')
       do d = 1,3
          if (maxval(abs(gradients(c,1,d)%x-expected_gradients(c,d,:))) > tol) &
               call neko_error('BDF1 velocity quadratic gradient cotangent changed')
       end do
    end do
    call product%free(); call product_two%free()
    call viscous_objective%free(); call brinkman_objective%free()
    call viscous_states%free(); call brinkman_states%free()
    do c = 1,3
       call basis%velocity_modes(c,1)%free(); call values(c,1)%free()
       call viscous_only_values(c,1)%free()
       call brinkman_only_values(c,1)%free()
       call lift%velocity_vectors(c)%free()
       do d = 1,3
          call basis%velocity_gradients(c,1,d)%free()
          call gradients(c,1,d)%free()
          call viscous_only_gradients(c,1,d)%free()
          call lift%gradient_vectors(c,d)%free()
       end do
    end do
    do d = 1,3
       call basis%scalar_gradients(1,d)%free()
       call lift%scalar_gradient_vectors(d)%free()
       call initial_homogeneous(d)%free()
    end do
    call initial_state%free(); call initial_cotangent%free()
    call basis%scalar_modes(1)%free()
    deallocate(basis%velocity_modes,basis%velocity_gradients, &
         basis%scalar_modes,basis%scalar_gradients)
  end subroutine check_quadratic_mode_cotangents

  subroutine build_dictionary()
    integer :: j
    real(kind=rp) :: c, weighted_e(n,4)
    c = 0.35_rp
    call v%init(n,2); call a%init(n,2); call e%init(n,4)
    call cross%init(2,2); call gram%init(4,4)
    v%x = 0.0_rp; a%x = 0.0_rp
    do j=1,2
       v%x(j,j)=1.0_rp/sqrt(metric(j))
       a%x(j,j)=c/sqrt(metric(j))
       a%x(j+2,j)=sqrt(1.0_rp-c*c)/sqrt(metric(j+2))
    end do
    e%x(:,1:2)=v%x; e%x(:,3:4)=a%x
    cross%x=matmul(transpose(v%x),spread(metric,2,2)*a%x)
    weighted_e=spread(metric,2,4)*e%x
    gram%x=matmul(transpose(e%x),weighted_e)
    ! Explicit family maps and active dimensions for the required selectors:
    ! F:F -> [1:2],[1:2]; F:A -> [1:2],[3:4]; F:E -> [1:2],[1:4];
    ! E:E -> [1:4],[1:4]. Every selected Gram matrix is full rank here.
    call require_rank2(v%x, 'F family')
    call require_rank2(a%x, 'A family')
    call require_rank2(e%x(:,1:2), 'F:F active mass')
    call require_rank2(e%x(:,3:4), 'F:A adjoint active mass')
    call require_rank2(e%x, 'F:E/E:E active mass')
  end subroutine build_dictionary

  subroutine check_family_and_cross_gram()
    real(kind=rp) :: err
    err=maxval(abs(matmul(transpose(v%x),spread(metric,2,2)*v%x)-identity(2)))
    if(err>tol) call neko_error('forward family is not internally orthonormal')
    err=maxval(abs(matmul(transpose(a%x),spread(metric,2,2)*a%x)-identity(2)))
    if(err>tol) call neko_error('adjoint family is not internally orthonormal')
    if(maxval(abs(cross%x)) < 0.1_rp) call neko_error('cross-family overlap was lost')
    if(abs(cross%x(1,1)*cross%x(2,2)-cross%x(1,2)*cross%x(2,1))<1.0e-12_rp) &
         call neko_error('F:A selected cross mass is rank deficient')
    if(maxval(abs(gram%x(1:2,3:4)-cross%x))>tol) &
         call neko_error('general reduced mass omitted the V^T M A block')
    if(maxval(abs(gram%x(3:4,1:2)-transpose(cross%x)))>tol) &
         call neko_error('general reduced mass omitted the A^T M V block')
  end subroutine check_family_and_cross_gram

  subroutine check_basis_owned_metrics()
    integer :: component, mode
    real(kind=rp) :: selected_rows(n)
    real(kind=rp) :: selected_matrix(3*n,1), selected_test_matrix(3*n,1)
    real(kind=rp) :: packed_enriched(3*n,4), packed_forward(3*n,2), &
         packed_adjoint(3*n,2), expected_overlap(4,2)
    real(kind=rp) :: packed_modes(3*n,2)
    real(kind=rp) :: test_dictionary_rows(3*n)
    type(vector_t) :: reconstruction, zero_lift(3)
    real(kind=rp) :: coefficients(2)
    allocate(metric_basis%velocity_modes(3,2), &
         metric_basis%test_velocity_modes(3,2))
    do mode = 1, 2
       do component = 1, 3
          call metric_basis%velocity_modes(component,mode)%init(n)
          call metric_basis%test_velocity_modes(component,mode)%init(n)
          if (component == 1) then
             metric_basis%velocity_modes(component,mode)%x = v%x(:,mode)
             metric_basis%test_velocity_modes(component,mode)%x = a%x(:,mode)
          else
             metric_basis%velocity_modes(component,mode)%x = 0.0_rp
             metric_basis%test_velocity_modes(component,mode)%x = 0.0_rp
          end if
       end do
    end do
    packed_modes = 0.0_rp
    call metric_basis%set_mode_representations(packed_modes,packed_modes,3,.true.)
    call basis_weights%init(n)
    basis_weights%x = metric
    call metric_basis%assemble_trial_metric(basis_weights,basis_trial_metric)
    call metric_basis%assemble_test_metric(basis_weights,basis_test_metric)
    call metric_basis%assemble_trial_test_metric(basis_weights,basis_cross_metric)
    if (maxval(abs(basis_trial_metric%x-identity(2))) > tol .or. &
         maxval(abs(basis_test_metric%x-identity(2))) > tol .or. &
         maxval(abs(basis_cross_metric%x-cross%x)) > tol) &
         call neko_error('basis-owned trial/test/cross metric changed the nonorthogonal dictionary')
    packed_modes = 0.0_rp
    packed_modes(1:n,:) = v%x
    if (.not. metric_basis%family_is_mass_orthonormal(packed_modes,n, &
         metric,1.0_rp,tol)) call neko_error( &
         'basis-owned weighted family metric rejected an orthonormal forward family')
    packed_modes(1:n,:) = a%x
    if (.not. metric_basis%family_is_mass_orthonormal(packed_modes,n, &
         metric,1.0_rp,tol)) call neko_error( &
         'basis-owned weighted family metric rejected an orthonormal adjoint family')
    packed_enriched = 0.0_rp; packed_forward = 0.0_rp; packed_adjoint = 0.0_rp
    packed_enriched(1:n,:) = e%x
    packed_forward(1:n,:) = v%x
    packed_adjoint(1:n,:) = a%x
    call metric_basis%compute_pod_overlaps(packed_enriched,packed_forward, &
         packed_adjoint,n,3,metric,1.0_rp)
    expected_overlap = matmul(transpose(e%x),spread(metric,2,2)*v%x)
    if (maxval(abs(metric_basis%pod_overlap_forward-expected_overlap)) > tol) &
         call neko_error('basis-owned enriched/forward metric overlap changed')
    expected_overlap = matmul(transpose(e%x),spread(metric,2,2)*a%x)
    if (maxval(abs(metric_basis%pod_overlap_adjoint-expected_overlap)) > tol) &
         call neko_error('basis-owned enriched/adjoint metric overlap changed')
    coefficients = [0.35_rp, -0.6_rp]
    call reconstruction%init(n)
    do component = 1, 3
       call zero_lift(component)%init(n)
    end do
    call metric_basis%reconstruct_velocity(coefficients, 1, reconstruction, &
         zero_lift, .false.)
    if (maxval(abs(reconstruction%x - &
         v%x(:,1)*coefficients(1) - v%x(:,2)*coefficients(2))) > tol) &
         call neko_error('basis-owned trial velocity reconstruction changed')
    call metric_basis%reconstruct_velocity(coefficients, 1, reconstruction, &
         zero_lift, .false., .true.)
    if (maxval(abs(reconstruction%x - &
         a%x(:,1)*coefficients(1) - a%x(:,2)*coefficients(2))) > tol) &
         call neko_error('basis-owned test velocity reconstruction changed')
    call reconstruction%free()
    do component = 1, 3
       call zero_lift(component)%free()
    end do
    call metric_basis%free_working_velocity()

  ! Exercise equal-space role selection and single-owner cleanup. The
  ! production assembler establishes this alias for same-rank CPU Galerkin
  ! bases; independent Petrov data above remains separately owned.
  allocate(shared_basis%velocity_modes(3,1))
  allocate(shared_basis%velocity_gradients(3,1,3))
  do i = 1, 3
     call shared_basis%velocity_modes(i,1)%init(n)
     do k = 1, 3
        call shared_basis%velocity_gradients(i,1,k)%init(n)
     end do
  end do
  shared_basis%test_velocity_modes => shared_basis%velocity_modes
  shared_basis%test_velocity_gradients => shared_basis%velocity_gradients
  if (.not. associated(shared_basis%test_velocity_modes, &
       shared_basis%velocity_modes)) call neko_error( &
       'equal-space test role did not select trial vector storage')
  if (.not. associated(shared_basis%test_velocity_gradients, &
       shared_basis%velocity_gradients)) call neko_error( &
       'equal-space test role did not select trial gradient storage')
  call shared_basis%free_working_velocity()
  if (associated(shared_basis%velocity_modes) .or. &
       associated(shared_basis%test_velocity_modes) .or. &
       associated(shared_basis%velocity_gradients) .or. &
       associated(shared_basis%test_velocity_gradients)) call neko_error( &
       'shared equal-space basis storage was not released once')
  ! Equal E:E representations select the trial matrix by owner metadata and
  ! allocate no second spatial test matrix.
  selected_matrix(:,1) = [(real(i,rp),i=1,3*n)]
  call shared_basis%set_mode_representations(selected_matrix,selected_matrix,3,.true.)
  call shared_basis%copy_test_rows(1,1,n,selected_rows)
  call shared_basis%copy_trial_rows(1,1,n,test_dictionary_rows(1:n))
  if (maxval(abs(selected_rows-test_dictionary_rows(1:n))) > tol .or. &
       shared_basis%owns_test_dictionary_storage()) call neko_error( &
       'equal-space test matrix did not resolve through its trial storage owner')
  selected_test_matrix(:,1) = -selected_matrix(:,1)
  call shared_basis%set_mode_representations(selected_matrix,selected_test_matrix,3,.false.)
  if (.not. shared_basis%owns_test_dictionary_storage() .or. &
       shared_basis%test_aliases_trial()) call neko_error( &
       'independent test matrix was not retained by basis storage')
  call shared_basis%copy_test_rows(1,1,3*n,test_dictionary_rows)
  if (maxval(abs(test_dictionary_rows-selected_test_matrix(:,1))) > tol) &
       call neko_error('independent test matrix was not retained by basis storage')
  call shared_basis%set_family_provenance(2,2,4,.false.)
  if (any(shared_basis%forward_family_indices /= [1,2]) .or. &
       any(shared_basis%adjoint_family_indices /= [3,4]) .or. &
       shared_basis%dictionary_n_adjoint /= 2) call neko_error( &
       'basis-owned append-only family provenance changed')
  call shared_basis%set_family_provenance(2,2,2,.true.)
  if (any(shared_basis%adjoint_family_indices /= [1,2]) .or. &
       shared_basis%dictionary_n_adjoint /= 0) call neko_error( &
       'basis-owned shared-family provenance changed')
  call shared_basis%free()
    call basis_weights%free()
    call basis_trial_metric%free(); call basis_test_metric%free()
    call basis_cross_metric%free()
  end subroutine check_basis_owned_metrics

  subroutine build_coordinate_map()
    type(matrix_t) :: l
    call l%init(n,n); call rfac%init(n,n); call q%init(n,n)
    ! For this block Gram matrix, upper Cholesky R satisfies H=R^T R.
    ! Its diagonal blocks are I; off-diagonal blocks are c I.
    rfac%x=0.0_rp
    rfac%x(1,1)=1.0_rp; rfac%x(2,2)=1.0_rp
    rfac%x(1,3)=cross%x(1,1); rfac%x(2,4)=cross%x(2,2)
    rfac%x(3,3)=sqrt(1.0_rp-cross%x(1,1)**2)
    rfac%x(4,4)=sqrt(1.0_rp-cross%x(2,2)**2)
    l%x=matmul(transpose(rfac%x),rfac%x)
    if(maxval(abs(l%x-gram%x))>tol) call neko_error('dictionary Gram Cholesky mismatch')
    ! E=Q R; solve Q=E R^{-1} by a small explicit triangular solve, columnwise.
    call inverse_upper(rfac%x,l%x)
    q%x=matmul(e%x,l%x)
    if(maxval(abs(matmul(transpose(q%x),spread(metric,2,n)*q%x)-identity(n)))>tol) &
         call neko_error('orthonormal coordinate comparison basis construction failed')
    call l%free()
  end subroutine build_coordinate_map

  subroutine evaluate_and_sensitivity(nonorthogonal, parameter, objective, states, &
       sensitivity, adjoints)
    logical, intent(in) :: nonorthogonal
    real(kind=rp), intent(in) :: parameter
    real(kind=rp), intent(out) :: objective, sensitivity
    type(matrix_t), intent(inout) :: states, adjoints
    type(rom_model_t) :: model
    type(matrix_t) :: mass, linear, implicit_linear, wh, running
    type(matrix_t), allocatable :: quadratic(:)
    type(vector_t) :: constant, initial, terminal, rhs_dual, lambda
    real(kind=rp) :: c0(n), dc(n), l0(n,n), dl(n,n), w0(n,n), xstate(n)
    integer :: k, row, col

    call mass%init(n,n); call linear%init(n,n); call implicit_linear%init(n,n)
    call wh%init(n,n); call running%init(n,n_steps)
    call constant%init(n); call initial%init(n); call terminal%init(n)
    call rhs_dual%init(n); call lambda%init(n)
    allocate(quadratic(n))
    c0=[0.13_rp,-0.09_rp,0.07_rp,0.04_rp]; dc=[0.08_rp,-0.05_rp,0.03_rp,0.06_rp]
    l0=0.0_rp; dl=0.0_rp; w0=0.0_rp
    do row=1,n
       l0(row,row)=-0.16_rp-0.025_rp*row
       dl(row,row)=0.012_rp*row
       w0(row,row)=0.8_rp+0.1_rp*row
       if(row<n) then
          l0(row,row+1)=0.018_rp*row; l0(row+1,row)=-0.011_rp*row
          dl(row,row+1)=0.003_rp; dl(row+1,row)=-0.002_rp
          w0(row,row+1)=0.04_rp; w0(row+1,row)=0.04_rp
       end if
    end do
    if(nonorthogonal) then
       mass%x=gram%x
       constant%x=matmul(transpose(rfac%x),c0+parameter*dc)
       linear%x=matmul(transpose(rfac%x),matmul(l0,rfac%x))
       implicit_linear%x=parameter*matmul(transpose(rfac%x),matmul(dl,rfac%x))
       wh%x=matmul(transpose(rfac%x),matmul(w0,rfac%x))
       initial%x=matmul(inverse_map(),[0.12_rp,-0.07_rp,0.09_rp,0.04_rp])
    else
       mass%x=identity(n); constant%x=c0+parameter*dc
       linear%x=l0; implicit_linear%x=parameter*dl; wh%x=w0
       initial%x=[0.12_rp,-0.07_rp,0.09_rp,0.04_rp]
    end if
    do row=1,n
       call quadratic(row)%init(n,n)
       quadratic(row)%x=0.0_rp
    end do
    ! A small genuinely quadratic residual, transformed covariantly below.
    quadratic(1)%x(1,2)=0.004_rp; quadratic(1)%x(2,1)=0.004_rp
    quadratic(2)%x(2,3)=-0.003_rp; quadratic(2)%x(3,2)=-0.003_rp
    quadratic(3)%x(1,4)=0.002_rp; quadratic(3)%x(4,1)=0.002_rp
    quadratic(4)%x(3,4)=0.003_rp; quadratic(4)%x(4,3)=0.003_rp
    if(nonorthogonal) call transform_quadratic(quadratic)
    call model%init(mass,constant,linear,quadratic,implicit_linear)
    call states%init(n,n_steps+1)
    call integrate_model(model, initial, dt, states)
    objective=0.0_rp
    do k=1,n_steps
       objective=objective+0.5_rp*dt*dot_product(states%x(:,k+1), &
            matmul(wh%x,states%x(:,k+1)))
    end do
    running%x=0.0_rp
    terminal%x=dt*matmul(wh%x,states%x(:,n_steps+1))
    do k=1,n_steps-1
       running%x(:,k+1)=matmul(wh%x,states%x(:,k+1))
    end do
    call adjoints%init(n,n_steps+1)
    call rom_adjoint_bdf1(model, states,dt,running,terminal,adjoints)
    sensitivity=0.0_rp
    do k=1,n_steps
       rhs_dual%x=adjoints%x(:,k+1)
       call model%solve_step_transpose(dt,rhs_dual,lambda)
       if(nonorthogonal) then
          sensitivity=sensitivity+dt*dot_product(lambda%x, &
               matmul(transpose(rfac%x),dc)+ &
               matmul(transpose(rfac%x),matmul(dl,matmul(rfac%x,states%x(:,k+1)))))
       else
          sensitivity=sensitivity+dt*dot_product(lambda%x,dc+matmul(dl,states%x(:,k+1)))
       end if
    end do
    if(nonorthogonal) states%x=matmul(rfac%x,states%x)
    call model%free(); call mass%free(); call linear%free(); call implicit_linear%free()
    call wh%free(); call running%free(); call constant%free(); call initial%free()
    call terminal%free(); call rhs_dual%free(); call lambda%free()
    do row=1,n; call quadratic(row)%free(); end do
    deallocate(quadratic)
  end subroutine evaluate_and_sensitivity

  subroutine transform_quadratic(b)
    type(matrix_t), intent(inout) :: b(:)
    type(matrix_t), allocatable :: original(:)
    integer :: out, inner
    allocate(original(n))
    do inner=1,n
       call original(inner)%init(n,n); original(inner)%x=b(inner)%x
    end do
    do out=1,n
       b(out)%x=0.0_rp
       do inner=1,n
          b(out)%x=b(out)%x+rfac%x(inner,out)* &
               matmul(transpose(rfac%x),matmul(original(inner)%x,rfac%x))
       end do
    end do
    do inner=1,n; call original(inner)%free(); end do
    deallocate(original)
  end subroutine transform_quadratic

  function inverse_map() result(inv)
    real(kind=rp) :: inv(n,n), aug(n,2*n), pivot
    integer :: irow, jcol
    aug=0.0_rp; aug(:,1:n)=rfac%x; aug(:,n+1:2*n)=identity(n)
    do irow=1,n
       pivot=aug(irow,irow)
       if(abs(pivot)<1.0e-14_rp) call neko_error('singular coordinate map')
       aug(irow,:)=aug(irow,:)/pivot
       do jcol=1,n
          if(jcol/=irow) aug(jcol,:)=aug(jcol,:)-aug(jcol,irow)*aug(irow,:)
       end do
    end do
    inv=aug(:,n+1:2*n)
  end function inverse_map

  subroutine inverse_upper(u,inv)
    real(kind=rp), intent(in) :: u(:,:)
    real(kind=rp), intent(out) :: inv(:,:)
    integer :: col,row
    inv=0.0_rp
    do col=1,size(u,1)
       do row=size(u,1),1,-1
          if(row==col) then
             inv(row,col)=1.0_rp/u(row,row)
          else if(row<col) then
             inv(row,col)=-dot_product(u(row,row+1:col),inv(row+1:col,col))/u(row,row)
          end if
       end do
    end do
  end subroutine inverse_upper

  function identity(m) result(out)
    integer, intent(in) :: m
    real(kind=rp) :: out(m,m)
    integer :: idx
    out=0.0_rp
    do idx=1,m; out(idx,idx)=1.0_rp; end do
  end function identity

  subroutine require_rank2(basis,label)
    real(kind=rp), intent(in) :: basis(:,:)
    character(len=*), intent(in) :: label
    real(kind=rp) :: work(size(basis,2),size(basis,2)), factor, scale
    integer :: pivot, col, row
    if(size(basis,2)>size(basis,1)) call neko_error(trim(label)//' is overcomplete')
    work=matmul(transpose(basis),basis); scale=max(1.0_rp,maxval(abs(work)))
    do pivot=1,size(work,1)
       if(abs(work(pivot,pivot))<1.0e-12_rp*scale) &
            call neko_error(trim(label)//' selected mass is rank deficient')
       do row=pivot+1,size(work,1)
          factor=work(row,pivot)/work(pivot,pivot)
          do col=pivot+1,size(work,2)
             work(row,col)=work(row,col)-factor*work(pivot,col)
          end do
       end do
    end do
  end subroutine require_rank2


  subroutine integrate_model(local_model, initial_state, timestep, output_states, &
       success, state_limit)
    type(rom_model_t), intent(inout) :: local_model
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: timestep
    type(matrix_t), intent(inout) :: output_states
    logical, intent(out), optional :: success
    real(kind=rp), intent(in), optional :: state_limit
    type(rom_bdf1_integrator_t) :: integrator
    type(rom_trajectory_t) :: trajectory
    integer :: steps
    steps = output_states%get_ncols()-1
    call trajectory%init(output_states%get_nrows(), steps, local_model%get_revision(), &
         0_i8, 0.0_rp, timestep)
    call integrator%forward(local_model, initial_state, timestep, trajectory, &
         success=success, state_limit=state_limit)
    output_states%x = trajectory%states%x
    call trajectory%free()
    call integrator%free()
  end subroutine integrate_model

end program rom_nonorthogonal_dictionary_diagnostic
