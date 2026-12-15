!> Focused ROM objective-weight and accumulator diagnostic.
!!
!! This test constructs the reduced objective evaluation state directly.  It does
!! not require a mesh or a POD file, so it isolates the time accumulation and
!! weight handling in rom_problem_t from basis and full-order errors.
program rom_objective_weight_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, dp
  use vector, only: vector_t
  use base_functional, only: functional_window_contains, &
       functional_window_contains_mixed, functional_window_measure
  use objective, only: objective_rom_definition_t
  use rom_problem, only: rom_problem_t, rom_evaluation_result_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_time_scheme, only: rom_trajectory_t
  use rom_objective_list, only: rom_objective_list_t
  use utils, only: neko_error
  implicit none

  type(rom_problem_t), target :: problem
  type(rom_basis_t), pointer :: basis
  type(rom_lift_t), pointer :: lift_owner
  type(rom_trajectory_t), pointer :: trajectory_owner
  type(rom_objective_list_t), pointer :: objective_list
  type(rom_evaluation_result_t) :: evaluation
  type(objective_rom_definition_t) :: definitions(5)
  type(vector_t) :: density, duplicate_mask
  type(vector_t), allocatable :: cotangent_mode_values(:,:)
  type(vector_t), allocatable :: cotangent_mode_gradients(:,:,:)
  type(vector_t) :: cotangent_chi, cotangent_product, cotangent_product_two
  real(kind=rp), allocatable :: both_direct_density(:), first_direct_density(:)
  real(kind=rp), allocatable :: second_direct_density(:)
  character(len=80) :: objective_headers(10)
  real(kind=rp) :: objective_log(10)
  real(kind=rp) :: objective, expected, raw_v, raw_b, raw_s
  real(kind=rp) :: running_norm
  real(kind=rp) :: fd_step, fd_value, analytic_value, center_value, saved_state
  real(kind=rp), allocatable :: both_cotangent(:,:,:,:), first_cotangent(:,:,:,:)
  real(kind=rp), allocatable :: second_cotangent(:,:,:,:)
  real(kind=rp) :: dt, tolerance
  real(kind=rp) :: time_start, time_end
  integer :: n_steps
  real(kind=dp) :: start_dp, end_dp
  integer :: i, j, c

  call neko_init()
  objective_list => problem%objective_functions()
  basis => problem%basis_owner()
  lift_owner => problem%lift_owner()
  trajectory_owner => problem%trajectory_owner()

  dt = 0.5_rp
  tolerance = 1.0e-6_rp*dt
  if (.not. functional_window_contains(0.5_rp, 1.0_rp, &
       0.5_rp-tolerance, dt) .or. &
       functional_window_contains(0.5_rp, 1.0_rp, &
       0.5_rp-tolerance-epsilon(0.5_rp), dt) .or. &
       .not. functional_window_contains(0.5_rp, 1.0_rp, &
       1.0_rp+tolerance, dt) .or. &
       functional_window_contains(0.5_rp, 1.0_rp, &
       1.0_rp+tolerance+epsilon(1.0_rp), dt)) &
       call neko_error('shared ROM/FOM time-window endpoint predicate failed')
  if (functional_window_measure(0.5_rp, 1.0_rp, 0.0_rp, dt, 2) /= 1.0_rp .or. &
       functional_window_measure(0.5_rp, 0.5_rp, 0.0_rp, dt, 2) /= dt) &
       call neko_error('shared ROM functional window measure failed')
  start_dp = 0.5_dp; end_dp = 1.0_dp
  if (.not. functional_window_contains_mixed(start_dp, end_dp, &
       0.5_rp-tolerance, dt)) &
       call neko_error('mixed-kind full-order functional window failed')

  call problem%set_time_grid(0.0_rp,1.0_rp,0.5_rp)
  call problem%get_time_grid(time_start,time_end,dt,n_steps)
  if (time_start /= 0.0_rp .or. time_end /= 1.0_rp .or. &
       dt /= 0.5_rp .or. n_steps /= 2) &
       call neko_error('ROM time-grid setter/getter changed the supplied interval')
  problem%forward_ready = .true.
  definitions(1)%supported = .true.; definitions(1)%kind = 'viscous_dissipation'
  definitions(1)%weight = 0.0_rp
  definitions(1)%mask_name = 'full_domain'
  definitions(1)%start_time = 0.0_dp; definitions(1)%end_time = 1.0_dp
  definitions(2)%supported = .true.; definitions(2)%kind = 'brinkman_dissipation'
  definitions(2)%weight = 0.0_rp
  definitions(3)%supported = .true.; definitions(3)%kind = 'scalar_mixing'
  definitions(3)%weight = 0.0_rp
  definitions(3)%scalar_reference = 0.5_rp
  definitions(4)%supported = .true.; definitions(4)%kind = 'viscous_dissipation'
  definitions(4)%weight = 0.0_rp
  definitions(4)%mask_name = 'local_zone'
  definitions(4)%start_time = 0.0_dp; definitions(4)%end_time = 0.5_dp
  definitions(5)%supported = .true.; definitions(5)%kind = 'brinkman_dissipation'
  definitions(5)%weight = 0.0_rp
  definitions(5)%mask_name = 'local_zone'
  definitions(5)%start_time = 0.0_dp; definitions(5)%end_time = 0.5_dp
  call objective_list%configure_definitions(definitions)
  call objective_list%set_window(1,0.0_rp,1.0_rp)
  call objective_list%set_window(2,0.0_rp,1.0_rp)
  call objective_list%set_window(3,0.0_rp,1.0_rp)
  call objective_list%set_window(4,0.0_rp,0.5_rp)
  call objective_list%set_window(5,0.0_rp,0.5_rp)
  if (.not. objective_list%matches_definition(1,definitions(1)) .or. &
       .not. objective_list%matches_definition(4,definitions(4)) .or. &
       objective_list%matches_definition(1,definitions(4)) .or. &
       objective_list%matches_definition(4,definitions(1))) &
       call neko_error('repeated ROM objective identity ignored its mask or time window')

  call trajectory_owner%init(2, n_steps, problem%get_model_revision(), &
       basis%active_value_revision, time_start, dt, &
       basis_storage_revision=basis%active_storage_revision)
  trajectory_owner%states%x = reshape([0.0_rp, 0.0_rp, 0.4_rp, -0.2_rp, &
       0.7_rp, 0.3_rp], [2, 3])
  call problem%running_gradient%init(2, 2)
  call problem%terminal_gradient%init(2)
  call problem%cost_sum_a%init(2)
  call problem%cost_sum_aa%init(2, 2)
  call density%init(2); density%x = 1.0_rp
  call objective_list%set_prepared_mask(1,density,2.0_rp)
  call objective_list%set_prepared_mask(2,density,2.0_rp)
  call objective_list%set_prepared_mask(3,density,2.0_rp)
  call duplicate_mask%init(2); duplicate_mask%x = [0.2_rp,0.9_rp]
  call objective_list%set_prepared_mask(4,duplicate_mask,0.6_rp)
  call objective_list%set_prepared_mask(5,duplicate_mask,0.6_rp)
  call problem%lambda_sum%init(2); problem%lambda_sum%x = 0.0_rp
  call problem%correlation%init(2, 2); problem%correlation%x = 0.0_rp
  allocate(basis%velocity_modes(3,2), basis%test_velocity_modes(3,2))
  do i = 1, 3
     call lift_owner%velocity_vectors(i)%init(2); lift_owner%velocity_vectors(i)%x = 0.0_rp
     do j = 1, 2
        call basis%velocity_modes(i,j)%init(2)
        call basis%test_velocity_modes(i,j)%init(2)
        basis%velocity_modes(i,j)%x = 0.1_rp * real(i+j, rp)
        basis%test_velocity_modes(i,j)%x = basis%velocity_modes(i,j)%x
     end do
  end do

  call objective_list%set_quadratic_terms(1, &
       0.8_rp,[0.2_rp,-0.1_rp],reshape([1.2_rp,0.1_rp,0.1_rp,0.9_rp],[2,2]))

  call objective_list%set_quadratic_terms(2, &
       0.6_rp,[0.15_rp,-0.2_rp], &
       reshape([0.7_rp,0.05_rp,0.05_rp,0.5_rp],[2,2]))

  call objective_list%set_quadratic_terms(3, &
       0.4_rp,[-0.1_rp,0.25_rp],reshape([0.8_rp,-0.02_rp,-0.02_rp,0.6_rp],[2,2]))
  call objective_list%set_quadratic_terms(4, &
       1.1_rp,[0.3_rp,0.1_rp],reshape([0.4_rp,0.03_rp,0.03_rp,0.7_rp],[2,2]))
  call objective_list%set_quadratic_terms(5, &
       0.9_rp,[0.1_rp,-0.15_rp], &
       reshape([0.6_rp,0.02_rp,0.02_rp,0.3_rp],[2,2]))

  ! All three objectives are configured, but all have zero optimization
  ! weight.  Raw physical values must still be accumulated and the weighted
  ! total and state forcing must be exactly zero.
  call set_test_objective_weights(problem,0.0_rp,0.0_rp,0.0_rp)
  call problem%compute_objectives(objective)
  call problem%get_evaluation_result(evaluation)
  raw_v = evaluation%objective_values%get('viscous_dissipation') + &
       evaluation%objective_values%get('viscous_dissipation [4]')
  raw_b = evaluation%objective_values%get('brinkman_dissipation') + &
       evaluation%objective_values%get('brinkman_dissipation [5]')
  raw_s = evaluation%objective_values%get('scalar_mixing')
  if (min(raw_v, raw_b, raw_s) <= 0.0_rp) call neko_error( &
       'zero-weight objective did not retain a raw physical value')
  if (abs(objective) > 1.0e-14_rp) call neko_error( &
       'zero-weight objectives contaminated total ROM objective')
  running_norm = maxval(abs(problem%running_gradient%x))
  running_norm = max(running_norm, maxval(abs(problem%terminal_gradient%x)))
  if (running_norm > 1.0e-14_rp) call neko_error( &
       'zero-weight objectives contaminated ROM state forcing')
  call problem%compute_density(density)
  if (maxval(abs(density%x)) > 1.0e-14_rp) call neko_error( &
       'zero-weight Brinkman objective contaminated ROM design density')

  ! The weighted total must be a linear combination of the raw, normalized
  ! component values.  Repeating compute_objectives also checks that all
  ! objective accumulators are reset between candidate designs.
  call set_test_objective_weights(problem,120.0_rp,0.0_rp,0.0_rp)
  call problem%compute_objectives(objective)
  if (abs(objective - 120.0_rp*raw_v) > 1.0e-13_rp) call neko_error( &
       'viscous-only objective weight failed')

  call set_test_objective_weights(problem,0.0_rp,15.0_rp,0.0_rp)
  call problem%compute_objectives(objective)
  if (abs(objective - 15.0_rp*raw_b) > 1.0e-13_rp) call neko_error( &
       'Brinkman-only objective weight failed')

  call set_test_objective_weights(problem,0.0_rp,0.0_rp,15.0_rp)
  call problem%compute_objectives(objective)
  if (abs(objective - 15.0_rp*raw_s) > 1.0e-13_rp) call neko_error( &
       'scalar-only objective weight failed')

  call set_test_objective_weights(problem,120.0_rp,15.0_rp,15.0_rp)
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v + 15.0_rp * raw_b + 15.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('weighted ROM objective failed linear superposition')

  call set_test_objective_weights(problem,120.0_rp,150.0_rp,150.0_rp)
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v + 150.0_rp * raw_b + 150.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('high Brinkman/scalar objective weights failed')

  call set_test_objective_weights(problem,120.0_rp,-15.0_rp,15.0_rp)
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v - 15.0_rp * raw_b + 15.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('signed ROM objective weight failed linear superposition')
  call problem%get_evaluation_result(evaluation)
  if (abs(evaluation%objective - objective) > 1.0e-14_rp .or. &
       abs(evaluation%objective_values%get('viscous_dissipation') - &
       objective_list%value(1)) > 1.0e-14_rp .or. &
       abs(evaluation%objective_values%get('viscous_dissipation [4]') - &
       objective_list%value(4)) > 1.0e-14_rp .or. &
       abs(evaluation%objective_weights%get('viscous_dissipation') - 120.0_rp) > &
       1.0e-14_rp .or. &
       abs(evaluation%objective_weights%get('viscous_dissipation [4]') - &
       120.0_rp) > 1.0e-14_rp) &
       call neko_error('named ROM objective evaluation result merged duplicate instances')

  if (abs(evaluation%objective_values%get('viscous_dissipation') + &
       evaluation%objective_values%get('viscous_dissipation [4]') - raw_v) > 1.0e-14_rp .or. &
       abs(evaluation%objective_values%get('brinkman_dissipation') + &
       evaluation%objective_values%get('brinkman_dissipation [5]') - raw_b) > 1.0e-14_rp .or. &
       abs(evaluation%objective_values%get('scalar_mixing') - raw_s) > 1.0e-14_rp) call neko_error( &
       'raw ROM objective accumulator was retained across evaluations')

  ! Duplicate instances of one native objective kind retain independent
  ! weights, masks, windows, reduced coefficients, and values.
  call set_test_objective_weights(problem,0.0_rp,0.0_rp,0.0_rp)
  call objective_list%set_weight(1,2.0_rp)
  call objective_list%set_weight(4,5.0_rp)
  call problem%compute_objectives(objective)
  call objective_list%prepare_basis_cotangents( &
       trajectory_owner%states,time_start,dt,n_steps,1.0_rp)

  ! Exercise the actual polymorphic list accumulation for two independent
  ! viscous instances with different masks and time windows. Compare the
  ! combined cotangent with the sum of each instance evaluated alone.
  allocate(basis%velocity_gradients(3,2,3))
  do i = 1,3
     do j = 1,2
        do c = 1,3
           call basis%velocity_gradients(i,j,c)%init(2)
           basis%velocity_gradients(i,j,c)%x = &
                [0.07_rp*real(i+j+c,rp),-0.03_rp*real(2*i+j+c,rp)]
        end do
     end do
     call lift_owner%velocity_vectors(i)%init(2)
     lift_owner%velocity_vectors(i)%x = [0.02_rp*i,-0.01_rp*i]
     do c = 1,3
        call lift_owner%gradient_vectors(i,c)%init(2)
        lift_owner%gradient_vectors(i,c)%x = &
             [0.01_rp*real(i+c,rp),0.015_rp*real(i-c,rp)]
     end do
  end do
  call cotangent_chi%init(2); cotangent_chi%x = [0.4_rp,0.8_rp]
  call cotangent_product%init(2); call cotangent_product_two%init(2)
  allocate(cotangent_mode_values(3,2),cotangent_mode_gradients(3,2,3))
  do i = 1,2
     do c = 1,3
        call cotangent_mode_values(c,i)%init(2)
        do j = 1,3
           call cotangent_mode_gradients(c,i,j)%init(2)
        end do
     end do
  end do
  allocate(both_cotangent(3,2,3,2),first_cotangent(3,2,3,2), &
       second_cotangent(3,2,3,2))
  call capture_duplicate_cotangent(2.0_rp,5.0_rp,both_cotangent)
  call capture_duplicate_cotangent(2.0_rp,0.0_rp,first_cotangent)
  call capture_duplicate_cotangent(0.0_rp,5.0_rp,second_cotangent)
  if (maxval(abs(both_cotangent-first_cotangent-second_cotangent)) > &
       1.0e-12_rp .or. maxval(abs(first_cotangent)) <= 1.0e-12_rp .or. &
       maxval(abs(second_cotangent)) <= 1.0e-12_rp .or. &
       maxval(abs(first_cotangent-second_cotangent)) <= 1.0e-10_rp) &
       call neko_error('duplicate objective basis cotangents lost independent weights, masks, or windows')
  allocate(both_direct_density(2),first_direct_density(2),second_direct_density(2))
  call capture_duplicate_direct_density(2.0_rp,5.0_rp,both_direct_density)
  call capture_duplicate_direct_density(2.0_rp,0.0_rp,first_direct_density)
  call capture_duplicate_direct_density(0.0_rp,5.0_rp,second_direct_density)
  if (maxval(abs(both_direct_density-first_direct_density-second_direct_density)) > &
       1.0e-12_rp .or. maxval(abs(first_direct_density)) <= 1.0e-12_rp .or. &
       maxval(abs(second_direct_density)) <= 1.0e-12_rp .or. &
       maxval(abs(first_direct_density-second_direct_density)) <= 1.0e-10_rp) &
       call neko_error('duplicate direct-design objective sensitivities lost instance-specific data')
  call set_test_objective_weights(problem,0.0_rp,0.0_rp,0.0_rp)
  call objective_list%set_weight(1,2.0_rp)
  call objective_list%set_weight(4,5.0_rp)
  call problem%compute_objectives(objective)
  call objective_list%prepare_basis_cotangents( &
       trajectory_owner%states,time_start,dt,n_steps,1.0_rp)
  call objective_list%get_log_headers(objective_headers)
  call objective_list%get_log_values(objective_log)
  expected = 2.0_rp*objective_list%value(1) + &
       5.0_rp*objective_list%value(4)
  if (objective_list%value(1) <= 0.0_rp .or. &
       objective_list%value(4) <= 0.0_rp .or. &
       abs(objective_list%value(1)-objective_list%value(4)) < 1.0e-8_rp .or. &
       abs(objective_list%domain(1)-2.0_rp) > 1.0e-14_rp .or. &
       abs(objective_list%domain(4)-0.6_rp) > 1.0e-14_rp .or. &
       trim(objective_headers(1)) /= trim(objective_headers(7)) .or. &
       abs(objective_log(1)-objective_list%value(1)) > 1.0e-14_rp .or. &
       abs(objective_log(7)-objective_list%value(4)) > 1.0e-14_rp .or. &
       abs(objective_log(8)-5.0_rp) > 1.0e-14_rp .or. &
       objective_list%basis_cotangent_workspace_arrays(1) /= 2 .or. &
       objective_list%basis_cotangent_workspace_arrays(2) /= 2 .or. &
       objective_list%basis_cotangent_workspace_arrays(3) /= 0 .or. &
       objective_list%basis_cotangent_workspace_arrays(4) /= 2 .or. &
       abs(objective-expected) > 1.0e-12_rp*max(1.0_rp,abs(expected))) &
       call neko_error('duplicate ROM objectives lost independent data or allocated inactive workspaces')

  ! Check the combined state derivative against finite differences at one
  ! time included by both instances and one included only by the full-window
  ! instance. This exercises the actual list evaluator with distinct masks,
  ! windows, weights, and quadratic data.
  fd_step = 1.0e-6_rp
  call problem%compute_objectives(center_value)
  do i = 1,2
     do j = 1,2
        saved_state = trajectory_owner%states%x(i,j+1)
        trajectory_owner%states%x(i,j+1) = saved_state+fd_step
        call problem%compute_objectives(fd_value)
        analytic_value = fd_value
        trajectory_owner%states%x(i,j+1) = saved_state-fd_step
        call problem%compute_objectives(fd_value)
        fd_value = (analytic_value-fd_value)/(2.0_rp*fd_step)
        trajectory_owner%states%x(i,j+1) = saved_state
        call problem%compute_objectives(center_value)
        if (j < 2) then
           analytic_value = dt*problem%running_gradient%x(i,j+1)
        else
           analytic_value = problem%terminal_gradient%x(i)
        end if
        if (abs(fd_value-analytic_value) > &
             2.0e-8_rp*max(1.0_rp,abs(analytic_value))) &
             call neko_error('duplicate objective state derivative failed finite difference')
     end do
  end do
  call problem%compute_objectives(objective)

  write(*,'(A,3(ES14.6,1X),A,ES14.6)') &
       'ROM zero-weight raw values (viscous brinkman scalar) / signed total = ', &
       raw_v, raw_b, raw_s, ' / ', objective
  call problem%free()
  call density%free()
  call duplicate_mask%free()
  call cotangent_chi%free()
  call cotangent_product%free(); call cotangent_product_two%free()
  do i = 1,2
     do c = 1,3
        call cotangent_mode_values(c,i)%free()
        do j = 1,3
           call cotangent_mode_gradients(c,i,j)%free()
        end do
     end do
  end do
  deallocate(cotangent_mode_values,cotangent_mode_gradients)
  deallocate(both_cotangent,first_cotangent,second_cotangent)
  deallocate(both_direct_density,first_direct_density,second_direct_density)
  call neko_finalize()

contains

  subroutine set_test_objective_weights(problem, viscous, brinkman, scalar)
    type(rom_problem_t), intent(inout) :: problem
    real(kind=rp), intent(in) :: viscous, brinkman, scalar
    integer :: i
    character(len=32) :: kind
    do i = 1,objective_list%size()
       kind = objective_list%instance_kind(i)
       select case (trim(kind))
       case ('viscous_dissipation')
          call objective_list%set_weight(i,viscous)
       case ('brinkman_dissipation')
          call objective_list%set_weight(i,brinkman)
       case ('scalar_mixing')
          call objective_list%set_weight(i,scalar)
       end select
    end do
  end subroutine set_test_objective_weights

  subroutine capture_duplicate_cotangent(first_weight, second_weight, values)
    real(kind=rp), intent(in) :: first_weight, second_weight
    real(kind=rp), intent(out) :: values(3,2,3,2)
    call set_test_objective_weights(problem,0.0_rp,0.0_rp,0.0_rp)
    call objective_list%set_weight(1,first_weight)
    call objective_list%set_weight(4,second_weight)
    call problem%compute_objectives(objective)
    call objective_list%prepare_basis_cotangents( &
         trajectory_owner%states,time_start,dt,n_steps,1.0_rp)
    do i = 1,2
       do c = 1,3
          cotangent_mode_values(c,i)%x = 0.0_rp
          do j = 1,3
             cotangent_mode_gradients(c,i,j)%x = 0.0_rp
          end do
       end do
    end do
    call objective_list%accumulate_adaptive_basis_cotangent( &
         basis,lift_owner,cotangent_chi,cotangent_mode_values, &
         cotangent_mode_gradients,cotangent_product,cotangent_product_two)
    do i = 1,2
       do c = 1,3
          do j = 1,3
             values(c,i,j,:) = cotangent_mode_gradients(c,i,j)%x
          end do
       end do
    end do
  end subroutine capture_duplicate_cotangent

  subroutine capture_duplicate_direct_density(first_weight, second_weight, values)
    real(kind=rp), intent(in) :: first_weight, second_weight
    real(kind=rp), intent(out) :: values(2)
    call set_test_objective_weights(problem,0.0_rp,0.0_rp,0.0_rp)
    call objective_list%set_weight(2,first_weight)
    call objective_list%set_weight(5,second_weight)
    call problem%compute_objectives(objective)
    call problem%compute_density(density)
    values = density%x
  end subroutine capture_duplicate_direct_density

end program rom_objective_weight_diagnostic
