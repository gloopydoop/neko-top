!> Focused ROM objective-weight and accumulator diagnostic.
!!
!! This test constructs the public reduced objective state directly.  It does
!! not require a mesh or a POD file, so it isolates the time accumulation and
!! weight handling in rom_problem_t from basis and full-order errors.
program rom_objective_weight_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, dp
  use vector, only: vector_t
  use base_functional, only: functional_window_contains, &
       functional_window_contains_mixed, functional_window_measure
  use rom_problem, only: rom_problem_t
  use utils, only: neko_error
  implicit none

  type(rom_problem_t) :: problem
  type(vector_t) :: density
  real(kind=rp) :: objective, expected, raw_v, raw_b, raw_s
  real(kind=rp) :: running_norm
  real(kind=rp) :: dt, tolerance
  real(kind=dp) :: start_dp, end_dp
  integer :: i, j

  call neko_init()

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

  problem%n_steps = 2
  problem%dt = 0.5_rp
  problem%time_start = 0.0_rp
  problem%time_end = 1.0_rp
  problem%forward_ready = .true.
  problem%objective_config%has_viscous = .true.
  problem%objective_config%has_brinkman = .true.
  problem%objective_config%has_scalar_mixing = .true.
  problem%objective_config%viscous_start = 0.0_rp
  problem%objective_config%viscous_end = 1.0_rp
  problem%objective_config%brinkman_start = 0.0_rp
  problem%objective_config%brinkman_end = 1.0_rp
  problem%objective_config%scalar_mixing_start = 0.0_rp
  problem%objective_config%scalar_mixing_end = 1.0_rp
  problem%objective_config%viscous_domain = 2.0_rp
  problem%objective_config%brinkman_domain = 2.0_rp
  problem%objective_config%scalar_mixing_domain = 2.0_rp

  call problem%trajectory%init(2, problem%n_steps, problem%rom%revision, &
       problem%basis%active_value_revision, problem%time_start, problem%dt, &
       basis_storage_revision=problem%basis%active_storage_revision)
  problem%trajectory%states%x = reshape([0.0_rp, 0.0_rp, 0.4_rp, -0.2_rp, &
       0.7_rp, 0.3_rp], [2, 3])
  call problem%running_gradient%init(2, 2)
  call problem%terminal_gradient%init(2)
  call problem%cost_sum_a%init(2)
  call problem%cost_sum_aa%init(2, 2)
  call problem%weights%init(2); problem%weights%x = 1.0_rp
  call problem%objective_config%brinkman_mask%init(2)
  problem%objective_config%brinkman_mask%x = 1.0_rp
  call problem%lambda_sum%init(2); problem%lambda_sum%x = 0.0_rp
  call problem%correlation%init(2, 2); problem%correlation%x = 0.0_rp
  allocate(problem%basis%velocity_modes(3,2), problem%basis%test_velocity_modes(3,2))
  do i = 1, 3
     call problem%lift%velocity_vectors(i)%init(2); problem%lift%velocity_vectors(i)%x = 0.0_rp
     do j = 1, 2
        call problem%basis%velocity_modes(i,j)%init(2)
        call problem%basis%test_velocity_modes(i,j)%init(2)
        problem%basis%velocity_modes(i,j)%x = 0.1_rp * real(i+j, rp)
        problem%basis%test_velocity_modes(i,j)%x = problem%basis%velocity_modes(i,j)%x
     end do
  end do

  call problem%operators%viscous_constant%init(1)
  call problem%operators%viscous_linear%init(2)
  call problem%operators%viscous_quadratic%init(2, 2)
  problem%operators%viscous_constant%x(1) = 0.8_rp
  problem%operators%viscous_linear%x = [0.2_rp, -0.1_rp]
  problem%operators%viscous_quadratic%x = reshape([1.2_rp, 0.1_rp, 0.1_rp, 0.9_rp], [2, 2])

  problem%operators%candidate_objective_constant = 0.6_rp
  call problem%operators%candidate_objective_lift%init(2)
  call problem%operators%candidate_objective_brinkman%init(2, 2)
  problem%operators%candidate_objective_lift%x = [0.15_rp, -0.2_rp]
  problem%operators%candidate_objective_brinkman%x = reshape([0.7_rp, 0.05_rp, 0.05_rp, 0.5_rp], [2, 2])

  call problem%operators%scalar_mixing_constant%init(1)
  call problem%operators%scalar_mixing_linear%init(2)
  call problem%operators%scalar_mixing_quadratic%init(2, 2)
  problem%operators%scalar_mixing_constant%x(1) = 0.4_rp
  problem%operators%scalar_mixing_linear%x = [-0.1_rp, 0.25_rp]
  problem%operators%scalar_mixing_quadratic%x = reshape([0.8_rp, -0.02_rp, -0.02_rp, 0.6_rp], [2, 2])

  ! All three objectives are configured, but all have zero optimization
  ! weight.  Raw physical values must still be accumulated and the weighted
  ! total and state forcing must be exactly zero.
  problem%objective_config%viscous_weight = 0.0_rp
  problem%objective_config%brinkman_weight = 0.0_rp
  problem%objective_config%scalar_mixing_weight = 0.0_rp
  call problem%compute_objectives(objective)
  raw_v = problem%objective_values%viscous
  raw_b = problem%objective_values%brinkman
  raw_s = problem%objective_values%scalar_mixing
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
  problem%objective_config%viscous_weight = 120.0_rp
  problem%objective_config%brinkman_weight = 0.0_rp
  problem%objective_config%scalar_mixing_weight = 0.0_rp
  call problem%compute_objectives(objective)
  if (abs(objective - 120.0_rp*raw_v) > 1.0e-13_rp) call neko_error( &
       'viscous-only objective weight failed')

  problem%objective_config%viscous_weight = 0.0_rp
  problem%objective_config%brinkman_weight = 15.0_rp
  problem%objective_config%scalar_mixing_weight = 0.0_rp
  call problem%compute_objectives(objective)
  if (abs(objective - 15.0_rp*raw_b) > 1.0e-13_rp) call neko_error( &
       'Brinkman-only objective weight failed')

  problem%objective_config%viscous_weight = 0.0_rp
  problem%objective_config%brinkman_weight = 0.0_rp
  problem%objective_config%scalar_mixing_weight = 15.0_rp
  call problem%compute_objectives(objective)
  if (abs(objective - 15.0_rp*raw_s) > 1.0e-13_rp) call neko_error( &
       'scalar-only objective weight failed')

  problem%objective_config%viscous_weight = 120.0_rp
  problem%objective_config%brinkman_weight = 15.0_rp
  problem%objective_config%scalar_mixing_weight = 15.0_rp
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v + 15.0_rp * raw_b + 15.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('weighted ROM objective failed linear superposition')

  problem%objective_config%viscous_weight = 120.0_rp
  problem%objective_config%brinkman_weight = 150.0_rp
  problem%objective_config%scalar_mixing_weight = 150.0_rp
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v + 150.0_rp * raw_b + 150.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('high Brinkman/scalar objective weights failed')

  problem%objective_config%brinkman_weight = -15.0_rp
  problem%objective_config%scalar_mixing_weight = 15.0_rp
  call problem%compute_objectives(objective)
  expected = 120.0_rp * raw_v - 15.0_rp * raw_b + 15.0_rp * raw_s
  if (abs(objective - expected) > 1.0e-13_rp * max(1.0_rp, abs(expected))) &
       call neko_error('signed ROM objective weight failed linear superposition')

  if (abs(problem%objective_values%viscous - raw_v) > 1.0e-14_rp .or. &
       abs(problem%objective_values%brinkman - raw_b) > 1.0e-14_rp .or. &
       abs(problem%objective_values%scalar_mixing - raw_s) > 1.0e-14_rp) call neko_error( &
       'raw ROM objective accumulator was retained across evaluations')

  write(*,'(A,3(ES14.6,1X),A,ES14.6)') &
       'ROM zero-weight raw values (viscous brinkman scalar) / signed total = ', &
       raw_v, raw_b, raw_s, ' / ', objective
  call problem%free()
  call density%free()
  call neko_finalize()
end program rom_objective_weight_diagnostic
