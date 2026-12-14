!> Exercise exact r-by-r and projected e-by-r sensitivity correlations.
program rom_sensitivity_correlation_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use objective, only: objective_rom_definition_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_sensitivity, only: rom_sensitivity_accumulate_correlations, &
       rom_sensitivity_compute_density, &
       rom_sensitivity_requires_adaptive_mode_pullback
  use utils, only: neko_error
  implicit none

  integer, parameter :: r = 2, e = 3, steps = 3
  type(matrix_t) :: states, exact_history, exact_correlation
  type(matrix_t) :: projected_history, projected_correlation
  type(vector_t) :: exact_sum, projected_sum, density, brinkman_mask, cost_sum_a
  type(vector_t) :: lambda_sum, enriched_lambda_sum
  type(matrix_t) :: cost_sum_aa, correlation, enriched_correlation
  type(rom_basis_t) :: basis
  type(rom_lift_t) :: lift
  type(rom_objective_list_t) :: objectives
  type(objective_rom_definition_t) :: brinkman_definition(1)
  real(kind=rp) :: expected_exact(r,r), expected_projected(e,r)
  real(kind=rp) :: expected_exact_sum(r), expected_projected_sum(e)
  real(kind=rp) :: expected_density(4), domain, cost_total, dt
  real(kind=rp), allocatable :: trial_modes(:, :), test_modes(:, :)
  character(len=24), parameter :: sources(4) = [character(len=24) :: &
       'exact_galerkin', 'exact_algebraic', 'projected_adjoint', 'lagged_basis']
  integer :: step, i, j, c, source_index, adaptive_index, tau_index
  logical :: needs_mode_pullback, expected_mode_pullback, adaptive_case
  logical :: shared_trial_test_modes
  real(kind=rp) :: tau_case

  call neko_init()
  do source_index = 1, size(sources)
     do adaptive_index = 0, 1
        adaptive_case = adaptive_index == 1
        do tau_index = 0, 1
           tau_case = real(tau_index,rp) * 1.0e-3_rp
           expected_mode_pullback = adaptive_case .and. tau_index == 1 .and. &
                (trim(sources(source_index)) == 'exact_galerkin' .or. &
                 trim(sources(source_index)) == 'exact_algebraic')
           needs_mode_pullback = rom_sensitivity_requires_adaptive_mode_pullback( &
                adaptive_case,tau_case,trim(sources(source_index)))
           if (needs_mode_pullback .neqv. expected_mode_pullback) &
                call neko_error('ROM adaptive mode pullback dispatch policy changed')
        end do
     end do
  end do
  call states%init(r,steps+1)
  call exact_history%init(r,steps)
  call projected_history%init(e,steps)
  call exact_correlation%init(r,r)
  call projected_correlation%init(e,r)
  call exact_sum%init(r)
  call projected_sum%init(e)
  do step = 1, steps+1
     states%x(:,step) = [real(step,rp), real(2*step-1,rp)]
  end do
  do step = 1, steps
     exact_history%x(:,step) = [real(3*step-2,rp), real(1-step,rp)]
     projected_history%x(:,step) = [real(step,rp), real(2-step,rp), real(3*step,rp)]
  end do
  exact_correlation%x = 0.0_rp
  projected_correlation%x = 0.0_rp
  exact_sum%x = 0.0_rp
  projected_sum%x = 0.0_rp
  expected_exact = 0.0_rp
  expected_projected = 0.0_rp
  expected_exact_sum = 0.0_rp
  expected_projected_sum = 0.0_rp
  do step = 1, steps
     expected_exact_sum = expected_exact_sum + exact_history%x(:,step)
     expected_projected_sum = expected_projected_sum + projected_history%x(:,step)
     do i = 1, r
        do j = 1, r
           expected_exact(i,j) = expected_exact(i,j) + &
                exact_history%x(i,step) * states%x(j,step+1)
        end do
     end do
     do i = 1, e
        do j = 1, r
           expected_projected(i,j) = expected_projected(i,j) + &
                projected_history%x(i,step) * states%x(j,step+1)
        end do
     end do
  end do

  call rom_sensitivity_accumulate_correlations(states, steps, &
       exact_lambda_history=exact_history, exact_lambda_sum=exact_sum, &
       exact_correlation=exact_correlation, &
       projected_lambda_history=projected_history, &
       projected_lambda_sum=projected_sum, &
       projected_correlation=projected_correlation)
  if (maxval(abs(exact_sum%x - expected_exact_sum)) > 1.0e-14_rp .or. &
       maxval(abs(exact_correlation%x - expected_exact)) > 1.0e-14_rp .or. &
       maxval(abs(projected_sum%x - expected_projected_sum)) > 1.0e-14_rp .or. &
       maxval(abs(projected_correlation%x - expected_projected)) > 1.0e-14_rp) &
       call neko_error('ROM sensitivity correlation diagnostic failed')
  write(*,'(A,I0,A,I0,A,I0)') 'ROM sensitivity correlations passed: r=', r, &
       ', e=', e, ', steps=', steps

  ! Exercise raw physical density assembly with a masked direct derivative and
  ! both exact r-by-r and projected e-by-r state correlations.
  allocate(trial_modes(12,r),test_modes(12,e))
  trial_modes = 0.0_rp; test_modes = 0.0_rp
  do i = 1, r
     do c = 1, 3
        trial_modes((c-1)*4+1:c*4,i) = [real(i+c,rp), real(2*i-c,rp), &
             real(i+2*c,rp), real(3*i+c,rp)] / 10.0_rp
     end do
  end do
  do i = 1, e
     do c = 1, 3
        test_modes((c-1)*4+1:c*4,i) = [real(2*i+c,rp), real(i-2*c,rp), &
             real(3*i+c,rp), real(i+c,rp)] / 11.0_rp
     end do
  end do
  call basis%set_mode_representations(trial_modes,test_modes,3,.false.)
  call basis%materialize_active_modes(4,.false.,.true.,shared_trial_test_modes)
  if (shared_trial_test_modes .or. basis%get_enriched_adjoint_rank() /= e) &
       call neko_error('ROM sensitivity fixture did not publish its enriched test rank')
  deallocate(trial_modes,test_modes)
  do c = 1, 3
     call lift%velocity_vectors(c)%init(4)
     lift%velocity_vectors(c)%x = [real(c,rp), real(c+1,rp), &
          real(2*c-1,rp), real(c+2,rp)] / 7.0_rp
  end do
  call density%init(4); call brinkman_mask%init(4); call cost_sum_a%init(r)
  call cost_sum_aa%init(r,r); call lambda_sum%init(r); call correlation%init(r,r)
  call enriched_lambda_sum%init(e); call enriched_correlation%init(e,r)
  brinkman_mask%x = [1.0_rp, 0.35_rp, 0.0_rp, 0.8_rp]
  brinkman_definition(1)%supported = .true.
  brinkman_definition(1)%kind = 'brinkman_dissipation'
  brinkman_definition(1)%weight = 1.0_rp
  call objectives%configure_definitions(brinkman_definition)
  cost_total = 1.3_rp; domain = 2.4_rp; dt = 0.17_rp
  call objectives%set_prepared_mask(1,brinkman_mask,domain)
  cost_sum_a%x = [0.2_rp, -0.1_rp]
  cost_sum_aa%x = reshape([0.3_rp, -0.08_rp, 0.12_rp, 0.25_rp], [r,r])
  lambda_sum%x = [0.4_rp, -0.2_rp]
  correlation%x = reshape([0.1_rp, 0.05_rp, -0.12_rp, 0.07_rp], [r,r])
  enriched_lambda_sum%x = [0.11_rp, -0.07_rp, 0.19_rp]
  enriched_correlation%x = reshape([0.03_rp, -0.02_rp, 0.08_rp, &
       0.06_rp, -0.04_rp, 0.01_rp], [e,r])

  call expected_raw_density(.false., expected_density)
  call rom_sensitivity_compute_density(basis, lift, objectives, &
       cost_total, cost_sum_a, cost_sum_aa, lambda_sum, correlation, &
       enriched_lambda_sum, enriched_correlation, dt, .false., .false., .false., &
       0.0_rp, 'exact_galerkin', needs_mode_pullback, density)
  if (needs_mode_pullback) call neko_error( &
       'fixed-basis sensitivity requested adaptive mode pullback')
  if (maxval(abs(density%x - expected_density)) > 1.0e-13_rp) &
       call neko_error('exact ROM physical sensitivity density diagnostic failed')

  call expected_raw_density(.true., expected_density)
  call rom_sensitivity_compute_density(basis, lift, objectives, &
       cost_total, cost_sum_a, cost_sum_aa, lambda_sum, correlation, &
       enriched_lambda_sum, enriched_correlation, dt, .true., .false., .true., &
       0.0_rp, 'projected_adjoint', needs_mode_pullback, density)
  if (needs_mode_pullback) call neko_error( &
       'zero-tau projected sensitivity requested adaptive mode pullback')
  if (maxval(abs(density%x - expected_density)) > 1.0e-13_rp) &
       call neko_error('projected ROM physical sensitivity density diagnostic failed')

  ! Governing-equation density assembly must not obtain its spatial layout
  ! from the Brinkman objective mask.
  call objectives%free()
  call expected_raw_density(.false.,expected_density,.false.)
  call rom_sensitivity_compute_density(basis,lift,objectives,cost_total, &
       cost_sum_a,cost_sum_aa,lambda_sum,correlation,enriched_lambda_sum, &
       enriched_correlation,dt,.false.,.false.,.false.,0.0_rp, &
       'exact_galerkin',needs_mode_pullback,density)
  if (density%size() /= 4 .or. &
       maxval(abs(density%x-expected_density)) > 1.0e-13_rp) &
       call neko_error('ROM residual sensitivity depended on Brinkman objective mask')
  write(*,'(A)') 'ROM raw density passed: masked Brinkman, exact r x r, projected e x r'

  call density%free(); call brinkman_mask%free(); call cost_sum_a%free()
  call objectives%free_masks()
  call cost_sum_aa%free(); call lambda_sum%free(); call correlation%free()
  call enriched_lambda_sum%free(); call enriched_correlation%free()
  call basis%free()
  do c = 1, 3; call lift%velocity_vectors(c)%free(); end do
  call exact_sum%free(); call projected_sum%free()
  call exact_correlation%free(); call projected_correlation%free()
  call exact_history%free(); call projected_history%free(); call states%free()
  call neko_finalize()

contains

  subroutine expected_raw_density(use_projected, expected, include_brinkman)
    logical, intent(in) :: use_projected
    logical, intent(in), optional :: include_brinkman
    real(kind=rp), intent(out) :: expected(4)
    real(kind=rp) :: direct(4), mode_sum(4), component(4), field_term(4)
    integer :: q, m, nmode, comp
    logical :: add_direct
    add_direct = .true.
    if (present(include_brinkman)) add_direct = include_brinkman
    direct = 0.0_rp
    if (add_direct) then
       direct = cost_total * (lift%velocity_vectors(1)%x**2 + &
            lift%velocity_vectors(2)%x**2 + lift%velocity_vectors(3)%x**2)
       do comp = 1, 3
          mode_sum = 0.0_rp
          do m = 1, r
             mode_sum = mode_sum + basis%velocity_modes(comp,m)%x * cost_sum_a%x(m)
          end do
          direct = direct + 2.0_rp * lift%velocity_vectors(comp)%x * mode_sum
       end do
       do m = 1, r
          do nmode = 1, r
             component = 0.0_rp
             do comp = 1, 3
                component = component + basis%velocity_modes(comp,m)%x * &
                     basis%velocity_modes(comp,nmode)%x
             end do
             direct = direct + cost_sum_aa%x(m,nmode) * component
          end do
       end do
       expected = 0.5_rp / domain * brinkman_mask%x * direct
    else
       expected = 0.0_rp
    end if
    if (use_projected) then
       do q = 1, e
          field_term = 0.0_rp
          do comp = 1, 3
             field_term = field_term + basis%test_velocity_modes(comp,q)%x * &
                  lift%velocity_vectors(comp)%x
          end do
          expected = expected - dt * enriched_lambda_sum%x(q) * field_term
          do m = 1, r
             field_term = 0.0_rp
             do comp = 1, 3
                field_term = field_term + basis%test_velocity_modes(comp,q)%x * &
                     basis%velocity_modes(comp,m)%x
             end do
             expected = expected - dt * enriched_correlation%x(q,m) * field_term
          end do
       end do
    else
       do m = 1, r
          field_term = 0.0_rp
          do comp = 1, 3
             field_term = field_term + basis%test_velocity_modes(comp,m)%x * &
                  lift%velocity_vectors(comp)%x
          end do
          expected = expected - dt * lambda_sum%x(m) * field_term
          do nmode = 1, r
             field_term = 0.0_rp
             do comp = 1, 3
                field_term = field_term + basis%test_velocity_modes(comp,m)%x * &
                     basis%velocity_modes(comp,nmode)%x
             end do
             expected = expected - dt * correlation%x(m,nmode) * field_term
          end do
       end do
    end if
  end subroutine expected_raw_density

end program rom_sensitivity_correlation_diagnostic
