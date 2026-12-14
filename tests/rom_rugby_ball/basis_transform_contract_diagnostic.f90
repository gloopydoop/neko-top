!> Manufactured contract check for the pointwise algebraic ROM transform.
program basis_transform_contract_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use vector, only: vector_t
  use rom_basis_transform, only: rom_basis_transform_t
  use rom_basis_transform_factory, only: rom_create_basis_transform
  use utils, only: neko_error
  implicit none

  integer, parameter :: n = 7
  class(rom_basis_transform_t), allocatable :: transform
  type(vector_t) :: reference_mode, reference_D, candidate_D, inverse_D2
  type(vector_t) :: factor, active, active_again, direction, cotangent, weights
  type(vector_t) :: work_a, work_b, total, density
  type(vector_t) :: mapped, ratio, reference_difference
  type(vector_t) :: vector_potential_factor
  real(kind=rp) :: frozen_reference(n)
  real(kind=rp) :: tau, lhs, rhs, scale, error_value
  integer :: i
  logical :: project_candidate

  call neko_init()
  tau = 0.7_rp
  call rom_create_basis_transform('algebraic', transform)
  if (transform%requires_transform_factor() .or. &
       transform%requires_velocity_diagnostics()) &
       call neko_error('Algebraic transform requested vector-potential workspaces')
  call reference_mode%init(n); call reference_D%init(n)
  call candidate_D%init(n); call inverse_D2%init(n); call factor%init(n)
  call active%init(n); call active_again%init(n); call direction%init(n)
  call cotangent%init(n); call weights%init(n)
  call work_a%init(n); call work_b%init(n); call total%init(n); call density%init(n)
  call mapped%init(n); call ratio%init(n); call reference_difference%init(n)
  call vector_potential_factor%init(n)
  do i = 1, n
     reference_mode%x(i) = 0.2_rp + 0.11_rp * i
     reference_D%x(i) = 0.8_rp + 0.06_rp * i
     candidate_D%x(i) = 1.0_rp + 0.03_rp * i
     direction%x(i) = -0.3_rp + 0.09_rp * i
     cotangent%x(i) = 0.4_rp - 0.05_rp * i
     weights%x(i) = 0.5_rp + 0.2_rp * i
  end do
  frozen_reference = reference_mode%x
  inverse_D2%x = tau / candidate_D%x**2
  factor%x = reference_D%x / candidate_D%x
  mapped%x = (candidate_D%x-1.0_rp)/tau
  call transform%set_reference_design_vector(reference_D)
  call transform%prepare_candidate_design(mapped,tau,ratio, &
       reference_difference,project_candidate,vector_potential_factor)
  if (.not. project_candidate .or. &
       maxval(abs(ratio%x-reference_D%x/candidate_D%x)) > 10.0_rp*epsilon(1.0_rp) .or. &
       maxval(abs(reference_difference%x-abs(candidate_D%x-reference_D%x))) > &
       10.0_rp*epsilon(1.0_rp) .or. &
       maxval(abs(vector_potential_factor%x-(ratio%x-1.0_rp))) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('Basis transform candidate design factors changed')
  call transform%prepare_pullback_factors(mapped,tau,candidate_D, &
       inverse_D2,work_a,vector_potential_factor)
  if (maxval(abs(candidate_D%x-(1.0_rp+tau*mapped%x))) > 10.0_rp*epsilon(1.0_rp) .or. &
       maxval(abs(inverse_D2%x-tau/candidate_D%x**2)) > 10.0_rp*epsilon(1.0_rp) .or. &
       any(vector_potential_factor%x /= 0.0_rp)) &
       call neko_error('Basis transform pullback factors changed')
  call transform%apply(reference_mode, factor, active)
  if (any(active%x /= reference_mode%x * factor%x) .or. &
       any(reference_mode%x /= frozen_reference)) &
       call neko_error('Algebraic transform changed its frozen reference mode')

  ! JVP of D_ref / (1 + tau*chi), paired with the extracted VJP under
  ! nonuniform SEM weights and the existing pointwise density convention.
  lhs = sum(cotangent%x * &
       (-reference_D%x * reference_mode%x * inverse_D2%x * direction%x))
  density%x = 0.0_rp
  call transform%pullback(reference_mode, cotangent, inverse_D2, weights, &
       work_a, work_b, total, density, .true.)
  rhs = sum(weights%x * density%x * direction%x)
  error_value = abs(lhs-rhs) / max(1.0_rp, abs(lhs), abs(rhs))
  if (error_value > 100.0_rp * epsilon(1.0_rp)) &
       call neko_error('Algebraic transform JVP/VJP pairing failed')

  ! Candidate B must not become the reference for a later candidate A.
  factor%x = reference_D%x / (candidate_D%x + 0.17_rp)
  call transform%apply(reference_mode, factor, active_again)
  factor%x = reference_D%x / candidate_D%x
  call transform%apply(reference_mode, factor, active_again)
  scale = maxval(abs(active%x))
  if (maxval(abs(active_again%x-active%x)) > &
       100.0_rp * epsilon(1.0_rp) * max(1.0_rp, scale)) &
       call neko_error('Algebraic transform A-B-A refresh drifted')

  call transform%free_reference_design()
  deallocate(transform)
  call rom_create_basis_transform('none', transform)
  if (transform%requires_transform_factor() .or. &
       transform%requires_velocity_diagnostics()) &
       call neko_error('None transform requested vector-potential workspaces')
  call transform%apply(reference_mode, factor, active_again)
  if (any(active_again%x /= frozen_reference)) &
       call neko_error('None transform did not preserve the reference mode')
  density%x = 0.125_rp
  call transform%set_reference_design_vector(reference_D)
  call transform%pullback(reference_mode, cotangent, inverse_D2, weights, &
       work_a, work_b, total, density, .true.)
  if (any(density%x /= 0.125_rp)) &
       call neko_error('None transform produced a basis pullback')

  call transform%free_reference_design()
  deallocate(transform)
  call rom_create_basis_transform('vector_potential',transform)
  if (.not. transform%requires_transform_factor() .or. &
       .not. transform%requires_velocity_diagnostics()) &
       call neko_error('Vector-potential transform capabilities were not selected')
  call transform%set_reference_design_vector(reference_D)
  call transform%prepare_pullback_factors(mapped,tau,candidate_D, &
       inverse_D2,work_a,vector_potential_factor)
  if (maxval(abs(vector_potential_factor%x- &
       (reference_D%x/candidate_D%x-1.0_rp))) > 10.0_rp*epsilon(1.0_rp)) &
       call neko_error('Vector-potential transform pullback factor changed')
  call transform%free_reference_design()
  deallocate(transform)
  call reference_mode%free(); call reference_D%free(); call candidate_D%free()
  call inverse_D2%free(); call factor%free(); call active%free(); call active_again%free()
  call direction%free(); call cotangent%free(); call weights%free()
  call work_a%free(); call work_b%free(); call total%free(); call density%free()
  call mapped%free(); call ratio%free(); call reference_difference%free()
  call vector_potential_factor%free()
  call neko_finalize()
  write(*,'(A,ES12.4)') 'Algebraic transform JVP/VJP relative error=', error_value
end program basis_transform_contract_diagnostic
