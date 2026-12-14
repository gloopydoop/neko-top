!> Test-only transform in a separate module to check local extensibility.
module rom_test_squared_basis_transform
  use num_types, only: rp
  use vector, only: vector_t
  use rom_basis_transform, only: rom_basis_transform_t
  implicit none
  type, extends(rom_basis_transform_t) :: rom_test_squared_basis_transform_t
     real(kind=rp) :: tau = 1.0_rp
   contains
     procedure :: apply => rom_test_squared_apply
     procedure :: pullback => rom_test_squared_pullback
  end type rom_test_squared_basis_transform_t
contains
  subroutine rom_test_squared_apply(this, reference_mode, factor, active_mode)
    class(rom_test_squared_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, factor
    type(vector_t), intent(inout) :: active_mode
    active_mode%x = reference_mode%x*factor%x**2
  end subroutine rom_test_squared_apply

  subroutine rom_test_squared_pullback(this, reference_mode, mode_cotangent, &
       inverse_candidate_D2, weights, work_a, work_b, total, density, &
       unweight_density)
    class(rom_test_squared_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, mode_cotangent
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    logical, intent(in) :: unweight_density
    real(kind=rp) :: factor(size(reference_mode%x))
    factor = this%reference_D%x*sqrt(inverse_candidate_D2%x/this%tau)
    total%x = -2.0_rp*mode_cotangent%x*reference_mode%x*factor**2* &
         sqrt(this%tau*inverse_candidate_D2%x)
    density%x = total%x
    if (unweight_density) density%x = density%x/max(weights%x,tiny(1.0_rp))
  end subroutine rom_test_squared_pullback
end module rom_test_squared_basis_transform

!> Manufactured contract check for the pointwise algebraic ROM transform.
program basis_transform_contract_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use vector, only: vector_t
  use rom_basis_transform, only: rom_basis_transform_t
  use rom_basis_transform_factory, only: rom_create_basis_transform
  use utils, only: neko_error
  use rom_test_squared_basis_transform, only: rom_test_squared_basis_transform_t
  implicit none

  integer, parameter :: n = 7
  class(rom_basis_transform_t), allocatable :: transform
  type(vector_t) :: reference_mode, reference_D, candidate_D, inverse_D2
  type(vector_t) :: factor, active, active_again, direction, cotangent, weights
  type(vector_t) :: work_a, work_b, total, density
  type(vector_t) :: mapped, ratio, reference_difference
  type(vector_t) :: vector_potential_factor
  real(kind=rp) :: frozen_reference(n)
  real(kind=rp) :: tau, lhs, rhs, scale, error_value, extensibility_error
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

  ! A new transform can be implemented in a separate module by overriding the
  ! abstract mathematical actions; no existing concrete transform changes.
  allocate(rom_test_squared_basis_transform_t :: transform)
  select type (test_transform => transform)
  type is (rom_test_squared_basis_transform_t)
     test_transform%tau = tau
  end select
  call transform%set_reference_design_vector(reference_D)
  call transform%apply(reference_mode,ratio,active)
  if (maxval(abs(active%x-reference_mode%x*ratio%x**2)) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('Test-only transform did not dispatch its own forward map')
  lhs = sum(cotangent%x*(-2.0_rp*reference_mode%x*ratio%x**2* &
       sqrt(tau*inverse_D2%x)*direction%x))
  call transform%pullback(reference_mode,cotangent,inverse_D2,weights, &
       work_a,work_b,total,density,.true.)
  rhs = sum(weights%x*density%x*direction%x)
  extensibility_error = abs(lhs-rhs)/max(1.0_rp,abs(lhs),abs(rhs))
  if (extensibility_error > 100.0_rp*epsilon(1.0_rp)) &
       call neko_error('Separate-module transform JVP/VJP pairing failed')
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
  write(*,'(A,ES12.4,A,ES12.4)') 'Algebraic transform JVP/VJP relative error=', &
       error_value, ' ; separate-module transform error=', extensibility_error
end program basis_transform_contract_diagnostic
