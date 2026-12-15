!> Abstract contract and shared stateless operations for ROM basis transforms.
!! Concrete methods live in independent modules and are selected by the factory.
module rom_basis_transform
  use num_types, only: rp
  use vector, only: vector_t
  use field, only: field_t
  use fluid_pnpn, only: fluid_pnpn_t
  use neko_ext, only: field_to_vector
  use vector_math, only: vector_copy, vector_col2, vector_invcol2, &
       vector_add2s2, vector_absval, vector_glmax, vector_glmin, &
       vector_cmult, vector_cadd
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: rom_basis_transform_t
  public :: rom_transform_prepare_pullback_factors
  public :: rom_transform_apply_velocity_column
  public :: rom_transform_pullback_velocity_column

  type, abstract :: rom_basis_transform_t
     type(vector_t) :: reference_D
   contains
     procedure :: set_reference_design => rom_transform_set_reference_design
     procedure :: set_reference_design_vector => rom_transform_set_reference_design_vector
     procedure :: free_reference_design => rom_transform_free_reference_design
     procedure :: prepare_candidate_design => rom_transform_prepare_candidate_design
     procedure :: prepare_pullback_factors => rom_transform_prepare_pullback_factors
     procedure :: requires_transform_factor => rom_transform_requires_transform_factor
     procedure :: requires_velocity_diagnostics => rom_transform_requires_velocity_diagnostics
     procedure :: prepare_reference_modes => rom_transform_prepare_reference_modes
     procedure :: free_reference_modes => rom_transform_free_reference_modes
     procedure(rom_transform_apply), deferred :: apply
     procedure(rom_transform_pullback), deferred :: pullback
     procedure :: apply_velocity_column => rom_transform_apply_velocity_column
     procedure :: pullback_velocity_column => rom_transform_pullback_velocity_column
  end type rom_basis_transform_t

  abstract interface
     subroutine rom_transform_apply(this, reference_mode, factor, active_mode)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, factor
       type(vector_t), intent(inout) :: active_mode
     end subroutine rom_transform_apply

     subroutine rom_transform_pullback(this, reference_mode, mode_cotangent, &
          inverse_candidate_D2, weights, work_a, work_b, total, density, &
          unweight_density)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, mode_cotangent
       type(vector_t), intent(in) :: inverse_candidate_D2, weights
       type(vector_t), intent(inout) :: work_a, work_b, total, density
       logical, intent(in) :: unweight_density
     end subroutine rom_transform_pullback
  end interface

contains

  logical function rom_transform_requires_transform_factor(this)
    class(rom_basis_transform_t), intent(in) :: this
    rom_transform_requires_transform_factor = .false.
  end function rom_transform_requires_transform_factor

  logical function rom_transform_requires_velocity_diagnostics(this)
    class(rom_basis_transform_t), intent(in) :: this
    rom_transform_requires_velocity_diagnostics = .false.
  end function rom_transform_requires_velocity_diagnostics

  subroutine rom_transform_prepare_pullback_factors(this, chi, tau, candidate_D, &
       inverse_candidate_D2, product, transform_factor)
    class(rom_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: chi
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: candidate_D, inverse_candidate_D2, product
    type(vector_t), intent(inout), optional :: transform_factor
    if (chi%size() < 1 .or. candidate_D%size() /= chi%size() .or. &
         inverse_candidate_D2%size() /= chi%size() .or. product%size() /= chi%size()) &
         call neko_error('adaptive transform pullback factor dimensions are inconsistent')
    if (.not. ieee_is_finite(tau) .or. tau < 0.0_rp) &
         call neko_error('adaptive transform pullback tau must be finite and nonnegative')
    call vector_copy(candidate_D,chi)
    call vector_cmult(candidate_D,tau)
    call vector_cadd(candidate_D,1.0_rp)
    call vector_copy(product,candidate_D)
    call vector_col2(product,candidate_D)
    inverse_candidate_D2 = 1.0_rp
    call vector_invcol2(inverse_candidate_D2,product)
    call vector_cmult(inverse_candidate_D2,tau)
    if (present(transform_factor)) transform_factor = 0.0_rp
  end subroutine rom_transform_prepare_pullback_factors

  subroutine rom_transform_prepare_reference_modes(this, fluid, forward_modes, &
       test_modes, weights, construction_seconds, solve_count)
    class(rom_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: forward_modes(:,:), test_modes(:,:), weights
    real(kind=rp), intent(out) :: construction_seconds
    integer, intent(out) :: solve_count
    construction_seconds = 0.0_rp
    solve_count = 0
  end subroutine rom_transform_prepare_reference_modes

  subroutine rom_transform_free_reference_modes(this)
    class(rom_basis_transform_t), intent(inout) :: this
  end subroutine rom_transform_free_reference_modes

  subroutine rom_transform_prepare_candidate_design(this, mapped, tau, &
       ratio, reference_difference, project_candidate, transform_factor)
    class(rom_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: mapped
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: ratio, reference_difference
    logical, intent(out) :: project_candidate
    type(vector_t), intent(inout), optional :: transform_factor
    real(kind=rp) :: candidate_min, candidate_max, difference_norm

    if (mapped%size() /= this%reference_D%size() .or. &
         ratio%size() /= mapped%size() .or. &
         reference_difference%size() /= mapped%size()) &
         call neko_error('basis transform candidate design sizes are inconsistent')
    ! Reuse reference_difference as the temporary D=1+tau*chi field. Once
    ! ratio is formed, overwrite it with |D-D_ref| for the projection decision.
    call vector_copy(reference_difference,mapped)
    call vector_cmult(reference_difference,tau)
    call vector_cadd(reference_difference,1.0_rp)
    candidate_min = vector_glmin(reference_difference)
    candidate_max = vector_glmax(reference_difference)
    if (.not. (candidate_min > 0.0_rp) .or. &
         .not. (candidate_max < huge(1.0_rp))) &
         call neko_error('design-dependent ROM produced an invalid D=1+tau*chi field')
    call vector_copy(ratio,this%reference_D)
    call vector_invcol2(ratio,reference_difference)
    if (present(transform_factor)) then
       if (transform_factor%size() /= mapped%size()) call neko_error( &
            'basis transform candidate factor has the wrong size')
       call vector_copy(transform_factor,ratio)
       call vector_cadd(transform_factor,-1.0_rp)
    end if
    call vector_add2s2(reference_difference,this%reference_D,-1.0_rp)
    call vector_absval(reference_difference)
    difference_norm = vector_glmax(reference_difference)
    project_candidate = difference_norm > 100.0_rp*epsilon(1.0_rp)* &
         max(1.0_rp,candidate_max)
  end subroutine rom_transform_prepare_candidate_design

  subroutine rom_transform_set_reference_design(this, chi_field, tau, n)
    class(rom_basis_transform_t), intent(inout) :: this
    type(field_t), intent(in) :: chi_field
    real(kind=rp), intent(in) :: tau
    integer, intent(in) :: n

    if (allocated(this%reference_D%x)) call this%reference_D%free()
    call this%reference_D%init(n)
    call field_to_vector(this%reference_D, chi_field)
    call vector_cmult(this%reference_D, tau)
    call vector_cadd(this%reference_D, 1.0_rp)
  end subroutine rom_transform_set_reference_design

  subroutine rom_transform_free_reference_design(this)
    class(rom_basis_transform_t), intent(inout) :: this
    call this%reference_D%free()
  end subroutine rom_transform_free_reference_design

  subroutine rom_transform_set_reference_design_vector(this, reference_D)
    class(rom_basis_transform_t), intent(inout) :: this
    type(vector_t), intent(in) :: reference_D

    if (allocated(this%reference_D%x)) call this%reference_D%free()
    call this%reference_D%init(reference_D%size())
    call vector_copy(this%reference_D, reference_D)
  end subroutine rom_transform_set_reference_design_vector

  subroutine rom_transform_apply_velocity_column(this, fluid, reference_mode, &
       factor, active_mode, admissibility_tolerance, project_column, &
       u, v, w, correction, mode_index, test_mode)
    class(rom_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(inout) :: active_mode(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_column
    type(field_t), intent(inout) :: u, v, w
    type(vector_t), intent(inout) :: correction(3)
    integer, intent(in), optional :: mode_index
    logical, intent(in), optional :: test_mode
    integer :: c
    do c = 1, 3
       call this%apply(reference_mode(c), factor, active_mode(c))
    end do
  end subroutine rom_transform_apply_velocity_column

  subroutine rom_transform_pullback_velocity_column(this, fluid, reference_mode, &
       factor, inverse_candidate_D2, &
       weights, work_a, work_b, total, density, mode_cotangent, &
       cot_x, cot_y, cot_z, &
       factor_cotangent, correction_cotangent, admissibility_tolerance, &
       unweight_density, mode_index)
    class(rom_basis_transform_t), intent(in) :: this
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    integer, intent(in), optional :: mode_index
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    type(vector_t), intent(inout) :: mode_cotangent
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    type(vector_t), pointer, intent(inout), optional :: factor_cotangent
    type(vector_t), intent(inout) :: correction_cotangent(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: unweight_density
    integer :: c
    do c = 1, 3
       select case (c)
       case (1); call field_to_vector(mode_cotangent, cot_x)
       case (2); call field_to_vector(mode_cotangent, cot_y)
       case (3); call field_to_vector(mode_cotangent, cot_z)
       end select
       call this%pullback(reference_mode(c), mode_cotangent, &
            inverse_candidate_D2, weights, work_a, work_b, &
            total, density, unweight_density)
    end do
  end subroutine rom_transform_pullback_velocity_column

end module rom_basis_transform
