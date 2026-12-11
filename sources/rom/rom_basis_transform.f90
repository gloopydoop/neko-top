!> Runtime-selected pointwise ROM basis transformation operations.
!!
!! Spatial projection and vector-potential corrections remain owned by their
!! existing discrete implementations.  This interface owns only the shared
!! scale-and-pullback contract used by the none/algebraic choices and as the
!! pre-projection scale for the projected choice.
module rom_basis_transform
  use num_types, only: rp
  use vector, only: vector_t
  use vector_math, only: vector_copy, vector_col2, vector_col3, &
       vector_invcol2, vector_add2s2
  use utils, only: neko_error
  implicit none
  private

  public :: rom_basis_transform_t, rom_none_basis_transform_t
  public :: rom_algebraic_basis_transform_t, rom_create_basis_transform

  type, abstract :: rom_basis_transform_t
   contains
     procedure(rom_transform_apply), deferred :: apply
     procedure(rom_transform_pullback), deferred :: pullback
  end type rom_basis_transform_t

  type, extends(rom_basis_transform_t) :: rom_none_basis_transform_t
   contains
     procedure :: apply => rom_none_apply
     procedure :: pullback => rom_none_pullback
  end type rom_none_basis_transform_t

  type, extends(rom_basis_transform_t) :: rom_algebraic_basis_transform_t
   contains
     procedure :: apply => rom_algebraic_apply
     procedure :: pullback => rom_algebraic_pullback
  end type rom_algebraic_basis_transform_t

  abstract interface
     subroutine rom_transform_apply(this, reference_mode, factor, active_mode)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, factor
       type(vector_t), intent(inout) :: active_mode
     end subroutine rom_transform_apply

     subroutine rom_transform_pullback(this, reference_mode, mode_cotangent, &
          reference_D, inverse_candidate_D2, weights, work_a, work_b, total, &
          density, unweight_density)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, mode_cotangent
       type(vector_t), intent(in) :: reference_D, inverse_candidate_D2, weights
       type(vector_t), intent(inout) :: work_a, work_b, total, density
       logical, intent(in) :: unweight_density
     end subroutine rom_transform_pullback
  end interface

contains

  subroutine rom_create_basis_transform(name, transform)
    character(len=*), intent(in) :: name
    class(rom_basis_transform_t), allocatable, intent(out) :: transform

    select case (trim(name))
    case ('none')
       allocate(rom_none_basis_transform_t :: transform)
    case ('algebraic', 'projected')
       ! `projected` first applies this same algebraic pointwise scale, then
       ! retains the existing Neko pressure projection in rom_problem.
       allocate(rom_algebraic_basis_transform_t :: transform)
    case default
       call neko_error('No pointwise ROM basis transform for '//trim(name))
    end select
  end subroutine rom_create_basis_transform

  subroutine rom_none_apply(this, reference_mode, factor, active_mode)
    class(rom_none_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, factor
    type(vector_t), intent(inout) :: active_mode
    call vector_copy(active_mode, reference_mode)
  end subroutine rom_none_apply

  subroutine rom_none_pullback(this, reference_mode, mode_cotangent, &
       reference_D, inverse_candidate_D2, weights, work_a, work_b, total, &
       density, unweight_density)
    class(rom_none_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, mode_cotangent
    type(vector_t), intent(in) :: reference_D, inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    logical, intent(in) :: unweight_density
  end subroutine rom_none_pullback

  subroutine rom_algebraic_apply(this, reference_mode, factor, active_mode)
    class(rom_algebraic_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, factor
    type(vector_t), intent(inout) :: active_mode
    call vector_copy(active_mode, reference_mode)
    call vector_col2(active_mode, factor)
  end subroutine rom_algebraic_apply

  subroutine rom_algebraic_pullback(this, reference_mode, mode_cotangent, &
       reference_D, inverse_candidate_D2, weights, work_a, work_b, total, &
       density, unweight_density)
    class(rom_algebraic_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, mode_cotangent
    type(vector_t), intent(in) :: reference_D, inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    logical, intent(in) :: unweight_density

    ! d[(D_ref / D_candidate) mode_ref]/d chi, followed by the
    ! existing density convention. Keep the sequence and optional SEM
    ! unweighting identical to the former rom_problem implementation.
    call vector_copy(work_a, reference_D)
    call vector_col2(work_a, reference_mode)
    call vector_col3(work_b, work_a, inverse_candidate_D2)
    call vector_col3(total, work_b, mode_cotangent)
    if (unweight_density) call vector_invcol2(total, weights)
    call vector_add2s2(density, total, -1.0_rp)
  end subroutine rom_algebraic_pullback

end module rom_basis_transform
