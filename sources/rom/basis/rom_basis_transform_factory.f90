!> Runtime factory for basis transformations.
!! Kept separate from the transformation base and implementations so a new
!! method can live in its own module and be registered here without changing
!! any existing concrete transformation.
module rom_basis_transform_factory
  use rom_basis_transform, only: rom_basis_transform_t
  use rom_builtin_basis_transforms, only: &
       rom_none_basis_transform_t, rom_algebraic_basis_transform_t, &
       rom_projected_basis_transform_t, rom_vector_potential_basis_transform_t
  use utils, only: neko_error
  implicit none
  private
  public :: rom_create_basis_transform
contains
  subroutine rom_create_basis_transform(name, transform)
    character(len=*), intent(in) :: name
    class(rom_basis_transform_t), allocatable, intent(out) :: transform

    select case (trim(name))
    case ('none')
       allocate(rom_none_basis_transform_t :: transform)
    case ('algebraic')
       allocate(rom_algebraic_basis_transform_t :: transform)
    case ('projected')
       allocate(rom_projected_basis_transform_t :: transform)
    case ('vector_potential')
       allocate(rom_vector_potential_basis_transform_t :: transform)
    case default
       call neko_error('No pointwise ROM basis transform for '//trim(name))
    end select
  end subroutine rom_create_basis_transform
end module rom_basis_transform_factory
