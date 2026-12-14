!> Factory registration for native Neko-TOP objectives supported by the ROM.
module rom_objective_factory
  use objective, only: objective_rom_definition_t
  use rom_objective_components, only: rom_objective_t, rom_viscous_objective_t, &
       rom_brinkman_objective_t, rom_scalar_mixing_objective_t
  use utils, only: neko_error
  implicit none
  private
  public :: rom_create_objective
contains
  subroutine rom_create_objective(object, definition)
    class(rom_objective_t), allocatable, intent(inout) :: object
    type(objective_rom_definition_t), intent(in) :: definition
    if (allocated(object)) then
       call object%free()
       deallocate(object)
    end if
    if (.not. definition%supported) call neko_error( &
         'unsupported FOM objective in ROM: '//trim(definition%kind))
    select case (trim(definition%kind))
    case ('viscous_dissipation')
       allocate(rom_viscous_objective_t::object)
    case ('brinkman_dissipation')
       allocate(rom_brinkman_objective_t::object)
    case ('scalar_mixing')
       allocate(rom_scalar_mixing_objective_t::object)
    case default
       call neko_error('unsupported FOM objective in ROM: '//trim(definition%kind))
    end select
    call object%initialize(definition)
  end subroutine rom_create_objective
end module rom_objective_factory
