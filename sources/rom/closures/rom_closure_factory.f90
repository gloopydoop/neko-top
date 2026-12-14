!> CASE-to-instance construction for runtime-selected ROM closures.
!! The list owns instances and generic capability dispatch; this module owns
!! the finite registration table and each implementation's CASE initializer.
module rom_closure_factory
  use json_module, only: json_file
  use utils, only: neko_error
  use rom_closure_contract, only: rom_closure_t
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use rom_memory_closure, only: rom_memory_closure_t
  use rom_spatial_closure, only: rom_spatial_closure_t
  use rom_urans_closure, only: rom_urans_closure_t
  implicit none
  private
  public :: rom_create_closure

contains

  subroutine rom_create_closure(instance, closure_type, basis_transform, &
       closure_parameters, parameters)
    class(rom_closure_t), allocatable, intent(inout) :: instance
    character(len=*), intent(in) :: closure_type, basis_transform
    type(json_file), intent(inout) :: closure_parameters, parameters

    if (allocated(instance)) then
       call instance%free()
       deallocate(instance)
    end if

    select case (trim(closure_type))
    case ('eddy_viscosity')
       block
         type(rom_eddy_viscosity_closure_t), allocatable :: closure
         allocate(closure)
         call closure%configure_from_json(basis_transform,closure_parameters)
         call move_alloc(closure,instance)
       end block
    case ('memory')
       block
         type(rom_memory_closure_t), allocatable :: closure
         allocate(closure)
         call closure%configure_from_json(closure_parameters)
         call move_alloc(closure,instance)
       end block
    case ('spatial')
       block
         type(rom_spatial_closure_t), allocatable :: closure
         allocate(closure)
         call closure%configure_from_json(closure_parameters)
         call move_alloc(closure,instance)
       end block
    case ('urans')
       block
         type(rom_urans_closure_t), allocatable :: closure
         allocate(closure)
         call closure%configure_from_json(closure_parameters,parameters)
         call move_alloc(closure,instance)
       end block
    case default
       call neko_error('unsupported ROM closure type '//trim(closure_type))
    end select
  end subroutine rom_create_closure

end module rom_closure_factory
