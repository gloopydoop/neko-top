!> Runtime-owned ROM closure instances constructed from canonical CASE entries.
module rom_closure_list
  use json_module, only: json_file
  use json_utils, only: json_get, json_extract_item
  use utils, only: neko_error
  use rom_closure_contract, only: rom_closure_t, rom_closure_capabilities_t
  use rom_memory_closure, only: rom_memory_closure_t
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use rom_spatial_closure, only: rom_spatial_closure_t
  use rom_urans_closure, only: rom_urans_closure_t
  implicit none
  private

  public :: rom_closure_list_t

  type :: rom_closure_wrapper_t
     class(rom_closure_t), allocatable :: instance
  end type rom_closure_wrapper_t

  type :: rom_closure_list_t
     private
     type(rom_closure_wrapper_t), allocatable :: items(:)
   contains
     procedure :: configure => rom_closure_list_configure
     procedure :: append => rom_closure_list_append
     procedure :: free => rom_closure_list_free
     procedure :: size => rom_closure_list_size
     procedure :: has_type => rom_closure_list_has_type
     procedure :: capabilities => rom_closure_list_capabilities
     procedure :: eddy_viscosity => rom_closure_list_eddy_viscosity
     procedure :: memory => rom_closure_list_memory
     procedure :: spatial => rom_closure_list_spatial
     procedure :: urans => rom_closure_list_urans
  end type rom_closure_list_t

contains

  subroutine rom_closure_list_configure(this, parameters, basis_transform)
    class(rom_closure_list_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    character(len=*), intent(in) :: basis_transform
    type(json_file) :: item_parameters, rom_parameters
    character(len=:), allocatable :: closure_type
    integer :: count, i

    call this%free()
    if (.not. parameters%valid_path( &
         'optimization.solver.rom.closures')) return
    call parameters%info('optimization.solver.rom.closures', &
         n_children=count)
    if (count < 1) return
    allocate(this%items(count))
    do i = 1,count
       call json_extract_item(parameters,'optimization.solver.rom.closures', &
            i,item_parameters)
       call json_get(item_parameters,'type',closure_type)
       closure_type = trim(adjustl(closure_type))
       if (this%has_type(closure_type)) call neko_error( &
            'duplicate ROM closure type '//closure_type)
       select case (closure_type)
       case ('eddy_viscosity')
          allocate(rom_eddy_viscosity_closure_t::this%items(i)%instance)
          select type (closure => this%items(i)%instance)
          type is (rom_eddy_viscosity_closure_t)
             call closure%configure_from_json(basis_transform,item_parameters)
          end select
       case ('memory')
          allocate(rom_memory_closure_t::this%items(i)%instance)
          select type (closure => this%items(i)%instance)
          type is (rom_memory_closure_t)
             call closure%configure_from_json(item_parameters)
          end select
       case ('spatial')
          allocate(rom_spatial_closure_t::this%items(i)%instance)
          select type (closure => this%items(i)%instance)
          type is (rom_spatial_closure_t)
             call closure%configure_from_json(item_parameters)
          end select
       case ('urans')
          allocate(rom_urans_closure_t::this%items(i)%instance)
          select type (closure => this%items(i)%instance)
          type is (rom_urans_closure_t)
             call closure%configure_from_json(item_parameters,parameters)
          end select
       case default
          call neko_error('unsupported ROM closure type '//closure_type// &
               '; supported types are eddy_viscosity, memory, spatial and urans')
       end select
    end do
  end subroutine rom_closure_list_configure

  subroutine rom_closure_list_free(this)
    class(rom_closure_list_t), intent(inout) :: this
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       call this%items(i)%instance%free()
       deallocate(this%items(i)%instance)
    end do
    deallocate(this%items)
  end subroutine rom_closure_list_free

  !> Transfer ownership of a manufactured or independently constructed
  !! closure through the same list boundary used by the configuration factory.
  subroutine rom_closure_list_append(this, closure)
    class(rom_closure_list_t), intent(inout) :: this
    class(rom_closure_t), allocatable, intent(inout) :: closure
    type(rom_closure_wrapper_t), allocatable :: expanded(:)
    integer :: old_size, i
    if (.not. allocated(closure)) call neko_error( &
         'cannot append an unallocated ROM closure')
    old_size = this%size()
    allocate(expanded(old_size+1))
    do i = 1,old_size
       call move_alloc(this%items(i)%instance,expanded(i)%instance)
    end do
    call move_alloc(closure,expanded(old_size+1)%instance)
    call move_alloc(expanded,this%items)
  end subroutine rom_closure_list_append

  integer function rom_closure_list_size(this)
    class(rom_closure_list_t), intent(in) :: this
    rom_closure_list_size = 0
    if (allocated(this%items)) rom_closure_list_size = size(this%items)
  end function rom_closure_list_size

  logical function rom_closure_list_has_type(this, closure_type)
    class(rom_closure_list_t), intent(in) :: this
    character(len=*), intent(in) :: closure_type
    integer :: i
    rom_closure_list_has_type = .false.
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (trim(this%items(i)%instance%closure_type()) == &
            trim(closure_type)) then
          rom_closure_list_has_type = .true.
          return
       end if
    end do
  end function rom_closure_list_has_type

  subroutine rom_closure_list_capabilities(this, combined)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: combined
    type(rom_closure_capabilities_t) :: item
    integer :: i
    combined = rom_closure_capabilities_t()
    combined%exact_discrete_adjoint = .true.
    combined%projected_adjoint = .true.
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       call this%items(i)%instance%capabilities(item)
       call combined%merge(item)
    end do
  end subroutine rom_closure_list_capabilities

  subroutine rom_closure_list_eddy_viscosity(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_eddy_viscosity_closure_t), pointer, intent(out) :: closure
    integer :: i
    nullify(closure)
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (item => this%items(i)%instance)
       type is (rom_eddy_viscosity_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_eddy_viscosity

  subroutine rom_closure_list_memory(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_memory_closure_t), pointer, intent(out) :: closure
    integer :: i
    nullify(closure)
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (item => this%items(i)%instance)
       type is (rom_memory_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_memory

  subroutine rom_closure_list_spatial(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_spatial_closure_t), pointer, intent(out) :: closure
    integer :: i
    nullify(closure)
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (item => this%items(i)%instance)
       type is (rom_spatial_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_spatial

  subroutine rom_closure_list_urans(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_urans_closure_t), pointer, intent(out) :: closure
    integer :: i
    nullify(closure)
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (item => this%items(i)%instance)
       type is (rom_urans_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_urans

end module rom_closure_list
