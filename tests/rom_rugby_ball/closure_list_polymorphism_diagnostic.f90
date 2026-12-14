!> Verify empty closure storage and normal polymorphic list attachment.
module rom_test_closure_component
  use rom_closure_contract, only: rom_closure_t, rom_closure_capabilities_t
  implicit none
  private
  public :: manufactured_closure_t

  type, extends(rom_closure_t) :: manufactured_closure_t
   contains
     procedure :: closure_type => manufactured_type
     procedure :: is_active => manufactured_active
     procedure :: capabilities => manufactured_capabilities
     procedure :: free => manufactured_free
  end type manufactured_closure_t
contains
  function manufactured_type(this) result(name)
    class(manufactured_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'manufactured'
  end function manufactured_type

  logical function manufactured_active(this)
    class(manufactured_closure_t), intent(in) :: this
    manufactured_active = .true.
  end function manufactured_active

  subroutine manufactured_capabilities(this, capabilities)
    class(manufactured_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities%explicit_residual = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%projected_adjoint = .true.
  end subroutine manufactured_capabilities

  subroutine manufactured_free(this)
    class(manufactured_closure_t), intent(inout) :: this
  end subroutine manufactured_free
end module rom_test_closure_component

program rom_closure_list_polymorphism_diagnostic
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use rom_closure_contract, only: rom_closure_t, rom_closure_capabilities_t
  use rom_closure_list, only: rom_closure_list_t
  use rom_test_closure_component, only: manufactured_closure_t
  implicit none

  type(rom_closure_list_t) :: closures
  class(rom_closure_t), allocatable :: closure
  type(rom_closure_capabilities_t) :: capabilities
  type(json_file) :: parameters
  integer :: argc
  character(len=1024) :: case_file

  if (closures%size() /= 0) error stop 'empty closure list allocated entries'
  call closures%capabilities(capabilities)
  if (capabilities%auxiliary_state .or. capabilities%time_varying_reference) &
       error stop 'empty closure list reports active mathematical capabilities'
  argc = command_argument_count()
  if (argc /= 1) error stop &
       'Usage: ROM_rugby_ball_closure_list_polymorphism_diagnostic CASE'
  call get_command_argument(1,case_file)
  parameters = json_read_file(trim(case_file))
  call closures%configure(parameters,'none')
  if (.not. closures%has_type('urans')) &
       error stop 'canonical CASE closure factory did not construct URANS instance'
  call closures%free()
  if (closures%size() /= 0) error stop 'factory closure release failed'
  allocate(manufactured_closure_t::closure)
  call closures%append(closure)
  if (allocated(closure)) error stop 'closure append did not transfer ownership'
  if (closures%size() /= 1 .or. .not. closures%has_type('manufactured')) &
       error stop 'polymorphic closure instance was not retained'
  call closures%capabilities(capabilities)
  if (.not. capabilities%explicit_residual .or. &
       .not. capabilities%exact_discrete_adjoint) &
       error stop 'polymorphic closure capabilities were not aggregated'
  call closures%free()
  if (closures%size() /= 0) error stop 'closure list failed to release instances'
  write(*,'(A)') 'ROM test-only closure polymorphism passed'
end program rom_closure_list_polymorphism_diagnostic
