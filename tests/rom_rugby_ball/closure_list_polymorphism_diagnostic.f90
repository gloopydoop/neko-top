!> Verify empty closure storage and normal polymorphic list attachment.
module rom_test_closure_component
  use rom_closure_contract, only: rom_closure_t, &
       rom_linear_operator_closure_t, rom_closure_capabilities_t, &
       rom_closure_compatibility_t
  use json_module, only: json_file
  use num_types, only: rp
  use matrix, only: matrix_t
  implicit none
  private
  public :: manufactured_closure_t

  type, extends(rom_linear_operator_closure_t) :: manufactured_closure_t
   contains
     procedure :: closure_type => manufactured_type
     procedure :: is_active => manufactured_active
     procedure :: capabilities => manufactured_capabilities
     procedure :: validate_configuration => manufactured_validate
     procedure :: add_operator_contribution => manufactured_operator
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

  subroutine manufactured_validate(this, compatibility, parameters)
    class(manufactured_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
  end subroutine manufactured_validate

  subroutine manufactured_operator(this, molecular, explicit_linear, implicit_linear)
    class(manufactured_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
    explicit_linear%x = explicit_linear%x + 2.0_rp*molecular%x
    implicit_linear%x = implicit_linear%x - 3.0_rp*molecular%x
  end subroutine manufactured_operator
end module rom_test_closure_component

program rom_closure_list_polymorphism_diagnostic
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use matrix, only: matrix_t
  use num_types, only: rp
  use rom_closure_contract, only: rom_closure_t, rom_closure_capabilities_t
  use rom_closure_list, only: rom_closure_list_t
  use rom_test_closure_component, only: manufactured_closure_t
  implicit none

  type(rom_closure_list_t) :: closures
  class(rom_closure_t), allocatable :: closure
  type(rom_closure_capabilities_t) :: capabilities
  type(json_file) :: parameters
  type(matrix_t) :: molecular, explicit_linear, implicit_linear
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
  call molecular%init(1,1)
  call explicit_linear%init(1,1)
  call implicit_linear%init(1,1)
  molecular%x = 4.0_rp
  explicit_linear%x = 0.0_rp
  implicit_linear%x = 0.0_rp
  call closures%add_operator_contributions( &
       molecular,explicit_linear,implicit_linear)
  if (abs(explicit_linear%x(1,1)-8.0_rp) > 1.0e-12_rp .or. &
       abs(implicit_linear%x(1,1)+12.0_rp) > 1.0e-12_rp) &
       error stop 'generic closure residual contribution dispatch failed'
  call molecular%free()
  call explicit_linear%free()
  call implicit_linear%free()
  call closures%free()
  if (closures%size() /= 0) error stop 'closure list failed to release instances'
  write(*,'(A)') 'ROM test-only closure polymorphism passed'
end program rom_closure_list_polymorphism_diagnostic
