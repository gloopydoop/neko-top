!> Verify empty closure storage and normal polymorphic list attachment.
module rom_test_closure_component
  use rom_closure_contract, only: rom_closure_t, &
       rom_linear_operator_closure_t, &
       rom_objective_contribution_closure_t, &
       rom_closure_capabilities_t, &
       rom_closure_compatibility_t
  use json_module, only: json_file
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  implicit none
  private
  public :: manufactured_closure_t, manufactured_linear_closure_t
  integer, public :: reference_preparation_calls = 0
  integer, public :: calibration_calls = 0
  real(kind=rp), public :: calibrated_fit_start = -1.0_rp, calibrated_fit_end = -1.0_rp

  type, extends(rom_objective_contribution_closure_t) :: manufactured_closure_t
     logical :: active = .true.
   contains
     procedure :: closure_type => manufactured_type
     procedure :: is_active => manufactured_active
     procedure :: capabilities => manufactured_capabilities
     procedure :: validate_configuration => manufactured_validate
     procedure :: add_operator_contribution => manufactured_operator
     procedure :: objective_quadratic_scale => manufactured_objective_scale
     procedure :: objective_energy => manufactured_objective_energy
     procedure :: includes_objective => manufactured_includes_objective
     procedure :: set_active => manufactured_set_active
     procedure :: prepare_reference => manufactured_prepare_reference
     procedure :: calibrate_reference => manufactured_calibrate_reference
     procedure :: free => manufactured_free
  end type manufactured_closure_t

  !> A separate linear-only instance demonstrates ordinary closure composition
  !! without adding another production closure or auxiliary capability.
  type, extends(rom_linear_operator_closure_t) :: manufactured_linear_closure_t
     logical :: active = .true.
     real(kind=rp) :: explicit_scale = 0.5_rp
     real(kind=rp) :: implicit_scale = 1.5_rp
   contains
     procedure :: closure_type => manufactured_linear_type
     procedure :: is_active => manufactured_linear_active
     procedure :: capabilities => manufactured_linear_capabilities
     procedure :: validate_configuration => manufactured_linear_validate
     procedure :: add_operator_contribution => manufactured_linear_operator
     procedure :: free => manufactured_linear_free
  end type manufactured_linear_closure_t
contains
  function manufactured_linear_type(this) result(name)
    class(manufactured_linear_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'manufactured_linear'
  end function manufactured_linear_type

  logical function manufactured_linear_active(this)
    class(manufactured_linear_closure_t), intent(in) :: this
    manufactured_linear_active = this%active
  end function manufactured_linear_active

  subroutine manufactured_linear_capabilities(this, capabilities)
    class(manufactured_linear_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities%explicit_residual = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%projected_adjoint = .true.
  end subroutine manufactured_linear_capabilities

  subroutine manufactured_linear_validate(this, compatibility, parameters)
    class(manufactured_linear_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
  end subroutine manufactured_linear_validate

  subroutine manufactured_linear_operator(this, molecular, explicit_linear, implicit_linear)
    class(manufactured_linear_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
    explicit_linear%x = explicit_linear%x + this%explicit_scale*molecular%x
    implicit_linear%x = implicit_linear%x + this%implicit_scale*molecular%x
  end subroutine manufactured_linear_operator

  subroutine manufactured_linear_free(this)
    class(manufactured_linear_closure_t), intent(inout) :: this
  end subroutine manufactured_linear_free

  function manufactured_type(this) result(name)
    class(manufactured_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'manufactured'
  end function manufactured_type

  logical function manufactured_active(this)
    class(manufactured_closure_t), intent(in) :: this
    manufactured_active = this%active
  end function manufactured_active

  subroutine manufactured_set_active(this, active)
    class(manufactured_closure_t), intent(inout) :: this
    logical, intent(in) :: active
    this%active = active
  end subroutine manufactured_set_active

  subroutine manufactured_capabilities(this, capabilities)
    class(manufactured_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities%explicit_residual = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%projected_adjoint = .true.
    capabilities%objective_contribution = .true.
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

  pure function manufactured_objective_scale(this) result(scale)
    class(manufactured_closure_t), intent(in) :: this
    real(kind=rp) :: scale
    scale = 1.0_rp
  end function manufactured_objective_scale

  pure function manufactured_objective_energy(this, state, viscous_quadratic, &
       domain) result(value)
    class(manufactured_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), viscous_quadratic(:,:), domain
    real(kind=rp) :: value
    value = 0.0_rp
  end function manufactured_objective_energy

  logical function manufactured_includes_objective(this)
    class(manufactured_closure_t), intent(in) :: this
    manufactured_includes_objective = .false.
  end function manufactured_includes_objective

  subroutine manufactured_prepare_reference(this, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
       dt, n_steps, time_offset, outer_id, export_reference, is_root)
    class(manufactured_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_offset
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root
    reference_preparation_calls = reference_preparation_calls+1
  end subroutine manufactured_prepare_reference

  subroutine manufactured_calibrate_reference(this, simulation, basis, weights, &
       lift, mass, trial_mass, constant, linear, implicit_linear, molecular, &
       quadratic, initial_state, dt, n_steps, time_start, time_end, fit_start, &
       fit_end, output_directory, is_root)
    class(manufactured_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear
    type(matrix_t), intent(in) :: molecular, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_start, time_end, fit_start, fit_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    calibration_calls = calibration_calls+1
    calibrated_fit_start = fit_start
    calibrated_fit_end = fit_end
  end subroutine manufactured_calibrate_reference
end module rom_test_closure_component

program rom_closure_list_polymorphism_diagnostic
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use matrix, only: matrix_t
  use num_types, only: rp
  use rom_closure_contract, only: rom_closure_t, &
       rom_closure_capabilities_t, rom_objective_contribution_closure_t
  use rom_closure_list, only: rom_closure_list_t
  use rom_problem, only: rom_problem_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_test_closure_component, only: manufactured_closure_t, &
       manufactured_linear_closure_t
  use rom_test_closure_component, only: reference_preparation_calls, &
       calibration_calls, calibrated_fit_start, calibrated_fit_end
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use vector, only: vector_t
  implicit none

  type(rom_closure_list_t), pointer :: closures
  type(rom_closure_list_t) :: inactive_closures
  type(rom_closure_list_t) :: duplicate_factory_closures
  type(rom_problem_t), target :: problem_owner
  type(rom_objective_list_t) :: objectives
  class(rom_closure_t), allocatable :: closure
  class(rom_closure_t), allocatable :: linear_closure
  class(rom_closure_t), allocatable :: inactive_closure
  class(rom_objective_contribution_closure_t), pointer :: objective_closure
  type(rom_closure_capabilities_t) :: capabilities
  type(json_file) :: parameters, duplicate_parameters
  type(matrix_t) :: molecular, explicit_linear, implicit_closure
  type(simulation_t) :: simulation
  type(rom_basis_t) :: basis
  type(rom_lift_t) :: lift
  type(vector_t) :: weights, constant, initial
  type(matrix_t) :: mass, trial_mass, linear, implicit_linear, quadratic(0)
  character(len=128), allocatable :: closure_headers(:)
  real(kind=rp), allocatable :: closure_values(:)
  integer :: argc, i, ready_index, outer_index, knots_index
  character(len=1024) :: case_file

  closures => problem_owner%closure_components()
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
  allocate(closure_headers(closures%diagnostic_size()), &
       closure_values(closures%diagnostic_size()))
  call closures%diagnostic_headers(closure_headers)
  call closures%diagnostic_values(closure_values)
  ready_index = 0; outer_index = 0; knots_index = 0
  do i = 1,size(closure_headers)
     select case (trim(closure_headers(i)))
     case ('urans.ready'); ready_index = i
     case ('urans.received_outer'); outer_index = i
     case ('urans.knots'); knots_index = i
     end select
  end do
  if (min(ready_index,outer_index,knots_index) < 1) error stop &
       'URANS component diagnostics are absent from the closure list'
  if (closure_values(ready_index) /= 0.0_rp .or. &
       closure_values(outer_index) /= -1.0_rp .or. &
       closure_values(knots_index) /= 0.0_rp) error stop &
       'URANS closure diagnostics reported an unexpected empty lifecycle state'
  deallocate(closure_headers,closure_values)
  call closures%free()
  if (closures%size() /= 0) error stop 'factory closure release failed'
  allocate(manufactured_closure_t::closure)
  call closures%append(closure)
  if (allocated(closure)) error stop 'closure append did not transfer ownership'
  allocate(manufactured_linear_closure_t::linear_closure)
  call closures%append(linear_closure)
  if (allocated(linear_closure)) error stop 'linear closure append did not transfer ownership'
  allocate(manufactured_linear_closure_t::linear_closure)
  call closures%append(linear_closure)
  if (allocated(linear_closure)) error stop 'second linear closure append failed'
  if (closures%size() /= 3 .or. .not. closures%has_type('manufactured') .or. &
       .not. closures%has_type('manufactured_linear')) &
       error stop 'repeated polymorphic closure instances were not retained'
  call closures%capabilities(capabilities)
  if (.not. capabilities%explicit_residual .or. &
       .not. capabilities%exact_discrete_adjoint) &
       error stop 'polymorphic closure capabilities were not aggregated'
  if (.not. closures%capability_cardinality_valid()) &
       error stop 'one objective and repeated linear closures should compose'
  call molecular%init(1,1)
  call explicit_linear%init(1,1)
  call implicit_closure%init(1,1)
  molecular%x = 4.0_rp
  explicit_linear%x = 0.0_rp
  implicit_closure%x = 0.0_rp
  call closures%add_operator_contributions( &
       molecular,explicit_linear,implicit_closure)
  if (abs(explicit_linear%x(1,1)-12.0_rp) > 1.0e-12_rp .or. &
       abs(implicit_closure%x(1,1)) > 1.0e-12_rp) &
       error stop 'independent closure residual contributions did not compose'
  reference_preparation_calls = 0
  call closures%prepare_reference(simulation,basis,weights,lift,mass,trial_mass, &
       constant,linear,implicit_linear,quadratic,initial,0.1_rp,1,0.0_rp,0, &
       .false.,.true.)
  if (reference_preparation_calls /= 1) &
       error stop 'generic closure reference preparation dispatch failed'
  calibration_calls = 0
  call closures%calibrate_reference(simulation,basis,weights,lift,objectives, &
       mass,trial_mass,constant,linear,implicit_linear,molecular,quadratic, &
       initial,0.1_rp,1,1.0_rp,4.0_rp,'',.true.)
  if (calibration_calls /= 1 .or. calibrated_fit_start /= 1.0_rp .or. &
       calibrated_fit_end /= 4.0_rp) &
       error stop 'generic closure calibration dispatch/window failed'
  allocate(manufactured_closure_t::closure)
  call closures%append(closure)
  if (closures%capability_cardinality_valid()) error stop &
       'multiple objective-capable closures must not be silently reduced to one'
  call closures%free()
  allocate(manufactured_closure_t::inactive_closure)
  select type (item => inactive_closure)
  type is (manufactured_closure_t)
     call item%set_active(.false.)
  end select
  call inactive_closures%append(inactive_closure)
  if (.not. inactive_closures%capability_cardinality_valid()) error stop &
       'inactive closure must not count as a required active capability'
  call inactive_closures%objective_contribution(objective_closure)
  if (associated(objective_closure)) error stop &
       'inactive closure must not provide an objective contribution'
  call inactive_closures%free()

  ! CASE factory construction must preserve same-type instances and their
  ! independent fixed scales, not only permit test-only append operations.
  call duplicate_parameters%load_from_string( &
       '{"optimization":{"solver":{"rom":{"closures":['// &
       '{"type":"eddy_viscosity","mode":"fixed","ratio":0.1,'// &
       '"include_in_objective":false},'// &
       '{"type":"eddy_viscosity","mode":"fixed","ratio":0.2,'// &
       '"include_in_objective":false}]}}}}')
  call duplicate_factory_closures%configure(duplicate_parameters,'none')
  if (duplicate_factory_closures%size() /= 2 .or. &
       .not. duplicate_factory_closures%has_type('eddy_viscosity')) &
       error stop 'closure factory discarded repeated same-type CASE entries'
  allocate(closure_values(duplicate_factory_closures%diagnostic_size()))
  call duplicate_factory_closures%diagnostic_values(closure_values)
  if (abs(closure_values(1)-0.1_rp) > 1.0e-12_rp .or. &
       abs(closure_values(5)-0.2_rp) > 1.0e-12_rp) &
       error stop 'same-type CASE closures did not retain independent scales'
  if (.not. duplicate_factory_closures%capability_cardinality_valid()) &
       error stop 'non-objective fixed closures should compose in the list'
  deallocate(closure_values)
  call duplicate_factory_closures%free()
  call molecular%free()
  call explicit_linear%free()
  call implicit_closure%free()
  call closures%free()
  if (closures%size() /= 0) error stop 'closure list failed to release instances'
  call problem_owner%free()
  write(*,'(A)') 'ROM test-only closure polymorphism passed'
end program rom_closure_list_polymorphism_diagnostic
