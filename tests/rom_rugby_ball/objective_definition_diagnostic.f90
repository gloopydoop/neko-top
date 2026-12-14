!> Verify reduced objective adapters reuse initialized FOM definitions and
!! that design-only constraints continue through Neko-TOP's functional list.
program rom_objective_definition_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use json_utils, only: json_get
  use design, only: design_t, design_factory
  use simulation_m, only: simulation_t
  use problem, only: problem_t
  use constraint, only: constraint_t
  use volume_constraint, only: volume_constraint_t
  use vector, only: vector_t
  use matrix, only: matrix_t
  use objective, only: objective_rom_definition_t
  use rom_problem, only: rom_problem_t
  use user, only: user_setup
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(json_file) :: parameters, design_parameters
  type(simulation_t) :: simulation
  type(problem_t) :: fom_problem
  type(rom_problem_t) :: rom_problem
  class(constraint_t), allocatable :: volume_constraint
  class(design_t), allocatable :: design
  type(vector_t) :: constraint_values
  type(matrix_t) :: constraint_sensitivities, basis_states
  type(objective_rom_definition_t) :: definition
  character(len=:), allocatable :: kind
  character(len=128), allocatable :: log_headers(:)
  real(kind=rp), allocatable :: log_values(:)
  real(kind=rp), allocatable :: saved_constraint_values(:)
  real(kind=rp), allocatable :: saved_constraint_sensitivities(:,:)
  real(kind=rp) :: expected_weight, expected_start, expected_end
  real(kind=rp) :: expected_reference
  integer :: argc, n_objectives, n_constraints, i, workspace_arrays
  logical :: found
  character(len=1024) :: case_file

  argc = command_argument_count()
  if (argc /= 1) call neko_error( &
       'Usage: objective_definition_diagnostic CASE')
  call get_command_argument(1,case_file)

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  ! This diagnostic validates the initialized functional interfaces, not the
  ! external POD/SST streaming protocol. Keep the CASE objectives unchanged
  ! while selecting the ordinary checkpoint recovery and no closure instances.
  call parameters%update('state_recovery.type','checkpoint',found)
  call parameters%remove('optimization.solver.rom.closures')
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  call json_get(parameters,'optimization.design',design_parameters)
  call design_factory(design,design_parameters,simulation)
  call fom_problem%init(parameters,design,simulation)

  call parameters%info('optimization.objectives',n_children=n_objectives)
  if (n_objectives < 1) call neko_error( &
       'objective definition diagnostic requires a native objective')
  if (fom_problem%get_n_objectives() < n_objectives .or. &
       fom_problem%get_n_objectives() > n_objectives+1) &
       call neko_error('initialized FOM objective count is inconsistent with CASE')

  ! Add a design-only native constraint and evaluate it before ROM setup.
  allocate(volume_constraint_t::volume_constraint)
  select type (constraint => volume_constraint)
  type is (volume_constraint_t)
     call constraint%init_from_components(design,simulation, &
          'ROM diagnostic volume','',.true.,0.5_rp)
  end select
  call fom_problem%add_constraint(volume_constraint)
  n_constraints = fom_problem%get_n_constraints()
  call constraint_values%init(n_constraints)
  call constraint_sensitivities%init(n_constraints,design%size())
  call fom_problem%evaluate_constraints( &
       design,constraint_values,constraint_sensitivities)
  if (any(.not. ieee_is_finite(constraint_values%x)) .or. &
       any(.not. ieee_is_finite(constraint_sensitivities%x))) &
       call neko_error('native constraint evaluation returned nonfinite data')
  allocate(saved_constraint_values(n_constraints), &
       saved_constraint_sensitivities(n_constraints,design%size()))
  saved_constraint_values = constraint_values%x
  saved_constraint_sensitivities = constraint_sensitivities%x

  call rom_problem%init_from_json(parameters,fom_problem)
  if (rom_problem%objectives%size() /= n_objectives) &
       call neko_error('ROM objective count differs from initialized FOM list')
  if (rom_problem%objectives%get_log_size() < 2*n_objectives) &
       call neko_error('ROM objective list omitted functional log fields')
  call basis_states%init(2,3)
  basis_states%x = 0.0_rp
  call rom_problem%objectives%prepare_basis_cotangents( &
       basis_states,0.0_rp,0.1_rp,2,1.0_rp)
  do i = 1,n_objectives
     kind = rom_problem%objectives%instance_kind(i)
     workspace_arrays = rom_problem%objectives%basis_cotangent_workspace_arrays(i)
     if (trim(kind) == 'scalar_mixing') then
        if (workspace_arrays /= 0) call neko_error( &
             'scalar objective allocated an unrelated velocity cotangent workspace')
     else if (workspace_arrays /= 2) then
        call neko_error('active velocity objective did not own its cotangent moments')
     end if
  end do
  allocate(log_headers(rom_problem%objectives%get_log_size()), &
       log_values(rom_problem%objectives%get_log_size()))
  call rom_problem%objectives%get_log_headers(log_headers)
  call rom_problem%objectives%get_log_values(log_values)
  if (any(.not. ieee_is_finite(log_values))) &
       call neko_error('ROM objective log returned nonfinite values')

  do i = 1,n_objectives
     call fom_problem%get_rom_objective_definition(i,definition)
     if (.not. definition%supported) call neko_error( &
          'native objective is unsupported by the ROM adapter: '//trim(definition%kind))
     kind = rom_problem%objectives%instance_kind(i)
     if (trim(kind) /= trim(definition%kind) .or. &
          abs(rom_problem%objectives%weight(i)-definition%weight) > &
          10.0_rp*epsilon(1.0_rp) .or. &
          abs(rom_problem%objectives%window_start_at(i)- &
          real(definition%start_time,rp)) > 10.0_rp*epsilon(1.0_rp)) &
          call neko_error('ROM adapter differs from initialized FOM objective')
     if (allocated(definition%name)) then
        if (len_trim(definition%name) > 0) then
           if (trim(log_headers(2*i-1)) /= trim(definition%name)) &
                call neko_error('ROM objective log name differs from FOM definition')
        end if
     end if
     expected_start = real(definition%start_time,rp)
     expected_end = real(definition%end_time,rp)
     expected_weight = definition%weight
     expected_reference = definition%scalar_reference
     if (.not. ieee_is_finite(expected_start) .or. &
          .not. ieee_is_finite(expected_end) .or. &
          .not. ieee_is_finite(expected_weight) .or. &
          .not. ieee_is_finite(expected_reference)) &
          call neko_error('native objective definition contains nonfinite settings')
  end do

  ! Weight synchronization must restore the authoritative continuation value.
  do i = 1,n_objectives
     call rom_problem%objectives%set_weight(i,-real(i,rp))
  end do
  call rom_problem%sync_objective_weights(fom_problem)
  do i = 1,n_objectives
     call fom_problem%get_rom_objective_definition(i,definition)
     if (rom_problem%objectives%weight(i) /= definition%weight) &
          call neko_error('ROM objective weight sync lost the FOM continuation value')
  end do

  ! ROM initialization must not alter values or mapped raw gradients of the
  ! design-only constraints evaluated by the ordinary Neko-TOP problem.
  call fom_problem%evaluate_constraints( &
       design,constraint_values,constraint_sensitivities)
  if (maxval(abs(constraint_values%x-saved_constraint_values)) > &
       10.0_rp*epsilon(1.0_rp) .or. &
       maxval(abs(constraint_sensitivities%x-saved_constraint_sensitivities)) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM initialization changed native constraint evaluation')

  call rom_problem%free()
  call basis_states%free()
  call constraint_values%free()
  call constraint_sensitivities%free()
  call fom_problem%free()
  call design%free()
  call simulation%free()
  call neko_finalize()
  write(*,'(A,I0)') 'NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED ',n_objectives
end program rom_objective_definition_diagnostic
