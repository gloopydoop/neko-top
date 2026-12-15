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
  use brinkman_design, only: brinkman_design_t
  use simulation_m, only: simulation_t
  use problem, only: problem_t
  use constraint, only: constraint_t
  use volume_constraint, only: volume_constraint_t
  use vector, only: vector_t
  use vector_math, only: vector_glsc2
  use matrix, only: matrix_t
  use objective, only: objective_rom_definition_t
  use rom_problem, only: rom_problem_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_closure_list, only: rom_closure_list_t
  use rom_output, only: rom_output_t, rom_output_metadata_t, &
       rom_output_diagnostics_t
  use user, only: user_setup
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(json_file) :: parameters, design_parameters, constraint_parameters
  type(simulation_t) :: simulation
  type(problem_t) :: fom_problem
  type(rom_problem_t), target :: rom_problem
  type(rom_objective_list_t), pointer :: objective_list
  type(rom_closure_list_t), pointer :: closure_list
  type(rom_output_t) :: diagnostic_output
  type(rom_output_metadata_t) :: output_metadata
  type(rom_output_diagnostics_t) :: output_diagnostics
  class(constraint_t), allocatable :: volume_constraint
  class(design_t), allocatable :: design
  type(vector_t) :: constraint_values, design_values, direction, mapped_gradient
  type(matrix_t) :: constraint_sensitivities, basis_states
  type(objective_rom_definition_t) :: definition
  character(len=:), allocatable :: kind
  character(len=128), allocatable :: log_headers(:)
  real(kind=rp), allocatable :: log_values(:)
  real(kind=rp), allocatable :: saved_constraint_values(:)
  real(kind=rp), allocatable :: saved_constraint_sensitivities(:,:)
  real(kind=rp), allocatable :: saved_design(:)
  real(kind=rp) :: output_constraints(2)
  real(kind=rp) :: expected_weight, expected_start, expected_end
  real(kind=rp) :: expected_reference
  real(kind=rp) :: fd_plus, fd_minus, fd_value, mapped_pairing, epsilon_fd
  integer :: argc, n_objectives, n_constraints, i, workspace_arrays
  logical :: found
  character(len=1024) :: case_file
  character(len=4096) :: output_header, output_row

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

  ! Add a mapped design-only native constraint. Its RAMP mapping is owned by
  ! the existing Neko-TOP constraint, and its derivative is checked in the
  ! Brinkman design's mass-weighted directional convention.
  allocate(volume_constraint_t::volume_constraint)
  call constraint_parameters%load_from_string( &
       '{"name":"ROM diagnostic mapped volume",'// &
       '"mask_name":"optimization_domain","limit":0.5,'// &
       '"is_max":true,"mapping":[{"type":"RAMP","f_max":10.0,"q":3.0}]}')
  select type (constraint => volume_constraint)
  type is (volume_constraint_t)
     call constraint%init_json_sim(constraint_parameters,design,simulation)
  end select
  call fom_problem%add_constraint(volume_constraint)

  call design_values%init(design%size())
  call direction%init(design%size())
  call mapped_gradient%init(design%size())
  call design%get_values(design_values)
  allocate(saved_design(design%size()))
  saved_design = design_values%x
  design_values = 0.4_rp
  direction = 1.0_rp
  call design%update_design(design_values)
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

  mapped_gradient%x = constraint_sensitivities%x(n_constraints,:)
  select type (brinkman => design)
  type is (brinkman_design_t)
     call brinkman%convert_to_directional_derivative(mapped_gradient)
  class default
     call neko_error('mapped constraint diagnostic requires a Brinkman design')
  end select
  mapped_pairing = vector_glsc2(mapped_gradient,direction)
  epsilon_fd = 1.0e-6_rp
  design_values = 0.4_rp + epsilon_fd
  call design%update_design(design_values)
  call fom_problem%evaluate_constraints( &
       design,constraint_values,constraint_sensitivities)
  fd_plus = constraint_values%x(n_constraints)
  design_values = 0.4_rp - epsilon_fd
  call design%update_design(design_values)
  call fom_problem%evaluate_constraints( &
       design,constraint_values,constraint_sensitivities)
  fd_minus = constraint_values%x(n_constraints)
  fd_value = (fd_plus-fd_minus)/(2.0_rp*epsilon_fd)
  write(*,'(A,3(1X,ES16.8))') 'MAPPED_CONSTRAINT_PAIRING', &
       fd_value,mapped_pairing,abs(fd_value-mapped_pairing)
  if (abs(mapped_pairing-fd_value) > &
       2.0e-6_rp*max(1.0_rp,abs(fd_value))) &
       call neko_error('native mapped constraint sensitivity failed its FD pairing')
  design_values%x = saved_design
  call design%update_design(design_values)
  call fom_problem%evaluate_constraints( &
       design,constraint_values,constraint_sensitivities)
  saved_constraint_values = constraint_values%x
  saved_constraint_sensitivities = constraint_sensitivities%x

  call rom_problem%init_from_json(parameters,fom_problem)
  objective_list => rom_problem%objective_functions()
  closure_list => rom_problem%closure_components()
  if (closure_list%size() /= 0) call neko_error( &
       'empty CASE closure list created a runtime closure instance')
  call rom_problem%sync_objective_weights(fom_problem)
  call objective_list%validate_fom_log(fom_problem)
  if (objective_list%size() /= n_objectives) &
       call neko_error('ROM objective count differs from initialized FOM list')
  if (objective_list%get_log_size() < 2*n_objectives) &
       call neko_error('ROM objective list omitted functional log fields')
  call basis_states%init(2,3)
  basis_states%x = 0.0_rp
  call objective_list%prepare_basis_cotangents( &
       basis_states,0.0_rp,0.1_rp,2,1.0_rp)
  do i = 1,n_objectives
     kind = objective_list%instance_kind(i)
     workspace_arrays = objective_list%basis_cotangent_workspace_arrays(i)
     if (trim(kind) == 'scalar_mixing') then
        if (workspace_arrays /= 0) call neko_error( &
             'scalar objective allocated an unrelated velocity cotangent workspace')
     else if (workspace_arrays /= 2) then
        call neko_error('active velocity objective did not own its cotangent moments')
     end if
  end do
  allocate(log_headers(objective_list%get_log_size()), &
       log_values(objective_list%get_log_size()))
  call objective_list%get_log_headers(log_headers)
  call objective_list%get_log_values(log_values)
  if (any(.not. ieee_is_finite(log_values))) &
       call neko_error('ROM objective log returned nonfinite values')

  do i = 1,n_objectives
     call fom_problem%get_rom_objective_definition(i,definition)
     if (.not. definition%supported) call neko_error( &
          'native objective is unsupported by the ROM adapter: '//trim(definition%kind))
     kind = objective_list%instance_kind(i)
     if (trim(kind) /= trim(definition%kind) .or. &
          abs(objective_list%weight(i)-definition%weight) > &
          10.0_rp*epsilon(1.0_rp) .or. &
          abs(objective_list%window_start_at(i)- &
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
     call objective_list%set_weight(i,-real(i,rp))
  end do
  call rom_problem%sync_objective_weights(fom_problem)
  do i = 1,n_objectives
     call fom_problem%get_rom_objective_definition(i,definition)
     if (objective_list%weight(i) /= definition%weight) &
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

  ! The general ROM output path must serialize the complete design-only
  ! constraint vector without assuming a volume constraint or its name.
  call diagnostic_output%initialize(design,simulation,0,.false.,.false., &
       output_metadata)
  call diagnostic_output%prepare_inner(0)
  output_constraints = [0.125_rp,-0.25_rp]
  call diagnostic_output%write_inner_diagnostics(0,0,1.0_rp, &
       output_constraints,0.1_rp,0.2_rp,0.3_rp,output_diagnostics)
  open(newunit=i,file='rom_output/outer_000/objective_diagnostics_inner_000.csv', &
       status='old',action='read')
  read(i,'(A)') output_header
  read(i,'(A)') output_row
  close(i)
  if (index(output_header,'constraint_1') == 0 .or. &
       index(output_header,'constraint_2') == 0 .or. &
       index(output_header,'volume_constraint') /= 0 .or. &
       index(output_row,'  1.2500000000000000E-01') == 0 .or. &
       index(output_row,' -2.5000000000000000E-01') == 0) &
       call neko_error('ROM output did not preserve generic constraint columns')
  call diagnostic_output%free()

  call rom_problem%free()
  call basis_states%free()
  call constraint_values%free()
  call constraint_sensitivities%free()
  call design_values%free()
  call direction%free()
  call mapped_gradient%free()
  deallocate(saved_design)
  call fom_problem%free()
  call design%free()
  call simulation%free()
  call neko_finalize()
  write(*,'(A,I0)') 'NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED ',n_objectives
end program rom_objective_definition_diagnostic
