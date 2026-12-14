!> Verify reduced objective adapters read definitions from native objectives.
program rom_objective_definition_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use json_utils, only: json_extract_item, json_get, json_get_or_default
  use design, only: design_t, design_factory
  use simulation_m, only: simulation_t
  use problem, only: problem_t
  use constraint, only: constraint_t
  use volume_constraint, only: volume_constraint_t
  use vector, only: vector_t
  use matrix, only: matrix_t
  use objective, only: objective_rom_definition_t
  use rom_problem, only: rom_problem_t
  use rom_objectives, only: rom_volume_constraint_t, rom_objective_config_t, &
       rom_quadratic_gradient, rom_objective_values_t, &
       rom_objective_pullback_moments_t
  use rom_operators, only: rom_operators_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_basis_projection, only: rom_restrict_scalar_basis
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use user, only: user_setup
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(json_file) :: parameters, design_parameters, item, closure_parameters
  type(simulation_t) :: simulation
  type(problem_t) :: problem
  type(rom_problem_t) :: rom_problem
  type(rom_volume_constraint_t) :: rom_volume
  type(rom_volume_constraint_t) :: rom_volume_design
  type(rom_objective_config_t) :: objective_config
  type(rom_eddy_viscosity_closure_t) :: eddy_closure
  class(constraint_t), allocatable :: volume_constraint
  type(vector_t) :: constraint_values
  type(vector_t) :: constraint_weights, constraint_mask, constraint_design
  type(vector_t) :: design_owner_weights, design_owner_raw
  type(matrix_t) :: constraint_sensitivities, rom_gradient
  class(design_t), allocatable :: design
  type(objective_rom_definition_t) :: definition
  character(len=:), allocatable :: expected_kind, expected_mask
  real(kind=rp) :: expected_start, expected_end, expected_reference, expected_weight
  real(kind=rp) :: expected_viscous_weight, expected_brinkman_weight
  real(kind=rp) :: expected_scalar_weight
  real(kind=rp) :: constraint_gradient_array(2)
  real(kind=rp) :: fit_start, fit_end
  real(kind=rp) :: state_check(2), linear_check(2), quadratic_check(2,2)
  real(kind=rp) :: gradient_check(2), gradient_expected(2)
  integer :: argc, n_objectives, i
  integer :: scalar_rows, scalar_point
  real(kind=rp), allocatable :: coupled_basis_check(:, :), scalar_basis_check(:, :)
  real(kind=rp) :: scalar_projection_error
  logical :: found, fit_required
  character(len=1024) :: case_file

  argc = command_argument_count()
  if (argc /= 1) call neko_error('Usage: objective_definition_diagnostic CASE')
  call get_command_argument(1, case_file)
  call neko_init()
  block
    type(rom_objective_config_t) :: config_check
    type(rom_objective_values_t) :: values_check
    type(rom_objective_pullback_moments_t) :: pullback_moments_check
    type(rom_operators_t) :: operators_check
    type(rom_operators_t) :: assembly_operators_check
    type(rom_basis_t) :: basis_check
    type(rom_basis_t) :: assembly_basis_check
    type(rom_lift_t) :: assembly_lift_check
    type(matrix_t) :: states_check, running_check, cost_aa_check
    type(matrix_t) :: enriched_running_check
    type(matrix_t) :: mass_check, cached_scalar_check
    type(vector_t) :: terminal_check, enriched_terminal_check, cost_a_check
    type(vector_t) :: weights_check
    real(kind=rp) :: projected_cache_hit, scalar_mixing_cache_hit
    real(kind=rp) :: scalar_transport_cache_hit
    type(vector_t), target :: velocity_mode_check(1,1), scalar_mode_check(1)
    type(vector_t), target :: assembly_velocity_modes(3,1)
    type(vector_t), target :: assembly_test_modes(3,1)
    type(vector_t), target :: assembly_velocity_gradients(3,1,3)
    type(vector_t) :: assembly_mask
    type(vector_t) :: assembly_chi, assembly_objective_lift, assembly_enriched_lift
    type(matrix_t) :: assembly_objective_brinkman, assembly_enriched_brinkman
    integer :: j
    real(kind=rp) :: assembly_objective_constant
    real(kind=rp) :: expected_value, expected_gradient
    real(kind=rp) :: closure_energy, closure_gradient
    real(kind=rp), allocatable :: family_modes(:,:), family_mass(:)
    real(kind=rp) :: family_norms(2), family_crosses(2)
    integer :: family_indices(2), family_retained
    logical :: family_success

    call states_check%init(1,2)
    states_check%x(:,1) = 0.1_rp
    states_check%x(:,2) = 0.7_rp
    call running_check%init(1,1); running_check%x = 0.0_rp
    call terminal_check%init(1); terminal_check%x = 0.0_rp
    call cost_aa_check%init(1,1); cost_aa_check%x = 0.0_rp
    call cost_a_check%init(1); cost_a_check%x = 0.0_rp
    call operators_check%viscous_constant%init(1)
    call operators_check%viscous_linear%init(1)
    call operators_check%viscous_quadratic%init(1,1)
    operators_check%viscous_constant%x(1) = 0.2_rp
    operators_check%viscous_linear%x(1) = 0.4_rp
    operators_check%viscous_quadratic%x(1,1) = 1.3_rp
    call config_check%configure_presence(.true.,.false.,.false.)
    call config_check%configure_weights(2.0_rp,0.0_rp,0.0_rp)
    call config_check%configure_window('viscous_dissipation',0.0_rp,1.0_rp)
    call assembly_mask%init(1); assembly_mask%x = 3.0_rp
    call config_check%set_prepared_mask('viscous_dissipation',assembly_mask,2.0_rp)
    call config_check%evaluate_trajectory(operators_check,states_check, &
         0.0_rp,1.0_rp,1.0_rp,1,eddy_closure,.false., &
         running_check,terminal_check,enriched_running_check, &
         enriched_terminal_check,cost_a_check,cost_aa_check,values_check)
    expected_value = 0.5_rp*(0.2_rp+2.0_rp*0.4_rp*0.7_rp+1.3_rp*0.7_rp**2)/2.0_rp
    expected_gradient = 2.0_rp*(0.4_rp+1.3_rp*0.7_rp)/2.0_rp
    if (abs(values_check%objective-2.0_rp*expected_value) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(values_check%viscous-expected_value) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(terminal_check%x(1)-expected_gradient) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM objective trajectory evaluator changed value or gradient')
    call closure_parameters%deserialize( &
         '{"mode":"fixed","ratio":2.0,"include_in_objective":true}')
    call eddy_closure%configure_from_json('none',closure_parameters)
    call eddy_closure%prepare_calibration(fit_required)
    closure_energy = 0.5_rp*eddy_closure%effective_scale()*1.3_rp*0.7_rp**2/2.0_rp
    closure_gradient = 2.0_rp*(0.4_rp+3.0_rp*1.3_rp*0.7_rp)/2.0_rp
    call config_check%evaluate_trajectory(operators_check,states_check, &
         0.0_rp,1.0_rp,1.0_rp,1,eddy_closure,.false.,running_check, &
         terminal_check,enriched_running_check,enriched_terminal_check, &
         cost_a_check,cost_aa_check,values_check)
    if (abs(values_check%viscous-expected_value-closure_energy) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(values_check%viscous_closure-closure_energy) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(values_check%objective-2.0_rp*(expected_value+closure_energy)) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(terminal_check%x(1)-closure_gradient) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('Eddy closure energy or derivative contribution changed')
    call closure_parameters%deserialize( &
         '{"mode":"fixed","ratio":2.0,"include_in_objective":false}')
    call eddy_closure%configure_from_json('none',closure_parameters)
    call config_check%evaluate_trajectory(operators_check,states_check, &
         0.0_rp,1.0_rp,1.0_rp,1,eddy_closure,.false.,running_check, &
         terminal_check,enriched_running_check,enriched_terminal_check, &
         cost_a_check,cost_aa_check,values_check)
    if (abs(values_check%viscous-expected_value) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(values_check%viscous_closure-closure_energy) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(values_check%objective-2.0_rp*expected_value) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(terminal_check%x(1)-expected_gradient) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('Eddy objective inclusion policy changed')
    call config_check%pullback_moments(states_check,0.0_rp,1.0_rp,1, &
         2.0_rp,1.0_rp,0.4_rp,pullback_moments_check)
    call config_check%pullback_moments(states_check,0.0_rp,1.0_rp,1, &
         2.0_rp,1.0_rp,0.4_rp,pullback_moments_check)
    if (abs(pullback_moments_check%viscous_first(1)-0.28_rp) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(pullback_moments_check%viscous_second(1,1)-0.196_rp) > &
         10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM objective pullback moments changed windowed coefficients')
    call weights_check%init(1); weights_check%x = 2.0_rp
    call velocity_mode_check(1,1)%init(1); velocity_mode_check(1,1)%x = 3.0_rp
    call scalar_mode_check(1)%init(1); scalar_mode_check(1)%x = 4.0_rp
    basis_check%velocity_modes => velocity_mode_check
    basis_check%scalar_modes => scalar_mode_check
    basis_check%scalar_metric_weight = 0.5_rp
    call mass_check%init(1,1); call cached_scalar_check%init(1,1)
    cached_scalar_check%x = 16.0_rp
    call basis_check%assemble_trial_metric(weights_check,mass_check)
    if (abs(mass_check%x(1,1)-34.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM coupled state mass assembly changed its scalar metric')
    call basis_check%assemble_trial_metric(weights_check,mass_check,cached_scalar_check)
    if (abs(mass_check%x(1,1)-34.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM cached state mass assembly changed its scalar metric')

    ! Exercise the objective owner's production assembly path and CPU cache.
    do i = 1,3
       call assembly_velocity_modes(i,1)%init(1)
       assembly_velocity_modes(i,1)%x = 0.0_rp
       call assembly_test_modes(i,1)%init(1)
       assembly_test_modes(i,1)%x = 0.0_rp
       do j = 1,3
          call assembly_velocity_gradients(i,1,j)%init(1)
          assembly_velocity_gradients(i,1,j)%x = 0.0_rp
          call assembly_lift_check%gradient_vectors(i,j)%init(1)
          assembly_lift_check%gradient_vectors(i,j)%x = 0.0_rp
       end do
    end do
    assembly_velocity_gradients(1,1,1)%x = 4.0_rp
    assembly_lift_check%gradient_vectors(1,1)%x = 1.0_rp
    assembly_velocity_modes(1,1)%x = 4.0_rp
    assembly_test_modes(1,1)%x = 2.0_rp
    call assembly_lift_check%velocity_vectors(1)%init(1)
    call assembly_lift_check%velocity_vectors(2)%init(1)
    call assembly_lift_check%velocity_vectors(3)%init(1)
    assembly_lift_check%velocity_vectors(1)%x = 1.0_rp
    assembly_lift_check%velocity_vectors(2)%x = 0.0_rp
    assembly_lift_check%velocity_vectors(3)%x = 0.0_rp
    assembly_basis_check%velocity_modes => assembly_velocity_modes
    assembly_basis_check%velocity_gradients => assembly_velocity_gradients
    assembly_basis_check%test_velocity_modes => assembly_test_modes
    call assembly_operators_check%mass%init(1,1)
    call config_check%configure_presence(.true.,.false.,.false.)
    call config_check%set_prepared_mask('viscous_dissipation',assembly_mask,2.0_rp)
    call config_check%assemble_operators(assembly_operators_check, &
         assembly_basis_check,weights_check,assembly_lift_check,0.5_rp,.false.)
    if (abs(assembly_operators_check%viscous_constant%x(1)-3.0_rp) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(assembly_operators_check%viscous_linear%x(1)-12.0_rp) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(assembly_operators_check%viscous_quadratic%x(1,1)-48.0_rp) > &
         10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM objective owner changed viscous operator assembly')
    call config_check%assemble_operators(assembly_operators_check, &
         assembly_basis_check,weights_check,assembly_lift_check,0.5_rp,.false.)
    call assembly_operators_check%get_cache_hit_metrics(projected_cache_hit, &
         scalar_mixing_cache_hit,scalar_transport_cache_hit)
    if (scalar_mixing_cache_hit /= 1.0_rp) &
         call neko_error('ROM objective owner did not reuse its CPU scalar cache')
    call assembly_chi%init(1); assembly_chi%x = 0.5_rp
    call config_check%configure_presence(.true.,.true.,.false.)
    call config_check%set_prepared_mask('brinkman_dissipation',assembly_mask,2.0_rp)
    call config_check%assemble_brinkman(weights_check,assembly_chi, &
         assembly_basis_check,assembly_lift_check,assembly_objective_brinkman, &
         assembly_objective_lift,assembly_objective_constant)
    if (abs(assembly_objective_constant-3.0_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(assembly_objective_lift%x(1)-12.0_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
         abs(assembly_objective_brinkman%x(1,1)-48.0_rp) > &
         10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM objective owner changed Brinkman form assembly')
    call config_check%assemble_enriched_brinkman(weights_check,assembly_chi, &
         assembly_basis_check,assembly_lift_check,assembly_enriched_brinkman, &
         assembly_enriched_lift)
    if (abs(assembly_enriched_brinkman%x(1,1)-24.0_rp) > &
         10.0_rp*epsilon(1.0_rp) .or. &
         abs(assembly_enriched_lift%x(1)-6.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
         call neko_error('ROM objective owner changed enriched Brinkman assembly')
    allocate(family_modes(6,2),family_mass(2))
    family_modes = 0.0_rp; family_mass = 1.0_rp
    family_modes(1,1) = 1.0_rp
    family_modes(1,2) = 1.0_rp
    family_modes(2,2) = 1.0_rp
    call basis_check%prepare_projected_family(family_modes,2,3,family_mass, &
         1.0_rp,1.0e-10_rp,family_retained,family_indices,family_norms, &
         family_crosses,family_success)
    if (.not. family_success .or. family_retained /= 2 .or. &
         .not. basis_check%family_is_mass_orthonormal(family_modes,2, &
         family_mass,1.0_rp,1.0e-10_rp)) &
         call neko_error('ROM basis family preparation failed a nonorthogonal fixture')
    call states_check%free(); call running_check%free(); call terminal_check%free()
    call cost_aa_check%free(); call cost_a_check%free()
    call weights_check%free(); call velocity_mode_check(1,1)%free()
    call scalar_mode_check(1)%free(); call mass_check%free()
    call cached_scalar_check%free()
    call assembly_mask%free()
    call assembly_chi%free(); call assembly_objective_lift%free()
    call assembly_enriched_lift%free(); call assembly_objective_brinkman%free()
    call assembly_enriched_brinkman%free()
    do i = 1,3
       call assembly_velocity_modes(i,1)%free()
       call assembly_test_modes(i,1)%free()
       do j = 1,3
          call assembly_velocity_gradients(i,1,j)%free()
          call assembly_lift_check%gradient_vectors(i,j)%free()
       end do
    end do
    do i = 1,3
       call assembly_lift_check%velocity_vectors(i)%free()
    end do
    nullify(assembly_basis_check%velocity_modes, &
         assembly_basis_check%velocity_gradients, &
         assembly_basis_check%test_velocity_modes)
    call assembly_operators_check%free()
    nullify(basis_check%velocity_modes,basis_check%scalar_modes)
    deallocate(family_modes,family_mass)
    call operators_check%viscous_constant%free()
    call operators_check%viscous_linear%free()
    call operators_check%viscous_quadratic%free()
    call config_check%free_masks()
  end block
  state_check = [0.2_rp,-0.7_rp]
  linear_check = [1.0_rp,-2.0_rp]
  quadratic_check = reshape([0.3_rp,-0.4_rp,0.8_rp,0.1_rp],[2,2])
  call rom_quadratic_gradient(state_check,linear_check,quadratic_check, &
       2.5_rp,gradient_check,1.7_rp)
  gradient_expected = (linear_check+1.7_rp*matmul(quadratic_check,state_check))/2.5_rp
  if (maxval(abs(gradient_check-gradient_expected)) > 10.0_rp*epsilon(1.0_rp)) &
       call neko_error('shared ROM quadratic gradient changed its matrix action')
  block
    real(kind=rp) :: trial_state(2), test_linear(3), cross_quadratic(3,2)
    real(kind=rp) :: test_gradient(3), test_gradient_expected(3)
    trial_state = [0.2_rp,-0.7_rp]
    test_linear = [1.0_rp,-2.0_rp,0.5_rp]
    cross_quadratic = reshape([0.3_rp,-0.4_rp,0.8_rp, &
         0.1_rp,0.6_rp,-0.2_rp],[3,2])
    call rom_quadratic_gradient(trial_state,test_linear,cross_quadratic, &
         2.5_rp,test_gradient,1.7_rp)
    test_gradient_expected = (test_linear+ &
         1.7_rp*matmul(cross_quadratic,trial_state))/2.5_rp
    if (maxval(abs(test_gradient-test_gradient_expected)) > &
         10.0_rp*epsilon(1.0_rp)) &
         call neko_error('shared ROM rectangular objective gradient changed its matrix action')
  end block
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call parameters%update('unsteady', .false., found)
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  scalar_rows = simulation%scalars%scalar_fields(1)%scalar%s%dof%size()
  allocate(coupled_basis_check(4*scalar_rows,1),scalar_basis_check(scalar_rows,1))
  coupled_basis_check = 0.0_rp
  do scalar_point = 1,scalar_rows
     coupled_basis_check(3*scalar_rows+scalar_point,1) = &
          sin(real(scalar_point,rp)*0.001_rp)
  end do
  scalar_basis_check(:,1) = coupled_basis_check(3*scalar_rows+1:4*scalar_rows,1)
  call rom_restrict_scalar_basis(simulation,coupled_basis_check,1,3*scalar_rows)
  call rom_restrict_scalar_basis(simulation,scalar_basis_check,1)
  scalar_projection_error = maxval(abs( &
       coupled_basis_check(3*scalar_rows+1:4*scalar_rows,1)-scalar_basis_check(:,1)))
  if (scalar_projection_error > 10.0_rp*epsilon(1.0_rp)) &
       call neko_error('in-place coupled scalar basis restriction changed native projection')
  if (maxval(abs(coupled_basis_check(1:3*scalar_rows,1))) /= 0.0_rp) &
       call neko_error('in-place scalar basis restriction changed velocity rows')
  deallocate(coupled_basis_check,scalar_basis_check)
  call json_get(parameters, 'optimization.design', design_parameters)
  call design_factory(design, design_parameters, simulation)
  call problem%init(parameters, design, simulation)

  call parameters%info('optimization.objectives', n_children=n_objectives)
  expected_viscous_weight = 0.0_rp
  expected_brinkman_weight = 0.0_rp
  expected_scalar_weight = 0.0_rp
  if (n_objectives < 1 .or. problem%get_n_objectives() < n_objectives .or. &
       problem%get_n_objectives() > n_objectives + 1) &
       call neko_error('native objective list size changed unexpectedly')
  do i = 1, n_objectives
     call json_extract_item(parameters, 'optimization.objectives', i, item)
     call json_get(item, 'type', expected_kind)
     call json_get_or_default(item, 'mask_name', expected_mask, '')
     call json_get_or_default(item, 'start_time', expected_start, 0.0_rp)
     call json_get_or_default(item, 'end_time', expected_end, huge(0.0_rp))
     call json_get_or_default(item, 'weight', expected_weight, 1.0_rp)
     select case (trim(expected_kind))
     case ('viscous_dissipation')
        expected_viscous_weight = expected_weight
     case ('brinkman_dissipation')
        expected_brinkman_weight = expected_weight
     case ('scalar_mixing')
        expected_scalar_weight = expected_weight
     end select
     expected_reference = 0.5_rp
     if (trim(expected_kind) == 'scalar_mixing') &
          call json_get_or_default(item, 'target_concentration', &
          expected_reference, 0.5_rp)

     call problem%get_rom_objective_definition(i, definition)
     if (.not. definition%supported .or. definition%kind /= expected_kind .or. &
          definition%mask_name /= expected_mask .or. &
          real(definition%start_time,rp) /= expected_start .or. &
          real(definition%end_time,rp) /= expected_end .or. &
          definition%weight /= expected_weight .or. &
          (trim(expected_kind) == 'scalar_mixing' .and. &
          definition%scalar_reference /= expected_reference)) &
          call neko_error('ROM objective definition differs from native objective')
  end do

  ! Exercise native constraint evaluation and its raw sensitivity contract.
  allocate(volume_constraint_t::volume_constraint)
  select type (constraint => volume_constraint)
  type is (volume_constraint_t)
     call constraint%init_from_components(design, simulation, &
          'ROM diagnostic volume','',.true.,0.5_rp)
  end select
  call problem%add_constraint(volume_constraint)
  call constraint_values%init(1)
  call constraint_sensitivities%init(1,design%size())
  call problem%evaluate_constraints(design,constraint_values,constraint_sensitivities)
  if (.not. ieee_is_finite(constraint_values%x(1)) .or. &
       any(.not. ieee_is_finite(constraint_sensitivities%x))) &
       call neko_error('native constraint evaluation returned nonfinite data')

  ! Exercise the production adapter that populates ROM objective configuration.
  call rom_problem%init_from_json(parameters, problem)
  if (.not. rom_problem%objective_config%includes_viscous() .or. &
       .not. rom_problem%objective_config%includes_brinkman() .or. &
       .not. rom_problem%objective_config%includes_scalar_mixing() .or. &
       rom_problem%objective_config%scalar_reference() /= expected_reference) &
       call neko_error('ROM objective adapter did not consume native definitions')
  call rom_problem%objective_config%configure_weights(-101.0_rp,-102.0_rp,-103.0_rp)
  call rom_problem%sync_objective_weights(problem)
  if (rom_problem%objective_config%weight_value('viscous_dissipation') /= &
       expected_viscous_weight .or. &
       rom_problem%objective_config%weight_value('brinkman_dissipation') /= &
       expected_brinkman_weight .or. &
       rom_problem%objective_config%weight_value('scalar_mixing') /= expected_scalar_weight) &
       call neko_error('ROM objective weight synchronization ignored native objectives')
  call objective_config%configure_presence(.true.,.false.,.false.)
  call objective_config%configure_window('viscous_dissipation',-1.0_rp,2.0_rp)
  call objective_config%configure_presence(.true.,.true.,.false.)
  call objective_config%configure_window('brinkman_dissipation',1.0_rp,5.0_rp)
  call objective_config%fit_window(0.0_rp,4.0_rp,fit_start,fit_end)
  if (fit_start /= 0.0_rp .or. fit_end /= 4.0_rp) &
       call neko_error('eddy-viscosity objective window changed')
  call objective_config%configure_presence(.false.,.false.,.false.)
  call objective_config%fit_window(0.0_rp,4.0_rp,fit_start,fit_end)
  if (fit_start /= 0.0_rp .or. fit_end /= 4.0_rp) &
       call neko_error('eddy-viscosity empty objective window fallback changed')
  if (rom_volume%value(0.7_rp) /= -1.0_rp .or. &
       rom_volume%gradient_sign() /= 0.0_rp .or. &
       rom_volume%gradient_scale() /= 0.0_rp) &
       call neko_error('disabled ROM volume constraint changed its sentinel contract')
  if (rom_volume%evaluate_design(constraint_weights,design) /= -1.0_rp) &
       call neko_error('disabled ROM volume design evaluation changed its sentinel')
  call constraint_weights%init(2); constraint_weights%x = 1.0_rp
  call objective_config%configure_presence(.true.,.false.,.false.)
  call objective_config%prepare_masks(constraint_weights,2)
  if (objective_config%domain_value('viscous_dissipation') /= 2.0_rp .or. &
       objective_config%domain_value('brinkman_dissipation') /= 0.0_rp .or. &
       objective_config%domain_value('scalar_mixing') /= 0.0_rp .or. &
       objective_config%mask_size('viscous_dissipation') /= 2 .or. &
       objective_config%mask_size('brinkman_dissipation') /= 0 .or. &
       objective_config%mask_size('scalar_mixing') /= 0) &
       call neko_error('inactive objective masks were allocated')
  call constraint_mask%init(2); constraint_mask%x = [1.0_rp,0.5_rp]
  call constraint_design%init(2); constraint_design%x = [0.4_rp,0.8_rp]
  call rom_gradient%init(1,2)
  if (rom_volume%evaluate(constraint_weights,constraint_design) /= -1.0_rp) &
       call neko_error('disabled ROM volume evaluation changed its sentinel')
  call rom_volume%write_gradient(rom_gradient)
  if (any(rom_gradient%x /= 0.0_rp)) &
       call neko_error('disabled ROM volume gradient was not zero')
  call rom_volume%configure_policy(.true.,.true.,0.5_rp)
  call rom_volume%prepare_mask(constraint_weights,2)
  if (rom_volume%domain_measure() /= 2.0_rp) &
       call neko_error('volume constraint owner mask measure changed')
  call rom_volume%set_prepared_mask(constraint_mask,2.0_rp)
  if (abs(rom_volume%value(0.7_rp)+0.15_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
       rom_volume%gradient_sign() /= 1.0_rp .or. &
       rom_volume%gradient_scale() /= 0.5_rp) &
       call neko_error('ROM maximum volume constraint sign changed')
  call rom_volume%write_gradient(rom_gradient)
  if (maxval(abs(rom_gradient%x(1,:)-[0.5_rp,0.25_rp])) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM maximum volume gradient changed')
  call rom_volume%write_gradient_array(constraint_gradient_array)
  if (maxval(abs(constraint_gradient_array-[0.5_rp,0.25_rp])) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM maximum volume array gradient changed')
  if (abs(rom_volume%evaluate(constraint_weights,constraint_design)+0.1_rp) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM maximum volume integration changed')
  call rom_volume%configure_policy(.true.,.false.,0.5_rp)
  if (abs(rom_volume%value(0.7_rp)-0.15_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
       rom_volume%gradient_sign() /= -1.0_rp .or. &
       rom_volume%gradient_scale() /= -0.5_rp) &
       call neko_error('ROM minimum volume constraint sign changed')
  call rom_volume%write_gradient(rom_gradient)
  if (maxval(abs(rom_gradient%x(1,:)-[-0.5_rp,-0.25_rp])) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM minimum volume gradient changed')
  call rom_volume%write_gradient_array(constraint_gradient_array)
  if (maxval(abs(constraint_gradient_array-[-0.5_rp,-0.25_rp])) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM minimum volume array gradient changed')
  if (abs(rom_volume%evaluate(constraint_weights,constraint_design)-0.1_rp) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('ROM minimum volume integration changed')
  call design_owner_weights%init(design%size())
  call design_owner_raw%init(design%size())
  design_owner_weights%x = 1.0_rp
  call design%get_values(design_owner_raw)
  call rom_volume_design%configure_policy(.true.,.true.,0.5_rp)
  call rom_volume_design%set_prepared_mask(design_owner_weights, &
       real(design%size(),rp))
  if (abs(rom_volume_design%evaluate_design(design_owner_weights,design) - &
       rom_volume_design%evaluate(design_owner_weights,design_owner_raw)) > &
       10.0_rp*epsilon(1.0_rp)) &
       call neko_error('volume constraint design owner changed raw evaluation')
  call rom_volume_design%free_mask()
  call design_owner_weights%free(); call design_owner_raw%free()
  call constraint_weights%free(); call constraint_mask%free()
  call constraint_design%free()
  call rom_gradient%free()
  call rom_problem%free()
  call constraint_values%free()
  call constraint_sensitivities%free()

  write(*,'(A,I0)') 'NATIVE_ROM_OBJECTIVE_DEFINITIONS_PASSED ', n_objectives
  call problem%free()
  call design%free()
  call simulation%free()
  call neko_finalize()
end program rom_objective_definition_diagnostic
