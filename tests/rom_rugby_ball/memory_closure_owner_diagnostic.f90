!> Verify the owned memory fit recovers a known temporal defect map.
program rom_memory_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, i8
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_memory_closure, only: rom_memory_closure_t
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t, rom_linear_operator_closure_t, &
       rom_combine_closure_capabilities
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use rom_model, only: rom_model_t
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_adjoint, only: rom_adjoint_bdf1
  use utils, only: neko_error
  implicit none

  type(rom_memory_closure_t), target :: closure
  type(rom_memory_closure_t) :: linear_closure
  type(rom_eddy_viscosity_closure_t), target :: eddy
  class(rom_linear_operator_closure_t), pointer :: operator_closure
  type(json_file) :: eddy_parameters, closure_parameters
  type(rom_closure_compatibility_t) :: compatibility
  type(rom_closure_capabilities_t) :: capabilities
  type(rom_closure_capabilities_t) :: combined_capabilities
  type(rom_closure_capabilities_t) :: capability_items(3)
  type(matrix_t) :: quadratic(1)
  type(matrix_t) :: molecular, candidate
  type(matrix_t) :: fit_mass, fit_metric, fit_linear, fit_implicit
  type(matrix_t) :: fit_molecular, fit_quadratic(1)
  type(matrix_t) :: projection_mass
  type(vector_t) :: fit_constant, fit_initial
  real(kind=rp) :: fit_times(5), fit_reference(1,5), fit_value
  real(kind=rp) :: relative_error_check
  integer :: retained_rank_check
  real(kind=rp), allocatable :: history_operator_check(:,:), explicit_operator_check(:,:)
  real(kind=rp), allocatable :: target_check(:,:), predicted_check(:,:)
  real(kind=rp) :: projection_reference(1,5)
  real(kind=rp) :: mass(1,1), constant(1), linear(1,1), implicit_linear(1,1)
  real(kind=rp) :: initial(1), times(5), reference(1,5)
  integer :: indices(1), i
  real(kind=rp), parameter :: tolerance = 1.0e-12_rp
  logical :: fit_required
  logical :: found
  logical :: capability_active(3)
  character(len=1024) :: case_file

  if (command_argument_count() /= 1) &
       call neko_error('Usage: memory_closure_owner_diagnostic CASE')
  call get_command_argument(1,case_file)
  call neko_init()
  eddy_parameters = json_read_file(trim(case_file))
  call eddy_parameters%update('state_recovery.type','pod',found)
  call eddy_parameters%update('state_recovery.forward_stream.n_modes',2,found)
  call closure_parameters%deserialize( &
       '{"type":"memory","tau":0.1,"relative_ridge":0.01,'// &
       '"use_history":true}')
  call closure%configure_from_json(closure_parameters)
  if (trim(closure%closure_type()) /= 'memory' .or. .not. closure%is_active()) &
       call neko_error('memory closure runtime identity/activation changed')
  compatibility%basis_forward_modes = 2
  call closure%validate_configuration(compatibility,eddy_parameters)
  if (.not. closure%is_enabled() .or. .not. closure%uses_history()) &
       call neko_error('memory closure JSON configuration owner changed defaults')
  combined_capabilities%exact_discrete_adjoint = .true.
  combined_capabilities%projected_adjoint = .true.
  capabilities%explicit_residual = .true.
  capabilities%exact_discrete_adjoint = .true.
  capabilities%projected_adjoint = .true.
  call combined_capabilities%merge(capabilities)
  capabilities = rom_closure_capabilities_t()
  capabilities%implicit_step_matrix = .true.
  capabilities%exact_discrete_adjoint = .true.
  capabilities%projected_adjoint = .true.
  call combined_capabilities%merge(capabilities)
  if (.not. combined_capabilities%explicit_residual .or. &
       .not. combined_capabilities%implicit_step_matrix .or. &
       .not. combined_capabilities%exact_discrete_adjoint .or. &
       .not. combined_capabilities%projected_adjoint) &
       call neko_error('closure capability composition changed union/intersection semantics')
  capabilities = rom_closure_capabilities_t()
  capabilities%projected_adjoint = .false.
  call combined_capabilities%merge(capabilities)
  if (combined_capabilities%exact_discrete_adjoint .or. &
       combined_capabilities%projected_adjoint) &
       call neko_error('closure capability composition accepted an unsupported adjoint path')

  capability_items = rom_closure_capabilities_t()
  capability_items(1)%explicit_residual = .true.
  capability_items(1)%exact_discrete_adjoint = .true.
  capability_items(1)%projected_adjoint = .true.
  capability_items(2)%implicit_step_matrix = .true.
  capability_items(2)%exact_discrete_adjoint = .true.
  capability_items(2)%projected_adjoint = .true.
  capability_items(3)%projected_adjoint = .false.
  capability_active = [.true.,.true.,.false.]
  combined_capabilities = rom_combine_closure_capabilities( &
       capability_items,capability_active)
  if (.not. combined_capabilities%explicit_residual .or. &
       .not. combined_capabilities%implicit_step_matrix .or. &
       .not. combined_capabilities%exact_discrete_adjoint .or. &
       .not. combined_capabilities%projected_adjoint) &
       call neko_error('shared closure contract changed active capability aggregation')
  capability_active = .false.
  combined_capabilities = rom_combine_closure_capabilities( &
       capability_items,capability_active)
  if (.not. combined_capabilities%exact_discrete_adjoint .or. &
       .not. combined_capabilities%projected_adjoint .or. &
       combined_capabilities%explicit_residual) &
       call neko_error('closure-free capability defaults changed')
  capability_active(3) = .true.
  combined_capabilities = rom_combine_closure_capabilities( &
       capability_items,capability_active)
  if (combined_capabilities%exact_discrete_adjoint .or. &
       combined_capabilities%projected_adjoint) &
       call neko_error('shared closure contract accepted unsupported adjoints')

  call eddy%configure(0.25_rp,'none',eddy_parameters)
  if (trim(eddy%closure_type()) /= 'eddy_viscosity' .or. .not. eddy%is_active()) &
       call neko_error('eddy-viscosity closure runtime identity/activation changed')
  call eddy%prepare_calibration(fit_required)
  if (fit_required .or. .not. eddy%is_calibrated() .or. &
       eddy%effective_scale() /= 0.25_rp) &
       call neko_error('eddy-viscosity owner did not select its fixed ratio')
  call eddy%reset_calibration()
  call closure_parameters%deserialize( &
       '{"type":"eddy_viscosity","mode":"fit"}')
  call eddy%configure_from_json('none',closure_parameters)
  call eddy%capabilities(capabilities)
  if (.not. capabilities%implicit_step_matrix .or. &
       .not. capabilities%projected_adjoint .or. &
       .not. capabilities%objective_contribution) &
       call neko_error('eddy-viscosity closure capability contract is incorrect')
  call eddy%prepare_calibration(fit_required)
  if (.not. fit_required .or. eddy%is_calibrated() .or. &
       eddy%effective_scale() /= -1.0_rp) &
       call neko_error('eddy-viscosity owner did not request its configured fit')
  call quadratic(1)%init(1,1)
  call projection_mass%init(1,1); projection_mass%x = 2.0_rp
  call molecular%init(1,1); molecular%x = 0.0_rp
  call candidate%init(1,1); candidate%x = 7.0_rp
  quadratic(1)%x = 0.0_rp
  mass = 1.0_rp
  constant = 0.0_rp
  linear = 0.0_rp
  implicit_linear = 0.0_rp
  initial = 1.0_rp
  times = [0.0_rp,1.0_rp,2.0_rp,3.0_rp,4.0_rp]
  reference(1,:) = [1.0_rp,2.0_rp,4.0_rp,8.0_rp,16.0_rp]
  projection_reference(1,:) = 2.0_rp*reference(1,:)
  call closure%project_reference(projection_mass,projection_reference)
  if (maxval(abs(projection_reference-reference)) > tolerance) &
       call neko_error('memory closure reference projection changed trial coordinates')
  indices = [1]
  call closure%configure(.true.,.true.,1.0_rp,0.0_rp)
  call closure%capabilities(capabilities)
  if (.not. capabilities%explicit_residual .or. &
       .not. capabilities%auxiliary_state .or. &
       .not. capabilities%exact_discrete_adjoint .or. &
       capabilities%projected_adjoint) &
       call neko_error('memory closure capability contract is incorrect')
  if (.not. closure%needs_fit()) &
       call neko_error('enabled unfitted memory closure did not request its fit')
  call closure%configure(.true.,.true.,1.0_rp,0.0_rp)
  call closure%fit(mass,constant,linear,implicit_linear,quadratic,initial, &
       1.0_rp,4,times,reference,indices)
  if (closure%needs_fit()) &
       call neko_error('fitted memory closure still requested a fit')
  projection_mass%x = 2.0_rp
  operator_closure => closure
  call operator_closure%add_operator_contribution(molecular,projection_mass,candidate)
  nullify(operator_closure)
  if (maxval(abs(projection_mass%x-3.0_rp)) > tolerance) &
       call neko_error('memory closure explicit operator contribution changed')
  if (maxval(abs(candidate%x-7.0_rp)) > tolerance) &
       call neko_error('memory closure modified the implicit derivative block')

  call closure%copy_fit_result(explicit_operator_check,history_operator_check, &
       target_check,predicted_check,retained_rank_check,relative_error_check)
  if (.not. closure%is_fitted() .or. .not. closure%has_fit_samples() .or. &
       .not. closure%has_history_operator() .or. &
       maxval(abs(explicit_operator_check-1.0_rp)) > tolerance .or. &
       maxval(abs(history_operator_check)) > tolerance .or. &
       maxval(abs(predicted_check-target_check)) > tolerance .or. &
       retained_rank_check /= 2 .or. relative_error_check > tolerance) &
       call neko_error('owned temporal closure did not reproduce its defect map')

  call closure%write_fit_diagnostics(reference_count=size(times), time_offset=0.0_rp, &
       outer_id=0, export_reference=.false., is_root=.false., setup_seconds=0.0_rp)
  if (closure%has_fit_samples() .or. .not. closure%is_fitted()) &
       call neko_error('memory closure diagnostic storage lifecycle is inconsistent')
  call closure%free()
  deallocate(history_operator_check,explicit_operator_check,target_check,predicted_check)
  if (closure%is_fitted()) call neko_error('freed memory closure still reports fitted')
  call linear_closure%configure(.false.,.false.,0.1_rp,0.0_rp)
  call linear_closure%fit(mass,constant,linear,implicit_linear,quadratic,initial, &
       1.0_rp,4,times,reference,indices)
  call linear_closure%copy_fit_result(explicit_operator_check,history_operator_check, &
       target_check,predicted_check,retained_rank_check,relative_error_check)
  if (maxval(abs(explicit_operator_check-1.0_rp)) > tolerance .or. &
       maxval(abs(history_operator_check)) > tolerance .or. &
       maxval(abs(predicted_check-target_check)) > tolerance) &
       call neko_error('owned temporal-only closure changed the fitted defect map')
  deallocate(history_operator_check,explicit_operator_check,target_check,predicted_check)
  projection_mass%x = 2.0_rp
  candidate%x = 7.0_rp
  call linear_closure%add_operator_contribution(molecular,projection_mass,candidate)
  if (maxval(abs(projection_mass%x-2.0_rp)) > tolerance) &
       call neko_error('disabled memory closure modified the reduced linear block')
  if (maxval(abs(candidate%x-7.0_rp)) > tolerance) &
       call neko_error('disabled memory closure modified the implicit block')
  call linear_closure%free()
  block
    integer :: memory_indices(1)
    real(kind=rp) :: memory_operator(2,1), state(2), memory_state(1)
    real(kind=rp) :: residual(2), next_adjoint(2), current_adjoint(2)
    real(kind=rp) :: lambda(2), pz(1), pullback(1)
    memory_indices = [1]
    memory_operator(:,1) = [2.0_rp,3.0_rp]
    call closure%set_runtime(memory_indices,memory_operator,2.0_rp)
    state = [3.0_rp,4.0_rp]
    call closure%init_state(state,memory_state)
    if (abs(memory_state(1)-3.0_rp) > tolerance .or. &
         abs(closure%memory_alpha(1.0_rp)-2.0_rp/3.0_rp) > tolerance .or. &
         abs(closure%memory_beta(1.0_rp)-1.0_rp/3.0_rp) > tolerance) &
         call neko_error('memory closure initial state or BDF1 factors changed')
    state = [4.0_rp,5.0_rp]
    call closure%advance_state(state,memory_state,1.0_rp)
    residual = 0.0_rp
    call closure%add_explicit_residual(state,memory_state,residual)
    if (maxval(abs(memory_state-[10.0_rp/3.0_rp])) > tolerance .or. &
         maxval(abs(residual-[-4.0_rp/3.0_rp,-2.0_rp])) > tolerance) &
         call neko_error('memory closure forward residual or recurrence changed')
    next_adjoint = 0.0_rp; current_adjoint = 0.0_rp
    lambda = [2.0_rp,3.0_rp]; pz = 1.0_rp
    call closure%add_future_adjoint(next_adjoint,pz,1.0_rp)
    call closure%add_current_adjoint(current_adjoint,lambda,pz,pullback,1.0_rp,1)
    if (maxval(abs(next_adjoint-[1.0_rp/3.0_rp,0.0_rp])) > tolerance .or. &
         abs(current_adjoint(1)-2.0_rp/3.0_rp) > tolerance .or. &
         abs(pullback(1)-13.0_rp) > tolerance) &
         call neko_error('memory closure adjoint residual derivative changed')
    call closure%clear_runtime()
  end block
  call quadratic(1)%free()
  call projection_mass%free()
  call molecular%init(2,2)
  call candidate%init(2,2)
  call projection_mass%init(2,2)
  molecular%x = reshape([2.0_rp,-1.0_rp,-1.0_rp,3.0_rp],[2,2])
  candidate%x = 0.0_rp
  projection_mass%x = 5.0_rp
  call eddy%configure(0.25_rp,'none',eddy_parameters)
  call eddy%prepare_calibration(fit_required)
  operator_closure => eddy
  call operator_closure%add_operator_contribution(molecular,projection_mass,candidate)
  nullify(operator_closure)
  if (maxval(abs(candidate%x-0.25_rp*molecular%x)) > tolerance .or. &
       maxval(abs(projection_mass%x-5.0_rp)) > tolerance .or. &
       abs(eddy%energy([1.0_rp,2.0_rp],reshape([2.0_rp,0.0_rp,0.0_rp,2.0_rp], &
       [2,2]),2.0_rp)-0.625_rp) > tolerance) &
       call neko_error('eddy-viscosity owner changed its operator or energy contribution')
  call eddy%reset_calibration()
  call eddy%configure(0.0_rp,'none',eddy_parameters)
  call eddy%prepare_calibration(fit_required)
  if (eddy%energy([1.0_rp,2.0_rp],reshape([2.0_rp,0.0_rp,0.0_rp,2.0_rp], &
       [2,2]),2.0_rp) /= 0.0_rp) &
       call neko_error('disabled eddy-viscosity owner contributes nonzero energy')
  call molecular%free(); call candidate%free()

  ! Recover a known grid-aligned ratio from a manufactured BDF1 trajectory.
  call fit_mass%init(1,1); call fit_metric%init(1,1)
  call fit_linear%init(1,1); call fit_implicit%init(1,1)
  call fit_molecular%init(1,1); call fit_quadratic(1)%init(1,1)
  call fit_constant%init(1); call fit_initial%init(1)
  fit_mass%x = 1.0_rp; fit_metric%x = 1.0_rp
  fit_linear%x = 0.0_rp; fit_implicit%x = 0.0_rp
  fit_molecular%x = 1.0_rp; fit_quadratic(1)%x = 0.0_rp
  fit_constant%x = 0.0_rp; fit_initial%x = 1.0_rp
  fit_times = [0.0_rp,1.0e-3_rp,2.0e-3_rp,3.0e-3_rp,4.0e-3_rp]
  fit_reference(1,1) = fit_initial%x(1)
  do i = 2, size(fit_times)
     fit_reference(1,i) = fit_reference(1,i-1)/(1.0_rp-2.5_rp*1.0e-3_rp)
  end do
  call eddy%reset_calibration()
  call eddy%configure(-1.0_rp,'none',eddy_parameters)
  call eddy%calibrate(fit_mass,fit_metric,fit_constant,fit_linear,fit_implicit, &
       fit_molecular,fit_quadratic,fit_initial,1.0e-3_rp,4,0.0_rp,fit_times, &
       fit_reference,0.0_rp,4.0e-3_rp,'',.false.)
  fit_value = abs(eddy%effective_scale()-2.5_rp)
  if (.not. eddy%is_calibrated() .or. fit_value > tolerance .or. &
       eddy%calibration_error() > tolerance) &
       call neko_error('eddy-viscosity closure did not recover its manufactured ratio')
  call eddy%reset_calibration()
  if (eddy%is_calibrated() .or. eddy%effective_scale() /= 0.0_rp .or. &
       eddy%calibration_error() /= -1.0_rp .or. &
       eddy%requested_scale() /= -1.0_rp .or. &
       eddy%maximum_scale() /= 20.0_rp .or. .not. eddy%includes_objective()) &
       call neko_error('eddy-viscosity calibration reset changed closure policy')
  call eddy%prepare_calibration(fit_required)
  if (.not. fit_required .or. eddy%is_calibrated() .or. &
       eddy%effective_scale() /= -1.0_rp) &
       call neko_error('eddy-viscosity reset lost its fit request')
  call fit_quadratic(1)%free(); call fit_molecular%free()
  call fit_implicit%free(); call fit_linear%free(); call fit_metric%free(); call fit_mass%free()
  call fit_initial%free(); call fit_constant%free()
  block
    type(rom_model_t) :: dynamic_model
    type(rom_bdf1_integrator_t) :: integrator
    type(rom_trajectory_t) :: trajectory
    type(rom_memory_closure_t) :: auxiliary
    type(matrix_t) :: dynamic_mass, dynamic_linear, dynamic_implicit
    type(matrix_t) :: dynamic_quadratic(1), running_gradient, adjoint
    type(vector_t) :: dynamic_constant, dynamic_initial, terminal_gradient
    real(kind=rp) :: expected_state, expected_memory, residual_value
    real(kind=rp) :: plus_value, minus_value, finite_difference, eps
    integer :: step
    call dynamic_mass%init(1,1); dynamic_mass%x = 1.0_rp
    call dynamic_linear%init(1,1); dynamic_linear%x = 0.0_rp
    call dynamic_implicit%init(1,1); dynamic_implicit%x = 0.0_rp
    call dynamic_quadratic(1)%init(1,1); dynamic_quadratic(1)%x = 0.0_rp
    call dynamic_constant%init(1); dynamic_constant%x = 0.4_rp
    call dynamic_initial%init(1); dynamic_initial%x = 1.0_rp
    call dynamic_model%init(dynamic_mass,dynamic_constant,dynamic_linear, &
         dynamic_quadratic,dynamic_implicit)
    call auxiliary%set_runtime([1],reshape([0.3_rp],[1,1]),0.5_rp)
    call trajectory%init(1,2,dynamic_model%revision,0_i8,0.0_rp,0.1_rp, &
         auxiliary_state_rank=1)
    call integrator%forward(dynamic_model,dynamic_initial,0.1_rp,trajectory, &
         auxiliary=auxiliary)
    expected_state = 1.0_rp; expected_memory = 1.0_rp
    do step = 1,2
       residual_value = 0.4_rp+0.3_rp*(expected_memory-expected_state)
       expected_state = expected_state+0.1_rp*residual_value
       expected_memory = (0.5_rp/(0.5_rp+0.1_rp))*expected_memory+ &
            (0.1_rp/(0.5_rp+0.1_rp))*expected_state
    end do
    if (abs(trajectory%states%x(1,3)-expected_state) > tolerance .or. &
         abs(trajectory%auxiliary_states%x(1,3)-expected_memory) > tolerance) &
         call neko_error('memory closure BDF1 integrator changed its forward map')
    call running_gradient%init(1,2); running_gradient%x = 0.0_rp
    call terminal_gradient%init(1); terminal_gradient%x = 1.0_rp
    call rom_adjoint_bdf1(dynamic_model,trajectory%states,0.1_rp, &
         running_gradient,terminal_gradient,adjoint,auxiliary=auxiliary)
    eps = 1.0e-6_rp
    dynamic_initial%x(1) = 1.0_rp+eps
    call trajectory%free()
    call trajectory%init(1,2,dynamic_model%revision,0_i8,0.0_rp,0.1_rp, &
         auxiliary_state_rank=1)
    call integrator%forward(dynamic_model,dynamic_initial,0.1_rp,trajectory, &
         auxiliary=auxiliary)
    plus_value = trajectory%states%x(1,3)
    dynamic_initial%x(1) = 1.0_rp-eps
    call trajectory%free()
    call trajectory%init(1,2,dynamic_model%revision,0_i8,0.0_rp,0.1_rp, &
         auxiliary_state_rank=1)
    call integrator%forward(dynamic_model,dynamic_initial,0.1_rp,trajectory, &
         auxiliary=auxiliary)
    minus_value = trajectory%states%x(1,3)
    finite_difference = (plus_value-minus_value)/(2.0_rp*eps)
    if (abs(finite_difference-adjoint%x(1,1)) > 1.0e-8_rp) &
         call neko_error('memory closure BDF1 adjoint changed its recurrence derivative')
    call dynamic_model%free(); call trajectory%free(); call integrator%free()
    call auxiliary%clear_runtime()
    call dynamic_mass%free(); call dynamic_linear%free(); call dynamic_implicit%free()
    call dynamic_quadratic(1)%free(); call dynamic_constant%free()
    call dynamic_initial%free(); call running_gradient%free()
    call terminal_gradient%free(); call adjoint%free()
  end block
  call neko_finalize()
  write(*,'(A)') 'MEMORY_CLOSURE_OWNER_PASSED'
end program rom_memory_closure_owner_diagnostic
