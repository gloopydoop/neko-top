!> Exercise the streamed-field to reduced-knot ownership path for URANS.
program rom_urans_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use field, only: field_t
  use vector, only: vector_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use user, only: user_setup
  use neko_ext, only: field_to_vector
  use rom_urans_closure, only: rom_urans_closure_t
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_operators, only: rom_operators_assemble_forward_spatial, &
       rom_operators_assemble_molecular_full_stress
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use rom_assembly, only: rom_build_symmetric_strains, rom_assemble_urans_closure
  use utils, only: neko_error
  use comm, only: NEKO_COMM
  use mpi_f08, only: MPI_Comm_size, MPI_SUCCESS
  implicit none

  integer, parameter :: n_knots = 3, n_modes = 2
  real(kind=rp), parameter :: tolerance = 100.0_rp*epsilon(1.0_rp)
  type(json_file) :: parameters, closure_parameters
  type(simulation_t) :: simulation
  type(field_t), allocatable :: received_fields(:)
  type(fluid_pnpn_t), pointer :: fluid
  type(rom_urans_closure_t) :: closure
  type(rom_eddy_viscosity_closure_t) :: eddy_closure
  type(rom_closure_capabilities_t) :: capabilities
  type(rom_closure_compatibility_t) :: compatibility
  type(rom_basis_t) :: basis
  type(rom_lift_t) :: spatial_lift
  type(vector_t) :: weights
  type(vector_t), target :: velocity_gradients(3,n_modes,3)
  type(vector_t) :: velocity_modes(3,n_modes), velocity_lift(3)
  type(vector_t) :: strain_modes(6,n_modes), lift_strain(6), nut
  type(matrix_t) :: expected_operator(n_knots)
  type(vector_t) :: expected_lift(n_knots)
  type(matrix_t) :: operator
  type(vector_t) :: lift
  type(matrix_t) :: full_stress_implicit
  type(vector_t) :: full_stress_constant, molecular_nu
  type(matrix_t) :: scalar_diffusion_cache
  type(vector_t) :: scalar_diffusion_lift_cache
  type(matrix_t) :: composed_linear, composed_implicit, expected_linear, expected_implicit
  type(matrix_t) :: composed_quadratic(n_modes), expected_quadratic(n_modes)
  type(vector_t) :: composed_constant, expected_constant
  real(kind=rp) :: full_stress_operator_error, full_stress_lift_error
  real(kind=rp) :: full_stress_policy_error
  real(kind=rp) :: cache_hit
  real(kind=rp) :: nu_value
  real(kind=rp) :: closure_diagnostic_values(4)
  real(kind=rp) :: expected_times(n_knots), times_error, operator_error, lift_error
  real(kind=rp), allocatable :: point_factor(:)
  real(kind=rp), allocatable :: projected_times(:), projected_operators(:,:,:), projected_lifts(:,:)
  integer :: n, i, j, c, d, k, p, nranks, ierr
  logical :: found
  character(len=64) :: closure_diagnostic_headers(4)
  character(len=1024) :: case_file

  if (trim(closure%closure_type()) /= 'urans' .or. closure%is_active()) &
       call neko_error('inactive URANS closure runtime identity/activation changed')
  call closure%capabilities(capabilities)
  if (.not. capabilities%implicit_step_matrix .or. &
       .not. capabilities%lift_or_constant .or. &
       .not. capabilities%time_varying_reference .or. &
       .not. capabilities%streamed_recovery .or. &
       capabilities%projected_adjoint) &
       call neko_error('URANS closure capability contract is incorrect')

  if (command_argument_count() /= 1) &
       call neko_error('Usage: urans_closure_owner_diagnostic CASE')
  call get_command_argument(1, case_file)
  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call parameters%update('unsteady', .false., found)
  call eddy_closure%configure(0.0_rp,'none',parameters)
  if (eddy_closure%maximum_scale() /= 20.0_rp .or. &
       .not. eddy_closure%includes_objective()) &
       call neko_error('eddy-viscosity closure default configuration changed')
  call closure_parameters%deserialize( &
       '{"type":"eddy_viscosity","mode":"fit","max_ratio":4.5,'// &
       '"include_in_objective":false}')
  call eddy_closure%configure_from_json('none',closure_parameters)
  if (eddy_closure%maximum_scale() /= 4.5_rp .or. &
       eddy_closure%includes_objective() .or. &
       eddy_closure%requested_scale() /= -1.0_rp) &
       call neko_error('eddy-viscosity closure explicit configuration changed')
  call closure_parameters%deserialize( &
       '{"type":"eddy_viscosity","mode":"fixed","ratio":2.0,'// &
       '"include_in_objective":true}')
  call eddy_closure%configure_from_json('none',closure_parameters)
  if (eddy_closure%requested_scale() /= 2.0_rp .or. &
       .not. eddy_closure%includes_objective()) &
       call neko_error('fixed eddy viscosity objective inclusion was not retained')
  call closure_parameters%deserialize( &
       '{"type":"eddy_viscosity","mode":"fixed","ratio":2.0,'// &
       '"include_in_objective":false}')
  call eddy_closure%configure_from_json('none',closure_parameters)
  if (eddy_closure%requested_scale() /= 2.0_rp .or. &
       eddy_closure%includes_objective()) &
       call neko_error('fixed eddy viscosity objective exclusion was not retained')
  if (eddy_closure%diagnostic_size() /= 4) &
       call neko_error('eddy-viscosity calibration diagnostics are not exposed')
  call eddy_closure%diagnostic_headers(closure_diagnostic_headers)
  call eddy_closure%diagnostic_values(closure_diagnostic_values)
  if (trim(closure_diagnostic_headers(1)) /= &
       'eddy_viscosity.requested_scale' .or. &
       closure_diagnostic_values(1) /= 2.0_rp .or. &
       closure_diagnostic_values(4) /= 0.0_rp) &
       call neko_error('eddy-viscosity component diagnostics are incorrect')
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  call closure%configure(.false.,parameters)
  if (closure%is_enabled()) call neko_error( &
       'URANS closure remains inactive when no closure entry is selected')
  call closure_parameters%deserialize( &
       '{"type":"urans","objective_statistics":"mean_only"}')
  call parameters%update('state_recovery.type','urans_pod',found)
  call closure%configure_from_json(closure_parameters,parameters)
  if (.not. closure%is_active()) &
       call neko_error('configured URANS closure did not report active state')
  compatibility%basis_forward = 'enriched'
  compatibility%basis_adjoint = 'enriched'
  compatibility%formulation = 'enriched_galerkin'
  compatibility%history_outer_iterations = 1
  call closure%validate_configuration(compatibility,parameters)
  if (.not. closure%is_enabled()) call neko_error( &
       'URANS closure JSON configuration failed to activate the owner')
  ! Exercise the production ownership path: the configured closure state is
  ! authoritative even when this diagnostic's original case JSON says off.
  ! State recovery uses the CASE hierarchy directly, without access to the
  ! optimizer's already-constructed closure instance.
  call spatial_lift%init(simulation%neko_case)
  if (.not. spatial_lift%enabled) call neko_error( &
       'URANS owner policy did not initialize the ROM lift')
  call spatial_lift%free()
  call closure%configure(.true.,parameters)
  if (.not. closure%is_enabled() .or. closure%uses_molecular_full_stress()) &
       call neko_error('URANS closure configuration default changed')
  call parameters%update('case.adjoint_fluid.full_stress_formulation',.true.,found)
  call closure%configure(.true.,parameters)
  if (.not. closure%is_enabled() .or. .not. closure%uses_molecular_full_stress()) &
       call neko_error('URANS closure full-stress configuration was not retained')
  call closure%configure(.false.,parameters)
  if (closure%is_enabled() .or. .not. closure%uses_molecular_full_stress()) &
       call neko_error('URANS closure activation configuration was not retained')
  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('URANS closure owner diagnostic requires Pn/Pn fluid')
  end select
  call MPI_Comm_size(NEKO_COMM, nranks, ierr)
  if (ierr /= MPI_SUCCESS .or. nranks /= 1) &
       call neko_error('URANS closure owner diagnostic requires one MPI rank')

  n = fluid%c_Xh%dof%size()
  allocate(point_factor(n))
  do p = 1, n
     point_factor(p) = 1.0_rp + 0.01_rp*real(modulo(p,7),rp)
  end do
  call weights%init(n)
  weights%x = reshape(fluid%c_Xh%B, [n])
  do d = 1, 3
     call velocity_lift(d)%init(n)
     velocity_lift(d)%x = 0.0_rp
     call spatial_lift%gradient_vectors(1,d)%init(n)
     call spatial_lift%gradient_vectors(2,d)%init(n)
     call spatial_lift%gradient_vectors(3,d)%init(n)
     do i = 1, n_modes
        call velocity_modes(d,i)%init(n)
        velocity_modes(d,i)%x = 0.01_rp*real(d+i,rp)*point_factor
        do c = 1, 3
           call velocity_gradients(c,i,d)%init(n)
        end do
     end do
  end do
  do c = 1, 6
     call lift_strain(c)%init(n)
     do i = 1, n_modes
        call strain_modes(c,i)%init(n)
     end do
  end do
  call nut%init(n)

  do d = 1, 3
     do c = 1, 3
        spatial_lift%gradient_vectors(c,d)%x = &
             0.002_rp * real(c+2*d, rp) * point_factor
        do i = 1, n_modes
           velocity_gradients(c,i,d)%x = 0.003_rp * real(c+2*i+d, rp) * &
                point_factor
        end do
     end do
  end do

  expected_times = [0.0_rp, 0.13_rp, 0.31_rp]
  allocate(received_fields(n_knots))
  do k = 1, n_knots
     call received_fields(k)%init(fluid%u%dof, 'urans_closure_reference')
     received_fields(k)%x = reshape( &
          0.04_rp*real(k,rp) + 0.001_rp*point_factor, &
          shape(received_fields(k)%x))
  end do

  call rom_build_symmetric_strains(velocity_gradients, spatial_lift%gradient_vectors, &
       strain_modes, lift_strain)
  nu_value = 0.17_rp
  call molecular_nu%init(n)
  molecular_nu%x = nu_value
  call rom_assemble_urans_closure(weights,molecular_nu,strain_modes,lift_strain, &
       operator,lift)
  call full_stress_implicit%init(n_modes,n_modes)
  call full_stress_constant%init(n_modes)
  full_stress_constant%x = [0.2_rp,0.3_rp]
  call rom_operators_assemble_molecular_full_stress(weights,velocity_gradients, &
       spatial_lift%gradient_vectors,nu_value,full_stress_implicit,full_stress_constant)
  full_stress_operator_error = maxval(abs(full_stress_implicit%x+operator%x))
  full_stress_lift_error = maxval(abs(full_stress_constant%x- &
       ([0.2_rp,0.3_rp]-lift%x)))
  if (full_stress_operator_error > tolerance .or. full_stress_lift_error > tolerance) &
       call neko_error('operator-owned molecular full-stress assembly changed')

  ! Verify the operator owner's fixed-path composition: the full-stress
  ! policy preserves velocity convection, substitutes molecular stress, and
  ! accumulates its lift into the shared constant block.
  call composed_linear%init(n_modes,n_modes)
  call composed_implicit%init(n_modes,n_modes)
  call composed_constant%init(n_modes)
  call expected_linear%init(n_modes,n_modes)
  call expected_implicit%init(n_modes,n_modes)
  call expected_constant%init(n_modes)
  composed_linear%x = 0.0_rp; composed_implicit%x = 0.0_rp
  composed_constant%x = 0.0_rp
  expected_linear%x = 0.0_rp; expected_implicit%x = 0.0_rp
  expected_constant%x = 0.0_rp
  do i = 1, n_modes
     call composed_quadratic(i)%init(n_modes,n_modes)
     call expected_quadratic(i)%init(n_modes,n_modes)
     composed_quadratic(i)%x = 0.0_rp
     expected_quadratic(i)%x = 0.0_rp
  end do
  call rom_operators_assemble_forward_spatial(weights,velocity_modes,velocity_gradients, &
       velocity_modes,velocity_gradients,velocity_lift,spatial_lift%gradient_vectors, &
       nu_value,.false.,.false.,composed_linear,composed_constant, &
       composed_implicit,composed_quadratic,scalar_diffusion_cache, &
       scalar_diffusion_lift_cache,cache_hit,molecular_full_stress=.true.)
  call rom_operators_assemble_forward_spatial(weights,velocity_modes,velocity_gradients, &
       velocity_modes,velocity_gradients,velocity_lift,spatial_lift%gradient_vectors, &
       nu_value,.false.,.false.,expected_linear,expected_constant, &
       expected_implicit,expected_quadratic,scalar_diffusion_cache, &
       scalar_diffusion_lift_cache,cache_hit)
  call rom_operators_assemble_molecular_full_stress(weights,velocity_gradients, &
       spatial_lift%gradient_vectors,nu_value,expected_implicit,expected_constant)
  full_stress_policy_error = max(maxval(abs(composed_linear%x-expected_linear%x)), &
       maxval(abs(composed_constant%x-expected_constant%x)), &
       maxval(abs(composed_implicit%x-expected_implicit%x)))
  do i = 1, n_modes
     full_stress_policy_error = max(full_stress_policy_error, &
          maxval(abs(composed_quadratic(i)%x-expected_quadratic(i)%x)))
  end do
  if (full_stress_policy_error > tolerance) &
       call neko_error('operator-owned full-stress composition changed reduced blocks')
  write(*,'(A,ES14.6)') 'URANS_FULL_STRESS_POLICY_ERROR ',full_stress_policy_error
  call composed_linear%free(); call composed_implicit%free(); call composed_constant%free()
  call expected_linear%free(); call expected_implicit%free(); call expected_constant%free()
  do i = 1, n_modes
     call composed_quadratic(i)%free(); call expected_quadratic(i)%free()
  end do
  call operator%free(); call lift%free()
  call full_stress_implicit%free(); call full_stress_constant%free()
  call molecular_nu%free()
  do d = 1, 3
     call velocity_lift(d)%free()
     do i = 1, n_modes
        call velocity_modes(d,i)%free()
     end do
  end do
  do k = 1, n_knots
     call field_to_vector(nut, received_fields(k))
     call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
          operator, lift)
     call expected_operator(k)%init(n_modes,n_modes)
     call expected_lift(k)%init(n_modes)
     expected_operator(k)%x = operator%x
     expected_lift(k)%x = lift%x
     call operator%free()
     call lift%free()
  end do

  ! This is the owner path used after state recovery has populated reference_fields.
  basis%velocity_gradients => velocity_gradients
  call closure%adopt_reference_payload(expected_times,received_fields,1,7)
  call closure%project_basis(weights,basis,spatial_lift)
  call closure%copy_reduced_data(0.0_rp,projected_times,projected_operators,projected_lifts)
  times_error = maxval(abs(projected_times - expected_times))
  operator_error = 0.0_rp
  lift_error = 0.0_rp
  do k = 1, n_knots
     operator_error = max(operator_error, maxval(abs( &
          projected_operators(:,:,k) - expected_operator(k)%x)))
     lift_error = max(lift_error, maxval(abs(projected_lifts(:,k) - expected_lift(k)%x)))
  end do
  write(*,'(A,3(1X,ES14.6))') 'URANS_OWNER_PROJECTION_ERRORS', &
       times_error, operator_error, lift_error
  if (.not. closure%is_ready() .or. times_error /= 0.0_rp .or. &
       operator_error > tolerance .or. lift_error > tolerance) &
       call neko_error('URANS streamed closure projection did not preserve knot data')
  deallocate(projected_times,projected_operators,projected_lifts)

  call closure%free()
  nullify(basis%velocity_gradients)
  do k = 1, n_knots
     call expected_operator(k)%free()
     call expected_lift(k)%free()
  end do
  do c = 1, 6
     call lift_strain(c)%free()
     do i = 1, n_modes
        call strain_modes(c,i)%free()
     end do
  end do
  do d = 1, 3
     do c = 1, 3
        call spatial_lift%gradient_vectors(c,d)%free()
        do i = 1, n_modes
           call velocity_gradients(c,i,d)%free()
        end do
     end do
  end do
  call nut%free()
  call weights%free()
  deallocate(point_factor)
  call simulation%free()
  call neko_finalize()
end program rom_urans_closure_owner_diagnostic
