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
  use rom_closures, only: rom_urans_closure_t, rom_closure_capabilities_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_operators, only: rom_operators_t
  use rom_assembly, only: rom_build_symmetric_strains, rom_assemble_urans_closure
  use utils, only: neko_error
  use comm, only: NEKO_COMM
  use mpi_f08, only: MPI_Comm_size, MPI_SUCCESS
  implicit none

  integer, parameter :: n_knots = 3, n_modes = 2
  real(kind=rp), parameter :: tolerance = 100.0_rp*epsilon(1.0_rp)
  type(json_file) :: parameters
  type(simulation_t) :: simulation
  type(fluid_pnpn_t), pointer :: fluid
  type(rom_urans_closure_t) :: closure
  type(rom_closure_capabilities_t) :: capabilities
  type(rom_basis_t) :: basis
  type(rom_lift_t) :: spatial_lift
  type(vector_t) :: weights
  type(vector_t), target :: velocity_gradients(3,n_modes,3)
  type(vector_t) :: strain_modes(6,n_modes), lift_strain(6), nut
  type(matrix_t) :: expected_operator(n_knots)
  type(vector_t) :: expected_lift(n_knots)
  type(matrix_t) :: operator
  type(vector_t) :: lift
  type(rom_operators_t) :: operators
  type(matrix_t) :: full_stress_implicit
  type(vector_t) :: full_stress_constant, molecular_nu
  real(kind=rp) :: full_stress_operator_error, full_stress_lift_error
  real(kind=rp) :: nu_value
  real(kind=rp) :: expected_times(n_knots), times_error, operator_error, lift_error
  real(kind=rp), allocatable :: point_factor(:)
  integer :: n, i, j, c, d, k, p, nranks, ierr
  logical :: found
  character(len=1024) :: case_file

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
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  call closure%configure(.true.,parameters)
  if (.not. closure%enabled .or. closure%molecular_full_stress) &
       call neko_error('URANS closure configuration default changed')
  call parameters%update('case.adjoint_fluid.full_stress_formulation',.true.,found)
  call closure%configure(.true.,parameters)
  if (.not. closure%enabled .or. .not. closure%molecular_full_stress) &
       call neko_error('URANS closure full-stress configuration was not retained')
  call closure%configure(.false.,parameters)
  if (closure%enabled .or. .not. closure%molecular_full_stress) &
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
     call spatial_lift%gradient_vectors(1,d)%init(n)
     call spatial_lift%gradient_vectors(2,d)%init(n)
     call spatial_lift%gradient_vectors(3,d)%init(n)
     do i = 1, n_modes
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
  closure%knot_times = expected_times
  allocate(closure%reference_fields(n_knots))
  do k = 1, n_knots
     call closure%reference_fields(k)%init(fluid%u%dof, 'urans_closure_reference')
     closure%reference_fields(k)%x = reshape( &
          0.04_rp*real(k,rp) + 0.001_rp*point_factor, &
          shape(closure%reference_fields(k)%x))
  end do
  call closure%mark_received(1, 7)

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
  call operators%assemble_molecular_full_stress(weights,velocity_gradients, &
       spatial_lift%gradient_vectors,nu_value,full_stress_implicit,full_stress_constant)
  full_stress_operator_error = maxval(abs(full_stress_implicit%x+operator%x))
  full_stress_lift_error = maxval(abs(full_stress_constant%x- &
       ([0.2_rp,0.3_rp]-lift%x)))
  if (full_stress_operator_error > tolerance .or. full_stress_lift_error > tolerance) &
       call neko_error('operator-owned molecular full-stress assembly changed')
  call operator%free(); call lift%free()
  call full_stress_implicit%free(); call full_stress_constant%free()
  call molecular_nu%free()
  do k = 1, n_knots
     call field_to_vector(nut, closure%reference_fields(k))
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
  call closure%project_basis(weights,basis,spatial_lift)
  times_error = maxval(abs(closure%knot_times - expected_times))
  operator_error = 0.0_rp
  lift_error = 0.0_rp
  do k = 1, n_knots
     operator_error = max(operator_error, maxval(abs( &
          closure%reduced_operator(k)%x - expected_operator(k)%x)))
     lift_error = max(lift_error, maxval(abs(closure%lift(k)%x - expected_lift(k)%x)))
  end do
  write(*,'(A,3(1X,ES14.6))') 'URANS_OWNER_PROJECTION_ERRORS', &
       times_error, operator_error, lift_error
  if (.not. closure%ready .or. times_error /= 0.0_rp .or. &
       operator_error > tolerance .or. lift_error > tolerance) &
       call neko_error('URANS streamed closure projection did not preserve knot data')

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
