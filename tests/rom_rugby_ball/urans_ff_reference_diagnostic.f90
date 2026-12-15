program urans_ff_reference_diagnostic
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use design, only: design_t, design_factory
  use brinkman_design, only: brinkman_design_t
  use problem, only: problem_t
  use rom_optimizer, only: rom_optimizer_t
  use rom_closure_list, only: rom_closure_list_t
  use json_module, only: json_file
  use json_utils, only: json_get
  use json_utils_ext, only: json_read_file
  use vector, only: vector_t
  use field, only: field_t
  use registry, only: neko_registry
  use num_types, only: rp
  use comm, only: NEKO_COMM, MPI_REAL_PRECISION, pe_rank
  use mpi_f08, only: MPI_Allreduce, MPI_SUM
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(fluid_pnpn_t), pointer :: fluid
  type(problem_t) :: problem
  type(rom_optimizer_t), target :: optimizer
  type(rom_closure_list_t), pointer :: closure_list
  class(design_t), allocatable :: design
  type(json_file) :: parameters, design_parameters
  type(vector_t) :: x0, direction, density, directional_gradient, xpert
  type(vector_t) :: fom_directional
  type(field_t), pointer :: design_field
  real(kind=rp), allocatable :: gradient(:), chi_gradient(:), final_state(:)
  real(kind=rp), allocatable :: fom_riesz(:), rom_riesz(:), mass_diag(:)
  real(kind=rp), allocatable :: closure_diagnostic_values(:)
  character(len=128), allocatable :: closure_diagnostic_headers(:)
  real(kind=rp) :: objective, objective_plus, objective_minus, constraint
  real(kind=rp) :: base_constraint
  real(kind=rp) :: fd, adjoint_pairing, relative_error, epsilon_fd
  real(kind=rp) :: plus_remainder, minus_remainder, previous_remainder
  real(kind=rp), parameter :: fd_steps(4) = &
       [1.0e-3_rp, 3.0e-4_rp, 1.0e-4_rp, 3.0e-5_rp]
  real(kind=rp) :: local_pairing, global_pairing, local_norm, global_norm
  real(kind=rp) :: local_fom_norm, fom_norm, local_rom_norm, rom_norm
  real(kind=rp) :: local_cross, cross, cosine
  real(kind=rp) :: local_diff, diff_norm, relative_l2
  integer :: argc, i, n, ready_index, outer_index, knots_index
  logical :: closure_enabled
  logical :: found
  character(len=1024) :: case_file

  argc = command_argument_count()
  if (argc /= 1) call neko_error( &
       'Usage: URANS_FF_reference_diagnostic CASE')
  call get_command_argument(1, case_file)

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('URANS sensitivity diagnostic requires Pn/Pn fluid')
  end select
  call json_get(parameters, 'optimization.design', design_parameters)
  call design_factory(design, design_parameters, simulation)
  n = design%size()
  if (n < 1) call neko_error('URANS diagnostic design has no local entries')
  call x0%init(n)
  call design%get_values(x0)
  ! Keep reference and ROM sensitivities at the same strictly interior point.
  x0%x = 0.2_rp + 0.6_rp * x0%x
  call design%update_design(x0)
  call problem%init(parameters, design, simulation)
  call optimizer%init_from_json(parameters, problem, design, simulation)
  call optimizer%set_output_enabled(.false.)

  ! This executes one DNS reference forward and full-space adjoint. The
  ! URANS-POD peer then sends the physical F:F basis and direct closure knots.
  ! No optimizer loop or MMA update is entered by this diagnostic.
  call optimizer%initialize(problem, design, simulation)
  call fom_directional%init(n)
  select type (des => design)
  type is (brinkman_design_t)
     call des%get_sensitivity(fom_directional)
     call des%convert_to_directional_derivative(fom_directional)
  class default
     call neko_error('URANS sensitivity export requires a Brinkman design')
  end select
  call simulation%set_design_iteration(0)
  call simulation%reset()
  call optimizer%rom_problem%refresh(simulation)
  closure_list => optimizer%rom_problem%closure_components()
  allocate(closure_diagnostic_headers( &
       closure_list%diagnostic_size()))
  allocate(closure_diagnostic_values(size(closure_diagnostic_headers)))
  call closure_list%diagnostic_headers(closure_diagnostic_headers)
  call closure_list%diagnostic_values(closure_diagnostic_values)
  ready_index = 0; outer_index = 0; knots_index = 0
  do i = 1,size(closure_diagnostic_headers)
     select case (trim(closure_diagnostic_headers(i)))
     case ('urans.ready'); ready_index = i
     case ('urans.received_outer'); outer_index = i
     case ('urans.knots'); knots_index = i
     end select
  end do
  closure_enabled = ready_index > 0
  if (closure_enabled) then
     if (outer_index < 1 .or. knots_index < 1) call neko_error( &
          'URANS closure diagnostics omitted required state fields')
     closure_enabled = closure_diagnostic_values(ready_index) > 0.5_rp
     if (closure_enabled) then
        if (closure_diagnostic_values(outer_index) /= 0.0_rp) call neko_error( &
             'URANS diagnostic received closure for an unexpected outer design')
        if (closure_diagnostic_values(knots_index) /= 2.0_rp) call neko_error( &
             'URANS mini diagnostic requires exactly two complete closure windows')
     end if
  end if

  allocate(gradient(n))
  allocate(chi_gradient(n))
  call direction%init(n)
  design_field => neko_registry%get_field('design_indicator')
  direction%x = sin(0.31_rp * reshape(design_field%dof%x%x, [n]) + &
       0.17_rp * reshape(design_field%dof%y%x, [n]) + &
       0.11_rp * reshape(design_field%dof%z%x, [n]))
  local_norm = dot_product(direction%x, direction%x)
  call MPI_Allreduce(local_norm, global_norm, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  if (.not. ieee_is_finite(global_norm) .or. global_norm <= 0.0_rp) call neko_error( &
       'URANS diagnostic direction has invalid global norm')
  direction%x = direction%x / sqrt(global_norm)

  call optimizer%evaluate_fixed_basis(design, objective, gradient, constraint, &
       final_state, chi_gradient, problem)
  if (.not. ieee_is_finite(objective) .or. .not. ieee_is_finite(constraint) .or. &
       .not. all(ieee_is_finite(gradient)) .or. &
       .not. all(ieee_is_finite(final_state))) call neko_error( &
       'URANS fixed-basis diagnostic produced nonfinite outputs')
  deallocate(final_state)
  base_constraint = constraint

  ! The optimizer gradient is deliberately smoothed with avg_B. For an exact
  ! directional derivative, transpose the design map and then apply local SEM
  ! mass weights, matching the standard Brinkman sensitivity audit.
  call density%init(n)
  density%x = chi_gradient
  call design%map_backward(density)
  call directional_gradient%init(n)
  select type (des => design)
  type is (brinkman_design_t)
     call des%get_sensitivity(directional_gradient)
     call des%convert_to_directional_derivative(directional_gradient)
  class default
     call neko_error('URANS directional diagnostic requires a Brinkman design')
  end select
  local_pairing = dot_product(directional_gradient%x, direction%x)
  call MPI_Allreduce(local_pairing, adjoint_pairing, 1, MPI_REAL_PRECISION, &
       MPI_SUM, NEKO_COMM)
  allocate(fom_riesz(n), rom_riesz(n), mass_diag(n))
  mass_diag = reshape(fluid%c_Xh%B, [n])
  ! convert_to_directional_derivative stores B*g. Recover the Riesz gradients
  ! and compare them in the physical SEM design-space L2 metric, sum_e B_e.
  fom_riesz = fom_directional%x / mass_diag
  rom_riesz = directional_gradient%x / mass_diag
  local_fom_norm = sum(mass_diag * fom_riesz * fom_riesz)
  local_rom_norm = sum(mass_diag * rom_riesz * rom_riesz)
  local_cross = sum(mass_diag * fom_riesz * rom_riesz)
  local_diff = sum(mass_diag * (fom_riesz-rom_riesz)**2)
  call MPI_Allreduce(local_fom_norm, fom_norm, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  call MPI_Allreduce(local_rom_norm, rom_norm, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  call MPI_Allreduce(local_cross, cross, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  call MPI_Allreduce(local_diff, diff_norm, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  cosine = cross / max(sqrt(fom_norm * rom_norm), tiny(1.0_rp))
  relative_l2 = sqrt(diff_norm) / &
       max(sqrt(fom_norm), sqrt(rom_norm), tiny(1.0_rp))
  call write_sensitivity_fields(design_field, fom_riesz, rom_riesz)
  call xpert%init(n)
  previous_remainder = -1.0_rp
  do i = 1, size(fd_steps)
     epsilon_fd = fd_steps(i)
     xpert%x = x0%x + epsilon_fd * direction%x
     call design%update_design(xpert)
     call optimizer%evaluate_fixed_basis(design, objective_plus, gradient, &
          constraint, final_state, problem=problem)
     if (.not. ieee_is_finite(objective_plus) .or. &
          .not. all(ieee_is_finite(final_state))) call neko_error( &
          'URANS positive directional perturbation produced nonfinite outputs')
     deallocate(final_state)
     plus_remainder = abs(objective_plus - objective - &
          epsilon_fd * adjoint_pairing)

     xpert%x = x0%x - epsilon_fd * direction%x
     call design%update_design(xpert)
     call optimizer%evaluate_fixed_basis(design, objective_minus, gradient, &
          constraint, final_state, problem=problem)
     if (.not. ieee_is_finite(objective_minus) .or. &
          .not. all(ieee_is_finite(final_state))) call neko_error( &
          'URANS negative directional perturbation produced nonfinite outputs')
     deallocate(final_state)
     minus_remainder = abs(objective_minus - objective + &
          epsilon_fd * adjoint_pairing)
     fd = (objective_plus - objective_minus) / (2.0_rp * epsilon_fd)
     relative_error = abs(fd - adjoint_pairing) / &
          max(abs(fd), abs(adjoint_pairing), tiny(1.0_rp))
     if (.not. ieee_is_finite(fd) .or. .not. ieee_is_finite(relative_error)) &
          call neko_error('URANS directional derivative diagnostic is nonfinite')
     if (pe_rank == 0) write(*,'(A,I0,5(1X,ES20.12))') &
          'TAYLOR_STEP ', i, epsilon_fd, fd, relative_error, &
          plus_remainder, minus_remainder
     if (pe_rank == 0 .and. previous_remainder > 0.0_rp .and. &
          plus_remainder > 0.0_rp) &
          write(*,'(A,I0,1X,ES20.12)') 'TAYLOR_PLUS_RATIO ', i, &
          previous_remainder / plus_remainder
     previous_remainder = plus_remainder
  end do
  xpert%x = x0%x
  call design%update_design(xpert)
  call xpert%free()
  if (pe_rank == 0) then
     write(*,'(A)') 'URANS F:F reference diagnostic; objective_statistics=mean_only'
     if (closure_enabled) then
       write(*,'(A,I0,A,I0)') 'closure_outer_id=', &
             int(closure_diagnostic_values(outer_index)), ' knots=', &
             int(closure_diagnostic_values(knots_index))
     else
        write(*,'(A)') 'closure_mode=off; basis transport remains enabled'
     end if
     write(*,'(A,ES24.16)') 'fixed_basis_objective=', objective
     write(*,'(A,ES24.16)') 'fixed_basis_constraint=', base_constraint
     write(*,'(A,ES24.16)') 'mass_weighted_adjoint_directional=', adjoint_pairing
     write(*,'(A,ES24.16)') 'mass_weighted_centered_fd_final=', fd
     write(*,'(A,ES24.16)') 'mass_weighted_directional_relative_error=', relative_error
     write(*,'(A,ES24.16)') 'fom_design_L2_norm=', sqrt(fom_norm)
     write(*,'(A,ES24.16)') 'rom_design_L2_norm=', sqrt(rom_norm)
     write(*,'(A,ES24.16)') 'fom_rom_design_L2_cosine=', cosine
     write(*,'(A,ES24.16)') 'fom_rom_physical_L2_relative_difference=', &
          relative_l2
     write(*,'(A)') 'MMA steps=0; full-space adjoint uses mean-only reference snapshots.'
  end if

  call x0%free()
  call direction%free()
  call density%free()
  call directional_gradient%free()
  call fom_directional%free()
  deallocate(gradient)
  deallocate(chi_gradient)
  call optimizer%free()
  call problem%free()
  call design%free()
  if (allocated(design)) deallocate(design)
  call simulation%free()
  deallocate(fom_riesz, rom_riesz, mass_diag)
  call neko_finalize()

contains

  subroutine write_sensitivity_fields(indicator, fom, rom)
    type(field_t), intent(in) :: indicator
    real(kind=rp), intent(in) :: fom(:), rom(:)
    integer :: unit, i
    character(len=64) :: filename
    real(kind=rp), allocatable :: xcoord(:), ycoord(:), zcoord(:)

    allocate(xcoord(n), ycoord(n), zcoord(n))
    xcoord = reshape(indicator%dof%x%x, [n])
    ycoord = reshape(indicator%dof%y%x, [n])
    zcoord = reshape(indicator%dof%z%x, [n])
    write(filename,'("urans_sensitivity_fields_rank",I4.4,".csv")') pe_rank
    open(newunit=unit,file=trim(filename),status='replace',action='write')
    write(unit,'(A)') 'x,y,z,design,fom_riesz_gradient,rom_riesz_gradient'
    do i = 1, n
       write(unit,'(ES24.16,",",ES24.16,",",ES24.16,",",ES24.16,",", &
            ES24.16,",",ES24.16)') xcoord(i), ycoord(i), zcoord(i), x0%x(i), &
            fom(i), rom(i)
    end do
    close(unit)
    deallocate(xcoord, ycoord, zcoord)
  end subroutine write_sensitivity_fields
end program urans_ff_reference_diagnostic
