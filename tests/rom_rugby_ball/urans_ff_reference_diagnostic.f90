program urans_ff_reference_diagnostic
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use design, only: design_t, design_factory
  use problem, only: problem_t
  use rom_optimizer, only: rom_optimizer_t
  use json_module, only: json_file
  use json_utils, only: json_get
  use json_utils_ext, only: json_read_file
  use vector, only: vector_t
  use num_types, only: rp
  use comm, only: NEKO_COMM, MPI_REAL_PRECISION, pe_rank
  use mpi_f08, only: MPI_Allreduce, MPI_SUM
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(problem_t) :: problem
  type(rom_optimizer_t) :: optimizer
  class(design_t), allocatable :: design
  type(json_file) :: parameters, design_parameters
  type(vector_t) :: x0, direction
  real(kind=rp), allocatable :: gradient(:), final_state(:)
  real(kind=rp) :: objective, objective_plus, objective_minus, constraint
  real(kind=rp) :: fd, adjoint_pairing, relative_error, epsilon_fd
  real(kind=rp) :: local_pairing, global_pairing, local_norm, global_norm
  integer :: argc, i, n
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
  call json_get(parameters, 'optimization.design', design_parameters)
  call design_factory(design, design_parameters, simulation)
  call problem%init(parameters, design, simulation)
  call optimizer%init_from_json(parameters, problem, design, simulation)
  optimizer%enable_output = .false.
  optimizer%rom_problem%enable_output = .false.

  ! This executes one DNS reference forward and full-space adjoint. The
  ! URANS-POD peer then sends the physical F:F basis and direct closure knots.
  ! No optimizer loop or MMA update is entered by this diagnostic.
  call optimizer%initialize(problem, design, simulation)
  call simulation%set_design_iteration(0)
  call simulation%reset()
  call optimizer%rom_problem%refresh(simulation)
  if (.not. optimizer%rom_problem%urans_closure_ready) call neko_error( &
       'URANS diagnostic did not receive and assemble the closure knots')
  if (optimizer%rom_problem%urans_closure_outer_id /= 0) call neko_error( &
       'URANS diagnostic received closure for an unexpected outer design')
  if (.not. allocated(optimizer%rom_problem%urans_closure_times)) call neko_error( &
       'URANS diagnostic did not retain the received closure times')
  if (size(optimizer%rom_problem%urans_closure_times) /= 2) call neko_error( &
       'URANS mini diagnostic requires exactly two complete closure windows')

  n = design%size()
  if (n < 1) call neko_error('URANS diagnostic design has no local entries')
  allocate(gradient(n))
  call x0%init(n)
  call direction%init(n)
  call design%get_values(x0)
  do i = 1, n
     direction%x(i) = sin(real(i + 17 * pe_rank, rp) * 0.173_rp)
  end do
  local_norm = dot_product(direction%x, direction%x)
  call MPI_Allreduce(local_norm, global_norm, 1, MPI_REAL_PRECISION, MPI_SUM, &
       NEKO_COMM)
  if (.not. ieee_is_finite(global_norm) .or. global_norm <= 0.0_rp) call neko_error( &
       'URANS diagnostic direction has invalid global norm')
  direction%x = direction%x / sqrt(global_norm)

  call optimizer%evaluate_fixed_basis(design, objective, gradient, constraint, &
       final_state)
  if (.not. ieee_is_finite(objective) .or. .not. ieee_is_finite(constraint) .or. &
       .not. all(ieee_is_finite(gradient)) .or. &
       .not. all(ieee_is_finite(final_state))) call neko_error( &
       'URANS fixed-basis diagnostic produced nonfinite outputs')
  deallocate(final_state)

  local_pairing = dot_product(gradient, direction%x)
  call MPI_Allreduce(local_pairing, adjoint_pairing, 1, MPI_REAL_PRECISION, &
       MPI_SUM, NEKO_COMM)
  epsilon_fd = 1.0e-5_rp
  block
    type(vector_t) :: xpert
    call xpert%init(n)
    xpert%x = x0%x + epsilon_fd * direction%x
    call design%update_design(xpert)
    call optimizer%evaluate_fixed_basis(design, objective_plus, gradient, &
         constraint, final_state)
    if (.not. ieee_is_finite(objective_plus) .or. &
         .not. all(ieee_is_finite(final_state))) call neko_error( &
         'URANS positive directional perturbation produced nonfinite outputs')
    deallocate(final_state)

    xpert%x = x0%x - epsilon_fd * direction%x
    call design%update_design(xpert)
    call optimizer%evaluate_fixed_basis(design, objective_minus, gradient, &
         constraint, final_state)
    if (.not. ieee_is_finite(objective_minus) .or. &
         .not. all(ieee_is_finite(final_state))) call neko_error( &
         'URANS negative directional perturbation produced nonfinite outputs')
    deallocate(final_state)
    xpert%x = x0%x
    call design%update_design(xpert)
    call xpert%free()
  end block

  fd = (objective_plus - objective_minus) / (2.0_rp * epsilon_fd)
  relative_error = abs(fd - adjoint_pairing) / &
       max(abs(fd), abs(adjoint_pairing), tiny(1.0_rp))
  if (.not. ieee_is_finite(fd) .or. .not. ieee_is_finite(relative_error)) &
       call neko_error('URANS directional derivative diagnostic is nonfinite')
  if (pe_rank == 0) then
     write(*,'(A)') 'URANS F:F reference diagnostic; objective_statistics=mean_only'
     write(*,'(A,I0,A,I0)') 'closure_outer_id=', &
          optimizer%rom_problem%urans_closure_outer_id, &
          ' knots=', size(optimizer%rom_problem%urans_closure_times)
     write(*,'(A,ES24.16)') 'fixed_basis_objective=', objective
     write(*,'(A,ES24.16)') 'fixed_basis_constraint=', constraint
     write(*,'(A,ES24.16)') 'mapped_adjoint_directional=', adjoint_pairing
     write(*,'(A,ES24.16)') 'mapped_centered_fd=', fd
     write(*,'(A,ES24.16)') 'mapped_directional_relative_error=', relative_error
     write(*,'(A)') 'MMA steps=0; full-space adjoint uses mean-only reference snapshots.'
  end if

  call x0%free()
  call direction%free()
  deallocate(gradient)
  call optimizer%free()
  call problem%free()
  call design%free()
  if (allocated(design)) deallocate(design)
  call simulation%free()
  call neko_finalize()
end program urans_ff_reference_diagnostic
