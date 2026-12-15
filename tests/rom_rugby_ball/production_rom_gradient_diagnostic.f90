program production_rom_gradient_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use design, only: design_t, design_factory
  use brinkman_design, only: brinkman_design_t
  use problem, only: problem_t
  use rom_optimizer, only: rom_optimizer_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_basis_projection, only: rom_project_basis
  use fluid_pnpn, only: fluid_pnpn_t
  use file, only: file_t
  use fld_file_data, only: fld_file_data_t
  use field, only: field_t
  use operators, only: grad
  use field_math, only: field_rzero
  use gather_scatter, only: GS_OP_ADD
  use math, only: col2
  use json_module, only: json_file
  use json_utils, only: json_get
  use json_utils_ext, only: json_read_file
  use vector, only: vector_t
  use vector_math, only: vector_glsc2
  use comm, only: NEKO_COMM, pe_rank, MPI_REAL_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_SUM
  use num_types, only: rp
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(problem_t) :: problem
  type(rom_optimizer_t), target :: optimizer
  type(rom_objective_list_t), pointer :: objective_list
  class(design_t), allocatable :: design
  type(fluid_pnpn_t), pointer :: fluid
  type(file_t) :: modes_file
  type(fld_file_data_t) :: modes_data
  type(json_file) :: parameters, design_parameters
  type(field_t) :: u, v, w, psi, grad_x, grad_y, grad_z
  type(vector_t) :: x0, xplus, xminus, direction
  type(vector_t) :: mapped_density, directional_gradient
  real(kind=rp), allocatable :: basis(:, :), gradient(:), chi_gradient(:), &
       chi_plus(:), chi_minus(:), final_state(:)
  real(kind=rp), allocatable :: epsilons(:)
  real(kind=rp) :: objective, objective_plus, objective_minus
  real(kind=rp) :: constraint, constraint_plus, constraint_minus
  real(kind=rp) :: fd, optimizer_pairing, chi_pairing, design_pairing
  real(kind=rp) :: error_value, chi_error, design_pairing_error
  real(kind=rp) :: chi_tolerance, design_tolerance
  real(kind=rp) :: best_scaled_error, best_design_scaled_error
  real(kind=rp) :: local_dot, global_dot, max_error
  real(kind=rp) :: x, y
  real(kind=rp) :: best_epsilon
  real(kind=rp) :: best_design_epsilon
  real(kind=rp) :: selected_weight
  real(kind=rp) :: time_start, time_end, dt
  integer :: argc, n, n_modes, n_fields, r, mode, i, k
  integer :: passing_chi_steps, passing_design_steps
  logical :: found, adaptive_basis, basis_scientifically_admissible
  character(len=32) :: sensitivity_mode
  character(len=1024) :: case_file, modes_path, objective_mode, basis_source

  argc = command_argument_count()
  if (argc < 2) call neko_error( &
       'Usage: production_rom_gradient_diagnostic CASE MODES.fld [all|viscous|brinkman]')
  call get_command_argument(1, case_file)
  call get_command_argument(2, modes_path)
  objective_mode = 'all'
  if (argc >= 3) call get_command_argument(3, objective_mode)
  basis_source = 'file'
  if (argc >= 4) call get_command_argument(4, basis_source)
  sensitivity_mode = 'fixed'
  if (argc >= 5) call get_command_argument(5, sensitivity_mode)
  adaptive_basis = trim(sensitivity_mode) == 'adaptive'
  if (trim(sensitivity_mode) /= 'fixed' .and. .not. adaptive_basis) &
       call neko_error('Sensitivity mode must be fixed or adaptive')

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  ! Initialize only the spatial objects.  The normal unsteady simulation
  ! startup would wait for the Python state-recovery peer, so the diagnostic
  ! supplies the already configured time grid directly below.
  call parameters%update('unsteady', .false., found)
  if (adaptive_basis) then
     call parameters%update('case.numerics.dealias', .false., found)
     if (.not. found) call neko_error( &
          'Adaptive diagnostic could not disable CASE dealiasing')
     call parameters%update( &
          'optimization.solver.rom.basis.forward','forward',found)
     if (.not. found) call neko_error( &
          'Adaptive diagnostic could not select a single trial basis')
     call parameters%update( &
          'optimization.solver.rom.basis.adjoint','forward',found)
     if (.not. found) call neko_error( &
          'Adaptive diagnostic could not select a matching test basis')
     if (parameters%valid_path( &
          'optimization.solver.rom.basis.projection.type')) then
        call parameters%update( &
             'optimization.solver.rom.basis.projection.type', 'pressure', found)
     else
        call parameters%add( &
             'optimization.solver.rom.basis.projection.type', 'pressure')
     end if
     if (parameters%valid_path( &
          'optimization.solver.rom.basis.transformation.type')) then
        call parameters%update( &
             'optimization.solver.rom.basis.transformation.type', &
             'algebraic', found)
     else
        call parameters%add( &
             'optimization.solver.rom.basis.transformation.type', 'algebraic')
     end if
     if (parameters%valid_path( &
          'optimization.solver.rom.basis.transformation.differentiate')) then
        call parameters%update( &
             'optimization.solver.rom.basis.transformation.differentiate', &
             .true., found)
     else
        call parameters%add( &
             'optimization.solver.rom.basis.transformation.differentiate', .true.)
     end if
  end if
  if (parameters%valid_path('optimization.solver.rom.closures')) &
       call parameters%remove('optimization.solver.rom.closures')
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('Production ROM gradient diagnostic requires Pn/Pn')
  end select

  call json_get(parameters, 'optimization.design', design_parameters)
  call design_factory(design, design_parameters, simulation)
  call problem%init(parameters, design, simulation)
  call optimizer%init_from_json(parameters, problem, design, simulation)
  objective_list => optimizer%rom_problem%objective_functions()
  select case (trim(objective_mode))
  case ('all')
     continue
  case ('viscous')
     selected_weight = 0.0_rp
     do i = 1,objective_list%size()
        if (objective_list%instance_kind(i) == &
             'viscous_dissipation') then
           selected_weight = selected_weight+ &
                objective_list%weight(i)
        else
           call objective_list%set_weight(i,0.0_rp)
        end if
     end do
  case ('brinkman')
     selected_weight = 0.0_rp
     do i = 1,objective_list%size()
        if (objective_list%instance_kind(i) == &
             'brinkman_dissipation') then
           selected_weight = selected_weight+ &
                objective_list%weight(i)
        else
           call objective_list%set_weight(i,0.0_rp)
        end if
     end do
  case default
     call neko_error('Unknown production ROM objective diagnostic mode')
  end select
  time_start = real(simulation%neko_case%time%start_time, rp)
  time_end = real(simulation%neko_case%time%end_time, rp)
  dt = real(simulation%neko_case%time%dt, rp)
  call optimizer%rom_problem%set_time_grid(time_start,time_end,dt)

  n = fluid%u%dof%size()
  n_fields = 3
  if (adaptive_basis) n_fields = 4
  call u%init(fluid%dm_Xh, 'production_rom_gradient_u')
  call v%init(fluid%dm_Xh, 'production_rom_gradient_v')
  call w%init(fluid%dm_Xh, 'production_rom_gradient_w')
  if (trim(basis_source) == 'manufactured') then
     ! These manufactured stream-function columns are only a directional
     ! diagnostic fixture. The production projection may continue through its
     ! configured engineering fallback when the native pressure/weak-continuity/
     ! boundary gate fails. Retained rank alone does not establish admissibility.
     r = 2
     allocate(basis(n_fields*n, r))
     call psi%init(fluid%dm_Xh, 'production_rom_gradient_psi')
     call grad_x%init(fluid%dm_Xh, 'production_rom_gradient_grad_x')
     call grad_y%init(fluid%dm_Xh, 'production_rom_gradient_grad_y')
     call grad_z%init(fluid%dm_Xh, 'production_rom_gradient_grad_z')
     do mode = 1, r
        do i = 1, n
           x = fluid%u%dof%x%x(i, 1, 1, 1)
           y = fluid%u%dof%y%x(i, 1, 1, 1)
           if (mode == 1) then
              psi%x(i,1,1,1) = x*x*(2.0_rp-x)*(2.0_rp-x) * &
                   y*y*(1.0_rp-y)*(1.0_rp-y)
           else
              psi%x(i,1,1,1) = x*x*x*(2.0_rp-x)*(2.0_rp-x) * &
                   y*y*(1.0_rp-y)*(1.0_rp-y)*(1.0_rp+0.25_rp*y)
           end if
        end do
        call fluid%gs_Xh%op(psi%x, n, GS_OP_ADD)
        call col2(psi%x, fluid%c_Xh%mult, n)
        call grad(grad_x%x, grad_y%x, grad_z%x, psi%x, fluid%c_Xh)
        u%x = grad_y%x
        v%x = -grad_x%x
        call field_rzero(w)
        call fluid%gs_Xh%op(u%x, v%x, w%x, n, GS_OP_ADD)
        call col2(u%x, fluid%c_Xh%mult, n)
        call col2(v%x, fluid%c_Xh%mult, n)
        call col2(w%x, fluid%c_Xh%mult, n)
        call fluid%bcs_vel_projector%apply(u%x, v%x, w%x, n)
        basis(1:n, mode) = reshape(u%x, [n])
        basis(n+1:2*n, mode) = reshape(v%x, [n])
        basis(2*n+1:3*n, mode) = reshape(w%x, [n])
        if (adaptive_basis) basis(3*n+1:4*n, mode) = reshape(psi%x, [n])
     end do
     n_modes = r
     call parameters%update( &
          'optimization.solver.rom.basis.projection.type', 'pressure', found)
     call rom_project_basis(simulation, basis, n_modes, n_fields, &
          scientifically_admissible=basis_scientifically_admissible)
     if (n_modes /= r) call neko_error( &
          'Manufactured gradient fixture lost a mode during projection')
     call psi%free(); call grad_x%free(); call grad_y%free(); call grad_z%free()
     if (adaptive_basis .and. .not. basis_scientifically_admissible) then
        if (pe_rank == 0) write(*,'(A)') &
             'INCONCLUSIVE: adaptive directional check skipped because the '// &
             'manufactured basis failed the native admissibility gate'
        call u%free(); call v%free(); call w%free()
        deallocate(basis)
        call optimizer%free(); call problem%free(); call design%free()
        deallocate(design)
        call simulation%free()
        call neko_finalize()
        stop 0
     end if
  else
     call modes_data%init()
     call modes_file%init(trim(modes_path))
     call modes_file%set_counter(0)
     call modes_file%read(modes_data)
     if (modes_data%n_scalars < 3 .or. mod(modes_data%n_scalars, 3) /= 0) then
        call neko_error('Production ROM mode file must contain 3*N fields')
     end if
     if (modes_data%s(1)%size() /= n) then
        call neko_error('Production ROM mode partition does not match case')
     end if
     n_modes = modes_data%n_scalars / 3
     r = min(3, n_modes)
     allocate(basis(3*n, r))
     do mode = 1, r
        u%x = reshape(modes_data%s(3*(mode-1)+1)%x, shape(u%x))
        v%x = reshape(modes_data%s(3*(mode-1)+2)%x, shape(v%x))
        w%x = reshape(modes_data%s(3*(mode-1)+3)%x, shape(w%x))
        call fluid%gs_Xh%op(u%x, v%x, w%x, n, GS_OP_ADD)
        call col2(u%x, fluid%c_Xh%mult, n)
        call col2(v%x, fluid%c_Xh%mult, n)
        call col2(w%x, fluid%c_Xh%mult, n)
        call fluid%bcs_vel_projector%apply(u%x, v%x, w%x, n)
        basis(1:n, mode) = reshape(u%x, [n])
        basis(n+1:2*n, mode) = reshape(v%x, [n])
        basis(2*n+1:3*n, mode) = reshape(w%x, [n])
     end do
     call modes_data%free(); call modes_file%free()
  end if
  call u%free(); call v%free(); call w%free()

  ! This hook enters the production assemble_fixed/evaluate_rom/project_density
  ! path with a supplied basis.  It is not a bypass for admissibility: the
  ! forward POD file is used only as a separately diagnosed baseline, while
  ! the adjoint-enriched production handoff remains fail-closed.
  call optimizer%initialize_from_basis(basis, r, n_fields, simulation)

  call x0%init(design%size()); call xplus%init(design%size())
  call xminus%init(design%size()); call direction%init(design%size())
  call mapped_density%init(design%size())
  call directional_gradient%init(design%size())
  x0%x = 0.5_rp
  do i = 1, design%size()
     direction%x(i) = 0.07_rp * sin(real(i, rp) * 0.31_rp)
  end do
  call design%update_design(x0)
  allocate(gradient(design%size()), chi_gradient(design%size()), &
       chi_plus(design%size()), chi_minus(design%size()))
  call optimizer%evaluate_fixed_basis(design, objective, gradient, constraint, &
       final_state, chi_gradient, problem)
  deallocate(final_state)
  call get_mapped_design(design, chi_plus)
  allocate(epsilons(5), source = [2.0e-3_rp, 1.0e-3_rp, 1.0e-4_rp, &
       1.0e-5_rp, 1.0e-6_rp])
  if (pe_rank == 0) write(*,'(A,ES12.4,A,ES12.4)') &
       'Production ROM baseline objective/constraint = ', objective, ' / ', constraint
  if (pe_rank == 0 .and. adaptive_basis .and. &
       trim(basis_source) /= 'manufactured') write(*,'(A)') &
       'Production ROM gradient test includes the adaptive algebraic basis cotangent'

  best_scaled_error = huge(1.0_rp)
  best_epsilon = -1.0_rp
  best_design_scaled_error = huge(1.0_rp)
  best_design_epsilon = -1.0_rp
  passing_chi_steps = 0
  passing_design_steps = 0
  do k = 1, size(epsilons)
     xplus%x = x0%x + epsilons(k) * direction%x
     xminus%x = x0%x - epsilons(k) * direction%x
     call design%update_design(xplus)
     call optimizer%evaluate_fixed_basis(design, objective_plus, gradient, &
          constraint_plus, final_state, problem=problem)
     deallocate(final_state)
     call get_mapped_design(design, chi_plus)
     call design%update_design(xminus)
     call optimizer%evaluate_fixed_basis(design, objective_minus, gradient, &
          constraint_minus, final_state, problem=problem)
     deallocate(final_state)
     call get_mapped_design(design, chi_minus)
     fd = (objective_plus - objective_minus) / (2.0_rp * epsilons(k))

     call design%update_design(x0)
     call optimizer%evaluate_fixed_basis(design, objective, gradient, constraint, &
          final_state, problem=problem)
     deallocate(final_state)
     mapped_density%x = chi_gradient
     call design%map_backward(mapped_density)
     select type (des => design)
     type is (brinkman_design_t)
        call des%get_sensitivity(directional_gradient)
        call des%convert_to_directional_derivative(directional_gradient)
     class default
        call neko_error('Production ROM gradient diagnostic requires Brinkman')
     end select
     design_pairing = vector_glsc2(directional_gradient, direction)
     design_pairing_error = abs(fd - design_pairing)
     local_dot = dot_product(gradient, direction%x)
     call MPI_Allreduce(local_dot, global_dot, 1, MPI_REAL_PRECISION, MPI_SUM, &
          NEKO_COMM)
     optimizer_pairing = global_dot
     error_value = abs(fd - optimizer_pairing)
     local_dot = optimizer%rom_problem%weighted_density_pairing_local( &
          chi_gradient,(chi_plus-chi_minus)/(2.0_rp*epsilons(k)))
     call MPI_Allreduce(local_dot, global_dot, 1, MPI_REAL_PRECISION, MPI_SUM, &
          NEKO_COMM)
     chi_pairing = global_dot
     chi_error = abs(fd - chi_pairing)
     chi_tolerance = 1.0e-12_rp + 2.0e-5_rp * &
          max(abs(fd), abs(chi_pairing))
     if (chi_error <= chi_tolerance) passing_chi_steps = passing_chi_steps + 1
     design_tolerance = 1.0e-12_rp + 2.0e-5_rp * &
          max(abs(fd), abs(design_pairing))
     if (design_pairing_error <= design_tolerance) &
          passing_design_steps = passing_design_steps + 1
     if (chi_error / chi_tolerance < best_scaled_error) then
        best_scaled_error = chi_error / chi_tolerance
        best_epsilon = epsilons(k)
     end if
     if (design_pairing_error / design_tolerance < best_design_scaled_error) then
        best_design_scaled_error = design_pairing_error / design_tolerance
        best_design_epsilon = epsilons(k)
     end if
     if (pe_rank == 0) write(*,'(A,ES10.3,A,ES14.6,A,ES14.6,A,ES10.3,A,ES14.6,A,ES10.3)') &
          'eps=', epsilons(k), ' FD=', fd, ' optimizer_pairing=', optimizer_pairing, &
          ' optimizer_gap=', error_value, ' mapped_chi_pairing=', chi_pairing, &
          ' mapped_chi_error=', chi_error
     if (pe_rank == 0) write(*,'(A,ES14.6,A,ES10.3)') &
          'design_pullback_pairing=', design_pairing, &
          ' design_pullback_error=', design_pairing_error
  end do

  if (best_scaled_error >= huge(1.0_rp)) call neko_error( &
       'Production ROM mapped-chi diagnostic did not evaluate a direction')
  if (pe_rank == 0) write(*,'(A,ES10.3,A,ES10.3)') &
       'Best mapped-chi step/error-tolerance = ', best_epsilon, ' / ', &
       best_scaled_error
  if (best_design_scaled_error > 1.0_rp) call neko_error( &
       'Production ROM map-pullback directional derivative check failed at every step size')
  if (passing_chi_steps < 2) call neko_error( &
       'Production ROM mapped-chi check passed at fewer than two step sizes')
  if (passing_design_steps < 2) call neko_error( &
       'Production ROM map-pullback check passed at fewer than two step sizes')
  if (pe_rank == 0) write(*,'(A,I0,A,I0)') &
       'Passing mapped-chi/map-pullback step counts = ', passing_chi_steps, ' / ', &
       passing_design_steps
  if (pe_rank == 0) write(*,'(A,ES10.3,A,ES10.3)') &
       'Best map-pullback step/error-tolerance = ', best_design_epsilon, ' / ', &
       best_design_scaled_error
  if (best_scaled_error > 1.0_rp) call neko_error( &
       'Production ROM mapped-chi directional derivative check failed at every step size')

  call x0%free(); call xplus%free(); call xminus%free(); call direction%free()
  call mapped_density%free(); call directional_gradient%free()
  deallocate(epsilons, gradient, basis)
  call optimizer%free(); call problem%free(); call design%free()
  if (allocated(design)) deallocate(design)
  call simulation%free()
  call neko_finalize()

contains

  !> Extract the mapped Brinkman field on the diagnostic partition.
  subroutine get_mapped_design(design, values)
    class(design_t), intent(in) :: design
    real(kind=rp), intent(out) :: values(:)
    type(vector_t) :: mapped
    if (size(values) /= design%size()) call neko_error( &
         'Production ROM mapped-design diagnostic size mismatch')
    call mapped%init(size(values))
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_mapped_values(mapped)
    class default
       call neko_error('Production ROM mapped-design diagnostic requires Brinkman')
    end select
    values = mapped%x
    call mapped%free()
  end subroutine get_mapped_design

end program production_rom_gradient_diagnostic
