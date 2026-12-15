!> MMA optimizer for a fixed-basis reduced Neko velocity problem.
!!
!! The reduced lifecycle and physical objective/sensitivity evaluation are
!! provided by rom_problem_t.  This type owns only MMA, full-order refresh,
!! validation diagnostics and optimizer logging.  A reduced candidate is never
!! rolled back by the ROM layer: validation reports scientific status but does
!! not veto the engineering optimization trajectory.
module rom_optimizer
  use optimizer, only: optimizer_t
  use mma, only: mma_t
  use problem, only: problem_t
  use design, only: design_t
  use brinkman_design, only: brinkman_design_t
  use constraint, only: constraint_t
  use dummy_constraint, only: dummy_constraint_t
  use simulation_m, only: simulation_t
  use rom_problem, only: rom_problem_t, rom_evaluation_result_t, &
       rom_optimizer_policy_t, rom_performance_metrics_t
  use rom_assembly, only: rom_reset_collective_counters, rom_get_collective_counters
  use rom_diagnostic_audit, only: rom_diagnostic_audit_t
  use rom_validation, only: rom_validation_metrics_t, rom_validation_accept
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use vector, only: vector_t
  use matrix, only: matrix_t
  use vector_math, only: vector_copy, vector_sub3, vector_absval, vector_glmax, &
       vector_glsc2, vector_glsubnorm, vector_cmult, vector_cfill
  use matrix_math, only: matrix_copy, matrix_glsc2, matrix_glsubnorm
  use device, only: DEVICE_TO_HOST, HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE
  use logger, only: neko_log
  use utils, only: neko_error, mkdir
  use comm, only: pe_rank, NEKO_COMM, MPI_REAL_PRECISION
  use mpi_f08, only: MPI_WTIME, MPI_Allreduce, MPI_IN_PLACE, MPI_MAX
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: rom_optimizer_t

  type, extends(optimizer_t) :: rom_optimizer_t
     type(mma_t) :: mma
     type(rom_problem_t) :: rom_problem
     type(vector_t) :: base_x
     logical :: unconstrained_problem = .false.
     integer :: inner_iterations = 1
     integer :: inner_counter = 0
     integer :: outer_max_iterations = 0
     real(kind=rp) :: tolerance = 1.0e-3_rp
     real(kind=rp) :: validation_tolerance = 5.0e-2_rp
     real(kind=rp) :: validation_gradient_tolerance = 5.0e-2_rp
     logical :: validate_full_order = .true.
     real(kind=rp) :: mma_scale = 1.0_rp
     logical :: mma_auto_scale = .false.
     logical :: diagnostic_audit = .false.
     logical :: audit_exact_algebraic = .false.
     real(kind=rp) :: mma_asyinit = 0.2_rp
     real(kind=rp) :: mma_asyincr = 1.2_rp
     real(kind=rp) :: mma_asydecr = 0.7_rp
     real(kind=rp) :: mma_move_limit = 0.2_rp
     real(kind=rp) :: mma_xmin = 0.0_rp
     real(kind=rp) :: mma_xmax = 1.0_rp
     type(rom_diagnostic_audit_t) :: audit
     logical, private :: enable_output = .true.
     logical :: supplied_basis_for_step = .false.
     logical :: validation_log_initialized = .false.
     logical :: rom_log_initialized = .false.
     logical :: performance_log_initialized = .false.
     character(len=64) :: performance_filename = 'rom_performance.csv'
     character(len=16) :: last_validation_status = 'initial'
     real(kind=rp) :: rom_forward_seconds = 0.0_rp
     real(kind=rp) :: rom_adjoint_seconds = 0.0_rp
     real(kind=rp) :: mma_seconds = 0.0_rp
     real(kind=rp) :: full_order_seconds = 0.0_rp
     real(kind=rp) :: design_mapping_seconds = 0.0_rp
     real(kind=rp) :: reconstruction_output_seconds = 0.0_rp
     real(kind=rp) :: performance_values(33) = 0.0_rp
   contains
     procedure, pass(this) :: init_from_json => rom_optimizer_init_from_json
     procedure, pass(this) :: free => rom_optimizer_free
     procedure, pass(this) :: initialize => rom_optimizer_initialize
     procedure, pass(this), public :: initialize_from_basis => &
          rom_optimizer_initialize_from_basis
     procedure, pass(this), public :: evaluate_fixed_basis => &
          rom_optimizer_evaluate_fixed_basis
     procedure, pass(this), public :: step_from_basis => &
          rom_optimizer_step_from_basis
     procedure, pass(this), public :: set_output_enabled => &
          rom_optimizer_set_output_enabled
     procedure, pass(this) :: step => rom_optimizer_step
     procedure, pass(this) :: validate => rom_optimizer_validate
     procedure, pass(this) :: write => rom_optimizer_write
     procedure, pass(this) :: save_checkpoint_components => &
          rom_optimizer_save_checkpoint_components
     procedure, pass(this) :: load_checkpoint_components => &
          rom_optimizer_load_checkpoint_components
  end type rom_optimizer_t

contains

  !> Enable or disable optimizer and ROM diagnostic output.
  !! This controls writes only; candidate evaluation and sensitivity
  !! calculations follow the same path in either mode.
  subroutine rom_optimizer_set_output_enabled(this, enabled)
    class(rom_optimizer_t), intent(inout) :: this
    logical, intent(in) :: enabled
    this%enable_output = enabled
  end subroutine rom_optimizer_set_output_enabled

  !> Read base optimizer, MMA, ROM and full-order validation settings.
  subroutine rom_optimizer_init_from_json(this, parameters, problem, design, &
       simulation)
    class(rom_optimizer_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(in) :: design
    type(simulation_t), optional, intent(in) :: simulation
    type(json_file) :: solver_parameters
    type(rom_optimizer_policy_t) :: rom_policy
    class(constraint_t), allocatable :: dummy_con
    integer :: max_iterations

    call this%free()
    call json_get(parameters, 'optimization.solver', solver_parameters)
    call this%read_base_settings(solver_parameters)
    call json_get_or_default(solver_parameters, 'max_iterations', &
         max_iterations, 20)
    this%outer_max_iterations = max_iterations
    call json_get_or_default(solver_parameters, 'tolerance', this%tolerance, &
         1.0e-3_rp)
    call json_get_or_default(solver_parameters, 'enable_output', &
         this%enable_output, .true.)

    ! MMA requires at least one constraint row.  Match mma_optimizer's
    ! unconstrained-problem behavior by adding a zero-gradient dummy row to
    ! the full-order problem when the user supplied no constraints.  The ROM
    ! problem still parses the original JSON and does not fabricate a volume
    ! constraint.
    this%unconstrained_problem = problem%get_n_constraints() == 0
    if (this%unconstrained_problem) then
       call neko_log%message('Unconstrained ROM problem detected. Adding a dummy MMA constraint.')
       allocate(dummy_constraint_t::dummy_con)
       select type (con => dummy_con)
       type is (dummy_constraint_t)
          call con%init_from_attributes(design)
       end select
       call problem%add_constraint(dummy_con)
       if (allocated(dummy_con)) deallocate(dummy_con)
    end if

    call this%rom_problem%init_from_json(parameters, problem)
    call this%rom_problem%get_optimizer_policy(rom_policy)
    this%inner_iterations = rom_policy%inner_iterations
    this%validate_full_order = rom_policy%validate_full_order
    this%validation_tolerance = rom_policy%validation_tolerance
    this%validation_gradient_tolerance = rom_policy%validation_gradient_tolerance
    this%diagnostic_audit = rom_policy%diagnostic_audit
    this%audit_exact_algebraic = rom_policy%audit_exact_algebraic
    call json_get_or_default(solver_parameters, 'mma.asyinit', &
         this%mma_asyinit, 0.2_rp)
    call json_get_or_default(solver_parameters, 'mma.asyincr', &
         this%mma_asyincr, 1.2_rp)
    call json_get_or_default(solver_parameters, 'mma.asydecr', &
         this%mma_asydecr, 0.7_rp)
    call json_get_or_default(solver_parameters, 'mma.move_limit', &
         this%mma_move_limit, 0.2_rp)
    call json_get_or_default(solver_parameters, 'mma.xmin', this%mma_xmin, 0.0_rp)
    call json_get_or_default(solver_parameters, 'mma.xmax', this%mma_xmax, 1.0_rp)
    if (this%inner_iterations < 0) call neko_error('invalid rom_mma inner_iterations')
    call this%base_x%init(design%size())
    call design%get_values(this%base_x)
    call this%mma%init(this%base_x, design%size(), problem%get_n_constraints(), &
         solver_parameters, this%mma_scale, this%mma_auto_scale)
    if (this%enable_output) call rom_optimizer_init_log(this, problem)
    call this%init_base('ROM_MMA', max_iterations)
  end subroutine rom_optimizer_init_from_json

  !> Release MMA, ROM problem and optimizer-owned work arrays.
  subroutine rom_optimizer_free(this)
    class(rom_optimizer_t), intent(inout) :: this
    ! CSV records own their units only for the duration of a write.  Do not
    ! close cached unit numbers here: simulation reset/restart code may have
    ! closed or reused them since the previous record.
    this%rom_log_initialized = .false.
    this%performance_log_initialized = .false.
    this%performance_filename = 'rom_performance.csv'
    this%unconstrained_problem = .false.
    call this%audit%free()
    call this%rom_problem%free()
    call this%base_x%free()
    call this%mma%free()
    call this%free_base()
    this%supplied_basis_for_step = .false.
    this%validation_log_initialized = .false.
    this%last_validation_status = 'initial'
  end subroutine rom_optimizer_free

  !> Initialise the ROM problem against the live Neko simulation.
  subroutine rom_optimizer_initialize(this, problem, design, simulation)
    class(rom_optimizer_t), intent(inout) :: this
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), optional, intent(inout) :: simulation
    if (.not. present(simulation)) call neko_error('rom_mma requires a simulation')
    call this%rom_problem%initialize(problem, design, simulation)
  end subroutine rom_optimizer_initialize

  !> Initialise the ROM problem from an externally supplied common basis.
  subroutine rom_optimizer_initialize_from_basis(this, basis, n_modes, &
       n_fields, simulation)
    class(rom_optimizer_t), intent(inout) :: this
    real(kind=rp), intent(in) :: basis(:, :)
    integer, intent(in) :: n_modes, n_fields
    type(simulation_t), intent(inout) :: simulation
    call this%rom_problem%initialize_from_basis(basis, n_modes, n_fields, simulation)
  end subroutine rom_optimizer_initialize_from_basis

  !> Evaluate a fixed-basis ROM and return physical objective sensitivities.
  subroutine rom_optimizer_evaluate_fixed_basis(this, design, objective, &
       gradient, constraint, final_state, chi_gradient, problem)
    class(rom_optimizer_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    real(kind=rp), intent(out) :: objective, gradient(:), constraint
    real(kind=rp), allocatable, intent(out) :: final_state(:)
    real(kind=rp), intent(out), optional :: chi_gradient(:)
    class(problem_t), intent(inout) :: problem
    type(vector_t) :: density, projected_gradient, constraint_values
    type(matrix_t) :: constraint_sensitivities
    integer :: n

    n = design%size()
    if (size(gradient) /= n) call neko_error('ROM diagnostic gradient size mismatch')
    call density%init(n)
    call projected_gradient%init(n)
    call this%rom_problem%compute(design, objective, final_state)
    call this%rom_problem%compute_sensitivity(density)
    call constraint_values%init(problem%get_n_constraints())
    call constraint_sensitivities%init(problem%get_n_constraints(),n)
    call problem%evaluate_constraints(design,constraint_values, &
         constraint_sensitivities)
    if (constraint_values%size() > 0) then
       constraint = constraint_values%x(1)
    else
       constraint = -1.0_rp
    end if
    if (present(chi_gradient)) then
       if (size(chi_gradient) /= n) call neko_error( &
            'ROM diagnostic chi-gradient size mismatch')
       if (NEKO_BCKND_DEVICE .eq. 1) call density%copy_from(DEVICE_TO_HOST, sync=.true.)
       chi_gradient = density%x
    end if
    call this%rom_problem%project_density(design, density, projected_gradient)
    if (NEKO_BCKND_DEVICE .eq. 1) call projected_gradient%copy_from( &
         DEVICE_TO_HOST, sync=.true.)
    gradient = projected_gradient%x
    call density%free()
    call projected_gradient%free()
    call constraint_values%free()
    call constraint_sensitivities%free()
  end subroutine rom_optimizer_evaluate_fixed_basis

  !> Run one MMA step using a basis supplied by the caller.
  function rom_optimizer_step_from_basis(this, iter, problem, design, &
       simulation, basis, n_modes, n_fields) result(converged)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter, n_modes, n_fields
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), intent(in) :: basis(:, :)
    logical :: converged
    call this%rom_problem%initialize_from_basis(basis, n_modes, n_fields, simulation)
    this%supplied_basis_for_step = .true.
    converged = this%step(iter, problem, design, simulation)
    this%supplied_basis_for_step = .false.
  end function rom_optimizer_step_from_basis

  !> Feasible one-sided audit along the unmodified first MMA step.  The frozen
  !! experiment starts with the current physical basis and leaves all its
  !! design-independent operators intact; only mapped Brinkman terms vary.
  !! The caller immediately recomputes the actual MMA candidate afterwards.
  subroutine rom_optimizer_lagged_fd(this, design, outer, x0, x1, density, gradient, f0)
    class(rom_optimizer_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    integer, intent(in) :: outer
    type(vector_t), intent(inout) :: x0, x1, density, gradient
    real(kind=rp), intent(in) :: f0
    type(vector_t) :: d, probe, directional_gradient, exact_density
    type(rom_evaluation_result_t) :: evaluation
    type(rom_optimizer_policy_t) :: rom_policy
    real(kind=rp) :: steps(4), dot, true_dot
    real(kind=rp) :: exact_dot, t, value, taylor_remainder
    real(kind=rp), allocatable :: values(:,:), base(:), deriv(:), objective_logs(:)
    real(kind=rp), allocatable :: state(:)
    character(len=256), allocatable :: objective_headers(:)
    integer :: mode, mode_count, level, sample, unit, ios
    logical :: exists, saved_frozen
    character(len=:), allocatable :: path, directory
    character(len=16) :: mode_name

    call this%rom_problem%get_optimizer_policy(rom_policy)

    steps = [0.1_rp, 0.03_rp, 0.01_rp, 0.003_rp]
    call x0%copy_from(DEVICE_TO_HOST, sync=.true.)
    call x1%copy_from(DEVICE_TO_HOST, sync=.true.)
    call d%init(x0%size()); call probe%init(x0%size())
    d%x = x1%x - x0%x
    if (NEKO_BCKND_DEVICE .eq. 1) call d%copy_from(HOST_TO_DEVICE, sync=.true.)
    dot = vector_glsc2(gradient, d)
    ! MMA uses the average-mass projection; a mathematical directional
    ! derivative instead uses the local SEM mass weights after map transpose.
    call directional_gradient%init(x0%size())
    call design%map_backward(density)
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_sensitivity(directional_gradient)
       call des%convert_to_directional_derivative(directional_gradient)
    class default
       call neko_error('directional audit requires a Brinkman design')
    end select
    true_dot = vector_glsc2(directional_gradient, d)
    exact_dot = 0.0_rp
    if (this%audit_exact_algebraic) then
       call exact_density%init(x0%size())
       call this%rom_problem%compute_density(exact_density, 'exact_algebraic')
       call design%map_backward(exact_density)
       select type (des => design)
       type is (brinkman_design_t)
          call des%get_sensitivity(directional_gradient)
          call des%convert_to_directional_derivative(directional_gradient)
       class default
          call neko_error('directional audit requires a Brinkman design')
       end select
       exact_dot = vector_glsc2(directional_gradient, d)
       call exact_density%free()
       ! Restore the selected mapped sensitivity held by the design.
       call design%map_backward(density)
    end if
    call this%rom_problem%get_evaluation_result(evaluation)
    call rom_optimizer_get_rom_objectives(this%rom_problem, &
         objective_headers, objective_logs)
    allocate(base(size(objective_logs)+1), values(size(objective_logs)+1,2), &
         deriv(size(objective_logs)+1))
    base = [f0, objective_logs]
    directory = trim(this%rom_problem%get_output_root())//'/diagnostic_audit'
    if (pe_rank == 0) then
       call mkdir(trim(this%rom_problem%get_output_root()))
       call mkdir(directory)
    end if
    path = directory//'/mma_directional_fd.csv'
    if (pe_rank == 0) then
       inquire(file=path, exist=exists)
       open(newunit=unit, file=path, status='unknown', position='append', &
            action='write', iostat=ios)
       if (ios /= 0) call neko_error('cannot open MMA directional audit')
       if (.not. exists) then
          write(unit,'(A)',advance='no') &
               'outer,sensitivity_source,mode,h,total_fd'
          call rom_optimizer_append_objective_headers(unit, objective_headers, '_fd')
          write(unit,'(A)',advance='no') &
               ',selected_mma_gradient_dot_step,selected_directional_dot_step,'// &
               'exact_algebraic_audit_enabled,exact_algebraic_unverified_dot_step,total_at_0'
          call rom_optimizer_append_objective_headers(unit, objective_headers, '_at_0')
          write(unit,'(A)',advance='no') ',total_at_h'
          call rom_optimizer_append_objective_headers(unit, objective_headers, '_at_h')
          write(unit,'(A)',advance='no') ',total_at_2h'
          call rom_optimizer_append_objective_headers(unit, objective_headers, '_at_2h')
          write(unit,'(A)') ',taylor_remainder_at_h'
       end if
       close(unit)
    end if
    call this%rom_problem%begin_basis_fd_diagnostic(saved_frozen)
    mode_count = 2
    if (rom_policy%closure_frozen_basis_only) mode_count = 1
    do mode = 1, mode_count
       if (rom_policy%closure_frozen_basis_only) then
          mode_name = 'closure_frozen'
          call this%rom_problem%end_basis_fd_diagnostic(saved_frozen)
       else if (mode == 1) then
          mode_name = 'frozen'
          call this%rom_problem%freeze_basis_fd_diagnostic()
       else
          mode_name = 'adaptive'
          call this%rom_problem%end_basis_fd_diagnostic(saved_frozen)
       end if
       ! h=0.5 additionally records the actual MMA endpoint at 2h=1.
       do level = 1, 5
          if (level <= 4) then
             t = steps(level)
          else
             t = 0.5_rp
          end if
          do sample = 1, 2
             probe%x = x0%x + (real(sample,rp)*t)*d%x
             if (NEKO_BCKND_DEVICE .eq. 1) call probe%copy_from(HOST_TO_DEVICE, sync=.true.)
             call design%update_design(probe)
             call this%rom_problem%compute(design, value, final_state=state)
             call this%rom_problem%get_evaluation_result(evaluation)
             call rom_optimizer_get_rom_objectives(this%rom_problem, &
                  objective_headers, objective_logs)
             if (allocated(state)) deallocate(state)
             if (size(objective_logs)+1 /= size(values,1)) &
                  call neko_error('ROM objective log size changed during directional audit')
             values(:,sample) = [value, objective_logs]
          end do
          deriv = (-3.0_rp*base + 4.0_rp*values(:,1) - values(:,2))/(2.0_rp*t)
          taylor_remainder = values(1,1) - base(1) - t*true_dot
          if (pe_rank == 0) then
             open(newunit=unit, file=path, status='old', position='append', action='write', iostat=ios)
             if (ios /= 0) call neko_error('cannot append MMA directional audit')
             write(unit,'(*(G0,:,","))') outer, trim(evaluation%sensitivity_source), &
                  trim(mode_name), t, deriv(1), deriv(2:), dot, true_dot, &
                  this%audit_exact_algebraic, exact_dot, base(1), base(2:), &
                  values(1,1), values(2:,1), values(1,2), values(2:,2), &
                  taylor_remainder
             close(unit)
          end if
       end do
    end do
    call this%rom_problem%end_basis_fd_diagnostic(saved_frozen)
    ! The caller updates to x1 and recomputes the forward/adjoint cache next.
    call design%update_design(x1)
    deallocate(objective_headers, objective_logs, base, values, deriv)
    call d%free(); call probe%free(); call directional_gradient%free()
  end subroutine rom_optimizer_lagged_fd

  !> Run ROM MMA and full-order validation diagnostics for one iteration.
  function rom_optimizer_step(this, iter, problem, design, simulation) result(converged)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), optional, intent(inout) :: simulation
    type(vector_t) :: x, xold, fval, df0dx, dx, density, old_design
    type(vector_t) :: taylor_x, taylor_direction
    type(vector_t) :: predicted_gradient
    type(vector_t) :: exact_density, projected_density
    type(vector_t) :: exact_gradient, projected_gradient
    type(vector_t) :: exact_density_before, projected_density_before
    type(vector_t) :: exact_gradient_before, projected_gradient_before
    type(vector_t) :: exact_gradient_reference, projected_gradient_reference
    type(vector_t) :: selected_gradient_before, selected_density_before
    type(vector_t) :: first_update
    type(vector_t) :: fom_initial_raw, fom_initial_gradient
    type(vector_t) :: fom_candidate_raw, fom_candidate_gradient
    type(vector_t) :: fom_initial_constraints, fom_candidate_constraints
    type(matrix_t) :: fom_initial_constraint_gradient
    type(matrix_t) :: fom_candidate_constraint_gradient
    type(matrix_t) :: fom_initial_constraint_raw
    type(matrix_t) :: fom_candidate_constraint_raw
    type(matrix_t) :: dfdx, predicted_constraint_gradient
    real(kind=rp), allocatable :: rom_state(:)
    real(kind=rp) :: rom_objective, actual_objective
    real(kind=rp), allocatable :: predicted_constraints(:), actual_constraints(:)
    real(kind=rp) :: global_max, global_norm
    real(kind=rp) :: objective_gradient_error, constraint_gradient_error
    real(kind=rp) :: exact_gradient_error, projected_gradient_error
    real(kind=rp) :: reference_objective, rom_reference_objective
    real(kind=rp) :: predicted_improvement, actual_improvement
    real(kind=rp) :: rom_objective_before
    real(kind=rp) :: selected_gradient_device_error
    real(kind=rp) :: selected_gradient_device_error_before
    real(kind=rp) :: initial_full_objective
    real(kind=rp) :: fom_sensitivity_norm, rom_sensitivity_norm
    real(kind=rp) :: sensitivity_difference_norm, sensitivity_cosine
    real(kind=rp) :: sensitivity_relative_difference
    integer :: sensitivity_unit
    character(len=512) :: sensitivity_comparison_file
    real(kind=rp), allocatable :: initial_constraints(:)
    real(kind=rp), allocatable :: constraint_before(:)
    real(kind=rp), allocatable :: reference_log_values(:)
    character(len=256), allocatable :: objective_log_headers(:)
    real(kind=rp), allocatable :: objective_log_values(:)
    real(kind=rp), allocatable :: objective_log_values_before(:)
    real(kind=rp), allocatable :: fom_initial_objective_values(:)
    real(kind=rp), allocatable :: fom_candidate_objective_values(:)
    integer :: reference_log_size
    logical :: reference_available
    type(rom_validation_metrics_t) :: validation_metrics
    type(rom_evaluation_result_t) :: evaluation
    type(rom_optimizer_policy_t) :: rom_policy
    logical :: converged, validation_checked, validation_passed
    integer :: inner, n, m, rom_outer
    real(kind=rp) :: timer_start
    logical :: audit_active
    logical :: exact_diagnostic_active, projected_diagnostic_active
    character(len=512) :: audit_design_file
    character(len=32) :: exact_sensitivity_source

    if (.not. present(simulation)) call neko_error('rom_mma step requires simulation')
    call this%rom_problem%sync_objective_weights(problem)
    reference_objective = 0.0_rp
    reference_available = .false.
    reference_log_size = problem%get_log_size(.true.)
    if (reference_log_size > 0) then
       allocate(reference_log_values(reference_log_size))
       call problem%get_log_values(reference_log_values, .true.)
       reference_objective = reference_log_values(1)
       reference_available = .true.
    end if
    this%rom_forward_seconds = 0.0_rp
    this%rom_adjoint_seconds = 0.0_rp
    this%mma_seconds = 0.0_rp
    this%full_order_seconds = 0.0_rp
    call simulation%reset()
    ! The first ROM lifecycle is entered by the optimizer with index one,
    ! while its reference state is the design-zero full-order solution.
    ! Archive ROM/POD data by the physical design being integrated.
    rom_outer = max(0, iter - 1)
    ! The basis handoff runs before the ROM output streams are initialised.
    ! Set the shared design index first so its admissibility diagnostics land
    ! in the same outer_NNN directory as the Fortran/Python ROM artifacts.
    call simulation%set_design_iteration(rom_outer)
    if (.not. this%supplied_basis_for_step) then
       call this%rom_problem%refresh(simulation)
    end if
    call this%rom_problem%get_optimizer_policy(rom_policy)
    if (this%enable_output) call this%rom_problem%initialize_outputs(design, simulation, rom_outer)

    ! The streamed/POD basis is not available during optimizer initialization.
    ! Create the audit only after refresh (or an externally supplied basis), so
    ! its metadata and vector partition describe the actual final basis.
    if (this%diagnostic_audit .and. rom_policy%forward_constrained_enriched .and. &
         .not. this%audit%initialized) then
       call this%audit%init(trim(this%rom_problem%get_output_root())// &
            '/diagnostic_audit', this%rom_problem, this%mma, &
            this%outer_max_iterations, this%inner_iterations, this%tolerance, &
            this%validation_tolerance, this%validation_gradient_tolerance, &
            this%mma_scale, this%mma_auto_scale, this%mma_asyinit, &
            this%mma_asyincr, this%mma_asydecr, this%mma_move_limit, &
            this%mma_xmin, this%mma_xmax)
    end if

    n = design%size(); m = problem%get_n_constraints()
    call x%init(n); call xold%init(n); call old_design%init(n)
    call fval%init(m); call df0dx%init(n); call dx%init(n); call density%init(n)
    call dfdx%init(m, n)
    call predicted_gradient%init(n)
    call predicted_constraint_gradient%init(m, n)
    call first_update%init(n)
    first_update = 0.0_rp
    call design%get_values(x)
    call vector_copy(old_design, x)
    audit_active = this%diagnostic_audit .and. rom_policy%forward_constrained_enriched

    ! Preserve the FOM mean-state adjoint gradient before any ROM mapping or
    ! Taylor probes alter design-side work vectors.  The unsteady FOM adjoint
    ! restores the window-mean primal in problem_run_backward_unsteady, so
    ! this sensitivity is the regularized mean-only objective derivative.
    if (this%inner_iterations == 0 .and. .not. audit_active) then
       call fom_initial_gradient%init(n)
       select type (des_initial => design)
       type is (brinkman_design_t)
          call des_initial%get_sensitivity(fom_initial_gradient)
          call des_initial%project_sensitivity(fom_initial_gradient)
       class default
          call problem%get_objective_sensitivities(fom_initial_gradient)
       end select
    end if

    call this%rom_problem%get_evaluation_result(evaluation)
    exact_sensitivity_source = 'exact_galerkin'
    if (rom_policy%experimental_algebraic) &
         exact_sensitivity_source = 'exact_algebraic'
    exact_diagnostic_active = audit_active .or. &
         trim(evaluation%sensitivity_source) == trim(exact_sensitivity_source)
    projected_diagnostic_active = audit_active .or. &
         trim(evaluation%sensitivity_source) == 'projected_adjoint'
    if (audit_active) then
       call exact_density%init(n)
       call projected_density%init(n)
       call exact_gradient%init(n)
       call projected_gradient%init(n)
       call exact_density_before%init(n)
       call projected_density_before%init(n)
       call exact_gradient_before%init(n)
       call projected_gradient_before%init(n)
       call exact_gradient_reference%init(n)
       call projected_gradient_reference%init(n)
       call selected_gradient_before%init(n)
       call selected_density_before%init(n)
       call fom_initial_raw%init(n)
       call fom_initial_gradient%init(n)
       call fom_candidate_raw%init(n)
       call fom_candidate_gradient%init(n)
       call fom_initial_constraints%init(m)
       call fom_candidate_constraints%init(m)
       call fom_initial_constraint_gradient%init(m, n)
       call fom_candidate_constraint_gradient%init(m, n)
       call fom_initial_constraint_raw%init(m, n)
       call fom_candidate_constraint_raw%init(m, n)
       allocate(initial_constraints(m), constraint_before(m))

       ! rom_problem_initialize has just completed the matching full-order
       ! reference lifecycle.  Capture its objective, constraints and mapped
       ! gradient before the ROM changes any design state.
       call problem%get_objective_value(initial_full_objective)
       call problem%get_constraint_values(fom_initial_constraints)
       call fom_initial_constraints%copy_from(DEVICE_TO_HOST, sync=.true.)
       initial_constraints = fom_initial_constraints%x
       call problem%get_constraint_sensitivities(fom_initial_constraint_raw)
       call matrix_copy(fom_initial_constraint_gradient, fom_initial_constraint_raw)
       select type (des_initial => design)
       type is (brinkman_design_t)
          call des_initial%get_sensitivity(fom_initial_raw)
          call vector_copy(fom_initial_gradient, fom_initial_raw)
          call des_initial%project_sensitivity(fom_initial_gradient)
          call des_initial%project_sensitivity(fom_initial_constraint_gradient)
       class default
          call problem%get_objective_sensitivities(fom_initial_gradient)
          call vector_copy(fom_initial_raw, fom_initial_gradient)
       end select
       call fom_initial_gradient%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_initial_raw%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_initial_constraint_gradient%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_initial_constraint_raw%copy_from(DEVICE_TO_HOST, sync=.true.)
       call rom_optimizer_get_rom_objectives(this%rom_problem, &
            objective_log_headers, objective_log_values)
       allocate(fom_initial_objective_values(size(objective_log_headers)))
       fom_initial_objective_values = 0.0_rp
       if (reference_available .and. size(fom_initial_objective_values) > 0) &
            fom_initial_objective_values = reference_log_values(2: &
            1+size(fom_initial_objective_values))
    end if

    ! Evaluate the current design once before the first MMA update.  The
    ! resulting ROM forward/adjoint and gradients are consumed by the first
    ! inner update and then replaced only after the design has changed.
    this%design_mapping_seconds = 0.0_rp
    this%reconstruction_output_seconds = 0.0_rp
    call rom_optimizer_evaluate_rom_state(this,problem,design,'initial ROM', &
         rom_objective,rom_state,density,df0dx,fval,dfdx,evaluation, &
         objective_log_headers,objective_log_values)
    rom_reference_objective = rom_objective
    ! A zero-inner-step URANS run is the reference ROM evaluation. Exercise
    ! its assembled, frozen-closure design derivative before writing the
    ! reference outputs; no MMA update or full-order probe is involved.
    if (rom_policy%closure_time_varying_reference .and. &
         this%inner_iterations == 0 .and. iter == 1) then
       call taylor_direction%init(n)
       call vector_cfill(taylor_direction, 1.0_rp)
       timer_start = sqrt(vector_glsc2(taylor_direction, taylor_direction))
       if (timer_start <= 0.0_rp) call neko_error('URANS Taylor direction is empty')
       call vector_cmult(taylor_direction, 1.0_rp/timer_start)
       if (NEKO_BCKND_DEVICE .eq. 1) &
            call taylor_direction%copy_from(DEVICE_TO_HOST, sync=.true.)
       call x%copy_from(DEVICE_TO_HOST, sync=.true.)
       call taylor_x%init(n)
       taylor_x%x = x%x + taylor_direction%x
       if (NEKO_BCKND_DEVICE .eq. 1) &
            call taylor_x%copy_from(HOST_TO_DEVICE, sync=.true.)
       call rom_optimizer_lagged_fd(this, design, max(0, iter-1), x, &
            taylor_x, density, df0dx, rom_objective)
       call design%update_design(x)
       call this%rom_problem%compute(design, rom_objective, final_state=rom_state)
       call this%rom_problem%get_evaluation_result(evaluation)
       call this%rom_problem%compute_sensitivity(density)
       call this%rom_problem%project_density(design, density, df0dx)
       call taylor_x%free(); call taylor_direction%free()
    end if
    if (audit_active) then
       call this%rom_problem%compute_density(exact_density, &
            trim(exact_sensitivity_source))
       call this%rom_problem%compute_density(projected_density, 'projected_adjoint')
       call this%rom_problem%project_density(design, exact_density, exact_gradient)
       call this%rom_problem%project_density(design, projected_density, projected_gradient)
       call vector_copy(exact_gradient_reference, exact_gradient)
       call vector_copy(projected_gradient_reference, projected_gradient)
       call rom_optimizer_check_finite_vector('initial exact Galerkin gradient', exact_gradient%x)
       call rom_optimizer_check_finite_vector('initial projected-adjoint gradient', projected_gradient%x)
       if (trim(evaluation%sensitivity_source) == &
            trim(exact_sensitivity_source)) then
          selected_gradient_device_error = vector_glsubnorm(df0dx, exact_gradient) / &
               max(1.0_rp, sqrt(vector_glsc2(exact_gradient, exact_gradient)))
       else
          selected_gradient_device_error = vector_glsubnorm(df0dx, projected_gradient) / &
               max(1.0_rp, sqrt(vector_glsc2(projected_gradient, projected_gradient)))
       end if
       write(audit_design_file, '("vectors/outer_",I0,"_inner_0_design.bin")') rom_outer
       call this%audit%write_evaluation(rom_outer, 0, x, density, df0dx, exact_density, &
            exact_gradient, projected_density, projected_gradient, fval%x, dfdx)
       call this%audit%write_full_evaluation(rom_outer, 0, x, fom_initial_raw, &
            fom_initial_gradient, initial_constraints, fom_initial_constraint_gradient)
       call this%audit%write_gradient_comparison('reference', rom_outer, 0, exact_gradient, &
            projected_gradient, fom_initial_gradient)
       call this%audit%write_objective_comparison('reference', rom_outer, 0, &
            trim(audit_design_file), &
            rom_objective, objective_log_headers, objective_log_values, &
            initial_full_objective, fom_initial_objective_values)
       call this%mma%KKT(x, df0dx, fval, dfdx)
       constraint_before = fval%x
       call this%audit%write_step(rom_outer, 0, x, x, exact_gradient, projected_gradient, &
            df0dx, rom_objective, rom_objective, objective_log_headers, &
            objective_log_values, objective_log_values, constraint_before, constraint_before, &
            this%mma%get_residumax(), this%mma%get_residunorm(), &
            selected_gradient_device_error)
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) call fval%copy_from(DEVICE_TO_HOST, sync = .true.)
    ! Record the reference ROM lifecycle before the first MMA update.  This is
    ! the reduced counterpart of the full-order outer record and is essential
    ! for comparing the first ROM trajectory against the unchanged design.
    call rom_optimizer_write_inner(this, rom_outer, 0, rom_objective, fval%x)
    ! Stamp the complete initial ROM state after its adjoint sensitivity has
    ! been formed.  This produces the inner-zero forward, design and
    ! sensitivity fields in the same output lifecycle as later inner steps.
    if (this%enable_output .and. allocated(rom_state)) then
       timer_start = real(MPI_WTIME(), rp)
       call this%rom_problem%write_outputs(design, simulation, 0, rom_state)
       call this%rom_problem%write_inner_diagnostics(rom_outer, 0, rom_objective, &
            fval%x, this%rom_forward_seconds, this%rom_adjoint_seconds, 0.0_rp)
       this%reconstruction_output_seconds = this%reconstruction_output_seconds + &
            real(MPI_WTIME(), rp) - timer_start
    end if
    call rom_optimizer_write_performance(this, rom_outer, 0)

    ! A zero-inner run is the requested reference evaluation.  Initialization
    ! already computed the matching FOM objective/adjoint; do not enter the
    ! candidate-validation tail below, which would rerun the full-order solve
    ! at the unchanged design despite there being no MMA candidate.
    if (this%inner_iterations == 0) then
       call vector_sub3(dx, df0dx, fom_initial_gradient)
       fom_sensitivity_norm = sqrt(vector_glsc2(fom_initial_gradient, fom_initial_gradient))
       rom_sensitivity_norm = sqrt(vector_glsc2(df0dx, df0dx))
       sensitivity_difference_norm = sqrt(vector_glsc2(dx, dx))
       sensitivity_relative_difference = sensitivity_difference_norm / &
            max(fom_sensitivity_norm, tiny(1.0_rp))
       sensitivity_cosine = vector_glsc2(fom_initial_gradient, df0dx) / &
            max(fom_sensitivity_norm * rom_sensitivity_norm, tiny(1.0_rp))
       if (pe_rank == 0 .and. len_trim(this%rom_problem%get_outer_output_directory()) > 0) then
          sensitivity_comparison_file = &
               trim(this%rom_problem%get_outer_output_directory())// &
               '/sensitivity_comparison_inner_000.csv'
          open(newunit=sensitivity_unit, file=trim(sensitivity_comparison_file), &
               status='replace', action='write')
          write(sensitivity_unit, '(A)') &
               'fom_objective_logged,rom_objective,sensitivity_interpretation,'// &
               'design_projection,fom_l2_norm,rom_l2_norm,difference_l2_norm,'// &
               'relative_difference_to_fom,cosine_similarity'
          write(sensitivity_unit, '(*(G0,:,","))') &
               'instantaneous_dns_value', 'mean_only_surrogate_value', &
               'regularized_mean_state_adjoint_vs_mean_only_rom', &
               'same_objective_weights_and_average_sem_design_mass', &
               fom_sensitivity_norm, rom_sensitivity_norm, &
               sensitivity_difference_norm, sensitivity_relative_difference, &
               sensitivity_cosine
          close(sensitivity_unit)
       end if
       converged = .true.
       call x%free(); call xold%free(); call old_design%free(); call fval%free()
       call df0dx%free(); call dx%free(); call density%free(); call dfdx%free()
       call predicted_gradient%free(); call predicted_constraint_gradient%free()
       call first_update%free()
       if (audit_active) then
          call exact_density%free(); call projected_density%free()
          call exact_gradient%free(); call projected_gradient%free()
          call exact_density_before%free(); call projected_density_before%free()
          call exact_gradient_before%free(); call projected_gradient_before%free()
          call exact_gradient_reference%free(); call projected_gradient_reference%free()
          call selected_gradient_before%free(); call selected_density_before%free()
          call fom_initial_raw%free(); call fom_initial_gradient%free()
          call fom_candidate_raw%free(); call fom_candidate_gradient%free()
          call fom_initial_constraints%free(); call fom_candidate_constraints%free()
          call fom_initial_constraint_gradient%free()
          call fom_candidate_constraint_gradient%free()
          call fom_initial_constraint_raw%free(); call fom_candidate_constraint_raw%free()
       end if
       if (allocated(rom_state)) deallocate(rom_state)
       if (.not. audit_active) call fom_initial_gradient%free()
       if (allocated(initial_constraints)) deallocate(initial_constraints)
       if (allocated(constraint_before)) deallocate(constraint_before)
       if (allocated(objective_log_headers)) deallocate(objective_log_headers)
       if (allocated(objective_log_values)) deallocate(objective_log_values)
       if (allocated(objective_log_values_before)) deallocate(objective_log_values_before)
       if (allocated(fom_initial_objective_values)) deallocate(fom_initial_objective_values)
       if (allocated(fom_candidate_objective_values)) deallocate(fom_candidate_objective_values)
       if (allocated(reference_log_values)) deallocate(reference_log_values)
       return
    end if

    do inner = 1, this%inner_iterations
       this%inner_counter = this%inner_counter + 1
       call vector_copy(xold, x)
       if (audit_active) then
          call vector_copy(selected_gradient_before, df0dx)
          call vector_copy(selected_density_before, density)
          call vector_copy(exact_density_before, exact_density)
          call vector_copy(projected_density_before, projected_density)
          call vector_copy(exact_gradient_before, exact_gradient)
          call vector_copy(projected_gradient_before, projected_gradient)
          objective_log_values_before = objective_log_values
          rom_objective_before = rom_objective
          selected_gradient_device_error_before = selected_gradient_device_error
          constraint_before = fval%x
       end if
       ! mma%update applies its configured xmin/xmax and mma.move_limit when
       ! constructing the subproblem. Do not alter that MMA solution with a
       ! second ROM-specific clip relative to the outer design.
       timer_start = real(MPI_WTIME(), rp)
       call this%mma%update(this%inner_counter, x, df0dx, fval, dfdx)
       this%mma_seconds = real(MPI_WTIME(), rp) - timer_start
       call rom_optimizer_check_finite_vector('MMA design candidate', x%x)
       if (rom_policy%closure_directional_fd_check .and. inner == 1) &
            call rom_optimizer_lagged_fd(this, design, rom_outer, xold, x, &
            density, df0dx, rom_objective)
       if (this%diagnostic_audit .and. rom_policy%experimental_algebraic .and. inner == 1) &
            call rom_optimizer_lagged_fd(this, design, rom_outer, xold, x, density, df0dx, rom_objective)
       this%design_mapping_seconds = 0.0_rp
       this%reconstruction_output_seconds = 0.0_rp
       timer_start = real(MPI_WTIME(), rp)
       call design%update_design(x)
       this%design_mapping_seconds = this%design_mapping_seconds + &
            real(MPI_WTIME(), rp) - timer_start

       ! Evaluate the updated design exactly once.  This evaluation supplies
       ! the KKT check, output fields, and the cached state/gradient used by
       ! the next inner update; the next loop entrance does not repeat it.
       call rom_optimizer_evaluate_rom_state(this,problem,design,'ROM', &
            rom_objective,rom_state,density,df0dx,fval,dfdx,evaluation, &
            objective_log_headers,objective_log_values)
       call this%mma%KKT(x, df0dx, fval, dfdx)

       call vector_sub3(dx, x, xold)
       if (audit_active .and. inner == 1) call vector_copy(first_update, dx)
       call vector_absval(dx)
       global_max = vector_glmax(dx)
       global_norm = sqrt(vector_glsc2(dx, dx))
       this%max_design_change = global_max
       this%norm2_design_change = global_norm
       if (NEKO_BCKND_DEVICE .eq. 1) call fval%copy_from(DEVICE_TO_HOST, sync = .true.)
       if (audit_active) then
          call this%rom_problem%compute_density(exact_density, &
               trim(exact_sensitivity_source))
          call this%rom_problem%compute_density(projected_density, 'projected_adjoint')
          call this%rom_problem%project_density(design, exact_density, exact_gradient)
          call this%rom_problem%project_density(design, projected_density, projected_gradient)
          if (trim(evaluation%sensitivity_source) == &
               trim(exact_sensitivity_source)) then
             selected_gradient_device_error = vector_glsubnorm(df0dx, exact_gradient) / &
                  max(1.0_rp, sqrt(vector_glsc2(exact_gradient, exact_gradient)))
          else
             selected_gradient_device_error = vector_glsubnorm(df0dx, projected_gradient) / &
                  max(1.0_rp, sqrt(vector_glsc2(projected_gradient, projected_gradient)))
          end if
          call this%audit%write_evaluation(rom_outer, inner, x, density, df0dx, exact_density, &
               exact_gradient, projected_density, projected_gradient, fval%x, dfdx)
          call this%audit%write_step(rom_outer, inner, xold, x, exact_gradient_before, &
               projected_gradient_before, selected_gradient_before, &
               rom_objective_before, rom_objective, objective_log_headers, &
               objective_log_values_before, objective_log_values, constraint_before, fval%x, &
               this%mma%get_residumax(), this%mma%get_residunorm(), &
               selected_gradient_device_error_before)
          selected_gradient_device_error_before = selected_gradient_device_error
       end if
       call rom_optimizer_write_inner(this, rom_outer, inner, rom_objective, fval%x)
       if (this%enable_output .and. allocated(rom_state)) then
          timer_start = real(MPI_WTIME(), rp)
          call this%rom_problem%write_outputs(design, simulation, inner, rom_state)
          call this%rom_problem%write_inner_diagnostics(rom_outer, inner, &
               rom_objective, fval%x, this%rom_forward_seconds, &
               this%rom_adjoint_seconds, this%mma_seconds)
          this%reconstruction_output_seconds = this%reconstruction_output_seconds + &
               real(MPI_WTIME(), rp) - timer_start
       end if
       call rom_optimizer_write_performance(this, rom_outer, inner)
       if (pe_rank == 0) write(*,'(A,I0,A,I0,A,ES12.4,A,ES12.4)') &
            'ROM outer ', rom_outer, ', inner ', inner, ': objective=', rom_objective, &
            ', max design change=', global_max
       if (this%get_stop_design_change() >= 0.0_rp .and. &
            global_max < this%get_stop_design_change()) exit
    end do

    if (allocated(predicted_constraints)) deallocate(predicted_constraints)
    allocate(predicted_constraints(m))
    predicted_constraints = fval%x
    call vector_copy(predicted_gradient, df0dx)
    call matrix_copy(predicted_constraint_gradient, dfdx)
    exact_gradient_error = -1.0_rp
    projected_gradient_error = -1.0_rp
    if (rom_policy%forward_constrained_enriched) then
       if (.not. audit_active) then
          if (exact_diagnostic_active) then
             call exact_density%init(n)
             call exact_gradient%init(n)
          end if
          if (projected_diagnostic_active) then
             call projected_density%init(n)
             call projected_gradient%init(n)
          end if
       end if
       if (exact_diagnostic_active) then
          call this%rom_problem%compute_density(exact_density, &
               trim(exact_sensitivity_source))
          call rom_optimizer_check_finite_vector('exact Galerkin raw density', &
               exact_density%x)
          call this%rom_problem%project_density(design, exact_density, exact_gradient)
          call rom_optimizer_check_finite_vector('exact Galerkin gradient', &
               exact_gradient%x)
       end if
       if (projected_diagnostic_active) then
          call this%rom_problem%compute_density(projected_density, 'projected_adjoint')
          call rom_optimizer_check_finite_vector('projected-adjoint raw density', &
               projected_density%x)
          call this%rom_problem%project_density(design, projected_density, projected_gradient)
          call rom_optimizer_check_finite_vector('projected-adjoint gradient', &
               projected_gradient%x)
       end if
    end if
    call design%get_values(x)
    call vector_sub3(dx, x, old_design)
    call vector_absval(dx)
    global_max = vector_glmax(dx)
    global_norm = sqrt(vector_glsc2(dx, dx))
    this%max_design_change = global_max
    this%norm2_design_change = global_norm

    if (audit_active) then
       call rom_optimizer_evaluate_full_order_candidate(this,problem,design, &
            simulation,iter,m,.true.,fval,df0dx,dfdx,actual_objective, &
            actual_constraints,fom_candidate_raw,fom_candidate_gradient, &
            fom_candidate_constraint_raw,fom_candidate_constraint_gradient)
    else
       call rom_optimizer_evaluate_full_order_candidate(this,problem,design, &
            simulation,iter,m,.false.,fval,df0dx,dfdx,actual_objective, &
            actual_constraints)
    end if
    if (rom_policy%forward_constrained_enriched .and. exact_diagnostic_active) then
       exact_gradient_error = vector_glsubnorm(df0dx, exact_gradient) / &
            max(1.0_rp, sqrt(vector_glsc2(df0dx, df0dx)))
    end if
    if (rom_policy%forward_constrained_enriched .and. projected_diagnostic_active) then
       projected_gradient_error = vector_glsubnorm(df0dx, projected_gradient) / &
            max(1.0_rp, sqrt(vector_glsc2(df0dx, df0dx)))
    end if
    if (audit_active) then
       call fom_candidate_raw%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_candidate_gradient%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_candidate_constraint_raw%copy_from(DEVICE_TO_HOST, sync=.true.)
       call fom_candidate_constraint_gradient%copy_from(DEVICE_TO_HOST, sync=.true.)
       call problem%get_log_values(reference_log_values, .false.)
       if (allocated(fom_candidate_objective_values)) &
            deallocate(fom_candidate_objective_values)
       allocate(fom_candidate_objective_values(size(objective_log_headers)))
       if (size(fom_candidate_objective_values) > 0) &
            fom_candidate_objective_values = reference_log_values(2: &
            1+size(fom_candidate_objective_values))
       call fom_candidate_constraints%copy_from(DEVICE_TO_HOST, sync=.true.)
       fom_candidate_constraints%x = actual_constraints
       call this%audit%write_full_evaluation(rom_outer, this%inner_iterations, x, &
            fom_candidate_raw, fom_candidate_gradient, actual_constraints, &
            fom_candidate_constraint_gradient)
       call this%audit%write_gradient_comparison('candidate', rom_outer, &
            this%inner_iterations, exact_gradient, projected_gradient, &
            fom_candidate_gradient)
       write(audit_design_file, '("vectors/outer_",I0,"_inner_",I0,"_design.bin")') &
            rom_outer, this%inner_iterations
       call this%audit%write_objective_comparison('candidate', rom_outer, &
            this%inner_iterations, trim(audit_design_file), rom_objective, &
            objective_log_headers, objective_log_values, actual_objective, &
            fom_candidate_objective_values)
       call this%audit%finite_difference(rom_outer, this%rom_problem, design, old_design, &
            x, exact_gradient_reference, projected_gradient_reference, first_update)
    end if
    call rom_optimizer_assess_candidate(this,rom_objective,actual_objective, &
         predicted_constraints,actual_constraints,df0dx,predicted_gradient, &
         dfdx,predicted_constraint_gradient,validation_metrics, &
         objective_gradient_error,constraint_gradient_error, &
         validation_checked,validation_passed)
    if (this%enable_output) call write_validation_record(this, rom_outer, &
         rom_objective, actual_objective, predicted_constraints, actual_constraints, &
         validation_metrics, validation_checked, validation_passed)
    predicted_improvement = rom_reference_objective - rom_objective
    actual_improvement = 0.0_rp
    if (reference_available) actual_improvement = reference_objective - actual_objective
    if (this%enable_output) call write_gradient_diagnostic(this, rom_outer, &
         rom_reference_objective, reference_objective, rom_objective, &
         actual_objective, predicted_improvement, actual_improvement, &
         exact_gradient_error, projected_gradient_error, objective_gradient_error, &
         reference_available, validation_checked, validation_passed)
    ! Full-order validation is reported independently of MMA convergence.  A
    ! failed validation must not restore old_design or prevent the updated
    ! design from being written and used by the next outer iteration.
    converged = this%mma%get_residumax() < this%tolerance

    call x%free(); call xold%free(); call old_design%free(); call fval%free()
    call df0dx%free(); call dx%free(); call density%free(); call dfdx%free()
    call predicted_gradient%free(); call predicted_constraint_gradient%free()
    if (rom_policy%forward_constrained_enriched) then
       if (exact_diagnostic_active) then
          call exact_density%free(); call exact_gradient%free()
       end if
       if (projected_diagnostic_active) then
          call projected_density%free(); call projected_gradient%free()
       end if
       if (audit_active) then
          call exact_gradient_reference%free(); call projected_gradient_reference%free()
          call exact_density_before%free(); call projected_density_before%free()
          call exact_gradient_before%free(); call projected_gradient_before%free()
          call selected_gradient_before%free(); call selected_density_before%free()
          call fom_initial_raw%free(); call fom_initial_gradient%free()
          call fom_candidate_raw%free(); call fom_candidate_gradient%free()
          call fom_initial_constraints%free(); call fom_candidate_constraints%free()
          call fom_initial_constraint_gradient%free()
          call fom_candidate_constraint_gradient%free()
          call fom_initial_constraint_raw%free()
          call fom_candidate_constraint_raw%free()
       end if
    end if
    if (allocated(rom_state)) deallocate(rom_state)
    if (allocated(predicted_constraints)) deallocate(predicted_constraints)
    if (allocated(actual_constraints)) deallocate(actual_constraints)
    if (allocated(reference_log_values)) deallocate(reference_log_values)
    if (allocated(objective_log_headers)) deallocate(objective_log_headers)
    if (allocated(objective_log_values)) deallocate(objective_log_values)
    if (allocated(objective_log_values_before)) deallocate(objective_log_values_before)
    if (allocated(fom_initial_objective_values)) deallocate(fom_initial_objective_values)
    if (allocated(fom_candidate_objective_values)) deallocate(fom_candidate_objective_values)
  end function rom_optimizer_step

  !> Compare the validated FOM candidate with the cached ROM prediction and
  !! apply the existing reporting policy.  Keeping this decision in one
  !! operation makes the MMA loop responsible for candidate generation while
  !! preserving the policy that a failed validation is reported but retained.
  subroutine rom_optimizer_assess_candidate(this,rom_objective,actual_objective, &
       predicted_constraints,actual_constraints,rom_gradient,predicted_gradient, &
       rom_constraint_gradient,predicted_constraint_gradient,metrics, &
       objective_gradient_error,constraint_gradient_error,checked,passed)
    class(rom_optimizer_t), intent(inout) :: this
    real(kind=rp), intent(in) :: rom_objective,actual_objective
    real(kind=rp), intent(in) :: predicted_constraints(:),actual_constraints(:)
    type(vector_t), intent(in) :: rom_gradient,predicted_gradient
    type(matrix_t), intent(in) :: rom_constraint_gradient,predicted_constraint_gradient
    type(rom_validation_metrics_t), intent(out) :: metrics
    real(kind=rp), intent(out) :: objective_gradient_error,constraint_gradient_error
    logical, intent(out) :: checked,passed

    objective_gradient_error = vector_glsubnorm(rom_gradient,predicted_gradient) / &
         max(1.0_rp,sqrt(vector_glsc2(rom_gradient,rom_gradient)))
    constraint_gradient_error = matrix_glsubnorm(rom_constraint_gradient, &
         predicted_constraint_gradient) / &
         max(1.0_rp,sqrt(matrix_glsc2(rom_constraint_gradient, &
         rom_constraint_gradient)))
    metrics%objective = abs(actual_objective-rom_objective) / &
         max(1.0_rp,abs(actual_objective))
    metrics%constraint = 0.0_rp
    if (size(actual_constraints) > 0) metrics%constraint = maxval( &
         abs(actual_constraints-predicted_constraints) / &
         max(1.0_rp,abs(actual_constraints)))
    metrics%objective_gradient = objective_gradient_error
    metrics%constraint_gradient = constraint_gradient_error
    checked = this%validate_full_order
    passed = .true.
    if (checked) passed = rom_validation_accept(metrics, &
         this%validation_tolerance,this%validation_gradient_tolerance)
    if (.not. checked) then
       this%last_validation_status = 'unchecked'
    else if (passed) then
       this%last_validation_status = 'validated'
    else
       ! Validation remains a strict scientific diagnostic, but it must not
       ! discard the candidate from the engineering optimization trajectory.
       if (pe_rank == 0) call neko_log%warning( &
            'ROM candidate failed full-order validation; retaining candidate')
       this%last_validation_status = 'kept_unvalidated'
    end if
  end subroutine rom_optimizer_assess_candidate

  !> Evaluate one candidate through the shared ROM forward/adjoint workflow.
  !! Both the outer reference and every MMA-updated design use this operation,
  !! so trajectory, objective log, residual constraints and mapped gradients
  !! always refer to the same candidate.
  subroutine rom_optimizer_evaluate_rom_state(this,problem,design,label, &
       objective,state,density,gradient,constraints,constraint_gradient, &
       evaluation,objective_headers,objective_values)
    class(rom_optimizer_t), intent(inout) :: this
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    character(len=*), intent(in) :: label
    real(kind=rp), intent(out) :: objective
    real(kind=rp), allocatable, intent(out) :: state(:)
    type(vector_t), intent(inout) :: density,gradient,constraints
    type(matrix_t), intent(inout) :: constraint_gradient
    type(rom_evaluation_result_t), intent(out) :: evaluation
    character(len=256), allocatable, intent(out) :: objective_headers(:)
    real(kind=rp), allocatable, intent(out) :: objective_values(:)
    real(kind=rp) :: started

    call rom_reset_collective_counters()
    started = real(MPI_WTIME(),rp)
    call this%rom_problem%compute(design,objective,final_state=state)
    call this%rom_problem%get_evaluation_result(evaluation)
    call this%rom_problem%get_objective_log(objective_headers,objective_values)
    this%rom_forward_seconds = real(MPI_WTIME(),rp)-started
    call rom_optimizer_check_finite_scalar(trim(label)//' objective',objective)
    if (allocated(state)) call rom_optimizer_check_finite_vector( &
         trim(label)//' state',state)

    started = real(MPI_WTIME(),rp)
    call this%rom_problem%compute_sensitivity(density)
    this%rom_adjoint_seconds = real(MPI_WTIME(),rp)-started
    call rom_optimizer_check_finite_vector(trim(label)//' raw density',density%x)

    if (this%unconstrained_problem) then
       constraints = -1.0_rp
       constraint_gradient = 0.0_rp
       if (NEKO_BCKND_DEVICE .eq. 1) &
            call constraints%copy_from(HOST_TO_DEVICE,sync=.true.)
    else
       call problem%evaluate_constraints(design,constraints,constraint_gradient)
       ! Native constraint objects provide the derivative through their
       ! Neko-TOP design mapping. Match mma_optimizer's final Brinkman
       ! quadrature projection before passing this Jacobian to MMA.
       select type (des => design)
       type is (brinkman_design_t)
          call des%project_sensitivity(constraint_gradient)
       end select
    end if

    started = real(MPI_WTIME(),rp)
    call this%rom_problem%project_density(design,density,gradient)
    this%design_mapping_seconds = this%design_mapping_seconds + &
         real(MPI_WTIME(),rp)-started
    call rom_optimizer_check_finite_vector(trim(label)//' density',gradient%x)
    call rom_optimizer_check_finite_vector(trim(label)//' constraint',constraints%x)
    call rom_optimizer_check_finite_vector( &
         trim(label)//' objective sensitivity',gradient%x)
    call rom_optimizer_check_finite_matrix( &
         trim(label)//' constraint sensitivity',constraint_gradient%x)
  end subroutine rom_optimizer_evaluate_rom_state

  !> Evaluate the full-order candidate used by the outer validation policy.
  !! This operation owns the complete FOM forward/adjoint/sensitivity cycle,
  !! including design projection and optional audit captures.
  subroutine rom_optimizer_evaluate_full_order_candidate(this,problem,design, &
       simulation,iteration,n_constraints,audit_active,constraints,objective_gradient, &
       constraint_gradient,objective,constraint_values,audit_raw_gradient, &
       audit_gradient,audit_raw_constraint_gradient,audit_constraint_gradient)
    class(rom_optimizer_t), intent(inout) :: this
    class(problem_t), intent(inout) :: problem
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: iteration,n_constraints
    logical, intent(in) :: audit_active
    type(vector_t), intent(inout) :: constraints,objective_gradient
    type(matrix_t), intent(inout) :: constraint_gradient
    real(kind=rp), intent(out) :: objective
    real(kind=rp), allocatable, intent(out) :: constraint_values(:)
    type(vector_t), optional, intent(inout) :: audit_raw_gradient,audit_gradient
    type(matrix_t), optional, intent(inout) :: audit_raw_constraint_gradient
    type(matrix_t), optional, intent(inout) :: audit_constraint_gradient
    real(kind=rp) :: started

    started = real(MPI_WTIME(),rp)
    call simulation%set_design_iteration(iteration)
    call problem%compute(design,simulation)
    call problem%get_objective_value(objective)
    call problem%get_constraint_values(constraints)
    call constraints%copy_from(DEVICE_TO_HOST,sync=.true.)
    allocate(constraint_values(n_constraints))
    constraint_values = constraints%x

    ! Match mma_optimizer's constant-average SEM weighting for the FOM
    ! gradient used to validate the ROM candidate.
    if (this%enable_output) call simulation%write_forward(iteration)
    call problem%compute_sensitivity(design,simulation)
    if (this%enable_output) call simulation%write_adjoint(iteration)
    select type (des => design)
    type is (brinkman_design_t)
       if (audit_active) then
          if (.not. present(audit_raw_gradient) .or. &
              .not. present(audit_gradient) .or. &
              .not. present(audit_raw_constraint_gradient) .or. &
              .not. present(audit_constraint_gradient)) &
               call neko_error('missing FOM candidate audit workspaces')
          call des%get_sensitivity(audit_raw_gradient)
          call vector_copy(audit_gradient,audit_raw_gradient)
          call problem%get_constraint_sensitivities(audit_raw_constraint_gradient)
          call matrix_copy(audit_constraint_gradient,audit_raw_constraint_gradient)
       end if
       call des%get_sensitivity(objective_gradient)
       call des%project_sensitivity(objective_gradient)
       call problem%get_constraint_sensitivities(constraint_gradient)
       call des%project_sensitivity(constraint_gradient)
       if (audit_active) then
          call vector_copy(audit_gradient,objective_gradient)
          call matrix_copy(audit_constraint_gradient,constraint_gradient)
       end if
    class default
       call problem%get_objective_sensitivities(objective_gradient)
       call problem%get_constraint_sensitivities(constraint_gradient)
       if (audit_active) then
          if (.not. present(audit_raw_gradient) .or. &
              .not. present(audit_gradient) .or. &
              .not. present(audit_raw_constraint_gradient) .or. &
              .not. present(audit_constraint_gradient)) &
               call neko_error('missing FOM candidate audit workspaces')
          call vector_copy(audit_raw_gradient,objective_gradient)
          call vector_copy(audit_gradient,objective_gradient)
          call matrix_copy(audit_raw_constraint_gradient,constraint_gradient)
          call matrix_copy(audit_constraint_gradient,constraint_gradient)
       end if
    end select
    this%full_order_seconds = real(MPI_WTIME(),rp)-started
  end subroutine rom_optimizer_evaluate_full_order_candidate


  !> Check that the current full-order constraints are feasible.
  subroutine rom_optimizer_validate(this, problem, design)
    class(rom_optimizer_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    class(design_t), intent(in) :: design
    type(vector_t) :: values
    call values%init(problem%get_n_constraints())
    call problem%get_constraint_values(values)
    call values%copy_from(DEVICE_TO_HOST, sync=.true.)
    if (any(values%x > 0.0_rp)) call neko_error('ROM MMA validation failed: constraints are not satisfied')
    call values%free()
  end subroutine rom_optimizer_validate

  !> Initialise the ROM-specific mixed outer/inner optimization history.
  !!
  !! The generic optimizer log is intentionally not used here: its callback is
  !! invoked only once before the outer loop and once after each outer step.
  !! ROM inner iterations are evaluated inside `rom_optimizer_step`, so they
  !! need an explicitly ordered record stream of their own.
  subroutine rom_optimizer_init_log(this, problem)
    class(rom_optimizer_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    integer :: ios, header_unit, version
    logical :: exists
    integer(kind=8) :: file_size
    character(len=4096) :: performance_header, expected_performance_header
    character(len=64) :: performance_filename
    character(len=256), allocatable :: objective_headers(:)
    real(kind=rp), allocatable :: objective_log_values(:)
    character(len=:), allocatable :: history_header
    character(len=4096) :: saved_history_header
    integer :: i

    if (pe_rank /= 0) return
    file_size = 0
    inquire(file='optimization_data.csv', exist=exists, size=file_size, iostat=ios)
    if (ios /= 0) call neko_error('could not inspect ROM optimization_data.csv')
    call this%rom_problem%get_objective_log(objective_headers, objective_log_values)
    if (size(objective_log_values) /= size(objective_headers)) &
         call neko_error('ROM objective log returned inconsistent headers and values')
    if (problem%get_log_size(.false.) /= size(objective_headers)+1) &
         call neko_error('FOM and ROM objective log sizes do not match')
    call rom_optimizer_validate_objective_headers(problem, objective_headers)
    history_header = 'phase,outer_iteration,inner_iteration,source,total_objective'
    do i = 1, size(objective_headers)
       history_header = history_header//','//trim(objective_headers(i))
    end do
    do i = 1, problem%get_n_constraints()
       history_header = history_header//',constraint_'// &
            trim(rom_optimizer_integer_string(i))
    end do
    history_header = history_header// &
         ',max_design_change,norm2_design_change,rom_forward_seconds,rom_adjoint_seconds,'// &
         'mma_seconds,full_order_seconds,status'
    open(newunit=header_unit, file='optimization_data.csv', &
         status='unknown', position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM optimization_data.csv')
    if (.not. exists .or. file_size == 0) then
       write(header_unit, '(A)', iostat=ios) history_header
       if (ios /= 0) call neko_error('could not write ROM optimization_data.csv header')
    else
       close(header_unit, iostat=ios)
       if (ios /= 0) call neko_error('could not close ROM optimization_data.csv')
       open(newunit=header_unit, file='optimization_data.csv', &
            status='old', action='read', iostat=ios)
       if (ios /= 0) call neko_error('could not inspect ROM optimization_data.csv header')
       read(header_unit, '(A)', iostat=ios) saved_history_header
       close(header_unit)
       if (ios /= 0 .or. trim(saved_history_header) /= trim(history_header)) &
            call neko_error('incompatible ROM optimization_data.csv header')
       open(newunit=header_unit, file='optimization_data.csv', &
            status='old', position='append', action='write', iostat=ios)
       if (ios /= 0) call neko_error('could not reopen ROM optimization_data.csv')
    end if
    close(header_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not close ROM optimization_data.csv')
    deallocate(objective_headers)
    this%rom_log_initialized = .true.
    expected_performance_header = &
         'outer_iteration,inner_iteration,basis_adaptation_seconds,'// &
         'spatial_mode_derivatives_seconds,forward_operator_assembly_seconds,'// &
         'adjoint_operator_assembly_seconds,objective_operator_assembly_seconds,'// &
         'initial_projection_seconds,forward_ode_seconds,exact_adjoint_seconds,'// &
         'projected_tensor_assembly_seconds,projected_adjoint_integration_seconds,'// &
         'temporal_correlation_seconds,spatial_sensitivity_seconds,'// &
         'design_mapping_seconds,reconstruction_output_seconds,'// &
         'host_collective_calls,host_collective_elements,host_collective_bytes,'// &
         'device_global_contraction_calls,device_global_contraction_elements,'// &
         'device_global_contraction_bytes,host_collective_seconds,'// &
         'device_global_contraction_seconds,velocity_mode_cotangent_seconds,'// &
         'scalar_mode_cotangent_seconds,derivative_transpose_seconds,'// &
         'basis_transform_pullback_seconds,projected_tensor_cache_hit,'// &
         'scalar_transport_cache_hit,scalar_transport_cache_build_outer_seconds,'// &
         'potential_construction_outer_seconds,potential_poisson_solves_outer,'// &
         'potential_transform_seconds,potential_transpose_seconds'
    ! Preserve old schemas and select the first compatible versioned file.
    do version = 1, 3
       select case (version)
       case (1); performance_filename = 'rom_performance.csv'
       case (2); performance_filename = 'rom_performance_v2.csv'
       case (3); performance_filename = 'rom_performance_v3.csv'
       end select
       file_size = 0
       inquire(file=trim(performance_filename), exist=exists, &
            size=file_size, iostat=ios)
       if (ios /= 0) call neko_error('could not inspect ROM performance CSV')
       if (.not. exists) exit
       ! An interrupted first initialization can leave an empty file. Reuse
       ! that filename and write its header instead of silently skipping to
       ! a new schema-versioned log.
       if (file_size == 0) then
          exists = .false.
          exit
       end if
       open(newunit=header_unit, file=trim(performance_filename), &
            status='old', action='read', iostat=ios)
       if (ios /= 0) call neko_error('could not inspect ROM performance header')
       read(header_unit, '(A)', iostat=ios) performance_header
       close(header_unit)
       if (ios == 0 .and. trim(performance_header) == trim(expected_performance_header)) exit
    end do
    if (version > 3) call neko_error('incompatible ROM performance CSV headers')
    this%performance_filename = trim(performance_filename)
    open(newunit=header_unit, file=trim(performance_filename), &
         status='unknown', position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM performance CSV')
    if (.not. exists) then
       write(header_unit, '(A)', iostat=ios) trim(expected_performance_header)
       if (ios /= 0) call neko_error('could not write ROM performance CSV header')
    end if
    close(header_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not close ROM performance CSV')
    this%performance_log_initialized = .true.
  end subroutine rom_optimizer_init_log

  !> Write one full-order outer record using the live Neko problem log.
  !! @param this ROM optimizer.
  !! @param iter Outer optimizer iteration.
  !! @param problem Full-order Neko problem supplying the values.
  subroutine rom_optimizer_write_outer(this, iter, problem)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    class(problem_t), intent(inout) :: problem
    real(kind=rp), allocatable :: values(:)
    type(vector_t) :: constraint_values
    real(kind=rp) :: total
    integer :: n, objective_log_size

    if (.not. this%rom_log_initialized) return
    n = problem%get_log_size(.true.)
    objective_log_size = problem%get_log_size(.false.)
    allocate(values(n))
    call problem%get_log_values(values, .true.)
    call constraint_values%init(problem%get_n_constraints())
    call problem%get_constraint_values(constraint_values)
    call constraint_values%copy_from(DEVICE_TO_HOST, sync=.true.)

    total = values(1)
    call rom_optimizer_write_record(this, 'outer', iter, 0, 'full_order', &
         total, values(2:objective_log_size), constraint_values%x, 0.0_rp, 0.0_rp, &
         0.0_rp, this%full_order_seconds, this%last_validation_status)
    call constraint_values%free()
    deallocate(values)
  end subroutine rom_optimizer_write_outer

  !> Write one reduced inner-MMA record after its ROM objective evaluation.
  !! @param this ROM optimizer.
  !! @param outer Outer optimizer iteration containing this inner step.
  !! @param inner Inner reduced MMA iteration.
  !! @param objective Weighted ROM objective value.
  !! @param constraints Reduced constraint values.
  subroutine rom_optimizer_write_inner(this, outer, inner, objective, constraints)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: outer, inner
    real(kind=rp), intent(in) :: objective
    real(kind=rp), intent(in) :: constraints(:)
    character(len=256), allocatable :: objective_headers(:)
    real(kind=rp), allocatable :: objective_values(:)

    if (.not. this%rom_log_initialized) return
    ! These are the ordered native constraint functional values supplied to
    ! MMA; optimizer history does not depend on a concrete constraint type.
    call rom_optimizer_get_rom_objectives(this%rom_problem, &
         objective_headers, objective_values)
    if (inner == 0) then
       call rom_optimizer_write_record(this, 'inner', outer, inner, 'rom', &
            objective, objective_values, constraints, &
            this%rom_forward_seconds, this%rom_adjoint_seconds, this%mma_seconds, &
            0.0_rp, 'reference')
       deallocate(objective_headers, objective_values)
       return
    end if
    call rom_optimizer_write_record(this, 'inner', outer, inner, 'rom', &
         objective, objective_values, constraints, &
         this%rom_forward_seconds, this%rom_adjoint_seconds, this%mma_seconds, &
         0.0_rp, 'not_validated')
    deallocate(objective_headers, objective_values)
  end subroutine rom_optimizer_write_inner

  !> Record phase timings and assembly communication counters for one candidate.
  !! One packed maximum reduction makes timings comparable across ranks. The
  !! telemetry reduction itself is not included in the assembly counters.
  subroutine rom_optimizer_write_performance(this, outer, inner)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: outer, inner
    integer(kind=8) :: host_calls, host_elements, host_bytes
    integer(kind=8) :: device_calls, device_elements, device_bytes
    real(kind=rp) :: host_seconds, device_seconds
    integer :: ierr, i, ios, log_unit
    type(rom_performance_metrics_t) :: rom_metrics

    call rom_get_collective_counters(host_calls, host_elements, host_bytes, &
         device_calls, device_elements, device_bytes, host_seconds, device_seconds)
    call this%rom_problem%get_performance_metrics(rom_metrics)
    this%performance_values = [ &
         rom_metrics%basis_adaptation_seconds, &
         rom_metrics%spatial_mode_derivatives_seconds, &
         rom_metrics%forward_local_operator_assembly_seconds, &
         rom_metrics%adjoint_local_operator_assembly_seconds, &
         rom_metrics%objective_operator_assembly_seconds, &
         rom_metrics%initial_state_projection_seconds, &
         rom_metrics%forward_ode_seconds, &
         rom_metrics%exact_adjoint_seconds, &
         rom_metrics%projected_tensor_assembly_seconds, &
         rom_metrics%projected_adjoint_integration_seconds, &
         rom_metrics%temporal_correlation_seconds, &
         rom_metrics%spatial_sensitivity_seconds, &
         this%design_mapping_seconds, this%reconstruction_output_seconds, &
         real(host_calls,rp), real(host_elements,rp), real(host_bytes,rp), &
         real(device_calls,rp), real(device_elements,rp), real(device_bytes,rp), &
         host_seconds, device_seconds, &
         rom_metrics%velocity_mode_cotangent_seconds, &
         rom_metrics%scalar_mode_cotangent_seconds, &
         rom_metrics%derivative_transpose_seconds, &
         rom_metrics%basis_transform_pullback_seconds, &
         rom_metrics%projected_tensor_cache_hit, &
         rom_metrics%scalar_transport_cache_hit, &
         rom_metrics%scalar_transport_cache_build_seconds, &
         rom_metrics%potential_construction_seconds, &
         real(rom_metrics%potential_poisson_solves,rp), &
         rom_metrics%potential_transform_seconds, &
         rom_metrics%potential_transpose_seconds ]
    call MPI_Allreduce(MPI_IN_PLACE, this%performance_values, &
         size(this%performance_values), MPI_REAL_PRECISION, MPI_MAX, &
         NEKO_COMM, ierr)
    if (ierr /= 0) call neko_error('ROM performance timing reduction failed')
    if (pe_rank /= 0 .or. .not. this%performance_log_initialized) return
    open(newunit=log_unit, file=trim(this%performance_filename), &
         status='old', position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM performance CSV for append')
    write(log_unit, '(I0,",",I0)', advance='no', iostat=ios) &
         outer, inner
    if (ios /= 0) call neko_error('could not write ROM performance CSV')
    do i = 1, size(this%performance_values)
       write(log_unit, '(",",ES24.16)', advance='no', iostat=ios) &
            this%performance_values(i)
       if (ios /= 0) call neko_error('could not write ROM performance CSV')
    end do
    write(log_unit, '(A)', iostat=ios) ''
    if (ios /= 0) call neko_error('could not finish ROM performance CSV row')
    flush(log_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not flush ROM performance CSV')
    close(log_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not close ROM performance CSV')
  end subroutine rom_optimizer_write_performance

  !> Append one ordered record to the ROM optimization history.
  !! @param this ROM optimizer.
  !! @param phase `outer` for a full-order refresh or `inner` for ROM MMA.
  !! @param outer Outer optimizer iteration.
  !! @param inner Inner reduced iteration, or zero for an outer record.
  !! @param source Objective source (`full_order` or `rom`).
  !! @param total Weighted total objective.
  !! @param objective_values Ordered objective log entries, from the functional list.
  !! @param constraint_values Ordered native constraint list values.
  !! @param status Validation status for the outer record.
  subroutine rom_optimizer_write_record(this, phase, outer, inner, source, &
       total, objective_values, constraint_values, rom_forward_seconds, &
       rom_adjoint_seconds, mma_seconds, full_order_seconds, status)
    class(rom_optimizer_t), intent(inout) :: this
    character(len=*), intent(in) :: phase, source, status
    integer, intent(in) :: outer, inner
    real(kind=rp), intent(in) :: total, objective_values(:), constraint_values(:)
    real(kind=rp), intent(in) :: rom_forward_seconds
    real(kind=rp), intent(in) :: rom_adjoint_seconds, mma_seconds, full_order_seconds
    integer :: ios, log_unit, i

    if (.not. this%rom_log_initialized) return
    open(newunit=log_unit, file='optimization_data.csv', status='old', &
         position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM optimization_data.csv for append')
    write(log_unit, '(A,",",I0,",",I0,",",A,",",ES24.16)', &
         advance='no', iostat=ios) phase, outer, inner, source, total
    if (ios /= 0) call neko_error('could not write ROM optimization_data.csv')
    do i = 1, size(objective_values)
       write(log_unit, '(",",ES24.16)', advance='no', iostat=ios) objective_values(i)
       if (ios /= 0) call neko_error('could not write ROM optimization_data.csv')
    end do
    do i = 1, size(constraint_values)
       write(log_unit, '(",",ES24.16)', advance='no', iostat=ios) constraint_values(i)
       if (ios /= 0) call neko_error('could not write ROM constraint history')
    end do
    block
      real(kind=rp) :: metrics(6)
      metrics = [this%max_design_change, this%norm2_design_change, &
           rom_forward_seconds, rom_adjoint_seconds, mma_seconds, full_order_seconds]
      do i = 1, size(metrics)
         write(log_unit, '(",",ES24.16)', advance='no', iostat=ios) metrics(i)
         if (ios /= 0) call neko_error('could not write ROM optimizer metrics')
      end do
    end block
    write(log_unit, '(",",A)', iostat=ios) status
    if (ios /= 0) call neko_error('could not write ROM optimization_data.csv')
    ! Keep the mixed outer/inner history inspectable while the optimisation is
    ! running; otherwise Fortran may retain several inner records in its I/O
    ! buffer until the optimizer is freed.
    flush(log_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not flush ROM optimization_data.csv')
    close(log_unit, iostat=ios)
    if (ios /= 0) call neko_error('could not close ROM optimization_data.csv')
  end subroutine rom_optimizer_write_record

  !> Render the ordinal used for generic constraint history columns.
  function rom_optimizer_integer_string(value) result(text)
    integer, intent(in) :: value
    character(len=16) :: text
    write(text, '(I0)') value
  end function rom_optimizer_integer_string

  !> Collect objective log data in polymorphic list order.
  !! Each instance supplies its own headers and values, including its weight.
  subroutine rom_optimizer_get_rom_objectives(rom, headers, values)
    type(rom_problem_t), intent(in) :: rom
    character(len=256), allocatable, intent(out) :: headers(:)
    real(kind=rp), allocatable, intent(out) :: values(:)
    call rom%get_objective_log(headers, values)
  end subroutine rom_optimizer_get_rom_objectives

  !> Append functional log field names to an already open CSV header.
  subroutine rom_optimizer_append_objective_headers(unit, headers, suffix)
    integer, intent(in) :: unit
    character(len=*), intent(in) :: headers(:), suffix
    integer :: i, ios
    do i = 1, size(headers)
       write(unit, '(",",A)', advance='no', iostat=ios) &
            trim(headers(i))//trim(suffix)
       if (ios /= 0) call neko_error('could not write ROM objective audit header')
    end do
  end subroutine rom_optimizer_append_objective_headers

  !> Ensure ROM instance logs align with the authoritative FOM list ordering.
  subroutine rom_optimizer_validate_objective_headers(problem, rom_headers)
    class(problem_t), intent(in) :: problem
    character(len=*), intent(in) :: rom_headers(:)
    character(len=:), allocatable :: fom_header
    character(len=256) :: fom_name
    integer :: i, first, comma, n
    fom_header = problem%get_log_header(.false.)
    first = index(fom_header, ',')
    if (size(rom_headers) == 0) then
       if (first /= 0) call neko_error('unexpected FOM objective log fields')
       return
    end if
    if (first == 0) call neko_error('FOM objective log headers are missing')
    first = first+1
    do i = 1, size(rom_headers)
       comma = index(fom_header(first:), ',')
       if (i < size(rom_headers) .and. comma == 0) &
            call neko_error('FOM objective log header count is too small')
       if (comma == 0) then
          n = len(fom_header)-first+1
       else
          n = comma-1
       end if
       if (n > len(fom_name)) call neko_error('FOM objective log header is too long')
       fom_name = adjustl(fom_header(first:first+n-1))
       if (trim(fom_name) /= trim(rom_headers(i))) &
            call neko_error('FOM and ROM objective log ordering differs')
       first = first+n
       if (comma > 0) first = first+1
    end do
    if (first <= len(fom_header)) then
       if (len_trim(fom_header(first:)) > 0) &
            call neko_error('FOM objective log header has extra entries')
    end if
  end subroutine rom_optimizer_validate_objective_headers

  !> Write the ordered ROM/full-order history for one outer callback.
  subroutine rom_optimizer_write(this, iter, problem)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    class(problem_t), intent(inout) :: problem
    if (this%enable_output) call rom_optimizer_write_outer(this, iter, problem)
  end subroutine rom_optimizer_write

  !> Append ROM/full-order value and gradient errors to the validation CSV.
  subroutine write_validation_record(this, iter, predicted_objective, &
       actual_objective, predicted_constraints, actual_constraints, metrics, &
       validation_checked, validation_passed)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    real(kind=rp), intent(in) :: predicted_objective, actual_objective
    real(kind=rp), intent(in) :: predicted_constraints(:), actual_constraints(:)
    type(rom_validation_metrics_t), intent(in) :: metrics
    logical, intent(in) :: validation_checked, validation_passed
    integer :: unit, ios
    logical :: exists
    if (pe_rank /= 0) return
    inquire(file='rom_validation.csv', exist=exists)
    open(newunit=unit, file='rom_validation.csv', status='unknown', &
         position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open rom_validation.csv')
    if (.not. exists) write(unit,'(A)') &
         'outer_iteration,predicted_objective,actual_objective,'// &
         'predicted_constraint,actual_constraint,objective_error,'// &
         'constraint_error,objective_gradient_error,constraint_gradient_error,'//&
         'validation_checked,validation_passed,candidate_kept'
    write(unit,'(I0,8(",",ES24.16),",",L1,",",L1,",",L1)') iter, &
         predicted_objective, &
         actual_objective, predicted_constraints(1), actual_constraints(1), &
         metrics%objective, metrics%constraint, metrics%objective_gradient, &
         metrics%constraint_gradient, validation_checked, validation_passed, .true.
    close(unit)
    this%validation_log_initialized = .true.
  end subroutine write_validation_record

  !> Append the selected and alternative enriched-adjoint gradient diagnostics.
  !!
  !! The first full-order value is the objective at the design entering the
  !! outer iteration.  The ROM candidate value is evaluated after the inner
  !! MMA loop, and the following full-order value is the same candidate after
  !! the normal validation lifecycle.  This keeps predicted and actual
  !! improvements on one explicitly labelled record without changing MMA.
  subroutine write_gradient_diagnostic(this, iter, rom_reference_objective, &
       reference_objective, rom_candidate_objective, actual_objective, &
       predicted_improvement, actual_improvement, exact_gradient_error, &
       projected_gradient_error, &
       selected_gradient_error, reference_available, validation_checked, &
       validation_passed)
    class(rom_optimizer_t), intent(inout) :: this
    integer, intent(in) :: iter
    real(kind=rp), intent(in) :: rom_reference_objective, reference_objective
    real(kind=rp), intent(in) :: rom_candidate_objective, actual_objective
    real(kind=rp), intent(in) :: predicted_improvement
    real(kind=rp), intent(in) :: actual_improvement, exact_gradient_error
    real(kind=rp), intent(in) :: projected_gradient_error, selected_gradient_error
    logical, intent(in) :: reference_available, validation_checked
    logical, intent(in) :: validation_passed
    integer :: unit, ios
    logical :: exists
    type(rom_evaluation_result_t) :: evaluation

    call this%rom_problem%get_evaluation_result(evaluation)
    if (pe_rank /= 0) return
    inquire(file='rom_gradient_diagnostics.csv', exist=exists)
    open(newunit=unit, file='rom_gradient_diagnostics.csv', status='unknown', &
         position='append', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open rom_gradient_diagnostics.csv')
    if (.not. exists) write(unit, '(A)') &
         'outer_iteration,rom_reference_objective,full_order_reference_objective,'// &
         'rom_candidate_objective,full_order_candidate_objective,'// &
         'predicted_rom_improvement,actual_full_order_improvement,'// &
         'full_order_reference_available,exact_galerkin_gradient_error,'// &
         'projected_adjoint_gradient_error,selected_gradient_error,'// &
         'validation_checked,validation_passed,sensitivity_source'
    write(unit, '(I0,6(",",ES24.16),",",L1,3(",",ES24.16),",",L1,",",L1,",",A)') &
         iter, rom_reference_objective, reference_objective, rom_candidate_objective, &
         actual_objective, predicted_improvement, actual_improvement, &
         reference_available, exact_gradient_error, projected_gradient_error, &
         selected_gradient_error, validation_checked, validation_passed, &
         trim(evaluation%sensitivity_source)
    close(unit)
  end subroutine write_gradient_diagnostic

  !> Save the MMA state used by the ROM optimizer checkpoint.
  subroutine rom_optimizer_save_checkpoint_components(this, filename, overwrite)
    class(rom_optimizer_t), intent(inout) :: this
    character(len=*), intent(in) :: filename
    logical, intent(in), optional :: overwrite
    call this%mma%save_checkpoint(filename, overwrite)
  end subroutine rom_optimizer_save_checkpoint_components

  !> Restore the MMA state used by the ROM optimizer checkpoint.
  subroutine rom_optimizer_load_checkpoint_components(this, filename)
    class(rom_optimizer_t), intent(inout) :: this
    character(len=*), intent(in) :: filename
    call this%mma%load_checkpoint(filename)
  end subroutine rom_optimizer_load_checkpoint_components

  !> Stop the ROM optimization before MMA if a scalar is not finite.
  subroutine rom_optimizer_check_finite_scalar(label, value)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: value
    if (.not. ieee_is_finite(value)) call neko_error( &
         'ROM failure: non-finite '//trim(label)//'; stopping before MMA')
  end subroutine rom_optimizer_check_finite_scalar

  !> Stop the ROM optimization before MMA if a vector contains a non-finite value.
  subroutine rom_optimizer_check_finite_vector(label, values)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: values(:)
    if (.not. all(ieee_is_finite(values))) call neko_error( &
         'ROM failure: non-finite '//trim(label)//'; stopping before MMA')
  end subroutine rom_optimizer_check_finite_vector

  !> Stop the ROM optimization before MMA if a matrix contains a non-finite value.
  subroutine rom_optimizer_check_finite_matrix(label, values)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: values(:, :)
    if (.not. all(ieee_is_finite(values))) call neko_error( &
         'ROM failure: non-finite '//trim(label)//'; stopping before MMA')
  end subroutine rom_optimizer_check_finite_matrix

end module rom_optimizer
