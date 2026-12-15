program rom_reduced_system_export_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, i8
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_model, only: rom_model_t
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  use rom_model_export, only: rom_bdf1_export_context_t, &
       rom_model_export_bdf1_system
  use rom_problem_export, only: rom_reference_trajectory_export_view_t, &
       rom_problem_export_reference_trajectory
  use rom_urans_closure, only: rom_urans_closure_t
  use rom_memory_closure, only: rom_memory_closure_t
  use utils, only: neko_error
  implicit none

  integer, parameter :: n = 2, n_steps = 6
  real(kind=rp), parameter :: dt = 0.05_rp
  real(kind=rp) :: closure_times(2), closure_operators(2,2,2), closure_lifts(2,2)
  real(kind=rp) :: memory_operator(2,1)
  integer :: memory_indices(1)
  type(rom_model_t) :: model
  type(rom_urans_closure_t) :: urans_closure
  type(rom_memory_closure_t) :: memory_closure
  type(rom_bdf1_export_context_t) :: export_context
  type(rom_reference_trajectory_export_view_t) :: trajectory_view
  type(matrix_t) :: mass, linear, implicit_linear
  type(matrix_t), target :: states
  type(matrix_t), allocatable :: quadratic(:)
  type(vector_t) :: constant, initial_state
  character(len=1024) :: output_directory
  integer :: i

  if (command_argument_count() /= 1) &
       call neko_error('Usage: reduced_system_export_diagnostic OUTPUT_DIRECTORY')
  call get_command_argument(1, output_directory)
  call neko_init()

  allocate(quadratic(n))
  call mass%init(n,n); call linear%init(n,n); call implicit_linear%init(n,n)
  call constant%init(n); call initial_state%init(n)
  do i = 1, n
     call quadratic(i)%init(n,n)
     quadratic(i)%x = 0.0_rp
  end do
  mass%x = reshape([1.2_rp, 0.05_rp, 0.05_rp, 0.9_rp], [n,n])
  linear%x = reshape([-0.12_rp, 0.03_rp, -0.02_rp, -0.08_rp], [n,n])
  implicit_linear%x = reshape([-0.30_rp, 0.02_rp, 0.01_rp, -0.20_rp], [n,n])
  quadratic(1)%x(1,1) = 0.04_rp
  quadratic(2)%x(1,2) = -0.015_rp
  constant%x = [0.20_rp, -0.12_rp]
  initial_state%x = [0.12_rp, -0.21_rp]

  export_context%directory = trim(output_directory)
  export_context%design_id = 'export_diagnostic'
  export_context%basis_forward = 'forward'
  export_context%basis_adjoint = 'enriched'
  export_context%outer_iteration = 2
  export_context%inner_iteration = 4
  export_context%evaluation_index = 7
  export_context%trial_basis_rank = n
  export_context%test_basis_rank = n
  export_context%forward_basis_rank = n
  export_context%adjoint_basis_rank = n + 1
  export_context%enriched_basis_rank = n + 1
  export_context%time_start = 0.1_rp
  closure_times = [0.0_rp,0.2_rp]
  closure_operators = 0.0_rp
  closure_operators(:,:,1) = reshape([1.0_rp,2.0_rp,3.0_rp,4.0_rp],[2,2])
  closure_operators(:,:,2) = 2.0_rp*closure_operators(:,:,1)
  closure_lifts = reshape([0.3_rp,-0.2_rp,0.1_rp,0.4_rp],[2,2])
  call urans_closure%init_reduced(0.0_rp,closure_times,closure_operators,closure_lifts)
  memory_indices = [1]
  memory_operator(:,1) = [0.2_rp,0.3_rp]
  call memory_closure%set_runtime(memory_indices,memory_operator,0.4_rp)
  call model%init(mass, constant, linear, quadratic, implicit_linear)
  call states%init(n, n_steps + 1)
  call rom_model_export_bdf1_system(model, initial_state, dt, n_steps, export_context, &
       urans_closure,memory_closure)
  call verify_auxiliary_export(trim(output_directory))
  export_context%directory = trim(output_directory)//'/no_closures'
  call rom_model_export_bdf1_system(model, initial_state, dt, n_steps, export_context)
  call verify_no_auxiliary_export(trim(export_context%directory))
  call integrate_model(model, initial_state, dt, states)
  trajectory_view%directory = trim(output_directory)
  trajectory_view%states => states
  trajectory_view%n_steps = n_steps
  trajectory_view%time_start = export_context%time_start
  trajectory_view%dt = dt
  call rom_problem_export_reference_trajectory(trajectory_view)
  block
    logical :: exists
    inquire(file=trim(output_directory)//'/reference_trajectory.csv',exist=exists)
    if (.not. exists) call neko_error( &
         'narrow ROM trajectory exporter omitted reference_trajectory.csv')
  end block
  nullify(trajectory_view%states)
  write(*,'(A,2(1X,ES16.8))') 'export diagnostic final state:', states%x(:,n_steps+1)

  call urans_closure%free(); call memory_closure%free()
  call model%free(); call states%free()
  call mass%free(); call linear%free(); call implicit_linear%free()
  call constant%free(); call initial_state%free()
  do i = 1, n
     call quadratic(i)%free()
  end do
  deallocate(quadratic)
  call neko_finalize()

contains

  subroutine verify_auxiliary_export(directory)
    character(len=*), intent(in) :: directory
    character(len=1024) :: filename, line
    logical :: has_runtime, has_runtime_file, has_legacy_memory_key
    integer :: unit, ios
    filename = trim(directory)//'/metadata.json'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios /= 0) call neko_error('reduced exporter omitted metadata.json')
    has_runtime = .false.
    has_runtime_file = .false.
    has_legacy_memory_key = .false.
    do
       read(unit,'(A)',iostat=ios) line
       if (ios /= 0) exit
       if (index(line,'"auxiliary_state_runtime": true') > 0) has_runtime = .true.
       if (index(line,'"auxiliary_state_file": "auxiliary_state.json"') > 0) &
            has_runtime_file = .true.
       if (index(line,'memory_tau') > 0) has_legacy_memory_key = .true.
    end do
    close(unit)
    if (.not. has_runtime .or. .not. has_runtime_file .or. has_legacy_memory_key) &
         call neko_error('general exporter still owns closure-specific metadata')
    filename = trim(directory)//'/auxiliary_state.json'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios /= 0) call neko_error('memory closure omitted its auxiliary-state metadata')
    close(unit)
    filename = trim(directory)//'/memory_D.csv'
    inquire(file=trim(filename),exist=has_runtime)
    if (.not. has_runtime) call neko_error('memory closure omitted its operator export')
  end subroutine verify_auxiliary_export

  subroutine verify_no_auxiliary_export(directory)
    character(len=*), intent(in) :: directory
    character(len=1024) :: filename, line
    logical :: has_runtime, has_auxiliary_file
    integer :: unit, ios
    filename = trim(directory)//'/metadata.json'
    open(newunit=unit,file=trim(filename),status='old',action='read',iostat=ios)
    if (ios /= 0) call neko_error('reduced exporter omitted no-closure metadata')
    has_runtime = .true.
    has_auxiliary_file = .false.
    do
       read(unit,'(A)',iostat=ios) line
       if (ios /= 0) exit
       if (index(line,'"auxiliary_state_runtime": false') > 0) has_runtime = .false.
       if (index(line,'auxiliary_state.json') > 0) has_auxiliary_file = .true.
    end do
    close(unit)
    if (has_runtime .or. has_auxiliary_file) &
         call neko_error('no-closure export retained auxiliary-state output')
    filename = trim(directory)//'/auxiliary_state.json'
    inquire(file=trim(filename),exist=has_auxiliary_file)
    if (has_auxiliary_file) &
         call neko_error('no-closure export allocated an auxiliary-state file')
  end subroutine verify_no_auxiliary_export

  subroutine integrate_model(local_model, initial_state, timestep, output_states, &
       success, state_limit)
    type(rom_model_t), intent(inout) :: local_model
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: timestep
    type(matrix_t), intent(inout) :: output_states
    logical, intent(out), optional :: success
    real(kind=rp), intent(in), optional :: state_limit
    type(rom_bdf1_integrator_t) :: integrator
    type(rom_trajectory_t) :: trajectory
    integer :: steps
    steps = output_states%get_ncols()-1
    call trajectory%init(output_states%get_nrows(), steps, local_model%get_revision(), &
         0_i8, 0.0_rp, timestep)
    call integrator%forward(local_model, initial_state, timestep, trajectory, &
         success=success, state_limit=state_limit)
    output_states%x = trajectory%states%x
    call trajectory%free()
    call integrator%free()
  end subroutine integrate_model

end program rom_reduced_system_export_diagnostic
