!> Owner for ROM field streams, output directories, counters and serializers.
!! Reconstructed fields and coefficient histories are borrowed only during
!! each call. The design/simulation objects are used only while initializing
!! their native field wrappers and design output lists.
module rom_output
  use num_types, only: rp, sp, dp
  use field_output, only: field_output_t
  use field, only: field_wrapper_t
  use design, only: design_t
  use simulation_m, only: simulation_t
  use comm, only: pe_rank
  use utils, only: mkdir, neko_error
  use rom_problem_export, only: rom_problem_json_logical
  implicit none
  private
  public :: rom_output_t, rom_output_metadata_t, rom_output_diagnostics_t

  type, public :: rom_output_metadata_t
     logical :: dealias = .false.
     integer :: dealias_gl_order = 0
     character(len=32) :: basis_forward = '', basis_adjoint = ''
     character(len=64) :: formulation = '', sensitivity_source = ''
     character(len=32) :: basis_transform = ''
     logical :: differentiate_basis = .false.
     integer :: rank_forward = 0, rank_adjoint = 0, rank_enriched = 0
     integer :: history_outer_iterations = 0, n_steps = 0, substeps = 0
     real(kind=rp) :: time_start = 0.0_rp, time_end = 0.0_rp, dt = 0.0_rp
     logical :: trajectory_diagnostics = .false.
     real(kind=rp) :: fom_reference_runtime = 0.0_rp
     real(kind=rp) :: adjoint_reference_scale = 1.0_rp
     character(len=16) :: adjoint_output_space = 'trial'
  end type rom_output_metadata_t

  type, public :: rom_output_diagnostics_t
     character(len=128), allocatable :: objective_headers(:)
     real(kind=rp), allocatable :: objective_values(:)
     character(len=128), allocatable :: closure_headers(:)
     real(kind=rp), allocatable :: closure_values(:)
     real(kind=rp) :: adaptive_strong_divergence = 0.0_rp
     real(kind=rp) :: adaptive_weak_continuity = 0.0_rp
     real(kind=rp) :: adaptive_boundary_residual = 0.0_rp
     real(kind=rp) :: adaptive_mass_condition = 0.0_rp
     character(len=32) :: sensitivity_source = ''
  end type rom_output_diagnostics_t

  type, public :: rom_output_t
     type(field_output_t), public :: forward_output
     type(field_output_t), public :: design_output
     type(field_output_t), public :: sensitivity_output
     type(field_output_t), public :: forward_trajectory_output
     type(field_output_t), public :: adjoint_trajectory_output
     type(field_wrapper_t), public :: velocity(3)
     type(field_wrapper_t), public :: scalar
     type(field_wrapper_t), public :: adjoint_velocity(3)
     type(field_wrapper_t), public :: adjoint_scalar
     character(len=:), allocatable, private :: output_root
     character(len=:), allocatable, private :: outer_directory
     character(len=:), allocatable, private :: inner_directory
     integer, private :: outer_iteration = -1
     integer, private :: inner_iteration = -1
     logical, private :: initialized = .false.
     logical, private :: has_scalar = .false.
     logical, private :: write_trajectory_fields = .false.
   contains
     procedure, pass(this), public :: initialize => rom_output_initialize
     procedure, pass(this), public :: prepare_inner => rom_output_prepare_inner
     procedure, pass(this), public :: sample_forward => rom_output_sample_forward
     procedure, pass(this), public :: sample_design => rom_output_sample_design
     procedure, pass(this), public :: sample_sensitivity => rom_output_sample_sensitivity
     procedure, pass(this), public :: sample_forward_trajectory => &
          rom_output_sample_forward_trajectory
     procedure, pass(this), public :: sample_adjoint_trajectory => &
          rom_output_sample_adjoint_trajectory
     procedure, pass(this), public :: write_forward_coefficients => &
          rom_output_write_forward_coefficients
     procedure, pass(this), public :: write_adjoint_coefficients => &
          rom_output_write_adjoint_coefficients
     procedure, pass(this), public :: write_inner_diagnostics => &
          rom_output_write_inner_diagnostics
     procedure, pass(this), public :: get_output_root => rom_output_get_output_root
     procedure, pass(this), public :: get_outer_directory => rom_output_get_outer_directory
     procedure, pass(this), public :: get_inner_directory => rom_output_get_inner_directory
     procedure, pass(this), public :: get_outer_iteration => rom_output_get_outer_iteration
     procedure, pass(this), public :: get_inner_iteration => rom_output_get_inner_iteration
     procedure, pass(this), public :: is_initialized => rom_output_is_initialized
     procedure, pass(this), public :: free => rom_output_free
  end type rom_output_t

contains

  function rom_output_get_output_root(this) result(path)
    class(rom_output_t), intent(in) :: this
    character(len=:), allocatable :: path
    if (allocated(this%output_root)) then
       path = this%output_root
    else
       path = ''
    end if
  end function rom_output_get_output_root

  function rom_output_get_outer_directory(this) result(path)
    class(rom_output_t), intent(in) :: this
    character(len=:), allocatable :: path
    if (allocated(this%outer_directory)) then
       path = this%outer_directory
    else
       path = ''
    end if
  end function rom_output_get_outer_directory

  function rom_output_get_inner_directory(this) result(path)
    class(rom_output_t), intent(in) :: this
    character(len=:), allocatable :: path
    if (allocated(this%inner_directory)) then
       path = this%inner_directory
    else
       path = ''
    end if
  end function rom_output_get_inner_directory

  integer function rom_output_get_outer_iteration(this) result(iteration)
    class(rom_output_t), intent(in) :: this
    iteration = this%outer_iteration
  end function rom_output_get_outer_iteration

  integer function rom_output_get_inner_iteration(this) result(iteration)
    class(rom_output_t), intent(in) :: this
    iteration = this%inner_iteration
  end function rom_output_get_inner_iteration

  logical function rom_output_is_initialized(this) result(initialized)
    class(rom_output_t), intent(in) :: this
    initialized = this%initialized
  end function rom_output_is_initialized

  subroutine rom_output_initialize(this, design, simulation, iter, has_scalar, &
       write_trajectory_fields, metadata)
    class(rom_output_t), intent(inout) :: this
    class(design_t), intent(inout) :: design
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: iter
    logical, intent(in) :: has_scalar, write_trajectory_fields
    type(rom_output_metadata_t), intent(in) :: metadata
    character(len=1024) :: trajectory_path
    integer :: n_output_fields

    call this%free()
    this%output_root = 'rom_output'
    write(trajectory_path, '("",A,"/outer_",I3.3)') trim(this%output_root), iter
    this%outer_directory = trim(trajectory_path)
    call mkdir(trim(this%output_root))
    call mkdir(trim(this%outer_directory))
    this%outer_iteration = iter
    this%inner_iteration = -1
    this%inner_directory = ''
    this%has_scalar = has_scalar
    this%write_trajectory_fields = write_trajectory_fields

    call this%velocity(1)%init(simulation%fluid%u%dof, 'ROM_u')
    call this%velocity(2)%init(simulation%fluid%v%dof, 'ROM_v')
    call this%velocity(3)%init(simulation%fluid%w%dof, 'ROM_w')
    n_output_fields = 3
    if (this%has_scalar) then
       call this%scalar%init(simulation%scalars%scalar_fields(1)%scalar%s%dof, &
            'ROM_scalar')
       n_output_fields = 4
    end if
    call this%forward_output%init('forward_fields', n_output_fields, &
         precision=sp, path=trim(this%outer_directory)//'/', format='fld')
    call this%forward_output%fields%assign(1, this%velocity(1)%field)
    call this%forward_output%fields%assign(2, this%velocity(2)%field)
    call this%forward_output%fields%assign(3, this%velocity(3)%field)
    if (this%has_scalar) call this%forward_output%fields%assign(4, this%scalar%field)
    call this%design_output%init('design', 1, precision=sp, &
         path=trim(this%outer_directory)//'/', format='fld')
    call this%sensitivity_output%init('sensitivity', 1, precision=sp, &
         path=trim(this%outer_directory)//'/', format='fld')
    call design%configure_rom_outputs(this%design_output, this%sensitivity_output)

    if (this%write_trajectory_fields) then
       call this%adjoint_velocity(1)%init(simulation%fluid%u%dof, 'ROM_adj_u')
       call this%adjoint_velocity(2)%init(simulation%fluid%v%dof, 'ROM_adj_v')
       call this%adjoint_velocity(3)%init(simulation%fluid%w%dof, 'ROM_adj_w')
       if (this%has_scalar) call this%adjoint_scalar%init( &
            simulation%scalars%scalar_fields(1)%scalar%s%dof, 'ROM_adj_scalar')
       trajectory_path = trim(this%outer_directory)//'/trajectory/'
       call mkdir(trim(trajectory_path))
       call this%forward_trajectory_output%init('forward_trajectory', &
            n_output_fields, precision=sp, path=trim(trajectory_path), format='fld')
       call this%forward_trajectory_output%fields%assign(1, this%velocity(1)%field)
       call this%forward_trajectory_output%fields%assign(2, this%velocity(2)%field)
       call this%forward_trajectory_output%fields%assign(3, this%velocity(3)%field)
       if (this%has_scalar) call this%forward_trajectory_output%fields%assign(4, &
            this%scalar%field)
       call this%adjoint_trajectory_output%init('adjoint_trajectory', &
            n_output_fields, precision=sp, path=trim(trajectory_path), format='fld')
       call this%adjoint_trajectory_output%fields%assign(1, &
            this%adjoint_velocity(1)%field)
       call this%adjoint_trajectory_output%fields%assign(2, &
            this%adjoint_velocity(2)%field)
       call this%adjoint_trajectory_output%fields%assign(3, &
            this%adjoint_velocity(3)%field)
       if (this%has_scalar) call this%adjoint_trajectory_output%fields%assign(4, &
            this%adjoint_scalar%field)
    end if
    this%initialized = .true.
    call rom_output_write_outer_metadata(this, metadata)
  end subroutine rom_output_initialize

  subroutine rom_output_prepare_inner(this, inner)
    class(rom_output_t), intent(inout) :: this
    integer, intent(in) :: inner
    if (.not. this%initialized) return
    this%inner_directory = trim(this%outer_directory)//'/'
    this%inner_iteration = inner
  end subroutine rom_output_prepare_inner

  subroutine rom_output_write_outer_metadata(this, metadata)
    class(rom_output_t), intent(in) :: this
    type(rom_output_metadata_t), intent(in) :: metadata
    integer :: unit, ios, i
    character(len=1024) :: filename
    character(len=8) :: logical_string

    if (pe_rank /= 0 .or. .not. allocated(this%outer_directory)) return
    filename = trim(this%outer_directory)//'/rom_metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM outer metadata')
    write(unit, '(A)') '{'
    write(unit, '(A,I0,A)') '  "outer_iteration": ', this%outer_iteration, ','
    logical_string = rom_problem_json_logical(metadata%dealias)
    write(unit, '(A,A,A)') '  "convection_dealias": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "convection_gl_points_per_direction": ', &
         metadata%dealias_gl_order, ','
    write(unit, '(A,A,A)') '  "basis_forward": "', trim(metadata%basis_forward), '",'
    write(unit, '(A,A,A)') '  "basis_adjoint": "', trim(metadata%basis_adjoint), '",'
    write(unit, '(A,A,A)') '  "formulation": "', trim(metadata%formulation), '",'
    write(unit, '(A,A,A)') '  "sensitivity_source": "', trim(metadata%sensitivity_source), '",'
    write(unit, '(A,A,A)') '  "basis_transform": "', trim(metadata%basis_transform), '",'
    logical_string = rom_problem_json_logical(metadata%differentiate_basis)
    write(unit, '(A,A,A)') '  "differentiate_basis": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "forward_retained_rank": ', metadata%rank_forward, ','
    write(unit, '(A,I0,A)') '  "adjoint_retained_rank": ', metadata%rank_adjoint, ','
    write(unit, '(A,I0,A)') '  "enriched_retained_rank": ', metadata%rank_enriched, ','
    write(unit, '(A,I0,A)') '  "history_outer_iterations": ', &
         metadata%history_outer_iterations, ','
    write(unit, '(A,ES24.16,A)') '  "time_start": ', metadata%time_start, ','
    write(unit, '(A,ES24.16,A)') '  "time_end": ', metadata%time_end, ','
    write(unit, '(A,ES24.16,A)') '  "dt": ', metadata%dt, ','
    write(unit, '(A,I0,A)') '  "n_steps": ', metadata%n_steps, ','
    write(unit, '(A,I0,A)') '  "substeps": ', metadata%substeps, ','
    logical_string = rom_problem_json_logical(metadata%trajectory_diagnostics)
    write(unit, '(A,A,A)') '  "trajectory_diagnostics_enabled": ', &
         trim(logical_string), ','
    write(unit, '(A,ES24.16,A)') '  "fom_reference_runtime": ', &
         metadata%fom_reference_runtime, ','
    write(unit, '(A,ES24.16,A)') '  "adjoint_reference_scale": ', &
         metadata%adjoint_reference_scale, ','
    write(unit, '(A,A,A)') '  "adjoint_reference_scale_meaning": ', &
         '"1 / accumulated FOM runtime",'
    write(unit, '(A,A,A)') '  "adjoint_output_space": "', &
         trim(metadata%adjoint_output_space), '",'
    write(unit, '(A)') '  "adjoint_snapshot_normalization_restored": true,'
    write(unit, '(A)') '  "adjoint_reference_time": "accumulated FOM runtime minus saved adjoint solver elapsed time",'
    write(unit, '(A)') '  "forward_lift_identity": "POD recovery and ROM use the same case lift",'
    write(unit, '(A)') '  "source_revision": "not_available_in_fortran",'
    write(unit, '(A)') '  "output_layout": "outer_NNN with standard fld counters and flat inner-indexed CSV files",'
    write(unit, '(A)') '  "latest_aliases": "root-level aliases are optional and explicit"'
    write(unit, '(A)') '}'
    close(unit)
  end subroutine rom_output_write_outer_metadata

  subroutine rom_output_sample_forward(this, inner)
    class(rom_output_t), intent(inout) :: this
    integer, intent(in) :: inner
    if (.not. this%initialized) return
    call this%forward_output%sample(real(inner, kind=dp))
  end subroutine rom_output_sample_forward

  subroutine rom_output_sample_design(this, inner)
    class(rom_output_t), intent(inout) :: this
    integer, intent(in) :: inner
    if (.not. this%initialized) return
    call this%design_output%sample(real(inner, kind=dp))
  end subroutine rom_output_sample_design

  subroutine rom_output_sample_sensitivity(this, inner)
    class(rom_output_t), intent(inout) :: this
    integer, intent(in) :: inner
    if (.not. this%initialized) return
    call this%sensitivity_output%sample(real(inner, kind=dp))
  end subroutine rom_output_sample_sensitivity

  subroutine rom_output_sample_forward_trajectory(this, time)
    class(rom_output_t), intent(inout) :: this
    real(kind=dp), intent(in) :: time
    if (.not. this%initialized) return
    call this%forward_trajectory_output%sample(time)
  end subroutine rom_output_sample_forward_trajectory

  subroutine rom_output_sample_adjoint_trajectory(this, time)
    class(rom_output_t), intent(inout) :: this
    real(kind=dp), intent(in) :: time
    if (.not. this%initialized) return
    call this%adjoint_trajectory_output%sample(time)
  end subroutine rom_output_sample_adjoint_trajectory

  subroutine rom_output_write_forward_coefficients(this, inner, n_steps, time_start, dt, states)
    class(rom_output_t), intent(in) :: this
    integer, intent(in) :: inner, n_steps
    real(kind=rp), intent(in) :: time_start, dt, states(:,:)
    integer :: unit, step, mode, r
    character(len=128) :: mode_name

    if (pe_rank /= 0 .or. .not. allocated(this%inner_directory)) return
    r = size(states,1)
    write(mode_name, '("forward_coefficients_inner_",I3.3,".csv")') inner
    open(newunit=unit, file=trim(this%inner_directory)//trim(mode_name), &
         status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, r
       write(mode_name, '(A,I0)') ',a_', mode
       write(unit, '(A)', advance='no') trim(mode_name)
    end do
    write(unit, '(A)') ''
    do step = 0, n_steps
       write(unit, '(I0,",",ES24.16)', advance='no') step, &
            time_start + real(step, rp) * dt
       do mode = 1, r
          write(unit, '(",",ES24.16)', advance='no') states(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_output_write_forward_coefficients

  subroutine rom_output_write_adjoint_coefficients(this, inner, n_steps, time_start, &
       dt, physical_adjoint)
    class(rom_output_t), intent(in) :: this
    integer, intent(in) :: inner, n_steps
    real(kind=rp), intent(in) :: time_start, dt, physical_adjoint(:,:)
    integer :: unit, step, mode, ra
    character(len=128) :: mode_name

    if (pe_rank /= 0 .or. .not. allocated(this%inner_directory)) return
    ra = size(physical_adjoint,1)
    write(mode_name, '("adjoint_coefficients_inner_",I3.3,".csv")') inner
    open(newunit=unit, file=trim(this%inner_directory)//trim(mode_name), &
         status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, ra
       write(mode_name, '(A,I0)') ',lambda_', mode
       write(unit, '(A)', advance='no') trim(mode_name)
    end do
    write(unit, '(A)') ''
    do step = 0, n_steps
       write(unit, '(I0,",",ES24.16)', advance='no') step, &
            time_start + real(step, rp) * dt
       do mode = 1, ra
          write(unit, '(",",ES24.16)', advance='no') physical_adjoint(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_output_write_adjoint_coefficients

  subroutine rom_output_write_inner_diagnostics(this, outer, inner, objective, &
       constraints, rom_forward_seconds, rom_adjoint_seconds, mma_seconds, diagnostics)
    class(rom_output_t), intent(in) :: this
    integer, intent(in) :: outer, inner
    real(kind=rp), intent(in) :: objective, constraints(:)
    real(kind=rp), intent(in) :: rom_forward_seconds, rom_adjoint_seconds, mma_seconds
    type(rom_output_diagnostics_t), intent(in) :: diagnostics
    integer :: unit, ios, i
    character(len=1024) :: filename
    character(len=128) :: diagnostics_file, design_file
    character(len=128) :: forward_file, adjoint_coeff_file
    character(len=32) :: constraint_header

    if (pe_rank /= 0 .or. .not. allocated(this%inner_directory)) return
    write(diagnostics_file, '("objective_diagnostics_inner_",I3.3,".csv")') inner
    filename = trim(this%inner_directory)//trim(diagnostics_file)
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM objective diagnostics')
    write(design_file, '("design0.f",I5.5)') inner
    write(forward_file, '("forward_coefficients_inner_",I3.3,".csv")') inner
    write(adjoint_coeff_file, '("adjoint_coefficients_inner_",I3.3,".csv")') inner
    write(unit, '(A)', advance='no') &
         'outer_iteration,inner_iteration,objective'
    if (allocated(diagnostics%objective_headers)) then
       do i = 1,size(diagnostics%objective_headers)
          write(unit, '(A)', advance='no') ','//trim(diagnostics%objective_headers(i))
       end do
    end if
    if (allocated(diagnostics%closure_headers)) then
       do i = 1,size(diagnostics%closure_headers)
          write(unit, '(A)', advance='no') ','//trim(diagnostics%closure_headers(i))
       end do
    end if
    do i = 1,size(constraints)
       write(constraint_header, '("constraint_",I0)') i
       write(unit, '(A)', advance='no') ','//trim(constraint_header)
    end do
    write(unit, '(A)') ',rom_forward_seconds,rom_adjoint_seconds,'// &
         'mma_seconds,adaptive_strong_divergence,adaptive_weak_continuity,'// &
         'adaptive_boundary_residual,adaptive_mass_condition,'// &
         'sensitivity_source,design_file,'// &
         'forward_coefficients,adjoint_coefficients,update_status'
    write(unit, '(I0,",",I0,",",ES24.16)', advance='no') outer, inner, objective
    if (allocated(diagnostics%objective_values)) then
       do i = 1,size(diagnostics%objective_values)
          write(unit, '(",",ES24.16)', advance='no') diagnostics%objective_values(i)
       end do
    end if
    if (allocated(diagnostics%closure_values)) then
       do i = 1,size(diagnostics%closure_values)
          write(unit, '(",",ES24.16)', advance='no') diagnostics%closure_values(i)
       end do
    end if
    do i = 1,size(constraints)
       write(unit, '(",",ES24.16)', advance='no') constraints(i)
    end do
    write(unit, '(7(",",ES24.16),",",A,",",A,",",A,",",A,",",A)') &
         rom_forward_seconds, rom_adjoint_seconds, &
         mma_seconds, diagnostics%adaptive_strong_divergence, &
         diagnostics%adaptive_weak_continuity, diagnostics%adaptive_boundary_residual, &
         diagnostics%adaptive_mass_condition, trim(diagnostics%sensitivity_source), &
         trim(design_file), trim(forward_file), trim(adjoint_coeff_file), 'accepted'
    close(unit)
  end subroutine rom_output_write_inner_diagnostics

  subroutine rom_output_free(this)
    class(rom_output_t), intent(inout) :: this
    integer :: i
    call this%forward_output%free(); call this%design_output%free()
    call this%sensitivity_output%free()
    call this%forward_trajectory_output%free()
    call this%adjoint_trajectory_output%free()
    do i = 1, 3
       call this%velocity(i)%free()
       call this%adjoint_velocity(i)%free()
    end do
    call this%scalar%free(); call this%adjoint_scalar%free()
    if (allocated(this%inner_directory)) deallocate(this%inner_directory)
    if (allocated(this%outer_directory)) deallocate(this%outer_directory)
    if (allocated(this%output_root)) deallocate(this%output_root)
    this%outer_iteration = -1
    this%inner_iteration = -1
    this%initialized = .false.
    this%has_scalar = .false.
    this%write_trajectory_fields = .false.
  end subroutine rom_output_free

end module rom_output
