!> Runtime-owned ROM closure instances constructed from canonical CASE entries.
module rom_closure_list
  use json_module, only: json_file
  use json_utils, only: json_get, json_extract_item
  use utils, only: neko_error
  use matrix, only: matrix_t
  use vector, only: vector_t
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_objective_list, only: rom_objective_list_t
  use rom_overintegration, only: rom_overintegration_t
  use state_recover, only: state_recover_t
  use num_types, only: rp
  use rom_closure_contract, only: rom_closure_t, &
       rom_linear_operator_closure_t, rom_auxiliary_state_closure_t, &
       rom_history_operator_closure_t, &
       rom_time_varying_closure_t, rom_streamed_reference_closure_t, &
       rom_objective_contribution_closure_t, &
       rom_closure_capabilities_t, rom_closure_compatibility_t
  use rom_closure_factory, only: rom_create_closure
  ! Specialized calibration and recovery operations below intentionally remain
  ! owned by their mathematical closure adapters; factory construction itself
  ! is isolated in rom_closure_factory.
  use rom_closure_contract, only: rom_spatial_pod_fit_closure_t
  use rom_spatial_closure_fit, only: rom_spatial_closure_fit_from_pod
  implicit none
  private

  public :: rom_closure_list_t

  type :: rom_closure_wrapper_t
     class(rom_closure_t), allocatable :: instance
  end type rom_closure_wrapper_t

  type :: rom_closure_list_t
     private
     type(rom_closure_wrapper_t), pointer :: items(:) => null()
   contains
     procedure :: configure => rom_closure_list_configure
     procedure :: append => rom_closure_list_append
     procedure :: free => rom_closure_list_free
     procedure :: size => rom_closure_list_size
     procedure :: has_type => rom_closure_list_has_type
     procedure :: capabilities => rom_closure_list_capabilities
     procedure :: capability_cardinality_valid => &
          rom_closure_list_capability_cardinality_valid
     procedure :: validate_configuration => rom_closure_list_validate
     procedure :: add_operator_contributions => rom_closure_list_add_operator_contributions
     procedure :: objective_contribution => rom_closure_list_objective_contribution
     procedure :: auxiliary_state => rom_closure_list_auxiliary_state
     procedure :: time_varying => rom_closure_list_time_varying
     procedure :: calibrate_reference => rom_closure_list_calibrate_reference
     procedure :: prepare_reference => rom_closure_list_fit_reference
     procedure :: fit_spatial_reference => rom_closure_list_fit_spatial
     procedure :: memory_history => rom_closure_list_memory_history
     procedure :: prepare_memory_runtime => rom_closure_list_prepare_memory_runtime
     procedure :: copy_memory_history_operator => rom_closure_list_copy_memory_history
     procedure :: has_projected_residual_adjoint => &
          rom_closure_list_has_projected_residual_adjoint
     procedure :: add_projected_residual_adjoint => &
          rom_closure_list_add_projected_residual_adjoint
     procedure :: summary => rom_closure_list_summary
     procedure :: diagnostic_size => rom_closure_list_diagnostic_size
     procedure :: diagnostic_headers => rom_closure_list_diagnostic_headers
     procedure :: diagnostic_values => rom_closure_list_diagnostic_values
     procedure :: has_runtime_auxiliary_state => &
          rom_closure_list_has_runtime_auxiliary_state
     procedure :: write_runtime_exports => rom_closure_list_write_runtime_exports
     procedure :: receive_reference => rom_closure_list_receive_reference
     procedure :: time_varying_ready => rom_closure_list_time_varying_ready
     procedure :: molecular_full_stress => rom_closure_list_molecular_full_stress
     procedure :: project_reference_basis => rom_closure_list_project_reference_basis
  end type rom_closure_list_t

contains

  subroutine rom_closure_list_configure(this, parameters, basis_transform)
    class(rom_closure_list_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    character(len=*), intent(in) :: basis_transform
    type(json_file) :: item_parameters, rom_parameters
    character(len=:), allocatable :: closure_type
    integer :: count, i

    call this%free()
    if (.not. parameters%valid_path( &
         'optimization.solver.rom.closures')) return
    call parameters%info('optimization.solver.rom.closures', &
         n_children=count)
    if (count < 1) return
    allocate(this%items(count))
    do i = 1,count
       call json_extract_item(parameters,'optimization.solver.rom.closures', &
            i,item_parameters)
       call json_get(item_parameters,'type',closure_type)
       closure_type = trim(adjustl(closure_type))
       ! Each CASE item is an independent mathematical instance. Repeated
       ! types are valid when their capabilities compose; specialized
       ! singleton capabilities are checked after construction below.
       call rom_create_closure(this%items(i)%instance,closure_type, &
            basis_transform,item_parameters,parameters)
    end do
  end subroutine rom_closure_list_configure

  subroutine rom_closure_list_free(this)
    class(rom_closure_list_t), intent(inout) :: this
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       call this%items(i)%instance%free()
       deallocate(this%items(i)%instance)
    end do
    deallocate(this%items)
  end subroutine rom_closure_list_free

  !> Transfer ownership of a manufactured or independently constructed
  !! closure through the same list boundary used by the configuration factory.
  subroutine rom_closure_list_append(this, closure)
    class(rom_closure_list_t), intent(inout) :: this
    class(rom_closure_t), allocatable, intent(inout) :: closure
    type(rom_closure_wrapper_t), pointer :: expanded(:)
    integer :: old_size, i
    if (.not. allocated(closure)) call neko_error( &
         'cannot append an unallocated ROM closure')
    old_size = this%size()
    allocate(expanded(old_size+1))
    do i = 1,old_size
       call move_alloc(this%items(i)%instance,expanded(i)%instance)
    end do
    call move_alloc(closure,expanded(old_size+1)%instance)
    if (associated(this%items)) deallocate(this%items)
    this%items => expanded
  end subroutine rom_closure_list_append

  integer function rom_closure_list_size(this)
    class(rom_closure_list_t), intent(in) :: this
    rom_closure_list_size = 0
    if (associated(this%items)) rom_closure_list_size = size(this%items)
  end function rom_closure_list_size

  logical function rom_closure_list_has_type(this, closure_type)
    class(rom_closure_list_t), intent(in) :: this
    character(len=*), intent(in) :: closure_type
    integer :: i
    rom_closure_list_has_type = .false.
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (trim(this%items(i)%instance%closure_type()) == &
            trim(closure_type)) then
          rom_closure_list_has_type = .true.
          return
       end if
    end do
  end function rom_closure_list_has_type

  subroutine rom_closure_list_capabilities(this, combined)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: combined
    type(rom_closure_capabilities_t) :: item
    integer :: i
    combined = rom_closure_capabilities_t()
    combined%exact_discrete_adjoint = .true.
    combined%projected_adjoint = .true.
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       call this%items(i)%instance%capabilities(item)
       call combined%merge(item)
    end do
  end subroutine rom_closure_list_capabilities

  subroutine rom_closure_list_validate(this, compatibility, parameters)
    class(rom_closure_list_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    type(rom_closure_compatibility_t) :: item_compatibility
    type(rom_closure_capabilities_t) :: other_capabilities, item_capabilities
    integer :: i, j, auxiliary_count, time_varying_count, objective_count
    if (.not. associated(this%items)) return
    call rom_closure_list_count_singleton_capabilities( &
         this,auxiliary_count,time_varying_count,objective_count)
    if (auxiliary_count > 1) call neko_error( &
         'ROM closure list has multiple active auxiliary-state closures; '// &
         'the current BDF1 residual and adjoint cannot compose their state updates')
    if (time_varying_count > 1) call neko_error( &
         'ROM closure list has multiple active time-varying closures; '// &
         'the current BDF1 residual and adjoint accept one time-varying term')
    if (objective_count > 1) call neko_error( &
         'ROM closure list has multiple active objective-contribution closures; '// &
         'the reduced objective adapters accept one closure contribution')
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       other_capabilities = rom_closure_capabilities_t()
       do j = 1,size(this%items)
          if (j == i) cycle
          if (.not. allocated(this%items(j)%instance)) cycle
          if (.not. this%items(j)%instance%is_active()) cycle
          call this%items(j)%instance%capabilities(item_capabilities)
          call other_capabilities%merge(item_capabilities)
       end do
       item_compatibility = compatibility
       item_compatibility%other_closures = other_capabilities
       call this%items(i)%instance%validate_configuration( &
            item_compatibility,parameters)
    end do
  end subroutine rom_closure_list_validate

  !> The current BDF1 and objective adapters accept a single instance of these
  !! specialized capabilities. Fail before binding a capability pointer so a
  !! second closure can never be silently ignored. Ordinary linear-operator
  !! closures remain composable through add_operator_contributions.
  logical function rom_closure_list_capability_cardinality_valid(this)
    class(rom_closure_list_t), intent(in) :: this
    integer :: auxiliary_count, time_varying_count, objective_count
    call rom_closure_list_count_singleton_capabilities( &
         this,auxiliary_count,time_varying_count,objective_count)
    rom_closure_list_capability_cardinality_valid = &
         auxiliary_count <= 1 .and. time_varying_count <= 1 .and. &
         objective_count <= 1
  end function rom_closure_list_capability_cardinality_valid

  subroutine rom_closure_list_count_singleton_capabilities(this, auxiliary_count, &
       time_varying_count, objective_count)
    class(rom_closure_list_t), intent(in) :: this
    integer, intent(out) :: auxiliary_count, time_varying_count, objective_count
    integer :: i
    type(rom_closure_capabilities_t) :: item_capabilities
    auxiliary_count = 0
    time_varying_count = 0
    objective_count = 0
    if (associated(this%items)) then
       do i = 1,size(this%items)
          if (.not. allocated(this%items(i)%instance)) cycle
          if (.not. this%items(i)%instance%is_active()) cycle
          call this%items(i)%instance%capabilities(item_capabilities)
          if (item_capabilities%auxiliary_state) &
               auxiliary_count = auxiliary_count+1
          if (item_capabilities%time_varying_reference) &
               time_varying_count = time_varying_count+1
          if (item_capabilities%objective_contribution) &
               objective_count = objective_count+1
       end do
    end if
  end subroutine rom_closure_list_count_singleton_capabilities

  !> Assemble active closure residual blocks once at the model boundary.
  !! Runtime time stepping continues to use the concrete dense matrices.
  subroutine rom_closure_list_add_operator_contributions(this, molecular, &
       explicit_linear, implicit_linear)
    class(rom_closure_list_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_linear_operator_closure_t)
          call closure%add_operator_contribution( &
               molecular,explicit_linear,implicit_linear)
       end select
    end do
  end subroutine rom_closure_list_add_operator_contributions

  subroutine rom_closure_list_objective_contribution(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    class(rom_objective_contribution_closure_t), pointer, intent(out) :: closure
    class(rom_closure_t), pointer :: item
    integer :: i
    nullify(closure)
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       item => this%items(i)%instance
       select type (item)
       class is (rom_objective_contribution_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_objective_contribution

  subroutine rom_closure_list_auxiliary_state(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    class(rom_auxiliary_state_closure_t), pointer, intent(out) :: closure
    class(rom_closure_t), pointer :: item
    integer :: i
    nullify(closure)
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       item => this%items(i)%instance
       select type (item)
       class is (rom_auxiliary_state_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_auxiliary_state

  subroutine rom_closure_list_time_varying(this, closure)
    class(rom_closure_list_t), intent(in) :: this
    class(rom_time_varying_closure_t), pointer, intent(out) :: closure
    class(rom_closure_t), pointer :: item
    integer :: i
    nullify(closure)
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       item => this%items(i)%instance
       select type (item)
       class is (rom_time_varying_closure_t)
          closure => item
          return
       end select
    end do
  end subroutine rom_closure_list_time_varying

  subroutine rom_closure_list_calibrate_reference(this, simulation, basis, weights, &
       lift, objectives, mass, trial_mass, constant, linear, implicit_linear, &
       molecular, quadratic, initial, dt, n_steps, time_start, time_end, &
       output_directory, is_root)
    class(rom_closure_list_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(rom_objective_list_t), intent(in) :: objectives
    type(matrix_t), intent(in) :: mass, trial_mass, molecular, quadratic(:)
    type(vector_t), intent(in) :: constant, initial
    type(matrix_t), intent(inout) :: linear, implicit_linear
    real(kind=rp), intent(in) :: dt, time_start, time_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    real(kind=rp) :: fit_start, fit_end
    integer :: i
    if (.not. associated(this%items)) return
    call objectives%fit_window(time_start,time_end,fit_start,fit_end)
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       call this%items(i)%instance%calibrate_reference(simulation,basis, &
            weights,lift,mass,trial_mass,constant,linear,implicit_linear, &
            molecular,quadratic,initial,dt,n_steps,time_start,time_end, &
            fit_start,fit_end,output_directory,is_root)
    end do
  end subroutine rom_closure_list_calibrate_reference

  subroutine rom_closure_list_fit_reference(this, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, quadratic, initial, &
       dt, n_steps, time_start, outer_id, export_reference, is_root)
    class(rom_closure_list_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, quadratic(:)
    type(vector_t), intent(in) :: constant, initial
    type(matrix_t), intent(inout) :: linear, implicit_linear
    real(kind=rp), intent(in) :: dt, time_start
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       call this%items(i)%instance%prepare_reference(simulation,basis,weights,lift, &
            mass,trial_mass,constant,linear,implicit_linear,quadratic,initial, &
            dt,n_steps,time_start,outer_id,export_reference,is_root)
    end do
  end subroutine rom_closure_list_fit_reference

  subroutine rom_closure_list_fit_spatial(this, simulation, basis, weights, &
       lift, scalar_diffusivity, convection_gl, has_scalar, dealias, nu, &
       trial_mass, fixed_linear, fixed_implicit, quadratic, outer_id, is_root)
    class(rom_closure_list_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(inout) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(vector_t), intent(in) :: scalar_diffusivity
    type(rom_overintegration_t), intent(inout) :: convection_gl
    logical, intent(in) :: has_scalar, dealias, is_root
    real(kind=rp), intent(in) :: nu
    type(matrix_t), intent(in) :: trial_mass, fixed_implicit
    type(matrix_t), intent(inout) :: fixed_linear
    type(matrix_t), intent(in) :: quadratic(:)
    integer, intent(in) :: outer_id
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_spatial_pod_fit_closure_t)
          call rom_spatial_closure_fit_from_pod(closure,simulation,basis,weights, &
               lift,scalar_diffusivity,convection_gl,has_scalar,dealias,nu, &
               trial_mass,fixed_linear,fixed_implicit,quadratic,outer_id,is_root)
       end select
    end do
  end subroutine rom_closure_list_fit_spatial

  subroutine rom_closure_list_memory_history(this, uses_history, tau)
    class(rom_closure_list_t), intent(in) :: this
    logical, intent(out) :: uses_history
    real(kind=rp), intent(out) :: tau
    integer :: i
    uses_history = .false.; tau = 0.0_rp
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_history_operator_closure_t)
          uses_history = closure%uses_history()
          tau = closure%history_timescale()
       end select
    end do
  end subroutine rom_closure_list_memory_history

  subroutine rom_closure_list_prepare_memory_runtime(this, indices)
    class(rom_closure_list_t), intent(inout) :: this
    integer, intent(in) :: indices(:)
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_history_operator_closure_t)
          if (closure%uses_history()) call closure%set_runtime_from_history( &
               indices,closure%history_timescale())
       end select
    end do
  end subroutine rom_closure_list_prepare_memory_runtime

  subroutine rom_closure_list_copy_memory_history(this, operator)
    class(rom_closure_list_t), intent(in) :: this
    real(kind=rp), allocatable, intent(out) :: operator(:,:)
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_history_operator_closure_t)
          if (closure%uses_history() .and. closure%has_history_operator()) &
               call closure%copy_history_operator(operator)
       end select
    end do
  end subroutine rom_closure_list_copy_memory_history

  logical function rom_closure_list_has_projected_residual_adjoint(this)
    class(rom_closure_list_t), intent(in) :: this
    integer :: i
    rom_closure_list_has_projected_residual_adjoint = .false.
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_history_operator_closure_t)
          if (closure%has_projected_residual_adjoint()) then
             rom_closure_list_has_projected_residual_adjoint = .true.
             return
          end if
       end select
    end do
  end function rom_closure_list_has_projected_residual_adjoint

  subroutine rom_closure_list_add_projected_residual_adjoint(this, trial_mass, &
       cross_mass, adjoint_linear)
    class(rom_closure_list_t), intent(in) :: this
    type(matrix_t), intent(in) :: trial_mass, cross_mass
    type(matrix_t), intent(inout) :: adjoint_linear
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (.not. this%items(i)%instance%is_active()) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_history_operator_closure_t)
          if (closure%has_projected_residual_adjoint()) &
               call closure%add_projected_residual_adjoint( &
               trial_mass,cross_mass,adjoint_linear)
       end select
    end do
  end subroutine rom_closure_list_add_projected_residual_adjoint

  function rom_closure_list_summary(this) result(summary)
    class(rom_closure_list_t), intent(in) :: this
    character(len=:), allocatable :: summary
    integer :: i
    summary = 'none'
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       if (summary == 'none') then
          summary = trim(this%items(i)%instance%closure_type())
       else
          summary = summary//' '//trim(this%items(i)%instance%closure_type())
       end if
    end do
  end function rom_closure_list_summary

  integer function rom_closure_list_diagnostic_size(this)
    class(rom_closure_list_t), intent(in) :: this
    integer :: i
    rom_closure_list_diagnostic_size = 0
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       rom_closure_list_diagnostic_size = rom_closure_list_diagnostic_size + &
            this%items(i)%instance%diagnostic_size()
    end do
  end function rom_closure_list_diagnostic_size

  subroutine rom_closure_list_diagnostic_headers(this, headers)
    class(rom_closure_list_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    integer :: i, first, n
    if (size(headers) /= this%diagnostic_size()) call neko_error( &
         'ROM closure diagnostic header storage has the wrong size')
    first = 1
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       n = this%items(i)%instance%diagnostic_size()
       if (n < 1) cycle
       call this%items(i)%instance%diagnostic_headers(headers(first:first+n-1))
       first = first+n
    end do
  end subroutine rom_closure_list_diagnostic_headers

  subroutine rom_closure_list_diagnostic_values(this, values)
    class(rom_closure_list_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    integer :: i, first, n
    if (size(values) /= this%diagnostic_size()) call neko_error( &
         'ROM closure diagnostic value storage has the wrong size')
    first = 1
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       n = this%items(i)%instance%diagnostic_size()
       if (n < 1) cycle
       call this%items(i)%instance%diagnostic_values(values(first:first+n-1))
       first = first+n
    end do
  end subroutine rom_closure_list_diagnostic_values

  !> Report whether an active auxiliary-state component has runtime data to
  !! include in reduced-system exports.
  logical function rom_closure_list_has_runtime_auxiliary_state(this)
    class(rom_closure_list_t), intent(in) :: this
    class(rom_auxiliary_state_closure_t), pointer :: closure
    call this%auxiliary_state(closure)
    rom_closure_list_has_runtime_auxiliary_state = associated(closure)
    if (associated(closure)) &
         rom_closure_list_has_runtime_auxiliary_state = closure%has_runtime()
  end function rom_closure_list_has_runtime_auxiliary_state

  !> Let auxiliary-state closures write their own runtime payloads.
  subroutine rom_closure_list_write_runtime_exports(this, directory)
    class(rom_closure_list_t), intent(in) :: this
    character(len=*), intent(in) :: directory
    class(rom_auxiliary_state_closure_t), pointer :: closure
    call this%auxiliary_state(closure)
    if (associated(closure)) then
       if (closure%has_runtime()) call closure%write_runtime_export(directory)
    end if
  end subroutine rom_closure_list_write_runtime_exports

  subroutine rom_closure_list_receive_reference(this, recovery, expected_outer, &
       has_scalar)
    class(rom_closure_list_t), intent(inout) :: this
    class(state_recover_t), intent(inout) :: recovery
    integer, intent(in) :: expected_outer
    logical, intent(in) :: has_scalar
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_streamed_reference_closure_t)
          call closure%receive_reference(recovery,expected_outer,has_scalar)
       end select
    end do
  end subroutine rom_closure_list_receive_reference

  logical function rom_closure_list_time_varying_ready(this)
    class(rom_closure_list_t), intent(in) :: this
    integer :: i
    rom_closure_list_time_varying_ready = .true.
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_streamed_reference_closure_t)
          rom_closure_list_time_varying_ready = closure%reference_is_ready()
       end select
    end do
  end function rom_closure_list_time_varying_ready

  logical function rom_closure_list_molecular_full_stress(this)
    class(rom_closure_list_t), intent(in) :: this
    integer :: i
    rom_closure_list_molecular_full_stress = .false.
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_streamed_reference_closure_t)
          rom_closure_list_molecular_full_stress = &
               closure%uses_full_stress()
       end select
    end do
  end function rom_closure_list_molecular_full_stress

  subroutine rom_closure_list_project_reference_basis(this, weights, basis, lift)
    class(rom_closure_list_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    type(rom_basis_t), intent(inout) :: basis
    type(rom_lift_t), intent(inout) :: lift
    integer :: i
    if (.not. associated(this%items)) return
    do i = 1,size(this%items)
       if (.not. allocated(this%items(i)%instance)) cycle
       select type (closure => this%items(i)%instance)
       class is (rom_streamed_reference_closure_t)
          if (closure%has_reference_data()) &
               call closure%project_reference_basis(weights,basis,lift)
       end select
    end do
  end subroutine rom_closure_list_project_reference_basis

end module rom_closure_list
