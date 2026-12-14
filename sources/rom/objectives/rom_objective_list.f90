!> Runtime-selectable reduced adapters for native Neko-TOP objectives.
!! Each adapter owns its resolved native definition and reduced workspaces.
module rom_objective_list
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use json_file_module, only: json_file
  use problem, only: problem_t
  use objective, only: objective_rom_definition_t
  use rom_objectives, only: rom_objective_config_t, rom_objective_values_t, &
       rom_objective_pullback_moments_t
  use rom_operators, only: rom_operators_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t
  use utils, only: neko_error
  implicit none
  private

  public :: rom_objective_t, rom_objective_wrapper_t, rom_objective_list_t
  public :: rom_objective_factory

  type, abstract :: rom_objective_t
     private
     type(rom_objective_config_t) :: functional
     character(len=80) :: instance_name = ''
     type(rom_objective_values_t) :: values
     type(rom_objective_pullback_moments_t) :: basis_moments
     real(kind=rp) :: direct_cost_total = 0.0_rp
     logical :: has_direct_moments = .false.
     type(vector_t) :: direct_cost_sum_a
     type(matrix_t) :: direct_cost_sum_aa
   contains
     procedure(rom_objective_kind_if), deferred :: kind
     procedure :: initialize => rom_objective_initialize
     procedure :: free => rom_objective_free
     procedure, non_overridable :: get_instance_name => rom_objective_get_name
     procedure :: get_log_size => rom_objective_get_log_size
     procedure :: get_log_headers => rom_objective_get_log_headers
     procedure :: get_log_values => rom_objective_get_log_values
     procedure :: requires_scalar_state => rom_objective_requires_scalar_state
     procedure :: get_weight => rom_objective_get_weight
     procedure :: get_window_start => rom_objective_get_window_start
     procedure :: prepare_masks => rom_objective_prepare_masks
     procedure :: free_masks => rom_objective_free_masks
     procedure :: invalidate_cache => rom_objective_invalidate_cache
     procedure :: assemble_operators => rom_objective_assemble_operators
     procedure :: assemble_brinkman => rom_objective_assemble_brinkman
     procedure :: assemble_enriched_brinkman => &
          rom_objective_assemble_enriched_brinkman
     procedure(rom_objective_evaluate_if), deferred :: evaluate_trajectory
     procedure(rom_objective_direct_if), deferred :: accumulate_direct_density
     procedure(rom_objective_basis_if), deferred :: accumulate_basis_cotangent
  end type rom_objective_t

  !> Shared reduced quadratic functional algebra. Concrete objectives inherit
  !! these trajectory and derivative operations while owning one initialized
  !! FOM definition and its independently allocated reduced coefficients.
  type, abstract, extends(rom_objective_t) :: rom_quadratic_objective_t
   contains
     procedure :: evaluate_trajectory => rom_quadratic_evaluate_trajectory
     procedure :: accumulate_direct_density => rom_quadratic_direct_density
     procedure :: accumulate_basis_cotangent => rom_quadratic_basis_cotangent
  end type rom_quadratic_objective_t

  type, extends(rom_quadratic_objective_t) :: rom_viscous_objective_t
   contains
     procedure :: kind => rom_viscous_kind
  end type rom_viscous_objective_t

  type, extends(rom_quadratic_objective_t) :: rom_brinkman_objective_t
   contains
     procedure :: kind => rom_brinkman_kind
  end type rom_brinkman_objective_t

  type, extends(rom_quadratic_objective_t) :: rom_scalar_mixing_objective_t
   contains
     procedure :: kind => rom_scalar_mixing_kind
     procedure :: requires_scalar_state => rom_scalar_requires_state
  end type rom_scalar_mixing_objective_t

  type :: rom_objective_wrapper_t
     class(rom_objective_t), allocatable :: objective
   contains
     procedure :: free => rom_objective_wrapper_free
  end type rom_objective_wrapper_t

  type :: rom_objective_list_t
     private
     type(rom_objective_wrapper_t), allocatable :: items(:)
   contains
     procedure :: configure => rom_objective_list_configure
     procedure :: configure_definitions => rom_objective_list_configure_definitions
     procedure :: append => rom_objective_list_append
     procedure :: free => rom_objective_list_free
     procedure :: size => rom_objective_list_size
     procedure :: get_log_size => rom_objective_list_get_log_size
     procedure :: get_log_headers => rom_objective_list_get_log_headers
     procedure :: get_log_values => rom_objective_list_get_log_values
     procedure :: requires_scalar_state => rom_objective_list_requires_scalar_state
     procedure :: get_evaluation_result => rom_objective_list_get_evaluation_result
     procedure :: weight => rom_objective_list_weight
     procedure :: value => rom_objective_list_value
     procedure :: basis_cotangent_workspace_arrays => &
          rom_objective_list_basis_workspace_arrays
     procedure :: domain => rom_objective_list_domain
     procedure :: window_start => rom_objective_list_window_start
     procedure :: window_start_at => rom_objective_list_window_start_at
     procedure :: instance_kind => rom_objective_list_instance_kind
     procedure :: set_weight => rom_objective_list_set_weight
     procedure :: set_window => rom_objective_list_set_window
     procedure :: set_prepared_mask => rom_objective_list_set_prepared_mask
     procedure :: set_quadratic_terms => rom_objective_list_set_quadratic_terms
     procedure :: configure_weights => rom_objective_list_configure_weights
     procedure :: sync_weights => rom_objective_list_sync_weights
     procedure :: has_kind => rom_objective_list_has_kind
     procedure :: weight_value => rom_objective_list_weight_value
     procedure :: scalar_reference => rom_objective_list_scalar_reference
     procedure :: domain_value => rom_objective_list_domain_value
     procedure :: fit_window => rom_objective_list_fit_window
     procedure :: get_scalar_cache_hit => rom_objective_list_scalar_cache_hit
     procedure :: reset_scalar_cache_hit => rom_objective_list_reset_scalar_cache_hit
     procedure :: invalidate_cache => rom_objective_list_invalidate_cache
     procedure :: prepare_masks => rom_objective_list_prepare_masks
     procedure :: free_masks => rom_objective_list_free_masks
     procedure :: assemble_operators => rom_objective_list_assemble_operators
     procedure :: assemble_brinkman => rom_objective_list_assemble_brinkman
     procedure :: assemble_enriched_brinkman => &
          rom_objective_list_assemble_enriched_brinkman
     procedure :: evaluate_trajectory => rom_objective_list_evaluate_trajectory
     procedure :: prepare_basis_cotangents => rom_objective_list_prepare_basis_cotangents
     procedure :: accumulate_direct_design_density => &
          rom_objective_list_accumulate_direct_density
     procedure :: accumulate_adaptive_basis_cotangent => &
          rom_objective_list_accumulate_basis_cotangent
  end type rom_objective_list_t

  abstract interface
     subroutine rom_objective_evaluate_if(this, states, time_start, time_end, dt, &
          n_steps, eddy_viscosity, enriched, running_gradient, terminal_gradient, &
          enriched_running_gradient, enriched_terminal_gradient, cost_sum_a, &
          cost_sum_aa, values)
       import :: rom_objective_t, matrix_t, vector_t, rp, &
            rom_objective_contribution_closure_t, rom_objective_values_t
       class(rom_objective_t), intent(inout) :: this
       type(matrix_t), intent(in) :: states
       real(kind=rp), intent(in) :: time_start, time_end, dt
       integer, intent(in) :: n_steps
       class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
       logical, intent(in) :: enriched
       type(matrix_t), intent(inout) :: running_gradient, enriched_running_gradient
       type(vector_t), intent(inout) :: terminal_gradient, enriched_terminal_gradient
       type(vector_t), intent(inout) :: cost_sum_a
       type(matrix_t), intent(inout) :: cost_sum_aa
       type(rom_objective_values_t), intent(out) :: values
     end subroutine rom_objective_evaluate_if
     subroutine rom_objective_direct_if(this, basis, lift, cost_total, cost_sum_a, &
          cost_sum_aa, density)
       import :: rom_objective_t, rom_basis_t, rom_lift_t, vector_t, matrix_t, rp
       class(rom_objective_t), intent(in) :: this
       type(rom_basis_t), intent(in) :: basis
       type(rom_lift_t), intent(in) :: lift
       real(kind=rp), intent(in) :: cost_total
       type(vector_t), intent(in) :: cost_sum_a
       type(matrix_t), intent(in) :: cost_sum_aa
       type(vector_t), intent(inout) :: density
     end subroutine rom_objective_direct_if
     subroutine rom_objective_basis_if(this, basis, lift, chi, mode_value, &
          mode_gradient, product, product_two)
       import :: rom_objective_t, rom_basis_t, rom_lift_t, vector_t
       class(rom_objective_t), intent(in) :: this
       type(rom_basis_t), intent(in) :: basis
       type(rom_lift_t), intent(in) :: lift
       type(vector_t), intent(in) :: chi
       type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
       type(vector_t), intent(inout) :: product, product_two
     end subroutine rom_objective_basis_if
     function rom_objective_kind_if(this) result(kind)
       import :: rom_objective_t
       class(rom_objective_t), intent(in) :: this
       character(len=32) :: kind
     end function rom_objective_kind_if
  end interface

contains

  subroutine rom_objective_factory(object, definition)
    class(rom_objective_t), allocatable, intent(inout) :: object
    type(objective_rom_definition_t), intent(in) :: definition
    if (allocated(object)) then
       call object%free()
       deallocate(object)
    end if
    if (.not. definition%supported) call neko_error( &
         'unsupported FOM objective in ROM: '//trim(definition%kind))
    select case (trim(definition%kind))
    case ('viscous_dissipation')
       allocate(rom_viscous_objective_t::object)
    case ('brinkman_dissipation')
       allocate(rom_brinkman_objective_t::object)
    case ('scalar_mixing')
       allocate(rom_scalar_mixing_objective_t::object)
    case default
       call neko_error('unsupported FOM objective in ROM: '//trim(definition%kind))
    end select
    call object%initialize(definition)
  end subroutine rom_objective_factory

  subroutine rom_objective_initialize(this, definition)
    class(rom_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    if (trim(definition%kind) /= trim(this%kind())) &
         call neko_error('ROM objective factory returned a mismatched adapter')
    this%instance_name = definition%kind
    if (allocated(definition%name)) then
       if (len_trim(definition%name) > 0) this%instance_name = definition%name
    end if
    call this%functional%configure_from_definition(definition)
  end subroutine rom_objective_initialize

  subroutine rom_objective_free(this)
    class(rom_objective_t), intent(inout) :: this
    call this%functional%free_masks()
    call this%functional%configure_presence(.false.,.false.,.false.)
    call this%functional%prepare_reduced_data(1,1,.false.)
    call this%functional%invalidate_cache()
    call this%direct_cost_sum_a%free()
    call this%direct_cost_sum_aa%free()
    call this%basis_moments%free()
    call this%values%reset()
    this%direct_cost_total = 0.0_rp
    this%has_direct_moments = .false.
    this%instance_name = ''
  end subroutine rom_objective_free

  function rom_objective_get_name(this) result(name)
    class(rom_objective_t), intent(in) :: this
    character(len=:), allocatable :: name
    name = trim(this%instance_name)
  end function rom_objective_get_name

  integer function rom_objective_get_log_size(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_log_size = 2
  end function rom_objective_get_log_size

  subroutine rom_objective_get_log_headers(this, headers)
    class(rom_objective_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    if (size(headers) > 0) headers(1) = trim(this%instance_name)
    if (size(headers) > 1) headers(2) = trim(this%instance_name)//'.weight'
  end subroutine rom_objective_get_log_headers

  subroutine rom_objective_get_log_values(this, values)
    class(rom_objective_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    if (size(values) > 0) values(1) = this%values%get(this%kind())
    if (size(values) > 1) values(2) = this%get_weight()
  end subroutine rom_objective_get_log_values

  logical function rom_objective_requires_scalar_state(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_requires_scalar_state = .false.
  end function rom_objective_requires_scalar_state

  logical function rom_scalar_requires_state(this)
    class(rom_scalar_mixing_objective_t), intent(in) :: this
    rom_scalar_requires_state = .true.
  end function rom_scalar_requires_state

  real(kind=rp) function rom_objective_get_weight(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_weight = this%functional%weight_value(this%kind())
  end function rom_objective_get_weight

  real(kind=rp) function rom_objective_get_window_start(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_window_start = &
         this%functional%window_start(this%kind())
  end function rom_objective_get_window_start

  subroutine rom_quadratic_evaluate_trajectory(this, states, time_start, time_end, &
       dt, n_steps, eddy_viscosity, enriched, running_gradient, terminal_gradient, &
       enriched_running_gradient, enriched_terminal_gradient, cost_sum_a, &
       cost_sum_aa, values)
    class(rom_quadratic_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, time_end, dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient, enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient, enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    call this%functional%evaluate_trajectory(states,time_start,time_end,dt,n_steps, &
         eddy_viscosity,enriched,running_gradient,terminal_gradient, &
         enriched_running_gradient,enriched_terminal_gradient,cost_sum_a, &
         cost_sum_aa,values)
  end subroutine rom_quadratic_evaluate_trajectory

  subroutine rom_quadratic_direct_density(this, basis, lift, cost_total, &
       cost_sum_a, cost_sum_aa, density)
    class(rom_quadratic_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
    if (this%has_direct_moments) then
       call this%functional%accumulate_direct_design_density(basis,lift, &
            this%direct_cost_total,this%direct_cost_sum_a, &
            this%direct_cost_sum_aa,density)
    else
       call this%functional%accumulate_direct_design_density(basis,lift, &
            cost_total,cost_sum_a,cost_sum_aa,density)
    end if
  end subroutine rom_quadratic_direct_density

  subroutine rom_quadratic_basis_cotangent(this, basis, lift, chi, &
       mode_value, mode_gradient, product, product_two)
    class(rom_quadratic_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product, product_two
    call this%functional%accumulate_adaptive_basis_cotangent(basis,lift,chi, &
         this%basis_moments%viscous_first,this%basis_moments%viscous_second, &
         this%basis_moments%brinkman_first,this%basis_moments%brinkman_second, &
         mode_value,mode_gradient,product,product_two)
  end subroutine rom_quadratic_basis_cotangent

  subroutine rom_objective_prepare_masks(this, weights, n)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    call this%functional%prepare_masks(weights,n)
  end subroutine rom_objective_prepare_masks

  subroutine rom_objective_free_masks(this)
    class(rom_objective_t), intent(inout) :: this
    call this%functional%free_masks()
  end subroutine rom_objective_free_masks

  subroutine rom_objective_invalidate_cache(this)
    class(rom_objective_t), intent(inout) :: this
    call this%functional%invalidate_cache()
  end subroutine rom_objective_invalidate_cache

  subroutine rom_objective_assemble_operators(this, operators, basis, weights, &
       lift, viscosity, constrained_enriched)
    class(rom_objective_t), intent(inout) :: this
    type(rom_operators_t), intent(inout) :: operators
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    call this%functional%assemble_operators(operators,basis,weights,lift, &
         viscosity,constrained_enriched)
  end subroutine rom_objective_assemble_operators

  subroutine rom_objective_assemble_brinkman(this, weights, mapped, basis, lift)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    call this%functional%assemble_brinkman(weights,mapped,basis,lift)
  end subroutine rom_objective_assemble_brinkman

  subroutine rom_objective_assemble_enriched_brinkman(this, weights, mapped, &
       basis, lift)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    call this%functional%assemble_enriched_brinkman(weights,mapped,basis,lift)
  end subroutine rom_objective_assemble_enriched_brinkman

  subroutine rom_objective_wrapper_free(this)
    class(rom_objective_wrapper_t), intent(inout) :: this
    if (allocated(this%objective)) then
       call this%objective%free()
       deallocate(this%objective)
    end if
  end subroutine rom_objective_wrapper_free

  subroutine rom_objective_list_configure(this, parameters, problem)
    class(rom_objective_list_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    class(problem_t), intent(in) :: problem
    type(objective_rom_definition_t), allocatable :: definitions(:)
    integer :: n_items, i

    if (.not. parameters%valid_path('optimization.objectives')) &
         call neko_error('rom_mma requires a supported objective')
    call parameters%info('optimization.objectives',n_children=n_items)
    if (problem%get_n_objectives() < n_items .or. &
         problem%get_n_objectives() > n_items+1) &
         call neko_error('ROM objective count differs from initialized objective list')
    allocate(definitions(n_items))
    do i = 1,n_items
       call problem%get_rom_objective_definition(i,definitions(i))
    end do
    call this%configure_definitions(definitions)
  end subroutine rom_objective_list_configure

  subroutine rom_objective_list_configure_definitions(this, definitions)
    class(rom_objective_list_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definitions(:)
    integer :: i, j
    logical :: duplicate_name
    character(len=24) :: suffix
    call this%free()
    if (size(definitions) < 1) &
         call neko_error('ROM objective list cannot be empty')
    allocate(this%items(size(definitions)))
    do i = 1,size(definitions)
       call rom_objective_factory(this%items(i)%objective,definitions(i))
       if (i > 1) then
          duplicate_name = .false.
          do j = 1,i-1
             if (trim(this%items(j)%objective%get_instance_name()) == &
                  trim(this%items(i)%objective%get_instance_name())) duplicate_name = .true.
          end do
          if (duplicate_name) then
             write(suffix,'(" [",I0,"]")') i
             this%items(i)%objective%instance_name = &
                  trim(this%items(i)%objective%instance_name)//trim(suffix)
          end if
       end if
    end do
  end subroutine rom_objective_list_configure_definitions

  !> Transfer ownership of an already constructed objective into the list.
  !! This is used by factories and allows focused/test objectives to use the
  !! same evaluation and sensitivity dispatch as CASE-created adapters.
  subroutine rom_objective_list_append(this, objective)
    class(rom_objective_list_t), intent(inout) :: this
    class(rom_objective_t), allocatable, intent(inout) :: objective
    type(rom_objective_wrapper_t), allocatable :: expanded(:)
    integer :: i, n
    character(len=24) :: suffix
    character(len=:), allocatable :: name

    if (.not. allocated(objective)) call neko_error( &
         'cannot append an unallocated ROM objective')
    n = 0
    if (allocated(this%items)) n = size(this%items)
    allocate(expanded(n+1))
    do i = 1,n
       call move_alloc(this%items(i)%objective,expanded(i)%objective)
    end do
    if (allocated(this%items)) deallocate(this%items)
    call move_alloc(expanded,this%items)
    call move_alloc(objective,this%items(n+1)%objective)
    if (len_trim(this%items(n+1)%objective%instance_name) == 0) &
         this%items(n+1)%objective%instance_name = &
         this%items(n+1)%objective%kind()
    do i = 1,n
       if (trim(this%items(i)%objective%get_instance_name()) /= &
            trim(this%items(n+1)%objective%get_instance_name())) cycle
       write(suffix,'(" [",I0,"]")') n+1
       this%items(n+1)%objective%instance_name = &
            trim(this%items(n+1)%objective%instance_name)//trim(suffix)
       exit
    end do
  end subroutine rom_objective_list_append

  subroutine rom_objective_list_free(this)
    class(rom_objective_list_t), intent(inout) :: this
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%free()
    end do
    deallocate(this%items)
  end subroutine rom_objective_list_free

  integer function rom_objective_list_size(this)
    class(rom_objective_list_t), intent(in) :: this
    rom_objective_list_size = 0
    if (allocated(this%items)) rom_objective_list_size = size(this%items)
  end function rom_objective_list_size

  integer function rom_objective_list_get_log_size(this)
    class(rom_objective_list_t), intent(in) :: this
    integer :: i
    rom_objective_list_get_log_size = 0
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       rom_objective_list_get_log_size = rom_objective_list_get_log_size+ &
            this%items(i)%objective%get_log_size()
    end do
  end function rom_objective_list_get_log_size

  subroutine rom_objective_list_get_log_headers(this, headers)
    class(rom_objective_list_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    integer :: i, first, last, n
    first = 1
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       n = this%items(i)%objective%get_log_size()
       last = first+n-1
       if (last > size(headers)) call neko_error( &
            'ROM objective log header storage is too small')
       call this%items(i)%objective%get_log_headers(headers(first:last))
       first = last+1
    end do
  end subroutine rom_objective_list_get_log_headers

  subroutine rom_objective_list_get_log_values(this, values)
    class(rom_objective_list_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    integer :: i, first, last, n
    first = 1
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       n = this%items(i)%objective%get_log_size()
       last = first+n-1
       if (last > size(values)) call neko_error( &
            'ROM objective log value storage is too small')
       call this%items(i)%objective%get_log_values(values(first:last))
       first = last+1
    end do
  end subroutine rom_objective_list_get_log_values

  logical function rom_objective_list_requires_scalar_state(this)
    class(rom_objective_list_t), intent(in) :: this
    integer :: i
    rom_objective_list_requires_scalar_state = .false.
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       rom_objective_list_requires_scalar_state = &
            rom_objective_list_requires_scalar_state .or. &
            this%items(i)%objective%requires_scalar_state()
    end do
  end function rom_objective_list_requires_scalar_state

  subroutine rom_objective_list_get_evaluation_result(this, values, weights)
    class(rom_objective_list_t), intent(in) :: this
    type(rom_objective_values_t), intent(out) :: values, weights
    integer :: i
    character(len=:), allocatable :: name
    call values%reset()
    call weights%reset()
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       name = this%items(i)%objective%get_instance_name()
       call values%add(name,this%items(i)%objective%values%get( &
            this%items(i)%objective%kind()))
       call weights%add(name,this%items(i)%objective%get_weight())
    end do
  end subroutine rom_objective_list_get_evaluation_result

  real(kind=rp) function rom_objective_list_weight(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_weight = this%items(index)%objective%get_weight()
  end function rom_objective_list_weight

  real(kind=rp) function rom_objective_list_value(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_value = this%items(index)%objective%values%get( &
         this%items(index)%objective%kind())
  end function rom_objective_list_value

  real(kind=rp) function rom_objective_list_domain(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_domain = this%items(index)%objective%functional%domain_value( &
         this%items(index)%objective%kind())
  end function rom_objective_list_domain

  integer function rom_objective_list_basis_workspace_arrays(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_basis_workspace_arrays = &
         this%items(index)%objective%basis_moments%allocated_arrays()
  end function rom_objective_list_basis_workspace_arrays

  real(kind=rp) function rom_objective_list_window_start(this, kind)
    class(rom_objective_list_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    integer :: i
    rom_objective_list_window_start = huge(0.0_rp)
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (trim(this%items(i)%objective%kind()) /= trim(kind)) cycle
       rom_objective_list_window_start = min(rom_objective_list_window_start, &
            this%items(i)%objective%get_window_start())
    end do
    if (rom_objective_list_window_start == huge(0.0_rp)) &
         rom_objective_list_window_start = 0.0_rp
  end function rom_objective_list_window_start

  real(kind=rp) function rom_objective_list_window_start_at(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_window_start_at = &
         this%items(index)%objective%get_window_start()
  end function rom_objective_list_window_start_at

  function rom_objective_list_instance_kind(this, index) result(kind)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    character(len=32) :: kind
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    kind = this%items(index)%objective%kind()
  end function rom_objective_list_instance_kind

  subroutine rom_objective_list_set_weight(this, index, weight)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: weight
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%functional%set_weight( &
         this%items(index)%objective%kind(),weight)
  end subroutine rom_objective_list_set_weight

  subroutine rom_objective_list_set_window(this, index, start_time, end_time)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: start_time, end_time
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%functional%configure_window( &
         this%items(index)%objective%kind(),start_time,end_time)
  end subroutine rom_objective_list_set_window

  subroutine rom_objective_list_set_prepared_mask(this, index, mask, domain)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    type(vector_t), intent(in) :: mask
    real(kind=rp), intent(in) :: domain
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%functional%set_prepared_mask( &
         this%items(index)%objective%kind(),mask,domain)
  end subroutine rom_objective_list_set_prepared_mask

  subroutine rom_objective_list_set_quadratic_terms(this, index, constant, &
       linear, quadratic)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: constant, linear(:), quadratic(:,:)
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%functional%set_quadratic_terms( &
         this%items(index)%objective%kind(),constant,linear,quadratic)
  end subroutine rom_objective_list_set_quadratic_terms

  subroutine rom_objective_list_configure_weights(this, viscous, brinkman, scalar)
    class(rom_objective_list_t), intent(inout) :: this
    real(kind=rp), intent(in) :: viscous, brinkman, scalar
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       select case (trim(this%items(i)%objective%kind()))
       case ('viscous_dissipation')
          call this%items(i)%objective%functional%set_weight( &
               'viscous_dissipation',viscous)
       case ('brinkman_dissipation')
          call this%items(i)%objective%functional%set_weight( &
               'brinkman_dissipation',brinkman)
       case ('scalar_mixing')
          call this%items(i)%objective%functional%set_weight('scalar_mixing',scalar)
       end select
    end do
  end subroutine rom_objective_list_configure_weights

  subroutine rom_objective_list_sync_weights(this, problem)
    class(rom_objective_list_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    type(objective_rom_definition_t) :: definition
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call problem%get_rom_objective_definition(i,definition)
       if (.not. definition%supported .or. &
            trim(definition%kind) /= trim(this%items(i)%objective%kind())) &
            call neko_error('native ROM objective order changed after initialization')
       call this%items(i)%objective%functional%set_weight( &
            definition%kind,definition%weight)
    end do
  end subroutine rom_objective_list_sync_weights

  logical function rom_objective_list_has_kind(this, kind)
    class(rom_objective_list_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    integer :: i
    rom_objective_list_has_kind = .false.
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (trim(this%items(i)%objective%kind()) == trim(kind)) &
            rom_objective_list_has_kind = .true.
    end do
  end function rom_objective_list_has_kind

  real(kind=rp) function rom_objective_list_weight_value(this, kind)
    class(rom_objective_list_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    integer :: i
    rom_objective_list_weight_value = 0.0_rp
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (trim(this%items(i)%objective%kind()) == trim(kind)) &
            rom_objective_list_weight_value = rom_objective_list_weight_value + &
            this%items(i)%objective%get_weight()
    end do
  end function rom_objective_list_weight_value

  real(kind=rp) function rom_objective_list_scalar_reference(this)
    class(rom_objective_list_t), intent(in) :: this
    integer :: i
    rom_objective_list_scalar_reference = 0.5_rp
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (trim(this%items(i)%objective%kind()) == 'scalar_mixing') then
          rom_objective_list_scalar_reference = &
               this%items(i)%objective%functional%scalar_reference()
          return
       end if
    end do
  end function rom_objective_list_scalar_reference

  real(kind=rp) function rom_objective_list_domain_value(this, kind)
    class(rom_objective_list_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    integer :: i
    rom_objective_list_domain_value = 0.0_rp
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       if (trim(this%items(i)%objective%kind()) == trim(kind)) &
            rom_objective_list_domain_value = rom_objective_list_domain_value + &
            this%items(i)%objective%functional%domain_value(kind)
    end do
  end function rom_objective_list_domain_value

  subroutine rom_objective_list_fit_window(this, time_start, time_end, &
       fit_start, fit_end)
    class(rom_objective_list_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_start, time_end
    real(kind=rp), intent(out) :: fit_start, fit_end
    real(kind=rp) :: item_start, item_end
    integer :: i
    fit_start = time_end
    fit_end = time_start
    if (allocated(this%items)) then
       do i = 1,size(this%items)
          call this%items(i)%objective%functional%fit_window( &
               time_start,time_end,item_start,item_end)
          fit_start = min(fit_start,item_start)
          fit_end = max(fit_end,item_end)
       end do
    end if
    if (fit_end <= fit_start) then
       fit_start = time_start
       fit_end = time_end
    end if
  end subroutine rom_objective_list_fit_window

  real(kind=rp) function rom_objective_list_scalar_cache_hit(this)
    class(rom_objective_list_t), intent(in) :: this
    integer :: i, n
    rom_objective_list_scalar_cache_hit = 0.0_rp
    if (.not. allocated(this%items)) return
    n = 0
    do i = 1,size(this%items)
       if (.not. this%items(i)%objective%functional%includes_scalar_mixing()) cycle
       rom_objective_list_scalar_cache_hit = rom_objective_list_scalar_cache_hit + &
            this%items(i)%objective%functional%get_scalar_cache_hit()
       n = n+1
    end do
    if (n > 0) rom_objective_list_scalar_cache_hit = &
         rom_objective_list_scalar_cache_hit/real(n,rp)
  end function rom_objective_list_scalar_cache_hit

  subroutine rom_objective_list_reset_scalar_cache_hit(this)
    class(rom_objective_list_t), intent(inout) :: this
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%functional%reset_scalar_cache_hit()
    end do
  end subroutine rom_objective_list_reset_scalar_cache_hit

  subroutine rom_objective_list_invalidate_cache(this)
    class(rom_objective_list_t), intent(inout) :: this
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%invalidate_cache()
    end do
  end subroutine rom_objective_list_invalidate_cache

  subroutine rom_objective_list_prepare_masks(this, weights, n)
    class(rom_objective_list_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%prepare_masks(weights,n)
    end do
  end subroutine rom_objective_list_prepare_masks

  subroutine rom_objective_list_free_masks(this)
    class(rom_objective_list_t), intent(inout) :: this
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%free_masks()
    end do
  end subroutine rom_objective_list_free_masks

  subroutine rom_objective_list_assemble_operators(this, operators, basis, &
       weights, lift, viscosity, constrained_enriched)
    class(rom_objective_list_t), intent(inout) :: this
    type(rom_operators_t), intent(inout) :: operators
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%assemble_operators( &
            operators,basis,weights,lift,viscosity,constrained_enriched)
    end do
  end subroutine rom_objective_list_assemble_operators

  subroutine rom_objective_list_assemble_brinkman(this, weights, mapped, basis, lift)
    class(rom_objective_list_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%assemble_brinkman( &
            weights,mapped,basis,lift)
    end do
  end subroutine rom_objective_list_assemble_brinkman

  subroutine rom_objective_list_assemble_enriched_brinkman(this, weights, &
       mapped, basis, lift)
    class(rom_objective_list_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%assemble_enriched_brinkman( &
            weights,mapped,basis,lift)
    end do
  end subroutine rom_objective_list_assemble_enriched_brinkman

  subroutine rom_objective_list_evaluate_trajectory(this, states, time_start, &
       time_end, dt, n_steps, eddy_viscosity, enriched, running_gradient, &
       terminal_gradient, enriched_running_gradient, enriched_terminal_gradient, &
       cost_sum_a, cost_sum_aa, values)
    class(rom_objective_list_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, time_end, dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient, enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient, enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    type(matrix_t) :: item_running, item_enriched_running, item_cost_aa
    type(vector_t) :: item_terminal, item_enriched_terminal, item_cost_a
    type(rom_objective_values_t) :: item_values
    integer :: i, j

    call values%reset()
    running_gradient%x = 0.0_rp
    terminal_gradient%x = 0.0_rp
    cost_sum_a%x = 0.0_rp
    cost_sum_aa%x = 0.0_rp
    if (enriched) then
       enriched_running_gradient%x = 0.0_rp
       enriched_terminal_gradient%x = 0.0_rp
    end if
    call item_running%init(running_gradient%get_nrows(),running_gradient%get_ncols())
    call item_terminal%init(terminal_gradient%size())
    call item_cost_a%init(cost_sum_a%size())
    call item_cost_aa%init(cost_sum_aa%get_nrows(),cost_sum_aa%get_ncols())
    if (enriched) then
       call item_enriched_running%init(enriched_running_gradient%get_nrows(), &
            enriched_running_gradient%get_ncols())
       call item_enriched_terminal%init(enriched_terminal_gradient%size())
    end if
    if (allocated(this%items)) then
       do i = 1,size(this%items)
          item_running%x = 0.0_rp
          item_terminal%x = 0.0_rp
          item_cost_a%x = 0.0_rp
          item_cost_aa%x = 0.0_rp
          if (enriched) then
             item_enriched_running%x = 0.0_rp
             item_enriched_terminal%x = 0.0_rp
          end if
          call this%items(i)%objective%evaluate_trajectory( &
               states,time_start,time_end,dt,n_steps,eddy_viscosity,enriched, &
               item_running,item_terminal,item_enriched_running, &
               item_enriched_terminal,item_cost_a,item_cost_aa,item_values)
          values%objective = values%objective+item_values%objective
          values%cost_total = values%cost_total+item_values%cost_total
          if (allocated(item_values%names)) then
             do j = 1,size(item_values%names)
                call values%add(trim(item_values%names(j)),item_values%values(j))
             end do
          end if
          running_gradient%x = running_gradient%x+item_running%x
          terminal_gradient%x = terminal_gradient%x+item_terminal%x
          cost_sum_a%x = cost_sum_a%x+item_cost_a%x
          cost_sum_aa%x = cost_sum_aa%x+item_cost_aa%x
          if (enriched) then
             enriched_running_gradient%x = enriched_running_gradient%x+ &
                  item_enriched_running%x
             enriched_terminal_gradient%x = enriched_terminal_gradient%x+ &
                  item_enriched_terminal%x
          end if
          this%items(i)%objective%direct_cost_total = item_values%cost_total
          this%items(i)%objective%has_direct_moments = .true.
          if (this%items(i)%objective%direct_cost_sum_a%size() /= item_cost_a%size()) &
               call this%items(i)%objective%direct_cost_sum_a%init(item_cost_a%size())
          if (this%items(i)%objective%direct_cost_sum_aa%get_nrows() /= &
               item_cost_aa%get_nrows() .or. &
               this%items(i)%objective%direct_cost_sum_aa%get_ncols() /= &
               item_cost_aa%get_ncols()) call this%items(i)%objective% &
               direct_cost_sum_aa%init(item_cost_aa%get_nrows(),item_cost_aa%get_ncols())
          this%items(i)%objective%direct_cost_sum_a%x = item_cost_a%x
          this%items(i)%objective%direct_cost_sum_aa%x = item_cost_aa%x
          this%items(i)%objective%values = item_values
       end do
    end if
    call item_running%free()
    call item_terminal%free()
    call item_enriched_running%free()
    call item_enriched_terminal%free()
    call item_cost_a%free()
    call item_cost_aa%free()
  end subroutine rom_objective_list_evaluate_trajectory

  subroutine rom_objective_list_prepare_basis_cotangents(this, states, time_start, &
       dt, n_steps, viscosity)
    class(rom_objective_list_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, dt
    real(kind=rp), intent(in) :: viscosity
    integer, intent(in) :: n_steps
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%functional%pullback_moments(states, &
            time_start,dt,n_steps, &
            this%items(i)%objective%functional%domain_value('viscous_dissipation'), &
            this%items(i)%objective%functional%domain_value('brinkman_dissipation'), &
            viscosity,this%items(i)%objective%basis_moments)
    end do
  end subroutine rom_objective_list_prepare_basis_cotangents

  subroutine rom_objective_list_accumulate_direct_density(this, basis, lift, &
       cost_total, cost_sum_a, cost_sum_aa, density)
    class(rom_objective_list_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%accumulate_direct_density( &
            basis,lift,cost_total,cost_sum_a,cost_sum_aa,density)
    end do
  end subroutine rom_objective_list_accumulate_direct_density

  subroutine rom_objective_list_accumulate_basis_cotangent(this, basis, lift, &
       chi, mode_value, mode_gradient, product, product_two)
    class(rom_objective_list_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product, product_two
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%accumulate_basis_cotangent( &
            basis,lift,chi,mode_value,mode_gradient,product,product_two)
    end do
  end subroutine rom_objective_list_accumulate_basis_cotangent

  function rom_viscous_kind(this) result(kind)
    class(rom_viscous_objective_t), intent(in) :: this
    character(len=32) :: kind
    kind = 'viscous_dissipation'
  end function rom_viscous_kind

  function rom_brinkman_kind(this) result(kind)
    class(rom_brinkman_objective_t), intent(in) :: this
    character(len=32) :: kind
    kind = 'brinkman_dissipation'
  end function rom_brinkman_kind

  function rom_scalar_mixing_kind(this) result(kind)
    class(rom_scalar_mixing_objective_t), intent(in) :: this
    character(len=32) :: kind
    kind = 'scalar_mixing'
  end function rom_scalar_mixing_kind

end module rom_objective_list
