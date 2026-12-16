!> Owner of independent polymorphic reduced functional instances.
module rom_objective_list
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use problem, only: problem_t
  use objective, only: objective_rom_definition_t
  use rom_objectives, only: rom_objective_values_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t
  use utils, only: neko_error
  use rom_objective_components, only: rom_objective_t
  use rom_objective_factory, only: rom_create_objective
  implicit none
  private
  public :: rom_objective_t, rom_objective_wrapper_t, rom_objective_list_t

  type :: rom_objective_wrapper_t
     class(rom_objective_t), allocatable :: objective
   contains
     procedure :: free => rom_objective_wrapper_free
  end type rom_objective_wrapper_t

  type :: rom_objective_list_t
     private
     type(rom_objective_wrapper_t), allocatable :: items(:)
     ! Maps every initialized FOM objective position to its ROM adapter, or
     ! zero for an auxiliary FOM functional omitted from items.
     integer, allocatable :: fom_adapter_indices(:)
     integer :: fom_objective_count = -1
   contains
     procedure :: configure => rom_objective_list_configure
     procedure :: configure_definitions => rom_objective_list_configure_definitions
     procedure :: append => rom_objective_list_append
     procedure :: free => rom_objective_list_free
     procedure :: size => rom_objective_list_size
     procedure :: get_log_size => rom_objective_list_get_log_size
     procedure :: get_log_headers => rom_objective_list_get_log_headers
     procedure :: get_log_values => rom_objective_list_get_log_values
     procedure :: validate_fom_log => rom_objective_list_validate_fom_log
     procedure :: requires_scalar_state => rom_objective_list_requires_scalar_state
     procedure :: get_evaluation_result => rom_objective_list_get_evaluation_result
     procedure :: weight => rom_objective_list_weight
     procedure :: value => rom_objective_list_value
     procedure :: basis_cotangent_workspace_arrays => &
          rom_objective_list_basis_workspace_arrays
     procedure :: domain => rom_objective_list_domain
     procedure :: window_start_at => rom_objective_list_window_start_at
     procedure :: instance_kind => rom_objective_list_instance_kind
     procedure :: matches_definition => rom_objective_list_matches_definition
     procedure :: set_weight => rom_objective_list_set_weight
     procedure :: set_window => rom_objective_list_set_window
     procedure :: set_prepared_mask => rom_objective_list_set_prepared_mask
     procedure :: set_quadratic_terms => rom_objective_list_set_quadratic_terms
     procedure :: sync_weights => rom_objective_list_sync_weights
     procedure :: fit_window => rom_objective_list_fit_window
     procedure :: get_scalar_cache_hit => rom_objective_list_scalar_cache_hit
     procedure :: reset_scalar_cache_hit => rom_objective_list_reset_scalar_cache_hit
     procedure :: invalidate_cache => rom_objective_list_invalidate_cache
     procedure :: prepare_masks => rom_objective_list_prepare_masks
     procedure :: free_masks => rom_objective_list_free_masks
     procedure :: assemble_reduced => rom_objective_list_assemble_reduced
     procedure :: assemble_design_dependent => &
          rom_objective_list_assemble_design_dependent
     procedure :: evaluate_trajectory => rom_objective_list_evaluate_trajectory
     procedure :: prepare_basis_cotangents => rom_objective_list_prepare_basis_cotangents
     procedure :: accumulate_direct_design_density => &
          rom_objective_list_accumulate_direct_density
     procedure :: accumulate_adaptive_basis_cotangent => &
          rom_objective_list_accumulate_basis_cotangent
  end type rom_objective_list_t


contains

  !> Ensure that this adapter list emits the authoritative FOM objective
  !! fields in the same order. The optimizer can then treat functional logs as
  !! an ordered numeric vector without parsing objective metadata.
  subroutine rom_objective_list_validate_fom_log(this, problem)
    class(rom_objective_list_t), intent(in) :: this
    class(problem_t), intent(in) :: problem
    character(len=256), allocatable :: rom_headers(:)
    character(len=:), allocatable :: fom_header
    character(len=256) :: fom_name
    integer :: i, first, comma, n

    allocate(rom_headers(this%get_log_size()))
    call this%get_log_headers(rom_headers)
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
    deallocate(rom_headers)
  end subroutine rom_objective_list_validate_fom_log

  subroutine rom_objective_wrapper_free(this)
    class(rom_objective_wrapper_t), intent(inout) :: this
    if (allocated(this%objective)) then
       call this%objective%free()
       deallocate(this%objective)
    end if
  end subroutine rom_objective_wrapper_free

  subroutine rom_objective_list_configure(this, problem)
    class(rom_objective_list_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    type(objective_rom_definition_t), allocatable :: definitions(:)
    type(objective_rom_definition_t) :: definition
    integer, allocatable :: fom_adapter_indices(:)
    integer :: n_objectives, n_adapters, i, adapter_index

    n_objectives = problem%get_n_objectives()
    n_adapters = 0
    do i = 1,n_objectives
       call problem%get_rom_objective_definition(i,definition)
       if (definition%auxiliary) cycle
       if (.not. definition%supported) call neko_error( &
            'FOM objective has no ROM adapter: '//trim(definition%name))
       n_adapters = n_adapters+1
    end do
    if (n_adapters < 1) &
         call neko_error('rom_mma requires an initialized supported objective')
    allocate(definitions(n_adapters))
    allocate(fom_adapter_indices(n_objectives))
    fom_adapter_indices = 0
    adapter_index = 0
    do i = 1,n_objectives
       call problem%get_rom_objective_definition(i,definition)
       if (definition%auxiliary) cycle
       adapter_index = adapter_index+1
       definitions(adapter_index) = definition
       fom_adapter_indices(i) = adapter_index
    end do
    call this%configure_definitions(definitions)
    ! configure_definitions calls free(), so install the provenance map only
    ! after the polymorphic adapter instances have been replaced.
    call move_alloc(fom_adapter_indices,this%fom_adapter_indices)
    this%fom_objective_count = n_objectives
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
       call rom_create_objective(this%items(i)%objective,definitions(i))
       if (i > 1) then
          duplicate_name = .false.
          do j = 1,i-1
             if (trim(this%items(j)%objective%get_instance_name()) == &
                  trim(this%items(i)%objective%get_instance_name())) duplicate_name = .true.
          end do
          if (duplicate_name) then
             write(suffix,'(" [",I0,"]")') i
             call this%items(i)%objective%append_instance_suffix(suffix)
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
    if (allocated(this%fom_adapter_indices)) deallocate(this%fom_adapter_indices)
    this%fom_objective_count = -1
    call move_alloc(objective,this%items(n+1)%objective)
    if (len_trim(this%items(n+1)%objective%get_instance_name()) == 0) &
         call this%items(n+1)%objective%set_instance_name( &
         this%items(n+1)%objective%kind())
    do i = 1,n
       if (trim(this%items(i)%objective%get_instance_name()) /= &
            trim(this%items(n+1)%objective%get_instance_name())) cycle
       write(suffix,'(" [",I0,"]")') n+1
       call this%items(n+1)%objective%append_instance_suffix(suffix)
       exit
    end do
  end subroutine rom_objective_list_append

  subroutine rom_objective_list_free(this)
    class(rom_objective_list_t), intent(inout) :: this
    integer :: i
    if (allocated(this%items)) then
       do i = 1,size(this%items)
          call this%items(i)%free()
       end do
       deallocate(this%items)
    end if
    if (allocated(this%fom_adapter_indices)) deallocate(this%fom_adapter_indices)
    this%fom_objective_count = -1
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
       call values%add(name,this%items(i)%objective%get_value())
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
    rom_objective_list_value = this%items(index)%objective%get_value()
  end function rom_objective_list_value

  real(kind=rp) function rom_objective_list_domain(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_domain = this%items(index)%objective%get_domain()
  end function rom_objective_list_domain

  integer function rom_objective_list_basis_workspace_arrays(this, index)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    rom_objective_list_basis_workspace_arrays = &
         this%items(index)%objective%basis_workspace_arrays()
  end function rom_objective_list_basis_workspace_arrays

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

  logical function rom_objective_list_matches_definition(this, index, definition)
    class(rom_objective_list_t), intent(in) :: this
    integer, intent(in) :: index
    type(objective_rom_definition_t), intent(in) :: definition
    if (.not. allocated(this%items)) call neko_error( &
         'ROM objective identity requested from an unallocated list')
    if (index < 1 .or. index > size(this%items)) call neko_error( &
         'ROM objective identity index is out of range')
    rom_objective_list_matches_definition = &
         this%items(index)%objective%matches_definition(definition)
  end function rom_objective_list_matches_definition

  subroutine rom_objective_list_set_weight(this, index, weight)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: weight
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%set_weight(weight)
  end subroutine rom_objective_list_set_weight

  subroutine rom_objective_list_set_window(this, index, start_time, end_time)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: start_time, end_time
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%set_window(start_time,end_time)
  end subroutine rom_objective_list_set_window

  subroutine rom_objective_list_set_prepared_mask(this, index, mask, domain)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    type(vector_t), intent(in) :: mask
    real(kind=rp), intent(in) :: domain
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%set_prepared_mask(mask,domain)
  end subroutine rom_objective_list_set_prepared_mask

  subroutine rom_objective_list_set_quadratic_terms(this, index, constant, &
       linear, quadratic)
    class(rom_objective_list_t), intent(inout) :: this
    integer, intent(in) :: index
    real(kind=rp), intent(in) :: constant, linear(:), quadratic(:,:)
    if (.not. allocated(this%items)) call neko_error('invalid ROM objective index')
    if (index < 1 .or. index > size(this%items)) &
         call neko_error('invalid ROM objective index')
    call this%items(index)%objective%set_quadratic_terms( &
         constant,linear,quadratic)
  end subroutine rom_objective_list_set_quadratic_terms



  subroutine rom_objective_list_sync_weights(this, problem)
    class(rom_objective_list_t), intent(inout) :: this
    class(problem_t), intent(in) :: problem
    type(objective_rom_definition_t) :: definition
    integer :: i, fom_index, adapter_index
    logical :: found_adapter
    if (.not. allocated(this%items)) return
    if (allocated(this%fom_adapter_indices)) then
       if (size(this%fom_adapter_indices) /= problem%get_n_objectives() .or. &
            this%fom_objective_count /= problem%get_n_objectives()) &
            call neko_error('native ROM objective list changed after initialization')
       do fom_index = 1,this%fom_objective_count
          call problem%get_rom_objective_definition(fom_index,definition)
          adapter_index = this%fom_adapter_indices(fom_index)
          if (adapter_index == 0) then
             if (.not. definition%auxiliary) call neko_error( &
                  'native ROM objective list grew after initialization')
             cycle
          end if
          if (adapter_index < 1 .or. adapter_index > size(this%items)) &
               call neko_error('native ROM objective mapping is invalid')
          if (definition%auxiliary .or. &
               .not. this%items(adapter_index)%objective%matches_definition(definition)) &
               call neko_error('native ROM objective identity/order changed after initialization')
          call this%items(adapter_index)%objective%set_weight(definition%weight)
       end do
       return
    end if
    fom_index = 0
    do i = 1,size(this%items)
       ! The ROM list intentionally omits auxiliary FOM functionals. Walk the
       ! authoritative list with the same filter used during configure(), so
       ! continuation updates remain aligned when those functionals are
       ! interleaved with ROM-supported objectives.
       found_adapter = .false.
       do while (fom_index < problem%get_n_objectives())
          fom_index = fom_index+1
          call problem%get_rom_objective_definition(fom_index,definition)
          if (.not. definition%auxiliary) then
             found_adapter = .true.
             exit
          end if
       end do
       if (.not. found_adapter) call neko_error( &
            'native ROM objective list became shorter after initialization')
       if (.not. this%items(i)%objective%matches_definition(definition)) &
            call neko_error('native ROM objective identity/order changed after initialization')
       call this%items(i)%objective%set_weight(definition%weight)
    end do
    do while (fom_index < problem%get_n_objectives())
       fom_index = fom_index+1
       call problem%get_rom_objective_definition(fom_index,definition)
       if (.not. definition%auxiliary) call neko_error( &
            'native ROM objective list grew after initialization')
    end do
  end subroutine rom_objective_list_sync_weights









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
          call this%items(i)%objective%fit_window( &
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
       if (.not. this%items(i)%objective%requires_scalar_state()) cycle
       rom_objective_list_scalar_cache_hit = rom_objective_list_scalar_cache_hit + &
            this%items(i)%objective%get_scalar_cache_hit()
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
       call this%items(i)%objective%reset_scalar_cache_hit()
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

  subroutine rom_objective_list_assemble_reduced(this, basis, &
       weights, lift, viscosity, constrained_enriched)
    class(rom_objective_list_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%assemble_reduced( &
            basis,weights,lift,viscosity,constrained_enriched)
    end do
  end subroutine rom_objective_list_assemble_reduced

  subroutine rom_objective_list_assemble_design_dependent(this, weights, &
       mapped, basis, lift, enriched)
    class(rom_objective_list_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    logical, intent(in) :: enriched
    integer :: i
    if (.not. allocated(this%items)) return
    do i = 1,size(this%items)
       call this%items(i)%objective%assemble_design_dependent( &
            weights,mapped,basis,lift,enriched)
    end do
  end subroutine rom_objective_list_assemble_design_dependent

  subroutine rom_objective_list_evaluate_trajectory(this, states, time_start, &
       time_end, dt, n_steps, eddy_viscosity, enriched, running_gradient, &
       terminal_gradient, enriched_running_gradient, enriched_terminal_gradient, &
       cost_sum_a, cost_sum_aa, values, record_values)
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
    logical, intent(in), optional :: record_values
    type(matrix_t) :: item_running, item_enriched_running, item_cost_aa
    type(vector_t) :: item_terminal, item_enriched_terminal, item_cost_a
    type(rom_objective_values_t) :: item_values
    integer :: i, j
    logical :: retain_values

    retain_values = .true.
    if (present(record_values)) retain_values = record_values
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
          if (retain_values) call this%items(i)%objective%record_evaluation( &
               item_values,item_cost_a,item_cost_aa)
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
       call this%items(i)%objective%prepare_basis_cotangents( &
            states,time_start,dt,n_steps,viscosity)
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


end module rom_objective_list
