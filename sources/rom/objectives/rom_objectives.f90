!> Native-GLL algebra for the supported reduced objectives.
!!
!! Pointwise data use vector_t and all pointwise products/contractions go
!! through vector_math.  The reduced quadratic forms use matrix_t/vector_t.
module rom_objectives
  use num_types, only: rp, i8
  use vector, only: vector_t
  use matrix, only: matrix_t
  use vector_math, only: vector_col3, vector_add2s2, vector_vdot3, vector_cmult, &
       vector_cadd, vector_copy, vector_glsc2, vector_glsc3, vector_cmult2, &
       vector_add2
  use device, only: HOST_TO_DEVICE, DEVICE_TO_HOST
  use device_math, only: device_copy
  use neko_config, only: NEKO_BCKND_DEVICE
  use point_zone, only: point_zone_t
  use point_zone_registry, only: neko_point_zone_registry
  use rom_assembly, only: rom_glsc2_assembly_contribution, rom_glsc3_assembly_contribution, rom_reduce_buffer
  use scratch_registry, only: neko_scratch_registry
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_extract_item
  use design, only: design_t
  use brinkman_design, only: brinkman_design_t
  use volume_constraint, only: volume_constraint_inequality_value, &
       volume_constraint_density_sign, volume_constraint_read_parameters
  use objective, only: objective_rom_definition_t
  use base_functional, only: functional_window_contains, functional_window_measure
  use rom_operators, only: rom_operators_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t
  use utils, only: neko_error
  implicit none
  private

  public :: rom_assemble_viscous_quadratic
  public :: rom_assemble_viscous_terms
  public :: rom_assemble_viscous_cross_terms
  public :: rom_assemble_scalar_mixing_terms
  public :: rom_assemble_scalar_mixing_cross_terms
  public :: rom_assemble_brinkman_objective
  public :: rom_assemble_brinkman_objective_cross
  public :: rom_quadratic_value
  public :: rom_quadratic_gradient
  public :: rom_objective_time_weight
  public :: rom_brinkman_density
  public :: rom_volume_constraint_t
  public :: rom_objective_config_t
  public :: rom_objective_values_t
  public :: rom_objective_pullback_moments_t

  !> Integrated objective values and the Brinkman trajectory moments.
  type :: rom_objective_values_t
     real(kind=rp) :: objective = 0.0_rp
     real(kind=rp) :: cost_total = 0.0_rp
     character(len=80), allocatable :: names(:)
     real(kind=rp), allocatable :: values(:)
   contains
     procedure :: add => rom_objective_values_add
     procedure :: get => rom_objective_values_get
     procedure :: reset => rom_objective_values_reset
  end type rom_objective_values_t

  !> Reduced first and second moments for objective design pullbacks.
  type :: rom_objective_pullback_moments_t
     real(kind=rp), allocatable :: viscous_first(:), viscous_second(:,:)
     real(kind=rp), allocatable :: brinkman_first(:), brinkman_second(:,:)
   contains
     procedure, public :: prepare => rom_objective_pullback_moments_prepare
     procedure, public :: free => rom_objective_pullback_moments_free
     procedure, public :: allocated_arrays => &
          rom_objective_pullback_moments_allocated_arrays
  end type rom_objective_pullback_moments_t

  !> Supported ROM objective switches and their native-space windows.
  type :: rom_objective_config_t
     logical, private :: has_viscous = .false.
     logical, private :: has_brinkman = .false.
     logical, private :: has_scalar_mixing = .false.
     real(kind=rp), private :: viscous_weight = 0.0_rp, brinkman_weight = 0.0_rp
     real(kind=rp), private :: scalar_mixing_weight = 0.0_rp
     real(kind=rp), private :: viscous_start = 0.0_rp, viscous_end = huge(0.0_rp)
     real(kind=rp), private :: brinkman_start = 0.0_rp, brinkman_end = huge(0.0_rp)
     real(kind=rp), private :: scalar_mixing_start = 0.0_rp, scalar_mixing_end = huge(0.0_rp)
     character(len=80), private :: viscous_mask_name = '', brinkman_mask_name = ''
     character(len=80), private :: scalar_mixing_mask_name = ''
     real(kind=rp), private :: scalar_reference_value = 0.5_rp
     type(vector_t), private :: viscous_mask, brinkman_mask, scalar_mixing_mask
     real(kind=rp), private :: viscous_domain = 0.0_rp, brinkman_domain = 0.0_rp
     real(kind=rp), private :: scalar_mixing_domain = 0.0_rp
     ! Reduced functional coefficients are owned by their functional owner,
     ! never by the governing-equation operator container.
     type(vector_t), private :: viscous_constant, viscous_linear
     type(matrix_t), private :: viscous_quadratic
     type(vector_t), private :: scalar_mixing_constant, scalar_mixing_linear
     type(matrix_t), private :: scalar_mixing_quadratic
     type(vector_t), private :: enriched_viscous_linear
     type(matrix_t), private :: enriched_viscous_cross
     type(vector_t), private :: enriched_scalar_mixing_linear
     type(matrix_t), private :: enriched_scalar_mixing_cross
     ! Design-dependent Brinkman functional coefficients belong to this
     ! objective owner; only governing Brinkman operators live in operators.
     type(matrix_t), private :: brinkman_quadratic, enriched_brinkman_cross
     type(vector_t), private :: brinkman_linear, enriched_brinkman_linear
     real(kind=rp), private :: brinkman_constant = 0.0_rp
     logical, private :: scalar_cache_valid = .false.
     integer, private :: scalar_cache_forward_rank = 0, scalar_cache_test_rank = 0
     integer(i8), private :: scalar_cache_basis_value_revision = -1_i8
     integer(i8), private :: scalar_cache_basis_storage_revision = -1_i8
     integer(i8), private :: scalar_cache_lift_revision = -1_i8
     real(kind=rp), private :: scalar_cache_hit = 0.0_rp
   contains
     procedure :: configure_from_definition => &
          rom_objective_configure_from_definition
     procedure :: set_weight => rom_objective_set_weight
     procedure, public :: configure_presence => rom_objective_configure_presence
     procedure, public :: configure_weights => rom_objective_configure_weights
     procedure, public :: configure_window => rom_objective_configure_window
     procedure, public :: weight_value => rom_objective_weight_value
     procedure, public :: scalar_reference => rom_objective_scalar_reference
     procedure, public :: window_start => rom_objective_window_start
     procedure, public :: set_prepared_mask => rom_objective_set_prepared_mask
     procedure, public :: apply_viscous_mask => rom_objective_apply_viscous_mask
     procedure, public :: apply_brinkman_mask => rom_objective_apply_brinkman_mask
     procedure, public :: mask_size => rom_objective_mask_size
     procedure, public :: domain_value => rom_objective_domain_value
     procedure, public :: fit_window => rom_objective_fit_window
     procedure, public :: includes_viscous => rom_objective_includes_viscous
     procedure, public :: includes_brinkman => rom_objective_includes_brinkman
     procedure, public :: includes_scalar_mixing => rom_objective_includes_scalar_mixing
     procedure :: prepare_masks => rom_objective_prepare_masks
     procedure :: free_masks => rom_objective_free_masks
     procedure :: prepare_reduced_data => rom_objective_prepare_reduced_data
     procedure :: set_quadratic_terms => rom_objective_set_quadratic_terms
     procedure :: get_quadratic_terms => rom_objective_get_quadratic_terms
     procedure :: evaluate_trajectory => rom_objective_evaluate_trajectory
     procedure :: pullback_moments => rom_objective_pullback_moments
     procedure :: assemble_operators => rom_objective_assemble_operators
     procedure :: assemble_brinkman => rom_objective_assemble_brinkman
     procedure :: assemble_enriched_brinkman => &
          rom_objective_assemble_enriched_brinkman
     procedure :: invalidate_cache => rom_objective_invalidate_cache
     procedure :: can_reuse_scalar => rom_objective_can_reuse_scalar
     procedure :: retain_scalar_cache => rom_objective_retain_scalar_cache
     procedure :: record_scalar_cache_hit => rom_objective_record_scalar_cache_hit
     procedure :: get_scalar_cache_hit => rom_objective_get_scalar_cache_hit
     procedure :: reset_scalar_cache_hit => rom_objective_reset_scalar_cache_hit
     procedure :: accumulate_direct_design_density => &
          rom_objective_accumulate_direct_design_density
     procedure :: accumulate_adaptive_basis_cotangent => &
          rom_objective_accumulate_adaptive_basis_cotangent
  end type rom_objective_config_t

  !> Supported unmapped design-volume constraint definition and algebra.
  type :: rom_volume_constraint_t
     character(len=80), private :: mask_name = ''
     logical, private :: enabled = .false.
     logical, private :: is_max = .false.
     real(kind=rp), private :: limit = 0.0_rp
     type(vector_t), private :: mask
     real(kind=rp), private :: domain = 0.0_rp
   contains
     procedure :: configure => rom_volume_constraint_configure
     procedure :: configure_policy => rom_volume_constraint_configure_policy
     procedure :: is_enabled => rom_volume_constraint_is_enabled
     procedure :: is_maximum => rom_volume_constraint_is_maximum
     procedure :: limit_value => rom_volume_constraint_limit_value
     procedure :: prepare_mask => rom_volume_constraint_prepare_mask
     procedure :: set_prepared_mask => rom_volume_constraint_set_prepared_mask
     procedure :: domain_measure => rom_volume_constraint_domain_measure
     procedure :: free_mask => rom_volume_constraint_free_mask
     procedure :: value => rom_volume_constraint_value
     procedure :: evaluate => rom_volume_constraint_evaluate
     procedure :: evaluate_design => rom_volume_constraint_evaluate_design
     procedure :: gradient_sign => rom_volume_constraint_gradient_sign
     procedure :: gradient_scale => rom_volume_constraint_gradient_scale
     procedure :: write_gradient => rom_volume_constraint_write_gradient
     procedure :: write_gradient_array => rom_volume_constraint_write_gradient_array
  end type rom_volume_constraint_t

contains

  subroutine rom_objective_values_add(this, name, value)
    class(rom_objective_values_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    real(kind=rp), intent(in) :: value
    character(len=80), allocatable :: names(:)
    real(kind=rp), allocatable :: values(:)
    integer :: i, n
    if (allocated(this%names)) then
       do i = 1, size(this%names)
          if (trim(this%names(i)) == trim(name)) then
             this%values(i) = this%values(i)+value
             return
          end if
       end do
       n = size(this%names)
    else
       n = 0
    end if
    allocate(names(n+1),values(n+1))
    if (n > 0) then
       names(1:n) = this%names
       values(1:n) = this%values
    end if
    names(n+1) = name
    values(n+1) = value
    call move_alloc(names,this%names)
    call move_alloc(values,this%values)
  end subroutine rom_objective_values_add

  real(kind=rp) function rom_objective_values_get(this, name) result(value)
    class(rom_objective_values_t), intent(in) :: this
    character(len=*), intent(in) :: name
    integer :: i
    value = 0.0_rp
    if (.not. allocated(this%names)) return
    do i = 1, size(this%names)
       if (trim(this%names(i)) == trim(name)) then
          value = this%values(i)
          return
       end if
    end do
  end function rom_objective_values_get

  subroutine rom_objective_values_reset(this)
    class(rom_objective_values_t), intent(inout) :: this
    this%objective = 0.0_rp
    this%cost_total = 0.0_rp
    if (allocated(this%names)) deallocate(this%names)
    if (allocated(this%values)) deallocate(this%values)
  end subroutine rom_objective_values_reset

  !> Update the three objective coefficients as one owned configuration value.
  !! This operation is also useful to isolate weighted contributions in tests.
  subroutine rom_objective_configure_weights(this, viscous, brinkman, scalar_mixing)
    class(rom_objective_config_t), intent(inout) :: this
    real(kind=rp), intent(in) :: viscous, brinkman, scalar_mixing
    this%viscous_weight = viscous
    this%brinkman_weight = brinkman
    this%scalar_mixing_weight = scalar_mixing
  end subroutine rom_objective_configure_weights

  !> Configure a native objective interval through its owning functional.
  subroutine rom_objective_configure_window(this, kind, start_time, end_time)
    class(rom_objective_config_t), intent(inout) :: this
    character(len=*), intent(in) :: kind
    real(kind=rp), intent(in) :: start_time, end_time
    select case (trim(kind))
    case ('viscous_dissipation')
       this%viscous_start = start_time
       this%viscous_end = end_time
    case ('brinkman_dissipation')
       this%brinkman_start = start_time
       this%brinkman_end = end_time
    case ('scalar_mixing')
       this%scalar_mixing_start = start_time
       this%scalar_mixing_end = end_time
    case default
       call neko_error('unsupported ROM objective window: '//trim(kind))
    end select
  end subroutine rom_objective_configure_window

  !> Ensure reduced storage for this rank and clear it for a fresh contraction.
  subroutine rom_objective_pullback_moments_prepare(this, rank, need_viscous, &
       need_brinkman)
    class(rom_objective_pullback_moments_t), intent(inout) :: this
    integer, intent(in) :: rank
    logical, intent(in), optional :: need_viscous, need_brinkman
    logical :: keep_viscous, keep_brinkman, reusable
    if (rank < 1) call neko_error('ROM objective pullback moments require positive rank')
    keep_viscous = .true.; keep_brinkman = .true.
    if (present(need_viscous)) keep_viscous = need_viscous
    if (present(need_brinkman)) keep_brinkman = need_brinkman
    if (keep_viscous) then
       reusable = allocated(this%viscous_first) .and. &
            allocated(this%viscous_second)
       if (reusable) reusable = size(this%viscous_first) == rank .and. &
            size(this%viscous_second,1) == rank .and. &
            size(this%viscous_second,2) == rank
       if (.not. reusable) then
          if (allocated(this%viscous_first)) deallocate(this%viscous_first)
          if (allocated(this%viscous_second)) deallocate(this%viscous_second)
          allocate(this%viscous_first(rank),this%viscous_second(rank,rank))
       end if
       this%viscous_first = 0.0_rp
       this%viscous_second = 0.0_rp
    else
       if (allocated(this%viscous_first)) deallocate(this%viscous_first)
       if (allocated(this%viscous_second)) deallocate(this%viscous_second)
    end if
    if (keep_brinkman) then
       reusable = allocated(this%brinkman_first) .and. &
            allocated(this%brinkman_second)
       if (reusable) reusable = size(this%brinkman_first) == rank .and. &
            size(this%brinkman_second,1) == rank .and. &
            size(this%brinkman_second,2) == rank
       if (.not. reusable) then
          if (allocated(this%brinkman_first)) deallocate(this%brinkman_first)
          if (allocated(this%brinkman_second)) deallocate(this%brinkman_second)
          allocate(this%brinkman_first(rank),this%brinkman_second(rank,rank))
       end if
       this%brinkman_first = 0.0_rp
       this%brinkman_second = 0.0_rp
    else
       if (allocated(this%brinkman_first)) deallocate(this%brinkman_first)
       if (allocated(this%brinkman_second)) deallocate(this%brinkman_second)
    end if
  end subroutine rom_objective_pullback_moments_prepare

  subroutine rom_objective_pullback_moments_free(this)
    class(rom_objective_pullback_moments_t), intent(inout) :: this
    if (allocated(this%viscous_first)) deallocate(this%viscous_first)
    if (allocated(this%viscous_second)) deallocate(this%viscous_second)
    if (allocated(this%brinkman_first)) deallocate(this%brinkman_first)
    if (allocated(this%brinkman_second)) deallocate(this%brinkman_second)
  end subroutine rom_objective_pullback_moments_free

  integer function rom_objective_pullback_moments_allocated_arrays(this)
    class(rom_objective_pullback_moments_t), intent(in) :: this
    rom_objective_pullback_moments_allocated_arrays = 0
    if (allocated(this%viscous_first)) &
         rom_objective_pullback_moments_allocated_arrays = &
         rom_objective_pullback_moments_allocated_arrays+1
    if (allocated(this%viscous_second)) &
         rom_objective_pullback_moments_allocated_arrays = &
         rom_objective_pullback_moments_allocated_arrays+1
    if (allocated(this%brinkman_first)) &
         rom_objective_pullback_moments_allocated_arrays = &
         rom_objective_pullback_moments_allocated_arrays+1
    if (allocated(this%brinkman_second)) &
         rom_objective_pullback_moments_allocated_arrays = &
         rom_objective_pullback_moments_allocated_arrays+1
  end function rom_objective_pullback_moments_allocated_arrays

  !> Return one configured optimization coefficient without exposing storage.
  real(kind=rp) function rom_objective_weight_value(this, kind)
    class(rom_objective_config_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    select case (trim(kind))
    case ('viscous_dissipation')
       rom_objective_weight_value = this%viscous_weight
    case ('brinkman_dissipation')
       rom_objective_weight_value = this%brinkman_weight
    case ('scalar_mixing')
       rom_objective_weight_value = this%scalar_mixing_weight
    case default
       call neko_error('unsupported ROM objective weight: '//trim(kind))
       rom_objective_weight_value = 0.0_rp
    end select
  end function rom_objective_weight_value

  real(kind=rp) function rom_objective_scalar_reference(this)
    class(rom_objective_config_t), intent(in) :: this
    rom_objective_scalar_reference = this%scalar_reference_value
  end function rom_objective_scalar_reference

  !> Return the start of one configured objective window for diagnostics.
  real(kind=rp) function rom_objective_window_start(this, kind)
    class(rom_objective_config_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    select case (trim(kind))
    case ('viscous_dissipation')
       rom_objective_window_start = this%viscous_start
    case ('brinkman_dissipation')
       rom_objective_window_start = this%brinkman_start
    case ('scalar_mixing')
       rom_objective_window_start = this%scalar_mixing_start
    case default
       call neko_error('unsupported ROM objective window: '//trim(kind))
       rom_objective_window_start = 0.0_rp
    end select
  end function rom_objective_window_start

  !> Install a pre-materialized mask and measure, primarily for synthetic adapters.
  !! Production configuration obtains both values together in prepare_masks.
  subroutine rom_objective_set_prepared_mask(this, kind, mask, domain)
    class(rom_objective_config_t), intent(inout) :: this
    character(len=*), intent(in) :: kind
    type(vector_t), intent(in) :: mask
    real(kind=rp), intent(in) :: domain
    select case (trim(kind))
    case ('viscous_dissipation')
       call this%viscous_mask%free()
       call this%viscous_mask%init(mask%size())
       call vector_copy(this%viscous_mask,mask)
       this%viscous_domain = domain
    case ('brinkman_dissipation')
       call this%brinkman_mask%free()
       call this%brinkman_mask%init(mask%size())
       call vector_copy(this%brinkman_mask,mask)
       this%brinkman_domain = domain
    case ('scalar_mixing')
       call this%scalar_mixing_mask%free()
       call this%scalar_mixing_mask%init(mask%size())
       call vector_copy(this%scalar_mixing_mask,mask)
       this%scalar_mixing_domain = domain
    case default
       call neko_error('unsupported ROM objective mask: '//trim(kind))
    end select
  end subroutine rom_objective_set_prepared_mask

  !> Apply the viscous native-space mask without exposing its storage.
  subroutine rom_objective_apply_viscous_mask(this, values, masked_values)
    class(rom_objective_config_t), intent(in) :: this
    type(vector_t), intent(in) :: values
    type(vector_t), intent(inout) :: masked_values
    if (.not. this%has_viscous .and. this%viscous_mask%size() == 0) then
       if (masked_values%size() /= values%size()) call masked_values%init(values%size())
       masked_values%x = 0.0_rp
    else
       call vector_col3(masked_values,this%viscous_mask,values)
    end if
  end subroutine rom_objective_apply_viscous_mask

  !> Apply the Brinkman native-space mask without exposing its storage.
  subroutine rom_objective_apply_brinkman_mask(this, values, masked_values)
    class(rom_objective_config_t), intent(in) :: this
    type(vector_t), intent(in) :: values
    type(vector_t), intent(inout) :: masked_values
    if (.not. this%has_brinkman .and. this%brinkman_mask%size() == 0) then
       if (masked_values%size() /= values%size()) call masked_values%init(values%size())
       masked_values%x = 0.0_rp
    else
       call vector_col3(masked_values,this%brinkman_mask,values)
    end if
  end subroutine rom_objective_apply_brinkman_mask

  integer function rom_objective_mask_size(this, kind)
    class(rom_objective_config_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    select case (trim(kind))
    case ('viscous_dissipation')
       rom_objective_mask_size = this%viscous_mask%size()
    case ('brinkman_dissipation')
       rom_objective_mask_size = this%brinkman_mask%size()
    case ('scalar_mixing')
       rom_objective_mask_size = this%scalar_mixing_mask%size()
    case default
       call neko_error('unsupported ROM objective mask: '//trim(kind))
       rom_objective_mask_size = 0
    end select
  end function rom_objective_mask_size

  real(kind=rp) function rom_objective_domain_value(this, kind)
    class(rom_objective_config_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    select case (trim(kind))
    case ('viscous_dissipation')
       rom_objective_domain_value = this%viscous_domain
    case ('brinkman_dissipation')
       rom_objective_domain_value = this%brinkman_domain
    case ('scalar_mixing')
       rom_objective_domain_value = this%scalar_mixing_domain
    case default
       call neko_error('unsupported ROM objective domain: '//trim(kind))
       rom_objective_domain_value = 0.0_rp
    end select
  end function rom_objective_domain_value

  logical function rom_objective_includes_viscous(this)
    class(rom_objective_config_t), intent(in) :: this
    rom_objective_includes_viscous = this%has_viscous
  end function rom_objective_includes_viscous

  logical function rom_objective_includes_brinkman(this)
    class(rom_objective_config_t), intent(in) :: this
    rom_objective_includes_brinkman = this%has_brinkman
  end function rom_objective_includes_brinkman

  logical function rom_objective_includes_scalar_mixing(this)
    class(rom_objective_config_t), intent(in) :: this
    rom_objective_includes_scalar_mixing = this%has_scalar_mixing
  end function rom_objective_includes_scalar_mixing

  subroutine rom_objective_configure_presence(this, viscous, brinkman, scalar_mixing)
    class(rom_objective_config_t), intent(inout) :: this
    logical, intent(in) :: viscous, brinkman, scalar_mixing
    this%has_viscous = viscous
    this%has_brinkman = brinkman
    this%has_scalar_mixing = scalar_mixing
  end subroutine rom_objective_configure_presence

  !> Select the objective-covered reference fit interval within a trajectory.
  !! An empty selection retains the historical full-trajectory fallback.
  subroutine rom_objective_fit_window(this, time_start, time_end, fit_start, fit_end)
    class(rom_objective_config_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_start, time_end
    real(kind=rp), intent(out) :: fit_start, fit_end
    fit_start = time_end
    fit_end = time_start
    if (this%has_scalar_mixing) then
       fit_start = min(fit_start,this%scalar_mixing_start)
       fit_end = max(fit_end,this%scalar_mixing_end)
    end if
    if (this%has_viscous) then
       fit_start = min(fit_start,this%viscous_start)
       fit_end = max(fit_end,this%viscous_end)
    end if
    if (this%has_brinkman) then
       fit_start = min(fit_start,this%brinkman_start)
       fit_end = max(fit_end,this%brinkman_end)
    end if
    if (fit_end <= fit_start) then
       fit_start = time_start
       fit_end = time_end
    end if
    fit_start = max(fit_start,time_start)
    fit_end = min(fit_end,time_end)
  end subroutine rom_objective_fit_window

  !> Assemble objective-owned reduced forms and refresh their scalar cache.
  subroutine rom_objective_assemble_operators(this, operators, basis, weights, &
       lift, viscosity, forward_constrained_enriched)
    class(rom_objective_config_t), intent(inout) :: this
    type(rom_operators_t), intent(inout) :: operators
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: forward_constrained_enriched
    integer :: r
    logical :: reuse_scalar

    r = operators%mass%get_nrows()
    reuse_scalar = (NEKO_BCKND_DEVICE .eq. 0) .and. &
         this%can_reuse_scalar(r, &
         merge(basis%test_rank(), 0, forward_constrained_enriched), &
         basis%scalar_value_revision,basis%scalar_storage_revision, &
         lift%scalar_staging_revision)
    call this%record_scalar_cache_hit(reuse_scalar)

    call this%prepare_reduced_data(r, &
         merge(basis%test_rank(),0,forward_constrained_enriched), &
         forward_constrained_enriched,reuse_scalar)
    if (.not. reuse_scalar .and. this%has_scalar_mixing) then
       this%scalar_mixing_constant%x = 0.0_rp
       this%scalar_mixing_linear%x = 0.0_rp
       this%scalar_mixing_quadratic%x = 0.0_rp
    end if
    if (this%has_viscous) call rom_assemble_viscous_terms(weights, &
         this%viscous_mask, viscosity, basis%velocity_gradients, &
         lift%gradient_vectors, this%viscous_constant, &
         this%viscous_linear, this%viscous_quadratic)
    if (this%has_scalar_mixing .and. .not. reuse_scalar) &
         call rom_assemble_scalar_mixing_terms(weights, this%scalar_mixing_mask, &
         lift%scalar_vector, basis%scalar_modes, this%scalar_reference_value, &
         this%scalar_mixing_constant, this%scalar_mixing_linear, &
         this%scalar_mixing_quadratic)

    if (forward_constrained_enriched) then
       if (this%has_viscous) then
          call rom_assemble_viscous_cross_terms(weights, this%viscous_mask, &
               viscosity, basis%test_velocity_gradients, basis%velocity_gradients, &
               lift%gradient_vectors, this%enriched_viscous_linear, &
               this%enriched_viscous_cross)
       else
          ! Inactive objective storage is released by prepare_reduced_data.
       end if
       if (this%has_scalar_mixing .and. .not. reuse_scalar) then
          call rom_assemble_scalar_mixing_cross_terms(weights, &
               this%scalar_mixing_mask, lift%scalar_vector, basis%scalar_modes, &
               basis%test_scalar_modes, this%scalar_reference_value, &
               this%enriched_scalar_mixing_linear, &
               this%enriched_scalar_mixing_cross)
       else if (.not. reuse_scalar) then
          if (this%has_scalar_mixing) then
             this%enriched_scalar_mixing_linear%x = 0.0_rp
             this%enriched_scalar_mixing_cross%x = 0.0_rp
          end if
       end if
    end if

    call this%retain_scalar_cache(r, &
         merge(basis%test_rank(), 0, forward_constrained_enriched), &
         NEKO_BCKND_DEVICE .eq. 0,basis%scalar_value_revision, &
         basis%scalar_storage_revision,lift%scalar_staging_revision)
  end subroutine rom_objective_assemble_operators

  subroutine rom_objective_invalidate_cache(this)
    class(rom_objective_config_t), intent(inout) :: this
    this%scalar_cache_valid = .false.
    this%scalar_cache_forward_rank = 0
    this%scalar_cache_test_rank = 0
    this%scalar_cache_basis_value_revision = -1_i8
    this%scalar_cache_basis_storage_revision = -1_i8
    this%scalar_cache_lift_revision = -1_i8
  end subroutine rom_objective_invalidate_cache

  logical function rom_objective_can_reuse_scalar(this, forward_rank, test_rank, &
       value_revision, storage_revision, lift_revision) result(reusable)
    class(rom_objective_config_t), intent(in) :: this
    integer, intent(in) :: forward_rank, test_rank
    integer(i8), intent(in) :: value_revision, storage_revision, lift_revision
    reusable = this%scalar_cache_valid .and. &
         this%scalar_cache_forward_rank == forward_rank .and. &
         this%scalar_cache_test_rank == test_rank .and. &
         this%scalar_cache_basis_value_revision == value_revision .and. &
         this%scalar_cache_basis_storage_revision == storage_revision .and. &
         this%scalar_cache_lift_revision == lift_revision
  end function rom_objective_can_reuse_scalar

  subroutine rom_objective_retain_scalar_cache(this, forward_rank, test_rank, eligible, &
       value_revision, storage_revision, lift_revision)
    class(rom_objective_config_t), intent(inout) :: this
    integer, intent(in) :: forward_rank, test_rank
    logical, intent(in) :: eligible
    integer(i8), intent(in) :: value_revision, storage_revision, lift_revision
    this%scalar_cache_valid = eligible
    this%scalar_cache_forward_rank = forward_rank
    this%scalar_cache_test_rank = test_rank
    this%scalar_cache_basis_value_revision = value_revision
    this%scalar_cache_basis_storage_revision = storage_revision
    this%scalar_cache_lift_revision = lift_revision
  end subroutine rom_objective_retain_scalar_cache

  subroutine rom_objective_record_scalar_cache_hit(this, hit)
    class(rom_objective_config_t), intent(inout) :: this
    logical, intent(in) :: hit
    this%scalar_cache_hit = merge(1.0_rp,0.0_rp,hit)
  end subroutine rom_objective_record_scalar_cache_hit

  real(kind=rp) function rom_objective_get_scalar_cache_hit(this)
    class(rom_objective_config_t), intent(in) :: this
    rom_objective_get_scalar_cache_hit = this%scalar_cache_hit
  end function rom_objective_get_scalar_cache_hit

  subroutine rom_objective_reset_scalar_cache_hit(this)
    class(rom_objective_config_t), intent(inout) :: this
    this%scalar_cache_hit = 0.0_rp
  end subroutine rom_objective_reset_scalar_cache_hit

  !> Add the direct design derivative of this functional to the spatial density.
  !! The current Brinkman functional is the only supported design-dependent
  !! objective; the generic sensitivity driver invokes this capability without
  !! inspecting objective kinds.
  subroutine rom_objective_accumulate_direct_design_density(this, basis, lift, &
       cost_total, cost_sum_a, cost_sum_aa, density)
    class(rom_objective_config_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(vector_t), intent(inout) :: density
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), pointer :: lift_square, direct, masked_direct, mode_sum
    type(vector_t), pointer :: product, component_sum
    integer :: n, r, lift_square_index, direct_index, masked_index
    integer :: mode_sum_index, product_index, component_sum_index
    integer :: i, j, c

    if (.not. this%has_brinkman) return
    n = density%size(); r = size(basis%velocity_modes,2)
    if (n /= lift%velocity_vectors(1)%size() .or. cost_sum_a%size() /= r .or. &
         cost_sum_aa%get_nrows() /= r .or. cost_sum_aa%get_ncols() /= r) &
         call neko_error('Brinkman direct design derivative shape mismatch')
    call neko_scratch_registry%request_vector(lift_square,lift_square_index,n,.true.)
    call neko_scratch_registry%request_vector(direct,direct_index,n,.true.)
    call neko_scratch_registry%request_vector(masked_direct,masked_index,n,.true.)
    call neko_scratch_registry%request_vector(mode_sum,mode_sum_index,n,.true.)
    call neko_scratch_registry%request_vector(product,product_index,n,.true.)
    call neko_scratch_registry%request_vector(component_sum,component_sum_index,n,.true.)
    call vector_vdot3(lift_square,lift%velocity_vectors(1),lift%velocity_vectors(2), &
         lift%velocity_vectors(3),lift%velocity_vectors(1),lift%velocity_vectors(2), &
         lift%velocity_vectors(3))
    call vector_cmult2(direct,lift_square,cost_total)
    do c = 1,3
       mode_sum = 0.0_rp
       do j = 1,r
          call vector_add2s2(mode_sum,basis%velocity_modes(c,j),cost_sum_a%x(j))
       end do
       call vector_col3(component_sum,lift%velocity_vectors(c),mode_sum)
       call vector_add2s2(direct,component_sum,2.0_rp)
    end do
    do j = 1,r
       do c = 1,r
          component_sum = 0.0_rp
          call vector_col3(component_sum,basis%velocity_modes(1,j),basis%velocity_modes(1,c))
          call vector_col3(product,basis%velocity_modes(2,j),basis%velocity_modes(2,c))
          call vector_add2(component_sum,product)
          call vector_col3(product,basis%velocity_modes(3,j),basis%velocity_modes(3,c))
          call vector_add2(component_sum,product)
          call vector_add2s2(direct,component_sum,cost_sum_aa%x(j,c))
       end do
    end do
    call this%apply_brinkman_mask(direct,masked_direct)
    call vector_cmult(masked_direct,0.5_rp/max(this%brinkman_domain,tiny(1.0_rp)))
    call vector_add2(density,masked_direct)
    call neko_scratch_registry%relinquish_vector([lift_square_index,direct_index, &
         masked_index,mode_sum_index,product_index,component_sum_index])
    nullify(lift_square,direct,masked_direct,mode_sum,product,component_sum)
  end subroutine rom_objective_accumulate_direct_design_density

  !> Add the objective terms of the adaptive velocity-basis cotangent.
  !! Time integration and BDF residual contractions remain in the sensitivity
  !! kernel; this owner applies each active functional's masks and moments.
  subroutine rom_objective_accumulate_adaptive_basis_cotangent(this, basis, lift, &
       chi, &
       viscous_first, viscous_second, brinkman_first, brinkman_second, &
       mode_value, mode_gradient, product, product_two)
    class(rom_objective_config_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    real(kind=rp), intent(in) :: viscous_first(:), viscous_second(:,:)
    real(kind=rp), intent(in) :: brinkman_first(:), brinkman_second(:,:)
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product, product_two
    integer :: r, i, j, c, d
    r = size(basis%velocity_modes,2)
    if (size(mode_value,1) /= 3 .or. size(mode_value,2) /= r .or. &
         size(mode_gradient,1) /= 3 .or. size(mode_gradient,2) /= r .or. &
         size(mode_gradient,3) /= 3 .or. size(viscous_first) /= r .or. &
         any(shape(viscous_second) /= [r,r]) .or. size(brinkman_first) /= r .or. &
         any(shape(brinkman_second) /= [r,r])) &
         call neko_error('objective adaptive basis cotangent dimensions are inconsistent')
    if (this%has_viscous) then
       do i = 1,r
          do c = 1,3
             do d = 1,3
                call this%apply_viscous_mask(lift%gradient_vectors(c,d),product)
                call vector_add2s2(mode_gradient(c,i,d),product,viscous_first(i))
                do j = 1,r
                   call this%apply_viscous_mask(basis%velocity_gradients(c,j,d),product)
                   call vector_add2s2(mode_gradient(c,i,d),product,viscous_second(i,j))
                end do
             end do
          end do
       end do
    end if
    if (this%has_brinkman) then
       do i = 1,r
          do c = 1,3
             call vector_col3(product,chi,lift%velocity_vectors(c))
             call this%apply_brinkman_mask(product,product_two)
             call vector_add2s2(mode_value(c,i),product_two,brinkman_first(i))
             do j = 1,r
                call vector_col3(product,chi,basis%velocity_modes(c,j))
                call this%apply_brinkman_mask(product,product_two)
                call vector_add2s2(mode_value(c,i),product_two,brinkman_second(i,j))
             end do
          end do
       end do
    end if
  end subroutine rom_objective_accumulate_adaptive_basis_cotangent

  !> Assemble the objective-only Brinkman form for one mapped design.
  subroutine rom_objective_assemble_brinkman(this, weights, mapped, basis, lift)
    class(rom_objective_config_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    integer :: r
    if (.not. this%has_brinkman) then
       call this%brinkman_quadratic%free()
       call this%brinkman_linear%free()
       this%brinkman_constant = 0.0_rp
       return
    end if
    r = basis%rank_forward
    if (this%brinkman_quadratic%get_nrows() /= r .or. &
         this%brinkman_quadratic%get_ncols() /= r) &
         call this%brinkman_quadratic%init(r,r)
    if (this%brinkman_linear%size() /= r) call this%brinkman_linear%init(r)
    call rom_assemble_brinkman_objective(weights, this%brinkman_mask, mapped, &
         basis%velocity_modes, lift%velocity_vectors, this%brinkman_quadratic, &
         this%brinkman_linear, this%brinkman_constant)
  end subroutine rom_objective_assemble_brinkman

  !> Assemble the objective cross form for an independent enriched test space.
  subroutine rom_objective_assemble_enriched_brinkman(this, weights, mapped, &
       basis, lift)
    class(rom_objective_config_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    integer :: re, rf
    if (.not. this%has_brinkman) then
       call this%enriched_brinkman_cross%free()
       call this%enriched_brinkman_linear%free()
       return
    end if
    re = basis%test_rank(); rf = basis%rank_forward
    if (this%enriched_brinkman_cross%get_nrows() /= re .or. &
         this%enriched_brinkman_cross%get_ncols() /= rf) &
         call this%enriched_brinkman_cross%init(re,rf)
    if (this%enriched_brinkman_linear%size() /= re) &
         call this%enriched_brinkman_linear%init(re)
    call rom_assemble_brinkman_objective_cross(weights, this%brinkman_mask, &
         mapped, basis%velocity_modes, basis%test_velocity_modes, &
         lift%velocity_vectors, this%enriched_brinkman_cross, &
         this%enriched_brinkman_linear)
  end subroutine rom_objective_assemble_enriched_brinkman

  !> Build reduced settings from the initialized native objective instances.
  !! This preserves continuation-updated weights and avoids reparsing their
  !! physical settings from JSON.
  subroutine rom_objective_configure_from_definition(this, definition)
    class(rom_objective_config_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    character(len=:), allocatable :: kind

    if (.not. definition%supported) call neko_error( &
         'unsupported FOM objective in ROM: '//trim(definition%kind))
    call this%free_masks()
    call this%invalidate_cache()
    this%has_viscous = .false.
    this%has_brinkman = .false.
    this%has_scalar_mixing = .false.
    this%viscous_weight = 0.0_rp
    this%brinkman_weight = 0.0_rp
    this%scalar_mixing_weight = 0.0_rp
    this%viscous_start = 0.0_rp
    this%viscous_end = huge(0.0_rp)
    this%brinkman_start = 0.0_rp
    this%brinkman_end = huge(0.0_rp)
    this%scalar_mixing_start = 0.0_rp
    this%scalar_mixing_end = huge(0.0_rp)
    kind = definition%kind
    select case (trim(kind))
    case ('viscous_dissipation')
       this%has_viscous = .true.
       this%viscous_weight = definition%weight
       this%viscous_start = real(definition%start_time,rp)
       this%viscous_end = real(definition%end_time,rp)
       this%viscous_mask_name = definition%mask_name
    case ('brinkman_dissipation')
       this%has_brinkman = .true.
       this%brinkman_weight = definition%weight
       this%brinkman_start = real(definition%start_time,rp)
       this%brinkman_end = real(definition%end_time,rp)
       this%brinkman_mask_name = definition%mask_name
       if (definition%dealias_sensitivity .or. definition%dealias_forcing) &
            call neko_error('ROM Brinkman objective requires identical '// &
            'native-GLL dealias_sensitivity=false and dealias_forcing=false')
    case ('scalar_mixing')
       this%has_scalar_mixing = .true.
       this%scalar_mixing_weight = definition%weight
       this%scalar_mixing_start = real(definition%start_time,rp)
       this%scalar_mixing_end = real(definition%end_time,rp)
       this%scalar_mixing_mask_name = definition%mask_name
       this%scalar_reference_value = definition%scalar_reference
    case default
       call neko_error('unsupported FOM objective in ROM: '//trim(kind))
    end select
  end subroutine rom_objective_configure_from_definition

  subroutine rom_objective_set_weight(this, kind, weight)
    class(rom_objective_config_t), intent(inout) :: this
    character(len=*), intent(in) :: kind
    real(kind=rp), intent(in) :: weight
    select case (trim(kind))
    case ('viscous_dissipation')
       this%viscous_weight = weight
    case ('brinkman_dissipation')
       this%brinkman_weight = weight
    case ('scalar_mixing')
       this%scalar_mixing_weight = weight
    case default
       call neko_error('unsupported ROM objective weight: '//trim(kind))
    end select
  end subroutine rom_objective_set_weight

  !> Materialize objective masks and their globally reduced mesh measures.
  subroutine rom_objective_prepare_masks(this, weights, n)
    class(rom_objective_config_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    if (this%has_viscous) then
       call rom_prepare_zone_mask(this%viscous_mask_name,n,this%viscous_mask)
       this%viscous_domain = vector_glsc2(weights,this%viscous_mask)
    else
       call this%viscous_mask%free()
       this%viscous_domain = 0.0_rp
    end if
    if (this%has_brinkman) then
       call rom_prepare_zone_mask(this%brinkman_mask_name,n,this%brinkman_mask)
       this%brinkman_domain = vector_glsc2(weights,this%brinkman_mask)
    else
       call this%brinkman_mask%free()
       this%brinkman_domain = 0.0_rp
    end if
    if (this%has_scalar_mixing) then
       call rom_prepare_zone_mask(this%scalar_mixing_mask_name,n,this%scalar_mixing_mask)
       this%scalar_mixing_domain = vector_glsc2(weights,this%scalar_mixing_mask)
    else
       call this%scalar_mixing_mask%free()
       this%scalar_mixing_domain = 0.0_rp
    end if
    if (this%has_viscous .and. this%viscous_domain <= 0.0_rp) &
         call neko_error('ROM viscous objective mask has zero measure')
    if (this%has_brinkman .and. this%brinkman_domain <= 0.0_rp) &
         call neko_error('ROM Brinkman objective mask has zero measure')
    if (this%has_scalar_mixing .and. this%scalar_mixing_domain <= 0.0_rp) &
         call neko_error('ROM scalar mixing objective mask has zero measure')
  end subroutine rom_objective_prepare_masks

  !> Allocate reduced coefficient storage only for active functionals.
  subroutine rom_objective_prepare_reduced_data(this, rank, test_rank, enriched, &
       preserve_scalar)
    class(rom_objective_config_t), intent(inout) :: this
    integer, intent(in) :: rank, test_rank
    logical, intent(in) :: enriched
    logical, intent(in), optional :: preserve_scalar
    logical :: keep_scalar
    keep_scalar = .false.
    if (present(preserve_scalar)) keep_scalar = preserve_scalar
    if (rank < 1 .or. (enriched .and. test_rank < 1)) &
         call neko_error('ROM objective reduced data received invalid ranks')
    if (this%has_viscous) then
       if (this%viscous_constant%size() /= 1) call this%viscous_constant%init(1)
       if (this%viscous_linear%size() /= rank) call this%viscous_linear%init(rank)
       if (this%viscous_quadratic%get_nrows() /= rank .or. &
            this%viscous_quadratic%get_ncols() /= rank) &
            call this%viscous_quadratic%init(rank,rank)
       this%viscous_constant%x = 0.0_rp
       this%viscous_linear%x = 0.0_rp
       this%viscous_quadratic%x = 0.0_rp
    else
       call this%viscous_constant%free()
       call this%viscous_linear%free()
       call this%viscous_quadratic%free()
    end if
    if (this%has_scalar_mixing) then
       if (this%scalar_mixing_constant%size() /= 1) &
            call this%scalar_mixing_constant%init(1)
       if (this%scalar_mixing_linear%size() /= rank) &
            call this%scalar_mixing_linear%init(rank)
       if (this%scalar_mixing_quadratic%get_nrows() /= rank .or. &
            this%scalar_mixing_quadratic%get_ncols() /= rank) &
            call this%scalar_mixing_quadratic%init(rank,rank)
       if (.not. keep_scalar) then
          this%scalar_mixing_constant%x = 0.0_rp
          this%scalar_mixing_linear%x = 0.0_rp
          this%scalar_mixing_quadratic%x = 0.0_rp
       end if
    else
       call this%scalar_mixing_constant%free()
       call this%scalar_mixing_linear%free()
       call this%scalar_mixing_quadratic%free()
    end if
    if (this%has_brinkman) then
       if (this%brinkman_linear%size() /= rank) call this%brinkman_linear%init(rank)
       if (this%brinkman_quadratic%get_nrows() /= rank .or. &
            this%brinkman_quadratic%get_ncols() /= rank) &
            call this%brinkman_quadratic%init(rank,rank)
       this%brinkman_linear%x = 0.0_rp
       this%brinkman_quadratic%x = 0.0_rp
       this%brinkman_constant = 0.0_rp
    else
       call this%brinkman_linear%free()
       call this%brinkman_quadratic%free()
       this%brinkman_constant = 0.0_rp
    end if
    if (enriched .and. this%has_viscous) then
       if (this%enriched_viscous_linear%size() /= test_rank) &
            call this%enriched_viscous_linear%init(test_rank)
       if (this%enriched_viscous_cross%get_nrows() /= test_rank .or. &
            this%enriched_viscous_cross%get_ncols() /= rank) &
            call this%enriched_viscous_cross%init(test_rank,rank)
       this%enriched_viscous_linear%x = 0.0_rp
       this%enriched_viscous_cross%x = 0.0_rp
    else
       call this%enriched_viscous_linear%free()
       call this%enriched_viscous_cross%free()
    end if
    if (enriched .and. this%has_scalar_mixing) then
       if (this%enriched_scalar_mixing_linear%size() /= test_rank) &
            call this%enriched_scalar_mixing_linear%init(test_rank)
       if (this%enriched_scalar_mixing_cross%get_nrows() /= test_rank .or. &
            this%enriched_scalar_mixing_cross%get_ncols() /= rank) &
            call this%enriched_scalar_mixing_cross%init(test_rank,rank)
       if (.not. keep_scalar) then
          this%enriched_scalar_mixing_linear%x = 0.0_rp
          this%enriched_scalar_mixing_cross%x = 0.0_rp
       end if
    else
       call this%enriched_scalar_mixing_linear%free()
       call this%enriched_scalar_mixing_cross%free()
    end if
    if (enriched .and. this%has_brinkman) then
       if (this%enriched_brinkman_linear%size() /= test_rank) &
            call this%enriched_brinkman_linear%init(test_rank)
       if (this%enriched_brinkman_cross%get_nrows() /= test_rank .or. &
            this%enriched_brinkman_cross%get_ncols() /= rank) &
            call this%enriched_brinkman_cross%init(test_rank,rank)
       this%enriched_brinkman_linear%x = 0.0_rp
       this%enriched_brinkman_cross%x = 0.0_rp
    else
       call this%enriched_brinkman_linear%free()
       call this%enriched_brinkman_cross%free()
    end if
  end subroutine rom_objective_prepare_reduced_data

  !> Install one manufactured reduced quadratic form for an objective owner.
  !! Production forms are filled by assemble_operators; this operation also
  !! supports functional adapters and focused algebraic diagnostics.
  subroutine rom_objective_set_quadratic_terms(this, kind, constant, linear, quadratic)
    class(rom_objective_config_t), intent(inout) :: this
    character(len=*), intent(in) :: kind
    real(kind=rp), intent(in) :: constant, linear(:), quadratic(:,:)
    select case (trim(kind))
    case ('viscous_dissipation')
       if (size(quadratic,1) /= size(linear) .or. &
            size(quadratic,2) /= size(linear)) call neko_error( &
            'viscous ROM objective quadratic dimensions are inconsistent')
       call this%viscous_constant%init(1); this%viscous_constant%x(1) = constant
       call this%viscous_linear%init(size(linear)); this%viscous_linear%x = linear
       call this%viscous_quadratic%init(size(linear),size(linear))
       this%viscous_quadratic%x = quadratic
    case ('scalar_mixing')
       if (size(quadratic,1) /= size(linear) .or. &
            size(quadratic,2) /= size(linear)) call neko_error( &
            'scalar-mixing ROM objective quadratic dimensions are inconsistent')
       call this%scalar_mixing_constant%init(1)
       this%scalar_mixing_constant%x(1) = constant
       call this%scalar_mixing_linear%init(size(linear))
       this%scalar_mixing_linear%x = linear
       call this%scalar_mixing_quadratic%init(size(linear),size(linear))
       this%scalar_mixing_quadratic%x = quadratic
    case ('brinkman_dissipation')
       if (size(quadratic,1) /= size(linear) .or. &
            size(quadratic,2) /= size(linear)) call neko_error( &
            'Brinkman ROM objective quadratic dimensions are inconsistent')
       call this%brinkman_quadratic%init(size(linear),size(linear))
       this%brinkman_quadratic%x = quadratic
       call this%brinkman_linear%init(size(linear))
       this%brinkman_linear%x = linear
       this%brinkman_constant = constant
    case default
       call neko_error('ROM objective has no fixed quadratic representation: '//trim(kind))
    end select
  end subroutine rom_objective_set_quadratic_terms

  !> Copy reduced quadratic coefficients through a cohesive functional API.
  subroutine rom_objective_get_quadratic_terms(this, kind, constant, linear, quadratic)
    class(rom_objective_config_t), intent(in) :: this
    character(len=*), intent(in) :: kind
    real(kind=rp), intent(out) :: constant
    real(kind=rp), allocatable, intent(out) :: linear(:), quadratic(:,:)
    select case (trim(kind))
    case ('viscous_dissipation')
       constant = this%viscous_constant%x(1)
       allocate(linear(this%viscous_linear%size()))
       allocate(quadratic(this%viscous_quadratic%get_nrows(), &
            this%viscous_quadratic%get_ncols()))
       linear = this%viscous_linear%x; quadratic = this%viscous_quadratic%x
    case ('scalar_mixing')
       constant = this%scalar_mixing_constant%x(1)
       allocate(linear(this%scalar_mixing_linear%size()))
       allocate(quadratic(this%scalar_mixing_quadratic%get_nrows(), &
            this%scalar_mixing_quadratic%get_ncols()))
       linear = this%scalar_mixing_linear%x; quadratic = this%scalar_mixing_quadratic%x
    case ('brinkman_dissipation')
       constant = this%brinkman_constant
       allocate(linear(this%brinkman_linear%size()))
       allocate(quadratic(this%brinkman_quadratic%get_nrows(), &
            this%brinkman_quadratic%get_ncols()))
       linear = this%brinkman_linear%x; quadratic = this%brinkman_quadratic%x
    case default
       call neko_error('ROM objective has no fixed quadratic representation: '//trim(kind))
    end select
  end subroutine rom_objective_get_quadratic_terms

  subroutine rom_objective_free_masks(this)
    class(rom_objective_config_t), intent(inout) :: this
    call this%invalidate_cache()
    call this%viscous_mask%free()
    call this%brinkman_mask%free()
    call this%scalar_mixing_mask%free()
    call this%viscous_constant%free()
    call this%viscous_linear%free()
    call this%viscous_quadratic%free()
    call this%scalar_mixing_constant%free()
    call this%scalar_mixing_linear%free()
    call this%scalar_mixing_quadratic%free()
    call this%enriched_viscous_linear%free()
    call this%enriched_viscous_cross%free()
    call this%enriched_scalar_mixing_linear%free()
    call this%enriched_scalar_mixing_cross%free()
    call this%brinkman_quadratic%free()
    call this%brinkman_linear%free()
    call this%enriched_brinkman_cross%free()
    call this%enriched_brinkman_linear%free()
    this%brinkman_constant = 0.0_rp
    this%viscous_domain = 0.0_rp
    this%brinkman_domain = 0.0_rp
    this%scalar_mixing_domain = 0.0_rp
  end subroutine rom_objective_free_masks

  !> Integrate the configured reduced objectives and assemble state gradients.
  !! The design pullback uses compact coefficient-space moments. These are
  !! replicated quantities and deliberately require no MPI reduction.
  subroutine rom_objective_pullback_moments(this, states, time_start, dt, &
       n_steps, viscous_domain, brinkman_domain, viscosity, moments)
    class(rom_objective_config_t), intent(in) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, dt, viscous_domain
    real(kind=rp), intent(in) :: brinkman_domain, viscosity
    integer, intent(in) :: n_steps
    type(rom_objective_pullback_moments_t), intent(inout) :: moments
    real(kind=rp) :: viscous_measure, brinkman_measure, time_value
    real(kind=rp) :: viscous_weight, brinkman_weight, wv, wb
    integer :: r, step, i, j

    r = states%get_nrows()
    if (dt <= 0.0_rp .or. n_steps < 1 .or. states%get_ncols() < n_steps+1) &
         call neko_error('ROM objective pullback trajectory dimensions are inconsistent')
    call moments%prepare(r,this%has_viscous,this%has_brinkman)
    viscous_measure = functional_window_measure(this%viscous_start, &
         this%viscous_end,time_start,dt,n_steps)
    brinkman_measure = functional_window_measure(this%brinkman_start, &
         this%brinkman_end,time_start,dt,n_steps)
    do step = 1,n_steps
       time_value = time_start+real(step,rp)*dt
       viscous_weight = 0.0_rp
       brinkman_weight = 0.0_rp
       if (this%has_viscous) viscous_weight = rom_objective_time_weight( &
            this%viscous_start,this%viscous_end,time_value,viscous_measure,dt)
       if (this%has_brinkman) brinkman_weight = rom_objective_time_weight( &
            this%brinkman_start,this%brinkman_end,time_value,brinkman_measure,dt)
       wv = dt*viscous_weight*this%viscous_weight*viscosity/ &
            max(viscous_domain,tiny(1.0_rp))
       wb = dt*brinkman_weight*this%brinkman_weight/ &
            max(brinkman_domain,tiny(1.0_rp))
       do i = 1,r
          if (this%has_viscous) then
             moments%viscous_first(i) = moments%viscous_first(i)+ &
                  wv*states%x(i,step+1)
             do j = 1,r
                moments%viscous_second(i,j) = moments%viscous_second(i,j)+ &
                     wv*states%x(i,step+1)*states%x(j,step+1)
             end do
          end if
          if (this%has_brinkman) then
             moments%brinkman_first(i) = moments%brinkman_first(i)+ &
                  wb*states%x(i,step+1)
             do j = 1,r
                moments%brinkman_second(i,j) = moments%brinkman_second(i,j)+ &
                     wb*states%x(i,step+1)*states%x(j,step+1)
             end do
          end if
       end do
    end do
  end subroutine rom_objective_pullback_moments

  !> Integrate the configured reduced objectives and assemble state gradients.
  !! The problem driver owns trajectory/model lifecycle checks; this operation
  !! owns time windows, temporary reduced vectors and gradient accumulation.
  subroutine rom_objective_evaluate_trajectory(this, states, &
       time_start, time_end, dt, n_steps, eddy_viscosity, enriched, &
       running_gradient, terminal_gradient, enriched_running_gradient, &
       enriched_terminal_gradient, cost_sum_a, cost_sum_aa, values)
    class(rom_objective_config_t), intent(in) :: this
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
    type(vector_t), pointer :: state, state_gradient, enriched_state_gradient
    integer :: state_index, state_gradient_index, enriched_state_gradient_index
    real(kind=rp) :: viscous_measure, brinkman_measure, scalar_measure
    real(kind=rp) :: time_value, viscous_time_weight, brinkman_time_weight
    real(kind=rp) :: scalar_time_weight, wv, wb, ws, viscous_quadratic_scale
    real(kind=rp) :: molecular_cost, closure_cost, state_cost
    integer :: step, i, j

    if (dt <= 0.0_rp .or. n_steps < 1 .or. size(states%x,2) < n_steps+1 .or. &
         running_gradient%get_nrows() /= size(states%x,1) .or. &
         running_gradient%get_ncols() < n_steps .or. &
         terminal_gradient%size() /= size(states%x,1)) &
         call neko_error('ROM objective trajectory dimensions are inconsistent')
    if (enriched) then
       if (enriched_running_gradient%get_ncols() < n_steps) &
            call neko_error('ROM enriched objective gradient storage is unavailable')
    end if
    call neko_scratch_registry%request_vector(state, state_index, size(states%x,1), .true.)
    call neko_scratch_registry%request_vector(state_gradient, state_gradient_index, &
         size(states%x,1), .true.)
    nullify(enriched_state_gradient)
    if (enriched) call neko_scratch_registry%request_vector(enriched_state_gradient, &
         enriched_state_gradient_index, enriched_running_gradient%get_nrows(), .true.)
    viscous_measure = functional_window_measure(this%viscous_start, &
         min(this%viscous_end,time_end),time_start,dt,n_steps)
    brinkman_measure = functional_window_measure(this%brinkman_start, &
         min(this%brinkman_end,time_end),time_start,dt,n_steps)
    scalar_measure = functional_window_measure(this%scalar_mixing_start, &
         min(this%scalar_mixing_end,time_end),time_start,dt,n_steps)
    if (this%has_viscous .and. viscous_measure <= 0.0_rp) &
         call neko_error('ROM viscous objective time window contains no timestep')
    if (this%has_brinkman .and. brinkman_measure <= 0.0_rp) &
         call neko_error('ROM Brinkman objective time window contains no timestep')
    if (this%has_scalar_mixing .and. scalar_measure <= 0.0_rp) &
         call neko_error('ROM scalar mixing objective time window contains no timestep')

    call values%reset()
    viscous_quadratic_scale = 1.0_rp
    if (present(eddy_viscosity)) viscous_quadratic_scale = &
         eddy_viscosity%objective_quadratic_scale()
    running_gradient%x = 0.0_rp
    terminal_gradient%x = 0.0_rp
    if (enriched) then
       enriched_running_gradient%x = 0.0_rp
       enriched_terminal_gradient%x = 0.0_rp
    end if
    cost_sum_a%x = 0.0_rp
    cost_sum_aa%x = 0.0_rp

    do step = 1,n_steps
       state%x = states%x(:,step+1)
       time_value = time_start+real(step,rp)*dt
       viscous_time_weight = 0.0_rp
       brinkman_time_weight = 0.0_rp
       scalar_time_weight = 0.0_rp
       if (this%has_viscous) viscous_time_weight = rom_objective_time_weight( &
            this%viscous_start,this%viscous_end,time_value,viscous_measure,dt)
       if (this%has_brinkman) brinkman_time_weight = rom_objective_time_weight( &
            this%brinkman_start,this%brinkman_end,time_value,brinkman_measure,dt)
       if (this%has_scalar_mixing) scalar_time_weight = rom_objective_time_weight( &
            this%scalar_mixing_start,this%scalar_mixing_end,time_value,scalar_measure,dt)
       wv = viscous_time_weight*this%viscous_weight
       wb = brinkman_time_weight*this%brinkman_weight
       ws = scalar_time_weight*this%scalar_mixing_weight
       if (this%has_viscous) then
          molecular_cost = rom_quadratic_value(state,this%viscous_constant%x(1), &
               this%viscous_linear,this%viscous_quadratic,this%viscous_domain)
          closure_cost = 0.0_rp
          if (present(eddy_viscosity)) closure_cost = &
               eddy_viscosity%objective_energy(state%x, &
               this%viscous_quadratic%x,this%viscous_domain)
          state_cost = molecular_cost
          if (present(eddy_viscosity)) then
             if (eddy_viscosity%includes_objective()) &
                  state_cost = state_cost+closure_cost
          end if
          call values%add('viscous_dissipation_molecular', &
               dt*viscous_time_weight*molecular_cost)
          call values%add('viscous_dissipation_closure', &
               dt*viscous_time_weight*closure_cost)
          call values%add('viscous_dissipation',dt*viscous_time_weight*state_cost)
          values%objective = values%objective+dt*wv*state_cost
          call rom_quadratic_gradient(state%x,this%viscous_linear%x, &
               this%viscous_quadratic%x,max(this%viscous_domain,tiny(1.0_rp)), &
               state_gradient%x,viscous_quadratic_scale)
          if (enriched) then
             call rom_quadratic_gradient(state%x,this%enriched_viscous_linear%x, &
                  this%enriched_viscous_cross%x, &
                  max(this%viscous_domain,tiny(1.0_rp)),enriched_state_gradient%x, &
                  viscous_quadratic_scale)
             if (step < n_steps) enriched_running_gradient%x(:,step+1) = &
                  enriched_running_gradient%x(:,step+1)+wv*enriched_state_gradient%x
             if (step == n_steps) enriched_terminal_gradient%x = &
                  enriched_terminal_gradient%x+dt*wv*enriched_state_gradient%x
          end if
          if (step < n_steps) running_gradient%x(:,step+1) = &
               running_gradient%x(:,step+1)+wv*state_gradient%x
          if (step == n_steps) terminal_gradient%x = &
               terminal_gradient%x+dt*wv*state_gradient%x
       end if
       if (this%has_brinkman) then
          state_cost = rom_quadratic_value(state,this%brinkman_constant, &
               this%brinkman_linear,this%brinkman_quadratic, &
               this%brinkman_domain)
          call values%add('brinkman_dissipation', &
               dt*brinkman_time_weight*state_cost)
          values%objective = values%objective+dt*wb*state_cost
          call rom_quadratic_gradient(state%x,this%brinkman_linear%x, &
               this%brinkman_quadratic%x,this%brinkman_domain,state_gradient%x)
          if (enriched) then
             call rom_quadratic_gradient(state%x, &
                  this%enriched_brinkman_linear%x, &
                  this%enriched_brinkman_cross%x, &
                  this%brinkman_domain,enriched_state_gradient%x)
             if (step < n_steps) enriched_running_gradient%x(:,step+1) = &
                  enriched_running_gradient%x(:,step+1)+wb*enriched_state_gradient%x
             if (step == n_steps) enriched_terminal_gradient%x = &
                  enriched_terminal_gradient%x+dt*wb*enriched_state_gradient%x
          end if
          if (step < n_steps) running_gradient%x(:,step+1) = &
               running_gradient%x(:,step+1)+wb*state_gradient%x
          if (step == n_steps) terminal_gradient%x = &
               terminal_gradient%x+dt*wb*state_gradient%x
          cost_sum_a%x = cost_sum_a%x+dt*wb*state%x
          do j = 1,state%size()
             do i = 1,state%size()
                cost_sum_aa%x(i,j) = cost_sum_aa%x(i,j)+dt*wb*state%x(i)*state%x(j)
             end do
          end do
          values%cost_total = values%cost_total+dt*wb
       end if
       if (this%has_scalar_mixing) then
          state_cost = rom_quadratic_value(state, &
               this%scalar_mixing_constant%x(1),this%scalar_mixing_linear, &
               this%scalar_mixing_quadratic,this%scalar_mixing_domain)
          call values%add('scalar_mixing',dt*scalar_time_weight*state_cost)
          values%objective = values%objective+dt*ws*state_cost
          call rom_quadratic_gradient(state%x,this%scalar_mixing_linear%x, &
               this%scalar_mixing_quadratic%x, &
               max(this%scalar_mixing_domain,tiny(1.0_rp)),state_gradient%x)
          if (enriched) then
             call rom_quadratic_gradient(state%x, &
                  this%enriched_scalar_mixing_linear%x, &
                  this%enriched_scalar_mixing_cross%x, &
                  max(this%scalar_mixing_domain,tiny(1.0_rp)),enriched_state_gradient%x)
             if (step < n_steps) enriched_running_gradient%x(:,step+1) = &
                  enriched_running_gradient%x(:,step+1)+ws*enriched_state_gradient%x
             if (step == n_steps) enriched_terminal_gradient%x = &
                  enriched_terminal_gradient%x+dt*ws*enriched_state_gradient%x
          end if
          if (step < n_steps) running_gradient%x(:,step+1) = &
               running_gradient%x(:,step+1)+ws*state_gradient%x
          if (step == n_steps) terminal_gradient%x = &
               terminal_gradient%x+dt*ws*state_gradient%x
       end if
    end do
    call neko_scratch_registry%relinquish_vector([state_index, state_gradient_index])
    if (enriched) call neko_scratch_registry%relinquish_vector(enriched_state_gradient_index)
    nullify(state, state_gradient, enriched_state_gradient)
  end subroutine rom_objective_evaluate_trajectory

  !> Read the one supported ROM constraint from the common case JSON.
  subroutine rom_volume_constraint_configure(this, parameters)
    class(rom_volume_constraint_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    type(json_file) :: item
    character(len=:), allocatable :: typ, name, mask_name
    integer :: n_items
    logical :: has_mapping, is_max
    real(kind=rp) :: limit

    call this%free_mask()
    this%mask_name = ''
    call this%configure_policy(.false.,.false.,0.0_rp)
    if (.not. parameters%valid_path('optimization.constraints')) return
    call parameters%info('optimization.constraints', n_children=n_items)
    if (n_items == 0) return
    if (n_items /= 1) call neko_error('rom_mma requires one volume constraint')
    call json_extract_item(parameters, 'optimization.constraints', 1, item)
    call json_get(item, 'type', typ)
    if (trim(typ) /= 'volume') call neko_error('rom_mma only supports a volume constraint')
    call volume_constraint_read_parameters(item,name,mask_name,is_max, &
         limit,has_mapping)
    if (has_mapping) call neko_error( &
         'ROM volume constraint does not support a separate mapping')
    this%mask_name = trim(mask_name)
    call this%configure_policy(.true.,is_max,limit)
  end subroutine rom_volume_constraint_configure

  subroutine rom_volume_constraint_configure_policy(this, enabled, is_max, limit)
    class(rom_volume_constraint_t), intent(inout) :: this
    logical, intent(in) :: enabled, is_max
    real(kind=rp), intent(in) :: limit
    if (.not. enabled .or. (this%enabled .neqv. enabled)) call this%free_mask()
    this%enabled = enabled
    this%is_max = is_max
    this%limit = limit
  end subroutine rom_volume_constraint_configure_policy

  logical function rom_volume_constraint_is_enabled(this)
    class(rom_volume_constraint_t), intent(in) :: this
    rom_volume_constraint_is_enabled = this%enabled
  end function rom_volume_constraint_is_enabled

  logical function rom_volume_constraint_is_maximum(this)
    class(rom_volume_constraint_t), intent(in) :: this
    rom_volume_constraint_is_maximum = this%is_max
  end function rom_volume_constraint_is_maximum

  real(kind=rp) function rom_volume_constraint_limit_value(this)
    class(rom_volume_constraint_t), intent(in) :: this
    rom_volume_constraint_limit_value = this%limit
  end function rom_volume_constraint_limit_value

  subroutine rom_volume_constraint_prepare_mask(this, weights, n)
    class(rom_volume_constraint_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    if (.not. this%enabled) then
       call this%free_mask()
       return
    end if
    call rom_prepare_zone_mask(this%mask_name,n,this%mask)
    this%domain = vector_glsc2(weights,this%mask)
    if (this%domain <= 0.0_rp) call neko_error('ROM volume mask has zero measure')
  end subroutine rom_volume_constraint_prepare_mask

  subroutine rom_volume_constraint_free_mask(this)
    class(rom_volume_constraint_t), intent(inout) :: this
    call this%mask%free()
    this%domain = 0.0_rp
  end subroutine rom_volume_constraint_free_mask

  !> Install a prepared mask and its SEM measure for a synthetic adapter.
  !! Production configuration prepares both together from the registered zone.
  subroutine rom_volume_constraint_set_prepared_mask(this, mask, domain)
    class(rom_volume_constraint_t), intent(inout) :: this
    type(vector_t), intent(in) :: mask
    real(kind=rp), intent(in) :: domain
    call this%free_mask()
    call this%mask%init(mask%size())
    call vector_copy(this%mask,mask)
    this%domain = domain
  end subroutine rom_volume_constraint_set_prepared_mask

  real(kind=rp) function rom_volume_constraint_domain_measure(this)
    class(rom_volume_constraint_t), intent(in) :: this
    rom_volume_constraint_domain_measure = this%domain
  end function rom_volume_constraint_domain_measure

  !> Evaluate the configured inequality using the production sign convention.
  function rom_volume_constraint_value(this, volume) result(value)
    class(rom_volume_constraint_t), intent(in) :: this
    real(kind=rp), intent(in) :: volume
    real(kind=rp) :: value
    if (.not. this%enabled) then
       value = -1.0_rp
    else
       value = volume_constraint_inequality_value(volume,this%domain, &
            this%limit,this%is_max)
    end if
  end function rom_volume_constraint_value

  !> Integrate the raw design over the configured mask and apply its inequality.
  !! vector_glsc3 owns the backend-global reduction; callers must not reduce
  !! this result a second time.
  function rom_volume_constraint_evaluate(this, weights, raw_design) result(value)
    class(rom_volume_constraint_t), intent(in) :: this
    type(vector_t), intent(in) :: weights, raw_design
    real(kind=rp) :: value
    if (.not. this%enabled) then
       value = -1.0_rp
       return
    end if
    if (weights%size() /= this%mask%size() .or. &
         weights%size() /= raw_design%size() .or. this%domain <= 0.0_rp) &
         call neko_error('ROM volume constraint vectors have inconsistent sizes')
    value = this%value(vector_glsc3(weights,this%mask,raw_design))
  end function rom_volume_constraint_evaluate

  !> Fetch and integrate the unfiltered design through this constraint owner.
  function rom_volume_constraint_evaluate_design(this, weights, design) result(value)
    class(rom_volume_constraint_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    class(design_t), intent(in) :: design
    real(kind=rp) :: value
    type(vector_t), pointer :: raw_design
    integer :: raw_index

    if (.not. this%enabled) then
       value = this%value(0.0_rp)
       return
    end if
    select type (design)
    type is (brinkman_design_t)
       call neko_scratch_registry%request_vector(raw_design,raw_index, &
            weights%size(),.true.)
       call design%get_values(raw_design)
    class default
       call neko_error('ROM volume constraint requires a Brinkman design')
    end select
    value = this%evaluate(weights,raw_design)
    call neko_scratch_registry%relinquish_vector(raw_index)
    nullify(raw_design)
  end function rom_volume_constraint_evaluate_design

  !> Return the raw constant MMA density scale before design projection.
  function rom_volume_constraint_gradient_sign(this) result(sign)
    class(rom_volume_constraint_t), intent(in) :: this
    real(kind=rp) :: sign
    sign = 0.0_rp
    if (.not. this%enabled) return
    sign = volume_constraint_density_sign(this%is_max)
  end function rom_volume_constraint_gradient_sign

  !> Return the raw constant MMA density scale for the configured domain.
  !! The design projection applies its existing avg_B convention afterward.
  function rom_volume_constraint_gradient_scale(this) result(scale)
    class(rom_volume_constraint_t), intent(in) :: this
    real(kind=rp) :: scale
    if (this%enabled .and. this%domain <= 0.0_rp) &
         call neko_error('ROM volume constraint has a nonpositive domain measure')
    scale = 0.0_rp
    if (this%enabled) scale = this%gradient_sign()/this%domain
  end function rom_volume_constraint_gradient_scale

  !> Write the production MMA constant-average volume derivative row.
  subroutine rom_volume_constraint_write_gradient(this, sensitivity)
    class(rom_volume_constraint_t), intent(in) :: this
    type(matrix_t), intent(inout) :: sensitivity
    type(vector_t), pointer :: derivative
    integer :: derivative_index, n

    n = sensitivity%get_ncols()
    if (sensitivity%get_nrows() /= 1) &
         call neko_error('ROM volume constraint sensitivity must have one row')
    if (this%enabled .and. this%mask%size() /= n) &
         call neko_error('ROM volume constraint gradient mask has wrong size')
    call neko_scratch_registry%request_vector(derivative,derivative_index,n,.true.)
    if (this%enabled) then
       if (this%domain <= 0.0_rp) &
            call neko_error('ROM volume constraint has a nonpositive domain measure')
       call vector_copy(derivative,this%mask)
       call vector_cmult(derivative,this%gradient_scale())
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_copy(sensitivity%x_d,derivative%x_d,n)
    else
       sensitivity%x(1,:) = derivative%x
    end if
    call neko_scratch_registry%relinquish_vector(derivative_index)
    nullify(derivative)
  end subroutine rom_volume_constraint_write_gradient

  !> Materialize the legacy host-array gradient using the same owner policy.
  subroutine rom_volume_constraint_write_gradient_array(this, gradient)
    class(rom_volume_constraint_t), intent(inout) :: this
    real(kind=rp), intent(out) :: gradient(:)
    if (.not. this%enabled) then
       gradient = 0.0_rp
       return
    end if
    if (size(gradient) /= this%mask%size()) &
         call neko_error('ROM volume gradient array has inconsistent size')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call this%mask%copy_from(DEVICE_TO_HOST,sync=.true.)
    gradient = this%mask%x*this%gradient_scale()
  end subroutine rom_volume_constraint_write_gradient_array

  !> Assemble all terms of the spatial-lift viscous objective.
  !!
  !! For `u = lift + sum(a_j phi_j)`, the unnormalised objective is
  !! `nu * <grad(u),grad(u)>`.  The returned terms are the constant,
  !! lift-linear and modal quadratic contractions before the full-order
  !! factor one-half and objective-domain normalisation are applied.
  !! @param[in] weights SEM quadrature weights.
  !! @param[in] mask Objective-domain mask.
  !! @param[in] viscosity Dynamic viscosity.
  !! @param[in] gradients Mode gradients.
  !! @param[in] lift_gradients Spatial lift gradients.
  !! @param[out] constant Lift-only contraction.
  !! @param[out] linear Lift/mode contraction.
  !! @param[out] quadratic Mode contraction.
  subroutine rom_assemble_viscous_terms(weights, mask, viscosity, gradients, &
       lift_gradients, constant, linear, quadratic)
    type(vector_t), intent(in) :: weights, mask
    real(kind=rp), intent(in) :: viscosity
    type(vector_t), intent(in) :: gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(inout) :: constant, linear
    type(matrix_t), intent(inout) :: quadratic
    type(vector_t), pointer :: effective
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index
    integer :: n, r, i, j, component, direction, linear_offset, quadratic_offset

    n = weights%size(); r = size(gradients,2)
    if (mask%size() /= n .or. size(gradients,1) /= 3 .or. &
         size(gradients,3) /= 3 .or. size(lift_gradients,1) /= 3 .or. &
         size(lift_gradients,2) /= 3) error stop 'ROM viscous lift shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, mask)
    call constant%init(1); call linear%init(r); call quadratic%init(r,r)
    constant%x = 0.0_rp
    linear%x = 0.0_rp
    quadratic%x = 0.0_rp
    linear_offset = 1
    quadratic_offset = linear_offset + r
    allocate(local(1+r+r*r)); local = 0.0_rp
    do component = 1, 3
       do direction = 1, 3
          local(1) = local(1) + viscosity * rom_glsc3_assembly_contribution( &
               lift_gradients(component,direction), effective, &
               lift_gradients(component,direction))
          do i = 1, r
             local(linear_offset+i) = local(linear_offset+i) + viscosity * rom_glsc3_assembly_contribution( &
                  lift_gradients(component,direction), effective, &
                  gradients(component,i,direction))
             do j = 1, r
                local(quadratic_offset+(j-1)*r+i) = &
                     local(quadratic_offset+(j-1)*r+i) + viscosity * &
                     rom_glsc3_assembly_contribution(gradients(component,i,direction), effective, &
                     gradients(component,j,direction))
             end do
          end do
       end do
    end do
    call rom_reduce_buffer(local)
    constant%x(1) = local(1)
    linear%x = local(linear_offset+1:quadratic_offset)
    do j = 1, r
       do i = 1, r
          quadratic%x(i,j) = local(quadratic_offset+(j-1)*r+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector(effective_index)
    nullify(effective)
  end subroutine rom_assemble_viscous_terms

  !> Assemble viscous objective derivatives from an enriched test basis.
  !! `linear` is the lift/enriched cross term and `cross` maps forward trial
  !! coefficients to enriched objective derivatives.
  subroutine rom_assemble_viscous_cross_terms(weights, mask, viscosity, &
       test_gradients, trial_gradients, lift_gradients, linear, cross)
    type(vector_t), intent(in) :: weights, mask
    real(kind=rp), intent(in) :: viscosity
    type(vector_t), intent(in) :: test_gradients(:, :, :), trial_gradients(:, :, :)
    type(vector_t), intent(in) :: lift_gradients(:, :)
    type(vector_t), intent(inout) :: linear
    type(matrix_t), intent(inout) :: cross
    type(vector_t), pointer :: effective
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index, n, re, rf, i, j, component, direction
    integer :: cross_offset

    n = weights%size(); re = size(test_gradients,2); rf = size(trial_gradients,2)
    if (size(test_gradients,1) /= 3 .or. size(test_gradients,3) /= 3 .or. &
         size(trial_gradients,1) /= 3 .or. size(trial_gradients,3) /= 3 .or. &
         size(lift_gradients,1) /= 3 .or. size(lift_gradients,2) /= 3 .or. &
         mask%size() /= n) error stop 'ROM viscous cross objective shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, mask)
    call linear%init(re); call cross%init(re, rf)
    linear%x = 0.0_rp; cross%x = 0.0_rp
    cross_offset = re
    allocate(local(re+re*rf)); local = 0.0_rp
    do i = 1, re
       do component = 1, 3
          do direction = 1, 3
             local(i) = local(i) + viscosity * rom_glsc3_assembly_contribution( &
                  test_gradients(component,i,direction), effective, &
                  lift_gradients(component,direction))
             do j = 1, rf
                local(cross_offset+(j-1)*re+i) = &
                     local(cross_offset+(j-1)*re+i) + viscosity * rom_glsc3_assembly_contribution( &
                     test_gradients(component,i,direction), effective, &
                     trial_gradients(component,j,direction))
             end do
          end do
       end do
    end do
    call rom_reduce_buffer(local)
    linear%x = local(1:re)
    do j = 1, rf
       do i = 1, re
          cross%x(i,j) = local(cross_offset+(j-1)*re+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector(effective_index)
    nullify(effective)
  end subroutine rom_assemble_viscous_cross_terms

  !> Assemble the scalar-mixing objective for a spatial scalar lift.
  !! The full-order functional is
  !!  0.5 / |Omega| * <mask*(phi-phi_ref)^2, B>.
  !! The returned constant, linear and quadratic terms omit the factor
  !! one-half and domain normalisation, matching the velocity objective API.
  subroutine rom_assemble_scalar_mixing_terms(weights, mask, scalar_lift, &
       scalar_modes, scalar_reference_value, constant, linear, quadratic)
    type(vector_t), intent(in) :: weights, mask, scalar_lift
    type(vector_t), intent(in) :: scalar_modes(:)
    real(kind=rp), intent(in) :: scalar_reference_value
    type(vector_t), intent(inout) :: constant, linear
    type(matrix_t), intent(inout) :: quadratic
    type(vector_t), pointer :: effective, offset
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index, offset_index
    integer :: n, r, i, j, quadratic_offset

    n = weights%size(); r = size(scalar_modes)
    if (mask%size() /= n .or. scalar_lift%size() /= n) &
         error stop 'ROM scalar objective shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call neko_scratch_registry%request_vector(offset, offset_index, n, .true.)
    call vector_col3(effective, weights, mask)
    offset = scalar_lift
    call vector_cadd(offset, -scalar_reference_value)
    call constant%init(1); call linear%init(r); call quadratic%init(r,r)
    quadratic_offset = 1+r
    allocate(local(1+r+r*r)); local = 0.0_rp
    local(1) = rom_glsc3_assembly_contribution(offset, effective, offset)
    do i = 1, r
       local(1+i) = rom_glsc3_assembly_contribution(offset, effective, scalar_modes(i))
       do j = 1, r
          local(quadratic_offset+(j-1)*r+i) = rom_glsc3_assembly_contribution(scalar_modes(i), effective, &
               scalar_modes(j))
       end do
    end do
    call rom_reduce_buffer(local)
    constant%x(1) = local(1)
    linear%x = local(2:quadratic_offset)
    do j = 1, r
       do i = 1, r
          quadratic%x(i,j) = local(quadratic_offset+(j-1)*r+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([effective_index, offset_index])
    nullify(effective); nullify(offset)
  end subroutine rom_assemble_scalar_mixing_terms

  !> Assemble scalar-mixing objective derivatives for an enriched basis.
  subroutine rom_assemble_scalar_mixing_cross_terms(weights, mask, scalar_lift, &
       trial_scalar_modes, test_scalar_modes, scalar_reference_value, linear, cross)
    type(vector_t), intent(in) :: weights, mask, scalar_lift
    type(vector_t), intent(in) :: trial_scalar_modes(:), test_scalar_modes(:)
    real(kind=rp), intent(in) :: scalar_reference_value
    type(vector_t), intent(inout) :: linear
    type(matrix_t), intent(inout) :: cross
    type(vector_t), pointer :: effective, offset
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index, offset_index, n, rf, re, i, j

    n = weights%size(); rf = size(trial_scalar_modes); re = size(test_scalar_modes)
    if (mask%size() /= n .or. scalar_lift%size() /= n) &
         error stop 'ROM scalar cross objective shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call neko_scratch_registry%request_vector(offset, offset_index, n, .true.)
    call vector_col3(effective, weights, mask)
    offset = scalar_lift
    call vector_cadd(offset, -scalar_reference_value)
    call linear%init(re); call cross%init(re, rf)
    linear%x = 0.0_rp; cross%x = 0.0_rp
    allocate(local(re+re*rf)); local = 0.0_rp
    do i = 1, re
       local(i) = rom_glsc3_assembly_contribution(test_scalar_modes(i), effective, offset)
       do j = 1, rf
          local(re+(j-1)*re+i) = rom_glsc3_assembly_contribution(test_scalar_modes(i), effective, &
               trial_scalar_modes(j))
       end do
    end do
    call rom_reduce_buffer(local)
    linear%x = local(1:re)
    do j = 1, rf
       do i = 1, re
          cross%x(i,j) = local(re+(j-1)*re+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([effective_index, offset_index])
    nullify(effective); nullify(offset)
  end subroutine rom_assemble_scalar_mixing_cross_terms

  !> Assemble the reduced viscous-dissipation quadratic form.
  subroutine rom_assemble_viscous_quadratic(weights, mask, viscosity, gradients, &
       quadratic)
    type(vector_t), intent(in) :: weights, mask
    real(kind=rp), intent(in) :: viscosity
    type(vector_t), intent(in) :: gradients(:, :, :)
    type(matrix_t), intent(inout) :: quadratic
    type(vector_t), pointer :: effective
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index
    integer :: n, r, i, j, component, direction

    n = weights%size(); r = size(gradients,2)
    if (mask%size() /= n .or. size(gradients,1) /= 3 .or. &
         size(gradients,3) /= 3) error stop 'ROM viscous objective shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, mask)
    call quadratic%init(r, r)
    allocate(local(r*r)); local = 0.0_rp
    do i = 1, r
       do j = 1, r
          do component = 1, 3
             do direction = 1, 3
                local((j-1)*r+i) = local((j-1)*r+i) + viscosity * &
                     rom_glsc3_assembly_contribution(gradients(component,i,direction), effective, &
                     gradients(component,j,direction))
             end do
          end do
       end do
    end do
    call rom_reduce_buffer(local)
    do j = 1, r
       do i = 1, r
          quadratic%x(i,j) = local((j-1)*r+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector(effective_index); nullify(effective)
  end subroutine rom_assemble_viscous_quadratic

  !> Assemble Brinkman dissipation constant, lift-linear and quadratic terms.
  subroutine rom_assemble_brinkman_objective(weights, mask, chi, velocity_modes, &
       lift_velocity, quadratic, lift_linear, constant)
    type(vector_t), intent(in) :: weights, mask, chi
    type(vector_t), intent(in) :: velocity_modes(:, :), lift_velocity(:)
    type(matrix_t), intent(inout) :: quadratic
    type(vector_t), intent(inout) :: lift_linear
    real(kind=rp), intent(out) :: constant
    type(vector_t), pointer :: effective, masked_weights, lift_square
    real(kind=rp), allocatable :: local(:)
    integer :: effective_index, masked_weights_index, lift_square_index
    integer :: n, r, i, j, component

    n = weights%size(); r = size(velocity_modes,2)
    if (mask%size() /= n .or. chi%size() /= n .or. size(velocity_modes,1) /= 3 .or. &
         size(lift_velocity) /= 3) error stop 'ROM Brinkman objective shape mismatch'
    call neko_scratch_registry%request_vector(masked_weights, masked_weights_index, n, .true.)
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call neko_scratch_registry%request_vector(lift_square, lift_square_index, n, .true.)
    call vector_col3(masked_weights, weights, mask)
    call vector_col3(effective, masked_weights, chi)
    call vector_vdot3(lift_square, lift_velocity(1), lift_velocity(2), lift_velocity(3), &
         lift_velocity(1), lift_velocity(2), lift_velocity(3))
    if (quadratic%get_nrows() /= r .or. quadratic%get_ncols() /= r) &
         call quadratic%init(r, r)
    if (lift_linear%size() /= r) call lift_linear%init(r)
    quadratic%x = 0.0_rp
    lift_linear%x = 0.0_rp
    allocate(local(1+r+r*r)); local = 0.0_rp
    local(1) = rom_glsc2_assembly_contribution(effective, lift_square)
    do i = 1, r
       do j = 1, r
          do component = 1, 3
             local(1+r+(j-1)*r+i) = local(1+r+(j-1)*r+i) + rom_glsc3_assembly_contribution( &
                  velocity_modes(component,i), effective, velocity_modes(component,j))
          end do
       end do
       do component = 1, 3
          local(1+i) = local(1+i) + rom_glsc3_assembly_contribution( &
               velocity_modes(component,i), effective, lift_velocity(component))
       end do
    end do
    call rom_reduce_buffer(local)
    constant = local(1)
    lift_linear%x = local(2:1+r)
    do j = 1, r
       do i = 1, r
          quadratic%x(i,j) = local(1+r+(j-1)*r+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([masked_weights_index, effective_index, lift_square_index])
    nullify(masked_weights); nullify(effective); nullify(lift_square)
  end subroutine rom_assemble_brinkman_objective

  !> Assemble Brinkman objective derivatives with enriched test modes.
  subroutine rom_assemble_brinkman_objective_cross(weights, mask, chi, &
       trial_velocity_modes, test_velocity_modes, lift_velocity, cross, lift_linear)
    type(vector_t), intent(in) :: weights, mask, chi
    type(vector_t), intent(in) :: trial_velocity_modes(:, :), test_velocity_modes(:, :)
    type(vector_t), intent(in) :: lift_velocity(:)
    type(matrix_t), intent(inout) :: cross
    type(vector_t), intent(inout) :: lift_linear
    type(vector_t), pointer :: masked_weights, effective
    real(kind=rp), allocatable :: local(:)
    integer :: masked_weights_index, effective_index
    integer :: n, rf, re, i, j, component

    n = weights%size(); rf = size(trial_velocity_modes,2); re = size(test_velocity_modes,2)
    if (size(trial_velocity_modes,1) /= 3 .or. size(test_velocity_modes,1) /= 3 .or. &
         size(lift_velocity) /= 3 .or. mask%size() /= n .or. chi%size() /= n) &
         error stop 'ROM Brinkman cross objective shape mismatch'
    call neko_scratch_registry%request_vector(masked_weights, masked_weights_index, n, .true.)
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(masked_weights, weights, mask)
    call vector_col3(effective, masked_weights, chi)
    if (cross%get_nrows() /= re .or. cross%get_ncols() /= rf) call cross%init(re, rf)
    if (lift_linear%size() /= re) call lift_linear%init(re)
    cross%x = 0.0_rp; lift_linear%x = 0.0_rp
    allocate(local(re+re*rf)); local = 0.0_rp
    do i = 1, re
       do component = 1, 3
          local(i) = local(i) + rom_glsc3_assembly_contribution( &
               test_velocity_modes(component,i), effective, lift_velocity(component))
          do j = 1, rf
             local(re+(j-1)*re+i) = local(re+(j-1)*re+i) + rom_glsc3_assembly_contribution( &
                  test_velocity_modes(component,i), effective, &
                  trial_velocity_modes(component,j))
          end do
       end do
    end do
    call rom_reduce_buffer(local)
    lift_linear%x = local(1:re)
    do j = 1, rf
       do i = 1, re
          cross%x(i,j) = local(re+(j-1)*re+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([masked_weights_index, effective_index])
    nullify(masked_weights); nullify(effective)
  end subroutine rom_assemble_brinkman_objective_cross

  !> Evaluate a lift-expanded reduced quadratic functional.
  !! This shared evaluator owns the common algebra and checks the reduced
  !! dimensions for all physical objective definitions.
  function rom_quadratic_value(state, constant, linear, quadratic, domain) result(value)
    type(vector_t), intent(in) :: state, linear
    real(kind=rp), intent(in) :: constant, domain
    type(matrix_t), intent(in) :: quadratic
    real(kind=rp) :: value
    if (linear%size() /= state%size() .or. quadratic%get_nrows() /= state%size() .or. &
         quadratic%get_ncols() /= state%size()) &
         error stop 'ROM quadratic objective value shape mismatch'
    value = 0.5_rp * (constant + 2.0_rp * dot_product(linear%x, state%x) + &
         dot_product(state%x, matmul(quadratic%x, state%x))) / &
         max(domain, tiny(1.0_rp))
  end function rom_quadratic_value

  !> Apply the existing reduced objective state-gradient convention.
  !! `denominator` is explicit because physical objectives historically use
  !! both a guarded domain and a validated positive domain. `quadratic_scale`
  !! supports the fitted viscous multiplier without changing the matrix action.
  subroutine rom_quadratic_gradient(state, linear, quadratic, denominator, &
       gradient, quadratic_scale)
    real(kind=rp), intent(in) :: state(:), linear(:), quadratic(:, :), denominator
    real(kind=rp), intent(out) :: gradient(:)
    real(kind=rp), intent(in), optional :: quadratic_scale
    real(kind=rp) :: scale
    if (size(linear) /= size(gradient) .or. &
         any(shape(quadratic) /= [size(gradient),size(state)])) &
         error stop 'ROM quadratic gradient shape mismatch'
    scale = 1.0_rp
    if (present(quadratic_scale)) scale = quadratic_scale
    gradient = (linear+scale*matmul(quadratic,state))/denominator
  end subroutine rom_quadratic_gradient

  !> Return the normalized left-rectangle weight at one ROM time sample.
  real(kind=rp) function rom_objective_time_weight(start_time,end_time, &
       time_value,measure,dt) result(value)
    real(kind=rp), intent(in) :: start_time,end_time,time_value,measure,dt
    value = 0.0_rp
    if (measure > 0.0_rp .and. functional_window_contains(start_time, &
         end_time,time_value,dt)) value = 1.0_rp/measure
  end function rom_objective_time_weight

  !> Assemble the direct Brinkman objective derivative with respect to design.
  subroutine rom_brinkman_density(weights, mask, lift_velocity, velocity_modes, &
       state, domain, density)
    type(vector_t), intent(in) :: weights, mask, lift_velocity(:), state
    type(vector_t), intent(in) :: velocity_modes(:, :)
    real(kind=rp), intent(in) :: domain
    type(vector_t), intent(inout) :: density
    type(vector_t), pointer :: velocity_u, velocity_v, velocity_w
    type(vector_t), pointer :: speed_square, masked_speed
    integer :: velocity_index(3), speed_square_index, masked_speed_index
    integer :: n, r, component, i

    n = weights%size(); r = size(velocity_modes,2)
    if (mask%size() /= n .or. size(lift_velocity) /= 3 .or. state%size() /= r .or. &
         size(velocity_modes,1) /= 3) error stop 'ROM Brinkman density shape mismatch'
    do component = 1, 3
       select case (component)
       case (1)
          call neko_scratch_registry%request_vector(velocity_u, velocity_index(component), n, .true.)
          velocity_u = lift_velocity(component)
       case (2)
          call neko_scratch_registry%request_vector(velocity_v, velocity_index(component), n, .true.)
          velocity_v = lift_velocity(component)
       case (3)
          call neko_scratch_registry%request_vector(velocity_w, velocity_index(component), n, .true.)
          velocity_w = lift_velocity(component)
       end select
       do i = 1, r
          select case (component)
          case (1)
             call vector_add2s2(velocity_u, velocity_modes(component,i), state%x(i))
          case (2)
             call vector_add2s2(velocity_v, velocity_modes(component,i), state%x(i))
          case (3)
             call vector_add2s2(velocity_w, velocity_modes(component,i), state%x(i))
          end select
       end do
    end do
    call neko_scratch_registry%request_vector(speed_square, speed_square_index, n, .true.)
    call neko_scratch_registry%request_vector(masked_speed, masked_speed_index, n, .true.)
    call density%init(n)
    call vector_vdot3(speed_square, velocity_u, velocity_v, velocity_w, &
         velocity_u, velocity_v, velocity_w)
    call vector_col3(masked_speed, mask, speed_square)
    call vector_cmult(masked_speed, 0.5_rp / max(domain, tiny(1.0_rp)))
    density = masked_speed
    do component = 1, 3
       call neko_scratch_registry%relinquish_vector(velocity_index(component))
    end do
    call neko_scratch_registry%relinquish_vector([speed_square_index, masked_speed_index])
    nullify(velocity_u); nullify(velocity_v); nullify(velocity_w)
    nullify(speed_square); nullify(masked_speed)
  end subroutine rom_brinkman_density

  !> Build a local binary mask from an optional registered point zone.
  subroutine rom_prepare_zone_mask(name, n, mask)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    type(vector_t), intent(inout) :: mask
    class(point_zone_t), pointer :: zone
    call mask%init(n)
    mask = 1.0_rp
    if (len_trim(name) == 0) return
    zone => neko_point_zone_registry%get_point_zone(trim(name))
    mask = 0.0_rp
    mask%x(zone%mask%get()) = 1.0_rp
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call mask%copy_from(HOST_TO_DEVICE,sync=.true.)
  end subroutine rom_prepare_zone_mask

end module rom_objectives
