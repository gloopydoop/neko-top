!> Abstract ROM objective contracts and shared reduced quadratic adapter code.
module rom_objective_components
  use num_types, only: rp, i8
  use vector, only: vector_t
  use matrix, only: matrix_t
  use vector_math, only: vector_vdot3, vector_add2s2, vector_col3, &
       vector_add2, vector_cmult, vector_cmult2, vector_copy, vector_glsc2
  use scratch_registry, only: neko_scratch_registry
  use json_file_module, only: json_file
  use problem, only: problem_t
  use objective, only: objective_rom_definition_t
  use rom_objectives, only: rom_objective_values_t, &
       rom_objective_pullback_moments_t, rom_quadratic_objective_data_t, &
       rom_prepare_zone_mask, rom_objective_assemble_viscous_operators, &
       rom_objective_assemble_scalar_operators, rom_objective_assemble_brinkman, &
       rom_objective_assemble_enriched_brinkman, &
       rom_objective_evaluate_viscous_trajectory, &
       rom_objective_evaluate_brinkman_trajectory, &
       rom_objective_evaluate_scalar_trajectory, &
       rom_objective_prepare_viscous_moments, &
       rom_objective_prepare_brinkman_moments
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t
  use neko_config, only: NEKO_BCKND_DEVICE
  use utils, only: neko_error
  implicit none
  private
  public :: rom_objective_t, rom_quadratic_objective_t
  public :: rom_viscous_objective_t, rom_brinkman_objective_t
  public :: rom_scalar_mixing_objective_t, rom_scalar_objective_cache_t
  public :: rom_objective_values_t

  type, abstract :: rom_objective_t
     private
     type(rom_quadratic_objective_data_t) :: reduced_data
     character(len=80) :: instance_name = ''
     character(len=80) :: source_name = ''
     character(len=80) :: mask_name = ''
     type(vector_t) :: mask
     real(kind=rp) :: domain = 0.0_rp
     real(kind=rp) :: weight = 0.0_rp, window_start = 0.0_rp
     real(kind=rp) :: window_end = huge(0.0_rp)
     type(rom_objective_values_t) :: values
   contains
     procedure(rom_objective_kind_if), deferred, public :: kind
     procedure(rom_objective_initialize_if), deferred, public :: initialize
     procedure, non_overridable, public :: initialize_identity => &
          rom_objective_initialize_identity
     procedure, public :: free => rom_objective_free
     procedure, public :: free_specific => rom_objective_free_specific
     procedure, non_overridable, public :: get_instance_name => rom_objective_get_name
     procedure, non_overridable, public :: matches_definition => &
          rom_objective_matches_definition
     procedure, public :: set_instance_name => rom_objective_set_name
     procedure, public :: append_instance_suffix => rom_objective_append_name_suffix
     procedure, public :: get_value => rom_objective_get_value
     procedure, public :: get_domain => rom_objective_get_domain
     procedure, public :: basis_workspace_arrays => &
          rom_objective_basis_workspace_arrays
     procedure, public :: set_weight => rom_objective_set_weight
     procedure, public :: set_window => rom_objective_set_window
     procedure, public :: set_prepared_mask => rom_objective_set_prepared_mask
     procedure, public :: apply_mask => rom_objective_apply_mask
     procedure, public :: set_quadratic_terms => rom_objective_set_quadratic_terms
     procedure, public :: fit_window => rom_objective_fit_window
     procedure, public :: record_evaluation => rom_objective_record_evaluation
     procedure, public :: record_direct_moments => &
          rom_objective_record_direct_moments
     procedure, public :: reset_scalar_cache_hit => &
          rom_objective_reset_scalar_cache_hit
     procedure, public :: get_log_size => rom_objective_get_log_size
     procedure, public :: get_log_headers => rom_objective_get_log_headers
     procedure, public :: get_log_values => rom_objective_get_log_values
     procedure, public :: requires_scalar_state => rom_objective_requires_scalar_state
     procedure, public :: get_weight => rom_objective_get_weight
     procedure, public :: get_window_start => rom_objective_get_window_start
     procedure, public :: prepare_masks => rom_objective_prepare_masks
     procedure, public :: free_masks => rom_objective_free_masks
     procedure, public :: invalidate_cache => rom_objective_invalidate_cache
     procedure, public :: prepare_basis_cotangents => &
          rom_objective_prepare_basis_cotangents
     procedure, public :: get_scalar_cache_hit => rom_objective_get_scalar_cache_hit
     procedure(rom_objective_assemble_if), deferred, public :: assemble_reduced
     procedure, public :: assemble_design_dependent => &
          rom_objective_assemble_design_dependent
     procedure(rom_objective_evaluate_if), deferred, public :: evaluate_trajectory
     procedure(rom_objective_direct_if), deferred, public :: accumulate_direct_density
     procedure(rom_objective_basis_if), deferred, public :: accumulate_basis_cotangent
  end type rom_objective_t

  !> Mathematical family using the shared reduced quadratic representation.
  !! Each adapter instance owns its own coefficient bundle in the base owner.
  type, abstract, extends(rom_objective_t) :: rom_quadratic_objective_t
   contains
  end type rom_quadratic_objective_t

  !> Revision key for the scalar-mixing functional's reduced coefficient cache.
  !! The concrete scalar objective owns this state; governing operators have a
  !! separate cache with its own lifetime and key.
  type :: rom_scalar_objective_cache_t
     private
     logical :: valid = .false.
     integer :: forward_rank = 0, test_rank = 0
     integer(i8) :: basis_value_revision = -1_i8
     integer(i8) :: basis_storage_revision = -1_i8
     integer(i8) :: lift_revision = -1_i8
     real(kind=rp) :: hit = 0.0_rp
   contains
     procedure, public :: can_reuse => rom_scalar_cache_can_reuse
     procedure, public :: retain => rom_scalar_cache_retain
     procedure, public :: invalidate => rom_scalar_cache_invalidate
     procedure, public :: record_hit => rom_scalar_cache_record_hit
     procedure, public :: get_hit => rom_scalar_cache_get_hit
     procedure, public :: reset_hit => rom_scalar_cache_reset_hit
  end type rom_scalar_objective_cache_t

  type, extends(rom_quadratic_objective_t) :: rom_viscous_objective_t
     private
     type(rom_objective_pullback_moments_t) :: basis_moments
   contains
     procedure :: kind => rom_viscous_kind
     procedure :: initialize => rom_viscous_initialize
     procedure :: assemble_reduced => rom_viscous_assemble_operators
     procedure :: evaluate_trajectory => rom_viscous_evaluate_trajectory
     procedure :: accumulate_direct_density => rom_viscous_no_direct_density
     procedure :: accumulate_basis_cotangent => rom_viscous_basis_cotangent
     procedure :: prepare_basis_cotangents => rom_viscous_prepare_basis_cotangents
     procedure :: basis_workspace_arrays => rom_viscous_basis_workspace_arrays
     procedure :: free_specific => rom_viscous_free_specific
  end type rom_viscous_objective_t

  type, extends(rom_quadratic_objective_t) :: rom_brinkman_objective_t
     private
     type(rom_objective_pullback_moments_t) :: basis_moments
     real(kind=rp) :: direct_cost_total = 0.0_rp
     logical :: has_direct_moments = .false.
     type(vector_t) :: direct_cost_sum_a
     type(matrix_t) :: direct_cost_sum_aa
   contains
     procedure :: kind => rom_brinkman_kind
     procedure :: initialize => rom_brinkman_initialize
     procedure :: assemble_reduced => rom_brinkman_assemble_operators
     procedure :: evaluate_trajectory => rom_brinkman_evaluate_trajectory
     procedure :: accumulate_direct_density => rom_quadratic_direct_density
     procedure :: accumulate_basis_cotangent => rom_brinkman_basis_cotangent
     procedure :: prepare_basis_cotangents => rom_brinkman_prepare_basis_cotangents
     procedure :: assemble_design_dependent => &
          rom_brinkman_assemble_design_dependent
     procedure :: basis_workspace_arrays => rom_brinkman_basis_workspace_arrays
     procedure :: free_specific => rom_brinkman_free_specific
     procedure :: record_direct_moments => rom_brinkman_record_direct_moments
  end type rom_brinkman_objective_t

  type, extends(rom_quadratic_objective_t) :: rom_scalar_mixing_objective_t
     private
     type(rom_scalar_objective_cache_t) :: reduced_cache
     real(kind=rp) :: reference_value = 0.5_rp
   contains
     procedure :: kind => rom_scalar_mixing_kind
     procedure :: initialize => rom_scalar_mixing_initialize
     procedure :: assemble_reduced => rom_scalar_assemble_operators
     procedure :: evaluate_trajectory => rom_scalar_evaluate_trajectory
     procedure :: accumulate_direct_density => rom_scalar_no_direct_density
     procedure :: accumulate_basis_cotangent => rom_scalar_no_basis_cotangent
     procedure :: prepare_basis_cotangents => rom_scalar_prepare_basis_cotangents
     procedure :: requires_scalar_state => rom_scalar_requires_state
     procedure :: get_scalar_cache_hit => rom_scalar_get_cache_hit
     procedure :: reset_scalar_cache_hit => rom_scalar_reset_cache_hit
     procedure :: invalidate_cache => rom_scalar_invalidate_cache
  end type rom_scalar_mixing_objective_t

  abstract interface
     subroutine rom_objective_initialize_if(this, definition)
       import :: rom_objective_t, objective_rom_definition_t
       class(rom_objective_t), intent(inout) :: this
       type(objective_rom_definition_t), intent(in) :: definition
     end subroutine rom_objective_initialize_if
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
     subroutine rom_objective_assemble_if(this, basis, weights, lift, &
          viscosity, constrained_enriched)
       import :: rom_objective_t, rom_basis_t, vector_t, &
            rom_lift_t, rp
       class(rom_objective_t), intent(inout) :: this
       type(rom_basis_t), intent(in) :: basis
       type(vector_t), intent(in) :: weights
       type(rom_lift_t), intent(in) :: lift
       real(kind=rp), intent(in) :: viscosity
       logical, intent(in) :: constrained_enriched
     end subroutine rom_objective_assemble_if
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

  logical function rom_scalar_cache_can_reuse(this, forward_rank, test_rank, &
       value_revision, storage_revision, lift_revision) result(reusable)
    class(rom_scalar_objective_cache_t), intent(in) :: this
    integer, intent(in) :: forward_rank, test_rank
    integer(i8), intent(in) :: value_revision, storage_revision, lift_revision
    reusable = this%valid .and. this%forward_rank == forward_rank .and. &
         this%test_rank == test_rank .and. &
         this%basis_value_revision == value_revision .and. &
         this%basis_storage_revision == storage_revision .and. &
         this%lift_revision == lift_revision
  end function rom_scalar_cache_can_reuse

  subroutine rom_scalar_cache_retain(this, forward_rank, test_rank, eligible, &
       value_revision, storage_revision, lift_revision)
    class(rom_scalar_objective_cache_t), intent(inout) :: this
    integer, intent(in) :: forward_rank, test_rank
    logical, intent(in) :: eligible
    integer(i8), intent(in) :: value_revision, storage_revision, lift_revision
    this%valid = eligible
    this%forward_rank = forward_rank
    this%test_rank = test_rank
    this%basis_value_revision = value_revision
    this%basis_storage_revision = storage_revision
    this%lift_revision = lift_revision
  end subroutine rom_scalar_cache_retain

  subroutine rom_scalar_cache_invalidate(this)
    class(rom_scalar_objective_cache_t), intent(inout) :: this
    this%valid = .false.
    this%forward_rank = 0
    this%test_rank = 0
    this%basis_value_revision = -1_i8
    this%basis_storage_revision = -1_i8
    this%lift_revision = -1_i8
  end subroutine rom_scalar_cache_invalidate

  subroutine rom_scalar_cache_record_hit(this, hit)
    class(rom_scalar_objective_cache_t), intent(inout) :: this
    logical, intent(in) :: hit
    this%hit = merge(1.0_rp,0.0_rp,hit)
  end subroutine rom_scalar_cache_record_hit

  real(kind=rp) function rom_scalar_cache_get_hit(this)
    class(rom_scalar_objective_cache_t), intent(in) :: this
    rom_scalar_cache_get_hit = this%hit
  end function rom_scalar_cache_get_hit

  subroutine rom_scalar_cache_reset_hit(this)
    class(rom_scalar_objective_cache_t), intent(inout) :: this
    this%hit = 0.0_rp
  end subroutine rom_scalar_cache_reset_hit

  subroutine rom_objective_initialize_identity(this, definition)
    class(rom_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    if (trim(definition%kind) /= trim(this%kind())) &
         call neko_error('ROM objective factory returned a mismatched adapter')
    if (.not. definition%supported) call neko_error( &
         'unsupported FOM objective in ROM: '//trim(definition%kind))
    call this%invalidate_cache()
    call this%free_masks()
    call this%reduced_data%free()
    this%instance_name = definition%kind
    this%source_name = definition%kind
    this%weight = definition%weight
    this%window_start = real(definition%start_time,rp)
    this%window_end = real(definition%end_time,rp)
    this%mask_name = definition%mask_name
    if (allocated(definition%name)) then
       if (len_trim(definition%name) > 0) then
          this%instance_name = definition%name
          this%source_name = definition%name
       end if
    end if
  end subroutine rom_objective_initialize_identity

  !> Ensure continuation refresh still refers to this exact FOM objective.
  !! Kind alone is insufficient when the list contains repeated objectives
  !! with different names, masks, or windows.
  logical function rom_objective_matches_definition(this, definition)
    class(rom_objective_t), intent(in) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    character(len=80) :: definition_name

    definition_name = definition%kind
    if (allocated(definition%name)) then
       if (len_trim(definition%name) > 0) definition_name = definition%name
    end if
    rom_objective_matches_definition = definition%supported .and. &
         .not. definition%auxiliary .and. &
         trim(definition%kind) == trim(this%kind()) .and. &
         trim(definition_name) == trim(this%source_name) .and. &
         trim(definition%mask_name) == trim(this%mask_name) .and. &
         real(definition%start_time,rp) == this%window_start .and. &
         real(definition%end_time,rp) == this%window_end
  end function rom_objective_matches_definition

  subroutine rom_viscous_initialize(this, definition)
    class(rom_viscous_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    call this%initialize_identity(definition)
    if (trim(definition%kind) /= 'viscous_dissipation') &
         call neko_error('viscous ROM adapter received an unsupported FOM definition')
  end subroutine rom_viscous_initialize

  subroutine rom_brinkman_initialize(this, definition)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    call this%initialize_identity(definition)
    if (trim(definition%kind) /= 'brinkman_dissipation') &
         call neko_error('Brinkman ROM adapter received an unsupported FOM definition')
    if (definition%dealias_sensitivity .or. definition%dealias_forcing) &
         call neko_error('ROM Brinkman objective requires identical '// &
         'native-GLL dealias_sensitivity=false and dealias_forcing=false')
  end subroutine rom_brinkman_initialize

  subroutine rom_scalar_mixing_initialize(this, definition)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    call this%initialize_identity(definition)
    if (trim(definition%kind) /= 'scalar_mixing') &
         call neko_error('scalar-mixing ROM adapter received an unsupported FOM definition')
    this%reference_value = definition%scalar_reference
  end subroutine rom_scalar_mixing_initialize

  subroutine rom_viscous_assemble_operators(this, basis, weights, &
       lift, viscosity, constrained_enriched)
    class(rom_viscous_objective_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    call this%reduced_data%prepare(basis%rank_forward, &
         merge(basis%test_rank(),0,constrained_enriched),constrained_enriched)
    call rom_objective_assemble_viscous_operators(this%reduced_data,basis,weights, &
         this%mask, &
         lift,viscosity,constrained_enriched)
  end subroutine rom_viscous_assemble_operators

  subroutine rom_brinkman_assemble_operators(this, basis, weights, &
       lift, viscosity, constrained_enriched)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    call this%reduced_data%prepare(basis%rank_forward, &
         merge(basis%test_rank(),0,constrained_enriched),constrained_enriched)
  end subroutine rom_brinkman_assemble_operators

  subroutine rom_scalar_assemble_operators(this, basis, weights, &
       lift, viscosity, constrained_enriched)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
    integer :: forward_rank, test_rank
    logical :: reuse_scalar, cache_eligible
    forward_rank = basis%rank_forward
    test_rank = merge(basis%test_rank(),0,constrained_enriched)
    cache_eligible = NEKO_BCKND_DEVICE .eq. 0
    reuse_scalar = cache_eligible .and. this%reduced_cache%can_reuse( &
         forward_rank,test_rank,basis%scalar_value_revision, &
         basis%scalar_storage_revision,lift%scalar_staging_revision)
    call this%reduced_cache%record_hit(reuse_scalar)
    call this%reduced_data%prepare(forward_rank,test_rank,constrained_enriched, &
         preserve=reuse_scalar)
    call rom_objective_assemble_scalar_operators(this%reduced_data,basis,weights, &
         this%mask,lift,this%reference_value,constrained_enriched,reuse_scalar)
    call this%reduced_cache%retain(forward_rank,test_rank,cache_eligible, &
         basis%scalar_value_revision,basis%scalar_storage_revision, &
         lift%scalar_staging_revision)
  end subroutine rom_scalar_assemble_operators

  subroutine rom_viscous_evaluate_trajectory(this, states, time_start, time_end, &
       dt, n_steps, eddy_viscosity, enriched, running_gradient, &
       terminal_gradient, enriched_running_gradient, enriched_terminal_gradient, &
       cost_sum_a, cost_sum_aa, values)
    class(rom_viscous_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,time_end,dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient,enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient,enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    call rom_objective_evaluate_viscous_trajectory(this%reduced_data, &
         states,time_start,time_end, &
         dt,n_steps,this%get_weight(),this%window_start,this%window_end, &
         this%domain,eddy_viscosity,enriched,running_gradient,terminal_gradient, &
         enriched_running_gradient,enriched_terminal_gradient,cost_sum_a, &
         cost_sum_aa,values)
  end subroutine rom_viscous_evaluate_trajectory

  subroutine rom_brinkman_evaluate_trajectory(this, states, time_start, time_end, &
       dt, n_steps, eddy_viscosity, enriched, running_gradient, &
       terminal_gradient, enriched_running_gradient, enriched_terminal_gradient, &
       cost_sum_a, cost_sum_aa, values)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,time_end,dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient,enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient,enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    call rom_objective_evaluate_brinkman_trajectory(this%reduced_data, &
         states,time_start,time_end, &
         dt,n_steps,this%get_weight(),this%window_start,this%window_end, &
         this%domain,enriched,running_gradient,terminal_gradient, &
         enriched_running_gradient,enriched_terminal_gradient,cost_sum_a, &
         cost_sum_aa,values)
  end subroutine rom_brinkman_evaluate_trajectory

  subroutine rom_scalar_evaluate_trajectory(this, states, time_start, time_end, &
       dt, n_steps, eddy_viscosity, enriched, running_gradient, &
       terminal_gradient, enriched_running_gradient, enriched_terminal_gradient, &
       cost_sum_a, cost_sum_aa, values)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,time_end,dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient,enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient,enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    call rom_objective_evaluate_scalar_trajectory(this%reduced_data, &
         states,time_start,time_end, &
         dt,n_steps,this%get_weight(),this%window_start,this%window_end, &
         this%domain,enriched,running_gradient,terminal_gradient, &
         enriched_running_gradient,enriched_terminal_gradient,cost_sum_a, &
         cost_sum_aa,values)
  end subroutine rom_scalar_evaluate_trajectory

  subroutine rom_objective_free(this)
    class(rom_objective_t), intent(inout) :: this
    call this%invalidate_cache()
    call this%free_specific()
    call this%free_masks()
    call this%reduced_data%free()
    call this%values%reset()
    this%instance_name = ''
  end subroutine rom_objective_free

  subroutine rom_objective_free_specific(this)
    class(rom_objective_t), intent(inout) :: this
  end subroutine rom_objective_free_specific

  subroutine rom_objective_record_direct_moments(this, values, cost_sum_a, &
       cost_sum_aa)
    class(rom_objective_t), intent(inout) :: this
    type(rom_objective_values_t), intent(in) :: values
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
  end subroutine rom_objective_record_direct_moments

  function rom_objective_get_name(this) result(name)
    class(rom_objective_t), intent(in) :: this
    character(len=:), allocatable :: name
    name = trim(this%instance_name)
  end function rom_objective_get_name

  subroutine rom_objective_set_name(this, name)
    class(rom_objective_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    this%instance_name = name
  end subroutine rom_objective_set_name

  subroutine rom_objective_append_name_suffix(this, suffix)
    class(rom_objective_t), intent(inout) :: this
    character(len=*), intent(in) :: suffix
    this%instance_name = trim(this%instance_name)//trim(suffix)
  end subroutine rom_objective_append_name_suffix

  real(kind=rp) function rom_objective_get_value(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_value = this%values%get(this%kind())
  end function rom_objective_get_value

  real(kind=rp) function rom_objective_get_domain(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_domain = this%domain
  end function rom_objective_get_domain

  integer function rom_objective_basis_workspace_arrays(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_basis_workspace_arrays = 0
  end function rom_objective_basis_workspace_arrays

  integer function rom_viscous_basis_workspace_arrays(this)
    class(rom_viscous_objective_t), intent(in) :: this
    rom_viscous_basis_workspace_arrays = this%basis_moments%allocated_arrays()
  end function rom_viscous_basis_workspace_arrays

  integer function rom_brinkman_basis_workspace_arrays(this)
    class(rom_brinkman_objective_t), intent(in) :: this
    rom_brinkman_basis_workspace_arrays = this%basis_moments%allocated_arrays()
  end function rom_brinkman_basis_workspace_arrays

  subroutine rom_objective_set_weight(this, weight)
    class(rom_objective_t), intent(inout) :: this
    real(kind=rp), intent(in) :: weight
    this%weight = weight
  end subroutine rom_objective_set_weight

  subroutine rom_objective_set_window(this, start_time, end_time)
    class(rom_objective_t), intent(inout) :: this
    real(kind=rp), intent(in) :: start_time, end_time
    this%window_start = start_time
    this%window_end = end_time
  end subroutine rom_objective_set_window

  subroutine rom_objective_set_prepared_mask(this, mask, domain)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: mask
    real(kind=rp), intent(in) :: domain
    if (this%mask%size() /= mask%size()) call this%mask%init(mask%size())
    call vector_copy(this%mask,mask)
    this%domain = domain
  end subroutine rom_objective_set_prepared_mask

  subroutine rom_objective_apply_mask(this, values, masked_values)
    class(rom_objective_t), intent(in) :: this
    type(vector_t), intent(in) :: values
    type(vector_t), intent(inout) :: masked_values
    if (this%mask%size() == 0) then
       if (masked_values%size() /= values%size()) &
            call masked_values%init(values%size())
       masked_values%x = 0.0_rp
    else
       call vector_col3(masked_values,this%mask,values)
    end if
  end subroutine rom_objective_apply_mask

  subroutine rom_objective_set_quadratic_terms(this, constant, linear, quadratic)
    class(rom_objective_t), intent(inout) :: this
    real(kind=rp), intent(in) :: constant, linear(:), quadratic(:,:)
    call this%reduced_data%set_terms(constant,linear,quadratic)
  end subroutine rom_objective_set_quadratic_terms

  subroutine rom_objective_fit_window(this, time_start, time_end, fit_start, fit_end)
    class(rom_objective_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_start, time_end
    real(kind=rp), intent(out) :: fit_start, fit_end
    fit_start = this%window_start
    fit_end = this%window_end
    if (fit_end <= fit_start) then
       fit_start = time_start
       fit_end = time_end
    end if
    fit_start = max(fit_start,time_start)
    fit_end = min(fit_end,time_end)
  end subroutine rom_objective_fit_window

  subroutine rom_objective_reset_scalar_cache_hit(this)
    class(rom_objective_t), intent(inout) :: this
  end subroutine rom_objective_reset_scalar_cache_hit

  subroutine rom_objective_record_evaluation(this, values, cost_sum_a, cost_sum_aa)
    class(rom_objective_t), intent(inout) :: this
    type(rom_objective_values_t), intent(in) :: values
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    call this%record_direct_moments(values,cost_sum_a,cost_sum_aa)
    this%values = values
  end subroutine rom_objective_record_evaluation

  integer function rom_objective_get_log_size(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_log_size = 2
  end function rom_objective_get_log_size

  subroutine rom_objective_get_log_headers(this, headers)
    class(rom_objective_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    ! Preserve the authoritative FOM functional labels, including repeated
    ! labels for multiple instances of one objective type. `instance_name`
    ! remains unique inside the reduced list for value accumulation.
    if (size(headers) > 0) headers(1) = trim(this%source_name)
    if (size(headers) > 1) headers(2) = trim(this%source_name)//'.weight'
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
    rom_objective_get_weight = this%weight
  end function rom_objective_get_weight

  real(kind=rp) function rom_objective_get_window_start(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_window_start = this%window_start
  end function rom_objective_get_window_start


  subroutine rom_quadratic_direct_density(this, basis, lift, cost_total, &
       cost_sum_a, cost_sum_aa, density)
    class(rom_brinkman_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
    if (this%has_direct_moments) then
       call rom_brinkman_direct_design_density(this,basis,lift, &
            this%direct_cost_total,this%direct_cost_sum_a, &
            this%direct_cost_sum_aa,density)
    else
       call rom_brinkman_direct_design_density(this,basis,lift, &
            cost_total,cost_sum_a,cost_sum_aa,density)
    end if
  end subroutine rom_quadratic_direct_density

  subroutine rom_brinkman_record_direct_moments(this, values, cost_sum_a, &
       cost_sum_aa)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(rom_objective_values_t), intent(in) :: values
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    this%direct_cost_total = values%cost_total
    this%has_direct_moments = .true.
    if (this%direct_cost_sum_a%size() /= cost_sum_a%size()) &
         call this%direct_cost_sum_a%init(cost_sum_a%size())
    if (this%direct_cost_sum_aa%get_nrows() /= cost_sum_aa%get_nrows() .or. &
         this%direct_cost_sum_aa%get_ncols() /= cost_sum_aa%get_ncols()) &
         call this%direct_cost_sum_aa%init( &
         cost_sum_aa%get_nrows(),cost_sum_aa%get_ncols())
    this%direct_cost_sum_a%x = cost_sum_a%x
    this%direct_cost_sum_aa%x = cost_sum_aa%x
  end subroutine rom_brinkman_record_direct_moments

  subroutine rom_viscous_free_specific(this)
    class(rom_viscous_objective_t), intent(inout) :: this
    call this%basis_moments%free()
  end subroutine rom_viscous_free_specific

  subroutine rom_brinkman_free_specific(this)
    class(rom_brinkman_objective_t), intent(inout) :: this
    call this%basis_moments%free()
    call this%direct_cost_sum_a%free()
    call this%direct_cost_sum_aa%free()
    this%direct_cost_total = 0.0_rp
    this%has_direct_moments = .false.
  end subroutine rom_brinkman_free_specific

  !> Brinkman objective's direct derivative with respect to the design field.
  !! Its temporal quadratic moments are supplied by the common functional
  !! accumulator; this adapter owns the objective-specific spatial contraction.
  subroutine rom_brinkman_direct_design_density(this, basis, lift, cost_total, &
       cost_sum_a, cost_sum_aa, density)
    class(rom_brinkman_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
    type(vector_t), pointer :: lift_square, direct, masked_direct, mode_sum
    type(vector_t), pointer :: product, component_sum
    integer :: n, r, lift_square_index, direct_index, masked_index
    integer :: mode_sum_index, product_index, component_sum_index
    integer :: j, c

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
          call vector_col3(component_sum,basis%velocity_modes(1,j), &
               basis%velocity_modes(1,c))
          call vector_col3(product,basis%velocity_modes(2,j),basis%velocity_modes(2,c))
          call vector_add2(component_sum,product)
          call vector_col3(product,basis%velocity_modes(3,j),basis%velocity_modes(3,c))
          call vector_add2(component_sum,product)
          call vector_add2s2(direct,component_sum,cost_sum_aa%x(j,c))
       end do
    end do
    call this%apply_mask(direct,masked_direct)
    call vector_cmult(masked_direct,0.5_rp/max( &
         this%domain,tiny(1.0_rp)))
    call vector_add2(density,masked_direct)
    call neko_scratch_registry%relinquish_vector([lift_square_index,direct_index, &
         masked_index,mode_sum_index,product_index,component_sum_index])
    nullify(lift_square,direct,masked_direct,mode_sum,product,component_sum)
  end subroutine rom_brinkman_direct_design_density

  subroutine rom_viscous_no_direct_density(this,basis,lift,cost_total, &
       cost_sum_a,cost_sum_aa,density)
    class(rom_viscous_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
  end subroutine rom_viscous_no_direct_density

  subroutine rom_scalar_no_direct_density(this,basis,lift,cost_total, &
       cost_sum_a,cost_sum_aa,density)
    class(rom_scalar_mixing_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
  end subroutine rom_scalar_no_direct_density

  subroutine rom_scalar_no_basis_cotangent(this,basis,lift,chi,mode_value, &
       mode_gradient,product,product_two)
    class(rom_scalar_mixing_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:),mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product,product_two
  end subroutine rom_scalar_no_basis_cotangent

  subroutine rom_viscous_basis_cotangent(this,basis,lift,chi,mode_value, &
       mode_gradient,product,product_two)
    class(rom_viscous_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:),mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product,product_two
    integer :: r,i,j,c,d
    r=size(basis%velocity_modes,2)
    if (size(mode_gradient,1)/=3 .or. size(mode_gradient,2)/=r .or. &
         size(mode_gradient,3)/=3 .or. &
         size(this%basis_moments%first)/=r .or. &
         any(shape(this%basis_moments%second)/=[r,r])) &
         call neko_error('viscous adaptive basis cotangent dimensions are inconsistent')
    do i=1,r
       do c=1,3
          do d=1,3
             call this%apply_mask( &
                  lift%gradient_vectors(c,d),product)
             call vector_add2s2(mode_gradient(c,i,d),product, &
                  this%basis_moments%first(i))
             do j=1,r
                call this%apply_mask( &
                     basis%velocity_gradients(c,j,d),product)
                call vector_add2s2(mode_gradient(c,i,d),product, &
                     this%basis_moments%second(i,j))
             end do
          end do
       end do
    end do
  end subroutine rom_viscous_basis_cotangent

  subroutine rom_brinkman_basis_cotangent(this,basis,lift,chi,mode_value, &
       mode_gradient,product,product_two)
    class(rom_brinkman_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:),mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product,product_two
    integer :: r,i,j,c
    r=size(basis%velocity_modes,2)
    if (size(mode_value,1)/=3 .or. size(mode_value,2)/=r .or. &
         size(this%basis_moments%first)/=r .or. &
         any(shape(this%basis_moments%second)/=[r,r])) &
         call neko_error('Brinkman adaptive basis cotangent dimensions are inconsistent')
    do i=1,r
       do c=1,3
          call vector_col3(product,chi,lift%velocity_vectors(c))
          call this%apply_mask(product,product_two)
          call vector_add2s2(mode_value(c,i),product_two, &
               this%basis_moments%first(i))
          do j=1,r
             call vector_col3(product,chi,basis%velocity_modes(c,j))
             call this%apply_mask(product,product_two)
             call vector_add2s2(mode_value(c,i),product_two, &
                  this%basis_moments%second(i,j))
          end do
       end do
    end do
  end subroutine rom_brinkman_basis_cotangent

  subroutine rom_objective_prepare_masks(this, weights, n)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    call this%mask%free()
    call rom_prepare_zone_mask(this%mask_name,n,this%mask)
    this%domain = vector_glsc2(weights,this%mask)
    if (this%domain <= 0.0_rp) call neko_error( &
         'ROM objective mask has zero measure: '//trim(this%instance_name))
  end subroutine rom_objective_prepare_masks

  subroutine rom_objective_free_masks(this)
    class(rom_objective_t), intent(inout) :: this
    call this%invalidate_cache()
    call this%mask%free()
    this%domain = 0.0_rp
  end subroutine rom_objective_free_masks

  subroutine rom_objective_invalidate_cache(this)
    class(rom_objective_t), intent(inout) :: this
  end subroutine rom_objective_invalidate_cache

  subroutine rom_objective_prepare_basis_cotangents(this, states, time_start, &
       dt, n_steps, viscosity)
    class(rom_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, dt, viscosity
    integer, intent(in) :: n_steps
  end subroutine rom_objective_prepare_basis_cotangents

  real(kind=rp) function rom_objective_get_scalar_cache_hit(this)
    class(rom_objective_t), intent(in) :: this
    rom_objective_get_scalar_cache_hit = 0.0_rp
  end function rom_objective_get_scalar_cache_hit

  real(kind=rp) function rom_scalar_get_cache_hit(this)
    class(rom_scalar_mixing_objective_t), intent(in) :: this
    rom_scalar_get_cache_hit = this%reduced_cache%get_hit()
  end function rom_scalar_get_cache_hit

  subroutine rom_scalar_reset_cache_hit(this)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    call this%reduced_cache%reset_hit()
  end subroutine rom_scalar_reset_cache_hit

  subroutine rom_scalar_invalidate_cache(this)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    call this%reduced_cache%invalidate()
  end subroutine rom_scalar_invalidate_cache

  subroutine rom_viscous_prepare_basis_cotangents(this,states,time_start,dt, &
       n_steps,viscosity)
    class(rom_viscous_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,dt,viscosity
    integer, intent(in) :: n_steps
    call rom_objective_prepare_viscous_moments(states,time_start,dt,n_steps, &
         viscosity,this%get_weight(),this%window_start,this%window_end, &
         this%domain,this%basis_moments)
  end subroutine rom_viscous_prepare_basis_cotangents

  subroutine rom_brinkman_prepare_basis_cotangents(this,states,time_start,dt, &
       n_steps,viscosity)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,dt,viscosity
    integer, intent(in) :: n_steps
    call rom_objective_prepare_brinkman_moments(states,time_start,dt,n_steps, &
         this%get_weight(),this%window_start,this%window_end, &
         this%domain,this%basis_moments)
  end subroutine rom_brinkman_prepare_basis_cotangents

  subroutine rom_scalar_prepare_basis_cotangents(this,states,time_start,dt, &
       n_steps,viscosity)
    class(rom_scalar_mixing_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start,dt,viscosity
    integer, intent(in) :: n_steps
  end subroutine rom_scalar_prepare_basis_cotangents


  subroutine rom_objective_assemble_design_dependent(this, weights, mapped, &
       basis, lift, enriched)
    class(rom_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    logical, intent(in) :: enriched
  end subroutine rom_objective_assemble_design_dependent

  subroutine rom_brinkman_assemble_design_dependent(this, weights, mapped, &
       basis, lift, enriched)
    class(rom_brinkman_objective_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    logical, intent(in) :: enriched
    if (enriched) then
       call rom_objective_assemble_enriched_brinkman(this%reduced_data, &
            weights,mapped,basis,lift,this%mask)
    else
       call rom_objective_assemble_brinkman(this%reduced_data,weights, &
            this%mask,mapped,basis,lift)
    end if
  end subroutine rom_brinkman_assemble_design_dependent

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

end module rom_objective_components
