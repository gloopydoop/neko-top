!> Owned host-side reduced operators and their local spatial-assembly caches.
!!
!! Spatial vectors and their metric/lift remain owned by rom_basis_t,
!! rom_overintegration_t and rom_lift_t.  This owner holds coefficient-space
!! blocks and cache state only.  The projected tensor uses axes
!! (forward mode, adjoint perturbation, adjoint test row), stored as one
!! adjoint-rank square matrix for each forward mode.
module rom_operators
  use num_types, only: rp, i8
  use mpi, only: MPI_WTIME
  use neko_config, only: NEKO_BCKND_DEVICE
  use matrix, only: matrix_t
  use vector, only: vector_t
  use field, only: field_t
  use field_math, only: field_col3, field_invcol3
  use neko_ext, only: field_to_vector
  use scratch_registry, only: neko_scratch_registry
  use utils, only: neko_error
  use vector_math, only: vector_cfill, vector_add2s2, vector_copy, &
       vector_glsc2, vector_glsc3
  use rom_assembly, only: rom_assemble_lift_convection, rom_assemble_lift_convection_petrov, &
       rom_assemble_brinkman_petrov, rom_brinkman_assembly_workspace_t, &
       rom_assemble_diffusion, rom_assemble_diffusion_petrov, rom_assemble_convection, &
       rom_assemble_convection_petrov, rom_assemble_scalar_transport, &
       rom_assemble_scalar_transport_petrov, rom_assemble_scalar_diffusion_petrov, &
       rom_build_symmetric_strains, rom_assemble_urans_closure, &
       rom_assemble_scalar_mass
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_overintegration, only: rom_overintegration_t
  implicit none
  private

  public :: rom_operators_t
  public :: rom_operators_assemble_forward_spatial
  public :: rom_operators_assemble_molecular_full_stress

  type :: rom_operators_t
     ! Fixed forward and physical test-space model blocks.
     type(matrix_t) :: mass, trial_mass, fixed_linear, fixed_implicit
     type(matrix_t) :: enriched_mass, enriched_fixed_linear, enriched_fixed_implicit
     type(matrix_t) :: family_cross_mass
     type(vector_t) :: fixed_constant
     type(matrix_t), allocatable :: quadratic(:)

     ! Design-dependent Brinkman blocks and their separate objective forms.
     type(matrix_t) :: candidate_brinkman, candidate_objective_brinkman
     type(vector_t) :: candidate_brinkman_lift, candidate_objective_lift
     real(kind=rp) :: candidate_objective_constant = 0.0_rp
     type(matrix_t) :: candidate_enriched_brinkman
     type(vector_t) :: candidate_objective_enriched_lift
     type(matrix_t) :: candidate_objective_enriched_cross
     real(kind=rp), allocatable, private :: candidate_brinkman_values(:)
     type(rom_brinkman_assembly_workspace_t), private :: candidate_forward_brinkman_tables
     type(rom_brinkman_assembly_workspace_t), private :: candidate_enriched_brinkman_tables

     ! Reduced objective blocks retain their physical contributions separately.
     type(vector_t) :: viscous_constant, viscous_linear
     type(matrix_t) :: viscous_quadratic
     type(vector_t) :: scalar_mixing_constant, scalar_mixing_linear
     type(matrix_t) :: scalar_mixing_quadratic
     type(vector_t) :: enriched_viscous_linear
     type(matrix_t) :: enriched_viscous_cross
     type(vector_t) :: enriched_scalar_mixing_linear
     type(matrix_t) :: enriched_scalar_mixing_cross

     ! Cache hit counters are part of the performance snapshot.
     real(kind=rp), private :: projected_tensor_cache_hit = 0.0_rp
     real(kind=rp), private :: scalar_mixing_cache_hit = 0.0_rp
     real(kind=rp), private :: scalar_transport_cache_hit = 0.0_rp
     real(kind=rp), private :: scalar_transport_cache_build_seconds = 0.0_rp

     ! Cache keys are private to the operator owner.  A cache hit is legal only
     ! for the same ordered basis values and storage, ranks, and original
     ! backend/dealias eligibility.
     logical, private :: projected_tensor_cache_valid = .false.
     integer, private :: projected_tensor_cache_forward_rank = 0
     integer, private :: projected_tensor_cache_adjoint_rank = 0
     integer(i8), private :: projected_tensor_cache_basis_value_revision = -1_i8
     integer(i8), private :: projected_tensor_cache_basis_storage_revision = -1_i8
     type(matrix_t), allocatable, private :: projected_convection_cache(:)

     logical, private :: scalar_mixing_cache_valid = .false.
     integer, private :: scalar_mixing_cache_forward_rank = 0
     integer, private :: scalar_mixing_cache_adjoint_rank = 0
     integer(i8), private :: scalar_mixing_cache_basis_value_revision = -1_i8
     integer(i8), private :: scalar_mixing_cache_basis_storage_revision = -1_i8
     integer(i8), private :: scalar_mixing_cache_lift_revision = -1_i8
     logical, private :: scalar_transport_cache_valid = .false.
     integer, private :: scalar_transport_cache_forward_rank = 0
     integer, private :: scalar_transport_cache_adjoint_rank = 0
     integer(i8), private :: scalar_transport_cache_basis_value_revision = -1_i8
     integer(i8), private :: scalar_transport_cache_basis_storage_revision = -1_i8
     integer(i8), private :: scalar_transport_cache_lift_revision = -1_i8
     type(matrix_t), private :: scalar_mass_cache, scalar_adjoint_mass_cache
     type(matrix_t), private :: scalar_diffusion_cache, scalar_adjoint_diffusion_cache
     type(vector_t), private :: scalar_diffusion_lift_cache, scalar_adjoint_diffusion_lift_cache
   contains
     procedure :: invalidate_projected_tensor => &
          rom_operators_invalidate_projected_tensor
     procedure :: invalidate_basis_dependent_caches => &
          rom_operators_invalidate_basis_dependent_caches
     procedure :: can_reuse_projected_tensor => &
          rom_operators_can_reuse_projected_tensor
     procedure :: copy_projected_tensor => rom_operators_copy_projected_tensor
     procedure :: store_projected_tensor => rom_operators_store_projected_tensor
     procedure :: assemble_test_spatial => rom_operators_assemble_test_spatial
     procedure :: build_scalar_transport_cache => &
          rom_operators_build_scalar_transport_cache
     procedure :: prepare_fixed_scalar_transport_cache => &
          rom_operators_prepare_fixed_scalar_transport_cache
     procedure :: prepare_scalar_diffusivity => &
          rom_operators_prepare_scalar_diffusivity
     procedure :: uniform_coefficient => rom_operators_uniform_coefficient
     procedure :: invalidate_scalar_transport_cache => &
          rom_operators_invalidate_scalar_transport_cache
     procedure :: can_reuse_scalar_transport => &
          rom_operators_can_reuse_scalar_transport
     procedure :: can_reuse_scalar_metric => rom_operators_can_reuse_scalar_metric
     procedure :: invalidate_scalar_mixing_cache => &
          rom_operators_invalidate_scalar_mixing_cache
     procedure :: can_reuse_scalar_mixing => &
          rom_operators_can_reuse_scalar_mixing
     procedure :: retain_scalar_mixing_cache => &
          rom_operators_retain_scalar_mixing_cache
     procedure :: reset_cache_hit_metrics => &
          rom_operators_reset_cache_hit_metrics
     procedure :: reset_projected_tensor_cache_hit => &
          rom_operators_reset_projected_tensor_cache_hit
     procedure :: record_projected_tensor_cache_hit => &
          rom_operators_record_projected_tensor_cache_hit
     procedure :: record_scalar_mixing_cache_hit => &
          rom_operators_record_scalar_mixing_cache_hit
     procedure :: get_cache_hit_metrics => rom_operators_get_cache_hit_metrics
     procedure :: prepare_quadratic_blocks => &
          rom_operators_prepare_quadratic_blocks
     procedure :: assemble_cached_trial_metric => &
          rom_operators_assemble_cached_trial_metric
     procedure :: assemble_cached_test_metric => &
          rom_operators_assemble_cached_test_metric
     procedure :: get_scalar_transport_cache_build_seconds => &
          rom_operators_get_scalar_transport_cache_build_seconds
     procedure :: set_forward_blocks => rom_operators_set_forward_blocks
     procedure, private :: set_forward_metrics => rom_operators_set_forward_metrics
     procedure, private :: prepare_forward_spatial_storage => &
          rom_operators_prepare_forward_spatial_storage
     procedure, private :: assemble_forward_blocks => &
          rom_operators_assemble_forward_blocks
     procedure, private :: assemble_test_blocks => &
          rom_operators_assemble_test_blocks
     procedure :: set_enriched_blocks => rom_operators_set_enriched_blocks
     procedure :: prepare_candidate_blocks => rom_operators_prepare_candidate_blocks
     procedure :: assemble_candidate_brinkman => rom_operators_assemble_candidate_brinkman
     procedure :: prepare_fixed_metrics => rom_operators_prepare_fixed_metrics
     procedure :: prepare_objective_blocks => rom_operators_prepare_objective_blocks
     procedure :: assemble_fixed_spatial_blocks => &
          rom_operators_assemble_fixed_spatial_blocks
     procedure :: assemble_adaptive_spatial_blocks => &
          rom_operators_assemble_adaptive_spatial_blocks
     procedure :: free => rom_operators_free
  end type rom_operators_t

contains

  !> Read a spatially uniform physical coefficient using weighted global
  !! contractions, without sampling a stale host mirror on an accelerator.
  !! The reduced equations currently store viscosity and density as scalars,
  !! so nonuniform coefficient fields are rejected explicitly.
  subroutine rom_operators_uniform_coefficient(this, field, weights, name, value)
    class(rom_operators_t), intent(inout) :: this
    type(field_t), intent(in) :: field
    type(vector_t), intent(in) :: weights
    character(len=*), intent(in) :: name
    real(kind=rp), intent(out) :: value
    type(vector_t), pointer :: values, ones, residual
    integer :: values_index, ones_index, residual_index, n
    real(kind=rp) :: measure, mean_square, relative_variation

    n = weights%size()
    call neko_scratch_registry%request_vector(values, values_index, n, .true.)
    call neko_scratch_registry%request_vector(ones, ones_index, n, .true.)
    call neko_scratch_registry%request_vector(residual, residual_index, n, .true.)
    call field_to_vector(values, field)
    ones = 1.0_rp
    measure = vector_glsc2(weights, ones)
    if (measure <= 0.0_rp) then
       call neko_scratch_registry%relinquish_vector([values_index, ones_index, residual_index])
       nullify(values); nullify(ones); nullify(residual)
       call neko_error('ROM coefficient check encountered a zero SEM measure')
    end if
    value = vector_glsc3(values, weights, ones) / measure
    call vector_copy(residual, values)
    call vector_add2s2(residual, ones, -value)
    mean_square = vector_glsc3(residual, weights, residual)
    relative_variation = sqrt(max(0.0_rp, mean_square)) / &
         max(abs(value) * sqrt(measure), sqrt(tiny(1.0_rp)))
    call neko_scratch_registry%relinquish_vector([values_index, ones_index, residual_index])
    nullify(values); nullify(ones); nullify(residual)
    if (relative_variation > 1.0e-12_rp) then
       call neko_error('ROM requires spatially uniform '//trim(name)// &
            '; use a coefficient-aware ROM formulation for nonuniform fields')
    end if
  end subroutine rom_operators_uniform_coefficient

  !> Form lambda/(rho*cp) in native fields and publish its GLL vector.
  !! The coefficient construction and its scratch fields belong with scalar
  !! transport operator assembly; Neko field kernels preserve the established
  !! coefficient arithmetic and backend behavior.
  subroutine rom_operators_prepare_scalar_diffusivity(this, rho, cp, lambda, diffusivity)
    class(rom_operators_t), intent(inout) :: this
    type(field_t), intent(in) :: rho, cp, lambda
    type(vector_t), intent(inout) :: diffusivity
    type(field_t), pointer :: rho_cp, diffusivity_field
    integer :: rho_cp_index, diffusivity_index, n

    n = rho%dof%size()
    if (n < 1 .or. cp%dof%size() /= n .or. lambda%dof%size() /= n) &
         call neko_error('scalar transport coefficient fields have inconsistent sizes')
    call neko_scratch_registry%request_field(rho_cp,rho_cp_index,rho%dof,.true.)
    call neko_scratch_registry%request_field(diffusivity_field,diffusivity_index, &
         rho%dof,.true.)
    call field_col3(rho_cp,rho,cp)
    call field_invcol3(diffusivity_field,lambda,rho_cp)
    if (diffusivity%size() /= n) call diffusivity%init(n)
    call field_to_vector(diffusivity,diffusivity_field)
    call neko_scratch_registry%relinquish_field([rho_cp_index,diffusivity_index])
    nullify(rho_cp,diffusivity_field)
  end subroutine rom_operators_prepare_scalar_diffusivity

  !> Decide whether the retained scalar transport blocks match these ranks.
  !! Backend eligibility remains a caller policy; cache contents and rank
  !! compatibility belong to this owner.
  logical function rom_operators_can_reuse_scalar_transport(this, &
       forward_rank, adjoint_rank, require_adjoint, basis_value_revision, &
       basis_storage_revision, lift_revision) result(reusable)
    class(rom_operators_t), intent(in) :: this
    integer, intent(in) :: forward_rank, adjoint_rank
    logical, intent(in) :: require_adjoint
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    integer(i8), intent(in) :: lift_revision
    reusable = this%scalar_transport_cache_valid .and. &
         this%scalar_transport_cache_forward_rank == forward_rank
    if (reusable .and. require_adjoint) &
         reusable = this%scalar_transport_cache_adjoint_rank == adjoint_rank
    if (reusable) &
         reusable = this%scalar_transport_cache_basis_value_revision == basis_value_revision
    if (reusable) &
         reusable = this%scalar_transport_cache_basis_storage_revision == basis_storage_revision
    if (reusable) reusable = this%scalar_transport_cache_lift_revision == lift_revision
  end function rom_operators_can_reuse_scalar_transport

  !> Check only cached scalar metric blocks, which do not depend on the lift.
  logical function rom_operators_can_reuse_scalar_metric(this, forward_rank, &
       adjoint_rank, require_adjoint, basis_value_revision, &
       basis_storage_revision) result(reusable)
    class(rom_operators_t), intent(in) :: this
    integer, intent(in) :: forward_rank, adjoint_rank
    logical, intent(in) :: require_adjoint
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    reusable = this%scalar_transport_cache_valid .and. &
         this%scalar_transport_cache_forward_rank == forward_rank
    if (reusable .and. require_adjoint) &
         reusable = this%scalar_transport_cache_adjoint_rank == adjoint_rank
    if (reusable) reusable = &
         this%scalar_transport_cache_basis_value_revision == basis_value_revision
    if (reusable) reusable = &
         this%scalar_transport_cache_basis_storage_revision == basis_storage_revision
  end function rom_operators_can_reuse_scalar_metric

  !> Assemble the trial metric, reusing the owner's scalar metric when valid.
  subroutine rom_operators_assemble_cached_trial_metric(this, basis, weights, &
       mass, cache_eligible)
    class(rom_operators_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(inout) :: mass
    logical, intent(in) :: cache_eligible
    if (cache_eligible .and. associated(basis%scalar_modes)) then
       if (this%can_reuse_scalar_metric(size(basis%scalar_modes),0,.false., &
            basis%scalar_value_revision,basis%scalar_storage_revision)) then
          call basis%assemble_trial_metric(weights,mass,this%scalar_mass_cache)
          return
       end if
    end if
    call basis%assemble_trial_metric(weights,mass)
  end subroutine rom_operators_assemble_cached_trial_metric

  !> Assemble the test metric, reusing its independently ranked cache if valid.
  subroutine rom_operators_assemble_cached_test_metric(this, basis, weights, &
       mass, cache_eligible)
    class(rom_operators_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(inout) :: mass
    logical, intent(in) :: cache_eligible
    if (cache_eligible .and. associated(basis%scalar_modes) .and. &
         associated(basis%test_scalar_modes)) then
       if (this%can_reuse_scalar_metric(size(basis%scalar_modes), &
            size(basis%test_scalar_modes),.true.,basis%scalar_value_revision, &
            basis%scalar_storage_revision)) then
          call basis%assemble_test_metric(weights,mass,this%scalar_adjoint_mass_cache)
          return
       end if
    end if
    call basis%assemble_test_metric(weights,mass)
  end subroutine rom_operators_assemble_cached_test_metric

  real(kind=rp) function rom_operators_get_scalar_transport_cache_build_seconds(this)
    class(rom_operators_t), intent(in) :: this
    rom_operators_get_scalar_transport_cache_build_seconds = &
         this%scalar_transport_cache_build_seconds
  end function rom_operators_get_scalar_transport_cache_build_seconds

  !> Clear the objective's retained scalar mixing blocks and their key.
  subroutine rom_operators_invalidate_scalar_mixing_cache(this)
    class(rom_operators_t), intent(inout) :: this
    this%scalar_mixing_cache_valid = .false.
    this%scalar_mixing_cache_forward_rank = 0
    this%scalar_mixing_cache_adjoint_rank = 0
    this%scalar_mixing_cache_basis_value_revision = -1_i8
    this%scalar_mixing_cache_basis_storage_revision = -1_i8
    this%scalar_mixing_cache_lift_revision = -1_i8
  end subroutine rom_operators_invalidate_scalar_mixing_cache

  !> Invalidate reduced spatial caches at a basis reception boundary.
  !! The standard streamed path retains scalar transport storage for
  !! revision-keyed replacement; Petrov/constrained transitions also clear it.
  subroutine rom_operators_invalidate_basis_dependent_caches(this, include_scalar_transport)
    class(rom_operators_t), intent(inout) :: this
    logical, intent(in) :: include_scalar_transport
    call this%invalidate_projected_tensor()
    call this%invalidate_scalar_mixing_cache()
    if (include_scalar_transport) call this%invalidate_scalar_transport_cache()
  end subroutine rom_operators_invalidate_basis_dependent_caches

  !> Check the objective cache key for forward and optional test ranks.
  logical function rom_operators_can_reuse_scalar_mixing(this, &
       forward_rank, adjoint_rank, basis_value_revision, &
       basis_storage_revision, lift_revision) result(reusable)
    class(rom_operators_t), intent(in) :: this
    integer, intent(in) :: forward_rank, adjoint_rank
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    integer(i8), intent(in) :: lift_revision
    reusable = this%scalar_mixing_cache_valid .and. &
         this%scalar_mixing_cache_forward_rank == forward_rank .and. &
         this%scalar_mixing_cache_adjoint_rank == adjoint_rank .and. &
         this%scalar_mixing_cache_basis_value_revision == basis_value_revision .and. &
         this%scalar_mixing_cache_basis_storage_revision == basis_storage_revision .and. &
         this%scalar_mixing_cache_lift_revision == lift_revision
  end function rom_operators_can_reuse_scalar_mixing

  !> Publish the cache key after objective blocks have been assembled.
  subroutine rom_operators_retain_scalar_mixing_cache(this, &
       forward_rank, adjoint_rank, eligible, basis_value_revision, &
       basis_storage_revision, lift_revision)
    class(rom_operators_t), intent(inout) :: this
    integer, intent(in) :: forward_rank, adjoint_rank
    logical, intent(in) :: eligible
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    integer(i8), intent(in) :: lift_revision
    this%scalar_mixing_cache_valid = eligible
    this%scalar_mixing_cache_forward_rank = forward_rank
    this%scalar_mixing_cache_adjoint_rank = adjoint_rank
    this%scalar_mixing_cache_basis_value_revision = basis_value_revision
    this%scalar_mixing_cache_basis_storage_revision = basis_storage_revision
    this%scalar_mixing_cache_lift_revision = lift_revision
  end subroutine rom_operators_retain_scalar_mixing_cache

  !> Reset all per-evaluation cache-hit indicators.
  subroutine rom_operators_reset_cache_hit_metrics(this)
    class(rom_operators_t), intent(inout) :: this
    this%projected_tensor_cache_hit = 0.0_rp
    this%scalar_mixing_cache_hit = 0.0_rp
    this%scalar_transport_cache_hit = 0.0_rp
  end subroutine rom_operators_reset_cache_hit_metrics

  subroutine rom_operators_reset_projected_tensor_cache_hit(this)
    class(rom_operators_t), intent(inout) :: this
    this%projected_tensor_cache_hit = 0.0_rp
  end subroutine rom_operators_reset_projected_tensor_cache_hit

  subroutine rom_operators_record_projected_tensor_cache_hit(this, hit)
    class(rom_operators_t), intent(inout) :: this
    logical, intent(in) :: hit
    this%projected_tensor_cache_hit = merge(1.0_rp,0.0_rp,hit)
  end subroutine rom_operators_record_projected_tensor_cache_hit

  subroutine rom_operators_record_scalar_mixing_cache_hit(this, hit)
    class(rom_operators_t), intent(inout) :: this
    logical, intent(in) :: hit
    this%scalar_mixing_cache_hit = merge(1.0_rp,0.0_rp,hit)
  end subroutine rom_operators_record_scalar_mixing_cache_hit

  subroutine rom_operators_get_cache_hit_metrics(this, projected_tensor, &
       scalar_mixing, scalar_transport)
    class(rom_operators_t), intent(in) :: this
    real(kind=rp), intent(out) :: projected_tensor, scalar_mixing, scalar_transport
    projected_tensor = this%projected_tensor_cache_hit
    scalar_mixing = this%scalar_mixing_cache_hit
    scalar_transport = this%scalar_transport_cache_hit
  end subroutine rom_operators_get_cache_hit_metrics

  !> Assemble the design-dependent PDE Brinkman blocks for forward and, when
  !! requested, independently constrained test-space equations. Dense local
  !! work storage is reused through Neko's scratch registry.
  subroutine rom_operators_assemble_candidate_brinkman(this, weights, mapped, &
       trial_modes, test_modes, lift_velocity, petrov, constrained_test, &
       basis_storage_revision, forward_seconds, test_seconds)
    class(rom_operators_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, mapped
    type(vector_t), intent(in) :: trial_modes(:,:), test_modes(:,:), lift_velocity(:)
    logical, intent(in) :: petrov, constrained_test
    integer(kind=i8), intent(in) :: basis_storage_revision
    real(kind=rp), intent(out) :: forward_seconds, test_seconds
    type(matrix_t), pointer :: local
    type(vector_t), pointer :: local_lift
    integer :: local_index, local_lift_index, forward_test_rank, required_values
    real(kind=rp) :: started

    forward_seconds = 0.0_rp
    test_seconds = 0.0_rp
    forward_test_rank = size(trial_modes,2)
    if (petrov) forward_test_rank = size(test_modes,2)
    required_values = forward_test_rank
    if (constrained_test) required_values = max(required_values,size(test_modes,2))
    if (.not. allocated(this%candidate_brinkman_values)) then
       allocate(this%candidate_brinkman_values(required_values))
    else if (size(this%candidate_brinkman_values) < required_values) then
       deallocate(this%candidate_brinkman_values)
       allocate(this%candidate_brinkman_values(required_values))
    end if
    call neko_scratch_registry%request_matrix(local,local_index, &
         forward_test_rank,size(trial_modes,2),.true.)
    call neko_scratch_registry%request_vector(local_lift,local_lift_index, &
         forward_test_rank,.true.)
    started = real(MPI_WTIME(),rp)
    if (petrov) then
       call rom_assemble_brinkman_petrov(weights,mapped,trial_modes,test_modes, &
            lift_velocity,local,local_lift, &
            this%candidate_brinkman_values(1:forward_test_rank), &
            this%candidate_forward_brinkman_tables,basis_storage_revision)
    else
       call rom_assemble_brinkman_petrov(weights,mapped,trial_modes,trial_modes, &
            lift_velocity,local,local_lift, &
            this%candidate_brinkman_values(1:forward_test_rank), &
            this%candidate_forward_brinkman_tables,basis_storage_revision)
    end if
    forward_seconds = real(MPI_WTIME(),rp)-started
    if (this%candidate_brinkman%get_nrows() /= local%get_nrows() .or. &
         this%candidate_brinkman%get_ncols() /= local%get_ncols()) &
         call this%candidate_brinkman%init(local%get_nrows(),local%get_ncols())
    if (this%candidate_brinkman_lift%size() /= local_lift%size()) &
         call this%candidate_brinkman_lift%init(local_lift%size())
    this%candidate_brinkman%x = local%x
    this%candidate_brinkman_lift%x = local_lift%x

    if (constrained_test) then
       started = real(MPI_WTIME(),rp)
       call rom_assemble_brinkman_petrov(weights,mapped,test_modes,test_modes, &
            lift_velocity,this%candidate_enriched_brinkman, &
            this%candidate_objective_enriched_lift, &
            this%candidate_brinkman_values(1:size(test_modes,2)), &
            this%candidate_enriched_brinkman_tables,basis_storage_revision)
       test_seconds = real(MPI_WTIME(),rp)-started
    end if
    call neko_scratch_registry%relinquish_matrix(local_index)
    call neko_scratch_registry%relinquish_vector(local_lift_index)
    nullify(local,local_lift)
  end subroutine rom_operators_assemble_candidate_brinkman

  !> Build fixed scalar metric/diffusion blocks for adaptive CPU candidates.
  !! Adaptive-candidate eligibility and the spatial data needed to build and
  !! retain these reduced operator caches are both owned by rom_operators_t.
  subroutine rom_operators_build_scalar_transport_cache(this, weights, &
       scalar_metric_weight, scalar_diffusivity, scalar_modes, scalar_gradients, &
       lift_scalar_gradients, basis_value_revision, basis_storage_revision, &
       lift_revision, test_scalar_modes, test_scalar_gradients)
    class(rom_operators_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, scalar_diffusivity
    real(kind=rp), intent(in) :: scalar_metric_weight
    type(vector_t), intent(in) :: scalar_modes(:), scalar_gradients(:, :)
    type(vector_t), intent(in) :: lift_scalar_gradients(:)
    type(vector_t), intent(in), optional :: test_scalar_modes(:), test_scalar_gradients(:, :)
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    integer(i8), intent(in) :: lift_revision
    real(kind=rp) :: timer_start
    call this%invalidate_scalar_transport_cache()
    if (size(scalar_modes) < 1 .or. size(scalar_gradients, 1) /= size(scalar_modes) .or. &
         size(scalar_gradients, 2) /= 3 .or. size(lift_scalar_gradients) /= 3) &
         call neko_error('scalar transport cache received inconsistent forward data')
    if (present(test_scalar_modes) .neqv. present(test_scalar_gradients)) &
         call neko_error('scalar transport cache requires both adjoint basis arrays')

    timer_start = real(MPI_WTIME(), rp)
    call rom_assemble_scalar_mass(weights, scalar_metric_weight, scalar_modes, &
         scalar_modes, this%scalar_mass_cache)
    call rom_assemble_scalar_diffusion_petrov(weights, scalar_metric_weight, &
         scalar_diffusivity, scalar_gradients, scalar_gradients, lift_scalar_gradients, &
         this%scalar_diffusion_cache, this%scalar_diffusion_lift_cache)
    if (present(test_scalar_modes)) then
       if (size(test_scalar_modes) < 1 .or. &
            size(test_scalar_gradients, 1) /= size(test_scalar_modes) .or. &
            size(test_scalar_gradients, 2) /= 3) &
            call neko_error('scalar transport cache received inconsistent adjoint data')
       call rom_assemble_scalar_mass(weights, scalar_metric_weight, test_scalar_modes, &
            test_scalar_modes, this%scalar_adjoint_mass_cache)
       call rom_assemble_scalar_diffusion_petrov(weights, scalar_metric_weight, &
            scalar_diffusivity, test_scalar_gradients, test_scalar_gradients, &
            lift_scalar_gradients, this%scalar_adjoint_diffusion_cache, &
            this%scalar_adjoint_diffusion_lift_cache)
       this%scalar_transport_cache_adjoint_rank = size(test_scalar_modes)
    end if
    this%scalar_transport_cache_forward_rank = size(scalar_modes)
    this%scalar_transport_cache_basis_value_revision = basis_value_revision
    this%scalar_transport_cache_basis_storage_revision = basis_storage_revision
    this%scalar_transport_cache_lift_revision = lift_revision
    this%scalar_transport_cache_valid = .true.
    this%scalar_transport_cache_build_seconds = real(MPI_WTIME(), rp) - timer_start
  end subroutine rom_operators_build_scalar_transport_cache

  !> Prepare the fixed scalar blocks used by adaptive CPU candidates.
  !! Cache eligibility, basis/lift revisions and scalar operator storage all
  !! belong to this owner; the problem supplies only the active mathematical
  !! components and whether the current configuration will reuse candidates.
  subroutine rom_operators_prepare_fixed_scalar_transport_cache(this, basis, &
       weights, lift, scalar_diffusivity, adaptive_candidates, constrained_enriched)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights, scalar_diffusivity
    type(rom_lift_t), intent(in) :: lift
    logical, intent(in) :: adaptive_candidates, constrained_enriched

    if (adaptive_candidates .and. NEKO_BCKND_DEVICE == 0) then
       if (constrained_enriched) then
          call this%build_scalar_transport_cache(weights,basis%scalar_metric_weight, &
               scalar_diffusivity,basis%scalar_modes,basis%scalar_gradients, &
               lift%scalar_gradient_vectors,basis%scalar_value_revision, &
               basis%scalar_storage_revision,lift%scalar_staging_revision, &
               basis%test_scalar_modes,basis%test_scalar_gradients)
       else
          call this%build_scalar_transport_cache(weights,basis%scalar_metric_weight, &
               scalar_diffusivity,basis%scalar_modes,basis%scalar_gradients, &
               lift%scalar_gradient_vectors,basis%scalar_value_revision, &
               basis%scalar_storage_revision,lift%scalar_staging_revision)
       end if
    else
       call this%invalidate_scalar_transport_cache()
    end if
  end subroutine rom_operators_prepare_fixed_scalar_transport_cache

  !> Clear cached scalar blocks when their basis/operator context is ineligible.
  subroutine rom_operators_invalidate_scalar_transport_cache(this)
    class(rom_operators_t), intent(inout) :: this
    this%scalar_transport_cache_valid = .false.
    this%scalar_transport_cache_forward_rank = 0
    this%scalar_transport_cache_adjoint_rank = 0
    this%scalar_transport_cache_basis_value_revision = -1_i8
    this%scalar_transport_cache_basis_storage_revision = -1_i8
    this%scalar_transport_cache_lift_revision = -1_i8
    this%scalar_transport_cache_build_seconds = 0.0_rp
    call this%scalar_mass_cache%free()
    call this%scalar_adjoint_mass_cache%free()
    call this%scalar_diffusion_cache%free()
    call this%scalar_adjoint_diffusion_cache%free()
    call this%scalar_diffusion_lift_cache%free()
    call this%scalar_adjoint_diffusion_lift_cache%free()
  end subroutine rom_operators_invalidate_scalar_transport_cache

  !> Replace the common reduced forward system after local assembly.
  !! Fixed and adaptive basis paths share this publication and storage
  !! lifecycle while retaining their separate spatial assembly policies.
  subroutine rom_operators_set_forward_blocks(this, mass, trial_mass, linear, &
       implicit_linear, constant)
    class(rom_operators_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear
    type(vector_t), intent(in) :: constant
    integer :: r, i

    r = constant%size()
    if (r < 1 .or. mass%get_nrows() /= r .or. mass%get_ncols() /= r .or. &
         trial_mass%get_nrows() /= r .or. trial_mass%get_ncols() /= r .or. &
         linear%get_nrows() /= r .or. linear%get_ncols() /= r .or. &
         implicit_linear%get_nrows() /= r .or. implicit_linear%get_ncols() /= r) &
         call neko_error( &
         'assembled ROM forward blocks have inconsistent dimensions')
    if (.not. allocated(this%quadratic)) &
         call neko_error('assembled ROM quadratic tensor is not operator-owned')
    if (size(this%quadratic) /= r .or. &
         any([(this%quadratic(i)%get_nrows(),i=1,size(this%quadratic))] /= r) .or. &
         any([(this%quadratic(i)%get_ncols(),i=1,size(this%quadratic))] /= r)) &
         call neko_error('operator-owned ROM quadratic tensor has inconsistent dimensions')

    if (this%mass%get_nrows() /= r .or. this%mass%get_ncols() /= r) &
         call this%mass%init(r,r)
    if (this%trial_mass%get_nrows() /= r .or. this%trial_mass%get_ncols() /= r) &
         call this%trial_mass%init(r,r)
    if (this%fixed_linear%get_nrows() /= r .or. this%fixed_linear%get_ncols() /= r) &
         call this%fixed_linear%init(r,r)
    if (this%fixed_implicit%get_nrows() /= r .or. this%fixed_implicit%get_ncols() /= r) &
         call this%fixed_implicit%init(r,r)
    call this%fixed_constant%init(r)
    this%mass%x = mass%x; this%trial_mass%x = trial_mass%x
    this%fixed_linear%x = linear%x; this%fixed_implicit%x = implicit_linear%x
    this%fixed_constant%x = constant%x
  end subroutine rom_operators_set_forward_blocks

  !> Publish metrics after the spatial blocks were assembled in owned storage.
  subroutine rom_operators_set_forward_metrics(this, mass, trial_mass)
    class(rom_operators_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, trial_mass
    integer :: r
    r = mass%get_nrows()
    if (r < 1 .or. mass%get_ncols() /= r .or. &
         trial_mass%get_nrows() /= r .or. trial_mass%get_ncols() /= r) &
         call neko_error('adaptive ROM metrics have inconsistent dimensions')
    if (this%fixed_linear%get_nrows() /= r .or. &
         this%fixed_linear%get_ncols() /= r .or. &
         this%fixed_implicit%get_nrows() /= r .or. &
         this%fixed_implicit%get_ncols() /= r .or. this%fixed_constant%size() /= r) &
         call neko_error('operator-owned adaptive ROM spatial blocks have inconsistent dimensions')
    call rom_operators_ensure_matrix(this%mass,r,r)
    call rom_operators_ensure_matrix(this%trial_mass,r,r)
    this%mass%x = mass%x
    this%trial_mass%x = trial_mass%x
  end subroutine rom_operators_set_forward_metrics

  !> Replace the independent enriched test-space mass and linear blocks.
  !! Same-rank adaptive updates keep their dense storage; rank changes rebuild it.
  subroutine rom_operators_set_enriched_blocks(this, mass, linear, implicit_linear)
    class(rom_operators_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, linear, implicit_linear
    integer :: r

    r = mass%get_nrows()
    if (r < 1 .or. mass%get_ncols() /= r .or. &
         linear%get_nrows() /= r .or. linear%get_ncols() /= r .or. &
         implicit_linear%get_nrows() /= r .or. implicit_linear%get_ncols() /= r) &
         call neko_error('assembled ROM enriched blocks have inconsistent dimensions')
    if (this%enriched_mass%get_nrows() /= r .or. &
         this%enriched_mass%get_ncols() /= r) call this%enriched_mass%init(r,r)
    if (this%enriched_fixed_linear%get_nrows() /= r .or. &
         this%enriched_fixed_linear%get_ncols() /= r) &
         call this%enriched_fixed_linear%init(r,r)
    if (this%enriched_fixed_implicit%get_nrows() /= r .or. &
         this%enriched_fixed_implicit%get_ncols() /= r) &
         call this%enriched_fixed_implicit%init(r,r)
    this%enriched_mass%x = mass%x
    this%enriched_fixed_linear%x = linear%x
    this%enriched_fixed_implicit%x = implicit_linear%x
  end subroutine rom_operators_set_enriched_blocks

  !> Prepare fixed trial/Petrov metrics at the original pre-coefficient point.
  subroutine rom_operators_prepare_fixed_metrics(this, basis, weights, petrov, &
       constrained_enriched, tolerance)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(inout) :: basis
    type(vector_t), intent(in) :: weights
    logical, intent(in) :: petrov, constrained_enriched
    real(kind=rp), intent(in) :: tolerance
    type(matrix_t), pointer :: mass_local, trial_mass_local
    integer :: r, mass_index, trial_mass_index

    r = size(basis%velocity_modes,2)
    if (r < 1) call neko_error('fixed ROM metric preparation has empty trial basis')
    call neko_scratch_registry%request_matrix(mass_local,mass_index,r,r,.true.)
    call neko_scratch_registry%request_matrix(trial_mass_local,trial_mass_index,r,r,.true.)
    call basis%assemble_trial_metric(weights,trial_mass_local)
    if (petrov) then
       call basis%assemble_trial_test_metric(weights,mass_local)
    else
       mass_local%x = trial_mass_local%x
    end if
    call basis%check_active_metric(trial_mass_local,'trial',tolerance, &
         .not. petrov .and. .not. constrained_enriched)
    call rom_operators_ensure_matrix(this%mass,r,r)
    call rom_operators_ensure_matrix(this%trial_mass,r,r)
    this%mass%x = mass_local%x
    this%trial_mass%x = trial_mass_local%x
    call neko_scratch_registry%relinquish_matrix([mass_index,trial_mass_index])
    nullify(mass_local,trial_mass_local)
  end subroutine rom_operators_prepare_fixed_metrics

  !> Prepare and clear the reduced objective forms owned by this operator set.
  !! Same-rank optimization evaluations retain the host-side dense storage.
  subroutine rom_operators_prepare_objective_blocks(this, rank)
    class(rom_operators_t), intent(inout) :: this
    integer, intent(in) :: rank
    if (rank < 1) call neko_error('ROM objective operator rank must be positive')
    if (this%viscous_constant%size() /= rank) &
         call this%viscous_constant%init(rank)
    if (this%viscous_linear%size() /= rank) &
         call this%viscous_linear%init(rank)
    call rom_operators_ensure_matrix(this%viscous_quadratic,rank,rank)
    this%viscous_constant%x = 0.0_rp
    this%viscous_linear%x = 0.0_rp
    this%viscous_quadratic%x = 0.0_rp
  end subroutine rom_operators_prepare_objective_blocks

  !> Prepare persistent forward spatial blocks for a fixed or adaptive basis.
  subroutine rom_operators_prepare_forward_spatial_storage(this, rank)
    class(rom_operators_t), intent(inout) :: this
    integer, intent(in) :: rank
    call rom_operators_ensure_matrix(this%fixed_linear,rank,rank)
    call rom_operators_ensure_matrix(this%fixed_implicit,rank,rank)
    if (this%fixed_constant%size() /= rank) call this%fixed_constant%init(rank)
    this%fixed_linear%x = 0.0_rp
    this%fixed_implicit%x = 0.0_rp
    this%fixed_constant%x = 0.0_rp
    call this%prepare_quadratic_blocks(rank)
  end subroutine rom_operators_prepare_forward_spatial_storage

  !> Check the shapes of the fixed spatial blocks after direct assembly.
  subroutine rom_operators_validate_fixed_spatial_terms(this, rank)
    class(rom_operators_t), intent(in) :: this
    integer, intent(in) :: rank
    integer :: i
    if (rank < 1 .or. this%fixed_linear%get_nrows() /= rank .or. &
         this%fixed_linear%get_ncols() /= rank .or. &
         this%fixed_implicit%get_nrows() /= rank .or. &
         this%fixed_implicit%get_ncols() /= rank .or. &
         this%fixed_constant%size() /= rank) &
         call neko_error('operator-owned fixed ROM spatial blocks have inconsistent dimensions')
    if (.not. allocated(this%quadratic)) &
         call neko_error('fixed ROM quadratic tensor is not operator-owned')
    if (size(this%quadratic) /= rank) &
         call neko_error('fixed ROM quadratic tensor has inconsistent dimensions')
    do i=1,rank
       if (this%quadratic(i)%get_nrows() /= rank .or. &
            this%quadratic(i)%get_ncols() /= rank) &
            call neko_error('fixed ROM quadratic tensor has inconsistent dimensions')
    end do
  end subroutine rom_operators_validate_fixed_spatial_terms

  !> Ensure that the operator-owned quadratic tensor has the active square
  !! rank. Same-rank assembly retains the matrix allocations in place.
  subroutine rom_operators_prepare_quadratic_blocks(this, rank)
    class(rom_operators_t), intent(inout) :: this
    integer, intent(in) :: rank
    integer :: i

    if (rank < 1) call neko_error('ROM quadratic tensor rank must be positive')
    if (allocated(this%quadratic)) then
       if (size(this%quadratic) /= rank) then
          do i = 1,size(this%quadratic)
             call this%quadratic(i)%free()
          end do
          deallocate(this%quadratic)
       end if
    end if
    if (.not. allocated(this%quadratic)) allocate(this%quadratic(rank))
    do i = 1,rank
       if (this%quadratic(i)%get_nrows() /= rank .or. &
            this%quadratic(i)%get_ncols() /= rank) &
            call this%quadratic(i)%init(rank,rank)
       this%quadratic(i)%x = 0.0_rp
    end do
  end subroutine rom_operators_prepare_quadratic_blocks

  !> Assemble the shared forward-space physical blocks for fixed and adaptive
  !! basis updates. The callers retain their distinct cache, metric, and
  !! enriched-test lifecycles; this owner centralizes the common contraction
  !! call and optional scalar coupling.
  subroutine rom_operators_assemble_forward_blocks(this,basis,weights, &
       lift_velocity,lift_gradients,nu,petrov,dealias,include_velocity_diffusion, &
       molecular_full_stress,has_scalar,overintegration,scalar_diffusivity,lift_scalar, &
       lift_scalar_gradients,reuse_scalar_cache)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights,lift_velocity(:),lift_gradients(:,:)
    real(kind=rp), intent(in) :: nu
    logical, intent(in) :: petrov,dealias,include_velocity_diffusion,molecular_full_stress
    logical, intent(in) :: has_scalar
    type(rom_overintegration_t), intent(in), optional :: overintegration
    type(vector_t), intent(in), optional :: scalar_diffusivity,lift_scalar
    type(vector_t), intent(in), optional :: lift_scalar_gradients(:)
    logical, intent(in), optional :: reuse_scalar_cache
    if (has_scalar .and. (.not. present(scalar_diffusivity) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradients))) &
         call neko_error('shared forward ROM assembly has incomplete scalar inputs')
    if (has_scalar) then
       call rom_operators_assemble_forward_spatial(weights,basis%velocity_modes, &
            basis%velocity_gradients,basis%test_velocity_modes, &
            basis%test_velocity_gradients,lift_velocity,lift_gradients,nu, &
            petrov,dealias,include_velocity_diffusion,this%fixed_linear, &
            this%fixed_constant,this%fixed_implicit,this%quadratic, &
            this%scalar_diffusion_cache,this%scalar_diffusion_lift_cache, &
            this%scalar_transport_cache_hit, &
            scalar_metric_weight=basis%scalar_metric_weight, &
            scalar_modes=basis%scalar_modes,scalar_gradients=basis%scalar_gradients, &
            test_scalar_modes=basis%test_scalar_modes, &
            test_scalar_gradients=basis%test_scalar_gradients,lift_scalar=lift_scalar, &
            lift_scalar_gradient=lift_scalar_gradients, &
            scalar_diffusivity=scalar_diffusivity,overintegration=overintegration, &
            reuse_scalar_cache=reuse_scalar_cache, &
            molecular_full_stress=molecular_full_stress)
    else
       call rom_operators_assemble_forward_spatial(weights,basis%velocity_modes, &
            basis%velocity_gradients,basis%test_velocity_modes, &
            basis%test_velocity_gradients,lift_velocity,lift_gradients,nu, &
            petrov,dealias,include_velocity_diffusion,this%fixed_linear, &
            this%fixed_constant,this%fixed_implicit,this%quadratic, &
            this%scalar_diffusion_cache,this%scalar_diffusion_lift_cache, &
            this%scalar_transport_cache_hit,overintegration=overintegration, &
            molecular_full_stress=molecular_full_stress)
    end if
  end subroutine rom_operators_assemble_forward_blocks

  !> Assemble the self-space tangent for constrained enriched tests through
  !! one scalar-aware path shared by fixed and adaptive basis assembly.
  subroutine rom_operators_assemble_test_blocks(this,basis,weights,lift_velocity, &
       lift_gradients,nu,dealias,has_scalar,linear,constant,implicit_linear, &
       overintegration,scalar_diffusivity,lift_scalar,lift_scalar_gradients, &
       reuse_scalar_cache)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights,lift_velocity(:),lift_gradients(:,:)
    real(kind=rp), intent(in) :: nu
    logical, intent(in) :: dealias,has_scalar
    type(matrix_t), intent(inout) :: linear,implicit_linear
    type(vector_t), intent(inout) :: constant
    type(rom_overintegration_t), intent(in), optional :: overintegration
    type(vector_t), intent(in), optional :: scalar_diffusivity,lift_scalar
    type(vector_t), intent(in), optional :: lift_scalar_gradients(:)
    logical, intent(in), optional :: reuse_scalar_cache

    if (has_scalar .and. (.not. present(scalar_diffusivity) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradients))) &
         call neko_error('shared enriched ROM assembly has incomplete scalar inputs')
    if (has_scalar) then
       call this%assemble_test_spatial(weights,basis%test_velocity_modes, &
            basis%test_velocity_gradients,lift_velocity,lift_gradients,nu,dealias, &
            linear,constant,implicit_linear, &
            scalar_metric_weight=basis%scalar_metric_weight, &
            test_scalar_modes=basis%test_scalar_modes, &
            test_scalar_gradients=basis%test_scalar_gradients, &
            lift_scalar=lift_scalar,lift_scalar_gradient=lift_scalar_gradients, &
            scalar_diffusivity=scalar_diffusivity, &
            overintegration=overintegration,reuse_scalar_cache=reuse_scalar_cache)
    else
       call this%assemble_test_spatial(weights,basis%test_velocity_modes, &
            basis%test_velocity_gradients,lift_velocity,lift_gradients,nu,dealias, &
            linear,constant,implicit_linear,overintegration=overintegration)
    end if
  end subroutine rom_operators_assemble_test_blocks

  !> Assemble and publish the fixed-basis Galerkin/Petrov spatial blocks.
  !! Basis metrics remain evaluated by the basis owner; this routine owns
  !! local dense scratch, shared spatial assembly, and operator publication.
  subroutine rom_operators_assemble_fixed_spatial_blocks(this, basis, weights, &
       lift_velocity, lift_gradients, nu, petrov, dealias, full_stress, &
       constrained_enriched, tolerance, has_scalar, overintegration, &
       scalar_diffusivity, lift_scalar, lift_scalar_gradients)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(inout) :: basis
    type(vector_t), intent(in) :: weights, lift_velocity(:), lift_gradients(:,:)
    real(kind=rp), intent(in) :: nu, tolerance
    logical, intent(in) :: petrov, dealias, full_stress, constrained_enriched, has_scalar
    type(rom_overintegration_t), intent(inout) :: overintegration
    type(vector_t), intent(in), optional :: scalar_diffusivity, lift_scalar
    type(vector_t), intent(in), optional :: lift_scalar_gradients(:)
    type(matrix_t), pointer :: enriched_mass_local, enriched_linear_local, enriched_implicit_local
    type(vector_t), pointer :: enriched_constant_local
    integer :: r, e
    integer :: enriched_mass_index, enriched_linear_index, enriched_implicit_index
    integer :: enriched_constant_index

    r = size(basis%velocity_modes,2)
    e = size(basis%test_velocity_modes,2)
    if (r < 1 .or. e < 1) call neko_error('fixed ROM assembly has empty basis roles')
    if (has_scalar .and. (.not. present(scalar_diffusivity) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradients))) &
         call neko_error('fixed scalar ROM assembly is missing scalar inputs')
    call this%prepare_forward_spatial_storage(r)
    if (constrained_enriched) then
       call neko_scratch_registry%request_matrix(enriched_mass_local,enriched_mass_index,e,e,.true.)
       call neko_scratch_registry%request_matrix(enriched_linear_local,enriched_linear_index,e,e,.true.)
       call neko_scratch_registry%request_matrix(enriched_implicit_local,enriched_implicit_index,e,e,.true.)
       call neko_scratch_registry%request_vector(enriched_constant_local,enriched_constant_index,e,.true.)
    end if

    call this%assemble_forward_blocks(basis,weights,lift_velocity,lift_gradients,nu, &
         petrov,dealias,.not. full_stress,full_stress,has_scalar,overintegration, &
         scalar_diffusivity,lift_scalar,lift_scalar_gradients)
    if (constrained_enriched) then
       call basis%assemble_test_metric(weights,enriched_mass_local)
       call basis%check_active_metric(enriched_mass_local,'test',tolerance,.false.)
       call this%assemble_test_blocks(basis,weights,lift_velocity,lift_gradients,nu, &
            dealias,has_scalar,enriched_linear_local,enriched_constant_local, &
            enriched_implicit_local,overintegration,scalar_diffusivity,lift_scalar, &
            lift_scalar_gradients)
    end if
    call rom_operators_validate_fixed_spatial_terms(this,r)
    if (constrained_enriched) call this%set_enriched_blocks(enriched_mass_local, &
         enriched_linear_local,enriched_implicit_local)

    if (constrained_enriched) then
       call neko_scratch_registry%relinquish_matrix([enriched_mass_index, &
            enriched_linear_index,enriched_implicit_index])
       call neko_scratch_registry%relinquish_vector(enriched_constant_index)
    end if
    nullify(enriched_mass_local,enriched_linear_local,enriched_implicit_local, &
         enriched_constant_local)
  end subroutine rom_operators_assemble_fixed_spatial_blocks

  !> Rebuild spatial reduced blocks after the active basis changes.
  !! Cache eligibility is decided by the problem lifecycle; scratch ownership,
  !! contractions, and publication of the resulting operator blocks belong here.
  subroutine rom_operators_assemble_adaptive_spatial_blocks(this, basis, weights, &
       lift_velocity, lift_gradients, nu, has_scalar, constrained_enriched, &
       scalar_lift_revision, scalar_diffusivity, lift_scalar, &
       lift_scalar_gradients, forward_seconds, adjoint_seconds, mass_condition)
    class(rom_operators_t), intent(inout) :: this
    type(rom_basis_t), intent(inout) :: basis
    type(vector_t), intent(in) :: weights, lift_velocity(:), lift_gradients(:,:)
    real(kind=rp), intent(in) :: nu
    logical, intent(in) :: has_scalar, constrained_enriched
    integer(i8), intent(in) :: scalar_lift_revision
    type(vector_t), intent(in), optional :: scalar_diffusivity, lift_scalar
    type(vector_t), intent(in), optional :: lift_scalar_gradients(:)
    real(kind=rp), intent(out) :: forward_seconds, adjoint_seconds, mass_condition
    type(matrix_t), pointer :: mass_local, trial_mass_local
    type(matrix_t), pointer :: e_mass_local, e_linear_local, e_implicit_local
    type(vector_t), pointer :: e_constant_local
    integer :: r, e, mass_rank, adjoint_scalar_rank
    integer :: mass_index, trial_mass_index
    integer :: e_mass_index, e_linear_index, e_implicit_index, e_constant_index
    real(kind=rp) :: started
    logical :: reuse_scalar_cache, reuse_scalar_adjoint_cache

    r = size(basis%velocity_modes,2)
    e = size(basis%test_velocity_modes,2)
    if (r < 1 .or. e < 1) call neko_error('adaptive ROM assembly has empty basis roles')
    if (has_scalar .and. (.not. present(scalar_diffusivity) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradients))) &
         call neko_error('adaptive scalar ROM assembly is missing scalar inputs')
    reuse_scalar_cache = .false.
    reuse_scalar_adjoint_cache = .false.
    if (has_scalar .and. NEKO_BCKND_DEVICE == 0 .and. &
         associated(basis%scalar_modes)) then
       reuse_scalar_cache = this%can_reuse_scalar_transport( &
            size(basis%scalar_modes),0,.false.,basis%scalar_value_revision, &
            basis%scalar_storage_revision,scalar_lift_revision)
       if (reuse_scalar_cache .and. constrained_enriched .and. &
            associated(basis%test_scalar_modes)) then
          adjoint_scalar_rank = size(basis%test_scalar_modes)
          reuse_scalar_adjoint_cache = this%can_reuse_scalar_transport( &
               size(basis%scalar_modes),adjoint_scalar_rank,.true., &
               basis%scalar_value_revision,basis%scalar_storage_revision, &
               scalar_lift_revision)
       end if
    end if
    call this%prepare_forward_spatial_storage(r)
    call neko_scratch_registry%request_matrix(mass_local,mass_index,r,r,.true.)
    call neko_scratch_registry%request_matrix(trial_mass_local,trial_mass_index,r,r,.true.)

    started = real(MPI_WTIME(),rp)
    call this%assemble_cached_trial_metric(basis,weights,trial_mass_local, &
         has_scalar .and. reuse_scalar_cache)
    mass_local%x = trial_mass_local%x
    call basis%evaluate_active_metric(trial_mass_local,'trial',0.0_rp, &
         .not. constrained_enriched,mass_rank,mass_condition)
    if (mass_rank < r) call neko_error('adaptive ROM candidate mass matrix is singular')
    call this%assemble_forward_blocks(basis,weights,lift_velocity,lift_gradients,nu, &
         .false.,.false.,.true.,.false.,has_scalar, &
         scalar_diffusivity=scalar_diffusivity, &
         lift_scalar=lift_scalar,lift_scalar_gradients=lift_scalar_gradients, &
         reuse_scalar_cache=reuse_scalar_cache)
    forward_seconds = real(MPI_WTIME(),rp)-started

    adjoint_seconds = 0.0_rp
    if (constrained_enriched) then
       call neko_scratch_registry%request_matrix(e_mass_local,e_mass_index,e,e,.true.)
       call neko_scratch_registry%request_matrix(e_linear_local,e_linear_index,e,e,.true.)
       call neko_scratch_registry%request_matrix(e_implicit_local,e_implicit_index,e,e,.true.)
       call neko_scratch_registry%request_vector(e_constant_local,e_constant_index,e,.true.)
       started = real(MPI_WTIME(),rp)
       call this%assemble_cached_test_metric(basis,weights,e_mass_local, &
            has_scalar .and. reuse_scalar_adjoint_cache)
       call this%assemble_test_blocks(basis,weights,lift_velocity,lift_gradients,nu, &
            .false.,has_scalar,e_linear_local,e_constant_local,e_implicit_local, &
            scalar_diffusivity=scalar_diffusivity,lift_scalar=lift_scalar, &
            lift_scalar_gradients=lift_scalar_gradients, &
            reuse_scalar_cache=reuse_scalar_adjoint_cache)
       adjoint_seconds = real(MPI_WTIME(),rp)-started
       call this%set_enriched_blocks(e_mass_local,e_linear_local,e_implicit_local)
    end if
    call this%set_forward_metrics(mass_local,trial_mass_local)

    call neko_scratch_registry%relinquish_matrix([mass_index,trial_mass_index])
    if (constrained_enriched) then
       call neko_scratch_registry%relinquish_matrix([e_mass_index,e_linear_index,e_implicit_index])
       call neko_scratch_registry%relinquish_vector(e_constant_index)
    end if
    nullify(mass_local,trial_mass_local)
    nullify(e_mass_local,e_linear_local,e_implicit_local,e_constant_local)
  end subroutine rom_operators_assemble_adaptive_spatial_blocks

  !> Prepare design-dependent Brinkman/objective blocks for one candidate.
  !! Same-shape dense allocations persist across optimizer evaluations; values
  !! are reset before the candidate's spatial contractions are assembled.
  subroutine rom_operators_prepare_candidate_blocks(this, forward_rank, &
       enriched_rank, use_enriched)
    class(rom_operators_t), intent(inout) :: this
    integer, intent(in) :: forward_rank, enriched_rank
    logical, intent(in) :: use_enriched

    if (forward_rank < 1 .or. (use_enriched .and. enriched_rank < 1)) &
         call neko_error('invalid ROM candidate operator ranks')
    call rom_operators_ensure_matrix(this%candidate_brinkman, &
         forward_rank,forward_rank)
    call rom_operators_ensure_matrix(this%candidate_objective_brinkman, &
         forward_rank,forward_rank)
    this%candidate_brinkman%x = 0.0_rp
    this%candidate_objective_brinkman%x = 0.0_rp
    call this%candidate_brinkman_lift%init(forward_rank)
    call this%candidate_objective_lift%init(forward_rank)
    this%candidate_objective_constant = 0.0_rp
    if (use_enriched) then
       call rom_operators_ensure_matrix(this%candidate_enriched_brinkman, &
            enriched_rank,enriched_rank)
       call rom_operators_ensure_matrix(this%candidate_objective_enriched_cross, &
            enriched_rank,forward_rank)
       this%candidate_enriched_brinkman%x = 0.0_rp
       this%candidate_objective_enriched_cross%x = 0.0_rp
       call this%candidate_objective_enriched_lift%init(enriched_rank)
    end if
  end subroutine rom_operators_prepare_candidate_blocks

  !> Allocate a reduced matrix only when its required shape changes.
  subroutine rom_operators_ensure_matrix(matrix, nrows, ncols)
    type(matrix_t), intent(inout) :: matrix
    integer, intent(in) :: nrows, ncols
    if (matrix%get_nrows() /= nrows .or. matrix%get_ncols() /= ncols) &
         call matrix%init(nrows,ncols)
  end subroutine rom_operators_ensure_matrix

  !> Add the molecular full-stress diffusion block to local reduced operators.
  !! The supplied basis gradients and lift remain owned by the basis/lift;
  !! this operation owns only temporary strain and reduced operator storage.
  subroutine rom_operators_assemble_molecular_full_stress(weights, &
       velocity_gradients, lift_gradients, nu, implicit, constant)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: velocity_gradients(:, :, :), lift_gradients(:, :)
    real(kind=rp), intent(in) :: nu
    type(matrix_t), intent(inout) :: implicit
    type(vector_t), intent(inout) :: constant
    type(vector_t), allocatable :: strain_modes(:, :), lift_strain(:)
    type(vector_t) :: nu_field, lift
    type(matrix_t) :: operator
    integer :: r, n, c, i

    r = size(velocity_gradients,2)
    n = weights%size()
    if (r < 1 .or. size(velocity_gradients,1) /= 3 .or. &
         size(velocity_gradients,3) /= 3 .or. size(lift_gradients,1) /= 3 .or. &
         size(lift_gradients,2) /= 3 .or. constant%size() /= r) &
         call neko_error('molecular full-stress operator dimensions are inconsistent')
    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1,6
       call lift_strain(c)%init(n)
       do i = 1,r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)
    call nu_field%init(n)
    call vector_cfill(nu_field,nu)
    call rom_assemble_urans_closure(weights,nu_field,strain_modes,lift_strain, &
         operator,lift)
    call rom_operators_ensure_matrix(implicit,r,r)
    implicit%x = 0.0_rp
    implicit%x = -operator%x
    constant%x = constant%x-lift%x
    call operator%free(); call lift%free(); call nu_field%free()
    do c = 1,6
       call lift_strain(c)%free()
       do i = 1,r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes,lift_strain)
  end subroutine rom_operators_assemble_molecular_full_stress

  !> Assemble the common forward spatial contributions for fixed and adapted
  !! bases. All spatial inputs are borrowed from their explicit owners; this
  !! routine owns only the reduced blocks passed by the caller and cache state.
  !! The optional overintegration object supplies GL advection data while
  !! scalar diffusion deliberately remains on the GLL rule.  The optional
  !! velocity_terms selector keeps fixed assembly's velocity-before-scalar
  !! setup order while still sharing the scalar path with adaptive assembly.
  !! The optional full-stress selector composes velocity convection, molecular
  !! stress and scalar transport in the fixed-path production order.
  subroutine rom_operators_assemble_forward_spatial(weights, velocity_modes, &
       velocity_gradients, test_velocity_modes, test_velocity_gradients, lift_velocity, &
       lift_gradient, nu, petrov, dealias, include_velocity_diffusion, linear, constant, &
       implicit_linear, quadratic, scalar_diffusion_cache, &
       scalar_diffusion_lift_cache, scalar_transport_cache_hit, &
       scalar_metric_weight, scalar_modes, scalar_gradients, &
       test_scalar_modes, test_scalar_gradients, lift_scalar, lift_scalar_gradient, &
       scalar_diffusivity, overintegration, reuse_scalar_cache, velocity_terms, &
       molecular_full_stress)
    type(vector_t), intent(in) :: weights, velocity_modes(:,:), velocity_gradients(:,:,:)
    type(vector_t), intent(in) :: test_velocity_modes(:,:), test_velocity_gradients(:,:,:)
    type(vector_t), intent(in) :: lift_velocity(:), lift_gradient(:,:)
    real(kind=rp), intent(in) :: nu
    logical, intent(in) :: petrov, dealias, include_velocity_diffusion
    type(matrix_t), intent(inout) :: linear, implicit_linear, quadratic(:)
    type(matrix_t), intent(in) :: scalar_diffusion_cache
    type(vector_t), intent(in) :: scalar_diffusion_lift_cache
    real(kind=rp), intent(inout) :: scalar_transport_cache_hit
    type(vector_t), intent(inout) :: constant
    real(kind=rp), intent(in), optional :: scalar_metric_weight
    type(vector_t), intent(in), optional :: scalar_modes(:), scalar_gradients(:,:)
    type(vector_t), intent(in), optional :: test_scalar_modes(:), test_scalar_gradients(:,:)
    type(vector_t), intent(in), optional :: lift_scalar, lift_scalar_gradient(:), scalar_diffusivity
    type(rom_overintegration_t), intent(in), optional :: overintegration
    logical, intent(in), optional :: reuse_scalar_cache
    logical, intent(in), optional :: velocity_terms
    logical, intent(in), optional :: molecular_full_stress
    type(matrix_t) :: scalar_gll_diffusion
    type(vector_t) :: scalar_gll_lift
    logical :: use_cache, assemble_velocity, use_full_stress
    integer :: r, i

    r = size(velocity_modes,2)
    assemble_velocity = .true.
    if (present(velocity_terms)) assemble_velocity = velocity_terms
    use_full_stress = .false.
    if (present(molecular_full_stress)) use_full_stress = molecular_full_stress
    if (assemble_velocity) then
       if (dealias) then
          if (.not. present(overintegration)) error stop 'ROM GL assembly data missing'
          call rom_assemble_lift_convection_petrov(overintegration%weights, &
               overintegration%velocity_modes, overintegration%velocity_gradients, &
               overintegration%velocity_modes, overintegration%lift_velocity, &
               overintegration%lift_gradients, linear, constant)
          if (include_velocity_diffusion .and. .not. use_full_stress) &
               call rom_assemble_diffusion(weights, nu, &
               velocity_gradients, implicit_linear, lift_gradient, constant)
          call rom_assemble_convection_petrov(overintegration%weights, &
               overintegration%velocity_modes, overintegration%velocity_modes, &
               overintegration%velocity_gradients, quadratic)
       else if (petrov) then
          call rom_assemble_lift_convection_petrov(weights, velocity_modes, velocity_gradients, &
               test_velocity_modes, lift_velocity, lift_gradient, linear, constant)
          if (include_velocity_diffusion .and. .not. use_full_stress) &
               call rom_assemble_diffusion_petrov(weights, nu, &
               test_velocity_gradients, velocity_gradients, implicit_linear, lift_gradient, constant)
          call rom_assemble_convection_petrov(weights, test_velocity_modes, velocity_modes, &
               velocity_gradients, quadratic)
       else
          call rom_assemble_lift_convection(weights, velocity_modes, velocity_gradients, &
               lift_velocity, lift_gradient, linear, constant)
          if (include_velocity_diffusion .and. .not. use_full_stress) &
               call rom_assemble_diffusion(weights, nu, &
               velocity_gradients, implicit_linear, lift_gradient, constant)
          call rom_assemble_convection(weights, velocity_modes, velocity_gradients, quadratic)
       end if
       ! Preserve the production convention and order: velocity convection is
       ! negated before any later scalar transport contribution is assembled.
       do i = 1, r
          quadratic(i)%x = -quadratic(i)%x
       end do
    end if

    ! Preserve fixed assembly order while keeping molecular full-stress
    ! replacement policy with the operator owner: velocity convection first,
    ! then the stress diffusion/constant, then optional scalar transport.
    if (assemble_velocity .and. use_full_stress) &
         call rom_operators_assemble_molecular_full_stress(weights,velocity_gradients, &
              lift_gradient,nu,implicit_linear,constant)

    if (.not. present(scalar_modes)) return
    if (.not. present(scalar_metric_weight) .or. .not. present(scalar_gradients) .or. &
         .not. present(test_scalar_modes) .or. .not. present(test_scalar_gradients) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradient) .or. &
         .not. present(scalar_diffusivity)) &
         error stop 'incomplete ROM scalar assembly inputs'
    use_cache = .false.
    if (present(reuse_scalar_cache)) use_cache = reuse_scalar_cache
    if (dealias) then
       call rom_assemble_scalar_diffusion_petrov(weights, scalar_metric_weight, scalar_diffusivity, &
            scalar_gradients, scalar_gradients, lift_scalar_gradient, &
            scalar_gll_diffusion, scalar_gll_lift)
       implicit_linear%x = implicit_linear%x + scalar_gll_diffusion%x
       constant%x = constant%x + scalar_gll_lift%x
       call scalar_gll_diffusion%free(); call scalar_gll_lift%free()
       call rom_assemble_scalar_transport_petrov(overintegration%weights, scalar_metric_weight, &
            overintegration%velocity_modes, overintegration%scalar_modes, &
            overintegration%velocity_gradients, overintegration%scalar_gradients, &
            overintegration%scalar_modes, overintegration%scalar_gradients, &
            overintegration%lift_velocity, overintegration%scalar_lift, &
            overintegration%scalar_lift_gradients, overintegration%weights, linear, constant, &
            quadratic, implicit_linear, include_diffusion=.false.)
    else if (use_cache) then
       call rom_assemble_scalar_transport_petrov(weights, scalar_metric_weight, velocity_modes, &
            scalar_modes, velocity_gradients, scalar_gradients, scalar_modes, &
            scalar_gradients, lift_velocity, lift_scalar, lift_scalar_gradient, &
            scalar_diffusivity, linear, constant, quadratic, implicit_linear, include_diffusion=.false.)
       implicit_linear%x = implicit_linear%x + scalar_diffusion_cache%x
       constant%x = constant%x + scalar_diffusion_lift_cache%x
       scalar_transport_cache_hit = 1.0_rp
    else if (petrov) then
       call rom_assemble_scalar_transport_petrov(weights, scalar_metric_weight, velocity_modes, &
            scalar_modes, velocity_gradients, scalar_gradients, test_scalar_modes, &
            test_scalar_gradients, lift_velocity, lift_scalar, lift_scalar_gradient, &
            scalar_diffusivity, linear, constant, quadratic, implicit_linear)
    else
       call rom_assemble_scalar_transport(weights, scalar_metric_weight, velocity_modes, &
            scalar_modes, velocity_gradients, scalar_gradients, lift_velocity, lift_scalar, &
            lift_scalar_gradient, scalar_diffusivity, linear, constant, quadratic, implicit_linear)
    end if
  end subroutine rom_operators_assemble_forward_spatial

  !> Assemble the self-space tangent used by constrained enriched test modes.
  !! Its test axis is independent of the forward trial axis; the explicit
  !! selections here prevent accidental FF/EE axis substitution.
  subroutine rom_operators_assemble_test_spatial(this, weights, test_velocity_modes, &
       test_velocity_gradients, lift_velocity, lift_gradient, nu, dealias, linear, &
       constant, implicit_linear, scalar_metric_weight, test_scalar_modes, &
       test_scalar_gradients, lift_scalar, lift_scalar_gradient, scalar_diffusivity, &
       overintegration, reuse_scalar_cache, velocity_terms)
    class(rom_operators_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, test_velocity_modes(:,:), test_velocity_gradients(:,:,:)
    type(vector_t), intent(in) :: lift_velocity(:), lift_gradient(:,:)
    real(kind=rp), intent(in) :: nu
    logical, intent(in) :: dealias
    type(matrix_t), intent(inout) :: linear, implicit_linear
    type(vector_t), intent(inout) :: constant
    real(kind=rp), intent(in), optional :: scalar_metric_weight
    type(vector_t), intent(in), optional :: test_scalar_modes(:), test_scalar_gradients(:,:)
    type(vector_t), intent(in), optional :: lift_scalar, lift_scalar_gradient(:), scalar_diffusivity
    type(rom_overintegration_t), intent(in), optional :: overintegration
    logical, intent(in), optional :: reuse_scalar_cache
    logical, intent(in), optional :: velocity_terms
    type(matrix_t) :: scalar_gll_diffusion
    type(vector_t) :: scalar_gll_lift
    logical :: use_cache, assemble_velocity

    assemble_velocity = .true.
    if (present(velocity_terms)) assemble_velocity = velocity_terms
    if (assemble_velocity) then
       if (dealias) then
          if (.not. present(overintegration)) error stop 'ROM GL test assembly data missing'
          call rom_assemble_lift_convection_petrov(overintegration%weights, &
               overintegration%test_velocity_modes, overintegration%test_velocity_gradients, &
               overintegration%test_velocity_modes, overintegration%lift_velocity, &
               overintegration%lift_gradients, linear, constant)
       else
          call rom_assemble_lift_convection_petrov(weights, test_velocity_modes, &
               test_velocity_gradients, test_velocity_modes, lift_velocity, lift_gradient, linear, constant)
       end if
       call rom_assemble_diffusion_petrov(weights, nu, test_velocity_gradients, &
            test_velocity_gradients, implicit_linear, lift_gradient, constant)
    end if
    if (.not. present(test_scalar_modes)) return
    if (.not. present(scalar_metric_weight) .or. .not. present(test_scalar_gradients) .or. &
         .not. present(lift_scalar) .or. .not. present(lift_scalar_gradient) .or. &
         .not. present(scalar_diffusivity)) &
         error stop 'incomplete ROM enriched scalar assembly inputs'
    use_cache = .false.
    if (present(reuse_scalar_cache)) use_cache = reuse_scalar_cache
    if (dealias) then
       call rom_assemble_scalar_diffusion_petrov(weights, scalar_metric_weight, scalar_diffusivity, &
            test_scalar_gradients, test_scalar_gradients, lift_scalar_gradient, &
            scalar_gll_diffusion, scalar_gll_lift)
       implicit_linear%x = implicit_linear%x + scalar_gll_diffusion%x
       constant%x = constant%x + scalar_gll_lift%x
       call scalar_gll_diffusion%free(); call scalar_gll_lift%free()
       call rom_assemble_scalar_transport_petrov(overintegration%weights, scalar_metric_weight, &
            overintegration%test_velocity_modes, overintegration%test_scalar_modes, &
            overintegration%test_velocity_gradients, overintegration%test_scalar_gradients, &
            overintegration%test_scalar_modes, overintegration%test_scalar_gradients, &
            overintegration%lift_velocity, overintegration%scalar_lift, &
            overintegration%scalar_lift_gradients, overintegration%weights, linear, constant, &
            implicit_linear=implicit_linear, include_diffusion=.false.)
    else if (use_cache) then
       call rom_assemble_scalar_transport_petrov(weights, scalar_metric_weight, test_velocity_modes, &
            test_scalar_modes, test_velocity_gradients, test_scalar_gradients, test_scalar_modes, &
            test_scalar_gradients, lift_velocity, lift_scalar, lift_scalar_gradient, scalar_diffusivity, &
            linear, constant, implicit_linear=implicit_linear, include_diffusion=.false.)
       implicit_linear%x = implicit_linear%x + this%scalar_adjoint_diffusion_cache%x
       constant%x = constant%x + this%scalar_adjoint_diffusion_lift_cache%x
       this%scalar_transport_cache_hit = 1.0_rp
    else
       call rom_assemble_scalar_transport_petrov(weights, scalar_metric_weight, test_velocity_modes, &
            test_scalar_modes, test_velocity_gradients, test_scalar_gradients, test_scalar_modes, &
            test_scalar_gradients, lift_velocity, lift_scalar, lift_scalar_gradient, scalar_diffusivity, &
            linear, constant, implicit_linear=implicit_linear)
    end if
  end subroutine rom_operators_assemble_test_spatial

  subroutine rom_operators_invalidate_projected_tensor(this)
    class(rom_operators_t), intent(inout) :: this
    this%projected_tensor_cache_valid = .false.
  end subroutine rom_operators_invalidate_projected_tensor

  !> Check the production reuse predicate without inspecting spatial fields.
  !!
  !! This exact predicate is also available to focused cache-key diagnostics;
  !! callers supply the authoritative basis revisions and existing eligibility
  !! choices rather than fabricating a separate test-only key path.
  logical function rom_operators_can_reuse_projected_tensor(this, forward_rank, &
       adjoint_rank, basis_value_revision, basis_storage_revision, adaptive, &
       dealias, device_backend)
    class(rom_operators_t), intent(in) :: this
    integer, intent(in) :: forward_rank, adjoint_rank, device_backend
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    logical, intent(in) :: adaptive, dealias

    rom_operators_can_reuse_projected_tensor = this%projected_tensor_cache_valid .and. &
         .not. adaptive .and. (device_backend == 0 .or. dealias) .and. &
         this%projected_tensor_cache_forward_rank == forward_rank .and. &
         this%projected_tensor_cache_adjoint_rank == adjoint_rank .and. &
         this%projected_tensor_cache_basis_value_revision == basis_value_revision .and. &
         this%projected_tensor_cache_basis_storage_revision == basis_storage_revision
    if (.not. rom_operators_can_reuse_projected_tensor) return
    if (allocated(this%projected_convection_cache)) then
       rom_operators_can_reuse_projected_tensor = &
            size(this%projected_convection_cache) == forward_rank
    else
       rom_operators_can_reuse_projected_tensor = .false.
    end if
  end function rom_operators_can_reuse_projected_tensor

  subroutine rom_operators_copy_projected_tensor(this, tensor)
    class(rom_operators_t), intent(in) :: this
    type(matrix_t), intent(inout) :: tensor(:)
    integer :: k
    if (.not. allocated(this%projected_convection_cache)) &
         error stop 'ROM projected tensor cache is not allocated'
    if (size(tensor) /= size(this%projected_convection_cache)) &
         error stop 'ROM projected tensor cache copy shape mismatch'
    do k = 1, size(tensor)
       tensor(k)%x = this%projected_convection_cache(k)%x
    end do
  end subroutine rom_operators_copy_projected_tensor

  subroutine rom_operators_store_projected_tensor(this, tensor, forward_rank, &
       adjoint_rank, basis_value_revision, basis_storage_revision)
    class(rom_operators_t), intent(inout) :: this
    type(matrix_t), intent(in) :: tensor(:)
    integer, intent(in) :: forward_rank, adjoint_rank
    integer(i8), intent(in) :: basis_value_revision, basis_storage_revision
    integer :: k
    logical :: reuse_storage
    if (size(tensor) /= forward_rank) &
         error stop 'ROM projected tensor cache storage shape mismatch'
    do k = 1, forward_rank
       if (tensor(k)%get_nrows() /= adjoint_rank .or. &
            tensor(k)%get_ncols() /= adjoint_rank) &
            error stop 'ROM projected tensor cache matrix shape mismatch'
    end do
    reuse_storage = allocated(this%projected_convection_cache)
    if (reuse_storage) then
       reuse_storage = size(this%projected_convection_cache) == forward_rank
       if (reuse_storage) then
          do k = 1, forward_rank
             if (this%projected_convection_cache(k)%get_nrows() /= adjoint_rank .or. &
                  this%projected_convection_cache(k)%get_ncols() /= adjoint_rank) then
                reuse_storage = .false.
                exit
             end if
          end do
       end if
    end if
    if (.not. reuse_storage) then
       if (allocated(this%projected_convection_cache)) then
          do k = 1, size(this%projected_convection_cache)
             call this%projected_convection_cache(k)%free()
          end do
          deallocate(this%projected_convection_cache)
       end if
       allocate(this%projected_convection_cache(forward_rank))
    end if
    do k = 1, forward_rank
       if (this%projected_convection_cache(k)%get_nrows() /= adjoint_rank .or. &
            this%projected_convection_cache(k)%get_ncols() /= adjoint_rank) &
            call this%projected_convection_cache(k)%init(adjoint_rank, adjoint_rank)
       this%projected_convection_cache(k)%x = tensor(k)%x
    end do
    this%projected_tensor_cache_forward_rank = forward_rank
    this%projected_tensor_cache_adjoint_rank = adjoint_rank
    this%projected_tensor_cache_basis_value_revision = basis_value_revision
    this%projected_tensor_cache_basis_storage_revision = basis_storage_revision
    this%projected_tensor_cache_valid = .true.
  end subroutine rom_operators_store_projected_tensor

  subroutine rom_operators_free(this)
    class(rom_operators_t), intent(inout) :: this
    integer :: i
    call this%invalidate_projected_tensor()
    if (allocated(this%projected_convection_cache)) then
       do i = 1, size(this%projected_convection_cache)
          call this%projected_convection_cache(i)%free()
       end do
       deallocate(this%projected_convection_cache)
    end if
    this%projected_tensor_cache_forward_rank = 0
    this%projected_tensor_cache_adjoint_rank = 0
    this%projected_tensor_cache_basis_value_revision = -1_i8
    this%projected_tensor_cache_basis_storage_revision = -1_i8
    this%projected_tensor_cache_hit = 0.0_rp
    this%scalar_mixing_cache_valid = .false.
    this%scalar_mixing_cache_forward_rank = 0
    this%scalar_mixing_cache_adjoint_rank = 0
    this%scalar_mixing_cache_hit = 0.0_rp
    this%scalar_transport_cache_valid = .false.
    this%scalar_transport_cache_forward_rank = 0
    this%scalar_transport_cache_adjoint_rank = 0
    this%scalar_transport_cache_hit = 0.0_rp
    this%scalar_transport_cache_build_seconds = 0.0_rp
    call this%scalar_mass_cache%free()
    call this%scalar_adjoint_mass_cache%free()
    call this%scalar_diffusion_cache%free()
    call this%scalar_adjoint_diffusion_cache%free()
    call this%scalar_diffusion_lift_cache%free()
    call this%scalar_adjoint_diffusion_lift_cache%free()
    call this%mass%free()
    call this%trial_mass%free()
    call this%fixed_linear%free()
    call this%fixed_implicit%free()
    call this%enriched_mass%free()
    call this%enriched_fixed_linear%free()
    call this%enriched_fixed_implicit%free()
    call this%family_cross_mass%free()
    call this%fixed_constant%free()
    if (allocated(this%quadratic)) then
       do i = 1, size(this%quadratic)
          call this%quadratic(i)%free()
       end do
       deallocate(this%quadratic)
    end if
    call this%candidate_brinkman%free()
    call this%candidate_objective_brinkman%free()
    call this%candidate_brinkman_lift%free()
    call this%candidate_objective_lift%free()
    this%candidate_objective_constant = 0.0_rp
    call this%candidate_enriched_brinkman%free()
    call this%candidate_objective_enriched_lift%free()
    call this%candidate_objective_enriched_cross%free()
    if (allocated(this%candidate_brinkman_values)) &
         deallocate(this%candidate_brinkman_values)
    call this%candidate_forward_brinkman_tables%free()
    call this%candidate_enriched_brinkman_tables%free()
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
  end subroutine rom_operators_free

end module rom_operators
