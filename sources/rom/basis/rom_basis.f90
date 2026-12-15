!> Owned ROM basis storage and its current role-specific representations.
!!
!! The host trial matrix is the dictionary storage consumed by existing
!! projection and export paths. Equal-space working roles can select the same
!! vector tables; independently projected roles remain separately materialised.
module rom_basis
  use matrix, only: matrix_t
  use lapack_interfaces, only: dgesvd
  use vector, only: vector_t
  use field, only: field_t
  use field_math, only: field_copy, field_add2s2, field_rzero
  use dofmap, only: dofmap_t
  use coefs, only: coef_t
  use comm, only: NEKO_COMM, MPI_EXTRA_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_SUM, MPI_WTIME
  use operators, only: grad
  use rom_assembly, only: rom_assemble_mass, rom_assemble_mass_coupled, &
       rom_assemble_cross_mass, rom_glsc3_assembly_contribution, rom_reduce_buffer
  use neko_ext, only: vector_to_field, field_to_vector
  use vector_math, only: vector_copy, vector_add2s2, vector_glsc3
  use device, only: HOST_TO_DEVICE
  use scratch_registry, only: neko_scratch_registry
  use neko_config, only: NEKO_BCKND_DEVICE
  use utils, only: neko_error
  use logger, only: neko_log
  use num_types, only: rp, i8
  use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use rom_basis_transform, only: rom_basis_transform_t
  use rom_basis_transform_factory, only: rom_create_basis_transform
  use fluid_pnpn, only: fluid_pnpn_t
  use simulation_m, only: simulation_t
  use simulation_POD_state_recover, only: POD_state_recover_t
  use rom_lift, only: rom_lift_t
  use device, only: DEVICE_TO_HOST
  use rom_basis_projection, only: rom_project_basis, rom_project_test_basis, &
       rom_orthonormalize_projected_device, &
       rom_orthonormalize_projected_coupled_device, rom_restrict_scalar_basis
  use rom_projection_metrics, only: rom_divergence_norm, &
       rom_weak_continuity_norm, rom_bc_residual_norm
  implicit none
  private

  public :: rom_basis_t

  private :: rom_basis_storage_t
  type :: rom_basis_storage_t
     integer :: n_rows = 0
     integer :: n_modes = 0
     integer :: n_fields = 0
     ! Select the trial matrix as the test representation when construction
     ! proves the ordered spaces identical (for example enriched Galerkin).
     logical :: aliases_trial = .false.
     type(matrix_t), private :: modes
  end type rom_basis_storage_t

  !> Owns the spatial basis data, role-specific working arrays and provenance.
  !!
  !! `modes` stores the retained forward/trial dictionary. `test_basis` stores
  !! the existing test selection. Equal-space paths share active vector tables
  !! when construction guarantees identical values. Forward-constrained-enriched
  !! and Petrov paths retain separate test storage
  !! because their boundary projection applies BCs to a distinct test role and
  !! their family selection can differ from the trial role.
  type :: rom_basis_t
     integer :: n_rows = 0
     integer :: n_modes = 0
     integer :: n_fields = 0
     ! Revisions describe the complete ordered active trial/test pair. They
     ! remain monotonic across free/reinitialise cycles of this owner.
     integer(kind=i8) :: active_value_revision = 0_i8
     integer(kind=i8) :: active_storage_revision = 0_i8
     ! Scalar transport caches depend only on the scalar role; velocity-only
     ! adaptive updates must not invalidate an unchanged scalar representation.
     integer(kind=i8) :: scalar_value_revision = 0_i8
     integer(kind=i8) :: scalar_storage_revision = 0_i8
     type(matrix_t), private :: modes
     type(rom_basis_storage_t), private :: test_basis

     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     integer :: basis_forward_modes = 0
     integer :: basis_adjoint_modes = 0
     real(kind=rp) :: scalar_metric_weight = 1.0_rp

     integer :: rank_forward = 0
     integer :: rank_adjoint = 0
     integer :: rank_enriched = 0
     integer, private :: enriched_adjoint_rank = 0
     ! Column maps into append-only E=[F,A].  For non-enriched paths these
     ! preserve the corresponding family positions in the conceptual E map.
     integer, allocatable :: forward_family_indices(:), adjoint_family_indices(:)
     integer :: dictionary_n_forward = 0
     integer :: dictionary_n_adjoint = 0
     integer :: dictionary_numerical_rank = 0
     real(kind=rp) :: dictionary_mass_condition = huge(0.0_rp)
     real(kind=rp) :: dictionary_cross_mass_condition = huge(0.0_rp)
     integer :: active_trial_mass_rank = 0
     integer :: active_test_mass_rank = 0
     real(kind=rp) :: active_trial_mass_condition = huge(0.0_rp)
     real(kind=rp) :: active_test_mass_condition = huge(0.0_rp)
     real(kind=rp), allocatable :: pod_overlap_forward(:, :), pod_overlap_adjoint(:, :)
     real(kind=rp) :: cross_mass_sigma_min = 0.0_rp
     real(kind=rp) :: cross_mass_sigma_max = 0.0_rp
     real(kind=rp) :: cross_mass_condition = huge(0.0_rp)
     integer :: cross_mass_retained_rank = 0
     real(kind=rp), allocatable :: cross_mass_singular_values(:)

     ! Active host/device mode mirrors and their already-computed gradients.
     ! Pointer tables allow an equal-space test role to select the same vector
     ! objects as its trial role. Independently projected/enriched roles own
     ! separately allocated tables.
     type(vector_t), pointer :: velocity_modes(:, :) => null()
     type(vector_t), pointer :: velocity_gradients(:, :, :) => null()
     type(vector_t), pointer :: test_velocity_modes(:, :) => null()
     type(vector_t), pointer :: test_velocity_gradients(:, :, :) => null()
     type(vector_t), pointer :: scalar_modes(:) => null()
     type(vector_t), pointer :: scalar_gradients(:, :) => null()
     type(vector_t), pointer :: test_scalar_modes(:) => null()
     type(vector_t), pointer :: test_scalar_gradients(:, :) => null()

     ! Outer-reference mode data used by the current adaptive transformation.
     type(vector_t), pointer, private :: reference_velocity_modes(:, :) => null()
     type(vector_t), pointer, private :: reference_test_velocity_modes(:, :) => null()
     type(vector_t), allocatable, private :: reference_velocity_gradients(:, :, :)
     logical, private :: reference_test_uses_trial = .false.
     logical, private :: reference_modes_saved = .false.
     class(rom_basis_transform_t), allocatable :: transformer
     ! Reused spatial curl output for vector-potential mode updates.
     type(vector_t), private :: transform_correction_work(3)
   contains
     procedure, pass(this) :: free_working => rom_basis_free_working
     procedure, pass(this) :: free_working_velocity => rom_basis_free_working_velocity
     procedure, pass(this) :: free_working_scalar => rom_basis_free_working_scalar
     procedure, pass(this) :: free_working_metadata => rom_basis_free_working_metadata
     procedure, pass(this) :: free_reference => rom_basis_free_reference
     procedure, pass(this) :: has_reference => rom_basis_has_reference
     procedure, pass(this) :: reference_trial_rank => rom_basis_reference_trial_rank
     procedure, pass(this) :: reference_trial_mode => rom_basis_reference_trial_mode
     procedure, pass(this) :: test_reference_shares_trial => &
          rom_basis_test_reference_shares_trial
     procedure, pass(this) :: active_modes_can_share => &
          rom_basis_active_modes_can_share
     procedure, pass(this) :: test_rank => rom_basis_test_rank
     procedure, pass(this) :: get_enriched_adjoint_rank => &
          rom_basis_get_enriched_adjoint_rank
     procedure, pass(this) :: test_row_count => rom_basis_test_row_count
     procedure, pass(this) :: test_aliases_trial => rom_basis_test_aliases_trial
     procedure, pass(this) :: owns_test_dictionary_storage => &
          rom_basis_owns_test_dictionary_storage
     procedure, pass(this) :: bind_trial_dictionary => &
          rom_basis_bind_trial_dictionary
     procedure, pass(this) :: bind_test_dictionary => &
          rom_basis_bind_test_dictionary
     procedure, pass(this) :: release_dictionary_staging => &
          rom_basis_release_dictionary_staging
     procedure, pass(this) :: has_dictionary_staging => &
          rom_basis_has_dictionary_staging
     procedure, pass(this) :: project_reference_trajectory => &
          rom_basis_project_reference_trajectory
     procedure, pass(this) :: copy_trial_rows => rom_basis_copy_trial_rows
     procedure, pass(this) :: restrict_scalar_representation => &
          rom_basis_restrict_scalar_representation
     procedure, pass(this) :: has_independent_test_reference => &
          rom_basis_has_independent_test_reference
     procedure, pass(this) :: save_reference => rom_basis_save_reference
     procedure, pass(this) :: capture_adaptive_reference => &
          rom_basis_capture_adaptive_reference
     procedure, pass(this) :: free_adaptive_reference => &
          rom_basis_free_adaptive_reference
     procedure, pass(this) :: free => rom_basis_free
     procedure, pass(this) :: mark_active_values_changed => &
          rom_basis_mark_active_values_changed
     procedure, pass(this) :: mark_active_storage_changed => &
          rom_basis_mark_active_storage_changed
     procedure, pass(this) :: prepare_gradients => rom_basis_prepare_gradients
     procedure, pass(this) :: assemble_trial_metric => rom_basis_assemble_trial_metric
     procedure, pass(this) :: evaluate_active_metric => rom_basis_evaluate_active_metric
     procedure, pass(this) :: check_active_metric => rom_basis_check_active_metric
     procedure, pass(this) :: evaluate_cross_metric => rom_basis_evaluate_cross_metric
     procedure, pass(this) :: assemble_test_metric => rom_basis_assemble_test_metric
     procedure, pass(this) :: assemble_trial_test_metric => &
          rom_basis_assemble_trial_test_metric
     procedure, pass(this) :: reconstruct_velocity => rom_basis_reconstruct_velocity
     procedure, pass(this) :: reconstruct_scalar => rom_basis_reconstruct_scalar
     procedure, pass(this) :: project_trial_modes => rom_basis_project_trial_modes
     procedure, pass(this) :: project_test_modes => rom_basis_project_test_modes
     procedure, pass(this) :: family_is_mass_orthonormal => &
          rom_basis_family_is_mass_orthonormal
     procedure, pass(this) :: prepare_projected_family => &
          rom_basis_prepare_projected_family
     procedure, pass(this) :: copy_test_rows => rom_basis_copy_test_rows
     procedure, pass(this) :: set_mode_representations => &
          rom_basis_set_mode_representations
     procedure, pass(this) :: retain_forward_modes => &
          rom_basis_retain_forward_modes
     procedure, pass(this) :: retain_adjoint_modes => &
          rom_basis_retain_adjoint_modes
     procedure, pass(this) :: project_initial_state => &
          rom_basis_project_initial_state
     procedure, pass(this) :: apply_adaptive_velocity => &
          rom_basis_apply_adaptive_velocity
     procedure, pass(this) :: update_adaptive_velocity => &
          rom_basis_update_adaptive_velocity
     procedure, pass(this) :: update_from_design => &
          rom_basis_update_from_design
     procedure, pass(this) :: compute_pod_overlaps => &
          rom_basis_compute_pod_overlaps
     procedure, pass(this) :: compute_family_cross_mass => &
          rom_basis_compute_family_cross_mass
     procedure, pass(this) :: set_family_provenance => &
          rom_basis_set_family_provenance
     procedure, pass(this) :: install_constrained_families => &
          rom_basis_install_constrained_families
     procedure, pass(this) :: materialize_active_modes => &
          rom_basis_materialize_active_modes
     procedure, pass(this) :: append_family_columns => &
          rom_basis_append_family_columns
     procedure, pass(this) :: configure_transform => &
          rom_basis_configure_transform
     procedure, pass(this) :: has_transform => rom_basis_has_transform
     procedure, pass(this) :: requires_transform_factor => &
          rom_basis_requires_transform_factor
     procedure, pass(this) :: requires_velocity_diagnostics => &
          rom_basis_requires_velocity_diagnostics
     procedure, pass(this) :: transform_reference_size => &
          rom_basis_transform_reference_size
     procedure, pass(this) :: prepare_transform_candidate => &
          rom_basis_prepare_transform_candidate
     procedure, pass(this) :: prepare_transform_pullback => &
          rom_basis_prepare_transform_pullback
     procedure, pass(this) :: pullback_transform_velocity_column => &
          rom_basis_pullback_transform_velocity_column
     procedure, pass(this), private :: diagnose_velocity_modes => &
          rom_basis_diagnose_velocity_modes
     procedure, pass(this) :: diagnose_active_velocity_modes => &
          rom_basis_diagnose_active_velocity_modes
  end type rom_basis_t

contains

  !> Project the streamed FOM trajectory into this basis' trial coordinates.
  !! The basis owns dictionary selection; this operation also stages SEM
  !! weights to host because the native POD recovery projection consumes host
  !! arrays. The streamed lift and optional expected rank are passed by the
  !! closure that owns their mathematical policy.
  subroutine rom_basis_project_reference_trajectory(this, simulation, weights, lift, &
       times, reference, expected_rank)
    class(rom_basis_t), intent(in) :: this
    type(simulation_t), intent(inout) :: simulation
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    real(kind=rp), allocatable, intent(out) :: times(:), reference(:,:)
    integer, intent(in), optional :: expected_rank
    if (.not. allocated(simulation%state_recover)) &
         call neko_error('ROM reference projection requires POD state recovery')
    if (.not. allocated(this%modes%x)) &
         call neko_error('ROM reference projection has no active trial dictionary')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call weights%copy_from(DEVICE_TO_HOST,sync=.true.)
    select type (recovery => simulation%state_recover)
    type is (POD_state_recover_t)
       if (present(expected_rank)) then
          call recovery%project_rom_reference(this%modes%x,weights%x, &
               this%scalar_metric_weight,lift,times,reference, &
               expected_rank=expected_rank)
       else
          call recovery%project_rom_reference(this%modes%x,weights%x, &
               this%scalar_metric_weight,lift,times,reference)
       end if
    class default
       call neko_error('ROM reference projection requires streamed POD state recovery')
    end select
  end subroutine rom_basis_project_reference_trajectory

  !> Own the append-only forward/adjoint family maps and their retained ranks.
  subroutine rom_basis_set_family_provenance(this, forward_rank, adjoint_rank, &
       enriched_rank, same_family)
    class(rom_basis_t), intent(inout) :: this
    integer, intent(in) :: forward_rank, adjoint_rank, enriched_rank
    logical, intent(in) :: same_family
    integer :: i
    if (forward_rank < 1 .or. adjoint_rank < 1 .or. enriched_rank < 1) &
         call neko_error('ROM family provenance ranks must be positive')
    if (same_family .and. forward_rank /= adjoint_rank) call neko_error( &
         'shared ROM family provenance requires equal forward and adjoint ranks')
    if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
    if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)
    allocate(this%forward_family_indices(forward_rank), &
         this%adjoint_family_indices(adjoint_rank))
    this%forward_family_indices = [(i,i=1,forward_rank)]
    if (same_family) then
       this%adjoint_family_indices = this%forward_family_indices
    else
       this%adjoint_family_indices = [(i,i=forward_rank+1, &
            forward_rank+adjoint_rank)]
    end if
    this%rank_forward = forward_rank
    this%rank_adjoint = adjoint_rank
    this%rank_enriched = enriched_rank
    this%dictionary_n_forward = forward_rank
    this%dictionary_n_adjoint = merge(0,adjoint_rank,same_family)
    this%enriched_adjoint_rank = this%test_basis%n_modes
  end subroutine rom_basis_set_family_provenance

  !> Independently prepare the constrained F/A families and install their
  !! selected trial/test dictionary. Family orthogonalization is deliberately
  !! separate; the enriched dictionary is append-only and never removes the
  !! cross-family component of A along F.
  subroutine rom_basis_install_constrained_families(this, forward, adjoint, &
       raw_forward, raw_adjoint, n, fields, mass, tolerance, enriched_galerkin, &
       forward_enriched_adjoint, scale_enriched_trial, same_family, &
       forward_rank, adjoint_rank, enriched_rank)
    class(rom_basis_t), intent(inout) :: this
    real(kind=rp), allocatable, intent(inout) :: forward(:,:), adjoint(:,:)
    real(kind=rp), intent(in) :: raw_forward(:,:), raw_adjoint(:,:), mass(:), tolerance
    integer, intent(in) :: n, fields
    logical, intent(in) :: enriched_galerkin, forward_enriched_adjoint
    logical, intent(in) :: scale_enriched_trial, same_family
    integer, intent(inout) :: forward_rank, adjoint_rank
    integer, intent(out) :: enriched_rank
    integer, allocatable :: forward_index(:), adjoint_index(:)
    real(kind=rp), allocatable :: forward_norms(:), forward_crosses(:)
    real(kind=rp), allocatable :: adjoint_norms(:), adjoint_crosses(:), enriched(:,:)
    real(kind=rp), allocatable :: test_enriched(:,:)
    integer :: original_forward_rank, original_adjoint_rank
    logical :: forward_ok, adjoint_ok

    original_forward_rank = size(forward,2)
    original_adjoint_rank = size(adjoint,2)
    if (n < 1 .or. (fields /= 3 .and. fields /= 4) .or. &
         size(mass) /= n .or. size(forward,1) /= fields*n .or. &
         size(adjoint,1) /= fields*n .or. size(raw_forward,1) /= fields*n .or. &
         size(raw_adjoint,1) /= fields*n .or. original_forward_rank < 1 .or. &
         original_adjoint_rank < 1 .or. .not. ieee_is_finite(tolerance) .or. &
         tolerance < 0.0_rp .or. this%scalar_metric_weight <= 0.0_rp) &
         call neko_error('constrained ROM family installation received invalid dimensions or metric')
    allocate(forward_index(original_forward_rank), &
         adjoint_index(original_forward_rank+original_adjoint_rank), &
         forward_norms(original_forward_rank),forward_crosses(original_forward_rank), &
         adjoint_norms(original_forward_rank+original_adjoint_rank), &
         adjoint_crosses(original_forward_rank+original_adjoint_rank))
    call this%prepare_projected_family(forward,n,fields,mass, &
         this%scalar_metric_weight,tolerance,forward_rank,forward_index, &
         forward_norms,forward_crosses,forward_ok)
    call this%prepare_projected_family(adjoint,n,fields,mass, &
         this%scalar_metric_weight,tolerance,adjoint_rank,adjoint_index, &
         adjoint_norms,adjoint_crosses,adjoint_ok)
    if (.not. forward_ok .or. .not. adjoint_ok .or. forward_rank < 1 .or. &
         adjoint_rank < 1 .or. size(forward,1) /= fields*n .or. &
         size(adjoint,1) /= fields*n .or. size(forward,2) < forward_rank .or. &
         size(adjoint,2) < adjoint_rank) call neko_error( &
         'constrained ROM families failed independent mass orthonormalization')
    forward = forward(:,1:forward_rank)
    adjoint = adjoint(:,1:adjoint_rank)

    enriched_rank = 0
    if (forward_enriched_adjoint .or. enriched_galerkin) then
       call this%append_family_columns(forward,adjoint,enriched)
       enriched_rank = size(enriched,2)
    end if
    if (enriched_galerkin) then
       if (scale_enriched_trial) then
          if (fields /= 4) call neko_error( &
               'scaled E:E trial modes require one velocity and one scalar')
          allocate(test_enriched(size(enriched,1),size(enriched,2)))
          test_enriched = enriched
          call rom_basis_scale_enriched_trial(enriched, forward_rank, &
               adjoint_rank, n, mass)
          call this%set_mode_representations(enriched,test_enriched,fields,.false.)
          deallocate(test_enriched)
       else
          call this%set_mode_representations(enriched,enriched,fields,.true.)
       end if
       if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
       if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
       call this%compute_pod_overlaps(this%modes%x,raw_forward,raw_adjoint, &
            n,fields,mass,this%scalar_metric_weight)
    else if (forward_enriched_adjoint) then
       if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
       if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
       call this%set_mode_representations(forward,enriched,fields,.false.)
    else
       if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
       if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
       call this%set_mode_representations(forward,adjoint,fields,.false.)
    end if
    call this%set_family_provenance(forward_rank,adjoint_rank,enriched_rank,same_family)
  end subroutine rom_basis_install_constrained_families

  !> Cap only the scalar parts of adjoint-derived E columns, using the median
  !! scalar/velocity norm ratio of the forward family. The test dictionary
  !! remains the original unscaled E space, so this is a projected-adjoint
  !! formulation even though both user-selected families are E.
  subroutine rom_basis_scale_enriched_trial(modes, n_forward, n_adjoint, n, mass)
    real(kind=rp), intent(inout) :: modes(:,:)
    integer, intent(in) :: n_forward, n_adjoint, n
    real(kind=rp), intent(in) :: mass(:)
    real(kind=rp), allocatable :: norms(:,:), ratios(:), sorted(:)
    real(kind=rp) :: velocity2, scalar2, median, alpha, key
    integer :: i, j, c, ierr
    character(len=256) :: message

    if (n_forward < 1 .or. n_adjoint < 1 .or. n < 1 .or. &
         size(mass) /= n .or. size(modes,1) /= 4*n .or. &
         size(modes,2) /= n_forward+n_adjoint) call neko_error( &
         'scaled E:E modes received inconsistent ranks or dimensions')
    allocate(norms(2,n_forward+n_adjoint), ratios(n_forward+n_adjoint), &
         sorted(n_forward))
    norms = 0.0_rp
    do i = 1, n_forward+n_adjoint
       do c = 1, 3
          norms(1,i) = norms(1,i) + sum(mass * &
               modes((c-1)*n+1:c*n,i)**2)
       end do
       norms(2,i) = sum(mass * modes(3*n+1:4*n,i)**2)
    end do
    call MPI_Allreduce(MPI_IN_PLACE,norms,size(norms),MPI_EXTRA_PRECISION, &
         MPI_SUM,NEKO_COMM,ierr)
    do i = 1, size(ratios)
       velocity2 = max(0.0_rp,norms(1,i))
       scalar2 = max(0.0_rp,norms(2,i))
       if (scalar2 == 0.0_rp) then
          ratios(i) = 0.0_rp
       else if (velocity2 == 0.0_rp) then
          ratios(i) = huge(1.0_rp)
       else
          ratios(i) = sqrt(scalar2/velocity2)
       end if
    end do
    sorted = ratios(:n_forward)
    do i = 2, n_forward
       key = sorted(i)
       j = i-1
       do while (j >= 1)
          if (sorted(j) <= key) exit
          sorted(j+1) = sorted(j)
          j = j-1
       end do
       sorted(j+1) = key
    end do
    if (mod(n_forward,2) == 1) then
       median = sorted((n_forward+1)/2)
    else
       median = 0.5_rp*sorted(n_forward/2) + &
            0.5_rp*sorted(n_forward/2+1)
    end if
    write(message,'("Scaled E:E forward median scalar/velocity ratio: ",ES14.6)') median
    call neko_log%message(trim(message))
    do i = 1, n_adjoint
       alpha = 1.0_rp
       if (ratios(n_forward+i) > median .and. ratios(n_forward+i) > 0.0_rp) &
            alpha = median/ratios(n_forward+i)
       modes(3*n+1:4*n,n_forward+i) = &
            alpha*modes(3*n+1:4*n,n_forward+i)
       write(message,'("Scaled E:E adjoint mode ",I0," scalar factor: ",ES14.6)') i,alpha
       call neko_log%message(trim(message))
    end do
    deallocate(norms,ratios,sorted)
  end subroutine rom_basis_scale_enriched_trial

  !> Concatenate independently prepared families in their original order.
  !! No cross-family orthogonalization or truncation is performed here.
  subroutine rom_basis_append_family_columns(this, forward, adjoint, enriched)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), intent(in) :: forward(:,:), adjoint(:,:)
    real(kind=rp), allocatable, intent(out) :: enriched(:,:)
    integer :: nf, na

    nf = size(forward,2); na = size(adjoint,2)
    if (size(forward,1) < 1 .or. size(forward,1) /= size(adjoint,1) .or. &
         nf < 1 .or. na < 1) call neko_error( &
         'ROM enriched family append requires equal rows and nonempty families')
    allocate(enriched(size(forward,1),nf+na))
    enriched(:,1:nf) = forward
    enriched(:,nf+1:nf+na) = adjoint
  end subroutine rom_basis_append_family_columns

  !> Compute reduced metric overlaps from the retained enriched dictionary to
  !! the original forward and adjoint POD families. Results are replicated
  !! coefficient arrays produced by one packed global reduction per family.
  subroutine rom_basis_compute_pod_overlaps(this, enriched, forward, adjoint, &
       n, fields, mass, scalar_weight)
    class(rom_basis_t), intent(inout) :: this
    real(kind=rp), intent(in) :: enriched(:,:), forward(:,:), adjoint(:,:)
    integer, intent(in) :: n, fields
    real(kind=rp), intent(in) :: mass(:), scalar_weight
    real(kind=rp), allocatable :: local_forward(:), local_adjoint(:)
    integer :: re, rf, ra, i, j, c, q, k
    real(kind=rp) :: value

    re = size(enriched,2); rf = size(forward,2); ra = size(adjoint,2)
    if (n < 1 .or. size(mass) < n .or. fields < 3 .or. fields > 4 .or. &
         size(enriched,1) /= n*fields .or. size(forward,1) /= n*fields .or. &
         size(adjoint,1) /= n*fields .or. rf < 1 .or. ra < 1 .or. re < 1 .or. &
         scalar_weight <= 0.0_rp) call neko_error( &
         'POD coordinate overlap received inconsistent basis dimensions')
    if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
    if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
    allocate(this%pod_overlap_forward(re,rf),this%pod_overlap_adjoint(re,ra), &
         local_forward(re*rf),local_adjoint(re*ra))
    do j = 1,rf
       do i = 1,re
          value = 0.0_rp
          do c = 1,3
             do q = 1,n
                value = value+mass(q)*enriched((c-1)*n+q,i)*forward((c-1)*n+q,j)
             end do
          end do
          if (fields == 4) then
             do q = 1,n
                value = value+scalar_weight*mass(q)*enriched(3*n+q,i)*forward(3*n+q,j)
             end do
          end if
          k = i+(j-1)*re
          local_forward(k) = value
       end do
    end do
    do j = 1,ra
       do i = 1,re
          value = 0.0_rp
          do c = 1,3
             do q = 1,n
                value = value+mass(q)*enriched((c-1)*n+q,i)*adjoint((c-1)*n+q,j)
             end do
          end do
          if (fields == 4) then
             do q = 1,n
                value = value+scalar_weight*mass(q)*enriched(3*n+q,i)*adjoint(3*n+q,j)
             end do
          end if
          k = i+(j-1)*re
          local_adjoint(k) = value
       end do
    end do
    call rom_reduce_buffer(local_forward,already_global=.false.)
    call rom_reduce_buffer(local_adjoint,already_global=.false.)
    this%pod_overlap_forward = reshape(local_forward,shape(this%pod_overlap_forward))
    this%pod_overlap_adjoint = reshape(local_adjoint,shape(this%pod_overlap_adjoint))
    deallocate(local_forward,local_adjoint)
  end subroutine rom_basis_compute_pod_overlaps

  !> Assemble the preserved F-to-A cross metric for diagnostic/export use.
  !! The coefficient matrix remains owned by the operator component; family
  !! ordering and the local/global contraction contract belong to the basis.
  subroutine rom_basis_compute_family_cross_mass(this, weights, offset_a, cross_mass)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: offset_a
    type(matrix_t), intent(inout) :: cross_mass
    real(kind=rp), allocatable :: local(:)
    real(kind=rp) :: value
    integer :: nf, na, i, j, c, index

    if (.not. allocated(this%forward_family_indices) .or. &
         .not. allocated(this%adjoint_family_indices)) return
    nf = this%dictionary_n_forward
    na = this%dictionary_n_adjoint
    if (nf < 1 .or. na < 1) return
    if (offset_a < 0) call neko_error('ROM family cross metric offset is negative')
    if (.not. associated(this%velocity_modes) .or. &
         .not. associated(this%test_velocity_modes)) call neko_error( &
         'ROM family cross metric requested before trial/test modes were loaded')
    if (offset_a+na > size(this%test_velocity_modes,2) .or. &
         nf > size(this%velocity_modes,2)) call neko_error( &
         'ROM family cross-mass indices exceed the active test dictionary')
    if (associated(this%scalar_modes) .neqv. associated(this%test_scalar_modes)) &
         call neko_error('ROM family cross metric has inconsistent scalar role storage')
    call cross_mass%free()
    call cross_mass%init(nf,na)
    allocate(local(nf*na)); local = 0.0_rp
    do j = 1,na
       do i = 1,nf
          value = 0.0_rp
          do c = 1,3
             value = value + rom_glsc3_assembly_contribution(this%velocity_modes(c,i),weights, &
                  this%test_velocity_modes(c,offset_a+j))
          end do
          if (associated(this%scalar_modes)) value = value + &
               this%scalar_metric_weight*rom_glsc3_assembly_contribution(this%scalar_modes(i),weights, &
               this%test_scalar_modes(offset_a+j))
          index = i+(j-1)*nf
          local(index) = value
       end do
    end do
    call rom_reduce_buffer(local,already_global=(NEKO_BCKND_DEVICE .eq. 1))
    cross_mass%x = reshape(local,[nf,na])
    deallocate(local)
  end subroutine rom_basis_compute_family_cross_mass

  !> Apply the candidate spatial transform to trial and test velocity modes.
  !! Independent constrained test references are transformed with their own
  !! boundary role; equal-space tests select or refresh the trial result.
  subroutine rom_basis_apply_adaptive_velocity(this, fluid, ratio, &
       admissibility_tolerance, project_trial, u, v, w, transform_factor)
    class(rom_basis_t), intent(inout) :: this
    class(*), intent(inout) :: fluid
    type(vector_t), intent(in) :: ratio
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_trial
    type(field_t), intent(inout) :: u, v, w
    type(vector_t), intent(in), optional :: transform_factor
    integer :: r, e, i, c

    if (.not. allocated(this%transformer)) call neko_error( &
         'adaptive basis transform has not been configured')
    if (.not. this%reference_modes_saved .or. &
         .not. associated(this%reference_velocity_modes)) &
         call neko_error('adaptive basis transform has no reference trial modes')
    r = size(this%reference_velocity_modes,2)
    if (r < 1 .or. size(this%velocity_modes,2) /= r) &
         call neko_error('adaptive basis trial transform rank mismatch')
    do i = 1,r
       if (present(transform_factor)) then
          call this%transformer%apply_velocity_column(fluid, &
               this%reference_velocity_modes(:,i),transform_factor, &
               this%velocity_modes(:,i),admissibility_tolerance,project_trial, &
               u,v,w,this%transform_correction_work,mode_index=i)
       else
          call this%transformer%apply_velocity_column(fluid, &
               this%reference_velocity_modes(:,i),ratio,this%velocity_modes(:,i), &
               admissibility_tolerance,project_trial,u,v,w,this%transform_correction_work)
       end if
    end do
    if (associated(this%reference_test_velocity_modes) .or. &
         this%reference_test_uses_trial) then
       e = r
       if (.not. this%reference_test_uses_trial) &
            e = size(this%reference_test_velocity_modes,2)
       if (size(this%test_velocity_modes,2) /= e) call neko_error( &
            'adaptive basis test transform rank mismatch')
       do i = 1,e
          if (present(transform_factor)) then
             if (this%reference_test_uses_trial) then
                call this%transformer%apply_velocity_column(fluid, &
                     this%reference_velocity_modes(:,i),transform_factor, &
                     this%test_velocity_modes(:,i),admissibility_tolerance,.false., &
                     u,v,w,this%transform_correction_work,mode_index=i,test_mode=.true.)
             else
                call this%transformer%apply_velocity_column(fluid, &
                     this%reference_test_velocity_modes(:,i),transform_factor, &
                     this%test_velocity_modes(:,i),admissibility_tolerance,.false., &
                     u,v,w,this%transform_correction_work,mode_index=i,test_mode=.true.)
             end if
          else
             if (this%reference_test_uses_trial) then
                call this%transformer%apply_velocity_column(fluid, &
                     this%reference_velocity_modes(:,i),ratio, &
                     this%test_velocity_modes(:,i),admissibility_tolerance,.false., &
                     u,v,w,this%transform_correction_work)
             else
                call this%transformer%apply_velocity_column(fluid, &
                     this%reference_test_velocity_modes(:,i),ratio, &
                     this%test_velocity_modes(:,i),admissibility_tolerance,.false., &
                     u,v,w,this%transform_correction_work)
             end if
          end if
       end do
    else
       e = size(this%test_velocity_modes,2)
       if (e /= r) call neko_error( &
            'adaptive Galerkin basis requires identical forward and adjoint ranks')
       if (.not. associated(this%test_velocity_modes,this%velocity_modes)) then
          do i = 1,r
             do c = 1,3
                call vector_copy(this%test_velocity_modes(c,i), &
                     this%velocity_modes(c,i))
             end do
          end do
       end if
    end if
  end subroutine rom_basis_apply_adaptive_velocity

  !> Apply one candidate transform to the active velocity basis and rebuild
  !! all velocity/scalar derivatives through the basis owner.
  subroutine rom_basis_update_adaptive_velocity(this, fluid, ratio, &
       admissibility_tolerance, project_trial, u, v, w, velocity_dof, &
       velocity_coefs, share_trial_test, apply_seconds, gradient_seconds, &
       transform_factor, scalar_dof, scalar_coefs)
    class(rom_basis_t), intent(inout) :: this
    class(*), intent(inout) :: fluid
    type(vector_t), intent(in) :: ratio
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_trial, share_trial_test
    type(field_t), intent(inout) :: u, v, w
    type(dofmap_t), intent(in) :: velocity_dof
    type(coef_t), intent(in) :: velocity_coefs
    real(kind=rp), intent(out) :: apply_seconds, gradient_seconds
    type(vector_t), intent(in), optional :: transform_factor
    type(dofmap_t), intent(in), optional :: scalar_dof
    type(coef_t), intent(in), optional :: scalar_coefs
    real(kind=rp) :: started

    started = real(MPI_WTIME(),rp)
    if (present(transform_factor)) then
       call this%apply_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
            project_trial,u,v,w,transform_factor)
    else
       call this%apply_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
            project_trial,u,v,w)
    end if
    apply_seconds = real(MPI_WTIME(),rp)-started

    started = real(MPI_WTIME(),rp)
    if (present(scalar_dof) .or. present(scalar_coefs)) then
       if (.not. present(scalar_dof) .or. .not. present(scalar_coefs)) &
            call neko_error('adaptive basis update requires both scalar gradient inputs')
       call this%prepare_gradients(velocity_dof,velocity_coefs,scalar_dof, &
            scalar_coefs,share_trial_test,mark_values_changed=.false.)
    else
       call this%prepare_gradients(velocity_dof,velocity_coefs, &
            share_trial_test=share_trial_test,mark_values_changed=.false.)
    end if
    gradient_seconds = real(MPI_WTIME(),rp)-started
  end subroutine rom_basis_update_adaptive_velocity

  !> Own the full design-to-active-basis update and its temporary storage.
  !! The problem supplies only mesh fields, native maps, metric weights and
  !! transform policy; the basis owns candidate construction, mode updates,
  !! derivative preparation, optional admissibility diagnostics and revisions.
  subroutine rom_basis_update_from_design(this, fluid, mapped, weights, u, v, w, &
       velocity_dof, velocity_coefs, tau, admissibility_tolerance, &
       constrained_test, diagnose, apply_seconds, gradient_seconds, &
       strong_divergence, weak_continuity, boundary_residual, scalar_dof, &
       scalar_coefs)
    class(rom_basis_t), intent(inout) :: this
    class(*), intent(inout) :: fluid
    type(vector_t), intent(in) :: mapped, weights
    type(field_t), intent(inout) :: u, v, w
    type(dofmap_t), intent(in) :: velocity_dof
    type(coef_t), intent(in) :: velocity_coefs
    real(kind=rp), intent(in) :: tau, admissibility_tolerance
    logical, intent(in) :: constrained_test, diagnose
    real(kind=rp), intent(out) :: apply_seconds, gradient_seconds
    real(kind=rp), intent(out) :: strong_divergence, weak_continuity
    real(kind=rp), intent(out) :: boundary_residual
    type(dofmap_t), intent(in), optional :: scalar_dof
    type(coef_t), intent(in), optional :: scalar_coefs
    type(vector_t), pointer :: ratio, reference_difference, transform_factor
    type(field_t), pointer :: field, gx, gy
    integer :: ratio_index, reference_difference_index, transform_factor_index
    integer :: field_index, gx_index, gy_index, n
    logical :: project_candidate, share_trial_test, needs_transform_factor

    if (.not. this%has_reference()) call neko_error( &
         'design-dependent ROM reference modes are not available')
    n = mapped%size()
    if (n /= this%transform_reference_size()) call neko_error( &
         'design-dependent ROM mapped field has the wrong size')
    if (present(scalar_dof) .neqv. present(scalar_coefs)) call neko_error( &
         'adaptive basis update requires both scalar gradient inputs')
    share_trial_test = this%active_modes_can_share(constrained_test)
    if (.not. allocated(this%transformer)) call neko_error( &
         'adaptive basis transform has not been configured')
    needs_transform_factor = this%transformer%requires_transform_factor()
    call neko_scratch_registry%request_vector(ratio,ratio_index,n,.true.)
    call neko_scratch_registry%request_vector(reference_difference, &
         reference_difference_index,n,.true.)
    if (needs_transform_factor) &
         call neko_scratch_registry%request_vector(transform_factor, &
         transform_factor_index,n,.true.)
    if (needs_transform_factor) then
       call this%prepare_transform_candidate(mapped,tau,ratio, &
            reference_difference,project_candidate,transform_factor)
    else
       call this%prepare_transform_candidate(mapped,tau,ratio, &
            reference_difference,project_candidate)
    end if

    call neko_scratch_registry%request_field(field,field_index,velocity_dof,.true.)
    call neko_scratch_registry%request_field(gx,gx_index,velocity_dof,.true.)
    call neko_scratch_registry%request_field(gy,gy_index,velocity_dof,.true.)
    if (needs_transform_factor) then
       if (present(scalar_dof)) then
          call this%update_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
               project_candidate,field,gx,gy,velocity_dof,velocity_coefs, &
               share_trial_test,apply_seconds,gradient_seconds,transform_factor, &
               scalar_dof,scalar_coefs)
       else
          call this%update_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
               project_candidate,field,gx,gy,velocity_dof,velocity_coefs, &
               share_trial_test,apply_seconds,gradient_seconds,transform_factor)
       end if
    else
       if (present(scalar_dof)) then
          call this%update_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
               project_candidate,field,gx,gy,velocity_dof,velocity_coefs, &
               share_trial_test,apply_seconds,gradient_seconds, &
               scalar_dof=scalar_dof,scalar_coefs=scalar_coefs)
       else
          call this%update_adaptive_velocity(fluid,ratio,admissibility_tolerance, &
               project_candidate,field,gx,gy,velocity_dof,velocity_coefs, &
               share_trial_test,apply_seconds,gradient_seconds)
       end if
    end if
    call neko_scratch_registry%relinquish_field([field_index,gx_index,gy_index])
    nullify(field,gx,gy)

    strong_divergence = 0.0_rp
    weak_continuity = 0.0_rp
    boundary_residual = 0.0_rp
    if (diagnose) then
       select type (fluid)
       type is (fluid_pnpn_t)
          call this%diagnose_active_velocity_modes(fluid,weights, &
               strong_divergence,weak_continuity,boundary_residual)
       class default
          call neko_error('adaptive ROM diagnostics require a Pn/Pn fluid')
       end select
    end if
    call this%mark_active_values_changed()
    call neko_scratch_registry%relinquish_vector( &
         [ratio_index,reference_difference_index])
    if (needs_transform_factor) &
         call neko_scratch_registry%relinquish_vector(transform_factor_index)
    nullify(ratio,reference_difference,transform_factor)
  end subroutine rom_basis_update_from_design

  !> Project Neko's homogeneous initial state into the active trial dictionary.
  !! The local weighted inner products are globally reduced once after all
  !! velocity/scalar contributions have been accumulated.
  subroutine rom_basis_project_initial_state(this, weights, velocity_lift, &
       u, v, w, rhs, field_work, vector_work, scalar_weight, scalar_state, scalar_lift)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    type(field_t), intent(inout) :: velocity_lift(3)
    type(field_t), intent(in) :: u, v, w
    type(vector_t), intent(inout) :: rhs, vector_work
    type(field_t), intent(inout) :: field_work
    real(kind=rp), intent(in) :: scalar_weight
    type(field_t), intent(in), optional :: scalar_state
    type(field_t), intent(inout), optional :: scalar_lift
    integer :: r, n, c, i

    r = this%n_modes
    n = weights%size()
    if (r < 1 .or. size(this%velocity_modes,2) /= r .or. &
         rhs%size() /= r .or. vector_work%size() /= n .or. &
         field_work%size() /= n .or. velocity_lift(1)%size() /= n) &
         call neko_error('ROM initial-state projection dimensions are inconsistent')
    if (present(scalar_state) .neqv. present(scalar_lift)) &
         call neko_error('ROM scalar initial-state projection requires both state and lift')
    rhs%x = 0.0_rp
    do c = 1,3
       select case(c)
       case(1); call field_copy(field_work,u)
       case(2); call field_copy(field_work,v)
       case(3); call field_copy(field_work,w)
       end select
       call field_add2s2(field_work,velocity_lift(c),-1.0_rp,n)
       call field_to_vector(vector_work,field_work)
       do i = 1,r
          rhs%x(i) = rhs%x(i)+rom_glsc3_assembly_contribution(this%velocity_modes(c,i), &
               weights,vector_work)
       end do
    end do
    if (present(scalar_state)) then
       if (.not. present(scalar_lift)) call neko_error( &
            'ROM scalar initial-state projection requires its scalar lift')
       if (this%n_fields /= 4) call neko_error( &
            'ROM scalar initial condition supplied to a velocity-only basis')
       call field_copy(field_work,scalar_state)
       call field_add2s2(field_work,scalar_lift,-1.0_rp,n)
       call field_to_vector(vector_work,field_work)
       do i = 1,r
          rhs%x(i) = rhs%x(i)+scalar_weight*rom_glsc3_assembly_contribution( &
               this%scalar_modes(i),weights,vector_work)
       end do
    end if
    call rom_reduce_buffer(rhs%x,already_global=(NEKO_BCKND_DEVICE .eq. 1))
  end subroutine rom_basis_project_initial_state

  !> Replace the ordered trial/test host dictionaries and their ownership map.
  !! Equal-space representations select trial storage and do not allocate a
  !! second matrix. Independent projection or boundary treatment retains its
  !! own matrix. The equality check prevents an invalid alias request.
  subroutine rom_basis_set_mode_representations(this, trial_modes, test_modes, &
       n_fields, alias_test)
    class(rom_basis_t), intent(inout) :: this
    real(kind=rp), intent(in) :: trial_modes(:,:), test_modes(:,:)
    integer, intent(in) :: n_fields
    logical, intent(in) :: alias_test
    if (size(trial_modes,1) < 1 .or. size(trial_modes,2) < 1 .or. &
         size(test_modes,1) /= size(trial_modes,1) .or. &
         size(test_modes,2) < 1 .or. n_fields < 1) &
         call neko_error('ROM trial/test dictionary dimensions are inconsistent')
    if (alias_test) then
       if (any(shape(test_modes) /= shape(trial_modes))) &
            call neko_error('ROM trial/test alias requires equal dictionary shapes')
       if (any(test_modes /= trial_modes)) &
            call neko_error('ROM trial/test storage alias requested for distinct representations')
    end if
    call this%modes%free()
    if (.not. this%test_basis%aliases_trial) call this%test_basis%modes%free()
    this%test_basis%aliases_trial = alias_test
    this%n_rows = size(trial_modes,1)
    this%n_modes = size(trial_modes,2)
    this%n_fields = n_fields
    this%test_basis%n_rows = size(test_modes,1)
    this%test_basis%n_modes = size(test_modes,2)
    this%test_basis%n_fields = n_fields
    call this%modes%init(size(trial_modes,1),size(trial_modes,2))
    this%modes%x = trial_modes
    if (.not. alias_test) then
       call this%test_basis%modes%init(size(test_modes,1),size(test_modes,2))
       this%test_basis%modes%x = test_modes
    end if
    call this%mark_active_storage_changed()
  end subroutine rom_basis_set_mode_representations

  !> Apply configured forward-rank selection to received or projected columns.
  !! Callers preserve the established point in the lifecycle at which this
  !! selection occurs relative to admissibility projection.
  subroutine rom_basis_retain_forward_modes(this, modes, n_modes, source_modes)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), allocatable, intent(inout) :: modes(:,:)
    integer, intent(inout) :: n_modes
    real(kind=rp), intent(in), optional :: source_modes(:,:)
    integer :: selected_rank
    if (present(source_modes)) then
       if (allocated(modes)) call neko_error( &
            'forward basis selection target must be unallocated')
       if (n_modes < 1 .or. size(source_modes,2) /= n_modes) &
            call neko_error('forward basis rank selection received inconsistent columns')
       selected_rank = n_modes
       if (this%basis_forward_modes > 0) then
          if (this%basis_forward_modes > n_modes) call neko_error( &
               'basis.forward_modes exceeds the recovered forward POD rank')
          selected_rank = this%basis_forward_modes
       end if
       allocate(modes(size(source_modes,1),selected_rank))
       modes = source_modes(:,1:selected_rank)
       n_modes = selected_rank
    else
       if (.not. allocated(modes)) &
            call neko_error('forward basis rank selection received unallocated columns')
       if (n_modes < 1 .or. size(modes,2) /= n_modes) &
            call neko_error('forward basis rank selection received inconsistent columns')
       if (this%basis_forward_modes <= 0) return
       if (this%basis_forward_modes > n_modes) call neko_error( &
            'basis.forward_modes exceeds the recovered forward POD rank')
       modes = modes(:,1:this%basis_forward_modes)
       n_modes = this%basis_forward_modes
    end if
  end subroutine rom_basis_retain_forward_modes

  !> Apply configured adjoint-rank selection to received test columns.
  subroutine rom_basis_retain_adjoint_modes(this, modes, n_modes, source_modes)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), allocatable, intent(inout) :: modes(:,:)
    integer, intent(inout) :: n_modes
    real(kind=rp), intent(in), optional :: source_modes(:,:)
    integer :: selected_rank
    if (present(source_modes)) then
       if (allocated(modes)) call neko_error( &
            'adjoint basis selection target must be unallocated')
       if (n_modes < 1 .or. size(source_modes,2) /= n_modes) &
            call neko_error('adjoint basis rank selection received inconsistent columns')
       selected_rank = n_modes
       if (this%basis_adjoint_modes > 0) then
          if (this%basis_adjoint_modes > n_modes) call neko_error( &
               'basis.adjoint_modes exceeds the recovered adjoint POD rank')
          selected_rank = this%basis_adjoint_modes
       end if
       allocate(modes(size(source_modes,1),selected_rank))
       modes = source_modes(:,1:selected_rank)
       n_modes = selected_rank
    else
       if (.not. allocated(modes)) &
            call neko_error('adjoint basis rank selection received unallocated columns')
       if (n_modes < 1 .or. size(modes,2) /= n_modes) &
            call neko_error('adjoint basis rank selection received inconsistent columns')
       if (this%basis_adjoint_modes <= 0) return
       if (this%basis_adjoint_modes > n_modes) call neko_error( &
            'basis.adjoint_modes exceeds the recovered adjoint POD rank')
       modes = modes(:,1:this%basis_adjoint_modes)
       n_modes = this%basis_adjoint_modes
    end if
  end subroutine rom_basis_retain_adjoint_modes

  !> Materialize role-specific backend vectors from the retained host maps.
  !! The basis owns active vector storage, including the equal-space alias
  !! decision and host-to-device publication. Lift staging remains external.
  subroutine rom_basis_materialize_active_modes(this, n, has_scalar, &
       forward_constrained_enriched, shared_trial_test_modes)
    class(rom_basis_t), intent(inout) :: this
    integer, intent(in) :: n
    logical, intent(in) :: has_scalar
    logical, intent(in) :: forward_constrained_enriched
    logical, intent(out) :: shared_trial_test_modes
    integer :: r, e, i, c, offset

    r = this%n_modes
    e = this%test_basis%n_modes
    if (n < 1 .or. r < 1 .or. e < 1 .or. &
         this%n_rows /= n*merge(4,3,has_scalar) .or. &
         this%test_basis%n_rows /= this%n_rows) call neko_error( &
         'ROM active mode materialization received inconsistent dictionary dimensions')
    if (forward_constrained_enriched) this%enriched_adjoint_rank = e
    shared_trial_test_modes = this%active_modes_can_share(forward_constrained_enriched)
    call this%free_working_velocity()
    call this%free_working_scalar()
    allocate(this%velocity_modes(3,r))
    if (shared_trial_test_modes) then
       this%test_velocity_modes => this%velocity_modes
    else
       allocate(this%test_velocity_modes(3,e))
    end if
    do i = 1,r
       do c = 1,3
          call this%velocity_modes(c,i)%init(n)
          if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) &
               call this%test_velocity_modes(c,i)%init(n)
       end do
    end do
    if (forward_constrained_enriched) then
       do i = 1,e
          do c = 1,3
             call this%test_velocity_modes(c,i)%init(n)
          end do
       end do
    end if
    if (has_scalar) then
       allocate(this%scalar_modes(r))
       if (shared_trial_test_modes) then
          this%test_scalar_modes => this%scalar_modes
       else
          allocate(this%test_scalar_modes(e))
       end if
       do i = 1,r
          call this%scalar_modes(i)%init(n)
          if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) &
               call this%test_scalar_modes(i)%init(n)
       end do
       if (forward_constrained_enriched) then
          do i = 1,e
             call this%test_scalar_modes(i)%init(n)
          end do
       end if
    end if

    do i = 1,r
       do c = 1,3
          offset = (c-1)*n
          this%velocity_modes(c,i)%x = this%modes%x(offset+1:offset+n,i)
          if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) then
             if (.not. this%test_basis%aliases_trial) then
                call this%copy_test_rows(i,offset+1,offset+n, &
                     this%test_velocity_modes(c,i)%x)
             else
                this%test_velocity_modes(c,i)%x = this%velocity_modes(c,i)%x
             end if
          end if
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call this%velocity_modes(c,i)%copy_from(HOST_TO_DEVICE,sync=.true.)
             if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) &
                  call this%test_velocity_modes(c,i)%copy_from(HOST_TO_DEVICE,sync=.true.)
          end if
       end do
    end do
    if (forward_constrained_enriched) then
       do i = 1,e
          do c = 1,3
             offset = (c-1)*n
             call this%copy_test_rows(i,offset+1,offset+n,this%test_velocity_modes(c,i)%x)
             if (NEKO_BCKND_DEVICE .eq. 1) call this%test_velocity_modes(c,i)%copy_from( &
                  HOST_TO_DEVICE,sync=.true.)
          end do
       end do
    end if
    if (has_scalar) then
       do i = 1,r
          this%scalar_modes(i)%x = this%modes%x(3*n+1:4*n,i)
          if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) then
             if (.not. this%test_basis%aliases_trial) then
                call this%copy_test_rows(i,3*n+1,4*n,this%test_scalar_modes(i)%x)
             else
                this%test_scalar_modes(i)%x = this%scalar_modes(i)%x
             end if
          end if
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call this%scalar_modes(i)%copy_from(HOST_TO_DEVICE,sync=.true.)
             if (.not. shared_trial_test_modes .and. .not. forward_constrained_enriched) &
                  call this%test_scalar_modes(i)%copy_from(HOST_TO_DEVICE,sync=.true.)
          end if
       end do
       if (forward_constrained_enriched) then
          do i = 1,e
             call this%copy_test_rows(i,3*n+1,4*n,this%test_scalar_modes(i)%x)
             if (NEKO_BCKND_DEVICE .eq. 1) call this%test_scalar_modes(i)%copy_from( &
                  HOST_TO_DEVICE,sync=.true.)
          end do
       end if
    end if
    call this%mark_active_storage_changed()
    if (has_scalar) then
       this%scalar_value_revision = this%scalar_value_revision + 1_i8
       this%scalar_storage_revision = this%scalar_storage_revision + 1_i8
    end if
  end subroutine rom_basis_materialize_active_modes

  !> Report whether the current trial and test selections may share active
  !! vector storage under the requested operator roles.
  logical function rom_basis_active_modes_can_share(this, forward_constrained_enriched) &
       result(can_share)
    class(rom_basis_t), intent(in) :: this
    logical, intent(in) :: forward_constrained_enriched
    can_share = this%test_basis%aliases_trial .and. .not. forward_constrained_enriched .and. &
         this%n_modes == this%test_basis%n_modes
  end function rom_basis_active_modes_can_share

  integer function rom_basis_test_rank(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_test_rank = this%test_basis%n_modes
  end function rom_basis_test_rank

  !> Return the test rank used by the constrained-enriched adjoint.
  integer function rom_basis_get_enriched_adjoint_rank(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_get_enriched_adjoint_rank = this%enriched_adjoint_rank
  end function rom_basis_get_enriched_adjoint_rank

  integer function rom_basis_test_row_count(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_test_row_count = this%test_basis%n_rows
  end function rom_basis_test_row_count

  logical function rom_basis_test_aliases_trial(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_test_aliases_trial = this%test_basis%aliases_trial
  end function rom_basis_test_aliases_trial

  logical function rom_basis_owns_test_dictionary_storage(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_owns_test_dictionary_storage = .not. this%test_basis%aliases_trial &
         .and. allocated(this%test_basis%modes%x)
  end function rom_basis_owns_test_dictionary_storage

  subroutine rom_basis_bind_trial_dictionary(this, dictionary)
    class(rom_basis_t), intent(in), target :: this
    type(matrix_t), pointer, intent(out) :: dictionary
    dictionary => this%modes
  end subroutine rom_basis_bind_trial_dictionary

  subroutine rom_basis_bind_test_dictionary(this, dictionary)
    class(rom_basis_t), intent(in), target :: this
    type(matrix_t), pointer, intent(out) :: dictionary
    if (this%test_basis%aliases_trial) then
       dictionary => this%modes
    else
       dictionary => this%test_basis%modes
    end if
  end subroutine rom_basis_bind_test_dictionary

  !> Release host dictionary staging after active GLL modes and closure reference
  !! preparation are complete. Retained active vectors and provenance metadata
  !! remain owned by the basis. A later refresh installs a new dictionary.
  subroutine rom_basis_release_dictionary_staging(this)
    class(rom_basis_t), intent(inout) :: this
    call this%modes%free()
    if (.not. this%test_basis%aliases_trial) call this%test_basis%modes%free()
  end subroutine rom_basis_release_dictionary_staging

  logical function rom_basis_has_dictionary_staging(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_has_dictionary_staging = allocated(this%modes%x) .or. &
         allocated(this%test_basis%modes%x)
  end function rom_basis_has_dictionary_staging

  subroutine rom_basis_copy_trial_rows(this, mode, first_row, last_row, values)
    class(rom_basis_t), intent(in) :: this
    integer, intent(in) :: mode, first_row, last_row
    real(kind=rp), intent(out) :: values(:)
    if (mode < 1 .or. mode > this%n_modes .or. first_row < 1 .or. &
         last_row < first_row .or. last_row > this%n_rows .or. &
         size(values) /= last_row-first_row+1) &
         call neko_error('ROM trial-basis row selection is out of range')
    if (.not. allocated(this%modes%x)) &
         call neko_error('ROM trial basis has no dictionary storage')
    values = this%modes%x(first_row:last_row,mode)
  end subroutine rom_basis_copy_trial_rows

  subroutine rom_basis_restrict_scalar_representation(this, simulation, &
       n_modes, scalar_offset)
    class(rom_basis_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    integer, intent(in) :: n_modes, scalar_offset
    if (.not. allocated(this%modes%x)) call neko_error( &
         'ROM scalar restriction requires trial dictionary storage')
    if (n_modes /= this%n_modes) call neko_error( &
         'ROM scalar restriction rank does not match the trial basis')
    call rom_restrict_scalar_basis(simulation,this%modes%x,n_modes,scalar_offset)
    call this%mark_active_values_changed()
  end subroutine rom_basis_restrict_scalar_representation

  !> Copy a row interval from the selected test dictionary into caller storage.
  !! An aliased equal-space representation has no second spatial allocation.
  subroutine rom_basis_copy_test_rows(this, mode, first_row, last_row, values)
    class(rom_basis_t), intent(in) :: this
    integer, intent(in) :: mode, first_row, last_row
    real(kind=rp), intent(out) :: values(:)
    if (mode < 1 .or. mode > this%test_basis%n_modes .or. &
         first_row < 1 .or. last_row < first_row .or. &
         last_row > this%test_basis%n_rows .or. &
         size(values) /= last_row - first_row + 1) &
         call neko_error('ROM test-basis row selection is out of range')
    if (this%test_basis%aliases_trial) then
       if (.not. allocated(this%modes%x)) &
            call neko_error('ROM aliased test basis has no trial storage')
       values = this%modes%x(first_row:last_row, mode)
    else
       if (.not. allocated(this%test_basis%modes%x)) &
            call neko_error('ROM independent test basis has no storage')
       values = this%test_basis%modes%x(first_row:last_row, mode)
    end if
  end subroutine rom_basis_copy_test_rows

  !> Apply the existing within-family mass admissibility and orthonormalization.
  !! Forward and adjoint families call this independently; no cross-family
  !! projection or orthogonalization is performed here.
  subroutine rom_basis_prepare_projected_family(this, modes, n, fields, mass, &
       scalar_weight, tolerance, retained, mode_index, norms, crosses, success)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), allocatable, intent(inout) :: modes(:,:)
    integer, intent(in) :: n, fields
    real(kind=rp), intent(in) :: mass(:), scalar_weight, tolerance
    integer, intent(out) :: retained
    integer, intent(out) :: mode_index(:)
    real(kind=rp), intent(out) :: norms(:), crosses(:)
    logical, intent(out) :: success
    real(kind=rp), allocatable :: velocity(:,:), scalar(:,:)
    integer :: rank, i

    rank = size(modes,2)
    if (n < 1 .or. (fields /= 3 .and. fields /= 4) .or. rank < 1 .or. &
         size(modes,1) /= n*fields .or. size(mass) /= n .or. &
         size(mode_index) < rank .or. size(norms) < rank .or. &
         size(crosses) < rank) &
         call neko_error('projected ROM basis family has inconsistent shape')
    if (this%family_is_mass_orthonormal(modes,n,mass,scalar_weight,tolerance)) then
       retained = rank
       success = .true.
       mode_index(1:rank) = [(i, i=1,rank)]
       norms(1:rank) = 1.0_rp
       crosses(1:rank) = 0.0_rp
       return
    end if
    if (fields == 4) then
       allocate(velocity(3*n,rank),scalar(n,rank))
       velocity = modes(1:3*n,:)
       scalar = modes(3*n+1:4*n,:)
       call rom_orthonormalize_projected_coupled_device(velocity,scalar,n,rank, &
            mass,scalar_weight,tolerance,retained,mode_index(1:rank), &
            norms(1:rank),crosses(1:rank),success)
       modes(1:3*n,1:retained) = velocity(:,1:retained)
       modes(3*n+1:4*n,1:retained) = scalar(:,1:retained)
    else
       call rom_orthonormalize_projected_device(modes,n,rank,mass,tolerance, &
            retained,mode_index(1:rank),norms(1:rank),crosses(1:rank),success)
    end if
  end subroutine rom_basis_prepare_projected_family

  !> Check a projected family using its coupled native GLL mass metric.
  !! Device input uses the existing backend orthogonalizer; this cheap reuse
  !! check is intentionally CPU-only, matching the prior handoff policy.
  logical function rom_basis_family_is_mass_orthonormal(this, packed_modes, &
       n, mass, scalar_weight, tolerance) result(is_orthonormal)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), intent(in) :: packed_modes(:, :), mass(:)
    integer, intent(in) :: n
    real(kind=rp), intent(in) :: scalar_weight, tolerance
    type(vector_t), allocatable :: modes(:, :)
    type(vector_t) :: weights
    real(kind=rp), allocatable :: gram(:)
    integer :: r, fields, i, j, c, k
    real(kind=rp) :: error, value

    is_orthonormal = .false.
    if (NEKO_BCKND_DEVICE .eq. 1 .or. n < 1) return
    r = size(packed_modes,2); fields = size(packed_modes,1)/n
    if (r < 1 .or. size(packed_modes,1) /= n*fields .or. &
         (fields /= 3 .and. fields /= 4) .or. size(mass) < n) return
    allocate(modes(fields,r), gram(r*r))
    call weights%init(n)
    weights%x = mass(1:n)
    do j = 1,r
       do c = 1,fields
          call modes(c,j)%init(n)
          modes(c,j)%x = packed_modes((c-1)*n+1:c*n,j)
       end do
    end do
    do j = 1,r
       do i = 1,r
          value = 0.0_rp
          do c = 1,3
             value = value+rom_glsc3_assembly_contribution(modes(c,i),weights,modes(c,j))
          end do
          if (fields == 4) value = value+scalar_weight* &
               rom_glsc3_assembly_contribution(modes(4,i),weights,modes(4,j))
          k = i+(j-1)*r
          gram(k) = value
       end do
    end do
    call rom_reduce_buffer(gram,already_global=(NEKO_BCKND_DEVICE .eq. 1))
    error = 0.0_rp
    do j = 1,r
       do i = 1,r
          k = i+(j-1)*r
          if (i == j) then
             error = max(error,abs(gram(k)-1.0_rp))
          else
             error = max(error,abs(gram(k)))
          end if
       end do
    end do
    is_orthonormal = error <= tolerance
    do j = 1,r
       do c = 1,fields
          call modes(c,j)%free()
       end do
    end do
    call weights%free()
    deallocate(modes,gram)
  end function rom_basis_family_is_mass_orthonormal

  !> Apply the existing Neko-backed forward basis admissibility handoff.
  !! Reception and source provenance remain outside this operation.
  subroutine rom_basis_project_trial_modes(this, simulation, modes, rank, fields)
    class(rom_basis_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: modes(:, :)
    integer, intent(inout) :: rank
    integer, intent(in), optional :: fields
    if (rank < 1 .or. size(modes,2) /= rank) &
         call neko_error('ROM trial projection received an invalid rank')
    call rom_project_basis(simulation, modes, rank, fields)
    if (rank < 1 .or. size(modes,2) /= rank) &
         call neko_error('ROM trial projection returned an invalid rank')
  end subroutine rom_basis_project_trial_modes

  !> Apply the adjoint-boundary test projection without changing trial data.
  subroutine rom_basis_project_test_modes(this, simulation, modes, rank, fields)
    class(rom_basis_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: modes(:, :)
    integer, intent(inout) :: rank
    integer, intent(in), optional :: fields
    if (rank < 1 .or. size(modes,2) /= rank) &
         call neko_error('ROM test projection received an invalid rank')
    call rom_project_test_basis(simulation, modes, rank, fields)
    if (rank < 1 .or. size(modes,2) /= rank) &
         call neko_error('ROM test projection returned an invalid rank')
  end subroutine rom_basis_project_test_modes

  !> Capture one immutable basis/design reference and prepare transform caches.
  subroutine rom_basis_capture_adaptive_reference(this, chi_field, tau, weights, &
       construction_seconds, solve_count, fluid)
    class(rom_basis_t), intent(inout) :: this
    type(field_t), intent(in) :: chi_field
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(out) :: construction_seconds
    integer, intent(out) :: solve_count
    class(*), intent(inout), optional :: fluid
    integer :: n

    n = weights%size()
    if (.not. allocated(this%transformer)) call neko_error( &
         'adaptive basis reference capture has no configured transform')
    construction_seconds = 0.0_rp
    solve_count = 0
    call this%save_reference(n)
    call this%transformer%set_reference_design(chi_field, tau, n)
    if (this%reference_test_uses_trial) then
       call this%transformer%prepare_reference_modes(fluid, &
            this%reference_velocity_modes,this%reference_velocity_modes, &
            weights,construction_seconds,solve_count)
    else
       call this%transformer%prepare_reference_modes(fluid, &
            this%reference_velocity_modes,this%reference_test_velocity_modes, &
            weights,construction_seconds,solve_count)
    end if
  end subroutine rom_basis_capture_adaptive_reference

  !> Release basis snapshots and every transform cache tied to that snapshot.
  subroutine rom_basis_free_adaptive_reference(this)
    class(rom_basis_t), intent(inout) :: this
    if (allocated(this%transformer)) then
       call this%transformer%free_reference_modes()
       call this%transformer%free_reference_design()
    end if
    call this%free_reference()
    this%reference_modes_saved = .false.
  end subroutine rom_basis_free_adaptive_reference

  !> Report whether an immutable adaptive reference snapshot is installed.
  logical function rom_basis_has_reference(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_has_reference = this%reference_modes_saved .and. &
         associated(this%reference_velocity_modes)
  end function rom_basis_has_reference

  !> Return the retained rank of the immutable trial reference.
  integer function rom_basis_reference_trial_rank(this) result(rank)
    class(rom_basis_t), intent(in) :: this
    if (.not. this%has_reference()) call neko_error( &
         'ROM basis reference trial rank requested before capture')
    rank = size(this%reference_velocity_modes,2)
  end function rom_basis_reference_trial_rank

  !> Borrow one immutable trial-reference mode column for the duration of a call.
  function rom_basis_reference_trial_mode(this, mode_index) result(mode)
    class(rom_basis_t), intent(in) :: this
    integer, intent(in) :: mode_index
    type(vector_t), pointer :: mode(:)
    if (.not. this%has_reference()) call neko_error( &
         'ROM basis reference mode requested before capture')
    if (mode_index < 1 .or. mode_index > size(this%reference_velocity_modes,2)) &
         call neko_error('ROM basis reference mode index is out of range')
    mode => this%reference_velocity_modes(:,mode_index)
  end function rom_basis_reference_trial_mode

  !> Report whether the test reference shares the trial snapshot allocation.
  logical function rom_basis_test_reference_shares_trial(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_test_reference_shares_trial = this%reference_test_uses_trial
  end function rom_basis_test_reference_shares_trial

  !> Report whether an independent test-reference allocation is installed.
  logical function rom_basis_has_independent_test_reference(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_has_independent_test_reference = &
         associated(this%reference_test_velocity_modes)
  end function rom_basis_has_independent_test_reference

  !> Configure the runtime-selected transform owned by this basis.
  subroutine rom_basis_configure_transform(this, name)
    class(rom_basis_t), intent(inout) :: this
    character(len=*), intent(in) :: name
    if (allocated(this%transformer)) then
       call this%free_adaptive_reference()
       deallocate(this%transformer)
    end if
    call rom_create_basis_transform(name,this%transformer)
  end subroutine rom_basis_configure_transform

  logical function rom_basis_has_transform(this)
    class(rom_basis_t), intent(in) :: this
    rom_basis_has_transform = allocated(this%transformer)
  end function rom_basis_has_transform

  logical function rom_basis_requires_transform_factor(this)
    class(rom_basis_t), intent(in) :: this
    if (.not. allocated(this%transformer)) call neko_error( &
         'transform factor query requested before configuration')
    rom_basis_requires_transform_factor = &
         this%transformer%requires_transform_factor()
  end function rom_basis_requires_transform_factor

  logical function rom_basis_requires_velocity_diagnostics(this)
    class(rom_basis_t), intent(in) :: this
    if (.not. allocated(this%transformer)) call neko_error( &
         'transform diagnostic query requested before configuration')
    rom_basis_requires_velocity_diagnostics = &
         this%transformer%requires_velocity_diagnostics()
  end function rom_basis_requires_velocity_diagnostics

  integer function rom_basis_transform_reference_size(this)
    class(rom_basis_t), intent(in) :: this
    if (.not. allocated(this%transformer)) call neko_error( &
         'basis transform reference size requested before configuration')
    rom_basis_transform_reference_size = this%transformer%reference_D%size()
  end function rom_basis_transform_reference_size

  subroutine rom_basis_prepare_transform_candidate(this, mapped, tau, &
       ratio, reference_difference, project_candidate, transform_factor)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: mapped
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: ratio, reference_difference
    logical, intent(out) :: project_candidate
    type(vector_t), intent(inout), optional :: transform_factor
    if (.not. allocated(this%transformer)) call neko_error( &
         'basis transform candidate requested before configuration')
    call this%transformer%prepare_candidate_design(mapped,tau,ratio, &
         reference_difference,project_candidate,transform_factor)
  end subroutine rom_basis_prepare_transform_candidate

  subroutine rom_basis_prepare_transform_pullback(this, chi, tau, candidate_D, &
       inverse_candidate_D2, product, transform_factor)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: chi
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: candidate_D, inverse_candidate_D2, product
    type(vector_t), intent(inout), optional :: transform_factor
    if (.not. allocated(this%transformer)) call neko_error( &
         'basis transform pullback requested before configuration')
    call this%transformer%prepare_pullback_factors(chi,tau,candidate_D, &
         inverse_candidate_D2,product,transform_factor)
  end subroutine rom_basis_prepare_transform_pullback

  subroutine rom_basis_pullback_transform_velocity_column(this, fluid, &
       reference_mode, factor, inverse_candidate_D2, weights, work_a, work_b, &
       total, density, mode_cotangent, cot_x, cot_y, cot_z, factor_cotangent, &
       correction_cotangent, admissibility_tolerance, unweight_density, mode_index)
    class(rom_basis_t), intent(in) :: this
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor, inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density, mode_cotangent
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    type(vector_t), pointer, intent(inout), optional :: factor_cotangent
    type(vector_t), intent(inout) :: correction_cotangent(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: unweight_density
    integer, intent(in), optional :: mode_index
    if (.not. allocated(this%transformer)) call neko_error( &
         'basis transform pullback requested before configuration')
    call this%transformer%pullback_velocity_column(fluid,reference_mode,factor, &
         inverse_candidate_D2,weights,work_a,work_b,total,density,mode_cotangent, &
         cot_x,cot_y,cot_z,factor_cotangent,correction_cotangent, &
         admissibility_tolerance,unweight_density,mode_index)
  end subroutine rom_basis_pullback_transform_velocity_column

  !> Evaluate the physical continuity and boundary residuals of the active
  !! velocity dictionary. The basis owns the per-mode diagnostic reduction;
  !! callers own the reusable Neko fields and publish the resulting maxima.
  subroutine rom_basis_diagnose_velocity_modes(this, fluid, weights, n, &
       u, v, w, divergence, p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, &
       w_zero, event, strong_divergence, weak_continuity, boundary_residual)
    class(rom_basis_t), intent(in) :: this
    type(fluid_pnpn_t), intent(inout) :: fluid
    type(vector_t), intent(in) :: weights
    integer, intent(in) :: n
    type(field_t), intent(inout) :: u, v, w, divergence
    type(field_t), intent(inout) :: p_work, p_rhs, f_x, f_y, f_z
    type(field_t), intent(inout) :: u_zero, v_zero, w_zero
    type(c_ptr), intent(inout) :: event
    real(kind=rp), intent(out) :: strong_divergence, weak_continuity, boundary_residual
    integer :: i, r
    real(kind=rp) :: divergence_norm, velocity_norm, weak_norm, boundary_norm

    if (.not. associated(this%velocity_modes)) call neko_error( &
         'velocity-mode diagnostics requested before basis preparation')
    r = size(this%velocity_modes,2)
    if (r < 1 .or. weights%size() /= n) call neko_error( &
         'velocity-mode diagnostics received inconsistent dimensions')
    strong_divergence = 0.0_rp
    weak_continuity = 0.0_rp
    boundary_residual = 0.0_rp
    do i = 1,r
       call vector_to_field(u,this%velocity_modes(1,i))
       call vector_to_field(v,this%velocity_modes(2,i))
       call vector_to_field(w,this%velocity_modes(3,i))
       call rom_divergence_norm(fluid,u,v,w,divergence,n,divergence_norm)
       velocity_norm = sqrt(max(0.0_rp, &
            vector_glsc3(this%velocity_modes(1,i),weights,this%velocity_modes(1,i)) + &
            vector_glsc3(this%velocity_modes(2,i),weights,this%velocity_modes(2,i)) + &
            vector_glsc3(this%velocity_modes(3,i),weights,this%velocity_modes(3,i))))
       strong_divergence = max(strong_divergence, &
            divergence_norm/max(velocity_norm,tiny(1.0_rp)))
       call rom_weak_continuity_norm(fluid,u,v,w,p_work,p_rhs,f_x,f_y,f_z, &
            u_zero,v_zero,w_zero,event,n,weak_norm)
       weak_continuity = max(weak_continuity,weak_norm)
       call rom_bc_residual_norm(fluid,u,v,w,p_work,p_rhs,f_x,n,boundary_norm)
       boundary_residual = max(boundary_residual,boundary_norm)
    end do
  end subroutine rom_basis_diagnose_velocity_modes

  !> Diagnose the active dictionary while owning all temporary Neko fields.
  subroutine rom_basis_diagnose_active_velocity_modes(this, fluid, weights, &
       strong_divergence, weak_continuity, boundary_residual)
    class(rom_basis_t), intent(in) :: this
    type(fluid_pnpn_t), intent(inout) :: fluid
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(out) :: strong_divergence, weak_continuity
    real(kind=rp), intent(out) :: boundary_residual
    type(field_t), pointer :: u, v, w, divergence
    type(field_t), pointer :: p_work, p_rhs, f_x, f_y, f_z
    type(field_t), pointer :: u_zero, v_zero, w_zero
    integer :: indices(12), n
    type(c_ptr) :: event

    n = weights%size()
    call neko_scratch_registry%request_field(u,indices(1),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(v,indices(2),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(w,indices(3),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(divergence,indices(4),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(p_work,indices(5),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(p_rhs,indices(6),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(f_x,indices(7),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(f_y,indices(8),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(f_z,indices(9),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(u_zero,indices(10),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(v_zero,indices(11),fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(w_zero,indices(12),fluid%u%dof,.true.)
    call field_rzero(u_zero); call field_rzero(v_zero); call field_rzero(w_zero)
    event = c_null_ptr
    call this%diagnose_velocity_modes(fluid,weights,n,u,v,w,divergence, &
         p_work,p_rhs,f_x,f_y,f_z,u_zero,v_zero,w_zero,event, &
         strong_divergence,weak_continuity,boundary_residual)
    call neko_scratch_registry%relinquish_field(indices)
    nullify(u,v,w,divergence,p_work,p_rhs,f_x,f_y,f_z,u_zero,v_zero,w_zero)
  end subroutine rom_basis_diagnose_active_velocity_modes

  !> Expand trial or test coefficients into a physical velocity vector.
  !! The caller owns lift selection and field conversion; this operation owns
  !! only the basis-coordinate map and validates the selected role rank.
  subroutine rom_basis_reconstruct_velocity(this, coefficients, component, &
       result, lift, add_lift, test_space)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:)
    integer, intent(in) :: component
    type(vector_t), intent(inout) :: result
    type(vector_t), intent(in) :: lift(3)
    logical, intent(in) :: add_lift
    logical, intent(in), optional :: test_space
    logical :: use_test
    integer :: r, i

    use_test = .false.
    if (present(test_space)) use_test = test_space
    r = size(coefficients)
    if (r < 1 .or. result%size() < 1 .or. size(lift) /= 3 .or. &
         component < 1 .or. component > 3) &
         call neko_error('ROM velocity reconstruction vector shape is invalid')
    if (use_test) then
       if (.not. associated(this%test_velocity_modes) .or. &
            r > this%test_basis%n_modes) &
            call neko_error('ROM velocity coefficients exceed the test basis')
       if (this%test_velocity_modes(component,1)%size() /= result%size()) &
            call neko_error('ROM test velocity reconstruction vector size mismatch')
    else
       if (.not. associated(this%velocity_modes) .or. r /= this%n_modes) &
            call neko_error('ROM velocity coefficients do not match the trial basis')
       if (this%velocity_modes(component,1)%size() /= result%size()) &
            call neko_error('ROM trial velocity reconstruction vector size mismatch')
    end if
    if (add_lift) then
       result = lift(component)
    else
       result = 0.0_rp
    end if
    do i = 1, r
       if (use_test) then
          call vector_add2s2(result, this%test_velocity_modes(component,i), coefficients(i))
       else
          call vector_add2s2(result, this%velocity_modes(component,i), coefficients(i))
       end if
    end do
  end subroutine rom_basis_reconstruct_velocity

  !> Expand trial or test coefficients into a physical scalar vector.
  subroutine rom_basis_reconstruct_scalar(this, coefficients, result, lift, &
       add_lift, test_space)
    class(rom_basis_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:)
    type(vector_t), intent(inout) :: result
    type(vector_t), intent(in) :: lift
    logical, intent(in) :: add_lift
    logical, intent(in), optional :: test_space
    logical :: use_test
    integer :: r, i

    use_test = .false.
    if (present(test_space)) use_test = test_space
    r = size(coefficients)
    if (r < 1 .or. result%size() < 1 .or. lift%size() /= result%size()) &
         call neko_error('ROM scalar reconstruction vector shape is invalid')
    if (use_test) then
       if (.not. associated(this%test_scalar_modes) .or. &
            r > this%test_basis%n_modes) &
            call neko_error('ROM scalar coefficients exceed the test basis')
       if (this%test_scalar_modes(1)%size() /= result%size()) &
            call neko_error('ROM test scalar reconstruction vector size mismatch')
    else
       if (.not. associated(this%scalar_modes) .or. r /= this%n_modes) &
            call neko_error('ROM scalar coefficients do not match the trial basis')
       if (this%scalar_modes(1)%size() /= result%size()) &
            call neko_error('ROM trial scalar reconstruction vector size mismatch')
    end if
    if (add_lift) then
       result = lift
    else
       result = 0.0_rp
    end if
    do i = 1, r
       if (use_test) then
          call vector_add2s2(result, this%test_scalar_modes(i), coefficients(i))
       else
          call vector_add2s2(result, this%scalar_modes(i), coefficients(i))
       end if
    end do
  end subroutine rom_basis_reconstruct_scalar

  !> Capture the immutable physical trial and test representations used by
  !! adaptive basis transforms.  Keep the two roles independent: Petrov and
  !! constrained-enriched test modes may have different values and ranks.
  subroutine rom_basis_save_reference(this, n)
    class(rom_basis_t), intent(inout) :: this
    integer, intent(in) :: n
    integer :: r, e, c, i

    if (.not. associated(this%velocity_modes) .or. &
         .not. associated(this%test_velocity_modes)) &
         call neko_error('ROM reference capture requires active trial and test modes')
    r = size(this%velocity_modes, 2)
    e = size(this%test_velocity_modes, 2)
    if (r < 1 .or. e < 1 .or. this%velocity_modes(1,1)%size() /= n .or. &
         this%test_velocity_modes(1,1)%size() /= n) &
         call neko_error('ROM reference capture dimensions are invalid')
    call this%free_reference()
    allocate(this%reference_velocity_modes(3, r))
    this%reference_test_uses_trial = &
         associated(this%test_velocity_modes,this%velocity_modes) .and. e == r
    if (.not. this%reference_test_uses_trial) &
         allocate(this%reference_test_velocity_modes(3,e))
    do i = 1, r
       do c = 1, 3
          call this%reference_velocity_modes(c, i)%init(n)
          call vector_copy(this%reference_velocity_modes(c, i), &
               this%velocity_modes(c, i))
       end do
    end do
    if (.not. this%reference_test_uses_trial) then
       do i = 1, e
          do c = 1, 3
             call this%reference_test_velocity_modes(c, i)%init(n)
             call vector_copy(this%reference_test_velocity_modes(c, i), &
                  this%test_velocity_modes(c, i))
          end do
       end do
    end if
    this%reference_modes_saved = .true.
  end subroutine rom_basis_save_reference

  !> Record a completed update of active trial/test values, role or order.
  subroutine rom_basis_mark_active_values_changed(this)
    class(rom_basis_t), intent(inout) :: this
    this%active_value_revision = this%active_value_revision + 1_i8
  end subroutine rom_basis_mark_active_values_changed

  !> Record a completed rebuild or release of active basis storage.
  subroutine rom_basis_mark_active_storage_changed(this)
    class(rom_basis_t), intent(inout) :: this
    this%active_storage_revision = this%active_storage_revision + 1_i8
  end subroutine rom_basis_mark_active_storage_changed

  !> Materialise the GLL derivatives used by reduced assembly for this active
  !! basis. Trial/test roles share derivative work only when the caller has
  !! established identical host representations; independently projected
  !! roles and device paths keep their existing separate preparation.
  subroutine rom_basis_prepare_gradients(this, velocity_dof, velocity_coefs, &
       scalar_dof, scalar_coefs, share_trial_test, mark_values_changed)
    class(rom_basis_t), intent(inout) :: this
    type(dofmap_t), intent(in) :: velocity_dof
    type(coef_t), intent(in) :: velocity_coefs
    type(dofmap_t), intent(in), optional :: scalar_dof
    type(coef_t), intent(in), optional :: scalar_coefs
    logical, intent(in) :: share_trial_test
    logical, intent(in), optional :: mark_values_changed
    type(field_t), pointer :: field, gx, gy, gz
    type(field_t), pointer :: scalar_field, scalar_gx, scalar_gy, scalar_gz
    integer :: n, r, e, c, d, i
    integer :: field_index, gx_index, gy_index, gz_index
    integer :: scalar_field_index, scalar_gx_index, scalar_gy_index, scalar_gz_index
    logical :: has_scalar
    logical :: storage_changed, mark_values

    if (.not. associated(this%velocity_modes) .or. &
         .not. associated(this%test_velocity_modes)) &
         call neko_error('ROM basis gradients require active velocity modes')
    n = this%velocity_modes(1,1)%size()
    r = size(this%velocity_modes,2)
    e = size(this%test_velocity_modes,2)
    has_scalar = associated(this%scalar_modes)
    if (n < 1 .or. r < 1 .or. e < 1 .or. &
         size(this%velocity_modes,1) /= 3 .or. &
         size(this%test_velocity_modes,1) /= 3) &
         call neko_error('ROM basis gradient dimensions are invalid')
    if (has_scalar .neqv. present(scalar_coefs)) &
         call neko_error('ROM basis scalar coefficient/mode mismatch')
    if (has_scalar .neqv. present(scalar_dof)) &
         call neko_error('ROM basis scalar dofmap/mode mismatch')
    storage_changed = .false.

    if (.not. associated(this%velocity_gradients)) then
       allocate(this%velocity_gradients(3,r,3))
       storage_changed = .true.
       do i = 1, r
          do c = 1, 3
             do d = 1, 3
                call this%velocity_gradients(c,i,d)%init(n)
             end do
          end do
       end do
    else if (size(this%velocity_gradients,1) /= 3 .or. &
         size(this%velocity_gradients,2) /= r .or. &
         size(this%velocity_gradients,3) /= 3) then
       call neko_error('ROM trial gradient storage has stale dimensions')
    end if
    if (share_trial_test .and. associated(this%test_velocity_modes, this%velocity_modes)) then
       if (.not. associated(this%test_velocity_gradients)) &
            this%test_velocity_gradients => this%velocity_gradients
    else if (.not. associated(this%test_velocity_gradients)) then
       allocate(this%test_velocity_gradients(3,e,3))
       storage_changed = .true.
       do i = 1, e
          do c = 1, 3
             do d = 1, 3
                call this%test_velocity_gradients(c,i,d)%init(n)
             end do
          end do
       end do
    else if (size(this%test_velocity_gradients,1) /= 3 .or. &
         size(this%test_velocity_gradients,2) /= e .or. &
         size(this%test_velocity_gradients,3) /= 3) then
       call neko_error('ROM test gradient storage has stale dimensions')
    end if
    if (has_scalar) then
       if (.not. associated(this%scalar_gradients)) then
          allocate(this%scalar_gradients(r,3))
          storage_changed = .true.
          do i = 1, r
             do d = 1, 3
                call this%scalar_gradients(i,d)%init(n)
             end do
          end do
       else if (size(this%scalar_gradients,1) /= r .or. &
            size(this%scalar_gradients,2) /= 3) then
          call neko_error('ROM scalar gradient storage has stale dimensions')
       end if
       if (share_trial_test .and. associated(this%test_scalar_modes, this%scalar_modes)) then
          if (.not. associated(this%test_scalar_gradients)) &
               this%test_scalar_gradients => this%scalar_gradients
       else if (.not. associated(this%test_scalar_gradients)) then
          allocate(this%test_scalar_gradients(e,3))
          storage_changed = .true.
          do i = 1, e
             do d = 1, 3
                call this%test_scalar_gradients(i,d)%init(n)
             end do
          end do
       else if (size(this%test_scalar_gradients,1) /= e .or. &
            size(this%test_scalar_gradients,2) /= 3) then
          call neko_error('ROM test scalar gradient storage has stale dimensions')
       end if
    end if
    if (storage_changed) call this%mark_active_storage_changed()

    call neko_scratch_registry%request_field(field,field_index,velocity_dof,.true.)
    call neko_scratch_registry%request_field(gx,gx_index,velocity_dof,.true.)
    call neko_scratch_registry%request_field(gy,gy_index,velocity_dof,.true.)
    call neko_scratch_registry%request_field(gz,gz_index,velocity_dof,.true.)
    if (has_scalar) then
       if (.not. present(scalar_dof)) &
            call neko_error('ROM scalar gradient preparation is missing its dofmap')
       call neko_scratch_registry%request_field(scalar_field,scalar_field_index, &
            scalar_dof,.true.)
       call neko_scratch_registry%request_field(scalar_gx,scalar_gx_index, &
            scalar_dof,.true.)
       call neko_scratch_registry%request_field(scalar_gy,scalar_gy_index, &
            scalar_dof,.true.)
       call neko_scratch_registry%request_field(scalar_gz,scalar_gz_index, &
            scalar_dof,.true.)
    end if
    do i = 1, r
       do c = 1, 3
          call vector_to_field(field,this%velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d,gy%x_d,gz%x_d,field%x_d,velocity_coefs)
          else
             call grad(gx%x,gy%x,gz%x,field%x,velocity_coefs)
          end if
          call field_to_vector(this%velocity_gradients(c,i,1),gx)
          call field_to_vector(this%velocity_gradients(c,i,2),gy)
          call field_to_vector(this%velocity_gradients(c,i,3),gz)
       end do
    end do
    do i = 1, e
       if (associated(this%test_velocity_gradients, this%velocity_gradients)) exit
       if (share_trial_test .and. i <= r) then
          do c = 1, 3
             do d = 1, 3
                call vector_copy(this%test_velocity_gradients(c,i,d), &
                     this%velocity_gradients(c,i,d))
             end do
          end do
          cycle
       end if
       do c = 1, 3
          call vector_to_field(field,this%test_velocity_modes(c,i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(gx%x_d,gy%x_d,gz%x_d,field%x_d,velocity_coefs)
          else
             call grad(gx%x,gy%x,gz%x,field%x,velocity_coefs)
          end if
          call field_to_vector(this%test_velocity_gradients(c,i,1),gx)
          call field_to_vector(this%test_velocity_gradients(c,i,2),gy)
          call field_to_vector(this%test_velocity_gradients(c,i,3),gz)
       end do
    end do
    if (has_scalar) then
       do i = 1, r
          call vector_to_field(scalar_field,this%scalar_modes(i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(scalar_gx%x_d,scalar_gy%x_d,scalar_gz%x_d, &
                  scalar_field%x_d,scalar_coefs)
          else
             call grad(scalar_gx%x,scalar_gy%x,scalar_gz%x, &
                  scalar_field%x,scalar_coefs)
          end if
          call field_to_vector(this%scalar_gradients(i,1),scalar_gx)
          call field_to_vector(this%scalar_gradients(i,2),scalar_gy)
          call field_to_vector(this%scalar_gradients(i,3),scalar_gz)
       end do
       do i = 1, e
          if (associated(this%test_scalar_gradients, this%scalar_gradients)) exit
          if (share_trial_test .and. i <= r) then
             do d = 1, 3
                call vector_copy(this%test_scalar_gradients(i,d), &
                     this%scalar_gradients(i,d))
             end do
             cycle
          end if
          call vector_to_field(scalar_field,this%test_scalar_modes(i))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call grad(scalar_gx%x_d,scalar_gy%x_d,scalar_gz%x_d, &
                  scalar_field%x_d,scalar_coefs)
          else
             call grad(scalar_gx%x,scalar_gy%x,scalar_gz%x, &
                  scalar_field%x,scalar_coefs)
          end if
          call field_to_vector(this%test_scalar_gradients(i,1),scalar_gx)
          call field_to_vector(this%test_scalar_gradients(i,2),scalar_gy)
          call field_to_vector(this%test_scalar_gradients(i,3),scalar_gz)
       end do
    end if
    mark_values = .true.
    if (present(mark_values_changed)) mark_values = mark_values_changed
    if (mark_values) call this%mark_active_values_changed()
    call neko_scratch_registry%relinquish_field([field_index,gx_index,gy_index,gz_index])
    if (has_scalar) call neko_scratch_registry%relinquish_field( &
         [scalar_field_index,scalar_gx_index,scalar_gy_index,scalar_gz_index])
    nullify(field,gx,gy,gz,scalar_field,scalar_gx,scalar_gy,scalar_gz)
  end subroutine rom_basis_prepare_gradients

  !> Assemble the trial-space Gram matrix in the basis-owned state metric.
  subroutine rom_basis_assemble_trial_metric(this, weights, mass, cached_scalar_mass)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(inout) :: mass
    type(matrix_t), intent(in), optional :: cached_scalar_mass
    if (associated(this%scalar_modes)) then
       if (present(cached_scalar_mass)) then
          call rom_assemble_mass(weights,this%velocity_modes,mass)
          if (any(shape(cached_scalar_mass%x) /= shape(mass%x))) &
               call neko_error('cached scalar trial metric has incompatible shape')
          mass%x = mass%x + cached_scalar_mass%x
       else
          call rom_assemble_mass_coupled(weights,this%velocity_modes,this%scalar_modes, &
               this%scalar_metric_weight,mass)
       end if
    else
       if (present(cached_scalar_mass)) &
            call neko_error('cached scalar trial metric supplied without scalar modes')
       call rom_assemble_mass(weights,this%velocity_modes,mass)
    end if
  end subroutine rom_basis_assemble_trial_metric

  !> Evaluate the active reduced Gram matrix rank and condition.
  !! The caller selects the scientific tolerance; this owner records the
  !! resulting metric diagnostics on the corresponding ordered basis role.
  subroutine rom_basis_evaluate_active_metric(this, mass, role, relative_tolerance, &
       same_trial_test, numerical_rank, condition)
    class(rom_basis_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass
    character(len=*), intent(in) :: role
    real(kind=rp), intent(in) :: relative_tolerance
    logical, intent(in) :: same_trial_test
    integer, intent(out) :: numerical_rank
    real(kind=rp), intent(out) :: condition
    real(kind=rp), allocatable :: a(:,:), singular(:), u(:,:), vt(:,:), work(:)
    real(kind=rp) :: threshold
    integer :: n, info, lwork

    n = mass%get_nrows()
    if (n < 1 .or. mass%get_ncols() /= n .or. &
         .not. (role == 'trial' .or. role == 'test') .or. &
         .not. ieee_is_finite(relative_tolerance) .or. relative_tolerance < 0.0_rp) &
         call neko_error('invalid active ROM basis metric request')
    allocate(a(n,n),singular(n),u(1,1),vt(1,1))
    a = mass%x
    lwork = max(1,5*n)
    allocate(work(lwork))
    call dgesvd('N','N',n,n,a,n,singular,u,1,vt,1,work,lwork,info)
    if (info /= 0 .or. singular(1) <= 0.0_rp) &
         call neko_error('active ROM basis metric SVD failed or has zero rank')
    threshold = max(relative_tolerance,100.0_rp*epsilon(1.0_rp))*singular(1)
    numerical_rank = count(singular > threshold)
    condition = singular(1)/max(singular(n),tiny(1.0_rp))
    if (role == 'trial') then
       this%active_trial_mass_rank = numerical_rank
       this%active_trial_mass_condition = condition
       if (same_trial_test) then
          this%active_test_mass_rank = numerical_rank
          this%active_test_mass_condition = condition
       end if
       if (this%basis_forward == 'enriched') then
          this%dictionary_numerical_rank = numerical_rank
          this%dictionary_mass_condition = condition
       end if
    else
       this%active_test_mass_rank = numerical_rank
       this%active_test_mass_condition = condition
       if (this%basis_adjoint == 'enriched') then
          this%dictionary_numerical_rank = numerical_rank
          this%dictionary_mass_condition = condition
       end if
    end if
    deallocate(a,singular,u,vt,work)
  end subroutine rom_basis_evaluate_active_metric

  !> Evaluate, report and reject a rank-deficient selected trial/test metric.
  !! The problem selects the active mass and supplies its admissibility policy;
  !! this basis owner retains the numerical evidence with the corresponding role.
  subroutine rom_basis_check_active_metric(this, mass, role, relative_tolerance, &
       same_trial_test)
    class(rom_basis_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass
    character(len=*), intent(in) :: role
    real(kind=rp), intent(in) :: relative_tolerance
    logical, intent(in) :: same_trial_test
    integer :: n, numerical_rank
    real(kind=rp) :: condition
    character(len=32) :: rank_text, size_text, condition_text

    n = mass%get_nrows()
    call this%evaluate_active_metric(mass, role, relative_tolerance, &
         same_trial_test, numerical_rank, condition)
    write(rank_text,'(I0)') numerical_rank
    write(size_text,'(I0)') n
    write(condition_text,'(ES12.5)') condition
    call neko_log%message('ROM selected '//trim(role)//' mass: numerical rank='// &
         trim(rank_text)//'/'//trim(size_text)//', condition='//trim(condition_text))
    if (numerical_rank < n) call neko_error('ROM selected '//trim(role)// &
         ' reduced mass is numerically rank deficient; original family modes are '&
         //'preserved and no cross-family mode was removed')
  end subroutine rom_basis_check_active_metric

  !> Evaluate the Petrov trial/test cross metric and retain its SVD evidence.
  !! Original family coordinates are never rotated or truncated.
  subroutine rom_basis_evaluate_cross_metric(this, weights, relative_tolerance)
    class(rom_basis_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: relative_tolerance
    type(matrix_t) :: cross_mass
    real(kind=rp), allocatable :: a(:,:), singular(:), u(:,:), vt(:,:), work(:)
    real(kind=rp) :: threshold
    integer :: r, info, lwork, retained, i
    character(len=256) :: message

    if (.not. associated(this%velocity_modes) .or. &
         .not. associated(this%test_velocity_modes)) call neko_error( &
         'Petrov cross metric requested before trial/test modes were loaded')
    r = size(this%velocity_modes,2)
    if (r < 1 .or. size(this%test_velocity_modes,2) /= r .or. &
         .not. ieee_is_finite(relative_tolerance) .or. relative_tolerance < 0.0_rp) &
         call neko_error('Petrov cross metric requires equal positive ranks and a valid tolerance')
    if (associated(this%scalar_modes)) then
       if (.not. associated(this%test_scalar_modes)) &
            call neko_error('Petrov cross metric has no scalar test representation')
       call rom_assemble_cross_mass(weights,this%velocity_modes, &
            this%test_velocity_modes,cross_mass,this%scalar_modes, &
            this%test_scalar_modes,this%scalar_metric_weight)
    else
       call rom_assemble_cross_mass(weights,this%velocity_modes, &
            this%test_velocity_modes,cross_mass)
    end if
    allocate(a(r,r),singular(r),u(1,1),vt(1,1))
    a = cross_mass%x
    call cross_mass%free()
    lwork = max(1,5*r)
    allocate(work(lwork))
    call dgesvd('N','N',r,r,a,r,singular,u,1,vt,1,work,lwork,info)
    if (info /= 0) call neko_error('LAPACK failed while checking Petrov cross mass')
    if (singular(1) <= 0.0_rp) call neko_error( &
         'Petrov cross mass has no nonzero singular direction')
    threshold = relative_tolerance*singular(1)
    retained = count(singular >= threshold)
    if (retained < 1) call neko_error( &
         'Petrov cross mass has no singular direction above its relative threshold')

    if (allocated(this%cross_mass_singular_values)) &
         deallocate(this%cross_mass_singular_values)
    allocate(this%cross_mass_singular_values(r))
    this%cross_mass_singular_values = singular
    this%cross_mass_retained_rank = retained
    this%cross_mass_sigma_max = singular(1)
    this%cross_mass_sigma_min = singular(retained)
    this%cross_mass_condition = singular(1)/max(singular(retained),tiny(1.0_rp))
    write(message,'(A,ES12.5,A,I0,A,I0,A,ES12.5)') &
         'ROM Petrov cross-mass SVD: relative threshold=',threshold, &
         ', retained rank=',retained,'/',r,', condition=',this%cross_mass_condition
    call neko_log%message(trim(message))
    do i = 1,r
       write(message,'(A,I0,A,ES12.5)') &
            'ROM Petrov cross-mass singular value ',i,'=',singular(i)
       call neko_log%message(trim(message))
    end do
    if (retained < r) call neko_error( &
         'Petrov cross mass is rank deficient in the original forward/adjoint '// &
         'coordinates; family columns are preserved')
    deallocate(a,singular,u,vt,work)
  end subroutine rom_basis_evaluate_cross_metric

  !> Assemble the test-space Gram matrix in the basis-owned state metric.
  subroutine rom_basis_assemble_test_metric(this, weights, mass, cached_scalar_mass)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(inout) :: mass
    type(matrix_t), intent(in), optional :: cached_scalar_mass
    if (associated(this%test_scalar_modes)) then
       if (present(cached_scalar_mass)) then
          call rom_assemble_mass(weights,this%test_velocity_modes,mass)
          if (any(shape(cached_scalar_mass%x) /= shape(mass%x))) &
               call neko_error('cached scalar test metric has incompatible shape')
          mass%x = mass%x + cached_scalar_mass%x
       else
          call rom_assemble_mass_coupled(weights,this%test_velocity_modes, &
               this%test_scalar_modes,this%scalar_metric_weight,mass)
       end if
    else
       if (present(cached_scalar_mass)) &
            call neko_error('cached scalar test metric supplied without scalar modes')
       call rom_assemble_mass(weights,this%test_velocity_modes,mass)
    end if
  end subroutine rom_basis_assemble_test_metric

  !> Assemble the test-by-trial cross metric without assuming orthogonality.
  subroutine rom_basis_assemble_trial_test_metric(this, weights, mass)
    class(rom_basis_t), intent(in) :: this
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(inout) :: mass
    if (associated(this%scalar_modes) .neqv. associated(this%test_scalar_modes)) &
         call neko_error('ROM cross metric scalar trial/test roles do not match')
    if (associated(this%scalar_modes)) then
       call rom_assemble_cross_mass(weights,this%velocity_modes, &
            this%test_velocity_modes,mass,this%scalar_modes, &
            this%test_scalar_modes,this%scalar_metric_weight)
    else
       call rom_assemble_cross_mass(weights,this%velocity_modes, &
            this%test_velocity_modes,mass)
    end if
  end subroutine rom_basis_assemble_trial_test_metric

  !> Free active backend vectors and gradients; retain received host matrices.
  subroutine rom_basis_free_working(this, preserve_family_indices)
    class(rom_basis_t), intent(inout) :: this
    logical, intent(in), optional :: preserve_family_indices
    call this%free_working_velocity()
    call this%free_working_scalar()
    call this%free_working_metadata(preserve_family_indices)
  end subroutine rom_basis_free_working

  !> Free velocity trial and test vectors at their original teardown point.
  subroutine rom_basis_free_working_velocity(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i, j, k
    logical :: storage_changed

    storage_changed = associated(this%velocity_modes) .or. &
         associated(this%velocity_gradients) .or. &
         associated(this%test_velocity_modes) .or. &
         associated(this%test_velocity_gradients)

    if (associated(this%test_velocity_modes, this%velocity_modes)) &
         nullify(this%test_velocity_modes)
    if (associated(this%test_velocity_gradients, this%velocity_gradients)) &
         nullify(this%test_velocity_gradients)

    if (associated(this%velocity_modes)) then
       do i = 1, size(this%velocity_modes, 1)
          do j = 1, size(this%velocity_modes, 2)
             call this%velocity_modes(i, j)%free()
          end do
       end do
       deallocate(this%velocity_modes)
       nullify(this%velocity_modes)
    end if
    if (associated(this%velocity_gradients)) then
       do i = 1, size(this%velocity_gradients, 1)
          do j = 1, size(this%velocity_gradients, 2)
             do k = 1, size(this%velocity_gradients, 3)
                call this%velocity_gradients(i, j, k)%free()
             end do
          end do
       end do
       deallocate(this%velocity_gradients)
       nullify(this%velocity_gradients)
    end if
    if (associated(this%test_velocity_modes)) then
       do i = 1, size(this%test_velocity_modes, 1)
          do j = 1, size(this%test_velocity_modes, 2)
             call this%test_velocity_modes(i, j)%free()
          end do
       end do
       deallocate(this%test_velocity_modes)
       nullify(this%test_velocity_modes)
    end if
    if (associated(this%test_velocity_gradients)) then
       do i = 1, size(this%test_velocity_gradients, 1)
          do j = 1, size(this%test_velocity_gradients, 2)
             do k = 1, size(this%test_velocity_gradients, 3)
                call this%test_velocity_gradients(i, j, k)%free()
             end do
          end do
       end do
       deallocate(this%test_velocity_gradients)
       nullify(this%test_velocity_gradients)
    end if
    if (storage_changed) call this%mark_active_storage_changed()
  end subroutine rom_basis_free_working_velocity

  !> Free scalar trial and test vectors at their original teardown point.
  subroutine rom_basis_free_working_scalar(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i, j
    logical :: storage_changed

    storage_changed = associated(this%scalar_modes) .or. &
         associated(this%scalar_gradients) .or. &
         associated(this%test_scalar_modes) .or. &
         associated(this%test_scalar_gradients)

    if (associated(this%test_scalar_modes, this%scalar_modes)) &
         nullify(this%test_scalar_modes)
    if (associated(this%test_scalar_gradients, this%scalar_gradients)) &
         nullify(this%test_scalar_gradients)

    if (associated(this%scalar_modes)) then
       do i = 1, size(this%scalar_modes)
          call this%scalar_modes(i)%free()
       end do
       deallocate(this%scalar_modes)
       nullify(this%scalar_modes)
    end if
    if (associated(this%scalar_gradients)) then
       do i = 1, size(this%scalar_gradients, 1)
          do j = 1, size(this%scalar_gradients, 2)
             call this%scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%scalar_gradients)
       nullify(this%scalar_gradients)
    end if
    if (associated(this%test_scalar_modes)) then
       do i = 1, size(this%test_scalar_modes)
          call this%test_scalar_modes(i)%free()
       end do
       deallocate(this%test_scalar_modes)
       nullify(this%test_scalar_modes)
    end if
    if (associated(this%test_scalar_gradients)) then
       do i = 1, size(this%test_scalar_gradients, 1)
          do j = 1, size(this%test_scalar_gradients, 2)
             call this%test_scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%test_scalar_gradients)
       nullify(this%test_scalar_gradients)
    end if
    if (storage_changed) call this%mark_active_storage_changed()
  end subroutine rom_basis_free_working_scalar

  !> Free selection/provenance work arrays at their original teardown point.
  subroutine rom_basis_free_working_metadata(this, preserve_family_indices)
    class(rom_basis_t), intent(inout) :: this
    logical, intent(in), optional :: preserve_family_indices
    logical :: preserve_indices

    preserve_indices = .false.
    if (present(preserve_family_indices)) preserve_indices = preserve_family_indices
    if (.not. preserve_indices) then
       if (allocated(this%forward_family_indices)) deallocate(this%forward_family_indices)
       if (allocated(this%adjoint_family_indices)) deallocate(this%adjoint_family_indices)
    end if
    if (allocated(this%cross_mass_singular_values)) &
         deallocate(this%cross_mass_singular_values)
    this%cross_mass_retained_rank = 0
    this%cross_mass_sigma_min = 0.0_rp
    this%cross_mass_sigma_max = 0.0_rp
    this%cross_mass_condition = huge(0.0_rp)
    this%enriched_adjoint_rank = 0
  end subroutine rom_basis_free_working_metadata

  !> Free reference mode data retained across adaptive candidates.
  subroutine rom_basis_free_reference(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i, c, k

    if (associated(this%reference_velocity_modes)) then
       do i = 1, size(this%reference_velocity_modes, 2)
          do c = 1, size(this%reference_velocity_modes, 1)
             call this%reference_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_velocity_modes)
       nullify(this%reference_velocity_modes)
    end if
    if (associated(this%reference_test_velocity_modes)) then
       do i = 1, size(this%reference_test_velocity_modes, 2)
          do c = 1, size(this%reference_test_velocity_modes, 1)
             call this%reference_test_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_test_velocity_modes)
       nullify(this%reference_test_velocity_modes)
    end if
    if (allocated(this%reference_velocity_gradients)) then
       do i = 1, size(this%reference_velocity_gradients, 2)
          do c = 1, size(this%reference_velocity_gradients, 1)
             do k = 1, size(this%reference_velocity_gradients, 3)
                call this%reference_velocity_gradients(c, i, k)%free()
             end do
          end do
       end do
       deallocate(this%reference_velocity_gradients)
    end if
    this%reference_test_uses_trial = .false.
    this%reference_modes_saved = .false.
  end subroutine rom_basis_free_reference

  !> Idempotently free all basis-owned storage.
  subroutine rom_basis_free(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i
    call this%free_adaptive_reference()
    if (allocated(this%modes%x) .or. allocated(this%test_basis%modes%x) .or. &
         this%test_basis%aliases_trial) &
         call this%mark_active_storage_changed()
    call this%free_working()
    call this%free_reference()
    if (allocated(this%transformer)) deallocate(this%transformer)
    do i = 1, size(this%transform_correction_work)
       call this%transform_correction_work(i)%free()
    end do
    call this%modes%free()
    if (.not. this%test_basis%aliases_trial) call this%test_basis%modes%free()
    if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
    if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
    this%n_rows = 0
    this%n_modes = 0
    this%n_fields = 0
    this%test_basis%n_rows = 0
    this%test_basis%n_modes = 0
    this%test_basis%n_fields = 0
    this%test_basis%aliases_trial = .false.
    this%rank_forward = 0
    this%rank_adjoint = 0
    this%rank_enriched = 0
    this%dictionary_n_forward = 0
    this%dictionary_n_adjoint = 0
    this%dictionary_numerical_rank = 0
    this%dictionary_mass_condition = huge(0.0_rp)
    this%dictionary_cross_mass_condition = huge(0.0_rp)
    this%active_trial_mass_rank = 0
    this%active_test_mass_rank = 0
    this%active_trial_mass_condition = huge(0.0_rp)
    this%active_test_mass_condition = huge(0.0_rp)
  end subroutine rom_basis_free

end module rom_basis
