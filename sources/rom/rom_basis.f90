!> Owned ROM basis storage and its current role-specific representations.
!!
!! This is the first staged ownership boundary for the ROM basis.  The host
!! trial matrix is the dictionary storage consumed by existing projection and
!! export paths.  The test matrix and device-ready vectors remain separately
!! materialised where the current formulation projects or restricts their
!! roles independently.  Later basis work can replace these representations
!! with selections after the consumers accept an explicit owner/index API.
module rom_basis
  use matrix, only: matrix_t
  use vector, only: vector_t
  use num_types, only: rp, i8
  implicit none
  private

  public :: rom_basis_t, rom_basis_storage_t

  type :: rom_basis_storage_t
     integer :: n_rows = 0
     integer :: n_modes = 0
     integer :: n_fields = 0
     type(matrix_t) :: modes
  end type rom_basis_storage_t

  !> Owns the spatial basis data, role-specific working arrays and provenance.
  !!
  !! `modes` stores the retained forward/trial dictionary. `test_basis` stores
  !! the existing test selection. Equal-space paths currently copy into test
  !! mode vectors in order to preserve backend and gradient-cache behaviour.
  !! Forward-constrained-enriched and Petrov paths retain separate test storage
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
     type(matrix_t) :: modes
     type(rom_basis_storage_t) :: test_basis

     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     integer :: basis_forward_modes = 0
     integer :: basis_adjoint_modes = 0
     real(kind=rp) :: scalar_metric_weight = 1.0_rp

     integer :: rank_forward = 0
     integer :: rank_adjoint = 0
     integer :: rank_enriched = 0
     integer :: enriched_adjoint_rank = 0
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
     type(vector_t), allocatable :: velocity_modes(:, :)
     type(vector_t), allocatable :: velocity_gradients(:, :, :)
     type(vector_t), allocatable :: test_velocity_modes(:, :)
     type(vector_t), allocatable :: test_velocity_gradients(:, :, :)
     type(vector_t), allocatable :: scalar_modes(:)
     type(vector_t), allocatable :: scalar_gradients(:, :)
     type(vector_t), allocatable :: test_scalar_modes(:)
     type(vector_t), allocatable :: test_scalar_gradients(:, :)

     ! Outer-reference mode data used by the current adaptive transformation.
     type(vector_t), allocatable :: reference_velocity_modes(:, :)
     type(vector_t), allocatable :: reference_test_velocity_modes(:, :)
     type(vector_t), allocatable :: reference_velocity_gradients(:, :, :)
     integer, allocatable :: reference_potential_forward_map(:)
     integer, allocatable :: reference_potential_test_map(:)
     logical :: reference_modes_saved = .false.
   contains
     procedure, pass(this) :: free_working => rom_basis_free_working
     procedure, pass(this) :: free_working_velocity => rom_basis_free_working_velocity
     procedure, pass(this) :: free_working_scalar => rom_basis_free_working_scalar
     procedure, pass(this) :: free_working_metadata => rom_basis_free_working_metadata
     procedure, pass(this) :: free_reference => rom_basis_free_reference
     procedure, pass(this) :: free => rom_basis_free
     procedure, pass(this) :: mark_active_values_changed => &
          rom_basis_mark_active_values_changed
     procedure, pass(this) :: mark_active_storage_changed => &
          rom_basis_mark_active_storage_changed
  end type rom_basis_t

contains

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

    storage_changed = allocated(this%velocity_modes) .or. &
         allocated(this%velocity_gradients) .or. &
         allocated(this%test_velocity_modes) .or. &
         allocated(this%test_velocity_gradients)

    if (allocated(this%velocity_modes)) then
       do i = 1, size(this%velocity_modes, 1)
          do j = 1, size(this%velocity_modes, 2)
             call this%velocity_modes(i, j)%free()
          end do
       end do
       deallocate(this%velocity_modes)
    end if
    if (allocated(this%velocity_gradients)) then
       do i = 1, size(this%velocity_gradients, 1)
          do j = 1, size(this%velocity_gradients, 2)
             do k = 1, size(this%velocity_gradients, 3)
                call this%velocity_gradients(i, j, k)%free()
             end do
          end do
       end do
       deallocate(this%velocity_gradients)
    end if
    if (allocated(this%test_velocity_modes)) then
       do i = 1, size(this%test_velocity_modes, 1)
          do j = 1, size(this%test_velocity_modes, 2)
             call this%test_velocity_modes(i, j)%free()
          end do
       end do
       deallocate(this%test_velocity_modes)
    end if
    if (allocated(this%test_velocity_gradients)) then
       do i = 1, size(this%test_velocity_gradients, 1)
          do j = 1, size(this%test_velocity_gradients, 2)
             do k = 1, size(this%test_velocity_gradients, 3)
                call this%test_velocity_gradients(i, j, k)%free()
             end do
          end do
       end do
       deallocate(this%test_velocity_gradients)
    end if
    if (storage_changed) call this%mark_active_storage_changed()
  end subroutine rom_basis_free_working_velocity

  !> Free scalar trial and test vectors at their original teardown point.
  subroutine rom_basis_free_working_scalar(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i, j
    logical :: storage_changed

    storage_changed = allocated(this%scalar_modes) .or. &
         allocated(this%scalar_gradients) .or. &
         allocated(this%test_scalar_modes) .or. &
         allocated(this%test_scalar_gradients)

    if (allocated(this%scalar_modes)) then
       do i = 1, size(this%scalar_modes)
          call this%scalar_modes(i)%free()
          do j = 1, size(this%scalar_gradients, 2)
             call this%scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%scalar_modes, this%scalar_gradients)
    end if
    if (allocated(this%test_scalar_modes)) then
       do i = 1, size(this%test_scalar_modes)
          call this%test_scalar_modes(i)%free()
          do j = 1, size(this%test_scalar_gradients, 2)
             call this%test_scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%test_scalar_modes, this%test_scalar_gradients)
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

    if (allocated(this%reference_potential_forward_map)) &
         deallocate(this%reference_potential_forward_map)
    if (allocated(this%reference_potential_test_map)) &
         deallocate(this%reference_potential_test_map)
    if (allocated(this%reference_velocity_modes)) then
       do i = 1, size(this%reference_velocity_modes, 2)
          do c = 1, size(this%reference_velocity_modes, 1)
             call this%reference_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_velocity_modes)
    end if
    if (allocated(this%reference_test_velocity_modes)) then
       do i = 1, size(this%reference_test_velocity_modes, 2)
          do c = 1, size(this%reference_test_velocity_modes, 1)
             call this%reference_test_velocity_modes(c, i)%free()
          end do
       end do
       deallocate(this%reference_test_velocity_modes)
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
    this%reference_modes_saved = .false.
  end subroutine rom_basis_free_reference

  !> Idempotently free all basis-owned storage.
  subroutine rom_basis_free(this)
    class(rom_basis_t), intent(inout) :: this
    if (allocated(this%modes%x) .or. allocated(this%test_basis%modes%x)) &
         call this%mark_active_storage_changed()
    call this%free_working()
    call this%free_reference()
    call this%modes%free()
    call this%test_basis%modes%free()
    if (allocated(this%pod_overlap_forward)) deallocate(this%pod_overlap_forward)
    if (allocated(this%pod_overlap_adjoint)) deallocate(this%pod_overlap_adjoint)
    this%n_rows = 0
    this%n_modes = 0
    this%n_fields = 0
    this%test_basis%n_rows = 0
    this%test_basis%n_modes = 0
    this%test_basis%n_fields = 0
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
