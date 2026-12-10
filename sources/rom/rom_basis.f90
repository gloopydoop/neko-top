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
  use num_types, only: rp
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
     procedure, pass(this) :: free_reference => rom_basis_free_reference
     procedure, pass(this) :: free => rom_basis_free
  end type rom_basis_t

contains

  !> Free active backend vectors and gradients; retain received host matrices.
  subroutine rom_basis_free_working(this, preserve_family_indices)
    class(rom_basis_t), intent(inout) :: this
    logical, intent(in), optional :: preserve_family_indices
    integer :: i, j, k
    logical :: preserve_indices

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
    if (allocated(this%scalar_modes)) then
       do i = 1, size(this%scalar_modes)
          call this%scalar_modes(i)%free()
       end do
       deallocate(this%scalar_modes)
    end if
    if (allocated(this%scalar_gradients)) then
       do i = 1, size(this%scalar_gradients, 1)
          do j = 1, size(this%scalar_gradients, 2)
             call this%scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%scalar_gradients)
    end if
    if (allocated(this%test_scalar_modes)) then
       do i = 1, size(this%test_scalar_modes)
          call this%test_scalar_modes(i)%free()
       end do
       deallocate(this%test_scalar_modes)
    end if
    if (allocated(this%test_scalar_gradients)) then
       do i = 1, size(this%test_scalar_gradients, 1)
          do j = 1, size(this%test_scalar_gradients, 2)
             call this%test_scalar_gradients(i, j)%free()
          end do
       end do
       deallocate(this%test_scalar_gradients)
    end if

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
  end subroutine rom_basis_free_working

  !> Free reference mode data retained across adaptive candidates.
  subroutine rom_basis_free_reference(this)
    class(rom_basis_t), intent(inout) :: this
    integer :: i, c, k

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
    if (allocated(this%reference_potential_forward_map)) &
         deallocate(this%reference_potential_forward_map)
    if (allocated(this%reference_potential_test_map)) &
         deallocate(this%reference_potential_test_map)
    this%reference_modes_saved = .false.
  end subroutine rom_basis_free_reference

  !> Idempotently free all basis-owned storage.
  subroutine rom_basis_free(this)
    class(rom_basis_t), intent(inout) :: this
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
