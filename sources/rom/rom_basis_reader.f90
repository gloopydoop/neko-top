!> Adapts the state-recovery stream to the ROM basis representation.
!! Stream ordering and field layout match the existing Python/MPI peer.
module rom_basis_reader
  use state_recover, only: state_recover_t
  use num_types, only: rp
  use utils, only: neko_error
  implicit none
  private

  public :: rom_receive_basis, rom_receive_petrov_bases

contains

  !> Receive one local velocity basis from the ROM state-recovery stream.
  !! Transport belongs to the ROM add-on; the generic simulation only exposes
  !! its existing recovery object and the adjoint stream callback.
  subroutine rom_receive_basis(recover, prototype, basis, n_modes, n_fields)
    class(state_recover_t), intent(inout) :: recover
    real(kind=rp), intent(in) :: prototype(:,:,:,:)
    real(kind=rp), allocatable, intent(out) :: basis(:, :)
    integer, intent(out) :: n_modes, n_fields
    real(kind=rp), allocatable :: field(:, :, :, :)
    integer :: field_size, mode, component, first_row, last_row

    call recover%receive_rom_basis_header(n_modes, n_fields)
    if (n_modes <= 0 .or. n_fields <= 0) then
       call neko_error('Invalid ROM basis dimensions received from Python')
    end if

    allocate(field, mold = prototype)
    field_size = size(field)
    allocate(basis(field_size * n_fields, n_modes))
    do mode = 1, n_modes
       do component = 1, n_fields
          call recover%receive_rom_basis_field(field)
          first_row = (component - 1) * field_size + 1
          last_row = component * field_size
          basis(first_row:last_row, mode) = reshape(field, [field_size])
       end do
    end do
    deallocate(field)
  end subroutine rom_receive_basis

  !> Receive independent forward-trial and adjoint-test bases.
  !! The second header is received only after the first payload has been
  !! consumed, matching the ordered MPI/ADIOS2 streaming protocol used by the
  !! Python peer.
  subroutine rom_receive_petrov_bases(recover, prototype, trial_basis, &
       trial_n_modes, trial_n_fields, test_basis, test_n_modes, test_n_fields)
    class(state_recover_t), intent(inout) :: recover
    real(kind=rp), intent(in) :: prototype(:,:,:,:)
    real(kind=rp), allocatable, intent(out) :: trial_basis(:, :), test_basis(:, :)
    integer, intent(out) :: trial_n_modes, trial_n_fields, test_n_modes, test_n_fields

    call rom_receive_basis(recover, prototype, trial_basis, trial_n_modes, trial_n_fields)
    call rom_receive_basis(recover, prototype, test_basis, test_n_modes, test_n_fields)
  end subroutine rom_receive_petrov_bases


end module rom_basis_reader
