!> Adapts the state-recovery stream to the ROM basis representation.
!! Stream ordering and field layout match the existing Python/MPI peer.
module rom_basis_reader
  use state_recover, only: state_recover_t
  use num_types, only: rp
  use utils, only: neko_error
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use logger, only: neko_log
  implicit none
  private

  public :: rom_receive_basis, rom_receive_petrov_bases
  public :: rom_receive_constrained_bases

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

  !> Receive, validate, project and install constrained forward/adjoint bases.
  !! This operation owns the constrained-family handoff, including raw
  !! provenance and configured family selection; the problem driver owns only
  !! cache invalidation and the resulting scalar-equation flag.
  subroutine rom_receive_constrained_bases(recover, simulation, basis, &
       basis_forward, basis_adjoint, enriched_galerkin, forward_enriched_adjoint, &
       admissibility_tolerance, has_scalar)
    class(state_recover_t), intent(inout) :: recover
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(inout) :: basis
    character(len=*), intent(in) :: basis_forward, basis_adjoint
    logical, intent(in) :: enriched_galerkin, forward_enriched_adjoint
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(out) :: has_scalar
    integer :: trial_modes, trial_fields, adjoint_modes, adjoint_fields
    integer :: n, fields, enriched_use
    real(kind=rp), allocatable :: trial_basis(:, :), adjoint_basis(:, :)
    real(kind=rp), allocatable :: raw_trial_basis(:, :), raw_adjoint_basis(:, :)
    real(kind=rp), allocatable :: mass(:)
    character(len=256) :: log_message

    call rom_receive_petrov_bases(recover, simulation%fluid%u%x, &
         trial_basis, trial_modes, trial_fields, adjoint_basis, adjoint_modes, adjoint_fields)
    call move_alloc(trial_basis, raw_trial_basis)
    call move_alloc(adjoint_basis, raw_adjoint_basis)
    if (trial_fields /= adjoint_fields .or. &
         (trial_fields /= 3 .and. trial_fields /= 4)) call neko_error( &
         'forward_constrained_enriched basis field counts do not match')
    if (trial_modes < 1 .or. adjoint_modes < 1) call neko_error( &
         'forward_constrained_enriched requires nonempty forward and adjoint POD spaces')
    if (trial_fields == 4 .and. .not. associated(simulation%scalars)) call neko_error( &
         'forward_constrained_enriched scalar basis supplied to a scalar-free simulation')
    n = simulation%fluid%u%dof%size()
    fields = trial_fields
    if (size(raw_trial_basis, 1) /= fields*n .or. size(raw_adjoint_basis, 1) /= fields*n .or. &
         size(raw_trial_basis, 2) /= trial_modes .or. size(raw_adjoint_basis, 2) /= adjoint_modes) &
         call neko_error('forward_constrained_enriched received inconsistent basis shapes')

    call basis%retain_forward_modes(trial_basis, trial_modes, raw_trial_basis)
    call basis%retain_adjoint_modes(adjoint_basis, adjoint_modes, raw_adjoint_basis)
    call basis%project_trial_modes(simulation, trial_basis, trial_modes, trial_fields)
    call basis%project_test_modes(simulation, adjoint_basis, adjoint_modes, adjoint_fields)
    if (trial_modes < 1 .or. adjoint_modes < 1) call neko_error( &
         'forward_constrained_enriched admissibility processing removed every basis mode')
    if (size(trial_basis, 1) /= fields*n .or. size(adjoint_basis, 1) /= fields*n .or. &
         size(trial_basis, 2) /= trial_modes .or. size(adjoint_basis, 2) /= adjoint_modes) &
         call neko_error('forward_constrained_enriched projection changed basis shapes')

    allocate(mass(n))
    mass = reshape(simulation%fluid%c_Xh%B, [n])
    call basis%install_constrained_families(trial_basis, adjoint_basis, &
         raw_trial_basis, raw_adjoint_basis, n, fields, mass, admissibility_tolerance, &
         enriched_galerkin, forward_enriched_adjoint, &
         basis_forward == 'forward' .and. basis_adjoint == 'forward', &
         trial_modes, adjoint_modes, enriched_use)
    if (basis%n_rows /= fields*n .or. basis%test_basis%n_rows /= fields*n) &
         call neko_error('forward_constrained_enriched output basis shape mismatch')
    has_scalar = fields == 4
    write(log_message, '("ROM basis selection: forward=",A,", adjoint=",A,", retained Vf/Va/VE=",I0,"/",I0,"/",I0)') &
         trim(basis_forward), trim(basis_adjoint), basis%rank_forward, &
         basis%rank_adjoint, basis%rank_enriched
    call neko_log%message(trim(log_message))
    deallocate(trial_basis, adjoint_basis, raw_trial_basis, raw_adjoint_basis, mass)
  end subroutine rom_receive_constrained_bases


end module rom_basis_reader
