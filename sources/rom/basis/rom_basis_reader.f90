!> Adapts the state-recovery stream to the ROM basis representation.
!! Stream ordering and field layout match the existing Python/MPI peer.
module rom_basis_reader
  use state_recover, only: state_recover_t
  use num_types, only: rp
  use utils, only: neko_error
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use logger, only: neko_log
  use field, only: field_t
  use field_math, only: field_copy
  use adjoint_fluid_pnpn, only: adjoint_fluid_pnpn_t
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: HOST_TO_DEVICE, DEVICE_TO_HOST
  use scratch_registry, only: neko_scratch_registry
  implicit none
  private

  public :: rom_receive_basis, rom_receive_petrov_bases
  public :: rom_receive_constrained_bases
  public :: rom_receive_petrov_basis_spaces
  public :: rom_receive_standard_basis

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

  !> Receive and install the ordinary shared trial/test ROM basis.
  subroutine rom_receive_standard_basis(recover, simulation, basis, has_scalar)
    class(state_recover_t), intent(inout) :: recover
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(inout) :: basis
    logical, intent(out) :: has_scalar
    integer :: n_modes, n_fields
    real(kind=rp), allocatable :: local_basis(:, :)
    character(len=256) :: log_message
    call rom_receive_basis(recover,simulation%fluid%u%x,local_basis,n_modes,n_fields)
    if ((n_fields /= 3 .and. n_fields /= 4) .or. &
         (n_fields == 4 .and. .not. associated(simulation%scalars))) &
         call neko_error('ROM basis fields do not match the configured simulation')
    call basis%project_trial_modes(simulation,local_basis,n_modes,n_fields)
    call basis%retain_forward_modes(local_basis,n_modes)
    if (n_modes < 1) call neko_error('Python ROM peer returned an empty basis')
    basis%rank_forward = n_modes
    basis%rank_adjoint = n_modes
    basis%rank_enriched = n_modes
    write(log_message, '("ROM basis selection: forward=",A,", adjoint=",A,", retained forward rank=",I0)') &
         trim(basis%basis_forward),trim(basis%basis_adjoint),basis%rank_forward
    call neko_log%message(trim(log_message))
    if (basis%n_rows /= n_fields*simulation%fluid%u%dof%size()) &
         call neko_error('ROM basis rows do not match local velocity fields')
    call basis%set_mode_representations(local_basis,local_basis,n_fields,.true.)
    has_scalar = n_fields == 4
    deallocate(local_basis)
  end subroutine rom_receive_standard_basis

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

  !> Receive, independently restrict and install Petrov trial/test spaces.
  !! The stream order, admissibility projections, native adjoint BC check,
  !! compatible retained rank and representation lifecycle form one basis
  !! handoff operation. Trial and test coordinates remain independent.
  subroutine rom_receive_petrov_basis_spaces(recover, simulation, basis, &
       admissibility_tolerance, has_scalar)
    class(state_recover_t), intent(inout) :: recover
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(inout) :: basis
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(out) :: has_scalar
    integer :: trial_modes, trial_fields, test_modes, test_fields, common_modes
    integer :: n
    real(kind=rp), allocatable :: trial_basis(:, :), test_basis(:, :)

    if (allocated(basis%forward_family_indices)) deallocate(basis%forward_family_indices)
    if (allocated(basis%adjoint_family_indices)) deallocate(basis%adjoint_family_indices)
    call rom_receive_petrov_bases(recover, simulation%fluid%u%x, &
         trial_basis, trial_modes, trial_fields, test_basis, test_modes, test_fields)
    if (trial_fields /= test_fields .or. (trial_fields /= 3 .and. trial_fields /= 4)) &
         call neko_error('Petrov trial/test basis field counts do not match')
    if (trial_modes /= test_modes) call neko_error( &
         'Petrov trial/test basis ranks must match before admissibility processing')
    if (trial_fields == 4 .and. .not. associated(simulation%scalars)) &
         call neko_error('Petrov scalar basis supplied to a scalar-free simulation')
    call basis%retain_forward_modes(trial_basis,trial_modes)
    call basis%retain_adjoint_modes(test_basis,test_modes)
    call basis%project_trial_modes(simulation,trial_basis,trial_modes,trial_fields)
    call basis%project_test_modes(simulation,test_basis,test_modes,test_fields)
    call rom_basis_reader_verify_adjoint_bc(simulation,test_basis,test_modes, &
         admissibility_tolerance)
    common_modes = min(trial_modes,test_modes)
    if (common_modes < 1) call neko_error( &
         'independent Petrov admissibility processing removed every common mode')
    if (trial_modes /= common_modes) then
       trial_basis = trial_basis(:,1:common_modes)
       trial_modes = common_modes
    end if
    if (test_modes /= common_modes) then
       test_basis = test_basis(:,1:common_modes)
       test_modes = common_modes
    end if
    n = simulation%fluid%u%dof%size()
    if (size(trial_basis,1) /= trial_fields*n .or. &
         size(test_basis,1) /= test_fields*n) &
         call neko_error('Petrov basis rows do not match local velocity fields')
    basis%rank_forward = trial_modes
    basis%rank_adjoint = test_modes
    basis%rank_enriched = max(trial_modes,test_modes)
    call basis%set_mode_representations(trial_basis,test_basis,trial_fields,.false.)
    has_scalar = trial_fields == 4
    deallocate(trial_basis,test_basis)
  end subroutine rom_receive_petrov_basis_spaces

  !> Verify test modes against Neko's actual homogeneous adjoint velocity BC.
  subroutine rom_basis_reader_verify_adjoint_bc(simulation, basis, n_modes, tolerance)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), intent(in) :: basis(:, :), tolerance
    integer, intent(in) :: n_modes
    type(field_t), pointer :: u, v, w, uc, vc, wc
    integer :: indices(6), n, mode
    real(kind=rp) :: residual
    if (.not. allocated(simulation%adjoint_case%fluid_adj)) call neko_error( &
         'Petrov test-basis BC check requires an initialized adjoint fluid')
    n = simulation%fluid%u%dof%size()
    call neko_scratch_registry%request_field(u,indices(1),simulation%fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(v,indices(2),simulation%fluid%v%dof,.true.)
    call neko_scratch_registry%request_field(w,indices(3),simulation%fluid%w%dof,.true.)
    call neko_scratch_registry%request_field(uc,indices(4),simulation%fluid%u%dof,.true.)
    call neko_scratch_registry%request_field(vc,indices(5),simulation%fluid%v%dof,.true.)
    call neko_scratch_registry%request_field(wc,indices(6),simulation%fluid%w%dof,.true.)
    select type (adjoint_fluid => simulation%adjoint_case%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       do mode = 1,n_modes
          u%x = reshape(basis(1:n,mode),shape(u%x))
          v%x = reshape(basis(n+1:2*n,mode),shape(v%x))
          w%x = reshape(basis(2*n+1:3*n,mode),shape(w%x))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call u%copy_from(HOST_TO_DEVICE,sync=.true.)
             call v%copy_from(HOST_TO_DEVICE,sync=.true.)
             call w%copy_from(HOST_TO_DEVICE,sync=.true.)
          end if
          call field_copy(uc,u); call field_copy(vc,v); call field_copy(wc,w)
          call adjoint_fluid%bcs_vel_projector%apply(uc%x,vc%x,wc%x,n)
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call uc%copy_from(DEVICE_TO_HOST,sync=.true.)
             call vc%copy_from(DEVICE_TO_HOST,sync=.true.)
             call wc%copy_from(DEVICE_TO_HOST,sync=.true.)
          end if
          residual = max(maxval(abs(uc%x-u%x)),max(maxval(abs(vc%x-v%x)), &
               maxval(abs(wc%x-w%x))))
          if (residual > tolerance) call neko_error( &
               'Petrov adjoint test basis violates homogeneous adjoint velocity BCs')
       end do
    class default
       call neko_error('Petrov test-basis BC check requires adjoint_fluid_pnpn')
    end select
    call neko_scratch_registry%relinquish_field(indices)
    nullify(u); nullify(v); nullify(w); nullify(uc); nullify(vc); nullify(wc)
  end subroutine rom_basis_reader_verify_adjoint_bc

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
