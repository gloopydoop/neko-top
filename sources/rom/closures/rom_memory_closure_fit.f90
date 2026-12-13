!> Project the streamed POD reference and calibrate the temporal memory closure.
!! The interface names only the spatial basis, lift, reduced operators and
!! trajectory controls consumed by this closure.
module rom_memory_closure_fit
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use simulation_POD_state_recover, only: POD_state_recover_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_memory_closure, only: rom_memory_closure_t
  use utils, only: neko_error
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: DEVICE_TO_HOST
  use mpi_f08, only: MPI_WTIME
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: rom_memory_closure_fit_from_pod
  public :: rom_memory_closure_fit_reference_if_needed
contains
  !> Own the closure-specific decision to fit its reference trajectory once.
  subroutine rom_memory_closure_fit_reference_if_needed(closure, simulation, basis, weights, &
       lift, mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
       dt, n_steps, time_offset, outer_id, export_reference, is_root)
    type(rom_memory_closure_t), intent(inout) :: closure
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_offset
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root

    if (.not. closure%needs_fit()) return
    call rom_memory_closure_fit_from_pod(closure, simulation, basis, weights, lift, &
         mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
         dt, n_steps, time_offset, outer_id, export_reference, is_root)
  end subroutine rom_memory_closure_fit_reference_if_needed

  subroutine rom_memory_closure_fit_from_pod(closure, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
       dt, n_steps, time_offset, outer_id, export_reference, is_root)
    type(rom_memory_closure_t), intent(inout) :: closure
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, quadratic(:)
    type(matrix_t), pointer :: trial_dictionary
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_offset
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root
    real(kind=rp), allocatable :: times(:), reference(:,:)
    integer, allocatable :: indices(:)
    integer :: rf, nt
    real(kind=rp) :: started

    started = real(MPI_WTIME(),rp)
    if (.not. allocated(basis%forward_family_indices)) &
         call neko_error('memory closure requires forward-family indices')
    indices = basis%forward_family_indices
    rf = size(indices)
    if (.not. allocated(simulation%state_recover)) &
         call neko_error('memory closure requires ordinary POD state recovery')
    if (NEKO_BCKND_DEVICE .eq. 1) call weights%copy_from(DEVICE_TO_HOST,sync=.true.)
    call basis%bind_trial_dictionary(trial_dictionary)
    select type (recovery => simulation%state_recover)
    type is (POD_state_recover_t)
       call recovery%project_rom_reference(trial_dictionary%x,weights%x, &
            basis%scalar_metric_weight,lift,times,reference,expected_rank=rf)
    class default
       call neko_error('memory closure requires ordinary streamed POD state recovery')
    end select
    nullify(trial_dictionary)
    nt = size(times)
    call closure%project_reference(trial_mass,reference)
    if (any(.not. ieee_is_finite(times))) &
         call neko_error('memory closure reference times are nonfinite')
    call closure%fit(mass%x,constant%x,linear%x,implicit_linear%x,quadratic, &
         initial_state%x,dt,n_steps,times,reference,indices)
    call closure%write_fit_diagnostics(reference_count=nt,time_offset=time_offset, &
         outer_id=max(0,outer_id),export_reference=export_reference,is_root=is_root, &
         setup_seconds=real(MPI_WTIME(),rp)-started)
  end subroutine rom_memory_closure_fit_from_pod
end module rom_memory_closure_fit
