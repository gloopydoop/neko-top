!> Project the streamed POD reference and calibrate the eddy-viscosity closure.
module rom_eddy_viscosity_fit
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use simulation_POD_state_recover, only: POD_state_recover_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_objectives, only: rom_objective_config_t
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use utils, only: neko_error
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: DEVICE_TO_HOST
  implicit none
  private
  public :: rom_eddy_viscosity_fit_from_pod
  public :: rom_eddy_viscosity_calibrate_reference
  public :: rom_eddy_viscosity_objective_fit_window
contains
  !> Select the objective-covered reference fit interval.
  !! The fit is bounded by the simulation interval; an empty selection falls
  !! back to the full trajectory.
  subroutine rom_eddy_viscosity_objective_fit_window(objectives, time_start, &
       time_end, fit_start, fit_end)
    type(rom_objective_config_t), intent(in) :: objectives
    real(kind=rp), intent(in) :: time_start, time_end
    real(kind=rp), intent(out) :: fit_start, fit_end
    fit_start = time_end
    fit_end = time_start
    if (objectives%has_scalar_mixing) then
       fit_start = min(fit_start,objectives%scalar_mixing_start)
       fit_end = max(fit_end,objectives%scalar_mixing_end)
    end if
    if (objectives%has_viscous) then
       fit_start = min(fit_start,objectives%viscous_start)
       fit_end = max(fit_end,objectives%viscous_end)
    end if
    if (objectives%has_brinkman) then
       fit_start = min(fit_start,objectives%brinkman_start)
       fit_end = max(fit_end,objectives%brinkman_end)
    end if
    if (fit_end <= fit_start) then
       fit_start = time_start
       fit_end = time_end
    end if
    fit_start = max(fit_start,time_start)
    fit_end = min(fit_end,time_end)
  end subroutine rom_eddy_viscosity_objective_fit_window

  !> Apply the configured one-time fit policy and calibrate from the streamed
  !! reference only when this closure requested fitting and is not calibrated.
  subroutine rom_eddy_viscosity_calibrate_reference(closure, simulation, basis, weights, lift, &
       objectives, mass, trial_mass, constant, linear, implicit_linear, molecular, &
       quadratic, initial, dt, n_steps, time_start, time_end, output_directory, is_root)
    type(rom_eddy_viscosity_closure_t), intent(inout) :: closure
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(rom_objective_config_t), intent(in) :: objectives
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, molecular
    type(vector_t), intent(in) :: constant, initial
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: dt, time_start, time_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    logical :: fit_required

    call closure%prepare_calibration(fit_required)
    if (.not. fit_required) return
    call rom_eddy_viscosity_fit_from_pod(closure, simulation, basis, weights, lift, &
         objectives, mass, trial_mass, constant, linear, implicit_linear, molecular, &
         quadratic, initial, dt, n_steps, time_start, time_end, output_directory, is_root)
  end subroutine rom_eddy_viscosity_calibrate_reference

  subroutine rom_eddy_viscosity_fit_from_pod(closure, simulation, basis, weights, lift, &
       objectives, mass, trial_mass, constant, linear, implicit_linear, molecular, &
       quadratic, initial, dt, n_steps, time_start, time_end, output_directory, is_root)
    type(rom_eddy_viscosity_closure_t), intent(inout) :: closure
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(rom_objective_config_t), intent(in) :: objectives
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, molecular
    type(matrix_t), pointer :: trial_dictionary
    type(vector_t), intent(in) :: constant, initial
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: dt, time_start, time_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
    real(kind=rp), allocatable :: times(:), reference(:,:)
    real(kind=rp) :: fit_start, fit_end

    if (.not. allocated(simulation%state_recover)) &
         call neko_error('ROM eddy viscosity fit requires POD state recovery')
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call weights%copy_from(DEVICE_TO_HOST,sync=.true.)
    call basis%bind_trial_dictionary(trial_dictionary)
    select type (recovery => simulation%state_recover)
    type is (POD_state_recover_t)
       call recovery%project_rom_reference(trial_dictionary%x,weights%x, &
            basis%scalar_metric_weight,lift,times,reference)
    class default
       call neko_error('ROM eddy viscosity fit requires streamed POD state recovery')
    end select
    nullify(trial_dictionary)
    call rom_eddy_viscosity_objective_fit_window(objectives,time_start,time_end, &
         fit_start,fit_end)
    call closure%calibrate(mass,trial_mass,constant,linear,implicit_linear,molecular, &
         quadratic,initial,dt,n_steps,time_start,times,reference,fit_start,fit_end, &
         output_directory,is_root)
  end subroutine rom_eddy_viscosity_fit_from_pod
end module rom_eddy_viscosity_fit
