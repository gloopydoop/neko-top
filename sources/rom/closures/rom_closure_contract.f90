!> Shared capability and compatibility contracts for ROM closures.
module rom_closure_contract
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use json_module, only: json_file
  use simulation_m, only: simulation_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use state_recover, only: state_recover_t
  implicit none
  private

  !> Common runtime identity/lifecycle for list-owned ROM closures.
  type, abstract, public :: rom_closure_t
   contains
     procedure(rom_closure_type_name), deferred, public :: closure_type
     procedure(rom_closure_active), deferred, public :: is_active
     procedure(rom_closure_capability_query), deferred, public :: capabilities
     procedure(rom_closure_validation), deferred, public :: validate_configuration
     procedure(rom_closure_free), deferred, public :: free
     procedure, public :: prepare_reference => rom_closure_no_reference_fit
     procedure, public :: calibrate_reference => rom_closure_no_calibration
     procedure, public :: diagnostic_size => rom_closure_diagnostic_size
     procedure, public :: diagnostic_headers => rom_closure_diagnostic_headers
     procedure, public :: diagnostic_values => rom_closure_diagnostic_values
  end type rom_closure_t

  !> Common fixed-linear contribution contract for closures represented by
  !! the ROM model's explicit residual and BDF1 implicit operator.  The two
  !! output blocks are also the state-derivative blocks consumed by the model
  !! and exact adjoint. Auxiliary-state and time-varying closures keep their
  !! additional, mathematically specific operations in their concrete owner.
  type, abstract, extends(rom_closure_t), public :: rom_linear_operator_closure_t
   contains
     procedure(rom_closure_operator_contribution), deferred, public :: &
          add_operator_contribution
  end type rom_linear_operator_closure_t

  !> Narrow capability for a closure that contributes to an objective's
  !! quadratic form. Objective adapters consume this mathematical contract
  !! without depending on the eddy-viscosity implementation.
  type, abstract, extends(rom_linear_operator_closure_t), public :: &
       rom_objective_contribution_closure_t
   contains
     procedure(rom_objective_scale), deferred, public :: objective_quadratic_scale
     procedure(rom_objective_energy), deferred, public :: objective_energy
     procedure(rom_objective_inclusion), deferred, public :: includes_objective
  end type rom_objective_contribution_closure_t

  !> Capability for closures with an auxiliary state in a time discretization.
  !! The BDF1 scheme consumes this mathematical update contract without
  !! depending on a particular closure implementation.
  type, abstract, extends(rom_linear_operator_closure_t), public :: &
       rom_auxiliary_state_closure_t
   contains
     procedure(rom_auxiliary_runtime_active), deferred, public :: has_runtime
     procedure(rom_auxiliary_runtime_size), deferred, public :: runtime_size
     procedure(rom_auxiliary_write_export), deferred, public :: write_runtime_export
     procedure(rom_auxiliary_init_state), deferred, public :: init_state
     procedure(rom_auxiliary_add_residual), deferred, public :: add_explicit_residual
     procedure(rom_auxiliary_advance_state), deferred, public :: advance_state
     procedure(rom_auxiliary_future_adjoint), deferred, public :: add_future_adjoint
     procedure(rom_auxiliary_current_adjoint), deferred, public :: add_current_adjoint
  end type rom_auxiliary_state_closure_t

  !> Optional fitted history operator capability. The generic closure list can
  !! prepare and export this operator without knowing which closure supplies it.
  type, abstract, extends(rom_auxiliary_state_closure_t), public :: &
       rom_history_operator_closure_t
   contains
     procedure(rom_history_uses_if), deferred, public :: uses_history
     procedure(rom_history_timescale_if), deferred, public :: history_timescale
     procedure(rom_history_set_runtime_if), deferred, public :: &
          set_runtime_from_history
     procedure(rom_history_has_operator_if), deferred, public :: &
          has_history_operator
     procedure(rom_history_copy_operator_if), deferred, public :: &
          copy_history_operator
     procedure(rom_projected_residual_active_if), deferred, public :: &
          has_projected_residual_adjoint
     procedure(rom_projected_residual_add_if), deferred, public :: &
          add_projected_residual_adjoint
  end type rom_history_operator_closure_t

  !> Capability for a frozen closure whose reduced linear term varies by step.
  type, abstract, extends(rom_closure_t), public :: rom_time_varying_closure_t
   contains
     procedure(rom_time_varying_validate), deferred, public :: validate_shape
     procedure(rom_time_varying_interpolate), deferred, public :: interpolate_step
     procedure(rom_time_varying_copy_data), deferred, public :: copy_reduced_data
  end type rom_time_varying_closure_t

  !> Capability for closures calibrated from a streamed POD trajectory. The
  !! spatial fitting kernel depends on these operations, not on its concrete
  !! closure implementation.
  type, abstract, extends(rom_closure_t), public :: rom_spatial_pod_fit_closure_t
   contains
     procedure(rom_spatial_project_reference), deferred, public :: project_reference
     procedure(rom_spatial_form_targets), deferred, public :: form_residual_targets
     procedure(rom_spatial_fit), deferred, public :: fit
  end type rom_spatial_pod_fit_closure_t

  !> Capability for closures whose time-varying reference is streamed from
  !! state recovery and then projected against the selected ROM basis.
  !! Consumers depend on these operations rather than the URANS class.
  type, abstract, extends(rom_time_varying_closure_t), public :: &
       rom_streamed_reference_closure_t
   contains
     procedure(rom_streamed_receive), deferred, public :: receive_reference
     procedure(rom_streamed_project), deferred, public :: project_reference_basis
     procedure(rom_streamed_has_reference), deferred, public :: has_reference_data
     procedure(rom_streamed_is_ready), deferred, public :: reference_is_ready
     procedure(rom_streamed_full_stress), deferred, public :: uses_full_stress
  end type rom_streamed_reference_closure_t

  type, public :: rom_closure_capabilities_t
     logical :: fits_reference_trajectory = .false.
     logical :: frozen_between_candidates = .false.
     logical :: explicit_residual = .false.
     logical :: implicit_step_matrix = .false.
     logical :: lift_or_constant = .false.
     logical :: auxiliary_state = .false.
     logical :: time_varying_reference = .false.
     logical :: objective_contribution = .false.
     logical :: molecular_diffusion_correction = .false.
     logical :: exact_discrete_adjoint = .false.
     logical :: projected_adjoint = .false.
     logical :: adaptive_basis_transform = .false.
     logical :: overintegrated_quadrature = .false.
     logical :: streamed_recovery = .false.
     logical :: diagnostic_fit_only = .false.
     logical :: frozen_basis_only = .false.
     logical :: directional_fd_check = .false.
     integer :: required_history_outer_iterations = 0
   contains
     procedure, public :: merge => rom_closure_capabilities_merge
  end type rom_closure_capabilities_t

  type, public :: rom_closure_compatibility_t
     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: basis_transform = 'none'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     character(len=32) :: time_scheme = 'bdf1'
     logical :: differentiate_basis = .false.
     logical :: scale_forward_adjoint_modes = .false.
     logical :: diagnostic_audit = .false.
     type(rom_closure_capabilities_t) :: other_closures
     integer :: history_outer_iterations = 1
     integer :: inner_iterations = 1
     integer :: basis_forward_modes = 0
  end type rom_closure_compatibility_t

  abstract interface
     function rom_closure_type_name(this) result(name)
       import :: rom_closure_t
       class(rom_closure_t), intent(in) :: this
       character(len=32) :: name
     end function rom_closure_type_name
     logical function rom_closure_active(this)
       import :: rom_closure_t
       class(rom_closure_t), intent(in) :: this
     end function rom_closure_active
     subroutine rom_closure_capability_query(this, capabilities)
       import :: rom_closure_t, rom_closure_capabilities_t
       class(rom_closure_t), intent(in) :: this
       type(rom_closure_capabilities_t), intent(out) :: capabilities
     end subroutine rom_closure_capability_query
     subroutine rom_closure_free(this)
       import :: rom_closure_t
       class(rom_closure_t), intent(inout) :: this
     end subroutine rom_closure_free
     subroutine rom_closure_validation(this, compatibility, parameters)
       import :: rom_closure_t, rom_closure_compatibility_t, json_file
       class(rom_closure_t), intent(in) :: this
       type(rom_closure_compatibility_t), intent(in) :: compatibility
       type(json_file), intent(inout) :: parameters
     end subroutine rom_closure_validation
     pure function rom_objective_scale(this) result(scale)
       import :: rom_objective_contribution_closure_t, rp
       class(rom_objective_contribution_closure_t), intent(in) :: this
       real(kind=rp) :: scale
     end function rom_objective_scale
     pure function rom_objective_energy(this, state, viscous_quadratic, domain) result(value)
       import :: rom_objective_contribution_closure_t, rp
       class(rom_objective_contribution_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: state(:), viscous_quadratic(:,:), domain
       real(kind=rp) :: value
     end function rom_objective_energy
     logical function rom_objective_inclusion(this)
       import :: rom_objective_contribution_closure_t
       class(rom_objective_contribution_closure_t), intent(in) :: this
     end function rom_objective_inclusion
     subroutine rom_closure_operator_contribution(this, molecular, &
          explicit_linear, implicit_linear)
       import :: rom_linear_operator_closure_t, matrix_t
       class(rom_linear_operator_closure_t), intent(in) :: this
       type(matrix_t), intent(in) :: molecular
       type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
     end subroutine rom_closure_operator_contribution
     logical function rom_auxiliary_runtime_active(this)
       import :: rom_auxiliary_state_closure_t
       class(rom_auxiliary_state_closure_t), intent(in) :: this
     end function rom_auxiliary_runtime_active
     integer function rom_auxiliary_runtime_size(this)
       import :: rom_auxiliary_state_closure_t
       class(rom_auxiliary_state_closure_t), intent(in) :: this
     end function rom_auxiliary_runtime_size
     subroutine rom_auxiliary_write_export(this, directory)
       import :: rom_auxiliary_state_closure_t
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       character(len=*), intent(in) :: directory
     end subroutine rom_auxiliary_write_export
     subroutine rom_auxiliary_init_state(this, initial, state)
       import :: rom_auxiliary_state_closure_t, rp
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: initial(:)
       real(kind=rp), intent(out) :: state(:)
     end subroutine rom_auxiliary_init_state
     subroutine rom_auxiliary_add_residual(this, state, auxiliary, residual)
       import :: rom_auxiliary_state_closure_t, rp
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: state(:), auxiliary(:)
       real(kind=rp), intent(inout) :: residual(:)
     end subroutine rom_auxiliary_add_residual
     subroutine rom_auxiliary_advance_state(this, state, auxiliary, dt)
       import :: rom_auxiliary_state_closure_t, rp
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: state(:), dt
       real(kind=rp), intent(inout) :: auxiliary(:)
     end subroutine rom_auxiliary_advance_state
     subroutine rom_auxiliary_future_adjoint(this, next_adjoint, auxiliary_adjoint, dt)
       import :: rom_auxiliary_state_closure_t, rp
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       real(kind=rp), intent(inout) :: next_adjoint(:)
       real(kind=rp), intent(in) :: auxiliary_adjoint(:), dt
     end subroutine rom_auxiliary_future_adjoint
     subroutine rom_auxiliary_current_adjoint(this, current_adjoint, lambda, &
          auxiliary_adjoint, pullback, dt, step)
       import :: rom_auxiliary_state_closure_t, rp
       class(rom_auxiliary_state_closure_t), intent(in) :: this
       real(kind=rp), intent(inout) :: current_adjoint(:), auxiliary_adjoint(:)
       real(kind=rp), intent(in) :: lambda(:), dt
       real(kind=rp), intent(out) :: pullback(:)
       integer, intent(in) :: step
     end subroutine rom_auxiliary_current_adjoint
     logical function rom_history_uses_if(this)
       import :: rom_history_operator_closure_t
       class(rom_history_operator_closure_t), intent(in) :: this
     end function rom_history_uses_if
     real(kind=rp) function rom_history_timescale_if(this)
       import :: rom_history_operator_closure_t, rp
       class(rom_history_operator_closure_t), intent(in) :: this
     end function rom_history_timescale_if
     subroutine rom_history_set_runtime_if(this, indices, tau)
       import :: rom_history_operator_closure_t, rp
       class(rom_history_operator_closure_t), intent(inout) :: this
       integer, intent(in) :: indices(:)
       real(kind=rp), intent(in) :: tau
     end subroutine rom_history_set_runtime_if
     logical function rom_history_has_operator_if(this)
       import :: rom_history_operator_closure_t
       class(rom_history_operator_closure_t), intent(in) :: this
     end function rom_history_has_operator_if
     subroutine rom_history_copy_operator_if(this, operator)
       import :: rom_history_operator_closure_t, rp
       class(rom_history_operator_closure_t), intent(in) :: this
       real(kind=rp), allocatable, intent(out) :: operator(:,:)
     end subroutine rom_history_copy_operator_if
     logical function rom_projected_residual_active_if(this)
       import :: rom_history_operator_closure_t
       class(rom_history_operator_closure_t), intent(in) :: this
     end function rom_projected_residual_active_if
     subroutine rom_projected_residual_add_if(this, trial_mass, cross_mass, &
          adjoint_linear)
       import :: rom_history_operator_closure_t, matrix_t
       class(rom_history_operator_closure_t), intent(in) :: this
       type(matrix_t), intent(in) :: trial_mass, cross_mass
       type(matrix_t), intent(inout) :: adjoint_linear
     end subroutine rom_projected_residual_add_if
     subroutine rom_time_varying_validate(this, n_state)
       import :: rom_time_varying_closure_t
       class(rom_time_varying_closure_t), intent(in) :: this
       integer, intent(in) :: n_state
     end subroutine rom_time_varying_validate
     subroutine rom_time_varying_interpolate(this, step, dt, reduced_operator, lift)
       import :: rom_time_varying_closure_t, rp
       class(rom_time_varying_closure_t), intent(in) :: this
       integer, intent(in) :: step
       real(kind=rp), intent(in) :: dt
       real(kind=rp), intent(out) :: reduced_operator(:,:), lift(:)
     end subroutine rom_time_varying_interpolate
     subroutine rom_time_varying_copy_data(this, time_origin, knot_times, &
          reduced_operator, lift)
       import :: rom_time_varying_closure_t, rp
       class(rom_time_varying_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: time_origin
       real(kind=rp), allocatable, intent(out) :: knot_times(:)
       real(kind=rp), allocatable, intent(out) :: reduced_operator(:,:,:), lift(:,:)
     end subroutine rom_time_varying_copy_data
     subroutine rom_spatial_project_reference(this, overlap, coefficients, &
          trial_mass, high_diffusion, low_diffusion, reduced_coefficients, &
          other_diffusion, high_scalar_diffusion, low_scalar_diffusion, &
          other_scalar_diffusion)
       import :: rom_spatial_pod_fit_closure_t, rp, matrix_t
       class(rom_spatial_pod_fit_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: overlap(:,:), coefficients(:,:), high_diffusion(:,:)
       type(matrix_t), intent(in) :: trial_mass, low_diffusion
       real(kind=rp), intent(inout) :: reduced_coefficients(:,:), other_diffusion(:,:)
       real(kind=rp), intent(in), optional :: high_scalar_diffusion(:,:)
       type(matrix_t), intent(in), optional :: low_scalar_diffusion
       real(kind=rp), intent(inout), optional :: other_scalar_diffusion(:,:)
     end subroutine rom_spatial_project_reference
     subroutine rom_spatial_form_targets(this, coefficients, high_convection, &
          lift_convection, linear, quadratic, targets)
       import :: rom_spatial_pod_fit_closure_t, rp, matrix_t
       class(rom_spatial_pod_fit_closure_t), intent(in) :: this
       real(kind=rp), intent(in) :: coefficients(:,:), high_convection(:,:), lift_convection(:)
       type(matrix_t), intent(in) :: linear, quadratic(:)
       real(kind=rp), intent(out) :: targets(:,:)
     end subroutine rom_spatial_form_targets
     subroutine rom_spatial_fit(this, times, coefficients, targets, diffusion, &
          linear, other_diffusion, other_scalar_diffusion, forward_indices, is_root, outer_id)
       import :: rom_spatial_pod_fit_closure_t, rp, matrix_t
       class(rom_spatial_pod_fit_closure_t), intent(inout) :: this
       real(kind=rp), intent(in) :: times(:), coefficients(:,:), targets(:,:)
       type(matrix_t), intent(in) :: diffusion
       type(matrix_t), intent(inout) :: linear
       real(kind=rp), intent(in) :: other_diffusion(:,:)
       real(kind=rp), intent(in), optional :: other_scalar_diffusion(:,:)
       integer, intent(in) :: forward_indices(:), outer_id
       logical, intent(in) :: is_root
     end subroutine rom_spatial_fit
     subroutine rom_streamed_receive(this, recovery, expected_outer, has_scalar)
       import :: rom_streamed_reference_closure_t, state_recover_t
       class(rom_streamed_reference_closure_t), intent(inout) :: this
       class(state_recover_t), intent(inout) :: recovery
       integer, intent(in) :: expected_outer
       logical, intent(in) :: has_scalar
     end subroutine rom_streamed_receive
     subroutine rom_streamed_project(this, weights, basis, lift)
       import :: rom_streamed_reference_closure_t, vector_t, rom_basis_t, rom_lift_t
       class(rom_streamed_reference_closure_t), intent(inout) :: this
       type(vector_t), intent(in) :: weights
       type(rom_basis_t), intent(in) :: basis
       type(rom_lift_t), intent(in) :: lift
     end subroutine rom_streamed_project
     logical function rom_streamed_has_reference(this)
       import :: rom_streamed_reference_closure_t
       class(rom_streamed_reference_closure_t), intent(in) :: this
     end function rom_streamed_has_reference
     logical function rom_streamed_is_ready(this)
       import :: rom_streamed_reference_closure_t
       class(rom_streamed_reference_closure_t), intent(in) :: this
     end function rom_streamed_is_ready
     logical function rom_streamed_full_stress(this)
       import :: rom_streamed_reference_closure_t
       class(rom_streamed_reference_closure_t), intent(in) :: this
     end function rom_streamed_full_stress
  end interface

contains

  subroutine rom_closure_no_reference_fit(this, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, quadratic, initial_state, &
       dt, n_steps, time_offset, outer_id, export_reference, is_root)
    class(rom_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_offset
    integer, intent(in) :: n_steps, outer_id
    logical, intent(in) :: export_reference, is_root
  end subroutine rom_closure_no_reference_fit

  subroutine rom_closure_no_calibration(this, simulation, basis, weights, lift, &
       mass, trial_mass, constant, linear, implicit_linear, molecular, quadratic, &
       initial_state, dt, n_steps, time_start, time_end, fit_start, fit_end, &
       output_directory, is_root)
    class(rom_closure_t), intent(inout) :: this
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(inout) :: weights
    type(rom_lift_t), intent(inout) :: lift
    type(matrix_t), intent(in) :: mass, trial_mass, linear, implicit_linear
    type(matrix_t), intent(in) :: molecular, quadratic(:)
    type(vector_t), intent(in) :: constant, initial_state
    real(kind=rp), intent(in) :: dt, time_start, time_end, fit_start, fit_end
    integer, intent(in) :: n_steps
    character(len=*), intent(in) :: output_directory
    logical, intent(in) :: is_root
  end subroutine rom_closure_no_calibration
  !> Optional component-owned diagnostics for generic output. A closure with
  !! no calibration or runtime diagnostics needs no boilerplate override.
  integer function rom_closure_diagnostic_size(this)
    class(rom_closure_t), intent(in) :: this
    rom_closure_diagnostic_size = 0
  end function rom_closure_diagnostic_size

  subroutine rom_closure_diagnostic_headers(this, headers)
    class(rom_closure_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
  end subroutine rom_closure_diagnostic_headers

  subroutine rom_closure_diagnostic_values(this, values)
    class(rom_closure_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
  end subroutine rom_closure_diagnostic_values

  subroutine rom_closure_capabilities_merge(this, item)
    class(rom_closure_capabilities_t), intent(inout) :: this
    type(rom_closure_capabilities_t), intent(in) :: item
    this%fits_reference_trajectory = this%fits_reference_trajectory .or. &
         item%fits_reference_trajectory
    this%frozen_between_candidates = this%frozen_between_candidates .or. &
         item%frozen_between_candidates
    this%explicit_residual = this%explicit_residual .or. item%explicit_residual
    this%implicit_step_matrix = this%implicit_step_matrix .or. item%implicit_step_matrix
    this%lift_or_constant = this%lift_or_constant .or. item%lift_or_constant
    this%auxiliary_state = this%auxiliary_state .or. item%auxiliary_state
    this%time_varying_reference = this%time_varying_reference .or. &
         item%time_varying_reference
    this%objective_contribution = this%objective_contribution .or. &
         item%objective_contribution
    this%molecular_diffusion_correction = &
         this%molecular_diffusion_correction .or. &
         item%molecular_diffusion_correction
    this%exact_discrete_adjoint = this%exact_discrete_adjoint .and. &
         item%exact_discrete_adjoint
    this%projected_adjoint = this%projected_adjoint .and. item%projected_adjoint
    this%adaptive_basis_transform = this%adaptive_basis_transform .or. &
         item%adaptive_basis_transform
    this%overintegrated_quadrature = this%overintegrated_quadrature .or. &
         item%overintegrated_quadrature
    this%streamed_recovery = this%streamed_recovery .or. item%streamed_recovery
    this%diagnostic_fit_only = this%diagnostic_fit_only .or. item%diagnostic_fit_only
  end subroutine rom_closure_capabilities_merge

end module rom_closure_contract
