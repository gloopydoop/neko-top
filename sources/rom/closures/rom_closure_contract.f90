!> Shared capability and compatibility contracts for ROM closures.
module rom_closure_contract
  use num_types, only: rp
  use matrix, only: matrix_t
  implicit none
  private

  !> Common fixed-linear contribution contract for closures represented by
  !! the ROM model's explicit residual and BDF1 implicit operator.  The two
  !! output blocks are also the state-derivative blocks consumed by the model
  !! and exact adjoint. Auxiliary-state and time-varying closures keep their
  !! additional, mathematically specific operations in their concrete owner.
  type, abstract, public :: rom_linear_operator_closure_t
   contains
     procedure(rom_closure_operator_contribution), deferred, public :: &
          add_operator_contribution
  end type rom_linear_operator_closure_t

  abstract interface
     subroutine rom_closure_operator_contribution(this, molecular, &
          explicit_linear, implicit_linear)
       import :: rom_linear_operator_closure_t, matrix_t
       class(rom_linear_operator_closure_t), intent(in) :: this
       type(matrix_t), intent(in) :: molecular
       type(matrix_t), intent(inout) :: explicit_linear, implicit_linear
     end subroutine rom_closure_operator_contribution
  end interface

  type, public :: rom_closure_capabilities_t
     logical :: fits_reference_trajectory = .false.
     logical :: frozen_between_candidates = .false.
     logical :: explicit_residual = .false.
     logical :: implicit_step_matrix = .false.
     logical :: lift_or_constant = .false.
     logical :: auxiliary_state = .false.
     logical :: time_varying_reference = .false.
     logical :: objective_contribution = .false.
     logical :: exact_discrete_adjoint = .false.
     logical :: projected_adjoint = .false.
     logical :: adaptive_basis_transform = .false.
     logical :: overintegrated_quadrature = .false.
     logical :: streamed_recovery = .false.
     logical :: diagnostic_fit_only = .false.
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
     logical :: diagnostic_audit = .false.
     logical :: spatial_closure_enabled = .false.
     logical :: urans_closure_enabled = .false.
     integer :: history_outer_iterations = 1
     integer :: inner_iterations = 1
     integer :: basis_forward_modes = 0
     real(kind=rp) :: eddy_viscosity_ratio = 0.0_rp
  end type rom_closure_compatibility_t

  public :: rom_combine_closure_capabilities
contains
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

  !> Combine only active closure declarations. Contribution support is a union;
  !! adjoint support is an intersection. With no active closure, both adjoint
  !! paths remain available to the closure-free model.
  function rom_combine_closure_capabilities(items, active) result(combined)
    type(rom_closure_capabilities_t), intent(in) :: items(:)
    logical, intent(in) :: active(:)
    type(rom_closure_capabilities_t) :: combined
    integer :: i

    if (size(items) /= size(active)) &
         error stop 'ROM closure capability selection has inconsistent shape'
    combined = rom_closure_capabilities_t()
    combined%exact_discrete_adjoint = .true.
    combined%projected_adjoint = .true.
    do i = 1, size(items)
       if (active(i)) call combined%merge(items(i))
    end do
  end function rom_combine_closure_capabilities

end module rom_closure_contract
