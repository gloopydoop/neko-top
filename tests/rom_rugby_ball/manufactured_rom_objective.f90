module manufactured_rom_objective
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_objective_list, only: rom_objective_t
  use objective, only: objective_rom_definition_t
  use rom_objectives, only: rom_objective_values_t
  use rom_operators, only: rom_operators_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_closure_contract, only: rom_objective_contribution_closure_t
  implicit none
  private
  public :: manufactured_objective_t

  type, extends(rom_objective_t) :: manufactured_objective_t
     real(kind=rp) :: scale = 1.0_rp
   contains
     procedure :: kind => manufactured_kind
     procedure :: initialize => manufactured_initialize
     procedure :: get_weight => manufactured_weight
     procedure :: assemble_operators => manufactured_assemble
     procedure :: evaluate_trajectory => manufactured_evaluate
     procedure :: accumulate_direct_density => manufactured_direct
     procedure :: accumulate_basis_cotangent => manufactured_basis
  end type manufactured_objective_t

contains

  subroutine manufactured_assemble(this, operators, basis, weights, lift, &
       viscosity, constrained_enriched)
    class(manufactured_objective_t), intent(inout) :: this
    type(rom_operators_t), intent(inout) :: operators
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: viscosity
    logical, intent(in) :: constrained_enriched
  end subroutine manufactured_assemble

  subroutine manufactured_initialize(this, definition)
    class(manufactured_objective_t), intent(inout) :: this
    type(objective_rom_definition_t), intent(in) :: definition
    call this%initialize_identity(definition)
  end subroutine manufactured_initialize

  function manufactured_kind(this) result(kind)
    class(manufactured_objective_t), intent(in) :: this
    character(len=32) :: kind
    kind = 'manufactured_test'
  end function manufactured_kind

  real(kind=rp) function manufactured_weight(this)
    class(manufactured_objective_t), intent(in) :: this
    manufactured_weight = this%scale
  end function manufactured_weight

  subroutine manufactured_evaluate(this, states, time_start, time_end, dt, &
       n_steps, eddy_viscosity, enriched, running_gradient, terminal_gradient, &
       enriched_running_gradient, enriched_terminal_gradient, cost_sum_a, &
       cost_sum_aa, values)
    class(manufactured_objective_t), intent(inout) :: this
    type(matrix_t), intent(in) :: states
    real(kind=rp), intent(in) :: time_start, time_end, dt
    integer, intent(in) :: n_steps
    class(rom_objective_contribution_closure_t), optional, intent(in) :: eddy_viscosity
    logical, intent(in) :: enriched
    type(matrix_t), intent(inout) :: running_gradient, enriched_running_gradient
    type(vector_t), intent(inout) :: terminal_gradient, enriched_terminal_gradient
    type(vector_t), intent(inout) :: cost_sum_a
    type(matrix_t), intent(inout) :: cost_sum_aa
    type(rom_objective_values_t), intent(out) :: values
    real(kind=rp) :: raw_value
    raw_value = sum(states%x)
    call values%reset()
    values%objective = this%scale*raw_value
    values%cost_total = raw_value
    call values%add('manufactured_test',raw_value)
  end subroutine manufactured_evaluate

  subroutine manufactured_direct(this, basis, lift, cost_total, cost_sum_a, &
       cost_sum_aa, density)
    class(manufactured_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    real(kind=rp), intent(in) :: cost_total
    type(vector_t), intent(in) :: cost_sum_a
    type(matrix_t), intent(in) :: cost_sum_aa
    type(vector_t), intent(inout) :: density
  end subroutine manufactured_direct

  subroutine manufactured_basis(this, basis, lift, chi, mode_value, &
       mode_gradient, product, product_two)
    class(manufactured_objective_t), intent(in) :: this
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(vector_t), intent(in) :: chi
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product, product_two
  end subroutine manufactured_basis

end module manufactured_rom_objective
