program objective_polymorphism_diagnostic
  use num_types, only: rp
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_objective_list, only: rom_objective_list_t, rom_objective_t
  use rom_objectives, only: rom_objective_values_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_eddy_viscosity, only: rom_eddy_viscosity_closure_t
  use manufactured_rom_objective, only: manufactured_objective_t
  use utils, only: neko_error
  implicit none

  type(rom_objective_list_t) :: objectives
  class(rom_objective_t), allocatable :: first, second
  type(rom_eddy_viscosity_closure_t) :: eddy_viscosity
  type(rom_basis_t) :: basis
  type(rom_lift_t) :: lift
  type(vector_t) :: weights, mapped
  type(matrix_t) :: states, running, enriched_running, quadratic
  type(vector_t) :: terminal, enriched_terminal, linear
  type(rom_objective_values_t) :: values, result_values, result_weights
  character(len=80) :: headers(4)
  real(kind=rp) :: log_values(4), objective

  allocate(manufactured_objective_t::first)
  allocate(manufactured_objective_t::second)
  select type (item => first)
  type is (manufactured_objective_t)
     item%scale = 1.0_rp
  end select
  select type (item => second)
  type is (manufactured_objective_t)
     item%scale = 2.5_rp
  end select
  call objectives%append(first)
  call objectives%append(second)
  call objectives%assemble_design_dependent(weights,mapped,basis,lift,.false.)
  if (allocated(first) .or. allocated(second) .or. objectives%size() /= 2) &
       call neko_error('ROM objective list did not take ownership of appended instances')

  call states%init(1,2)
  states%x = reshape([1.25_rp,2.75_rp],[1,2])
  call running%init(1,2)
  call terminal%init(1)
  call enriched_running%init(1,2)
  call enriched_terminal%init(1)
  call linear%init(1)
  call quadratic%init(1,1)
  call objectives%evaluate_trajectory(states,0.0_rp,1.0_rp,0.5_rp,2, &
       eddy_viscosity,.false.,running,terminal,enriched_running, &
       enriched_terminal,linear,quadratic,values)
  if (abs(values%objective-14.0_rp) > 1.0e-14_rp .or. &
       abs(objectives%value(1)-4.0_rp) > 1.0e-14_rp .or. &
       abs(objectives%value(2)-4.0_rp) > 1.0e-14_rp) &
       call neko_error('polymorphic ROM objective evaluation was not dispatched per instance')
  call objectives%evaluate_trajectory(states,0.0_rp,1.0_rp,0.5_rp,2, &
       enriched=.false.,running_gradient=running,terminal_gradient=terminal, &
       enriched_running_gradient=enriched_running, &
       enriched_terminal_gradient=enriched_terminal,cost_sum_a=linear, &
       cost_sum_aa=quadratic,values=values)
  if (abs(values%objective-14.0_rp) > 1.0e-14_rp) &
       call neko_error('ROM objective list required a closure when none was active')
  call objectives%get_log_headers(headers)
  call objectives%get_log_values(log_values)
  if (trim(headers(1)) /= trim(headers(3)) .or. &
       abs(log_values(2)-1.0_rp) > 1.0e-14_rp .or. &
       abs(log_values(4)-2.5_rp) > 1.0e-14_rp) &
       call neko_error('polymorphic ROM objective logging lost per-instance identity')
  call objectives%get_evaluation_result(result_values,result_weights)
  if (abs(result_values%get('manufactured_test')-4.0_rp) > 1.0e-14_rp .or. &
       abs(result_values%get('manufactured_test [2]')-4.0_rp) > 1.0e-14_rp .or. &
       abs(result_weights%get('manufactured_test')-1.0_rp) > 1.0e-14_rp .or. &
       abs(result_weights%get('manufactured_test [2]')-2.5_rp) > 1.0e-14_rp) &
       call neko_error('polymorphic ROM objective summary merged duplicate instances')

  call objectives%free()
  call states%free(); call running%free(); call terminal%free()
  call enriched_running%free(); call enriched_terminal%free()
  call linear%free(); call quadratic%free()
  write(*,'(A)') 'ROM test-only objective polymorphism passed'
end program objective_polymorphism_diagnostic
