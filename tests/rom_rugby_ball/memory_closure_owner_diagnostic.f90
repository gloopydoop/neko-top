!> Verify the owned memory fit recovers a known temporal defect map.
program rom_memory_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use matrix, only: matrix_t
  use rom_closures, only: rom_memory_closure_t
  use utils, only: neko_error
  implicit none

  type(rom_memory_closure_t) :: closure
  type(rom_memory_closure_t) :: linear_closure
  type(matrix_t) :: quadratic(1)
  real(kind=rp) :: mass(1,1), constant(1), linear(1,1), implicit_linear(1,1)
  real(kind=rp) :: initial(1), times(5), reference(1,5)
  integer :: indices(1)
  real(kind=rp), parameter :: tolerance = 1.0e-12_rp

  call neko_init()
  call quadratic(1)%init(1,1)
  quadratic(1)%x = 0.0_rp
  mass = 1.0_rp
  constant = 0.0_rp
  linear = 0.0_rp
  implicit_linear = 0.0_rp
  initial = 1.0_rp
  times = [0.0_rp,1.0_rp,2.0_rp,3.0_rp,4.0_rp]
  reference(1,:) = [1.0_rp,2.0_rp,4.0_rp,8.0_rp,16.0_rp]
  indices = [1]
  closure%use_history = .true.
  closure%tau = 1.0_rp
  closure%relative_ridge = 0.0_rp
  call closure%fit(mass,constant,linear,implicit_linear,quadratic,initial, &
       1.0_rp,4,times,reference,indices)

  if (.not. allocated(closure%explicit_operator) .or. &
       .not. allocated(closure%history_operator) .or. &
       .not. allocated(closure%target) .or. &
       maxval(abs(closure%explicit_operator-1.0_rp)) > tolerance .or. &
       maxval(abs(closure%history_operator)) > tolerance .or. &
       maxval(abs(closure%predicted-closure%target)) > tolerance .or. &
       closure%relative_error > tolerance) &
       call neko_error('owned temporal closure did not reproduce its defect map')

  call closure%clear_fit_data()
  if (allocated(closure%target) .or. .not. allocated(closure%explicit_operator)) &
       call neko_error('memory closure diagnostic storage lifecycle is inconsistent')
  call closure%free()
  linear_closure%use_history = .false.
  linear_closure%relative_ridge = 0.0_rp
  call linear_closure%fit(mass,constant,linear,implicit_linear,quadratic,initial, &
       1.0_rp,4,times,reference,indices)
  if (maxval(abs(linear_closure%explicit_operator-1.0_rp)) > tolerance .or. &
       maxval(abs(linear_closure%history_operator)) > tolerance .or. &
       maxval(abs(linear_closure%predicted-linear_closure%target)) > tolerance) &
       call neko_error('owned temporal-only closure changed the fitted defect map')
  call linear_closure%free()
  call quadratic(1)%free()
  call neko_finalize()
  write(*,'(A)') 'MEMORY_CLOSURE_OWNER_PASSED'
end program rom_memory_closure_owner_diagnostic
