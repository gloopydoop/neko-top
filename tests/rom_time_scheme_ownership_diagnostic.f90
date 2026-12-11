program rom_time_scheme_ownership_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, i8
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t
  use rom_time_scheme, only: rom_bdf1_integrator_t, rom_trajectory_t
  implicit none

  integer, parameter :: n = 2
  type(rom_model_t) :: model
  type(rom_bdf1_integrator_t) :: integrator
  type(rom_trajectory_t) :: trajectory
  type(matrix_t) :: mass, linear, implicit_linear
  type(matrix_t) :: quadratic(n)
  type(vector_t) :: constant, initial
  integer(i8) :: first_revision
  real(kind=rp) :: first_dt, second_dt, state_error, expected(n)
  integer :: k

  first_dt = 0.1_rp
  second_dt = 0.2_rp
  call neko_init()
  call mass%init(n,n); call linear%init(n,n); call implicit_linear%init(n,n)
  call constant%init(n); call initial%init(n)
  do k = 1, n
     call quadratic(k)%init(n,n)
     quadratic(k)%x = 0.0_rp
  end do
  mass%x = 0.0_rp
  mass%x(1,1) = 2.0_rp; mass%x(2,2) = 3.0_rp
  linear%x = 0.0_rp
  implicit_linear%x = 0.0_rp
  implicit_linear%x(1,1) = -0.5_rp
  implicit_linear%x(2,2) = -0.25_rp
  constant%x = 0.0_rp
  initial%x = [0.2_rp, -0.15_rp]

  call model%init(mass, constant, linear, quadratic, implicit_linear)
  first_revision = model%revision
  call integrator%prepare(model, first_dt)
  if (.not. integrator%factor_cache%valid) error stop 'BDF1 factor was not prepared'
  if (integrator%factor_cache%model_revision /= first_revision .or. &
       integrator%factor_cache%factor_dt /= first_dt) &
       error stop 'BDF1 factor key does not match model generation and dt'

  call integrator%prepare(model, second_dt)
  if (integrator%factor_cache%factor_dt /= second_dt .or. &
       integrator%factor_cache%model_revision /= first_revision) &
       error stop 'BDF1 factor was not refreshed for changed dt'

  call trajectory%init(n, 3, model%revision, 17_i8, 2.5_rp, first_dt, &
       basis_storage_revision=31_i8)
  if (.not. trajectory%is_current(model%revision, 17_i8, 31_i8)) &
       error stop 'fresh ROM trajectory revision was rejected'
  if (trajectory%is_current(model%revision, 18_i8, 31_i8)) &
       error stop 'stale ROM basis revision was accepted'
  if (trajectory%is_current(model%revision, 17_i8, 32_i8)) &
       error stop 'stale ROM basis-storage revision was accepted'

  call trajectory%free()
  call trajectory%init(n, 1, model%revision, 17_i8, 2.5_rp, first_dt, &
       basis_storage_revision=31_i8)
  call integrator%forward(model, initial, first_dt, trajectory, &
       basis_revision=17_i8, basis_storage_revision=31_i8)
  expected(1) = mass%x(1,1)*initial%x(1) / &
       (mass%x(1,1)-first_dt*implicit_linear%x(1,1))
  expected(2) = mass%x(2,2)*initial%x(2) / &
       (mass%x(2,2)-first_dt*implicit_linear%x(2,2))
  state_error = maxval(abs(trajectory%states%x(:,2)-expected))
  if (state_error > 2.0e-14_rp) error stop 'BDF1 trajectory changed for first dt'

  call trajectory%free()
  call trajectory%init(n, 1, model%revision, 17_i8, 2.5_rp, second_dt, &
       basis_storage_revision=31_i8)
  call integrator%forward(model, initial, second_dt, trajectory, &
       basis_revision=17_i8, basis_storage_revision=31_i8)
  expected(1) = mass%x(1,1)*initial%x(1) / &
       (mass%x(1,1)-second_dt*implicit_linear%x(1,1))
  expected(2) = mass%x(2,2)*initial%x(2) / &
       (mass%x(2,2)-second_dt*implicit_linear%x(2,2))
  state_error = maxval(abs(trajectory%states%x(:,2)-expected))
  if (state_error > 2.0e-14_rp .or. &
       integrator%factor_cache%factor_dt /= second_dt) &
       error stop 'repeated BDF1 call reused factors across changed dt'

  implicit_linear%x(1,1) = -0.75_rp
  call model%init(mass, constant, linear, quadratic, implicit_linear)
  if (model%revision == first_revision) error stop 'model generation did not advance'
  if (trajectory%is_current(model%revision, 17_i8, 31_i8)) &
       error stop 'trajectory from stale model generation was accepted'
  call integrator%prepare(model, second_dt)
  if (integrator%factor_cache%model_revision /= model%revision) &
       error stop 'BDF1 factor was reused across model generations'
  if (integrator%factor_cache%lu%x(1,1) == 2.0_rp + second_dt*0.5_rp) &
       error stop 'BDF1 factor retained prior model operator data'

  write(*,'(A)') 'rom_time_scheme_ownership_diagnostic: PASS'
  call trajectory%free(); call integrator%free(); call model%free()
  call mass%free(); call linear%free(); call implicit_linear%free()
  call constant%free(); call initial%free()
  do k = 1, n
     call quadratic(k)%free()
  end do
  call neko_finalize()
end program rom_time_scheme_ownership_diagnostic
