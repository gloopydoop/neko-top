!> Verify equal trial/test spaces share GL staging while independent spaces do not.
program rom_overintegration_ownership_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use vector, only: vector_t
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use rom_overintegration, only: rom_overintegration_t
  use num_types, only: rp
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(json_file) :: parameters
  type(rom_overintegration_t) :: shared, independent
  type(vector_t) :: modes(3,2), test_modes(3,2), lift(3)
  type(vector_t) :: scalars(2), test_scalars(2), scalar_lift
  integer :: argc, n, i, c
  integer :: lxd
  logical :: found
  character(len=1024) :: case_file

  argc = command_argument_count()
  if (argc /= 1) call neko_error( &
       'Usage: ROM_rugby_ball_overintegration_ownership_diagnostic CASE')
  call get_command_argument(1,case_file)
  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call parameters%update('unsteady',.false.,found)
  if (.not. found) call neko_error('Could not disable unsteady execution')
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)

  select type (fluid => simulation%fluid)
  type is (fluid_pnpn_t)
     n = fluid%u%dof%size()
     ! The CASE uses polynomial order five: ROM uses ceil(3*(p+1)/2)
     ! Gauss-Legendre points, matching rom_problem%dealias_gl_order.
     lxd = 9
     do i = 1,2
        do c = 1,3
           call modes(c,i)%init(n)
           call test_modes(c,i)%init(n)
           modes(c,i)%x = real(c+i,rp)
           test_modes(c,i)%x = modes(c,i)%x
        end do
        call scalars(i)%init(n)
        call test_scalars(i)%init(n)
        scalars(i)%x = real(i,rp)
        test_scalars(i)%x = scalars(i)%x
     end do
     do c = 1,3
        call lift(c)%init(n)
        lift(c)%x = 0.0_rp
     end do
     call scalar_lift%init(n)
     scalar_lift%x = 0.0_rp

     call shared%init(fluid%c_Xh,lxd,modes,test_modes,lift, &
          scalar_modes=scalars,test_scalar_modes=test_scalars, &
          scalar_lift=scalar_lift,shared_trial_test_modes=.true.)
     if (.not. associated(shared%velocity_modes,shared%test_velocity_modes) .or. &
          .not. associated(shared%velocity_gradients,shared%test_velocity_gradients) .or. &
          .not. associated(shared%scalar_modes,shared%test_scalar_modes) .or. &
          .not. associated(shared%scalar_gradients,shared%test_scalar_gradients)) &
          call neko_error('identical ROM trial/test GL representations were not shared')
     call shared%free()

     test_modes(1,1)%x = test_modes(1,1)%x+1.0_rp
     test_scalars(1)%x = test_scalars(1)%x+1.0_rp
     call independent%init(fluid%c_Xh,lxd,modes,test_modes,lift, &
          scalar_modes=scalars,test_scalar_modes=test_scalars, &
          scalar_lift=scalar_lift,shared_trial_test_modes=.false.)
     if (associated(independent%velocity_modes,independent%test_velocity_modes) .or. &
          associated(independent%velocity_gradients,independent%test_velocity_gradients) .or. &
          associated(independent%scalar_modes,independent%test_scalar_modes) .or. &
          associated(independent%scalar_gradients,independent%test_scalar_gradients)) &
          call neko_error('independent ROM trial/test GL representations were aliased')
     call independent%free()
  class default
     call neko_error('overintegration ownership diagnostic requires a Pn/Pn fluid')
  end select

  do i = 1,2
     do c = 1,3
        call modes(c,i)%free()
        call test_modes(c,i)%free()
     end do
     call scalars(i)%free()
     call test_scalars(i)%free()
  end do
  do c = 1,3
     call lift(c)%free()
  end do
  call scalar_lift%free()
  call simulation%free()
  call neko_finalize()
  write(*,'(A)') 'ROM_OVERINTEGRATION_OWNERSHIP_PASSED'
end program rom_overintegration_ownership_diagnostic
