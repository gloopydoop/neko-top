program urans_window_stats_diagnostic
  ! Drive the production URANS_POD state recovery with prescribed pointwise
  ! samples. This exercises the real field_t Welford accumulator and ADIOS
  ! payload without advancing the flow solver or entering the optimizer.
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use fluid_pnpn, only: fluid_pnpn_t
  use field, only: field_t
  use num_types, only: rp
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: HOST_TO_DEVICE, device_memcpy
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(json_file) :: parameters
  type(fluid_pnpn_t), pointer :: fluid
  type(field_t), pointer :: scalar
  real(kind=rp), parameter :: high_base(4) = &
       [1.0e4_rp, -2.0e4_rp, 3.0e4_rp, -4.0e4_rp]
  real(kind=rp), parameter :: moderate_base(4) = &
       [10.0_rp, 4.0_rp, -2.0_rp, 7.0_rp]
  real(kind=rp), parameter :: constant_base(4) = &
       [6.0_rp, -3.0_rp, 2.0_rp, 11.0_rp]
  real(kind=rp), parameter :: initial_bases(4,3) = reshape([ &
       101.0_rp, 202.0_rp, 303.0_rp, 404.0_rp, &
       111.0_rp, 212.0_rp, 313.0_rp, 414.0_rp, &
       121.0_rp, 222.0_rp, 323.0_rp, 424.0_rp], [4,3])
  real(kind=rp), parameter :: high_delta(4,3) = reshape([ &
       -0.5_rp, -0.5_rp, -0.25_rp, -0.5_rp, &
        0.0_rp,  0.0_rp,  0.0_rp,  0.0_rp, &
        0.5_rp,  0.5_rp,  0.25_rp, 0.5_rp], [4,3])
  real(kind=rp), parameter :: moderate_delta(4,3) = reshape([ &
       -2.0_rp, 1.0_rp, 0.0_rp, -1.0_rp, &
        0.0_rp, -2.0_rp, 1.0_rp, 2.0_rp, &
        2.0_rp, 1.0_rp, -1.0_rp, -1.0_rp], [4,3])
  real(kind=rp) :: base(4), delta(4)
  integer :: i, j
  character(len=1024) :: case_file

  if (command_argument_count() /= 1) &
       call neko_error('Usage: urans_window_stats_diagnostic CASE')
  call get_command_argument(1, case_file)

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)

  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('URANS window diagnostic requires Pn/Pn fluid')
  end select

  nullify(scalar)
  if (allocated(simulation%neko_case%scalars)) then
     if (size(simulation%neko_case%scalars%scalar_fields) /= 1) &
          call neko_error('Diagnostic supports zero or one scalar')
     scalar => simulation%neko_case%scalars%scalar_fields(1)%scalar%s
  end if

  call set_initial(1)
  call simulation%state_recover%capture_initial()

  do i = 1, 9
     j = mod(i - 1, 3) + 1
     if (i <= 3) then
        base = high_base
        delta = high_delta(:,j)
        fluid%u%x = base(1) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(1) + &
             0.4_rp * (fluid%u%dof%x%x - 0.5_rp)
        fluid%v%x = base(2) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(2) - &
             0.3_rp * (fluid%u%dof%x%x - 0.5_rp)
        fluid%w%x = base(3) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(3) + &
             0.2_rp * (fluid%u%dof%x%x - 0.5_rp)
        if (associated(scalar)) then
           scalar%x = base(4) + (1.0_rp + 0.2_rp * &
                (fluid%u%dof%x%x - 0.5_rp)) * delta(4) + &
                0.5_rp * (fluid%u%dof%x%x - 0.5_rp)
        end if
     else if (i <= 6) then
        base = moderate_base
        delta = moderate_delta(:,j)
        fluid%u%x = base(1) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(1) + &
             0.4_rp * (fluid%u%dof%x%x - 0.5_rp)
        fluid%v%x = base(2) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(2) - &
             0.3_rp * (fluid%u%dof%x%x - 0.5_rp)
        fluid%w%x = base(3) + (1.0_rp + 0.2_rp * &
             (fluid%u%dof%x%x - 0.5_rp)) * delta(3) + &
             0.2_rp * (fluid%u%dof%x%x - 0.5_rp)
        if (associated(scalar)) then
           scalar%x = base(4) + (1.0_rp + 0.2_rp * &
                (fluid%u%dof%x%x - 0.5_rp)) * delta(4) + &
                0.5_rp * (fluid%u%dof%x%x - 0.5_rp)
        end if
     else
        ! A third exactly constant window tests population zero variance.
        fluid%u%x = constant_base(1)
        fluid%v%x = constant_base(2)
        fluid%w%x = constant_base(3)
        if (associated(scalar)) scalar%x = constant_base(4)
     end if
     call sync_field(fluid%u)
     call sync_field(fluid%v)
     call sync_field(fluid%w)
     if (associated(scalar)) then
        call sync_field(scalar)
     end if

     ! The production callback is invoked after a timestep. Supply its exact
     ! right-end sample time, including a nonzero physical start time.
     simulation%neko_case%time%t = &
          simulation%neko_case%time%start_time + &
          real(i, rp) * simulation%neko_case%time%dt
     call simulation%state_recover%save()
     if (i == 3 .or. i == 6) then
        ! Model the state-recovery reset between consecutive outer references;
        ! the second window must not inherit the first window's moments.
        call simulation%state_recover%reset()
        call set_initial(i / 3 + 1)
        call simulation%state_recover%capture_initial()
     end if
  end do

  call simulation%free()
  call neko_finalize()

contains

  subroutine set_initial(k)
    integer, intent(in) :: k
    fluid%u%x = initial_bases(1,k)
    fluid%v%x = initial_bases(2,k)
    fluid%w%x = initial_bases(3,k)
    if (associated(scalar)) scalar%x = initial_bases(4,k)
    call sync_field(fluid%u)
    call sync_field(fluid%v)
    call sync_field(fluid%w)
    if (associated(scalar)) call sync_field(scalar)
  end subroutine set_initial

  subroutine sync_field(f)
    type(field_t), intent(inout) :: f
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(f%x, f%x_d, f%size(), HOST_TO_DEVICE, sync=.true.)
    end if
  end subroutine sync_field

end program urans_window_stats_diagnostic
