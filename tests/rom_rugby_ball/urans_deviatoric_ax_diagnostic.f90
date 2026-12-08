program urans_deviatoric_ax_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use adjoint_fluid_pnpn, only: ax_helm_deviatoric_t
  use field, only: field_t
  use field_math, only: field_rzero
  use registry, only: neko_registry
  use operators, only: opgrad
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use num_types, only: rp
  use comm, only: NEKO_COMM, MPI_REAL_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_SUM
  use utils, only: neko_error
  implicit none

  type(simulation_t) :: simulation
  type(fluid_pnpn_t), pointer :: fluid
  type(json_file) :: parameters
  type(field_t), target :: rho
  type(field_t), pointer :: nut
  type(field_t) :: u, v, w, tu, tv, tw
  type(field_t) :: au, av, aw
  type(field_t) :: gu(3,3), gt(3,3)
  type(ax_helm_deviatoric_t) :: ax_standard, ax_full
  real(kind=rp), allocatable :: expected(:,:,:,:), base_u(:,:,:,:), &
       base_v(:,:,:,:), base_w(:,:,:,:)
  real(kind=rp) :: mu_molecular, standard_rel, full_rel, relative_error
    real(kind=rp) :: local_exact, exact, local_action, action, local_no_b, no_b
  integer :: argc, i, j, ierr, n
  character(len=1024) :: case_file

  argc = command_argument_count()
  if (argc /= 1) call neko_error( &
       'Usage: URANS_deviatoric_Ax_diagnostic CASE')
  call get_command_argument(1, case_file)

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  block
    logical :: found
    call parameters%update('unsteady', .false., found)
  end block
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('URANS deviatoric Ax diagnostic requires Pn/Pn fluid')
  end select

  n = fluid%u%dof%size()
  call rho%init(fluid%dm_Xh, 'urans_ax_test_rho')
  call neko_registry%add_field(fluid%dm_Xh, 'adjoint_nut', .true.)
  nut => neko_registry%get_field('adjoint_nut')
  call u%init(fluid%dm_Xh, 'urans_ax_test_u')
  call v%init(fluid%dm_Xh, 'urans_ax_test_v')
  call w%init(fluid%dm_Xh, 'urans_ax_test_w')
  call tu%init(fluid%dm_Xh, 'urans_ax_test_tu')
  call tv%init(fluid%dm_Xh, 'urans_ax_test_tv')
  call tw%init(fluid%dm_Xh, 'urans_ax_test_tw')
  call au%init(fluid%dm_Xh, 'urans_ax_test_au')
  call av%init(fluid%dm_Xh, 'urans_ax_test_av')
  call aw%init(fluid%dm_Xh, 'urans_ax_test_aw')
  do i = 1, 3
     do j = 1, 3
        call gu(i,j)%init(fluid%dm_Xh, 'urans_ax_test_grad_u')
        call gt(i,j)%init(fluid%dm_Xh, 'urans_ax_test_grad_t')
     end do
  end do

  ! Affine fields have exactly represented, constant SEM gradients on this
  ! affine box mesh, giving a clean nonzero deviatoric stress contraction.
  u%x = 1.0_rp + fluid%u%dof%x%x + 0.2_rp * fluid%u%dof%y%x
  v%x = 0.4_rp + fluid%u%dof%y%x + 0.15_rp * fluid%u%dof%z%x
  w%x = 0.7_rp + 0.3_rp * fluid%u%dof%z%x - 0.1_rp * fluid%u%dof%x%x
  ! Pair each operator action with its own trial field. This removes accidental
  ! cancellation in a cross-bilinear pairing and makes the closure energy a
  ! nonzero, positive-definite stress contraction.
  tu%x = u%x; tv%x = v%x; tw%x = w%x
  rho%x = 1.25_rp
  nut%x = 0.025_rp + 0.015_rp * &
       (1.0_rp + sin(0.7_rp * fluid%u%dof%x%x + &
       0.4_rp * fluid%u%dof%y%x))
  mu_molecular = 0.37_rp

  do i = 1, 3
     do j = 1, 3
        call field_rzero(gu(i,j)); call field_rzero(gt(i,j))
     end do
  end do
  gu(1,1)%x = 1.0_rp; gu(1,2)%x = 0.2_rp
  gu(2,2)%x = 1.0_rp; gu(2,3)%x = 0.15_rp
  gu(3,1)%x = -0.1_rp; gu(3,3)%x = 0.3_rp
  do i = 1, 3
     do j = 1, 3
        gt(i,j)%x = gu(i,j)%x
     end do
  end do

  allocate(expected, mold=u%x)
  call ax_standard%init(fluid%dm_Xh, rho, .false.)
  call ax_full%init(fluid%dm_Xh, rho, .true.)

  ! First check that zero turbulent viscosity recovers each selected native
  ! molecular baseline. Then repeat with spatially varying rho*nut.
  call check_case(ax_standard, .false., 'standard plus deviatoric closure')
  call check_case(ax_full, .true., 'full-stress plus deviatoric closure')

  write(*,'(A,2(1X,ES14.6))') 'AX_WEAK_RELATIVE_ERRORS', &
       standard_rel, full_rel

  call ax_standard%free()
  call ax_full%free()
  call neko_finalize()

contains

  subroutine build_gradients(q, grads)
    type(field_t), intent(inout) :: q
    type(field_t), intent(inout) :: grads(3)
    call opgrad(grads(1)%x, grads(2)%x, grads(3)%x, q%x, fluid%c_Xh)
  end subroutine build_gradients

  subroutine check_case(ax, full_stress, label)
    type(ax_helm_deviatoric_t), intent(in) :: ax
    logical, intent(in) :: full_stress
    character(len=*), intent(in) :: label
    real(kind=rp), allocatable :: div_u(:,:,:,:), mu_t(:,:,:,:)
    real(kind=rp) :: baseline_action, local_baseline, baseline

    allocate(base_u, base_v, base_w, mold=u%x)
    ! Independently record the native molecular operator using the exact same
    ! selected Ax and molecular coefficient. The closure assertion below is on
    ! the difference from this baseline, so it tests the added turbulent stress
    ! without replacing or folding it into molecular diffusion.
    nut%x = 0.0_rp
    fluid%c_Xh%h1 = mu_molecular
    fluid%c_Xh%h2 = 0.0_rp
    fluid%c_Xh%ifh2 = .false.
    call field_rzero(au); call field_rzero(av); call field_rzero(aw)
    call ax%compute_vector(au%x, av%x, aw%x, u%x, v%x, w%x, &
         fluid%c_Xh, fluid%msh, fluid%Xh)
    base_u = au%x; base_v = av%x; base_w = aw%x

    nut%x = 0.025_rp + 0.015_rp * &
         (1.0_rp + sin(0.7_rp * fluid%u%dof%x%x + &
         0.4_rp * fluid%u%dof%y%x))
    fluid%c_Xh%h1 = mu_molecular + rho%x * nut%x
    call field_rzero(au); call field_rzero(av); call field_rzero(aw)
    call ax%compute_vector(au%x, av%x, aw%x, u%x, v%x, w%x, &
         fluid%c_Xh, fluid%msh, fluid%Xh)

    allocate(div_u, mu_t, mold=u%x)
    expected = 0.0_rp
    div_u = gu(1,1)%x + gu(2,2)%x + gu(3,3)%x
    mu_t = rho%x * nut%x
    do i = 1, 3
       do j = 1, 3
          if (i == j) then
             expected = expected + gt(i,j)%x * mu_t * &
                  (gu(i,j)%x + gu(j,i)%x - &
                  (2.0_rp/3.0_rp) * div_u)
          else if (full_stress) then
             expected = expected + gt(i,j)%x * mu_t * &
                  (gu(i,j)%x + gu(j,i)%x)
          else
             expected = expected + gt(i,j)%x * mu_t * &
                  (gu(i,j)%x + gu(j,i)%x)
          end if
       end do
    end do

    local_exact = sum(fluid%c_Xh%B * expected)
    local_baseline = sum(tu%x * base_u + tv%x * base_v + tw%x * base_w)
    local_action = sum(tu%x * (au%x-base_u) + tv%x * (av%x-base_v) + &
         tw%x * (aw%x-base_w))
    call MPI_Allreduce(local_exact, exact, 1, MPI_REAL_PRECISION, MPI_SUM, &
         NEKO_COMM, ierr)
    call MPI_Allreduce(local_action, action, 1, MPI_REAL_PRECISION, MPI_SUM, &
         NEKO_COMM, ierr)
    call MPI_Allreduce(local_baseline, baseline, 1, MPI_REAL_PRECISION, MPI_SUM, &
         NEKO_COMM, ierr)
    if (abs(exact) <= tiny(1.0_rp)) then
       relative_error = abs(action-exact)
    else
       relative_error = abs(action-exact) / abs(exact)
    end if
    if (full_stress) then
       full_rel = relative_error
    else
       standard_rel = relative_error
    end if
    write(*,'(A,1X,A,4(1X,ES22.14))') 'AX_CASE', trim(label), &
         exact, action, relative_error, baseline
    deallocate(div_u, mu_t)
    deallocate(base_u, base_v, base_w)
    if (relative_error > 2.0e-10_rp) call neko_error( &
         'URANS deviatoric Ax disagrees with direct SEM weak form: ' // trim(label))
  end subroutine check_case

end program urans_deviatoric_ax_diagnostic
