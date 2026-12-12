program rom_projection_cotangent_pairing_diagnostic
  !> Probe the primal mass pairing and two local cotangent representations.
  use neko, only: neko_init, neko_finalize
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  use simulation_m, only: simulation_t
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use fluid_pnpn, only: fluid_pnpn_t
  use field, only: field_t
  use field_math, only: field_rzero
  use gather_scatter, only: GS_OP_ADD
  use math, only: col2, glsc2, glsc3
  use num_types, only: rp
  use comm, only: pe_rank
  use utils, only: neko_error
  use rom_basis_projection, only: rom_project_velocity_column, &
       rom_project_velocity_cotangent
  implicit none

  integer, parameter :: n_solves = 4
  type(simulation_t) :: simulation
  type(json_file) :: parameters
  type(fluid_pnpn_t), pointer :: fluid
  type(field_t) :: x_u, x_v, x_w, px_u, px_v, px_w
  type(field_t) :: y_u, y_v, y_w, py_u, py_v, py_w
  type(field_t) :: g_u, g_v, g_w, expected_u, expected_v, expected_w
  character(len=1024) :: case_file, csv_file
  logical :: found, converged(n_solves)
  integer :: iterations(n_solves), argc, n, i, unit
  real(kind=rp) :: weak_residual(n_solves), linear_residual(n_solves)
  real(kind=rp) :: true_relative(n_solves)
  real(kind=rp) :: lhs, rhs, pairing_abs, pairing_rel
  real(kind=rp) :: local_covector_abs, local_covector_rel
  real(kind=rp) :: gs_covector_abs, gs_covector_rel
  real(kind=rp) :: case_abs_tol, case_rel_tol
  real(kind=rp) :: probe_abs_tol, probe_rel_tol
  integer :: case_max_iter, probe_max_iter

  argc = command_argument_count()
  if (argc < 1) call neko_error( &
       'Usage: ROM_rugby_ball_projection_cotangent_pairing_diagnostic CASE [CSV]')
  call get_command_argument(1, case_file)
  if (argc >= 2) then
     call get_command_argument(2, csv_file)
  else
     csv_file = 'projection_cotangent_pairing_diagnostic.csv'
  end if

  call neko_init()
  call neko_top_register_types()
  parameters = json_read_file(trim(case_file))
  call parameters%update('unsteady', .false., found)
  call user_setup(simulation%neko_case%user)
  call simulation%init(parameters)
  select type (fluid_in => simulation%fluid)
  type is (fluid_pnpn_t)
     fluid => fluid_in
  class default
     call neko_error('Projection cotangent diagnostic requires Pn/Pn fluid')
  end select

  n = fluid%u%dof%size()
  call x_u%init(fluid%dm_Xh, 'cotangent_x_u')
  call x_v%init(fluid%dm_Xh, 'cotangent_x_v')
  call x_w%init(fluid%dm_Xh, 'cotangent_x_w')
  call px_u%init(fluid%dm_Xh, 'cotangent_px_u')
  call px_v%init(fluid%dm_Xh, 'cotangent_px_v')
  call px_w%init(fluid%dm_Xh, 'cotangent_px_w')
  call y_u%init(fluid%dm_Xh, 'cotangent_y_u')
  call y_v%init(fluid%dm_Xh, 'cotangent_y_v')
  call y_w%init(fluid%dm_Xh, 'cotangent_y_w')
  call py_u%init(fluid%dm_Xh, 'cotangent_py_u')
  call py_v%init(fluid%dm_Xh, 'cotangent_py_v')
  call py_w%init(fluid%dm_Xh, 'cotangent_py_w')
  call g_u%init(fluid%dm_Xh, 'cotangent_g_u')
  call g_v%init(fluid%dm_Xh, 'cotangent_g_v')
  call g_w%init(fluid%dm_Xh, 'cotangent_g_w')
  call expected_u%init(fluid%dm_Xh, 'cotangent_expected_u')
  call expected_v%init(fluid%dm_Xh, 'cotangent_expected_v')
  call expected_w%init(fluid%dm_Xh, 'cotangent_expected_w')
  call field_rzero(x_w); call field_rzero(y_w)

  do i = 1, n
     x_u%x(i,1,1,1) = 0.3_rp + fluid%u%dof%x%x(i,1,1,1) ** 2
     x_v%x(i,1,1,1) = -0.2_rp + fluid%u%dof%y%x(i,1,1,1)
     y_u%x(i,1,1,1) = 0.4_rp + fluid%u%dof%y%x(i,1,1,1) ** 2
     y_v%x(i,1,1,1) = 0.1_rp + fluid%u%dof%x%x(i,1,1,1)
  end do
  call continuous_vector(x_u, x_v, x_w)
  call continuous_vector(y_u, y_v, y_w)
  call fluid%bcs_vel_projector%apply(x_u%x, x_v%x, x_w%x, n)
  call fluid%bcs_vel_projector%apply(y_u%x, y_v%x, y_w%x, n)

  ! Retain the solver settings produced by the supplied case. The four solve
  ! statuses are reported independently; only the primal pairing is gated.
  case_abs_tol = fluid%ksp_prs%abs_tol
  case_rel_tol = fluid%ksp_prs%rel_tol
  case_max_iter = fluid%ksp_prs%max_iter
  probe_abs_tol = 1.0e-12_rp
  probe_rel_tol = 0.0_rp
  probe_max_iter = 1600
  fluid%ksp_prs%abs_tol = probe_abs_tol
  fluid%ksp_prs%rel_tol = probe_rel_tol
  fluid%ksp_prs%max_iter = probe_max_iter
  call field_copy(px_u, x_u); call field_copy(px_v, x_v); call field_copy(px_w, x_w)
  call rom_project_velocity_column(fluid, px_u, px_v, px_w, weak_residual(1), &
       linear_residual=linear_residual(1), &
       iterations=iterations(1), converged=converged(1), &
       true_relative_residual=true_relative(1))
  call field_copy(py_u, y_u); call field_copy(py_v, y_v); call field_copy(py_w, y_w)
  call rom_project_velocity_column(fluid, py_u, py_v, py_w, weak_residual(2), &
       linear_residual=linear_residual(2), &
       iterations=iterations(2), converged=converged(2), &
       true_relative_residual=true_relative(2))

  lhs = mass_inner(y_u, y_v, y_w, px_u, px_v, px_w)
  rhs = mass_inner(py_u, py_v, py_w, x_u, x_v, x_w)
  pairing_abs = abs(lhs - rhs)
  pairing_rel = pairing_abs / max(abs(lhs), abs(rhs), tiny(1.0_rp))

  ! A Euclidean covector for the B pairing is the local, unassembled B*y.
  call field_copy(g_u, y_u); call field_copy(g_v, y_v); call field_copy(g_w, y_w)
  call col2(g_u%x, fluid%c_Xh%B, n)
  call col2(g_v%x, fluid%c_Xh%B, n)
  call col2(g_w%x, fluid%c_Xh%B, n)
  call rom_project_velocity_cotangent(fluid, g_u, g_v, g_w, weak_residual(3), &
       linear_residual=linear_residual(3), &
       iterations=iterations(3), converged=converged(3), &
       true_relative_residual=true_relative(3))
  call set_expected_mass_covector()
  call euclidean_error(g_u, g_v, g_w, expected_u, expected_v, expected_w, &
       local_covector_abs, local_covector_rel)

  ! Probe the distinct representation that first gathers the local B*y.
  call field_copy(g_u, y_u); call field_copy(g_v, y_v); call field_copy(g_w, y_w)
  call col2(g_u%x, fluid%c_Xh%B, n)
  call col2(g_v%x, fluid%c_Xh%B, n)
  call col2(g_w%x, fluid%c_Xh%B, n)
  call fluid%gs_Xh%op(g_u%x, g_v%x, g_w%x, n, GS_OP_ADD)
  call rom_project_velocity_cotangent(fluid, g_u, g_v, g_w, weak_residual(4), &
       linear_residual=linear_residual(4), &
       iterations=iterations(4), converged=converged(4), &
       true_relative_residual=true_relative(4))
  call euclidean_error(g_u, g_v, g_w, expected_u, expected_v, expected_w, &
       gs_covector_abs, gs_covector_rel)
  fluid%ksp_prs%abs_tol = case_abs_tol
  fluid%ksp_prs%rel_tol = case_rel_tol
  fluid%ksp_prs%max_iter = case_max_iter

  if (pe_rank == 0) then
     open(newunit=unit, file=trim(csv_file), status='replace', action='write')
     write(unit, '(A)') 'pair_lhs_B,pair_rhs_B,pair_abs_error,pair_relative_error,' // &
          'local_B_y_cotangent_abs,local_B_y_cotangent_relative,' // &
          'GS_add_B_y_cotangent_abs,GS_add_B_y_cotangent_relative,' // &
          'case_abs_tol,case_rel_tol,case_max_iter,' // &
          'probe_abs_tol,probe_rel_tol,probe_max_iter,' // &
          'Px_converged,Px_iterations,Px_weak_residual,Px_linear_residual,Px_true_relative,' // &
          'Py_converged,Py_iterations,Py_weak_residual,Py_linear_residual,Py_true_relative,' // &
          'local_cot_converged,local_cot_iterations,local_cot_weak_residual,local_cot_linear_residual,local_cot_true_relative,' // &
          'GS_cot_converged,GS_cot_iterations,GS_cot_weak_residual,GS_cot_linear_residual,GS_cot_true_relative'
     write(unit, '(8(ES24.16,","),ES24.16,",",ES24.16,",",I0,",",'// &
          'ES24.16,",",ES24.16,",",I0,",",'// &
          'L1,",",I0,",",ES24.16,",",ES24.16,",",ES24.16,",",'// &
          'L1,",",I0,",",ES24.16,",",ES24.16,",",ES24.16,",",'// &
          'L1,",",I0,",",ES24.16,",",ES24.16,",",ES24.16,",",'// &
          'L1,",",I0,",",ES24.16,",",ES24.16,",",ES24.16)') &
          lhs, rhs, pairing_abs, pairing_rel, local_covector_abs, &
          local_covector_rel, gs_covector_abs, gs_covector_rel, &
          case_abs_tol, case_rel_tol, case_max_iter, probe_abs_tol, &
          probe_rel_tol, probe_max_iter, converged(1), iterations(1), &
          weak_residual(1), linear_residual(1), true_relative(1), &
          converged(2), iterations(2), weak_residual(2), linear_residual(2), &
          true_relative(2), converged(3), iterations(3), weak_residual(3), &
          linear_residual(3), true_relative(3), converged(4), iterations(4), &
          weak_residual(4), linear_residual(4), true_relative(4)
     close(unit)
     write(*, '(A,ES12.4,A,ES12.4)') &
          'B pairing lhs/rhs = ', lhs, ' / ', rhs
     write(*, '(A,ES12.4,A,ES12.4)') &
          'B pairing absolute/relative error = ', pairing_abs, ' / ', pairing_rel
     write(*, '(A,ES12.4,A,ES12.4)') &
          'local B*y cotangent absolute/relative error = ', &
          local_covector_abs, ' / ', local_covector_rel
     write(*, '(A,ES12.4,A,ES12.4)') &
          'GS_ADD(B*y) cotangent absolute/relative error = ', &
          gs_covector_abs, ' / ', gs_covector_rel
     do i = 1, n_solves
        write(*, '(A,I0,A,L1,A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
             'Schur solve ', i, ' converged=', converged(i), &
             ' iterations=', iterations(i), ' weak residual=', weak_residual(i), &
             ' linear residual=', linear_residual(i), ' true relative=', true_relative(i)
     end do
     write(*, '(A,ES12.4,A,ES12.4,A,I0)') 'Case pressure solver abs/rel/max = ', &
          case_abs_tol, ' / ', case_rel_tol, ' / ', case_max_iter
     write(*, '(A,ES12.4,A,ES12.4,A,I0)') 'Probe pressure solver abs/rel/max = ', &
          probe_abs_tol, ' / ', probe_rel_tol, ' / ', probe_max_iter
     write(*, '(A,A)') 'Diagnostic CSV: ', trim(csv_file)
  end if
  if (pairing_rel > 1.0e-6_rp) call neko_error( &
       'projection cotangent diagnostic primal mass-pairing error exceeded 1e-6')

  call x_u%free(); call x_v%free(); call x_w%free()
  call px_u%free(); call px_v%free(); call px_w%free()
  call y_u%free(); call y_v%free(); call y_w%free()
  call py_u%free(); call py_v%free(); call py_w%free()
  call g_u%free(); call g_v%free(); call g_w%free()
  call expected_u%free(); call expected_v%free(); call expected_w%free()
  call simulation%free()
  call neko_finalize()

contains

  subroutine continuous_vector(u, v, w)
    type(field_t), intent(inout) :: u, v, w
    call col2(u%x, fluid%c_Xh%B, n)
    call col2(v%x, fluid%c_Xh%B, n)
    call col2(w%x, fluid%c_Xh%B, n)
    call fluid%gs_Xh%op(u%x, v%x, w%x, n, GS_OP_ADD)
    call col2(u%x, fluid%c_Xh%Binv, n)
    call col2(v%x, fluid%c_Xh%Binv, n)
    call col2(w%x, fluid%c_Xh%Binv, n)
  end subroutine continuous_vector

  subroutine field_copy(dst, src)
    type(field_t), intent(inout) :: dst
    type(field_t), intent(in) :: src
    dst%x = src%x
  end subroutine field_copy

  function mass_inner(a_u, a_v, a_w, b_u, b_v, b_w) result(value)
    type(field_t), intent(in) :: a_u, a_v, a_w, b_u, b_v, b_w
    real(kind=rp) :: value
    value = glsc3(a_u%x, fluid%c_Xh%B, b_u%x, n) + &
         glsc3(a_v%x, fluid%c_Xh%B, b_v%x, n) + &
         glsc3(a_w%x, fluid%c_Xh%B, b_w%x, n)
  end function mass_inner

  subroutine set_expected_mass_covector()
    call field_copy(expected_u, py_u); call field_copy(expected_v, py_v)
    call field_copy(expected_w, py_w)
    call col2(expected_u%x, fluid%c_Xh%B, n)
    call col2(expected_v%x, fluid%c_Xh%B, n)
    call col2(expected_w%x, fluid%c_Xh%B, n)
  end subroutine set_expected_mass_covector

  subroutine euclidean_error(a_u, a_v, a_w, b_u, b_v, b_w, abs_error, rel_error)
    type(field_t), intent(in) :: a_u, a_v, a_w, b_u, b_v, b_w
    real(kind=rp), intent(out) :: abs_error, rel_error
    real(kind=rp) :: error_sq, reference_sq
    error_sq = glsc2(a_u%x-b_u%x, a_u%x-b_u%x, n) + &
         glsc2(a_v%x-b_v%x, a_v%x-b_v%x, n) + &
         glsc2(a_w%x-b_w%x, a_w%x-b_w%x, n)
    reference_sq = glsc2(b_u%x, b_u%x, n) + glsc2(b_v%x, b_v%x, n) + &
         glsc2(b_w%x, b_w%x, n)
    abs_error = sqrt(max(0.0_rp, error_sq))
    rel_error = abs_error / max(sqrt(max(0.0_rp, reference_sq)), tiny(1.0_rp))
  end subroutine euclidean_error

end program rom_projection_cotangent_pairing_diagnostic
