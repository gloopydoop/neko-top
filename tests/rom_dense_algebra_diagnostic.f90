program rom_dense_algebra_diagnostic
  use num_types, only: rp
  use neko, only: neko_init, neko_finalize
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_dense_algebra, only: rom_dense_lu_factorize, rom_dense_lu_solve, &
       rom_dense_lu_solve_transpose, rom_dense_solve, rom_dense_solve_transpose, &
       rom_dense_solve_matrix
  use rom_objectives, only: rom_quadratic_value, rom_viscous_value
  implicit none

  type(matrix_t) :: a, lu, q, exact_many, rhs_many, solution_many, singular
  type(vector_t) :: exact, rhs, solution, state, linear, direction, bad_linear
  real(kind=rp) :: objective, plus, minus, fd, predicted, eps, domain
  integer, allocatable :: pivots(:)
  character(len=64) :: argument

  call get_command_argument(1, argument)
  call neko_init()

  if (trim(argument) == '--bad-objective-shape') then
     call state%init(2); state%x = [0.2_rp, -0.1_rp]
     call bad_linear%init(1); bad_linear%x = 1.0_rp
     call q%init(2,2); q%x = 0.0_rp
     objective = rom_viscous_value(state, 0.0_rp, bad_linear, q, 1.0_rp)
     write(*,*) objective
     error stop 'shape mismatch was not rejected'
  end if
  if (trim(argument) == '--singular-factorization') then
     call singular%init(2,2); singular%x = reshape([1.0_rp, 2.0_rp, 2.0_rp, 4.0_rp], [2,2])
     call rom_dense_lu_factorize(singular, pivots)
     error stop 'singular matrix was not rejected'
  end if
  if (trim(argument) == '--near-singular-factorization') then
     call singular%init(2,2); singular%x = 0.0_rp
     singular%x(1,1) = 1.0_rp
     singular%x(2,2) = 0.5_rp*epsilon(1.0_rp)
     call rom_dense_lu_factorize(singular, pivots)
     error stop 'near-singular matrix was not rejected'
  end if

  ! Partial pivoting and the transpose solve are tested with a nonsymmetric
  ! matrix whose first diagonal entry is zero.
  call a%init(3,3)
  a%x = reshape([0.0_rp, 2.0_rp, 1.0_rp, &
       1.0_rp, 1.0_rp, 0.0_rp, &
       4.0_rp, 0.0_rp, 1.0_rp], [3,3])
  call exact%init(3); exact%x = [0.2_rp, -0.5_rp, 1.3_rp]
  call rhs%init(3); rhs%x = matmul(a%x, exact%x)
  call lu%init(3,3); lu%x = a%x
  call rom_dense_lu_factorize(lu, pivots)
  call rom_dense_lu_solve(lu, pivots, rhs, solution)
  call assert_vector('pivoted dense solve', exact%x, solution%x, 2.0e-14_rp)
  rhs%x = matmul(transpose(a%x), exact%x)
  call rom_dense_lu_solve_transpose(lu, pivots, rhs, solution)
  call assert_vector('pivoted transpose solve', exact%x, solution%x, 2.0e-14_rp)

  ! Reuse one factorization for multiple right-hand sides and exercise the
  ! convenience forward/transpose entry points against the same oracle.
  call exact_many%init(3,2)
  exact_many%x(:,1) = [0.2_rp, -0.5_rp, 1.3_rp]
  exact_many%x(:,2) = [-0.7_rp, 0.1_rp, 0.9_rp]
  call rhs_many%init(3,2); rhs_many%x = matmul(a%x, exact_many%x)
  call rom_dense_solve_matrix(a, rhs_many, solution_many)
  call assert_matrix('multi-RHS dense solve', exact_many%x, solution_many%x, 2.0e-14_rp)
  rhs%x = matmul(a%x, exact%x)
  call rom_dense_solve(a, rhs, solution)
  call assert_vector('one-shot dense solve', exact%x, solution%x, 2.0e-14_rp)
  rhs%x = matmul(transpose(a%x), exact%x)
  call rom_dense_solve_transpose(a, rhs, solution)
  call assert_vector('one-shot transpose solve', exact%x, solution%x, 2.0e-14_rp)

  ! The quadratic is deliberately nonsymmetric. Its derivative is
  ! 0.5*(2*linear + (Q+Q^T)*state)/domain.
  call state%init(2); state%x = [0.3_rp, -0.4_rp]
  call linear%init(2); linear%x = [0.7_rp, -0.2_rp]
  call direction%init(2); direction%x = [0.3_rp, 0.2_rp]
  call q%init(2,2)
  q%x = reshape([2.0_rp, -0.5_rp, 1.1_rp, 0.8_rp], [2,2])
  domain = 2.5_rp
  eps = 1.0e-6_rp
  objective = rom_quadratic_value(state, 0.4_rp, linear, q, domain)
  state%x = state%x + eps * direction%x
  plus = rom_quadratic_value(state, 0.4_rp, linear, q, domain)
  state%x = state%x - 2.0_rp * eps * direction%x
  minus = rom_quadratic_value(state, 0.4_rp, linear, q, domain)
  state%x = state%x + eps * direction%x
  fd = (plus - minus) / (2.0_rp * eps)
  predicted = 0.5_rp * dot_product(direction%x, &
       (2.0_rp * linear%x + matmul(q%x + transpose(q%x), state%x)) / domain)
  call assert_scalar('nonsymmetric quadratic directional derivative', &
       predicted, fd, 2.0e-10_rp)
  if (objective == 0.0_rp) error stop 'quadratic value unexpectedly zero'

  write(*,'(A)') 'ROM dense algebra and quadratic functional checks passed'
  call neko_finalize()

contains

  subroutine assert_vector(label, expected, actual, tolerance)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: expected(:), actual(:), tolerance
    real(kind=rp) :: error
    error = maxval(abs(expected - actual))
    if (error > tolerance * max(1.0_rp, maxval(abs(expected)))) then
       write(*,'(A,ES16.8)') trim(label)//' failed; max error=', error
       error stop 1
    end if
    write(*,'(A,ES16.8)') trim(label)//' max error=', error
  end subroutine assert_vector

  subroutine assert_scalar(label, expected, actual, tolerance)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: expected, actual, tolerance
    real(kind=rp) :: error
    error = abs(expected - actual)
    if (error > tolerance * max(1.0_rp, abs(expected), abs(actual))) then
       write(*,'(A,ES16.8)') trim(label)//' failed; error=', error
       error stop 1
    end if
    write(*,'(A,ES16.8)') trim(label)//' error=', error
  end subroutine assert_scalar

  subroutine assert_matrix(label, expected, actual, tolerance)
    character(len=*), intent(in) :: label
    real(kind=rp), intent(in) :: expected(:,:), actual(:,:), tolerance
    real(kind=rp) :: error
    error = maxval(abs(expected - actual))
    if (error > tolerance * max(1.0_rp, maxval(abs(expected)))) then
       write(*,'(A,ES16.8)') trim(label)//' failed; max error=', error
       error stop 1
    end if
    write(*,'(A,ES16.8)') trim(label)//' max error=', error
  end subroutine assert_matrix

end program rom_dense_algebra_diagnostic
