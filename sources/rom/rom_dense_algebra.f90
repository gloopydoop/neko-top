!> Small dense reduced linear algebra used by ROM coefficient-space models.
!! The legacy pivoted elimination order is kept here until the measured LAPACK
!! replacement package; this module owns no ROM model or spatial state.
module rom_dense_algebra
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use scratch_registry, only: neko_scratch_registry
  implicit none
  private

  public :: rom_dense_lu_factorize, rom_dense_lu_solve
  public :: rom_dense_lu_solve_transpose, rom_dense_solve
  public :: rom_dense_solve_transpose, rom_dense_solve_matrix

contains

  !> In-place partial-pivot LU factorization, P*B = L*U.
  subroutine rom_dense_lu_factorize(factors, pivots)
    type(matrix_t), intent(inout) :: factors
    integer, allocatable, intent(inout) :: pivots(:)
    integer :: n, i, j, pivot
    real(kind=rp) :: largest, factor
    n = factors%get_nrows()
    if (n < 1 .or. factors%get_ncols() /= n) error stop 'ROM LU shape mismatch'
    if (allocated(pivots)) deallocate(pivots)
    allocate(pivots(n))
    do i = 1, n
       pivot = i
       largest = abs(factors%x(i,i))
       do j = i + 1, n
          if (abs(factors%x(j,i)) > largest) then
             largest = abs(factors%x(j,i))
             pivot = j
          end if
       end do
       if (largest <= epsilon(1.0_rp)) error stop 'singular ROM BDF1 step matrix'
       pivots(i) = pivot
       if (pivot /= i) call swap_rows(factors, i, pivot)
       do j = i + 1, n
          factor = factors%x(j,i) / factors%x(i,i)
          factors%x(j,i) = factor
          factors%x(j,i+1:n) = factors%x(j,i+1:n) - factor * factors%x(i,i+1:n)
       end do
    end do
  end subroutine rom_dense_lu_factorize

  !> Solve B*x=rhs from cached P*B=L*U factors.
  subroutine rom_dense_lu_solve(factors, pivots, rhs, solution)
    type(matrix_t), intent(in) :: factors
    integer, intent(in) :: pivots(:)
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    real(kind=rp), allocatable :: work(:)
    real(kind=rp) :: tmp
    integer :: n, i, j
    n = rhs%size()
    if (factors%get_nrows() /= n .or. size(pivots) /= n) error stop 'ROM LU solve shape mismatch'
    if (solution%size() /= n) call solution%init(n)
    allocate(work(n)); work = rhs%x
    do i = 1, n
       if (pivots(i) /= i) then
          tmp = work(i); work(i) = work(pivots(i)); work(pivots(i)) = tmp
       end if
    end do
    do i = 1, n
       do j = i + 1, n
          work(j) = work(j) - factors%x(j,i) * work(i)
       end do
    end do
    do i = n, 1, -1
       if (i < n) work(i) = work(i) - sum(factors%x(i,i+1:n) * work(i+1:n))
       work(i) = work(i) / factors%x(i,i)
    end do
    solution%x = work
    deallocate(work)
  end subroutine rom_dense_lu_solve

  !> Solve B^T*x=rhs from cached P*B=L*U factors.
  subroutine rom_dense_lu_solve_transpose(factors, pivots, rhs, solution)
    type(matrix_t), intent(in) :: factors
    integer, intent(in) :: pivots(:)
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    real(kind=rp), allocatable :: work(:)
    real(kind=rp) :: tmp
    integer :: n, i, j
    n = rhs%size()
    if (factors%get_nrows() /= n .or. size(pivots) /= n) error stop 'ROM transpose LU shape mismatch'
    if (solution%size() /= n) call solution%init(n)
    allocate(work(n)); work = rhs%x
    ! U^T*y=rhs.
    do i = 1, n
       if (i > 1) work(i) = work(i) - sum(factors%x(1:i-1,i) * work(1:i-1))
       work(i) = work(i) / factors%x(i,i)
    end do
    ! L^T*z=y (unit diagonal).
    do i = n, 1, -1
       if (i < n) work(i) = work(i) - sum(factors%x(i+1:n,i) * work(i+1:n))
    end do
    ! Undo the row permutations in reverse order to apply P^T.
    do i = n, 1, -1
       if (pivots(i) /= i) then
          tmp = work(i); work(i) = work(pivots(i)); work(pivots(i)) = tmp
       end if
    end do
    solution%x = work
    deallocate(work)
  end subroutine rom_dense_lu_solve_transpose


  !> Solve a dense reduced linear system with pivoted elimination.
  subroutine rom_dense_solve(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    type(matrix_t), pointer :: work
    type(vector_t), pointer :: b
    integer :: work_index, b_index
    integer :: n, i, j, pivot
    real(kind=rp) :: factor, largest, tmp

    n = rhs%size()
    if (matrix%get_nrows() /= n .or. matrix%get_ncols() /= n) error stop 'ROM solve shape mismatch'
    if (solution%size() /= n) call solution%init(n)
    call neko_scratch_registry%request_matrix(work, work_index, n, n, .false.)
    call neko_scratch_registry%request_vector(b, b_index, n, .false.)
    work%x = matrix%x; b%x = rhs%x
    do i = 1, n
       pivot = i
       largest = abs(work%x(i, i))
       do j = i + 1, n
          if (abs(work%x(j, i)) > largest) then
             largest = abs(work%x(j, i)); pivot = j
          end if
       end do
       if (largest <= epsilon(1.0_rp)) error stop 'singular ROM mass matrix'
       if (pivot /= i) then
          call swap_rows(work, i, pivot)
          tmp = b%x(i); b%x(i) = b%x(pivot); b%x(pivot) = tmp
       end if
       do j = i + 1, n
          factor = work%x(j, i) / work%x(i, i)
          work%x(j, i:n) = work%x(j, i:n) - factor * work%x(i, i:n)
          b%x(j) = b%x(j) - factor * b%x(i)
       end do
    end do
    solution%x = b%x
    do i = n, 1, -1
       if (i < n) solution%x(i) = solution%x(i) - &
            sum(work%x(i, i + 1:n) * solution%x(i + 1:n))
       solution%x(i) = solution%x(i) / work%x(i, i)
    end do
    call neko_scratch_registry%relinquish_matrix(work_index)
    call neko_scratch_registry%relinquish_vector(b_index)
    nullify(work); nullify(b)
  end subroutine rom_dense_solve

  !> Solve a dense reduced transpose linear system.
  subroutine rom_dense_solve_transpose(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    type(matrix_t), pointer :: transposed
    integer :: transposed_index
    call neko_scratch_registry%request_matrix(transposed, transposed_index, &
         matrix%get_ncols(), matrix%get_nrows(), .false.)
    transposed%x = transpose(matrix%x)
    call rom_dense_solve(transposed, rhs, solution)
    call neko_scratch_registry%relinquish_matrix(transposed_index)
    nullify(transposed)
  end subroutine rom_dense_solve_transpose

  !> Solve a dense reduced matrix system one right-hand side at a time.
  subroutine rom_dense_solve_matrix(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix, rhs
    type(matrix_t), intent(inout) :: solution
    integer :: col, b_index, x_index
    type(vector_t), pointer :: b, x
    if (any(solution%get_dims() /= [rhs%get_nrows(), rhs%get_ncols()])) &
         call solution%init(rhs%get_nrows(), rhs%get_ncols())
    call neko_scratch_registry%request_vector(b, b_index, rhs%get_nrows(), .false.)
    call neko_scratch_registry%request_vector(x, x_index, rhs%get_nrows(), .false.)
    do col = 1, rhs%get_ncols()
       b%x = rhs%x(:,col)
       call rom_dense_solve(matrix, b, x)
       solution%x(:,col) = x%x
    end do
    call neko_scratch_registry%relinquish_vector([b_index, x_index])
    nullify(b); nullify(x)
  end subroutine rom_dense_solve_matrix

  !> Swap two rows of a dense reduced matrix during pivoting.
  subroutine swap_rows(matrix, i, j)
    type(matrix_t), intent(inout) :: matrix
    integer, intent(in) :: i, j
    real(kind=rp) :: tmp(matrix%get_ncols())
    tmp = matrix%x(i,:)
    matrix%x(i,:) = matrix%x(j,:)
    matrix%x(j,:) = tmp
  end subroutine swap_rows


end module rom_dense_algebra
