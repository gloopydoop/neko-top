!> Small dense reduced linear algebra used by ROM coefficient-space models.
!! Host-local factorisation and solves use Neko-TOP's shared LAPACK ABI.
module rom_dense_algebra
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use scratch_registry, only: neko_scratch_registry
  use lapack_interfaces, only: lapack_getrf, lapack_getrs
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
    integer :: n, info, i

    n = factors%get_nrows()
    if (n < 1 .or. factors%get_ncols() /= n) error stop 'ROM LU shape mismatch'
    if (any(.not. ieee_is_finite(factors%x))) error stop 'non-finite ROM LU matrix'
    if (allocated(pivots)) deallocate(pivots)
    allocate(pivots(n))
    call lapack_getrf(factors%x, pivots, info)
    if (info < 0) error stop 'invalid LAPACK GETRF argument in ROM LU factorization'
    if (info > 0) error stop 'singular ROM BDF1 step matrix'
    ! Preserve the legacy absolute pivot cutoff in addition to LAPACK's exact
    ! singularity report. Reduced mass matrices can be poorly conditioned.
    do i = 1, n
       if (abs(factors%x(i,i)) <= epsilon(1.0_rp)) &
            error stop 'singular ROM BDF1 step matrix'
    end do
  end subroutine rom_dense_lu_factorize

  !> Solve B*x=rhs from cached P*B=L*U factors.
  subroutine rom_dense_lu_solve(factors, pivots, rhs, solution)
    type(matrix_t), intent(in) :: factors
    integer, intent(in) :: pivots(:)
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    real(kind=rp) :: work(rhs%size(),1)
    integer :: n, info

    n = rhs%size()
    if (factors%get_nrows() /= n .or. factors%get_ncols() /= n .or. &
         size(pivots) /= n) error stop 'ROM LU solve shape mismatch'
    if (solution%size() /= n) call solution%init(n)
    work(:,1) = rhs%x
    call lapack_getrs('N', factors%x, pivots, work, info)
    if (info /= 0) error stop 'LAPACK GETRS failed in ROM LU solve'
    if (any(.not. ieee_is_finite(work))) error stop 'non-finite ROM LU solution'
    solution%x = work(:,1)
  end subroutine rom_dense_lu_solve

  !> Solve B^T*x=rhs from cached P*B=L*U factors.
  subroutine rom_dense_lu_solve_transpose(factors, pivots, rhs, solution)
    type(matrix_t), intent(in) :: factors
    integer, intent(in) :: pivots(:)
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    real(kind=rp) :: work(rhs%size(),1)
    integer :: n, info

    n = rhs%size()
    if (factors%get_nrows() /= n .or. factors%get_ncols() /= n .or. &
         size(pivots) /= n) error stop 'ROM transpose LU shape mismatch'
    if (solution%size() /= n) call solution%init(n)
    work(:,1) = rhs%x
    call lapack_getrs('T', factors%x, pivots, work, info)
    if (info /= 0) error stop 'LAPACK GETRS failed in ROM transpose LU solve'
    if (any(.not. ieee_is_finite(work))) error stop 'non-finite ROM transpose LU solution'
    solution%x = work(:,1)
  end subroutine rom_dense_lu_solve_transpose

  !> Solve a dense reduced linear system with pivoted LAPACK factorization.
  subroutine rom_dense_solve(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    type(matrix_t), pointer :: factors
    integer, allocatable :: pivots(:)
    integer :: factor_index, n

    n = rhs%size()
    if (matrix%get_nrows() /= n .or. matrix%get_ncols() /= n) &
         error stop 'ROM solve shape mismatch'
    call neko_scratch_registry%request_matrix(factors, factor_index, n, n, .false.)
    factors%x = matrix%x
    call rom_dense_lu_factorize(factors, pivots)
    call rom_dense_lu_solve(factors, pivots, rhs, solution)
    call neko_scratch_registry%relinquish_matrix(factor_index)
    nullify(factors)
    deallocate(pivots)
  end subroutine rom_dense_solve

  !> Solve a dense reduced transpose system without forming a transpose copy.
  subroutine rom_dense_solve_transpose(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    type(matrix_t), pointer :: factors
    integer, allocatable :: pivots(:)
    integer :: factor_index, n

    n = rhs%size()
    if (matrix%get_nrows() /= n .or. matrix%get_ncols() /= n) &
         error stop 'ROM transpose solve shape mismatch'
    call neko_scratch_registry%request_matrix(factors, factor_index, n, n, .false.)
    factors%x = matrix%x
    call rom_dense_lu_factorize(factors, pivots)
    call rom_dense_lu_solve_transpose(factors, pivots, rhs, solution)
    call neko_scratch_registry%relinquish_matrix(factor_index)
    nullify(factors)
    deallocate(pivots)
  end subroutine rom_dense_solve_transpose

  !> Solve a dense reduced matrix system using one factorization for all RHS.
  subroutine rom_dense_solve_matrix(matrix, rhs, solution)
    type(matrix_t), intent(in) :: matrix, rhs
    type(matrix_t), intent(inout) :: solution
    type(matrix_t), pointer :: factors
    integer, allocatable :: pivots(:)
    integer :: factor_index, n, info

    n = rhs%get_nrows()
    if (matrix%get_nrows() /= n .or. matrix%get_ncols() /= n) &
         error stop 'ROM matrix solve shape mismatch'
    if (any(solution%get_dims() /= [n, rhs%get_ncols()])) call solution%init(n, rhs%get_ncols())
    if (any(.not. ieee_is_finite(matrix%x)) .or. any(.not. ieee_is_finite(rhs%x))) &
         error stop 'non-finite ROM matrix solve input'
    call neko_scratch_registry%request_matrix(factors, factor_index, n, n, .false.)
    factors%x = matrix%x
    call rom_dense_lu_factorize(factors, pivots)
    solution%x = rhs%x
    call lapack_getrs('N', factors%x, pivots, solution%x, info)
    if (info /= 0) error stop 'LAPACK GETRS failed in ROM matrix solve'
    if (any(.not. ieee_is_finite(solution%x))) error stop 'non-finite ROM matrix solution'
    call neko_scratch_registry%relinquish_matrix(factor_index)
    nullify(factors)
    deallocate(pivots)
  end subroutine rom_dense_solve_matrix

end module rom_dense_algebra
