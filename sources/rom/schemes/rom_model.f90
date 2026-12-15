!> Dense coefficient-space nonlinear Galerkin model.
!!
!! Reduced vectors and matrices deliberately use Neko's vector_t and matrix_t
!! containers.  This keeps the reduced state on the same host/device-aware
!! abstraction used by the rest of Neko-TOP; only the small dense contractions
!! themselves access the container storage.
module rom_model
  use num_types, only: rp, i8
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_dense_algebra, only: rom_dense_lu_factorize, rom_dense_lu_solve, &
       rom_dense_lu_solve_transpose, rom_dense_solve, rom_dense_solve_transpose, &
       rom_dense_solve_matrix
  use scratch_registry, only: neko_scratch_registry
  use rom_numeric_csv, only: rom_write_matrix_csv, rom_write_vector_csv
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  !> Cached factorisation of one constant-coefficient BDF1 step matrix.
  !! The integrator owns this object; it is passed to the model's discrete
  !! adjoint recursion so forward and transpose solves reuse the same LU factors.
  type, public :: rom_bdf1_factor_t
     type(matrix_t) :: lu
     integer, allocatable :: pivots(:)
     real(kind=rp) :: factor_dt = -1.0_rp
     integer(i8) :: model_revision = -1_i8
     logical :: valid = .false.
   contains
     procedure :: prepare => rom_bdf1_factor_prepare
     procedure :: solve => rom_bdf1_factor_solve
     procedure :: solve_transpose => rom_bdf1_factor_solve_transpose
     procedure :: matches => rom_bdf1_factor_matches
     procedure :: free => rom_bdf1_factor_free
  end type rom_bdf1_factor_t

  type, public :: rom_model_t
     integer, private :: n_state = 0
     integer(i8), private :: revision = 0_i8
     type(matrix_t), private :: mass
     type(vector_t), private :: constant
     type(matrix_t), private :: linear
     type(matrix_t), private :: implicit_linear
     ! The third-order tensor is represented as one matrix per residual row.
     type(matrix_t), allocatable, private :: quadratic(:)
   contains
     procedure, public :: init => rom_model_init
     procedure, public :: free => rom_model_free
     procedure, public :: rhs => rom_model_rhs
     procedure, public :: jacobian_state => rom_model_jacobian_state
     procedure, public :: jacobian_residual_state => rom_model_jacobian_residual_state
     procedure, public :: explicit_residual => rom_model_explicit_residual
     procedure, public :: init_linearized_adjoint => rom_model_init_linearized_adjoint
     procedure, public :: solve_mass => rom_model_solve_mass
     procedure, public :: solve_mass_transpose => rom_model_solve_mass_transpose
     procedure, public :: solve_step_transpose => rom_model_solve_step_transpose
     procedure, public :: get_n_state => rom_model_get_n_state
     procedure, public :: get_revision => rom_model_get_revision
     procedure, public :: has_quadratic => rom_model_has_quadratic
     procedure, public :: apply_mass => rom_model_apply_mass
     procedure, public :: assemble_bdf1_matrix => rom_model_assemble_bdf1_matrix
     procedure, public :: prepare_bdf1_factor => rom_model_prepare_bdf1_factor
     procedure, public :: write_operator_data => rom_model_write_operator_data
  end type rom_model_t

  integer(i8), save :: rom_model_revision_seed = 0_i8

contains

  integer function rom_model_get_n_state(this)
    class(rom_model_t), intent(in) :: this
    rom_model_get_n_state = this%n_state
  end function rom_model_get_n_state

  integer(i8) function rom_model_get_revision(this)
    class(rom_model_t), intent(in) :: this
    rom_model_get_revision = this%revision
  end function rom_model_get_revision

  logical function rom_model_has_quadratic(this)
    class(rom_model_t), intent(in) :: this
    rom_model_has_quadratic = allocated(this%quadratic)
  end function rom_model_has_quadratic

  subroutine rom_model_apply_mass(this, state, product, transpose_operator)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: state
    type(vector_t), intent(inout) :: product
    logical, intent(in), optional :: transpose_operator
    logical :: use_transpose

    if (state%size() /= this%n_state) error stop 'ROM mass action state size mismatch'
    if (product%size() /= this%n_state) call product%init(this%n_state)
    use_transpose = .false.
    if (present(transpose_operator)) use_transpose = transpose_operator
    if (use_transpose) then
       product%x = matmul(transpose(this%mass%x),state%x)
    else
       product%x = matmul(this%mass%x,state%x)
    end if
  end subroutine rom_model_apply_mass

  subroutine rom_model_assemble_bdf1_matrix(this, dt, step_matrix, added_operator)
    class(rom_model_t), intent(in) :: this
    real(kind=rp), intent(in) :: dt
    type(matrix_t), intent(inout) :: step_matrix
    type(matrix_t), intent(in), optional :: added_operator

    if (any(step_matrix%get_dims() /= [this%n_state,this%n_state])) &
         call step_matrix%init(this%n_state,this%n_state)
    step_matrix%x = this%mass%x - dt*this%implicit_linear%x
    if (present(added_operator)) then
       if (any(added_operator%get_dims() /= [this%n_state,this%n_state])) &
            error stop 'ROM BDF1 added operator has the wrong shape'
       step_matrix%x = step_matrix%x + dt*added_operator%x
    end if
  end subroutine rom_model_assemble_bdf1_matrix

  subroutine rom_model_prepare_bdf1_factor(this, factor, dt)
    class(rom_model_t), intent(in) :: this
    type(rom_bdf1_factor_t), intent(inout) :: factor
    real(kind=rp), intent(in) :: dt
    call factor%prepare(this%mass,this%implicit_linear,dt,this%revision)
  end subroutine rom_model_prepare_bdf1_factor

  !> Write the governing reduced operators owned by this model.
  subroutine rom_model_write_operator_data(this, directory)
    class(rom_model_t), intent(in) :: this
    character(len=*), intent(in) :: directory
    character(len=1024) :: filename
    integer :: unit, ios, i, j, k

    filename = trim(directory)//'/H.csv'
    call rom_write_matrix_csv(trim(filename),this%mass%x)
    filename = trim(directory)//'/b.csv'
    call rom_write_vector_csv(trim(filename),this%constant%x)
    filename = trim(directory)//'/linear_explicit.csv'
    call rom_write_matrix_csv(trim(filename),this%linear%x)
    filename = trim(directory)//'/linear_implicit.csv'
    call rom_write_matrix_csv(trim(filename),this%implicit_linear%x)
    filename = trim(directory)//'/Q.csv'
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 quadratic export')
    write(unit,'(A)') 'i,j,k,value'
    if (allocated(this%quadratic)) then
       do i = 1,this%n_state
          do j = 1,this%n_state
             do k = 1,this%n_state
                if (this%quadratic(i)%x(j,k) == 0.0_rp) cycle
                write(unit,'(I0,",",I0,",",I0,",",ES27.16E3)') &
                     i,j,k,this%quadratic(i)%x(j,k)
             end do
          end do
       end do
    end if
    close(unit)
  end subroutine rom_model_write_operator_data

  !> Initialise the reduced operators and copy their coefficient data.
  subroutine rom_model_init(this, mass, constant, linear, quadratic, implicit_linear)
    class(rom_model_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, linear
    type(vector_t), intent(in) :: constant
    type(matrix_t), intent(in) :: quadratic(:)
    type(matrix_t), intent(in), optional :: implicit_linear
    integer :: i, n_state
    logical :: reuse_storage

    n_state = constant%size()
    if (n_state < 1 .or. mass%get_nrows() /= n_state .or. &
         mass%get_ncols() /= n_state) &
         error stop 'ROM mass has the wrong shape'
    if (linear%get_nrows() /= n_state .or. linear%get_ncols() /= n_state) &
         error stop 'ROM linear operator has the wrong shape'
    if (size(quadratic) /= n_state) error stop 'ROM quadratic operator has the wrong shape'
    do i = 1, n_state
       if (quadratic(i)%get_nrows() /= n_state .or. &
            quadratic(i)%get_ncols() /= n_state) then
          error stop 'ROM quadratic operator has the wrong shape'
       end if
    end do
    if (present(implicit_linear)) then
       if (implicit_linear%get_nrows() /= n_state .or. &
            implicit_linear%get_ncols() /= n_state) &
            error stop 'ROM implicit linear operator has the wrong shape'
    end if

    reuse_storage = this%n_state == n_state
    if (reuse_storage) then
       reuse_storage = this%mass%get_nrows() == n_state .and. &
            this%mass%get_ncols() == n_state .and. &
            this%linear%get_nrows() == n_state .and. &
            this%linear%get_ncols() == n_state .and. &
            this%implicit_linear%get_nrows() == n_state .and. &
            this%implicit_linear%get_ncols() == n_state .and. &
            this%constant%size() == n_state .and. allocated(this%quadratic)
    end if
    if (reuse_storage) then
       reuse_storage = size(this%quadratic) == n_state
       if (reuse_storage) then
          do i = 1,n_state
             if (this%quadratic(i)%get_nrows() /= n_state .or. &
                  this%quadratic(i)%get_ncols() /= n_state) then
                reuse_storage = .false.
                exit
             end if
          end do
       end if
    end if
    if (reuse_storage) then
    else
       call this%free()
    end if
    this%revision = rom_model_next_revision()
    this%n_state = n_state

    if (this%mass%get_nrows() /= n_state .or. this%mass%get_ncols() /= n_state) &
         call this%mass%init(n_state,n_state)
    if (this%linear%get_nrows() /= n_state .or. this%linear%get_ncols() /= n_state) &
         call this%linear%init(n_state,n_state)
    if (this%implicit_linear%get_nrows() /= n_state .or. &
         this%implicit_linear%get_ncols() /= n_state) &
         call this%implicit_linear%init(n_state,n_state)
    if (this%constant%size() /= n_state) call this%constant%init(n_state)
    ! Reduced dense algebra is intentionally host-owned.  Copy the host
    ! mirrors explicitly; container assignment would copy device mirrors on
    ! accelerator builds even though assembly returns scalar host entries.
    this%mass%x = mass%x
    this%linear%x = linear%x
    this%constant%x = constant%x
    this%implicit_linear%x = 0.0_rp
    if (present(implicit_linear)) then
       this%implicit_linear%x = implicit_linear%x
    end if

    if (.not. allocated(this%quadratic)) allocate(this%quadratic(n_state))
    do i = 1, n_state
       if (this%quadratic(i)%get_nrows() /= n_state .or. &
            this%quadratic(i)%get_ncols() /= n_state) &
            call this%quadratic(i)%init(n_state,n_state)
       this%quadratic(i)%x = quadratic(i)%x
    end do
  end subroutine rom_model_init

  !> Initialise the coefficient containers used by a time-varying linearised
  !! adjoint.  The nonlinear forward operators are not copied into this
  !! model; each timestep supplies its own projected Jacobian.
  subroutine rom_model_init_linearized_adjoint(this, mass, implicit_linear)
    class(rom_model_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, implicit_linear
    integer :: n

    n = mass%get_nrows()
    if (n < 1 .or. mass%get_ncols() /= n .or. &
         implicit_linear%get_nrows() /= n .or. implicit_linear%get_ncols() /= n) &
         error stop 'ROM linearized adjoint operator has the wrong shape'
    ! A linearised adjoint has no quadratic operator.  Keep it absent instead
    ! of materialising n zero n-by-n matrices (cubic storage).
    call this%free()
    this%n_state = n
    this%revision = rom_model_next_revision()
    call this%mass%init(n,n)
    call this%constant%init(n)
    call this%linear%init(n,n)
    call this%implicit_linear%init(n,n)
    this%mass%x = mass%x
    this%constant%x = 0.0_rp
    this%linear%x = implicit_linear%x
    this%implicit_linear%x = implicit_linear%x
  end subroutine rom_model_init_linearized_adjoint

  !> Release all reduced operators owned by the model.
  subroutine rom_model_free(this)
    class(rom_model_t), intent(inout) :: this
    integer :: i
    call this%mass%free()
    call this%constant%free()
    call this%linear%free()
    call this%implicit_linear%free()
    if (allocated(this%quadratic)) then
       do i = 1, size(this%quadratic)
          call this%quadratic(i)%free()
       end do
       deallocate(this%quadratic)
    end if
    this%n_state = 0
    this%revision = rom_model_next_revision()
  end subroutine rom_model_free

  !> Evaluate the explicit reduced nonlinear residual.
  subroutine rom_model_rhs(this, state, rhs)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: state
    type(vector_t), intent(inout) :: rhs
    type(vector_t), pointer :: residual
    integer :: residual_index
    integer :: i

    if (state%size() /= this%n_state) error stop 'ROM rhs state size mismatch'
    if (rhs%size() /= this%n_state) call rhs%init(this%n_state)
    call neko_scratch_registry%request_vector(residual, residual_index, &
         this%n_state, .true.)
    residual%x = this%constant%x + matmul(this%linear%x, state%x)
    if (allocated(this%quadratic)) then
       do i = 1, this%n_state
          residual%x(i) = residual%x(i) + dot_product(state%x, &
               matmul(this%quadratic(i)%x, state%x))
       end do
    end if
    call rom_dense_solve(this%mass, residual, rhs)
    call neko_scratch_registry%relinquish_vector(residual_index)
    nullify(residual)
  end subroutine rom_model_rhs

  !> Assemble the Jacobian of the explicit residual at one reduced state.
  subroutine rom_model_jacobian_state(this, state, jacobian)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: state
    type(matrix_t), intent(inout) :: jacobian
    type(matrix_t), pointer :: residual_jac
    integer :: residual_jac_index
    if (state%size() /= this%n_state) error stop 'ROM Jacobian state size mismatch'
    if (any(jacobian%get_dims() /= [this%n_state, this%n_state])) &
         call jacobian%init(this%n_state, this%n_state)
    call neko_scratch_registry%request_matrix(residual_jac, residual_jac_index, &
         this%n_state, this%n_state, .true.)
    call this%jacobian_residual_state(state, residual_jac)
    call rom_dense_solve_matrix(this%mass, residual_jac, jacobian)
    call neko_scratch_registry%relinquish_matrix(residual_jac_index)
    nullify(residual_jac)
  end subroutine rom_model_jacobian_state

  !> Assemble the Jacobian of the weak explicit residual, before mass inversion.
  subroutine rom_model_jacobian_residual_state(this, state, jacobian)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: state
    type(matrix_t), intent(inout) :: jacobian
    integer :: i, j, k
    if (state%size() /= this%n_state) error stop 'ROM residual Jacobian state size mismatch'
    if (any(jacobian%get_dims() /= [this%n_state, this%n_state])) &
         call jacobian%init(this%n_state, this%n_state)
    jacobian%x = this%linear%x
    if (allocated(this%quadratic)) then
       do i = 1, this%n_state
          do j = 1, this%n_state
             do k = 1, this%n_state
                jacobian%x(i,j) = jacobian%x(i,j) + &
                     (this%quadratic(i)%x(j,k) + this%quadratic(i)%x(k,j)) * state%x(k)
             end do
          end do
       end do
    end if
  end subroutine rom_model_jacobian_residual_state

  !> Solve the transpose reduced mass system.
  subroutine rom_model_solve_mass_transpose(this, rhs, solution)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    call rom_dense_solve_transpose(this%mass, rhs, solution)
  end subroutine rom_model_solve_mass_transpose

  !> Solve the reduced mass system.
  subroutine rom_model_solve_mass(this, rhs, solution)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    call rom_dense_solve(this%mass, rhs, solution)
  end subroutine rom_model_solve_mass

  !> Fallback transpose solve for standalone diagnostics. Production callers
  !! pass the integrator-owned factor cache explicitly.
  subroutine rom_model_solve_step_transpose(this, dt, rhs, solution)
    class(rom_model_t), intent(in) :: this
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    type(rom_bdf1_factor_t) :: factor
    call factor%prepare(this%mass, this%implicit_linear, dt, this%revision)
    call factor%solve_transpose(rhs, solution)
    call factor%free()
  end subroutine rom_model_solve_step_transpose

  subroutine rom_bdf1_factor_prepare(this, mass, implicit_linear, dt, model_revision)
    class(rom_bdf1_factor_t), intent(inout) :: this
    type(matrix_t), intent(in) :: mass, implicit_linear
    real(kind=rp), intent(in) :: dt
    integer(i8), intent(in) :: model_revision
    if (.not. ieee_is_finite(dt) .or. dt <= 0.0_rp) error stop 'invalid ROM BDF1 timestep'
    if (this%valid .and. this%factor_dt == dt .and. &
         this%model_revision == model_revision) return
    call this%free()
    call this%lu%init(mass%get_nrows(), mass%get_ncols())
    this%lu%x = mass%x - dt * implicit_linear%x
    if (any(.not. ieee_is_finite(this%lu%x))) error stop 'non-finite ROM BDF1 step matrix'
    call rom_dense_lu_factorize(this%lu, this%pivots)
    this%factor_dt = dt
    this%model_revision = model_revision
    this%valid = .true.
  end subroutine rom_bdf1_factor_prepare

  subroutine rom_bdf1_factor_solve(this, rhs, solution)
    class(rom_bdf1_factor_t), intent(in) :: this
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    if (.not. this%valid) error stop 'ROM BDF1 factor is not prepared'
    call rom_dense_lu_solve(this%lu, this%pivots, rhs, solution)
  end subroutine rom_bdf1_factor_solve

  subroutine rom_bdf1_factor_solve_transpose(this, rhs, solution)
    class(rom_bdf1_factor_t), intent(in) :: this
    type(vector_t), intent(in) :: rhs
    type(vector_t), intent(inout) :: solution
    if (.not. this%valid) error stop 'ROM BDF1 factor is not prepared'
    call rom_dense_lu_solve_transpose(this%lu, this%pivots, rhs, solution)
  end subroutine rom_bdf1_factor_solve_transpose

  logical function rom_bdf1_factor_matches(this, dt, model_revision)
    class(rom_bdf1_factor_t), intent(in) :: this
    real(kind=rp), intent(in) :: dt
    integer(i8), intent(in) :: model_revision
    rom_bdf1_factor_matches = this%valid .and. this%factor_dt == dt .and. &
         this%model_revision == model_revision
  end function rom_bdf1_factor_matches

  subroutine rom_bdf1_factor_free(this)
    class(rom_bdf1_factor_t), intent(inout) :: this
    call this%lu%free()
    if (allocated(this%pivots)) deallocate(this%pivots)
    this%factor_dt = -1.0_rp
    this%model_revision = -1_i8
    this%valid = .false.
  end subroutine rom_bdf1_factor_free

  integer(i8) function rom_model_next_revision()
    rom_model_revision_seed = rom_model_revision_seed + 1_i8
    rom_model_next_revision = rom_model_revision_seed
  end function rom_model_next_revision

  !> Evaluate only the explicit portion of the reduced residual.
  subroutine rom_model_explicit_residual(this, state, residual)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: state
    type(vector_t), intent(inout) :: residual
    integer :: i
    if (residual%size() /= this%n_state) call residual%init(this%n_state)
    residual%x = this%constant%x + matmul(this%linear%x, state%x)
    if (allocated(this%quadratic)) then
       do i = 1, this%n_state
          residual%x(i) = residual%x(i) + dot_product(state%x, &
               matmul(this%quadratic(i)%x, state%x))
       end do
    end if
  end subroutine rom_model_explicit_residual

end module rom_model
