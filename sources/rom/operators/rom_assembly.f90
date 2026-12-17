!> SEM-weighted reduced Galerkin assembly.
!!
!! Pointwise data are carried by Neko vector_t containers and reduced
!! operators by matrix_t/vector_t.  The routines use vector_math for all
!! pointwise products and Neko's rank-local device contractions, with batched
!! local reductions supplied by Neko-TOP's existing device math extension.
module rom_assembly
  use, intrinsic :: iso_c_binding, only: c_ptr, c_null_ptr, c_loc, c_size_t, c_sizeof, c_associated
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use num_types, only: rp, dp, xp, i8
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: device_alloc, device_free, device_memcpy, HOST_TO_DEVICE
  use device_math, only: device_vlsc3
  use device_math_ext, only: device_glsc3_many_local
  use comm, only: NEKO_COMM, MPI_EXTRA_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_SUM, MPI_Wtime
  use vector, only: vector_t
  use matrix, only: matrix_t
  use mxm_wrapper, only: mxm
  use vector_math, only: vector_col3, vector_add2, vector_add2s2, vector_cmult, vector_cmult2, &
       vector_cfill, &
       vector_copy, vector_add3, vector_sub2
  use scratch_registry, only: neko_scratch_registry
  implicit none
  private

  integer(kind=8), save :: rom_collective_calls = 0_8
  integer(kind=8), save :: rom_collective_elements = 0_8
  integer(kind=8), save :: rom_device_contraction_calls = 0_8
  integer(kind=8), save :: rom_device_contraction_elements = 0_8
  integer(kind=8), save :: rom_device_contraction_results = 0_8
  real(kind=rp), save :: rom_host_collective_seconds = 0.0_rp
  real(kind=rp), save :: rom_device_contraction_seconds = 0.0_rp
  ! Reused host-side conversion buffer for packed reductions. Assembly is
  ! sequential on the host; device-local contractions return packed values
  ! here once per batch before the MPI reduction.
  real(kind=xp), allocatable, save :: rom_reduce_workspace(:)
  real(kind=rp), allocatable, save :: rom_reduce_pack_workspace(:)

  public :: rom_assemble_mass
  public :: rom_assemble_mass_coupled
  public :: rom_assemble_scalar_mass
  public :: rom_assemble_cross_mass
  public :: rom_assemble_brinkman
  public :: rom_assemble_brinkman_petrov
  public :: rom_assemble_lift_convection
  public :: rom_assemble_lift_convection_petrov
  public :: rom_assemble_diffusion
  public :: rom_assemble_diffusion_petrov
  public :: rom_assemble_convection
  public :: rom_assemble_convection_petrov
  public :: rom_assemble_convection_cross_petrov
  public :: rom_add_linearized_convection
  public :: rom_add_linearized_scalar_advection
  public :: rom_assemble_linearized_convection_tensor
  public :: rom_assemble_scalar_transport
  public :: rom_assemble_scalar_transport_petrov
  public :: rom_assemble_scalar_transport_cross_petrov
  public :: rom_assemble_scalar_diffusion_petrov
  public :: rom_assemble_urans_closure
  public :: rom_build_symmetric_strains
  public :: rom_build_deviatoric_strains
  public :: rom_glsc2_assembly_contribution
  public :: rom_glsc3_assembly_contribution
  public :: rom_reduce_buffer
  public :: rom_reset_collective_counters
  public :: rom_get_collective_counters
  public :: rom_snapshot_projector_t

  !> Operation-scoped rank metadata for a stable vector family.
  !! Device contractions use Neko's native rank-local scalar operation.
  type :: rom_contraction_batch_t
     private
     type(c_ptr) :: pointers_d = c_null_ptr
     integer :: n_modes = 0
   contains
     procedure :: init => rom_contraction_batch_init
     procedure :: evaluate => rom_contraction_batch_evaluate
     procedure :: free => rom_contraction_batch_free
  end type rom_contraction_batch_t

  !> Reusable Brinkman contraction workspace metadata.
  type :: rom_brinkman_assembly_workspace_t
     private
     type(rom_contraction_batch_t) :: test_batches(3)
     integer :: test_rank = 0
     integer(kind=i8) :: storage_revision = -1_i8
   contains
     procedure :: prepare => rom_brinkman_workspace_prepare
     procedure :: evaluate => rom_brinkman_workspace_evaluate
     procedure :: free => rom_brinkman_workspace_free
  end type rom_brinkman_assembly_workspace_t

  public :: rom_brinkman_assembly_workspace_t

  ! Snapshot projector rank metadata lives for one spatial closure fit.
  type :: rom_snapshot_projector_t
     private
     type(c_ptr) :: pointers_d(4) = c_null_ptr
     integer :: n_tests = 0
   contains
     procedure :: init => rom_snapshot_projector_init
     procedure :: evaluate => rom_snapshot_projector_evaluate
     procedure :: free => rom_snapshot_projector_free
  end type rom_snapshot_projector_t

contains

  subroutine rom_brinkman_workspace_prepare(this, test_modes, storage_revision)
    class(rom_brinkman_assembly_workspace_t), intent(inout) :: this
    type(vector_t), intent(in) :: test_modes(:,:)
    integer(kind=i8), intent(in), optional :: storage_revision
    integer :: component
    logical :: reuse

    reuse = .false.
    if (present(storage_revision)) reuse = this%test_rank == size(test_modes,2) .and. &
         this%storage_revision == storage_revision
    if (reuse) return
    call this%free()
    if (size(test_modes,1) /= 3 .or. size(test_modes,2) < 1) &
         error stop 'ROM Brinkman workspace test-basis shape mismatch'
    do component = 1, 3
       call this%test_batches(component)%init(test_modes(component,:))
    end do
    this%test_rank = size(test_modes,2)
    if (present(storage_revision)) this%storage_revision = storage_revision
  end subroutine rom_brinkman_workspace_prepare

  subroutine rom_brinkman_workspace_evaluate(this, component, trial, test_modes, &
       effective, values)
    class(rom_brinkman_assembly_workspace_t), intent(inout) :: this
    integer, intent(in) :: component
    type(vector_t), intent(in) :: trial, test_modes(:), effective
    real(kind=rp), intent(out) :: values(:)
    if (component < 1 .or. component > 3 .or. this%test_rank /= size(test_modes) .or. &
         size(values) /= size(test_modes)) &
         error stop 'ROM Brinkman workspace evaluation shape mismatch'
    call this%test_batches(component)%evaluate(trial,test_modes,effective,values)
  end subroutine rom_brinkman_workspace_evaluate

  subroutine rom_brinkman_workspace_free(this)
    class(rom_brinkman_assembly_workspace_t), intent(inout) :: this
    integer :: component
    do component = 1, 3
       call this%test_batches(component)%free()
    end do
    this%test_rank = 0
    this%storage_revision = -1_i8
  end subroutine rom_brinkman_workspace_free

  !> Cache the device test-vector address lists for repeated snapshot projection.
  subroutine rom_snapshot_projector_init(this, test_velocity, test_scalar)
    class(rom_snapshot_projector_t), intent(inout) :: this
    type(vector_t), intent(in) :: test_velocity(:,:)
    type(vector_t), optional, intent(in) :: test_scalar(:)
    type(c_ptr), target :: pointers(size(test_velocity,2))
    type(c_ptr) :: pointers_h
    integer(c_size_t) :: bytes
    real(kind=rp) :: timer_start
    integer :: c, j, nf

    call this%free()
    this%n_tests = size(test_velocity,2)
    if (this%n_tests < 1 .or. size(test_velocity,1) /= 3) &
         error stop 'ROM snapshot projector test basis mismatch'
    if (present(test_scalar)) then
       if (size(test_scalar) /= this%n_tests) error stop 'ROM snapshot projector scalar basis mismatch'
       nf = 4
    else
       nf = 3
    end if
    if (NEKO_BCKND_DEVICE /= 1 .or. this%n_tests <= 1 .or. this%n_tests > 1024) return
    bytes = int(this%n_tests,c_size_t)*c_sizeof(pointers(1))
    do c = 1, nf
       do j = 1, this%n_tests
          if (c <= 3) then
             pointers(j) = test_velocity(c,j)%x_d
          else
             pointers(j) = test_scalar(j)%x_d
          end if
       end do
       timer_start = real(MPI_Wtime(),rp)
       call device_alloc(this%pointers_d(c),bytes)
       pointers_h = c_loc(pointers(1))
       call device_memcpy(pointers_h,this%pointers_d(c),bytes,HOST_TO_DEVICE,sync=.true.)
       rom_device_contraction_seconds = rom_device_contraction_seconds + &
            real(MPI_Wtime(),rp)-timer_start
    end do
  end subroutine rom_snapshot_projector_init

  subroutine rom_snapshot_projector_free(this)
    class(rom_snapshot_projector_t), intent(inout) :: this
    real(kind=rp) :: timer_start
    integer :: c
    do c = 1, 4
       if (c_associated(this%pointers_d(c))) then
          timer_start = real(MPI_Wtime(),rp)
          call device_free(this%pointers_d(c))
          rom_device_contraction_seconds = rom_device_contraction_seconds + &
               real(MPI_Wtime(),rp)-timer_start
       end if
       this%pointers_d(c) = c_null_ptr
    end do
    this%n_tests = 0
  end subroutine rom_snapshot_projector_free

  !> Evaluate -<test,u.grad(q)> for one complete physical snapshot. GL
  !! gradients already contain quadrature weights, exactly as in the
  !! existing overintegrated tensor contractions. On GLL use ordinary
  !! physical gradients and the existing GLL weights.
  subroutine rom_snapshot_projector_evaluate(this, weights, velocity, gradients, &
       test_velocity, values, scalar_weight, scalar_gradients, test_scalar)
    class(rom_snapshot_projector_t), intent(in) :: this
    type(vector_t), intent(in) :: weights, velocity(3), gradients(3,3), test_velocity(:,:)
    real(kind=rp), intent(out) :: values(:)
    real(kind=rp), optional, intent(in) :: scalar_weight
    type(vector_t), optional, intent(in) :: scalar_gradients(3), test_scalar(:)
    type(vector_t), pointer :: pointwise, product
    integer :: n, nf, c, d, i, j, pointwise_index, product_index
    real(kind=rp) :: contracted(size(values)), factor, timer_start

    n = weights%size(); nf = 3
    if (size(values) /= this%n_tests .or. size(test_velocity,2) /= this%n_tests) &
         error stop 'ROM snapshot projector output size mismatch'
    if (present(test_scalar)) then
       if (.not. present(scalar_gradients) .or. .not. present(scalar_weight)) &
            error stop 'ROM snapshot projector missing scalar inputs'
       if (size(test_scalar) /= this%n_tests) error stop 'ROM snapshot projector scalar size mismatch'
       nf = 4
    end if
    call neko_scratch_registry%request_vector(pointwise,pointwise_index,n,.true.)
    call neko_scratch_registry%request_vector(product,product_index,n,.true.)
    values = 0.0_rp
    do c = 1, nf
       pointwise = 0.0_rp
       do d = 1, 3
          if (c <= 3) then
             call vector_col3(product,velocity(d),gradients(c,d))
          else
             call vector_col3(product,velocity(d),scalar_gradients(d))
          end if
          call vector_add2(pointwise,product)
       end do
       if (c_associated(this%pointers_d(c))) then
          timer_start = real(MPI_Wtime(),rp)
          call device_glsc3_many_local(contracted,pointwise%x_d,this%pointers_d(c),weights%x_d,n)
          rom_device_contraction_seconds = rom_device_contraction_seconds + &
               real(MPI_Wtime(),rp)-timer_start
          rom_device_contraction_calls = rom_device_contraction_calls + 1_8
          rom_device_contraction_elements = rom_device_contraction_elements + &
               int(n,8)*int(this%n_tests,8)
          rom_device_contraction_results = rom_device_contraction_results + int(this%n_tests,8)
       else if (NEKO_BCKND_DEVICE == 1) then
          do i = 1, this%n_tests
             timer_start = real(MPI_Wtime(),rp)
             contracted(i) = device_vlsc3(pointwise%x_d, test_velocity(c,i)%x_d, weights%x_d, n)
             rom_device_contraction_seconds = rom_device_contraction_seconds + &
                  real(MPI_Wtime(),rp)-timer_start
             rom_device_contraction_calls = rom_device_contraction_calls + 1_8
             rom_device_contraction_elements = rom_device_contraction_elements + int(n,8)
             rom_device_contraction_results = rom_device_contraction_results + 1_8
          end do
       else if (c <= 3) then
          call rom_glsc3_many_modes(weights,test_velocity,c,pointwise,contracted)
       else
          call rom_glsc3_many_scalar_modes(pointwise,test_scalar,weights,contracted)
       end if
       factor = 1.0_rp
       if (c == 4) factor = scalar_weight
       values = values-factor*contracted
    end do
    call rom_reduce_buffer(values, already_global=.false.)
    call neko_scratch_registry%relinquish_vector([pointwise_index,product_index])
    nullify(pointwise,product)
  end subroutine rom_snapshot_projector_evaluate

  !> Fallback contractions when no operation-scoped mode table is available.
  !! The assembly-contribution helpers below return rank-local values on every
  !! backend. Callers assemble a packed coefficient buffer and reduce it once
  !! over the Neko communicator.
  subroutine rom_glsc3_many_modes(a, modes, component, c, values)
    type(vector_t), intent(in) :: a, modes(:, :), c
    integer, intent(in) :: component
    real(kind=rp), intent(out) :: values(:)
    integer :: mode

    if (component < 1 .or. component > size(modes,1) .or. &
         size(values) /= size(modes,2)) error stop 'ROM batch contraction shape mismatch'
    do mode = 1, size(values)
       values(mode) = rom_glsc3_assembly_contribution(a, c, modes(component,mode))
    end do
  end subroutine rom_glsc3_many_modes

  !> Scalar-mode counterpart to rom_glsc3_many_modes.
  subroutine rom_glsc3_many_scalar_modes(a, modes, c, values)
    type(vector_t), intent(in) :: a, modes(:), c
    real(kind=rp), intent(out) :: values(:)
    integer :: mode

    if (size(values) /= size(modes)) error stop 'ROM batch scalar contraction shape mismatch'
    do mode = 1, size(values)
       values(mode) = rom_glsc3_assembly_contribution(a, c, modes(mode))
    end do
  end subroutine rom_glsc3_many_scalar_modes

  subroutine rom_contraction_batch_init(this, modes)
    class(rom_contraction_batch_t), intent(inout) :: this
    type(vector_t), intent(in) :: modes(:)
    type(c_ptr), target :: pointers(size(modes))
    type(c_ptr) :: pointers_h
    integer(c_size_t) :: bytes
    real(kind=rp) :: timer_start
    integer :: mode

    call this%free()
    this%n_modes = size(modes)
    if (NEKO_BCKND_DEVICE /= 1 .or. this%n_modes <= 1 .or. this%n_modes > 1024) return
    timer_start = real(MPI_Wtime(),rp)
    do mode = 1, this%n_modes
       pointers(mode) = modes(mode)%x_d
    end do
    bytes = int(this%n_modes,c_size_t)*c_sizeof(pointers(1))
    call device_alloc(this%pointers_d,bytes)
    pointers_h = c_loc(pointers(1))
    call device_memcpy(pointers_h,this%pointers_d,bytes,HOST_TO_DEVICE,sync=.true.)
    rom_device_contraction_seconds = rom_device_contraction_seconds + &
         real(MPI_Wtime(),rp)-timer_start
  end subroutine rom_contraction_batch_init

  subroutine rom_contraction_batch_evaluate(this, a, modes, c, values)
    class(rom_contraction_batch_t), intent(in) :: this
    type(vector_t), intent(in) :: a, modes(:), c
    real(kind=rp), intent(out) :: values(:)
    real(kind=rp) :: timer_start
    integer :: mode
    if (size(modes) /= this%n_modes .or. size(values) /= this%n_modes) &
         error stop 'ROM cached batch contraction layout mismatch'
    if (c_associated(this%pointers_d)) then
       timer_start = real(MPI_Wtime(),rp)
       call device_glsc3_many_local(values,a%x_d,this%pointers_d,c%x_d,a%size())
       rom_device_contraction_seconds = rom_device_contraction_seconds + &
            real(MPI_Wtime(),rp)-timer_start
       rom_device_contraction_calls = rom_device_contraction_calls + 1_8
       rom_device_contraction_elements = rom_device_contraction_elements + &
            int(a%size(),8)*int(this%n_modes,8)
       rom_device_contraction_results = rom_device_contraction_results + int(this%n_modes,8)
    else
       do mode = 1, this%n_modes
          values(mode) = rom_glsc3_assembly_contribution(a, c, modes(mode))
       end do
    end if
  end subroutine rom_contraction_batch_evaluate

  subroutine rom_contraction_batch_free(this)
    class(rom_contraction_batch_t), intent(inout) :: this
    real(kind=rp) :: timer_start
    if (c_associated(this%pointers_d)) then
       timer_start = real(MPI_Wtime(),rp)
       call device_free(this%pointers_d)
       rom_device_contraction_seconds = rom_device_contraction_seconds + &
            real(MPI_Wtime(),rp)-timer_start
    end if
    this%pointers_d = c_null_ptr
    this%n_modes = 0
  end subroutine rom_contraction_batch_free

  !> Produce one value for packed reduced-operator assembly.
  !! Both host and device backends return rank-local contributions. Callers
  !! assemble a packed coefficient buffer and reduce it once over NEKO_COMM.
  function rom_glsc3_assembly_contribution(a, b, c) result(value)
    type(vector_t), intent(in) :: a, b, c
    real(kind=rp) :: value
    real(kind=xp) :: local_value
    real(kind=rp) :: timer_start
    integer :: i

    if (NEKO_BCKND_DEVICE .eq. 1) then
       timer_start = real(MPI_Wtime(),rp)
       value = device_vlsc3(a%x_d, b%x_d, c%x_d, a%size())
       rom_device_contraction_seconds = rom_device_contraction_seconds + &
            real(MPI_Wtime(),rp) - timer_start
       rom_device_contraction_calls = rom_device_contraction_calls + 1_8
       rom_device_contraction_elements = rom_device_contraction_elements + int(a%size(),8)
       rom_device_contraction_results = rom_device_contraction_results + 1_8
       return
    end if
    local_value = 0.0_xp
    do i = 1, a%size()
       local_value = local_value + real(a%x(i),xp) * real(b%x(i),xp) * real(c%x(i),xp)
    end do
    value = real(local_value,rp)
  end function rom_glsc3_assembly_contribution

  !> Produce one weighted value for packed reduced-operator assembly.
  !! Both host and device backends return rank-local contributions.
  function rom_glsc2_assembly_contribution(a, b) result(value)
    type(vector_t), intent(in) :: a, b
    real(kind=rp) :: value
    real(kind=xp) :: local_value
    real(kind=rp) :: timer_start
    type(vector_t), pointer :: ones
    integer :: ones_index, i

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call neko_scratch_registry%request_vector(ones, ones_index, a%size(), .true.)
       call vector_cfill(ones, 1.0_rp)
       timer_start = real(MPI_Wtime(),rp)
       value = device_vlsc3(a%x_d, b%x_d, ones%x_d, a%size())
       rom_device_contraction_seconds = rom_device_contraction_seconds + &
            real(MPI_Wtime(),rp) - timer_start
       rom_device_contraction_calls = rom_device_contraction_calls + 1_8
       rom_device_contraction_elements = rom_device_contraction_elements + int(a%size(),8)
       rom_device_contraction_results = rom_device_contraction_results + 1_8
       call neko_scratch_registry%relinquish_vector([ones_index])
       nullify(ones)
       return
    end if
    local_value = 0.0_xp
    do i = 1, a%size()
       local_value = local_value + real(a%x(i),xp) * real(b%x(i),xp)
    end do
    value = real(local_value,rp)
  end function rom_glsc2_assembly_contribution

  !> Reduce rank-local real values in one collective when needed.
  !! The required already_global argument records whether the producer has
  !! already assembled the result across ranks. Neko device contractions and
  !! host-local contractions both set it false; only pre-reduced values set it
  !! true.
  subroutine rom_reduce_buffer(values, already_global)
    real(kind=rp), intent(inout) :: values(:)
    logical, intent(in) :: already_global
    integer :: i, ierr, n
    real(kind=rp) :: timer_start

    ! The caller declares the communication state of the supplied values.
    ! Spatial contractions are rank-local on every backend.  The caller
    ! explicitly identifies exceptional values that are already global.
    if (already_global .or. size(values) == 0) return
    n = size(values)
    if (.not. allocated(rom_reduce_workspace)) then
       allocate(rom_reduce_workspace(n))
    else if (size(rom_reduce_workspace) < n) then
       deallocate(rom_reduce_workspace)
       allocate(rom_reduce_workspace(n))
    end if
    do i = 1, n
       rom_reduce_workspace(i) = real(values(i),xp)
    end do
    timer_start = real(MPI_Wtime(),rp)
    call MPI_Allreduce(MPI_IN_PLACE, rom_reduce_workspace(:n), n, MPI_EXTRA_PRECISION, &
         MPI_SUM, NEKO_COMM, ierr)
    rom_host_collective_seconds = rom_host_collective_seconds + &
         real(MPI_Wtime(),rp) - timer_start
    rom_collective_calls = rom_collective_calls + 1_8
    rom_collective_elements = rom_collective_elements + int(n,8)
    do i = 1, n
       values(i) = real(rom_reduce_workspace(i),rp)
    end do
  end subroutine rom_reduce_buffer

  !> Ensure coefficient-space packing storage is large enough for a reduction.
  subroutine rom_reserve_reduction_pack(n)
    integer, intent(in) :: n
    if (n < 0) error stop 'negative ROM reduction workspace size'
    if (.not. allocated(rom_reduce_pack_workspace)) then
       allocate(rom_reduce_pack_workspace(n))
    else if (size(rom_reduce_pack_workspace) < n) then
       deallocate(rom_reduce_pack_workspace)
       allocate(rom_reduce_pack_workspace(n))
    end if
  end subroutine rom_reserve_reduction_pack

  !> Reset/read assembly communication counters. Host counts record packed
  !! MPI_Allreduce calls and xp buffer sizes. Device counts record local GPU
  !! contraction calls and points contracted; elapsed time includes pointer
  !! table setup/teardown, kernels and host-result synchronization.
  subroutine rom_reset_collective_counters()
    rom_collective_calls = 0_8
    rom_collective_elements = 0_8
    rom_device_contraction_calls = 0_8
    rom_device_contraction_elements = 0_8
    rom_device_contraction_results = 0_8
    rom_host_collective_seconds = 0.0_rp
    rom_device_contraction_seconds = 0.0_rp
  end subroutine rom_reset_collective_counters

  subroutine rom_get_collective_counters(calls, elements, bytes, local_contraction_calls, &
       local_contraction_elements, local_contraction_result_bytes, host_seconds, local_contraction_seconds)
    integer(kind=8), intent(out) :: calls, elements, bytes
    integer(kind=8), intent(out), optional :: local_contraction_calls, local_contraction_elements, &
         local_contraction_result_bytes
    real(kind=rp), intent(out), optional :: host_seconds, local_contraction_seconds
    calls = rom_collective_calls
    elements = rom_collective_elements
    bytes = rom_collective_elements * int(storage_size(0.0_xp)/8,8)
    if (present(local_contraction_calls)) local_contraction_calls = rom_device_contraction_calls
    if (present(local_contraction_elements)) local_contraction_elements = rom_device_contraction_elements
    if (present(local_contraction_result_bytes)) local_contraction_result_bytes = &
         rom_device_contraction_results * int(storage_size(0.0_rp)/8,8)
    if (present(host_seconds)) host_seconds = rom_host_collective_seconds
    if (present(local_contraction_seconds)) local_contraction_seconds = rom_device_contraction_seconds
  end subroutine rom_get_collective_counters

  !> Sum one locally assembled matrix and vector over the Neko communicator.
  !! Spatial contractions are rank-local on every backend, so this packed
  !! coefficient reduction is required on both host and device backends.
  subroutine rom_reduce_matrix_vector(matrix, vector)
    type(matrix_t), intent(inout) :: matrix
    type(vector_t), intent(inout) :: vector
    call rom_reduce_matrix_array(matrix, vector%x)
  end subroutine rom_reduce_matrix_vector

  !> Sum one locally assembled matrix and real vector buffer.
  subroutine rom_reduce_matrix_array(matrix, values)
    type(matrix_t), intent(inout) :: matrix
    real(kind=rp), intent(inout) :: values(:)
    integer :: i, n_matrix, nrows, n_total

    n_matrix = size(matrix%x)
    nrows = matrix%get_nrows()
    n_total = n_matrix + size(values)
    call rom_reserve_reduction_pack(n_total)
    do i = 1, n_matrix
       rom_reduce_pack_workspace(i) = matrix%x(mod(i-1,nrows)+1,(i-1)/nrows+1)
    end do
    do i = 1, size(values)
       rom_reduce_pack_workspace(n_matrix+i) = values(i)
    end do
    call rom_reduce_buffer(rom_reduce_pack_workspace(:n_total), already_global=.false.)
    do i = 1, n_matrix
       matrix%x(mod(i-1,nrows)+1,(i-1)/nrows+1) = rom_reduce_pack_workspace(i)
    end do
    do i = 1, size(values)
       values(i) = rom_reduce_pack_workspace(n_matrix+i)
    end do
  end subroutine rom_reduce_matrix_array

  !> Sum a locally assembled matrix over the Neko communicator.
  subroutine rom_reduce_matrix(matrix)
    type(matrix_t), intent(inout) :: matrix
    integer :: i, nrows
    call rom_reserve_reduction_pack(size(matrix%x))
    nrows = matrix%get_nrows()
    do i = 1, size(matrix%x)
       rom_reduce_pack_workspace(i) = matrix%x(mod(i-1,nrows)+1,(i-1)/nrows+1)
    end do
    call rom_reduce_buffer(rom_reduce_pack_workspace(:size(matrix%x)), &
         already_global=.false.)
    do i = 1, size(matrix%x)
       matrix%x(mod(i-1,nrows)+1,(i-1)/nrows+1) = rom_reduce_pack_workspace(i)
    end do
  end subroutine rom_reduce_matrix

  !> Sum a locally assembled tensor represented by reduced matrices.
  subroutine rom_reduce_matrix_tensor(tensor)
    type(matrix_t), intent(inout) :: tensor(:)
    integer :: i, j, k, n_matrix, nrows

    n_matrix = 0
    do i = 1, size(tensor)
       n_matrix = n_matrix + size(tensor(i)%x)
    end do
    call rom_reserve_reduction_pack(n_matrix)
    n_matrix = 0
    do i = 1, size(tensor)
       nrows = tensor(i)%get_nrows()
       do j = 1, size(tensor(i)%x)
          n_matrix = n_matrix + 1
          rom_reduce_pack_workspace(n_matrix) = &
               tensor(i)%x(mod(j-1,nrows)+1,(j-1)/nrows+1)
       end do
    end do
    call rom_reduce_buffer(rom_reduce_pack_workspace(:n_matrix), already_global=.false.)
    n_matrix = 0
    do i = 1, size(tensor)
       nrows = tensor(i)%get_nrows()
       do j = 1, size(tensor(i)%x)
          n_matrix = n_matrix + 1
          tensor(i)%x(mod(j-1,nrows)+1,(j-1)/nrows+1) = &
               rom_reduce_pack_workspace(n_matrix)
       end do
    end do
  end subroutine rom_reduce_matrix_tensor

  !> Assemble the SEM mass matrix in the reduced velocity basis.
  subroutine rom_assemble_mass(weights, modes, mass)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: modes(:, :)
    type(matrix_t), intent(inout) :: mass
    integer :: n, n_fields, n_modes, i, j, field

    n = weights%size(); n_fields = size(modes, 1); n_modes = size(modes, 2)
    if (n < 1 .or. n_fields < 1 .or. any([(modes(field,1)%size(), field=1,n_fields)] /= n)) &
         error stop 'ROM mass assembly shape mismatch'
    call rom_assemble_cross_mass(weights, modes, modes, mass)
  end subroutine rom_assemble_mass

  !> Assemble the Petrov--Galerkin cross mass matrix.
  !! The first mode argument is the trial (right) basis and the second is the
  !! test (left) basis.  Optional scalar modes use the same coupled-state
  !! metric as the existing Galerkin assembly.
  subroutine rom_assemble_cross_mass(weights, trial_modes, test_modes, mass, &
       scalar_trial_modes, scalar_test_modes, scalar_weight)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: trial_modes(:, :), test_modes(:, :)
    type(matrix_t), intent(inout) :: mass
    type(vector_t), intent(in), optional :: scalar_trial_modes(:), scalar_test_modes(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    integer :: n, r_trial, r_test, i, j, field
    real(kind=rp) :: weight
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: velocity_tables(size(trial_modes,1))
    type(rom_contraction_batch_t) :: scalar_table

    n = weights%size(); r_trial = size(trial_modes, 2); r_test = size(test_modes, 2)
    if (r_trial < 1 .or. r_test < 1 .or. size(trial_modes, 1) /= size(test_modes, 1)) &
         error stop 'ROM cross mass basis shape mismatch'
    do field = 1, size(trial_modes, 1)
       if (trial_modes(field,1)%size() /= n .or. test_modes(field,1)%size() /= n) &
            error stop 'ROM cross mass vector size mismatch'
    end do
    call mass%init(r_test, r_trial)
    mass%x = 0.0_rp
    allocate(values(r_test))
    do field = 1, size(trial_modes,1)
       call velocity_tables(field)%init(test_modes(field,:))
    end do
    do j = 1, r_trial
       do field = 1, size(trial_modes, 1)
          call velocity_tables(field)%evaluate(trial_modes(field,j), &
               test_modes(field,:), weights, values)
          mass%x(:,j) = mass%x(:,j) + values
       end do
    end do
    if (present(scalar_trial_modes) .or. present(scalar_test_modes)) then
       if (.not. present(scalar_trial_modes) .or. .not. present(scalar_test_modes) .or. &
            size(scalar_trial_modes) /= r_trial .or. size(scalar_test_modes) /= r_test) &
            error stop 'ROM cross scalar mass shape mismatch'
       weight = 1.0_rp
       if (present(scalar_weight)) weight = scalar_weight
       call scalar_table%init(scalar_test_modes)
       do j = 1, r_trial
          call scalar_table%evaluate(scalar_trial_modes(j), scalar_test_modes, &
               weights, values)
          mass%x(:,j) = mass%x(:,j) + weight * values
       end do
       call scalar_table%free()
    end if
    call rom_reduce_matrix(mass)
    do field = 1, size(trial_modes,1)
       call velocity_tables(field)%free()
    end do
    deallocate(values)
  end subroutine rom_assemble_cross_mass

  !> Assemble the coupled velocity/scalar SEM mass matrix.
  !! The scalar multiplier is the declared state metric.  It is applied to
  !! both the scalar mass and scalar residual contractions, so the reduced
  !! equations remain the Galerkin projection of the block-diagonal physical
  !! mass operator.
  subroutine rom_assemble_mass_coupled(weights, velocity_modes, scalar_modes, &
       scalar_weight, mass)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: velocity_modes(:, :)
    type(vector_t), intent(in), optional :: scalar_modes(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    type(matrix_t), intent(inout) :: mass
    integer :: r

    r = size(velocity_modes, 2)
    call rom_assemble_cross_mass(weights, velocity_modes, velocity_modes, mass, &
         scalar_modes, scalar_modes, scalar_weight)
    if (.not. present(scalar_modes)) return
    if (size(scalar_modes) /= r) error stop 'ROM scalar mass shape mismatch'
  end subroutine rom_assemble_mass_coupled

  !> Assemble a coupled-metric scalar mass block independently of velocity.
  !! Keeping this block separate lets an adaptive velocity basis refresh its
  !! mass contribution without repeating the invariant scalar contractions.
  subroutine rom_assemble_scalar_mass(weights, scalar_weight, trial_scalar_modes, &
       test_scalar_modes, mass)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(in) :: trial_scalar_modes(:), test_scalar_modes(:)
    type(matrix_t), intent(inout) :: mass
    real(kind=rp), allocatable :: local(:)
    integer :: n, nt, nr, i, j
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_table

    n = weights%size(); nt = size(test_scalar_modes); nr = size(trial_scalar_modes)
    if (n < 1 .or. nt < 1 .or. nr < 1 .or. scalar_weight <= 0.0_rp) &
         error stop 'ROM scalar mass shape/metric mismatch'
    if (any([(test_scalar_modes(i)%size(), i=1,nt)] /= n) .or. &
         any([(trial_scalar_modes(j)%size(), j=1,nr)] /= n)) &
         error stop 'ROM scalar mass vector size mismatch'

    allocate(local(nt*nr), values(nt)); local = 0.0_rp
    call test_table%init(test_scalar_modes)
    do j = 1, nr
       call test_table%evaluate(trial_scalar_modes(j), test_scalar_modes, weights, values)
       local((j-1)*nt+1:j*nt) = scalar_weight * values
    end do
    call test_table%free()
    call rom_reduce_buffer(local, already_global=.false.)
    call mass%init(nt,nr)
    do j = 1, nr
       do i = 1, nt
          mass%x(i,j) = local((j-1)*nt+i)
       end do
    end do
    deallocate(local, values)
  end subroutine rom_assemble_scalar_mass

  !> Assemble the reduced Brinkman operator and its lift contribution.
  subroutine rom_assemble_brinkman(weights, chi, velocity_modes, lift_velocity, &
       brinkman, lift_vector, values_workspace)
    type(vector_t), intent(in) :: weights, chi
    type(vector_t), intent(in) :: velocity_modes(:, :), lift_velocity(:)
    type(matrix_t), intent(inout) :: brinkman
    type(vector_t), intent(inout) :: lift_vector
    real(kind=rp), target, intent(inout), optional :: values_workspace(:)
    call rom_assemble_brinkman_petrov(weights, chi, velocity_modes, velocity_modes, &
         lift_velocity, brinkman, lift_vector, values_workspace)
  end subroutine rom_assemble_brinkman

  !> Assemble the Petrov--Galerkin Brinkman operator and lift contribution.
  !! Test modes are used only on the left; trial modes are used on the right.
  subroutine rom_assemble_brinkman_petrov(weights, chi, trial_velocity_modes, &
       test_velocity_modes, lift_velocity, brinkman, lift_vector, values_workspace, &
       table_workspace, basis_storage_revision)
    type(vector_t), intent(in) :: weights, chi
    type(vector_t), intent(in) :: trial_velocity_modes(:, :), test_velocity_modes(:, :)
    type(vector_t), intent(in) :: lift_velocity(:)
    type(matrix_t), intent(inout) :: brinkman
    type(vector_t), intent(inout) :: lift_vector
    real(kind=rp), target, intent(inout), optional :: values_workspace(:)
    type(rom_brinkman_assembly_workspace_t), intent(inout), optional :: table_workspace
    integer(kind=i8), intent(in), optional :: basis_storage_revision
    type(vector_t), pointer :: effective
    integer :: effective_index
    integer :: n, n_trial, n_test, i, j, component
    real(kind=rp), allocatable, target :: local_values(:)
    real(kind=rp), pointer :: values(:)
    type(rom_contraction_batch_t) :: test_batches(3)
    logical :: use_table_workspace

    n = weights%size(); n_trial = size(trial_velocity_modes, 2); n_test = size(test_velocity_modes, 2)
    if (chi%size() /= n .or. size(trial_velocity_modes, 1) /= 3 .or. &
         size(test_velocity_modes, 1) /= 3 .or. size(lift_velocity) /= 3 .or. &
         any([(trial_velocity_modes(component,1)%size(), component=1,3)] /= n) .or. &
         any([(test_velocity_modes(component,1)%size(), component=1,3)] /= n)) &
         error stop 'ROM Brinkman assembly shape mismatch'
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, chi)
    if (brinkman%get_nrows() /= n_test .or. brinkman%get_ncols() /= n_trial) &
         call brinkman%init(n_test, n_trial)
    if (lift_vector%size() /= n_test) call lift_vector%init(n_test)
    ! The contractions return host scalars and these reduced outputs are
    ! deliberately host-owned.
    brinkman%x = 0.0_rp
    lift_vector%x = 0.0_rp
    use_table_workspace = present(table_workspace)
    if (use_table_workspace) then
       if (present(basis_storage_revision)) then
          call table_workspace%prepare(test_velocity_modes,basis_storage_revision)
       else
          call table_workspace%prepare(test_velocity_modes)
       end if
    else
       do component = 1, 3
          call test_batches(component)%init(test_velocity_modes(component,:))
       end do
    end if
    if (present(values_workspace)) then
       if (size(values_workspace) < n_test) &
            error stop 'ROM Brinkman assembly workspace is too small'
       values => values_workspace(1:n_test)
    else
       allocate(local_values(n_test))
       values => local_values
    end if
    do j = 1, n_trial
       do component = 1, 3
          if (use_table_workspace) then
             call table_workspace%evaluate(component,trial_velocity_modes(component,j), &
                  test_velocity_modes(component,:),effective,values)
          else
             call test_batches(component)%evaluate(trial_velocity_modes(component,j), &
                  test_velocity_modes(component,:), effective, values)
          end if
          brinkman%x(:,j) = brinkman%x(:,j) + values
       end do
    end do
    do component = 1, 3
       if (use_table_workspace) then
          call table_workspace%evaluate(component,lift_velocity(component), &
               test_velocity_modes(component,:),effective,values)
       else
          call test_batches(component)%evaluate(lift_velocity(component), &
               test_velocity_modes(component,:), effective, values)
       end if
       lift_vector%x = lift_vector%x + values
    end do
    call rom_reduce_matrix_vector(brinkman, lift_vector)
    if (allocated(local_values)) deallocate(local_values)
    nullify(values)
    if (.not. use_table_workspace) then
       do component = 1, 3
          call test_batches(component)%free()
       end do
    end if
    call neko_scratch_registry%relinquish_vector(effective_index); nullify(effective)
  end subroutine rom_assemble_brinkman_petrov

  !> Assemble the convection generated by a spatial physical lift.
  !!
  !! For `u = lift + sum(a_j phi_j)`, this routine returns the negative
  !! weak residual contributions from `lift.grad(phi_j)`,
  !! `phi_j.grad(lift)` and `lift.grad(lift)`.  The latter is returned in the
  !! constant vector, while the two cross terms are returned in the matrix.
  !! @param[in] weights SEM quadrature weights.
  !! @param[in] velocity_modes Homogeneous velocity modes.
  !! @param[in] gradients Mode gradients, indexed by component, mode, direction.
  !! @param[in] lift_velocity Spatial lift components.
  !! @param[in] lift_gradients Spatial lift gradients, indexed by component and direction.
  !! @param[out] linear Reduced cross-convection matrix.
  !! @param[out] constant Reduced lift-convection vector.
  subroutine rom_assemble_lift_convection(weights, velocity_modes, gradients, &
       lift_velocity, lift_gradients, linear, constant)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: velocity_modes(:, :), gradients(:, :, :)
    type(vector_t), intent(in) :: lift_velocity(:), lift_gradients(:, :)
    type(matrix_t), intent(inout) :: linear
    type(vector_t), intent(inout) :: constant
    call rom_assemble_lift_convection_petrov(weights, velocity_modes, gradients, &
         velocity_modes, lift_velocity, lift_gradients, linear, constant)
  end subroutine rom_assemble_lift_convection

  !> Assemble lift convection with independent trial and test spaces.
  subroutine rom_assemble_lift_convection_petrov(weights, trial_velocity_modes, &
       trial_gradients, test_velocity_modes, lift_velocity, lift_gradients, &
       linear, constant)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: trial_velocity_modes(:, :), trial_gradients(:, :, :)
    type(vector_t), intent(in) :: test_velocity_modes(:, :)
    type(vector_t), intent(in) :: lift_velocity(:), lift_gradients(:, :)
    type(matrix_t), intent(inout) :: linear
    type(vector_t), intent(inout) :: constant
    type(vector_t), pointer :: pointwise, product
    integer :: pointwise_index, product_index
    integer :: n, r, e, j, component, direction
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_batches(3)

    n = weights%size(); r = size(trial_velocity_modes, 2)
    e = size(test_velocity_modes, 2)
    if (size(trial_velocity_modes,1) /= 3 .or. size(test_velocity_modes,1) /= 3 .or. &
         e < 1 .or. size(trial_gradients,1) /= 3 .or. &
         size(trial_gradients,2) /= r .or. size(trial_gradients,3) /= 3 .or. &
         size(lift_velocity) /= 3 .or. size(lift_gradients,1) /= 3 .or. &
         size(lift_gradients,2) /= 3) error stop 'ROM lift convection shape mismatch'
    if (linear%get_nrows() /= e .or. linear%get_ncols() /= r) &
         call linear%init(e,r)
    if (constant%size() /= e) call constant%init(e)
    linear%x = 0.0_rp
    constant%x = 0.0_rp
    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(values(e))
    do component = 1, 3
       call test_batches(component)%init(test_velocity_modes(component,:))
    end do
    do j = 1, r
       do component = 1, 3
          pointwise = 0.0_rp
          do direction = 1, 3
             call vector_col3(product, lift_velocity(direction), &
                  trial_gradients(component,j,direction))
             call vector_add2(pointwise, product)
             call vector_col3(product, trial_velocity_modes(direction,j), &
                  lift_gradients(component,direction))
             call vector_add2(pointwise, product)
          end do
          call test_batches(component)%evaluate(weights, &
               test_velocity_modes(component,:), pointwise, values)
          linear%x(:,j) = linear%x(:,j) - values
       end do
    end do
    do component = 1, 3
       pointwise = 0.0_rp
       do direction = 1, 3
          call vector_col3(product, lift_velocity(direction), &
               lift_gradients(component,direction))
          call vector_add2(pointwise, product)
       end do
       call test_batches(component)%evaluate(weights, &
            test_velocity_modes(component,:), pointwise, values)
       constant%x = constant%x - values
    end do
    call rom_reduce_matrix_vector(linear, constant)
    deallocate(values)
    do component = 1, 3
       call test_batches(component)%free()
    end do
    call neko_scratch_registry%relinquish_vector([pointwise_index, product_index])
    nullify(pointwise); nullify(product)
  end subroutine rom_assemble_lift_convection_petrov

  !> Assemble the implicit viscous residual matrix and lift diffusion vector.
  !!
  !! The matrix is `-nu <grad(test),grad(state)>`.  When lift gradients and a
  !! constant vector are supplied, the routine additionally accumulates
  !! `-nu <grad(test),grad(lift)>` in that vector.
  subroutine rom_assemble_diffusion(weights, viscosity_over_density, gradients, &
       implicit_linear, lift_gradients, lift_constant)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: viscosity_over_density
    type(vector_t), intent(in) :: gradients(:, :, :)
    type(matrix_t), intent(inout) :: implicit_linear
    type(vector_t), intent(in), optional :: lift_gradients(:, :)
    type(vector_t), intent(inout), optional :: lift_constant
    call rom_assemble_diffusion_petrov(weights, viscosity_over_density, gradients, &
         gradients, implicit_linear, lift_gradients, lift_constant)
  end subroutine rom_assemble_diffusion

  !> Assemble diffusion with independent test and trial gradients.
  subroutine rom_assemble_diffusion_petrov(weights, viscosity_over_density, &
       test_gradients, trial_gradients, implicit_linear, lift_gradients, lift_constant)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: viscosity_over_density
    type(vector_t), intent(in) :: test_gradients(:, :, :), trial_gradients(:, :, :)
    type(matrix_t), intent(inout) :: implicit_linear
    type(vector_t), intent(in), optional :: lift_gradients(:, :)
    type(vector_t), intent(inout), optional :: lift_constant
    real(kind=rp), allocatable :: lift_delta(:)
    integer :: n, r, e, i, j, component, direction
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_batches(3,3)

    n = weights%size(); r = size(trial_gradients,2); e = size(test_gradients,2)
    if (size(test_gradients,1) /= 3 .or. e < 1 .or. &
         size(test_gradients,3) /= 3 .or. size(trial_gradients,1) /= 3 .or. &
         size(trial_gradients,3) /= 3) &
         error stop 'ROM diffusion assembly shape mismatch'
    if (present(lift_gradients) .neqv. present(lift_constant)) &
         error stop 'ROM diffusion lift arguments must be supplied together'
    if (present(lift_gradients)) then
       if (size(lift_gradients,1) /= 3 .or. size(lift_gradients,2) /= 3) &
            error stop 'ROM diffusion lift shape mismatch'
    end if
    if (implicit_linear%get_nrows() /= e .or. implicit_linear%get_ncols() /= r) &
         call implicit_linear%init(e,r)
    implicit_linear%x = 0.0_rp
    if (present(lift_gradients)) then
       allocate(lift_delta(e))
       lift_delta = 0.0_rp
    end if
    allocate(values(e))
    do direction = 1, 3
       do component = 1, 3
          call test_batches(component,direction)%init(test_gradients(component,:,direction))
       end do
    end do
    if (present(lift_gradients)) then
       do component = 1, 3
          do direction = 1, 3
             call test_batches(component,direction)%evaluate( &
                  lift_gradients(component,direction), &
                  test_gradients(component,:,direction), weights, values)
             lift_delta = lift_delta - viscosity_over_density * values
          end do
       end do
    end if
    do j = 1, r
       do component = 1, 3
          do direction = 1, 3
             call test_batches(component,direction)%evaluate( &
                  trial_gradients(component,j,direction), &
                  test_gradients(component,:,direction), weights, values)
             implicit_linear%x(:,j) = implicit_linear%x(:,j) - &
                  viscosity_over_density * values
          end do
       end do
    end do
    if (present(lift_gradients)) then
       call rom_reduce_matrix_array(implicit_linear, lift_delta)
       lift_constant%x = lift_constant%x + lift_delta
       deallocate(lift_delta)
    else
       call rom_reduce_matrix(implicit_linear)
    end if
    do direction = 1, 3
       do component = 1, 3
          call test_batches(component,direction)%free()
       end do
    end do
    deallocate(values)
  end subroutine rom_assemble_diffusion_petrov

  !> Assemble the quadratic convective residual tensor.
  subroutine rom_assemble_convection(weights, modes, gradients, quadratic)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: modes(:, :), gradients(:, :, :)
    type(matrix_t), intent(inout) :: quadratic(:)
    call rom_assemble_convection_petrov(weights, modes, modes, gradients, quadratic)
  end subroutine rom_assemble_convection

  !> Assemble the Petrov--Galerkin quadratic velocity convection tensor.
  !! The advecting and transported fields are trial modes; only the test
  !! function is taken from the independent test basis.
  subroutine rom_assemble_convection_petrov(weights, test_modes, trial_modes, &
       trial_gradients, quadratic)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: test_modes(:, :), trial_modes(:, :)
    type(vector_t), intent(in) :: trial_gradients(:, :, :)
    type(matrix_t), intent(inout) :: quadratic(:)
    type(vector_t), pointer :: pointwise, product
    integer :: pointwise_index, product_index
    integer :: n, r, e, test_mode, advect_mode, state_mode, field, component
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_batches(3)

    n = weights%size(); r = size(trial_modes,2); e = size(test_modes,2)
    if (size(test_modes,1) < 3 .or. e < 1 .or. &
         size(trial_modes,1) < 3 .or. size(trial_gradients,1) < 3 .or. &
         size(trial_gradients,2) /= r .or. size(trial_gradients,3) /= 3 .or. &
         size(quadratic) /= e) error stop 'ROM convection assembly shape mismatch'
    do field = 1, e
       if (quadratic(field)%get_nrows() /= r .or. &
            quadratic(field)%get_ncols() /= r) call quadratic(field)%init(r,r)
       quadratic(field)%x = 0.0_rp
    end do
    if (NEKO_BCKND_DEVICE == 0 .and. kind(0.0_rp) == kind(0.0_dp) .and. &
         n >= 1024 .and. r >= 16 .and. e >= 16) then
       call rom_assemble_convection_mxm(weights, test_modes, trial_modes, &
            trial_gradients, quadratic)
       return
    end if
    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(values(e))
    do field = 1, 3
       call test_batches(field)%init(test_modes(field,:))
    end do
    ! The velocity-only ROM has three transported fields.  Additional scalar
    ! fields are intentionally unsupported by rom_problem's configuration gate.
    do advect_mode = 1, r
       do state_mode = 1, r
          do field = 1, 3
             pointwise = 0.0_rp
             do component = 1, 3
                call vector_col3(product, trial_modes(component,advect_mode), &
                     trial_gradients(field,state_mode,component))
                call vector_add2(pointwise, product)
             end do
             call test_batches(field)%evaluate(weights, test_modes(field,:), pointwise, values)
             do test_mode = 1, e
                quadratic(test_mode)%x(advect_mode,state_mode) = &
                     quadratic(test_mode)%x(advect_mode,state_mode) + values(test_mode)
             end do
          end do
       end do
    end do
    call rom_reduce_matrix_tensor(quadratic)
    deallocate(values)
    do field = 1, 3
       call test_batches(field)%free()
    end do
    call neko_scratch_registry%relinquish_vector([pointwise_index, product_index])
    nullify(pointwise); nullify(product)
  end subroutine rom_assemble_convection_petrov

  !> Project convective mode-pair products with bounded host panels and Neko mxm.
  !! The small-rank and device paths retain the batched vector contractions.
  subroutine rom_assemble_convection_mxm(weights, test_modes, trial_modes, &
       trial_gradients, quadratic)
    type(vector_t), intent(in) :: weights, test_modes(:, :), trial_modes(:, :)
    type(vector_t), intent(in) :: trial_gradients(:, :, :)
    type(matrix_t), intent(inout) :: quadratic(:)
    real(kind=rp), allocatable :: weighted_tests(:, :), pair_panel(:, :), contractions(:, :)
    integer :: n, r, e, bytes_per_value, panel_limit, test_block, pair_block
    integer :: field, test_start, pair_start, test_count, pair_count
    integer :: point, pair, pair_advect, pair_state, test_mode, column

    n = weights%size(); r = size(trial_modes,2); e = size(test_modes,2)
    ! Bound each temporary panel at 32 MiB. Keep a second bound on pair width,
    ! which avoids large matrix-kernel workspaces at high reduced ranks.
    bytes_per_value = max(1,storage_size(0.0_rp)/8)
    panel_limit = max(1,(32*1024*1024)/(max(1,n)*bytes_per_value))
    test_block = min(e,panel_limit)
    pair_block = min(16,panel_limit)
    allocate(pair_panel(n,pair_block))
    do field = 1, 3
       do test_start = 1, e, test_block
          test_count = min(test_block,e-test_start+1)
          allocate(weighted_tests(test_count,n), contractions(test_count,pair_block))
          do test_mode = 1, test_count
             do point = 1, n
                weighted_tests(test_mode,point) = weights%x(point) * &
                     test_modes(field,test_start+test_mode-1)%x(point)
             end do
          end do
          do pair_start = 1, r*r, pair_block
             pair_count = min(pair_block,r*r-pair_start+1)
             do column = 1, pair_count
                pair = pair_start+column-1
                pair_advect = modulo(pair-1,r)+1
                pair_state = (pair-1)/r+1
                do point = 1, n
                   pair_panel(point,column) = &
                        trial_modes(1,pair_advect)%x(point) * &
                        trial_gradients(field,pair_state,1)%x(point) + &
                        trial_modes(2,pair_advect)%x(point) * &
                        trial_gradients(field,pair_state,2)%x(point) + &
                        trial_modes(3,pair_advect)%x(point) * &
                        trial_gradients(field,pair_state,3)%x(point)
                end do
             end do
             call mxm(weighted_tests, test_count, pair_panel, n, &
                  contractions, pair_count)
             do column = 1, pair_count
                pair = pair_start+column-1
                pair_advect = modulo(pair-1,r)+1
                pair_state = (pair-1)/r+1
                do test_mode = 1, test_count
                   quadratic(test_start+test_mode-1)%x(pair_advect,pair_state) = &
                        quadratic(test_start+test_mode-1)%x(pair_advect,pair_state) + &
                        contractions(test_mode,column)
                end do
             end do
          end do
          deallocate(weighted_tests,contractions)
       end do
    end do
    call rom_reduce_matrix_tensor(quadratic)
    deallocate(pair_panel)
  end subroutine rom_assemble_convection_mxm

  !> Assemble a rectangular block of the velocity-convection tensor.
  !! The advecting and transported modes are independent so the full tensor
  !! can be accumulated in bounded mode blocks without retaining all enriched
  !! gradients on the device at once.
  subroutine rom_assemble_convection_cross_petrov(weights, test_modes, &
       advect_modes, state_modes, state_gradients, quadratic)
    type(vector_t), intent(in) :: weights, test_modes(:, :), advect_modes(:, :)
    type(vector_t), intent(in) :: state_modes(:, :), state_gradients(:, :, :)
    type(matrix_t), intent(inout) :: quadratic(:)
    type(vector_t), pointer :: pointwise, product
    integer :: pointwise_index, product_index
    integer :: n, na, ns, e, a, s, field, component
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_batches(3)

    n = weights%size(); na = size(advect_modes,2); ns = size(state_modes,2)
    e = size(test_modes,2)
    if (na < 1 .or. ns < 1 .or. e < 1 .or. size(advect_modes,1) < 3 .or. &
         size(state_modes,1) < 3 .or. size(test_modes,1) < 3 .or. &
         size(state_gradients,1) < 3 .or. size(state_gradients,2) /= ns .or. &
         size(state_gradients,3) /= 3 .or. size(quadratic) /= e) &
         error stop 'ROM cross convection assembly shape mismatch'
    do field = 1, e
       if (allocated(quadratic(field)%x)) call quadratic(field)%free()
       call quadratic(field)%init(na,ns)
       quadratic(field)%x = 0.0_rp
    end do
    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(values(e))
    do field = 1, 3
       call test_batches(field)%init(test_modes(field,:))
    end do
    do a = 1, na
       do s = 1, ns
          do field = 1, 3
             pointwise = 0.0_rp
             do component = 1, 3
                call vector_col3(product, advect_modes(component,a), &
                     state_gradients(field,s,component))
                call vector_add2(pointwise, product)
             end do
             call test_batches(field)%evaluate(weights, test_modes(field,:), pointwise, values)
             do component = 1, e
                quadratic(component)%x(a,s) = quadratic(component)%x(a,s) + values(component)
             end do
          end do
       end do
    end do
    call rom_reduce_matrix_tensor(quadratic)
    deallocate(values)
    do field = 1, 3
       call test_batches(field)%free()
    end do
    call neko_scratch_registry%relinquish_vector([pointwise_index,product_index])
    nullify(pointwise,product)
  end subroutine rom_assemble_convection_cross_petrov

  !> Add the velocity-convection Jacobian about a forward reduced state.
  !!
  !! The forward state is represented by `coefficients` in the forward trial
  !! basis.  The perturbation and test spaces may be enriched and therefore
  !! have an independent rank.  The two contributions are
  !! `-(delta_u.grad(u_f) + u_f.grad(delta_u))`.
  subroutine rom_add_linearized_convection(weights, forward_modes, forward_gradients, &
       test_modes, perturb_modes, perturb_gradients, coefficients, linearized)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: forward_modes(:, :), forward_gradients(:, :, :)
    type(vector_t), intent(in) :: test_modes(:, :), perturb_modes(:, :)
    type(vector_t), intent(in) :: perturb_gradients(:, :, :)
    real(kind=rp), intent(in) :: coefficients(:)
    type(matrix_t), intent(inout) :: linearized
    type(vector_t), pointer :: pointwise, product
    real(kind=rp), allocatable :: local(:)
    integer :: pointwise_index, product_index
    integer :: n, rf, re, i, j, k, field, direction

    n = weights%size(); rf = size(forward_modes,2); re = size(perturb_modes,2)
    if (size(forward_modes,1) /= 3 .or. size(test_modes,1) /= 3 .or. &
         size(perturb_modes,1) /= 3 .or. size(coefficients) /= rf .or. &
         size(forward_gradients,1) /= 3 .or. size(forward_gradients,2) /= rf .or. &
         size(forward_gradients,3) /= 3 .or. size(perturb_gradients,1) /= 3 .or. &
         size(perturb_gradients,2) /= re .or. size(perturb_gradients,3) /= 3 .or. &
         size(test_modes,2) /= re .or. linearized%get_nrows() /= re .or. &
         linearized%get_ncols() /= re) error stop 'ROM linearized convection shape mismatch'
    do field = 1, 3
       if (forward_modes(field,1)%size() /= n .or. test_modes(field,1)%size() /= n .or. &
            perturb_modes(field,1)%size() /= n) error stop 'ROM linearized convection vector mismatch'
    end do

    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(local(re*re)); local = 0.0_rp
    do j = 1, re
       do field = 1, 3
          pointwise = 0.0_rp
          do k = 1, rf
             do direction = 1, 3
                call vector_col3(product, perturb_modes(direction,j), &
                     forward_gradients(field,k,direction))
                call vector_add2s2(pointwise, product, coefficients(k))
                call vector_col3(product, forward_modes(direction,k), &
                     perturb_gradients(field,j,direction))
                call vector_add2s2(pointwise, product, coefficients(k))
             end do
          end do
          do i = 1, re
             local((j-1)*re+i) = local((j-1)*re+i) - &
                  rom_glsc3_assembly_contribution(test_modes(field,i), weights, pointwise)
          end do
       end do
    end do
    call rom_reduce_buffer(local, already_global=.false.)
    do j = 1, re
       do i = 1, re
          linearized%x(i,j) = linearized%x(i,j) + local((j-1)*re+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([pointwise_index, product_index])
    nullify(pointwise); nullify(product)
  end subroutine rom_add_linearized_convection

  !> Add the scalar-advection Jacobian about a forward coupled state.
  !! The derivative is `-(delta_u.grad(phi_f) + u_f.grad(delta_phi))`, with
  !! the configured scalar metric applied to the scalar residual row.
  subroutine rom_add_linearized_scalar_advection(weights, scalar_weight, &
       forward_velocity_modes, forward_scalar_modes, forward_scalar_gradients, &
       test_scalar_modes, perturb_velocity_modes, perturb_scalar_modes, &
       perturb_scalar_gradients, coefficients, linearized)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(in) :: forward_velocity_modes(:, :)
    type(vector_t), intent(in) :: forward_scalar_modes(:), forward_scalar_gradients(:, :)
    type(vector_t), intent(in) :: test_scalar_modes(:)
    type(vector_t), intent(in) :: perturb_velocity_modes(:, :)
    type(vector_t), intent(in) :: perturb_scalar_modes(:), perturb_scalar_gradients(:, :)
    real(kind=rp), intent(in) :: coefficients(:)
    type(matrix_t), intent(inout) :: linearized
    type(vector_t), pointer :: pointwise, product
    real(kind=rp), allocatable :: local(:)
    integer :: pointwise_index, product_index
    integer :: n, rf, re, i, j, k, direction

    n = weights%size(); rf = size(forward_velocity_modes,2); re = size(perturb_velocity_modes,2)
    if (size(forward_velocity_modes,1) /= 3 .or. size(perturb_velocity_modes,1) /= 3 .or. &
         size(forward_scalar_modes) /= rf .or. size(perturb_scalar_modes) /= re .or. &
         size(forward_scalar_gradients,1) /= rf .or. size(forward_scalar_gradients,2) /= 3 .or. &
         size(perturb_scalar_gradients,1) /= re .or. size(perturb_scalar_gradients,2) /= 3 .or. &
         size(test_scalar_modes) /= re .or. size(coefficients) /= rf .or. &
         linearized%get_nrows() /= re .or. linearized%get_ncols() /= re) &
         error stop 'ROM linearized scalar advection shape mismatch'
    if (scalar_weight <= 0.0_rp) error stop 'ROM scalar metric must be positive'

    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(local(re*re)); local = 0.0_rp
    do j = 1, re
       pointwise = 0.0_rp
       do k = 1, rf
          do direction = 1, 3
             call vector_col3(product, perturb_velocity_modes(direction,j), &
                  forward_scalar_gradients(k,direction))
             call vector_add2s2(pointwise, product, coefficients(k))
             call vector_col3(product, forward_velocity_modes(direction,k), &
                  perturb_scalar_gradients(j,direction))
             call vector_add2s2(pointwise, product, coefficients(k))
          end do
       end do
       do i = 1, re
          local((j-1)*re+i) = -scalar_weight * &
               rom_glsc3_assembly_contribution(test_scalar_modes(i), weights, pointwise)
       end do
    end do
    call rom_reduce_buffer(local, already_global=.false.)
    do j = 1, re
       do i = 1, re
          linearized%x(i,j) = linearized%x(i,j) + local((j-1)*re+i)
       end do
    end do
    deallocate(local)
    call neko_scratch_registry%relinquish_vector([pointwise_index, product_index])
    nullify(pointwise); nullify(product)
  end subroutine rom_add_linearized_scalar_advection

  !> Assemble the independently projected velocity/scalar convection Jacobian
  !! tensor C(:,:,k) about a forward trajectory mode k. The pair fields are
  !! formed once for each (adjoint perturbation j, forward mode k), then
  !! projected against every adjoint test mode. The tensor is reduced as one
  !! packed local operator on the host backend.
  !!
  !! The returned dynamic contribution is
  !! C_ijk = -<w_i,(v_k.grad)w_j+(w_j.grad)v_k>
  !!         -gamma<zeta_i,v_k.grad(zeta_j)+w_j.grad(psi_k)>.
  !! Lift-linearised terms belong to the fixed adjoint linear operator and
  !! remain there; this tensor contains only terms proportional to a_k.
  subroutine rom_assemble_linearized_convection_tensor(weights, &
       forward_velocity_modes, forward_velocity_gradients, &
       forward_scalar_modes, forward_scalar_gradients, &
       adjoint_velocity_modes, adjoint_velocity_gradients, &
       adjoint_scalar_modes, adjoint_scalar_gradients, scalar_weight, tensor)
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: forward_velocity_modes(:, :)
    type(vector_t), intent(in) :: forward_velocity_gradients(:, :, :)
    type(vector_t), intent(in), optional :: forward_scalar_modes(:)
    type(vector_t), intent(in), optional :: forward_scalar_gradients(:, :)
    type(vector_t), intent(in) :: adjoint_velocity_modes(:, :)
    type(vector_t), intent(in) :: adjoint_velocity_gradients(:, :, :)
    type(vector_t), intent(in), optional :: adjoint_scalar_modes(:)
    type(vector_t), intent(in), optional :: adjoint_scalar_gradients(:, :)
    real(kind=rp), intent(in) :: scalar_weight
    type(matrix_t), intent(inout) :: tensor(:)
    type(vector_t), allocatable :: velocity_pair(:)
    type(vector_t), pointer :: scalar_pair, product
    integer :: scalar_pair_index, product_index
    integer :: n, r, e, i, j, k, d, component
    logical :: has_scalar

    n = weights%size()
    r = size(forward_velocity_modes,2)
    e = size(adjoint_velocity_modes,2)
    if (r < 1 .or. e < 1 .or. size(forward_velocity_modes,1) /= 3 .or. &
         size(adjoint_velocity_modes,1) /= 3 .or. &
         size(forward_velocity_gradients,1) /= 3 .or. &
         size(forward_velocity_gradients,2) /= r .or. &
         size(forward_velocity_gradients,3) /= 3 .or. &
         size(adjoint_velocity_gradients,1) /= 3 .or. &
         size(adjoint_velocity_gradients,2) /= e .or. &
         size(adjoint_velocity_gradients,3) /= 3 .or. size(tensor) /= r) &
         error stop 'ROM projected convection tensor shape mismatch'
    has_scalar = present(forward_scalar_modes) .or. present(forward_scalar_gradients) .or. &
         present(adjoint_scalar_modes) .or. present(adjoint_scalar_gradients)
    if (has_scalar) then
       if (.not. present(forward_scalar_modes) .or. &
            .not. present(forward_scalar_gradients) .or. &
            .not. present(adjoint_scalar_modes) .or. &
            .not. present(adjoint_scalar_gradients)) &
            error stop 'ROM projected scalar convection tensor arguments are incomplete'
       if (size(forward_scalar_modes) /= r .or. &
            size(forward_scalar_gradients,1) /= r .or. &
            size(forward_scalar_gradients,2) /= 3 .or. &
            size(adjoint_scalar_modes) /= e .or. &
            size(adjoint_scalar_gradients,1) /= e .or. &
            size(adjoint_scalar_gradients,2) /= 3 .or. scalar_weight <= 0.0_rp) &
            error stop 'ROM projected scalar convection tensor shape mismatch'
    end if
    do k = 1, r
       if (tensor(k)%get_nrows() /= e .or. tensor(k)%get_ncols() /= e) &
            error stop 'ROM projected convection tensor output shape mismatch'
       tensor(k)%x = 0.0_rp
    end do

    allocate(velocity_pair(3))
    do component = 1, 3
       call velocity_pair(component)%init(n)
    end do
    nullify(scalar_pair)
    if (has_scalar) &
         call neko_scratch_registry%request_vector(scalar_pair, scalar_pair_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)

    do k = 1, r
       do j = 1, e
          do component = 1, 3
             velocity_pair(component) = 0.0_rp
          end do
          if (has_scalar) scalar_pair = 0.0_rp
          do d = 1, 3
             do component = 1, 3
                call vector_col3(product, adjoint_velocity_modes(d,j), &
                     forward_velocity_gradients(component,k,d))
                call vector_add2(velocity_pair(component), product)
                call vector_col3(product, forward_velocity_modes(d,k), &
                     adjoint_velocity_gradients(component,j,d))
                call vector_add2(velocity_pair(component), product)
             end do
             if (has_scalar) then
                call vector_col3(product, adjoint_velocity_modes(d,j), &
                     forward_scalar_gradients(k,d))
                call vector_add2(scalar_pair, product)
                call vector_col3(product, forward_velocity_modes(d,k), &
                     adjoint_scalar_gradients(j,d))
                call vector_add2(scalar_pair, product)
             end if
          end do
          do i = 1, e
             do component = 1, 3
                tensor(k)%x(i,j) = tensor(k)%x(i,j) - rom_glsc3_assembly_contribution( &
                     adjoint_velocity_modes(component,i), weights, &
                     velocity_pair(component))
             end do
             if (has_scalar) tensor(k)%x(i,j) = tensor(k)%x(i,j) - scalar_weight * &
                  rom_glsc3_assembly_contribution(adjoint_scalar_modes(i), weights, scalar_pair)
          end do
       end do
    end do
    call rom_reduce_matrix_tensor(tensor)

    if (has_scalar) then
       call neko_scratch_registry%relinquish_vector(scalar_pair_index)
       nullify(scalar_pair)
    end if
    call neko_scratch_registry%relinquish_vector(product_index)
    nullify(product)
    do component = 1, 3
       call velocity_pair(component)%free()
    end do
    deallocate(velocity_pair)
  end subroutine rom_assemble_linearized_convection_tensor

  !> Assemble scalar advection and diffusion in the common ROM basis.
  !!
  !! For
  !!   phi = phi_L + sum_j a_j phi_j and
  !!   u   = u_L   + sum_j a_j u_j,
  !! this adds the negative weak residual of u.grad(phi) and the implicit
  !! diffusion matrix to the same reduced rows used by the velocity equation.
  !! The routine deliberately takes spatial diffusivity so nonuniform material
  !! properties follow Neko's scalar scheme rather than a guessed Péclet
  !! constant.
  subroutine rom_assemble_scalar_transport(weights, scalar_weight, velocity_modes, &
       scalar_modes, velocity_gradients, scalar_gradients, lift_velocity, &
       scalar_lift, lift_scalar_gradient, diffusivity, linear, constant, quadratic, &
       implicit_linear)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(in) :: velocity_modes(:, :), scalar_modes(:)
    type(vector_t), intent(in) :: velocity_gradients(:, :, :)
    type(vector_t), intent(in) :: scalar_gradients(:, :)
    type(vector_t), intent(in) :: lift_velocity(:), scalar_lift, lift_scalar_gradient(:)
    type(vector_t), intent(in) :: diffusivity
    type(matrix_t), intent(inout) :: linear, implicit_linear
    type(vector_t), intent(inout) :: constant
    type(matrix_t), intent(inout) :: quadratic(:)
    call rom_assemble_scalar_transport_petrov(weights, scalar_weight, velocity_modes, &
         scalar_modes, velocity_gradients, scalar_gradients, scalar_modes, scalar_gradients, &
         lift_velocity, &
         scalar_lift, lift_scalar_gradient, diffusivity, linear, constant, quadratic, &
         implicit_linear)
  end subroutine rom_assemble_scalar_transport

  !> Assemble the design-independent scalar diffusion matrix and lift vector.
  !! Diffusivity is a nodal field, so this retains Neko's variable-property
  !! SEM quadrature rather than replacing it with a uniform coefficient.
  !! Both outputs use the negative weak-residual sign of the ROM operators.
  subroutine rom_assemble_scalar_diffusion_petrov(weights, scalar_weight, &
       diffusivity, test_gradients, trial_gradients, lift_gradient, &
       implicit_linear, lift_constant)
    type(vector_t), intent(in) :: weights, diffusivity
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(in) :: test_gradients(:, :), trial_gradients(:, :)
    type(vector_t), intent(in) :: lift_gradient(:)
    type(matrix_t), intent(inout) :: implicit_linear
    type(vector_t), intent(inout) :: lift_constant
    type(vector_t), pointer :: effective
    real(kind=rp), allocatable :: local(:), values(:)
    integer :: effective_index
    integer :: n, nt, nr, i, j, d, matrix_size, offset
    type(rom_contraction_batch_t) :: test_batches(3)

    n = weights%size(); nt = size(test_gradients,1); nr = size(trial_gradients,1)
    if (n < 1 .or. diffusivity%size() /= n .or. nt < 1 .or. nr < 1 .or. &
         size(test_gradients,2) /= 3 .or. size(trial_gradients,2) /= 3 .or. &
         size(lift_gradient) /= 3 .or. scalar_weight <= 0.0_rp) &
         error stop 'ROM scalar diffusion shape/metric mismatch'
    if (any([(test_gradients(i,1)%size(), i=1,nt)] /= n) .or. &
         any([(trial_gradients(j,1)%size(), j=1,nr)] /= n) .or. &
         any([(lift_gradient(d)%size(), d=1,3)] /= n)) &
         error stop 'ROM scalar diffusion vector size mismatch'

    matrix_size = nt*nr
    allocate(local(matrix_size+nt),values(nt)); local = 0.0_rp
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, diffusivity)
    call vector_cmult(effective, scalar_weight)
    do d = 1, 3
       call test_batches(d)%init(test_gradients(:,d))
    end do
    do j = 1, nr
       offset = (j-1)*nt
       do d = 1, 3
          call test_batches(d)%evaluate(trial_gradients(j,d), &
               test_gradients(:,d), effective, values)
          local(offset+1:offset+nt) = local(offset+1:offset+nt)-values
       end do
    end do
    do d = 1, 3
       call test_batches(d)%evaluate(lift_gradient(d), test_gradients(:,d), &
            effective, values)
       local(matrix_size+1:matrix_size+nt) = local(matrix_size+1:matrix_size+nt)-values
    end do
    do d = 1, 3
       call test_batches(d)%free()
    end do
    call rom_reduce_buffer(local, already_global=.false.)

    if (implicit_linear%get_nrows() /= nt .or. implicit_linear%get_ncols() /= nr) &
         call implicit_linear%init(nt,nr)
    if (lift_constant%size() /= nt) call lift_constant%init(nt)
    do j = 1, nr
       do i = 1, nt
          implicit_linear%x(i,j) = local((j-1)*nt+i)
       end do
    end do
    do i = 1, nt
       lift_constant%x(i) = local(matrix_size+i)
    end do
    call neko_scratch_registry%relinquish_vector(effective_index)
    nullify(effective)
    deallocate(local,values)
  end subroutine rom_assemble_scalar_diffusion_petrov

  !> Form physical symmetric-strain components from native SEM velocity
  !! gradients. Input gradients are indexed (component, mode, derivative
  !! direction); output is (xx, yy, zz, xy, yz, xz).
  subroutine rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
       strain_modes, lift_strain)
    type(vector_t), intent(in) :: velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(inout) :: strain_modes(:, :), lift_strain(:)
    integer :: n, n_modes, mode, component, direction

    n_modes = size(velocity_gradients,2)
    if (size(velocity_gradients,1) /= 3 .or. size(velocity_gradients,3) /= 3 .or. &
         n_modes < 1 .or. size(lift_gradients,1) /= 3 .or. &
         size(lift_gradients,2) /= 3 .or. size(strain_modes,1) /= 6 .or. &
         size(strain_modes,2) /= n_modes .or. size(lift_strain) /= 6) &
         error stop 'ROM symmetric strain shape mismatch'
    n = velocity_gradients(1,1,1)%size()
    if (n < 1) error stop 'ROM symmetric strain contains empty vectors'
    do mode = 1, n_modes
       do component = 1, 3
          do direction = 1, 3
             if (velocity_gradients(component,mode,direction)%size() /= n) &
                  error stop 'ROM velocity gradient vector size mismatch'
          end do
       end do
    end do
    do component = 1, 3
       do direction = 1, 3
          if (lift_gradients(component,direction)%size() /= n) &
               error stop 'ROM lift gradient vector size mismatch'
       end do
    end do

    do mode = 1, n_modes
       do component = 1, 6
          if (strain_modes(component,mode)%size() /= n) call strain_modes(component,mode)%init(n)
       end do
       call vector_copy(strain_modes(1,mode), velocity_gradients(1,mode,1))
       call vector_copy(strain_modes(2,mode), velocity_gradients(2,mode,2))
       call vector_copy(strain_modes(3,mode), velocity_gradients(3,mode,3))
       call vector_add3(strain_modes(4,mode), velocity_gradients(1,mode,2), &
            velocity_gradients(2,mode,1))
       call vector_cmult(strain_modes(4,mode), 0.5_rp)
       call vector_add3(strain_modes(5,mode), velocity_gradients(2,mode,3), &
            velocity_gradients(3,mode,2))
       call vector_cmult(strain_modes(5,mode), 0.5_rp)
       call vector_add3(strain_modes(6,mode), velocity_gradients(1,mode,3), &
            velocity_gradients(3,mode,1))
       call vector_cmult(strain_modes(6,mode), 0.5_rp)
    end do

    do component = 1, 6
       if (lift_strain(component)%size() /= n) call lift_strain(component)%init(n)
    end do
    call vector_copy(lift_strain(1), lift_gradients(1,1))
    call vector_copy(lift_strain(2), lift_gradients(2,2))
    call vector_copy(lift_strain(3), lift_gradients(3,3))
    call vector_add3(lift_strain(4), lift_gradients(1,2), lift_gradients(2,1))
    call vector_cmult(lift_strain(4), 0.5_rp)
    call vector_add3(lift_strain(5), lift_gradients(2,3), lift_gradients(3,2))
    call vector_cmult(lift_strain(5), 0.5_rp)
    call vector_add3(lift_strain(6), lift_gradients(1,3), lift_gradients(3,1))
    call vector_cmult(lift_strain(6), 0.5_rp)
  end subroutine rom_build_symmetric_strains

  !> Form the trace-free symmetric strain S_d = sym(grad u) - I div(u)/3.
  !! Isotropic stress belongs in pressure/residual treatment, not the
  !! Boussinesq eddy-viscosity operator.
  subroutine rom_build_deviatoric_strains(velocity_gradients, lift_gradients, &
       strain_modes, lift_strain)
    type(vector_t), intent(in) :: velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(inout) :: strain_modes(:, :), lift_strain(:)
    type(vector_t) :: trace
    integer :: n, n_modes, mode

    n_modes = size(velocity_gradients,2)
    if (size(velocity_gradients,1) /= 3 .or. &
         size(velocity_gradients,3) /= 3 .or. n_modes < 1 .or. &
         size(lift_gradients,1) /= 3 .or. size(lift_gradients,2) /= 3 .or. &
         size(strain_modes,1) /= 6 .or. size(strain_modes,2) /= n_modes .or. &
         size(lift_strain) /= 6) error stop 'ROM deviatoric strain shape mismatch'
    n = velocity_gradients(1,1,1)%size()
    if (n < 1) error stop 'ROM deviatoric strain is empty'
    call trace%init(n)
    call rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)
    do mode = 1, n_modes
       call vector_add3(trace, strain_modes(1,mode), strain_modes(2,mode))
       call vector_add2(trace, strain_modes(3,mode))
       call vector_cmult(trace, -1.0_rp / 3.0_rp)
       call vector_add2(strain_modes(1,mode), trace)
       call vector_add2(strain_modes(2,mode), trace)
       call vector_add2(strain_modes(3,mode), trace)
    end do
    call vector_add3(trace, lift_strain(1), lift_strain(2))
    call vector_add2(trace, lift_strain(3))
    call vector_cmult(trace, -1.0_rp / 3.0_rp)
    call vector_add2(lift_strain(1), trace)
    call vector_add2(lift_strain(2), trace)
    call vector_add2(lift_strain(3), trace)
    call trace%free()
  end subroutine rom_build_deviatoric_strains

  !> Assemble one frozen URANS closure knot on the final, fixed F:F basis.
  !! The packed strain fields are S components in order xx, yy, zz, xy,
  !! yz, xz.  Thus 2*S_d(test):S_d(trial) uses factors 2 on diagonal entries
  !! and 4 on the three packed shear entries (both symmetric tensor entries).
  !! The scalar block and scalar lift receive the scalar metric exactly once.
  !! Outputs use the positive H contribution and positive lift convention:
  !! H = M - dt*L + dt*K and rhs = M*a + dt*(F - lift).
  subroutine rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
       closure_operator, closure_lift, kappa, scalar_gradients, &
       lift_scalar_gradient, scalar_weight)
    type(vector_t), intent(in) :: weights, nut, strain_modes(:, :), lift_strain(:)
    type(matrix_t), intent(inout) :: closure_operator
    type(vector_t), intent(inout) :: closure_lift
    type(vector_t), intent(in), optional :: kappa, scalar_gradients(:, :)
    type(vector_t), intent(in), optional :: lift_scalar_gradient(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    type(vector_t), pointer :: effective
    real(kind=rp), allocatable :: local(:), values(:)
    integer :: effective_index
    integer :: n, r, i, j, component, matrix_size
    logical :: has_scalar
    real(kind=rp) :: factor
    type(rom_contraction_batch_t) :: strain_tables(6), scalar_tables(3)

    n = weights%size(); r = size(strain_modes,2)
    if (n < 1 .or. nut%size() /= n .or. r < 1 .or. &
         size(strain_modes,1) /= 6 .or. size(lift_strain) /= 6) &
         error stop 'ROM URANS closure velocity shape mismatch'
    do component = 1, 6
       if (lift_strain(component)%size() /= n) &
            error stop 'ROM URANS closure lift strain vector size mismatch'
       do i = 1, r
          if (strain_modes(component,i)%size() /= n) &
               error stop 'ROM URANS closure strain vector size mismatch'
       end do
    end do
    ! CPU vectors have authoritative host storage. On device builds the mesh
    ! weights and closure coefficients are validated by their host owners
    ! before upload; never inspect a stale vector_t%x mirror here.
    if (NEKO_BCKND_DEVICE .eq. 0) then
       if (any(.not. ieee_is_finite(weights%x)) .or. any(weights%x <= 0.0_rp) .or. &
            any(.not. ieee_is_finite(nut%x)) .or. any(nut%x < 0.0_rp)) &
            error stop 'ROM URANS closure weights or nut are invalid'
    end if

    has_scalar = present(kappa) .or. present(scalar_gradients) .or. &
         present(lift_scalar_gradient) .or. present(scalar_weight)
    if (has_scalar) then
       if (.not. present(kappa) .or. .not. present(scalar_gradients) .or. &
            .not. present(lift_scalar_gradient) .or. .not. present(scalar_weight)) &
            error stop 'ROM URANS scalar closure arguments must be supplied together'
       if (kappa%size() /= n .or. size(scalar_gradients,1) /= r .or. &
            size(scalar_gradients,2) /= 3 .or. size(lift_scalar_gradient) /= 3 .or. &
            .not. ieee_is_finite(scalar_weight) .or. scalar_weight <= 0.0_rp) &
            error stop 'ROM URANS scalar closure shape/metric mismatch'
       do component = 1, 3
          if (lift_scalar_gradient(component)%size() /= n) &
               error stop 'ROM URANS scalar lift gradient vector size mismatch'
          do i = 1, r
             if (scalar_gradients(i,component)%size() /= n) &
                  error stop 'ROM URANS scalar gradient vector size mismatch'
          end do
       end do
       if (NEKO_BCKND_DEVICE .eq. 0) then
          if (any(.not. ieee_is_finite(kappa%x)) .or. any(kappa%x < 0.0_rp)) &
               error stop 'ROM URANS closure kappa is invalid'
       end if
    end if

    matrix_size = r*r
    allocate(local(matrix_size+r), values(r))
    local = 0.0_rp
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call vector_col3(effective, weights, nut)
    do component = 1, 6
       call strain_tables(component)%init(strain_modes(component,:))
    end do
    do component = 1, 6
       factor = 2.0_rp
       if (component > 3) factor = 4.0_rp
       do i = 1, r
          call strain_tables(component)%evaluate(strain_modes(component,i), &
               strain_modes(component,:), effective, values)
          do j = 1, r
             local((j-1)*r+i) = local((j-1)*r+i) + factor*values(j)
          end do
       end do
       call strain_tables(component)%evaluate(lift_strain(component), &
            strain_modes(component,:), effective, values)
       local(matrix_size+1:matrix_size+r) = local(matrix_size+1:matrix_size+r) + &
            factor*values
    end do

    if (has_scalar) then
       call vector_col3(effective, weights, kappa)
       call vector_cmult(effective, scalar_weight)
       do component = 1, 3
          call scalar_tables(component)%init(scalar_gradients(:,component))
       end do
       do component = 1, 3
          do i = 1, r
             call scalar_tables(component)%evaluate(scalar_gradients(i,component), &
                  scalar_gradients(:,component), effective, values)
             do j = 1, r
                local((j-1)*r+i) = local((j-1)*r+i) + values(j)
             end do
          end do
          call scalar_tables(component)%evaluate(lift_scalar_gradient(component), &
               scalar_gradients(:,component), effective, values)
          local(matrix_size+1:matrix_size+r) = &
               local(matrix_size+1:matrix_size+r) + values
       end do
       do component = 1, 3
          call scalar_tables(component)%free()
       end do
    end if
    do component = 1, 6
       call strain_tables(component)%free()
    end do

    ! Spatial contractions are rank-local on every backend and packed into
    ! one communicator collective.
    call rom_reduce_buffer(local, already_global=.false.)
    if (any(.not. ieee_is_finite(local))) &
         error stop 'non-finite ROM URANS closure reduced operator or lift'
    call closure_operator%init(r,r); call closure_lift%init(r)
    do j = 1, r
       do i = 1, r
          closure_operator%x(i,j) = local((j-1)*r+i)
       end do
    end do
    closure_lift%x = local(matrix_size+1:matrix_size+r)
    call neko_scratch_registry%relinquish_vector(effective_index)
    nullify(effective)
    deallocate(local, values)
  end subroutine rom_assemble_urans_closure

  !> Assemble scalar transport with trial velocity/scalar states and test
  !! scalar modes.  The scalar equation shares the Petrov test index with the
  !! coupled reduced state.
  subroutine rom_assemble_scalar_transport_petrov(weights, scalar_weight, &
       trial_velocity_modes, trial_scalar_modes, trial_velocity_gradients, &
       trial_scalar_gradients, test_scalar_modes, test_scalar_gradients, lift_velocity, scalar_lift, &
       lift_scalar_gradient, diffusivity, linear, constant, quadratic, implicit_linear, &
       include_diffusion)
    type(vector_t), intent(in) :: weights
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(in) :: trial_velocity_modes(:, :), trial_scalar_modes(:)
    type(vector_t), intent(in) :: trial_velocity_gradients(:, :, :)
    type(vector_t), intent(in) :: trial_scalar_gradients(:, :)
    type(vector_t), intent(in) :: test_scalar_modes(:)
    type(vector_t), intent(in) :: test_scalar_gradients(:, :)
    type(vector_t), intent(in) :: lift_velocity(:), scalar_lift, lift_scalar_gradient(:)
    type(vector_t), intent(in) :: diffusivity
    type(matrix_t), intent(inout) :: linear, implicit_linear
    type(vector_t), intent(inout) :: constant
    type(matrix_t), intent(inout), optional :: quadratic(:)
    logical, intent(in), optional :: include_diffusion
    type(vector_t), pointer :: effective, pointwise, product
    real(kind=rp), allocatable :: local_operators(:)
    integer :: effective_index, pointwise_index, product_index
    integer :: n, r, e, i, j, k, direction, q_count
    integer :: linear_offset, q_offset, implicit_offset
    logical :: add_diffusion

    n = weights%size(); r = size(trial_scalar_modes); e = size(test_scalar_modes)
    if (size(trial_velocity_modes,1) /= 3 .or. size(trial_velocity_modes,2) /= r .or. &
         e < 1 .or. size(trial_velocity_gradients,1) /= 3 .or. &
         size(trial_velocity_gradients,2) /= r .or. size(trial_velocity_gradients,3) /= 3 .or. &
         size(trial_scalar_gradients,1) /= r .or. size(trial_scalar_gradients,2) /= 3 .or. &
         size(test_scalar_gradients,1) /= e .or. size(test_scalar_gradients,2) /= 3 .or. &
         size(lift_velocity) /= 3 .or. &
         scalar_lift%size() /= n .or. &
         size(lift_scalar_gradient) /= 3 .or. diffusivity%size() /= n) then
       error stop 'ROM scalar transport shape mismatch'
    end if
    if (linear%get_nrows() /= e .or. linear%get_ncols() /= r .or. &
         implicit_linear%get_nrows() /= e .or. implicit_linear%get_ncols() /= r) then
       error stop 'ROM scalar transport operator shape mismatch'
    end if
    if (present(quadratic)) then
       if (size(quadratic) /= e) error stop 'ROM scalar transport quadratic shape mismatch'
       if (any([(quadratic(i)%get_nrows(), i=1,e)] /= r) .or. &
            any([(quadratic(i)%get_ncols(), i=1,e)] /= r)) &
            error stop 'ROM scalar transport quadratic shape mismatch'
    end if
    add_diffusion = .true.
    if (present(include_diffusion)) add_diffusion = include_diffusion
    call neko_scratch_registry%request_vector(effective, effective_index, n, .true.)
    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    effective = weights
    call vector_cmult(effective, scalar_weight)

    q_count = 0
    if (present(quadratic)) q_count = e*r*r
    linear_offset = e
    q_offset = linear_offset + e*r
    implicit_offset = q_offset + q_count
    allocate(local_operators(implicit_offset + e*r))
    local_operators = 0.0_rp

    ! The outputs are small host-owned reduced coefficients.  This routine
    ! accumulates the scalar block into the velocity operators assembled by
    ! the preceding routines, so their host values are intentionally retained.

    ! Lift--lift and lift--mode advection terms.  The lift--lift term must use
    ! grad(phi_L); using grad(phi_i) here would silently turn a constant
    ! residual into a state-dependent term and is not the Galerkin expansion
    ! of u.grad(phi).
    pointwise = 0.0_rp
    do direction = 1, 3
       call vector_col3(product, lift_velocity(direction), &
            lift_scalar_gradient(direction))
       call vector_add2(pointwise, product)
    end do
    do i = 1, e
       local_operators(i) = -rom_glsc3_assembly_contribution(test_scalar_modes(i), effective, pointwise)
    end do
    do j = 1, r
       pointwise = 0.0_rp
       do direction = 1, 3
          call vector_col3(product, trial_velocity_modes(direction,j), &
               lift_scalar_gradient(direction))
          call vector_add2(pointwise, product)
          call vector_col3(product, lift_velocity(direction), &
               trial_scalar_gradients(j,direction))
          call vector_add2(pointwise, product)
       end do
       do i = 1, e
          local_operators(linear_offset + (j-1)*e + i) = &
               -rom_glsc3_assembly_contribution(test_scalar_modes(i), effective, pointwise)
       end do
    end do

    ! Nonlinear scalar advection u_j.grad(phi_k).
    if (present(quadratic)) then
       do j = 1, r
          do k = 1, r
             pointwise = 0.0_rp
             do direction = 1, 3
                call vector_col3(product, trial_velocity_modes(direction,j), &
                     trial_scalar_gradients(k,direction))
                call vector_add2(pointwise, product)
             end do
             do i = 1, e
                local_operators(q_offset + (k-1)*r*e + (j-1)*e + i) = &
                     -rom_glsc3_assembly_contribution(test_scalar_modes(i), effective, pointwise)
             end do
          end do
       end do
    end if

    ! Scalar diffusion is implicit in the BDF1 map, exactly as the velocity
    ! diffusion assembled by rom_assemble_diffusion.
    if (add_diffusion) then
       call vector_col3(effective, weights, diffusivity)
       call vector_cmult(effective, scalar_weight)
       do j = 1, r
          do i = 1, e
             do direction = 1, 3
                local_operators(implicit_offset + (j-1)*e + i) = &
                     local_operators(implicit_offset + (j-1)*e + i) - &
                     rom_glsc3_assembly_contribution(test_scalar_gradients(i,direction), effective, &
                     trial_scalar_gradients(j,direction))
             end do
          end do
       end do
       do i = 1, e
          do direction = 1, 3
             ! The lift diffusion is a state-independent residual term.  It
             ! belongs in the explicit constant vector; fixed_implicit is
             ! reserved for the homogeneous scalar fluctuation.
             local_operators(i) = local_operators(i) - &
                  rom_glsc3_assembly_contribution(test_scalar_gradients(i,direction), effective, &
                  lift_scalar_gradient(direction))
          end do
       end do
    end if
    call rom_reduce_buffer(local_operators, already_global=.false.)
    do i = 1, e
       constant%x(i) = constant%x(i) + local_operators(i)
    end do
    do j = 1, r
       do i = 1, e
          linear%x(i,j) = linear%x(i,j) + &
               local_operators(linear_offset + (j-1)*e + i)
          implicit_linear%x(i,j) = implicit_linear%x(i,j) + &
               local_operators(implicit_offset + (j-1)*e + i)
       end do
    end do
    if (present(quadratic)) then
       do k = 1, r
          do j = 1, r
             do i = 1, e
                quadratic(i)%x(j,k) = quadratic(i)%x(j,k) + &
                     local_operators(q_offset + (k-1)*r*e + (j-1)*e + i)
             end do
          end do
       end do
    end if
    call neko_scratch_registry%relinquish_vector([effective_index, pointwise_index, &
         product_index])
    nullify(effective); nullify(pointwise); nullify(product)
    deallocate(local_operators)
  end subroutine rom_assemble_scalar_transport_petrov

  !> Assemble a rectangular block of nonlinear scalar transport.
  !! Sign convention matches the explicit negative weak residual used by the
  !! ordinary ROM scalar transport operator.
  subroutine rom_assemble_scalar_transport_cross_petrov(weights, scalar_weight, &
       advect_velocity_modes, state_scalar_gradients, test_scalar_modes, quadratic)
    type(vector_t), intent(in) :: weights, advect_velocity_modes(:, :)
    type(vector_t), intent(in) :: state_scalar_gradients(:, :), test_scalar_modes(:)
    real(kind=rp), intent(in) :: scalar_weight
    type(matrix_t), intent(inout) :: quadratic(:)
    type(vector_t), pointer :: pointwise, product
    integer :: pointwise_index, product_index
    integer :: n, na, ns, e, a, s, direction, test
    real(kind=rp), allocatable :: values(:)
    type(rom_contraction_batch_t) :: test_table

    n = weights%size(); na = size(advect_velocity_modes,2)
    ns = size(state_scalar_gradients,1); e = size(test_scalar_modes)
    if (na < 1 .or. ns < 1 .or. e < 1 .or. scalar_weight <= 0.0_rp .or. &
         size(advect_velocity_modes,1) /= 3 .or. &
         size(state_scalar_gradients,2) /= 3 .or. size(quadratic) /= e) &
         error stop 'ROM cross scalar transport shape mismatch'
    do test = 1, e
       if (allocated(quadratic(test)%x)) call quadratic(test)%free()
       call quadratic(test)%init(na,ns)
       quadratic(test)%x = 0.0_rp
    end do
    call neko_scratch_registry%request_vector(pointwise, pointwise_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    allocate(values(e))
    call test_table%init(test_scalar_modes)
    do a = 1, na
       do s = 1, ns
          pointwise = 0.0_rp
          do direction = 1, 3
             call vector_col3(product, advect_velocity_modes(direction,a), &
                  state_scalar_gradients(s,direction))
             call vector_add2(pointwise,product)
          end do
          call test_table%evaluate(pointwise, test_scalar_modes, weights, values)
          do test = 1, e
             quadratic(test)%x(a,s) = -scalar_weight * values(test)
          end do
       end do
    end do
    call rom_reduce_matrix_tensor(quadratic)
    deallocate(values)
    call test_table%free()
    call neko_scratch_registry%relinquish_vector([pointwise_index,product_index])
    nullify(pointwise,product)
  end subroutine rom_assemble_scalar_transport_cross_petrov

end module rom_assembly
