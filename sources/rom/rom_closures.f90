!> Runtime owner for the frozen URANS closure contribution to the reduced ROM.
!! Reference fields are held only between stream reception and projection.
!! Reduced knot operators and lifts then remain owned here for the BDF1
!! integrator and its exact discrete adjoint.
module rom_closures
  use num_types, only: rp
  use field, only: field_t
  use device, only: HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE
  use vector, only: vector_t
  use matrix, only: matrix_t
  use neko_ext, only: field_to_vector
  use rom_assembly, only: rom_build_symmetric_strains, rom_assemble_urans_closure
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  type, public :: rom_urans_closure_t
     real(kind=rp) :: integration_start_rel = 0.0_rp
     real(kind=rp), allocatable :: knot_times(:)
     type(matrix_t), allocatable :: reduced_operator(:)
     type(vector_t), allocatable :: lift(:)
     type(field_t), allocatable :: reference_fields(:)
     integer :: fields_per_knot = 0
     integer :: outer_id = -1
     logical :: ready = .false.
   contains
     procedure, public :: init_reduced => rom_urans_closure_init_reduced
     procedure, public :: init => rom_urans_closure_init_reduced
     procedure, public :: free => rom_urans_closure_free
     procedure, public :: validate_shape => rom_urans_closure_validate_shape
     procedure, public :: interpolate => rom_urans_closure_interpolate
     procedure, public :: has_reference => rom_urans_closure_has_reference
     procedure, public :: mark_received => rom_urans_closure_mark_received
     procedure, public :: project => rom_urans_closure_project
  end type rom_urans_closure_t

contains

  !> Copy reduced operators and lifts into closure-owned host containers.
  subroutine rom_urans_closure_init_reduced(this, integration_start_rel, knot_times, &
       reduced_operator, lift)
    class(rom_urans_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: integration_start_rel, knot_times(:)
    real(kind=rp), intent(in) :: reduced_operator(:,:,:), lift(:,:)
    integer :: n, n_knots, knot

    n = size(reduced_operator, 1)
    n_knots = size(knot_times)
    if (n < 1 .or. size(reduced_operator, 2) /= n .or. n_knots < 1 .or. &
         size(reduced_operator, 3) /= n_knots .or. &
         size(lift, 1) /= n .or. size(lift, 2) /= n_knots) &
         error stop 'ROM URANS closure data has inconsistent dimensions'
    if (allocated(this%reduced_operator)) then
       do knot = 1, size(this%reduced_operator)
          call this%reduced_operator(knot)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do knot = 1, size(this%lift)
          call this%lift(knot)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = integration_start_rel
    this%knot_times = knot_times
    allocate(this%reduced_operator(n_knots), this%lift(n_knots))
    do knot = 1, n_knots
       call this%reduced_operator(knot)%init(n, n)
       call this%lift(knot)%init(n)
       this%reduced_operator(knot)%x = reduced_operator(:,:,knot)
       this%lift(knot)%x = lift(:,knot)
    end do
    call this%validate_shape(n)
    this%ready = .true.
  end subroutine rom_urans_closure_init_reduced

  !> Release both pending full-space data and reduced closure contributions.
  subroutine rom_urans_closure_free(this)
    class(rom_urans_closure_t), intent(inout) :: this
    integer :: i
    if (allocated(this%reduced_operator)) then
       do i = 1, size(this%reduced_operator)
          call this%reduced_operator(i)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do i = 1, size(this%lift)
          call this%lift(i)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%reference_fields)) then
       do i = 1, size(this%reference_fields)
          call this%reference_fields(i)%free()
       end do
       deallocate(this%reference_fields)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = 0.0_rp
    this%fields_per_knot = 0
    this%outer_id = -1
    this%ready = .false.
  end subroutine rom_urans_closure_free

  !> Validate frozen reduced knot dimensions, ordering and finite values.
  subroutine rom_urans_closure_validate_shape(this, n_state)
    class(rom_urans_closure_t), intent(in) :: this
    integer, intent(in) :: n_state
    integer :: n_knots, knot

    if (.not. ieee_is_finite(this%integration_start_rel)) &
         error stop 'non-finite ROM BDF1 closure integration start'
    if (.not. allocated(this%knot_times) .or. &
         .not. allocated(this%reduced_operator) .or. .not. allocated(this%lift)) &
         error stop 'ROM BDF1 closure is not initialized'
    n_knots = size(this%knot_times)
    if (n_knots < 1 .or. size(this%reduced_operator) /= n_knots .or. &
         size(this%lift) /= n_knots) error stop 'ROM BDF1 closure knot count mismatch'
    if (any(.not. ieee_is_finite(this%knot_times))) &
         error stop 'non-finite ROM BDF1 closure knot time'
    do knot = 1, n_knots
       if (knot > 1) then
          if (this%knot_times(knot) <= this%knot_times(knot-1)) &
               error stop 'ROM BDF1 closure knot times must be strictly increasing'
       end if
       if (this%reduced_operator(knot)%get_nrows() /= n_state .or. &
            this%reduced_operator(knot)%get_ncols() /= n_state .or. &
            this%lift(knot)%size() /= n_state) &
            error stop 'ROM BDF1 closure operator dimensions mismatch'
       if (any(.not. ieee_is_finite(this%reduced_operator(knot)%x)) .or. &
            any(.not. ieee_is_finite(this%lift(knot)%x))) &
            error stop 'non-finite ROM BDF1 closure operator or lift'
    end do
  end subroutine rom_urans_closure_validate_shape

  !> Interpolate with endpoint holds at physical time relative to integration start.
  subroutine rom_urans_closure_interpolate(this, time_rel, reduced_operator, lift)
    class(rom_urans_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_rel
    real(kind=rp), intent(out) :: reduced_operator(:,:), lift(:)
    integer :: n_knots, lower, upper, middle
    real(kind=rp) :: fraction

    if (.not. ieee_is_finite(time_rel)) error stop 'non-finite ROM BDF1 closure query time'
    n_knots = size(this%knot_times)
    if (time_rel <= this%knot_times(1)) then
       reduced_operator = this%reduced_operator(1)%x
       lift = this%lift(1)%x
       return
    else if (time_rel >= this%knot_times(n_knots)) then
       reduced_operator = this%reduced_operator(n_knots)%x
       lift = this%lift(n_knots)%x
       return
    end if
    lower = 1
    upper = n_knots
    do while (upper - lower > 1)
       middle = lower + (upper - lower) / 2
       if (this%knot_times(middle) <= time_rel) then
          lower = middle
       else
          upper = middle
       end if
    end do
    fraction = (time_rel - this%knot_times(lower)) / &
         (this%knot_times(upper) - this%knot_times(lower))
    reduced_operator = (1.0_rp - fraction) * this%reduced_operator(lower)%x + &
         fraction * this%reduced_operator(upper)%x
    lift = (1.0_rp - fraction) * this%lift(lower)%x + &
         fraction * this%lift(upper)%x
  end subroutine rom_urans_closure_interpolate

  logical function rom_urans_closure_has_reference(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_has_reference = allocated(this%reference_fields)
  end function rom_urans_closure_has_reference

  !> Bind metadata to fields received through the existing recovery adapter.
  subroutine rom_urans_closure_mark_received(this, fields_per_knot, outer_id)
    class(rom_urans_closure_t), intent(inout) :: this
    integer, intent(in) :: fields_per_knot, outer_id
    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure metadata set before reference reception'
    if (fields_per_knot < 1 .or. size(this%reference_fields) /= &
         size(this%knot_times)*fields_per_knot .or. outer_id < 0) &
         error stop 'URANS closure received-field metadata is inconsistent'
    this%fields_per_knot = fields_per_knot
    this%outer_id = outer_id
    this%ready = .false.
  end subroutine rom_urans_closure_mark_received

  !> Project streamed coefficient fields onto the fixed basis and own the knots.
  subroutine rom_urans_closure_project(this, weights, velocity_gradients, &
       lift_gradients, scalar_gradients, lift_scalar_gradients, scalar_weight)
    class(rom_urans_closure_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(in), optional :: scalar_gradients(:, :), lift_scalar_gradients(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    type(vector_t), allocatable :: strain_modes(:, :), lift_strain(:)
    type(vector_t) :: nut, kappa, closure_lift
    type(matrix_t) :: closure_operator
    real(kind=rp), allocatable :: reduced_operators(:, :, :), reduced_lifts(:, :)
    real(kind=rp), allocatable :: knot_times_copy(:)
    integer :: r, n, n_knots, knot, i, c, field_index, expected_fields
    logical :: has_scalar

    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure projection has no received reference fields'
    n = weights%size()
    r = size(velocity_gradients, 2)
    n_knots = size(this%knot_times)
    expected_fields = 1 + merge(1, 0, present(scalar_gradients))
    has_scalar = present(scalar_gradients) .or. present(lift_scalar_gradients) .or. &
         present(scalar_weight)
    if (n_knots < 1 .or. this%fields_per_knot /= expected_fields .or. &
         size(this%reference_fields) /= n_knots*expected_fields .or. this%outer_id < 0) &
         error stop 'URANS closure handoff metadata changed before projection'
    if (r < 1 .or. n < 1) error stop 'URANS closure projection has an empty basis/layout'
    if (has_scalar .and. (.not. present(scalar_gradients) .or. &
         .not. present(lift_scalar_gradients) .or. .not. present(scalar_weight))) &
         error stop 'URANS scalar closure projection arguments must be supplied together'

    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1, 6
       call lift_strain(c)%init(n)
       do i = 1, r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_symmetric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)

    allocate(reduced_operators(r,r,n_knots), reduced_lifts(r,n_knots))
    call nut%init(n)
    if (has_scalar) call kappa%init(n)
    do knot = 1, n_knots
       field_index = (knot - 1) * expected_fields + 1
       if (NEKO_BCKND_DEVICE .eq. 1) call &
            this%reference_fields(field_index)%copy_from(HOST_TO_DEVICE, sync=.true.)
       call field_to_vector(nut, this%reference_fields(field_index))
       if (has_scalar) then
          if (NEKO_BCKND_DEVICE .eq. 1) call &
               this%reference_fields(field_index + 1)%copy_from(HOST_TO_DEVICE, sync=.true.)
          call field_to_vector(kappa, this%reference_fields(field_index + 1))
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift, kappa, scalar_gradients, &
               lift_scalar_gradients, scalar_weight)
       else
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift)
       end if
       reduced_operators(:,:,knot) = closure_operator%x
       reduced_lifts(:,knot) = closure_lift%x
       call closure_operator%free()
       call closure_lift%free()
    end do
    ! init_reduced replaces this%knot_times, so never pass the owned array as
    ! its own input. Keep the streamed time coordinates alive through the copy.
    knot_times_copy = this%knot_times
    call this%init_reduced(0.0_rp, knot_times_copy, reduced_operators, reduced_lifts)

    ! The reduced knot operators are now the only ROM consumer of these fields.
    do i = 1, size(this%reference_fields)
       call this%reference_fields(i)%free()
    end do
    deallocate(this%reference_fields)
    call nut%free()
    if (has_scalar) call kappa%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes, lift_strain, reduced_operators, reduced_lifts, knot_times_copy)
  end subroutine rom_urans_closure_project

end module rom_closures
