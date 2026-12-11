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
  use lapack_interfaces, only: dgesvd
  use utils, only: neko_error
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

  !> Calibrated temporal defect contribution and its fitting evidence.
  !! The online ROM consumes explicit_operator and (when enabled)
  !! history_operator; fitting arrays live here only until diagnostics export.
  type, public :: rom_memory_closure_t
     logical :: use_history = .true.
     real(kind=rp) :: tau = 0.1_rp
     real(kind=rp) :: relative_ridge = 0.01_rp
     real(kind=rp) :: relative_error = 0.0_rp
     integer :: retained_rank = 0
     real(kind=rp), allocatable :: explicit_operator(:,:), history_operator(:,:)
     real(kind=rp), allocatable :: singular_values(:), fit_times(:)
     real(kind=rp), allocatable :: fit_reference(:,:), target(:,:), predicted(:,:)
   contains
     procedure, public :: fit => rom_memory_closure_fit
     procedure, public :: clear_fit_data => rom_memory_closure_clear_fit_data
     procedure, public :: free => rom_memory_closure_free
  end type rom_memory_closure_t

  !> Frozen scalar eddy-viscosity contribution shared by both ROM models.
  type, public :: rom_eddy_viscosity_closure_t
     real(kind=rp) :: requested_ratio = 0.0_rp
     real(kind=rp) :: max_ratio = 20.0_rp
     real(kind=rp) :: ratio = 0.0_rp
     real(kind=rp) :: fit_error = -1.0_rp
     logical :: contributes_to_objective = .true.
     logical :: calibrated = .false.
   contains
     procedure, public :: add_operator => rom_eddy_viscosity_add_operator
     procedure, public :: energy => rom_eddy_viscosity_energy
  end type rom_eddy_viscosity_closure_t

contains

  !> Fit the existing IMEX-BDF1 temporal defect on the projected reference.
  !! This is the same truncated-SVD/Tikhonov calculation previously held in
  !! rom_problem; the owner now retains both runtime operators and diagnostics.
  subroutine rom_memory_closure_fit(this, mass, constant, linear, implicit_linear, &
       quadratic, initial, dt, n_steps, times, reference, indices)
    class(rom_memory_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: mass(:,:), constant(:), linear(:,:), implicit_linear(:,:)
    type(matrix_t), intent(in) :: quadratic(:)
    real(kind=rp), intent(in) :: initial(:), dt, times(:), reference(:,:)
    integer, intent(in) :: n_steps, indices(:)
    real(kind=rp), allocatable :: x(:,:), x_svd(:,:), u(:,:), vt(:,:), work(:)
    real(kind=rp), allocatable :: z(:), residual(:), defect(:), step_matrix(:,:), fitted(:,:), coeff(:)
    real(kind=rp) :: alpha, beta, t, frac, tol, sigma, factor, denominator
    integer :: r, rf, nf, nt, ns, k, i, j, q, info, lwork

    call this%free()
    r=size(constant); rf=size(indices); nf=merge(2*rf,rf,this%use_history); nt=size(times)
    if (r<1 .or. size(mass,1)/=r .or. size(mass,2)/=r .or. &
         size(linear,1)/=r .or. size(linear,2)/=r .or. &
         size(implicit_linear,1)/=r .or. size(implicit_linear,2)/=r .or. &
         size(initial)/=r .or. size(quadratic)/=r .or. rf<1 .or. nt<2 .or. &
         n_steps<1 .or. dt<=0.0_rp .or. .not. ieee_is_finite(this%relative_ridge) .or. &
         this%relative_ridge<0.0_rp .or. any(indices<1) .or. any(indices>r) .or. &
         any(shape(reference)/=[r,nt])) call neko_error('invalid memory regression dimensions')
    if (this%use_history) then
       if (.not. ieee_is_finite(this%tau) .or. this%tau<=0.0_rp) &
            call neko_error('invalid memory regression timescale')
    end if
    do i=1,rf
       if (count(indices==indices(i))/=1) call neko_error('duplicate memory regression index')
    end do
    if (any(times(2:nt)<=times(1:nt-1))) call neko_error('memory reference times must increase')
    tol=max(100.0_rp*epsilon(1.0_rp)*max(1.0_rp,abs(times(nt))),1.0e-6_rp*dt)
    if (abs(times(1))>tol) call neko_error('memory fit requires an initial POD snapshot at t=0')
    ns=min(n_steps,int((times(nt)+tol)/dt))
    if (ns<nf .or. nt<nf+1) call neko_error('insufficient POD samples for memory regression')
    allocate(this%fit_times(ns+1),this%fit_reference(r,ns+1), &
         this%target(rf,ns),this%predicted(rf,ns))
    allocate(x(nf,ns),x_svd(nf,ns),u(nf,nf),vt(nf,ns), &
         this%singular_values(nf),work(1))
    allocate(residual(r),defect(r),step_matrix(r,r),fitted(rf,nf),coeff(rf))
    if (this%use_history) then
       allocate(z(rf))
       alpha=this%tau/(this%tau+dt); beta=dt/(this%tau+dt)
       z=initial(indices)
    end if
    this%fit_times(1)=0.0_rp; this%fit_reference(:,1)=initial
    j=1
    do k=2,ns+1
       t=real(k-1,rp)*dt
       do while (j<nt-1)
          if (times(j+1)>=t) exit
          j=j+1
       end do
       frac=max(0.0_rp,min(1.0_rp,(t-times(j))/(times(j+1)-times(j))))
       this%fit_times(k)=t
       this%fit_reference(:,k)=(1.0_rp-frac)*reference(:,j)+frac*reference(:,j+1)
    end do
    step_matrix=mass-dt*implicit_linear
    do k=1,ns
       x(1:rf,k)=this%fit_reference(indices,k)
       if (this%use_history) x(rf+1:nf,k)=z-this%fit_reference(indices,k)
       residual=constant+matmul(linear,this%fit_reference(:,k))
       do i=1,r
          residual(i)=residual(i)+dot_product(this%fit_reference(:,k), &
               matmul(quadratic(i)%x,this%fit_reference(:,k)))
       end do
       defect=(matmul(step_matrix,this%fit_reference(:,k+1))- &
            matmul(mass,this%fit_reference(:,k)))/dt-residual
       this%target(:,k)=defect(indices)
       if (this%use_history) z=alpha*z+beta*this%fit_reference(indices,k+1)
    end do
    if (any(.not. ieee_is_finite(x)) .or. any(.not. ieee_is_finite(this%target))) &
         call neko_error('non-finite memory training data')
    x_svd=x; lwork=-1
    call dgesvd('A','S',nf,ns,x_svd,nf,this%singular_values,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. .not. ieee_is_finite(work(1))) call neko_error('memory SVD query failed')
    lwork=max(1,ceiling(work(1))); deallocate(work); allocate(work(lwork))
    x_svd=x
    call dgesvd('A','S',nf,ns,x_svd,nf,this%singular_values,u,nf,vt,nf,work,lwork,info)
    if (info/=0 .or. any(.not. ieee_is_finite(this%singular_values))) &
         call neko_error('memory SVD failed')
    sigma=this%singular_values(1)
    if (sigma<=tiny(1.0_rp)) call neko_error('zero memory feature rank')
    tol=epsilon(1.0_rp)*real(max(nf,ns),rp)*sigma
    this%retained_rank=count(this%singular_values>tol)
    fitted=0.0_rp
    do q=1,this%retained_rank
       factor=(this%singular_values(q)/sigma)/ &
            ((this%singular_values(q)/sigma)**2+this%relative_ridge**2)/sigma
       coeff=factor*matmul(this%target,vt(q,:))
       do j=1,nf
          fitted(:,j)=fitted(:,j)+coeff*u(j,q)
       end do
    end do
    allocate(this%explicit_operator(r,r),this%history_operator(r,rf))
    this%explicit_operator=0.0_rp; this%history_operator=0.0_rp
    do j=1,rf
       this%explicit_operator(indices,indices(j))=fitted(:,j)
       if (this%use_history) this%history_operator(indices,j)=fitted(:,rf+j)
    end do
    this%predicted=matmul(fitted,x)
    denominator=sqrt(sum(this%target**2))
    this%relative_error=sqrt(sum((this%target-this%predicted)**2))
    if (denominator>0.0_rp) this%relative_error=this%relative_error/denominator
    if (any(.not. ieee_is_finite(this%explicit_operator)) .or. &
         any(.not. ieee_is_finite(this%history_operator))) &
         call neko_error('non-finite fitted memory closure')
  end subroutine rom_memory_closure_fit

  subroutine rom_memory_closure_clear_fit_data(this)
    class(rom_memory_closure_t), intent(inout) :: this
    if (allocated(this%singular_values)) deallocate(this%singular_values)
    if (allocated(this%fit_times)) deallocate(this%fit_times)
    if (allocated(this%fit_reference)) deallocate(this%fit_reference)
    if (allocated(this%target)) deallocate(this%target)
    if (allocated(this%predicted)) deallocate(this%predicted)
  end subroutine rom_memory_closure_clear_fit_data

  subroutine rom_memory_closure_free(this)
    class(rom_memory_closure_t), intent(inout) :: this
    call this%clear_fit_data()
    if (allocated(this%explicit_operator)) deallocate(this%explicit_operator)
    if (allocated(this%history_operator)) deallocate(this%history_operator)
    this%relative_error=0.0_rp
    this%retained_rank=0
  end subroutine rom_memory_closure_free

  !> Add the frozen eddy-viscosity multiple to a molecular implicit block.
  subroutine rom_eddy_viscosity_add_operator(this, molecular, candidate)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    type(matrix_t), intent(in) :: molecular
    type(matrix_t), intent(inout) :: candidate
    if (any(shape(molecular%x) /= shape(candidate%x))) &
         error stop 'ROM eddy-viscosity operator shape mismatch'
    if (this%ratio > 0.0_rp) candidate%x = candidate%x + this%ratio*molecular%x
  end subroutine rom_eddy_viscosity_add_operator

  !> Return the modeled homogeneous viscous energy in the objective norm.
  pure function rom_eddy_viscosity_energy(this, state, viscous_quadratic, domain) result(value)
    class(rom_eddy_viscosity_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: state(:), viscous_quadratic(:,:), domain
    real(kind=rp) :: value
    value = 0.0_rp
    if (this%ratio > 0.0_rp) value = 0.5_rp*this%ratio* &
         dot_product(state,matmul(viscous_quadratic,state))/max(domain,tiny(1.0_rp))
  end function rom_eddy_viscosity_energy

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
