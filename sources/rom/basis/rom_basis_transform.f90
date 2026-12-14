!> Runtime-selected pointwise ROM basis transformation operations.
!!
!! The transform owns the complete velocity-column contract and delegates
!! spatial projection and vector-potential kernels to their existing discrete
!! Neko-backed owners. Scalar and pointwise operations remain stateless.
module rom_basis_transform
  use num_types, only: rp
  use vector, only: vector_t
  use field, only: field_t
  use fluid_pnpn, only: fluid_pnpn_t
  use rom_vector_potential, only: rom_vector_potential_t
  use rom_basis_projection, only: rom_project_velocity_column, &
       rom_project_velocity_cotangent
  use operators, only: grad
  use neko_ext, only: field_to_vector, vector_to_field
  use vector_math, only: vector_copy, vector_col2, vector_col3, &
       vector_invcol2, vector_add2s2, vector_add2, vector_absval, &
       vector_glmax, vector_glmin, vector_glsc3, vector_cmult, vector_cadd
  use neko_config, only: NEKO_BCKND_DEVICE
  use logger, only: neko_log
  use mpi_f08, only: MPI_WTIME
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: rom_basis_transform_t, rom_none_basis_transform_t
  public :: rom_algebraic_basis_transform_t, rom_projected_basis_transform_t
  public :: rom_vector_potential_basis_transform_t

  type, abstract :: rom_basis_transform_t
     ! Immutable outer-reference design field used by adaptive forward maps.
     type(vector_t) :: reference_D
   contains
     procedure :: set_reference_design => rom_transform_set_reference_design
     procedure :: set_reference_design_vector => rom_transform_set_reference_design_vector
     procedure :: free_reference_design => rom_transform_free_reference_design
     procedure :: prepare_candidate_design => rom_transform_prepare_candidate_design
     procedure :: prepare_pullback_factors => rom_transform_prepare_pullback_factors
     procedure :: requires_transform_factor => rom_transform_requires_transform_factor
     procedure :: requires_velocity_diagnostics => &
          rom_transform_requires_velocity_diagnostics
     procedure :: prepare_reference_modes => rom_transform_prepare_reference_modes
     procedure :: free_reference_modes => rom_transform_free_reference_modes
     procedure(rom_transform_apply), deferred :: apply
     procedure(rom_transform_pullback), deferred :: pullback
     procedure :: apply_velocity_column => rom_transform_apply_velocity_column
     procedure :: pullback_velocity_column => rom_transform_pullback_velocity_column
  end type rom_basis_transform_t

  type, extends(rom_basis_transform_t) :: rom_none_basis_transform_t
   contains
     procedure :: apply => rom_none_apply
     procedure :: pullback => rom_none_pullback
  end type rom_none_basis_transform_t

  type, extends(rom_basis_transform_t) :: rom_algebraic_basis_transform_t
   contains
     procedure :: apply => rom_algebraic_apply
     procedure :: pullback => rom_algebraic_pullback
  end type rom_algebraic_basis_transform_t

  type, extends(rom_algebraic_basis_transform_t) :: rom_projected_basis_transform_t
   contains
     procedure :: apply_velocity_column => rom_projected_apply_velocity_column
     procedure :: pullback_velocity_column => rom_projected_pullback_velocity_column
  end type rom_projected_basis_transform_t

  type, extends(rom_algebraic_basis_transform_t) :: rom_vector_potential_basis_transform_t
     type(rom_vector_potential_t) :: potential
     integer, allocatable :: forward_map(:), test_map(:)
   contains
     procedure :: prepare_pullback_factors => rom_vp_prepare_pullback_factors
     procedure :: requires_transform_factor => rom_vp_requires_transform_factor
     procedure :: requires_velocity_diagnostics => &
          rom_vp_requires_velocity_diagnostics
     procedure :: apply_velocity_column => rom_vp_apply_velocity_column
     procedure :: pullback_velocity_column => rom_vp_pullback_velocity_column
     procedure :: prepare_reference_modes => rom_vp_prepare_reference_modes
     procedure :: free_reference_modes => rom_vp_free_reference_modes
     procedure :: prepare_reference => rom_vp_prepare_reference
     procedure :: free_reference => rom_vp_free_reference
  end type rom_vector_potential_basis_transform_t

  abstract interface
     subroutine rom_transform_apply(this, reference_mode, factor, active_mode)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, factor
       type(vector_t), intent(inout) :: active_mode
     end subroutine rom_transform_apply

     subroutine rom_transform_pullback(this, reference_mode, mode_cotangent, &
          inverse_candidate_D2, weights, work_a, work_b, total, density, &
          unweight_density)
       import :: rom_basis_transform_t, vector_t
       class(rom_basis_transform_t), intent(in) :: this
       type(vector_t), intent(in) :: reference_mode, mode_cotangent
       type(vector_t), intent(in) :: inverse_candidate_D2, weights
       type(vector_t), intent(inout) :: work_a, work_b, total, density
       logical, intent(in) :: unweight_density
     end subroutine rom_transform_pullback
  end interface

contains

  logical function rom_transform_requires_transform_factor(this)
    class(rom_basis_transform_t), intent(in) :: this
    rom_transform_requires_transform_factor = .false.
  end function rom_transform_requires_transform_factor

  logical function rom_vp_requires_transform_factor(this)
    class(rom_vector_potential_basis_transform_t), intent(in) :: this
    rom_vp_requires_transform_factor = .true.
  end function rom_vp_requires_transform_factor

  logical function rom_transform_requires_velocity_diagnostics(this)
    class(rom_basis_transform_t), intent(in) :: this
    rom_transform_requires_velocity_diagnostics = .false.
  end function rom_transform_requires_velocity_diagnostics

  logical function rom_vp_requires_velocity_diagnostics(this)
    class(rom_vector_potential_basis_transform_t), intent(in) :: this
    rom_vp_requires_velocity_diagnostics = .true.
  end function rom_vp_requires_velocity_diagnostics

  !> Prepare the pointwise factors used by adaptive design transposes.
  !! The common inverse-square factor is tau/(1+tau*chi)^2. Concrete
  !! transformations add any method-specific derivative factors.
  subroutine rom_transform_prepare_pullback_factors(this, chi, tau, candidate_D, &
       inverse_candidate_D2, product, transform_factor)
    class(rom_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: chi
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: candidate_D, inverse_candidate_D2, product
    type(vector_t), intent(inout), optional :: transform_factor
    if (chi%size() < 1 .or. candidate_D%size() /= chi%size() .or. &
         inverse_candidate_D2%size() /= chi%size() .or. product%size() /= chi%size()) &
         call neko_error('adaptive transform pullback factor dimensions are inconsistent')
    if (.not. ieee_is_finite(tau) .or. tau < 0.0_rp) &
         call neko_error('adaptive transform pullback tau must be finite and nonnegative')
    call vector_copy(candidate_D,chi)
    call vector_cmult(candidate_D,tau)
    call vector_cadd(candidate_D,1.0_rp)
    call vector_copy(product,candidate_D)
    call vector_col2(product,candidate_D)
    inverse_candidate_D2 = 1.0_rp
    call vector_invcol2(inverse_candidate_D2,product)
    call vector_cmult(inverse_candidate_D2,tau)
    if (present(transform_factor)) transform_factor = 0.0_rp
  end subroutine rom_transform_prepare_pullback_factors

  subroutine rom_vp_prepare_pullback_factors(this, chi, tau, candidate_D, &
       inverse_candidate_D2, product, transform_factor)
    class(rom_vector_potential_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: chi
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: candidate_D, inverse_candidate_D2, product
    type(vector_t), intent(inout), optional :: transform_factor
    call rom_transform_prepare_pullback_factors(this,chi,tau,candidate_D, &
         inverse_candidate_D2,product)
    if (.not. present(transform_factor)) call neko_error( &
         'vector-potential pullback factors require a transform workspace')
    if (transform_factor%size() /= chi%size() .or. &
         this%reference_D%size() /= chi%size()) call neko_error( &
         'vector-potential pullback reference size mismatch')
    call vector_copy(transform_factor,this%reference_D)
    call vector_invcol2(transform_factor,candidate_D)
    call vector_cadd(transform_factor,-1.0_rp)
  end subroutine rom_vp_prepare_pullback_factors

  !> Default transforms need no spatial reference cache beyond reference_D.
  subroutine rom_transform_prepare_reference_modes(this, fluid, forward_modes, &
       test_modes, weights, construction_seconds, solve_count)
    class(rom_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: forward_modes(:,:), test_modes(:,:), weights
    real(kind=rp), intent(out) :: construction_seconds
    integer, intent(out) :: solve_count
    construction_seconds = 0.0_rp
    solve_count = 0
  end subroutine rom_transform_prepare_reference_modes

  subroutine rom_transform_free_reference_modes(this)
    class(rom_basis_transform_t), intent(inout) :: this
  end subroutine rom_transform_free_reference_modes

  !> Form the candidate design factors consumed by a basis transformation.
  !! The optional factor is used by vector-potential maps, whose Poisson
  !! correction is driven by the change from unit scaling.
  subroutine rom_transform_prepare_candidate_design(this, mapped, tau, &
       ratio, reference_difference, project_candidate, transform_factor)
    class(rom_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: mapped
    real(kind=rp), intent(in) :: tau
    type(vector_t), intent(inout) :: ratio, reference_difference
    logical, intent(out) :: project_candidate
    type(vector_t), intent(inout), optional :: transform_factor
    real(kind=rp) :: candidate_min, candidate_max, difference_norm

    if (mapped%size() /= this%reference_D%size() .or. &
         ratio%size() /= mapped%size() .or. &
         reference_difference%size() /= mapped%size()) &
         call neko_error('basis transform candidate design sizes are inconsistent')
    ! Reuse reference_difference as the temporary D=1+tau*chi field. Once
    ! ratio is formed, overwrite it with |D-D_ref| for the projection decision.
    call vector_copy(reference_difference,mapped)
    call vector_cmult(reference_difference,tau)
    call vector_cadd(reference_difference,1.0_rp)
    candidate_min = vector_glmin(reference_difference)
    candidate_max = vector_glmax(reference_difference)
    if (.not. (candidate_min > 0.0_rp) .or. &
         .not. (candidate_max < huge(1.0_rp))) &
         call neko_error('design-dependent ROM produced an invalid D=1+tau*chi field')
    call vector_copy(ratio,this%reference_D)
    call vector_invcol2(ratio,reference_difference)
    if (present(transform_factor)) then
       if (transform_factor%size() /= mapped%size()) call neko_error( &
            'basis transform candidate factor has the wrong size')
       call vector_copy(transform_factor,ratio)
       call vector_cadd(transform_factor,-1.0_rp)
    end if
    call vector_add2s2(reference_difference,this%reference_D,-1.0_rp)
    call vector_absval(reference_difference)
    difference_norm = vector_glmax(reference_difference)
    project_candidate = difference_norm > 100.0_rp*epsilon(1.0_rp)* &
         max(1.0_rp,candidate_max)
  end subroutine rom_transform_prepare_candidate_design

  !> Store the immutable design factor used by adaptive transforms.
  subroutine rom_transform_set_reference_design(this, chi_field, tau, n)
    class(rom_basis_transform_t), intent(inout) :: this
    type(field_t), intent(in) :: chi_field
    real(kind=rp), intent(in) :: tau
    integer, intent(in) :: n

    if (allocated(this%reference_D%x)) call this%reference_D%free()
    call this%reference_D%init(n)
    call field_to_vector(this%reference_D, chi_field)
    call vector_cmult(this%reference_D, tau)
    call vector_cadd(this%reference_D, 1.0_rp)
  end subroutine rom_transform_set_reference_design

  subroutine rom_transform_free_reference_design(this)
    class(rom_basis_transform_t), intent(inout) :: this
    call this%reference_D%free()
  end subroutine rom_transform_free_reference_design

  subroutine rom_transform_set_reference_design_vector(this, reference_D)
    class(rom_basis_transform_t), intent(inout) :: this
    type(vector_t), intent(in) :: reference_D

    if (allocated(this%reference_D%x)) call this%reference_D%free()
    call this%reference_D%init(reference_D%size())
    call vector_copy(this%reference_D, reference_D)
  end subroutine rom_transform_set_reference_design_vector

  !> Prepare the algorithm-specific reference cache from basis-owned modes.
  !! Exact duplicates share one Poisson solve; the original forward/test order
  !! remains represented by the two maps owned here.
  subroutine rom_vp_prepare_reference(this, fluid, forward_modes, test_modes, &
       weights, construction_seconds, solve_count)
    class(rom_vector_potential_basis_transform_t), intent(inout) :: this
    type(fluid_pnpn_t), intent(inout) :: fluid
    type(vector_t), intent(in) :: forward_modes(:,:), test_modes(:,:), weights
    real(kind=rp), intent(out) :: construction_seconds
    integer, intent(out) :: solve_count
    type(vector_t), allocatable :: unique_modes(:,:)
    type(field_t) :: potential_field, grad_x, grad_y, grad_z
    type(vector_t) :: diagnostic_factor, diagnostic_correction(3)
    type(vector_t) :: diagnostic_difference, diagnostic_divergence
    integer :: n, r, e, c, i, j, n_unique, source_mode, source_family
    real(kind=rp) :: timer_start, reconstruction_error, gauge_residual, reference_norm
    logical :: found
    character(len=256) :: diagnostic_message

    if (allocated(this%forward_map) .or. allocated(this%test_map)) &
         call this%free_reference()
    r = size(forward_modes,2)
    e = size(test_modes,2)
    n = weights%size()
    allocate(unique_modes(3,r+e))
    allocate(this%forward_map(r), this%test_map(e))
    n_unique = 0
    do i = 1, r
       found = .false.
       do j = 1, n_unique
          if (rom_vp_velocity_modes_equal(forward_modes(:,i), unique_modes(:,j))) then
             this%forward_map(i) = j
             found = .true.
             exit
          end if
       end do
       if (.not. found) then
          n_unique = n_unique + 1
          do c = 1, 3
             call unique_modes(c,n_unique)%init(n)
             call vector_copy(unique_modes(c,n_unique), forward_modes(c,i))
          end do
          this%forward_map(i) = n_unique
       end if
    end do
    do i = 1, e
       found = .false.
       do j = 1, n_unique
          if (rom_vp_velocity_modes_equal(test_modes(:,i), unique_modes(:,j))) then
             this%test_map(i) = j
             found = .true.
             exit
          end if
       end do
       if (.not. found) then
          n_unique = n_unique + 1
          do c = 1, 3
             call unique_modes(c,n_unique)%init(n)
             call vector_copy(unique_modes(c,n_unique), test_modes(c,i))
          end do
          this%test_map(i) = n_unique
       end if
    end do

    timer_start = real(MPI_WTIME(),rp)
    call this%potential%construct(fluid%c_Xh, unique_modes(:,1:n_unique), &
         fluid%bcs_vel_projector, 1.0e-10_rp, 500)
    construction_seconds = real(MPI_WTIME(),rp) - timer_start
    solve_count = this%potential%solve_count

    ! Keep the accepted reference reconstruction and Coulomb-gauge diagnostics
    ! at the cache owner, next to the potential data they inspect.
    call diagnostic_factor%init(n)
    diagnostic_factor = 1.0_rp
    call diagnostic_difference%init(n)
    call diagnostic_divergence%init(n)
    do c = 1, 3
       call diagnostic_correction(c)%init(n)
    end do
    call potential_field%init(fluid%u%dof, 'vp_diag_potential')
    call grad_x%init(fluid%u%dof, 'vp_diag_grad_x')
    call grad_y%init(fluid%u%dof, 'vp_diag_grad_y')
    call grad_z%init(fluid%u%dof, 'vp_diag_grad_z')
    do j = 1, n_unique
       source_family = 0
       source_mode = 0
       do i = 1, r
          if (this%forward_map(i) == j) then
             source_family = 1
             source_mode = i
             exit
          end if
       end do
       if (source_family == 0) then
          do i = 1, e
             if (this%test_map(i) == j) then
                source_family = 2
                source_mode = i
                exit
             end if
          end do
       end if
       if (source_family == 0) call neko_error( &
            'Vector-potential direction has no reference velocity mode')
       call this%potential%apply(j, diagnostic_factor, diagnostic_correction)
       reference_norm = 0.0_rp
       do c = 1, 3
          call vector_copy(diagnostic_difference, diagnostic_correction(c))
          if (source_family == 1) then
             call vector_add2s2(diagnostic_difference, &
                  forward_modes(c,source_mode), -1.0_rp)
             reference_norm = reference_norm + vector_glsc3( &
                  forward_modes(c,source_mode), weights, forward_modes(c,source_mode))
          else
             call vector_add2s2(diagnostic_difference, &
                  test_modes(c,source_mode), -1.0_rp)
             reference_norm = reference_norm + vector_glsc3( &
                  test_modes(c,source_mode), weights, test_modes(c,source_mode))
          end if
          if (c == 1) then
             call vector_to_field(potential_field, this%potential%potential(c,j))
             if (NEKO_BCKND_DEVICE .eq. 1) then
                call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, &
                     potential_field%x_d, fluid%c_Xh)
             else
                call grad(grad_x%x, grad_y%x, grad_z%x, potential_field%x, fluid%c_Xh)
             end if
             call field_to_vector(diagnostic_divergence, grad_x)
          else
             call vector_to_field(potential_field, this%potential%potential(c,j))
             if (NEKO_BCKND_DEVICE .eq. 1) then
                call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, &
                     potential_field%x_d, fluid%c_Xh)
             else
                call grad(grad_x%x, grad_y%x, grad_z%x, potential_field%x, fluid%c_Xh)
             end if
             if (c == 2) then
                call field_to_vector(diagnostic_difference, grad_y)
             else
                call field_to_vector(diagnostic_difference, grad_z)
             end if
             call vector_add2(diagnostic_divergence, diagnostic_difference)
          end if
       end do
       reconstruction_error = 0.0_rp
       do c = 1, 3
          call vector_copy(diagnostic_difference, diagnostic_correction(c))
          if (source_family == 1) then
             call vector_add2s2(diagnostic_difference, &
                  forward_modes(c,source_mode), -1.0_rp)
          else
             call vector_add2s2(diagnostic_difference, &
                  test_modes(c,source_mode), -1.0_rp)
          end if
          reconstruction_error = reconstruction_error + vector_glsc3( &
               diagnostic_difference, weights, diagnostic_difference)
       end do
       reconstruction_error = sqrt(max(0.0_rp,reconstruction_error)) / &
            max(sqrt(max(0.0_rp,reference_norm)),tiny(1.0_rp))
       gauge_residual = sqrt(max(0.0_rp,vector_glsc3( &
            diagnostic_divergence,weights,diagnostic_divergence)))
       write(diagnostic_message, '(A,I0,A,ES12.4,A,ES12.4)') &
            'VP reference mode ', j, ' assembled-curl reconstruction error=', &
            reconstruction_error, ' Coulomb-gauge residual=', gauge_residual
       call neko_log%message(trim(diagnostic_message))
    end do
    do c = 1, 3
       call diagnostic_correction(c)%free()
    end do
    call diagnostic_factor%free()
    call diagnostic_difference%free()
    call diagnostic_divergence%free()
    call potential_field%free()
    call grad_x%free(); call grad_y%free(); call grad_z%free()
    do j = 1, n_unique
       do c = 1, 3
          call unique_modes(c,j)%free()
       end do
    end do
    deallocate(unique_modes)
  end subroutine rom_vp_prepare_reference

  subroutine rom_vp_prepare_reference_modes(this, fluid, forward_modes, &
       test_modes, weights, construction_seconds, solve_count)
    class(rom_vector_potential_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: forward_modes(:,:), test_modes(:,:), weights
    real(kind=rp), intent(out) :: construction_seconds
    integer, intent(out) :: solve_count
    if (.not. present(fluid)) call neko_error( &
         'vector-potential reference preparation requires a Pn/Pn fluid')
    select type (fluid_in => fluid)
    type is (fluid_pnpn_t)
       call rom_vp_prepare_reference(this,fluid_in,forward_modes,test_modes, &
            weights,construction_seconds,solve_count)
    class default
       call neko_error('vector-potential reference preparation requires a Pn/Pn fluid')
    end select
  end subroutine rom_vp_prepare_reference_modes

  subroutine rom_vp_free_reference(this)
    class(rom_vector_potential_basis_transform_t), intent(inout) :: this
    call this%potential%free()
    if (allocated(this%forward_map)) deallocate(this%forward_map)
    if (allocated(this%test_map)) deallocate(this%test_map)
  end subroutine rom_vp_free_reference

  subroutine rom_vp_free_reference_modes(this)
    class(rom_vector_potential_basis_transform_t), intent(inout) :: this
    call rom_vp_free_reference(this)
  end subroutine rom_vp_free_reference_modes

  logical function rom_vp_velocity_modes_equal(left, right)
    type(vector_t), intent(in) :: left(3), right(3)
    type(vector_t) :: difference
    integer :: c, n
    rom_vp_velocity_modes_equal = .true.
    n = left(1)%size()
    do c = 1, 3
       if (left(c)%size() /= n .or. right(c)%size() /= n) then
          rom_vp_velocity_modes_equal = .false.
          return
       end if
    end do
    call difference%init(3*n)
    do c = 1, 3
       difference%x((c-1)*n+1:c*n) = left(c)%x - right(c)%x
    end do
    call vector_absval(difference)
    rom_vp_velocity_modes_equal = vector_glmax(difference) == 0.0_rp
    call difference%free()
  end function rom_vp_velocity_modes_equal


  !> Apply one complete velocity mode through the selected spatial transform.
  !! Projection, curl and BC operations are delegated to the existing
  !! Neko-backed owners; their order is unchanged from rom_problem.
  subroutine rom_transform_apply_velocity_column(this, fluid, reference_mode, &
       factor, active_mode, admissibility_tolerance, project_column, &
       u, v, w, correction, mode_index, test_mode)
    class(rom_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(inout) :: active_mode(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_column
    type(field_t), intent(inout) :: u, v, w
    type(vector_t), intent(inout) :: correction(3)
    integer, intent(in), optional :: mode_index
    logical, intent(in), optional :: test_mode
    integer :: c
    do c = 1, 3
       call this%apply(reference_mode(c), factor, active_mode(c))
    end do
  end subroutine rom_transform_apply_velocity_column

  subroutine rom_projected_apply_velocity_column(this, fluid, reference_mode, &
       factor, active_mode, admissibility_tolerance, project_column, &
       u, v, w, correction, mode_index, test_mode)
    class(rom_projected_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(inout) :: active_mode(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_column
    type(field_t), intent(inout) :: u, v, w
    type(vector_t), intent(inout) :: correction(3)
    integer, intent(in), optional :: mode_index
    logical, intent(in), optional :: test_mode
    integer :: iterations
    real(kind=rp) :: residual
    logical :: converged
    if (.not. project_column) then
       call rom_transform_apply_velocity_column(this,fluid,reference_mode, &
            factor,active_mode,admissibility_tolerance,project_column,u,v,w, &
            correction,mode_index,test_mode)
       return
    end if
    if (.not. present(fluid)) call neko_error( &
         'projected ROM transform has no fluid context')
    select type (fluid_in => fluid)
    type is (fluid_pnpn_t)
       call rom_transform_apply_velocity_column(this,fluid,reference_mode, &
            factor,active_mode,admissibility_tolerance,.false.,u,v,w, &
            correction,mode_index,test_mode)
       call vector_to_field(u,active_mode(1))
       call vector_to_field(v,active_mode(2))
       call vector_to_field(w,active_mode(3))
       call rom_project_velocity_column(fluid_in,u,v,w,residual, &
            iterations=iterations,converged=converged)
       if (residual > admissibility_tolerance .or. .not. converged) call neko_error( &
            'adaptive ROM candidate mode failed the weak-continuity gate')
       call field_to_vector(active_mode(1),u)
       call field_to_vector(active_mode(2),v)
       call field_to_vector(active_mode(3),w)
    class default
       call neko_error('projected ROM transform requires a Pn/Pn fluid')
    end select
  end subroutine rom_projected_apply_velocity_column

  subroutine rom_vp_apply_velocity_column(this, fluid, reference_mode, factor, &
       active_mode, admissibility_tolerance, project_column, u, v, w, correction, &
       mode_index, test_mode)
    class(rom_vector_potential_basis_transform_t), intent(inout) :: this
    class(*), intent(inout), optional :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(inout) :: active_mode(3), correction(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: project_column
    type(field_t), intent(inout) :: u, v, w
    integer, intent(in), optional :: mode_index
    logical, intent(in), optional :: test_mode
    integer :: mode
    logical :: is_test
    if (.not. present(mode_index)) call neko_error( &
         'vector-potential transform has no reference mode index')
    mode = mode_index
    is_test = .false.
    if (present(test_mode)) is_test = test_mode
    if (is_test) then
       if (.not. allocated(this%test_map)) call neko_error( &
            'vector-potential test map is not prepared')
       call this%potential%apply(this%test_map(mode),factor,correction)
    else
       if (.not. allocated(this%forward_map)) call neko_error( &
            'vector-potential forward map is not prepared')
       call this%potential%apply(this%forward_map(mode),factor,correction)
    end if
    block
      integer :: c
      do c = 1,3
         call vector_copy(active_mode(c),reference_mode(c))
         call vector_add2(active_mode(c),correction(c))
      end do
    end block
  end subroutine rom_vp_apply_velocity_column

  !> Reverse the selected velocity transform after the spatial derivative
  !! transpose has produced the three component cotangents.
  subroutine rom_transform_pullback_velocity_column(this, fluid, reference_mode, &
       factor, inverse_candidate_D2, &
       weights, work_a, work_b, total, density, mode_cotangent, &
       cot_x, cot_y, cot_z, &
       factor_cotangent, correction_cotangent, admissibility_tolerance, &
       unweight_density, mode_index)
    class(rom_basis_transform_t), intent(in) :: this
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    integer, intent(in), optional :: mode_index
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    type(vector_t), intent(inout) :: mode_cotangent
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    type(vector_t), pointer, intent(inout), optional :: factor_cotangent
    type(vector_t), intent(inout) :: correction_cotangent(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: unweight_density
    integer :: c
    do c = 1, 3
       select case (c)
       case (1); call field_to_vector(mode_cotangent, cot_x)
       case (2); call field_to_vector(mode_cotangent, cot_y)
       case (3); call field_to_vector(mode_cotangent, cot_z)
       end select
       call this%pullback(reference_mode(c), mode_cotangent, &
            inverse_candidate_D2, weights, work_a, work_b, &
            total, density, unweight_density)
    end do
  end subroutine rom_transform_pullback_velocity_column

  subroutine rom_projected_pullback_velocity_column(this, fluid, reference_mode, &
       factor, inverse_candidate_D2, weights, work_a, work_b, total, density, &
       mode_cotangent, cot_x, cot_y, cot_z, factor_cotangent, &
       correction_cotangent, admissibility_tolerance, unweight_density, mode_index)
    class(rom_projected_basis_transform_t), intent(in) :: this
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density, mode_cotangent
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    type(vector_t), pointer, intent(inout), optional :: factor_cotangent
    type(vector_t), intent(inout) :: correction_cotangent(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: unweight_density
    integer, intent(in), optional :: mode_index
    real(kind=rp) :: residual
    logical :: converged
    call rom_project_velocity_cotangent(fluid,cot_x,cot_y,cot_z,residual, &
         converged=converged)
    if (residual > admissibility_tolerance .or. .not. converged) call neko_error( &
         'adaptive mode pullback projection failed its continuity gate')
    call rom_transform_pullback_velocity_column(this,fluid,reference_mode,factor, &
         inverse_candidate_D2,weights,work_a,work_b,total,density,mode_cotangent, &
         cot_x,cot_y,cot_z,factor_cotangent,correction_cotangent, &
         admissibility_tolerance,unweight_density,mode_index)
  end subroutine rom_projected_pullback_velocity_column

  subroutine rom_vp_pullback_velocity_column(this, fluid, reference_mode, factor, &
       inverse_candidate_D2, weights, work_a, work_b, total, density, &
       mode_cotangent, cot_x, cot_y, cot_z, factor_cotangent, &
       correction_cotangent, admissibility_tolerance, unweight_density, mode_index)
    class(rom_vector_potential_basis_transform_t), intent(in) :: this
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(vector_t), intent(in) :: reference_mode(3), factor
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density, mode_cotangent
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    type(vector_t), pointer, intent(inout), optional :: factor_cotangent
    type(vector_t), intent(inout) :: correction_cotangent(3)
    real(kind=rp), intent(in) :: admissibility_tolerance
    logical, intent(in) :: unweight_density
    integer, intent(in), optional :: mode_index
    integer :: mode
    if (.not. present(mode_index)) call neko_error( &
         'vector-potential transform has no reference mode index')
    if (.not. allocated(this%forward_map)) call neko_error( &
         'vector-potential forward map is not prepared')
    if (.not. present(factor_cotangent)) call neko_error( &
         'vector-potential transform has no pullback cotangent workspace')
    if (.not. associated(factor_cotangent)) call neko_error( &
         'vector-potential transform has an unassociated pullback workspace')
    mode = mode_index
    call field_to_vector(correction_cotangent(1),cot_x)
    call field_to_vector(correction_cotangent(2),cot_y)
    call field_to_vector(correction_cotangent(3),cot_z)
    factor_cotangent = 0.0_rp
    call this%potential%pullback(this%forward_map(mode),factor, &
         correction_cotangent,factor_cotangent)
    call vector_col3(total,factor_cotangent,inverse_candidate_D2)
    call vector_col3(total,total,this%reference_D)
    call vector_invcol2(total,weights)
    call vector_add2s2(density,total,-1.0_rp)
  end subroutine rom_vp_pullback_velocity_column

  subroutine rom_none_apply(this, reference_mode, factor, active_mode)
    class(rom_none_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, factor
    type(vector_t), intent(inout) :: active_mode
    call vector_copy(active_mode, reference_mode)
  end subroutine rom_none_apply

  subroutine rom_none_pullback(this, reference_mode, mode_cotangent, &
       inverse_candidate_D2, weights, work_a, work_b, total, density, &
       unweight_density)
    class(rom_none_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, mode_cotangent
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    logical, intent(in) :: unweight_density
  end subroutine rom_none_pullback

  subroutine rom_algebraic_apply(this, reference_mode, factor, active_mode)
    class(rom_algebraic_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, factor
    type(vector_t), intent(inout) :: active_mode
    call vector_copy(active_mode, reference_mode)
    call vector_col2(active_mode, factor)
  end subroutine rom_algebraic_apply

  subroutine rom_algebraic_pullback(this, reference_mode, mode_cotangent, &
       inverse_candidate_D2, weights, work_a, work_b, total, density, &
       unweight_density)
    class(rom_algebraic_basis_transform_t), intent(in) :: this
    type(vector_t), intent(in) :: reference_mode, mode_cotangent
    type(vector_t), intent(in) :: inverse_candidate_D2, weights
    type(vector_t), intent(inout) :: work_a, work_b, total, density
    logical, intent(in) :: unweight_density

    ! d[(D_ref / D_candidate) mode_ref]/d chi, followed by the
    ! existing density convention. Keep the sequence and optional SEM
    ! unweighting identical to the former rom_problem implementation.
    call vector_copy(work_a, this%reference_D)
    call vector_col2(work_a, reference_mode)
    call vector_col3(work_b, work_a, inverse_candidate_D2)
    call vector_col3(total, work_b, mode_cotangent)
    if (unweight_density) call vector_invcol2(total, weights)
    call vector_add2s2(density, total, -1.0_rp)
  end subroutine rom_algebraic_pullback

end module rom_basis_transform
