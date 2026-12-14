!> Physical density assembly and Brinkman mapping for the ROM sensitivity.
!!
!! The routines here consume the spatial owners and coefficient histories
!! directly.  They do not own a ROM problem, trajectory, basis, or design.
module rom_sensitivity
  use design, only: design_t
  use brinkman_design, only: brinkman_design_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_model, only: rom_model_t
  use rom_objectives, only: rom_objective_config_t, rom_objective_pullback_moments_t
  use matrix, only: matrix_t
  use vector, only: vector_t, vector_ptr_t
  use field, only: field_t
  use field_math, only: field_copy, field_add2s2
  use fluid_pnpn, only: fluid_pnpn_t
  use operators, only: cdtp
  use neko_ext, only: field_to_vector, vector_to_field
  use scratch_registry, only: neko_scratch_registry
  use vector_math, only: vector_col3, vector_add2, vector_add2s2, vector_cmult, &
       vector_cmult2, vector_vdot3, vector_copy, vector_cfill
  use device, only: DEVICE_TO_HOST, HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE, NEKO_BCKND_XSMM
  use mxm_wrapper, only: mxm
  use num_types, only: rp, sp, dp
  use utils, only: neko_error
  use mpi_f08, only: MPI_WTIME
  implicit none
  private

  public :: rom_sensitivity_accumulate_correlations
  public :: rom_sensitivity_compute_density
  public :: rom_sensitivity_requires_adaptive_mode_pullback
  public :: rom_sensitivity_project_density
  public :: rom_sensitivity_project_density_row
  public :: rom_adaptive_bdf1_moments_t
  public :: rom_adaptive_mode_cotangent_workspace_t
  public :: rom_sensitivity_adaptive_bdf1_moments
  public :: rom_sensitivity_accumulate_bdf1_linear_mode_cotangents
  public :: rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents
  public :: rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents
  public :: rom_sensitivity_accumulate_initial_projection_cotangents
  public :: rom_sensitivity_accumulate_initial_projection_from_fields
  public :: rom_sensitivity_accumulate_bdf1_implicit_objective_cotangents
  public :: rom_sensitivity_apply_sem_gradient_transpose
  public :: rom_adaptive_sensitivity_options_t, rom_adaptive_sensitivity_timing_t
  public :: rom_sensitivity_add_adaptive_mode_density

  !> Replicated coefficient moments for differentiating the BDF1 ROM residual.
  type :: rom_adaptive_bdf1_moments_t
     real(kind=rp), allocatable :: mass(:,:), lambda(:), old_state(:,:)
     real(kind=rp), allocatable :: new_state(:,:), quadratic(:,:,:)
   contains
     procedure :: prepare => rom_adaptive_bdf1_moments_prepare
     procedure :: free => rom_adaptive_bdf1_moments_free
  end type rom_adaptive_bdf1_moments_t

  !> Reusable spatial and reduced storage for the exact adaptive mode pullback.
  !! Its owner is the sensitivity component; the problem driver only provides
  !! candidate dimensions and passes the active arrays to cotangent kernels.
  type :: rom_adaptive_mode_cotangent_workspace_t
     type(vector_t), pointer :: values(:, :) => null()
     type(vector_t), pointer :: gradients(:, :, :) => null()
     type(vector_t) :: transform_cotangent(3)
     type(rom_adaptive_bdf1_moments_t), private :: temporal_moments
     type(rom_objective_pullback_moments_t), private :: objective_moments
     integer :: local_points = 0
     integer :: rank = 0
   contains
     procedure :: init => rom_adaptive_mode_workspace_init
     procedure :: free => rom_adaptive_mode_workspace_free
  end type rom_adaptive_mode_cotangent_workspace_t

  !> Scalar policy for the frozen-basis adaptive sensitivity pullback.
  type :: rom_adaptive_sensitivity_options_t
     integer :: n_steps = 0
     real(kind=rp) :: time_start = 0.0_rp, dt = 0.0_rp
     real(kind=rp) :: viscosity = 0.0_rp, nu = 0.0_rp, tau = 0.0_rp
     real(kind=rp) :: admissibility_tolerance = 0.0_rp
     logical :: vector_potential = .false.
     logical :: experimental_algebraic = .false.
     logical :: forward_constrained_enriched = .false.
     logical :: has_scalar = .false.
  end type rom_adaptive_sensitivity_options_t

  !> Per-kernel timing increments returned to the problem's performance view.
  type :: rom_adaptive_sensitivity_timing_t
     real(kind=rp) :: velocity_mode_cotangent = 0.0_rp
     real(kind=rp) :: scalar_mode_cotangent = 0.0_rp
     real(kind=rp) :: derivative_transpose = 0.0_rp
     real(kind=rp) :: basis_transform_pullback = 0.0_rp
     real(kind=rp) :: potential_transpose = 0.0_rp
  end type rom_adaptive_sensitivity_timing_t

contains

  !> Ensure reduced storage for this rank and clear it for a fresh contraction.
  subroutine rom_adaptive_bdf1_moments_prepare(this, rank)
    class(rom_adaptive_bdf1_moments_t), intent(inout) :: this
    integer, intent(in) :: rank
    logical :: reusable
    if (rank < 1) call neko_error('adaptive BDF1 moments require positive rank')
    reusable = allocated(this%mass) .and. allocated(this%lambda) .and. &
         allocated(this%old_state) .and. allocated(this%new_state) .and. &
         allocated(this%quadratic)
    if (reusable) then
       reusable = size(this%mass,1) == rank .and. size(this%mass,2) == rank .and. &
            size(this%lambda) == rank .and. &
            size(this%old_state,1) == rank .and. size(this%old_state,2) == rank .and. &
            size(this%new_state,1) == rank .and. size(this%new_state,2) == rank .and. &
            size(this%quadratic,1) == rank .and. size(this%quadratic,2) == rank .and. &
            size(this%quadratic,3) == rank
    end if
    if (.not. reusable) then
       call this%free()
       allocate(this%mass(rank,rank),this%lambda(rank),this%old_state(rank,rank), &
            this%new_state(rank,rank),this%quadratic(rank,rank,rank))
    end if
    this%mass = 0.0_rp
    this%lambda = 0.0_rp
    this%old_state = 0.0_rp
    this%new_state = 0.0_rp
    this%quadratic = 0.0_rp
  end subroutine rom_adaptive_bdf1_moments_prepare

  subroutine rom_adaptive_bdf1_moments_free(this)
    class(rom_adaptive_bdf1_moments_t), intent(inout) :: this
    if (allocated(this%mass)) deallocate(this%mass)
    if (allocated(this%lambda)) deallocate(this%lambda)
    if (allocated(this%old_state)) deallocate(this%old_state)
    if (allocated(this%new_state)) deallocate(this%new_state)
    if (allocated(this%quadratic)) deallocate(this%quadratic)
  end subroutine rom_adaptive_bdf1_moments_free

  !> State whether the selected raw-density derivative needs mode motion.
  !! Source validity and supported-combination checks remain in
  !! rom_sensitivity_compute_density; this query only owns dispatch policy.
  pure logical function rom_sensitivity_requires_adaptive_mode_pullback( &
       basis_transform_adaptive, basis_transform_tau, source_name) result(required)
    logical, intent(in) :: basis_transform_adaptive
    real(kind=rp), intent(in) :: basis_transform_tau
    character(len=*), intent(in) :: source_name

    required = basis_transform_adaptive .and. &
         (source_name == 'exact_galerkin' .or. source_name == 'exact_algebraic') .and. &
         abs(basis_transform_tau) > 10.0_rp * epsilon(1.0_rp)
  end function rom_sensitivity_requires_adaptive_mode_pullback

  subroutine rom_adaptive_mode_workspace_init(this, local_points, rank, &
       use_vector_potential)
    class(rom_adaptive_mode_cotangent_workspace_t), intent(inout) :: this
    integer, intent(in) :: local_points, rank
    logical, intent(in), optional :: use_vector_potential
    integer :: i, c, d
    logical :: reuse, need_transform_cotangent
    if (local_points < 1 .or. rank < 1) &
         call neko_error('adaptive mode cotangent workspace has invalid dimensions')
    reuse = associated(this%values) .and. associated(this%gradients)
    if (reuse) then
       reuse = size(this%values,1) == 3 .and. size(this%values,2) == rank .and. &
            size(this%gradients,1) == 3 .and. size(this%gradients,2) == rank .and. &
            size(this%gradients,3) == 3 .and. this%local_points == local_points .and. &
            this%rank == rank
    end if
    if (.not. reuse) then
       call this%free()
       allocate(this%values(3,rank),this%gradients(3,rank,3))
       do i = 1,rank
          do c = 1,3
             call this%values(c,i)%init(local_points)
             do d = 1,3
                call this%gradients(c,i,d)%init(local_points)
             end do
          end do
       end do
    end if
    this%local_points = local_points
    this%rank = rank
    need_transform_cotangent = .false.
    if (present(use_vector_potential)) need_transform_cotangent = use_vector_potential
    if (need_transform_cotangent) then
       do c = 1, 3
          if (.not. allocated(this%transform_cotangent(c)%x)) then
             call this%transform_cotangent(c)%init(local_points)
          else if (this%transform_cotangent(c)%size() /= local_points) then
             call this%transform_cotangent(c)%free()
             call this%transform_cotangent(c)%init(local_points)
          end if
          call vector_cfill(this%transform_cotangent(c),0.0_rp)
       end do
    else
       do c = 1, 3
          call this%transform_cotangent(c)%free()
       end do
    end if
    do i = 1,rank
       do c = 1,3
          call vector_cfill(this%values(c,i),0.0_rp)
          do d = 1,3
             call vector_cfill(this%gradients(c,i,d),0.0_rp)
          end do
       end do
    end do
  end subroutine rom_adaptive_mode_workspace_init

  subroutine rom_adaptive_mode_workspace_free(this)
    class(rom_adaptive_mode_cotangent_workspace_t), intent(inout) :: this
    integer :: i, c, d
    do c = 1, 3
       call this%transform_cotangent(c)%free()
    end do
    call this%temporal_moments%free()
    call this%objective_moments%free()
    if (associated(this%values)) then
       do i = 1,size(this%values,2)
          do c = 1,size(this%values,1)
             call this%values(c,i)%free()
             do d = 1,3
                call this%gradients(c,i,d)%free()
             end do
          end do
       end do
       deallocate(this%values,this%gradients)
       nullify(this%values,this%gradients)
    end if
    this%local_points = 0
    this%rank = 0
  end subroutine rom_adaptive_mode_workspace_free

  !> Pull spatial mode cotangents through Neko's weighted SEM gradient.
  !! The resulting three fields are local and unweighted in vector storage;
  !! quadrature weighting is applied to the direct value cotangent here.
  subroutine rom_sensitivity_apply_sem_gradient_transpose(fluid, weights, &
       mode_value, mode_gradient, field_work, transpose_work, product, total, &
       cot_x, cot_y, cot_z)
    type(fluid_pnpn_t), intent(in) :: fluid
    type(vector_t), intent(in) :: weights
    type(vector_t), intent(in) :: mode_value(:,:), mode_gradient(:,:,:)
    type(field_t), intent(inout) :: field_work, transpose_work
    type(vector_t), intent(inout) :: product, total
    type(field_t), intent(inout) :: cot_x, cot_y, cot_z
    integer :: r, i, c, d

    r = size(mode_value,2)
    if (r < 1 .or. size(mode_value,1) /= 3 .or. &
         size(mode_gradient,1) /= 3 .or. size(mode_gradient,2) /= r .or. &
         size(mode_gradient,3) /= 3 .or. weights%size() /= product%size()) &
         call neko_error('SEM gradient transpose cotangent dimensions are inconsistent')
    do i = 1,r
       do c = 1,3
          call vector_col3(product,weights,mode_value(c,i))
          call vector_copy(total,product)
          do d = 1,3
             call vector_to_field(field_work,mode_gradient(c,i,d))
             if (d == 1) then
                call cdtp(transpose_work%x,field_work%x,fluid%c_Xh%drdx, &
                     fluid%c_Xh%dsdx,fluid%c_Xh%dtdx,fluid%c_Xh)
             else if (d == 2) then
                call cdtp(transpose_work%x,field_work%x,fluid%c_Xh%drdy, &
                     fluid%c_Xh%dsdy,fluid%c_Xh%dtdy,fluid%c_Xh)
             else
                call cdtp(transpose_work%x,field_work%x,fluid%c_Xh%drdz, &
                     fluid%c_Xh%dsdz,fluid%c_Xh%dtdz,fluid%c_Xh)
             end if
             call field_to_vector(product,transpose_work)
             call vector_add2(total,product)
          end do
          select case (c)
          case (1); call vector_to_field(cot_x,total)
          case (2); call vector_to_field(cot_y,total)
          case (3); call vector_to_field(cot_z,total)
          end select
       end do
    end do
  end subroutine rom_sensitivity_apply_sem_gradient_transpose

  !> Contract the stored BDF1 trajectory and adjoint into design-independent
  !! temporal moments. These coefficient-space quantities are replicated and
  !! intentionally do not use MPI reductions.
  subroutine rom_sensitivity_adaptive_bdf1_moments(states, lambda_history, &
       steps, moments)
    type(matrix_t), intent(in) :: states, lambda_history
    integer, intent(in) :: steps
    type(rom_adaptive_bdf1_moments_t), intent(inout) :: moments
    integer :: r, step, i, j, k

    r = states%get_nrows()
    if (r < 1 .or. steps < 1 .or. states%get_ncols() < steps+1 .or. &
         lambda_history%get_nrows() /= r .or. &
         lambda_history%get_ncols() < steps) &
         call neko_error('adaptive BDF1 sensitivity history dimensions are inconsistent')
    call moments%prepare(r)
    do step = 1,steps
       do i = 1,r
          moments%lambda(i) = moments%lambda(i)+lambda_history%x(i,step)
          do j = 1,r
             moments%mass(i,j) = moments%mass(i,j)+lambda_history%x(i,step)* &
                  (states%x(j,step+1)-states%x(j,step))
             moments%old_state(i,j) = moments%old_state(i,j)+ &
                  lambda_history%x(i,step)*states%x(j,step)
             moments%new_state(i,j) = moments%new_state(i,j)+ &
                  lambda_history%x(i,step)*states%x(j,step+1)
             do k = 1,r
                moments%quadratic(i,j,k) = moments%quadratic(i,j,k)+ &
                     lambda_history%x(i,step)*states%x(j,step)*states%x(k,step)
             end do
          end do
       end do
    end do
  end subroutine rom_sensitivity_adaptive_bdf1_moments

  !> Assemble the exact frozen-basis mode-motion density for adaptive ROMs.
  !! The problem supplies active mathematical owners and scalar policy; this
  !! routine owns the complete BDF1/objective pullback and its scratch lifecycle.
  subroutine rom_sensitivity_add_adaptive_mode_density(workspace, basis, lift, &
       objectives, model, states, lambda_history, adjoint, exact_adjoint, &
       initial_state, fluid, weights, chi_field, options, density, timing)
    type(rom_adaptive_mode_cotangent_workspace_t), intent(inout) :: workspace
    type(rom_basis_t), intent(inout) :: basis
    type(rom_lift_t), intent(inout) :: lift
    type(rom_objective_config_t), intent(in) :: objectives
    type(rom_model_t), intent(in) :: model
    type(matrix_t), intent(in) :: states, lambda_history, adjoint, exact_adjoint
    type(vector_t), intent(in) :: initial_state, weights
    type(fluid_pnpn_t), intent(inout) :: fluid
    type(field_t), intent(in) :: chi_field
    type(rom_adaptive_sensitivity_options_t), intent(in) :: options
    type(vector_t), intent(inout) :: density
    type(rom_adaptive_sensitivity_timing_t), intent(out) :: timing
    type(vector_t), pointer :: mode_value(:, :), mode_gradient(:, :, :)
    type(vector_t), pointer :: reference_mode(:)
    type(vector_t), pointer :: adjoint_initial, initial_cotangent
    type(vector_t), pointer :: product, product_two, current_chi, candidate_D, inv_D2
    type(vector_t), pointer :: total, projected_cotangent, transform_factor
    type(vector_t), pointer :: factor_cotangent
    type(field_t), pointer :: field_work, transpose_work, cot_x, cot_y, cot_z
    integer :: n, r, i
    integer :: adjoint_initial_index, initial_cotangent_index
    integer :: product_index, product_two_index, current_chi_index, candidate_D_index
    integer :: inv_D2_index, total_index, projected_cotangent_index
    integer :: transform_factor_index, field_work_index, transpose_work_index
    integer :: factor_cotangent_index
    integer :: cot_x_index, cot_y_index, cot_z_index
    real(kind=rp) :: started

    n = weights%size()
    r = size(basis%velocity_modes,2)
    if (.not. basis%has_reference()) call neko_error( &
         'adaptive mode pullback has no immutable reference modes')
    if (r < 1 .or. basis%reference_trial_rank() /= r .or. &
         (size(basis%test_velocity_modes,2) /= r .and. &
         .not. options%forward_constrained_enriched)) &
         call neko_error('adaptive mode pullback rank mismatch')

    call workspace%init(n,r,options%vector_potential)
    mode_value => workspace%values
    mode_gradient => workspace%gradients
    call neko_scratch_registry%request_vector(adjoint_initial, adjoint_initial_index, r, .true.)
    call neko_scratch_registry%request_vector(initial_cotangent, initial_cotangent_index, r, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    call neko_scratch_registry%request_vector(product_two, product_two_index, n, .true.)
    call neko_scratch_registry%request_vector(current_chi, current_chi_index, n, .true.)
    call neko_scratch_registry%request_vector(candidate_D, candidate_D_index, n, .true.)
    call neko_scratch_registry%request_vector(inv_D2, inv_D2_index, n, .true.)
    call neko_scratch_registry%request_vector(total, total_index, n, .true.)
    call neko_scratch_registry%request_vector(projected_cotangent, &
         projected_cotangent_index, n, .true.)
    call neko_scratch_registry%request_vector(transform_factor, transform_factor_index, n, .true.)
    if (options%vector_potential) call neko_scratch_registry%request_vector( &
         factor_cotangent, factor_cotangent_index, n, .true.)
    call neko_scratch_registry%request_field(field_work, field_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(transpose_work, transpose_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_x, cot_x_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_y, cot_y_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(cot_z, cot_z_index, fluid%dm_Xh, .true.)

    call field_to_vector(current_chi,chi_field)
    if (options%vector_potential) then
       call basis%prepare_transform_pullback(current_chi,options%tau, &
            candidate_D,inv_D2,product,transform_factor)
    else
       call basis%prepare_transform_pullback(current_chi,options%tau, &
            candidate_D,inv_D2,product)
    end if
    if (options%forward_constrained_enriched) then
       if (any(exact_adjoint%get_dims() /= [r,options%n_steps+1])) &
            call neko_error('adaptive pullback exact adjoint has incompatible dimensions')
       adjoint_initial%x = exact_adjoint%x(:,1)
    else
       if (any(adjoint%get_dims() /= [r,options%n_steps+1])) &
            call neko_error('adaptive pullback adjoint has incompatible dimensions')
       adjoint_initial%x = adjoint%x(:,1)
    end if
    call model%solve_mass_transpose(adjoint_initial, initial_cotangent)
    call rom_sensitivity_accumulate_initial_projection_from_fields( &
         basis,initial_state,fluid,lift%velocity,initial_cotangent,field_work,mode_value)

    timing = rom_adaptive_sensitivity_timing_t()
    call objectives%pullback_moments(states,options%time_start,options%dt, &
         options%n_steps,objectives%domain_value('viscous_dissipation'), &
         objectives%domain_value('brinkman_dissipation'),options%viscosity, &
         workspace%objective_moments)
    call rom_sensitivity_adaptive_bdf1_moments(states,lambda_history, &
         options%n_steps,workspace%temporal_moments)
    call rom_sensitivity_accumulate_bdf1_linear_mode_cotangents(basis,lift, &
         workspace%temporal_moments,options%dt,options%nu,mode_value,mode_gradient,product)

    started = real(MPI_WTIME(),rp)
    call rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents( &
         basis,workspace%temporal_moments,options%dt,mode_value,mode_gradient,product)
    timing%velocity_mode_cotangent = real(MPI_WTIME(),rp)-started
    call rom_sensitivity_accumulate_bdf1_implicit_objective_cotangents( &
         basis,lift,workspace%temporal_moments,options%dt,options%nu,current_chi, &
         objectives, &
         workspace%objective_moments%viscous_first, &
         workspace%objective_moments%viscous_second, &
         workspace%objective_moments%brinkman_first, &
         workspace%objective_moments%brinkman_second, &
         mode_value,mode_gradient,product,product_two)
    if (options%has_scalar) then
       started = real(MPI_WTIME(),rp)
       call rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents( &
            basis,lift,workspace%temporal_moments,options%dt,basis%scalar_metric_weight, &
            mode_value,product)
       timing%scalar_mode_cotangent = real(MPI_WTIME(),rp)-started
    end if
    started = real(MPI_WTIME(),rp)
    call rom_sensitivity_apply_sem_gradient_transpose(fluid,weights,mode_value, &
         mode_gradient,field_work,transpose_work,product,total,cot_x,cot_y,cot_z)
    timing%derivative_transpose = real(MPI_WTIME(),rp)-started
    do i = 1,r
       started = real(MPI_WTIME(),rp)
       reference_mode => basis%reference_trial_mode(i)
       call basis%pullback_transform_velocity_column(fluid, &
            reference_mode,transform_factor,inv_D2,weights, &
            product,product_two,total,density,projected_cotangent,cot_x,cot_y,cot_z, &
            factor_cotangent,workspace%transform_cotangent, &
            options%admissibility_tolerance,options%experimental_algebraic,mode_index=i)
       nullify(reference_mode)
       if (options%vector_potential) timing%potential_transpose = &
            timing%potential_transpose + real(MPI_WTIME(),rp)-started
       timing%basis_transform_pullback = timing%basis_transform_pullback + &
            real(MPI_WTIME(),rp)-started
    end do

    call neko_scratch_registry%relinquish_field([field_work_index,transpose_work_index, &
         cot_x_index,cot_y_index,cot_z_index])
    call neko_scratch_registry%relinquish_vector([adjoint_initial_index, &
         initial_cotangent_index,product_index,product_two_index,current_chi_index, &
         candidate_D_index,inv_D2_index,total_index,projected_cotangent_index, &
         transform_factor_index])
    if (options%vector_potential) &
         call neko_scratch_registry%relinquish_vector(factor_cotangent_index)
    nullify(mode_value,mode_gradient,adjoint_initial,initial_cotangent,product, &
         product_two,current_chi,candidate_D,inv_D2,total,projected_cotangent, &
         transform_factor,factor_cotangent,field_work,transpose_work,cot_x,cot_y,cot_z)
  end subroutine rom_sensitivity_add_adaptive_mode_density

  !> Assemble BDF1 mass, lift diffusion, and linear convection mode cotangents.
  !! These pointwise updates are local; no global reduction belongs here.
  subroutine rom_sensitivity_accumulate_bdf1_linear_mode_cotangents(basis, lift, &
       moments, dt, nu, mode_value, mode_gradient, product)
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(rom_adaptive_bdf1_moments_t), intent(in) :: moments
    real(kind=rp), intent(in) :: dt, nu
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:), product
    integer :: r, n, i, j, c, d

    r = size(basis%velocity_modes,2)
    n = basis%velocity_modes(1,1)%size()
    if (r < 1 .or. size(mode_value,1) /= 3 .or. size(mode_value,2) /= r .or. &
         size(mode_gradient,1) /= 3 .or. size(mode_gradient,2) /= r .or. &
         size(mode_gradient,3) /= 3 .or. any(shape(moments%mass) /= [r,r]) .or. &
         size(moments%lambda) /= r .or. any(shape(moments%old_state) /= [r,r])) &
         call neko_error('adaptive BDF1 mode cotangent dimensions are inconsistent')
    do i = 1,r
       do j = 1,r
          do c = 1,3
             call vector_add2s2(mode_value(c,i),basis%velocity_modes(c,j), &
                  -moments%mass(i,j))
             call vector_add2s2(mode_value(c,j),basis%velocity_modes(c,i), &
                  -moments%mass(i,j))
          end do
       end do
    end do
    do i = 1,r
       do c = 1,3
          do d = 1,3
             call vector_col3(product,lift%velocity_vectors(d),lift%gradient_vectors(c,d))
             call vector_add2s2(mode_value(c,i),product,-dt*moments%lambda(i))
             call vector_add2s2(mode_gradient(c,i,d),lift%gradient_vectors(c,d), &
                  -dt*moments%lambda(i)*nu)
          end do
       end do
    end do
    do i = 1,r
       do j = 1,r
          do c = 1,3
             do d = 1,3
                call vector_col3(product,lift%velocity_vectors(d), &
                     basis%velocity_gradients(c,j,d))
                call vector_add2s2(mode_value(c,i),product,-dt*moments%old_state(i,j))
                call vector_col3(product,basis%velocity_modes(d,j),lift%gradient_vectors(c,d))
                call vector_add2s2(mode_value(c,i),product,-dt*moments%old_state(i,j))
                call vector_col3(product,basis%velocity_modes(c,i),lift%gradient_vectors(c,d))
                call vector_add2s2(mode_value(d,j),product,-dt*moments%old_state(i,j))
                call vector_col3(product,basis%velocity_modes(c,i),lift%velocity_vectors(d))
                call vector_add2s2(mode_gradient(c,j,d),product,-dt*moments%old_state(i,j))
             end do
          end do
       end do
    end do
  end subroutine rom_sensitivity_accumulate_bdf1_linear_mode_cotangents

  !> Accumulate the local velocity convection derivative of the BDF1 map.
  !! Coefficient moments are replicated; this operation is purely pointwise
  !! and performs no MPI reduction. CPU BLAS panels reuse K*V and K^T*V over
  !! component contractions, with the original vector path retained elsewhere.
  subroutine rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents( &
       basis, moments, dt, mode_value, mode_gradient, product)
    type(rom_basis_t), intent(in) :: basis
    type(rom_adaptive_bdf1_moments_t), intent(in) :: moments
    real(kind=rp), intent(in) :: dt
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product
    real(kind=rp), allocatable :: velocity_panel(:,:,:), test_panel(:,:,:)
    real(kind=rp), allocatable :: advect_panel(:,:,:), k_panel(:,:), kt_panel(:,:)
    integer, parameter :: contraction_block = 256
    integer :: r, n, panel_start, nb, p, pp, i, j, k, c, d
    real(kind=rp) :: scalar_contract
    logical :: cpu_contractions

    r = size(basis%velocity_modes,2)
    n = basis%velocity_modes(1,1)%size()
    if (r < 1 .or. size(mode_value,1) /= 3 .or. size(mode_value,2) /= r .or. &
         size(mode_gradient,1) /= 3 .or. size(mode_gradient,2) /= r .or. &
         size(mode_gradient,3) /= 3 .or. any(shape(moments%quadratic) /= [r,r,r])) &
         call neko_error('adaptive velocity convection cotangent dimensions are inconsistent')
    cpu_contractions = NEKO_BCKND_DEVICE .eq. 0 .and. &
         NEKO_BCKND_XSMM .eq. 0 .and. (rp == sp .or. rp == dp)
    if (cpu_contractions) then
       allocate(velocity_panel(r,contraction_block,3),test_panel(r,contraction_block,3), &
            advect_panel(r,contraction_block,3),k_panel(r,r),kt_panel(r,r))
       do panel_start = 1,n,contraction_block
          nb = min(contraction_block,n-panel_start+1)
          do d = 1,3
             do j = 1,r
                do pp = 1,nb
                   velocity_panel(j,pp,d) = basis%velocity_modes(d,j)%x(panel_start+pp-1)
                end do
             end do
          end do
          do k = 1,r
             k_panel = moments%quadratic(:,:,k)
             kt_panel = transpose(k_panel)
             do d = 1,3
                call mxm(k_panel,r,velocity_panel(:,:,d),r,test_panel(:,:,d),nb)
             end do
             do c = 1,3
                call mxm(kt_panel,r,velocity_panel(:,:,c),r,advect_panel(:,:,c),nb)
             end do
             do c = 1,3
                do d = 1,3
                   do pp = 1,nb
                      p = panel_start+pp-1
                      do i = 1,r
                         mode_value(c,i)%x(p) = mode_value(c,i)%x(p)-dt* &
                              basis%velocity_gradients(c,k,d)%x(p)*test_panel(i,pp,d)
                      end do
                      do j = 1,r
                         mode_value(d,j)%x(p) = mode_value(d,j)%x(p)-dt* &
                              basis%velocity_gradients(c,k,d)%x(p)*advect_panel(j,pp,c)
                      end do
                      scalar_contract = 0.0_rp
                      do j = 1,r
                         scalar_contract = scalar_contract+velocity_panel(j,pp,d)* &
                              advect_panel(j,pp,c)
                      end do
                      mode_gradient(c,k,d)%x(p) = mode_gradient(c,k,d)%x(p)- &
                           dt*scalar_contract
                   end do
                end do
             end do
          end do
       end do
       deallocate(velocity_panel,test_panel,advect_panel,k_panel,kt_panel)
    else
       do i = 1,r
          do j = 1,r
             do k = 1,r
                do c = 1,3
                   do d = 1,3
                      call vector_col3(product,basis%velocity_modes(d,j), &
                           basis%velocity_gradients(c,k,d))
                      call vector_add2s2(mode_value(c,i),product, &
                           -dt*moments%quadratic(i,j,k))
                      call vector_col3(product,basis%velocity_modes(c,i), &
                           basis%velocity_gradients(c,k,d))
                      call vector_add2s2(mode_value(d,j),product, &
                           -dt*moments%quadratic(i,j,k))
                      call vector_col3(product,basis%velocity_modes(c,i), &
                           basis%velocity_modes(d,j))
                      call vector_add2s2(mode_gradient(c,k,d),product, &
                           -dt*moments%quadratic(i,j,k))
                   end do
                end do
             end do
          end do
       end do
    end if
  end subroutine rom_sensitivity_accumulate_bdf1_velocity_quadratic_cotangents

  !> Accumulate lift and quadratic scalar-advection mode cotangents.
  !! The scalar test metric is applied here exactly once per residual term.
  subroutine rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents( &
       basis, lift, moments, dt, scalar_weight, mode_value, product)
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(rom_adaptive_bdf1_moments_t), intent(in) :: moments
    real(kind=rp), intent(in) :: dt, scalar_weight
    type(vector_t), intent(inout) :: mode_value(:,:)
    type(vector_t), intent(inout) :: product
    real(kind=rp), allocatable :: scalar_panel(:,:), scalar_contract_panel(:,:)
    real(kind=rp), allocatable :: k_panel(:,:), kt_panel(:,:)
    integer, parameter :: contraction_block = 256
    integer :: r, n, i, j, d, k, panel_start, nb, pp
    real(kind=rp) :: scalar_contract
    logical :: cpu_contractions

    r = size(basis%scalar_modes)
    n = basis%scalar_modes(1)%size()
    if (r < 1 .or. size(mode_value,1) /= 3 .or. size(mode_value,2) /= r .or. &
         any(shape(moments%old_state) /= [r,r]) .or. &
         any(shape(moments%quadratic) /= [r,r,r])) &
         call neko_error('adaptive scalar advection cotangent dimensions are inconsistent')
    do i = 1,r
       do j = 1,r
          do d = 1,3
             call vector_col3(product,basis%scalar_modes(i),lift%scalar_gradient_vectors(d))
             call vector_add2s2(mode_value(d,j),product, &
                  -dt*scalar_weight*moments%old_state(i,j))
          end do
       end do
    end do
    cpu_contractions = NEKO_BCKND_DEVICE .eq. 0 .and. &
         NEKO_BCKND_XSMM .eq. 0 .and. (rp == sp .or. rp == dp)
    if (cpu_contractions) then
       allocate(scalar_panel(r,contraction_block), &
            scalar_contract_panel(r,contraction_block),k_panel(r,r),kt_panel(r,r))
       do panel_start = 1,n,contraction_block
          nb = min(contraction_block,n-panel_start+1)
          do i = 1,r
             do pp = 1,nb
                scalar_panel(i,pp) = basis%scalar_modes(i)%x(panel_start+pp-1)
             end do
          end do
          do j = 1,r
             do i = 1,r
                do k = 1,r
                   k_panel(i,k) = moments%quadratic(i,j,k)
                end do
             end do
             kt_panel = transpose(k_panel)
             call mxm(kt_panel,r,scalar_panel,r,scalar_contract_panel,nb)
             do d = 1,3
                do pp = 1,nb
                   scalar_contract = 0.0_rp
                   do k = 1,r
                      scalar_contract = scalar_contract+scalar_contract_panel(k,pp)* &
                           basis%scalar_gradients(k,d)%x(panel_start+pp-1)
                   end do
                   mode_value(d,j)%x(panel_start+pp-1) = &
                        mode_value(d,j)%x(panel_start+pp-1)-dt*scalar_weight*scalar_contract
                end do
             end do
          end do
       end do
       deallocate(scalar_panel,scalar_contract_panel,k_panel,kt_panel)
    else
       do i = 1,r
          do j = 1,r
             do d = 1,3
                do k = 1,r
                   call vector_col3(product,basis%scalar_modes(i),basis%scalar_gradients(k,d))
                   call vector_add2s2(mode_value(d,j),product, &
                        -dt*scalar_weight*moments%quadratic(i,j,k))
                end do
             end do
          end do
       end do
    end if
  end subroutine rom_sensitivity_accumulate_bdf1_scalar_advection_cotangents

  !> Pull the initial reduced-state projection through its spatial trial modes.
  !! The caller supplies M^{-T} lambda_0 and the homogeneous FOM initial field.
  subroutine rom_sensitivity_accumulate_initial_projection_cotangents( &
       basis, initial_state, initial_homogeneous, initial_cotangent, mode_value)
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: initial_state, initial_homogeneous(:), initial_cotangent
    type(vector_t), intent(inout) :: mode_value(:,:)
    integer :: r, i, j, c
    r = size(basis%velocity_modes,2)
    if (r < 1 .or. initial_state%size() /= r .or. initial_cotangent%size() /= r .or. &
         size(initial_homogeneous) /= 3 .or. size(mode_value,1) /= 3 .or. &
         size(mode_value,2) /= r) &
         call neko_error('initial projection cotangent dimensions are inconsistent')
    do i = 1,r
       do c = 1,3
          call vector_add2s2(mode_value(c,i),initial_homogeneous(c), &
               initial_cotangent%x(i))
          do j = 1,r
             call vector_add2s2(mode_value(c,i),basis%velocity_modes(c,j), &
                  -initial_cotangent%x(i)*initial_state%x(j))
             call vector_add2s2(mode_value(c,i),basis%velocity_modes(c,j), &
                  -initial_state%x(i)*initial_cotangent%x(j))
          end do
       end do
    end do
  end subroutine rom_sensitivity_accumulate_initial_projection_cotangents

  !> Prepare the homogeneous initial velocity and its ROM projection cotangent.
  !! Field-to-vector conversion and lift subtraction belong with the derivative
  !! of the initial projection, rather than the problem lifecycle driver.
  subroutine rom_sensitivity_accumulate_initial_projection_from_fields( &
       basis, initial_state, fluid, velocity_lift, initial_cotangent, &
       field_work, mode_value)
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: initial_state, initial_cotangent
    type(field_t), intent(inout) :: velocity_lift(:)
    type(fluid_pnpn_t), intent(in) :: fluid
    type(field_t), intent(inout) :: field_work
    type(vector_t), intent(inout) :: mode_value(:,:)
    type(vector_t) :: initial_homogeneous(3)
    integer :: c, n

    n = fluid%u%dof%size()
    if (size(velocity_lift) /= 3 .or. field_work%size() /= n) &
         call neko_error('initial projection field cotangent dimensions are inconsistent')
    do c = 1,3
       call initial_homogeneous(c)%init(n)
       select case (c)
       case (1); call field_copy(field_work,fluid%u)
       case (2); call field_copy(field_work,fluid%v)
       case (3); call field_copy(field_work,fluid%w)
       end select
       call field_add2s2(field_work,velocity_lift(c),-1.0_rp,n)
       call field_to_vector(initial_homogeneous(c),field_work)
    end do
    call rom_sensitivity_accumulate_initial_projection_cotangents( &
         basis,initial_state,initial_homogeneous,initial_cotangent,mode_value)
    do c = 1,3
       call initial_homogeneous(c)%free()
    end do
  end subroutine rom_sensitivity_accumulate_initial_projection_from_fields

  !> Accumulate BDF1 implicit diffusion/Brinkman and objective mode cotangents.
  !! These spatial products are local; replicated temporal/objective moments
  !! are consumed without an MPI reduction. The objective owner applies its
  !! native-space masks directly into the caller's existing work vectors.
  subroutine rom_sensitivity_accumulate_bdf1_implicit_objective_cotangents( &
       basis, lift, moments, dt, nu, chi, objectives, &
       viscous_first, viscous_second, brinkman_first, brinkman_second, &
       mode_value, mode_gradient, product, product_two)
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(rom_adaptive_bdf1_moments_t), intent(in) :: moments
    real(kind=rp), intent(in) :: dt, nu
    type(vector_t), intent(in) :: chi
    type(rom_objective_config_t), intent(in) :: objectives
    real(kind=rp), intent(in) :: viscous_first(:), viscous_second(:,:)
    real(kind=rp), intent(in) :: brinkman_first(:), brinkman_second(:,:)
    type(vector_t), intent(inout) :: mode_value(:,:), mode_gradient(:,:,:)
    type(vector_t), intent(inout) :: product, product_two
    integer :: r, i, j, c, d

    r = size(basis%velocity_modes,2)
    if (r < 1 .or. size(mode_value,1) /= 3 .or. size(mode_value,2) /= r .or. &
         size(mode_gradient,1) /= 3 .or. size(mode_gradient,2) /= r .or. &
         size(mode_gradient,3) /= 3 .or. any(shape(moments%new_state) /= [r,r]) .or. &
         size(moments%lambda) /= r .or. any(shape(viscous_second) /= [r,r]) .or. &
         any(shape(brinkman_second) /= [r,r]) .or. size(viscous_first) /= r .or. &
         size(brinkman_first) /= r) call neko_error( &
         'adaptive implicit/objective mode cotangent dimensions are inconsistent')
    do i = 1,r
       do j = 1,r
          do c = 1,3
             do d = 1,3
                call vector_add2s2(mode_gradient(c,i,d), &
                     basis%velocity_gradients(c,j,d),-dt*nu*moments%new_state(i,j))
                call vector_add2s2(mode_gradient(c,j,d), &
                     basis%velocity_gradients(c,i,d),-dt*nu*moments%new_state(i,j))
             end do
             call vector_col3(product,chi,basis%velocity_modes(c,j))
             call vector_add2s2(mode_value(c,i),product,-dt*moments%new_state(i,j))
             call vector_col3(product,chi,basis%velocity_modes(c,i))
             call vector_add2s2(mode_value(c,j),product,-dt*moments%new_state(i,j))
          end do
       end do
    end do
    do i = 1,r
       do c = 1,3
          call vector_col3(product,chi,lift%velocity_vectors(c))
          call vector_add2s2(mode_value(c,i),product,-dt*moments%lambda(i))
       end do
    end do
    do i = 1,r
       do c = 1,3
          do d = 1,3
             call objectives%apply_viscous_mask(lift%gradient_vectors(c,d),product)
             call vector_add2s2(mode_gradient(c,i,d),product,viscous_first(i))
             do j = 1,r
                call objectives%apply_viscous_mask( &
                     basis%velocity_gradients(c,j,d),product)
                call vector_add2s2(mode_gradient(c,i,d),product,viscous_second(i,j))
             end do
          end do
          call vector_col3(product,chi,lift%velocity_vectors(c))
          call objectives%apply_brinkman_mask(product,product_two)
          call vector_add2s2(mode_value(c,i),product_two,brinkman_first(i))
          do j = 1,r
             call vector_col3(product,chi,basis%velocity_modes(c,j))
             call objectives%apply_brinkman_mask(product,product_two)
             call vector_add2s2(mode_value(c,i),product_two,brinkman_second(i,j))
          end do
       end do
    end do
  end subroutine rom_sensitivity_accumulate_bdf1_implicit_objective_cotangents

  !> Accumulate coefficient-space temporal sums and outer-product correlations.
  !! These ROM quantities are replicated on each rank and must not be reduced.
  subroutine rom_sensitivity_accumulate_correlations(states, steps, &
       exact_lambda_history, exact_lambda_sum, exact_correlation, &
       projected_lambda_history, projected_lambda_sum, projected_correlation)
    type(matrix_t), intent(in) :: states
    integer, intent(in) :: steps
    type(matrix_t), intent(in), optional :: exact_lambda_history
    type(vector_t), intent(inout), optional :: exact_lambda_sum
    type(matrix_t), intent(inout), optional :: exact_correlation
    type(matrix_t), intent(in), optional :: projected_lambda_history
    type(vector_t), intent(inout), optional :: projected_lambda_sum
    type(matrix_t), intent(inout), optional :: projected_correlation
    integer :: step, r, e
    integer :: i, j

    r = states%get_nrows()
    if ((present(exact_lambda_history) .neqv. present(exact_lambda_sum)) .or. &
         (present(exact_lambda_history) .neqv. present(exact_correlation))) &
         call neko_error('incomplete exact ROM sensitivity correlation outputs')
    if ((present(projected_lambda_history) .neqv. present(projected_lambda_sum)) .or. &
         (present(projected_lambda_history) .neqv. present(projected_correlation))) &
         call neko_error('incomplete projected ROM sensitivity correlation outputs')

    if (present(exact_lambda_history)) then
       if (exact_lambda_history%get_nrows() /= r .or. &
            exact_lambda_history%get_ncols() < steps .or. &
            exact_lambda_sum%size() /= r .or. &
            exact_correlation%get_nrows() /= r .or. &
            exact_correlation%get_ncols() /= r) &
            call neko_error('exact ROM sensitivity correlation shape mismatch')
       do step = 1, steps
          exact_lambda_sum%x = exact_lambda_sum%x + &
               exact_lambda_history%x(:,step)
          do i = 1, r
             do j = 1, r
                exact_correlation%x(i,j) = exact_correlation%x(i,j) + &
                     exact_lambda_history%x(i,step) * states%x(j,step+1)
             end do
          end do
       end do
    end if

    if (present(projected_lambda_history)) then
       e = projected_lambda_history%get_nrows()
       if (projected_lambda_history%get_ncols() < steps .or. &
            projected_lambda_sum%size() /= e .or. &
            projected_correlation%get_nrows() /= e .or. &
            projected_correlation%get_ncols() /= r) &
            call neko_error('projected ROM sensitivity correlation shape mismatch')
       do step = 1, steps
          projected_lambda_sum%x = projected_lambda_sum%x + &
               projected_lambda_history%x(:,step)
          do i = 1, e
             do j = 1, r
                projected_correlation%x(i,j) = projected_correlation%x(i,j) + &
                     projected_lambda_history%x(i,step) * states%x(j,step+1)
             end do
          end do
       end do
    end if
  end subroutine rom_sensitivity_accumulate_correlations

  !> Assemble the raw pointwise physical density before design mapping.
  !! The resulting vector is not mass weighted. The Brinkman mapping and its
  !! average SEM sensitivity projection are applied by the routines below.
  subroutine rom_sensitivity_compute_density(basis, lift, objectives, &
       cost_total, cost_sum_a, cost_sum_aa, &
       lambda_sum, correlation, enriched_lambda_sum, enriched_correlation, &
       dt, forward_constrained_enriched, experimental_algebraic, &
       basis_transform_adaptive, basis_transform_tau, source_name, &
       needs_adaptive_mode_pullback, density)
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    type(rom_objective_config_t), intent(in) :: objectives
    logical, intent(in) :: forward_constrained_enriched
    logical, intent(in) :: experimental_algebraic, basis_transform_adaptive
    type(vector_t), intent(in) :: cost_sum_a, lambda_sum
    type(matrix_t), intent(in) :: cost_sum_aa, correlation, enriched_correlation
    type(vector_t), intent(in) :: enriched_lambda_sum
    real(kind=rp), intent(in) :: cost_total, dt, basis_transform_tau
    character(len=*), intent(in) :: source_name
    logical, intent(out) :: needs_adaptive_mode_pullback
    type(vector_t), intent(inout) :: density
    type(vector_t), pointer :: lift_square, direct, masked_direct, product, component_sum
    type(vector_ptr_t) :: mode_sum(3)
    integer :: lift_square_index, direct_index, masked_direct_index, product_index
    integer :: component_sum_index, mode_sum_index(3)
    integer :: i, j, c, r, e, n
    logical :: use_projected

    if (source_name /= 'exact_galerkin' .and. source_name /= 'projected_adjoint' .and. &
         source_name /= 'lagged_basis' .and. source_name /= 'exact_algebraic') &
         call neko_error('unknown ROM sensitivity source')
    if (source_name == 'exact_algebraic' .and. &
         (.not. experimental_algebraic .or. .not. basis_transform_adaptive)) &
         call neko_error('exact_algebraic sensitivity requires algebraic adaptive modes')
    use_projected = forward_constrained_enriched .and. &
         source_name == 'projected_adjoint'
    if (source_name == 'projected_adjoint' .and. .not. forward_constrained_enriched) &
         call neko_error('projected_adjoint requires independent forward and adjoint spaces')
    if (source_name == 'lagged_basis' .and. forward_constrained_enriched) &
         call neko_error('lagged_basis is unavailable for independently projected adjoints')
    if (experimental_algebraic .and. source_name == 'exact_galerkin') &
         call neko_error('adaptive Galerkin sensitivities must select exact_algebraic or lagged_basis')
    needs_adaptive_mode_pullback = rom_sensitivity_requires_adaptive_mode_pullback( &
         basis_transform_adaptive,basis_transform_tau,source_name)

    r = size(basis%velocity_modes, 2)
    ! Residual sensitivities are defined on the physical velocity layout
    ! whether or not a Brinkman objective is active.
    n = lift%velocity_vectors(1)%size()
    e = basis%get_enriched_adjoint_rank()
    if (use_projected) then
       if (enriched_lambda_sum%size() /= e .or. &
            enriched_correlation%get_nrows() /= e .or. &
            enriched_correlation%get_ncols() /= r) &
            call neko_error('projected-adjoint ROM sensitivity has inconsistent reduced shapes')
    else
       if (lambda_sum%size() /= r .or. correlation%get_nrows() /= r .or. &
            correlation%get_ncols() /= r) &
            call neko_error('exact ROM sensitivity has inconsistent reduced shapes')
    end if
    if (density%size() /= n) call density%init(n)
    call vector_cmult(density, 0.0_rp)
    mode_sum_index = 0
    call neko_scratch_registry%request_vector(lift_square, lift_square_index, n, .true.)
    call neko_scratch_registry%request_vector(direct, direct_index, n, .true.)
    call neko_scratch_registry%request_vector(masked_direct, masked_direct_index, n, .true.)
    call neko_scratch_registry%request_vector(product, product_index, n, .true.)
    call neko_scratch_registry%request_vector(component_sum, component_sum_index, n, .true.)
    call vector_vdot3(lift_square, lift%velocity_vectors(1), lift%velocity_vectors(2), &
         lift%velocity_vectors(3), lift%velocity_vectors(1), lift%velocity_vectors(2), &
         lift%velocity_vectors(3))
    direct = 0.0_rp
    if (objectives%includes_brinkman()) then
       call vector_cmult2(direct, lift_square, cost_total)
       do c = 1, 3
          call neko_scratch_registry%request_vector(mode_sum(c)%ptr, mode_sum_index(c), n, .true.)
          mode_sum(c)%ptr = 0.0_rp
          do j = 1, r
             call vector_add2s2(mode_sum(c)%ptr, basis%velocity_modes(c,j), cost_sum_a%x(j))
          end do
          call vector_col3(component_sum, lift%velocity_vectors(c), mode_sum(c)%ptr)
          call vector_add2s2(direct, component_sum, 2.0_rp)
       end do
       do j = 1, r
          do c = 1, r
             component_sum = 0.0_rp
             call vector_col3(component_sum, basis%velocity_modes(1,j), basis%velocity_modes(1,c))
             call vector_col3(product, basis%velocity_modes(2,j), basis%velocity_modes(2,c))
             call vector_add2(component_sum, product)
             call vector_col3(product, basis%velocity_modes(3,j), basis%velocity_modes(3,c))
             call vector_add2(component_sum, product)
             call vector_add2s2(direct, component_sum, cost_sum_aa%x(j,c))
          end do
       end do
       call objectives%apply_brinkman_mask(direct,masked_direct)
       call vector_cmult(masked_direct, 0.5_rp / &
            max(objectives%domain_value('brinkman_dissipation'), tiny(1.0_rp)))
       density = masked_direct
    end if

    if (use_projected) then
       do i = 1, e
          component_sum = 0.0_rp
          do c = 1, 3
             call vector_col3(product, basis%test_velocity_modes(c,i), lift%velocity_vectors(c))
             call vector_add2(component_sum, product)
          end do
          call vector_add2s2(density, component_sum, -dt * enriched_lambda_sum%x(i))
          do j = 1, r
             component_sum = 0.0_rp
             do c = 1, 3
                call vector_col3(product, basis%test_velocity_modes(c,i), basis%velocity_modes(c,j))
                call vector_add2(component_sum, product)
             end do
             call vector_add2s2(density, component_sum, -dt * enriched_correlation%x(i,j))
          end do
       end do
    else
       do j = 1, r
          component_sum = 0.0_rp
          do c = 1, 3
             if (forward_constrained_enriched) then
                call vector_col3(product, basis%velocity_modes(c,j), lift%velocity_vectors(c))
             else
                call vector_col3(product, basis%test_velocity_modes(c,j), lift%velocity_vectors(c))
             end if
             call vector_add2(component_sum, product)
          end do
          call vector_add2s2(density, component_sum, -dt * lambda_sum%x(j))
          do c = 1, r
             component_sum = 0.0_rp
             do n = 1, 3
                if (forward_constrained_enriched) then
                   call vector_col3(product, basis%velocity_modes(n,j), basis%velocity_modes(n,c))
                else
                   call vector_col3(product, basis%test_velocity_modes(n,j), basis%velocity_modes(n,c))
                end if
                call vector_add2(component_sum, product)
             end do
             call vector_add2s2(density, component_sum, -dt * correlation%x(j,c))
          end do
       end do
    end if

    do c = 1, 3
       if (mode_sum_index(c) > 0) then
          call neko_scratch_registry%relinquish_vector(mode_sum_index(c))
          call mode_sum(c)%free()
       end if
    end do
    call neko_scratch_registry%relinquish_vector([lift_square_index, direct_index, &
         masked_direct_index, product_index, component_sum_index])
    nullify(lift_square, direct, masked_direct, product, component_sum)
  end subroutine rom_sensitivity_compute_density

  !> Pull a raw pointwise density back to design variables using native mapping.
  subroutine rom_sensitivity_project_density(design, density, output)
    class(design_t), intent(inout) :: design
    type(vector_t), intent(in) :: density
    type(vector_t), intent(inout) :: output
    call vector_copy(output, density)
    call design%map_backward(output)
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_sensitivity(output)
       call des%project_sensitivity(output)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
  end subroutine rom_sensitivity_project_density

  !> Row adapter for diagnostics that hold the incoming raw density as a host array.
  subroutine rom_sensitivity_project_density_row(design, density, output)
    class(design_t), intent(inout) :: design
    real(kind=rp), intent(in) :: density(:)
    real(kind=rp), intent(out) :: output(:)
    type(vector_t), pointer :: input, result
    integer :: input_index, result_index
    if (size(output) /= size(density)) call neko_error('ROM sensitivity row shape mismatch')
    call neko_scratch_registry%request_vector(input, input_index, size(density), .true.)
    call neko_scratch_registry%request_vector(result, result_index, size(density), .true.)
    input%x = density
    if (NEKO_BCKND_DEVICE .eq. 1) call input%copy_from(HOST_TO_DEVICE, sync = .true.)
    call design%map_backward(input)
    select type (des => design)
    type is (brinkman_design_t)
       call des%get_sensitivity(result)
       call des%project_sensitivity(result)
    class default
       call neko_error('rom_mma requires a Brinkman design')
    end select
    if (NEKO_BCKND_DEVICE .eq. 1) call result%copy_from(DEVICE_TO_HOST, sync = .true.)
    output = result%x
    call neko_scratch_registry%relinquish_vector([input_index, result_index])
    nullify(input, result)
  end subroutine rom_sensitivity_project_density_row

end module rom_sensitivity
