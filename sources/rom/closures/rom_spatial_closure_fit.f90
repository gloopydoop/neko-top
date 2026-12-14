!> Stream POD snapshots and fit the spatial closure through its owning component.
!! The caller supplies narrow basis, lift and operator context; this module owns
!! closure-specific reference projection, convection sampling and calibration.
module rom_spatial_closure_fit
  use num_types, only: rp
  use vector, only: vector_t
  use field, only: field_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use simulation_POD_state_recover, only: POD_state_recover_t
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use rom_overintegration, only: rom_overintegration_t
  use rom_closure_contract, only: rom_spatial_pod_fit_closure_t
  use rom_assembly, only: rom_assemble_cross_mass, rom_assemble_diffusion_petrov, &
       rom_assemble_scalar_diffusion_petrov, rom_snapshot_projector_t
  use rom_spatial_derivatives, only: rom_spatial_gll_gradient
  use operators, only: opgrad
  use vector_math, only: vector_add2
  use utils, only: neko_error
  use logger, only: neko_log
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use mpi_f08, only: MPI_WTIME
  use comm, only: pe_rank
  implicit none
  private
  public :: rom_spatial_closure_fit_from_pod
contains
  subroutine rom_spatial_closure_fit_from_pod(closure, simulation, basis, weights, lift, &
       scalar_diffusivity, convection_gl, has_scalar_requested, dealias, nu, trial_mass, linear, &
       diffusion, low_q, outer_id, is_root)
    class(rom_spatial_pod_fit_closure_t), intent(inout) :: closure
    type(simulation_t), intent(inout) :: simulation
    type(rom_basis_t), target, intent(in) :: basis
    type(vector_t), target, intent(in) :: weights
    type(vector_t), intent(in) :: scalar_diffusivity
    type(rom_lift_t), intent(in) :: lift
    type(rom_overintegration_t), target, intent(inout) :: convection_gl
    logical, intent(in) :: has_scalar_requested, dealias, is_root
    real(kind=rp), intent(in) :: nu
    type(matrix_t), intent(in) :: trial_mass, diffusion, low_q(:)
    type(matrix_t), intent(inout) :: linear
    integer, intent(in) :: outer_id
    type(rom_snapshot_projector_t) :: projector
    type(matrix_t) :: block_overlap, block_diffusion, block_scalar_diffusion, low_scalar_diffusion
    type(vector_t) :: block_scalar_lift, low_scalar_lift
    type(vector_t), allocatable :: high_velocity(:,:), high_gradients(:,:,:)
    type(vector_t), allocatable :: high_scalar(:), high_scalar_gradients(:,:)
    type(vector_t), target :: snapshot_velocity(3), gl_velocity(3), snapshot_scalar, gl_scalar
    type(vector_t) :: snapshot_gradients(3,3), snapshot_scalar_gradients(3)
    type(vector_t), pointer :: state_velocity(:), state_scalar, state_weights
    type(vector_t), pointer :: test_velocity(:,:), test_scalar(:)
    real(kind=rp), allocatable :: times(:), high_coefficients(:,:), overlap(:,:), selector(:)
    real(kind=rp), allocatable :: reduced_coefficients(:,:), targets(:,:)
    real(kind=rp), allocatable :: high_convection_samples(:,:)
    real(kind=rp), allocatable :: high_diffusion(:,:), high_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: other_diffusion(:,:), other_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: lift_convection(:), high_convection(:)
    integer, parameter :: block_capacity = 4
    integer :: n, nf, m, r, nt, mode, c, i, k, base, b, elem, n_eval, capacity
    logical :: has_scalar
    real(kind=rp) :: started, linear_done, samples_done
    character(len=256) :: message

    if (.not. closure%is_active()) return
    if (.not. allocated(simulation%state_recover)) call neko_error( &
         'spatial POD closure requires ordinary POD state recovery')
    started = real(MPI_WTIME(),rp)
    nf = 3
    if (has_scalar_requested) nf = 4
    select type (recovery => simulation%state_recover)
    type is (POD_state_recover_t)
    call recovery%get_spatial_pod_reference(times=times,coefficients=high_coefficients,has_scalar=has_scalar)
    if (has_scalar .neqv. has_scalar_requested) call neko_error( &
         'spatial POD closure reference scalar state does not match the ROM')
    n = simulation%fluid%u%dof%size()
    m = size(high_coefficients,2); nt = size(times); r = basis%n_modes
    if (size(high_coefficients,1) /= nt .or. m < 1 .or. nt < r .or. &
         size(basis%test_velocity_modes,2) /= r .or. size(low_q) /= r) &
         call neko_error('spatial POD closure reference and retained basis dimensions are inconsistent')
    if (has_scalar) then
       if (size(basis%test_scalar_modes) /= r) call neko_error('spatial POD closure scalar test rank mismatch')
    end if
    if (any(.not. ieee_is_finite(times)) .or. any(times(2:nt) <= times(1:nt-1))) &
         call neko_error('spatial POD closure reference times must increase strictly')
    if (any(.not. ieee_is_finite(high_coefficients))) call neko_error('nonfinite spatial POD coefficients')
    call neko_log%section('Spatial closure')
    call neko_log%message('Method            : Direct snapshot evaluation')
    write(message,'(A,I0)') 'Recovery modes    : ',m
    call neko_log%message(trim(message))
    write(message,'(A,I0)') 'Reference samples : ',nt
    call neko_log%message(trim(message))

    allocate(overlap(r,m), high_diffusion(r,m), selector(m))
    if (has_scalar) allocate(high_scalar_diffusion(r,m))
    selector = 0.0_rp
    if (has_scalar) high_scalar_diffusion = 0.0_rp
    capacity = min(block_capacity,m)
    allocate(high_velocity(3,capacity),high_gradients(3,capacity,3))
    if (has_scalar) allocate(high_scalar(capacity),high_scalar_gradients(capacity,3))
    do mode = 1, capacity
       do c = 1, 3
          call high_velocity(c,mode)%init(n)
          do i = 1, 3
             call high_gradients(c,mode,i)%init(n)
          end do
       end do
       if (has_scalar) then
          call high_scalar(mode)%init(n)
          do i = 1, 3
             call high_scalar_gradients(mode,i)%init(n)
          end do
       end if
    end do

    ! Mass projection and omitted linear diffusion diagnostics only scale
    ! with the recovery rank. Keep the work vectors allocated across blocks.
    ! Shared affine-lift diffusion cancels in the high-minus-low difference.
    do base = 1, m, capacity
       b = min(capacity,m-base+1)
       do mode = 1, b
          selector(base+mode-1) = 1.0_rp
          if (has_scalar) then
             call recovery%combine_spatial_pod_modes(selector,high_velocity(:,mode),high_scalar(mode))
          else
             call recovery%combine_spatial_pod_modes(selector,high_velocity(:,mode))
          end if
          selector(base+mode-1) = 0.0_rp
          do c = 1, 3
             call rom_spatial_gll_gradient(simulation%fluid%c_Xh,high_velocity(c,mode), &
                  high_gradients(c,mode,1),high_gradients(c,mode,2),high_gradients(c,mode,3))
          end do
          if (has_scalar) call rom_spatial_gll_gradient(simulation%scalars%scalar_fields(1)%scalar%c_Xh, &
               high_scalar(mode),high_scalar_gradients(mode,1), &
               high_scalar_gradients(mode,2),high_scalar_gradients(mode,3))
       end do
       if (has_scalar) then
          call rom_assemble_cross_mass(weights,high_velocity(:,1:b),basis%test_velocity_modes, &
               block_overlap,scalar_trial_modes=high_scalar(1:b), &
               scalar_test_modes=basis%test_scalar_modes,scalar_weight=basis%scalar_metric_weight)
       else
          call rom_assemble_cross_mass(weights,high_velocity(:,1:b),basis%test_velocity_modes,block_overlap)
       end if
       overlap(:,base:base+b-1) = block_overlap%x
       call rom_assemble_diffusion_petrov(weights,nu, &
            basis%test_velocity_gradients,high_gradients(:,1:b,:),block_diffusion)
       high_diffusion(:,base:base+b-1) = block_diffusion%x
       if (has_scalar) then
          call rom_assemble_scalar_diffusion_petrov(weights,basis%scalar_metric_weight, &
               scalar_diffusivity,basis%test_scalar_gradients,high_scalar_gradients(1:b,:), &
               lift%scalar_gradient_vectors,block_scalar_diffusion,block_scalar_lift)
          high_scalar_diffusion(:,base:base+b-1) = block_scalar_diffusion%x
          call block_scalar_diffusion%free(); call block_scalar_lift%free()
       end if
       call block_overlap%free(); call block_diffusion%free()
    end do
    do mode = 1, capacity
       do c = 1, 3
          call high_velocity(c,mode)%free()
          do i = 1, 3
             call high_gradients(c,mode,i)%free()
          end do
       end do
       if (has_scalar) then
          call high_scalar(mode)%free()
          do i = 1, 3
             call high_scalar_gradients(mode,i)%free()
          end do
       end if
    end do
    deallocate(high_velocity,high_gradients)
    if (has_scalar) deallocate(high_scalar,high_scalar_gradients)

    allocate(reduced_coefficients(r,nt),targets(r,nt), &
         other_diffusion(r,nt),lift_convection(r), &
         high_convection(r),high_convection_samples(r,nt))
    if (has_scalar) then
       allocate(other_scalar_diffusion(r,nt))
       call rom_assemble_scalar_diffusion_petrov(weights,basis%scalar_metric_weight, &
            scalar_diffusivity,basis%test_scalar_gradients,basis%scalar_gradients, &
            lift%scalar_gradient_vectors,low_scalar_diffusion,low_scalar_lift)
       call closure%project_reference(overlap,high_coefficients, &
            trial_mass,high_diffusion,diffusion,reduced_coefficients,other_diffusion, &
            high_scalar_diffusion,low_scalar_diffusion,other_scalar_diffusion)
       call low_scalar_diffusion%free(); call low_scalar_lift%free()
    else
       call closure%project_reference(overlap,high_coefficients, &
            trial_mass,high_diffusion,diffusion,reduced_coefficients,other_diffusion)
    end if
    linear_done = real(MPI_WTIME(),rp)

    ! Reuse the ordinary ROM GL grid. No per-block GL initialisations,
    ! high-rank tensor, or duplicate low-rank nonlinear assembly.
    elem = simulation%fluid%c_Xh%msh%nelv
    if (dealias) then
       if (.not. convection_gl%initialized) call neko_error('spatial closure GL workspace not initialised')
       state_weights => convection_gl%weights
       test_velocity => convection_gl%test_velocity_modes
       if (has_scalar) test_scalar => convection_gl%test_scalar_modes
       state_velocity => gl_velocity
       if (has_scalar) state_scalar => gl_scalar
    else
       state_weights => weights
       test_velocity => basis%test_velocity_modes
       if (has_scalar) test_scalar => basis%test_scalar_modes
       state_velocity => snapshot_velocity
       if (has_scalar) state_scalar => snapshot_scalar
    end if
    n_eval = state_weights%size()
    do c = 1, 3
       call snapshot_velocity(c)%init(n)
       if (dealias) call gl_velocity(c)%init(n_eval)
       do i = 1, 3
          call snapshot_gradients(c,i)%init(n_eval)
       end do
    end do
    if (has_scalar) then
       call snapshot_scalar%init(n)
       if (dealias) call gl_scalar%init(n_eval)
       do i = 1, 3
          call snapshot_scalar_gradients(i)%init(n_eval)
       end do
       call projector%init(test_velocity,test_scalar)
    else
       call projector%init(test_velocity)
    end if

    ! The low-order constant also contains diffusion of the lift. Evaluate
    ! only the common convective lift constant once, and subtract it along
    ! with the already available low-order convection L and Q.
    if (dealias) then
       if (has_scalar) then
          call projector%evaluate(state_weights,convection_gl%lift_velocity, &
               convection_gl%lift_gradients,test_velocity,lift_convection, &
               basis%scalar_metric_weight,convection_gl%scalar_lift_gradients,test_scalar)
       else
          call projector%evaluate(state_weights,convection_gl%lift_velocity, &
               convection_gl%lift_gradients,test_velocity,lift_convection)
       end if
    else
       if (has_scalar) then
          call projector%evaluate(state_weights,lift%velocity_vectors,lift%gradient_vectors, &
               test_velocity,lift_convection,basis%scalar_metric_weight,lift%scalar_gradient_vectors,test_scalar)
       else
          call projector%evaluate(state_weights,lift%velocity_vectors,lift%gradient_vectors,test_velocity,lift_convection)
       end if
    end if
    do k = 1, nt
       if (has_scalar) then
          call recovery%combine_spatial_pod_modes(high_coefficients(k,:),snapshot_velocity,snapshot_scalar)
          call vector_add2(snapshot_scalar,lift%scalar_vector)
       else
          call recovery%combine_spatial_pod_modes(high_coefficients(k,:),snapshot_velocity)
       end if
       do c = 1, 3
          call vector_add2(snapshot_velocity(c),lift%velocity_vectors(c))
          if (dealias) then
             call convection_gl%adv%GLL_to_GL%map(gl_velocity(c)%x,snapshot_velocity(c)%x, &
                  elem,convection_gl%adv%Xh_GL)
             call opgrad(snapshot_gradients(c,1)%x,snapshot_gradients(c,2)%x,snapshot_gradients(c,3)%x, &
                  gl_velocity(c)%x,convection_gl%adv%coef_GL)
          else
             call rom_spatial_gll_gradient(simulation%fluid%c_Xh,snapshot_velocity(c), &
                  snapshot_gradients(c,1),snapshot_gradients(c,2),snapshot_gradients(c,3))
          end if
       end do
       if (has_scalar) then
          if (dealias) then
             call convection_gl%adv%GLL_to_GL%map(gl_scalar%x,snapshot_scalar%x,elem,convection_gl%adv%Xh_GL)
             call opgrad(snapshot_scalar_gradients(1)%x,snapshot_scalar_gradients(2)%x, &
                  snapshot_scalar_gradients(3)%x,gl_scalar%x,convection_gl%adv%coef_GL)
          else
             call rom_spatial_gll_gradient(simulation%scalars%scalar_fields(1)%scalar%c_Xh,snapshot_scalar, &
                  snapshot_scalar_gradients(1),snapshot_scalar_gradients(2),snapshot_scalar_gradients(3))
          end if
          call projector%evaluate(state_weights,state_velocity,snapshot_gradients,test_velocity,high_convection, &
               basis%scalar_metric_weight,snapshot_scalar_gradients,test_scalar)
       else
          call projector%evaluate(state_weights,state_velocity,snapshot_gradients,test_velocity,high_convection)
       end if
       high_convection_samples(:,k) = high_convection
    end do
    samples_done = real(MPI_WTIME(),rp)
    call closure%form_residual_targets(reduced_coefficients, &
         high_convection_samples, lift_convection, linear, low_q, targets)
    if (any(.not. ieee_is_finite(targets))) call neko_error('nonfinite spatial closure targets')
    if (has_scalar) then
       call closure%fit(times,reduced_coefficients,targets,diffusion,linear, &
            other_diffusion,other_scalar_diffusion,basis%forward_family_indices, &
            is_root,max(0,outer_id))
    else
       call closure%fit(times,reduced_coefficients,targets,diffusion,linear, &
            other_diffusion,forward_indices=basis%forward_family_indices, &
            is_root=is_root,outer_id=max(0,outer_id))
    end if
    write(message,'(A,F12.4)') 'Projection (s)    : ',linear_done-started
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Snapshots (s)     : ',samples_done-linear_done
    call neko_log%message(trim(message))
    write(message,'(A,F12.4)') 'Fit/export (s)    : ',real(MPI_WTIME(),rp)-samples_done
    call neko_log%message(trim(message))
    call neko_log%end_section()
    call projector%free()
    nullify(state_velocity,state_scalar,state_weights,test_velocity,test_scalar)
    do c = 1, 3
       call snapshot_velocity(c)%free()
       if (dealias) call gl_velocity(c)%free()
       do i = 1, 3
          call snapshot_gradients(c,i)%free()
       end do
    end do
    if (has_scalar) then
       call snapshot_scalar%free()
       if (dealias) call gl_scalar%free()
       do i = 1, 3
          call snapshot_scalar_gradients(i)%free()
       end do
    end if
    class default
       call neko_error('spatial POD closure requires ordinary instantaneous POD data')
    end select
  end subroutine rom_spatial_closure_fit_from_pod
end module rom_spatial_closure_fit
