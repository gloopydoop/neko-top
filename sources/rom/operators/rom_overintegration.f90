!> Fixed-basis staging on the native Gauss-Legendre overintegration grid.
!!
!! This helper deliberately owns Neko's adv_dealias_t stack: its GL space,
!! mapped geometric coefficients and GLL-to-GL interpolator use the same
!! quadrature convention as the full-order advection factory.  ROM assembly
!! can then contract these vectors using the existing vector_math kernels.
module rom_overintegration
  use num_types, only: rp
  use vector, only: vector_t
  use coefs, only: coef_t
  use dofmap, only: dofmap_t
  use gather_scatter, only: gs_t
  use adv_dealias, only: adv_dealias_t
  use operators, only: opgrad
  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: HOST_TO_DEVICE
  implicit none
  private

  public :: rom_overintegration_t

  type :: rom_overintegration_t
     type(adv_dealias_t) :: adv
     ! The advection stack intentionally has only mapped derivative metrics.
     ! Own a complete GL coefficient stack for its native quadrature weights.
     type(dofmap_t) :: dofmap_gl
     type(gs_t) :: gs_gl
     type(coef_t) :: coef_gl_full
     type(vector_t) :: weights
     type(vector_t), allocatable :: velocity_modes(:, :)
     type(vector_t), allocatable :: velocity_gradients(:, :, :)
     type(vector_t), allocatable :: test_velocity_modes(:, :)
     type(vector_t), allocatable :: test_velocity_gradients(:, :, :)
     type(vector_t), allocatable :: scalar_modes(:)
     type(vector_t), allocatable :: scalar_gradients(:, :)
     type(vector_t), allocatable :: test_scalar_modes(:)
     type(vector_t), allocatable :: test_scalar_gradients(:, :)
     type(vector_t) :: lift_velocity(3)
     type(vector_t) :: lift_gradients(3, 3)
     type(vector_t) :: scalar_lift
     type(vector_t) :: scalar_lift_gradients(3)
     logical :: initialized = .false.
     logical :: adv_initialized = .false.
     logical :: gl_coefficients_initialized = .false.
   contains
     procedure :: init => rom_overintegration_init
     procedure :: free => rom_overintegration_free
  end type rom_overintegration_t

contains

  !> Map the fixed GLL basis/lift to GL and differentiate it with native opgrad.
  !! Scalar arguments are optional and must be supplied as a complete group.
  subroutine rom_overintegration_init(this, coef_gll, lxd, velocity_modes, &
       test_velocity_modes, lift_velocity, scalar_modes, test_scalar_modes, &
       scalar_lift)
    class(rom_overintegration_t), intent(inout) :: this
    type(coef_t), intent(inout), target :: coef_gll
    integer, intent(in) :: lxd
    type(vector_t), intent(in) :: velocity_modes(:, :), test_velocity_modes(:, :)
    type(vector_t), intent(in) :: lift_velocity(3)
    type(vector_t), intent(in), optional :: scalar_modes(:), test_scalar_modes(:)
    type(vector_t), intent(in), optional :: scalar_lift
    integer :: n_gl, n_el, r, e, i, c, d
    logical :: has_scalar

    call this%free()
    if (lxd < 1) error stop 'ROM overintegration order must be positive'
    if (size(velocity_modes,1) /= 3 .or. size(test_velocity_modes,1) /= 3 .or. &
         size(velocity_modes,2) < 1 .or. size(test_velocity_modes,2) < 1) &
         error stop 'ROM overintegration velocity basis shape mismatch'
    r = size(velocity_modes,2)
    e = size(test_velocity_modes,2)
    has_scalar = present(scalar_modes) .or. present(test_scalar_modes) .or. &
         present(scalar_lift)
    if (has_scalar) then
       if (.not. present(scalar_modes) .or. .not. present(test_scalar_modes) .or. &
            .not. present(scalar_lift)) &
            error stop 'ROM overintegration scalar data must be supplied together'
       if (size(scalar_modes) /= r .or. size(test_scalar_modes) /= e) &
            error stop 'ROM overintegration scalar basis shape mismatch'
    end if

    call this%adv%init(lxd, coef_gll)
    this%adv_initialized = .true.
    call this%dofmap_gl%init(coef_gll%msh, this%adv%Xh_GL)
    call this%gs_gl%init(this%dofmap_gl)
    call this%coef_gl_full%init(this%gs_gl)
    this%gl_coefficients_initialized = .true.
    n_el = coef_gll%msh%nelv
    n_gl = n_el * this%adv%Xh_GL%lxyz
    call this%weights%init(n_gl)
    ! Native opgrad on adv%coef_GL already returns B_GL * grad(mode).
    ! The convection contractions must therefore use unit weights, not B_GL.
    ! This also applies to the lift, scalar and projected-adjoint terms.
    this%weights%x = 1.0_rp
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call this%weights%copy_from(HOST_TO_DEVICE, sync=.true.)

    allocate(this%velocity_modes(3,r), this%velocity_gradients(3,r,3))
    allocate(this%test_velocity_modes(3,e), this%test_velocity_gradients(3,e,3))
    do i = 1, r
       do c = 1, 3
          call this%velocity_modes(c,i)%init(n_gl)
          call map_mode(this, this%velocity_modes(c,i), velocity_modes(c,i), n_el)
          call init_gradient(this, this%velocity_gradients(c,i,1), &
               this%velocity_gradients(c,i,2), this%velocity_gradients(c,i,3), &
               this%velocity_modes(c,i), n_gl)
       end do
    end do
    do i = 1, e
       do c = 1, 3
          call this%test_velocity_modes(c,i)%init(n_gl)
          call map_mode(this, this%test_velocity_modes(c,i), &
               test_velocity_modes(c,i), n_el)
          call init_gradient(this, this%test_velocity_gradients(c,i,1), &
               this%test_velocity_gradients(c,i,2), &
               this%test_velocity_gradients(c,i,3), &
               this%test_velocity_modes(c,i), n_gl)
       end do
    end do
    do c = 1, 3
       call this%lift_velocity(c)%init(n_gl)
       call map_mode(this, this%lift_velocity(c), lift_velocity(c), n_el)
       call init_gradient(this, this%lift_gradients(c,1), this%lift_gradients(c,2), &
            this%lift_gradients(c,3), this%lift_velocity(c), n_gl)
    end do

    if (has_scalar) then
       allocate(this%scalar_modes(r), this%scalar_gradients(r,3))
       allocate(this%test_scalar_modes(e), this%test_scalar_gradients(e,3))
       do i = 1, r
          call this%scalar_modes(i)%init(n_gl)
          call map_mode(this, this%scalar_modes(i), scalar_modes(i), n_el)
          call init_gradient(this, this%scalar_gradients(i,1), &
               this%scalar_gradients(i,2), this%scalar_gradients(i,3), &
               this%scalar_modes(i), n_gl)
       end do
       do i = 1, e
          call this%test_scalar_modes(i)%init(n_gl)
          call map_mode(this, this%test_scalar_modes(i), test_scalar_modes(i), n_el)
          call init_gradient(this, this%test_scalar_gradients(i,1), &
               this%test_scalar_gradients(i,2), this%test_scalar_gradients(i,3), &
               this%test_scalar_modes(i), n_gl)
       end do
       call this%scalar_lift%init(n_gl)
       call map_mode(this, this%scalar_lift, scalar_lift, n_el)
       call init_gradient(this, this%scalar_lift_gradients(1), &
            this%scalar_lift_gradients(2), this%scalar_lift_gradients(3), &
            this%scalar_lift, n_gl)
    end if
    this%initialized = .true.
  end subroutine rom_overintegration_init

  subroutine map_mode(this, dst, src, n_el)
    class(rom_overintegration_t), intent(inout) :: this
    type(vector_t), intent(inout) :: dst
    type(vector_t), intent(in) :: src
    integer, intent(in) :: n_el
    call this%adv%GLL_to_GL%map(dst%x, src%x, n_el, this%adv%Xh_GL)
  end subroutine map_mode

  subroutine init_gradient(this, gx, gy, gz, mode, n_gl)
    class(rom_overintegration_t), intent(inout) :: this
    type(vector_t), intent(inout) :: gx, gy, gz
    type(vector_t), intent(in) :: mode
    integer, intent(in) :: n_gl
    call gx%init(n_gl)
    call gy%init(n_gl)
    call gz%init(n_gl)
    call opgrad(gx%x, gy%x, gz%x, mode%x, this%adv%coef_GL)
  end subroutine init_gradient

  subroutine rom_overintegration_free(this)
    class(rom_overintegration_t), intent(inout) :: this
    integer :: i, c, d
    if (allocated(this%velocity_modes)) then
       do i = 1, size(this%velocity_modes,2)
          do c = 1, size(this%velocity_modes,1)
             call this%velocity_modes(c,i)%free()
          end do
       end do
       deallocate(this%velocity_modes)
    end if
    if (allocated(this%test_velocity_modes)) then
       do i = 1, size(this%test_velocity_modes,2)
          do c = 1, size(this%test_velocity_modes,1)
             call this%test_velocity_modes(c,i)%free()
          end do
       end do
       deallocate(this%test_velocity_modes)
    end if
    if (allocated(this%velocity_gradients)) then
       do i = 1, size(this%velocity_gradients,2)
          do c = 1, size(this%velocity_gradients,1)
             do d = 1, size(this%velocity_gradients,3)
                call this%velocity_gradients(c,i,d)%free()
             end do
          end do
       end do
       deallocate(this%velocity_gradients)
    end if
    if (allocated(this%test_velocity_gradients)) then
       do i = 1, size(this%test_velocity_gradients,2)
          do c = 1, size(this%test_velocity_gradients,1)
             do d = 1, size(this%test_velocity_gradients,3)
                call this%test_velocity_gradients(c,i,d)%free()
             end do
          end do
       end do
       deallocate(this%test_velocity_gradients)
    end if
    if (allocated(this%scalar_modes)) then
       do i = 1, size(this%scalar_modes)
          call this%scalar_modes(i)%free()
       end do
       deallocate(this%scalar_modes)
    end if
    if (allocated(this%test_scalar_modes)) then
       do i = 1, size(this%test_scalar_modes)
          call this%test_scalar_modes(i)%free()
       end do
       deallocate(this%test_scalar_modes)
    end if
    if (allocated(this%scalar_gradients)) then
       do i = 1, size(this%scalar_gradients,1)
          do d = 1, size(this%scalar_gradients,2)
             call this%scalar_gradients(i,d)%free()
          end do
       end do
       deallocate(this%scalar_gradients)
    end if
    if (allocated(this%test_scalar_gradients)) then
       do i = 1, size(this%test_scalar_gradients,1)
          do d = 1, size(this%test_scalar_gradients,2)
             call this%test_scalar_gradients(i,d)%free()
          end do
       end do
       deallocate(this%test_scalar_gradients)
    end if
    do c = 1, 3
       call this%lift_velocity(c)%free()
       call this%scalar_lift_gradients(c)%free()
       do d = 1, 3
          call this%lift_gradients(c,d)%free()
       end do
    end do
    call this%scalar_lift%free()
    call this%weights%free()
    if (this%gl_coefficients_initialized) then
       call this%coef_gl_full%free()
       call this%gs_gl%free()
       call this%dofmap_gl%free()
       this%gl_coefficients_initialized = .false.
    end if
    if (this%adv_initialized) then
       call this%adv%free()
       this%adv_initialized = .false.
    end if
    this%initialized = .false.
  end subroutine rom_overintegration_free

end module rom_overintegration
