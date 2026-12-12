!> Native SEM derivative helpers used by ROM spatial operators and closures.
module rom_spatial_derivatives
  use num_types, only: rp
  use vector, only: vector_t
  use coefs, only: coef_t
  use operators, only: grad
  use neko_config, only: NEKO_BCKND_DEVICE
  implicit none
  private
  public :: rom_spatial_gll_gradient

contains

  !> Differentiate a GLL vector using Neko's physical-gradient operator.
  !! Host vector storage is remapped to the element layout expected by grad;
  !! no field allocation or copy is introduced.
  subroutine rom_spatial_gll_gradient(coef, state, gradient_x, gradient_y, gradient_z)
    type(coef_t), intent(in) :: coef
    type(vector_t), target, intent(in) :: state
    type(vector_t), target, intent(inout) :: gradient_x, gradient_y, gradient_z
    real(kind=rp), pointer, contiguous :: u(:,:,:,:), gx(:,:,:,:), gy(:,:,:,:), gz(:,:,:,:)
    integer :: lx, ly, lz, nel

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call grad(gradient_x%x_d,gradient_y%x_d,gradient_z%x_d,state%x_d,coef)
    else
       lx = coef%Xh%lx; ly = coef%Xh%ly; lz = coef%Xh%lz; nel = coef%msh%nelv
       u(1:lx,1:ly,1:lz,1:nel) => state%x
       gx(1:lx,1:ly,1:lz,1:nel) => gradient_x%x
       gy(1:lx,1:ly,1:lz,1:nel) => gradient_y%x
       gz(1:lx,1:ly,1:lz,1:nel) => gradient_z%x
       call grad(gx,gy,gz,u,coef)
    end if
  end subroutine rom_spatial_gll_gradient

end module rom_spatial_derivatives
