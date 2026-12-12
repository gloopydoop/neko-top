!> Verify spatial POD fitting and ownership of its reduced operator.
program rom_spatial_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use matrix, only: matrix_t
  use rom_closures, only: rom_spatial_closure_t
  use utils, only: neko_error
  implicit none

  type(rom_spatial_closure_t) :: closure
  type(matrix_t) :: diffusion, linear, quadratic(2)
  real(kind=rp) :: times(3), coefficients(2,3), targets(2,3)
  real(kind=rp) :: high_convection(2,3), lift_convection(2)
  real(kind=rp) :: linear_before(2,2)
  real(kind=rp) :: other_diffusion(2,3), other_scalar_diffusion(2,3)
  integer :: forward_indices(1)
  integer :: i, k
  real(kind=rp), parameter :: tolerance = 1.0e-12_rp

  call neko_init()
  call diffusion%init(2,2); call linear%init(2,2)
  call quadratic(1)%init(2,2); call quadratic(2)%init(2,2)
  diffusion%x = 0.0_rp
  linear%x = reshape([0.2_rp,0.0_rp,0.0_rp,0.3_rp],[2,2])
  linear_before = linear%x
  quadratic(1)%x = reshape([0.1_rp,0.0_rp,0.0_rp,0.2_rp],[2,2])
  quadratic(2)%x = 0.0_rp
  times = [0.0_rp,1.0_rp,2.0_rp]
  coefficients(1,:) = [1.0_rp,2.0_rp,3.0_rp]
  coefficients(2,:) = [0.2_rp,0.3_rp,0.4_rp]
  targets(1,:) = [2.0_rp,4.0_rp,6.0_rp]
  targets(2,:) = 0.0_rp
  lift_convection = [0.4_rp,-0.1_rp]
  do k = 1, 3
     high_convection(:,k) = targets(:,k)+lift_convection+ &
          matmul(linear%x,coefficients(:,k))
     do i = 1, 2
        high_convection(i,k) = high_convection(i,k)+ &
             dot_product(coefficients(:,k),matmul(quadratic(i)%x,coefficients(:,k)))
     end do
  end do
  call closure%form_residual_targets(coefficients,high_convection, &
       lift_convection,linear,quadratic,targets)
  if (maxval(abs(targets(1,:)-[2.0_rp,4.0_rp,6.0_rp])) > tolerance .or. &
       maxval(abs(targets(2,:))) > tolerance) &
       call neko_error('spatial closure residual assembly changed its defect equation')
  other_diffusion = 0.0_rp; other_scalar_diffusion = 0.0_rp
  forward_indices = [1]
  call closure%fit(times,coefficients,targets,diffusion,linear, &
       other_diffusion,other_scalar_diffusion,forward_indices,.true.,0)
  if (.not. allocated(closure%operator) .or. &
       maxval(abs(closure%operator-reshape([2.0_rp,0.0_rp,0.0_rp,0.0_rp], &
       [2,2]))) > tolerance .or. &
       maxval(abs(linear%x-(linear_before+closure%operator))) > tolerance .or. &
       maxval(abs(closure%predicted-targets)) > tolerance .or. &
       closure%retained_rank /= 1) &
       call neko_error('spatial closure owner changed the fitted forward-family operator')
  call closure%free()
  call quadratic(1)%free(); call quadratic(2)%free()
  call linear%free(); call diffusion%free()
  call neko_finalize()
  write(*,'(A)') 'SPATIAL_CLOSURE_OWNER_PASSED'
end program rom_spatial_closure_owner_diagnostic
