!> Verify spatial POD fitting and ownership of its reduced operator.
program rom_spatial_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use matrix, only: matrix_t
  use rom_closures, only: rom_spatial_closure_t
  use utils, only: neko_error
  implicit none

  type(rom_spatial_closure_t) :: closure
  type(matrix_t) :: diffusion, linear
  real(kind=rp) :: times(3), coefficients(2,3), targets(2,3)
  real(kind=rp) :: other_diffusion(2,3), other_scalar_diffusion(2,3)
  integer :: forward_indices(1)
  real(kind=rp), parameter :: tolerance = 1.0e-12_rp

  call neko_init()
  call diffusion%init(2,2); call linear%init(2,2)
  diffusion%x = 0.0_rp; linear%x = 0.0_rp
  times = [0.0_rp,1.0_rp,2.0_rp]
  coefficients(1,:) = [1.0_rp,2.0_rp,3.0_rp]
  coefficients(2,:) = [0.2_rp,0.3_rp,0.4_rp]
  targets(1,:) = [2.0_rp,4.0_rp,6.0_rp]
  targets(2,:) = 0.0_rp
  other_diffusion = 0.0_rp; other_scalar_diffusion = 0.0_rp
  forward_indices = [1]
  call closure%fit(times,coefficients,targets,diffusion,linear, &
       other_diffusion,other_scalar_diffusion,forward_indices,.true.,0)
  if (.not. allocated(closure%operator) .or. &
       maxval(abs(closure%operator-reshape([2.0_rp,0.0_rp,0.0_rp,0.0_rp], &
       [2,2]))) > tolerance .or. &
       maxval(abs(linear%x-closure%operator)) > tolerance .or. &
       maxval(abs(closure%predicted-targets)) > tolerance .or. &
       closure%retained_rank /= 1) &
       call neko_error('spatial closure owner changed the fitted forward-family operator')
  call closure%free()
  call linear%free(); call diffusion%free()
  call neko_finalize()
  write(*,'(A)') 'SPATIAL_CLOSURE_OWNER_PASSED'
end program rom_spatial_closure_owner_diagnostic
