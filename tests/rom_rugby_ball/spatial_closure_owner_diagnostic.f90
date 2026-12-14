!> Verify spatial POD fitting and ownership of its reduced operator.
program rom_spatial_closure_owner_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use matrix, only: matrix_t
  use rom_spatial_closure, only: rom_spatial_closure_t
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t
  use utils, only: neko_error
  implicit none

  type(rom_spatial_closure_t) :: closure
  type(rom_closure_capabilities_t) :: capabilities
  type(rom_closure_compatibility_t) :: compatibility
  type(json_file) :: parameters, closure_parameters
  type(matrix_t) :: diffusion, linear, quadratic(2)
  real(kind=rp) :: times(3), coefficients(2,3), targets(2,3)
  real(kind=rp) :: high_convection(2,3), lift_convection(2)
  real(kind=rp) :: linear_before(2,2)
  real(kind=rp) :: other_diffusion(2,3), other_scalar_diffusion(2,3)
  real(kind=rp), allocatable :: operator_result(:,:), predicted_result(:,:)
  real(kind=rp) :: other_scalar_diffusion_norm
  integer :: forward_indices(1)
  integer :: i, k, retained_rank
  real(kind=rp), parameter :: tolerance = 1.0e-12_rp
  logical :: found
  character(len=1024) :: case_file

  if (command_argument_count() /= 1) &
       call neko_error('Usage: spatial_closure_owner_diagnostic CASE')
  call get_command_argument(1,case_file)
  call neko_init()
  parameters = json_read_file(trim(case_file))
  call parameters%update('state_recovery.type','pod',found)
  call closure_parameters%deserialize('{"type":"spatial"}')
  call closure%configure_from_json(closure_parameters)
  if (trim(closure%closure_type()) /= 'spatial' .or. .not. closure%is_active()) &
       call neko_error('spatial closure runtime identity/activation changed')
  call closure%validate_configuration(compatibility,parameters)
  if (.not. closure%is_enabled() .or. closure%uses_fd_check() .or. &
       closure%relative_cutoff_value() /= 0.0_rp) call neko_error( &
       'spatial closure JSON configuration owner changed defaults')
  call closure%capabilities(capabilities)
  if (.not. capabilities%fits_reference_trajectory .or. &
       .not. capabilities%diagnostic_fit_only .or. &
       capabilities%projected_adjoint) &
       call neko_error('spatial closure capability contract is incorrect')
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
  call closure%copy_fit_result(operator_result,predicted_result,retained_rank, &
       other_scalar_diffusion_norm)
  if (maxval(abs(operator_result-reshape([2.0_rp,0.0_rp,0.0_rp,0.0_rp], &
       [2,2]))) > tolerance .or. &
       maxval(abs(linear%x-(linear_before+operator_result))) > tolerance .or. &
       maxval(abs(predicted_result-targets)) > tolerance .or. retained_rank /= 1) &
       call neko_error('spatial closure owner changed the fitted forward-family operator')
  call closure%fit(times,coefficients,targets,diffusion,linear, &
       other_diffusion,forward_indices=forward_indices,is_root=.false.,outer_id=0)
  call closure%copy_fit_result(operator_result,predicted_result,retained_rank, &
       other_scalar_diffusion_norm)
  if (other_scalar_diffusion_norm /= 0.0_rp) &
       call neko_error('scalar-free spatial closure retained a scalar diffusion diagnostic')
  block
    type(matrix_t) :: projected_mass, projected_low, projected_scalar_low
    real(kind=rp) :: overlap(1,2), high_coefficients(2,2), high_diffusion(1,2)
    real(kind=rp) :: high_scalar_diffusion(1,2), reduced(1,2), other(1,2), other_scalar(1,2)
    call projected_mass%init(1,1); projected_mass%x = 2.0_rp
    call projected_low%init(1,1); projected_low%x = 1.0_rp
    call projected_scalar_low%init(1,1); projected_scalar_low%x = 0.5_rp
    overlap = reshape([1.0_rp,0.0_rp],[1,2])
    high_coefficients = reshape([2.0_rp,4.0_rp,3.0_rp,5.0_rp],[2,2])
    high_diffusion = reshape([10.0_rp,20.0_rp],[1,2])
    high_scalar_diffusion = reshape([1.0_rp,2.0_rp],[1,2])
    call closure%project_reference(overlap,high_coefficients,projected_mass, &
         high_diffusion,projected_low,reduced,other,high_scalar_diffusion, &
         projected_scalar_low,other_scalar)
    if (maxval(abs(reduced-reshape([1.0_rp,2.0_rp],[1,2]))) > tolerance .or. &
         maxval(abs(other-reshape([79.5_rp,139.0_rp],[1,2]))) > tolerance .or. &
         maxval(abs(other_scalar-reshape([7.5_rp,13.0_rp],[1,2]))) > tolerance) &
         call neko_error('spatial closure retained projection changed diffusion residuals')
    call projected_mass%free(); call projected_low%free()
    call projected_scalar_low%free()
  end block
  call closure%free()
  deallocate(operator_result,predicted_result)
  call quadratic(1)%free(); call quadratic(2)%free()
  call linear%free(); call diffusion%free()
  call neko_finalize()
  write(*,'(A)') 'SPATIAL_CLOSURE_OWNER_PASSED'
end program rom_spatial_closure_owner_diagnostic
