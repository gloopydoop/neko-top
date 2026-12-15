!> Concrete ROM closure owner and its configuration, fitting, runtime, and lifecycle operations.
module rom_spatial_closure
  use json_module, only: json_file
  use json_utils, only: json_get_or_default
  use num_types, only: rp
  use matrix, only: matrix_t
  use lapack_interfaces, only: dgesvd, dsyev, dgesv
  use logger, only: neko_log
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t, rom_spatial_pod_fit_closure_t

  implicit none
  private
  type, extends(rom_spatial_pod_fit_closure_t), public :: rom_spatial_closure_t
     logical, private :: enabled = .false.
     logical, private :: fd_check = .false.
     real(kind=rp), private :: relative_cutoff = 0.0_rp
     real(kind=rp), allocatable, private :: operator(:,:), singular_values(:), eigenvalues(:)
     real(kind=rp), allocatable, private :: quadrature(:), predicted(:,:), residual(:,:)
     integer, private :: retained_rank = 0
     real(kind=rp), private :: absolute_cutoff = 0.0_rp, condition = 0.0_rp
     real(kind=rp), private :: residual_norm = 0.0_rp, relative_residual = 0.0_rp
     real(kind=rp), private :: antisymmetric_norm = 0.0_rp
     real(kind=rp), private :: other_velocity_diffusion_norm = 0.0_rp
     real(kind=rp), private :: other_scalar_diffusion_norm = 0.0_rp
     real(kind=rp), private :: actual_energy = 0.0_rp, predicted_energy = 0.0_rp
     real(kind=rp), private :: diffusion_cosine = 0.0_rp, diffusion_scale = 0.0_rp
   contains
     procedure, public :: closure_type => rom_spatial_closure_type
     procedure, public :: is_active => rom_spatial_closure_is_enabled
     procedure, public :: configure => rom_spatial_closure_configure
     procedure, public :: configure_from_json => &
          rom_spatial_closure_configure_from_json
     procedure, public :: is_enabled => rom_spatial_closure_is_enabled
     procedure, public :: uses_fd_check => rom_spatial_closure_uses_fd_check
     procedure, public :: relative_cutoff_value => rom_spatial_closure_relative_cutoff
     procedure, public :: copy_fit_result => rom_spatial_closure_copy_fit_result
     procedure, public :: validate_configuration => &
          rom_spatial_closure_validate_configuration
     procedure, public :: fit => rom_spatial_closure_fit
     procedure, public :: form_residual_targets => rom_spatial_closure_form_residual_targets
     procedure, public :: project_reference => rom_spatial_closure_project_reference
     procedure, public :: capabilities => rom_spatial_closure_capabilities
     procedure, public :: free => rom_spatial_closure_free
  end type rom_spatial_closure_t

contains
  function rom_spatial_closure_type(this) result(name)
    class(rom_spatial_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'spatial'
  end function rom_spatial_closure_type

  logical function rom_spatial_closure_is_enabled(this)
    class(rom_spatial_closure_t), intent(in) :: this
    rom_spatial_closure_is_enabled = this%enabled
  end function rom_spatial_closure_is_enabled

  logical function rom_spatial_closure_uses_fd_check(this)
    class(rom_spatial_closure_t), intent(in) :: this
    rom_spatial_closure_uses_fd_check = this%fd_check
  end function rom_spatial_closure_uses_fd_check

  real(kind=rp) function rom_spatial_closure_relative_cutoff(this)
    class(rom_spatial_closure_t), intent(in) :: this
    rom_spatial_closure_relative_cutoff = this%relative_cutoff
  end function rom_spatial_closure_relative_cutoff

  subroutine rom_spatial_closure_copy_fit_result(this, operator, predicted, &
       retained_rank, other_scalar_diffusion_norm)
    class(rom_spatial_closure_t), intent(in) :: this
    real(kind=rp), allocatable, intent(out) :: operator(:,:), predicted(:,:)
    integer, intent(out) :: retained_rank
    real(kind=rp), intent(out) :: other_scalar_diffusion_norm
    if (.not. allocated(this%operator) .or. .not. allocated(this%predicted)) &
         error stop 'ROM spatial closure fit result requested before fitting'
    operator = this%operator
    predicted = this%predicted
    retained_rank = this%retained_rank
    other_scalar_diffusion_norm = this%other_scalar_diffusion_norm
  end subroutine rom_spatial_closure_copy_fit_result

  subroutine rom_spatial_closure_validate_configuration(this, compatibility, parameters)
    class(rom_spatial_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    if (.not. this%enabled) return
    if (compatibility%scale_forward_adjoint_modes) call neko_error( &
         'scaled E:E does not support spatial POD closure')
    if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
         trim(compatibility%basis_adjoint) == 'forward') .or. &
         (trim(compatibility%basis_forward) == 'enriched' .and. &
         trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
         'spatial POD closure currently supports only F:F or E:E bases')
    if (trim(compatibility%formulation) /= 'forward_galerkin' .and. &
         trim(compatibility%formulation) /= 'enriched_galerkin') call neko_error( &
         'spatial POD closure requires a square Galerkin trial/test family')
    if (compatibility%history_outer_iterations /= 1) call neko_error( &
         'spatial POD closure requires history_outer_iterations=1')
    if (trim(compatibility%basis_transform) /= 'none' .or. &
         compatibility%differentiate_basis) call neko_error( &
         'spatial POD closure requires basis_transform=none and '// &
         'differentiate_basis=false')
    if (trim(compatibility%sensitivity_source) /= 'exact_galerkin') &
         call neko_error('spatial POD closure requires sensitivity_source=exact_galerkin')
    if (compatibility%diagnostic_audit) call neko_error( &
         'spatial POD closure does not support diagnostic_audit; use exact_galerkin sensitivity')
    if (trim(compatibility%time_scheme) /= 'bdf1') call neko_error( &
         'spatial POD closure currently requires time_scheme=bdf1')
    if (this%fd_check .and. compatibility%inner_iterations < 1) &
         call neko_error('spatial closure frozen directional FD check requires '// &
         'at least one MMA inner iteration')
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'pod') &
         call neko_error('spatial closure requires state_recovery.type=pod')
    if (compatibility%other_closures%molecular_diffusion_correction) call neko_error( &
         'spatial POD closure cannot be combined with molecular eddy_viscosity')
  end subroutine rom_spatial_closure_validate_configuration

  subroutine rom_spatial_closure_capabilities(this, capabilities)
    class(rom_spatial_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%fits_reference_trajectory = .true.
    capabilities%frozen_between_candidates = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%overintegrated_quadrature = .true.
    capabilities%streamed_recovery = .true.
    capabilities%diagnostic_fit_only = .true.
    capabilities%frozen_basis_only = .true.
    capabilities%directional_fd_check = this%fd_check
    capabilities%required_history_outer_iterations = 1
  end subroutine rom_spatial_closure_capabilities

  subroutine rom_spatial_closure_configure(this, enabled, fd_check, relative_cutoff)
    class(rom_spatial_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled, fd_check
    real(kind=rp), intent(in) :: relative_cutoff
    if (relative_cutoff < 0.0_rp) call neko_error( &
         'ROM spatial_closure.relative_cutoff must be nonnegative')
    if (fd_check .and. .not. enabled) call neko_error( &
         'spatial closure frozen directional FD check requires '// &
         'spatial_closure.enabled=true')
    this%enabled = enabled
    this%fd_check = fd_check
    this%relative_cutoff = relative_cutoff
  end subroutine rom_spatial_closure_configure

  subroutine rom_spatial_closure_configure_from_json(this, parameters)
    class(rom_spatial_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    logical :: enabled, fd_check
    real(kind=rp) :: relative_cutoff
    if (parameters%valid_path('enabled')) call neko_error( &
         'closures[].enabled is not used; presence activates the spatial closure')
    if (parameters%valid_path('frozen_directional_fd_check')) call neko_error( &
         'frozen_directional_fd_check is a developer diagnostic, not a CASE closure parameter')
    enabled = .true.
    call json_get_or_default(parameters, 'relative_cutoff', relative_cutoff,0.0_rp)
    fd_check = .false.
    call this%configure(enabled,fd_check,relative_cutoff)
  end subroutine rom_spatial_closure_configure_from_json

  !> Project streamed high-order states into retained coordinates and form
  !! the closure-owned high-minus-low diffusion residual diagnostics.
  subroutine rom_spatial_closure_project_reference(this, overlap, coefficients, &
       trial_mass, high_diffusion, low_diffusion, reduced_coefficients, &
       other_diffusion, high_scalar_diffusion, low_scalar_diffusion, &
       other_scalar_diffusion)
    class(rom_spatial_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: overlap(:,:), coefficients(:,:), high_diffusion(:,:)
    type(matrix_t), intent(in) :: trial_mass, low_diffusion
    real(kind=rp), intent(inout) :: reduced_coefficients(:,:), other_diffusion(:,:)
    real(kind=rp), intent(in), optional :: high_scalar_diffusion(:,:)
    type(matrix_t), intent(in), optional :: low_scalar_diffusion
    real(kind=rp), intent(inout), optional :: other_scalar_diffusion(:,:)
    real(kind=rp), allocatable :: system(:,:)
    integer, allocatable :: pivots(:)
    integer :: r, m, nt, info

    r = size(overlap,1); m = size(overlap,2); nt = size(coefficients,1)
    if (r < 1 .or. m < 1 .or. nt < r .or. &
         size(coefficients,2) /= m .or. size(high_diffusion,1) /= r .or. &
         size(high_diffusion,2) /= m .or. trial_mass%get_nrows() /= r .or. &
         trial_mass%get_ncols() /= r .or. low_diffusion%get_nrows() /= r .or. &
         low_diffusion%get_ncols() /= r .or. &
         any(shape(reduced_coefficients) /= [r,nt]) .or. &
         any(shape(other_diffusion) /= [r,nt])) &
         call neko_error('spatial closure projection dimensions are inconsistent')
    if ((present(high_scalar_diffusion) .neqv. present(low_scalar_diffusion)) .or. &
         (present(high_scalar_diffusion) .neqv. present(other_scalar_diffusion))) &
         call neko_error('spatial closure scalar diffusion inputs are incomplete')
    reduced_coefficients = matmul(overlap,transpose(coefficients))
    allocate(system(r,r),pivots(r)); system = trial_mass%x
    call dgesv(r,nt,system,r,pivots,reduced_coefficients,r,info)
    if (info /= 0 .or. any(.not. ieee_is_finite(reduced_coefficients))) &
         call neko_error('spatial closure retained-coordinate mass projection failed')
    other_diffusion = matmul(high_diffusion,transpose(coefficients))- &
         matmul(low_diffusion%x,reduced_coefficients)
    if (present(high_scalar_diffusion)) then
       if (any(shape(high_scalar_diffusion) /= [r,m]) .or. &
            low_scalar_diffusion%get_nrows() /= r .or. &
            low_scalar_diffusion%get_ncols() /= r .or. &
            any(shape(other_scalar_diffusion) /= [r,nt])) &
            call neko_error('spatial closure scalar diffusion dimensions are inconsistent')
       other_scalar_diffusion = matmul(high_scalar_diffusion,transpose(coefficients))- &
            matmul(low_scalar_diffusion%x,reduced_coefficients)
       ! The supplied implicit diffusion includes the scalar block. Remove
       ! that block from the velocity-only diagnostic (neither enters the fit).
       other_diffusion = other_diffusion+matmul(low_scalar_diffusion%x,reduced_coefficients)
    end if
  end subroutine rom_spatial_closure_project_reference

  !> Fit the spatial transport residual on the observed forward-family block.
  !! The fitted operator and its sample-space evidence remain closure-owned.
  subroutine rom_spatial_closure_fit(this, times, coefficients, targets, &
       diffusion, linear, other_diffusion, other_scalar_diffusion, &
       forward_indices, is_root, outer_id)
    class(rom_spatial_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: times(:), coefficients(:,:), targets(:,:)
    type(matrix_t), intent(in) :: diffusion
    type(matrix_t), intent(inout) :: linear
    real(kind=rp), intent(in) :: other_diffusion(:,:)
    real(kind=rp), intent(in), optional :: other_scalar_diffusion(:,:)
    integer, intent(in) :: forward_indices(:), outer_id
    logical, intent(in) :: is_root
    real(kind=rp), allocatable :: xw(:,:), cw(:,:), u(:,:), vt(:,:), work(:), eigen_work(:)
    real(kind=rp), allocatable :: symmetric(:,:), antisymmetric(:,:), temp(:)
    real(kind=rp) :: sigma_max, norm_target, norm_a, norm_d, dot_ad
    real(kind=rp) :: relative_cutoff, cutoff
    real(kind=rp) :: cosine, scale, query
    integer :: r, rf, nt, i, j, k, info, lwork, unit, a_unit, ierr
    character(len=256) :: filename, a_filename, message

    call this%free()
    r=size(coefficients,1); nt=size(times); rf=size(forward_indices)
    if (r<1 .or. nt<r .or. size(coefficients,2)/=nt .or. &
         any(shape(targets)/=shape(coefficients)) .or. &
         any(shape(other_diffusion)/=shape(coefficients)) .or. &
         linear%get_nrows()/=r .or. linear%get_ncols()/=r .or. &
         diffusion%get_nrows()/=r .or. diffusion%get_ncols()/=r) &
         call neko_error('spatial POD closure fit received inconsistent dimensions')
    if (present(other_scalar_diffusion)) then
       if (any(shape(other_scalar_diffusion)/=shape(coefficients))) &
            call neko_error('spatial POD closure scalar diffusion dimensions are inconsistent')
    end if
    if (any(.not.ieee_is_finite(times)) .or. any(times(2:nt)<=times(1:nt-1))) &
         call neko_error('spatial POD closure fit times must be finite and increasing')
    if (rf<1 .or. rf>r .or. any(forward_indices<1) .or. any(forward_indices>r)) &
         call neko_error('spatial POD closure has invalid forward-family indices')
    do i=1,rf
       if (count(forward_indices==forward_indices(i))/=1) &
            call neko_error('spatial POD closure has duplicate forward-family indices')
    end do

    allocate(this%quadrature(nt),xw(rf,nt),cw(rf,nt),this%singular_values(rf), &
         u(rf,rf),vt(rf,nt))
    this%quadrature(1)=0.5_rp*(times(2)-times(1))
    this%quadrature(nt)=0.5_rp*(times(nt)-times(nt-1))
    do i=2,nt-1
       this%quadrature(i)=0.5_rp*(times(i+1)-times(i-1))
    end do
    this%quadrature=this%quadrature/sum(this%quadrature)
    this%other_velocity_diffusion_norm=sqrt(sum(other_diffusion**2* &
         spread(this%quadrature,1,r)))
    this%other_scalar_diffusion_norm=0.0_rp
    if (present(other_scalar_diffusion)) this%other_scalar_diffusion_norm= &
         sqrt(sum(other_scalar_diffusion**2*spread(this%quadrature,1,r)))
    do i=1,nt
       xw(:,i)=sqrt(this%quadrature(i))*coefficients(forward_indices,i)
       cw(:,i)=sqrt(this%quadrature(i))*targets(forward_indices,i)
    end do
    lwork=-1; allocate(work(1))
    call dgesvd('A','S',rf,nt,xw,rf,this%singular_values,u,rf,vt,rf,work,lwork,info)
    if (info/=0 .or. .not.ieee_is_finite(work(1))) &
         call neko_error('spatial POD closure SVD workspace query failed')
    lwork=max(1,ceiling(work(1))); deallocate(work); allocate(work(lwork))
    call dgesvd('A','S',rf,nt,xw,rf,this%singular_values,u,rf,vt,rf,work,lwork,info)
    if (info/=0) call neko_error('spatial POD closure weighted SVD failed')
    relative_cutoff=this%relative_cutoff
    if (relative_cutoff==0.0_rp) &
         relative_cutoff=epsilon(1.0_rp)*real(max(rf,nt),rp)
    sigma_max=this%singular_values(1)
    cutoff=relative_cutoff*sigma_max
    this%absolute_cutoff=cutoff
    this%retained_rank=count(this%singular_values>cutoff)
    if (this%retained_rank<1) &
         call neko_error('spatial POD closure coefficient matrix has zero rank')
    this%condition=this%singular_values(1)/this%singular_values(this%retained_rank)
    allocate(this%operator(r,r),temp(rf)); this%operator=0.0_rp
    do k=1,this%retained_rank
       temp=matmul(cw,vt(k,:))/this%singular_values(k)
       do j=1,rf
          this%operator(forward_indices,forward_indices(j))= &
               this%operator(forward_indices,forward_indices(j))+temp*u(j,k)
       end do
    end do
    allocate(this%predicted(r,nt),this%residual(r,nt))
    this%predicted=matmul(this%operator,coefficients)
    this%residual=targets-this%predicted
    this%residual_norm=sqrt(sum(this%residual**2*spread(this%quadrature,1,r)))
    norm_target=sqrt(sum(targets**2*spread(this%quadrature,1,r)))
    this%relative_residual=this%residual_norm
    if (norm_target>0.0_rp) this%relative_residual=this%residual_norm/norm_target
    allocate(symmetric(r,r),antisymmetric(r,r),this%eigenvalues(r))
    symmetric=0.5_rp*(this%operator+transpose(this%operator))
    antisymmetric=0.5_rp*(this%operator-transpose(this%operator))
    this%antisymmetric_norm=sqrt(sum(antisymmetric**2))
    norm_a=sqrt(sum(symmetric**2))
    norm_d=sqrt(sum((0.5_rp*(diffusion%x+transpose(diffusion%x)))**2))
    dot_ad=sum(symmetric*0.5_rp*(diffusion%x+transpose(diffusion%x)))
    cosine=0.0_rp; scale=0.0_rp
    if (norm_a*norm_d>0.0_rp) cosine=dot_ad/(norm_a*norm_d)
    if (norm_d>0.0_rp) scale=dot_ad/(norm_d*norm_d)
    this%diffusion_cosine=cosine; this%diffusion_scale=scale
    allocate(eigen_work(max(1,3*r-1)))
    call dsyev('N','U',r,symmetric,r,this%eigenvalues,eigen_work,size(eigen_work),info)
    if (info/=0) call neko_error('spatial POD closure symmetric eigensolve failed')
    this%actual_energy=0.0_rp; this%predicted_energy=0.0_rp
    do i=1,nt
       this%actual_energy=this%actual_energy+this%quadrature(i)* &
            dot_product(coefficients(:,i),targets(:,i))
       this%predicted_energy=this%predicted_energy+this%quadrature(i)* &
            dot_product(coefficients(:,i),this%predicted(:,i))
    end do
    linear%x=linear%x+this%operator
    write(message,'(A,I0,A,I0)') 'Retained SVD rank : ',this%retained_rank,' / ',rf
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Fit condition     : ',this%condition
    call neko_log%message(trim(message))
    write(message,'(A,ES13.5)') 'Relative residual : ',this%relative_residual
    call neko_log%message(trim(message))
    write(filename,'("rom_spatial_closure_outer_",I4.4,".csv")') outer_id
    if (is_root) then
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure diagnostics')
       write(unit,'(A)') 'record,index,value'
       write(unit,'(A,I0)') 'sample_count,0,',nt
       write(unit,'(A,I0)') 'coefficient_rank,0,',rf
       write(unit,'(A,I0)') 'rom_rank,0,',r
       write(unit,'(A,I0)') 'retained_svd_rank,0,',this%retained_rank
       write(unit,'(A,ES24.16)') 'relative_cutoff,0,',relative_cutoff
       write(unit,'(A,ES24.16)') 'absolute_cutoff,0,',this%absolute_cutoff
       write(unit,'(A,ES24.16)') 'retained_condition_number,0,',this%condition
       write(unit,'(A,ES24.16)') 'weighted_residual_norm,0,',this%residual_norm
       write(unit,'(A,ES24.16)') 'relative_residual,0,',this%relative_residual
       write(unit,'(A,ES24.16)') 'omitted_molecular_velocity_diffusion_residual_norm,0,', &
            this%other_velocity_diffusion_norm
       write(unit,'(A,ES24.16)') 'omitted_molecular_scalar_diffusion_residual_norm,0,', &
            this%other_scalar_diffusion_norm
       write(unit,'(A,ES24.16)') 'antisymmetric_frobenius_norm,0,',this%antisymmetric_norm
       write(unit,'(A,ES24.16)') 'energy_transfer_actual,0,',this%actual_energy
       write(unit,'(A,ES24.16)') 'energy_transfer_predicted,0,',this%predicted_energy
       write(unit,'(A,ES24.16)') 'diffusion_similarity_cosine,0,',cosine
       write(unit,'(A,ES24.16)') 'diffusion_similarity_scale,0,',scale
       do i=1,rf
          write(unit,'(A,I0,A,ES24.16)') 'singular_value,',i,',',this%singular_values(i)
       end do
       do i=1,r
          write(unit,'(A,I0,A,ES24.16)') 'symmetric_eigenvalue,',i,',',this%eigenvalues(i)
       end do
       close(unit)
       write(a_filename,'("rom_spatial_closure_A_outer_",I4.4,".csv")') outer_id
       open(newunit=a_unit,file=trim(a_filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure matrix')
       write(a_unit,'(A)') 'row,column,value'
       do i=1,r
          do j=1,r
             write(a_unit,'(I0,A,I0,A,ES24.16)') i,',',j,',',this%operator(i,j)
          end do
       end do
       close(a_unit)
       write(filename,'("rom_spatial_closure_samples_outer_",I4.4,".csv")') outer_id
       open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ierr)
       if (ierr/=0) call neko_error('could not write spatial POD closure samples')
       write(unit,'(A)',advance='no') 'time,weight'
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',a_',j
       end do
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',C_',j
       end do
       do j=1,r
          write(unit,'(A,I0)',advance='no') ',R_',j
       end do
       write(unit,'(A)') ''
       do i=1,nt
          write(unit,'(ES24.16,A,ES24.16)',advance='no') times(i),',',this%quadrature(i)
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',coefficients(j,i)
          end do
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',targets(j,i)
          end do
          do j=1,r
             write(unit,'(A,ES24.16)',advance='no') ',',this%residual(j,i)
          end do
          write(unit,'(A)') ''
       end do
       close(unit)
    end if
    deallocate(xw,cw,u,vt,work,eigen_work,symmetric,antisymmetric,temp)
  end subroutine rom_spatial_closure_fit

  !> Form the closure defect after subtracting the low-order ROM terms.
  !! The snapshot assembler supplies sampled high-order convection, the lift
  !! convection and existing reduced operators; this owner applies the
  !! spatial closure's residual definition consistently for velocity/scalar
  !! blocks and each time sample.
  subroutine rom_spatial_closure_form_residual_targets(this, coefficients, &
       high_convection, lift_convection, linear, quadratic, targets)
    class(rom_spatial_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:,:), high_convection(:,:), lift_convection(:)
    type(matrix_t), intent(in) :: linear, quadratic(:)
    real(kind=rp), intent(out) :: targets(:,:)
    integer :: r, nt, i, k

    r = size(coefficients,1); nt = size(coefficients,2)
    if (r < 1 .or. nt < 1 .or. size(high_convection,1) /= r .or. &
         size(high_convection,2) /= nt .or. size(lift_convection) /= r .or. &
         size(targets,1) /= r .or. size(targets,2) /= nt .or. &
         size(quadratic) /= r .or. linear%get_nrows() /= r .or. &
         linear%get_ncols() /= r) &
         call neko_error('spatial closure residual dimensions are inconsistent')
    do i = 1, r
       if (quadratic(i)%get_nrows() /= r .or. quadratic(i)%get_ncols() /= r) &
            call neko_error('spatial closure quadratic block dimensions are inconsistent')
    end do
    do k = 1, nt
       targets(:,k) = high_convection(:,k)-lift_convection- &
            matmul(linear%x,coefficients(:,k))
       do i = 1, r
          targets(i,k) = targets(i,k)-dot_product(coefficients(:,k), &
               matmul(quadratic(i)%x,coefficients(:,k)))
       end do
    end do
  end subroutine rom_spatial_closure_form_residual_targets

  subroutine rom_spatial_closure_free(this)
    class(rom_spatial_closure_t), intent(inout) :: this
    if (allocated(this%operator)) deallocate(this%operator)
    if (allocated(this%singular_values)) deallocate(this%singular_values)
    if (allocated(this%eigenvalues)) deallocate(this%eigenvalues)
    if (allocated(this%quadrature)) deallocate(this%quadrature)
    if (allocated(this%predicted)) deallocate(this%predicted)
    if (allocated(this%residual)) deallocate(this%residual)
    this%retained_rank=0
    this%absolute_cutoff=0.0_rp
    this%condition=0.0_rp
    this%residual_norm=0.0_rp
    this%relative_residual=0.0_rp
    this%antisymmetric_norm=0.0_rp
    this%other_velocity_diffusion_norm=0.0_rp
    this%other_scalar_diffusion_norm=0.0_rp
    this%actual_energy=0.0_rp
    this%predicted_energy=0.0_rp
    this%diffusion_cosine=0.0_rp
    this%diffusion_scale=0.0_rp
  end subroutine rom_spatial_closure_free

end module rom_spatial_closure
