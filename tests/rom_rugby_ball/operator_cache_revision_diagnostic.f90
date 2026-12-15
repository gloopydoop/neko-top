program rom_operator_cache_revision_diagnostic
  use neko, only: neko_init, neko_finalize
  use num_types, only: rp, i8
  use matrix, only: matrix_t
  use vector, only: vector_t
  use rom_basis, only: rom_basis_t
  use rom_operators, only: rom_operators_t
  use rom_objectives, only: rom_quadratic_objective_data_t
  use rom_objective_components, only: rom_scalar_objective_cache_t
  use rom_assembly, only: rom_assemble_brinkman_petrov
  use rom_model, only: rom_model_t
  use rom_sensitivity, only: rom_adaptive_mode_cotangent_workspace_t
  use utils, only: neko_error
  implicit none

  type(rom_operators_t) :: operators
  type(rom_quadratic_objective_data_t) :: objective_data(2)
  type(rom_scalar_objective_cache_t) :: scalar_objective_cache
  type(rom_model_t) :: model
  type(rom_adaptive_mode_cotangent_workspace_t) :: mode_cotangent_workspace
  type(rom_basis_t) :: basis
  type(matrix_t) :: assembled(2), copied(2)
  type(matrix_t) :: mass_local, trial_local, linear_local, implicit_local, quadratic_local(2)
  type(matrix_t) :: changed_mass, changed_trial, changed_linear, changed_implicit
  type(matrix_t) :: changed_quadratic(1)
  type(matrix_t) :: cache_rank_change(1)
  type(matrix_t) :: family_cross
  type(matrix_t) :: model_jacobian
  type(matrix_t) :: brinkman_reference, enriched_brinkman_reference
  type(vector_t) :: brinkman_weights, brinkman_chi, brinkman_lift(3)
  type(vector_t) :: brinkman_trial_modes(3,2), brinkman_test_modes(3,2)
  type(vector_t) :: brinkman_lift_reference, enriched_lift_reference
  type(matrix_t) :: cached_scalar_metric, selected_trial_metric, selected_test_metric
  type(vector_t) :: constant_local
  type(vector_t) :: changed_constant
  type(vector_t) :: model_state, model_rhs
  type(vector_t) :: metric_weights
  type(vector_t) :: scalar_cache_weights, scalar_cache_diffusivity
  type(vector_t) :: scalar_cache_mode(1), scalar_cache_gradient(1,3)
  type(vector_t) :: scalar_cache_lift_gradient(3), scalar_cache_test_mode(1)
  type(vector_t) :: scalar_cache_test_gradient(1,3)
  type(vector_t), pointer :: reference_mode(:)
  real(kind=rp), allocatable :: forward_family(:,:), adjoint_family(:,:), enriched_family(:,:)
  real(kind=rp), allocatable :: objective_linear(:), objective_quadratic(:,:)
  real(kind=rp) :: objective_constant
  real(kind=rp), allocatable :: constrained_forward(:,:), constrained_adjoint(:,:)
  real(kind=rp), allocatable :: raw_forward(:,:), raw_adjoint(:,:), family_mass(:)
  real(kind=rp), allocatable :: retained_modes(:,:)
  real(kind=rp), allocatable :: selected_modes(:,:)
  real(kind=rp), allocatable :: independent_trial(:,:), independent_test(:,:)
  integer(kind=i8) :: value_revision, storage_revision, model_revision
  integer :: i, metric_rank, forward_rank, adjoint_rank, enriched_rank
  integer :: retained_rank
  logical :: shared_trial_test_modes
  real(kind=rp) :: metric_condition
  real(kind=rp) :: expected_residual(2)
  real(kind=rp) :: forward_assembly_seconds, test_assembly_seconds
  real(kind=rp) :: projected_hit, scalar_mixing_hit, scalar_transport_hit

  call neko_init()
  call verify_scalar_basis_lifecycle()
  call scalar_cache_weights%init(2); scalar_cache_weights%x = 1.0_rp
  call scalar_cache_diffusivity%init(2); scalar_cache_diffusivity%x = 1.0_rp
  do i = 1, 3
     call scalar_cache_lift_gradient(i)%init(2)
     scalar_cache_lift_gradient(i)%x = 0.0_rp
     call scalar_cache_test_gradient(1,i)%init(2)
     scalar_cache_test_gradient(1,i)%x = 0.0_rp
     call scalar_cache_gradient(1,i)%init(2)
     scalar_cache_gradient(1,i)%x = 0.0_rp
  end do
  call scalar_cache_mode(1)%init(2); scalar_cache_mode(1)%x = 1.0_rp
  call scalar_cache_test_mode(1)%init(2); scalar_cache_test_mode(1)%x = 1.0_rp
  call operators%build_scalar_transport_cache(scalar_cache_weights,1.0_rp, &
       scalar_cache_diffusivity,scalar_cache_mode,scalar_cache_gradient, &
       scalar_cache_lift_gradient,10_i8,20_i8,30_i8, &
       scalar_cache_test_mode,scalar_cache_test_gradient)
  if (.not. operators%can_reuse_scalar_transport(1,0,.false.,10_i8,20_i8,30_i8) .or. &
       operators%can_reuse_scalar_transport(2,0,.false.,10_i8,20_i8,30_i8) .or. &
       operators%can_reuse_scalar_transport(1,0,.false.,11_i8,20_i8,30_i8) .or. &
       operators%can_reuse_scalar_transport(1,0,.false.,10_i8,21_i8,30_i8) .or. &
       operators%can_reuse_scalar_transport(1,0,.false.,10_i8,20_i8,31_i8) .or. &
       .not. operators%can_reuse_scalar_transport(1,1,.true.,10_i8,20_i8,30_i8) .or. &
       operators%can_reuse_scalar_transport(1,2,.true.,10_i8,20_i8,30_i8)) &
       error stop 'ROM scalar transport cache revision ownership check failed'
  call operators%invalidate_scalar_transport_cache()
  call scalar_objective_cache%retain(2,3,.true.,10_i8,20_i8,30_i8)
  if (.not. scalar_objective_cache%can_reuse(2,3,10_i8,20_i8,30_i8) .or. &
       scalar_objective_cache%can_reuse(2,2,10_i8,20_i8,30_i8) .or. &
       scalar_objective_cache%can_reuse(1,3,10_i8,20_i8,30_i8) .or. &
       scalar_objective_cache%can_reuse(2,3,11_i8,20_i8,30_i8) .or. &
       scalar_objective_cache%can_reuse(2,3,10_i8,21_i8,30_i8) .or. &
       scalar_objective_cache%can_reuse(2,3,10_i8,20_i8,31_i8)) &
       error stop 'ROM scalar mixing cache rank ownership check failed'
  call scalar_objective_cache%invalidate()
  if (scalar_objective_cache%can_reuse(2,3,10_i8,20_i8,30_i8)) &
       error stop 'ROM scalar mixing cache invalidation failed'
  call operators%record_projected_tensor_cache_hit(.true.)
  call scalar_objective_cache%record_hit(.true.)
  call operators%get_cache_hit_metrics(projected_hit,scalar_transport_hit)
  scalar_mixing_hit = scalar_objective_cache%get_hit()
  if (projected_hit /= 1.0_rp .or. scalar_mixing_hit /= 1.0_rp) &
       error stop 'ROM operator cache hit metric recording failed'
  call operators%reset_cache_hit_metrics()
  call scalar_objective_cache%reset_hit()
  call operators%get_cache_hit_metrics(projected_hit,scalar_transport_hit)
  scalar_mixing_hit = scalar_objective_cache%get_hit()
  if (projected_hit /= 0.0_rp .or. scalar_mixing_hit /= 0.0_rp .or. &
       scalar_transport_hit /= 0.0_rp) &
       error stop 'ROM operator cache hit metric reset failed'
  call mode_cotangent_workspace%init(4,2)
  mode_cotangent_workspace%values(1,1)%x = 3.0_rp
  mode_cotangent_workspace%gradients(2,2,3)%x = 4.0_rp
  call mode_cotangent_workspace%init(4,2)
  if (any(mode_cotangent_workspace%values(1,1)%x /= 0.0_rp) .or. &
       any(mode_cotangent_workspace%gradients(2,2,3)%x /= 0.0_rp)) &
       error stop 'ROM cotangent workspace retained same-shape candidate values'
  call mode_cotangent_workspace%init(4,2,.true.)
  if (.not. allocated(mode_cotangent_workspace%transform_cotangent(1)%x) .or. &
       any(mode_cotangent_workspace%transform_cotangent(1)%x /= 0.0_rp)) &
       error stop 'ROM transform cotangent workspace did not initialize cleanly'
  mode_cotangent_workspace%transform_cotangent(1)%x = 5.0_rp
  call mode_cotangent_workspace%init(4,2,.true.)
  if (any(mode_cotangent_workspace%transform_cotangent(1)%x /= 0.0_rp)) &
       error stop 'ROM transform cotangent workspace retained stale values'
  call mode_cotangent_workspace%init(5,2,.true.)
  if (mode_cotangent_workspace%transform_cotangent(1)%size() /= 5 .or. &
       any(mode_cotangent_workspace%transform_cotangent(1)%x /= 0.0_rp)) &
       error stop 'ROM transform cotangent workspace did not rebuild on mesh-size change'
  call mode_cotangent_workspace%init(5,2)
  if (allocated(mode_cotangent_workspace%transform_cotangent(1)%x)) &
       error stop 'ROM non-vector-potential workspace retained transform cotangents'
  call mode_cotangent_workspace%init(4,1)
  if (size(mode_cotangent_workspace%values,2) /= 1 .or. &
       size(mode_cotangent_workspace%gradients,2) /= 1 .or. &
       any(mode_cotangent_workspace%values(1,1)%x /= 0.0_rp)) &
       error stop 'ROM cotangent workspace rank change did not reset storage'
  call mode_cotangent_workspace%free()
  call mode_cotangent_workspace%free()
  call basis%mark_active_values_changed()
  call basis%mark_active_storage_changed()
  call basis%configure_transform('algebraic')
  if (.not. basis%has_transform()) &
       error stop 'ROM basis did not retain its configured transform'
  if (basis%active_value_revision /= 1_i8 .or. &
       basis%active_storage_revision /= 1_i8) error stop 'ROM basis revisions did not advance'

  allocate(independent_trial(6,2),independent_test(6,2))
  independent_trial = 0.0_rp; independent_test = 0.0_rp
  call basis%set_mode_representations(independent_trial,independent_test,3,.false.)
  value_revision = basis%active_value_revision
  storage_revision = basis%active_storage_revision
  call basis%free()
  if (basis%has_transform()) &
       error stop 'ROM basis free retained its configured transform'
  if (basis%active_value_revision /= value_revision .or. &
       basis%active_storage_revision /= storage_revision + 1_i8) &
       error stop 'ROM basis free did not retain monotonic revisions'
  storage_revision = basis%active_storage_revision
  call basis%free()
  if (basis%active_storage_revision /= storage_revision) &
       error stop 'ROM basis free is not idempotent'

  basis%basis_forward_modes = 2
  allocate(retained_modes(2,3)); retained_modes = reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp,5.0_rp,6.0_rp],[2,3]); retained_rank = 3
  call basis%retain_forward_modes(retained_modes,retained_rank)
  if (retained_rank /= 2 .or. any(retained_modes /= reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp],[2,2]))) error stop 'ROM forward mode selection changed columns'
  deallocate(retained_modes)
  basis%basis_adjoint_modes = 1
  allocate(retained_modes(2,3)); retained_modes = reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp,5.0_rp,6.0_rp],[2,3]); retained_rank = 3
  call basis%retain_adjoint_modes(retained_modes,retained_rank)
  if (retained_rank /= 1 .or. any(retained_modes /= reshape([1.0_rp,2.0_rp],[2,1]))) &
       error stop 'ROM adjoint mode selection changed columns'
  deallocate(retained_modes)
  basis%basis_forward_modes = 1
  allocate(retained_modes(2,3)); retained_modes = reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp,5.0_rp,6.0_rp],[2,3]); retained_rank = 3
  call basis%retain_forward_modes(selected_modes,retained_rank,retained_modes)
  if (.not. allocated(selected_modes)) &
       error stop 'ROM forward selection did not allocate selected columns'
  if (retained_rank /= 1 .or. size(retained_modes,2) /= 3 .or. &
       any(selected_modes /= reshape([1.0_rp,2.0_rp],[2,1]))) &
       error stop 'ROM forward selection did not preserve source provenance'
  deallocate(retained_modes,selected_modes)
  basis%basis_adjoint_modes = 2
  allocate(retained_modes(2,3)); retained_modes = reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp,5.0_rp,6.0_rp],[2,3]); retained_rank = 3
  call basis%retain_adjoint_modes(selected_modes,retained_rank,retained_modes)
  if (.not. allocated(selected_modes)) &
       error stop 'ROM adjoint selection did not allocate selected columns'
  if (retained_rank /= 2 .or. size(retained_modes,2) /= 3 .or. any(selected_modes /= reshape([1.0_rp,2.0_rp, &
       3.0_rp,4.0_rp],[2,2]))) &
       error stop 'ROM adjoint selection did not preserve source provenance'
  deallocate(retained_modes,selected_modes)

  do i = 1, size(assembled)
     call assembled(i)%init(2, 2)
     call copied(i)%init(2, 2)
     assembled(i)%x = real(i, rp)
  end do
  call operators%store_projected_tensor(assembled, 2, 2, 17_i8, 29_i8)
  call require_reuse(.true., 2, 2, 17_i8, 29_i8, .false., .false., 0)
  call require_reuse(.false., 3, 2, 17_i8, 29_i8, .false., .false., 0)
  call require_reuse(.false., 2, 1, 17_i8, 29_i8, .false., .false., 0)
  call require_reuse(.false., 2, 2, 18_i8, 29_i8, .false., .false., 0)
  call require_reuse(.false., 2, 2, 17_i8, 30_i8, .false., .false., 0)
  call require_reuse(.false., 2, 2, 17_i8, 29_i8, .true., .false., 0)
  call require_reuse(.false., 2, 2, 17_i8, 29_i8, .false., .false., 1)
  call require_reuse(.true., 2, 2, 17_i8, 29_i8, .false., .true., 1)

  call operators%copy_projected_tensor(copied)
  do i = 1, size(assembled)
     if (any(copied(i)%x /= assembled(i)%x)) &
          error stop 'ROM projected tensor cache copy changed values'
  end do
  assembled(1)%x = -3.0_rp
  call operators%store_projected_tensor(assembled, 2, 2, 18_i8, 29_i8)
  call operators%copy_projected_tensor(copied)
  if (any(copied(1)%x /= -3.0_rp)) &
       error stop 'ROM same-shape projected tensor replacement retained stale values'
  call cache_rank_change(1)%init(1,1)
  cache_rank_change(1)%x = 7.0_rp
  call operators%store_projected_tensor(cache_rank_change, 1, 1, 19_i8, 30_i8)
  call require_reuse(.true., 1, 1, 19_i8, 30_i8, .false., .false., 0)
  call operators%invalidate_projected_tensor()
  call require_reuse(.false., 1, 1, 19_i8, 30_i8, .false., .false., 0)

  call mass_local%init(2,2); call trial_local%init(2,2)
  call linear_local%init(2,2); call implicit_local%init(2,2)
  call constant_local%init(2)
  do i = 1,2
     call quadratic_local(i)%init(2,2)
  end do
  mass_local%x = 1.0_rp; trial_local%x = 2.0_rp
  linear_local%x = 3.0_rp; implicit_local%x = 4.0_rp
  constant_local%x = 5.0_rp
  quadratic_local(1)%x = 6.0_rp; quadratic_local(2)%x = 7.0_rp
  call operators%prepare_quadratic_blocks(2)
  operators%quadratic(1)%x = quadratic_local(1)%x
  operators%quadratic(2)%x = quadratic_local(2)%x
  call objective_data(1)%prepare(2,0,.false.)
  call objective_data(2)%prepare(2,0,.false.)
  call objective_data(1)%set_terms(1.0_rp, &
       [2.0_rp,2.0_rp],reshape([3.0_rp,3.0_rp,3.0_rp,3.0_rp],[2,2]))
  call objective_data(2)%set_terms(1.0_rp, &
       [2.0_rp,2.0_rp],reshape([3.0_rp,3.0_rp,3.0_rp,3.0_rp],[2,2]))
  call objective_data(1)%prepare(2,0,.false.)
  call objective_data(2)%prepare(2,0,.false.)
  call objective_data(1)%get_terms( &
       objective_constant,objective_linear,objective_quadratic)
  if (objective_constant /= 0.0_rp .or. &
       any(objective_linear /= 0.0_rp) .or. &
       any(objective_quadratic /= 0.0_rp)) &
       call neko_error('same-rank objective operator preparation did not reset values')
  call objective_data(2)%get_terms( &
       objective_constant,objective_linear,objective_quadratic)
  if (objective_constant /= 0.0_rp .or. any(objective_linear /= 0.0_rp) .or. &
       any(objective_quadratic /= 0.0_rp)) &
       call neko_error('Brinkman objective owner did not reset its reduced data')
  deallocate(objective_linear,objective_quadratic)
  call objective_data(1)%prepare(1,0,.false.)
  call objective_data(1)%get_terms( &
       objective_constant,objective_linear,objective_quadratic)
  if (size(objective_linear) /= 1 .or. size(objective_quadratic,1) /= 1 .or. &
       size(objective_quadratic,2) /= 1) &
       call neko_error('objective operator preparation did not rebuild on rank change')
  deallocate(objective_linear,objective_quadratic)
  call operators%set_forward_blocks(mass_local,trial_local,linear_local, &
       implicit_local,constant_local)
  call operators%set_enriched_blocks(mass_local,linear_local,implicit_local)
  call model%init(mass_local,constant_local,linear_local,quadratic_local,implicit_local)
  call operators%prepare_candidate_blocks(2,1,.true.)
  operators%candidate_brinkman%x = 3.0_rp
  call operators%prepare_candidate_blocks(2,1,.true.)
  if (any(operators%candidate_brinkman%x /= 0.0_rp) .or. &
       any(operators%candidate_brinkman_lift%x /= 0.0_rp) .or. &
       any(operators%candidate_enriched_brinkman_lift%x /= 0.0_rp)) &
       error stop 'ROM candidate block preparation retained prior values'
  call operators%prepare_candidate_blocks(1,1,.true.)
  if (operators%candidate_brinkman%get_nrows() /= 1 .or. &
       operators%candidate_enriched_brinkman_lift%size() /= 1) &
       error stop 'ROM candidate block rank change did not rebuild shapes'
  if (any(operators%mass%x /= mass_local%x) .or. &
       any(operators%trial_mass%x /= trial_local%x) .or. &
       any(operators%fixed_linear%x /= linear_local%x) .or. &
       any(operators%fixed_implicit%x /= implicit_local%x) .or. &
       any(operators%fixed_constant%x /= constant_local%x) .or. &
       any(operators%quadratic(2)%x /= quadratic_local(2)%x) .or. &
       any(operators%enriched_mass%x /= mass_local%x) .or. &
       any(operators%enriched_fixed_linear%x /= linear_local%x)) &
       error stop 'ROM forward block publication changed assembled values'
  mass_local%x = 0.0_rp
  mass_local%x(1,1) = 1.0_rp; mass_local%x(2,2) = 2.0_rp
  call basis%evaluate_active_metric(mass_local,'trial',0.0_rp,.true., &
       metric_rank,metric_condition)
  if (metric_rank /= 2 .or. abs(metric_condition-2.0_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
       basis%active_trial_mass_rank /= 2 .or. basis%active_test_mass_rank /= 2) &
       error stop 'ROM basis active metric diagnostics changed'
  allocate(basis%velocity_modes(3,2),basis%test_velocity_modes(3,2))
  call metric_weights%init(2); metric_weights%x = 1.0_rp
  do i = 1,2
     call basis%velocity_modes(1,i)%init(2)
     call basis%velocity_modes(2,i)%init(2)
     call basis%velocity_modes(3,i)%init(2)
     call basis%test_velocity_modes(1,i)%init(2)
     call basis%test_velocity_modes(2,i)%init(2)
     call basis%test_velocity_modes(3,i)%init(2)
     basis%velocity_modes(1,i)%x = 0.0_rp
     basis%velocity_modes(2,i)%x = 0.0_rp
     basis%velocity_modes(3,i)%x = 0.0_rp
     basis%test_velocity_modes(1,i)%x = 0.0_rp
     basis%test_velocity_modes(2,i)%x = 0.0_rp
     basis%test_velocity_modes(3,i)%x = 0.0_rp
     basis%velocity_modes(1,i)%x(i) = 1.0_rp
     basis%test_velocity_modes(1,i)%x = basis%velocity_modes(1,i)%x
  end do
  call basis%evaluate_cross_metric(metric_weights,1.0e-8_rp)
  if (basis%cross_mass_retained_rank /= 2 .or. &
       abs(basis%cross_mass_condition-1.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
       error stop 'ROM basis Petrov cross metric diagnostics changed'
  call basis%set_family_provenance(1,1,2,.false.)
  call basis%compute_family_cross_mass(metric_weights,1,family_cross)
  if (family_cross%get_nrows() /= 1 .or. family_cross%get_ncols() /= 1 .or. &
       abs(family_cross%x(1,1)) > 10.0_rp*epsilon(1.0_rp)) &
       error stop 'ROM basis family cross mass changed'
  call family_cross%free()
  allocate(basis%scalar_modes(2),basis%test_scalar_modes(2), &
       basis%scalar_gradients(2,3),basis%test_scalar_gradients(2,3))
  do i = 1,2
     call basis%scalar_modes(i)%init(2); call basis%test_scalar_modes(i)%init(2)
     basis%scalar_modes(i)%x = 0.0_rp; basis%scalar_modes(i)%x(i) = 1.0_rp
     basis%test_scalar_modes(i)%x = basis%scalar_modes(i)%x
     do metric_rank = 1,3
        call basis%scalar_gradients(i,metric_rank)%init(2)
        call basis%test_scalar_gradients(i,metric_rank)%init(2)
     end do
  end do
  basis%scalar_metric_weight = 2.0_rp
  call cached_scalar_metric%init(2,2); cached_scalar_metric%x = 0.0_rp
  cached_scalar_metric%x(1,1) = 2.0_rp; cached_scalar_metric%x(2,2) = 2.0_rp
  call basis%assemble_trial_metric(metric_weights,selected_trial_metric,cached_scalar_metric)
  call basis%assemble_test_metric(metric_weights,selected_test_metric,cached_scalar_metric)
  if (any(selected_trial_metric%x /= reshape([3.0_rp,0.0_rp,0.0_rp,3.0_rp],[2,2])) .or. &
       any(selected_test_metric%x /= selected_trial_metric%x)) &
       error stop 'ROM basis cached scalar metrics changed trial/test values'
  call cached_scalar_metric%free(); call selected_trial_metric%free(); call selected_test_metric%free()
  allocate(forward_family(2,1),adjoint_family(2,1))
  forward_family(:,1) = [1.0_rp,0.0_rp]
  adjoint_family(:,1) = forward_family(:,1)
  call basis%append_family_columns(forward_family,adjoint_family,enriched_family)
  if (any(enriched_family(:,1) /= forward_family(:,1)) .or. &
       any(enriched_family(:,2) /= adjoint_family(:,1))) &
       error stop 'ROM enriched family append changed family coordinates'
  deallocate(forward_family,adjoint_family,enriched_family)
  call basis%free()
  allocate(constrained_forward(6,1),constrained_adjoint(6,1), &
       raw_forward(6,1),raw_adjoint(6,1),family_mass(2))
  constrained_forward = 0.0_rp; constrained_adjoint = 0.0_rp
  constrained_forward(1,1) = 1.0_rp; constrained_adjoint(2,1) = 1.0_rp
  raw_forward = constrained_forward; raw_adjoint = constrained_adjoint
  family_mass = 1.0_rp; forward_rank = 1; adjoint_rank = 1
  call basis%install_constrained_families(constrained_forward,constrained_adjoint, &
       raw_forward,raw_adjoint,2,3,family_mass,1.0e-8_rp,.true.,.true.,.false., &
       .false.,forward_rank,adjoint_rank,enriched_rank)
  if (forward_rank /= 1 .or. adjoint_rank /= 1 .or. enriched_rank /= 2 .or. &
       basis%n_modes /= 2 .or. .not. basis%test_aliases_trial() .or. &
       size(basis%pod_overlap_forward,1) /= 2 .or. &
       size(basis%pod_overlap_adjoint,1) /= 2) &
       error stop 'ROM constrained family owner changed independent F/A composition'
  if (.not. basis%active_modes_can_share(.false.) .or. &
       basis%active_modes_can_share(.true.)) &
       error stop 'ROM basis active trial/test sharing policy is inconsistent'
  call basis%materialize_active_modes(2,.false.,.false.,shared_trial_test_modes)
  if (.not. shared_trial_test_modes .or. &
       .not. associated(basis%test_velocity_modes,basis%velocity_modes) .or. &
       any(basis%velocity_modes(1,1)%x /= [1.0_rp,0.0_rp]) .or. &
       any(basis%velocity_modes(2,1)%x /= [0.0_rp,0.0_rp])) &
       error stop 'ROM basis active mode materialization changed equal-space storage or values'
  call basis%save_reference(2)
  if (.not. basis%has_reference() .or. basis%reference_trial_rank() /= 2) &
       error stop 'ROM basis reference query returned an invalid state or rank'
  reference_mode => basis%reference_trial_mode(1)
  if (any(reference_mode(1)%x /= [1.0_rp,0.0_rp])) &
       error stop 'ROM basis reference accessor changed its immutable mode values'
  nullify(reference_mode)
  if (.not. basis%test_reference_shares_trial() .or. &
       basis%has_independent_test_reference()) &
       error stop 'ROM equal-space reference snapshot duplicated test modes'
  independent_trial = 0.0_rp
  independent_trial(1,1) = 1.0_rp; independent_trial(2,2) = 1.0_rp
  independent_test = independent_trial
  independent_test(5,1) = 1.0_rp
  call basis%set_mode_representations(independent_trial,independent_test,3,.false.)
  call basis%materialize_active_modes(2,.false.,.false.,shared_trial_test_modes)
  if (shared_trial_test_modes) &
       error stop 'ROM independent equal-rank test representation was aliased'
  if (associated(basis%test_velocity_modes,basis%velocity_modes)) &
       error stop 'ROM independent equal-rank active mode tables were aliased'
  if (any(basis%test_velocity_modes(3,1)%x /= [1.0_rp,0.0_rp])) &
       error stop 'ROM independent equal-rank test values were not preserved'
  call basis%save_reference(2)
  if (.not. basis%has_reference() .or. basis%reference_trial_rank() /= 2) &
       error stop 'ROM basis independent reference query changed rank or lifecycle'
  if (basis%test_reference_shares_trial() .or. &
       .not. basis%has_independent_test_reference()) &
       error stop 'ROM independent test reference storage was incorrectly shared'
  deallocate(independent_trial,independent_test)
  allocate(independent_trial(6,2),independent_test(6,3))
  independent_trial = 0.0_rp; independent_test = 0.0_rp
  independent_trial(1,1) = 1.0_rp; independent_trial(2,2) = 1.0_rp
  independent_test(1,1) = 1.0_rp; independent_test(2,2) = 1.0_rp
  independent_test(3,3) = 1.0_rp
  call basis%set_mode_representations(independent_trial,independent_test,3,.false.)
  call basis%materialize_active_modes(2,.false.,.true.,shared_trial_test_modes)
  if (shared_trial_test_modes .or. size(basis%velocity_modes,2) /= 2 .or. &
       size(basis%test_velocity_modes,2) /= 3 .or. &
       basis%get_enriched_adjoint_rank() /= 3) &
       error stop 'ROM basis did not publish the constrained enriched test rank'
  call basis%materialize_active_modes(2,.false.,.true.,shared_trial_test_modes)
  if (size(basis%test_velocity_modes,2) /= 3 .or. &
       basis%get_enriched_adjoint_rank() /= 3) &
       error stop 'ROM basis repeated materialization lost the enriched test rank'
  deallocate(independent_trial,independent_test)
  call basis%free_working()
  deallocate(constrained_forward,constrained_adjoint,raw_forward,raw_adjoint,family_mass)
  call metric_weights%free()
  model_revision = model%get_revision()
  mass_local%x = 8.0_rp
  linear_local%x = 9.0_rp
  operators%quadratic(1)%x = quadratic_local(1)%x
  operators%quadratic(2)%x = quadratic_local(2)%x
  call operators%set_forward_blocks(mass_local,trial_local,linear_local, &
       implicit_local,constant_local)
  call model%init(mass_local,constant_local,linear_local,quadratic_local,implicit_local)
  if (model%get_revision() == model_revision) &
       error stop 'ROM model same-rank replacement retained stale revision'
  call model_state%init(2); model_state%x = [0.25_rp,-0.5_rp]
  call model%explicit_residual(model_state,model_rhs)
  expected_residual = constant_local%x + matmul(linear_local%x,model_state%x)
  do i = 1,2
     expected_residual(i) = expected_residual(i) + dot_product(model_state%x, &
          matmul(quadratic_local(i)%x,model_state%x))
  end do
  if (any(model_rhs%x /= expected_residual)) &
       error stop 'ROM model same-rank replacement retained stale residual operators'
  if (any(operators%mass%x /= mass_local%x)) &
       error stop 'ROM forward block replacement retained stale storage'
  call changed_mass%init(1,1); call changed_trial%init(1,1)
  call changed_linear%init(1,1); call changed_implicit%init(1,1)
  call changed_quadratic(1)%init(1,1)
  call changed_constant%init(1)
  changed_mass%x = 11.0_rp; changed_trial%x = 12.0_rp
  changed_linear%x = 13.0_rp; changed_implicit%x = 14.0_rp
  changed_constant%x = 15.0_rp; changed_quadratic(1)%x = 16.0_rp
  call operators%prepare_quadratic_blocks(1)
  operators%quadratic(1)%x = changed_quadratic(1)%x
  call operators%set_forward_blocks(changed_mass,changed_trial,changed_linear, &
       changed_implicit,changed_constant)
  call operators%set_enriched_blocks(changed_mass,changed_linear,changed_implicit)
  call model%init(changed_mass,changed_constant,changed_linear,changed_quadratic, &
       changed_implicit)
  if (operators%mass%get_nrows() /= 1 .or. &
       operators%trial_mass%get_nrows() /= 1 .or. &
       operators%fixed_linear%get_nrows() /= 1 .or. &
       operators%fixed_implicit%get_nrows() /= 1 .or. &
       size(operators%quadratic) /= 1 .or. &
       any(operators%mass%x /= changed_mass%x) .or. &
       any(operators%quadratic(1)%x /= changed_quadratic(1)%x) .or. &
       operators%enriched_mass%get_nrows() /= 1 .or. &
       operators%enriched_fixed_linear%get_nrows() /= 1 .or. &
       any(operators%enriched_fixed_implicit%x /= changed_implicit%x)) &
       error stop 'ROM forward block rank change did not rebuild storage'
  if (model%get_n_state() /= 1 .or. .not. model%has_quadratic()) &
       error stop 'ROM model rank change did not rebuild storage'
  call model_state%init(1); model_state%x = 1.0_rp
  call model%explicit_residual(model_state,model_rhs)
  if (model_rhs%x(1) /= changed_constant%x(1)+changed_linear%x(1,1)+ &
       changed_quadratic(1)%x(1,1)) &
       error stop 'ROM model rank change retained stale residual operators'
  call model%init_linearized_adjoint(changed_mass,changed_implicit)
  if (model%has_quadratic()) &
       error stop 'ROM linearized adjoint allocated absent quadratic storage'
  call model_state%init(1); model_state%x = 2.0_rp
  call model_rhs%init(1)
  call model%explicit_residual(model_state,model_rhs)
  if (abs(model_rhs%x(1)-28.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
       error stop 'ROM linear explicit residual is incorrect'
  call model%rhs(model_state,model_rhs)
  call model%jacobian_residual_state(model_state,model_jacobian)
  if (abs(model_rhs%x(1)-28.0_rp/11.0_rp) > 10.0_rp*epsilon(1.0_rp) .or. &
       abs(model_jacobian%x(1,1)-14.0_rp) > 10.0_rp*epsilon(1.0_rp)) &
       error stop 'ROM linear model residual or Jacobian is incorrect'

  ! Exercise operator-owned Brinkman result and address-table workspaces.
  call brinkman_weights%init(4); call brinkman_chi%init(4)
  brinkman_weights%x = 1.0_rp; brinkman_chi%x = 0.5_rp
  do i = 1,3
     call brinkman_lift(i)%init(4)
     brinkman_lift(i)%x = real(i,rp)*0.1_rp
     do forward_rank = 1,2
        call brinkman_trial_modes(i,forward_rank)%init(4)
        call brinkman_test_modes(i,forward_rank)%init(4)
        brinkman_trial_modes(i,forward_rank)%x = &
             real(i+forward_rank,rp)*[0.1_rp,0.2_rp,0.3_rp,0.4_rp]
        brinkman_test_modes(i,forward_rank)%x = &
             real(i+forward_rank+1,rp)*[0.2_rp,0.1_rp,0.4_rp,0.3_rp]
     end do
  end do
  call operators%prepare_candidate_blocks(2,2,.true.)
  call brinkman_reference%init(2,2); call brinkman_lift_reference%init(2)
  call enriched_brinkman_reference%init(2,2); call enriched_lift_reference%init(2)
  call operators%assemble_candidate_brinkman(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_test_modes,brinkman_lift,.true., &
       71_i8,forward_assembly_seconds,test_assembly_seconds)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_trial_modes,brinkman_lift, &
       brinkman_reference,brinkman_lift_reference)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_test_modes,brinkman_test_modes,brinkman_lift, &
       enriched_brinkman_reference,enriched_lift_reference)
  if (maxval(abs(operators%candidate_brinkman%x-brinkman_reference%x)) > 1.0e-12_rp .or. &
       maxval(abs(operators%candidate_brinkman_lift%x-brinkman_lift_reference%x)) > 1.0e-12_rp .or. &
       maxval(abs(operators%candidate_enriched_brinkman%x- &
       enriched_brinkman_reference%x)) > 1.0e-12_rp .or. &
       maxval(abs(operators%candidate_enriched_brinkman_lift%x- &
       enriched_lift_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM operator-owned Brinkman workspace changed assembly values'
  brinkman_chi%x = [0.15_rp,0.35_rp,0.65_rp,0.95_rp]
  call operators%assemble_candidate_brinkman(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_test_modes,brinkman_lift,.true., &
       71_i8,forward_assembly_seconds,test_assembly_seconds)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_trial_modes,brinkman_lift, &
       brinkman_reference,brinkman_lift_reference)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_test_modes,brinkman_test_modes,brinkman_lift, &
       enriched_brinkman_reference,enriched_lift_reference)
  if (maxval(abs(operators%candidate_brinkman%x-brinkman_reference%x)) > 1.0e-12_rp .or. &
       maxval(abs(operators%candidate_brinkman_lift%x-brinkman_lift_reference%x)) > 1.0e-12_rp .or. &
       maxval(abs(operators%candidate_enriched_brinkman%x- &
       enriched_brinkman_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM same-rank design update reused stale Brinkman values'
  brinkman_test_modes(1,1)%x = 2.0_rp*brinkman_test_modes(1,1)%x
  call operators%assemble_candidate_brinkman(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_test_modes,brinkman_lift,.true., &
       71_i8,forward_assembly_seconds,test_assembly_seconds)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_trial_modes,brinkman_lift, &
       brinkman_reference,brinkman_lift_reference)
  if (maxval(abs(operators%candidate_brinkman%x-brinkman_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM retained Brinkman tables failed after in-place mode update'
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_test_modes,brinkman_test_modes,brinkman_lift, &
       enriched_brinkman_reference,enriched_lift_reference)
  if (maxval(abs(operators%candidate_enriched_brinkman%x- &
       enriched_brinkman_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM enriched Brinkman tables failed after in-place mode update'
  call operators%assemble_candidate_brinkman(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_test_modes,brinkman_lift,.true., &
       72_i8,forward_assembly_seconds,test_assembly_seconds)
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_trial_modes,brinkman_trial_modes,brinkman_lift, &
       brinkman_reference,brinkman_lift_reference)
  if (maxval(abs(operators%candidate_brinkman%x-brinkman_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM Brinkman tables were stale after storage revision change'
  call rom_assemble_brinkman_petrov(brinkman_weights,brinkman_chi, &
       brinkman_test_modes,brinkman_test_modes,brinkman_lift, &
       enriched_brinkman_reference,enriched_lift_reference)
  if (maxval(abs(operators%candidate_enriched_brinkman%x- &
       enriched_brinkman_reference%x)) > 1.0e-12_rp) &
       error stop 'ROM enriched Brinkman tables were stale after storage revision change'

  call model%free()
  call model_state%free(); call model_rhs%free(); call model_jacobian%free()
  call operators%free()
  call basis%free()
  if (basis%has_reference() .or. basis%has_independent_test_reference()) &
       error stop 'ROM basis reference query remained live after owner teardown'
  call mass_local%free(); call trial_local%free(); call linear_local%free()
  call implicit_local%free(); call constant_local%free()
  call changed_mass%free(); call changed_trial%free(); call changed_linear%free()
  call changed_implicit%free(); call changed_constant%free()
  call changed_quadratic(1)%free()
  call brinkman_reference%free(); call enriched_brinkman_reference%free()
  call brinkman_lift_reference%free(); call enriched_lift_reference%free()
  call brinkman_weights%free(); call brinkman_chi%free()
  do i = 1,3
     call brinkman_lift(i)%free()
     do forward_rank = 1,2
        call brinkman_trial_modes(i,forward_rank)%free()
        call brinkman_test_modes(i,forward_rank)%free()
     end do
  end do
  call cache_rank_change(1)%free()
  do i = 1,2; call quadratic_local(i)%free(); end do
  do i = 1, size(assembled)
     call assembled(i)%free()
     call copied(i)%free()
  end do
  call scalar_cache_weights%free(); call scalar_cache_diffusivity%free()
  call scalar_cache_mode(1)%free(); call scalar_cache_test_mode(1)%free()
  do i = 1, 3
     call scalar_cache_gradient(1,i)%free()
     call scalar_cache_test_gradient(1,i)%free()
     call scalar_cache_lift_gradient(i)%free()
  end do
  call neko_finalize()
  write(*,'(A)') 'ROM basis ownership and projected-cache revision checks passed'

contains

  subroutine verify_scalar_basis_lifecycle()
    type(rom_basis_t) :: local_basis
    real(kind=rp), allocatable :: trial(:,:), test(:,:)
    logical :: shared
    integer :: i, j, k

    ! Velocity mode and gradient arrays have independent lifetimes too.
    allocate(local_basis%velocity_modes(3,2))
    local_basis%test_velocity_modes => local_basis%velocity_modes
    do i = 1,3
       do j = 1,2
          call local_basis%velocity_modes(i,j)%init(2)
       end do
    end do
    call local_basis%free_working_velocity()
    if (associated(local_basis%velocity_modes) .or. &
         associated(local_basis%test_velocity_modes) .or. &
         associated(local_basis%velocity_gradients)) &
         error stop 'ROM velocity basis partial shared teardown retained storage'

    allocate(local_basis%velocity_modes(3,2),local_basis%test_velocity_modes(3,3))
    do i = 1,3
       do j = 1,2
          call local_basis%velocity_modes(i,j)%init(2)
       end do
       do j = 1,3
          call local_basis%test_velocity_modes(i,j)%init(2)
       end do
    end do
    call local_basis%free_working_velocity()
    if (associated(local_basis%velocity_modes) .or. &
         associated(local_basis%test_velocity_modes)) &
         error stop 'ROM velocity basis partial independent teardown retained storage'

    allocate(local_basis%velocity_modes(3,2),local_basis%velocity_gradients(3,2,3))
    local_basis%test_velocity_modes => local_basis%velocity_modes
    local_basis%test_velocity_gradients => local_basis%velocity_gradients
    do i = 1,3
       do j = 1,2
          call local_basis%velocity_modes(i,j)%init(2)
          do k = 1,3
             call local_basis%velocity_gradients(i,j,k)%init(2)
          end do
       end do
    end do
    call local_basis%free_working_velocity()
    if (associated(local_basis%velocity_modes) .or. &
         associated(local_basis%test_velocity_modes) .or. &
         associated(local_basis%velocity_gradients) .or. &
         associated(local_basis%test_velocity_gradients)) &
         error stop 'ROM velocity basis full shared teardown retained storage'

    allocate(local_basis%velocity_modes(3,2),local_basis%velocity_gradients(3,2,3), &
         local_basis%test_velocity_modes(3,3),local_basis%test_velocity_gradients(3,3,3))
    do i = 1,3
       do j = 1,2
          call local_basis%velocity_modes(i,j)%init(2)
          do k = 1,3
             call local_basis%velocity_gradients(i,j,k)%init(2)
          end do
       end do
       do j = 1,3
          call local_basis%test_velocity_modes(i,j)%init(2)
          do k = 1,3
             call local_basis%test_velocity_gradients(i,j,k)%init(2)
          end do
       end do
    end do
    call local_basis%free_working_velocity()
    if (associated(local_basis%velocity_modes) .or. &
         associated(local_basis%test_velocity_modes) .or. &
         associated(local_basis%velocity_gradients) .or. &
         associated(local_basis%test_velocity_gradients)) &
         error stop 'ROM velocity basis full independent teardown retained storage'

    ! Trial/test modes may exist before gradient preparation.  Exercise both
    ! shared and independent vector tables at this partial lifecycle point.
    allocate(local_basis%scalar_modes(2))
    local_basis%test_scalar_modes => local_basis%scalar_modes
    do i = 1,2
       call local_basis%scalar_modes(i)%init(2)
    end do
    call local_basis%free_working_scalar()
    if (associated(local_basis%scalar_modes) .or. &
         associated(local_basis%test_scalar_modes) .or. &
         associated(local_basis%scalar_gradients)) &
         error stop 'ROM scalar basis partial shared teardown retained storage'

    allocate(local_basis%scalar_modes(2),local_basis%test_scalar_modes(3))
    do i = 1,2
       call local_basis%scalar_modes(i)%init(2)
    end do
    do i = 1,3
       call local_basis%test_scalar_modes(i)%init(2)
    end do
    call local_basis%free_working_scalar()
    if (associated(local_basis%scalar_modes) .or. &
         associated(local_basis%test_scalar_modes)) &
         error stop 'ROM scalar basis partial independent teardown retained storage'

    ! Fully prepared shared vectors and gradients must also be freed once.
    allocate(local_basis%scalar_modes(2),local_basis%scalar_gradients(2,3))
    local_basis%test_scalar_modes => local_basis%scalar_modes
    local_basis%test_scalar_gradients => local_basis%scalar_gradients
    do i = 1,2
       call local_basis%scalar_modes(i)%init(2)
       do j = 1,3
          call local_basis%scalar_gradients(i,j)%init(2)
       end do
    end do
    call local_basis%free_working_scalar()
    if (associated(local_basis%scalar_modes) .or. &
         associated(local_basis%test_scalar_modes) .or. &
         associated(local_basis%scalar_gradients) .or. &
         associated(local_basis%test_scalar_gradients)) &
         error stop 'ROM scalar basis full shared teardown retained storage'

    allocate(local_basis%scalar_modes(2),local_basis%scalar_gradients(2,3), &
         local_basis%test_scalar_modes(3),local_basis%test_scalar_gradients(3,3))
    do i = 1,2
       call local_basis%scalar_modes(i)%init(2)
       do j = 1,3
          call local_basis%scalar_gradients(i,j)%init(2)
       end do
    end do
    do i = 1,3
       call local_basis%test_scalar_modes(i)%init(2)
       do j = 1,3
          call local_basis%test_scalar_gradients(i,j)%init(2)
       end do
    end do
    call local_basis%free_working_scalar()
    if (associated(local_basis%scalar_modes) .or. &
         associated(local_basis%test_scalar_modes) .or. &
         associated(local_basis%scalar_gradients) .or. &
         associated(local_basis%test_scalar_gradients)) &
         error stop 'ROM scalar basis full independent teardown retained storage'

    ! Repeated materialization must survive an early teardown before gradient
    ! preparation, in both the equal-space and separate-space cases.
    allocate(trial(8,2),test(8,2)); trial = 0.0_rp; test = trial
    call local_basis%set_mode_representations(trial,test,4,.true.)
    do i = 1,2
       call local_basis%materialize_active_modes(2,.true.,.false.,shared)
       if (.not. shared .or. .not. associated(local_basis%test_scalar_modes, &
            local_basis%scalar_modes)) &
            error stop 'ROM scalar equal-space materialization lost shared storage'
       call local_basis%free_working_scalar()
    end do
    deallocate(test)
    allocate(test(8,2)); test = 0.0_rp
    test(1,1) = 1.0_rp
    call local_basis%set_mode_representations(trial,test,4,.false.)
    call local_basis%materialize_active_modes(2,.true.,.false.,shared)
    if (shared .or. associated(local_basis%test_scalar_modes, &
         local_basis%scalar_modes)) &
         error stop 'ROM scalar independent materialization aliased storage'
    call local_basis%free_working_scalar()
    call local_basis%free()
    deallocate(trial,test)

    ! Scalar-disabled materialization allocates no scalar vectors or gradients.
    allocate(trial(6,2),test(6,2)); trial = 0.0_rp; test = trial
    call local_basis%set_mode_representations(trial,test,3,.true.)
    trial(1:2,1) = [1.25_rp,-0.75_rp]
    test = trial
    call local_basis%set_mode_representations(trial,test,3,.true.)
    call local_basis%materialize_active_modes(2,.false.,.false.,shared)
    call local_basis%free_working_scalar()
    if (associated(local_basis%scalar_modes) .or. &
         associated(local_basis%test_scalar_modes) .or. &
         associated(local_basis%scalar_gradients) .or. &
         associated(local_basis%test_scalar_gradients)) &
         error stop 'ROM scalar-disabled basis allocated scalar storage'
    if (.not. local_basis%has_dictionary_staging()) &
         error stop 'ROM basis staging vanished before explicit release'
    call local_basis%release_dictionary_staging()
    if (local_basis%has_dictionary_staging()) &
         error stop 'ROM staging release retained a host dictionary'
    if (any(local_basis%velocity_modes(1,1)%x /= trial(1:2,1))) &
         error stop 'ROM staging release changed active vectors'
    call local_basis%free()
    deallocate(trial,test)
  end subroutine verify_scalar_basis_lifecycle

  subroutine require_reuse(expected, forward_rank, adjoint_rank, value_rev, &
       storage_rev, adaptive, dealias, device_backend)
    logical, intent(in) :: expected, adaptive, dealias
    integer, intent(in) :: forward_rank, adjoint_rank, device_backend
    integer(kind=i8), intent(in) :: value_rev, storage_rev
    logical :: actual

    actual = operators%can_reuse_projected_tensor(forward_rank, adjoint_rank, &
         value_rev, storage_rev, adaptive, dealias, device_backend)
    if (actual .neqv. expected) error stop 'ROM projected tensor cache key mismatch'
  end subroutine require_reuse

end program rom_operator_cache_revision_diagnostic
