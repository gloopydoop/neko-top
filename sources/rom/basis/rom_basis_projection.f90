module rom_basis_projection
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use adjoint_fluid_pnpn, only: adjoint_fluid_pnpn_t
  use scalar_pnpn, only: scalar_pnpn_t
  use vector_bc_projector, only: vector_bc_projector_t
  use field, only: field_t
  use vector, only: vector_t
  use scratch_registry, only: neko_scratch_registry
  use field_math, only: field_add2s2, field_col3, field_rzero, field_copy, &
       field_sub3
  use operators, only: grad, div, ortho
  use gather_scatter, only: GS_OP_ADD
  use device, only: DEVICE_TO_HOST, HOST_TO_DEVICE, glb_cmd_event
  use neko_config, only: NEKO_BCKND_DEVICE
  use krylov, only: ksp_monitor_t
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use num_types, only: rp
  use comm, only: pe_rank, NEKO_COMM, MPI_REAL_PRECISION
  use mpi_f08, only: MPI_Allreduce, MPI_SUM
  use, intrinsic :: iso_c_binding, only: c_ptr, C_NULL_PTR
  use logger, only: neko_log
  use utils, only: neko_error, mkdir
  use rom_basis_orthogonalization, only: rom_mass_dot, &
       rom_mass_orthonormalize_device, rom_mass_orthonormalize_coupled_device
  use rom_config, only: rom_config_get_json
  use rom_projection_operator, only: rom_projection_ax_t
  use rom_projection_metrics, only: rom_col2_B, rom_col2_Binv, &
       rom_weighted_norm, rom_apply_velocity_bc, rom_divergence_norm, &
       rom_bc_residual_norm, rom_weak_continuity_norm, rom_record_rank_stage, &
       rom_integer_string, rom_basis_diagnostics_path
  implicit none
  private

  public :: rom_project_basis, &
       rom_project_test_basis, rom_direct_pod_basis, rom_restrict_scalar_basis, &
       rom_project_velocity_column, &
       rom_project_velocity_cotangent, &
       rom_divergence_norm, rom_bc_residual_norm, rom_weak_continuity_norm, &
       rom_orthonormalize_projected_device, &
       rom_orthonormalize_projected_coupled_device

  !> Own only the scratch-registry leases used by the Pn/Pn ROM projection.
  type :: rom_projection_scratch_t
    type(field_t), pointer :: p_work => null()
    type(field_t), pointer :: p_rhs => null()
    type(field_t), pointer :: p_op => null()
    type(field_t), pointer :: q_op => null()
    type(field_t), pointer :: phi => null()
    type(field_t), pointer :: u_work => null()
    type(field_t), pointer :: v_work => null()
    type(field_t), pointer :: w_work => null()
    type(field_t), pointer :: u_zero => null()
    type(field_t), pointer :: v_zero => null()
    type(field_t), pointer :: w_zero => null()
    type(field_t), pointer :: f_x => null()
    type(field_t), pointer :: f_y => null()
    type(field_t), pointer :: f_z => null()
    type(field_t), pointer :: grad_x => null()
    type(field_t), pointer :: grad_y => null()
    type(field_t), pointer :: grad_z => null()
    type(field_t), pointer :: divergence => null()
    type(field_t), pointer :: bc_u => null()
    type(field_t), pointer :: bc_v => null()
    type(field_t), pointer :: bc_w => null()
    integer :: p_work_index = -1
    integer :: p_rhs_index = -1
    integer :: p_op_index = -1
    integer :: q_op_index = -1
    integer :: phi_index = -1
    integer :: u_work_index = -1
    integer :: v_work_index = -1
    integer :: w_work_index = -1
    integer :: u_zero_index = -1
    integer :: v_zero_index = -1
    integer :: w_zero_index = -1
    integer :: f_x_index = -1
    integer :: f_y_index = -1
    integer :: f_z_index = -1
    integer :: grad_x_index = -1
    integer :: grad_y_index = -1
    integer :: grad_z_index = -1
    integer :: divergence_index = -1
    integer :: bc_u_index = -1
    integer :: bc_v_index = -1
    integer :: bc_w_index = -1
  contains
    procedure :: acquire => rom_projection_scratch_acquire
    procedure :: relinquish => rom_projection_scratch_relinquish
  end type rom_projection_scratch_t

  !> Diagnostics and log-only measurements produced for one projected column.
  type :: rom_projection_mode_diagnostics_t
    real(kind=rp) :: divergence_before = 0.0_rp
    real(kind=rp) :: divergence_bc_input = 0.0_rp
    real(kind=rp) :: divergence_after = 0.0_rp
    real(kind=rp) :: bc_before = 0.0_rp
    real(kind=rp) :: bc_after = 0.0_rp
    real(kind=rp) :: mass_norm_before = 0.0_rp
    real(kind=rp) :: mass_norm_raw_after = 0.0_rp
    real(kind=rp) :: mass_cross_before = 0.0_rp
    real(kind=rp) :: mass_cross_raw_after = 0.0_rp
    real(kind=rp) :: weak_divergence_before = 0.0_rp
    real(kind=rp) :: weak_divergence_after_bc_input = 0.0_rp
    real(kind=rp) :: pressure_rhs_norm = 0.0_rp
    real(kind=rp) :: pressure_residual = 0.0_rp
    real(kind=rp) :: pressure_relative = 0.0_rp
    real(kind=rp) :: native_pressure_residual = 0.0_rp
    real(kind=rp) :: native_pressure_relative = 0.0_rp
    real(kind=rp) :: weak_divergence_after = 0.0_rp
    real(kind=rp) :: pressure_ksp_start = 0.0_rp
    real(kind=rp) :: pressure_ksp_final = 0.0_rp
    integer :: pressure_iterations = 0
    logical :: pressure_converged = .false.
    real(kind=rp) :: divergence_plus
    real(kind=rp) :: pressure_solution_norm
    real(kind=rp) :: correction_norm
    real(kind=rp) :: divergence_before_final_bc
    real(kind=rp) :: gradient_divergence_norm
    real(kind=rp) :: operator_consistency_norm
    real(kind=rp) :: pressure_operator_norm
  end type rom_projection_mode_diagnostics_t

contains

  subroutine rom_projection_scratch_acquire(self, fluid)
    class(rom_projection_scratch_t), intent(inout) :: self
    type(fluid_pnpn_t), intent(in) :: fluid

    call neko_scratch_registry%request_field(self%p_work, self%p_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%p_rhs, self%p_rhs_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%p_op, self%p_op_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%q_op, self%q_op_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%phi, self%phi_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%u_work, self%u_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%v_work, self%v_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%w_work, self%w_work_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%u_zero, self%u_zero_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%v_zero, self%v_zero_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%w_zero, self%w_zero_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%f_x, self%f_x_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%f_y, self%f_y_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%f_z, self%f_z_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%grad_x, self%grad_x_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%grad_y, self%grad_y_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%grad_z, self%grad_z_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%divergence, self%divergence_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%bc_u, self%bc_u_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%bc_v, self%bc_v_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(self%bc_w, self%bc_w_index, fluid%dm_Xh, .true.)
    call field_rzero(self%u_zero)
    call field_rzero(self%v_zero)
    call field_rzero(self%w_zero)
  end subroutine rom_projection_scratch_acquire

  subroutine rom_projection_scratch_relinquish(self)
    class(rom_projection_scratch_t), intent(inout) :: self

    call neko_scratch_registry%relinquish_field([self%p_work_index, &
         self%p_rhs_index, self%p_op_index, self%q_op_index, self%phi_index, &
         self%u_work_index, self%v_work_index, self%w_work_index, &
         self%u_zero_index, self%v_zero_index, self%w_zero_index, &
         self%f_x_index, self%f_y_index, self%f_z_index, &
         self%grad_x_index, self%grad_y_index, self%grad_z_index, &
         self%divergence_index, self%bc_u_index, self%bc_v_index, &
         self%bc_w_index])
    nullify(self%p_work, self%p_rhs, self%p_op, self%q_op, self%phi, &
         self%u_work, self%v_work, self%w_work)
    nullify(self%u_zero, self%v_zero, self%w_zero, self%f_x, self%f_y, &
         self%f_z, self%grad_x, self%grad_y, self%grad_z)
    nullify(self%divergence, self%bc_u, self%bc_v, self%bc_w)
  end subroutine rom_projection_scratch_relinquish

  !> Orthonormalise the final projected velocity columns on Neko's backend.
  !!
  !! `projected` is the host staging buffer for the basis columns. It is
  !! uploaded once after projection, processed with device
  !! vector contractions and axpy operations, and read back once for the
  !! returned host basis.  No invocation occurs in the reduced inner loop.
  subroutine rom_orthonormalize_projected_device(projected, n, n_modes, mass, &
       tolerance, accepted, final_mode_index, mass_norm_final, mass_cross_final, ok)
    real(kind=rp), allocatable, intent(inout) :: projected(:, :)
    integer, intent(in) :: n
    integer, intent(in) :: n_modes
    real(kind=rp), intent(in) :: mass(:), tolerance
    integer, intent(out) :: accepted
    integer, intent(inout) :: final_mode_index(:)
    real(kind=rp), intent(inout) :: mass_norm_final(:), mass_cross_final(:)
    logical, intent(out) :: ok
    type(vector_t), allocatable :: modes(:, :)
    type(vector_t) :: weights
    integer :: mode, component

    accepted = 0
    ok = .false.
    if (n < 1 .or. size(mass) < n .or. size(projected, 1) /= 3*n .or. &
         size(final_mode_index) < n_modes .or. size(mass_norm_final) < n_modes .or. &
         size(mass_cross_final) < n_modes) return
    allocate(modes(3, n_modes))
    do mode = 1, n_modes
       do component = 1, 3
          call modes(component, mode)%init(n)
          modes(component, mode)%x = projected((component-1)*n+1:component*n, mode)
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call modes(component, mode)%copy_from(HOST_TO_DEVICE, sync = .true.)
          end if
       end do
    end do
    call weights%init(n)
    weights%x = mass(1:n)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call weights%copy_from(HOST_TO_DEVICE, sync = .true.)
    end if
    call rom_mass_orthonormalize_device(modes, weights, tolerance, accepted, &
         final_mode_index, mass_norm_final, mass_cross_final, ok)
    if (ok) then
       do mode = 1, accepted
          do component = 1, 3
             if (NEKO_BCKND_DEVICE .eq. 1) then
                call modes(component, mode)%copy_from(DEVICE_TO_HOST, sync = .true.)
             end if
             projected((component-1)*n+1:component*n, mode) = modes(component, mode)%x
          end do
       end do
    end if
    call weights%free()
    do mode = 1, size(modes, 2)
       do component = 1, 3
          call modes(component, mode)%free()
       end do
    end do
    deallocate(modes)
  end subroutine rom_orthonormalize_projected_device

  !> Orthonormalise complete velocity--scalar columns on Neko's backend.
  !! The velocity and scalar arrays are one coupled POD basis: every
  !! projection, rejection, subtraction and normalisation is therefore
  !! applied to both arrays with the configured coupled mass product.
  subroutine rom_orthonormalize_projected_coupled_device(projected, scalar_basis, n, &
       n_modes, mass, scalar_weight, tolerance, accepted, final_mode_index, &
       mass_norm_final, mass_cross_final, ok)
    real(kind=rp), allocatable, intent(inout) :: projected(:, :), scalar_basis(:, :)
    integer, intent(in) :: n, n_modes
    real(kind=rp), intent(in) :: mass(:), scalar_weight, tolerance
    integer, intent(out) :: accepted
    integer, intent(inout) :: final_mode_index(:)
    real(kind=rp), intent(inout) :: mass_norm_final(:), mass_cross_final(:)
    logical, intent(out) :: ok
    type(vector_t), allocatable :: velocity_modes(:, :), scalar_modes(:)
    type(vector_t) :: weights
    integer :: mode, component

    accepted = 0
    ok = .false.
    if (n < 1 .or. n_modes < 1 .or. size(projected, 1) /= 3*n .or. &
         size(projected, 2) < n_modes .or. size(scalar_basis, 1) /= n .or. &
         size(scalar_basis, 2) < n_modes .or. size(mass) < n .or. &
         size(final_mode_index) < n_modes .or. size(mass_norm_final) < n_modes .or. &
         size(mass_cross_final) < n_modes) return

    allocate(velocity_modes(3,n_modes), scalar_modes(n_modes))
    do mode = 1, n_modes
       do component = 1, 3
          call velocity_modes(component, mode)%init(n)
          velocity_modes(component, mode)%x = projected((component-1)*n+1:component*n, mode)
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call velocity_modes(component, mode)%copy_from(HOST_TO_DEVICE, sync = .true.)
          end if
       end do
       call scalar_modes(mode)%init(n)
       scalar_modes(mode)%x = scalar_basis(:, mode)
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call scalar_modes(mode)%copy_from(HOST_TO_DEVICE, sync = .true.)
       end if
    end do
    call weights%init(n)
    weights%x = mass(1:n)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call weights%copy_from(HOST_TO_DEVICE, sync = .true.)
    end if

    call rom_mass_orthonormalize_coupled_device(velocity_modes, scalar_modes, &
         weights, scalar_weight, tolerance, accepted, final_mode_index, &
         mass_norm_final, mass_cross_final, ok)
    if (ok) then
       do mode = 1, accepted
          do component = 1, 3
             if (NEKO_BCKND_DEVICE .eq. 1) then
                call velocity_modes(component, mode)%copy_from(DEVICE_TO_HOST, sync = .true.)
             end if
             projected((component-1)*n+1:component*n, mode) = &
                  velocity_modes(component, mode)%x
          end do
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call scalar_modes(mode)%copy_from(DEVICE_TO_HOST, sync = .true.)
          end if
          scalar_basis(:, mode) = scalar_modes(mode)%x
       end do
       if (accepted < n_modes) then
          projected = projected(:, 1:accepted)
          scalar_basis = scalar_basis(:, 1:accepted)
       end if
    end if
    call weights%free()
    do mode = 1, size(scalar_modes)
       do component = 1, 3
          call velocity_modes(component, mode)%free()
       end do
       call scalar_modes(mode)%free()
    end do
    deallocate(velocity_modes, scalar_modes)
  end subroutine rom_orthonormalize_projected_coupled_device

  !> Resolve the ROM configuration from either supported case-file location.
  !! ROM examples historically used a top-level `rom` object, while the
  !! optimisation driver uses `optimization.solver.rom`.  Basis processing
  !! must read the same object as rom_problem_t.
  subroutine rom_get_parameters(simulation, parameters)
    type(simulation_t), intent(inout) :: simulation
    type(json_file), intent(out) :: parameters
    logical :: found

    call rom_config_get_json(simulation%neko_case%params, parameters, found)
    if (.not. found) call neko_error( &
         'ROM basis handoff requires optimization.solver.rom')
  end subroutine rom_get_parameters

  !> Apply the native scalar homogeneous Dirichlet projector to all columns.
  !! The scalar lift has already been subtracted from the received basis. The
  !! host array is used only at the basis staging boundary; on an accelerator
  !! each column is uploaded once, projected by Neko and downloaded once before
  !! the coupled velocity--scalar orthogonalisation.
  subroutine rom_restrict_scalar_basis(simulation, basis, n_modes, scalar_offset)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), intent(inout) :: basis(:, :)
    integer, intent(in) :: n_modes
    integer, intent(in), optional :: scalar_offset
    type(field_t), pointer :: work
    integer :: work_index, n, mode, row_offset

    if (n_modes < 1) return
    if (.not. associated(simulation%scalars)) call neko_error( &
         'scalar ROM basis supplied to a scalar-free simulation')
    n = simulation%scalars%scalar_fields(1)%scalar%s%dof%size()
    row_offset = 0
    if (present(scalar_offset)) row_offset = scalar_offset
    if (size(basis,2) < n_modes) &
         call neko_error('ROM scalar basis shape is inconsistent with scalar dofs')
    if (present(scalar_offset)) then
       if (row_offset /= 3*n .or. row_offset+n > size(basis,1)) &
            call neko_error('coupled ROM basis requires matching velocity and scalar local sizes')
    else if (size(basis,1) /= n) then
       call neko_error('ROM scalar basis shape is inconsistent with scalar dofs')
    end if
    call neko_scratch_registry%request_field(work, work_index, &
         simulation%scalars%scalar_fields(1)%scalar%s%dof, .true.)
    select type (scalar_scheme => simulation%scalars%scalar_fields(1)%scalar)
    type is (scalar_pnpn_t)
       do mode = 1, n_modes
          work%x = reshape(basis(row_offset+1:row_offset+n,mode), shape(work%x))
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call work%copy_from(HOST_TO_DEVICE, sync = .true.)
          end if
          call scalar_scheme%bc_projector%apply(work%x, n)
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call work%copy_from(DEVICE_TO_HOST, sync = .true.)
          end if
          basis(row_offset+1:row_offset+n,mode) = reshape(work%x,[n])
       end do
    class default
       call neko_error('ROM scalar basis restriction requires scalar_pnpn')
    end select
    call neko_scratch_registry%relinquish_field(work_index)
    nullify(work)
  end subroutine rom_restrict_scalar_basis

  !> Apply the selected ROM handoff independently to an adjoint-derived test
  !! basis.  No forward lift is subtracted and no forward/test
  !! orthogonalisation is performed.  The selected direct-POD path reports
  !! continuity and BC residuals without pressure correction; the legacy
  !! pressure path remains available when strict admissibility is required.
  subroutine rom_project_test_basis(simulation, basis, n_modes, n_fields)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    if (.not. allocated(simulation%adjoint_case%fluid_adj)) call neko_error( &
         'Petrov test-basis projection requires an initialized adjoint fluid')
    select type (adjoint_fluid => simulation%adjoint_case%fluid_adj)
    type is (adjoint_fluid_pnpn_t)
       call rom_project_basis_with_projector(simulation, basis, n_modes, n_fields, &
            adjoint_fluid%bcs_vel_projector, 'adjoint')
    class default
       call neko_error('Petrov test-basis projection requires adjoint_fluid_pnpn')
    end select
  end subroutine rom_project_test_basis

  !> Select the basis handoff used by the ROM.
  !!
  !! `direct_pod` preserves DNS-derived velocity columns apart from the
  !! necessary homogeneous velocity-boundary restriction and the required
  !! coupled mass orthonormalisation.  It does not solve a pressure
  !! correction problem.  The legacy pressure projection remains available
  !! as `pressure` (and as the historical `velocity_inlet_xmin` value).
  !!
  !! The direct path is intentionally not an admissibility waiver.  It
  !! measures Neko's strong and assembled weak continuity residuals before
  !! and after the boundary treatment, and fails when
  !! `strict_admissibility` is enabled and those residuals exceed the
  !! configured tolerance.  With strict mode disabled it emits an explicit
  !! engineering-approximation warning.
  subroutine rom_project_basis(simulation, basis, n_modes, n_fields, &
       velocity_projector, basis_family, scientifically_admissible)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    character(len=*), intent(in), optional :: basis_family
    logical, intent(out), optional :: scientifically_admissible
    if (present(scientifically_admissible)) scientifically_admissible = .false.

    if (present(velocity_projector)) then
       call rom_project_basis_with_projector(simulation, basis, n_modes, &
            n_fields, velocity_projector, basis_family, scientifically_admissible)
    else
       select type (fluid => simulation%fluid)
       type is (fluid_pnpn_t)
          call rom_project_basis_with_projector(simulation, basis, n_modes, &
               n_fields, fluid%bcs_vel_projector, 'forward', scientifically_admissible)
       class default
          call neko_error('ROM basis handoff requires a Pn/Pn fluid')
       end select
    end if
  end subroutine rom_project_basis

  subroutine rom_project_basis_with_projector(simulation, basis, n_modes, n_fields, &
       velocity_projector, basis_family, scientifically_admissible)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    character(len=*), intent(in), optional :: basis_family
    logical, intent(out), optional :: scientifically_admissible
    character(len=:), allocatable :: projection
    character(len=:), allocatable :: basis_variables
    character(len=16) :: family
    type(json_file) :: rom_parameters

    family = 'forward'
    if (present(basis_family)) family = trim(basis_family)
    call rom_get_parameters(simulation, rom_parameters)
    call json_get_or_default(rom_parameters, 'basis.projection.type', &
         projection, 'pressure')
    call json_get_or_default(rom_parameters, 'basis.variables', &
         basis_variables, 'coupled')
    if (trim(basis_variables) == 'independent') then
       family = 'forward'
       if (present(basis_family)) family = trim(basis_family)
       call rom_project_basis_independent(simulation, basis, n_modes, n_fields, &
            velocity_projector, family, trim(projection))
       return
    end if
    select case (trim(projection))
    case ('direct_pod', 'direct', 'none')
       call rom_direct_pod_basis(simulation, basis, n_modes, n_fields, &
            velocity_projector, family, scientifically_admissible)
    case ('pressure', 'legacy', 'velocity_inlet_xmin')
       call rom_project_basis_pressure(simulation, basis, n_modes, n_fields, &
            velocity_projector, family, scientifically_admissible)
    case default
       call neko_error('ROM admissibility_projection must be direct_pod or pressure')
    end select
  end subroutine rom_project_basis_with_projector

  !> Project velocity and scalar basis columns in their independent spaces.
  !! The Python handoff zero pads each component in the other physical field.
  !! Global mass norms validate and separate those columns before native
  !! velocity admissibility and scalar boundary restriction are applied.
  subroutine rom_project_basis_independent(simulation, basis, n_modes, n_fields, &
       velocity_projector, basis_family, projection)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    character(len=*), intent(in) :: basis_family, projection
    real(kind=rp), allocatable :: velocity(:, :), scalar(:, :), mass(:), packed(:, :)
    real(kind=rp), allocatable :: zero_velocity(:, :), scalar_norm(:), scalar_cross(:)
    real(kind=rp) :: local_norm(2), global_norm(2), threshold
    integer, allocatable :: velocity_indices(:), scalar_indices(:), scalar_mode_index(:)
    real(kind=rp) :: projection_tolerance
    logical :: scalar_orthonormal
    integer :: fields, n, i, rv, rs, accepted_scalar, ierr
    type(json_file) :: rom_parameters

    fields = 4
    if (present(n_fields)) fields = n_fields
    if (fields /= 4) call neko_error( &
         'independent variable projection requires velocity plus one scalar')
    if (.not. associated(simulation%scalars)) call neko_error( &
         'independent variable projection requires an enabled scalar')
    n = simulation%fluid%u%dof%size()
    if (n_modes < 1 .or. size(basis,1) /= 4*n .or. size(basis,2) /= n_modes) &
         call neko_error('independent variable basis has inconsistent dimensions')
    allocate(mass(n), velocity_indices(n_modes), scalar_indices(n_modes))
    mass = reshape(simulation%fluid%c_Xh%B, [n])
    rv = 0; rs = 0
    do i = 1, n_modes
       local_norm(1) = sum(mass * basis(1:n,i)**2) + &
            sum(mass * basis(n+1:2*n,i)**2) + &
            sum(mass * basis(2*n+1:3*n,i)**2)
       local_norm(2) = sum(mass * basis(3*n+1:4*n,i)**2)
       call MPI_Allreduce(local_norm, global_norm, 2, MPI_REAL_PRECISION, &
            MPI_SUM, NEKO_COMM, ierr)
       threshold = 100.0_rp * epsilon(1.0_rp) * max(1.0_rp, maxval(global_norm))
       if (global_norm(1) > threshold .and. global_norm(2) > threshold) &
            call neko_error('independent variable basis column has both velocity and scalar support')
       if (global_norm(1) > threshold) then
          rv = rv + 1; velocity_indices(rv) = i
       else if (global_norm(2) > threshold) then
          rs = rs + 1; scalar_indices(rs) = i
       else
          call neko_error('independent variable basis contains a zero physical column')
       end if
    end do
    if (rv < 1 .or. rs < 1) call neko_error( &
         'independent variable basis requires nonempty velocity and scalar ranks')
    allocate(velocity(3*n,rv), scalar(n,rs))
    do i = 1, rv
       velocity(:,i) = basis(1:3*n,velocity_indices(i))
    end do
    do i = 1, rs
       scalar(:,i) = basis(3*n+1:4*n,scalar_indices(i))
    end do
    select case (trim(projection))
    case ('direct_pod', 'direct', 'none')
       call rom_direct_pod_basis(simulation, velocity, rv, 3, &
            velocity_projector, basis_family)
    case ('pressure', 'legacy', 'velocity_inlet_xmin')
       call rom_project_basis_pressure(simulation, velocity, rv, 3, &
            velocity_projector, basis_family)
    case default
       call neko_error('ROM admissibility_projection must be direct_pod or pressure')
    end select
    call rom_restrict_scalar_basis(simulation, scalar, rs)
    ! Boundary restriction can reduce scalar norms or create dependent modes.
    ! Re-orthonormalize the scalar family in its own mass space; the velocity
    ! columns remain a separate orthonormal family in the packed dictionary.
    call rom_get_parameters(simulation, rom_parameters)
    call json_get_or_default(rom_parameters, 'basis.projection.tolerance', &
         projection_tolerance, 1.0e-8_rp)
    allocate(zero_velocity(3*n,rs), scalar_mode_index(rs), &
         scalar_norm(rs), scalar_cross(rs))
    zero_velocity = 0.0_rp
    call rom_orthonormalize_projected_coupled_device(zero_velocity, scalar, &
         n, rs, mass, 1.0_rp, projection_tolerance, accepted_scalar, &
         scalar_mode_index, scalar_norm, scalar_cross, scalar_orthonormal)
    deallocate(zero_velocity, scalar_mode_index, scalar_norm, scalar_cross)
    if (.not. scalar_orthonormal .or. accepted_scalar < 1) call neko_error( &
         'independent scalar basis is not mass-orthonormal after boundary restriction')
    rs = accepted_scalar
    if (rv < 1 .or. rs < 1) call neko_error( &
         'independent variable projection removed an entire physical space')
    allocate(packed(4*n,rv+rs))
    packed = 0.0_rp
    packed(1:3*n,1:rv) = velocity(:,1:rv)
    packed(3*n+1:4*n,rv+1:rv+rs) = scalar(:,1:rs)
    call move_alloc(packed,basis)
    n_modes = rv + rs
    deallocate(velocity, scalar, mass, velocity_indices, scalar_indices)
  end subroutine rom_project_basis_independent

  !> Handoff DNS-derived POD columns without a pressure correction.
  !!
  !! The velocity columns are inspected in their received form first.  The
  !! strong SEM divergence, Neko's assembled weak continuity residual and the
  !! native homogeneous velocity-BC residual are all evaluated before any
  !! boundary restriction.  Only columns that fail the homogeneous BC check
  !! are restricted; no gather-scatter averaging and no pressure solve is
  !! performed on this path.  Coupled velocity--scalar columns are kept in
  !! their original ordering and are orthonormalised together afterwards.
  subroutine rom_direct_pod_basis(simulation, basis, n_modes, n_fields, &
       velocity_projector, basis_family, scientifically_admissible)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    character(len=*), intent(in), optional :: basis_family
    logical, intent(out), optional :: scientifically_admissible
    type(field_t), pointer :: u_work, v_work, w_work, divergence
    type(field_t), pointer :: bc_u, bc_v, bc_w
    type(field_t), pointer :: p_work, p_rhs, f_x, f_y, f_z
    type(field_t), pointer :: u_zero, v_zero, w_zero
    integer :: u_index, v_index, w_index, divergence_index
    integer :: bc_u_index, bc_v_index, bc_w_index
    integer :: p_work_index, p_rhs_index, f_x_index, f_y_index, f_z_index
    integer :: u_zero_index, v_zero_index, w_zero_index
    integer :: fields, n, mode, accepted, diagnostic_unit
    real(kind=rp), allocatable :: projected(:, :), scalar_basis(:, :), mass(:)
    real(kind=rp), allocatable :: strong_before(:), weak_before(:), bc_before(:)
    real(kind=rp), allocatable :: strong_after(:), weak_after(:), bc_after(:)
    real(kind=rp), allocatable :: mass_norm_final(:), mass_cross_final(:)
    integer, allocatable :: final_mode_index(:)
    logical, allocatable :: boundary_modified(:)
    real(kind=rp) :: admissibility_tolerance, scalar_weight
    logical :: strict_admissibility, failed, orthonormal, diagnostic_open
    logical :: modified
    character(len=:), allocatable :: diagnostics_file
    character(len=16) :: family
    type(json_file) :: rom_parameters
    type(c_ptr) :: event
    type(fluid_pnpn_t), pointer :: fluid

    nullify(fluid)
    select type (fluid_class => simulation%fluid)
    type is (fluid_pnpn_t)
       fluid => fluid_class
    class default
       call neko_error('direct_pod ROM handoff requires a Pn/Pn fluid')
    end select

    fields = 3
    if (present(n_fields)) fields = n_fields
    if (fields /= 3 .and. fields /= 4) call neko_error( &
         'direct_pod ROM basis must contain three velocity fields or one scalar too')
    if (n_modes < 1) call neko_error('direct_pod ROM basis contains no modes')

    family = 'forward'
    if (present(basis_family)) family = trim(basis_family)
    n = fluid%u%dof%size()
    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'requested_block_rank', -1, &
         'unknown', -1, 'request_count_not_carried_by_state_recovery_header')
    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'received_rank', n_modes, &
         'measured', 0, 'rank_read_from_state_recovery_header')
    if (size(basis, 1) /= fields*n .or. size(basis, 2) /= n_modes) then
       call neko_error('direct_pod ROM basis shape is inconsistent with the dof map')
    end if
    if (fields == 4 .and. .not. associated(simulation%scalars)) then
       call neko_error('direct_pod scalar basis supplied to a scalar-free simulation')
    end if
    call rom_get_parameters(simulation, rom_parameters)
    call json_get_or_default(rom_parameters, 'basis.projection.tolerance', &
         admissibility_tolerance, 1.0e-8_rp)
    call json_get_or_default(rom_parameters, 'basis.projection.strict', &
         strict_admissibility, .false.)
    call json_get_or_default(rom_parameters, 'diagnostics.projection_file', &
         diagnostics_file, 'rom_direct_pod_diagnostics.csv')
    call rom_basis_family_filename(diagnostics_file, family)
    call rom_basis_diagnostics_path(simulation, diagnostics_file)
    call json_get_or_default(rom_parameters, 'basis.scalar_metric_weight', &
         scalar_weight, 1.0_rp)
    if (admissibility_tolerance <= 0.0_rp .or. scalar_weight <= 0.0_rp) then
       call neko_error('invalid direct_pod ROM admissibility settings')
    end if

    allocate(projected(3*n,n_modes), mass(n))
    projected = basis(1:3*n,:)
    mass = reshape(fluid%c_Xh%B, [n])
    if (fields == 4) then
       allocate(scalar_basis(n,n_modes))
       scalar_basis = basis(3*n+1:4*n,:)
    end if

    call neko_scratch_registry%request_field(u_work, u_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(v_work, v_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(w_work, w_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(divergence, divergence_index, &
         fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(bc_u, bc_u_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(bc_v, bc_v_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(bc_w, bc_w_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(p_work, p_work_index, &
         fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(p_rhs, p_rhs_index, &
         fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_x, f_x_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_y, f_y_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_z, f_z_index, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(u_zero, u_zero_index, &
         fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(v_zero, v_zero_index, &
         fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(w_zero, w_zero_index, &
         fluid%dm_Xh, .true.)
    call field_rzero(u_zero); call field_rzero(v_zero); call field_rzero(w_zero)

    allocate(strong_before(n_modes), weak_before(n_modes), bc_before(n_modes), &
         strong_after(n_modes), weak_after(n_modes), bc_after(n_modes), &
         boundary_modified(n_modes))
    strong_before = 0.0_rp; weak_before = 0.0_rp; bc_before = 0.0_rp
    strong_after = 0.0_rp; weak_after = 0.0_rp; bc_after = 0.0_rp
    boundary_modified = .false.
    failed = .false.
    diagnostic_open = .false.
    event = C_NULL_PTR
    if (NEKO_BCKND_DEVICE .eq. 1) event = glb_cmd_event

    if (pe_rank == 0) then
       open(newunit=diagnostic_unit, file=trim(diagnostics_file), &
            status='replace', action='write')
       write(diagnostic_unit, '(A)') &
            'mode,strong_divergence_before,weak_continuity_before,' // &
            'bc_residual_before,strong_divergence_after,weak_continuity_after,' // &
            'bc_residual_after,boundary_modified'
       diagnostic_open = .true.
    end if

    do mode = 1, n_modes
       u_work%x = reshape(projected(1:n,mode), shape(u_work%x))
       v_work%x = reshape(projected(n+1:2*n,mode), shape(v_work%x))
       w_work%x = reshape(projected(2*n+1:3*n,mode), shape(w_work%x))
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call u_work%copy_from(HOST_TO_DEVICE, sync=.true.)
          call v_work%copy_from(HOST_TO_DEVICE, sync=.true.)
          call w_work%copy_from(HOST_TO_DEVICE, sync=.true.)
       end if

       ! These are measurements of the original incoming POD column.  In
       ! particular, no B/Binv averaging is allowed before this evidence is
       ! collected.
       call rom_divergence_norm(fluid, u_work, v_work, w_work, &
            divergence, n, strong_before(mode))
       call rom_bc_residual_norm(fluid, u_work, v_work, w_work, &
            bc_u, bc_v, bc_w, n, bc_before(mode), velocity_projector)
       call rom_weak_continuity_norm(fluid, u_work, v_work, w_work, &
            p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, w_zero, event, n, &
            weak_before(mode))

       modified = bc_before(mode) > admissibility_tolerance
       if (modified) then
          call rom_apply_velocity_bc(fluid, velocity_projector, &
               u_work, v_work, w_work, n)
          boundary_modified(mode) = .true.
       end if
       call rom_divergence_norm(fluid, u_work, v_work, w_work, &
            divergence, n, strong_after(mode))
       call rom_bc_residual_norm(fluid, u_work, v_work, w_work, &
            bc_u, bc_v, bc_w, n, bc_after(mode), velocity_projector)
       call rom_weak_continuity_norm(fluid, u_work, v_work, w_work, &
            p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, w_zero, event, n, &
            weak_after(mode))
       if (weak_after(mode) > admissibility_tolerance .or. &
            bc_after(mode) > admissibility_tolerance) failed = .true.

       if (NEKO_BCKND_DEVICE .eq. 1) then
          call u_work%copy_from(DEVICE_TO_HOST, sync=.true.)
          call v_work%copy_from(DEVICE_TO_HOST, sync=.true.)
          call w_work%copy_from(DEVICE_TO_HOST, sync=.true.)
       end if
       projected(1:n,mode) = reshape(u_work%x,[n])
       projected(n+1:2*n,mode) = reshape(v_work%x,[n])
       projected(2*n+1:3*n,mode) = reshape(w_work%x,[n])
       if (diagnostic_open) write(diagnostic_unit, &
            '(I0,6(",",ES24.16),",",L1)') mode, strong_before(mode), &
            weak_before(mode), bc_before(mode), strong_after(mode), &
            weak_after(mode), bc_after(mode), boundary_modified(mode)
    end do
    if (diagnostic_open) then
       flush(diagnostic_unit)
       close(diagnostic_unit)
    end if

    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'post_boundary_restriction_rank', &
         n_modes, 'measured', 0, 'no_column_deletion; boundary_modified_count=' // &
         rom_integer_string(count(boundary_modified)))
    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'post_continuity_treatment_rank', &
         -1, 'not_applicable', -1, 'direct_pod_path_does_not_project_continuity')

    call neko_scratch_registry%relinquish_field([u_index, v_index, w_index, &
         divergence_index, bc_u_index, bc_v_index, bc_w_index, p_work_index, &
         p_rhs_index, f_x_index, f_y_index, f_z_index, u_zero_index, &
         v_zero_index, w_zero_index])
    nullify(u_work, v_work, w_work, divergence, bc_u, bc_v, bc_w)
    nullify(p_work, p_rhs, f_x, f_y, f_z, u_zero, v_zero, w_zero)

    if (strict_admissibility .and. failed) then
       call rom_record_rank_stage(simulation%current_design_iteration, family, &
            'post_linear_dependence_rank', &
            -1, 'not_reached', -1, 'continuity_bc_gate_aborted_before_orthogonalization')
       call rom_record_rank_stage(simulation%current_design_iteration, family, &
            'final_retained_rank', -1, &
            'not_reached', -1, 'continuity_bc_gate_aborted_before_orthogonalization')
       if (fields == 4) deallocate(scalar_basis)
       deallocate(projected, mass, strong_before, weak_before, bc_before, &
            strong_after, weak_after, bc_after, boundary_modified)
       call neko_error('direct_pod ROM basis failed the continuity/BC gate; see '&
            //trim(diagnostics_file))
    end if
    if (present(scientifically_admissible)) &
         scientifically_admissible = .not. failed
    if (failed) call neko_log%warning('direct_pod ROM basis has nonzero '&
         //'assembled continuity residual; proceeding as an engineering '&
         //'pressure-free approximation. It is not scientifically admissible; see '&
         //trim(diagnostics_file))

    allocate(mass_norm_final(n_modes), mass_cross_final(n_modes), &
         final_mode_index(n_modes))
    if (fields == 4) then
       ! Scalar restriction is kept separate from the velocity evidence and
       ! preserves the coupled mode ordering used by the objective operators.
       call rom_restrict_scalar_basis(simulation, scalar_basis, n_modes)
       call rom_orthonormalize_projected_coupled_device(projected, scalar_basis, &
            n, n_modes, mass, scalar_weight, admissibility_tolerance, accepted, &
            final_mode_index, mass_norm_final, mass_cross_final, orthonormal)
    else
       call rom_orthonormalize_projected_device(projected, n, n_modes, mass, &
            admissibility_tolerance, accepted, final_mode_index, mass_norm_final, &
            mass_cross_final, orthonormal)
    end if
    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'post_linear_dependence_rank', &
         accepted, 'measured', n_modes - accepted, &
         'rejected_modes_have_two_pass_mgs_residual_norm_below_threshold')
    if (.not. orthonormal .or. accepted < 1) then
       call rom_record_rank_stage(simulation%current_design_iteration, family, &
            'final_retained_rank', -1, &
            'not_reached', -1, 'orthonormalization_gate_failed')
       if (fields == 4) deallocate(scalar_basis)
       deallocate(projected, mass, strong_before, weak_before, bc_before, &
            strong_after, weak_after, bc_after, boundary_modified)
       call neko_error('direct_pod ROM basis is not mass-orthonormal')
    end if

    call rom_record_rank_stage(simulation%current_design_iteration, family, &
         'final_retained_rank', accepted, &
         'measured', n_modes - accepted, &
         'final_rank_is_post_two_pass_mass_orthonormalization')
    n_modes = accepted
    if (fields == 4) then
       deallocate(basis)
       allocate(basis(4*n, n_modes))
       basis(1:3*n,:) = projected(:,1:n_modes)
       basis(3*n+1:4*n,:) = scalar_basis(:,1:n_modes)
       deallocate(scalar_basis)
    else
       deallocate(basis)
       allocate(basis(3*n, n_modes))
       basis = projected(:,1:n_modes)
    end if
    deallocate(projected, mass, strong_before, weak_before, bc_before, &
         strong_after, weak_after, bc_after, boundary_modified, mass_norm_final, &
         mass_cross_final, final_mode_index)
  end subroutine rom_direct_pod_basis

  !> Read projection settings and enforce the ROM basis admissibility policy.
  subroutine rom_project_basis_pressure(simulation, basis, n_modes, n_fields, &
       velocity_projector, basis_family, scientifically_admissible)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, intent(in), optional :: n_fields
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    character(len=*), intent(in), optional :: basis_family
    logical, intent(out), optional :: scientifically_admissible
    real(kind=rp), allocatable :: velocity_basis(:, :), scalar_basis(:, :)
    integer, allocatable :: kept_indices(:)
    real(kind=rp) :: scalar_weight
    integer :: fields, old_modes, n
    character(len=16) :: family
    type(json_file) :: rom_parameters

    family = 'forward'
    if (present(basis_family)) family = trim(basis_family)
    fields = 3
    if (present(n_fields)) fields = n_fields
    if (fields /= 3 .and. fields /= 4) then
       call neko_error('ROM basis must contain three velocity fields or one scalar too')
    end if
    if (fields == 4) then
       n = simulation%fluid%u%dof%size()
       old_modes = n_modes
       if (size(basis,1) /= 4*n) call neko_error('coupled ROM basis has wrong row count')
       allocate(velocity_basis(3*n, old_modes), scalar_basis(n, old_modes))
       velocity_basis = basis(1:3*n,1:old_modes)
       scalar_basis = basis(3*n+1:4*n,1:old_modes)
       call rom_get_parameters(simulation, rom_parameters)
       call json_get_or_default(rom_parameters, 'scalar_metric_weight', &
            scalar_weight, 1.0_rp)
       if (scalar_weight <= 0.0_rp) call neko_error( &
            'ROM scalar_metric_weight must be positive')
       ! Restrict the scalar component before the coupled MGS step.  This is
       ! deliberately done on the isolated scalar columns so the velocity and
       ! scalar columns still have exactly the same mode ordering.
       call rom_restrict_scalar_basis(simulation, scalar_basis, old_modes)
       call rom_project_basis_velocity(simulation, velocity_basis, n_modes, &
            kept_indices, scalar_basis, scalar_weight, velocity_projector, family, &
            scientifically_admissible)
       if (n_modes < 1) call neko_error('coupled projection removed every ROM mode')
       deallocate(basis)
       allocate(basis(4*n,n_modes))
       basis(1:3*n,:) = velocity_basis(:,1:n_modes)
       basis(3*n+1:4*n,:) = scalar_basis(:,1:n_modes)
       deallocate(velocity_basis, scalar_basis)
       if (allocated(kept_indices)) deallocate(kept_indices)
       return
    end if
    call rom_project_basis_velocity(simulation, basis, n_modes, &
         velocity_projector = velocity_projector, basis_family = family, &
         scientifically_admissible = scientifically_admissible)
  end subroutine rom_project_basis_pressure

  !> Apply the velocity-only admissibility handoff used by the common basis.
  subroutine rom_project_basis_velocity(simulation, basis, n_modes, kept_indices, &
       scalar_basis, scalar_weight, velocity_projector, basis_family, &
       scientifically_admissible)
    type(simulation_t), intent(inout) :: simulation
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    integer, allocatable, intent(out), optional :: kept_indices(:)
    real(kind=rp), allocatable, intent(inout), optional :: scalar_basis(:, :)
    real(kind=rp), intent(in), optional :: scalar_weight
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    character(len=*), intent(in), optional :: basis_family
    logical, intent(out), optional :: scientifically_admissible
    real(kind=rp) :: pressure_abs_tol, pressure_rel_tol
    integer :: pressure_max_iter, projection_outer_iterations
    real(kind=rp) :: admissibility_tolerance
    logical :: strict_admissibility
    character(len=:), allocatable :: diagnostics_file
    character(len=16) :: family
    type(json_file) :: rom_parameters

    call rom_get_parameters(simulation, rom_parameters)
    family = 'forward'
    if (present(basis_family)) family = trim(basis_family)
    call json_get_or_default(rom_parameters, &
         'basis.projection.solver.absolute_tolerance', pressure_abs_tol, &
         1.0e-10_rp)
    call json_get_or_default(rom_parameters, &
         'basis.projection.solver.relative_tolerance', pressure_rel_tol, &
         0.0_rp)
    call json_get_or_default(rom_parameters, &
         'basis.projection.solver.max_iterations', pressure_max_iter, &
         simulation%fluid%ksp_prs%max_iter)
    call json_get_or_default(rom_parameters, &
         'basis.projection.solver.outer_iterations', projection_outer_iterations, 1)
    call json_get_or_default(rom_parameters, &
         'basis.projection.tolerance', admissibility_tolerance, 1.0e-8_rp)
    call json_get_or_default(rom_parameters, &
         'diagnostics.projection_file', diagnostics_file, &
         'rom_projection_diagnostics.csv')
    call rom_basis_family_filename(diagnostics_file, family)
    call rom_basis_diagnostics_path(simulation, diagnostics_file)
    call json_get_or_default(rom_parameters, 'basis.projection.strict', &
         strict_admissibility, .false.)
    if (pressure_abs_tol <= 0.0_rp .or. pressure_rel_tol < 0.0_rp .or. &
         pressure_max_iter < 1 .or. projection_outer_iterations < 1) then
       call neko_error('invalid ROM projection pressure-solver settings')
    end if
    select type (fluid => simulation%fluid)
    type is (fluid_pnpn_t)
       call project_rom_basis_pnpn(fluid, basis, n_modes, pressure_abs_tol, &
            pressure_rel_tol, pressure_max_iter, admissibility_tolerance, &
            projection_outer_iterations, diagnostics_file, strict_admissibility, &
            kept_indices, scalar_basis, scalar_weight, velocity_projector, family, &
            simulation%current_design_iteration, scientifically_admissible)
    class default
       call neko_error('ROM admissibility projection requires a Pn/Pn fluid')
    end select
  end subroutine rom_project_basis_velocity

  !> Apply one fixed-mesh Neko pressure/BC projection to a velocity column.
  !!
  !! This is the linear column operation used by the adaptive ROM candidate
  !! path.  Unlike rom_project_basis_velocity it does not orthonormalise,
  !! truncate, or branch on column rank.  The pressure solver settings are
  !! saved and restored; this routine never changes the production solver
  !! configuration permanently.  The returned value is the independently
  !! measured native weak-continuity residual after correction.
  subroutine rom_project_velocity_column(fluid, u, v, w, residual, &
       velocity_projector, linear_residual, iterations, converged, &
       true_relative_residual)
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(field_t), intent(inout) :: u, v, w
    real(kind=rp), intent(out) :: residual
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    real(kind=rp), intent(out), optional :: linear_residual
    integer, intent(out), optional :: iterations
    logical, intent(out), optional :: converged
    real(kind=rp), intent(out), optional :: true_relative_residual
    type(field_t), pointer :: p_zero, p_res, p_op, q_op, phi, phi_copy, f_x, f_y, f_z
    type(field_t), pointer :: grad_x, grad_y, grad_z, u_zero, v_zero, w_zero
    integer :: p_zero_i, p_res_i, p_op_i, q_op_i, phi_i, f_x_i, f_y_i, f_z_i
    integer :: grad_x_i, grad_y_i, grad_z_i, u_zero_i, v_zero_i, w_zero_i
    integer :: phi_copy_i
    integer :: n
    type(rom_projection_ax_t) :: projection_ax
    class(vector_bc_projector_t), pointer :: selected_projector
    type(ksp_monitor_t) :: ksp_result
    real(kind=rp) :: saved_abs_tol, saved_rel_tol
    real(kind=rp) :: rhs_norm
    integer :: saved_max_iter
    type(c_ptr) :: event

    n = fluid%u%dof%size()
    if (present(velocity_projector)) then
       selected_projector => velocity_projector
    else
       selected_projector => fluid%bcs_vel_projector
    end if
    residual = huge(0.0_rp)
    call neko_scratch_registry%request_field(p_zero, p_zero_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(p_res, p_res_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(p_op, p_op_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(q_op, q_op_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(phi, phi_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(phi_copy, phi_copy_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_x, f_x_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_y, f_y_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(f_z, f_z_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(grad_x, grad_x_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(grad_y, grad_y_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(grad_z, grad_z_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(u_zero, u_zero_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(v_zero, v_zero_i, fluid%dm_Xh, .true.)
    call neko_scratch_registry%request_field(w_zero, w_zero_i, fluid%dm_Xh, .true.)
    call field_rzero(u_zero); call field_rzero(v_zero); call field_rzero(w_zero)

    call rom_apply_velocity_bc(fluid, selected_projector, u, v, w, n)
    call field_col3(f_x, u, fluid%rho); call field_col3(f_y, v, fluid%rho)
    call field_col3(f_z, w, fluid%rho)
    call rom_col2_B(f_x, fluid, n); call rom_col2_B(f_y, fluid, n)
    call rom_col2_B(f_z, fluid, n)
    call field_rzero(p_zero); call field_rzero(phi)
    event = C_NULL_PTR
    if (NEKO_BCKND_DEVICE .eq. 1) event = glb_cmd_event
    call fluid%prs_res%compute(p_zero, p_res, u, v, w, u_zero, v_zero, w_zero, &
         f_x, f_y, f_z, fluid%c_Xh, fluid%gs_Xh, fluid%bc_prs_surface, &
         fluid%bc_sym_surface, fluid%Ax_prs, 0.0_rp, 1.0_rp, u_zero, &
         fluid%rho, event)
    if (.not. fluid%prs_dirichlet) call ortho(p_res%x, fluid%glb_n_points, n)
    call fluid%gs_Xh%op(p_res%x, n, GS_OP_ADD)
    call fluid%bcs_prs_projector%apply(p_res%x, n)

    saved_abs_tol = fluid%ksp_prs%abs_tol
    saved_rel_tol = fluid%ksp_prs%rel_tol
    saved_max_iter = fluid%ksp_prs%max_iter
    ! Keep the KSP right-hand side p_res separate from the operator's output
    ! scratch p_op.  The matrix-free Ax callback is allowed to overwrite its
    ! bound residual field; aliasing it with the KSP RHS corrupts GMRES's
    ! fixed right-hand side after the first application.
    call projection_ax%init(fluid, q_op, p_zero, p_op, grad_x, grad_y, grad_z, &
         f_x, f_y, f_z, u_zero, v_zero, w_zero, selected_projector, .true.)
    ! Solve the constrained Schur operator paired with the actual correction
    ! map.  Its mismatch with native Ax_prs is retained as an explicit
    ! scientific diagnostic; substituting Ax_prs would solve a different
    ! equation and does not enforce the constrained continuity residual.
    call fluid%pc_prs%update()
    ksp_result = fluid%ksp_prs%solve(projection_ax, phi, p_res%x, n, &
         fluid%c_Xh, fluid%bcs_prs_projector, fluid%gs_Xh, &
         niter=fluid%ksp_prs%max_iter)
    if (present(linear_residual)) linear_residual = ksp_result%res_final
    if (present(iterations)) iterations = ksp_result%iter
    if (present(converged)) converged = ksp_result%converged
    if (present(true_relative_residual)) then
       ! Independently reapply the constrained ROM Schur operator. This does
       ! not reuse the KSP monitor's recursively updated residual estimate.
       call field_copy(phi_copy, phi)
       call projection_ax%compute(phi%x, phi_copy%x, fluid%c_Xh, fluid%msh, fluid%Xh)
       call fluid%gs_Xh%op(phi%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(phi%x, n)
       call field_sub3(phi, phi, p_res, n)
       rhs_norm = sqrt(max(0.0_rp, rom_weighted_norm(p_res, fluid%c_Xh%mult, &
            fluid%c_Xh%mult_d, n)))
       true_relative_residual = sqrt(max(0.0_rp, rom_weighted_norm(phi, &
            fluid%c_Xh%mult, fluid%c_Xh%mult_d, n))) / &
            max(rhs_norm, tiny(1.0_rp))
       ! The potential is needed below for the velocity correction.
       call field_copy(phi, phi_copy)
    end if
    if (.not. fluid%prs_dirichlet) call ortho(phi%x, fluid%glb_n_points, n)
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call grad(grad_x%x_d, grad_y%x_d, grad_z%x_d, phi%x_d, fluid%c_Xh)
    else
       call grad(grad_x%x, grad_y%x, grad_z%x, phi%x, fluid%c_Xh)
    end if
    call rom_col2_B(grad_x, fluid, n); call rom_col2_B(grad_y, fluid, n)
    call rom_col2_B(grad_z, fluid, n)
    call fluid%gs_Xh%op(grad_x%x, grad_y%x, grad_z%x, n, GS_OP_ADD)
    call rom_col2_Binv(grad_x, fluid, n); call rom_col2_Binv(grad_y, fluid, n)
    call rom_col2_Binv(grad_z, fluid, n)
    call rom_apply_velocity_bc(fluid, selected_projector, grad_x, grad_y, &
         grad_z, n)
    call field_add2s2(u, grad_x, -1.0_rp, n)
    call field_add2s2(v, grad_y, -1.0_rp, n)
    call field_add2s2(w, grad_z, -1.0_rp, n)
    call rom_col2_B(u, fluid, n); call rom_col2_B(v, fluid, n)
    call rom_col2_B(w, fluid, n)
    call fluid%gs_Xh%op(u%x, v%x, w%x, n, GS_OP_ADD)
    call rom_col2_Binv(u, fluid, n); call rom_col2_Binv(v, fluid, n)
    call rom_col2_Binv(w, fluid, n)
    call rom_apply_velocity_bc(fluid, selected_projector, u, v, w, n)

    call field_col3(f_x, u, fluid%rho); call field_col3(f_y, v, fluid%rho)
    call field_col3(f_z, w, fluid%rho)
    call rom_col2_B(f_x, fluid, n); call rom_col2_B(f_y, fluid, n)
    call rom_col2_B(f_z, fluid, n)
    call field_rzero(p_zero)
    call fluid%prs_res%compute(p_zero, p_res, u, v, w, u_zero, v_zero, w_zero, &
         f_x, f_y, f_z, fluid%c_Xh, fluid%gs_Xh, fluid%bc_prs_surface, &
         fluid%bc_sym_surface, fluid%Ax_prs, 0.0_rp, 1.0_rp, u_zero, &
         fluid%rho, event)
    if (.not. fluid%prs_dirichlet) call ortho(p_res%x, fluid%glb_n_points, n)
    call fluid%gs_Xh%op(p_res%x, n, GS_OP_ADD)
    call fluid%bcs_prs_projector%apply(p_res%x, n)
    residual = sqrt(max(0.0_rp, rom_weighted_norm(p_res, fluid%c_Xh%mult, &
         fluid%c_Xh%mult_d, n)))
    fluid%ksp_prs%abs_tol = saved_abs_tol
    fluid%ksp_prs%rel_tol = saved_rel_tol
    fluid%ksp_prs%max_iter = saved_max_iter
    call projection_ax%free()
    call neko_scratch_registry%relinquish_field([p_zero_i, p_res_i, p_op_i, q_op_i, phi_i, phi_copy_i, &
         f_x_i, f_y_i, f_z_i, grad_x_i, grad_y_i, grad_z_i, u_zero_i, v_zero_i, &
         w_zero_i])
    nullify(p_zero, p_res, p_op, q_op, phi, phi_copy, f_x, f_y, f_z, grad_x, grad_y, grad_z)
    nullify(u_zero, v_zero, w_zero)
  end subroutine rom_project_velocity_column

  !> Apply the mass-adjoint of the ROM candidate projection to a velocity
  !! cotangent.
  !!
  !! The reduced objective contractions are represented in the SEM Euclidean
  !! coefficient storage, while the physical mode variation is the
  !! mass-orthogonal candidate projection.  For the exact projector
  !!
  !!   P^T = M_u P M_u^{-1},
  !!
  !! so the reverse operation is implemented with the same ROM-local
  !! projection after the inverse SEM mass and one final SEM mass.  This is
  !! deliberately separate from Neko's production pressure path.  The caller
  !! must use a projection solve tight enough for the requested Taylor gate;
  !! the returned residual is exposed so the adaptive path can fail closed.
  subroutine rom_project_velocity_cotangent(fluid, gx, gy, gz, residual, &
       velocity_projector, linear_residual, iterations, converged, &
       true_relative_residual)
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(field_t), intent(inout) :: gx, gy, gz
    real(kind=rp), intent(out) :: residual
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    real(kind=rp), intent(out), optional :: linear_residual
    integer, intent(out), optional :: iterations
    logical, intent(out), optional :: converged
    real(kind=rp), intent(out), optional :: true_relative_residual
    integer :: n

    n = fluid%u%dof%size()
    ! G is stored as an Euclidean cotangent.  Convert it to the input of the
    ! mass-adjoint projector, apply P, then return to Euclidean storage.
    call rom_col2_Binv(gx, fluid, n)
    call rom_col2_Binv(gy, fluid, n)
    call rom_col2_Binv(gz, fluid, n)
    if (present(velocity_projector)) then
       call rom_project_velocity_column(fluid, gx, gy, gz, residual, &
         velocity_projector, linear_residual, iterations, converged, &
         true_relative_residual)
    else
       call rom_project_velocity_column(fluid, gx, gy, gz, residual, &
            linear_residual=linear_residual, iterations=iterations, &
            converged=converged, true_relative_residual=true_relative_residual)
    end if
    call rom_col2_B(gx, fluid, n)
    call rom_col2_B(gy, fluid, n)
    call rom_col2_B(gz, fluid, n)
  end subroutine rom_project_velocity_cotangent

  !> Project a host-staged Pn/Pn basis using Neko's constrained Schur operator.
  subroutine project_rom_basis_pnpn(fluid, basis, n_modes, projection_abs_tol, &
       projection_rel_tol, projection_max_iter, admissibility_tolerance, &
       projection_outer_iterations, diagnostics_file, strict_admissibility, &
       kept_indices, scalar_basis, scalar_weight, velocity_projector, basis_family, &
       outer_iteration, scientifically_admissible)
    type(fluid_pnpn_t), intent(inout), target :: fluid
    real(kind=rp), allocatable, intent(inout) :: basis(:, :)
    integer, intent(inout) :: n_modes
    real(kind=rp), intent(in) :: projection_abs_tol, projection_rel_tol
    integer, intent(in) :: projection_max_iter
    real(kind=rp), intent(in) :: admissibility_tolerance
    integer, intent(in) :: projection_outer_iterations
    character(len=*), intent(in) :: diagnostics_file
    logical, intent(in) :: strict_admissibility
    integer, allocatable, intent(out), optional :: kept_indices(:)
    real(kind=rp), allocatable, intent(inout), optional :: scalar_basis(:, :)
    real(kind=rp), intent(in), optional :: scalar_weight
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    character(len=*), intent(in) :: basis_family
    integer, intent(in) :: outer_iteration
    logical, intent(out), optional :: scientifically_admissible
    type(rom_projection_scratch_t) :: scratch
    type(rom_projection_mode_diagnostics_t) :: mode_result
    type(rom_projection_ax_t) :: projection_ax
    real(kind=rp), allocatable :: projected(:, :), mass(:)
    real(kind=rp), allocatable :: divergence_before(:), divergence_bc_input(:), &
         divergence_after(:), bc_before(:), bc_after(:), mass_norm_before(:), &
         mass_norm_raw_after(:), mass_cross_before(:), mass_cross_raw_after(:), &
         weak_divergence_before(:), weak_divergence_after_bc_input(:), &
         pressure_rhs_norm(:), pressure_residual(:), pressure_relative(:), &
         native_pressure_residual(:), native_pressure_relative(:), &
         weak_divergence_after(:), &
         mass_norm_final(:), mass_cross_final(:)
    real(kind=rp), allocatable :: pressure_ksp_start(:), pressure_ksp_final(:)
    integer, allocatable :: pressure_iterations(:), final_mode_index(:)
    logical, allocatable :: pressure_converged(:)
    real(kind=rp) :: saved_abs_tol, saved_rel_tol
    integer :: saved_max_iter
    integer :: n, mode, accepted, kept, diagnostic_unit
    logical :: diagnostic_open, projection_failed, orthonormal
    integer :: gate_failed_modes
    character(len=512) :: pressure_log
    type(c_ptr) :: event
    real(kind=rp) :: coupled_scalar_weight

    if (n_modes < 1) call neko_error('ROM basis contains no modes')
    call rom_record_rank_stage(outer_iteration, basis_family, &
         'requested_block_rank', -1, 'unknown', -1, &
         'request_count_not_carried_by_state_recovery_header')
    call rom_record_rank_stage(outer_iteration, basis_family, 'received_rank', &
         n_modes, 'measured', 0, 'rank_read_from_state_recovery_header')
    n = fluid%u%dof%size()
    if (size(basis, 1) /= 3 * n .or. size(basis, 2) /= n_modes) then
       call neko_error('ROM basis shape is inconsistent with the velocity dof map')
    end if
    if (present(scalar_basis)) then
       if (.not. present(scalar_weight) .or. size(scalar_basis, 1) /= n .or. &
            size(scalar_basis, 2) /= n_modes) then
          call neko_error('coupled ROM scalar basis shape is inconsistent')
       end if
       coupled_scalar_weight = scalar_weight
       if (coupled_scalar_weight <= 0.0_rp) call neko_error( &
            'ROM scalar_metric_weight must be positive')
    end if

    call scratch%acquire(fluid)
    allocate(projected(3 * n, n_modes), mass(n))
    mass = reshape(fluid%c_Xh%B, [n])
    allocate(divergence_before(n_modes), divergence_bc_input(n_modes), &
         divergence_after(n_modes), bc_before(n_modes), bc_after(n_modes), &
         mass_norm_before(n_modes), mass_norm_raw_after(n_modes), &
         mass_cross_before(n_modes), mass_cross_raw_after(n_modes), &
         weak_divergence_before(n_modes), weak_divergence_after_bc_input(n_modes), &
         pressure_rhs_norm(n_modes), pressure_residual(n_modes), &
         pressure_relative(n_modes), native_pressure_residual(n_modes), &
         native_pressure_relative(n_modes), weak_divergence_after(n_modes), &
         mass_norm_final(n_modes), &
         mass_cross_final(n_modes), pressure_ksp_start(n_modes), &
         pressure_ksp_final(n_modes), pressure_iterations(n_modes), &
         pressure_converged(n_modes), final_mode_index(n_modes))
    divergence_before = 0.0_rp; divergence_bc_input = 0.0_rp
    divergence_after = 0.0_rp; bc_before = 0.0_rp; bc_after = 0.0_rp
    mass_norm_before = 0.0_rp; mass_norm_raw_after = 0.0_rp
    mass_cross_before = 0.0_rp; mass_cross_raw_after = 0.0_rp
    weak_divergence_before = 0.0_rp
    weak_divergence_after_bc_input = 0.0_rp
    pressure_rhs_norm = 0.0_rp; pressure_residual = 0.0_rp
    pressure_relative = 0.0_rp; native_pressure_residual = 0.0_rp
    native_pressure_relative = 0.0_rp; weak_divergence_after = 0.0_rp
    mass_norm_final = 0.0_rp
    mass_cross_final = 0.0_rp; pressure_ksp_start = 0.0_rp
    pressure_ksp_final = 0.0_rp; pressure_iterations = 0
    pressure_converged = .false.; final_mode_index = 0
    event = C_NULL_PTR
    if (NEKO_BCKND_DEVICE .eq. 1) event = glb_cmd_event
    diagnostic_open = .false.
    projection_failed = .false.
    if (pe_rank == 0) then
       open(newunit = diagnostic_unit, file = trim(diagnostics_file), &
            status = 'replace', action = 'write')
       write(diagnostic_unit, '(A)') &
            'mode,divergence_before,divergence_after_bc_input,' // &
            'divergence_after,bc_residual_before,bc_residual_after,' // &
            'mass_norm_before,mass_norm_raw_after,mass_cross_before,' // &
            'mass_cross_raw_after,' // &
            'weak_divergence_before,weak_divergence_after_bc_input,' // &
            'pressure_rhs_norm,' // &
            'constrained_schur_residual,constrained_schur_relative,' // &
            'native_pressure_poisson_residual,' // &
            'native_pressure_poisson_relative,pressure_ksp_start,' // &
            'pressure_ksp_final,weak_divergence_after,pressure_iterations,' // &
            'pressure_converged,' // &
            'mass_norm_final,mass_cross_final,final_mode_index'
       diagnostic_open = .true.
    end if

    saved_abs_tol = fluid%ksp_prs%abs_tol
    saved_rel_tol = fluid%ksp_prs%rel_tol
    saved_max_iter = fluid%ksp_prs%max_iter
    ! These are ROM-projection settings, not production time-step settings.
    ! Restore the production values immediately after this basis handoff.
    fluid%ksp_prs%abs_tol = projection_abs_tol
    fluid%ksp_prs%rel_tol = projection_rel_tol
    fluid%ksp_prs%max_iter = projection_max_iter
    call projection_ax%init(fluid, scratch%q_op, scratch%p_work, scratch%p_op, scratch%grad_x, scratch%grad_y, scratch%grad_z, &
         scratch%f_x, scratch%f_y, scratch%f_z, scratch%u_zero, scratch%v_zero, scratch%w_zero, velocity_projector)

    do mode = 1, n_modes
       call rom_project_basis_mode(fluid, scratch, projection_ax, &
            velocity_projector, event, n, mode, projection_outer_iterations, &
            basis, projected, mass, mode_result)
       divergence_before(mode) = mode_result%divergence_before
       divergence_bc_input(mode) = mode_result%divergence_bc_input
       divergence_after(mode) = mode_result%divergence_after
       bc_before(mode) = mode_result%bc_before
       bc_after(mode) = mode_result%bc_after
       mass_norm_before(mode) = mode_result%mass_norm_before
       mass_norm_raw_after(mode) = mode_result%mass_norm_raw_after
       mass_cross_before(mode) = mode_result%mass_cross_before
       mass_cross_raw_after(mode) = mode_result%mass_cross_raw_after
       weak_divergence_before(mode) = mode_result%weak_divergence_before
       weak_divergence_after_bc_input(mode) = mode_result%weak_divergence_after_bc_input
       pressure_rhs_norm(mode) = mode_result%pressure_rhs_norm
       pressure_residual(mode) = mode_result%pressure_residual
       pressure_relative(mode) = mode_result%pressure_relative
       native_pressure_residual(mode) = mode_result%native_pressure_residual
       native_pressure_relative(mode) = mode_result%native_pressure_relative
       weak_divergence_after(mode) = mode_result%weak_divergence_after
       pressure_ksp_start(mode) = mode_result%pressure_ksp_start
       pressure_ksp_final(mode) = mode_result%pressure_ksp_final
       pressure_iterations(mode) = mode_result%pressure_iterations
       pressure_converged(mode) = mode_result%pressure_converged

       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': div(raw,bc,after)=', &
            divergence_before(mode), ',', divergence_bc_input(mode), ',', &
            divergence_after(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': pressure_solution/correction=', &
            mode_result%pressure_solution_norm, ',', mode_result%correction_norm
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': div(grad_phi)/Ax_consistency=', &
            mode_result%gradient_divergence_norm, ',', mode_result%operator_consistency_norm
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4)') &
            'ROM projection mode ', mode, ': pressure_operator_norm=', &
            mode_result%pressure_operator_norm
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': mass_norm(raw/projected)=', &
            mass_norm_before(mode), ',', mass_norm_raw_after(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4)') &
            'ROM projection mode ', mode, ': weak_divergence_after=', &
            weak_divergence_after(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': weak_divergence(raw,bc_input)=', &
            weak_divergence_before(mode), ',', weak_divergence_after_bc_input(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4)') &
            'ROM projection mode ', mode, ': div(before_final_BC)=', &
            mode_result%divergence_before_final_bc
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4)') &
            'ROM projection mode ', mode, ': div(opposite_sign)=', mode_result%divergence_plus
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': BC(before,after)=', &
            bc_before(mode), ',', bc_after(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': pressure(rhs,res,rel)=', &
            pressure_rhs_norm(mode), ',', pressure_residual(mode), ',', &
            pressure_relative(mode)
       call neko_log%message(trim(pressure_log))
       write(pressure_log, '(A,I0,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': native_pressure(res,rel)=', &
            native_pressure_residual(mode), ',', native_pressure_relative(mode)
       call neko_log%message(trim(pressure_log))
       ! Flush the per-mode evidence before any fail-closed error.  The final
       ! mass-orthogonalisation fields are intentionally zero on this path;
       ! raw norm/cross/BC/divergence and both pressure residuals remain valid.
       if (diagnostic_open) then
          write(diagnostic_unit, &
               '(I0,19(",",ES24.16),",",I0,",",L1,2(",",ES24.16),",",I0)') &
               mode, divergence_before(mode), divergence_bc_input(mode), &
               divergence_after(mode), bc_before(mode), bc_after(mode), &
               mass_norm_before(mode), mass_norm_raw_after(mode), &
               mass_cross_before(mode), mass_cross_raw_after(mode), &
               weak_divergence_before(mode), weak_divergence_after_bc_input(mode), &
               pressure_rhs_norm(mode), pressure_residual(mode), &
               pressure_relative(mode), native_pressure_residual(mode), &
               native_pressure_relative(mode), pressure_ksp_start(mode), &
               pressure_ksp_final(mode), weak_divergence_after(mode), &
               pressure_iterations(mode), pressure_converged(mode), &
               mass_norm_final(mode), mass_cross_final(mode), &
               final_mode_index(mode)
          flush(diagnostic_unit)
       end if
       if (.not. pressure_converged(mode)) then
          projection_failed = .true.
       end if
       if (weak_divergence_after(mode) > admissibility_tolerance .or. &
            bc_after(mode) > admissibility_tolerance) then
          projection_failed = .true.
       end if
    end do

    call rom_projection_admissibility_report(outer_iteration, basis_family, &
         n_modes, pressure_converged, weak_divergence_after, bc_after, &
         admissibility_tolerance, projection_failed, gate_failed_modes)

    if (projection_failed) then
       if (present(scientifically_admissible)) scientifically_admissible = .false.
       if (diagnostic_open) then
          flush(diagnostic_unit)
          close(diagnostic_unit)
       end if
       fluid%ksp_prs%abs_tol = saved_abs_tol
       fluid%ksp_prs%rel_tol = saved_rel_tol
       fluid%ksp_prs%max_iter = saved_max_iter
       call scratch%relinquish()
       if (strict_admissibility) then
          call rom_record_rank_stage(outer_iteration, basis_family, &
               'post_linear_dependence_rank', -1, 'not_reached', -1, &
               'strict_admissibility_gate_aborted_before_orthogonalization')
          call rom_record_rank_stage(outer_iteration, basis_family, &
               'final_retained_rank', -1, 'not_reached', -1, &
               'strict_admissibility_gate_aborted_before_orthogonalization')
          deallocate(projected, mass, divergence_before, divergence_bc_input, &
               divergence_after, bc_before, bc_after, mass_norm_before, &
               mass_norm_raw_after, mass_cross_before, mass_cross_raw_after, &
               weak_divergence_before, weak_divergence_after_bc_input, &
               pressure_rhs_norm, pressure_residual, pressure_relative, &
               native_pressure_residual, native_pressure_relative, &
               weak_divergence_after, mass_norm_final, mass_cross_final, &
               pressure_ksp_start, pressure_ksp_final, pressure_iterations, &
               pressure_converged, final_mode_index)
          call neko_error('ROM admissibility projection failed; see per-mode diagnostics')
       else
          ! The engineering path is deliberately not a scientific admission:
          ! a failed pressure/BC gate remains visible in the warning and CSV.
          ! It must nevertheless remove collapsed columns before the coupled
          ! ROM mass is assembled.  Keeping a zero projected column produces
          ! a singular reduced system and hides the actual gate failure behind
          ! an unrelated linear-algebra error.  Strict mode never reaches this
          ! fallback.
          if (present(scalar_basis)) then
             call rom_orthonormalize_projected_coupled_device(projected, scalar_basis, &
                  n, n_modes, mass, coupled_scalar_weight, admissibility_tolerance, &
                  accepted, final_mode_index, mass_norm_final, mass_cross_final, orthonormal)
          else
             call rom_orthonormalize_projected_device(projected, n, n_modes, mass, &
                  admissibility_tolerance, accepted, final_mode_index, mass_norm_final, &
                  mass_cross_final, orthonormal)
          end if
          call rom_record_rank_stage(outer_iteration, basis_family, &
               'post_linear_dependence_rank', accepted, 'measured', &
               n_modes - accepted, &
               'rejected_modes_have_two_pass_mgs_residual_norm_below_threshold')
          if (.not. orthonormal .or. accepted < 1) then
             call rom_record_rank_stage(outer_iteration, basis_family, &
                  'final_retained_rank', -1, 'not_reached', -1, &
                  'engineering_fallback_orthonormalization_gate_failed')
             deallocate(projected, mass, divergence_before, divergence_bc_input, &
                  divergence_after, bc_before, bc_after, mass_norm_before, &
                  mass_norm_raw_after, mass_cross_before, mass_cross_raw_after, &
                  weak_divergence_before, weak_divergence_after_bc_input, &
                  pressure_rhs_norm, pressure_residual, pressure_relative, &
                  native_pressure_residual, native_pressure_relative, &
                  weak_divergence_after, mass_norm_final, mass_cross_final, &
                  pressure_ksp_start, pressure_ksp_final, pressure_iterations, &
                  pressure_converged, final_mode_index)
             call neko_error('ROM engineering fallback removed every projected mode')
          end if
          basis = projected(:, 1:accepted)
          n_modes = accepted
          call rom_record_rank_stage(outer_iteration, basis_family, &
               'final_retained_rank', n_modes, 'measured', 0, &
               'engineering_fallback_retains_mgs_modes_despite_admissibility_gate_failure')
          if (present(kept_indices)) then
             allocate(kept_indices(accepted))
             kept = 0
             do mode = 1, size(final_mode_index)
                if (final_mode_index(mode) > 0) then
                   kept = kept + 1
                   kept_indices(kept) = mode
                end if
             end do
          end if
          call neko_log%warning('ROM admissibility projection did not meet its '&
               //'scientific gate; continuing with the homogeneous-BC basis '&
               //'for engineering experimentation. The ROM is not validated; '&
               //'see ' // trim(diagnostics_file))
       end if
       deallocate(projected, mass, divergence_before, divergence_bc_input, &
            divergence_after, bc_before, bc_after, mass_norm_before, &
            mass_norm_raw_after, mass_cross_before, mass_cross_raw_after, &
            weak_divergence_before, weak_divergence_after_bc_input, &
            pressure_rhs_norm, pressure_residual, pressure_relative, &
            native_pressure_residual, native_pressure_relative, &
            weak_divergence_after, mass_norm_final, mass_cross_final, &
            pressure_ksp_start, pressure_ksp_final, pressure_iterations, &
            pressure_converged, final_mode_index)
       return
    end if

    if (present(scientifically_admissible)) scientifically_admissible = .true.

    ! Pressure projection changes the metric, and can make nearly dependent
    ! enrichment columns collapse.  Rebuild the common basis using the same
    ! global SEM mass as the reference POD combination. The implementation is
    ! in an independent ROM module so this numerical gate is testable without
    ! constructing a simulation object.
    if (present(scalar_basis)) then
       call rom_orthonormalize_projected_coupled_device(projected, scalar_basis, n, &
            n_modes, mass, coupled_scalar_weight, admissibility_tolerance, accepted, &
            final_mode_index, mass_norm_final, mass_cross_final, orthonormal)
    else
       call rom_orthonormalize_projected_device(projected, n, n_modes, mass, &
            admissibility_tolerance, accepted, final_mode_index, mass_norm_final, &
            mass_cross_final, orthonormal)
    end if
    call rom_record_rank_stage(outer_iteration, basis_family, &
         'post_linear_dependence_rank', accepted, 'measured', n_modes - accepted, &
         'rejected_modes_have_two_pass_mgs_residual_norm_below_threshold')
    if (.not. orthonormal) then
       call rom_record_rank_stage(outer_iteration, basis_family, &
            'final_retained_rank', -1, 'not_reached', -1, &
            'mass_orthonormality_gate_failed_after_mgs')
       call neko_error('ROM projected basis is not mass-orthonormal; '&
            //'gather-scatter normalisation or reorthogonalisation failed')
    end if
    if (accepted /= n_modes) then
       basis = projected(:, 1:accepted)
    else
       basis = projected
    end if
    n_modes = accepted
    call rom_record_rank_stage(outer_iteration, basis_family, &
         'final_retained_rank', n_modes, 'measured', 0, &
         'final_rank_is_post_two_pass_mass_orthonormalization')
    if (present(kept_indices)) then
       allocate(kept_indices(accepted))
       kept = 0
       do mode = 1, size(final_mode_index)
          if (final_mode_index(mode) > 0) then
             kept = kept + 1
             kept_indices(kept) = mode
          end if
       end do
    end if

    if (diagnostic_open) then
       do mode = 1, size(divergence_before)
          write(diagnostic_unit, '(I0,19(",",ES24.16),",",I0,",",L1,2(",",ES24.16),",",I0)') &
               mode, divergence_before(mode), divergence_bc_input(mode), &
               divergence_after(mode), bc_before(mode), bc_after(mode), &
               mass_norm_before(mode), mass_norm_raw_after(mode), &
               mass_cross_before(mode), mass_cross_raw_after(mode), &
               weak_divergence_before(mode), weak_divergence_after_bc_input(mode), &
               pressure_rhs_norm(mode), pressure_residual(mode), &
               pressure_relative(mode), native_pressure_residual(mode), &
               native_pressure_relative(mode), pressure_ksp_start(mode), &
               pressure_ksp_final(mode), weak_divergence_after(mode), &
               pressure_iterations(mode), &
               pressure_converged(mode), mass_norm_final(mode), &
               mass_cross_final(mode), final_mode_index(mode)
       end do
       flush(diagnostic_unit)
       close(diagnostic_unit)
    end if

    fluid%ksp_prs%abs_tol = saved_abs_tol
    fluid%ksp_prs%rel_tol = saved_rel_tol
    fluid%ksp_prs%max_iter = saved_max_iter

    call scratch%relinquish()
    deallocate(projected, mass, divergence_before, divergence_bc_input, &
         divergence_after, bc_before, bc_after, mass_norm_before, &
         mass_norm_raw_after, mass_cross_before, mass_cross_raw_after, &
         weak_divergence_before, weak_divergence_after_bc_input, &
         pressure_rhs_norm, pressure_residual, pressure_relative, &
         native_pressure_residual, native_pressure_relative, &
         weak_divergence_after, mass_norm_final, mass_cross_final, &
         pressure_ksp_start, &
         pressure_ksp_final, pressure_iterations, &
         pressure_converged, final_mode_index)
  end subroutine project_rom_basis_pnpn

  !> Apply continuity projection and collect one column's admissibility metrics.
  subroutine rom_project_basis_mode(fluid, scratch, projection_ax, velocity_projector, &
       event, n, mode, projection_outer_iterations, basis, projected, mass, mode_result)
    type(fluid_pnpn_t), intent(inout), target :: fluid
    type(rom_projection_scratch_t), intent(inout) :: scratch
    type(rom_projection_ax_t), intent(inout) :: projection_ax
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    type(c_ptr), intent(inout) :: event
    integer, intent(in) :: n, mode, projection_outer_iterations
    real(kind=rp), intent(inout) :: basis(:, :), projected(:, :)
    real(kind=rp), intent(in) :: mass(:)
    type(rom_projection_mode_diagnostics_t), intent(out) :: mode_result
    type(ksp_monitor_t) :: ksp_result
    real(kind=rp) :: mass_dot
    integer :: previous, projection_pass
    character(len=512) :: pressure_log

       scratch%u_work%x = reshape(basis(1:n, mode), shape(scratch%u_work%x))
       scratch%v_work%x = reshape(basis(n + 1:2 * n, mode), shape(scratch%v_work%x))
       scratch%w_work%x = reshape(basis(2 * n + 1:3 * n, mode), shape(scratch%w_work%x))
       if (NEKO_BCKND_DEVICE .eq. 1) then
          ! Basis staging is the explicit host/device boundary. All
          ! subsequent gather, projection and residual work remains on device.
          call scratch%u_work%copy_from(HOST_TO_DEVICE, sync = .true.)
          call scratch%v_work%copy_from(HOST_TO_DEVICE, sync = .true.)
          call scratch%w_work%copy_from(HOST_TO_DEVICE, sync = .true.)
       end if

       ! fld files contain element-local nodal values.  Resolve shared GLL
       ! nodes with Neko's mass-weighted nodal average,
       ! u_c = Binv*GS(B*u), before using any weak operator. The input values
       ! are pointwise, not mass-weighted, so B is applied first.
       ! Without this gather/average step, inter-element jumps enter the
       ! pressure RHS as artificial surface divergence even when the
       ! elementwise strong divergence is small.
       call rom_col2_B(scratch%u_work, fluid, n)
       call rom_col2_B(scratch%v_work, fluid, n)
       call rom_col2_B(scratch%w_work, fluid, n)
       call fluid%gs_Xh%op(scratch%u_work%x, scratch%v_work%x, scratch%w_work%x, n, GS_OP_ADD)
       call rom_col2_Binv(scratch%u_work, fluid, n)
       call rom_col2_Binv(scratch%v_work, fluid, n)
       call rom_col2_Binv(scratch%w_work, fluid, n)
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call scratch%u_work%copy_from(DEVICE_TO_HOST, sync = .true.)
          call scratch%v_work%copy_from(DEVICE_TO_HOST, sync = .true.)
          call scratch%w_work%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if
       basis(1:n, mode) = reshape(scratch%u_work%x, [n])
       basis(n + 1:2 * n, mode) = reshape(scratch%v_work%x, [n])
       basis(2 * n + 1:3 * n, mode) = reshape(scratch%w_work%x, [n])

       mode_result%mass_norm_before = sqrt(max(0.0_rp, &
            rom_mass_dot(basis(:, mode), basis(:, mode), mass, n)))
       do previous = 1, mode - 1
          mass_dot = abs(rom_mass_dot(basis(:, mode), basis(:, previous), &
               mass, n))
          mode_result%mass_cross_before = max(mode_result%mass_cross_before, mass_dot)
       end do
       call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
            n, mode_result%divergence_before)
       call rom_bc_residual_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%bc_u, scratch%bc_v, &
            scratch%bc_w, n, mode_result%bc_before, velocity_projector)

       ! Preserve the assembled weak continuity norm of the incoming column
       ! before imposing the homogeneous forward velocity restriction.
       ! This is distinct from the pointwise SEM strong divergence below.
       call field_col3(scratch%f_x, scratch%u_work, fluid%rho)
       call field_col3(scratch%f_y, scratch%v_work, fluid%rho)
       call field_col3(scratch%f_z, scratch%w_work, fluid%rho)
       call rom_col2_B(scratch%f_x, fluid, n)
       call rom_col2_B(scratch%f_y, fluid, n)
       call rom_col2_B(scratch%f_z, fluid, n)
       call field_rzero(scratch%p_work)
       call fluid%prs_res%compute(scratch%p_work, scratch%p_rhs, scratch%u_work, scratch%v_work, scratch%w_work, &
            scratch%u_zero, scratch%v_zero, scratch%w_zero, scratch%f_x, scratch%f_y, scratch%f_z, fluid%c_Xh, fluid%gs_Xh, &
            fluid%bc_prs_surface, fluid%bc_sym_surface, fluid%Ax_prs, &
            0.0_rp, 1.0_rp, scratch%u_zero, fluid%rho, event)
       if (.not. fluid%prs_dirichlet) then
          call ortho(scratch%p_rhs%x, fluid%glb_n_points, n)
       end if
       call fluid%gs_Xh%op(scratch%p_rhs%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_rhs%x, n)
       mode_result%weak_divergence_before = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_rhs, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))

       ! Restrict the incoming column to the homogeneous forward velocity
       ! space before forming the pressure RHS. This uses Neko's resolved
       ! projector; it is not a boundary-node approximation.
       call rom_apply_velocity_bc(fluid, velocity_projector, scratch%u_work, scratch%v_work, &
            scratch%w_work, n)
       ! Keep the engineering fallback in the same homogeneous velocity space
       ! as the strict projected path.  The basis is deliberately not marked
       ! admissible here: the per-mode diagnostics remain the scientific gate.
       basis(1:n, mode) = reshape(scratch%u_work%x, [n])
       basis(n + 1:2 * n, mode) = reshape(scratch%v_work%x, [n])
       basis(2 * n + 1:3 * n, mode) = reshape(scratch%w_work%x, [n])
       call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
            n, mode_result%divergence_bc_input)

       ! The pressure residual computes the SEM weak divergence of the
       ! mass-weighted force f/rho.  The outer loop below is a projection
       ! iteration, not an increase of the pressure Krylov iteration limit.
       do projection_pass = 1, projection_outer_iterations
          call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
               n, mode_result%divergence_after)

       ! The pressure residual computes Neko's assembled weak continuity
       ! vector C(u).  Its production callers provide f with the quadrature
       ! mass already applied.  Therefore use f = rho*B*u here; passing
       ! pointwise rho*u would apply Binv a second time and create an
       ! artificial O(Binv) pressure correction.
       call field_col3(scratch%f_x, scratch%u_work, fluid%rho)
       call field_col3(scratch%f_y, scratch%v_work, fluid%rho)
       call field_col3(scratch%f_z, scratch%w_work, fluid%rho)
       call rom_col2_B(scratch%f_x, fluid, n)
       call rom_col2_B(scratch%f_y, fluid, n)
       call rom_col2_B(scratch%f_z, fluid, n)
       call field_rzero(scratch%p_work)
       call field_rzero(scratch%phi)
       call fluid%prs_res%compute(scratch%p_work, scratch%p_rhs, scratch%u_work, scratch%v_work, scratch%w_work, &
            scratch%u_zero, scratch%v_zero, scratch%w_zero, scratch%f_x, scratch%f_y, scratch%f_z, fluid%c_Xh, fluid%gs_Xh, &
            fluid%bc_prs_surface, fluid%bc_sym_surface, fluid%Ax_prs, &
            0.0_rp, 1.0_rp, scratch%u_zero, fluid%rho, event)
       ! Keep the native assembled weak continuity residual.  For the Neko
       ! Pn/Pn pair, C(grad_h(phi)) = A_prs(phi) (up to the pressure
       ! boundary restriction), where grad_h is the collocated strong SEM
       ! gradient used by the pressure Schur complement.  Do not replace C
       ! with a separately constructed B*divergence vector.
       if (.not. fluid%prs_dirichlet) then
          call ortho(scratch%p_rhs%x, fluid%glb_n_points, n)
       end if
       call fluid%gs_Xh%op(scratch%p_rhs%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_rhs%x, n)
       mode_result%weak_divergence_after_bc_input = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_rhs, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       mode_result%pressure_rhs_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_rhs, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       call fluid%pc_prs%update()
       ksp_result = fluid%ksp_prs%solve(projection_ax, scratch%phi, scratch%p_rhs%x, n, &
            fluid%c_Xh, fluid%bcs_prs_projector, fluid%gs_Xh, &
            niter = fluid%ksp_prs%max_iter)
       mode_result%pressure_iterations = ksp_result%iter
       mode_result%pressure_converged = ksp_result%converged
       mode_result%pressure_ksp_start = ksp_result%res_start
       mode_result%pressure_ksp_final = ksp_result%res_final

       if (.not. fluid%prs_dirichlet) then
          call ortho(scratch%phi%x, fluid%glb_n_points, n)
       end if

       ! Measure the constrained Schur-complement residual independently of
       ! Krylov's volume-normalised monitor.  This is the actual pressure
       ! projection equation solved by this ROM path.
       call projection_ax%compute(scratch%p_op%x, scratch%phi%x, fluid%c_Xh, fluid%msh, &
            fluid%Xh)
       call fluid%gs_Xh%op(scratch%p_op%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_op%x, n)
       call field_add2s2(scratch%p_op, scratch%p_rhs, -1.0_rp)
       call fluid%bcs_prs_projector%apply(scratch%p_op%x, n)
       mode_result%pressure_residual = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_op, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       mode_result%pressure_relative = mode_result%pressure_residual / &
            max(mode_result%pressure_rhs_norm, tiny(1.0_rp))

       ! Also report the residual of Neko's unmodified pressure Poisson
       ! operator.  A mismatch here is expected when the essential velocity
       ! restriction changes the Schur complement; it must not be confused
       ! with the residual of the constrained ROM projection equation.
       call fluid%Ax_prs%compute(scratch%p_work%x, scratch%phi%x, fluid%c_Xh, fluid%msh, &
            fluid%Xh)
       call fluid%gs_Xh%op(scratch%p_work%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_work%x, n)
       call field_add2s2(scratch%p_rhs, scratch%p_work, -1.0_rp)
       call fluid%bcs_prs_projector%apply(scratch%p_rhs%x, n)
       mode_result%native_pressure_residual = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_rhs, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       mode_result%native_pressure_relative = mode_result%native_pressure_residual / &
            max(mode_result%pressure_rhs_norm, tiny(1.0_rp))
       mode_result%pressure_solution_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%phi, fluid%c_Xh%B, fluid%c_Xh%B_d, n)))
       call fluid%Ax_prs%compute(scratch%p_work%x, scratch%phi%x, fluid%c_Xh, fluid%msh, &
            fluid%Xh)
       call fluid%gs_Xh%op(scratch%p_work%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_work%x, n)

       ! Form the same restricted strong SEM gradient used by the constrained
       ! Schur complement.  The gradient is pointwise, not mass-weighted, so
       ! use Neko's mass-weighted nodal average, Binv*GS(B*grad(phi)), before
       ! applying the native homogeneous velocity restriction.  This is the
       ! correction operator whose algebra is tested independently, not an
       ! unrelated Laplacian.
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call grad(scratch%grad_x%x_d, scratch%grad_y%x_d, scratch%grad_z%x_d, scratch%phi%x_d, fluid%c_Xh)
       else
          call grad(scratch%grad_x%x, scratch%grad_y%x, scratch%grad_z%x, scratch%phi%x, fluid%c_Xh)
       end if
       call rom_col2_B(scratch%grad_x, fluid, n)
       call rom_col2_B(scratch%grad_y, fluid, n)
       call rom_col2_B(scratch%grad_z, fluid, n)
       call fluid%gs_Xh%op(scratch%grad_x%x, scratch%grad_y%x, scratch%grad_z%x, n, GS_OP_ADD)
       call rom_col2_Binv(scratch%grad_x, fluid, n)
       call rom_col2_Binv(scratch%grad_y, fluid, n)
       call rom_col2_Binv(scratch%grad_z, fluid, n)
       call rom_apply_velocity_bc(fluid, velocity_projector, scratch%grad_x, scratch%grad_y, &
            scratch%grad_z, n)
       call div(scratch%divergence%x, scratch%grad_x%x, scratch%grad_y%x, scratch%grad_z%x, fluid%c_Xh)
       mode_result%gradient_divergence_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%divergence, fluid%c_Xh%B, fluid%c_Xh%B_d, n)))
       ! Compare the constrained Schur operator with Neko's unmodified
       ! pressure Poisson operator.  The manufactured diagnostic proves the
       ! latter on compatible fields; this quantity records the boundary /
       ! gather-scatter difference for each adjoint mode.
       mode_result%pressure_operator_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_work, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       call projection_ax%compute(scratch%p_op%x, scratch%phi%x, fluid%c_Xh, fluid%msh, &
            fluid%Xh)
       call fluid%gs_Xh%op(scratch%p_op%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_op%x, n)
       call field_add2s2(scratch%p_op, scratch%p_work, -1.0_rp)
       call fluid%bcs_prs_projector%apply(scratch%p_op%x, n)
       mode_result%operator_consistency_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_op, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))
       mode_result%correction_norm = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%grad_x, fluid%c_Xh%B, fluid%c_Xh%B_d, n) + &
            rom_weighted_norm(scratch%grad_y, fluid%c_Xh%B, fluid%c_Xh%B_d, n) + &
            rom_weighted_norm(scratch%grad_z, fluid%c_Xh%B, fluid%c_Xh%B_d, n)))
       call field_add2s2(scratch%u_work, scratch%grad_x, -1.0_rp)
       call field_add2s2(scratch%v_work, scratch%grad_y, -1.0_rp)
       call field_add2s2(scratch%w_work, scratch%grad_z, -1.0_rp)
       ! A strong elementwise gradient is not single-valued at shared GLL
       ! nodes.  The corrected velocity is pointwise after subtraction, so
       ! resolve it back into Neko's continuous nodal space with the same
       ! mass-weighted average, Binv*GS(B*u), before measuring its divergence
       ! or applying BCs.
       call rom_col2_B(scratch%u_work, fluid, n)
       call rom_col2_B(scratch%v_work, fluid, n)
       call rom_col2_B(scratch%w_work, fluid, n)
       call fluid%gs_Xh%op(scratch%u_work%x, scratch%v_work%x, scratch%w_work%x, n, GS_OP_ADD)
       call rom_col2_Binv(scratch%u_work, fluid, n)
       call rom_col2_Binv(scratch%v_work, fluid, n)
       call rom_col2_Binv(scratch%w_work, fluid, n)
       call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
            n, mode_result%divergence_before_final_bc)
       call rom_apply_velocity_bc(fluid, velocity_projector, scratch%u_work, scratch%v_work, &
            scratch%w_work, n)

       call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
            n, mode_result%divergence_after)

       ! Independently evaluate Neko's weak discrete divergence after the
       ! correction.  This is not the Krylov residual from the solved system:
       ! it rebuilds the pressure RHS from the corrected velocity and reports
       ! the operator's actual divergence in its native mass metric.
       call field_col3(scratch%f_x, scratch%u_work, fluid%rho)
       call field_col3(scratch%f_y, scratch%v_work, fluid%rho)
       call field_col3(scratch%f_z, scratch%w_work, fluid%rho)
       call rom_col2_B(scratch%f_x, fluid, n)
       call rom_col2_B(scratch%f_y, fluid, n)
       call rom_col2_B(scratch%f_z, fluid, n)
       call field_rzero(scratch%p_work)
       call fluid%prs_res%compute(scratch%p_work, scratch%p_rhs, scratch%u_work, scratch%v_work, scratch%w_work, &
            scratch%u_zero, scratch%v_zero, scratch%w_zero, scratch%f_x, scratch%f_y, scratch%f_z, fluid%c_Xh, fluid%gs_Xh, &
            fluid%bc_prs_surface, fluid%bc_sym_surface, fluid%Ax_prs, &
            0.0_rp, 1.0_rp, scratch%u_zero, fluid%rho, event)
       if (.not. fluid%prs_dirichlet) then
          call ortho(scratch%p_rhs%x, fluid%glb_n_points, n)
       end if
       call fluid%gs_Xh%op(scratch%p_rhs%x, n, GS_OP_ADD)
       call fluid%bcs_prs_projector%apply(scratch%p_rhs%x, n)
       mode_result%weak_divergence_after = sqrt(max(0.0_rp, &
            rom_weighted_norm(scratch%p_rhs, fluid%c_Xh%mult, fluid%c_Xh%mult_d, n)))

       ! Keep the opposite sign as a diagnostic while the discrete operator
       ! pairing is being verified.  Restore the selected correction before
       ! proceeding; this is not an adaptive tolerance or iteration change.
       call field_add2s2(scratch%u_work, scratch%grad_x, 2.0_rp)
       call field_add2s2(scratch%v_work, scratch%grad_y, 2.0_rp)
       call field_add2s2(scratch%w_work, scratch%grad_z, 2.0_rp)
       call rom_apply_velocity_bc(fluid, velocity_projector, scratch%u_work, scratch%v_work, &
            scratch%w_work, n)
       call rom_divergence_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%divergence, &
            n, mode_result%divergence_plus)
       call field_add2s2(scratch%u_work, scratch%grad_x, -2.0_rp)
       call field_add2s2(scratch%v_work, scratch%grad_y, -2.0_rp)
       call field_add2s2(scratch%w_work, scratch%grad_z, -2.0_rp)
       call rom_apply_velocity_bc(fluid, velocity_projector, scratch%u_work, scratch%v_work, &
            scratch%w_work, n)
       call rom_bc_residual_norm(fluid, scratch%u_work, scratch%v_work, scratch%w_work, scratch%bc_u, scratch%bc_v, &
            scratch%bc_w, n, mode_result%bc_after, velocity_projector)
       write(pressure_log, '(A,I0,A,I0,A,ES12.4,A,ES12.4,A,ES12.4)') &
            'ROM projection mode ', mode, ': pass ', projection_pass, &
            ': divergence,pressure_residual,pressure_relative=', &
            mode_result%divergence_after, ',', mode_result%pressure_residual, ',', &
            mode_result%pressure_relative
       call neko_log%message(trim(pressure_log))

       end do

       if (NEKO_BCKND_DEVICE .eq. 1) then
          ! Returning the projected basis to its host staging array is a
          ! deliberate host/device boundary.
          call scratch%u_work%copy_from(DEVICE_TO_HOST, sync = .true.)
          call scratch%v_work%copy_from(DEVICE_TO_HOST, sync = .true.)
          call scratch%w_work%copy_from(DEVICE_TO_HOST, sync = .true.)
       end if
       projected(1:n, mode) = reshape(scratch%u_work%x, [n])
       projected(n + 1:2 * n, mode) = reshape(scratch%v_work%x, [n])
       projected(2 * n + 1:3 * n, mode) = reshape(scratch%w_work%x, [n])
       mode_result%mass_norm_raw_after = sqrt(max(0.0_rp, &
            rom_mass_dot(projected(:, mode), projected(:, mode), mass, n)))
       do previous = 1, mode - 1
          mass_dot = abs(rom_mass_dot(projected(:, mode), projected(:, previous), &
               mass, n))
          mode_result%mass_cross_raw_after = max(mode_result%mass_cross_raw_after, mass_dot)
       end do

  end subroutine rom_project_basis_mode

  !> Report the admissibility gate after all mode diagnostics have been
  !! written. Per-mode pressure/continuity/BC decisions remain in the caller;
  !! this stage records the aggregate rank semantics without deleting columns.
  subroutine rom_projection_admissibility_report(outer_iteration, basis_family, &
       n_modes, pressure_converged, weak_divergence_after, bc_after, &
       admissibility_tolerance, projection_failed, gate_failed_modes)
    integer, intent(in) :: outer_iteration, n_modes
    character(len=*), intent(in) :: basis_family
    logical, intent(in) :: pressure_converged(:), projection_failed
    real(kind=rp), intent(in) :: weak_divergence_after(:), bc_after(:)
    real(kind=rp), intent(in) :: admissibility_tolerance
    integer, intent(out) :: gate_failed_modes

    call rom_record_rank_stage(outer_iteration, basis_family, &
         'post_boundary_restriction_rank', n_modes, 'measured', 0, &
         'no_column_deletion_by_boundary_restriction')
    gate_failed_modes = count(.not. pressure_converged .or. &
         weak_divergence_after > admissibility_tolerance .or. &
         bc_after > admissibility_tolerance)
    if (projection_failed) then
       call rom_record_rank_stage(outer_iteration, basis_family, &
            'post_continuity_treatment_rank', n_modes, 'gate_failed', &
            gate_failed_modes, 'pressure_or_continuity_or_bc_gate_failed;no_column_deletion')
    else
       call rom_record_rank_stage(outer_iteration, basis_family, &
            'post_continuity_treatment_rank', n_modes, 'measured', 0, &
            'pressure_continuity_and_bc_gates_passed;no_column_deletion')
    end if
  end subroutine rom_projection_admissibility_report

  !> Add the POD family before the extension so adjoint diagnostics never
  !! replace forward diagnostics when both use the same configured basename.
  subroutine rom_basis_family_filename(filename, family)
    character(len=:), allocatable, intent(inout) :: filename
    character(len=*), intent(in) :: family
    integer :: slash, dot

    slash = scan(trim(filename), '/', back=.true.)
    dot = scan(trim(filename), '.', back=.true.)
    if (dot > slash) then
       filename = filename(:dot-1) // '_' // trim(family) // filename(dot:)
    else
       filename = trim(filename) // '_' // trim(family)
    end if
  end subroutine rom_basis_family_filename

  !> Reset the simulation
end module rom_basis_projection
