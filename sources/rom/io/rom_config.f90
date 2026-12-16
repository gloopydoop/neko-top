!> @file rom_config.f90
!! @brief Canonical ROM configuration resolution.
module rom_config
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use num_types, only: rp
  use utils, only: neko_error
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  public :: rom_config_t, rom_config_get_json

  !> Canonical settings shared by the ROM optimiser and ROM problem.
  type :: rom_config_t
     ! ROM convection may use over-integration independently of the full-order
     ! solver.  When omitted, initialization inherits case.numerics.dealias.
     logical :: dealias = .false.
     ! User-facing basis selection.  The formulation and sensitivity source
     ! below are derived implementation metadata, not configuration choices.
     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     character(len=16) :: basis_variables = 'coupled'
     logical :: scale_forward_adjoint_modes = .false.
     ! Optional ROM-family truncation after state recovery has received and
     ! retained the full POD stream. Zero preserves the streamed rank.
     integer :: basis_forward_modes = 0
     integer :: basis_adjoint_modes = 0
     ! Optional leading active forward coordinates used to build the state
     ! trajectory seen by ROM adjoint recursions. Zero keeps the full state.
     integer :: adjoint_forward_state_modes = 0
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     integer :: inner_iterations = 3
     integer :: history_outer_iterations = 3
     logical :: history_depth_explicit = .false.
     integer :: substeps = 1
     real(kind=rp) :: scalar_metric_weight = 1.0_rp
     real(kind=rp) :: admissibility_tolerance = 1.0e-8_rp
     logical :: enable_output = .true.
     logical :: write_trajectory_fields = .false.
     real(kind=rp) :: trajectory_output_interval = 0.5_rp
     logical :: export_reduced_system = .false.
     logical :: trajectory_diagnostics = .false.
     character(len=256) :: reduced_system_export_directory = 'rom_reduced_system'
     character(len=32) :: time_scheme = 'bdf1'
     character(len=64) :: pressure_treatment = 'solenoidal_galerkin'
     character(len=64) :: lift_source = 'initial_velocity'
     logical :: validate_full_order = .true.
     real(kind=rp) :: validation_tolerance = 5.0e-2_rp
     real(kind=rp) :: validation_gradient_tolerance = 5.0e-2_rp
     logical :: diagnostic_audit = .false.
     logical :: audit_exact_algebraic = .false.
     ! ROM-only design-dependent spatial mode map.  The legacy fixed basis is
     ! the default and remains byte-compatible when this is ``none``.
     character(len=32) :: basis_transform = 'none'
     logical :: differentiate_basis = .false.
     logical :: experimental_algebraic = .false.
     real(kind=rp) :: basis_transform_tau = 1.0_rp
   contains
     procedure, pass(this), public :: init => rom_config_init
  end type rom_config_t

contains

  !> Resolve the one supported ROM configuration location.
  !!
  !! ROM cases use only `optimization.solver.rom`.
  !! @param[in] parameters Complete case JSON object.
  !! @param[out] rom_parameters Resolved ROM object.
  !! @param[out] found Whether either supported location was present.
  subroutine rom_config_get_json(parameters, rom_parameters, found)
    type(json_file), intent(inout) :: parameters
    type(json_file), intent(out) :: rom_parameters
    logical, intent(out) :: found
    logical :: nested

    nested = parameters%valid_path('optimization.solver.rom')
    if ('rom' .in. parameters) call neko_error( &
         'top-level rom configuration is unsupported; use optimization.solver.rom')
    found = nested
    if (nested) call json_get(parameters, 'optimization.solver.rom', rom_parameters)
  end subroutine rom_config_get_json

  !> Parse and validate the canonical ROM settings.
  !! @param[inout] this Settings object.
  !! @param[in] parameters Complete case JSON object.
  subroutine rom_config_init(this, parameters)
    class(rom_config_t), intent(inout) :: this
    type(json_file), intent(inout) :: parameters
    type(json_file) :: rom_parameters
    logical :: found, dealias_fallback
    logical :: has_transform_tau, has_transform_differentiate
    character(len=:), allocatable :: basis_forward, basis_adjoint
    character(len=:), allocatable :: basis_variables, state_recovery_type
    character(len=:), allocatable :: recovery_input_mode
    character(len=:), allocatable :: reduced_directory, time_scheme
    character(len=:), allocatable :: pressure_treatment, lift_source
    character(len=:), allocatable :: basis_transform
    character(len=:), allocatable :: history_type
    integer :: stream_forward_rank, stream_adjoint_rank
    integer :: closure_count

    call rom_config_get_json(parameters, rom_parameters, found)
    if (.not. found) call neko_error( &
         'ROM configuration requires optimization.solver.rom')

    if ('enabled' .in. rom_parameters) call neko_error( &
         'optimization.solver.rom.enabled was removed; select rom_mma with optimization.solver.type')
    if (rom_parameters%valid_path('formulation') .or. &
         ('sensitivity_source' .in. rom_parameters) .or. &
         rom_parameters%valid_path('history_outer_iterations') .or. &
         rom_parameters%valid_path('rank_forward') .or. &
         rom_parameters%valid_path('rank_adjoint') .or. &
         rom_parameters%valid_path('rank_enriched') .or. &
         rom_parameters%valid_path('rank_total_max') .or. &
         rom_parameters%valid_path('substeps') .or. &
         rom_parameters%valid_path('scalar_metric_weight') .or. &
         rom_parameters%valid_path('admissibility_tolerance') .or. &
         rom_parameters%valid_path('enable_output') .or. &
         rom_parameters%valid_path('write_trajectory_fields') .or. &
         rom_parameters%valid_path('trajectory_output_interval') .or. &
         rom_parameters%valid_path('export_reduced_system') .or. &
         rom_parameters%valid_path('reduced_system_export_directory') .or. &
         rom_parameters%valid_path('time_scheme') .or. &
         rom_parameters%valid_path('pressure_treatment') .or. &
         rom_parameters%valid_path('admissibility_projection') .or. &
         rom_parameters%valid_path('strict_admissibility') .or. &
         rom_parameters%valid_path('projection_diagnostics_file') .or. &
         rom_parameters%valid_path('validate_full_order') .or. &
         rom_parameters%valid_path('validation_tolerance') .or. &
         rom_parameters%valid_path('validation_gradient_tolerance') .or. &
         rom_parameters%valid_path('diagnostic_audit') .or. &
         rom_parameters%valid_path('audit_exact_algebraic') .or. &
         rom_parameters%valid_path('basis_transform') .or. &
         rom_parameters%valid_path('differentiate_basis') .or. &
         rom_parameters%valid_path('basis_transform_tau') .or. &
         rom_parameters%valid_path('basis_transform_model') .or. &
         rom_parameters%valid_path('algebraic_sensitivity') .or. &
         rom_parameters%valid_path('basis_pod_source') .or. &
         rom_parameters%valid_path('history') .or. &
         rom_parameters%valid_path('projection') .or. &
         rom_parameters%valid_path('eddy_viscosity') .or. &
         rom_parameters%valid_path('memory_closure') .or. &
         rom_parameters%valid_path('spatial_closure') .or. &
         rom_parameters%valid_path('urans_closure')) call neko_error( &
         'obsolete optimization.solver.rom syntax; use nested basis, '// &
         'time_integration and closures settings')

    call json_get(parameters, 'case.numerics.dealias', dealias_fallback)
    call json_get_or_default(rom_parameters, 'dealias', this%dealias, &
         dealias_fallback)

    call json_get_or_default(rom_parameters, 'basis.forward', basis_forward, 'forward')
    call json_get_or_default(rom_parameters, 'basis.adjoint', basis_adjoint, 'forward')
    call json_get_or_default(rom_parameters, 'basis.variables', basis_variables, 'coupled')
    this%basis_variables = trim(adjustl(basis_variables))
    call json_get_or_default(rom_parameters, 'basis.scale_forward_adjoint_modes', &
         this%scale_forward_adjoint_modes, .false.)
    this%basis_forward = trim(adjustl(basis_forward))
    this%basis_adjoint = trim(adjustl(basis_adjoint))
    call json_get_or_default(rom_parameters, 'basis.forward_modes', &
         this%basis_forward_modes, 0)
    call json_get_or_default(rom_parameters, 'basis.adjoint_modes', &
         this%basis_adjoint_modes, 0)
    call json_get_or_default(rom_parameters, 'adjoint.forward_state_modes', &
         this%adjoint_forward_state_modes, 0)
    if (this%basis_forward_modes < 0 .or. this%basis_adjoint_modes < 0) &
         call neko_error('ROM basis.forward_modes and basis.adjoint_modes must be nonnegative')
    if (this%adjoint_forward_state_modes < 0) call neko_error( &
         'ROM adjoint.forward_state_modes must be nonnegative')
    call json_get_or_default(parameters, 'state_recovery.forward_stream.n_modes', &
         stream_forward_rank, 0)
    call json_get_or_default(parameters, 'state_recovery.adjoint_stream.n_modes', &
         stream_adjoint_rank, stream_forward_rank)
    if ((this%basis_forward == 'enriched' .or. this%basis_adjoint /= 'forward') .and. &
         .not. parameters%valid_path('state_recovery.adjoint_stream')) call neko_error( &
         'selected enriched/adjoint ROM basis requires state_recovery.adjoint_stream')
    if (this%basis_forward_modes > 0) then
       if (this%basis_forward == 'forward' .and. &
            this%basis_forward_modes > stream_forward_rank) call neko_error( &
            'optimization.solver.rom.basis.forward_modes exceeds forward_stream.n_modes')
       if (this%basis_forward == 'enriched' .and. &
            this%basis_forward_modes > stream_forward_rank + stream_adjoint_rank) &
            call neko_error('basis.forward_modes exceeds the recovered enriched rank')
    end if
    if (this%basis_adjoint_modes > 0) then
       if (this%basis_adjoint == 'forward' .and. &
            this%basis_adjoint_modes > stream_forward_rank) call neko_error( &
            'optimization.solver.rom.basis.adjoint_modes exceeds forward_stream.n_modes')
       if (this%basis_adjoint == 'adjoint' .and. &
            this%basis_adjoint_modes > stream_adjoint_rank) call neko_error( &
            'optimization.solver.rom.basis.adjoint_modes exceeds adjoint_stream.n_modes')
       if (this%basis_adjoint == 'enriched' .and. &
            this%basis_adjoint_modes > stream_forward_rank + stream_adjoint_rank) &
            call neko_error('basis.adjoint_modes exceeds the recovered enriched rank')
    end if
    call rom_config_derive_formulation(this)
    if (this%scale_forward_adjoint_modes) then
       if (this%basis_forward /= 'enriched' .or. &
            this%basis_adjoint /= 'enriched') call neko_error( &
            'basis.scale_forward_adjoint_modes requires E:E')
       this%sensitivity_source = 'projected_adjoint'
    end if
    call json_get_or_default(rom_parameters, 'inner_iterations', &
         this%inner_iterations, 3)
    this%history_depth_explicit = rom_parameters%valid_path('basis.history.depth')
    call json_get_or_default(rom_parameters, 'basis.history.depth', &
         this%history_outer_iterations, 3)
    call json_get_or_default(rom_parameters, 'basis.history.type', history_type, &
         'fixed_depth')
    if (trim(history_type) /= 'fixed_depth' .and. trim(history_type) /= 'exponential') &
         call neko_error('optimization.solver.rom.basis.history.type must be fixed_depth or exponential')
    call json_get_or_default(rom_parameters, 'time_integration.substeps', this%substeps, 1)
    call json_get_or_default(rom_parameters, 'basis.scalar_metric_weight', &
         this%scalar_metric_weight, 1.0_rp)
    call json_get_or_default(rom_parameters, 'basis.projection.tolerance', &
         this%admissibility_tolerance, 1.0e-8_rp)
    call json_get_or_default(rom_parameters, 'output.enabled', this%enable_output, .true.)
    call json_get_or_default(rom_parameters, 'output.trajectory.fields', &
         this%write_trajectory_fields, .false.)
    call json_get_or_default(rom_parameters, 'output.trajectory.interval', &
         this%trajectory_output_interval, 0.5_rp)
    call json_get_or_default(rom_parameters, 'output.reduced_system.enabled', &
         this%export_reduced_system, .false.)
    call json_get_or_default(rom_parameters, &
         'output.trajectory_diagnostics.enabled', &
         this%trajectory_diagnostics, .false.)
    call json_get_or_default(rom_parameters, 'output.reduced_system.directory', &
         reduced_directory, 'rom_reduced_system')
    this%reduced_system_export_directory = trim(reduced_directory)
    if (this%trajectory_diagnostics .and. .not. this%export_reduced_system) &
         call neko_error('ROM trajectory diagnostics require output.reduced_system.enabled=true')
    if (this%trajectory_diagnostics .and. .not. this%enable_output) &
         call neko_error('ROM trajectory diagnostics require output.enabled=true')
    if (this%trajectory_diagnostics .and. this%basis_variables == 'independent') &
         call neko_error('ROM trajectory diagnostics currently require coupled POD variables')
    time_scheme = 'bdf1'
    this%time_scheme = trim(time_scheme)
    pressure_treatment = 'solenoidal_galerkin'
    this%pressure_treatment = trim(pressure_treatment)
    call json_get_or_default(rom_parameters, 'lift.source', lift_source, &
         'initial_velocity')
    this%lift_source = trim(lift_source)
    call json_get_or_default(rom_parameters, 'validation.full_order', &
         this%validate_full_order, .true.)
    call json_get_or_default(rom_parameters, 'validation.objective_tolerance', &
         this%validation_tolerance, 5.0e-2_rp)
    call json_get_or_default(rom_parameters, 'validation.gradient_tolerance', &
         this%validation_gradient_tolerance, 5.0e-2_rp)
    call json_get_or_default(rom_parameters, 'diagnostics.audit', &
         this%diagnostic_audit, .false.)
    call json_get_or_default(rom_parameters, 'diagnostics.audit_exact_algebraic', &
         this%audit_exact_algebraic, .false.)
    has_transform_tau = rom_parameters%valid_path('basis.transformation.tau')
    has_transform_differentiate = &
         rom_parameters%valid_path('basis.transformation.differentiate')
    call json_get_or_default(rom_parameters, 'basis.transformation.type', &
         basis_transform, 'none')
    this%basis_transform = trim(basis_transform)
    call json_get_or_default(rom_parameters, 'basis.transformation.differentiate', &
         this%differentiate_basis, .false.)
    if (trim(basis_transform) == 'none' .and. &
         (has_transform_tau .or. has_transform_differentiate)) &
         call neko_error('optimization.solver.rom.basis.transformation accepts only type when type is none')
    this%experimental_algebraic = trim(this%basis_transform) == 'algebraic'
    if (this%experimental_algebraic) then
       if (this%differentiate_basis) then
          this%sensitivity_source = 'exact_algebraic'
       else if (trim(this%formulation) == 'separate_pod' .or. &
            trim(this%formulation) == 'forward_enriched_adjoint') then
          this%sensitivity_source = 'projected_adjoint'
       else
          this%sensitivity_source = 'lagged_basis'
       end if
    else if (trim(this%basis_transform) == 'vector_potential') then
       if (this%differentiate_basis) then
          ! The exact sensitivity always follows the forward Galerkin ROM,
          ! even when a separate physical adjoint space is selected.
          this%sensitivity_source = 'exact_galerkin'
       else if (trim(this%formulation) == 'separate_pod' .or. &
            trim(this%formulation) == 'forward_enriched_adjoint') then
          this%sensitivity_source = 'projected_adjoint'
       else
          this%sensitivity_source = 'lagged_basis'
       end if
    else if (this%differentiate_basis .and. &
         trim(this%basis_transform) == 'projected') then
       ! Differentiate the forward Galerkin ROM using its consistent adjoint,
       ! even when the independently selected adjoint basis is enriched.
       this%sensitivity_source = 'exact_galerkin'
    end if
    call json_get_or_default(rom_parameters, 'basis.transformation.tau', &
         this%basis_transform_tau, 1.0_rp)
    if (this%scale_forward_adjoint_modes) &
         this%sensitivity_source = 'projected_adjoint'

    if (this%basis_variables /= 'coupled' .and. &
         this%basis_variables /= 'independent') call neko_error( &
         'optimization.solver.rom.basis.variables must be coupled or independent')
    if (this%basis_variables == 'independent') then
       if (this%basis_forward /= 'enriched' .or. &
            this%basis_adjoint /= 'enriched') call neko_error( &
            'basis.variables=independent currently requires E:E')
       if (this%scalar_metric_weight /= 1.0_rp) call neko_error( &
            'basis.variables=independent requires basis.scalar_metric_weight=1')
       if (this%basis_forward_modes > 0 .or. this%basis_adjoint_modes > 0) &
            call neko_error('basis.variables=independent does not support family rank caps')
       if (trim(this%basis_transform) /= 'none') call neko_error( &
            'basis.variables=independent currently requires a fixed basis')
       call json_get_or_default(parameters, 'state_recovery.type', &
            state_recovery_type, 'pod')
       call json_get_or_default(parameters, 'state_recovery.input_mode', &
            recovery_input_mode, 'instantaneous')
       if (trim(state_recovery_type) /= 'pod' .or. &
            trim(recovery_input_mode) /= 'instantaneous') call neko_error( &
            'basis.variables=independent requires instantaneous POD recovery')
       closure_count = 0
       if (rom_parameters%valid_path('closures')) call rom_parameters%info( &
            'closures', n_children=closure_count)
       if (closure_count > 0) call neko_error( &
            'basis.variables=independent currently supports the unclosed model only')
    end if
    if (this%scale_forward_adjoint_modes) then
       if (trim(this%basis_transform) /= 'none' .or. &
            this%differentiate_basis) call neko_error( &
            'scaled E:E requires fixed POD bases')
       if (this%basis_variables == 'independent') call neko_error( &
            'scaled E:E is incompatible with independent velocity/scalar bases')
    end if

    if (this%inner_iterations < 0 .or. this%history_outer_iterations < 1 .or. &
         this%substeps < 1) call neko_error( &
         'ROM inner_iterations must be non-negative; history_outer_iterations and substeps must be positive')
    if (this%scalar_metric_weight <= 0.0_rp .or. &
         this%admissibility_tolerance <= 0.0_rp) call neko_error( &
         'ROM scalar_metric_weight and admissibility_tolerance must be positive')
    if (this%write_trajectory_fields .and. &
         this%trajectory_output_interval <= 0.0_rp) call neko_error( &
         'ROM trajectory_output_interval must be positive when output is enabled')
    if (trim(this%time_scheme) /= 'bdf1') call neko_error( &
         'ROM requires time_scheme=bdf1')
    if (trim(this%pressure_treatment) /= 'solenoidal_galerkin') call neko_error( &
         'ROM requires pressure_treatment=solenoidal_galerkin')
    if (this%basis_transform == 'algebraic' .or. &
         this%basis_transform == 'projected' .or. &
         this%basis_transform == 'vector_potential') then
       if (this%basis_transform_tau < 0.0_rp) call neko_error( &
            'ROM basis_transform_tau must be nonnegative')
    else if (this%basis_transform /= 'none') then
       call neko_error('basis_transform must be none, algebraic, projected or vector_potential')
    end if
    if (trim(this%basis_transform) == 'projected' .and. &
         (trim(this%basis_forward) /= 'forward' .or. &
          trim(this%basis_adjoint) /= 'forward')) call neko_error( &
         'projected basis transformation currently supports only forward:forward')
  end subroutine rom_config_init

  !> Map a user-selected basis pair to the existing internal implementation.
  subroutine rom_config_derive_formulation(this)
    class(rom_config_t), intent(inout) :: this
    character(len=:), allocatable :: pair
    pair = '('//trim(this%basis_forward)//','//trim(this%basis_adjoint)//')'
    if (this%basis_forward == 'forward' .and. &
         this%basis_adjoint == 'forward') then
       this%formulation = 'forward_galerkin'
       this%sensitivity_source = 'exact_galerkin'
    else if (this%basis_forward == 'forward' .and. &
         this%basis_adjoint == 'adjoint') then
       this%formulation = 'separate_pod'
       this%sensitivity_source = 'projected_adjoint'
    else if (this%basis_forward == 'forward' .and. &
         this%basis_adjoint == 'enriched') then
       this%formulation = 'forward_enriched_adjoint'
       this%sensitivity_source = 'projected_adjoint'
    else if (this%basis_forward == 'enriched' .and. &
         this%basis_adjoint == 'enriched') then
       this%formulation = 'enriched_galerkin'
       this%sensitivity_source = 'exact_galerkin'
    else
       call neko_error('unsupported ROM basis pair '//trim(pair)//'; supported pairs are '// &
            '(forward,forward), (forward,adjoint), (forward,enriched) and (enriched,enriched)')
    end if
  end subroutine rom_config_derive_formulation

end module rom_config
