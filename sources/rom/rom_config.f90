!> @file rom_config.f90
!! @brief Canonical ROM configuration and migration handling.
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
     logical :: enabled = .true.
     ! ROM convection may use over-integration independently of the full-order
     ! solver.  When omitted, initialization inherits case.numerics.dealias.
     logical :: dealias = .false.
     real(kind=rp) :: eddy_viscosity_ratio = 0.0_rp
     real(kind=rp) :: eddy_viscosity_max_ratio = 20.0_rp
     logical :: eddy_viscosity_objective = .true.
     logical :: urans_closure_enabled = .false.
     character(len=16) :: urans_closure_representation = 'direct'
     character(len=16) :: urans_objective_statistics = 'reference'
     ! User-facing basis selection.  The formulation and sensitivity source
     ! below are derived implementation metadata, not configuration choices.
     character(len=32) :: basis_forward = 'forward'
     character(len=32) :: basis_adjoint = 'forward'
     ! Keep velocity and passive-scalar POD coordinates physically separate.
     ! The default remains the historical coupled four-field snapshot POD.
     logical :: independent_variables = .false.
     logical :: scale_forward_adjoint_modes = .false.
     ! Optional ROM-family truncation after state recovery has received and
     ! retained the full POD stream. Zero preserves the streamed rank.
     integer :: basis_forward_modes = 0
     integer :: basis_adjoint_modes = 0
     ! Temporal defect closure uses only the ordinary forward POD history.
     logical :: memory_closure_enabled = .false.
     logical :: memory_closure_use_history = .true.
     real(kind=rp) :: memory_closure_tau = 0.1_rp
     real(kind=rp) :: memory_closure_relative_ridge = 0.01_rp
     logical :: spatial_closure_enabled = .false.
     logical :: project_adjoint_closure = .false.
     logical :: spatial_closure_fd_check = .false.
     real(kind=rp) :: spatial_closure_relative_cutoff = 0.0_rp
     character(len=64) :: formulation = 'forward_galerkin'
     character(len=32) :: sensitivity_source = 'exact_galerkin'
     integer :: inner_iterations = 3
     integer :: history_outer_iterations = 3
     integer :: substeps = 1
     real(kind=rp) :: scalar_metric_weight = 1.0_rp
     real(kind=rp) :: admissibility_tolerance = 1.0e-8_rp
     real(kind=rp) :: petrov_svd_relative_tolerance = 1.0e-8_rp
     logical :: enable_output = .true.
     logical :: write_trajectory_fields = .false.
     real(kind=rp) :: trajectory_output_interval = 0.5_rp
     logical :: export_reduced_system = .false.
     character(len=256) :: reduced_system_export_directory = 'rom_reduced_system'
     character(len=32) :: time_scheme = 'bdf1'
     character(len=64) :: pressure_treatment = 'solenoidal_galerkin'
     character(len=64) :: admissibility_projection = 'pressure'
     logical :: strict_admissibility = .false.
     character(len=256) :: projection_diagnostics_file = &
          'rom_projection_diagnostics.csv'
     character(len=64) :: lift_source = 'initial_velocity'
     logical :: validate_full_order = .true.
     real(kind=rp) :: validation_tolerance = 5.0e-2_rp
     real(kind=rp) :: validation_gradient_tolerance = 5.0e-2_rp
     logical :: diagnostic_audit = .false.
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
  !! ROM cases use only `optimization.solver.rom`.  Reject the former
  !! top-level object so Python and Fortran cannot silently read different
  !! scientific settings.
  !! @param[in] parameters Complete case JSON object.
  !! @param[out] rom_parameters Resolved ROM object.
  !! @param[out] found Whether either supported location was present.
  subroutine rom_config_get_json(parameters, rom_parameters, found)
    type(json_file), intent(inout) :: parameters
    type(json_file), intent(out) :: rom_parameters
    logical, intent(out) :: found
    logical :: nested, legacy

    nested = parameters%valid_path('optimization.solver.rom')
    legacy = 'rom' .in. parameters
    if (legacy) call neko_error( &
         'top-level rom configuration was removed; use optimization.solver.rom')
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
    logical :: found, has_basis_forward, has_basis_adjoint, dealias_fallback
    logical :: state_fit_eddy_viscosity
    integer :: memory_stream_rank
    character(len=:), allocatable :: basis_forward, basis_adjoint
    character(len=:), allocatable :: reduced_directory, time_scheme
    character(len=:), allocatable :: pressure_treatment, admissibility_projection
    character(len=:), allocatable :: diagnostics_file, lift_source
    character(len=:), allocatable :: basis_transform
    character(len=:), allocatable :: basis_variables
    character(len=:), allocatable :: urans_closure_mode
    character(len=:), allocatable :: urans_closure_representation
    character(len=:), allocatable :: state_recovery_type
    character(len=:), allocatable :: state_velocity_closure, state_scalar_closure
    character(len=:), allocatable :: urans_objective_statistics

    call rom_config_get_json(parameters, rom_parameters, found)
    if (.not. found) call neko_error( &
         'ROM configuration requires optimization.solver.rom')

    has_basis_forward = rom_parameters%valid_path('basis.forward')
    has_basis_adjoint = rom_parameters%valid_path('basis.adjoint')
    call json_get_or_default(rom_parameters, 'enabled', this%enabled, .true.)
    call json_get(parameters, 'case.numerics.dealias', dealias_fallback)
    call json_get_or_default(rom_parameters, 'dealias', this%dealias, &
         dealias_fallback)
    call json_get_or_default(rom_parameters, 'eddy_viscosity.ratio', &
         this%eddy_viscosity_ratio, 0.0_rp)
    call json_get_or_default(rom_parameters, 'eddy_viscosity.max_ratio', &
         this%eddy_viscosity_max_ratio, 20.0_rp)
    call json_get_or_default(rom_parameters, 'eddy_viscosity.include_in_objective', &
         this%eddy_viscosity_objective, .true.)
    call json_get_or_default(rom_parameters, 'urans_closure.mode', &
         urans_closure_mode, 'off')
    call json_get_or_default(rom_parameters, 'urans_closure.representation', &
         urans_closure_representation, 'direct')
    call json_get_or_default(rom_parameters, 'urans_closure.objective_statistics', &
         urans_objective_statistics, 'reference')
    urans_closure_mode = trim(adjustl(urans_closure_mode))
    urans_closure_representation = trim(adjustl(urans_closure_representation))
    select case (urans_closure_mode)
    case ('off')
       this%urans_closure_enabled = .false.
    case ('eddy')
       this%urans_closure_enabled = .true.
    case default
       call neko_error('optimization.solver.rom.urans_closure.mode must be off or eddy')
    end select
    if (urans_closure_representation /= 'direct') call neko_error( &
         'optimization.solver.rom.urans_closure.representation must be direct')
    this%urans_closure_representation = urans_closure_representation
    urans_objective_statistics = trim(adjustl(urans_objective_statistics))
    if (urans_objective_statistics /= 'reference' .and. &
         urans_objective_statistics /= 'mean_only') call neko_error( &
         'urans_closure.objective_statistics must be reference or mean_only')
    this%urans_objective_statistics = urans_objective_statistics
    if (this%eddy_viscosity_ratio < 0.0_rp .and. &
         this%eddy_viscosity_ratio /= -1.0_rp) call neko_error( &
         'ROM eddy_viscosity.ratio must be -1 (fit) or nonnegative (fixed)')
    if (this%eddy_viscosity_max_ratio <= 0.0_rp) call neko_error( &
         'ROM eddy_viscosity.max_ratio must be positive')

    if (rom_parameters%valid_path('formulation') .or. &
         ('sensitivity_source' .in. rom_parameters) .or. &
         rom_parameters%valid_path('rank_forward') .or. &
         rom_parameters%valid_path('rank_adjoint') .or. &
         rom_parameters%valid_path('rank_enriched') .or. &
         rom_parameters%valid_path('rank_total_max')) call neko_error( &
         'removed ROM selection; use basis.forward, basis.adjoint and '// &
         'state_recovery.forward_stream.n_modes')
    if (.not. has_basis_forward .or. .not. has_basis_adjoint) call neko_error( &
         'optimization.solver.rom requires basis.forward and basis.adjoint; '// &
         'supported pairs are (forward,forward), (forward,adjoint), '// &
         '(forward,enriched) and (enriched,enriched)')
    call json_get(rom_parameters, 'basis.forward', basis_forward)
    call json_get(rom_parameters, 'basis.adjoint', basis_adjoint)
    this%basis_forward = trim(basis_forward)
    this%basis_adjoint = trim(basis_adjoint)
    call json_get_or_default(rom_parameters, 'basis.scale_forward_adjoint_modes', &
         this%scale_forward_adjoint_modes, .false.)
    if (this%scale_forward_adjoint_modes .and. &
         (this%basis_forward /= 'enriched' .or. this%basis_adjoint /= 'enriched')) &
         call neko_error('basis.scale_forward_adjoint_modes requires E:E')
    call json_get_or_default(rom_parameters, 'basis.variables', basis_variables, 'coupled')
    basis_variables = trim(adjustl(basis_variables))
    select case (basis_variables)
    case ('coupled')
       this%independent_variables = .false.
    case ('independent')
       this%independent_variables = .true.
    case default
       call neko_error('ROM basis.variables must be coupled or independent')
    end select
    call json_get_or_default(rom_parameters, 'basis.forward_modes', &
         this%basis_forward_modes, 0)
    call json_get_or_default(rom_parameters, 'basis.adjoint_modes', &
         this%basis_adjoint_modes, 0)
    if (this%basis_forward_modes < 0 .or. this%basis_adjoint_modes < 0) &
         call neko_error('ROM basis.forward_modes and basis.adjoint_modes must be nonnegative')
    call rom_config_derive_formulation(this)
    if (this%scale_forward_adjoint_modes) this%sensitivity_source = 'projected_adjoint'
    call json_get_or_default(parameters, 'state_recovery.type', &
         state_recovery_type, 'pod')
    if (this%independent_variables) then
       if (this%basis_forward /= 'enriched' .or. this%basis_adjoint /= 'enriched') &
            call neko_error("independent ROM variables currently require basis.forward='enriched' and basis.adjoint='enriched'")
       if (trim(state_recovery_type) /= 'pod') call neko_error( &
            'independent ROM variables currently require state_recovery.type=pod')
       call json_get_or_default(parameters, 'state_recovery.closure', &
            state_velocity_closure, 'off')
       call json_get_or_default(parameters, 'state_recovery.scalar_closure', &
            state_scalar_closure, 'off')
       call json_get_or_default(parameters, 'state_recovery.fit_eddy_viscosity', &
            state_fit_eddy_viscosity, .false.)
       if (trim(adjustl(state_velocity_closure)) /= 'off' .and. &
            trim(adjustl(state_velocity_closure)) /= 'none') call neko_error( &
            'independent ROM variables do not support state_recovery velocity closure')
       if (trim(adjustl(state_scalar_closure)) /= 'off' .and. &
            trim(adjustl(state_scalar_closure)) /= 'none') call neko_error( &
            'independent ROM variables do not support state_recovery scalar closure')
       if (state_fit_eddy_viscosity) call neko_error( &
            'independent ROM variables do not support fitted eddy-viscosity closure')
    end if
    if (this%urans_closure_enabled) then
       if (this%independent_variables) call neko_error( &
            'independent ROM variables do not yet support URANS closure')
       if (trim(state_recovery_type) /= 'urans_pod') call neko_error( &
            'URANS ROM closure requires state_recovery.type=urans_pod')
       if (.not. ((this%basis_forward == 'forward' .and. &
            this%basis_adjoint == 'forward') .or. &
            (this%basis_forward == 'enriched' .and. &
            this%basis_adjoint == 'enriched'))) call neko_error( &
            'URANS ROM closure currently supports only equal-space F:F or E:E bases')
       if (this%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
            'URANS ROM closure cannot be combined with legacy eddy_viscosity.ratio')
       if (this%urans_objective_statistics == 'reference') call neko_error( &
            'URANS ROM reference objective requires trace_R and scalar variance '// &
            'payload support; select mean_only explicitly')
    end if
    call json_get_or_default(rom_parameters, 'inner_iterations', &
         this%inner_iterations, 3)
    call json_get_or_default(rom_parameters, 'history_outer_iterations', &
         this%history_outer_iterations, 3)
    call json_get_or_default(rom_parameters, 'memory_closure.enabled', &
         this%memory_closure_enabled, .false.)
    call json_get_or_default(rom_parameters, 'memory_closure.use_history', &
         this%memory_closure_use_history, .true.)
    call json_get_or_default(rom_parameters, 'memory_closure.tau', &
         this%memory_closure_tau, 0.1_rp)
    call json_get_or_default(rom_parameters, 'memory_closure.relative_ridge', &
         this%memory_closure_relative_ridge, 0.01_rp)
    call json_get_or_default(rom_parameters, 'spatial_closure.enabled', &
         this%spatial_closure_enabled, .false.)
    call json_get_or_default(rom_parameters, &
         'spatial_closure.project_adjoint_closure', &
         this%project_adjoint_closure, .false.)
    call json_get_or_default(rom_parameters, &
         'spatial_closure.frozen_directional_fd_check', &
         this%spatial_closure_fd_check, .false.)
    call json_get_or_default(rom_parameters, 'spatial_closure.relative_cutoff', &
         this%spatial_closure_relative_cutoff, 0.0_rp)
    if (this%spatial_closure_relative_cutoff < 0.0_rp) call neko_error( &
         'ROM spatial_closure.relative_cutoff must be nonnegative')
    if (this%urans_closure_enabled .and. this%history_outer_iterations /= 1) &
         call neko_error('URANS ROM currently requires history_outer_iterations=1')
    call json_get_or_default(rom_parameters, 'substeps', this%substeps, 1)
    call json_get_or_default(rom_parameters, 'scalar_metric_weight', &
         this%scalar_metric_weight, 1.0_rp)
    if (this%independent_variables) then
       if (this%scalar_metric_weight /= 1.0_rp) call neko_error( &
            'independent ROM variables require scalar_metric_weight=1')
       if (this%basis_forward_modes > 0 .or. this%basis_adjoint_modes > 0) &
            call neko_error('independent ROM variables do not support packed family rank caps')
       if (this%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
            'independent ROM variables do not support eddy-viscosity closure')
       if (this%memory_closure_enabled .or. this%spatial_closure_enabled) &
            call neko_error('independent ROM variables currently support the unclosed model only')
    end if
    call json_get_or_default(rom_parameters, 'admissibility_tolerance', &
         this%admissibility_tolerance, 1.0e-8_rp)
    call json_get_or_default(rom_parameters, 'petrov_svd_relative_tolerance', &
         this%petrov_svd_relative_tolerance, 1.0e-8_rp)
    call json_get_or_default(rom_parameters, 'enable_output', this%enable_output, .true.)
    call json_get_or_default(rom_parameters, 'write_trajectory_fields', &
         this%write_trajectory_fields, .false.)
    call json_get_or_default(rom_parameters, 'trajectory_output_interval', &
         this%trajectory_output_interval, 0.5_rp)
    call json_get_or_default(rom_parameters, 'export_reduced_system', &
         this%export_reduced_system, .false.)
    call json_get_or_default(rom_parameters, 'reduced_system_export_directory', &
         reduced_directory, 'rom_reduced_system')
    this%reduced_system_export_directory = trim(reduced_directory)
    call json_get_or_default(rom_parameters, 'time_scheme', time_scheme, 'bdf1')
    this%time_scheme = trim(time_scheme)
    call json_get_or_default(rom_parameters, 'pressure_treatment', &
         pressure_treatment, 'solenoidal_galerkin')
    this%pressure_treatment = trim(pressure_treatment)
    call json_get_or_default(rom_parameters, 'admissibility_projection', &
         admissibility_projection, 'pressure')
    this%admissibility_projection = trim(admissibility_projection)
    call json_get_or_default(rom_parameters, 'strict_admissibility', &
         this%strict_admissibility, .false.)
    call json_get_or_default(rom_parameters, 'projection_diagnostics_file', &
         diagnostics_file, 'rom_projection_diagnostics.csv')
    this%projection_diagnostics_file = trim(diagnostics_file)
    call json_get_or_default(rom_parameters, 'lift.source', lift_source, &
         'initial_velocity')
    this%lift_source = trim(lift_source)
    call json_get_or_default(rom_parameters, 'validate_full_order', &
         this%validate_full_order, .true.)
    call json_get_or_default(rom_parameters, 'validation_tolerance', &
         this%validation_tolerance, 5.0e-2_rp)
    call json_get_or_default(rom_parameters, 'validation_gradient_tolerance', &
         this%validation_gradient_tolerance, 5.0e-2_rp)
    call json_get_or_default(rom_parameters, 'diagnostic_audit', &
         this%diagnostic_audit, .false.)
    call json_get_or_default(rom_parameters, 'basis_transform', &
         basis_transform, 'none')
    this%basis_transform = trim(basis_transform)
    if (this%eddy_viscosity_ratio /= 0.0_rp .and. &
         this%basis_transform /= 'none') call neko_error( &
         'ROM eddy viscosity currently requires a fixed basis')
    call json_get_or_default(rom_parameters, 'differentiate_basis', &
         this%differentiate_basis, .false.)
    if (this%independent_variables .and. &
         (this%basis_transform /= 'none' .or. this%differentiate_basis)) &
         call neko_error('independent ROM variables do not support basis transformations')
    if (('basis_transform_model' .in. rom_parameters) .or. &
         ('algebraic_sensitivity' .in. rom_parameters) .or. &
         ('basis_pod_source' .in. rom_parameters)) call neko_error( &
         'legacy basis transformation settings were removed; use '// &
         'basis_transform and differentiate_basis')
    this%experimental_algebraic = trim(this%basis_transform) == 'algebraic'
    if (this%memory_closure_enabled) then
       if (this%spatial_closure_enabled .or. this%urans_closure_enabled .or. &
            this%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
            'memory_closure is independent of spatial/URANS/eddy viscosity closures')
       if (trim(state_recovery_type) /= 'pod' .and. &
            trim(state_recovery_type) /= 'rom') call neko_error( &
            'memory_closure requires ordinary streamed POD recovery')
       call json_get(parameters, 'state_recovery.forward_stream.n_modes', memory_stream_rank)
       if (this%basis_forward_modes > 0 .and. &
            memory_stream_rank /= this%basis_forward_modes) call neko_error( &
            'memory_closure requires matching forward recovery and ROM ranks')
       if (.not. ((this%basis_forward == 'forward' .and. this%basis_adjoint == 'forward') .or. &
            (this%basis_forward == 'enriched' .and. this%basis_adjoint == 'enriched') .or. &
            (this%basis_forward == 'forward' .and. &
             (this%basis_adjoint == 'adjoint' .or. this%basis_adjoint == 'enriched')))) &
            call neko_error('memory_closure supports F:F, E:E, F:A and F:E')
       if ((this%basis_forward == 'forward' .and. &
            (this%basis_adjoint == 'adjoint' .or. this%basis_adjoint == 'enriched')) .or. &
            this%scale_forward_adjoint_modes) then
          if (this%project_adjoint_closure .and. this%memory_closure_use_history) &
               call neko_error('project_adjoint_closure with memory_closure requires use_history=false')
          if (this%formulation /= 'separate_pod' .and. &
               this%formulation /= 'forward_enriched_adjoint' .and. &
               .not. this%scale_forward_adjoint_modes) call neko_error( &
               'F:A and F:E memory_closure require their matching reduced formulation')
          if (this%sensitivity_source /= 'projected_adjoint') call neko_error( &
               'F:A and F:E memory_closure require projected_adjoint sensitivity')
       else
          if (this%project_adjoint_closure) call neko_error( &
               'spatial_closure.project_adjoint_closure is only supported for F:A or F:E')
          if (this%formulation /= 'forward_galerkin' .and. &
               this%formulation /= 'enriched_galerkin') call neko_error( &
               'F:F and E:E memory_closure require a matching Galerkin basis')
          if (this%sensitivity_source /= 'exact_galerkin') call neko_error( &
               'F:F and E:E memory_closure require exact_galerkin sensitivity')
       end if
       if (this%basis_transform /= 'none' .or. this%differentiate_basis .or. &
            this%history_outer_iterations /= 1 .or. this%diagnostic_audit .or. &
            this%time_scheme /= 'bdf1') &
            call neko_error('memory_closure requires fixed basis, history_outer_iterations=1 and BDF1')
       if (this%memory_closure_use_history) then
          if (.not. ieee_is_finite(this%memory_closure_tau) .or. &
               this%memory_closure_tau <= 0.0_rp) &
               call neko_error('memory_closure history requires positive finite tau')
       end if
       if (.not. ieee_is_finite(this%memory_closure_relative_ridge) .or. &
            this%memory_closure_relative_ridge < 0.0_rp) &
            call neko_error('memory_closure requires nonnegative finite ridge')
    end if
    if (this%spatial_closure_enabled) then
       if (this%scale_forward_adjoint_modes) call neko_error( &
            'scaled E:E does not support spatial POD closure')
       if (.not. ((this%basis_forward == 'forward' .and. &
            this%basis_adjoint == 'forward') .or. &
            (this%basis_forward == 'enriched' .and. &
            this%basis_adjoint == 'enriched') .or. &
            (this%basis_forward == 'forward' .and. &
            (this%basis_adjoint == 'adjoint' .or. &
             this%basis_adjoint == 'enriched')))) call neko_error( &
            'spatial POD closure supports F:F, E:E, F:A and F:E bases')
       if (this%formulation /= 'forward_galerkin' .and. &
            this%formulation /= 'enriched_galerkin' .and. &
            this%formulation /= 'separate_pod' .and. &
            this%formulation /= 'forward_enriched_adjoint') call neko_error( &
            'spatial POD closure requires a supported Galerkin/Petrov basis pair')
       if (this%project_adjoint_closure .and. &
            (this%basis_forward /= 'forward' .or. &
             (this%basis_adjoint /= 'adjoint' .and. &
              this%basis_adjoint /= 'enriched'))) call neko_error( &
            'spatial_closure.project_adjoint_closure is only valid for F:A or F:E')
       if (this%history_outer_iterations /= 1) call neko_error( &
            'spatial POD closure requires history_outer_iterations=1')
       if (this%basis_transform /= 'none' .or. this%differentiate_basis) &
            call neko_error('spatial POD closure requires basis_transform=none and '// &
            'differentiate_basis=false')
       if (this%formulation == 'forward_galerkin' .or. &
            this%formulation == 'enriched_galerkin') then
          if (this%sensitivity_source /= 'exact_galerkin') call neko_error( &
               'F:F and E:E spatial POD closure require exact_galerkin sensitivity')
       else if (this%sensitivity_source /= 'projected_adjoint') then
          call neko_error('F:A and F:E spatial POD closure require projected_adjoint sensitivity')
       end if
       if (this%diagnostic_audit) call neko_error( &
            'spatial POD closure does not support diagnostic_audit; use exact_galerkin sensitivity')
       if (this%time_scheme /= 'bdf1') call neko_error( &
            'spatial POD closure currently requires time_scheme=bdf1')
       if (this%spatial_closure_fd_check .and. this%inner_iterations < 1) &
            call neko_error('spatial closure frozen directional FD check requires '// &
            'at least one MMA inner iteration')
       if (trim(state_recovery_type) /= 'pod' .and. &
            trim(state_recovery_type) /= 'rom') call neko_error( &
            'spatial POD closure requires ordinary POD/ROM state recovery')
       if (this%eddy_viscosity_ratio /= 0.0_rp) call neko_error( &
            'spatial POD closure cannot be combined with molecular eddy_viscosity')
    else if (this%spatial_closure_fd_check) then
       call neko_error('spatial closure frozen directional FD check requires '// &
            'spatial_closure.enabled=true')
    else if (this%project_adjoint_closure .and. .not. this%memory_closure_enabled) then
       call neko_error('spatial_closure.project_adjoint_closure requires spatial_closure.enabled=true')
    end if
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
    if (this%scale_forward_adjoint_modes .and. &
         (this%basis_transform /= 'none' .or. this%differentiate_basis .or. &
          this%urans_closure_enabled)) call neko_error( &
         'scaled E:E requires fixed POD bases without URANS closure')
    call json_get_or_default(rom_parameters, 'basis_transform_tau', &
         this%basis_transform_tau, 1.0_rp)

    if (this%inner_iterations < 0 .or. this%history_outer_iterations < 1 .or. &
         this%substeps < 1) call neko_error( &
         'ROM inner_iterations must be non-negative; history_outer_iterations and substeps must be positive')
    if (this%scalar_metric_weight <= 0.0_rp .or. &
         this%admissibility_tolerance <= 0.0_rp) call neko_error( &
         'ROM scalar_metric_weight and admissibility_tolerance must be positive')
    if (this%petrov_svd_relative_tolerance <= 0.0_rp .or. &
         this%petrov_svd_relative_tolerance > 1.0_rp) call neko_error( &
         'ROM petrov_svd_relative_tolerance must be in (0,1]')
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
    if (this%urans_closure_enabled .and. this%basis_transform /= 'none') &
         call neko_error('URANS ROM closure does not support adaptive or transformed bases')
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
