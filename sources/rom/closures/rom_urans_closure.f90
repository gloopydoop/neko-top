!> Concrete ROM closure owner and its configuration, fitting, runtime, and lifecycle operations.
module rom_urans_closure
  use json_module, only: json_file
  use json_utils, only: json_get, json_get_or_default
  use num_types, only: rp
  use field, only: field_t
  use device, only: HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE
  use vector, only: vector_t
  use matrix, only: matrix_t
  use utils, only: neko_error
  use state_recover, only: state_recover_t
  use neko_ext, only: field_to_vector
  use rom_assembly, only: rom_build_deviatoric_strains, rom_assemble_urans_closure
  use rom_basis, only: rom_basis_t
  use rom_lift, only: rom_lift_t
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use rom_closure_contract, only: rom_closure_capabilities_t, &
       rom_closure_compatibility_t, rom_streamed_reference_closure_t

  implicit none
  private
  type, extends(rom_streamed_reference_closure_t), public :: rom_urans_closure_t
     logical, private :: enabled = .false.
     logical, private :: molecular_full_stress = .false.
     character(len=16), private :: representation = 'direct'
     character(len=16), private :: objective_statistics = 'reference'
     real(kind=rp), private :: integration_start_rel = 0.0_rp
     real(kind=rp), allocatable, private :: knot_times(:)
     type(matrix_t), allocatable, private :: reduced_operator(:)
     type(vector_t), allocatable, private :: lift(:)
     type(field_t), allocatable, private :: reference_fields(:)
     integer, private :: fields_per_knot = 0
     integer, private :: outer_id = -1
     logical, private :: ready = .false.
   contains
     procedure, public :: closure_type => rom_urans_closure_type
     procedure, public :: is_active => rom_urans_closure_is_enabled
     procedure, public :: configure => rom_urans_closure_configure
     procedure, public :: configure_from_json => &
          rom_urans_closure_configure_from_json
     procedure, public :: validate_configuration => &
          rom_urans_closure_validate_configuration
     procedure, public :: init_reduced => rom_urans_closure_init_reduced
     procedure, public :: init => rom_urans_closure_init_reduced
     procedure, public :: free => rom_urans_closure_free
     procedure, public :: validate_shape => rom_urans_closure_validate_shape
     procedure, public :: interpolate => rom_urans_closure_interpolate
     procedure, public :: interpolate_step => rom_urans_closure_interpolate_step
     procedure, public :: knot_count => rom_urans_closure_knot_count
     procedure, public :: received_outer_id => rom_urans_closure_received_outer_id
     procedure, public :: copy_reduced_data => rom_urans_closure_copy_reduced_data
     procedure, public :: has_reference => rom_urans_closure_has_reference
     procedure, public :: is_enabled => rom_urans_closure_is_enabled
     procedure, public :: is_ready => rom_urans_closure_is_ready
     procedure, public :: uses_molecular_full_stress => &
          rom_urans_closure_uses_molecular_full_stress
     procedure, private :: mark_received => rom_urans_closure_mark_received
     procedure, public :: receive => rom_urans_closure_receive
     procedure, public :: adopt_reference_payload => rom_urans_closure_adopt_reference_payload
     procedure, public :: project => rom_urans_closure_project
     procedure, public :: project_basis => rom_urans_closure_project_basis
     procedure, public :: receive_reference => rom_urans_closure_receive
     procedure, public :: project_reference_basis => rom_urans_closure_project_basis
     procedure, public :: has_reference_data => rom_urans_closure_has_reference
     procedure, public :: reference_is_ready => rom_urans_closure_is_ready
     procedure, public :: uses_full_stress => rom_urans_closure_uses_molecular_full_stress
     procedure, public :: capabilities => rom_urans_closure_capabilities
     procedure, public :: diagnostic_size => rom_urans_closure_diagnostic_size
     procedure, public :: diagnostic_headers => rom_urans_closure_diagnostic_headers
     procedure, public :: diagnostic_values => rom_urans_closure_diagnostic_values
  end type rom_urans_closure_t

contains
  function rom_urans_closure_type(this) result(name)
    class(rom_urans_closure_t), intent(in) :: this
    character(len=32) :: name
    name = 'urans'
  end function rom_urans_closure_type

  !> Configure closure activation and its molecular stress assembly policy.
  !! The adjoint Neko setting takes precedence; the fluid setting is the
  !! legacy fallback, and a nut field requires the full-stress path.
  subroutine rom_urans_closure_configure(this, enabled, parameters)
    class(rom_urans_closure_t), intent(inout) :: this
    logical, intent(in) :: enabled
    type(json_file), intent(inout) :: parameters
    this%enabled = enabled
    call json_get_or_default(parameters, &
         'case.adjoint_fluid.full_stress_formulation', &
         this%molecular_full_stress, .false.)
    if (.not. this%molecular_full_stress .and. &
         parameters%valid_path('case.fluid.full_stress_formulation')) then
       call json_get(parameters, 'case.fluid.full_stress_formulation', &
            this%molecular_full_stress)
    end if
    if (parameters%valid_path('case.adjoint_fluid.nut_field')) &
         this%molecular_full_stress = .true.
  end subroutine rom_urans_closure_configure

  subroutine rom_urans_closure_configure_from_json(this, closure_parameters, parameters)
    class(rom_urans_closure_t), intent(inout) :: this
    type(json_file), intent(inout) :: closure_parameters
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: statistics
    if (closure_parameters%valid_path('mode') .or. &
         closure_parameters%valid_path('representation')) call neko_error( &
         'URANS closure is activated by list presence and uses its internal direct representation')
    call json_get_or_default(closure_parameters, 'objective_statistics', statistics, &
         'mean_only')
    statistics = trim(adjustl(statistics))
    if (statistics /= 'reference' .and. statistics /= 'mean_only') &
         call neko_error('closures[].objective_statistics must be reference or mean_only')
    call this%configure(.true.,parameters)
    this%representation = 'direct'
    this%objective_statistics = statistics
  end subroutine rom_urans_closure_configure_from_json

  subroutine rom_urans_closure_validate_configuration(this, compatibility, &
       parameters)
    class(rom_urans_closure_t), intent(in) :: this
    type(rom_closure_compatibility_t), intent(in) :: compatibility
    type(json_file), intent(inout) :: parameters
    character(len=:), allocatable :: recovery_type
    if (.not. this%enabled) return
    if (compatibility%scale_forward_adjoint_modes) call neko_error( &
         'scaled E:E does not support the URANS closure')
    call json_get_or_default(parameters,'state_recovery.type',recovery_type,'pod')
    if (trim(recovery_type) /= 'urans_pod') call neko_error( &
         'URANS ROM closure requires state_recovery.type=urans_pod')
    if (.not. ((trim(compatibility%basis_forward) == 'forward' .and. &
         trim(compatibility%basis_adjoint) == 'forward') .or. &
         (trim(compatibility%basis_forward) == 'enriched' .and. &
         trim(compatibility%basis_adjoint) == 'enriched'))) call neko_error( &
         'URANS ROM closure currently supports only equal-space F:F or E:E bases')
    if (compatibility%other_closures%molecular_diffusion_correction) call neko_error( &
         'URANS ROM closure cannot be combined with legacy eddy_viscosity.ratio')
    if (this%objective_statistics == 'reference') call neko_error( &
         'URANS ROM reference objective requires trace_R and scalar variance '// &
         'payload support; select mean_only explicitly')
    if (trim(compatibility%basis_transform) /= 'none') call neko_error( &
         'URANS ROM closure does not support adaptive or transformed bases')
    if (compatibility%history_outer_iterations /= 1) call neko_error( &
         'URANS ROM currently requires history_outer_iterations=1')
  end subroutine rom_urans_closure_validate_configuration

  subroutine rom_urans_closure_capabilities(this, capabilities)
    class(rom_urans_closure_t), intent(in) :: this
    type(rom_closure_capabilities_t), intent(out) :: capabilities
    capabilities = rom_closure_capabilities_t()
    capabilities%frozen_between_candidates = .true.
    capabilities%implicit_step_matrix = .true.
    capabilities%lift_or_constant = .true.
    capabilities%time_varying_reference = .true.
    capabilities%exact_discrete_adjoint = .true.
    capabilities%streamed_recovery = .true.
    capabilities%overintegrated_quadrature = .true.
    capabilities%required_history_outer_iterations = 1
  end subroutine rom_urans_closure_capabilities

  integer function rom_urans_closure_diagnostic_size(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_diagnostic_size = 3
  end function rom_urans_closure_diagnostic_size

  subroutine rom_urans_closure_diagnostic_headers(this, headers)
    class(rom_urans_closure_t), intent(in) :: this
    character(len=*), intent(out) :: headers(:)
    if (size(headers) /= 3) call neko_error( &
         'URANS closure diagnostics require three output fields')
    headers(1) = 'urans.ready'
    headers(2) = 'urans.received_outer'
    headers(3) = 'urans.knots'
  end subroutine rom_urans_closure_diagnostic_headers

  subroutine rom_urans_closure_diagnostic_values(this, values)
    class(rom_urans_closure_t), intent(in) :: this
    real(kind=rp), intent(out) :: values(:)
    if (size(values) /= 3) call neko_error( &
         'URANS closure diagnostics require three output fields')
    values(1) = merge(1.0_rp,0.0_rp,this%ready)
    values(2) = real(this%outer_id,rp)
    values(3) = real(this%knot_count(),rp)
  end subroutine rom_urans_closure_diagnostic_values

  !> Project the streamed closure using the active basis/lift representation.
  subroutine rom_urans_closure_project_basis(this, weights, basis, lift)
    class(rom_urans_closure_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights
    type(rom_basis_t), intent(in) :: basis
    type(rom_lift_t), intent(in) :: lift
    if (associated(basis%scalar_modes)) then
       call this%project(weights,basis%velocity_gradients,lift%gradient_vectors, &
            basis%scalar_gradients,lift%scalar_gradient_vectors, &
            basis%scalar_metric_weight)
    else
       call this%project(weights,basis%velocity_gradients,lift%gradient_vectors)
    end if
  end subroutine rom_urans_closure_project_basis

  !> Replace the streamed reference payload through the existing recovery API.
  !! The closure owner binds transport data to its metadata and lifecycle.
  subroutine rom_urans_closure_receive(this, recovery, expected_outer, has_scalar)
    class(rom_urans_closure_t), intent(inout) :: this
    class(state_recover_t), intent(inout) :: recovery
    integer, intent(in) :: expected_outer
    logical, intent(in) :: has_scalar
    real(kind=rp), allocatable :: knot_times(:)
    type(field_t), allocatable :: reference_fields(:)
    call this%free()
    call recovery%receive_urans_rom_closure(expected_outer, has_scalar, &
         knot_times, reference_fields)
    call this%adopt_reference_payload(knot_times,reference_fields, &
         1 + merge(1, 0, has_scalar),expected_outer)
  end subroutine rom_urans_closure_receive

  !> Take lifecycle ownership of one streamed reference payload and its metadata.
  subroutine rom_urans_closure_adopt_reference_payload(this, knot_times, &
       reference_fields, fields_per_knot, outer_id)
    class(rom_urans_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: knot_times(:)
    type(field_t), allocatable, intent(inout) :: reference_fields(:)
    integer, intent(in) :: fields_per_knot, outer_id
    call this%free()
    if (size(knot_times) < 1 .or. fields_per_knot < 1 .or. outer_id < 0) &
         error stop 'URANS closure received invalid reference metadata'
    if (.not. allocated(reference_fields)) &
         error stop 'URANS closure received no reference fields'
    if (size(reference_fields) /= size(knot_times)*fields_per_knot) &
         error stop 'URANS closure received-field metadata is inconsistent'
    this%knot_times = knot_times
    call move_alloc(reference_fields,this%reference_fields)
    call this%mark_received(fields_per_knot,outer_id)
  end subroutine rom_urans_closure_adopt_reference_payload

  !> Copy reduced operators and lifts into closure-owned host containers.
  subroutine rom_urans_closure_init_reduced(this, integration_start_rel, knot_times, &
       reduced_operator, lift)
    class(rom_urans_closure_t), intent(inout) :: this
    real(kind=rp), intent(in) :: integration_start_rel, knot_times(:)
    real(kind=rp), intent(in) :: reduced_operator(:,:,:), lift(:,:)
    integer :: n, n_knots, knot

    n = size(reduced_operator, 1)
    n_knots = size(knot_times)
    if (n < 1 .or. size(reduced_operator, 2) /= n .or. n_knots < 1 .or. &
         size(reduced_operator, 3) /= n_knots .or. &
         size(lift, 1) /= n .or. size(lift, 2) /= n_knots) &
         error stop 'ROM URANS closure data has inconsistent dimensions'
    if (allocated(this%reduced_operator)) then
       do knot = 1, size(this%reduced_operator)
          call this%reduced_operator(knot)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do knot = 1, size(this%lift)
          call this%lift(knot)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = integration_start_rel
    this%knot_times = knot_times
    allocate(this%reduced_operator(n_knots), this%lift(n_knots))
    do knot = 1, n_knots
       call this%reduced_operator(knot)%init(n, n)
       call this%lift(knot)%init(n)
       this%reduced_operator(knot)%x = reduced_operator(:,:,knot)
       this%lift(knot)%x = lift(:,knot)
    end do
    call this%validate_shape(n)
    this%ready = .true.
  end subroutine rom_urans_closure_init_reduced

  !> Release both pending full-space data and reduced closure contributions.
  subroutine rom_urans_closure_free(this)
    class(rom_urans_closure_t), intent(inout) :: this
    integer :: i
    if (allocated(this%reduced_operator)) then
       do i = 1, size(this%reduced_operator)
          call this%reduced_operator(i)%free()
       end do
       deallocate(this%reduced_operator)
    end if
    if (allocated(this%lift)) then
       do i = 1, size(this%lift)
          call this%lift(i)%free()
       end do
       deallocate(this%lift)
    end if
    if (allocated(this%reference_fields)) then
       do i = 1, size(this%reference_fields)
          call this%reference_fields(i)%free()
       end do
       deallocate(this%reference_fields)
    end if
    if (allocated(this%knot_times)) deallocate(this%knot_times)
    this%integration_start_rel = 0.0_rp
    this%fields_per_knot = 0
    this%outer_id = -1
    this%ready = .false.
  end subroutine rom_urans_closure_free

  !> Validate frozen reduced knot dimensions, ordering and finite values.
  subroutine rom_urans_closure_validate_shape(this, n_state)
    class(rom_urans_closure_t), intent(in) :: this
    integer, intent(in) :: n_state
    integer :: n_knots, knot

    if (.not. ieee_is_finite(this%integration_start_rel)) &
         error stop 'non-finite ROM BDF1 closure integration start'
    if (.not. allocated(this%knot_times) .or. &
         .not. allocated(this%reduced_operator) .or. .not. allocated(this%lift)) &
         error stop 'ROM BDF1 closure is not initialized'
    n_knots = size(this%knot_times)
    if (n_knots < 1 .or. size(this%reduced_operator) /= n_knots .or. &
         size(this%lift) /= n_knots) error stop 'ROM BDF1 closure knot count mismatch'
    if (any(.not. ieee_is_finite(this%knot_times))) &
         error stop 'non-finite ROM BDF1 closure knot time'
    do knot = 1, n_knots
       if (knot > 1) then
          if (this%knot_times(knot) <= this%knot_times(knot-1)) &
               error stop 'ROM BDF1 closure knot times must be strictly increasing'
       end if
       if (this%reduced_operator(knot)%get_nrows() /= n_state .or. &
            this%reduced_operator(knot)%get_ncols() /= n_state .or. &
            this%lift(knot)%size() /= n_state) &
            error stop 'ROM BDF1 closure operator dimensions mismatch'
       if (any(.not. ieee_is_finite(this%reduced_operator(knot)%x)) .or. &
            any(.not. ieee_is_finite(this%lift(knot)%x))) &
            error stop 'non-finite ROM BDF1 closure operator or lift'
    end do
  end subroutine rom_urans_closure_validate_shape

  !> Interpolate with endpoint holds at physical time relative to integration start.
  subroutine rom_urans_closure_interpolate(this, time_rel, reduced_operator, lift)
    class(rom_urans_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_rel
    real(kind=rp), intent(out) :: reduced_operator(:,:), lift(:)
    integer :: n_knots, lower, upper, middle
    real(kind=rp) :: fraction

    if (.not. ieee_is_finite(time_rel)) error stop 'non-finite ROM BDF1 closure query time'
    n_knots = size(this%knot_times)
    if (time_rel <= this%knot_times(1)) then
       reduced_operator = this%reduced_operator(1)%x
       lift = this%lift(1)%x
       return
    else if (time_rel >= this%knot_times(n_knots)) then
       reduced_operator = this%reduced_operator(n_knots)%x
       lift = this%lift(n_knots)%x
       return
    end if
    lower = 1
    upper = n_knots
    do while (upper - lower > 1)
       middle = lower + (upper - lower) / 2
       if (this%knot_times(middle) <= time_rel) then
          lower = middle
       else
          upper = middle
       end if
    end do
    fraction = (time_rel - this%knot_times(lower)) / &
         (this%knot_times(upper) - this%knot_times(lower))
    reduced_operator = (1.0_rp - fraction) * this%reduced_operator(lower)%x + &
         fraction * this%reduced_operator(upper)%x
    lift = (1.0_rp - fraction) * this%lift(lower)%x + &
         fraction * this%lift(upper)%x
  end subroutine rom_urans_closure_interpolate

  !> Interpolate the closure at a one-based BDF1 step without exposing the
  !! closure's restart-time origin to the integrator or adjoint driver.
  subroutine rom_urans_closure_interpolate_step(this, step, dt, &
       reduced_operator, lift)
    class(rom_urans_closure_t), intent(in) :: this
    integer, intent(in) :: step
    real(kind=rp), intent(in) :: dt
    real(kind=rp), intent(out) :: reduced_operator(:,:), lift(:)
    real(kind=rp) :: time_rel
    time_rel = this%integration_start_rel + real(step, kind=rp) * dt
    call this%interpolate(time_rel, reduced_operator, lift)
  end subroutine rom_urans_closure_interpolate_step

  logical function rom_urans_closure_has_reference(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_has_reference = allocated(this%reference_fields)
  end function rom_urans_closure_has_reference

  integer function rom_urans_closure_knot_count(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_knot_count = 0
    if (allocated(this%knot_times)) rom_urans_closure_knot_count = size(this%knot_times)
  end function rom_urans_closure_knot_count

  integer function rom_urans_closure_received_outer_id(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_received_outer_id = this%outer_id
  end function rom_urans_closure_received_outer_id

  !> Return a host snapshot for the standalone reduced-system exporter.
  !! These arrays are reduced-size; full spatial reference fields stay owned.
  subroutine rom_urans_closure_copy_reduced_data(this, time_origin, knot_times, &
       reduced_operator, lift)
    class(rom_urans_closure_t), intent(in) :: this
    real(kind=rp), intent(in) :: time_origin
    real(kind=rp), allocatable, intent(out) :: knot_times(:), reduced_operator(:,:,:), lift(:,:)
    integer :: n, n_knots, knot
    if (.not. this%ready) error stop 'URANS reduced export requested before projection'
    n = size(this%reduced_operator(1)%x,1)
    n_knots = size(this%reduced_operator)
    allocate(knot_times(n_knots),reduced_operator(n,n,n_knots),lift(n,n_knots))
    knot_times = this%knot_times + time_origin
    do knot = 1,n_knots
       reduced_operator(:,:,knot) = this%reduced_operator(knot)%x
       lift(:,knot) = this%lift(knot)%x
    end do
  end subroutine rom_urans_closure_copy_reduced_data

  logical function rom_urans_closure_is_enabled(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_is_enabled = this%enabled
  end function rom_urans_closure_is_enabled

  logical function rom_urans_closure_is_ready(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_is_ready = this%ready
  end function rom_urans_closure_is_ready

  logical function rom_urans_closure_uses_molecular_full_stress(this)
    class(rom_urans_closure_t), intent(in) :: this
    rom_urans_closure_uses_molecular_full_stress = this%molecular_full_stress
  end function rom_urans_closure_uses_molecular_full_stress

  !> Bind metadata to fields received through the existing recovery adapter.
  subroutine rom_urans_closure_mark_received(this, fields_per_knot, outer_id)
    class(rom_urans_closure_t), intent(inout) :: this
    integer, intent(in) :: fields_per_knot, outer_id
    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure metadata set before reference reception'
    if (fields_per_knot < 1 .or. size(this%reference_fields) /= &
         size(this%knot_times)*fields_per_knot .or. outer_id < 0) &
         error stop 'URANS closure received-field metadata is inconsistent'
    this%fields_per_knot = fields_per_knot
    this%outer_id = outer_id
    this%ready = .false.
  end subroutine rom_urans_closure_mark_received

  !> Project streamed coefficient fields onto the fixed basis and own the knots.
  subroutine rom_urans_closure_project(this, weights, velocity_gradients, &
       lift_gradients, scalar_gradients, lift_scalar_gradients, scalar_weight)
    class(rom_urans_closure_t), intent(inout) :: this
    type(vector_t), intent(in) :: weights, velocity_gradients(:, :, :), lift_gradients(:, :)
    type(vector_t), intent(in), optional :: scalar_gradients(:, :), lift_scalar_gradients(:)
    real(kind=rp), intent(in), optional :: scalar_weight
    type(vector_t), allocatable :: strain_modes(:, :), lift_strain(:)
    type(vector_t) :: nut, kappa, closure_lift
    type(matrix_t) :: closure_operator
    real(kind=rp), allocatable :: reduced_operators(:, :, :), reduced_lifts(:, :)
    real(kind=rp), allocatable :: knot_times_copy(:)
    integer :: r, n, n_knots, knot, i, c, field_index, expected_fields
    logical :: has_scalar

    if (.not. allocated(this%reference_fields) .or. .not. allocated(this%knot_times)) &
         error stop 'URANS closure projection has no received reference fields'
    n = weights%size()
    r = size(velocity_gradients, 2)
    n_knots = size(this%knot_times)
    expected_fields = 1 + merge(1, 0, present(scalar_gradients))
    has_scalar = present(scalar_gradients) .or. present(lift_scalar_gradients) .or. &
         present(scalar_weight)
    if (n_knots < 1 .or. this%fields_per_knot /= expected_fields .or. &
         size(this%reference_fields) /= n_knots*expected_fields .or. this%outer_id < 0) &
         error stop 'URANS closure handoff metadata changed before projection'
    if (r < 1 .or. n < 1) error stop 'URANS closure projection has an empty basis/layout'
    if (has_scalar .and. (.not. present(scalar_gradients) .or. &
         .not. present(lift_scalar_gradients) .or. .not. present(scalar_weight))) &
         error stop 'URANS scalar closure projection arguments must be supplied together'

    allocate(strain_modes(6,r), lift_strain(6))
    do c = 1, 6
       call lift_strain(c)%init(n)
       do i = 1, r
          call strain_modes(c,i)%init(n)
       end do
    end do
    call rom_build_deviatoric_strains(velocity_gradients, lift_gradients, &
         strain_modes, lift_strain)

    allocate(reduced_operators(r,r,n_knots), reduced_lifts(r,n_knots))
    call nut%init(n)
    if (has_scalar) call kappa%init(n)
    do knot = 1, n_knots
       field_index = (knot - 1) * expected_fields + 1
       if (NEKO_BCKND_DEVICE .eq. 1) call &
            this%reference_fields(field_index)%copy_from(HOST_TO_DEVICE, sync=.true.)
       call field_to_vector(nut, this%reference_fields(field_index))
       if (has_scalar) then
          if (NEKO_BCKND_DEVICE .eq. 1) call &
               this%reference_fields(field_index + 1)%copy_from(HOST_TO_DEVICE, sync=.true.)
          call field_to_vector(kappa, this%reference_fields(field_index + 1))
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift, kappa, scalar_gradients, &
               lift_scalar_gradients, scalar_weight)
       else
          call rom_assemble_urans_closure(weights, nut, strain_modes, lift_strain, &
               closure_operator, closure_lift)
       end if
       reduced_operators(:,:,knot) = closure_operator%x
       reduced_lifts(:,knot) = closure_lift%x
       call closure_operator%free()
       call closure_lift%free()
    end do
    ! init_reduced replaces this%knot_times, so never pass the owned array as
    ! its own input. Keep the streamed time coordinates alive through the copy.
    knot_times_copy = this%knot_times
    call this%init_reduced(0.0_rp, knot_times_copy, reduced_operators, reduced_lifts)

    ! The reduced knot operators are now the only ROM consumer of these fields.
    do i = 1, size(this%reference_fields)
       call this%reference_fields(i)%free()
    end do
    deallocate(this%reference_fields)
    call nut%free()
    if (has_scalar) call kappa%free()
    do c = 1, 6
       call lift_strain(c)%free()
       do i = 1, r
          call strain_modes(c,i)%free()
       end do
    end do
    deallocate(strain_modes, lift_strain, reduced_operators, reduced_lifts, knot_times_copy)
  end subroutine rom_urans_closure_project

end module rom_urans_closure
