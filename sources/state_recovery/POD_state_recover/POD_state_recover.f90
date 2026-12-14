!> @file POD_state_recover.f90
!! @copyright
!! Copyright (c) 2025-2026, The Neko-TOP Authors
!! All rights reserved.
!!
!! Redistribution and use in source and binary forms, with or without
!! modification, are permitted provided that the following conditions
!! are met:
!!
!!   * Redistributions of source code must retain the above copyright
!!     notice, this list of conditions and the following disclaimer.
!!
!!   * Redistributions in binary form must reproduce the above
!!     copyright notice, this list of conditions and the following
!!     disclaimer in the documentation and/or other materials provided
!!     with the distribution.
!!
!!   * Neither the name of the authors nor the names of its
!!     contributors may be used to endorse or promote products derived
!!     from this software without specific prior written permission.
!!
!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
!! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
!! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
!! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
!! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
!! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
!! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
!! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
!! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
!! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!! POSSIBILITY OF SUCH DAMAGE.
!
!> @brief POD-based state recovery using in-situ streaming and reconstruction.
module simulation_POD_state_recover
  use num_types, only: rp, sp, dp
  use case, only: case_t
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_get_or_lookup
  use field, only: field_t
  use registry, only: neko_registry
  use file, only: file_t
  use matrix, only: matrix_t
  use field_output, only: field_output_t
  use coefs, only: coef_t
  use data_streamer, only: data_streamer_t
  use profiler, only: profiler_start_region, profiler_end_region
  use state_recover, only: state_recover_t
  use time_state, only: time_state_t
  use logger, only : neko_log
  use comm, only: neko_comm, mpi_real_precision, pe_rank
  use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_SUM

  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: DEVICE_TO_HOST, device_memcpy, HOST_TO_DEVICE
  use utils, only: neko_error
  use vector, only: vector_t
  use vector_math, only: vector_rzero
  use device_math, only: device_add2s2
  use field_math, only: field_add2s2, field_rzero, field_cfill, field_copy
  use rom_lift, only: rom_lift_t

  use neko_ctrl_mod, only: ctrl_stream_t, &
       MODE_IDLE, MODE_FORWARD, MODE_ADJOINT, MODE_STOP, &
       PHASE_INIT, PHASE_FWD_RUNNING, PHASE_FWD_DONE, &
       PHASE_ADJ_RUNNING, PHASE_ADJ_DONE, PHASE_ADJ_SNAPSHOT
  use, intrinsic :: iso_fortran_env, only: int32, real64, error_unit, &
       output_unit, iostat_end

  implicit none
  private

  ! Control protocol used by save()/restore() and the Python POD driver:
  ! - MODE_IDLE + PHASE_INIT is a startup tick sent after ctrl init.
  ! - MODE_FORWARD + PHASE_FWD_RUNNING is emitted before each streamed forward
  !   snapshot batch.
  ! - MODE_FORWARD + PHASE_FWD_DONE marks the forward-to-adjoint boundary.
  !   Neko then blocks until Python has updated the POD basis and responds with
  !   MODE_ADJOINT + PHASE_ADJ_RUNNING.
  ! - MODE_ADJOINT + PHASE_ADJ_RUNNING means restore() may reconstruct states
  !   from the received POD basis and time coefficients.
  ! - MODE_ADJOINT + PHASE_ADJ_DONE is emitted on reset after an adjoint pass
  !   so that Python can clear its old POD state before the next forward pass.
  ! - MODE_STOP is emitted during free() to terminate the Python control loop.
  !> POD state recovery implementation for forward/adjoint runs.
  type, public, extends(state_recover_t) :: POD_state_recover_t
     private

     logical :: enabled = .true.

     integer :: i_stream
     integer :: n_modes
     integer :: reconstruction_n_modes
     integer :: reconstruction_component_modes = 0
     integer :: recovery_component_width = 0
     logical :: independent_recovery_layout = .false.
     integer :: n_flds = 3
     integer :: pod_tstep = 0
     integer :: adjoint_tstep = 0
     integer :: adjoint_i_stream = 1
     logical :: stream_adjoint = .false.
     logical :: include_scalar = .false.
     logical :: include_nut = .false.
     logical :: include_gammat = .false.
     ! ROM-only design-dependent POD capability.  The mapped Brinkman field
     ! is sent once, immediately before the first streamed snapshot of each
     ! lifecycle; it is not part of the POD state vector.
     logical :: adaptive_basis_transform = .false.
     logical :: adaptive_design_pending = .false.
     real(kind=rp) :: adaptive_basis_transform_tau = 1.0_rp
     real(kind=rp) :: forward_lift(3) = 0.0_rp
     type(rom_lift_t) :: rom_lift
     character(len=16) :: dtype = "double"
     type(coef_t), pointer :: coef => null()

     ! SINGLE lifetime streamer (both directions)
     type(data_streamer_t) :: dstream

     ! POD mode storage
     type(field_t), allocatable :: u_modes(:), v_modes(:), w_modes(:)
     type(field_t), allocatable :: s_modes(:)
     type(field_t), allocatable :: nut_modes(:)
     type(field_t), allocatable :: gammat_modes(:)
     type(field_t), pointer :: s => null()
     type(field_t), pointer :: nut => null()
     type(field_t), pointer :: gammat => null()

     ! CSV coeffs
     type(file_t)   :: csv_reader
     type(matrix_t) :: time_coefs
     type(vector_t) :: a_interp

     ! optional mode output configuration
     integer :: mode_output_precision = sp
     character(len=32) :: mode_output_format = 'fld'
     character(len=80) :: mode_file_name = 'POD_modes'
     logical :: write_modes = .false.
     logical :: output_reconstruction = .false.
     type(field_output_t) :: recon_output
     integer :: recon_output_precision = sp
     character(len=32) :: recon_output_format = 'fld'
     character(len=80) :: recon_file_name = 'pod_reconstruction'
     character(len=16) :: recon_output_control = "never"
     real(kind=rp) :: recon_output_value = 0.0_rp
     real(kind=rp) :: recon_time_interval = 0.0_rp
     integer :: recon_nsteps = 0

     ! Control state
     type(ctrl_stream_t) :: ctrl

     logical :: have_received_modes = .false.
     logical :: retain_rom_reference = .false.
     logical :: retain_spatial_reference = .false.
     logical :: rom_reference_ready = .false.
     logical :: adjoint_started = .false.
     logical :: adj_running_sent = .false.
   contains
     procedure, public, pass(this) :: init => POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_json => &
          POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_components => &
          POD_state_recover_init_from_components
     procedure, public, pass(this) :: free => POD_state_recover_free
     procedure, public, pass(this) :: reset => POD_state_recover_reset
     procedure, public, pass(this) :: save => POD_state_recover_save
     procedure, public, pass(this) :: restore => POD_state_recover_restore
     procedure, public, pass(this) :: save_adjoint => POD_state_recover_save_adjoint
     procedure, public, pass(this) :: project_rom_reference => &
          POD_state_recover_project_rom_reference
     procedure, public, pass(this) :: get_spatial_pod_reference => &
          POD_state_recover_get_spatial_pod_reference
     procedure, public, pass(this) :: combine_spatial_pod_modes => &
          POD_state_recover_combine_spatial_pod_modes
     procedure, public, pass(this) :: receive_rom_basis_header => &
          POD_state_recover_receive_rom_basis_header
     procedure, public, pass(this) :: receive_rom_basis_field => &
          POD_state_recover_receive_rom_basis_field
  end type POD_state_recover_t

  integer, save :: trace_logger_unit = -huge(1)
  character(len=1024), save :: trace_logger_file = '<uncaptured>'
  character(len=1024), save :: trace_logger_name_before = '<unknown>'
  logical, save :: trace_logger_captured = .false.

contains

  subroutine POD_state_recover_receive_rom_basis_header(this, n_modes, n_fields)
    class(POD_state_recover_t), intent(inout) :: this
    integer, intent(out) :: n_modes, n_fields

    call this%ctrl%receive_basis_header(n_modes, n_fields)
  end subroutine POD_state_recover_receive_rom_basis_header

  subroutine POD_state_recover_receive_rom_basis_field(this, field)
    class(POD_state_recover_t), intent(inout) :: this
    real(kind=rp), intent(inout) :: field(:,:,:,:)

    call this%dstream%recieve(field)
  end subroutine POD_state_recover_receive_rom_basis_field

  !> Initialize POD state recovery from JSON parameters.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[inout] params JSON parameters.
  subroutine POD_state_recover_init_from_json(this, neko_case, params)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), target, intent(inout) :: neko_case
    type(json_file), intent(inout) :: params
    integer :: i_stream, n_modes, batch_size, reconstruction_n_modes
    logical :: write_modes
    logical :: debug
    logical :: output_reconstruction
    character(len=:), allocatable :: recon_output_precision_str
    character(len=:), allocatable :: output_control
    real(kind=rp) :: output_value
    character(len=:), allocatable :: dtype
    character(len=:), allocatable :: mode_output_precision_str
    character(len=:), allocatable :: mode_output_format
    character(len=:), allocatable :: mode_file_name
    character(len=:), allocatable :: recon_output_format
    character(len=:), allocatable :: recon_file_name
    integer :: mode_output_precision
    integer :: recon_output_precision
    integer :: adjoint_i_stream
    integer :: reconstruction_output_integer
    real(kind=rp) :: rom_eddy_ratio
    logical :: stream_adjoint, has_adjoint_stream, spatial_closure_enabled
    logical :: memory_closure_enabled
    logical :: independent_recovery_layout
    integer :: recovery_component_width, reconstruction_component_modes
    logical :: fit_eddy_viscosity
    logical :: fit_scalar_diffusivity
    character(len=:), allocatable :: scalar_closure
    real(kind=rp), allocatable :: forward_lift(:)
    character(len=:), allocatable :: basis_transform
    character(len=:), allocatable :: basis_variables, pod_variables

    ! The forward stream is the state-recovery baseline.  The adjoint stream
    ! is optional; its object presence enables adjoint snapshots, and any
    ! stream-level settings it contains inherit the forward values in Python.
    ! Neko only needs the forward stream rank for state reconstruction and
    ! the two independent sampling strides for snapshot transport.
    if (.not. params%valid_path('forward_stream')) call neko_error( &
         'state_recovery.forward_stream is required for POD/ROM recovery')
    call json_get(params, 'forward_stream.i_stream', i_stream)
    call json_get(params, 'forward_stream.n_modes', n_modes)
    call json_get_or_default(params, 'reconstruction_n_modes', &
         reconstruction_n_modes, n_modes)
    independent_recovery_layout = .false.
    recovery_component_width = 0
    reconstruction_component_modes = 0
    call json_get_or_default(neko_case%params, &
         'optimization.solver.rom.basis.variables', basis_variables, 'coupled')
    ! `pod_variables` controls only the streamed FOM recovery layout.  Keep
    ! the historical basis.variables behavior as a fallback for old cases.
    ! `params` is the state_recovery subtree provided by the simulation
    ! factory, whereas `neko_case%params` is the enclosing case config.
    call json_get_or_default(params, 'pod_variables', pod_variables, &
         trim(basis_variables))
    if (trim(lower_string(pod_variables)) .eq. 'independent') then
       ! Python retains up to K modes for each physical field.  Use stable
       ! slots [V_1..V_K,S_1..S_K], regardless of the actual component ranks.
       ! The FOM coefficients and reconstruction rank use the same per-field
       ! slot map, so unequal ranks never shift the scalar block.
       independent_recovery_layout = .true.
       recovery_component_width = n_modes
       reconstruction_component_modes = reconstruction_n_modes
       n_modes = 2 * n_modes
       reconstruction_n_modes = 2 * reconstruction_n_modes
    end if
    if (reconstruction_n_modes < 1 .or. reconstruction_n_modes > n_modes) &
         call neko_error('state_recovery.reconstruction_n_modes must be between 1 and forward_stream.n_modes')
    call json_get_or_default(params, 'forward_stream.batch_size', batch_size, 1)
    if (i_stream .le. 0) call neko_error( &
         'state_recovery.forward_stream.i_stream must be positive')
    if (n_modes .le. 0) call neko_error( &
         'state_recovery.forward_stream.n_modes must be positive')
    if (batch_size .le. 0) call neko_error( &
         'state_recovery.forward_stream.batch_size must be positive')
    call json_get_or_default(params, 'forward_stream.dtype', dtype, 'double')
    call json_get_or_default(params, 'forward_stream.write_modes', &
         write_modes, .false.)
    call json_get_or_default(params, "fit_eddy_viscosity", fit_eddy_viscosity, .false.)
    call json_get_or_default(params, "scalar_closure", scalar_closure, "off")
    fit_scalar_diffusivity = trim(lower_string(scalar_closure)) .ne. 'off' .and. &
         trim(lower_string(scalar_closure)) .ne. 'none'
    call json_get_or_default(params, "debug", debug, .false.)
    has_adjoint_stream = params%valid_path('adjoint_stream')
    stream_adjoint = has_adjoint_stream
    call json_get_or_default(neko_case%params, &
         "optimization.solver.rom.basis_transform", basis_transform, "none")
    call json_get_or_default(neko_case%params, &
         "optimization.solver.rom.basis_transform_tau", &
         this%adaptive_basis_transform_tau, 1.0_rp)
    this%adaptive_basis_transform = trim(lower_string(basis_transform)) /= "none"
    if (this%adaptive_basis_transform_tau < 0.0_rp) call neko_error( &
         "state_recovery ROM basis_transform_tau must be nonnegative")
    if ('forward_lift' .in. params) then
       call json_get_or_lookup(params, 'forward_lift', forward_lift)
       if (size(forward_lift) .ne. 3) then
          call neko_error('state_recovery.forward_lift must have size 3')
       end if
       this%forward_lift = forward_lift
    else
       this%forward_lift = 0.0_rp
    end if
    ! An empty adjoint_stream object enables streaming and inherits the
    ! forward cadence.  An explicit stride is independent of the forward one.
    adjoint_i_stream = i_stream
    if (has_adjoint_stream) then
       call json_get_or_default(params, 'adjoint_stream.i_stream', &
            adjoint_i_stream, i_stream)
       if (adjoint_i_stream .le. 0) call neko_error( &
            'state_recovery.adjoint_stream.i_stream must be positive')
    end if
    call json_get_or_default(params, "forward_stream.output_reconstruction", &
         output_reconstruction, .false.)
    call json_get_or_default(params, "forward_stream.output_precision", &
         mode_output_precision_str, "sp")
    call json_get_or_default(params, "forward_stream.output_format", &
         mode_output_format, "fld")
    call json_get_or_default(params, "forward_stream.output_file_name", mode_file_name, &
         "POD_modes")

    mode_output_precision = precision_from_string(mode_output_precision_str, &
         'state_recovery.output_precision')

    recon_output_precision = mode_output_precision
    recon_output_precision_str = trim(mode_output_precision_str)
    recon_output_format = trim(mode_output_format)
    recon_file_name = 'pod_reconstruction'
    output_control = 'never'
    output_value = 0.0_rp

    if (output_reconstruction) then
       if (.not. params%valid_path('forward_stream.output_precision')) then
          call json_get_or_default(neko_case%params, 'case.output_precision', &
               recon_output_precision_str, 'single')
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if (params%valid_path('forward_stream.reconstruction_output_precision')) then
          call json_get(params, 'forward_stream.reconstruction_output_precision', &
               recon_output_precision_str)
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if (params%valid_path('forward_stream.reconstruction_output_format')) then
          call json_get(params, 'forward_stream.reconstruction_output_format', &
               recon_output_format)
       end if
       call json_get_or_default(params, 'forward_stream.reconstruction_output_file_name', &
            recon_file_name, 'pod_reconstruction')

       call json_get_or_default(neko_case%params, 'case.fluid.output_control', &
            output_control, 'org')
       select case (trim(lower_string(output_control)))
       case ('org')
          call json_get_or_lookup(neko_case%params, 'case.nsamples', &
               reconstruction_output_integer)
          output_value = real(reconstruction_output_integer, kind=rp)
       case ('nsamples', 'tsteps')
          call json_get_or_lookup(neko_case%params, 'case.fluid.output_value', &
               reconstruction_output_integer)
          output_value = real(reconstruction_output_integer, kind=rp)
       case ('simulationtime')
          call json_get(neko_case%params, 'case.fluid.output_value', &
               output_value)
       case ('never')
          call json_get_or_default(neko_case%params, &
               'case.fluid.output_value', output_value, 0.0_rp)
       case default
          call json_get_or_default(neko_case%params, &
               'case.fluid.output_value', output_value, 0.0_rp)
       end select
    end if

    call this%init_from_components(neko_case, i_stream, n_modes, dtype, &
         write_modes, output_reconstruction, output_control, output_value, &
         debug, mode_output_precision, &
         mode_output_format, mode_file_name, recon_output_precision, &
         recon_output_format, recon_file_name, fit_eddy_viscosity, &
         fit_scalar_diffusivity)
    this%reconstruction_n_modes = reconstruction_n_modes
    this%independent_recovery_layout = independent_recovery_layout
    this%recovery_component_width = recovery_component_width
    this%reconstruction_component_modes = reconstruction_component_modes
    ! init_from_components resets optional runtime state; restore the ROM-only
    ! capability parsed from the complete case JSON.
    this%adaptive_basis_transform = trim(lower_string(basis_transform)) /= "none"
    this%stream_adjoint = stream_adjoint
    this%adjoint_i_stream = adjoint_i_stream
    this%adaptive_design_pending = this%adaptive_basis_transform
    call json_get_or_default(neko_case%params, &
         'optimization.solver.rom.eddy_viscosity.ratio', rom_eddy_ratio, 0.0_rp)
    call json_get_or_default(neko_case%params, &
         'optimization.solver.rom.memory_closure.enabled', memory_closure_enabled, .false.)
    this%retain_rom_reference = rom_eddy_ratio == -1.0_rp .or. memory_closure_enabled
    call json_get_or_default(neko_case%params, &
         'optimization.solver.rom.spatial_closure.enabled', &
         spatial_closure_enabled, .false.)
    this%retain_spatial_reference = spatial_closure_enabled
    this%rom_reference_ready = .false.
  end subroutine POD_state_recover_init_from_json


  !> Initialize POD state recovery from explicit components.
  !! @param[inout] this POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[in] i_stream Snapshot stride.
  !! @param[in] n_modes Number of POD modes to keep.
  !! @param[in] dtype POD floating-point precision.
  !! @param[in] write_modes Whether Python should persist POD modes.
  !! @param[in] output_reconstruction Whether to output reconstructions.
  !! @param[in] output_control Reconstruction output cadence control.
  !! @param[in] output_value Reconstruction cadence value.
  !! @param[in] debug Optional debug flag.
  !! @param[in] mode_output_precision Optional POD mode output precision.
  !! @param[in] mode_output_format Optional POD mode output format.
  !! @param[in] mode_file_name Optional POD mode output base name.
  !! @param[in] recon_output_precision Optional reconstruction precision.
  !! @param[in] recon_output_format Optional reconstruction output format.
  !! @param[in] recon_file_name Optional reconstruction output base name.
  subroutine POD_state_recover_init_from_components(this, neko_case, &
       i_stream, n_modes, dtype, write_modes, output_reconstruction, &
       output_control, output_value, debug, &
       mode_output_precision, mode_output_format, mode_file_name, &
       recon_output_precision, recon_output_format, recon_file_name, &
       fit_eddy_viscosity, fit_scalar_diffusivity)
    class(POD_state_recover_t), intent(inout), target :: this
    class(case_t), target, intent(inout) :: neko_case
    integer, intent(in) :: i_stream, n_modes
    character(len=*), intent(in) :: dtype
    logical, intent(in) :: write_modes
    logical, intent(in) :: output_reconstruction
    character(len=*), intent(in) :: output_control
    real(kind=rp), intent(in) :: output_value
    logical, intent(in), optional :: debug
    integer, intent(in), optional :: mode_output_precision
    character(len=*), intent(in), optional :: mode_output_format
    character(len=*), intent(in), optional :: mode_file_name
    integer, intent(in), optional :: recon_output_precision
    character(len=*), intent(in), optional :: recon_output_format
    character(len=*), intent(in), optional :: recon_file_name
    logical, intent(in), optional :: fit_eddy_viscosity
    logical, intent(in), optional :: fit_scalar_diffusivity
    integer :: i
    logical :: clip_scalar
    character(len=80) :: str

    this%neko_case => neko_case
    this%enabled = .true.
    if (i_stream .le. 0) call neko_error( &
         'POD state recovery i_stream must be positive')
    if (n_modes .le. 0) call neko_error( &
         'POD state recovery n_modes must be positive')
    this%i_stream = i_stream
    this%n_modes = n_modes
    this%reconstruction_n_modes = n_modes
    this%dtype = adjustl(dtype)
    this%write_modes = write_modes
    this%output_reconstruction = output_reconstruction
    this%recon_output_control = 'never'
    this%recon_output_value = 0.0_rp
    this%recon_time_interval = 0.0_rp
    this%recon_nsteps = 0
    this%recon_output_precision = sp
    this%recon_output_format = 'fld'
    this%recon_file_name = 'pod_reconstruction'
    this%mode_output_precision = sp
    this%mode_output_format = 'fld'
    this%mode_file_name = 'POD_modes'
    this%n_flds = 3
    this%pod_tstep = 0
    this%adjoint_tstep = 0
    ! The adjoint stream follows the forward cadence unless overridden by the
    ! JSON initializer above.
    this%adjoint_i_stream = i_stream
    this%coef => neko_case%fluid%c_Xh

    ! ROM cases use the spatial lift built from the initial/reference velocity
    ! and the native velocity BC list.  It is initialised before the initial
    ! snapshot is streamed so every POD snapshot follows the same convention.
    call json_get_or_default(neko_case%params, &
         'state_recovery.forward_stream.clip_scalar', clip_scalar, .false.)
    call this%rom_lift%init(neko_case, clip_scalar = clip_scalar)
    if (clip_scalar) call neko_log%message( &
         'Forward POD scalar clipping: [0,1] before lift subtraction')

    this%include_scalar = allocated(neko_case%scalars)
    this%include_nut = .false.
    if (present(fit_eddy_viscosity)) this%include_nut = fit_eddy_viscosity
    this%include_gammat = .false.
    this%adaptive_basis_transform = .false.
    this%adaptive_design_pending = .false.
    if (present(fit_scalar_diffusivity)) this%include_gammat = fit_scalar_diffusivity
    this%n_flds = 3 + merge(1, 0, this%include_scalar) + &
         merge(1, 0, this%include_nut) + merge(1, 0, this%include_gammat)

    if (this%include_nut) then
       call neko_registry%add_field(this%coef%dof, 'adjoint_nut', .true.)
       this%nut => neko_registry%get_field('adjoint_nut')
       call field_rzero(this%nut)
    end if
    if (this%include_gammat) then
       call neko_registry%add_field(this%coef%dof, 'adjoint_gammat', .true.)
       this%gammat => neko_registry%get_field('adjoint_gammat')
       call field_rzero(this%gammat)
    end if

    if (present(mode_output_precision)) then
       if (mode_output_precision .ne. sp .and. &
            mode_output_precision .ne. dp) then
          call neko_error('mode_output_precision must be either sp or dp')
       end if
       this%mode_output_precision = mode_output_precision
    end if
    if (present(mode_output_format)) then
       this%mode_output_format = trim(mode_output_format)
    end if
    if (present(mode_file_name)) then
       this%mode_file_name = trim(mode_file_name)
    end if
    if (present(recon_output_precision)) then
      if (recon_output_precision .ne. sp .and. &
           recon_output_precision .ne. dp) then
         call neko_error('recon_output_precision must be either sp or dp')
      end if
      this%recon_output_precision = recon_output_precision
    end if
    if (present(recon_output_format)) then
       this%recon_output_format = trim(recon_output_format)
    end if
    if (present(recon_file_name)) then
       this%recon_file_name = trim(recon_file_name)
    end if

    select case (trim(lower_string(this%dtype)))
    case ('single')
       if (rp .ne. sp) then
          call neko_error("POD dtype single but code not single precision.")
       end if
    case ('double')
       if (rp .ne. dp) then
          call neko_error("POD dtype double but code not double precision.")
       end if
    case default
       call neko_error("Unsupported POD dtype: " // trim(this%dtype))
    end select

    if (this%include_scalar) then
       if (size(neko_case%scalars%scalar_fields) .ne. 1) then
          call neko_error('POD scalar recovery currently supports ' // &
               'exactly one scalar.')
       end if
       this%s => neko_case%scalars%scalar_fields(1)%scalar%s
    else
       nullify(this%s)
    end if

    allocate(this%u_modes(this%n_modes))
    allocate(this%v_modes(this%n_modes))
    allocate(this%w_modes(this%n_modes))
    if (this%include_scalar) allocate(this%s_modes(this%n_modes))
    if (this%include_nut) allocate(this%nut_modes(this%n_modes))
    if (this%include_gammat) allocate(this%gammat_modes(this%n_modes))

    do i = 1, this%n_modes
       write(str, '(A,I0)') "u_mode_", i
       call this%u_modes(i)%init(this%coef%dof, trim(str))

       write(str, '(A,I0)') "v_mode_", i
       call this%v_modes(i)%init(this%coef%dof, trim(str))

       write(str, '(A,I0)') "w_mode_", i
       call this%w_modes(i)%init(this%coef%dof, trim(str))

       if (this%include_scalar) then
          write(str, '(A,I0)') "s_mode_", i
          call this%s_modes(i)%init(this%s%dof, trim(str))
       end if
       if (this%include_nut) then
          write(str, '(A,I0)') "nut_mode_", i
          call this%nut_modes(i)%init(this%coef%dof, trim(str))
       end if
       if (this%include_gammat) then
          write(str, '(A,I0)') "gammat_mode_", i
          call this%gammat_modes(i)%init(this%coef%dof, trim(str))
       end if
    end do

    if (this%output_reconstruction) then
       call this%recon_output%init(trim(this%recon_file_name), 3 + &
            merge(1, 0, this%include_scalar), &
            precision = this%recon_output_precision, &
            path = trim(neko_case%output_directory), &
            format = trim(this%recon_output_format))
       call this%recon_output%fields%assign_to_field(1, neko_case%fluid%u)
       call this%recon_output%fields%assign_to_field(2, neko_case%fluid%v)
       call this%recon_output%fields%assign_to_field(3, neko_case%fluid%w)
       if (this%include_scalar) then
          call this%recon_output%fields%assign_to_field(4, this%s)
       end if

       this%recon_output_control = trim(lower_string(output_control))
       this%recon_output_value = output_value

       select case (this%recon_output_control)
       case ('org')
          this%recon_output_control = 'nsamples'
          if (output_value .gt. 0.0_rp) then
             this%recon_time_interval = (neko_case%time%end_time - &
                  neko_case%time%start_time) / output_value
          end if
       case ('nsamples')
          if (output_value .gt. 0.0_rp) then
             this%recon_time_interval = (neko_case%time%end_time - &
                  neko_case%time%start_time) / output_value
          end if
       case ('simulationtime')
          this%recon_time_interval = output_value
       case ('tsteps')
          this%recon_nsteps = int(output_value)
       case ('never')
       case default
          call neko_error('Unsupported output_control for reconstruction: ' // &
               trim(output_control))
       end select
    end if

    call this%a_interp%init(this%n_modes)
    call this%csv_reader%init('pod_time_coeffs.csv')

    ! Single lifetime streamer: init once, keep open
    call this%dstream%init(this%coef)

    ! Send mesh once
    call this%dstream%stream(this%coef%dof%x%x)
    call this%dstream%stream(this%coef%dof%y%x)
    call this%dstream%stream(this%coef%dof%z%x)

    ! Stream the initial condition before the forward time loop begins.
    call POD_state_recover_stream_fields(this, neko_case)

    ! Control init for root-to-root MPI coordination with Python.
    if (present(debug)) then
       this%ctrl%debug = debug
    end if
    call this%ctrl%init()

    ! Fire an init tick (python might miss it; harmless)
    call this%ctrl%send(MODE_IDLE, PHASE_INIT, 0_int32, 0.0_real64)
    call this%set_n_timesteps(0)

  end subroutine POD_state_recover_init_from_components


  !> Release POD state recovery resources.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_free(this)
    class(POD_state_recover_t), intent(inout) :: this
    integer :: i

    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_STOP, PHASE_ADJ_DONE, 0_int32, &
            0.0_real64)
    end if

    if (allocated(this%u_modes)) then
       do i = 1, size(this%u_modes); call this%u_modes(i)%free(); end do
       deallocate(this%u_modes)
    end if
    if (allocated(this%v_modes)) then
       do i = 1, size(this%v_modes); call this%v_modes(i)%free(); end do
       deallocate(this%v_modes)
    end if
    if (allocated(this%w_modes)) then
       do i = 1, size(this%w_modes); call this%w_modes(i)%free(); end do
       deallocate(this%w_modes)
    end if
    if (allocated(this%s_modes)) then
       do i = 1, size(this%s_modes); call this%s_modes(i)%free(); end do
       deallocate(this%s_modes)
    end if
    if (allocated(this%nut_modes)) then
       do i = 1, size(this%nut_modes); call this%nut_modes(i)%free(); end do
       deallocate(this%nut_modes)
    end if
    if (allocated(this%gammat_modes)) then
       do i = 1, size(this%gammat_modes); call this%gammat_modes(i)%free(); end do
       deallocate(this%gammat_modes)
    end if

    call this%recon_output%free()
    call this%rom_lift%free()
    call this%dstream%free()
    call this%csv_reader%free()
    call this%a_interp%free()
    nullify(this%coef)
    nullify(this%neko_case)

    call this%ctrl%free()

    this%include_scalar = .false.
    this%include_nut = .false.
    this%include_gammat = .false.
    this%pod_tstep = 0
    this%adjoint_tstep = 0
    this%adaptive_design_pending = this%adaptive_basis_transform
    this%mode_output_precision = sp
    this%mode_output_format = 'fld'
    this%mode_file_name = 'POD_modes'
    this%recon_output_precision = sp
    this%recon_output_format = 'fld'
    this%recon_file_name = 'pod_reconstruction'
    nullify(this%s)
    nullify(this%nut)
    nullify(this%gammat)
    this%enabled = .false.
    this%retain_rom_reference = .false.
    this%rom_reference_ready = .false.
  end subroutine POD_state_recover_free


  !> Reset POD state recovery to initial control state.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_reset(this)
    class(POD_state_recover_t), intent(inout) :: this
    integer :: i

    if (.not. this%enabled) return

    ! If we were in adjoint previously, emit ADJ_DONE once on reset
    if (this%ctrl%inited .and. this%adjoint_started) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_DONE, 0_int32, &
            0.0_real64)
    end if

    this%adjoint_started = .false.
    this%adj_running_sent = .false.
    this%pod_tstep = 0
    this%adjoint_tstep = 0
    ! Each subsequent FOM/ROM lifecycle begins with a fresh mapped design
    ! message.  Python clears adaptive_chi after ADJ_DONE and expects this
    ! field before the next forward snapshot batch.
    this%adaptive_design_pending = this%adaptive_basis_transform

    call this%set_n_timesteps(0)

    ! The ROM refresh happens after reset. Retain the already received modes
    ! and coefficient table for that refresh only; restore() still receives
    ! fresh modes before reconstructing the next full-order adjoint.
    if ((this%retain_rom_reference .or. this%retain_spatial_reference) .and. &
         this%rom_reference_ready) then
       this%have_received_modes = .true.
       return
    end if
    this%have_received_modes = .false.
    do i = 1, this%n_modes
       call field_rzero(this%u_modes(i))
       call field_rzero(this%v_modes(i))
       call field_rzero(this%w_modes(i))
       if (this%include_scalar) call field_rzero(this%s_modes(i))
       if (this%include_nut) call field_rzero(this%nut_modes(i))
       if (this%include_gammat) call field_rzero(this%gammat_modes(i))
    end do

  end subroutine POD_state_recover_reset

  subroutine POD_state_recover_stream_fields(this, neko_case)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    type(field_t), pointer :: u, v, w, s
    integer :: n

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w
    if (this%include_scalar) s => this%s
    n = u%dof%size()

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(u%x, u%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(v%x, v%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(w%x, w%x_d, n, DEVICE_TO_HOST, sync = .true.)
       if (this%include_scalar) then
          call device_memcpy(s%x, s%x_d, n, DEVICE_TO_HOST, sync = .true.)
       end if
    end if

    if (this%rom_lift%enabled) then
       if (this%include_scalar) then
          call this%rom_lift%stream_homogeneous(this%dstream, u, v, w, s)
       else
          call this%rom_lift%stream_homogeneous(this%dstream, u, v, w)
       end if
    else
       call this%dstream%stream(u%x)
       call this%dstream%stream(v%x)
       call this%dstream%stream(w%x)
       if (this%include_scalar) call this%dstream%stream(s%x)
    end if
  end subroutine POD_state_recover_stream_fields


  !> Stream forward state for POD updates.
  !! @param[inout] this POD state recovery instance.
  subroutine POD_state_recover_save(this)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), pointer :: neko_case
    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('POD state recovery is not associated with a case.')
    end if
    neko_case => this%neko_case

    ! A new forward pass invalidates the previous POD reference.
    this%rom_reference_ready = .false.
    this%pod_tstep = this%pod_tstep + 1
    call this%set_n_timesteps(max(this%get_n_timesteps(), this%pod_tstep))
    if (mod(this%pod_tstep, this%i_stream) .ne. 0) return

    call neko_log%message(" ")
    call neko_log%message("----------------")
    call neko_log%message("Streaming fields")
    call neko_log%message("----------------")
    call neko_log%message(" ")

    call profiler_start_region("POD save")

    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_FORWARD, PHASE_FWD_RUNNING, &
            int(this%pod_tstep, int32), &
            real(neko_case%time%t - neko_case%time%start_time, real64))
    end if

    if (this%adaptive_basis_transform .and. this%adaptive_design_pending) then
       ! The design is created after simulation%init, so this field cannot be
       ! sent during the initial mesh/IC handshake.  At the first forward
       ! snapshot it is mapped and stationary for the entire lifecycle.
       block
          type(field_t), pointer :: chi
          integer :: chi_n
          chi => neko_registry%get_field('brinkman_amplitude')
          chi_n = chi%dof%size()
          if (NEKO_BCKND_DEVICE .eq. 1) then
             call device_memcpy(chi%x, chi%x_d, chi_n, DEVICE_TO_HOST, sync=.true.)
          end if
          call this%dstream%stream(chi%x)
          this%adaptive_design_pending = .false.
          nullify(chi)
       end block
    end if

    call POD_state_recover_stream_fields(this, neko_case)

    call profiler_end_region("POD save")
  end subroutine POD_state_recover_save

  !> Stream a physical adjoint snapshot without retaining the trajectory.
  !! The Python peer receives PHASE_ADJ_SNAPSHOT and maintains a separate
  !! incremental POD.  This hook is opt-in and therefore harmless for all
  !! existing POD cases.
  subroutine POD_state_recover_save_adjoint(this, u, v, w, scalar, time_value)
    class(POD_state_recover_t), intent(inout) :: this
    type(field_t), intent(inout), target :: u, v, w
    type(field_t), intent(inout), optional, target :: scalar
    real(kind=rp), intent(in) :: time_value
    integer :: n
    type(field_t), pointer :: up, vp, wp, sp

    up => u
    vp => v
    wp => w
    ! Associate the optional scalar on both host and accelerator paths.  The
    ! old code only associated it inside the device branch.
    if (present(scalar)) sp => scalar

    if (.not. this%enabled .or. .not. this%stream_adjoint) return
    this%adjoint_tstep = this%adjoint_tstep + 1
    if (mod(this%adjoint_tstep, this%adjoint_i_stream) .ne. 0) return

    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_SNAPSHOT, &
            int(this%adjoint_tstep, int32), real(time_value, real64))
    end if

    n = up%dof%size()
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(up%x, up%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(vp%x, vp%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(wp%x, wp%x_d, n, DEVICE_TO_HOST, sync = .true.)
       if (present(scalar)) then
          call device_memcpy(sp%x, sp%x_d, n, DEVICE_TO_HOST, sync = .true.)
       end if
    end if
    call this%dstream%stream(up%x)
    call this%dstream%stream(vp%x)
    call this%dstream%stream(wp%x)
    if (present(scalar)) call this%dstream%stream(sp%x)
  end subroutine POD_state_recover_save_adjoint


  !> Reconstruct and restore state from POD during adjoint.
  !! @param[inout] this POD state recovery instance.
  !! @param[in] tstep Forward-state index to restore.
  subroutine POD_state_recover_restore(this, tstep)
    class(POD_state_recover_t), intent(inout) :: this
    integer, intent(in) :: tstep
    class(case_t), pointer :: neko_case
    type(time_state_t) :: time
    type(time_state_t) :: time_out
    real(kind=rp) :: t_pod
    integer :: n_case_timesteps

    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('POD state recovery is not associated with a case.')
    end if
    neko_case => this%neko_case

    n_case_timesteps = nint((neko_case%time%end_time - &
         neko_case%time%start_time) / neko_case%time%dt)
    time = neko_case%time
    time%tstep = tstep
    time%t = neko_case%time%end_time - &
         real(n_case_timesteps - tstep, rp) * neko_case%time%dt

    ! First restore() call is the phase boundary forward->adjoint
    if (.not. this%have_received_modes) then
       call POD_state_recover_receive_modes(this, time)
    end if

    ! Emit ADJ_RUNNING only once (avoid flooding SST)
    if (this%ctrl%inited .and. .not. this%adj_running_sent) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_RUNNING, &
            int(time%tstep, int32), real(time%t, real64))
       this%adj_running_sent = .true.
    end if

    call profiler_start_region("POD restore")
    t_pod = time%t - time%start_time
    call interpolate_time_coeffs_vec(this%a_interp, this%time_coefs, t_pod)
    call reconstruct_from_coeffs(this, neko_case, this%a_interp)
    if (this%output_reconstruction) then
       if (recon_should_output(this, time, time_out)) then
          call this%recon_output%sample(time_out%t)
       end if
    end if
    call profiler_end_region("POD restore")
  end subroutine POD_state_recover_restore

  !> Receive POD modes at the forward-to-adjoint boundary.
  !! @param[inout] this POD state recovery instance.
  !! @param[in] time Target time state.
  subroutine POD_state_recover_receive_modes(this, time)
    class(POD_state_recover_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    integer :: i, ierr, n_lines, nrows, ncols, n
    integer(int32) :: mode_cmd, phase_cmd

    call profiler_start_region("POD receive modes")

    if (this%ctrl%inited) then
      call this%ctrl%send(MODE_FORWARD, PHASE_FWD_DONE, &
           int(time%tstep, int32), real(time%t, real64))

      mode_cmd  = MODE_FORWARD
      phase_cmd = PHASE_FWD_DONE

      ! BLOCK until Python says "go adjoint"
      call this%ctrl%receive(mode_cmd, phase_cmd)

      if (mode_cmd /= MODE_ADJOINT) then
         call neko_error('Expected MODE_ADJOINT from Python at ' // &
              'forward-to-adjoint boundary.')
      end if
    end if

    this%adjoint_started = .true.

    ! Receive modes (Python streams after sending cmd)
    do i = 1, this%n_modes
       call this%dstream%recieve(this%u_modes(i)%x)
       call this%dstream%recieve(this%v_modes(i)%x)
       call this%dstream%recieve(this%w_modes(i)%x)
       if (this%include_scalar) then
          call this%dstream%recieve(this%s_modes(i)%x)
       end if
       if (this%include_nut) call this%dstream%recieve(this%nut_modes(i)%x)
       if (this%include_gammat) call this%dstream%recieve(this%gammat_modes(i)%x)
    end do

    ! Move modes back to GPU
    n = this%u_modes(1)%dof%size()
    if (NEKO_BCKND_DEVICE .eq. 1) then
       do i = 1, this%n_modes
          call device_memcpy(this%u_modes(i)%x, this%u_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          call device_memcpy(this%v_modes(i)%x, this%v_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          call device_memcpy(this%w_modes(i)%x, this%w_modes(i)%x_d, n, &
               HOST_TO_DEVICE, sync = .true.)
          if (this%include_scalar) then
             call device_memcpy(this%s_modes(i)%x, this%s_modes(i)%x_d, &
                  n, HOST_TO_DEVICE, sync = .true.)
          end if
          if (this%include_nut) then
             call device_memcpy(this%nut_modes(i)%x, this%nut_modes(i)%x_d, &
                  n, HOST_TO_DEVICE, sync = .true.)
          end if
          if (this%include_gammat) then
             call device_memcpy(this%gammat_modes(i)%x, this%gammat_modes(i)%x_d, &
                  n, HOST_TO_DEVICE, sync = .true.)
          end if
       end do
    end if

    ! Read CSV once
    n_lines = csv_file_count_lines(this%csv_reader)
    nrows = n_lines - 1
    ncols = 1 + this%n_modes
    call this%time_coefs%init(nrows, ncols)
    call csv_io_trace('before matrix read', this%csv_reader%get_fname(), .true.)
    call this%csv_reader%read(this%time_coefs)
    call csv_io_trace('after matrix read', this%csv_reader%get_fname(), .false.)

    call MPI_Allreduce(MPI_IN_PLACE, this%time_coefs%x, &
         this%time_coefs%size(), mpi_real_precision, MPI_SUM, &
         neko_comm, ierr)

    this%have_received_modes = .true.
    this%rom_reference_ready = this%retain_rom_reference .or. &
         this%retain_spatial_reference
    call profiler_end_region("POD receive modes")
  end subroutine POD_state_recover_receive_modes

  !> Project the current physical POD reconstruction into the final ROM
  !! dictionary.  The ROM caller solves its Gram system.  No ADIOS changes,
  !! spatial snapshot replay or assumptions about signs/rotations/recycling.
  subroutine POD_state_recover_project_rom_reference(this, basis, weights, &
       scalar_weight, lift, times, rhs, expected_rank)
    class(POD_state_recover_t), intent(inout) :: this
    real(kind=rp), intent(in) :: basis(:,:), weights(:), scalar_weight
    type(rom_lift_t), intent(inout) :: lift
    real(kind=rp), allocatable, intent(out) :: times(:), rhs(:,:)
    integer, intent(in), optional :: expected_rank
    real(kind=rp), allocatable :: overlap(:,:), weighted(:)
    integer :: n, r, m, i, j, c, nf, nt, ierr
    real(kind=rp) :: w

    if (.not. this%rom_reference_ready) call neko_error( &
         'ROM temporal closure fit requires the current streamed forward POD')
    if (.not. this%rom_lift%enabled .or. .not. lift%enabled) call neko_error( &
         'ROM eddy viscosity fit requires both affine lifts')
    n = size(weights); r = size(basis,2); m = this%n_modes
    if (present(expected_rank)) then
       if (m /= expected_rank) call neko_error( &
            'memory closure requires recovery rank equal to the ROM forward rank')
    end if
    nf = 3
    if (this%include_scalar) nf = 4
    if (size(basis,1) /= n*nf .or. r < 1 .or. m < 1) &
         call neko_error('ROM eddy viscosity reference basis shape mismatch')
    if (this%include_scalar .neqv. lift%scalar_enabled) &
         call neko_error('ROM eddy viscosity reference scalar mismatch')
    nt = this%time_coefs%get_nrows()
    if (nt < 2 .or. this%time_coefs%get_ncols() /= m+1) &
         call neko_error('ROM eddy viscosity reference coefficient shape mismatch')
    allocate(overlap(r,m+1), weighted(n), times(nt), rhs(r,nt))
    overlap = 0.0_rp
    ! The mode host arrays were populated by the existing receive path;
    ! explicitly synchronise the lifts, which were constructed on-device.
    call this%rom_lift%sync_host()
    call lift%sync_host()
    do i = 1, r
       do c = 1, nf
          w = 1.0_rp
          if (c == 4) w = scalar_weight
          weighted = w * weights * basis((c-1)*n+1:c*n,i)
          if (c <= 3) then
             overlap(i,m+1) = overlap(i,m+1) + sum(weighted * &
                  reshape(this%rom_lift%velocity(c)%x - lift%velocity(c)%x, [n]))
          else
             overlap(i,m+1) = overlap(i,m+1) + sum(weighted * &
                  reshape(this%rom_lift%scalar%x - lift%scalar%x, [n]))
          end if
          do j = 1, m
             select case (c)
             case (1)
                overlap(i,j) = overlap(i,j) + sum(weighted * reshape(this%u_modes(j)%x, [n]))
             case (2)
                overlap(i,j) = overlap(i,j) + sum(weighted * reshape(this%v_modes(j)%x, [n]))
             case (3)
                overlap(i,j) = overlap(i,j) + sum(weighted * reshape(this%w_modes(j)%x, [n]))
             case (4)
                overlap(i,j) = overlap(i,j) + sum(weighted * reshape(this%s_modes(j)%x, [n]))
             end select
          end do
       end do
    end do
    call MPI_Allreduce(MPI_IN_PLACE, overlap, size(overlap), &
         mpi_real_precision, MPI_SUM, neko_comm, ierr)
    times = this%time_coefs%x(:,1)
    rhs = matmul(overlap(:,1:m), transpose(this%time_coefs%x(:,2:m+1)))
    do j = 1, nt
       rhs(:,j) = rhs(:,j) + overlap(:,m+1)
    end do
    this%rom_reference_ready = .false.
    this%rom_reference_ready = .false.
  end subroutine POD_state_recover_project_rom_reference

  !> Copy the ordinary instantaneous POD representation retained by recovery.
  !! The returned modes are the homogeneous velocity/scalar modes exactly as
  !! received from the Python POD peer; columns of coefficients correspond to
  !! those modes and `times` comes from the same streamed coefficient table.
  !! This accessor deliberately does not form time derivatives or a closure.
  subroutine POD_state_recover_get_spatial_pod_reference(this, modes, times, &
       coefficients, has_scalar)
    class(POD_state_recover_t), intent(inout) :: this
    real(kind=rp), allocatable, optional, intent(out) :: modes(:,:)
    real(kind=rp), allocatable, intent(out) :: times(:), coefficients(:,:)
    logical, intent(out) :: has_scalar
    integer :: n, nf, nt, m, i

    if (.not. this%have_received_modes) call neko_error( &
         'spatial POD reference requested before ordinary POD modes were received')
    if (this%n_modes < 1 .or. this%time_coefs%get_nrows() < 1 .or. &
         this%time_coefs%get_ncols() /= this%n_modes + 1) call neko_error( &
         'ordinary POD modes and coefficient table have inconsistent dimensions')
    n = size(this%u_modes(1)%x)
    nf = 3
    if (this%include_scalar) nf = 4
    nt = this%time_coefs%get_nrows()
    m = this%n_modes
    allocate(times(nt), coefficients(nt,m))
    ! The direct-snapshot closure needs only the small time table.  Keep
    ! the old optional packed host output for callers that explicitly need it.
    if (present(modes)) then
       allocate(modes(n*nf,m))
       do i = 1, m
          modes(1:n,i) = reshape(this%u_modes(i)%x, [n])
          modes(n+1:2*n,i) = reshape(this%v_modes(i)%x, [n])
          modes(2*n+1:3*n,i) = reshape(this%w_modes(i)%x, [n])
          if (this%include_scalar) &
               modes(3*n+1:4*n,i) = reshape(this%s_modes(i)%x, [n])
       end do
    end if
    times = this%time_coefs%x(:,1)
    coefficients = this%time_coefs%x(:,2:m+1)
    has_scalar = this%include_scalar
    this%rom_reference_ready = .false.
  end subroutine POD_state_recover_get_spatial_pod_reference

  !> Form a homogeneous state from the already resident recovery modes.
  !! This uses the complete recovery rank, independent of the truncated
  !! reconstruction used in the full spatial adjoint. No solver fields,
  !! lift, or POD lifecycle state are changed.
  subroutine POD_state_recover_combine_spatial_pod_modes(this, coefficients, velocity, scalar)
    class(POD_state_recover_t), intent(in) :: this
    real(kind=rp), intent(in) :: coefficients(:)
    type(vector_t), intent(inout) :: velocity(3)
    type(vector_t), optional, intent(inout) :: scalar
    integer :: j, c, n

    if (.not. this%have_received_modes .or. size(coefficients) /= this%n_modes) &
         call neko_error('spatial POD combination requires the current recovery modes')
    if (present(scalar) .neqv. this%include_scalar) &
         call neko_error('spatial POD combination scalar mismatch')
    n = this%u_modes(1)%dof%size()
    do c = 1, 3
       if (velocity(c)%size() /= n) call neko_error('spatial POD combination size mismatch')
       call vector_rzero(velocity(c))
    end do
    if (present(scalar)) then
       if (scalar%size() /= n) call neko_error('spatial POD combination scalar size mismatch')
       call vector_rzero(scalar)
    end if
    do j = 1, this%n_modes
       if (coefficients(j) == 0.0_rp) cycle
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_add2s2(velocity(1)%x_d,this%u_modes(j)%x_d,coefficients(j),n)
          call device_add2s2(velocity(2)%x_d,this%v_modes(j)%x_d,coefficients(j),n)
          call device_add2s2(velocity(3)%x_d,this%w_modes(j)%x_d,coefficients(j),n)
          if (present(scalar)) &
               call device_add2s2(scalar%x_d,this%s_modes(j)%x_d,coefficients(j),n)
       else
          velocity(1)%x = velocity(1)%x + coefficients(j)*reshape(this%u_modes(j)%x,[n])
          velocity(2)%x = velocity(2)%x + coefficients(j)*reshape(this%v_modes(j)%x,[n])
          velocity(3)%x = velocity(3)%x + coefficients(j)*reshape(this%w_modes(j)%x,[n])
          if (present(scalar)) scalar%x = scalar%x + coefficients(j)*reshape(this%s_modes(j)%x,[n])
       end if
    end do
  end subroutine POD_state_recover_combine_spatial_pod_modes

  logical function recon_should_output(this, time, time_out)
    class(POD_state_recover_t), intent(in) :: this
    type(time_state_t), intent(in) :: time
    type(time_state_t), intent(out) :: time_out
    real(kind=rp) :: t_rel, tol, interval

    recon_should_output = .false.
    time_out = time
    time_out%t = time%start_time + real(time%tstep, rp) * time%dt

    select case (this%recon_output_control)
    case ('tsteps')
       if (this%recon_nsteps .gt. 0) then
          recon_should_output = mod(time%tstep, this%recon_nsteps) .eq. 0
       end if
    case ('simulationtime', 'nsamples')
       interval = this%recon_time_interval
       if (interval .gt. 0.0_rp) then
          t_rel = time_out%t - time%start_time
          tol = 0.1_rp * abs(time%dt)
          recon_should_output = abs(t_rel - nint(t_rel / interval) * interval) &
               .le. tol
       end if
    case ('never')
       recon_should_output = .false.
    case default
       recon_should_output = .false.
    end select
  end function recon_should_output

  integer function precision_from_string(str, name) result(precision)
    character(len=*), intent(in) :: str
    character(len=*), intent(in) :: name

    select case (trim(lower_string(str)))
    case ('sp', 'single')
       precision = sp
    case ('dp', 'double')
       precision = dp
    case default
       call neko_error('Invalid ' // trim(name) // '. Expected ''sp'', ' // &
            '''dp'', ''single'', or ''double''.')
    end select
  end function precision_from_string

  pure function lower_string(str) result(out)
    character(len=*), intent(in) :: str
    character(len=len(str)) :: out
    integer :: i, c

    do i = 1, len(str)
       c = iachar(str(i:i))
       if (c >= iachar('A') .and. c <= iachar('Z')) then
          out(i:i) = achar(c + 32)
       else
          out(i:i) = str(i:i)
       end if
    end do
  end function lower_string


  function csv_file_count_lines(file_in) result(n)
    class(file_t), intent(in) :: file_in
    integer :: n
    integer :: ierr, file_unit
    character(len=256) :: iomsg
    character(len=1024) :: fname

    fname = trim(file_in%get_fname())
    call csv_io_trace('before line count', fname, .true.)
    open(file = trim(fname), status = 'old', newunit = file_unit, &
         iostat = ierr, iomsg = iomsg)
    if (ierr .ne. 0) then
       call csv_io_trace('line count open failed', fname, .false., ierr)
       call neko_error('Error opening CSV file ' // trim(fname) // ': ' // &
            trim(iomsg))
    end if

    rewind(file_unit, iostat = ierr, iomsg = iomsg)
    if (ierr .ne. 0) then
       call csv_io_trace('line count rewind failed', fname, .false., ierr, &
            file_unit)
       call neko_error('Error rewinding CSV file ' // trim(fname) // ': ' // &
            trim(iomsg))
    end if

    n = 0
    do
       read(file_unit, *, iostat = ierr, iomsg = iomsg)
       if (ierr .eq. iostat_end) exit
       if (ierr .ne. 0) then
          call csv_io_trace('line count read failed', fname, .false., ierr, &
               file_unit)
          call neko_error('Error counting CSV lines in ' // trim(fname) // &
               ': ' // trim(iomsg))
       end if
       n = n + 1
    end do
    close(unit = file_unit, iostat = ierr, iomsg = iomsg)
    if (ierr .ne. 0) then
       call csv_io_trace('line count close failed', fname, .false., ierr, &
            file_unit)
       call neko_error('Error closing CSV file ' // trim(fname) // ': ' // &
            trim(iomsg))
    end if
    call csv_io_trace('after line count', fname, .false., ierr, file_unit)
  end function csv_file_count_lines

  subroutine csv_io_trace(stage, fname, before, operation_iostat, unit)
    character(len=*), intent(in) :: stage, fname
    logical, intent(in) :: before
    integer, intent(in), optional :: operation_iostat, unit
    character(len=32) :: trace_setting
    character(len=1024) :: unit_name
    character(len=1024) :: logger_file, logger_name, logger_inquired_name
    integer :: env_len, inquiry_iostat, trace_unit
    integer :: logger_len, logger_iostat
    logical :: opened, logger_opened, logger_inquired_opened

    if (pe_rank .ne. 0) return
    call get_environment_variable('NEKO_TOP_IO_TRACE', trace_setting, &
         length = env_len)
    if (env_len .le. 0 .or. trim(trace_setting) .eq. '0' .or. &
         trim(trace_setting) .eq. 'false' .or. &
         trim(trace_setting) .eq. 'off') return

    unit_name = '<not queried>'
    trace_unit = -huge(trace_unit)
    opened = .false.
    inquiry_iostat = 0
    if (present(unit)) then
       trace_unit = unit
       inquire(unit = unit, opened = opened, name = unit_name, &
            iostat = inquiry_iostat)
    else
       inquire(file = trim(fname), number = trace_unit, opened = opened, &
            name = unit_name, iostat = inquiry_iostat)
    end if

    if (before) then
       logger_file = '<stdout>'
       call get_environment_variable('NEKO_LOG_FILE', logger_file, &
            length = logger_len)
       trace_logger_unit = -huge(trace_logger_unit)
       trace_logger_file = '<stdout>'
       trace_logger_name_before = '<unknown>'
       trace_logger_captured = .false.
       logger_opened = .false.
       logger_name = '<unknown>'
       logger_inquired_name = '<unknown>'
       logger_inquired_opened = .false.
       logger_iostat = -huge(logger_iostat)
       if (logger_len .gt. 0) then
          trace_logger_file = logger_file
          inquire(file = trim(logger_file), number = trace_logger_unit, &
               opened = logger_inquired_opened, name = logger_inquired_name, &
               iostat = logger_iostat)
          if (logger_iostat .eq. 0) then
             logger_opened = logger_inquired_opened
             logger_name = logger_inquired_name
             if (logger_opened) then
                trace_logger_captured = .true.
                trace_logger_name_before = logger_name
             end if
          end if
       else
          trace_logger_unit = output_unit
          trace_logger_file = '<stdout>'
          inquire(unit = output_unit, opened = logger_inquired_opened, &
               name = logger_inquired_name, &
               iostat = logger_iostat)
          if (logger_iostat .eq. 0) then
             logger_opened = logger_inquired_opened
             logger_name = logger_inquired_name
             if (logger_opened) then
                trace_logger_captured = .true.
                trace_logger_name_before = logger_name
             end if
          end if
       end if
    else
       logger_file = trace_logger_file
       logger_name = '<uncaptured>'
       logger_opened = .false.
       logger_iostat = -huge(logger_iostat)
       if (trace_logger_captured) then
          logger_inquired_name = '<unknown>'
          logger_inquired_opened = .false.
          inquire(unit = trace_logger_unit, opened = logger_inquired_opened, &
               name = logger_inquired_name, iostat = logger_iostat)
          if (logger_iostat .eq. 0) then
             logger_opened = logger_inquired_opened
             logger_name = logger_inquired_name
          end if
       else
          logger_iostat = -1
       end if
    end if
    write(error_unit, *) 'NEKO_TOP_IO_TRACE phase=', trim(stage), &
         ' file=', trim(fname), ' unit_name=', trim(unit_name), &
         ' unit=', trace_unit, ' opened=', opened, &
         ' inquire_iostat=', inquiry_iostat, &
         ' logger_file=', trim(logger_file), &
         ' logger_name_before=', trim(trace_logger_name_before), &
         ' logger_name_after=', trim(logger_name), &
         ' logger_unit=', trace_logger_unit, &
         ' logger_opened=', logger_opened, &
         ' logger_iostat=', logger_iostat
    if (present(operation_iostat)) then
       write(error_unit, *) 'NEKO_TOP_IO_TRACE operation_iostat=', &
            operation_iostat
    end if
    flush(error_unit)
  end subroutine csv_io_trace


  subroutine find_bracket_time(i0, i1, time_coefs, tq)
    integer, intent(out)       :: i0, i1
    type(matrix_t), intent(in) :: time_coefs
    real(kind=rp), intent(in)  :: tq
    integer :: lo, hi, mid
    real(kind=rp) :: tm

    lo = 1
    hi = time_coefs%get_nrows()

    do while (hi - lo > 1)
       mid = (lo + hi) / 2
       tm = time_coefs%x(mid, 1)
       if (tm <= tq) then
          lo = mid
       else
          hi = mid
       end if
    end do

    i0 = lo
    i1 = lo + 1
  end subroutine find_bracket_time


  subroutine interpolate_time_coeffs_vec(a_out, time_coefs, tq)
    type(vector_t), intent(inout) :: a_out
    type(matrix_t), intent(in)    :: time_coefs
    real(kind=rp), intent(in)     :: tq
    integer :: nrows, ncols, j, i0, i1
    real(kind=rp) :: t0, t1, w

    nrows = time_coefs%get_nrows()
    ncols = time_coefs%get_ncols()

    if (ncols < 2) call neko_error("time_coefs must have (t + coeffs) columns")
    if (size(a_out%x) /= ncols-1) call neko_error("a_out wrong size")

    if (tq <= time_coefs%x(1,1)) then
       do j = 1, ncols-1
          a_out%x(j) = time_coefs%x(1, j+1)
       end do
       return
    end if

    if (tq >= time_coefs%x(nrows,1)) then
       do j = 1, ncols-1
          a_out%x(j) = time_coefs%x(nrows, j+1)
       end do
       return
    end if

    call find_bracket_time(i0, i1, time_coefs, tq)
    t0 = time_coefs%x(i0,1)
    t1 = time_coefs%x(i1,1)

    if (abs(t1 - t0) < tiny(1.0_rp)) then
       w = 0.0_rp
    else
       w = (tq - t0) / (t1 - t0)
    end if

    do j = 1, ncols-1
       a_out%x(j) = (1.0_rp - w) * time_coefs%x(i0, j+1) + &
            w * time_coefs%x(i1, j+1)
    end do
  end subroutine interpolate_time_coeffs_vec


  subroutine reconstruct_from_coeffs(this, neko_case, a)
    class(POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout)              :: neko_case
    type(vector_t), intent(in)                :: a
    integer :: j
    type(field_t), pointer :: u, v, w, s

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w
    if (this%include_scalar) s => this%s
    if (this%include_nut) then
       this%nut => neko_registry%get_field('adjoint_nut')
    end if
    if (this%include_gammat) then
       this%gammat => neko_registry%get_field('adjoint_gammat')
    end if

    ! The streamed forward POD represents the homogeneous state q-q_L.
    ! Restore the same spatial lift used by the streamer before handing the
    ! state back to Neko.  The scalar fallback remains for non-ROM legacy POD
    ! cases that still configure state_recovery.forward_lift.
    if (this%rom_lift%enabled) then
       call field_copy(u, this%rom_lift%velocity(1))
       call field_copy(v, this%rom_lift%velocity(2))
       call field_copy(w, this%rom_lift%velocity(3))
    else
       call field_cfill(u, this%forward_lift(1))
       call field_cfill(v, this%forward_lift(2))
       call field_cfill(w, this%forward_lift(3))
    end if
    if (this%include_scalar) then
       if (this%rom_lift%scalar_enabled) then
          call field_copy(s, this%rom_lift%scalar)
       else
          call field_rzero(s)
       end if
    end if
    if (this%include_nut) call field_rzero(this%nut)
    if (this%include_gammat) call field_rzero(this%gammat)

    ! Retain all streamed modes for closure assembly, but reconstruct only
    ! the leading modes for the regularised full spatial adjoint.
    if (this%independent_recovery_layout) then
       if (.not. this%include_scalar .or. this%recovery_component_width < 1 .or. &
            this%reconstruction_component_modes < 1 .or. &
            this%reconstruction_component_modes > this%recovery_component_width .or. &
            this%n_modes /= 2 * this%recovery_component_width .or. &
            size(a%x) /= this%n_modes) call neko_error( &
            'independent FOM reconstruction has inconsistent component ranks')
       ! The mode stream is [V slots, S slots], with each block padded to the
       ! configured per-field width.  Reconstruct each physical field from
       ! its own coefficient and mode range.
       do j = 1, this%reconstruction_component_modes
          call field_add2s2(u, this%u_modes(j), a%x(j))
          call field_add2s2(v, this%v_modes(j), a%x(j))
          call field_add2s2(w, this%w_modes(j), a%x(j))
          call field_add2s2(s, this%s_modes(this%recovery_component_width+j), &
               a%x(this%recovery_component_width+j))
       end do
    else
       do j = 1, this%reconstruction_n_modes
          call field_add2s2(u, this%u_modes(j), a%x(j))
          call field_add2s2(v, this%v_modes(j), a%x(j))
          call field_add2s2(w, this%w_modes(j), a%x(j))
          if (this%include_scalar) then
             call field_add2s2(s, this%s_modes(j), a%x(j))
          end if
          if (this%include_nut) then
             call field_add2s2(this%nut, this%nut_modes(j), a%x(j))
          end if
          if (this%include_gammat) then
             call field_add2s2(this%gammat, this%gammat_modes(j), a%x(j))
          end if
       end do
    end if
  end subroutine reconstruct_from_coeffs

end module simulation_POD_state_recover
