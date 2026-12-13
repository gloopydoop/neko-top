!> @file URANS_POD_state_recover.f90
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
!> @brief Fixed-window URANS-POD state recovery using in-situ statistics.
module simulation_URANS_POD_state_recover
  use num_types, only: rp, sp, dp
  use case, only: case_t
  use json_file_module, only: json_file
  use json_utils, only: json_get, json_get_or_default, json_extract_item
  use field, only: field_t
  use registry, only: neko_registry
  use file, only: file_t
  use matrix, only: matrix_t
  use field_output, only: field_output_t
  use coefs, only: coef_t
  use data_streamer, only: data_streamer_t
  use rom_lift, only: rom_lift_t
  use profiler, only: profiler_start_region, profiler_end_region
  use state_recover, only: state_recover_t
  use time_state, only: time_state_t
  use logger, only : neko_log
  use comm, only: neko_comm, mpi_real_precision, pe_rank
  use mpi_f08, only: MPI_Allreduce, MPI_IN_PLACE, MPI_SUM, MPI_MAX, &
       MPI_INTEGER4, MPI_COMM_WORLD, MPI_Abort
  use gs_ops, only: GS_OP_ADD

  use neko_config, only: NEKO_BCKND_DEVICE
  use device, only: DEVICE_TO_HOST, device_memcpy, HOST_TO_DEVICE
  use utils, only: neko_error
  use vector, only: vector_t
  use field_math, only: field_col3, &
       field_cmult, field_rzero, field_add2s2, field_copy, field_sub2
  use math, only: col2

  use neko_ctrl_mod, only: ctrl_stream_t, &
       MODE_IDLE, MODE_FORWARD, MODE_ADJOINT, MODE_STOP, &
       PHASE_INIT, PHASE_FWD_INITIAL, PHASE_FWD_RUNNING, PHASE_FWD_DONE, &
       PHASE_ADJ_RUNNING, PHASE_ADJ_DONE, PHASE_ADJ_SNAPSHOT
  use, intrinsic :: iso_fortran_env, only: int32, real64, error_unit, &
       output_unit, iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none
  private

  integer, parameter :: MOM_U = 1, MOM_V = 2, MOM_W = 3, MOM_S = 4
  integer, parameter :: MOM_UU = 5, MOM_VV = 6, MOM_WW = 7
  integer, parameter :: MOM_UV = 8, MOM_UW = 9, MOM_VW = 10
  integer, parameter :: MOM_US = 11, MOM_VS = 12, MOM_WS = 13, MOM_SS = 14
  integer, parameter :: N_WINDOW_MOMENTS = 14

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
  !> URANS-POD state recovery implementation for forward/adjoint runs.
  type, public, extends(state_recover_t) :: URANS_POD_state_recover_t
     private

     logical :: enabled = .true.

     integer :: n_modes
     integer :: n_flds = 3
     integer :: pod_tstep = 0
     integer :: window_steps = 0
     integer :: window_step = 0
     integer :: window_count = 0
     real(kind=rp) :: window_duration = 0.0_rp
     character(len=16) :: averaging_method = 'constant'
     type(field_t), allocatable :: moments(:)
     type(field_t), allocatable :: alpha_cov(:)
     type(field_t), allocatable :: deltas(:)
     type(field_t) :: moment_tmp
     real(kind=rp) :: alpha_mean = 0.0_rp
     logical :: include_scalar = .false.
     logical :: include_nut = .false.
     logical :: include_gammat = .false.
     logical :: rom_closure_enabled = .false.
     logical :: rom_basis_enabled = .false.
     logical :: fom_closure_enabled = .false.
     logical :: direct_closure_enabled = .false.
     logical :: rom_mean_enabled = .false.
     logical :: stream_adjoint = .false.
     integer :: adjoint_i_stream = 1
     integer :: adjoint_tstep = 0
     real(kind=rp), allocatable :: rom_closure_times(:)
     type(field_t), allocatable :: rom_closure_fields(:)
     integer :: rom_closure_outer_id = -1
     character(len=16) :: dtype = "double"
     type(coef_t), pointer :: coef => null()
     type(rom_lift_t) :: rom_lift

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
     logical :: adjoint_started = .false.
     logical :: adj_running_sent = .false.
   contains
     procedure, public, pass(this) :: init => URANS_POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_json => &
          URANS_POD_state_recover_init_from_json
     procedure, public, pass(this) :: init_from_components => &
          URANS_POD_state_recover_init_from_components
     procedure, public, pass(this) :: free => URANS_POD_state_recover_free
     procedure, public, pass(this) :: reset => URANS_POD_state_recover_reset
     procedure, public, pass(this) :: save => URANS_POD_state_recover_save
     procedure, public, pass(this) :: capture_initial => &
          URANS_POD_state_recover_capture_initial
     procedure, public, pass(this) :: restore => URANS_POD_state_recover_restore
     procedure, public, pass(this) :: save_adjoint => &
          URANS_POD_state_recover_save_adjoint
     procedure, public, pass(this) :: receive_rom_basis_header => &
          URANS_POD_state_recover_receive_rom_basis_header
     procedure, public, pass(this) :: receive_rom_basis_field => &
          URANS_POD_state_recover_receive_rom_basis_field
     procedure, public, pass(this) :: receive_urans_rom_closure => &
          URANS_POD_state_recover_receive_rom_closure
  end type URANS_POD_state_recover_t

  integer, save :: trace_logger_unit = -huge(1)
  character(len=1024), save :: trace_logger_file = '<uncaptured>'
  character(len=1024), save :: trace_logger_name_before = '<unknown>'
  logical, save :: trace_logger_captured = .false.

contains

  !> Initialize URANS-POD state recovery from JSON parameters.
  !! @param[inout] this URANS-POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[inout] params JSON parameters.
  subroutine URANS_POD_state_recover_init_from_json(this, neko_case, params)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    class(case_t), target, intent(inout) :: neko_case
    type(json_file), intent(inout) :: params
    integer :: n_modes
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
    logical :: fit_eddy_viscosity
    logical :: fit_scalar_diffusivity
    character(len=:), allocatable :: scalar_closure
    character(len=:), allocatable :: adjoint_basis
    real(kind=rp) :: window_duration
    integer :: adjoint_i_stream
    logical :: stream_adjoint
    logical :: nested_stream
    logical :: nested_averaging, nested_transport
    character(len=:), allocatable :: averaging_method

    nested_stream = params%valid_path('forward_stream')
    if (nested_stream) then
       call json_get(params, "forward_stream.n_modes", n_modes)
    else
       call json_get(params, "n_modes", n_modes)
    end if
    nested_averaging = params%valid_path('averaging.window_duration')
    nested_transport = params%valid_path('turbulent_transport')
    if (nested_averaging) then
       call json_get(params, 'averaging.window_duration', window_duration)
       call json_get_or_default(params, 'averaging.method', averaging_method, &
            'constant')
    else
       call json_get(params, 'window_duration', window_duration)
       call json_get_or_default(params, 'averaging_method', averaging_method, &
            'constant')
    end if
    averaging_method = trim(lower_string(averaging_method))
    if (averaging_method /= 'constant' .and. &
         averaging_method /= 'piecewise_linear') then
       call neko_error('state_recovery.averaging.method must be constant or piecewise_linear')
    end if
    if (nested_stream) then
       call json_get_or_default(params, "forward_stream.dtype", dtype, "double")
       call json_get_or_default(params, "forward_stream.write_modes", write_modes, .false.)
    else
       call json_get_or_default(params, "dtype", dtype, "double")
       call json_get_or_default(params, "write_modes", write_modes, .false.)
    end if
    ! URANS-POD snapshots contain all applicable closure fields by default.
    ! An explicit false/off value remains available as an opt-out.
    if (nested_transport) then
       call json_get_or_default(params, 'turbulent_transport.fit_eddy_viscosity', &
            fit_eddy_viscosity, .true.)
       call json_get_or_default(params, 'turbulent_transport.scalar_closure', &
            scalar_closure, 'flux_least_squares')
    else
       call json_get_or_default(params, 'fit_eddy_viscosity', fit_eddy_viscosity, .true.)
       call json_get_or_default(params, 'scalar_closure', scalar_closure, &
            'flux_least_squares')
    end if
    fit_scalar_diffusivity = trim(lower_string(scalar_closure)) .ne. 'off' .and. &
         trim(lower_string(scalar_closure)) .ne. 'none'
    stream_adjoint = params%valid_path('adjoint_stream')
    call json_get_or_default(neko_case%params, &
         'optimization.solver.rom.basis.adjoint', adjoint_basis, 'forward')
    if (trim(lower_string(adjoint_basis)) /= 'forward') stream_adjoint = .true.
    adjoint_i_stream = 1
    if (params%valid_path('forward_stream.i_stream')) &
         call json_get(params, 'forward_stream.i_stream', adjoint_i_stream)
    if (stream_adjoint .and. params%valid_path('adjoint_stream.i_stream')) then
       call json_get(params, 'adjoint_stream.i_stream', adjoint_i_stream)
       if (adjoint_i_stream < 1) call neko_error( &
            'state_recovery.adjoint_stream.i_stream must be positive')
    end if
    call json_get_or_default(params, "debug", debug, .false.)
    if (nested_stream) then
       call json_get_or_default(params, "forward_stream.output_reconstruction", &
            output_reconstruction, .false.)
       call json_get_or_default(params, "forward_stream.output_precision", &
            mode_output_precision_str, "sp")
       call json_get_or_default(params, "forward_stream.output_format", &
            mode_output_format, "fld")
       call json_get_or_default(params, "forward_stream.output_file_name", mode_file_name, &
            "POD_modes")
    else
       call json_get_or_default(params, "output_reconstruction", &
            output_reconstruction, .false.)
       call json_get_or_default(params, "output_precision", &
            mode_output_precision_str, "sp")
       call json_get_or_default(params, "output_format", mode_output_format, "fld")
       call json_get_or_default(params, "output_file_name", mode_file_name, "POD_modes")
    end if

    mode_output_precision = precision_from_string(mode_output_precision_str, &
         'state_recovery.output_precision')

    recon_output_precision = mode_output_precision
    recon_output_precision_str = trim(mode_output_precision_str)
    recon_output_format = trim(mode_output_format)
    recon_file_name = 'pod_reconstruction'
    output_control = 'never'
    output_value = 0.0_rp

    if (output_reconstruction) then
       if (.not. ('output_precision' .in. params)) then
          call json_get_or_default(neko_case%params, 'case.output_precision', &
               recon_output_precision_str, 'single')
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if ('reconstruction_output_precision' .in. params) then
          call json_get(params, 'reconstruction_output_precision', &
               recon_output_precision_str)
          recon_output_precision = precision_from_string( &
               recon_output_precision_str, &
               'state_recovery.reconstruction_output_precision')
       end if
       if ('reconstruction_output_format' .in. params) then
          call json_get(params, 'reconstruction_output_format', &
               recon_output_format)
       end if
       call json_get_or_default(params, 'reconstruction_output_file_name', &
            recon_file_name, 'pod_reconstruction')

       call json_get_or_default(neko_case%params, 'case.fluid.output_control', &
            output_control, 'org')
       select case (trim(lower_string(output_control)))
       case ('org')
          call json_get(neko_case%params, 'case.nsamples', output_value)
       case ('nsamples', 'simulationtime', 'tsteps')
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

    call this%init_from_components(neko_case, window_duration, n_modes, dtype, &
         write_modes, output_reconstruction, output_control, output_value, &
         debug, mode_output_precision, &
         mode_output_format, mode_file_name, recon_output_precision, &
         recon_output_format, recon_file_name, fit_eddy_viscosity, &
         fit_scalar_diffusivity, averaging_method)
    this%stream_adjoint = stream_adjoint
    this%adjoint_i_stream = adjoint_i_stream
  end subroutine URANS_POD_state_recover_init_from_json


  !> Initialize URANS-POD state recovery from explicit components.
  !! @param[inout] this URANS-POD state recovery instance.
  !! @param[inout] neko_case Case data structure.
  !! @param[in] window_duration Physical length of each statistics window.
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
  subroutine URANS_POD_state_recover_init_from_components(this, neko_case, &
       window_duration, n_modes, dtype, write_modes, output_reconstruction, &
       output_control, output_value, debug, &
       mode_output_precision, mode_output_format, mode_file_name, &
       recon_output_precision, recon_output_format, recon_file_name, &
       fit_eddy_viscosity, fit_scalar_diffusivity, averaging_method)
    class(URANS_POD_state_recover_t), intent(inout), target :: this
    class(case_t), target, intent(inout) :: neko_case
    real(kind=rp), intent(in) :: window_duration
    integer, intent(in) :: n_modes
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
    character(len=*), intent(in), optional :: averaging_method
    integer :: i
    character(len=80) :: str
    logical :: variable_timestep
    character(len=:), allocatable :: restart_file
    character(len=:), allocatable :: solver_type, rom_closure_type
    type(json_file) :: rom_closure_parameters
    integer :: n_rom_closures, i_rom_closure
    logical :: fom_scalar_closure

    this%neko_case => neko_case
    this%enabled = .true.
    this%n_modes = n_modes
    this%window_duration = window_duration
    this%averaging_method = 'constant'
    if (present(averaging_method)) &
         this%averaging_method = trim(lower_string(averaging_method))
    if (this%averaging_method /= 'constant' .and. &
         this%averaging_method /= 'piecewise_linear') then
       call neko_error('URANS-POD averaging_method must be constant or piecewise_linear')
    end if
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
    this%window_step = 0
    this%window_count = 0
    this%coef => neko_case%fluid%c_Xh
    this%rom_closure_enabled = .false.
    n_rom_closures = 0
    if (neko_case%params%valid_path('optimization.solver.rom.closures')) &
         call neko_case%params%info('optimization.solver.rom.closures', &
              n_children=n_rom_closures)
    do i_rom_closure = 1, n_rom_closures
       call json_extract_item(neko_case%params, &
            'optimization.solver.rom.closures', i_rom_closure, &
            rom_closure_parameters)
       call json_get(rom_closure_parameters, 'type', rom_closure_type)
       if (trim(lower_string(rom_closure_type)) == 'urans') &
            this%rom_closure_enabled = .true.
    end do
    this%rom_mean_enabled = .true.
    call json_get_or_default(neko_case%params, &
         'optimization.solver.type', solver_type, '')
    this%rom_basis_enabled = trim(lower_string(solver_type)) == 'rom_mma'
    this%fom_closure_enabled = &
         neko_case%params%valid_path('case.adjoint_fluid.nut_field')
    call json_get_or_default(neko_case%params, &
         'case.adjoint_scalar.variable_material_properties', &
         fom_scalar_closure, .false.)
    this%fom_closure_enabled = this%fom_closure_enabled .or. &
         fom_scalar_closure
    this%direct_closure_enabled = this%fom_closure_enabled .or. &
         this%rom_closure_enabled

    if (this%window_duration .le. 0.0_rp) then
       call neko_error('URANS-POD requires a positive window_duration.')
    end if
    call json_get_or_default(neko_case%params, &
         'case.time.variable_timestep', variable_timestep, .false.)
    if (variable_timestep) then
       call neko_error('URANS-POD fixed windows do not support variable_timestep.')
    end if
    call json_get_or_default(neko_case%params, &
         'case.restart_file', restart_file, '')
    if (len_trim(restart_file) .gt. 0) then
       call neko_error('URANS-POD restart is unsupported because window ' // &
            'statistics are not checkpointed.')
    end if
    this%window_steps = nint(this%window_duration / neko_case%time%dt)
    if (this%window_steps .lt. 1 .or. abs(real(this%window_steps, rp) * &
         neko_case%time%dt - this%window_duration) .gt. &
         100.0_rp * epsilon(this%window_duration)) then
       call neko_error('URANS-POD window_duration must be an integer number ' // &
            'of solver timesteps.')
    end if
    if (abs((neko_case%time%end_time - neko_case%time%start_time) / &
         this%window_duration - nint((neko_case%time%end_time - &
         neko_case%time%start_time) / this%window_duration)) .gt. &
         100.0_rp * epsilon(this%window_duration)) then
       call neko_error('URANS-POD final time must be a multiple of ' // &
            'window_duration.')
    end if

    this%include_scalar = allocated(neko_case%scalars)
    if (this%rom_mean_enabled) call this%rom_lift%init(neko_case)
    ! Closure fields are direct time-knot data and never augment or alter the
    ! physical POD dictionary, regardless of which consumer is enabled.
    this%include_nut = .false.
    this%include_gammat = .false.
    this%n_flds = 3 + merge(1, 0, this%include_scalar) + &
         merge(1, 0, this%include_nut) + merge(1, 0, this%include_gammat)

    allocate(this%moments(N_WINDOW_MOMENTS))
    do i = 1, N_WINDOW_MOMENTS
       write(str, '(A,I0)') 'window_moment_', i
       call this%moments(i)%init(this%coef%dof, trim(str))
    end do
    if (this%averaging_method == 'piecewise_linear') then
       allocate(this%alpha_cov(3 + merge(1, 0, this%include_scalar)))
       do i = 1, size(this%alpha_cov)
          write(str, '(A,I0)') 'window_alpha_cov_', i
          call this%alpha_cov(i)%init(this%coef%dof, trim(str))
       end do
    end if
    allocate(this%deltas(4))
    do i = 1, size(this%deltas)
       write(str, '(A,I0)') 'window_delta_', i
       call this%deltas(i)%init(this%coef%dof, trim(str))
    end do
    call this%moment_tmp%init(this%coef%dof, 'window_moment_product')
    call URANS_POD_state_recover_reset_window(this)

    if (this%direct_closure_enabled) then
       call neko_registry%add_field(this%coef%dof, 'adjoint_nut', .true.)
       this%nut => neko_registry%get_field('adjoint_nut')
       call field_rzero(this%nut)
    end if
    if (this%direct_closure_enabled .and. this%include_scalar) then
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
    call URANS_POD_state_recover_stream_fields(this, neko_case)
    if (this%rom_mean_enabled) &
         call URANS_POD_state_recover_stream_rom_lift(this)

    ! Control init for root-to-root MPI coordination with Python.
    if (present(debug)) then
       this%ctrl%debug = debug
    end if
    call this%ctrl%init()

    ! Fire an init tick (python might miss it; harmless)
    call this%ctrl%send(MODE_IDLE, PHASE_INIT, 0_int32, 0.0_real64)
    call this%set_n_timesteps(0)

  end subroutine URANS_POD_state_recover_init_from_components


  subroutine URANS_POD_state_recover_reset_window(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer :: i

    this%window_step = 0
    this%alpha_mean = 0.0_rp
    do i = 1, N_WINDOW_MOMENTS
       call field_rzero(this%moments(i))
    end do
    if (allocated(this%alpha_cov)) then
       do i = 1, size(this%alpha_cov)
          call field_rzero(this%alpha_cov(i))
       end do
    end if
    do i = 1, size(this%deltas)
       call field_rzero(this%deltas(i))
    end do
  end subroutine URANS_POD_state_recover_reset_window


  !> Release URANS-POD state recovery resources.
  !! @param[inout] this URANS-POD state recovery instance.
  subroutine URANS_POD_state_recover_free(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this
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
    if (allocated(this%moments)) then
       do i = 1, size(this%moments)
          call this%moments(i)%free()
       end do
       deallocate(this%moments)
    end if
    if (allocated(this%alpha_cov)) then
       do i = 1, size(this%alpha_cov)
          call this%alpha_cov(i)%free()
       end do
       deallocate(this%alpha_cov)
    end if
    if (allocated(this%rom_closure_fields)) then
       do i = 1, size(this%rom_closure_fields)
          call this%rom_closure_fields(i)%free()
       end do
       deallocate(this%rom_closure_fields)
    end if
    if (allocated(this%rom_closure_times)) deallocate(this%rom_closure_times)
    this%rom_closure_outer_id = -1
    if (allocated(this%deltas)) then
       do i = 1, size(this%deltas)
          call this%deltas(i)%free()
       end do
       deallocate(this%deltas)
    end if
    call this%moment_tmp%free()
    call this%rom_lift%free()

    call this%recon_output%free()
    call this%dstream%free()
    call this%csv_reader%free()
    call this%a_interp%free()
    nullify(this%coef)
    nullify(this%neko_case)

    call this%ctrl%free()

    this%include_scalar = .false.
    this%include_nut = .false.
    this%include_gammat = .false.
    this%rom_closure_enabled = .false.
    this%rom_basis_enabled = .false.
    this%fom_closure_enabled = .false.
    this%direct_closure_enabled = .false.
    this%rom_mean_enabled = .false.
    this%stream_adjoint = .false.
    this%adjoint_i_stream = 1
    this%adjoint_tstep = 0
    this%pod_tstep = 0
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
  end subroutine URANS_POD_state_recover_free


  !> Reset URANS-POD state recovery to initial control state.
  !! @param[inout] this URANS-POD state recovery instance.
  subroutine URANS_POD_state_recover_reset(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer :: i

    if (.not. this%enabled) return

    ! If we were in adjoint previously, emit ADJ_DONE once on reset
    if (this%ctrl%inited .and. this%adjoint_started) then
       call this%ctrl%send(MODE_ADJOINT, PHASE_ADJ_DONE, 0_int32, &
            0.0_real64)
    end if

    this%have_received_modes = .false.
    this%adjoint_started = .false.
    this%adj_running_sent = .false.
    this%pod_tstep = 0
    this%adjoint_tstep = 0
    this%window_count = 0
    call URANS_POD_state_recover_reset_window(this)

    ! Preserve the direct closure payload across ADJ_DONE. The ROM consumes
    ! this same frozen table after it receives the forward/test basis blocks;
    ! the next FWD_DONE replaces it, and free() releases any unused cache.
    call this%set_n_timesteps(0)

    do i = 1, this%n_modes
       call field_rzero(this%u_modes(i))
       call field_rzero(this%v_modes(i))
       call field_rzero(this%w_modes(i))
       if (this%include_scalar) call field_rzero(this%s_modes(i))
       if (this%include_nut) call field_rzero(this%nut_modes(i))
       if (this%include_gammat) call field_rzero(this%gammat_modes(i))
    end do

  end subroutine URANS_POD_state_recover_reset

  subroutine URANS_POD_state_recover_copy_fields(this, neko_case)
    class(URANS_POD_state_recover_t), intent(inout) :: this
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

  end subroutine URANS_POD_state_recover_copy_fields


  subroutine URANS_POD_state_recover_stream_fields(this, neko_case)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    type(field_t), pointer :: u, v, w, s

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w
    if (this%include_scalar) s => this%s

    call URANS_POD_state_recover_copy_fields(this, neko_case)
    call this%dstream%stream(u%x)
    call this%dstream%stream(v%x)
    call this%dstream%stream(w%x)
    if (this%include_scalar) call this%dstream%stream(s%x)
  end subroutine URANS_POD_state_recover_stream_fields

  !> Send the fixed spatial lift separately so Python can train POD on U-L.
  subroutine URANS_POD_state_recover_stream_rom_lift(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer :: component

    call this%rom_lift%sync_host()
    do component = 1, 3
       call this%dstream%stream(this%rom_lift%velocity(component)%x)
    end do
    if (this%include_scalar) then
       if (.not. this%rom_lift%scalar_enabled) call urans_rom_protocol_abort( &
            'scalar URANS ROM closure requires the matching scalar lift stream')
       call this%dstream%stream(this%rom_lift%scalar%x)
    end if
  end subroutine URANS_POD_state_recover_stream_rom_lift


  subroutine URANS_POD_state_recover_accumulate_window(this, neko_case)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    integer :: n, i
    real(kind=rp) :: alpha, alpha_delta, alpha_factor
    type(field_t), pointer :: u, v, w, s

    u => neko_case%fluid%u
    v => neko_case%fluid%v
    w => neko_case%fluid%w
    if (this%include_scalar) s => this%s

    n = this%window_step + 1
    ! Welford's centered update, applied pointwise through Neko field kernels.
    call update_centered_mean(this%deltas(1), this%moments(MOM_U), u, n)
    call update_centered_mean(this%deltas(2), this%moments(MOM_V), v, n)
    call update_centered_mean(this%deltas(3), this%moments(MOM_W), w, n)
    if (this%include_scalar) call update_centered_mean(this%deltas(4), &
         this%moments(MOM_S), s, n)
    if (allocated(this%alpha_cov)) then
       ! The save callbacks are the fixed-step samples at each temporal
       ! cell's right endpoint within this statistics window.
       alpha = real(n, rp) / real(this%window_steps, rp)
       alpha_delta = alpha - this%alpha_mean
       alpha_factor = alpha_delta * real(n - 1, rp) / real(n, rp)
       do i = 1, size(this%alpha_cov)
          call field_add2s2(this%alpha_cov(i), this%deltas(i), alpha_factor)
       end do
       this%alpha_mean = this%alpha_mean + alpha_delta / real(n, rp)
    end if
    if (n > 1) then
       call field_col3(this%moment_tmp, this%deltas(1), this%deltas(1))
       call field_add2s2(this%moments(MOM_UU), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       call field_col3(this%moment_tmp, this%deltas(2), this%deltas(2))
       call field_add2s2(this%moments(MOM_VV), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       call field_col3(this%moment_tmp, this%deltas(3), this%deltas(3))
       call field_add2s2(this%moments(MOM_WW), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       call field_col3(this%moment_tmp, this%deltas(1), this%deltas(2))
       call field_add2s2(this%moments(MOM_UV), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       call field_col3(this%moment_tmp, this%deltas(1), this%deltas(3))
       call field_add2s2(this%moments(MOM_UW), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       call field_col3(this%moment_tmp, this%deltas(2), this%deltas(3))
       call field_add2s2(this%moments(MOM_VW), this%moment_tmp, real(n - 1, rp) / real(n, rp))
    end if
    if (this%include_scalar) then
       if (n > 1) then
          call field_col3(this%moment_tmp, this%deltas(1), this%deltas(4))
          call field_add2s2(this%moments(MOM_US), this%moment_tmp, real(n - 1, rp) / real(n, rp))
          call field_col3(this%moment_tmp, this%deltas(2), this%deltas(4))
          call field_add2s2(this%moments(MOM_VS), this%moment_tmp, real(n - 1, rp) / real(n, rp))
          call field_col3(this%moment_tmp, this%deltas(3), this%deltas(4))
          call field_add2s2(this%moments(MOM_WS), this%moment_tmp, real(n - 1, rp) / real(n, rp))
          call field_col3(this%moment_tmp, this%deltas(4), this%deltas(4))
          call field_add2s2(this%moments(MOM_SS), this%moment_tmp, real(n - 1, rp) / real(n, rp))
       end if
    end if
    this%window_step = this%window_step + 1
  end subroutine URANS_POD_state_recover_accumulate_window

  subroutine update_centered_mean(delta, mean, sample, n)
    type(field_t), intent(inout) :: delta, mean
    type(field_t), intent(in) :: sample
    integer, intent(in) :: n

    call field_copy(delta, sample)
    call field_sub2(delta, mean)
    call field_add2s2(mean, delta, 1.0_rp / real(n, rp))
  end subroutine update_centered_mean


  subroutine URANS_POD_state_recover_stream_window(this, neko_case)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    class(case_t), intent(inout) :: neko_case
    real(kind=rp) :: scale
    integer :: i, n_stream

    scale = 1.0_rp / real(this%window_steps, rp)
    ! Welford means are already normalized by the recurrence. Only the
    ! accumulated centered products need population normalization here.
    call field_cmult(this%moments(MOM_UU), scale)
    call field_cmult(this%moments(MOM_VV), scale)
    call field_cmult(this%moments(MOM_WW), scale)
    call field_cmult(this%moments(MOM_UV), scale)
    call field_cmult(this%moments(MOM_UW), scale)
    call field_cmult(this%moments(MOM_VW), scale)
    if (this%include_scalar) then
       call field_cmult(this%moments(MOM_US), scale)
       call field_cmult(this%moments(MOM_VS), scale)
       call field_cmult(this%moments(MOM_WS), scale)
       call field_cmult(this%moments(MOM_SS), scale)
    end if
    if (allocated(this%alpha_cov)) then
       do i = 1, size(this%alpha_cov)
          call field_cmult(this%alpha_cov(i), scale)
       end do
    end if

    this%window_count = this%window_count + 1
    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_FORWARD, PHASE_FWD_RUNNING, &
            int(this%pod_tstep, int32), &
            real(neko_case%time%t - neko_case%time%start_time - &
            0.5_rp * this%window_duration, real64))
    end if

    n_stream = 10
    if (this%include_scalar) n_stream = N_WINDOW_MOMENTS
    if (NEKO_BCKND_DEVICE .eq. 1) then
       do i = 1, 3
          call device_memcpy(this%moments(i)%x, this%moments(i)%x_d, &
               this%moments(i)%size(), DEVICE_TO_HOST, sync = .true.)
       end do
       if (this%include_scalar) then
          call device_memcpy(this%moments(MOM_S)%x, &
               this%moments(MOM_S)%x_d, this%moments(MOM_S)%size(), &
               DEVICE_TO_HOST, sync = .true.)
       end if
       do i = MOM_UU, n_stream
          call device_memcpy(this%moments(i)%x, this%moments(i)%x_d, &
               this%moments(i)%size(), DEVICE_TO_HOST, sync = .true.)
       end do
       if (allocated(this%alpha_cov)) then
          do i = 1, size(this%alpha_cov)
             call device_memcpy(this%alpha_cov(i)%x, this%alpha_cov(i)%x_d, &
                  this%alpha_cov(i)%size(), DEVICE_TO_HOST, sync = .true.)
          end do
       end if
    end if
    do i = 1, 3
       call this%dstream%stream(this%moments(i)%x)
    end do
    if (this%include_scalar) call this%dstream%stream(this%moments(MOM_S)%x)
    do i = MOM_UU, MOM_VW
       call this%dstream%stream(this%moments(i)%x)
    end do
    if (this%include_scalar) then
       do i = MOM_US, MOM_SS
          call this%dstream%stream(this%moments(i)%x)
       end do
    end if
    if (allocated(this%alpha_cov)) then
       do i = 1, size(this%alpha_cov)
          call this%dstream%stream(this%alpha_cov(i)%x)
       end do
    end if
  end subroutine URANS_POD_state_recover_stream_window


  !> Emit the prescribed initial knot after Neko's user initialization.
  !! Piecewise mode repeats this at the start of each forward run so Python
  !! can seed the rolling nodal-mean reconstruction from the current state.
  subroutine URANS_POD_state_recover_capture_initial(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this

    if (.not. this%enabled .or. &
         this%averaging_method /= 'piecewise_linear') return
    if (this%ctrl%inited) then
       call this%ctrl%send(MODE_FORWARD, PHASE_FWD_INITIAL, &
            0_int32, 0.0_real64)
    end if
    call URANS_POD_state_recover_stream_fields(this, this%neko_case)
  end subroutine URANS_POD_state_recover_capture_initial


  !> Stream forward state for POD updates.
  !! @param[inout] this URANS-POD state recovery instance.
  subroutine URANS_POD_state_recover_save(this)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    class(case_t), pointer :: neko_case
    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('URANS-POD state recovery is not associated with a case.')
    end if
    neko_case => this%neko_case

    this%pod_tstep = this%pod_tstep + 1
    call this%set_n_timesteps(max(this%get_n_timesteps(), this%pod_tstep))
    call neko_log%message(" ")
    call neko_log%message("----------------")
    call neko_log%message("Accumulating URANS-POD statistics")
    call neko_log%message("----------------")
    call neko_log%message(" ")

    call profiler_start_region("POD save")

    call URANS_POD_state_recover_accumulate_window(this, neko_case)
    if (this%window_step .eq. this%window_steps) then
       call URANS_POD_state_recover_stream_window(this, neko_case)
       call URANS_POD_state_recover_reset_window(this)
    end if

    call profiler_end_region("POD save")
  end subroutine URANS_POD_state_recover_save


  !> Stream the physical adjoint trajectory for an independent ROM test basis.
  !! The control event precedes each sample; fields then follow as u,v,w and
  !! the optional scalar in the persistent data stream.
  subroutine URANS_POD_state_recover_save_adjoint(this, u, v, w, scalar, &
       time_value)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    type(field_t), intent(inout), target :: u, v, w
    type(field_t), intent(inout), optional, target :: scalar
    real(kind=rp), intent(in) :: time_value
    integer :: n

    if (.not. this%enabled .or. .not. this%stream_adjoint) return
    this%adjoint_tstep = this%adjoint_tstep + 1
    if (mod(this%adjoint_tstep, this%adjoint_i_stream) /= 0) return

    if (this%ctrl%inited) call this%ctrl%send(MODE_ADJOINT, &
         PHASE_ADJ_SNAPSHOT, int(this%adjoint_tstep, int32), &
         real(time_value, real64))

    n = u%dof%size()
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_memcpy(u%x, u%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(v%x, v%x_d, n, DEVICE_TO_HOST, sync = .true.)
       call device_memcpy(w%x, w%x_d, n, DEVICE_TO_HOST, sync = .true.)
       if (present(scalar)) call device_memcpy(scalar%x, scalar%x_d, n, &
            DEVICE_TO_HOST, sync = .true.)
    end if
    call this%dstream%stream(u%x)
    call this%dstream%stream(v%x)
    call this%dstream%stream(w%x)
    if (present(scalar)) call this%dstream%stream(scalar%x)
  end subroutine URANS_POD_state_recover_save_adjoint


  !> Reconstruct and restore state from POD during adjoint.
  !! @param[inout] this URANS-POD state recovery instance.
  !! @param[in] tstep Forward-state index to restore.
  subroutine URANS_POD_state_recover_restore(this, tstep)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer, intent(in) :: tstep
    class(case_t), pointer :: neko_case
    type(time_state_t) :: time
    type(time_state_t) :: time_out
    real(kind=rp) :: t_pod
    integer :: n_case_timesteps

    if (.not. this%enabled) return
    if (.not. associated(this%neko_case)) then
       call neko_error('URANS-POD state recovery is not associated with a case.')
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
       call URANS_POD_state_recover_receive_modes(this, time)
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
    if (this%fom_closure_enabled) &
         call URANS_POD_state_recover_apply_rom_closure(this, t_pod)
    if (this%rom_mean_enabled .and. this%rom_lift%enabled) then
       call field_add2s2(neko_case%fluid%u, this%rom_lift%velocity(1), &
            1.0_rp, neko_case%fluid%u%dof%size())
       call field_add2s2(neko_case%fluid%v, this%rom_lift%velocity(2), &
            1.0_rp, neko_case%fluid%v%dof%size())
       call field_add2s2(neko_case%fluid%w, this%rom_lift%velocity(3), &
            1.0_rp, neko_case%fluid%w%dof%size())
       if (this%include_scalar .and. this%rom_lift%scalar_enabled) &
            call field_add2s2(this%s, this%rom_lift%scalar, &
                 1.0_rp, this%s%dof%size())
    end if
    if (this%output_reconstruction) then
       if (recon_should_output(this, time, time_out)) then
          call this%recon_output%sample(time_out%t)
       end if
    end if
    call profiler_end_region("POD restore")
  end subroutine URANS_POD_state_recover_restore

  !> Receive POD modes at the forward-to-adjoint boundary.
  !! @param[inout] this URANS-POD state recovery instance.
  !! @param[in] time Target time state.
  subroutine URANS_POD_state_recover_receive_modes(this, time)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    type(time_state_t), intent(in) :: time
    integer :: i, ierr, n_lines, nrows, ncols, n
    integer(int32) :: mode_cmd, phase_cmd

    call profiler_start_region("POD receive modes")

    if (this%window_step .ne. 0) then
       call neko_error('URANS-POD ended with an incomplete statistics window.')
    end if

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

       ! Python keeps the POD modes element-local. Make every received mode
       ! continuous on Neko's distributed GLL mesh: gather/scatter the values
       ! over shared points, then apply Neko's inverse multiplicity field to
       ! form the arithmetic average.
       call URANS_POD_state_recover_average_mode(this, this%u_modes(i)%x)
       call URANS_POD_state_recover_average_mode(this, this%v_modes(i)%x)
       call URANS_POD_state_recover_average_mode(this, this%w_modes(i)%x)
       if (this%include_scalar) then
          call URANS_POD_state_recover_average_mode(this, this%s_modes(i)%x)
       end if
       if (this%include_nut) then
          call URANS_POD_state_recover_average_mode(this, this%nut_modes(i)%x)
       end if
       if (this%include_gammat) then
          call URANS_POD_state_recover_average_mode(this, this%gammat_modes(i)%x)
       end if
    end do

    ! Receive direct DNS closure knots with the full-space mean basis. Keep
    ! this allocation through the FOM adjoint and transfer it to the ROM
    ! assembler after ADJ_DONE so both paths use one frozen payload.
    if (this%direct_closure_enabled) then
       if (allocated(this%rom_closure_fields)) then
          do i = 1, size(this%rom_closure_fields)
             call this%rom_closure_fields(i)%free()
          end do
          deallocate(this%rom_closure_fields)
       end if
       if (allocated(this%rom_closure_times)) deallocate(this%rom_closure_times)
       this%rom_closure_outer_id = -1
       call urans_pod_read_rom_closure(this, -1, this%rom_closure_times, &
            this%rom_closure_fields)
    end if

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
    call profiler_end_region("POD receive modes")
  end subroutine URANS_POD_state_recover_receive_modes


  !> Average an element-local mode over shared GLL points.
  subroutine URANS_POD_state_recover_average_mode(this, x)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    real(kind=rp), contiguous, intent(inout) :: x(:,:,:,:)
    integer :: n

    n = size(x)
    call this%coef%gs_h%op(x, n, GS_OP_ADD)
    call col2(x, this%coef%mult, n)
  end subroutine URANS_POD_state_recover_average_mode

  logical function recon_should_output(this, time, time_out)
    class(URANS_POD_state_recover_t), intent(in) :: this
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
               name = logger_inquired_name, iostat = logger_iostat)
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
    class(URANS_POD_state_recover_t), intent(inout) :: this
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

    call field_rzero(u)
    call field_rzero(v)
    call field_rzero(w)
    if (this%include_scalar) call field_rzero(s)
    if (this%include_nut) call field_rzero(this%nut)
    if (this%include_gammat) call field_rzero(this%gammat)

    do j = 1, this%n_modes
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
    ! A POD reconstruction of a nonnegative transport coefficient can ring
    ! below zero. Do not silently clamp and alter the recovered model: fail
    ! closed before diffusion/advection consumes an invalid closure field.
    if (this%include_nut) then
       if (NEKO_BCKND_DEVICE .eq. 1) call device_memcpy(this%nut%x, &
            this%nut%x_d, this%nut%size(), DEVICE_TO_HOST, sync=.true.)
       if (any(.not. ieee_is_finite(this%nut%x)) .or. &
            any(this%nut%x < 0.0_rp)) &
            call neko_error('URANS POD reconstructed a negative or nonfinite nut')
    end if
    if (this%include_gammat) then
       if (NEKO_BCKND_DEVICE .eq. 1) call device_memcpy(this%gammat%x, &
            this%gammat%x_d, this%gammat%size(), DEVICE_TO_HOST, sync=.true.)
       if (any(.not. ieee_is_finite(this%gammat%x)) .or. &
            any(this%gammat%x < 0.0_rp)) &
            call neko_error('URANS POD reconstructed a negative or nonfinite gammat')
    end if
  end subroutine reconstruct_from_coeffs

  !> Receive direct per-window closure fields after the physical ROM basis.
  !! The payload remains separate from the physical POD mode coefficients.
  subroutine URANS_POD_state_recover_receive_rom_closure(this, expected_outer, &
       expected_scalar, times, fields)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer, intent(in) :: expected_outer
    logical, intent(in) :: expected_scalar
    real(kind=rp), allocatable, intent(out) :: times(:)
    type(field_t), allocatable, intent(out) :: fields(:)
    if (allocated(this%rom_closure_times) .and. &
         allocated(this%rom_closure_fields)) then
       if (this%rom_closure_outer_id /= expected_outer) &
            call urans_rom_protocol_abort('cached URANS closure outer design mismatch')
       if (expected_scalar .neqv. this%include_scalar) &
            call urans_rom_protocol_abort('cached URANS closure scalar layout mismatch')
       call move_alloc(this%rom_closure_times, times)
       call move_alloc(this%rom_closure_fields, fields)
       this%rom_closure_outer_id = -1
       return
    end if
    call urans_pod_read_rom_closure(this, expected_outer, times, fields)
  end subroutine URANS_POD_state_recover_receive_rom_closure

  subroutine urans_pod_read_rom_closure(this, expected_outer, times, fields)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer, intent(in) :: expected_outer
    real(kind=rp), allocatable, intent(out) :: times(:)
    type(field_t), allocatable, intent(out) :: fields(:)
    integer(int32) :: header(13), status, local_invalid, global_invalid
    integer :: n_knots, fields_per_knot, n_payload_fields, i, ierr
    integer :: expected_scalar_i, expected_bytes
    real(kind=real64), allocatable :: times_wire(:)
    character(len=256) :: message

    call this%ctrl%receive_urans_header(header)
    n_knots = int(header(4))
    expected_scalar_i = merge(1, 0, this%include_scalar)
    status = 0_int32
    if (header(1) /= 1431454035_int32 .or. header(2) /= 1_int32) then
       status = 1_int32
    else if (expected_outer >= 0 .and. header(3) /= int(expected_outer, int32)) then
       status = 2_int32
    else if (n_knots < 1 .or. n_knots > 4096) then
       status = 3_int32
    else if (header(5) /= int(expected_scalar_i, int32)) then
       status = 4_int32
    end if
    expected_bytes = storage_size(0.0_rp) / 8
    if (status == 0 .and. header(6) /= int(expected_bytes, int32)) &
         status = 5_int32
    fields_per_knot = 1 + expected_scalar_i
    if (status == 0 .and. (header(7) /= 1_int32 .or. &
         header(8) /= 1_int32 .or. header(9) /= 0_int32 .or. &
         header(10) /= int(fields_per_knot, int32))) status = 6_int32
    if (status == 0) then
       if (header(11) /= int(this%coef%msh%glb_nelv, int32) .or. &
            header(12) /= int(this%coef%Xh%lx * this%coef%Xh%ly * &
            this%coef%Xh%lz, int32) .or. &
            header(13) /= int(this%coef%msh%gdim, int32)) status = 7_int32
    end if
    call this%ctrl%send_urans_ack(1_int32, status)
    if (status /= 0_int32) then
       write(message, '("URANS closure header rejected; status=",I0)') status
       call urans_rom_protocol_abort(trim(message))
    end if
    this%rom_closure_outer_id = int(header(3))

    allocate(times_wire(n_knots))
    call this%ctrl%receive_urans_times(times_wire)
    status = 0_int32
    if (any(.not. ieee_is_finite(times_wire))) status = 8_int32
    if (status == 0 .and. n_knots > 1) then
       if (any(times_wire(2:n_knots) <= times_wire(1:n_knots-1))) &
            status = 9_int32
    end if
    if (status == 0) then
       if (any(times_wire < 0.0_real64) .or. &
            any(times_wire > real(this%neko_case%time%end_time - &
            this%neko_case%time%start_time, real64))) status = 10_int32
    end if
    call this%ctrl%send_urans_ack(2_int32, status)
    if (status /= 0_int32) then
       write(message, '("URANS closure knot times rejected; status=",I0)') status
       call urans_rom_protocol_abort(trim(message))
    end if
    allocate(times(n_knots))
    times = real(times_wire, rp)
    n_payload_fields = n_knots * fields_per_knot
    allocate(fields(n_payload_fields))
    do i = 1, n_payload_fields
       call fields(i)%init(this%coef%dof, 'urans_rom_closure')
       call this%dstream%recieve(fields(i)%x)
       local_invalid = 0_int32
       if (any(.not. ieee_is_finite(fields(i)%x)) .or. &
            any(fields(i)%x < 0.0_rp)) local_invalid = 1_int32
       call MPI_Allreduce(local_invalid, global_invalid, 1, MPI_INTEGER4, &
            MPI_MAX, neko_comm, ierr)
       if (global_invalid /= 0_int32) then
          write(message, '("URANS closure payload field ",I0," invalid")') i
          call urans_rom_protocol_abort(trim(message))
       end if
       call URANS_POD_state_recover_average_mode(this, fields(i)%x)
    end do
  end subroutine urans_pod_read_rom_closure

  !> Interpolate frozen DNS coefficients into the named adjoint closure fields.
  !! The linear interpolation of nonnegative knot fields remains nonnegative.
  !! This recovers the direct fields; Neko's full-stress Ax lacks the ROM
  !! deviatoric trace correction, so this field handoff alone does not make
  !! the full-space adjoint operator identical to the ROM closure operator.
  subroutine URANS_POD_state_recover_apply_rom_closure(this, time_rel)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    real(kind=rp), intent(in) :: time_rel
    real(kind=rp) :: alpha
    integer :: n_knots, lower, upper, middle, nut_index, kappa_index, n

    if (.not. allocated(this%rom_closure_times) .or. &
         .not. allocated(this%rom_closure_fields)) &
         call urans_rom_protocol_abort('URANS closure is unavailable during adjoint restore')
    n_knots = size(this%rom_closure_times)
    if (n_knots < 1 .or. size(this%rom_closure_fields) /= &
         n_knots * (1 + merge(1, 0, this%include_scalar))) &
         call urans_rom_protocol_abort('URANS closure cache dimensions are inconsistent')
    if (.not. associated(this%nut)) this%nut => neko_registry%get_field('adjoint_nut')
    nut_index = 1
    kappa_index = 0
    if (this%include_scalar) then
       if (.not. associated(this%gammat)) &
            this%gammat => neko_registry%get_field('adjoint_gammat')
       kappa_index = 2
    end if

    if (time_rel <= this%rom_closure_times(1)) then
       lower = 1; upper = 1; alpha = 0.0_rp
    else if (time_rel >= this%rom_closure_times(n_knots)) then
       lower = n_knots; upper = n_knots; alpha = 0.0_rp
    else
       lower = 1; upper = n_knots
       do while (upper - lower > 1)
          middle = (lower + upper) / 2
          if (this%rom_closure_times(middle) <= time_rel) then
             lower = middle
          else
             upper = middle
          end if
       end do
       alpha = (time_rel - this%rom_closure_times(lower)) / &
            (this%rom_closure_times(upper) - this%rom_closure_times(lower))
    end if

    call field_rzero(this%nut)
    this%nut%x = (1.0_rp - alpha) * this%rom_closure_fields( &
         (lower - 1) * (1 + merge(1, 0, this%include_scalar)) + nut_index)%x + &
         alpha * this%rom_closure_fields( &
         (upper - 1) * (1 + merge(1, 0, this%include_scalar)) + nut_index)%x
    if (any(.not. ieee_is_finite(this%nut%x)) .or. any(this%nut%x < 0.0_rp)) &
         call urans_rom_protocol_abort('interpolated URANS nut is invalid')
    if (kappa_index > 0) then
       call field_rzero(this%gammat)
       this%gammat%x = (1.0_rp - alpha) * this%rom_closure_fields( &
            (lower - 1) * 2 + kappa_index)%x + &
            alpha * this%rom_closure_fields((upper - 1) * 2 + kappa_index)%x
       if (any(.not. ieee_is_finite(this%gammat%x)) .or. &
            any(this%gammat%x < 0.0_rp)) &
            call urans_rom_protocol_abort('interpolated URANS gammat is invalid')
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) then
       n = this%coef%dof%size()
       call device_memcpy(this%nut%x, this%nut%x_d, n, HOST_TO_DEVICE, sync=.true.)
       if (kappa_index > 0) call device_memcpy(this%gammat%x, this%gammat%x_d, &
            n, HOST_TO_DEVICE, sync=.true.)
    end if
  end subroutine URANS_POD_state_recover_apply_rom_closure

  subroutine URANS_POD_state_recover_receive_rom_basis_header(this, n_modes, &
       n_fields)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    integer, intent(out) :: n_modes, n_fields
    integer :: expected_fields

    if (.not. this%rom_basis_enabled) then
       call neko_error('URANS ROM basis receive requires an explicit URANS ROM configuration')
    end if
    call this%ctrl%receive_basis_header(n_modes, n_fields)
    expected_fields = 3 + merge(1, 0, this%include_scalar)
    if (n_modes < 1 .or. n_fields /= expected_fields) then
       call urans_rom_protocol_abort('URANS ROM physical basis header mismatch')
    end if
  end subroutine URANS_POD_state_recover_receive_rom_basis_header

  subroutine URANS_POD_state_recover_receive_rom_basis_field(this, field)
    class(URANS_POD_state_recover_t), intent(inout) :: this
    real(kind=rp), intent(inout) :: field(:,:,:,:)

    if (.not. this%rom_basis_enabled) then
       call neko_error('URANS ROM basis receive requires an explicit URANS ROM configuration')
    end if
    call this%dstream%recieve(field)
  end subroutine URANS_POD_state_recover_receive_rom_basis_field

  subroutine urans_rom_protocol_abort(message)
    character(len=*), intent(in) :: message
    integer :: ierr

    write(error_unit, '(A)') trim(message)
    call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
  end subroutine urans_rom_protocol_abort

end module simulation_URANS_POD_state_recover
