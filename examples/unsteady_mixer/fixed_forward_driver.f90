program unsteady_mixer_fixed_forward
  use neko, only: neko_init, neko_finalize, neko_job_info
  use simulation_m, only: simulation_t
  use design, only: design_t, design_factory
  use json_module, only: json_file
  use json_utils_ext, only: json_read_file
  use json_utils, only: json_get
  use utils, only: neko_error
  use neko_top, only: neko_top_register_types
  use user, only: user_setup
  implicit none

  integer :: argc
  character(len=256) :: parameter_file
  character(len=10) :: clock_time
  character(len=8) :: date
  type(json_file) :: parameters, design_parameters
  type(simulation_t), target :: sim
  class(design_t), allocatable :: design_state

  argc = command_argument_count()
  if (argc /= 1) call neko_error('Expected one case JSON argument')
  call get_command_argument(1, parameter_file)

  call date_and_time(time=clock_time, date=date)
  call neko_init()
  call neko_job_info(date, clock_time)
  call neko_top_register_types()
  parameters = json_read_file(trim(parameter_file))
  call json_get(parameters, 'optimization.design', design_parameters)
  call user_setup(sim%neko_case%user)
  call sim%init(parameters)
  call design_factory(design_state, design_parameters, sim)

  ! design_factory initializes the prescribed initial indicator and applies the
  ! native filter/RAMP mapping, which registers the Brinkman field read by Neko.
  ! The simulation therefore sees exactly that fixed mapped design.
  call sim%run_forward()

  call design_state%free()
  call sim%free()
  deallocate(design_state)
  call neko_finalize()
end program unsteady_mixer_fixed_forward
