# Simple setup to compile the current example.
set(DRIVER_TYPE "topopt-user")
set(EXTRA_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/user.f90
)

build_example(${DRIVER_TYPE})

# Both executables compile user.f90 and must not write user.mod concurrently.
set(mixer_module_dir "${CMAKE_CURRENT_BINARY_DIR}/modules/unsteady_mixer")
file(MAKE_DIRECTORY "${mixer_module_dir}")
set_target_properties(unsteady_mixer PROPERTIES Fortran_MODULE_DIRECTORY "${mixer_module_dir}")
target_include_directories(unsteady_mixer PRIVATE "${mixer_module_dir}")

# A forward-only fixed-design executable for feasibility studies. It uses the
# same user boundary/initial conditions and Brinkman design mapping, but never
# constructs or runs an optimizer or adjoint problem.
set(EXAMPLE_NAME "unsteady_mixer_forward")
set(DRIVER "${CMAKE_CURRENT_SOURCE_DIR}/fixed_forward_driver.f90")
set(DRIVER_TYPE "custom")
set(EXTRA_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/user.f90)
build_example(${DRIVER_TYPE})
set(mixer_forward_module_dir "${CMAKE_CURRENT_BINARY_DIR}/modules/unsteady_mixer_forward")
file(MAKE_DIRECTORY "${mixer_forward_module_dir}")
set_target_properties(unsteady_mixer_forward PROPERTIES Fortran_MODULE_DIRECTORY "${mixer_forward_module_dir}")
target_include_directories(unsteady_mixer_forward PRIVATE "${mixer_forward_module_dir}")
