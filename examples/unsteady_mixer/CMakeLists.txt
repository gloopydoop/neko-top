# Simple setup to compile the current example.
set(DRIVER_TYPE "topopt-user")
set(EXTRA_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/user.f90
)

build_example(${DRIVER_TYPE})

# A forward-only fixed-design executable for feasibility studies. It uses the
# same user boundary/initial conditions and Brinkman design mapping, but never
# constructs or runs an optimizer or adjoint problem.
set(EXAMPLE_NAME "unsteady_mixer_forward")
set(DRIVER "${CMAKE_CURRENT_SOURCE_DIR}/fixed_forward_driver.f90")
set(DRIVER_TYPE "custom")
set(EXTRA_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/user.f90)
build_example(${DRIVER_TYPE})
