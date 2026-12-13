# Dense reduced-order operators.  The module is independent of the Neko field
# layout so it can be used by the production projection layer and by small
# manufactured Fortran tests.
target_sources(neko-top
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/io/rom_config.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/math/rom_dense_algebra.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/closures/rom_closures.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/closures/rom_memory_closure_fit.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/closures/rom_eddy_viscosity.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/closures/rom_eddy_viscosity_fit.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/schemes/rom_model.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/schemes/rom_time_scheme.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/schemes/rom_adjoint.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/sensitivity/rom_sensitivity.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/io/rom_model_export.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/io/rom_problem_export.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/io/rom_output.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_basis.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_lift.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/operators/rom_overintegration.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/operators/rom_spatial_derivatives.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/operators/rom_assembly.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/operators/rom_operators.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/closures/rom_spatial_closure_fit.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_basis_orthogonalization.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/objectives/rom_objectives.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_projection_operator.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_basis_reader.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_projection_metrics.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_basis_projection.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_initial_projection.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_vector_potential.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/basis/rom_basis_transform.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/rom_problem.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/io/rom_diagnostic_audit.f90
        ${CMAKE_CURRENT_SOURCE_DIR}/math/rom_validation.f90
)
