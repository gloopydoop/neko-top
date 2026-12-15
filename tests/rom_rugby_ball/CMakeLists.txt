# ROM_rugby_ball integration diagnostics.
#
# These executables are intentionally kept out of the example directory and
# out of the default build.  They are explicit numerical probes that require
# a prepared case and/or streamed POD artifacts; they are not unconditional
# CTest smoke tests.

set(CMAKE_FOLDER "Tests/ROM/ROM_rugby_ball")

set(ROM_TEST_CORE_LIBS
    ${PROJECT_NAME}::neko-top
    PkgConfig::neko
    MPI::MPI_Fortran)

add_library(ROM_rugby_ball_test_helpers STATIC rom_array_test_adapters.f90)
target_link_libraries(ROM_rugby_ball_test_helpers PRIVATE ${ROM_TEST_CORE_LIBS})

function(add_rom_rugby_ball_diagnostic target source)
    add_executable(${target} EXCLUDE_FROM_ALL ${source})
    target_link_libraries(${target} PRIVATE ${ROM_TEST_CORE_LIBS}
        ROM_rugby_ball_test_helpers ${ARGN})
    set(module_directory "${CMAKE_CURRENT_BINARY_DIR}/${target}_modules")
    file(MAKE_DIRECTORY "${module_directory}")
    set_target_properties(${target} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}"
        Fortran_MODULE_DIRECTORY "${module_directory}")
endfunction()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_diagnostic
    projection_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_forward_continuity_diagnostic
    forward_continuity_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>)
target_sources(ROM_rugby_ball_forward_continuity_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_forward_continuity_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_lift_weak_decomposition_diagnostic
    lift_weak_decomposition_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>)
target_sources(ROM_rugby_ball_lift_weak_decomposition_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_lift_weak_decomposition_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_curl_div_compatibility_diagnostic
    curl_div_compatibility_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>)
target_sources(ROM_rugby_ball_curl_div_compatibility_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_curl_div_compatibility_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_algebra_diagnostic
    projection_algebra_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_algebra_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_algebra_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_transpose_diagnostic
    projection_transpose_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_transpose_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_transpose_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_cotangent_pairing_diagnostic
    projection_cotangent_pairing_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_cotangent_pairing_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_cotangent_pairing_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_pairing_diagnostic
    projection_pairing_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_pairing_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_pairing_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_projection_preconditioner_diagnostic
    projection_preconditioner_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cusolver>
    $<$<BOOL:${CUDAToolkit_FOUND}>:CUDA::cudart>
    $<$<BOOL:${hipblas_FOUND}>:roc::hipblas>
    $<$<BOOL:${hipsolver_FOUND}>:roc::hipsolver>)
target_sources(ROM_rugby_ball_projection_preconditioner_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_projection_preconditioner_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_objective_diagnostic
    objective_algebra_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_objective_weight_diagnostic
    objective_weight_diagnostic.f90)

add_library(ROM_rugby_ball_manufactured_objective STATIC
    manufactured_rom_objective.f90)
target_link_libraries(ROM_rugby_ball_manufactured_objective PRIVATE
    ${ROM_TEST_CORE_LIBS})
set(manufactured_module_directory
    "${CMAKE_CURRENT_BINARY_DIR}/ROM_rugby_ball_manufactured_objective_modules")
file(MAKE_DIRECTORY "${manufactured_module_directory}")
set_target_properties(ROM_rugby_ball_manufactured_objective PROPERTIES
    Fortran_MODULE_DIRECTORY "${manufactured_module_directory}")
target_include_directories(ROM_rugby_ball_manufactured_objective PUBLIC
    "${manufactured_module_directory}")
add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_objective_polymorphism_diagnostic
    objective_polymorphism_diagnostic.f90)
target_link_libraries(ROM_rugby_ball_objective_polymorphism_diagnostic PRIVATE
    ROM_rugby_ball_manufactured_objective)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_objective_definition_diagnostic
    objective_definition_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_objective_definition_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_objective_definition_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_operator_cache_revision_diagnostic
    operator_cache_revision_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic
    reduced_bdf1_adjoint_diagnostic.f90)
add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_sensitivity_correlation_diagnostic
    sensitivity_correlation_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_timevarying_closure_bdf1_diagnostic
    timevarying_closure_bdf1_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_urans_closure_owner_diagnostic
    urans_closure_owner_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_urans_closure_owner_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_urans_closure_owner_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_memory_closure_owner_diagnostic
    memory_closure_owner_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_closure_list_polymorphism_diagnostic
    closure_list_polymorphism_diagnostic.f90
    PkgConfig::json-fortran)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_spatial_closure_owner_diagnostic
    spatial_closure_owner_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_urans_deviatoric_ax_diagnostic
    urans_deviatoric_ax_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_urans_deviatoric_ax_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_urans_deviatoric_ax_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_URANS_FF_reference_diagnostic
    urans_ff_reference_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_URANS_FF_reference_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_URANS_FF_reference_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_nonorthogonal_dictionary_diagnostic
    nonorthogonal_dictionary_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_reduced_system_export_diagnostic
    reduced_system_export_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_cpu_assembly_regression_diagnostic
    cpu_assembly_regression_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_cpu_assembly_regression_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_cpu_assembly_regression_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_reduction_contract_diagnostic
    reduction_contract_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_overintegration_ownership_diagnostic
    overintegration_ownership_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_overintegration_ownership_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_overintegration_ownership_diagnostic PRIVATE
        neko_cxx_support)
endif()

# Tiny production state-recovery probe. It initializes a normal Neko case,
# calls the actual URANS-POD save callback with prescribed samples, and is
# paired with scripts/python/test_urans_window_stats_peer.py for wire checks.
add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_urans_window_stats_diagnostic
    urans_window_stats_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_urans_window_stats_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_urans_window_stats_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_affine_continuity_diagnostic
    rom_affine_continuity_diagnostic.f90
    PkgConfig::json-fortran
    $<$<BOOL:${BLAS_FOUND}>:BLAS::BLAS>
    $<$<BOOL:${LAPACK_FOUND}>:LAPACK::LAPACK>)
target_sources(ROM_rugby_ball_affine_continuity_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_affine_continuity_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_scalar_transport_diagnostic
    scalar_transport_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_blocked_projection_diagnostic
    blocked_projection_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_scalar_objective_equivalence_diagnostic
    scalar_objective_equivalence_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_scalar_objective_equivalence_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_residual_identity_diagnostic
    residual_identity_diagnostic.f90
    PkgConfig::json-fortran)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_objective_equivalence_diagnostic
    objective_equivalence_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_objective_equivalence_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_production_rom_gradient_diagnostic
    production_rom_gradient_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_production_rom_gradient_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_production_rom_gradient_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic
    adaptive_sensitivity_smoke_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_basis_transform_contract_diagnostic
    basis_transform_contract_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_vector_potential_rom_directional_diagnostic
    vector_potential_rom_directional_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_vector_potential_rom_directional_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_vector_potential_rom_directional_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_vector_potential_manufactured_diagnostic
    vector_potential_manufactured_diagnostic.f90
    PkgConfig::json-fortran)
target_sources(ROM_rugby_ball_vector_potential_manufactured_diagnostic PRIVATE
    ${PROJECT_SOURCE_DIR}/examples/ROM_low_Re_mini/user.f90)
if(TARGET neko_cxx_support)
    target_link_libraries(ROM_rugby_ball_vector_potential_manufactured_diagnostic PRIVATE
        neko_cxx_support)
endif()

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_validation_diagnostic
    rom_validation_diagnostic.f90)

add_rom_rugby_ball_diagnostic(
    ROM_rugby_ball_production_rom_step_diagnostic
    production_rom_step_diagnostic.f90
    PkgConfig::json-fortran)

add_custom_target(ROM_rugby_ball_diagnostics
    DEPENDS
        ROM_rugby_ball_projection_diagnostic
        ROM_rugby_ball_forward_continuity_diagnostic
        ROM_rugby_ball_lift_weak_decomposition_diagnostic
        ROM_rugby_ball_curl_div_compatibility_diagnostic
        ROM_rugby_ball_projection_algebra_diagnostic
        ROM_rugby_ball_projection_transpose_diagnostic
        ROM_rugby_ball_projection_cotangent_pairing_diagnostic
        ROM_rugby_ball_projection_pairing_diagnostic
        ROM_rugby_ball_projection_preconditioner_diagnostic
        ROM_rugby_ball_objective_diagnostic
        ROM_rugby_ball_objective_weight_diagnostic
        ROM_rugby_ball_objective_polymorphism_diagnostic
        ROM_rugby_ball_objective_definition_diagnostic
        ROM_rugby_ball_operator_cache_revision_diagnostic
        ROM_rugby_ball_reduced_bdf1_adjoint_diagnostic
        ROM_rugby_ball_sensitivity_correlation_diagnostic
        ROM_rugby_ball_timevarying_closure_bdf1_diagnostic
        ROM_rugby_ball_reduced_system_export_diagnostic
        ROM_rugby_ball_cpu_assembly_regression_diagnostic
        ROM_rugby_ball_reduction_contract_diagnostic
        ROM_rugby_ball_overintegration_ownership_diagnostic
        ROM_rugby_ball_affine_continuity_diagnostic
        ROM_rugby_ball_scalar_transport_diagnostic
        ROM_rugby_ball_blocked_projection_diagnostic
        ROM_rugby_ball_scalar_objective_equivalence_diagnostic
        ROM_rugby_ball_residual_identity_diagnostic
        ROM_rugby_ball_objective_equivalence_diagnostic
        ROM_rugby_ball_production_rom_gradient_diagnostic
        ROM_rugby_ball_adaptive_sensitivity_smoke_diagnostic
        ROM_rugby_ball_basis_transform_contract_diagnostic
        ROM_rugby_ball_vector_potential_rom_directional_diagnostic
        ROM_rugby_ball_validation_diagnostic
        ROM_rugby_ball_production_rom_step_diagnostic)
set_target_properties(ROM_rugby_ball_diagnostics PROPERTIES
    FOLDER "Tests/ROM/ROM_rugby_ball")
