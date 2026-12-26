# Unit tests — hand-rolled check.hpp style (Catch2 arrives in M4, matching phasotron).
add_executable(test_log unit/test_log.cpp)
target_link_libraries(test_log PRIVATE
    phametron::core
    phametron_warnings
    phametron_internal_logging
)
add_test(NAME log_smoke COMMAND test_log)

add_executable(test_time unit/test_time.cpp)
target_link_libraries(test_time PRIVATE
    phametron::core
    phametron_warnings
)
add_test(NAME time_model COMMAND test_time)

add_executable(test_parameter unit/test_parameter.cpp)
target_link_libraries(test_parameter PRIVATE
    phametron::model
    phametron_warnings
)
add_test(NAME parameter_registry COMMAND test_parameter)

add_executable(test_spindown unit/test_spindown.cpp)
target_link_libraries(test_spindown PRIVATE
    phametron::model
    phametron_warnings
)
add_test(NAME spindown_phase COMMAND test_spindown)

add_executable(test_glitch unit/test_glitch.cpp)
target_compile_definitions(test_glitch PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_glitch PRIVATE
    phametron::model
    phametron::io
    phametron_warnings
)
add_test(NAME glitch_phase COMMAND test_glitch)

add_executable(test_parfile unit/test_parfile.cpp)
target_compile_definitions(test_parfile PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_parfile PRIVATE
    phametron::io
    phametron_warnings
)
add_test(NAME parfile COMMAND test_parfile)

add_executable(test_timfile unit/test_timfile.cpp)
target_compile_definitions(test_timfile PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_timfile PRIVATE
    phametron::io
    phametron_warnings
)
add_test(NAME timfile COMMAND test_timfile)

add_executable(test_pipeline unit/test_pipeline.cpp)
target_compile_definitions(test_pipeline PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_pipeline PRIVATE
    phametron::pipeline
    phametron_warnings
)
add_test(NAME pipeline_residuals COMMAND test_pipeline)

add_executable(test_binary unit/test_binary.cpp)
target_compile_definitions(test_binary PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_binary PRIVATE
    phametron::io
    phametron_warnings
)
add_test(NAME binary_models COMMAND test_binary)

add_executable(test_toa_selection unit/test_toa_selection.cpp)
target_link_libraries(test_toa_selection PRIVATE
    phametron::model
    phametron_warnings
)
add_test(NAME toa_selection COMMAND test_toa_selection)

add_executable(test_fit unit/test_fit.cpp)
target_link_libraries(test_fit PRIVATE
    phametron::fit
    phametron_warnings
)
add_test(NAME fit_qr COMMAND test_fit)

add_executable(test_noise unit/test_noise.cpp)
target_compile_definitions(test_noise PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_noise PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME noise_gls COMMAND test_noise)

add_executable(test_polyco unit/test_polyco.cpp)
target_compile_definitions(test_polyco PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_polyco PRIVATE
    phametron::predict
    phametron::io
    phametron_warnings
)
add_test(NAME polyco_golden COMMAND test_polyco)

add_executable(test_global unit/test_global.cpp)
target_compile_definitions(test_global PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_global PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME global_fit_golden COMMAND test_global)

add_executable(test_wave unit/test_wave.cpp)
target_compile_definitions(test_wave PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_wave PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME wave_golden COMMAND test_wave)

add_executable(test_table unit/test_table.cpp)
target_compile_definitions(test_table PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_table PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME table_golden COMMAND test_table)

add_executable(test_ecorr unit/test_ecorr.cpp)
target_compile_definitions(test_ecorr PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_ecorr PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME ecorr_golden COMMAND test_ecorr)

add_executable(test_constraint unit/test_constraint.cpp)
target_compile_definitions(test_constraint PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_constraint PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME constrain_golden COMMAND test_constraint)

add_executable(test_covmodel unit/test_covmodel.cpp)
target_compile_definitions(test_covmodel PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_covmodel PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME covmodel_golden COMMAND test_covmodel)

add_executable(test_tnfam unit/test_tnfam.cpp)
target_compile_definitions(test_tnfam PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_tnfam PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME tnfam_golden COMMAND test_tnfam)

add_executable(test_tel unit/test_tel.cpp)
target_compile_definitions(test_tel PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_tel PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME tel_golden COMMAND test_tel)

add_executable(test_predictor unit/test_predictor.cpp)
target_compile_definitions(test_predictor PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_predictor PRIVATE
    phametron::predict
    phametron::io
    phametron_warnings
)
add_test(NAME predictor_golden COMMAND test_predictor)

add_executable(test_gw unit/test_gw.cpp)
target_compile_definitions(test_gw PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_gw PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME gw_golden COMMAND test_gw)

add_executable(test_extras unit/test_extras.cpp)
target_compile_definitions(test_extras PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_extras PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME extras_golden COMMAND test_extras)

add_executable(test_fd unit/test_fd.cpp)
target_compile_definitions(test_fd PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_fd PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME fd_golden COMMAND test_fd)

add_executable(test_dmsin unit/test_dmsin.cpp)
target_compile_definitions(test_dmsin PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_dmsin PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME dmsin_golden COMMAND test_dmsin)

add_executable(test_smallmodels unit/test_smallmodels.cpp)
target_compile_definitions(test_smallmodels PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_smallmodels PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME smallmodels_golden COMMAND test_smallmodels)

add_executable(test_binaryfit unit/test_binaryfit.cpp)
target_compile_definitions(test_binaryfit PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_binaryfit PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME binaryfit_golden COMMAND test_binaryfit)

add_executable(test_ifunccon unit/test_ifunccon.cpp)
target_compile_definitions(test_ifunccon PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_ifunccon PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME ifunccon_golden COMMAND test_ifunccon)

add_executable(test_links unit/test_links.cpp)
target_compile_definitions(test_links PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_links PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME links_golden COMMAND test_links)

add_executable(test_dmderiv unit/test_dmderiv.cpp)
target_compile_definitions(test_dmderiv PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_dmderiv PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME dmderiv_golden COMMAND test_dmderiv)

add_executable(test_quad unit/test_quad.cpp)
target_compile_definitions(test_quad PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_quad PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME quad_golden COMMAND test_quad)

add_executable(test_miscpars unit/test_miscpars.cpp)
target_compile_definitions(test_miscpars PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_miscpars PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME miscpars_golden COMMAND test_miscpars)

add_executable(test_events unit/test_events.cpp)
target_compile_definitions(test_events PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data")
target_link_libraries(test_events PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME events_golden COMMAND test_events)

add_executable(test_preproc unit/test_preproc.cpp)
target_compile_definitions(test_preproc PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_preproc PRIVATE
    phametron::clock
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME preproc_golden COMMAND test_preproc)

add_executable(test_tim_golden unit/test_tim_golden.cpp)
target_compile_definitions(test_tim_golden PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_tim_golden PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME tim_golden COMMAND test_tim_golden)

add_executable(test_outputs unit/test_outputs.cpp)
target_compile_definitions(test_outputs PRIVATE PHAMETRON_TEST_DATA="${PROJECT_SOURCE_DIR}/tests/data" PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_outputs PRIVATE
    phametron::fit
    phametron::io
    phametron::pipeline
    phametron_warnings
)
add_test(NAME outputs_golden COMMAND test_outputs)

add_library(test_runtime_plugin MODULE unit/plugin_test_module.cpp)
target_include_directories(test_runtime_plugin PRIVATE ${PROJECT_SOURCE_DIR}/include)
set_target_properties(test_runtime_plugin PROPERTIES PREFIX "" OUTPUT_NAME "pham_test_plugin")

add_library(test_bad_abi_plugin MODULE unit/plugin_bad_abi.cpp)
target_include_directories(test_bad_abi_plugin PRIVATE ${PROJECT_SOURCE_DIR}/include)
set_target_properties(test_bad_abi_plugin PROPERTIES PREFIX "" OUTPUT_NAME "pham_bad_abi_plugin")

add_executable(test_plugin unit/test_plugin.cpp)
target_compile_definitions(test_plugin PRIVATE
    PHAM_TEST_PLUGIN_PATH="$<TARGET_FILE:test_runtime_plugin>"
    PHAM_TEST_BAD_PLUGIN_PATH="$<TARGET_FILE:test_bad_abi_plugin>"
)
add_dependencies(test_plugin test_runtime_plugin test_bad_abi_plugin)
target_link_libraries(test_plugin PRIVATE
    phametron::plugin
    phametron_warnings
)
add_test(NAME plugin_runtime COMMAND test_plugin)

add_executable(test_cli_env unit/test_cli_env.cpp)
target_compile_definitions(test_cli_env PRIVATE PHAMETRON_SOURCE_CONFIG="${PROJECT_SOURCE_DIR}/config")
target_link_libraries(test_cli_env PRIVATE
    phametron::clock
    phametron_warnings
)
add_test(NAME cli_env COMMAND test_cli_env)

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME cli_extensions
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/python/test_cli_extensions.py"
            $<TARGET_FILE:pham>
    )
    add_test(
        NAME cli_plugins
        COMMAND ${Python3_EXECUTABLE}
            "${CMAKE_CURRENT_SOURCE_DIR}/python/test_cli_plugins.py"
            $<TARGET_FILE:pham>
    )
endif()
