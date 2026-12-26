# [L2] phametron_plugin — runtime analysis-plugin C ABI manager.

set(PHAMETRON_PLUGIN_SOURCES
    plugin_manager.cpp
    general2_plugin.cpp
    exportres_plugin.cpp
    matrix_plugin.cpp
    add_pulse_number_plugin.cpp
    store_tndm_plugin.cpp
    flag_outliers_plugin.cpp
    auto_dm_plugin.cpp
    average_data_plugin.cpp
    angle_plugin.cpp
    fix_data_plugin.cpp
    stridefit2_plugin.cpp
    dm_plugin.cpp
    simul_dm_plugin.cpp
    gr_template_plugin.cpp
    graphical_plugins.cpp
)
add_library(phametron_plugin ${PHAMETRON_PLUGIN_SOURCES})
add_library(phametron::plugin ALIAS phametron_plugin)

target_include_directories(phametron_plugin
    SYSTEM PRIVATE
        ${PROJECT_SOURCE_DIR}/third_party/pgplot/include/pgplot
)
target_include_directories(phametron_plugin
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_plugin
    PUBLIC
        phametron::core
    PRIVATE
        phametron::plot
        phametron_warnings
        phametron_internal_logging
        ${CMAKE_DL_LIBS}
)
