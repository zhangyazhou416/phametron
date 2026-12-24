# [L4] phametron_plot — residual diagnostics through the vendored PGPLOT.
#
# The graphics backend is the C11 rewrite vendored in-tree at
# third_party/pgplot, built by its own CMake project (root CMakeLists.txt
# add_subdirectory's it and hands us the pgplot_static target). Only the
# private include path for <cpgplot.h> is wired here — pgplot_static embeds
# pgplot_core as object files, so its usage requirements do not propagate.
set(PHAMETRON_PLOT_SOURCES plot.cpp)
add_library(phametron_plot ${PHAMETRON_PLOT_SOURCES})
add_library(phametron::plot ALIAS phametron_plot)
target_include_directories(phametron_plot
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_include_directories(phametron_plot SYSTEM PRIVATE
    ${PROJECT_SOURCE_DIR}/third_party/pgplot/include/pgplot
)
target_link_libraries(phametron_plot
    PUBLIC
        phametron::core
        phametron::model
    PRIVATE
        pgplot_static
        phametron_warnings
        phametron_internal_logging
)
