# [L4] phametron_plot — residual diagnostics through the vendored PGPLOT.
#
# The graphics backend is an OBJECT library built by cmake/VendoredPGPLOT.cmake
# from the C11 rewrite vendored in ../phasar/third_party/pgplot. When that
# checkout is missing (PHAMETRON_HAVE_PGPLOT OFF) the module still compiles:
# plot_residuals() logs an error and returns false, so --plot degrades
# gracefully instead of breaking the build.
set(PHAMETRON_PLOT_SOURCES plot.cpp)
add_library(phametron_plot ${PHAMETRON_PLOT_SOURCES})
add_library(phametron::plot ALIAS phametron_plot)
target_include_directories(phametron_plot
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_compile_definitions(phametron_plot
    PRIVATE PHAMETRON_HAVE_PGPLOT=$<BOOL:${PHAMETRON_HAVE_PGPLOT}>
)
target_link_libraries(phametron_plot
    PUBLIC
        phametron::core
        phametron::model
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
if(PHAMETRON_HAVE_PGPLOT)
    target_sources(phametron_plot PRIVATE
        $<TARGET_OBJECTS:phametron_pgplot_objs>
    )
    target_include_directories(phametron_plot SYSTEM PRIVATE
        ${PHAMETRON_PGPLOT_DIR}/include
        ${CMAKE_BINARY_DIR}/_deps/pgplot/include
    )
    target_link_libraries(phametron_plot PRIVATE ${PHAMETRON_PGPLOT_LINK_LIBS})
endif()
