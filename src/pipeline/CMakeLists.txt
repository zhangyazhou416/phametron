# [L3] phametron_pipeline — residual stages, trace reporting.
set(PHAMETRON_PIPELINE_SOURCES
    pipeline.cpp
)
add_library(phametron_pipeline ${PHAMETRON_PIPELINE_SOURCES})
add_library(phametron::pipeline ALIAS phametron_pipeline)
target_include_directories(phametron_pipeline
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_pipeline
    PUBLIC
        phametron::model
        phametron::io
        phametron::clock
        phametron::observatory
        phametron::ephemeris
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
