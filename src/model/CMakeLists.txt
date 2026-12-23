# [L1] phametron_model — parameters, components, timing model, astrometry.
set(PHAMETRON_MODEL_SOURCES
    astrometry.cpp
    binary/binary_model.cpp
    binary/bt.cpp
    binary/dd.cpp
    binary/dd_core.cpp
    binary/dd_derivs.cpp
    binary/ddgr.cpp
    binary/ddh.cpp
    binary/ddk.cpp
    binary/dds.cpp
    binary/ell1.cpp
    binary/ell1h.cpp
    parameter.cpp
    phase_reference.cpp
    spindown.cpp
    solar_system.cpp
    timing_model.cpp
)
add_library(phametron_model ${PHAMETRON_MODEL_SOURCES})
add_library(phametron::model ALIAS phametron_model)
target_include_directories(phametron_model
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_model
    PUBLIC
        phametron::core
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
