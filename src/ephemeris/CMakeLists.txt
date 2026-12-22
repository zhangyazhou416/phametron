# [L1] phametron_ephemeris — solar system ephemeris over the vendored JPL reader.
add_library(phametron_ephemeris jpl_ephemeris.cpp)
add_library(phametron::ephemeris ALIAS phametron_ephemeris)
target_include_directories(phametron_ephemeris
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_ephemeris
    PUBLIC
        phametron::core
        phametron_jpleph
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
