# [L1] phametron_observatory — observatory table (observatories.dat) and
# the celestial-frame site coordinates (SOFA c2t00b + EOP series).
set(PHAMETRON_OBSERVATORY_SOURCES
    observatory.cpp
    site_coordinates.cpp
)
add_library(phametron_observatory ${PHAMETRON_OBSERVATORY_SOURCES})
add_library(phametron::observatory ALIAS phametron_observatory)
target_include_directories(phametron_observatory
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_observatory
    PUBLIC
        phametron::core
    PRIVATE
        phametron_sofa
        phametron_warnings
        phametron_internal_logging
)
