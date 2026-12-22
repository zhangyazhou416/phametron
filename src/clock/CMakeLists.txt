# [L1] phametron_clock — clock chain (clkcorr port), IF99 time ephemeris, TT-TDB.
set(PHAMETRON_CLOCK_SOURCES
    clock_chain.cpp
    time_ephemeris.cpp
    tt_tdb.cpp
)
add_library(phametron_clock ${PHAMETRON_CLOCK_SOURCES})
add_library(phametron::clock ALIAS phametron_clock)
target_include_directories(phametron_clock
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_clock
    PUBLIC
        phametron::core
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
