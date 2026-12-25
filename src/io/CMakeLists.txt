# [L2] phametron_io — par/tim readers and writers.

set(PHAMETRON_IO_SOURCES
    parfile.cpp
    residual_file.cpp
    timfile.cpp
    timfile_writer.cpp
)

add_library(phametron_io ${PHAMETRON_IO_SOURCES})
add_library(phametron::io ALIAS phametron_io)

target_include_directories(phametron_io
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phametron_io
    PUBLIC
        phametron::model
    PRIVATE
        phametron::clock
        phametron_warnings
        phametron_internal_logging
)
