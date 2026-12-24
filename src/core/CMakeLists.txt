# [L0] phametron_core — errors, spdlog logging, strong time types, constants.

set(PHAMETRON_CORE_SOURCES
    log.cpp
    runtime_data.cpp
    time.cpp
)

if(NOT PHAMETRON_SPDLOG_SYSTEM)
    list(APPEND PHAMETRON_CORE_SOURCES $<TARGET_OBJECTS:phametron_spdlog_objs>)
endif()

add_library(phametron_core ${PHAMETRON_CORE_SOURCES})
add_library(phametron::core ALIAS phametron_core)

target_include_directories(phametron_core
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

target_link_libraries(phametron_core
    PUBLIC
        Threads::Threads
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
if(PHAMETRON_SPDLOG_SYSTEM)
    target_link_libraries(phametron_core PRIVATE spdlog::spdlog)
endif()

set_target_properties(phametron_core PROPERTIES
    VERSION ${PROJECT_VERSION}
    SOVERSION ${PROJECT_VERSION_MAJOR}
    EXPORT_NAME core
)
