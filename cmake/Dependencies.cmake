# Offline-first dependency wiring (mirrors phasotron/cmake/Dependencies.cmake).
#
# M1 needs only spdlog (logging backend). CLI11 is header-only and wired in
# third_party/CMakeLists.txt. Later milestones add CFITSIO-class dependencies
# here following the same pattern.

include_guard(GLOBAL)

set(PHAMETRON_THIRD_PARTY_DIR "${CMAKE_CURRENT_SOURCE_DIR}/third_party")

set(PHAMETRON_SPDLOG_SYSTEM FALSE)

if(PHAMETRON_USE_SYSTEM_DEPS OR
   NOT EXISTS "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/include/spdlog/spdlog.h")

    find_package(spdlog REQUIRED)
    set(PHAMETRON_SPDLOG_SYSTEM TRUE)

    add_library(phametron_internal_logging INTERFACE)
    target_link_libraries(phametron_internal_logging INTERFACE spdlog::spdlog)
    target_include_directories(phametron_internal_logging INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    )
    message(STATUS "Phametron: using system spdlog")

else()

    add_library(phametron_spdlog_objs OBJECT
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/spdlog.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/stdout_sinks.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/color_sinks.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/file_sinks.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/async.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/cfg.cpp"
        "${PHAMETRON_THIRD_PARTY_DIR}/spdlog/src/bundled_fmtlib_format.cpp"
    )
    target_compile_definitions(phametron_spdlog_objs PUBLIC SPDLOG_COMPILED_LIB)
    target_include_directories(phametron_spdlog_objs SYSTEM PUBLIC
        $<BUILD_INTERFACE:${PHAMETRON_THIRD_PARTY_DIR}/spdlog/include>
    )
    set_target_properties(phametron_spdlog_objs PROPERTIES POSITION_INDEPENDENT_CODE ON)

    add_library(phametron_internal_logging INTERFACE)
    target_compile_definitions(phametron_internal_logging INTERFACE SPDLOG_COMPILED_LIB)
    target_include_directories(phametron_internal_logging SYSTEM INTERFACE
        $<BUILD_INTERFACE:${PHAMETRON_THIRD_PARTY_DIR}/spdlog/include>
    )
    target_include_directories(phametron_internal_logging INTERFACE
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/src>
    )
    message(STATUS "Phametron: using offline vendored spdlog (third_party/spdlog)")

endif()
