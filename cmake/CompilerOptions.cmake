# Compiler flags and sanitizers for Phametron targets only (never third_party).
# Mirrors phasotron/cmake/CompilerOptions.cmake so the two projects stay
# in lockstep on warnings and sanitizer policy.

include_guard(GLOBAL)

add_library(phametron_warnings INTERFACE)
target_compile_options(phametron_warnings INTERFACE
    $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:
        -Wall
        -Wextra
        -Wpedantic
        -Wshadow
        -Wnon-virtual-dtor
        -Wcast-align
        -Woverloaded-virtual
    >
)

if(PHAMETRON_ENABLE_SANITIZERS)
    if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
        target_compile_options(phametron_warnings INTERFACE
            -fsanitize=address,undefined
            -fno-omit-frame-pointer
            -fno-optimize-sibling-calls
        )
        target_link_options(phametron_warnings INTERFACE
            -fsanitize=address,undefined
        )
    else()
        message(WARNING "PHAMETRON_ENABLE_SANITIZERS is only supported on GCC/Clang")
    endif()
endif()

# Trace logs are stripped at compile time in Release builds for zero hot-path overhead.
target_compile_definitions(phametron_warnings INTERFACE
    $<$<CONFIG:Release>:SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_DEBUG>
    $<$<NOT:$<CONFIG:Release>>:SPDLOG_ACTIVE_LEVEL=SPDLOG_LEVEL_TRACE>
)

# Cross-platform RPATH so an installed library finds vendored dependencies.
function(phametron_configure_rpath target)
    set_target_properties(${target} PROPERTIES
        INSTALL_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}"
        BUILD_RPATH "$ORIGIN"
    )
endfunction()
