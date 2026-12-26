cmake_minimum_required(VERSION 3.18)

project(phametron
    VERSION 0.1.0
    DESCRIPTION "Modern C++17 pulsar timing engine."
    LANGUAGES C CXX
)

# ---------------------------------------------------------------------------
# Global build settings
# ---------------------------------------------------------------------------
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Expose compile_commands.json at <project>/build/ so editors and language
# servers (clangd / clice) find it with their default build/ probe — the
# per-preset copies live in build/<preset>/, one level deeper than the probe.
if(CMAKE_EXPORT_COMPILE_COMMANDS)
    file(MAKE_DIRECTORY "${CMAKE_SOURCE_DIR}/build")
    execute_process(
        COMMAND ${CMAKE_COMMAND} -E copy_if_different
            "${CMAKE_BINARY_DIR}/compile_commands.json"
            "${CMAKE_SOURCE_DIR}/build/compile_commands.json"
        ERROR_QUIET # first configure pass: the file only exists after generate
    )
endif()

include(GNUInstallDirs)
include(CTest)

# ---------------------------------------------------------------------------
# Project options
# ---------------------------------------------------------------------------
option(BUILD_SHARED_LIBS             "Build shared libraries instead of static libraries" OFF)
option(PHAMETRON_USE_SYSTEM_DEPS     "Prefer system libraries over vendored third_party/" OFF)
option(PHAMETRON_BUILD_PYTHON        "Build the C ABI library + ctypes Python bindings" ON)
option(PHAMETRON_BUILD_TESTS         "Build unit and regression tests" ON)
option(PHAMETRON_ENABLE_SANITIZERS   "Enable ASan + UBSan (GCC/Clang)" OFF)

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
include(CompilerOptions)
include(Dependencies)

find_package(Threads REQUIRED)

add_subdirectory(third_party)
# PGPLOT (C11 rewrite vendored in-tree at third_party/pgplot) — consumed
# through the checkout's own CMake project: add_subdirectory brings in the
# pgpack font step, driver probes and the pgplot_static target that
# phametron_plot links. Fully offline; nothing is installed from it.
set(_PHAMETRON_BUILD_TESTING "${BUILD_TESTING}")
set(BUILD_TESTING OFF)            # keep pgplot's own tests out of ctest
set(PGPLOT_BUILD_EXAMPLES OFF)    # ...and its example programs
set(PGPLOT_BUILD_SHARED OFF)      # embed statically: pham has no runtime .so
add_subdirectory(third_party/pgplot pgplot_build EXCLUDE_FROM_ALL)
set(BUILD_TESTING "${_PHAMETRON_BUILD_TESTING}")

# ---------------------------------------------------------------------------
# Targets — library layers in strict DAG order:
#   core (log/error/time/units) -> model (parameters/components)
#   -> io (par/tim readers) -> pipeline (stages, trace) -> apps (pham CLI)
# ---------------------------------------------------------------------------
add_subdirectory(src)
add_subdirectory(bindings)
add_subdirectory(apps)

if(PHAMETRON_BUILD_TESTS)
    add_subdirectory(tests)
endif()

# ---------------------------------------------------------------------------
# Public headers and installation
# ---------------------------------------------------------------------------
install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/include/phametron"
    DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
    COMPONENT dev
)

# Runtime data tree: installed to <prefix>/config (the code finds it through
# $PHAMETRON — see include/phametron/core/runtime_data.hpp).
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/config")
    install(DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/config/"
        DESTINATION "config"
        COMPONENT runtime
    )
endif()

# Shell startup hook: writes `export PHAMETRON="<prefix>/config"` into the
# user's rc file (zsh -> ~/.zshrc, bash -> ~/.bashrc, fish -> config.fish)
# detected from $SHELL. Runs at `cmake --install` time.
install(SCRIPT "${CMAKE_CURRENT_SOURCE_DIR}/cmake/InstallShellEnv.cmake"
    COMPONENT runtime
)
