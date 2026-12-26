# Python bindings: a stable C ABI shared library + a dependency-free ctypes
# package. No Python development headers or pybind11 are required to build the
# library; the Python interpreter is only needed for the runtime test.

if(NOT PHAMETRON_BUILD_PYTHON)
    return()
endif()

add_library(phametron_python SHARED
    python/phametron_capi.cpp
    python/phametron_capi.h
)
target_compile_definitions(phametron_python PRIVATE
    PHAMETRON_VERSION_STR="${PROJECT_VERSION}"
)
target_include_directories(phametron_python
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/python
)
target_link_libraries(phametron_python
    PRIVATE
        phametron::pipeline
        phametron::fit
        phametron::io
        phametron::plugin
        phametron::predict
        phametron_warnings
        phametron_internal_logging
)

set(PHAMETRON_PYTHON_DIR "${CMAKE_BINARY_DIR}/python")
set(PHAMETRON_PYTHON_PACKAGE_DIR "${PHAMETRON_PYTHON_DIR}/phametron")

set_target_properties(phametron_python PROPERTIES
    PREFIX ""
    OUTPUT_NAME "_phametron"
    LIBRARY_OUTPUT_DIRECTORY "${PHAMETRON_PYTHON_PACKAGE_DIR}"
    RUNTIME_OUTPUT_DIRECTORY "${PHAMETRON_PYTHON_PACKAGE_DIR}"
)

add_custom_command(
    OUTPUT "${PHAMETRON_PYTHON_PACKAGE_DIR}/__init__.py"
    COMMAND ${CMAKE_COMMAND} -E make_directory "${PHAMETRON_PYTHON_PACKAGE_DIR}"
    COMMAND ${CMAKE_COMMAND} -E copy_if_different
        "${CMAKE_CURRENT_SOURCE_DIR}/python/phametron/__init__.py"
        "${PHAMETRON_PYTHON_PACKAGE_DIR}/__init__.py"
    DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/python/phametron/__init__.py"
    COMMENT "Copying phametron Python package"
)
add_custom_target(phametron_python_package ALL
    DEPENDS "${PHAMETRON_PYTHON_PACKAGE_DIR}/__init__.py"
)
add_dependencies(phametron_python_package phametron_python)

find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_Interpreter_FOUND)
    add_test(
        NAME python_bindings
        COMMAND ${Python3_EXECUTABLE}
            "${PROJECT_SOURCE_DIR}/tests/python/test_python_bindings.py"
    )
    set_tests_properties(python_bindings PROPERTIES
        ENVIRONMENT "PYTHONPATH=${PHAMETRON_PYTHON_DIR};PHAMETRON=${PROJECT_SOURCE_DIR}/config"
        WORKING_DIRECTORY "${PHAMETRON_PYTHON_DIR}"
    )
else()
    message(STATUS "Phametron: Python interpreter not found; python_bindings test skipped")
endif()

# Install the extension library alongside other runtime artifacts; the pure
# Python package can be copied to site-packages (see docs/PYTHON.md).
install(TARGETS phametron_python
    LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
    RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
    COMPONENT runtime
)
