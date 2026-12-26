# pham — the command line front end (thin: options -> pipeline -> report).
add_executable(pham pham.cpp cli.cpp operations.cpp)
target_compile_definitions(pham PRIVATE PHAMETRON_VERSION_STR="${PROJECT_VERSION}")
target_link_libraries(pham PRIVATE
    phametron::pipeline
    phametron::predict
        phametron::plot
    phametron::fit
    phametron::plugin
    phametron::cli11
    phametron_warnings
    phametron_internal_logging
)
phametron_configure_rpath(pham)
install(TARGETS pham RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT runtime)
