# Header-only third-party libraries, exposed as INTERFACE targets with SYSTEM
# includes so their warnings never pollute the Phametron build.

add_library(phametron_cli11 INTERFACE)
target_include_directories(phametron_cli11 SYSTEM INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}/cli11/include"
)
add_library(phametron::cli11 ALIAS phametron_cli11)
