# [L1] phametron_observatory — observatory table (observatories.dat).
add_library(phametron_observatory observatory.cpp)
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
        phametron_warnings
        phametron_internal_logging
)
