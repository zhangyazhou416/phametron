# [L2] phametron_predict — polyco/predictor generation for folding tools.
set(PHAMETRON_PREDICT_SOURCES
    polyco.cpp
    chebyshev.cpp
)
add_library(phametron_predict ${PHAMETRON_PREDICT_SOURCES})
add_library(phametron::predict ALIAS phametron_predict)
target_include_directories(phametron_predict
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_predict
    PUBLIC
        phametron::pipeline
    PRIVATE
        phametron_warnings
        phametron_internal_logging
)
