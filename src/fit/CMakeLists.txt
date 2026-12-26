# [L2] phametron_fit — design matrix, QR solver, update functions.
set(PHAMETRON_FIT_SOURCES
    qr.cpp
    svd.cpp
    design_matrix.cpp
    global_fit.cpp
    noise_model.cpp
    covariance_model.cpp
    robust.cpp
    updates.cpp
    output_files.cpp
    auto_dm.cpp
    average_data.cpp
    fit_labels.cpp
    stridefit.cpp
    dm_stride.cpp
)
add_library(phametron_fit ${PHAMETRON_FIT_SOURCES})
add_library(phametron::fit ALIAS phametron_fit)
target_include_directories(phametron_fit
    PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)
target_link_libraries(phametron_fit
    PUBLIC
        phametron::model
    PRIVATE
        phametron::pipeline
        phametron_warnings
        phametron_internal_logging
)
