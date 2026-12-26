#pragma once

// TEMPO2 stridefit2 plugin engine: sliding-window fit of selected parameters
// over par/tim files, writing stridefit.out (plugin/stridefit2_plug.C).

#include <string>
#include <vector>

namespace phametron {

struct StrideFitRequest {
    double start = 0.0;
    double end = 999999.0;
    double dt = 100.0;
    double width = 100.0;
    bool delta = false;
    bool delta_correct_epoch = false;
    bool write_pars = false;
    std::string par_path;
    std::string tim_path;
    std::string output_dir = ".";
    std::vector<std::string> params;
};

/// Run the sliding-window fits and write <output_dir>/stridefit.out.
/// Throws phametron::Error on invalid input.
void run_stridefit(const StrideFitRequest& request);

} // namespace phametron
