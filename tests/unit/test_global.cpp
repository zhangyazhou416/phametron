// Global-fit tests: the G7 golden fixture — two pulsars fitted jointly
// (local F1 + a globally-shared F0 through -global) vs the committed
// tempo2 reference (t2fit.C:356-534's augmented assembly).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g7_global/" + name;
}

double read_par_value(const std::string& path, const std::string& name)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(name + " ", 0) == 0 || line.rfind(name + "\t", 0) == 0) {
            std::istringstream stream(line.substr(name.size()));
            std::string value_text;
            stream >> value_text;
            return std::atof(value_text.c_str());
        }
    }
    return 0.0;
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("G7 golden: -global joint fit vs committed tempo2 reference");

    // The app-level -global loop (apps/pham.cpp): per-model residuals +
    // design, the joint augmented solve, per-model updates through the
    // detangled column map, and the postfit projection.
    TimingModel model_a = read_par_file(fixture("psr_a.par"));
    TimingModel model_b = read_par_file(fixture("psr_b.par"));
    TimFile tim_a = read_tim_file(fixture("psr_a.tim"));
    TimFile tim_b = read_tim_file(fixture("psr_b.tim"));

    // The -global merge (readParfileGlobal): the global par applies to
    // every model; its flag-2 lines mark the globally-shared parameters.
    const auto global_lines = tokenize_par_file(fixture("global.par"));
    for (TimingModel* model : { &model_a, &model_b }) {
        model->config().global_fit = true;
        for (const auto& [raw_line, parsed] : global_lines) {
            apply_par_line_to_model(*model,
                                    raw_line,
                                    parsed,
                                    fixture("global.par"),
                                    parsed.line_number);
        }
    }

    std::vector<DesignMatrix> designs;
    const std::vector<ToaCache> caches_a =
        compute_residuals(model_a, tim_a.toas, nullptr);
    designs.push_back(build_design_matrix(model_a, tim_a.toas, caches_a));
    const std::vector<ToaCache> caches_b =
        compute_residuals(model_b, tim_b.toas, nullptr);
    designs.push_back(build_design_matrix(model_b, tim_b.toas, caches_b));

    const GlobalFitSolution global = solve_global_fit(designs, true);

    auto apply = [&](TimingModel& model, std::size_t index) {
        const auto& map = global.model_column_map[index];
        FitSolution mapped;
        mapped.updates.resize(map.size());
        mapped.uncertainties.resize(map.size());
        for (std::size_t k = 0; k < map.size(); ++k) {
            mapped.updates[k] = global.solution.updates[map[k]];
            mapped.uncertainties[k] = global.solution.uncertainties[map[k]];
        }
        apply_parameter_updates(model, designs[index], mapped);
    };
    apply(model_a, 0);
    apply(model_b, 1);

    const double f0_ref = read_par_value(fixture("t2_out.par_1"), "F0");
    const double f1_ref = read_par_value(fixture("t2_out.par_1"), "F1");
    const double f1b_ref = read_par_value(fixture("t2_out.par_2"), "F1");

    // The globally-shared F0: bit-exact (both pulsars carry the same value).
    const double f0_a = static_cast<double>(model_a.numeric_or("F0", 0.0L));
    const double f0_b = static_cast<double>(model_b.numeric_or("F0", 0.0L));
    CHECK(f0_a == f0_ref);
    CHECK(f0_b == f0_ref);
    CHECK(f0_a == f0_b);

    // The weakly-constrained F1 sits at the shared-solve rounding floor.
    const double f1_a = static_cast<double>(model_a.numeric_or("F1", 0.0L));
    const double f1_b = static_cast<double>(model_b.numeric_or("F1", 0.0L));
    CHECK(std::fabs(f1_a - f1_ref) / std::fabs(f1_ref) < 1e-7);
    CHECK(std::fabs(f1_b - f1b_ref) / std::fabs(f1b_ref) < 1e-7);

    const int status = testkit::report("test_global");
    return status;
}
