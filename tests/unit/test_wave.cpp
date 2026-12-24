// WAVE (fitwaves) tests: the G6-wave golden fixture — a barycentric
// dataset with an injected sinusoid, fitted with local F0/F1 + the
// fitwaves columns, against the committed tempo2 reference.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_wave/" + name;
}

double read_value(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(keyword, 0) == 0) {
            std::istringstream stream(line.substr(keyword.size()));
            std::string first;
            stream >> first;
            return std::atof(first.c_str());
        }
    }
    return 0.0;
}

void read_wave_amplitudes(const std::string& path,
                          std::vector<std::pair<double, double>>& out)
{
    out.clear();
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string keyword;
        if (!(stream >> keyword) || keyword.size() < 5
            || keyword.compare(0, 4, "WAVE") != 0) {
            continue;
        }
        const std::string digits = keyword.substr(4);
        if (digits.find_first_not_of("0123456789") != std::string::npos) {
            continue;
        }
        double sine = 0;
        double cosine = 0;
        if (stream >> sine >> cosine) {
            out.emplace_back(sine, cosine);
        }
    }
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("G6-wave golden: fitwaves fit vs committed tempo2 reference");

    TimingModel model = read_par_file(fixture("wave.par"));
    TimFile tim = read_tim_file(fixture("wave.tim"));

    std::vector<ToaCache> caches;
    FitSolution solution;
    {
        caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
    }

    const double f0_ref = read_value(fixture("t2.par"), "F0");
    const double f1_ref = read_value(fixture("t2.par"), "F1");
    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
    CHECK(f0 == f0_ref); // bit-exact
    CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < 1e-12);

    // The fitted wave amplitudes (textOutput's WAVE<n> <sin> <cos> lines).
    std::vector<std::pair<double, double>> mine;
    read_wave_amplitudes(fixture("t2.par"), mine);
    CHECK(mine.size() == 2);
    std::vector<std::pair<double, double>> produced;
    {
        // Read back through the writer: write the post-fit par to scratch
        // and parse the WAVE lines from it.
        const std::string scratch = "/tmp/phametron_test_wave.par";
        const std::map<std::string, double> uncertainties;
        write_par_file(model, scratch, uncertainties);
        read_wave_amplitudes(scratch, produced);
        std::remove(scratch.c_str());
    }
    CHECK(produced.size() == mine.size());
    for (std::size_t k = 0; k < mine.size() && k < produced.size(); ++k) {
        CHECK(produced[k].first == mine[k].first);   // sine bit-exact
        CHECK(produced[k].second == mine[k].second); // cosine bit-exact
    }

    const int status = testkit::report("test_wave");
    return status;
}
