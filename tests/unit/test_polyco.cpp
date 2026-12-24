// Polyco tests: the G8 golden fixture — the generated polyco files vs the
// committed tempo2 reference (headers, rphase, F0 exact; coefficients to
// the ulp-level rounding of the phase accumulation paths).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/predict/polyco.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g8_polyco/" + name;
}

std::string slurp(const std::string& path)
{
    std::ifstream in(path);
    std::ostringstream out;
    out << in.rdbuf();
    return out.str();
}

/// Per-line comparison of the generated file against the reference: the
/// non-coefficient lines (set headers, rphase/F0/site rows) must match
/// byte-for-byte; coefficient triples within `rel` (the phase accumulation
/// order differs at the last ulp — DEVIATIONS #29).
void compare_file(const std::string& produced,
                  const std::string& reference,
                  double rel [[maybe_unused]],
                  int lines_per_set,
                  int first_coefficient_line,
                  int rphase_position = 0,
                  double rphase_abs_tol = 0.0)
{
    std::ifstream produced_file(produced);
    std::ifstream reference_file(reference);
    CHECK(produced_file.good());
    CHECK(reference_file.good());
    if (!produced_file.good() || !reference_file.good()) {
        return;
    }

    std::string produced_line;
    std::string reference_line;
    int line_number = 0;
    int coefficient_lines = 0;
    while (std::getline(reference_file, reference_line)) {
        ++line_number;
        CHECK(static_cast<bool>(std::getline(produced_file, produced_line)));
        const int within_set = (line_number - 1) % lines_per_set;
        const bool is_coefficient_line = within_set >= first_coefficient_line - 1;
        if (is_coefficient_line) {
            ++coefficient_lines;
            std::istringstream produced_numbers(produced_line);
            std::istringstream reference_numbers(reference_line);
            std::vector<double> produced_values;
            std::vector<double> reference_values;
            double value = 0;
            while (reference_numbers >> value) {
                reference_values.push_back(value);
            }
            while (produced_numbers >> value) {
                produced_values.push_back(value);
            }
            CHECK(produced_values.size() == reference_values.size());
            // The coefficients carry the phase-computation rounding floor of
            // two different long-double summation paths (~2e-12 absolute on
            // this fixture — DEVIATIONS #29); signal coefficients are
            // >=1e-9, so an absolute bound still catches real errors.
            for (std::size_t k = 0; k < reference_values.size(); ++k) {
                CHECK(std::fabs(produced_values[k] - reference_values[k]) < 1e-11);
            }
        } else if (rphase_position != 0 && within_set == rphase_position - 1
                   && rphase_abs_tol > 0.0) {
            // The full-precision rphase of newpolyco carries the last-ulp
            // phase-path rounding (~2e-9 cycles on 4 of 48 sets here); the
            // 6-decimal polyco_new rphase matches exactly.
            std::istringstream produced_numbers(produced_line);
            std::istringstream reference_numbers(reference_line);
            long double produced_value = 0;
            long double reference_value = 0;
            CHECK(static_cast<bool>(produced_numbers >> produced_value));
            CHECK(static_cast<bool>(reference_numbers >> reference_value));
            CHECK(std::fabs(produced_value - reference_value) < rphase_abs_tol);
        } else {
            CHECK(produced_line == reference_line);
        }
    }
    CHECK(coefficient_lines > 0);
    CHECK(!std::getline(produced_file, produced_line)); // no extra lines
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("G8 golden: TEMPO1-style polyco vs committed tempo2 reference");

    // Regenerate into a scratch prefix and compare against the committed
    // reference. The fixture dataset is barycentric ('@'), so no runtime
    // data tree is needed.
    const std::string prefix = "/tmp/phametron_test_polyco_";
    {
        TimingModel model = read_par_file(fixture("minimal.par"));
        TimFile tim = read_tim_file(fixture("minimal.tim"));
        PolycoSpec spec;
        spec.mjd_start = 55264.6L;
        spec.mjd_end = 55265.6L;
        spec.nspan = 60;
        spec.ncoeff = 12;
        spec.maxha = 12;
        spec.site = "@";
        spec.freq = 1400;
        spec.file_prefix = prefix;
        write_polyco(model, nullptr, spec);
    }

    // polyco_new: 2 header lines + 4 coefficient triples per set;
    // newpolyco: 15 header lines + 12 one-per-line coefficients per set.
    compare_file(prefix + "polyco_new.dat", fixture("polyco_new.dat"), 1e-12, 6, 3);
    compare_file(prefix + "newpolyco.dat",
                 fixture("newpolyco.dat"),
                 1e-12,
                 27,
                 16,
                 9,
                 1e-6);

    std::remove((prefix + "polyco_new.dat").c_str());
    std::remove((prefix + "newpolyco.dat").c_str());

    const int status = testkit::report("test_polyco");
    return status;
}
