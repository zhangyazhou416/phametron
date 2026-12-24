// IFUNC/DMMODEL table tests: golden fixtures fitted through the joint
// machinery vs the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& group, const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/" + group + "/" + name;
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

/// Read the IFUNC<n>/table rows: keyword -> trailing numbers.
std::vector<std::vector<double>> read_indexed_rows(const std::string& path,
                                                   const std::string& prefix)
{
    // Glued-index rows: IFUNC<n> / _DM<n> style keywords.
    std::vector<std::vector<double>> rows;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string keyword;
        if (!(stream >> keyword) || keyword.compare(0, prefix.size(), prefix) != 0) {
            continue;
        }
        const std::string digits = keyword.substr(prefix.size());
        if (digits.empty()
            || digits.find_first_not_of("0123456789") != std::string::npos) {
            continue;
        }
        std::vector<double> values;
        double value = 0;
        while (stream >> value) {
            values.push_back(value);
        }
        if (values.size() >= 2) {
            rows.push_back(values);
        }
    }
    return rows;
}

std::vector<std::vector<double>> read_exact_rows(const std::string& path,
                                                 const std::string& keyword_exact)
{
    // Exact-keyword rows: _DM / _CM / DMOFF style (no index digits).
    std::vector<std::vector<double>> rows;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string keyword;
        if (!(stream >> keyword) || keyword != keyword_exact) {
            continue;
        }
        std::vector<double> values;
        double value = 0;
        while (stream >> value) {
            values.push_back(value);
        }
        if (values.size() >= 2) {
            rows.push_back(values);
        }
    }
    return rows;
}

// Shared fit procedure: per-model residuals -> design -> solve -> updates.
void run_fit(phametron::TimingModel& model,
             const phametron::TimFile& tim,
             phametron::FitSolution& solution)
{
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, tim.toas, caches);
    solution = phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(model, design, solution);
}

} // namespace

int main()
{
    using namespace phametron;

    // --- IFUNC fixture (sinc mode, 5 table points fitted) -------------------
    testkit::section("G6-ifunc golden: IFUNC fit vs committed tempo2 reference");
    {
        TimingModel model = read_par_file(fixture("g6_ifunc", "ifunc.par"));
        TimFile tim = read_tim_file(fixture("g6_ifunc", "ifunc.tim"));
        FitSolution solution;
        run_fit(model, tim, solution);

        const double f0_ref = read_value(fixture("g6_ifunc", "t2.par"), "F0");
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        // F0 is near-degenerate with the smooth sinc subspace: the two
        // solvers pick different minimum-norm splits (DEVIATIONS #16/#20
        // class), so the check is a tolerance rather than bit-exact. The
        // fitted TABLE VALUES are bit-exact (checked below).
        CHECK(std::fabs(f0 - f0_ref) / std::fabs(f0_ref) < 1e-12);

        // The fitted table values: all bit-exact vs the reference.
        const auto ref_rows = read_indexed_rows(fixture("g6_ifunc", "t2.par"), "IFUNC");
        CHECK(ref_rows.size() == 5);
        const IfuncState& table = model.ifunc_table();
        CHECK(table.v.size() == 5);
        for (std::size_t k = 0; k < ref_rows.size() && k < table.v.size(); ++k) {
            CHECK(table.t[k] == ref_rows[k][0]); // epochs untouched
            CHECK(std::fabs(static_cast<double>(table.v[k]) - ref_rows[k][1]) < 1e-19);
        }
    }

    // --- DMMODEL fixture (6 points + CONSTRAIN DMMODEL_MEAN) ----------------
    testkit::section("G6-dmmodel golden: DMMODEL fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("g6_dmmodel", "dmmodel.par"));
        TimFile tim = read_tim_file(fixture("g6_dmmodel", "dmmodel.tim"));
        FitSolution solution;
        run_fit(model, tim, solution);

        const double f0_ref = read_value(fixture("g6_dmmodel", "t2.par"), "F0");
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        CHECK(f0 == f0_ref); // bit-exact

        // The fitted table values share a rigid offset along the
        // [table-constant, ZERO] degeneracy (DEVIATIONS #16 class): compare
        // with the mean removed.
        const auto ref_rows = read_exact_rows(fixture("g6_dmmodel", "t2.par"), "_DM");
        CHECK(ref_rows.size() == 6);
        const DmoffsState& table = model.dmoffs_table();
        CHECK(table.dm.size() == 6);
        double ref_mean = 0;
        double my_mean = 0;
        for (std::size_t k = 0; k < 6; ++k) {
            ref_mean += ref_rows[k][1] / 6.0;
            my_mean += static_cast<double>(table.dm[k]) / 6.0;
        }
        for (std::size_t k = 0; k < 6; ++k) {
            const double ref_de = ref_rows[k][1] - ref_mean;
            const double my_de = static_cast<double>(table.dm[k]) - my_mean;
            CHECK(std::fabs(my_de - ref_de) < 1e-19);
            CHECK(table.dm_mjd[k] == ref_rows[k][0]);
        }
    }

    const int status = testkit::report("test_table");
    return status;
}
