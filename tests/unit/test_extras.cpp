// M5u small-model tests: PMRV (radial-velocity astrometric delay + fit
// column), NE_SW_IFUNC solar-wind density table (residual + fit + update),
// TIMEEPH FB90 time ephemeris, and the DMMODEL_X constraint pair — against
// the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_m5u/" + name;
}

double read_par_value(const std::string& path, const std::string& keyword, int column = 1)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        std::vector<std::string> tokens;
        std::string token;
        while (stream >> token) {
            tokens.push_back(token);
        }
        if (tokens.size() < static_cast<std::size_t>(column)) {
            return 0.0;
        }
        return std::atof(tokens[static_cast<std::size_t>(column) - 1].c_str());
    }
    return 0.0;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

/// One fit iteration, app-level loop.
void fit_once(phametron::TimingModel& model,
              const phametron::TimFile& tim,
              const phametron::Ephemeris* ephemeris)
{
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephemeris);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, tim.toas, caches);
    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(model, design, solution);
}

std::vector<double> read_residuals_file(const std::string& path)
{
    std::vector<double> values;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double x = 0, r = 0, e = 0;
        if (stream >> x >> r >> e) {
            values.push_back(r);
        }
    }
    return values;
}

} // namespace

int main()
{
    using namespace phametron;
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // --- PMRV ----------------------------------------------------------------
    testkit::section("PMRV golden: radial-velocity delay + fit column");
    {
        TimingModel model = read_par_file(fixture("pmrv.par"));
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        fit_once(model, tim, ephemeris.get());
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_pmrv.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-15);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_pmrv.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);

        // The PMRV residual term actually contributes: a model with PMRV 0
        // differs from the pmrv.par prefit residuals.
        TimingModel with_pmrv = read_par_file(fixture("pmrv.par"));
        const std::vector<ToaCache> residuals_pmrv =
            compute_residuals(with_pmrv, tim.toas, ephemeris.get());
        TimingModel zeroed = read_par_file(fixture("pmrv.par"));
        zeroed.find_parameter("PMRV")->value = 0.0L;
        const std::vector<ToaCache> residuals_zero =
            compute_residuals(zeroed, tim.toas, ephemeris.get());
        double max_change = 0;
        for (std::size_t i = 0; i < residuals_pmrv.size(); ++i) {
            max_change = std::max(
                max_change,
                std::fabs(static_cast<double>(residuals_pmrv[i].residual.value
                                              - residuals_zero[i].residual.value)));
        }
        CHECK(max_change > 0.0);
    }

    // --- NE_SW_IFUNC ---------------------------------------------------------
    testkit::section("NE_SW_IFUNC golden: solar-wind density table fit");
    {
        TimingModel model = read_par_file(fixture("nesw.par"));
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        CHECK(model.find_parameter("NE_SW_IFUNC")->is_fitted);
        CHECK(model.ne_sw_ifunc_table().t.size() == 3);
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        fit_once(model, tim, ephemeris.get());
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_nesw.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-14);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_nesw.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);

        // Fitted table values: compare the first entry with the reference
        // (values are large and weakly constrained — solver rounding level).
        std::ifstream ref(fixture("t2_nesw.par"));
        std::string line;
        double ref_v0 = 0;
        while (std::getline(ref, line)) {
            if (line.rfind("_NE_SW", 0) == 0) {
                std::istringstream stream(line.substr(6));
                double t = 0, v = 0, e = 0;
                stream >> t >> v >> e;
                ref_v0 = v;
                break;
            }
        }
        CHECK(ref_v0 != 0.0);
        const double v0 = static_cast<double>(model.ne_sw_ifunc_table().v[0]);
        CHECK(std::fabs(v0 - ref_v0) / std::fabs(ref_v0) < 1e-8);
    }

    // --- FB90 time ephemeris -------------------------------------------------
    testkit::section("TIMEEPH FB90 residuals vs committed reference");
    {
        TimingModel model = read_par_file(fixture("fb.par"));
        CHECK(model.config().timeeph == "FB90");
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref = read_residuals_file(fixture("t2_fb.dat"));
        CHECK(ref.size() == tim.toas.size());
        // Compare the SHAPE: the residuals.dat files differ by the reference
        // DC convention constant (DEVIATIONS #7) — subtract the mean offset.
        double mean_diff = 0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            mean_diff += static_cast<double>(caches[i].residual.value) - ref[i];
        }
        mean_diff /= static_cast<double>(ref.size());
        double worst = 0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(worst,
                             std::fabs(static_cast<double>(caches[i].residual.value)
                                       - ref[i] - mean_diff));
        }
        CHECK(worst < 1e-11);
    }

    // --- DMMODEL_X ------------------------------------------------------------
    testkit::section("CONSTRAIN DMMODEL_X golden: mean + cw_0 rows");
    {
        TimingModel model = read_par_file(fixture("dx.par"));
        const TimFile tim = read_tim_file(fixture("dmmodel.tim"));
        // The dmmodel fixture is '@' data — no ephemeris needed.
        fit_once(model, tim, nullptr);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_dx.par"), "F0");
        CHECK(f0 == f0_ref);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_dx.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
    }

    const int status = testkit::report("test_extras");
    return status;
}
