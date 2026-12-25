// Covariance-model tests: the -dcf MODEL keyword scripts (script-DCF
// equivalence, PSR filter, INCLUDE, T2PowerLaw/Matern goldens against the
// committed references, error paths) and the CONSTRAIN IFUNC_COV
// constraint rows (analytic white-noise check — DEVIATIONS #36).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/noise_model.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <unistd.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_covmodel/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag;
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

/// One GLS fit iteration (mirrors apps/pham.cpp: sort, inflation upstream,
/// residuals -> design -> GLS with the row context -> updates).
phametron::FitSolution gls_step(phametron::TimingModel& model,
                                const std::vector<phametron::ToaInput>& toas,
                                const std::string& covar_source)
{
    // t2fit.C:179: the cholesky fit is a weighted fit — fitMode 1 forced.
    model.config().weighted_fit = true;
    std::vector<double> row_sats;
    std::vector<double> row_freqs;
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, toas, nullptr);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, toas, caches);
    for (const std::size_t obs : design.observation_indices) {
        row_sats.push_back(static_cast<double>(toas[obs].site_arrival_time.days));
        row_freqs.push_back(toas[obs].observing_frequency_mhz);
    }
    const phametron::FitSolution solution =
        phametron::solve_least_squares_gls(design,
                                           covar_source,
                                           true,
                                           row_sats,
                                           row_freqs,
                                           model.config().pulsar_name);
    phametron::apply_parameter_updates(model, design, solution);
    return solution;
}

double fitted_f0(const phametron::TimingModel& model)
{
    return static_cast<double>(model.numeric_or("F0", 0.0L));
}

} // namespace

int main()
{
    using namespace phametron;

    // The script keywords reference their inner files CWD-relatively — the
    // reference's own semantics (no directory tracking). Run from the
    // fixture directory and restore afterwards.
    const std::string original_cwd = [] {
        std::vector<char> buffer(4096);
        return std::string(getcwd(buffer.data(), buffer.size()));
    }();
    chdir((std::string(PHAMETRON_TEST_DATA) + "/golden/g6_covmodel").c_str());

    // --- script DCF == plain DCF, bit for bit -------------------------------
    testkit::section("MODEL script with DCF reproduces the plain file exactly");
    {
        TimFile tim = read_tim_file(fixture("gls.tim"));
        TimingModel plain = read_par_file(fixture("gls.par"));
        TimingModel scripted = read_par_file(fixture("gls.par"));
        // The cholesky fit forces fitMode 1 (t2fit.C:179), and the preProcess
        // EFAC/EQUAD inflation runs before it (the committed reference
        // includes both).
        plain.config().weighted_fit = true;
        apply_noise_inflation(plain, tim.toas);
        apply_noise_inflation(scripted, tim.toas);

        // The plain file goes through the 3-arg form (no script context).
        const std::vector<ToaCache> caches = compute_residuals(plain, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(plain, tim.toas, caches);
        const FitSolution s1 =
            solve_least_squares_gls(design, fixture("covar.dat"), true);
        apply_parameter_updates(plain, design, s1);

        gls_step(scripted, tim.toas, fixture("model_dcf.dcf"));
        CHECK(fitted_f0(plain) == fitted_f0(scripted)); // bit-exact

        // And both match the committed tempo2 reference.
        const double f0_ref = read_par_value(fixture("t2_gls.par"), "F0");
        CHECK(fitted_f0(plain) == f0_ref);
    }

    // --- PSR filter: a non-matching pulsar skips the DCF --------------------
    testkit::section("PSR filter gates the script entries");
    {
        TimingModel model = read_par_file(fixture("gls.par"));
        TimFile tim = read_tim_file(fixture("gls.tim"));
        apply_noise_inflation(model, tim.toas);
        gls_step(model, tim.toas, fixture("model_wrongpsr.dcf"));
        const double f0 = fitted_f0(model);
        const double f0_ref = read_par_value(fixture("t2_model_wrongpsr.par"), "F0");
        CHECK(f0 == f0_ref); // bit-exact
        // Sanity: the rejected-DCF fit is NOT the plain-DCF fit (the
        // covariance really was dropped).
        CHECK(f0 != read_par_value(fixture("t2_gls.par"), "F0"));
    }

    // --- INCLUDE chains ------------------------------------------------------
    testkit::section("INCLUDE recursion");
    {
        TimingModel model = read_par_file(fixture("gls.par"));
        TimFile tim = read_tim_file(fixture("gls.tim"));
        apply_noise_inflation(model, tim.toas);
        gls_step(model, tim.toas, fixture("outer.dcf"));
        CHECK(fitted_f0(model) == read_par_value(fixture("t2_outer.par"), "F0"));
    }

    // --- T2PowerLaw golden ---------------------------------------------------
    testkit::section("MODEL T2PowerLaw vs committed tempo2 reference");
    {
        TimingModel model = read_par_file(fixture("gls.par"));
        TimFile tim = read_tim_file(fixture("gls.tim"));
        apply_noise_inflation(model, tim.toas);
        gls_step(model, tim.toas, fixture("pl.dcf"));
        const double f0 = fitted_f0(model);
        const double f0_ref = read_par_value(fixture("t2_pl.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-14);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_pl.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
        const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
        const double f1_ref = read_par_value(fixture("t2_pl.par"), "F1");
        CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < 1e-8);
    }

    // --- Matern closed-form golden -------------------------------------------
    testkit::section("MODEL T2Matern1.5 vs committed tempo2 reference");
    {
        TimingModel model = read_par_file(fixture("gls.par"));
        TimFile tim = read_tim_file(fixture("gls.tim"));
        apply_noise_inflation(model, tim.toas);
        gls_step(model, tim.toas, fixture("matern.dcf"));
        CHECK(fitted_f0(model) == read_par_value(fixture("t2_matern.par"), "F0"));
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_matern.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
    }

    // --- error paths ---------------------------------------------------------
    testkit::section("MODEL error paths");
    {
        const std::string bad = temp_path("covmodel_bad.dcf");
        {
            std::ofstream out(bad);
            out << "MODEL T2NoSuchModel 1.0 2.0\n";
        }
        bool threw = false;
        try {
            build_covariance_cholesky(bad, { 0.0, 1.0, 2.0 }, { 1e-6, 1e-6, 1e-6 });
        } catch (const Error& error) {
            threw = std::string(error.what()).find("not understood") != std::string::npos;
        }
        CHECK(threw);
        std::remove(bad.c_str());

        const std::string short_dcf = temp_path("covmodel_short.dcf");
        {
            std::ofstream out(short_dcf);
            out << "1\n1.0\n"; // claims ndays from the span but has 1 value
        }
        threw = false;
        try {
            build_covariance_cholesky(short_dcf,
                                      { 0.0, 1.0, 2.0, 3.0, 4.0 },
                                      { 1e-6, 1e-6, 1e-6, 1e-6, 1e-6 });
        } catch (const Error& error) {
            threw = std::string(error.what()).find("Incorrect number of days")
                    != std::string::npos;
        }
        CHECK(threw);
        std::remove(short_dcf.c_str());
    }

    // --- fitted-IFUNC regression (SIFUNC gate) -------------------------------
    // "SIFUNC <mode> 1" must set the IFUNC gate and build the table
    // columns — a latent gap fixed with the covariance milestone (the gate
    // parameter was never materialised, so the table silently never fit).
    testkit::section("fitted IFUNC table vs committed tempo2 reference");
    {
        TimingModel model = read_par_file(fixture("ifunc_fit.par"));
        TimFile tim = read_tim_file(fixture("ifunc.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        CHECK(fitted_f0(model) == read_par_value(fixture("t2_ifuncfit.par"), "F0"));
        const IfuncState& table = model.ifunc_table();
        // The outpar prints the table with %.10f — compare at that precision.
        CHECK(std::fabs(static_cast<double>(table.v[0]) - 0.0023716737) < 5e-11);
    }

    // --- CONSTRAIN IFUNC_COV: assembly check ---------------------------------
    // With a constant covariance C = 1 the assembled matrix is J + 1e-10 I
    // (J = all ones), whose Cholesky factor is NOT diagonal — constraint
    // row ii carries L[ii][k] on IFUNC column k. The rows are verified
    // element-by-element against cholesky_decompose of the same matrix:
    // the test pins the ASSEMBLY (row placement, weight placement, RHS),
    // while the numeric machinery itself is golden-verified through the
    // -dcf sections above. (No binary golden exists for IFUNC_COV — the
    // reference's constraints_covar_ifunc reads a row-foreign element,
    // DEVIATIONS #36.)
    testkit::section("IFUNC_COV rows: assembly vs direct Cholesky of the same matrix");
    {
        TimingModel model = read_par_file(fixture("ifunc_fit.par"));
        model.config().ifunc_cov_files.push_back("white.dcf");
        TimFile tim = read_tim_file(fixture("ifunc.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        const IfuncState& table = model.ifunc_table();
        const std::size_t n = table.t.size();
        CHECK(n == 5);
        CHECK(design.data_rows == tim.toas.size());
        CHECK(design.residuals.size() == tim.toas.size() + n);

        // The same matrix the reader assembles: constant C = 1 on every
        // table-pair lag (span 6 days, table fully inside the 40-day
        // covarFunc), + the reference's 1e-5 prior errors squared.
        std::vector<std::vector<double>> expected_matrix(n, std::vector<double>(n, 1.0));
        for (std::size_t i = 0; i < n; ++i) {
            expected_matrix[i][i] += 1.0e-5 * 1.0e-5;
        }
        const CholeskyFactor expected = cholesky_decompose(expected_matrix);

        for (std::size_t ii = 0; ii < n; ++ii) {
            const std::size_t row = tim.toas.size() + ii;
            CHECK(design.residuals[row] == 0.0);
            for (const FitColumn& column : design.columns) {
                const double value = column.values[row];
                const std::size_t element = static_cast<std::size_t>(column.element);
                if (column.parameter_name == "IFUNC") {
                    // L is lower-triangular: entries above the diagonal
                    // are exactly 0.
                    const double want = element <= ii ? expected.lower[ii][element] : 0.0;
                    CHECK(std::fabs(value - want) < 1e-15);
                } else {
                    CHECK(value == 0.0);
                }
            }
        }
    }

    chdir(original_cwd.c_str());

    const int status = testkit::report("test_covmodel");
    return status;
}
