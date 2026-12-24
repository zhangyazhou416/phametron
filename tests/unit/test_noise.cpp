// Noise-layer tests: EFAC/EQUAD preProcess inflation math, the covariance
// function file reader, Cholesky whitening, and the G6n GLS golden fixture
// (F0/F1 bit-exact against the committed tempo2 reference).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/noise_model.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_noise/" + name;
}

void write_text(const std::string& path, const std::string& content)
{
    std::ofstream out(path);
    out << content;
}

/// One iteration of the pham fit loop on the GLS path (the app-level
/// orchestration is three of these lines; see apps/pham.cpp).
phametron::FitSolution gls_step(phametron::TimingModel& model,
                                const std::vector<phametron::ToaInput>& toas,
                                const std::string& covar_file,
                                phametron::DesignMatrix& design_out)
{
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, toas, nullptr);
    design_out = phametron::build_design_matrix(model, toas, caches);
    return phametron::solve_least_squares_gls(design_out, covar_file, true);
}

double read_par_value(const std::string& path, const std::string& name)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(name + " ", 0) == 0) {
            return std::atof(line.substr(name.size()).c_str());
        }
    }
    return 0.0;
}

} // namespace

int main()
{
    using namespace phametron;

    // --- EFAC/EQUAD inflation (preProcess.C:314-415 port) ------------------
    testkit::section("apply_noise_inflation: T2 and TN blocks");

    {
        TimingModel model;
        // .par-side entries: T2EFAC -fe 1400 1.5 / T2EQUAD -fe 1400 3.0
        ParsedParLine efac;
        efac.name = "T2EFAC";
        efac.value_text = "-fe";
        efac.extra = { "1400", "1.5" };
        const ParameterDescriptor* d = parameter_registry().lookup("T2EFAC");
        CHECK(d != nullptr);
        d->apply(model, efac);
        ParsedParLine equad;
        equad.name = "T2EQUAD";
        equad.value_text = "-fe";
        equad.extra = { "1400", "3.0" };
        parameter_registry().lookup("T2EQUAD")->apply(model, equad);
        CHECK(model.noise().t2_efac.size() == 1);
        CHECK(model.noise().t2_equad.size() == 1);

        ToaInput toa;
        toa.toa_uncertainty_us = 10.0;
        ToaFlag flag;
        flag.name = "fe"; // .tim flags store the name without '-'
        flag.value = "1400";
        toa.flags.push_back(flag);
        std::vector<ToaInput> toas{ toa };
        apply_noise_inflation(model, toas);
        // equad first: sqrt(10^2+3^2); then efac: x1.5
        const double expected = std::sqrt(10.0 * 10.0 + 3.0 * 3.0) * 1.5;
        CHECK(std::fabs(toas[0].toa_uncertainty_us - expected) < 1e-12);

        // A TOA without the matching flag gets only the T2GLOBALEFAC (=1)
        ToaInput plain;
        plain.toa_uncertainty_us = 10.0;
        std::vector<ToaInput> plains{ plain };
        apply_noise_inflation(model, plains);
        CHECK(plains[0].toa_uncertainty_us == 10.0);
    }

    {
        // TN block: TNEF scale, TNEQ quadrature in (10^(v+6))^2 us^2, and
        // the TNGlobalEF "> 0" gate (0 must NOT multiply).
        TimingModel model;
        ParsedParLine tneq;
        tneq.name = "TNEQ";
        tneq.value_text = "-fe";
        tneq.extra = { "1400", "-6.0" };
        parameter_registry().lookup("TNEQ")->apply(model, tneq);
        ParsedParLine gef;
        gef.name = "TNGlobalEF";
        gef.value_text = "0.0"; // gate: only > 0 multiplies
        parameter_registry().lookup("TNGlobalEF")->apply(model, gef);
        CHECK(model.noise().tn_global_ef == 0.0);
        CHECK(model.noise().tneq.size() == 1);

        ToaInput toa;
        toa.toa_uncertainty_us = 10.0;
        ToaFlag flag;
        flag.name = "fe";
        flag.value = "1400";
        toa.flags.push_back(flag);
        std::vector<ToaInput> toas{ toa };
        apply_noise_inflation(model, toas);
        const double equad_us = std::pow(10.0, -6.0 + 6.0); // 1 us
        const double expected = std::sqrt(10.0 * 10.0 + equad_us * equad_us);
        CHECK(std::fabs(toas[0].toa_uncertainty_us - expected) < 1e-12);
    }

    {
        // .tim GLOBAL_EFAC merges over the model (T2GLOBALEFAC is applied
        // unconditionally; TEMPO2's .par keyword does not even parse).
        TimingModel model;
        NoiseParameters tim_noise;
        tim_noise.t2_global_efac = 1.1;
        merge_tim_noise(model, tim_noise);
        ToaInput toa;
        toa.toa_uncertainty_us = 10.0;
        std::vector<ToaInput> toas{ toa };
        apply_noise_inflation(model, toas);
        CHECK(std::fabs(toas[0].toa_uncertainty_us - 11.0) < 1e-12);
    }

    // --- covariance function reader -----------------------------------------
    testkit::section("read_covariance_function + matrix");

    {
        const std::string path = "/tmp/phametron_test_covar.dat";
        // escale 2.0 (ignored with a warning). The reference engine derives
        // ndays = ceil(span + 1e-10), so an exact 2-day span gives ndays 3
        // and the file needs C(0)..C(3).
        write_text(path, "2.0\n4.0\n4.0\n1.0\n0.25\n");
        const CovarianceFunction covar = read_covariance_function(path, 2.0);
        CHECK(covar.ndays == 3);
        CHECK(covar.values.size() == 4);
        CHECK(covar.escale_factor == 2.0);
        std::remove(path.c_str());

        bool threw = false;
        std::fflush(stdout);
        try {
            write_text(path, "1.0\n4.0\n");
            read_covariance_function(path, 3.0); // needs 5 values, file has 1
        } catch (const phametron::Error& e) {
            threw = true;
        }
        CHECK(threw);
        std::remove(path.c_str());
    }

    {
        // Interpolation on |x_i - x_j|: lag 1.25 -> 0.75*C1 + 0.25*C2 with
        // C1=4, C2=1 -> 3.25; diagonal gains e^2 = 1.
        CovarianceFunction covar;
        covar.ndays = 2;
        covar.values = { 4.0, 4.0, 1.0 };
        const std::vector<double> x = { 0.0, 1.25 };
        const std::vector<double> e = { 1.0, 0.0 };
        const auto m = build_covariance_matrix(covar, x, e);
        CHECK(std::fabs(m[0][0] - 5.0) < 1e-15); // C(0) + 1^2
        CHECK(std::fabs(m[0][1] - 3.25) < 1e-15);
        CHECK(std::fabs(m[1][1] - 4.0) < 1e-15); // C(1.25) + 0

        bool threw = false;
        try {
            build_covariance_matrix(covar, { 0.0, 9.5 }, { 1.0, 1.0 }); // lag > ndays
        } catch (const phametron::Error&) {
            threw = true;
        }
        CHECK(threw);
    }

    // --- cholesky + whitening ------------------------------------------------
    testkit::section("cholesky_decompose + forward_substitute");

    {
        // A = L L^T with known L (positive definite).
        const std::vector<std::vector<double>> a{ { 4.0, 2.0, 0.4 },
                                                  { 2.0, 5.0, 1.0 },
                                                  { 0.4, 1.0, 6.0 } };
        const CholeskyFactor l = cholesky_decompose(a);
        CHECK(std::fabs(l.lower[0][0] - 2.0) < 1e-14);
        CHECK(std::fabs(l.lower[1][0] - 1.0) < 1e-14); // 2/2
        CHECK(std::fabs(l.lower[2][0] - 0.2) < 1e-14);
        // L L^T == A
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                double sum = 0;
                for (std::size_t k = 0; k <= j; ++k) {
                    sum += l.lower[i][k] * l.lower[j][k];
                }
                CHECK(std::fabs(sum - a[i][j]) < 1e-13);
            }
        }

        // Forward substitution solves L x = b exactly.
        const std::vector<double> b{ 2.0, 4.0, 7.0 };
        const std::vector<double> x = forward_substitute(l, b);
        for (std::size_t i = 0; i < 3; ++i) {
            double sum = 0;
            for (std::size_t j = 0; j <= i; ++j) {
                sum += l.lower[i][j] * x[j];
            }
            CHECK(std::fabs(sum - b[i]) < 1e-13);
        }

        // Non-positive-definite matrix fails loudly (T2cholDecomposition).
        bool threw = false;
        try {
            cholesky_decompose({ { 1.0, 2.0 }, { 2.0, 1.0 } }); // eigenvalue -1
        } catch (const phametron::Error&) {
            threw = true;
        }
        CHECK(threw);
    }

    // --- G6n golden fixture: GLS fit bit-parity ------------------------------
    testkit::section("G6n golden: -dcf fit vs committed tempo2 reference");

    {
        const double f0_ref = read_par_value(fixture("t2_gls.par"), "F0");
        const double f1_ref = read_par_value(fixture("t2_gls.par"), "F1");
        const double f0_efac_ref = read_par_value(fixture("t2_gls_efac.par"), "F0");
        const double f1_efac_ref = read_par_value(fixture("t2_gls_efac.par"), "F1");
        CHECK(f0_ref != 0.0);

        const std::string covar = fixture("covar.dat");
        auto run = [&](const std::string& par_file, const std::string& tim_file) {
            TimingModel model = read_par_file(fixture(par_file));
            TimFile tim = read_tim_file(fixture(tim_file));
            // The app-level GLS pre-process (apps/pham.cpp): sort once, then
            // fold the EFAC/EQUAD families into the TOA errors.
            std::sort(tim.toas.begin(),
                      tim.toas.end(),
                      [](const ToaInput& a, const ToaInput& b) {
                          return a.site_arrival_time.days < b.site_arrival_time.days;
                      });
            apply_noise_inflation(model, tim.toas);
            model.config().weighted_fit = true; // the cholesky path forces fitMode 1
            DesignMatrix design;
            const FitSolution solution = gls_step(model, tim.toas, covar, design);
            apply_parameter_updates(model, design, solution);
            return std::pair<double, double>{
                static_cast<double>(model.numeric_or("F0", 0.0L)),
                static_cast<double>(model.numeric_or("F1", 0.0L))
            };
        };

        const auto [f0, f1] = run("gls.par", "gls.tim");
        CHECK(f0 == f0_ref); // bit-exact
        CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < 1e-14);

        // EFAC variant: T2EFAC/T2EQUAD/TNEF/TNEQ/TNGlobalEF/EQ inflation.
        const auto [f0e, f1e] = run("gls_efac.par", "gls_efac.tim");
        CHECK(f0e == f0_efac_ref);
        CHECK(std::fabs(f1e - f1_efac_ref) / std::fabs(f1_efac_ref) < 1e-14);

        // Shuffled input: the reference engine sorts obsn before the cholesky
        // fit; phametron must produce the sorted-input solution.
        const auto [f0s, f1s] = run("gls.par", "gls_shuffled.tim");
        CHECK(f0s == f0);
        CHECK(std::fabs(f1s - f1) / std::fabs(f1) < 1e-14);
    }

    // --- G6-N golden fixture: TempoNest Fourier-GP fit ------------------------
    testkit::section("G6-N golden: TNRed Fourier fit vs committed tempo2 reference");

    {
        // The app-level fit loop (apps/pham.cpp): residuals -> design ->
        // solve -> updates -> the postfit polynomial projection (t2fit_postfit).
        auto run_fourier = [&](const std::string& par_file, const std::string& tim_file) {
            TimingModel model = read_par_file(par_file);
            TimFile tim = read_tim_file(tim_file);
            DesignMatrix design;
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, nullptr);
            design = build_design_matrix(model, tim.toas, caches);
            const FitSolution solution =
                solve_least_squares(design, true, SolverKind::Qr);
            apply_parameter_updates(model, design, solution);
            subtract_tn_poly(model, tim.toas, caches);
            return std::pair<double, double>{
                static_cast<double>(model.numeric_or("F0", 0.0L)),
                static_cast<double>(model.numeric_or("F1", 0.0L))
            };
        };

        const std::string nl = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_nestlike/";
        struct Case {
            const char* par;
            const char* ref;
            double tolerance;
        };
        // F1 is a weakly-constrained parameter: its relative agreement sits
        // at the projected floor of the shared residual base (the same
        // pattern as the G5 fit comparisons in docs/DEVIATIONS.md #11).
        const Case cases[] = {
            { "nestlike.par", "t2_nestlike.par", 1e-13 },
            { "nestlike_full.par", "t2_nestlike_full.par", 1e-11 },
            { "nestlike_dm.par", "t2_nestlike_dm.par", 1e-10 },
        };
        for (const Case& case_ : cases) {
            const double f0_ref = read_par_value(nl + case_.ref, "F0");
            const double f1_ref = read_par_value(nl + case_.ref, "F1");
            const auto [f0, f1] = run_fourier(nl + case_.par, nl + "nestlike.tim");
            CHECK(std::fabs(f0 - f0_ref) / std::fabs(f0_ref) < case_.tolerance);
            CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < case_.tolerance);
        }
    }

    const int status = testkit::report("test_noise");
    return status;
}
