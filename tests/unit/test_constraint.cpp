// CONSTRAIN PARAM Gaussian-prior tests: parsing, the G6-constrain golden
// fixture fitted against the committed reference, the augmented-RHS
// application (the reference SVD path drops it — pham follows the QR
// branch), and the loud-failure paths.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_constrain/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag;
}

/// Read one par keyword's numeric column (1-based; column 3 is the outpar
/// error). Tokens parse through atof: sexagesimal tokens ("00:00:00") trip
/// operator>>'s failbit.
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

/// One iteration of the pham fit loop (the ephemeris open mirrors
/// apps/operations.cpp open_ephemeris).
phametron::FitSolution fit_step(phametron::TimingModel& model,
                                const std::vector<phametron::ToaInput>& toas)
{
    std::unique_ptr<phametron::Ephemeris> ephemeris;
    if (model.config().ephem.empty()) {
        ephemeris = nullptr;
    } else {
        ephemeris = phametron::Ephemeris::open(
            phametron::resolve_ephemeris_path(model.config().ephem),
            model.config().units != "TDB");
    }
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, toas, ephemeris.get());
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, toas, caches);
    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(model, design, solution);
    return solution;
}

} // namespace

int main()
{
    using namespace phametron;

    // Chain-site residuals need the runtime data tree; point the env at the
    // source config/ (the same tree the dev scripts export as $PHAMETRON).
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // --- parsing ------------------------------------------------------------
    testkit::section("CONSTRAIN PARAM parsing");
    {
        const std::string path = temp_path("constrain_parse.par");
        {
            std::ofstream out(path);
            out << "PSRJ J0000+0000\n"
                << "F0 205.9 0\n"
                << "CONSTRAIN PARAM F0 205.91 1e-9\n"
                << "CONSTRAIN PARAM RAJ 00:00:01.0 0.01\n"
                << "CONSTRAIN AUTO\n"
                << "CONSTRAIN DMMODEL_MEAN\n";
        }
        const TimingModel model = read_par_file(path);
        CHECK(model.config().parameter_priors.size() == 2);
        CHECK(model.config().parameter_priors[0].parameter == "F0");
        CHECK(model.config().parameter_priors[0].target == "205.91");
        CHECK(std::fabs(model.config().parameter_priors[0].uncertainty - 1e-9) < 1e-30);
        CHECK(model.config().parameter_priors[1].parameter == "RAJ");
        CHECK(model.config().parameter_priors[1].target == "00:00:01.0");
        CHECK(model.config().constrain_auto);
        CHECK(model.config().constrain_dmmodel_mean);
        std::remove(path.c_str());

        // Malformed line fails loudly with the file:line context.
        const std::string bad = temp_path("constrain_bad.par");
        {
            std::ofstream out(bad);
            out << "PSRJ J0000+0000\nCONSTRAIN PARAM F0 1.0\n";
        }
        bool threw = false;
        try {
            read_par_file(bad);
        } catch (const Error& error) {
            threw = std::string(error.what()).find("CONSTRAIN PARAM needs")
                        != std::string::npos
                    && std::string(error.what()).find("tmp_constrain_bad.par:2")
                           != std::string::npos;
        }
        CHECK(threw);
        std::remove(bad.c_str());
    }

    // --- G6-constrain golden -------------------------------------------------
    // coe data, F0/F1/RAJ/DECJ/PMRA/PMDEC fitted, five CONSTRAIN PARAM rows
    // whose targets equal the par values (RHS = 0): the committed reference
    // pins the parameters, and the errors exercise every weight conversion
    // (plain, RAJ h:m:s, DECJ d:m:s, PMRA cos(dec) factor).
    testkit::section("G6-constrain golden vs committed tempo2 reference");
    {
        TimingModel model = read_par_file(fixture("constrain.par"));
        const TimFile tim = read_tim_file(fixture("minimal.tim"));
        CHECK(model.config().parameter_priors.size() == 5);
        fit_step(model, tim.toas);

        const auto* f0 = model.find_parameter("F0");
        const auto* f1 = model.find_parameter("F1");
        const auto* raj = model.find_parameter("RAJ");
        const auto* decj = model.find_parameter("DECJ");
        const auto* pmra = model.find_parameter("PMRA");
        const auto* pmdec = model.find_parameter("PMDEC");

        // Values: the pinned parameters sit at their par values up to solver
        // rounding; PMDEC rides a weak data direction (reference 17777.92...).
        CHECK(std::fabs(static_cast<double>(f0->value)
                        - read_par_value(fixture("t2c.par"), "F0"))
              < 1e-13);
        CHECK(std::fabs(static_cast<double>(f1->value)
                        - read_par_value(fixture("t2c.par"), "F1"))
                  / 4.9e-16
              < 1e-11);
        CHECK(std::fabs(static_cast<double>(raj->value)) < 1e-12);
        CHECK(std::fabs(static_cast<double>(decj->value)) < 1e-12);
        CHECK(std::fabs(static_cast<double>(pmra->value)
                        - read_par_value(fixture("t2c.par"), "PMRA"))
              < 1e-12);
        CHECK(std::fabs(static_cast<double>(pmdec->value)
                        - read_par_value(fixture("t2c.par"), "PMDEC"))
                  / 17777.9
              < 1e-11);

        // Errors: the reference prints RAJ errors in seconds of time and
        // DECJ errors in arcseconds (textOutput's unit conversions); F1's
        // carries 10 printed digits. PMRA/PMDEC values agree to ~1e-12
        // relative (QR-vs-SVD rounding on a constraint-dominated system).
        const double raj_err_s = read_par_value(fixture("t2c.par"), "RAJ", 3);
        CHECK(
            std::fabs(static_cast<double>(raj->uncertainty) * 43200.0 / M_PI - raj_err_s)
                / raj_err_s
            < 1e-9);
        const double decj_err_as = read_par_value(fixture("t2c.par"), "DECJ", 3);
        CHECK(std::fabs(static_cast<double>(decj->uncertainty) * 648000.0 / M_PI
                        - decj_err_as)
                  / decj_err_as
              < 1e-9);
        const double f0_err = read_par_value(fixture("t2c.par"), "F0", 3);
        CHECK(std::fabs(static_cast<double>(f0->uncertainty) - f0_err) / f0_err
              < 1e-8); // the reference prints ~9 significant digits here
        const double f1_err = read_par_value(fixture("t2c.par"), "F1", 3);
        CHECK(std::fabs(static_cast<double>(f1->uncertainty) - f1_err) / f1_err < 1e-9);
        const double pmra_err = read_par_value(fixture("t2c.par"), "PMRA", 3);
        CHECK(std::fabs(static_cast<double>(pmra->uncertainty) - pmra_err) / pmra_err
              < 1e-9);
        const double pmdec_err = read_par_value(fixture("t2c.par"), "PMDEC", 3);
        CHECK(std::fabs(static_cast<double>(pmdec->uncertainty) - pmdec_err) / pmdec_err
              < 1e-9);
    }

    // --- RHS application (the QR-branch semantics) ---------------------------
    // The reference's SVD path silently drops the constraint RHS (TKfit's
    // augmented_white_data stays 0), so the installed binary pins F0 instead
    // of pulling it to the target. pham applies the RHS as the source's QR
    // branch does: with a tight prior the fit lands on the target exactly.
    testkit::section("CONSTRAIN PARAM RHS pulls the parameter to the target");
    {
        const std::string par_path = temp_path("constrain_rhs.par");
        const std::string tim_path = temp_path("constrain_rhs.tim");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n"
                << "RAJ 00:00:00.0000 0\n"
                << "DECJ +00:00:00.0000 0\n"
                << "F0  205.93089372975930 1\n"
                << "F1  -4.8737e-16 1\n"
                << "PEPOCH 55264.000000\n"
                << "TZRMJD 55264.50000000000\n"
                << "TZRSITE @\n"
                << "TZRFREQ 1400.000000\n"
                << "REFPHS TZR\n"
                << "UNITS SI\n"
                << "CONSTRAIN PARAM F0 205.93089373050000 1e-12\n";
        }
        std::ifstream src(std::string(PHAMETRON_TEST_DATA)
                          + "/golden/g1_spin/minimal.tim");
        {
            std::ofstream out(tim_path);
            out << src.rdbuf();
        }
        TimingModel model = read_par_file(par_path);
        TimFile tim = read_tim_file(tim_path);
        fit_step(model, tim.toas);
        // The prior sigma (1e-12) dwarfs the data pull (~2e-7): F0 lands on
        // the 205.9308937305 target (7.4e-10 above the par value).
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        CHECK(std::fabs(f0 - 205.93089373050000) < 1e-15);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        CHECK(f0_err > 0.0 && f0_err < 1e-12); // prior-tightened, chisq-rescaled
        std::remove(par_path.c_str());
        std::remove(tim_path.c_str());
    }

    // --- loud failures -------------------------------------------------------
    testkit::section("CONSTRAIN PARAM failure paths");
    {
        // One synthetic barycentric TOA keeps the ephemeris out of the path.
        ToaInput toa;
        toa.site_arrival_time = MJD{ 55264.0L };
        toa.observatory_id = "@";
        toa.toa_uncertainty_us = 1.0;
        const std::vector<ToaInput> toas{ toa };

        // Prior on a name with no fitted column ('@' model — no ephemeris).
        TimingModel model = read_par_file(std::string(PHAMETRON_TEST_DATA)
                                          + "/golden/g1_spin/minimal.par");
        ParameterPrior bogus;
        bogus.parameter = "TOTALLY_UNSET";
        bogus.target = "1.0";
        bogus.uncertainty = 1.0;
        const_cast<PulsarParConfig&>(model.config()).parameter_priors.push_back(bogus);
        bool threw = false;
        try {
            build_design_matrix(model, toas, compute_residuals(model, toas, nullptr));
        } catch (const Error& error) {
            threw = std::string(error.what()).find("does not name a fitted")
                    != std::string::npos;
        }
        CHECK(threw);

        // A prior on the F1 factor path with F0 set assembles fine.
        TimingModel ok = read_par_file(std::string(PHAMETRON_TEST_DATA)
                                       + "/golden/g1_spin/minimal.par");
        ParameterPrior fprior;
        fprior.parameter = "F1";
        fprior.target = "-4.8737e-16";
        fprior.uncertainty = 1e-17;
        const_cast<PulsarParConfig&>(ok.config()).parameter_priors.push_back(fprior);
        threw = true;
        try {
            const DesignMatrix design =
                build_design_matrix(ok, toas, compute_residuals(ok, toas, nullptr));
            threw = design.residuals.size() != design.data_row_count() + 1;
        } catch (const Error&) {
            threw = true;
        }
        CHECK(!threw);
    }

    const int status = testkit::report("test_constraint");
    return status;
}
