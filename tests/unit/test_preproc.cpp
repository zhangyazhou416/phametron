// Pre-processing and par-keyword compatibility (PARITY §13.2):
//   TOFFSET, -to TOA flags, FJUMP, CLK_CORR_CHAIN, EPHEM_FILE, TEMPO1,
//   NITS, RNAMP/RNIDX/TNChromSubPolyOrd, P/Pdot aliases, ecliptic PM aliases
//   (including second-order PMLAMBDA2/PMBETA2), and the small stored
//   aliases DTHETA / BP / BPP / TSPAN / NSPAN.

#include "check.hpp"

#include "phametron/clock/clock_chain.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_preproc/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_preproc_" + tag;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    if (model.config().ephem_direct) {
        return phametron::Ephemeris::open(model.config().ephem,
                                          model.config().units != "TDB");
    }
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

std::vector<double> read_reference_residuals(const std::string& path)
{
    std::vector<double> residuals;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double x = 0, residual = 0, err = 0;
        if (stream >> x >> residual >> err) {
            residuals.push_back(residual);
        }
    }
    return residuals;
}

void check_residual_golden(const std::string& par_name,
                           const std::string& tim_name,
                           const std::string& ref_name)
{
    phametron::TimingModel model = phametron::read_par_file(fixture(par_name));
    phametron::TimFile tim = phametron::read_tim_file(fixture(tim_name));
    phametron::apply_par_toa_offsets(model, tim.toas);
    phametron::apply_toa_flag_time_offsets(tim.toas);
    phametron::generate_fjump(model, tim.toas);
    const std::unique_ptr<phametron::Ephemeris> ephem = open_ephemeris(model);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephem.get());
    const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
    CHECK(ref.size() == tim.toas.size());
    double worst = 0.0;
    for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
        worst =
            std::max(worst,
                     std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
    }
    CHECK(worst < 1.0e-10);
}

std::vector<double> read_par_tokens(const std::string& path, const std::string& name)
{
    std::ifstream in(path);
    std::string line;
    std::vector<double> out;
    while (std::getline(in, line)) {
        if (line.rfind(name + " ", 0) == 0) {
            std::istringstream stream(line.substr(name.size()));
            std::string token;
            while (stream >> token) {
                out.push_back(std::atof(token.c_str()));
            }
        }
    }
    return out;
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

    testkit::section("TOFFSET: site alias, flags, freq/MJD windows");
    check_residual_golden("toff1.par", "clocks_flag.tim", "ref_toff1_res.dat");
    check_residual_golden("toff2.par", "clocks_flag.tim", "ref_toff2_res.dat");

    testkit::section("-to TOA flag time offset");
    check_residual_golden("toflag.par", "toflag.tim", "ref_toflag_res.dat");

    testkit::section("FJUMP: generated JUMP/FDJUMP (reference zero-scale quirk)");
    {
        TimingModel model = read_par_file(fixture("fju.par"));
        TimFile tim = read_tim_file(fixture("fju.tim"));
        apply_par_toa_offsets(model, tim.toas);
        apply_toa_flag_time_offsets(tim.toas);
        generate_fjump(model, tim.toas);
        const std::unique_ptr<Ephemeris> ephem = open_ephemeris(model);
        std::vector<ToaCache> caches = compute_residuals(model, tim.toas, ephem.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Svd);
        apply_parameter_updates(model, design, solution);
        caches = compute_residuals(model, tim.toas, ephem.get());
        const std::vector<double> ref =
            read_reference_residuals(fixture("ref_fju_res.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-10);
        // Generated JUMP is refused as all-zero (obsn.jumpScale == 0 in the
        // reference); only the FDJUMP column contributes.
        CHECK(model.fd_jump_state().jumps.size() == 1);
        const double fd_value = model.fd_jump_state().jumps[0].value;
        double ref_fd_value = 0.0;
        {
            std::ifstream ref_in(fixture("ref_fju_out.par"));
            std::string line;
            while (std::getline(ref_in, line)) {
                if (line.rfind("FDJUMP0 ", 0) == 0) {
                    std::istringstream stream(line);
                    std::string kw, cond, flag_val;
                    double val = 0.0;
                    stream >> kw >> cond >> flag_val >> val;
                    ref_fd_value = val;
                }
            }
        }
        CHECK(std::fabs(fd_value - ref_fd_value) < 1.0e-12);
        const std::string out_path = temp_path("fju_out.par");
        write_par_file(model, out_path);
        std::ifstream in(out_path);
        std::ostringstream content;
        content << in.rdbuf();
        CHECK(content.str().find("JUMP -f 2000 0 1") != std::string::npos);
        CHECK(content.str().find("FDJUMP0 -f 2000 ") != std::string::npos);
        std::remove(out_path.c_str());
    }

    testkit::section("CLK_CORR_CHAIN: custom clock sequence and validation");
    {
        TimingModel model = read_par_file(fixture("chain.par"));
        const TimFile tim = read_tim_file(fixture("clocks.tim"));
        const std::unique_ptr<Ephemeris> ephem = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephem.get());
        const std::vector<double> ref =
            read_reference_residuals(fixture("ref_chain_res.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-10);

        const std::string bad_path = temp_path("bad_chain.par");
        {
            std::ifstream in(fixture("clocks.par"));
            std::ofstream out(bad_path);
            out << in.rdbuf();
            out << "\nCLK_CORR_CHAIN gpst2utc.clk gbt2gps.clk\n";
        }
        bool threw = false;
        try {
            TimingModel bad = read_par_file(bad_path);
            const std::unique_ptr<Ephemeris> bad_ephem = open_ephemeris(bad);
            compute_residuals(bad, tim.toas, bad_ephem.get());
        } catch (const Error&) {
            threw = true;
        }
        CHECK(threw);
        std::remove(bad_path.c_str());
    }

    testkit::section("EPHEM_FILE explicit ephemeris path");
    {
        const std::string par_path = temp_path("ephemfile.par");
        std::string base;
        {
            std::ifstream in(fixture("clocks.par"));
            std::ostringstream ss;
            ss << in.rdbuf();
            base = ss.str();
        }
        const std::string ephem_path = runtime_data_root() + "/ephemeris/DE440.1950.2050";
        const std::size_t pos = base.find("EPHEM DE440");
        base.replace(pos, std::string("EPHEM DE440").size(), "EPHEM_FILE " + ephem_path);
        {
            std::ofstream out(par_path);
            out << base;
        }
        TimingModel model = read_par_file(par_path);
        CHECK(model.config().ephem_direct);
        CHECK(model.config().ephem == ephem_path);
        const TimFile tim = read_tim_file(fixture("clocks.tim"));
        const std::unique_ptr<Ephemeris> ephem = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephem.get());
        const std::vector<double> ref =
            read_reference_residuals(fixture("ref_base_res.dat"));
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-10);
        std::remove(par_path.c_str());
    }

    testkit::section("par TEMPO1 preset + residual");
    {
        TimingModel model = read_par_file(fixture("tempo1.par"));
        CHECK(model.config().units == "TDB");
        CHECK(model.config().timeeph == "FB90");
        CHECK(!model.config().dilate_freq);
        CHECK(!model.config().planet_shapiro);
        CHECK(model.config().t2c == "TEMPO");
        CHECK(!model.config().troposphere);
        check_residual_golden("tempo1.par", "events.tim", "ref_tempo1_res.dat");
    }

    testkit::section("par NITS");
    {
        const std::string par_path = temp_path("nits.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ test\nNITS 3\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.config().nits == 3);
        std::remove(par_path.c_str());
    }

    testkit::section("RNAMP / RNIDX / TNChromSubPolyOrd");
    {
        const TimingModel model = read_par_file(fixture("rna.par"));
        CHECK(std::fabs(model.noise().tn_red_amp - (-14.5)) < 1.0e-12);
        CHECK(std::fabs(model.noise().tn_red_gam - 3.2) < 1.0e-12);
        CHECK(model.noise().tn_red_c == 6); // explicit TNRedC after RNAMP
        CHECK(static_cast<int>((model.noise().tn_subtract_poly >> 24) & 0xFFULL) == 1);

        const std::string rna_only_path = temp_path("rna_only.par");
        {
            std::ofstream out(rna_only_path);
            out << "PSRJ test\nRNAMP 1.0D-12\nRNIDX 4.0\n";
        }
        const TimingModel rna_only = read_par_file(rna_only_path);
        const double raw = std::pow(10.0, rna_only.noise().tn_red_amp);
        const double expected_raw =
            2.0 * M_PI * std::pow(3.0, 0.5) / (86400.0 * 365.25 * 1.0e6) * 1.0e-12;
        CHECK(std::fabs(raw - expected_raw) / expected_raw < 1.0e-12);
        CHECK(rna_only.noise().tn_red_c == 100);
        CHECK(rna_only.noise().tn_red_gam == -4.0);
        std::remove(rna_only_path.c_str());

        // Fit one step exactly as test_tnfam's fit_step and compare to the
        // reference outpar produced from the same par.
        TimingModel fit_model = read_par_file(fixture("rna.par"));
        const TimFile tim =
            read_tim_file(std::string(PHAMETRON_TEST_DATA) + "/golden/g6_tnfam/coe.tim");
        const std::unique_ptr<Ephemeris> ephem = open_ephemeris(fit_model);
        const std::vector<ToaCache> caches =
            compute_residuals(fit_model, tim.toas, ephem.get());
        const DesignMatrix design = build_design_matrix(fit_model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Svd);
        apply_parameter_updates(fit_model, design, solution);
        subtract_tn_poly(fit_model, tim.toas, caches);
        const std::vector<double> f0_ref =
            read_par_tokens(fixture("ref_rna_out.par"), "F0");
        const std::vector<double> f1_ref =
            read_par_tokens(fixture("ref_rna_out.par"), "F1");
        CHECK(!f0_ref.empty() && !f1_ref.empty());
        const double f0 = static_cast<double>(fit_model.numeric_or("F0", 0.0L));
        const double f1 = static_cast<double>(fit_model.numeric_or("F1", 0.0L));
        CHECK(std::fabs(f0 - f0_ref[0]) / std::fabs(f0_ref[0]) < 1.0e-12);
        CHECK(std::fabs(f1 - f1_ref[0]) / std::fabs(f1_ref[0]) < 1.0e-12);
    }

    testkit::section("P / Pdot / F aliases and ecliptic PM aliases");
    check_residual_golden("paliases.par", "events.tim", "ref_paliases_res.dat");
    check_residual_golden("ecl.par", "clocks.tim", "ref_ecl_res.dat");
    {
        const std::string par_path = temp_path("spin_alias.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ test\nP 0.004856 0\nPdot -4.8737 0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(
            std::fabs(static_cast<double>(model.numeric_or("F0", 0.0L)) - 1.0 / 0.004856)
            < 1.0e-12);
        const double expected_f1 =
            -1.0 * static_cast<double>(model.numeric_or("F0", 0.0L))
            * static_cast<double>(model.numeric_or("F0", 0.0L)) * (-4.8737) * 1.0e-15;
        CHECK(std::fabs(static_cast<double>(model.numeric_or("F1", 0.0L)) - expected_f1)
              < 1.0e-30);
        std::remove(par_path.c_str());
    }

    testkit::section("stored aliases DTHETA / BP / BPP / TSPAN / NSPAN");
    {
        const std::string par_path = temp_path("stored_alias.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ test\nDTHETA 1.2e-6\nBP -3.0\nBPP 4.0\nNSPAN 30\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.find_parameter("DTH") != nullptr
              && model.find_parameter("DTH")->value == 1.2e-6L);
        CHECK(model.find_parameter("BP") != nullptr
              && model.find_parameter("BP")->value == -3.0L);
        CHECK(model.find_parameter("BPP") != nullptr
              && model.find_parameter("BPP")->value == 4.0L);
        CHECK(model.find_parameter("TSPAN") != nullptr
              && model.find_parameter("TSPAN")->value == 30.0L);
        std::remove(par_path.c_str());
    }

    return testkit::report("preproc");
}
