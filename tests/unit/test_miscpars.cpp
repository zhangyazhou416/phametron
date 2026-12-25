// Miscellaneous small par keywords (M5z): IPM (solar-wind switch),
// WHITE_NOISE_MODEL (JITTER / START_TIME_JITTER / TOAERR_ZERO),
// AVERAGERES (avg.dat), BRAKE / TNBandDM / TNDMEvent / IBOOT (stored-only
// parameters) and the JUMP TEL not-equal semantics.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g2_coe/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_miscpars_" + tag;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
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

    // --- IPM 0 disables the solar wind ---------------------------------------
    testkit::section("IPM 0: solar-wind delay and basis zeroed");
    {
        TimingModel on = read_par_file(fixture("minimal.par"));
        const TimFile tim = read_tim_file(fixture("minimal.tim"));
        TimFile tim_ipm = read_tim_file(fixture("minimal.tim"));
        TimingModel off = read_par_file(fixture("minimal.par"));
        const std::string par_path = temp_path("ipm.par");
        {
            std::ofstream out(par_path);
            out << "IPM 0\n";
        }
        // Apply just the IPM 0 line to the copy (read_par_file needs a full par;
        // parse the minimal par + IPM line directly).
        std::string minimal;
        {
            std::ifstream in(fixture("minimal.par"));
            std::ostringstream ss;
            ss << in.rdbuf();
            minimal = ss.str();
        }
        {
            std::ofstream out(par_path);
            out << minimal << "IPM 0\n";
        }
        off = read_par_file(par_path);
        std::remove(par_path.c_str());
        CHECK(on.config().ipm == 1);
        CHECK(off.config().ipm == 0);
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(on);
        const std::vector<ToaCache> c_on =
            compute_residuals(on, tim.toas, ephemeris.get());
        const std::vector<ToaCache> c_off =
            compute_residuals(off, tim_ipm.toas, ephemeris.get());
        double max_on_tdis2 = 0.0;
        for (std::size_t i = 0; i < c_on.size(); ++i) {
            max_on_tdis2 = std::max(max_on_tdis2, std::fabs(c_on[i].tdis2_seconds));
            CHECK(c_off[i].tdis2_seconds == 0.0);
            CHECK(c_off[i].spherical_solar_wind == 0.0);
        }
        CHECK(max_on_tdis2 > 0.0); // the solar wind was active with IPM 1
    }

    // --- WHITE_NOISE_MODEL ---------------------------------------------------
    testkit::section("WHITE_NOISE_MODEL: JITTER / START_TIME_JITTER / TOAERR_ZERO");
    {
        TimingModel model = read_par_file(fixture("minimal.par"));
        model.config().white_noise_model_file = temp_path("wnf.txt");
        {
            std::ofstream out(model.config().white_noise_model_file);
            out << "JITTER -f L-wide -tobs 1.0e-5 1000\n";
            out << "START_TIME_JITTER -f L-narrow 2.0e-6\n";
        }
        std::vector<ToaInput> toas;
        {
            ToaInput a;
            a.toa_uncertainty_us = 10.0;
            a.flags.push_back({ "f", "L-wide" });
            a.flags.push_back({ "tobs", "600" });
            toas.push_back(a);
            ToaInput b;
            b.toa_uncertainty_us = 10.0;
            b.flags.push_back({ "f", "L-narrow" });
            toas.push_back(b);
            ToaInput c;
            c.toa_uncertainty_us = 10.0;
            c.flags.push_back({ "f", "other" });
            toas.push_back(c);
        }
        apply_noise_inflation(model, toas);
        // JITTER: wn = 1e-5*sqrt(1000/600), e0 = 10e-6 s ->
        // sqrt(e0^2 + wn^2) in seconds -> /1e-6 to us.
        const double wn = 1.0e-5 * std::sqrt(1000.0 / 600.0);
        const double expected_a =
            std::sqrt(std::pow(10.0e-6, 2) + std::pow(wn, 2)) / 1e-6;
        CHECK(std::fabs(toas[0].toa_uncertainty_us - expected_a) < 1e-9);
        const double expected_b =
            std::sqrt(std::pow(10.0e-6, 2) + std::pow(2.0e-6, 2)) / 1e-6;
        CHECK(std::fabs(toas[1].toa_uncertainty_us - expected_b) < 1e-9);
        CHECK(toas[2].toa_uncertainty_us == 10.0); // unmatched flag: untouched
        std::remove(model.config().white_noise_model_file.c_str());

        // TOAERR_ZERO zeroes every error.
        model.config().white_noise_model_file = temp_path("wnf2.txt");
        {
            std::ofstream out(model.config().white_noise_model_file);
            out << "TOAERR_ZERO\n";
        }
        apply_noise_inflation(model, toas);
        for (const ToaInput& t : toas) {
            CHECK(t.toa_uncertainty_us == 0.0);
        }
        std::remove(model.config().white_noise_model_file.c_str());
    }

    // --- stored-only parameters ----------------------------------------------
    testkit::section("BRAKE / TNBandDM / TNDMEvent / IBOOT parsing");
    {
        const std::string par_path = temp_path("stored.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "BRAKE 3.5 1\n";
            out << "TNBandDM 1.0e-10 -2.5 4\n";
            out << "TNDMEvent 55000.0 10.0 1.0e-12 -3.0 1 0 1\n";
            out << "TNDMEvent 55500.0 20.0 2.0e-12 -2.0 0 1 0\n";
            out << "IBOOT 100\n";
        }
        const TimingModel model = read_par_file(par_path);
        const ParameterValue* brake = model.find_parameter("BRAKE");
        CHECK(brake != nullptr && brake->is_set && brake->is_fitted);
        CHECK(brake->value == 3.5L);
        CHECK(model.config().tn_band_dm_amp == 1.0e-10);
        CHECK(model.config().tn_band_dm_gam == -2.5);
        CHECK(model.config().tn_band_dm_c == 4);
        CHECK(model.config().tndm_events.size() == 2);
        CHECK(model.config().tndm_events[0].start == 55000.0);
        CHECK(model.config().tndm_events[0].length == 10.0);
        CHECK(model.config().tndm_events[0].amp == 1.0e-12);
        CHECK(model.config().tndm_events[0].gam == -3.0);
        CHECK(model.config().tndm_events[0].off == 1);
        CHECK(model.config().tndm_events[0].lin == 0);
        CHECK(model.config().tndm_events[0].quad == 1);
        CHECK(model.config().tndm_events[1].off == 0);
        CHECK(model.config().iboot == 100);
        std::remove(par_path.c_str());
    }

    // --- JUMP TEL not-equal semantics -------------------------------------------
    testkit::section("JUMP TEL condition: matches TOAs NOT at the site");
    {
        TimingModel model;
        JumpSpec jump;
        jump.kind = JumpConditionKind::TelMatch;
        jump.match_name = "pks";
        jump.value = 1.0e-6;
        model.add_jump(jump);
        std::vector<ToaInput> toas(2);
        toas[0].observatory_id = "PKS";
        toas[1].observatory_id = "gbt";
        std::vector<ToaCache> caches(2);
        match_jumps(model, toas, caches);
        // preProcessSimple.C:293-299: strcasecmp(selected, obs) != 0 matches.
        CHECK(caches[0].jump_matches.empty());
        CHECK(caches[1].jump_matches.size() == 1);
    }

    // --- AVERAGERES -------------------------------------------------------------
    testkit::section("AVERAGERES: per-flag bin averaging writes avg.dat");
    {
        TimingModel model = read_par_file(fixture("minimal.par"));
        model.config().average_residuals = true;
        model.config().average_flag = "-f";
        model.config().average_epoch_width = 15.0f;
        const TimFile tim = read_tim_file(fixture("minimal.tim"));
        std::vector<ToaInput> toas = tim.toas;
        for (std::size_t i = 0; i < toas.size(); ++i) {
            toas[i].flags.push_back({ "f", "sys" });
        }
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, toas, ephemeris.get());
        std::ifstream avg("avg.dat");
        CHECK(static_cast<bool>(avg));
        int rows = 0;
        std::string line;
        while (std::getline(avg, line)) {
            std::istringstream stream(line);
            double bat = 0, res = 0, err = 0;
            if (stream >> bat >> res >> err) {
                // The averaged bat equals this TOA's bat (single-TOA bins
                // or within the bin — for this span 26 d / width 15 d the
                // first four TOAs share a bin).
                ++rows;
            }
        }
        CHECK(rows == static_cast<int>(toas.size()));
        std::remove("avg.dat");
    }

    const int status = testkit::report("test_miscpars");
    return status;
}
