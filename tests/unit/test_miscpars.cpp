// Miscellaneous small par keywords (M5z): IPM (solar-wind switch),
// WHITE_NOISE_MODEL (JITTER / START_TIME_JITTER / TOAERR_ZERO),
// AVERAGERES (avg.dat), BRAKE (residual/fit covered by test_events) /
// TNBandDM / TNDMEvent / IBOOT (stored-only parameters), the JUMP TEL not-equal
// semantics, SWM (current-sheet solar wind), DMASSPLANET (ephemeris reflex) and ROBUST
// (Huber / Bisquare / Welsch robust least squares).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/astrometry.hpp"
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

// Read the value and error columns of `keyword <value> <fitflag> <error>`
// from a tempo2 -outpar file (returns {0, 0} when the keyword is absent).
std::pair<double, double> read_ref_value_and_error(const std::string& path,
                                                   const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        double value = 0.0, flag = 0.0, error = 0.0;
        if (stream >> value >> flag >> error) {
            return { value, error };
        }
        if (stream >> value) {
            return { value, 0.0 };
        }
    }
    return { 0.0, 0.0 };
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

    // --- SWM --------------------------------------------------------------------
    testkit::section("SWM 1: current-sheet model port (missing CS table errors)");
    {
        // The shipped runtime tree has no CS*.txt current-sheet tables, so
        // the reference itself exits with "Unable to open file ..." — the
        // port raises the same FileNotFound naming the CS file.
        std::string minimal;
        {
            std::ifstream in(fixture("minimal.par"));
            std::ostringstream ss;
            ss << in.rdbuf();
            minimal = ss.str();
        }
        const std::string par_path = temp_path("swm.par");
        {
            std::ofstream out(par_path);
            out << minimal << "SWM 1\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.config().swm == 1);
        const TimFile tim = read_tim_file(fixture("minimal.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        bool threw = false;
        try {
            compute_residuals(model, tim.toas, ephemeris.get());
        } catch (const Error& error) {
            const std::string what = error.what();
            threw = what.find("Unable to open file") != std::string::npos
                    && what.find("CS") != std::string::npos;
        }
        CHECK(threw);
        std::remove(par_path.c_str());
    }

    // --- DMASSPLANET -----------------------------------------------------------
    testkit::section("DMASSPLANET<k>: ephemeris reflex residual + fit column");
    {
        const std::string dir = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_planets/";
        // Residual: earth_ssb -= DMASSPLANET5 * planet_ssb(Jupiter).
        const TimingModel model = read_par_file(dir + "dmassplanet.par");
        const TimFile tim = read_tim_file(dir + "coe.tim");
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        std::ifstream ref_in(dir + "ref_dmassplanet_res.dat");
        std::string line;
        double worst = 0.0;
        std::size_t row = 0;
        while (std::getline(ref_in, line)) {
            std::istringstream stream(line);
            double x = 0, residual = 0, err = 0;
            if ((stream >> x >> residual >> err) && row < caches.size()) {
                worst = std::max(worst,
                                 std::fabs(static_cast<double>(caches[row].residual.value)
                                           - residual));
                ++row;
            }
        }
        CHECK(row == tim.toas.size());
        CHECK(worst < 1.0e-11);
        // The planet state is cached for the fit column.
        CHECK(caches[0].planet_ssb[4][0] != 0.0);

        // Fit column: dot(posPulsar, planet_ssb[k]); design parity vs the
        // reference -writeres design.matrix (columns by label/counter).
        TimingModel fmodel = read_par_file(dir + "dmassplanet_fit.par");
        const std::unique_ptr<Ephemeris> fephemeris = open_ephemeris(fmodel);
        const std::vector<ToaCache> fcaches =
            compute_residuals(fmodel, tim.toas, fephemeris.get());
        const DesignMatrix design = build_design_matrix(fmodel, tim.toas, fcaches);
        const PulsarSkyState sky = compute_sky_state(fmodel);
        double worst_col = 0.0;
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const FitColumnLabel label = fit_column_label(design, j);
            if (label.label != "param_dmassplanet" || label.counter != 4) {
                continue;
            }
            for (std::size_t i = 0; i < fcaches.size(); ++i) {
                const double expected = sky.position[0] * fcaches[i].planet_ssb[4][0]
                                        + sky.position[1] * fcaches[i].planet_ssb[4][1]
                                        + sky.position[2] * fcaches[i].planet_ssb[4][2];
                CHECK(std::fabs(design.columns[j].values[i] - expected)
                      < 1e-12 * std::max(1.0, std::fabs(expected)));
            }
            // Reference design matrix value (the DMASSPLANET5 column is the
            // only nonzero beyond ZERO/F0/F1).
            std::ifstream ref_design(dir + "ref_dmassplanet_design.matrix");
            std::string line2;
            while (std::getline(ref_design, line2)) {
                std::istringstream stream(line2);
                std::size_t i = 0, col = 0;
                double raw = 0, white = 0;
                if ((stream >> i >> col >> raw >> white) && col == 3) {
                    if (i == 0) {
                        worst_col = std::fabs(raw - design.columns[j].values[0])
                                    / std::max(1.0, std::fabs(raw));
                    }
                }
            }
            CHECK(worst_col < 1e-5);
        }
    }

    // --- ROBUST ----------------------------------------------------------------
    testkit::section("ROBUST H/B/W: iterative robust fit vs tempo2 outpar golden");
    {
        const std::string dir = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_robust/";
        std::string base_text;
        {
            std::ifstream in(dir + "robust.par");
            std::ostringstream ss;
            ss << in.rdbuf();
            base_text = ss.str();
        }
        const TimFile tim = read_tim_file(dir + "robust.tim");
        for (const char mode : { 'H', 'B', 'W' }) {
            const std::string tag(1, mode);
            const std::string par_path = temp_path("robust_" + tag + ".par");
            {
                std::ofstream out(par_path);
                out << base_text << "ROBUST " << mode << "\n";
            }
            TimingModel model = read_par_file(par_path);
            CHECK(model.config().robust == mode);
            const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, ephemeris.get());
            const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
            const FitSolution solution =
                solve_least_squares_robust(design, true, SolverKind::Svd, mode);
            apply_parameter_updates(model, design, solution);

            const std::string ref = dir + "ref_robust_" + tag + "_out.par";
            const auto f0_ref = read_ref_value_and_error(ref, "F0");
            const auto f1_ref = read_ref_value_and_error(ref, "F1");
            const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
            const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
            CHECK(f0_ref.first != 0.0 && f1_ref.first != 0.0);
            CHECK(std::fabs(f0 - f0_ref.first) / std::fabs(f0_ref.first) < 1e-12);
            CHECK(std::fabs(f1 - f1_ref.first) / std::fabs(f1_ref.first) < 1e-10);
            // Errors: F0 err = e[F0]; F1 err is scaled by the stdFreq update
            // (t2UpdateFunc_stdFreq), so compare the stored parameter errors.
            const ParameterValue* f0_par = model.find_parameter("F0");
            const ParameterValue* f1_par = model.find_parameter("F1");
            CHECK(f0_par != nullptr && f1_par != nullptr);
            const double f0_err = static_cast<double>(f0_par->uncertainty);
            const double f1_err = static_cast<double>(f1_par->uncertainty);
            CHECK(std::fabs(f0_err - f0_ref.second) / f0_ref.second < 1e-9);
            CHECK(std::fabs(f1_err - f1_ref.second) / f1_ref.second < 1e-9);
            std::remove(par_path.c_str());
        }
    }


    // --- CM / CHROMX ------------------------------------------------------------
    testkit::section("CM/CM1.. / CHROMX_n: residual (TNChromIdx power law) vs reference");
    {
        const std::string dir = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_cm/";
        const TimingModel model = read_par_file(dir + "cm_res.par");
        const TimFile tim = read_tim_file(dir + "cm.tim");
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        std::ifstream ref_in(dir + "ref_cm_res.dat");
        std::string line;
        double worst = 0.0;
        std::size_t row = 0;
        while (std::getline(ref_in, line)) {
            std::istringstream stream(line);
            double x = 0, residual = 0, err = 0;
            if ((stream >> x >> residual >> err) && row < caches.size()) {
                worst = std::max(worst,
                                 std::fabs(static_cast<double>(caches[row].residual.value)
                                           - residual));
                ++row;
            }
        }
        CHECK(row == tim.toas.size());
        CHECK(worst < 1.0e-11);
    }

    testkit::section("CM/CM1/CHROMX_1 fit columns + values vs reference");
    {
        const std::string dir = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_cm/";
        TimingModel model = read_par_file(dir + "cm_fit.par");
        const TimFile tim = read_tim_file(dir + "cm.tim");
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        // Reference param.labels -> (label, counter) per column; pham columns
        // are matched by the same (label, counter) pair (column order differs).
        std::ifstream labels_in(dir + "ref_cm_fit_param.labels");
        std::string line;
        std::vector<std::pair<std::string, int>> ref_labels;
        while (std::getline(labels_in, line)) {
            std::istringstream stream(line);
            int index = 0, counter = 0;
            std::string label;
            if (stream >> index >> label >> counter) {
                ref_labels.emplace_back(label, counter);
            }
        }
        CHECK(ref_labels.size() == design.columns.size());
        std::vector<int> ref_of(design.columns.size(), -1);
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const FitColumnLabel label = fit_column_label(design, j);
            for (std::size_t k = 0; k < ref_labels.size(); ++k) {
                if (ref_labels[k].first == label.label
                    && ref_labels[k].second == label.counter) {
                    ref_of[j] = static_cast<int>(k);
                    break;
                }
            }
            CHECK(ref_of[j] >= 0);
        }
        // Reference design.matrix rows.
        std::map<std::pair<int, int>, double> ref_design;
        std::ifstream dm_in(dir + "ref_cm_fit_design.matrix");
        while (std::getline(dm_in, line)) {
            std::istringstream stream(line);
            int i = 0, j = 0;
            double raw = 0, white = 0;
            if (stream >> i >> j >> raw >> white) {
                ref_design[{ i, j }] = raw;
            }
        }
        double worst = 0.0;
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            for (std::size_t i = 0; i < design.data_row_count(); ++i) {
                const double a = ref_design.at({ static_cast<int>(i), ref_of[j] });
                const double b = design.columns[j].values[i];
                const double rel =
                    std::fabs(a - b)
                    / std::max(1e-30, std::max(std::fabs(a), std::fabs(b)));
                worst = std::max(worst, rel);
            }
        }
        CHECK(worst < 1.0e-5);

        const FitSolution solution = solve_least_squares_svd(design, true);
        apply_parameter_updates(model, design, solution);
        for (const std::string keyword : { "F0", "F1", "CM", "CM1", "CHROMX_0001" }) {
            const auto ref =
                read_ref_value_and_error(dir + "ref_cm_fit_out.par", keyword);
            const ParameterValue* value = model.find_parameter(keyword);
            CHECK(value != nullptr);
            CHECK(ref.first != 0.0 || keyword == "CM1");
            const double got = static_cast<double>(value->value);
            const double got_err = static_cast<double>(value->uncertainty);
            if (ref.first != 0.0) {
                CHECK(std::fabs(got - ref.first) / std::fabs(ref.first) < 1e-11);
            }
            CHECK(std::fabs(got_err - ref.second) / ref.second < 1e-9);
        }
    }

    const int status = testkit::report("test_miscpars");
    return status;
}
