// ECORR/TNSECORR jitter-fit tests: selector/group semantics (30 s window,
// per-selector grouping, overlap refusal), the TNSECORR -tobs scaling, the
// MODE/WEIGHT fit-mode directive, and the G6-ecorr golden fixture fitted
// against the committed reference output.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_ecorr/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag;
}

double read_par_value(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(keyword + " ", 0) == 0 || line.rfind(keyword + "\t", 0) == 0) {
            std::istringstream stream(line.substr(keyword.size()));
            double value = 0;
            stream >> value;
            return value;
        }
        if (line.rfind(keyword, 0) == 0 && line.size() > keyword.size()) {
            std::istringstream stream(line.substr(keyword.size()));
            double value = 0;
            stream >> value;
            return value;
        }
    }
    return 0.0;
}

/// Read the postfit uncertainty column (3rd numeric token) of a par line.
double read_par_uncertainty(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        std::string value_text;
        std::string fit_flag;
        std::string error_text;
        stream >> value_text >> fit_flag >> error_text;
        return std::atof(error_text.c_str());
    }
    return 0.0;
}

phametron::ToaInput make_toa(long double mjd_days,
                             std::vector<phametron::ToaFlag> flags = {})
{
    phametron::ToaInput toa;
    toa.site_arrival_time = phametron::MJD{ mjd_days };
    toa.flags = std::move(flags);
    toa.is_deleted = false;
    return toa;
}

phametron::NoiseParameters make_ecorr_noise()
{
    phametron::NoiseParameters noise;
    noise.ecorr.push_back(phametron::NoiseSpec{ "fe", "L", 2.0 });
    noise.ecorr.push_back(phametron::NoiseSpec{ "fe", "S", 1.0 });
    noise.nsecorr.push_back(phametron::NoiseSpec{ "tel", "gbt", 0.8 });
    return noise;
}

} // namespace

int main()
{
    using namespace phametron;

    // --- selector semantics -------------------------------------------------
    testkit::section("ecorr_selector: flag matching and overlap");
    {
        const NoiseParameters noise = make_ecorr_noise();
        const ToaInput none = make_toa(55264.0);
        CHECK(ecorr_selector(noise, none) == -1);

        const ToaInput l_toa = make_toa(55264.0, { { "fe", "L" } });
        CHECK(ecorr_selector(noise, l_toa) == 0);
        const ToaInput s_toa = make_toa(55264.0, { { "fe", "S" } });
        CHECK(ecorr_selector(noise, s_toa) == 1);
        const ToaInput gbt_toa =
            make_toa(55264.0, { { "tel", "gbt" }, { "tobs", "600" } });
        // TNSECORR selectors are offset by the ECORR count (3 entries -> 2).
        CHECK(ecorr_selector(noise, gbt_toa) == 2);

        // Matching two entries (even across the ECORR/TNSECORR families) is
        // an overlap (-2).
        const ToaInput overlap = make_toa(55264.0, { { "fe", "L" }, { "tel", "gbt" } });
        CHECK(ecorr_selector(noise, overlap) == -2);
    }

    // --- grouping: 30 s window, per-selector, deleted ignored ---------------
    testkit::section("build_ecorr_jitter_groups: 30 s window and selectors");
    {
        const NoiseParameters noise = make_ecorr_noise();
        const long double sec = 1.0L / 86400.0L;
        std::vector<ToaInput> toas;
        // Selector L: 0 s and +20 s share one group; +60 s (40 s after the
        // previous) starts another. Selector S at nearly the same time is a
        // separate group. A deleted L TOA is ignored.
        toas.push_back(make_toa(55264.0L, { { "fe", "L" } }));               // group 0
        toas.push_back(make_toa(55264.0L + 20.0L * sec, { { "fe", "L" } })); // 0
        toas.push_back(make_toa(55264.0L + 60.0L * sec, { { "fe", "L" } })); // 1
        toas.push_back(make_toa(55264.0L + 20.0L * sec, { { "fe", "S" } })); // 2
        ToaInput deleted = make_toa(55264.0L, { { "fe", "L" } });
        deleted.is_deleted = true;
        toas.push_back(deleted);
        toas.push_back(make_toa(55264.0L, { { "tel", "gbt" } })); // 3
        const std::vector<int> groups = build_ecorr_jitter_groups(noise, toas);
        CHECK(groups[0] == 0);
        CHECK(groups[1] == 0);
        CHECK(groups[2] == 1);
        CHECK(groups[3] == 2);
        CHECK(groups[4] == -1);
        CHECK(groups[5] == 3);
    }

    // --- TNSECORR -tobs scaling and validation ------------------------------
    testkit::section("ecorr_jitter_value_us: TNSECORR tobs scaling");
    {
        const NoiseParameters noise = make_ecorr_noise();
        const ToaInput l_toa = make_toa(55264.0, { { "fe", "L" } });
        CHECK(ecorr_jitter_value_us(noise, l_toa, 0) == 2.0);

        const ToaInput scaled =
            make_toa(55264.0, { { "tel", "gbt" }, { "tobs", "600" } });
        const double expected = 0.8 / std::sqrt(600.0 / 3600.0);
        CHECK(std::fabs(ecorr_jitter_value_us(noise, scaled, 3) - expected) < 1e-15);

        // Missing -tobs defaults to 1.0 (preProcess.C's TNSECORR block).
        const ToaInput no_tobs = make_toa(55264.0, { { "tel", "gbt" } });
        CHECK(std::fabs(ecorr_jitter_value_us(noise, no_tobs, 3) - 48.0) < 1e-12);

        // Invalid -tobs (<= 0) or invalid value fails loudly.
        bool threw = false;
        try {
            ecorr_jitter_value_us(
                noise,
                make_toa(55264.0, { { "tel", "gbt" }, { "tobs", "0" } }),
                3);
        } catch (const Error&) {
            threw = true;
        }
        CHECK(threw);

        NoiseParameters bad = noise;
        bad.ecorr[0].value = -1.0;
        threw = false;
        try {
            ecorr_jitter_value_us(bad, l_toa, 0);
        } catch (const Error&) {
            threw = true;
        }
        CHECK(threw);
    }

    // --- G6-ecorr golden: weighted ECORR/TNSECORR fit ------------------------
    testkit::section("G6-ecorr golden: ECORR/TNSECORR fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("ecorr.par"));
        TimFile tim = read_tim_file(fixture("ecorr.tim"));
        CHECK(model.config().weighted_fit);  // par MODE 1
        CHECK(tim.header.mode_set == false); // no .tim MODE directive

        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        // Five jitter groups (L epoch 1, L epoch 2, S epoch, two gbt
        // epochs), each with one column and one prior row.
        int jitter_columns = 0;
        for (const FitColumn& column : design.columns) {
            if (column.parameter_name == "JITTER") {
                ++jitter_columns;
            }
        }
        CHECK(jitter_columns == 5);
        CHECK(design.data_rows == 10);
        CHECK(design.residuals.size() == 15);

        // Prior weights: ECORR 2.0 -> 5e5, 1.0 -> 1e6, TNSECORR with
        // tobs=600: (1e6 / (0.8/sqrt(600/3600))).
        const double tns_weight = 1.0e6 / (0.8 / std::sqrt(600.0 / 3600.0));
        int matched_weights = 0;
        for (std::size_t row = design.data_rows; row < design.residuals.size(); ++row) {
            double diagonal = 0.0;
            for (const FitColumn& column : design.columns) {
                diagonal += column.values[row];
            }
            if (std::fabs(diagonal - 5.0e5) < 1e-6 || std::fabs(diagonal - 1.0e6) < 1e-6
                || std::fabs(diagonal - tns_weight) / tns_weight < 1e-14) {
                ++matched_weights;
            }
        }
        CHECK(matched_weights == 5);

        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);

        const double f0_ref = read_par_value(fixture("t2.par"), "F0");
        const double f1_ref = read_par_value(fixture("t2.par"), "F1");
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
        CHECK(std::fabs(f0 - f0_ref) / std::fabs(f0_ref) < 1e-14);
        CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < 1e-14);

        const double f0_err_ref = read_par_uncertainty(fixture("t2.par"), "F0");
        const double f1_err_ref = read_par_uncertainty(fixture("t2.par"), "F1");
        CHECK(std::fabs(static_cast<double>(model.find_parameter("F0")->uncertainty)
                        - f0_err_ref)
                  / f0_err_ref
              < 1e-12);
        // tempo2 prints uncertainties >1e-12 with %.20Lf, so F1's ~1.5e-11
        // error carries only 10 significant digits in the reference file.
        CHECK(std::fabs(static_cast<double>(model.find_parameter("F1")->uncertainty)
                        - f1_err_ref)
                  / f1_err_ref
              < 1e-9);

        // Jitter update accumulates the realisation (TNWhiteSignal) on the
        // group's TOAs.
        for (std::size_t i = 0; i < tim.toas.size(); ++i) {
            CHECK(model.noise().tn_white_signal[i] != 0.0);
        }

        // Postfit residuals match the committed residuals.dat values.
        const std::vector<ToaCache> post = compute_residuals(model, tim.toas, nullptr);
        std::ifstream ref(fixture("t2_residuals.dat"));
        std::string line;
        std::size_t index = 0;
        while (std::getline(ref, line) && index < tim.toas.size()) {
            std::istringstream stream(line);
            double x = 0, residual = 0, err = 0;
            stream >> x >> residual >> err;
            const double mine = static_cast<double>(post[index].residual.value);
            CHECK(std::fabs(mine - residual) < 2.0e-11);
            ++index;
        }
        CHECK(index == tim.toas.size());
    }

    // --- overlapping selectors refuse the fit -------------------------------
    testkit::section("overlapping ECORR selectors refuse the fit");
    {
        const std::string par_path = temp_path("ecorr_overlap.par");
        const std::string tim_path = temp_path("ecorr_overlap.tim");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n"
                << "F0 205.93089372975930 1\n"
                << "PEPOCH 55264.0\n"
                << "TZRMJD 55264.0\n"
                << "TZRSITE @\n"
                << "TZRFREQ 1400.0\n"
                << "REFPHS TZR\n"
                << "UNITS SI\n"
                << "MODE 1\n"
                << "TNECORR -fe L 2.0\n"
                << "TNSECORR -tel gbt 0.8\n";
        }
        {
            std::ofstream out(tim_path);
            out << "FORMAT 1\n"
                << "a.rf 1400.0 55264.0 10.0 @ -fe L -tel gbt\n";
        }
        const TimingModel model = read_par_file(par_path);
        const TimFile tim = read_tim_file(tim_path);
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        bool threw = false;
        std::string message;
        try {
            build_design_matrix(const_cast<TimingModel&>(model), tim.toas, caches);
        } catch (const Error& error) {
            threw = true;
            message = error.what();
        }
        CHECK(threw);
        CHECK(message.find("Overlapping TNECORR/TNSECORR selectors")
              != std::string::npos);
        std::remove(par_path.c_str());
        std::remove(tim_path.c_str());
    }

    // --- MODE/WEIGHT directive + TNsubtractWhite round-trip -----------------
    testkit::section("MODE/WEIGHT directive and TNsubtractWhite round-trip");
    {
        const std::string par_path = temp_path("mode_roundtrip.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n"
                << "F0 205.9 0\n"
                << "MODE 1\n"
                << "TNsubtractWhite 1\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.config().weighted_fit);
        CHECK(model.noise().tn_subtract_white == 1);

        const std::string out_path = temp_path("mode_out.par");
        write_par_file(model, out_path);
        std::ifstream in(out_path);
        std::ostringstream content;
        content << in.rdbuf();
        CHECK(content.str().find("MODE 1") != std::string::npos);
        CHECK(content.str().find("TNsubtractWhite 1") != std::string::npos);
        const TimingModel reread = read_par_file(out_path);
        CHECK(reread.config().weighted_fit);
        CHECK(reread.noise().tn_subtract_white == 1);
        std::remove(par_path.c_str());
        std::remove(out_path.c_str());

        // WEIGHT is the readParfile alias for MODE.
        const std::string weight_path = temp_path("weight_alias.par");
        {
            std::ofstream out(weight_path);
            out << "PSRJ J0000+0000\nWEIGHT 1\n";
        }
        CHECK(read_par_file(weight_path).config().weighted_fit);
        std::remove(weight_path.c_str());

        // .tim MODE directive sets fitMode (header.mode/mode_set).
        const std::string tim_path = temp_path("mode.tim");
        {
            std::ofstream out(tim_path);
            out << "FORMAT 1\nMODE 1\n"
                << "a.rf 1400.0 55264.0 10.0 @\n";
        }
        const TimFile tim = read_tim_file(tim_path);
        CHECK(tim.header.mode_set);
        CHECK(tim.header.mode == 1);
        std::remove(tim_path.c_str());
    }

    const int status = testkit::report("test_ecorr");
    return status;
}
