// 2D Chebyshev predictor tests: the -pred output (t2pred.dat) against the
// committed reference file, meta/coefficient parity, the evaluation
// helpers, and the TZR defaults.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/predict/chebyshev.hpp"

#include <unistd.h>
#include <algorithm>
#include <cctype>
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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g8_pred/" + name;
}

/// The subset of a t2pred.dat file the tests compare: everything except
/// the derivative coefficient block (which is derived from `coeff`).
struct ParsedSegment {
    std::string psrname;
    std::string sitename;
    std::vector<long double> time_range;
    std::vector<long double> freq_range;
    long double dispersion_constant = 0;
    int nx = 0;
    int ny = 0;
    std::vector<long double> coeff; // j*nx + i
};

struct ParsedSet {
    int nsegments = 0;
    std::vector<ParsedSegment> segments;
};

long double parse_ld(const std::string& token)
{
    return std::strtold(token.c_str(), nullptr);
}

ParsedSet parse_predictor_file(const std::string& path)
{
    std::ifstream in(path);
    std::string line;
    ParsedSet set;
    ParsedSegment* cur = nullptr;
    int coeff_row = 0;
    std::vector<long double> row_values;

    auto push_row = [&]() {
        if (cur == nullptr || coeff_row >= cur->nx) {
            return;
        }
        for (int iy = 0; iy < cur->ny && static_cast<std::size_t>(iy) < row_values.size();
             ++iy) {
            cur->coeff[static_cast<std::size_t>(iy * cur->nx + coeff_row)] =
                row_values[static_cast<std::size_t>(iy)];
        }
        ++coeff_row;
        row_values.clear();
    };

    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string key;
        if (!(stream >> key)) {
            continue;
        }
        // A continuation line of a COEFFS row starts with a number.
        const bool numeric_line = std::isdigit(static_cast<unsigned char>(key[0]))
                                  || key[0] == '-' || key[0] == '+';
        if (numeric_line && cur != nullptr && coeff_row < cur->nx) {
            row_values.push_back(parse_ld(key));
            std::string token;
            while (stream >> token) {
                row_values.push_back(parse_ld(token));
            }
            if (static_cast<int>(row_values.size()) >= cur->ny) {
                push_row();
            }
            continue;
        }
        if (key == "ChebyModelSet") {
            stream >> set.nsegments;
        } else if (key == "ChebyModel") {
            std::string arg;
            stream >> arg;
            if (arg == "BEGIN") {
                set.segments.emplace_back();
                cur = &set.segments.back();
                coeff_row = 0;
                row_values.clear();
            } else {
                if (cur != nullptr && !row_values.empty()) {
                    push_row();
                }
                cur = nullptr;
            }
        } else if (cur != nullptr) {
            if (key == "PSRNAME") {
                stream >> cur->psrname;
            } else if (key == "SITENAME") {
                stream >> cur->sitename;
            } else if (key == "TIME_RANGE") {
                std::string a, b;
                stream >> a >> b;
                cur->time_range = { parse_ld(a), parse_ld(b) };
            } else if (key == "FREQ_RANGE") {
                std::string a, b;
                stream >> a >> b;
                cur->freq_range = { parse_ld(a), parse_ld(b) };
            } else if (key == "DISPERSION_CONSTANT") {
                std::string v;
                stream >> v;
                cur->dispersion_constant = parse_ld(v);
            } else if (key == "NCOEFF_TIME") {
                stream >> cur->nx;
                cur->coeff.assign(static_cast<std::size_t>(cur->nx) * 12, 0.0L);
            } else if (key == "NCOEFF_FREQ") {
                // Re-allocate once both dimensions are known: the ny line
                // always follows NCOEFF_TIME in the writers.
                int nx = cur->nx;
                stream >> cur->ny;
                cur->coeff.assign(static_cast<std::size_t>(nx * cur->ny), 0.0L);
            } else if (key == "COEFFS") {
                if (coeff_row < cur->nx) {
                    std::string token;
                    while (stream >> token) {
                        row_values.push_back(parse_ld(token));
                    }
                    if (static_cast<int>(row_values.size()) >= cur->ny) {
                        push_row();
                    }
                }
            }
        }
    }
    return set;
}

} // namespace

int main()
{
    using namespace phametron;

    // The '@' fixtures do not need the runtime data tree, but the
    // pipeline checks PHAMETRON for the time ephemeris on chain sites only
    // — still point it at the source config for safety.
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // Run in a scratch directory: write_predictor writes t2pred.dat to CWD.
    const std::string original_cwd = [] {
        std::vector<char> buffer(4096);
        return std::string(getcwd(buffer.data(), buffer.size()));
    }();
    const std::string scratch = std::string(PHAMETRON_TEST_DATA) + "/tmp_pred_work";
    {
        std::string cmd = "mkdir -p " + scratch;
        if (std::system(cmd.c_str()) != 0) {
            return 1;
        }
    }
    if (chdir(scratch.c_str()) != 0) {
        return 1;
    }

    testkit::section("G8-pred golden: t2pred.dat vs committed reference");
    PredictorSpec spec;
    spec.site = "@";
    spec.mjd_start = 55264.0L;
    spec.mjd_end = 55290.0L;
    spec.freq_start = 400.0L;
    spec.freq_end = 800.0L;
    spec.ntimecoeff = 12;
    spec.nfreqcoeff = 10;
    spec.segment_length = 1.0L; // 86400 s
    {
        TimingModel model = read_par_file(fixture("minimal.par"));
        const PredictorTestResult result = write_predictor(model, nullptr, spec);

        const ParsedSet mine = parse_predictor_file("t2pred.dat");
        const ParsedSet ref = parse_predictor_file(fixture("t2pred_ref.dat"));

        CHECK(mine.nsegments == ref.nsegments);
        CHECK(mine.segments.size() == ref.segments.size());
        CHECK(!mine.segments.empty());

        long double worst_rel = 0.0L;
        for (std::size_t iseg = 0;
             iseg < mine.segments.size() && iseg < ref.segments.size();
             ++iseg) {
            const ParsedSegment& a = mine.segments[iseg];
            const ParsedSegment& b = ref.segments[iseg];
            CHECK(a.psrname == b.psrname);
            CHECK(a.sitename == b.sitename);
            CHECK(a.nx == b.nx);
            CHECK(a.ny == b.ny);
            CHECK(a.time_range == b.time_range);
            CHECK(a.freq_range == b.freq_range);
            // Dispersion constant: relative agreement ~1e-7 on coe data,
            // 1e-15 on '@' (the phase difference is squeezed by the
            // 1/f1^2 - 1/f2^2 denominator).
            CHECK(std::fabs(a.dispersion_constant - b.dispersion_constant)
                      / (std::fabs(b.dispersion_constant) + 1e-30L)
                  < 1e-12L);

            long double scale = 0.0L;
            for (long double value : b.coeff) {
                scale = std::max(scale, std::fabs(value));
            }
            if (scale == 0.0L) {
                scale = 1.0L;
            }
            for (std::size_t i = 0; i < a.coeff.size() && i < b.coeff.size(); ++i) {
                const long double rel = std::fabs(a.coeff[i] - b.coeff[i]) / scale;
                if (rel > worst_rel) {
                    worst_rel = rel;
                }
            }
        }
        // Coefficient parity: the reference's own printed precision is
        // %.25Lg; agreement deeper than 1e-17 of the segment scale means
        // the phase model, Chebyshev transform and dispersion handling
        // reproduce the reference at its numeric floor.
        CHECK(worst_rel < 1e-17L);

        // The printed self-test (%.3Lg in seconds) matches the reference's
        // "RMS error = 1.22e-10 s MAV= 3.37e-10 s".
        char rms_buf[64];
        char mav_buf[64];
        std::snprintf(rms_buf, sizeof(rms_buf), "%.3Lg", result.rms_seconds);
        std::snprintf(mav_buf, sizeof(mav_buf), "%.3Lg", result.mav_seconds);
        CHECK(std::string(rms_buf) == "1.22e-10");
        CHECK(std::string(mav_buf) == "3.37e-10");
    }

    testkit::section("Chebyshev evaluation helpers");
    {
        // A 1-term constant expansion: the 4/(nx ny) transform stores
        // 4*A for the (0,0) term because Clenshaw halves both zero-index
        // coefficients — c = {4A} evaluates to A.
        Cheby2D cheby;
        cheby.nx = 1;
        cheby.ny = 1;
        cheby.coeff = { 20.0e-7L };
        CHECK(std::fabs(cheby2d_evaluate(cheby, 0.3L, -0.7L) - 5.0e-7L) < 1e-22L);

        // T_1(x) = x: the reference's transform coefficient convention is
        // 4/(nx ny) sum f T_i T_j (double the usual normalisation for zero
        // indices) and Clenshaw halves the zero-index terms — so a plain
        // x term is stored as c = {0, 2} and evaluates to x.
        Cheby2D linear;
        linear.nx = 2;
        linear.ny = 1;
        linear.coeff = { 0.0L, 2.0L };
        CHECK(std::fabs(cheby2d_evaluate(linear, 0.25L, 0.0L) - 0.25L) < 1e-18L);

        // Y dependence: T_1(y) similarly (with the outer zero-index half).
        Cheby2D ylinear;
        ylinear.nx = 1;
        ylinear.ny = 2;
        ylinear.coeff = { 0.0L, 2.0L };
        CHECK(std::fabs(cheby2d_evaluate(ylinear, 0.0L, -0.5L) + 0.5L) < 1e-18L);

        // cheby_model_get_phase adds the dispersion term; the derivative
        // block of a linear-in-x phase gives the right frequency.
        ChebyModel segment;
        segment.mjd_start = 55264.0L;
        segment.mjd_end = 55265.0L;
        segment.freq_start = 400.0L;
        segment.freq_end = 800.0L;
        segment.dispersion_constant = 100.0L;
        segment.cheby.nx = 2;
        segment.cheby.ny = 1;
        segment.cheby.coeff = { 0.0L, 20.0L }; // phase = 10 * x (x in [-1,1])
        segment.frequency_cheby.nx = 2;
        segment.frequency_cheby.ny = 1;
        // The derivative recurrence d/dx of c = {0, 20} is d = {40, 0}
        // (which evaluates to 10 under the same convention).
        segment.frequency_cheby.coeff = { 40.0L, 0.0L };
        // Middle of the segment: x = 0 -> phase = disp / f^2.
        CHECK(std::fabs(cheby_model_get_phase(segment, 55264.5L, 400.0L)
                        - 100.0L / (400.0L * 400.0L))
              < 1e-18L);
        // Quarter point: x = -0.5 -> expansion = -5.
        CHECK(std::fabs(cheby_model_get_phase(segment, 55264.25L, 400.0L)
                        - (-5.0L + 100.0L / (400.0L * 400.0L)))
              < 1e-18L);
        // dphase/dt = dphase/dx * 2/span = 10 * 2 / 1 day = 20 cycles/day
        // = 20/86400 Hz.
        CHECK(std::fabs(cheby_model_get_frequency(segment, 55264.5L, 400.0L)
                        - 20.0L / 86400.0L)
              < 1e-18L);
        // The set lookup returns the nearest-midpoint segment.
        ChebyModelSet set;
        set.segments.push_back(segment);
        CHECK(std::fabs(cheby_model_set_get_phase(set, 55264.25L, 400.0L)
                        - (-5.0L + 100.0L / (400.0L * 400.0L)))
              < 1e-18L);
        CHECK(cheby_model_set_get_phase(set, 55200.0L, 400.0L) == -1.0L);
    }

    testkit::section("TZR defaults and error paths");
    {
        // TZRMJD/TZRFRQ absent: the reference defaults (PEPOCH / 1400) are
        // applied with a warning, the predictor still builds.
        const std::string par_path =
            std::string(PHAMETRON_TEST_DATA) + "/tmp_pred_notzr.par";
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n"
                << "RAJ 00:00:00.0000 0\n"
                << "DECJ +00:00:00.0000 0\n"
                << "F0 205.93089372975930 0\n"
                << "F1 -4.8737e-16 0\n"
                << "PEPOCH 55264.000000\n"
                << "UNITS SI\n"
                << "CLK TT(BIPM2019)\n";
        }
        TimingModel model = read_par_file(par_path);
        PredictorSpec small = spec;
        small.ntimecoeff = 4;
        small.nfreqcoeff = 4;
        small.mjd_end = 55265.5L;
        small.segment_length = 1.0L;
        const PredictorTestResult result = write_predictor(model, nullptr, small);
        CHECK(model.find_parameter("TZRMJD") != nullptr);
        CHECK(model.find_parameter("TZRMJD")->value == 55264.0L);
        CHECK(model.find_parameter("TZRFRQ")->value == 1400.0L);
        CHECK(result.rms_seconds >= 0.0L);
        std::remove(par_path.c_str());

        // Bad range fails loudly.
        bool threw = false;
        PredictorSpec bad = small;
        bad.mjd_end = bad.mjd_start;
        try {
            write_predictor(model, nullptr, bad);
        } catch (const Error&) {
            threw = true;
        }
        CHECK(threw);

        // Fewer than 2 coefficients fails loudly.
        threw = false;
        PredictorSpec too_few = small;
        too_few.ntimecoeff = 1;
        try {
            write_predictor(model, nullptr, too_few);
        } catch (const Error&) {
            threw = true;
        }
        CHECK(threw);
    }

    chdir(original_cwd.c_str());
    {
        std::string cmd = "rm -rf " + scratch;
        (void)std::system(cmd.c_str());
    }

    const int status = testkit::report("test_predictor");
    return status;
}
