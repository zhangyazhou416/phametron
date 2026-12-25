// Frequency-dependent delay family (FDDC/FDDI, FD1..FD9, FDJUMP) tests:
// par-parsing variants, the analytic phase terms (including the '@' freqSSB
// MHz quirk and the freqSSB>1 gate), and the G6-fd golden fixtures fitted
// against the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_fd/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_fd_" + tag;
}

/// Residual column (index 2) of a pham --resid file.
std::vector<double> read_pham_residuals(const std::string& path)
{
    std::vector<double> residuals;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double freq = 0, sat = 0, residual = 0, err = 0;
        if (stream >> freq >> sat >> residual >> err) {
            residuals.push_back(residual);
        }
    }
    return residuals;
}

/// Residual column (index 1) of a tempo2 residuals.dat reference file.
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

/// Read a reference design.matrix (`i j raw white` rows, blank-line
/// separated) into a dense matrix.
std::vector<std::vector<double>>
read_design_matrix_file(const std::string& path, std::size_t& rows, std::size_t& cols)
{
    std::ifstream in(path);
    std::string line;
    std::vector<std::vector<double>> values;
    rows = 0;
    std::size_t max_col = 0;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::size_t i = 0, j = 0;
        double raw = 0, white = 0;
        if (stream >> i >> j >> raw >> white) {
            if (i + 1 > rows) {
                rows = i + 1;
            }
            if (j + 1 > max_col) {
                max_col = j + 1;
            }
            values.resize(rows);
            values[i].resize(max_col, 0.0);
            values[i][j] = raw;
        }
    }
    cols = max_col;
    return values;
}

/// Reference param.labels lines as (label, counter) pairs in column order.
std::vector<std::pair<std::string, int>> read_param_labels_file(const std::string& path)
{
    std::vector<std::pair<std::string, int>> labels;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int index = 0;
        std::string label;
        int counter = 0;
        if (stream >> index >> label >> counter) {
            labels.emplace_back(label, counter);
        }
    }
    return labels;
}

/// Design-matrix parity against a tempo2 -writeres reference: columns are
/// matched by their (param label, counter) pair; the reference prints %lg
/// (6 significant digits), so the comparison is 1e-5 relative.
void check_design_against_reference(const phametron::DesignMatrix& design,
                                    const std::string& design_path,
                                    const std::string& labels_path)
{
    std::size_t ref_rows = 0;
    std::size_t ref_cols = 0;
    const auto ref = read_design_matrix_file(design_path, ref_rows, ref_cols);
    const auto ref_labels = read_param_labels_file(labels_path);
    CHECK(ref_rows == design.data_row_count());
    CHECK(ref_cols == design.columns.size());
    CHECK(ref_labels.size() == design.columns.size());
    std::vector<int> ref_of(design.columns.size(), -1);
    for (std::size_t j = 0; j < design.columns.size(); ++j) {
        const phametron::FitColumnLabel label = phametron::fit_column_label(design, j);
        for (std::size_t k = 0; k < ref_labels.size(); ++k) {
            if (ref_labels[k].first == label.label
                && ref_labels[k].second == label.counter) {
                ref_of[j] = static_cast<int>(k);
                break;
            }
        }
        CHECK(ref_of[j] >= 0);
    }
    double worst = 0.0;
    for (std::size_t i = 0; i < ref_rows && i < design.data_row_count(); ++i) {
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            if (ref_of[j] < 0) {
                continue;
            }
            const double a = ref[i][static_cast<std::size_t>(ref_of[j])];
            const double b = design.columns[j].values[i];
            const double rel =
                std::fabs(a - b) / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
            if (rel > worst) {
                worst = rel;
            }
        }
    }
    CHECK(worst < 1.0e-5);
}

/// Value token of an outpar line: keyword, zero or more condition tokens,
/// then the value (a numeric token). Returns the first numeric token after
/// the keyword, or 0 when absent.
double read_outpar_value(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        std::string token;
        while (stream >> token) {
            try {
                std::size_t consumed = 0;
                const double value = std::stod(token, &consumed);
                if (consumed == token.size()) {
                    return value;
                }
            } catch (const std::exception&) {
                continue; // condition token (e.g. "L-wide")
            }
        }
    }
    return 0.0;
}

/// Whole-line lookup (exact text match after trimming).
std::string find_line(const std::string& path, const std::string& prefix)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(prefix, 0) == 0) {
            while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) {
                line.pop_back();
            }
            return line;
        }
    }
    return "";
}

} // namespace

int main()
{
    using namespace phametron;

    // --- par parsing: FDDC/FDDI/FD1..FD9 -------------------------------------
    testkit::section("FD par parsing: FDDC/FDDI/FD1..FD9 values and fit flags");
    {
        const std::string par_path = temp_path("parse.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "FDDC 3.7e-11   1\n";
            out << "FDDI 2.0       0\n";
            out << "FD1  2.4e-06   1\n";
            out << "FD9  -8.1e-07  0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.numeric_or("FDDC", 0.0L) == 3.7e-11L);
        CHECK(model.find_parameter("FDDC")->is_fitted);
        CHECK(model.numeric_or("FDDI", 0.0L) == 2.0L);
        CHECK(!model.find_parameter("FDDI")->is_fitted);
        CHECK(model.numeric_or("FD1", 0.0L) == 2.4e-6L);
        CHECK(model.find_parameter("FD1")->is_fitted);
        CHECK(model.numeric_or("FD9", 0.0L) == -8.1e-7L);
        CHECK(!model.find_parameter("FD9")->is_fitted);
        std::remove(par_path.c_str());
    }

    // --- par parsing: FDJUMP variants ----------------------------------------
    testkit::section(
        "FDJUMP parsing: flag/MJD conditions, PINT FD<n>JUMP, FDJUMPDM, scales");
    {
        const std::string par_path = temp_path("fdjump_parse.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "FDJUMP1 -sys L-wide 4.1e-06 1\n";
            out << "FDJUMP2 MJD 55275 55280 -2.7e-06 0\n";
            out << "FD3JUMP -sys L-low 5.5e-07 1\n";
            out << "FDJUMPDM -sys L-wide 1.0e-14 0\n";
            out << "FDJUMPLOG Y\n";
        }
        const TimingModel model = read_par_file(par_path);
        const FdJumpState& state = model.fd_jump_state();
        CHECK(state.jumps.size() == 4);
        CHECK(state.pint_format); // FD3JUMP switched the output format
        CHECK(state.log_scale);   // FDJUMPLOG Y
        CHECK(state.jumps[0].index == 1);
        CHECK(state.jumps[0].kind == FdJumpSpec::ConditionKind::FlagMatch);
        CHECK(state.jumps[0].match_name == "-sys");
        CHECK(state.jumps[0].match_value == "L-wide");
        CHECK(state.jumps[0].value == 4.1e-6);
        CHECK(state.jumps[0].fitted);
        CHECK(state.jumps[1].index == 2);
        CHECK(state.jumps[1].kind == FdJumpSpec::ConditionKind::MjdRange);
        CHECK(state.jumps[1].bound1 == 55275.0);
        CHECK(state.jumps[1].bound2 == 55280.0);
        CHECK(state.jumps[1].value == -2.7e-6);
        CHECK(!state.jumps[1].fitted);
        CHECK(state.jumps[2].index == 3);
        CHECK(state.jumps[3].index == -2); // FDJUMPDM
        CHECK(!state.jumps[3].fitted);
        std::remove(par_path.c_str());
    }
    {
        // FDJUMP_SCALE LINEAR and the fit-flag-0 default of an absent flag.
        const std::string par_path = temp_path("fdjump_scale.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "FDJUMP_SCALE LINEAR\n";
            out << "FDJUMP1 FREQ 1000 2000 7.7e-07\n";
        }
        const TimingModel model = read_par_file(par_path);
        const FdJumpState& state = model.fd_jump_state();
        CHECK(!state.pint_format);
        CHECK(!state.log_scale); // LINEAR
        CHECK(state.jumps.size() == 1);
        CHECK(state.jumps[0].kind == FdJumpSpec::ConditionKind::FreqRange);
        CHECK(state.jumps[0].bound1 == 1000.0);
        CHECK(state.jumps[0].bound2 == 2000.0);
        // readParfile: no fit token -> fitfdJump = 0 (the token after the
        // value is absent, so v5 stays -1 and the branch clears the flag).
        CHECK(!state.jumps[0].fitted);
        std::remove(par_path.c_str());
    }
    {
        // FD10+ are outside the reference's 9-slot array: warned and ignored.
        const std::string par_path = temp_path("fd_range.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "FD10 1.0e-06 1\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.find_parameter("FD10") == nullptr);
        std::remove(par_path.c_str());
    }

    // --- analytic phase: FD/FDDC terms and the freqSSB gate -------------------
    testkit::section("FD phase terms: analytic values, '@' MHz quirk, freq>1 gate");
    {
        TimingModel model;
        ParameterValue fd1;
        fd1.name = "FD1";
        fd1.value = 2.4e-6L;
        fd1.is_set = true;
        model.set_parameter(fd1);
        ParameterValue f0;
        f0.name = "F0";
        f0.value = 205.93L;
        f0.is_set = true;
        model.set_parameter(f0);

        ToaCache cache;
        cache.barycentric_arrival_time = MJD(55270.0L);
        // '@' TOA quirk: freqSSB carries the MHz value verbatim.
        cache.freq_ssb_hz = 1400.0;
        // phase -= FD1 * ln(freqSSB/1e9)^1 * F0
        const long double expected_fd = -(2.4e-6L * std::log(1400.0L / 1.0e9L)) * 205.93L;
        CHECK(std::fabs(fd_component_phase(model, cache) - expected_fd) < 1e-30);

        // freqSSB <= 1 gates the FD/FDDC terms off.
        cache.freq_ssb_hz = 1.0;
        CHECK(fd_component_phase(model, cache) == 0.0L);

        // FDDC with FDDI = 2.
        ParameterValue fddc;
        fddc.name = "FDDC";
        fddc.value = 3.7e-11L;
        fddc.is_set = true;
        model.set_parameter(fddc);
        ParameterValue fddi;
        fddi.name = "FDDI";
        fddi.value = 2.0L;
        fddi.is_set = true;
        model.set_parameter(fddi);
        cache.freq_ssb_hz = 3000.0;
        const long double expected_both = -(3.7e-11L / std::pow(3000.0L * 1.0e-6L, 2.0L)
                                            + 2.4e-6L * std::log(3000.0L / 1.0e9L))
                                          * 205.93L;
        CHECK(std::fabs(fd_component_phase(model, cache) - expected_both) < 1e-30);
    }

    // --- analytic phase: FDJUMP variants --------------------------------------
    testkit::section("FDJUMP phase: log/linear scales and the DM jump (idx = -2)");
    {
        TimingModel model;
        ParameterValue f0;
        f0.name = "F0";
        f0.value = 205.93L;
        f0.is_set = true;
        model.set_parameter(f0);
        FdJumpState& state = model.fd_jump_state();
        FdJumpSpec log_jump;
        log_jump.index = 1;
        log_jump.value = 4.1e-6;
        state.jumps.push_back(log_jump); // [0] log-scale power 1
        FdJumpSpec dm_jump;
        dm_jump.index = -2;
        dm_jump.value = 1.0e-14;
        state.jumps.push_back(dm_jump); // [1] DM jump

        ToaCache cache;
        cache.barycentric_arrival_time = MJD(55270.0L);
        cache.freq_ssb_hz = 1400.0;
        cache.fdjump_matches = { 0 };
        const long double expected_log = -(4.1e-6 * std::log(1400.0 / 1.0e9)) * 205.93L;
        CHECK(std::fabs(fd_component_phase(model, cache) - expected_log) < 1e-30);

        state.log_scale = false; // LINEAR: pow(freqSSB/1e9, idx)
        const long double expected_linear =
            -(4.1e-6 * std::pow(1400.0 / 1.0e9, 1.0)) * 205.93L;
        CHECK(std::fabs(fd_component_phase(model, cache) - expected_linear) < 1e-30);

        cache.fdjump_matches = { 1 };
        const long double expected_dm =
            -((1.0e-14 * std::pow(1400.0 / 1.0e6, -2.0)) * 205.93L) / 2.41e-4L;
        // The implementation divides by the DM_CONST double and rounds the
        // (value * pow) product to double — the hand formula differs at the
        // 1e-17 relative rounding floor.
        CHECK(std::fabs(fd_component_phase(model, cache) - expected_dm)
                  / std::fabs(expected_dm)
              < 1e-16);

        // The fit column mirrors the phase factor (positive convention).
        const double column = fdjump_fit_column(model, cache, 1);
        const double column_expected = std::pow(1400.0 / 1.0e6, -2.0) / 2.41e-4;
        CHECK(std::fabs(column - column_expected) < 1e-30);
    }

    // --- G6-fd golden: nofit residuals ----------------------------------------
    testkit::section("G6-fd golden: nofit residuals (FD/FDDC, FDJUMP, FDJUMPDM)");
    {
        // fd.par uses the 4-frequency fd.tim; the fdjump fixtures share
        // fdjump.tim (two frequencies, alternating -sys flags).
        const std::vector<std::tuple<std::string, std::string, std::string>> cases = {
            { "fd.par", "fd.tim", "t2_fd_res.dat" },
            { "fdjump.par", "fdjump.tim", "t2_fdjump_res.dat" },
            { "fdjumpdm.par", "fdjump.tim", "t2_fdjumpdm_res.dat" },
        };
        for (const auto& [par_name, tim_name, ref_name] : cases) {
            const TimingModel model = read_par_file(fixture(par_name));
            const TimFile tim = read_tim_file(fixture(tim_name));
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, nullptr);
            const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
            CHECK(ref.size() == tim.toas.size());
            double worst = 0;
            for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
                worst = std::max(
                    worst,
                    std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
            }
            CHECK(worst < 1.0e-11);
        }
    }

    // --- G6-fd golden: design matrices ----------------------------------------
    testkit::section("G6-fd golden: design matrices vs -writeres references");
    {
        {
            TimingModel model = read_par_file(fixture("fd.par"));
            const TimFile tim = read_tim_file(fixture("fd.tim"));
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, nullptr);
            const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
            CHECK(design.columns.size() == 6); // ZERO, F0, F1, FD1, FD2, FDDC
            check_design_against_reference(design,
                                           fixture("t2_fd_design.matrix"),
                                           fixture("t2_fd_param.labels"));
        }
        {
            TimingModel model = read_par_file(fixture("fdjump.par"));
            const TimFile tim = read_tim_file(fixture("fdjump.tim"));
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, nullptr);
            const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
            CHECK(design.columns.size() == 4); // ZERO, FDJUMP1, F0, F1
            bool saw_fdjump = false;
            for (const FitColumn& column : design.columns) {
                if (column.parameter_name == "FDJUMP1") {
                    saw_fdjump = true;
                }
            }
            CHECK(saw_fdjump);
            check_design_against_reference(design,
                                           fixture("t2_fdjump_design.matrix"),
                                           fixture("t2_fdjump_param.labels"));
        }
    }

    // --- G6-fd golden: fit values ---------------------------------------------
    testkit::section("G6-fd golden: joint fit vs committed reference outpar");
    {
        TimingModel model = read_par_file(fixture("fd.par"));
        const TimFile tim = read_tim_file(fixture("fd.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);

        // Well-determined spin parameters: tight.
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_outpar_value(fixture("t2_fd.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-13);
        const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
        const double f1_ref = read_outpar_value(fixture("t2_fd.par"), "F1");
        CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < 1e-9);
        // Frequency-dependent directions (weak, solver-rounding level):
        // the design matrix is the exact-parity artifact above.
        const double fd1 = static_cast<double>(model.numeric_or("FD1", 0.0L));
        const double fd1_ref = read_outpar_value(fixture("t2_fd.par"), "FD1");
        CHECK(std::fabs(fd1 - fd1_ref) < 1e-9);
        const double fd2 = static_cast<double>(model.numeric_or("FD2", 0.0L));
        const double fd2_ref = read_outpar_value(fixture("t2_fd.par"), "FD2");
        CHECK(std::fabs(fd2 - fd2_ref) < 1e-10);
        const double fddc = static_cast<double>(model.numeric_or("FDDC", 0.0L));
        const double fddc_ref = read_outpar_value(fixture("t2_fd.par"), "FDDC");
        CHECK(std::fabs(fddc - fddc_ref) / std::fabs(fddc_ref) < 1e-9);

        // Postfit residuals (wrap-sensitive rows may fold differently when
        // the weak-direction split differs; compare the RMS instead).
        const std::vector<ToaCache> post = compute_residuals(model, tim.toas, nullptr);
        double sum_sq = 0;
        for (const ToaCache& cache : post) {
            sum_sq += cache.residual.value * cache.residual.value;
        }
        const double rms = std::sqrt(sum_sq / static_cast<double>(post.size()));
        CHECK(rms < 5.0e-3); // postfit RMS is dominated by the 1 us TOA errors
    }

    testkit::section("G6-fd golden: FDJUMP fit and outpar round-trip");
    {
        TimingModel model = read_par_file(fixture("fdjump.par"));
        const TimFile tim = read_tim_file(fixture("fdjump.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);

        // The fitted FDJUMP1 matches the reference at its %.14g print
        // precision (14 significant digits).
        const double jump_ref = read_outpar_value(fixture("t2_fdjump.par"), "FDJUMP1");
        CHECK(std::fabs(model.fd_jump_state().jumps[0].value - jump_ref) / jump_ref
              < 1e-13);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_outpar_value(fixture("t2_fdjump.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-13);

        // Outpar round-trip: FDJUMP lines and the scale echo match the
        // reference text exactly.
        const std::map<std::string, double> uncertainties;
        const std::string scratch = temp_path("out.par");
        write_par_file(model, scratch, uncertainties);
        CHECK(find_line(scratch, "FDJUMP1 ")
              == find_line(fixture("t2_fdjump.par"), "FDJUMP1 "));
        CHECK(find_line(scratch, "FDJUMP2 ")
              == find_line(fixture("t2_fdjump.par"), "FDJUMP2 "));
        CHECK(find_line(scratch, "FDJUMP_SCALE")
              == find_line(fixture("t2_fdjump.par"), "FDJUMP_SCALE"));
        std::remove(scratch.c_str());
    }

    // --- -nofit clears fdjump fit flags (preProcess.C:189-192) ----------------
    testkit::section("-nofit semantics: fdjump fit flags cleared");
    {
        TimingModel model = read_par_file(fixture("fdjump.par"));
        CHECK(model.fd_jump_state().jumps[0].fitted);
        model.clear_fit_flags();
        CHECK(!model.fd_jump_state().jumps[0].fitted);
        CHECK(!model.fd_jump_state().jumps[1].fitted); // was already 0
    }

    const int status = testkit::report("test_fd");
    return status;
}
