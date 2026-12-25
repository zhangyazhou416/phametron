// DM_S1YR / DM_C1YR (annual-sinusoid DM terms) tests: parsing, the
// DMEPOCH copyParam fallback, the analytic column, and the G6-dmsin
// golden fixtures fitted against the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_dmsin/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_dmsin_" + tag;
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

/// Read a reference design.matrix (`i j raw white` rows) into a dense
/// matrix.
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

/// Value token of an outpar line (first fully-numeric token after the
/// keyword).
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
                continue;
            }
        }
    }
    return 0.0;
}

/// Last numeric token of an outpar line — the post-fit uncertainty in the
/// reference's `<keyword> <value> 1 <error>` layout.
double read_outpar_error(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        double last = 0.0;
        std::string token;
        while (stream >> token) {
            try {
                std::size_t consumed = 0;
                const double value = std::stod(token, &consumed);
                if (consumed == token.size()) {
                    last = value;
                }
            } catch (const std::exception&) {
                continue;
            }
        }
        return last;
    }
    return 0.0;
}

/// Open the par's solar-system ephemeris (the fixture runs real 'coe'
/// sites, so the dispersion stage needs it).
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

    // --- parsing + the DMEPOCH copyParam fallback -----------------------------
    testkit::section("DM_S1YR/DM_C1YR parsing and DMEPOCH materialisation");
    {
        const std::string par_path = temp_path("parse.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "PEPOCH 55264.0\n";
            out << "DM_S1YR 1.0e-03  1\n";
            out << "DM_C1YR -5.0e-04 0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.numeric_or("DM_S1YR", 0.0L) == 1.0e-3L);
        CHECK(model.find_parameter("DM_S1YR")->is_fitted);
        CHECK(model.numeric_or("DM_C1YR", 0.0L) == -5.0e-4L);
        CHECK(!model.find_parameter("DM_C1YR")->is_fitted);
        // readParfile.C:2486-2492: the unset DMEPOCH (and POSEPOCH) is
        // materialised as a copy of PEPOCH.
        CHECK(model.numeric_or("DMEPOCH", 0.0L) == 55264.0L);
        CHECK(model.find_parameter("DMEPOCH") != nullptr
              && model.find_parameter("DMEPOCH")->is_set);
        CHECK(model.numeric_or("POSEPOCH", 0.0L) == 55264.0L);
        std::remove(par_path.c_str());
    }
    {
        // An explicit DMEPOCH is respected (no copy).
        const std::string par_path = temp_path("dmepoch.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "PEPOCH 55264.0\n";
            out << "DMEPOCH 55000.0\n";
            out << "DM_S1YR 1.0e-03  0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.numeric_or("DMEPOCH", 0.0L) == 55000.0L);
        std::remove(par_path.c_str());
    }

    // --- analytic column -------------------------------------------------------
    testkit::section("DM sinusoid column: analytic value and DMEPOCH reference");
    {
        TimingModel model;
        ParameterValue pepoch;
        pepoch.name = "PEPOCH";
        pepoch.value = 55264.0L;
        pepoch.is_set = true;
        model.set_parameter(pepoch); // build_design_matrix needs it
        ParameterValue s1yr;
        s1yr.name = "DM_S1YR";
        s1yr.value = 1.0e-3L;
        s1yr.is_set = true;
        s1yr.is_fitted = true;
        model.set_parameter(s1yr);
        ParameterValue dmepoch;
        dmepoch.name = "DMEPOCH";
        dmepoch.value = 55264.0L;
        dmepoch.is_set = true;
        model.set_parameter(dmepoch);

        ToaInput toa;
        toa.site_arrival_time = MJD(55629.5L); // dt = 365.5 days
        ToaCache cache;
        cache.freq_ssb_hz = 1400.0e6; // chain site: freqSSB in Hz
        std::vector<ToaInput> toas{ toa };
        std::vector<ToaCache> caches{ cache };
        const DesignMatrix design = build_design_matrix(model, toas, caches);
        double got = 0.0;
        bool saw_column = false;
        for (const FitColumn& column : design.columns) {
            if (column.parameter_name == "DM_S1YR") {
                got = column.values[0];
                saw_column = true;
            }
        }
        CHECK(saw_column);
        // 1/(2.41e-4 * 1400^2) * sin(2*pi/365.25 * 365.5) — same evaluation
        // path as the implementation: the (2*pi/365.25) constant is formed
        // in double first, and the near-2*pi argument amplifies any constant
        // difference to ~1e-14 relative in the sine.
        const long double expected =
            1.0L / (2.41e-4L * 1400.0L * 1400.0L)
            * std::sin(static_cast<long double>(2.0 * M_PI / 365.25) * 365.5L);
        CHECK(std::fabs(got - static_cast<double>(expected))
                  / std::fabs(static_cast<double>(expected))
              < 1e-15);
    }

    // --- G6-dmsin golden: nofit residuals --------------------------------------
    testkit::section("G6-dmsin golden: nofit residuals (annual DM sinusoid)");
    {
        const TimingModel model = read_par_file(fixture("dmsin.par"));
        const TimFile tim = read_tim_file(fixture("dmsin.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref =
            read_reference_residuals(fixture("t2_dmsin_res.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0;
        for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-11);
    }

    // --- G6-dmsin golden: design matrix + labels -------------------------------
    testkit::section("G6-dmsin golden: design matrix vs -writeres reference");
    {
        TimingModel model = read_par_file(fixture("dmsin.par"));
        const TimFile tim = read_tim_file(fixture("dmsin.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        CHECK(design.columns.size() == 6); // ZERO, DM, DM_C1YR, DM_S1YR, F0, F1
        check_design_against_reference(design,
                                       fixture("t2_dmsin_design.matrix"),
                                       fixture("t2_dmsin_param.labels"));
    }

    // --- G6-dmsin golden: fit values -------------------------------------------
    testkit::section("G6-dmsin golden: joint fit vs committed reference outpar");
    {
        TimingModel model = read_par_file(fixture("dmsin.par"));
        const TimFile tim = read_tim_file(fixture("dmsin.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);

        const double dm = static_cast<double>(model.numeric_or("DM", 0.0L));
        const double dm_ref = read_outpar_value(fixture("t2_dmsin.par"), "DM");
        CHECK(std::fabs(dm - dm_ref) / dm_ref < 1e-13);
        const double s1yr = static_cast<double>(model.numeric_or("DM_S1YR", 0.0L));
        const double s1yr_ref = read_outpar_value(fixture("t2_dmsin.par"), "DM_S1YR");
        CHECK(std::fabs(s1yr - s1yr_ref) < 1e-12);
        const double c1yr = static_cast<double>(model.numeric_or("DM_C1YR", 0.0L));
        const double c1yr_ref = read_outpar_value(fixture("t2_dmsin.par"), "DM_C1YR");
        CHECK(std::fabs(c1yr - c1yr_ref) < 1e-12);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_outpar_value(fixture("t2_dmsin.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-13);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_outpar_error(fixture("t2_dmsin.par"), "F0");
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
        const double s1yr_err =
            static_cast<double>(model.find_parameter("DM_S1YR")->uncertainty);
        const double s1yr_err_ref = read_outpar_error(fixture("t2_dmsin.par"), "DM_S1YR");
        CHECK(std::fabs(s1yr_err - s1yr_err_ref) / s1yr_err_ref < 1e-9);
    }

    const int status = testkit::report("test_dmsin");
    return status;
}
