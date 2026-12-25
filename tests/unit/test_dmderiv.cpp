// DM derivative series tests (M5z, PARITY §13.2): DM1..DM8 in the
// dispersion delay (dm_delays.C:118-136: Taylor by default, POLY via
// DM_SERIES), DM1..DM9 fit columns (t2FitFunc_stdDm k >= 1), update
// (simpleAdd) and the DM_SERIES outpar echo. Golden fixtures on the
// 4-frequency 'coe' tim against tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_dmderiv/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_dmderiv_" + tag;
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

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

void check_residual_golden(const std::string& par_name, const std::string& ref_name)
{
    const phametron::TimingModel model = phametron::read_par_file(fixture(par_name));
    const phametron::TimFile tim = phametron::read_tim_file(fixture("coefreq.tim"));
    const std::unique_ptr<phametron::Ephemeris> ephemeris = open_ephemeris(model);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephemeris.get());
    const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
    CHECK(ref.size() == tim.toas.size());
    double worst = 0;
    for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
        worst =
            std::max(worst,
                     std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
    }
    CHECK(worst < 1.0e-11);
}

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
        double value = 0;
        if (stream >> value) {
            return value;
        }
        // Keyword followed by an epoch: the value is the 2nd numeric token
        // (DM1..DM9 lines are `DM1 <value>` only — this is for safety).
        double second = 0;
        if (stream >> second) {
            return second;
        }
    }
    return 0.0;
}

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

} // namespace

int main()
{
    using namespace phametron;
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // --- parsing --------------------------------------------------------------
    testkit::section("DM_SERIES parsing: TAYLOR default, POLY switch, junk warning");
    {
        CHECK(!read_par_file(fixture("dmtaylor.par")).config().dm_series_poly);
        CHECK(read_par_file(fixture("dmpoly.par")).config().dm_series_poly);
        const std::string par_path = temp_path("series.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nDM_SERIES taylor\n";
        }
        CHECK(!read_par_file(par_path).config().dm_series_poly);
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nDM_SERIES POLY\n";
        }
        CHECK(read_par_file(par_path).config().dm_series_poly);
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nDM_SERIES weird\n";
        }
        CHECK(!read_par_file(par_path).config().dm_series_poly); // assume Taylor
        std::remove(par_path.c_str());
    }

    // --- residual goldens -------------------------------------------------------
    testkit::section("G6-dmderiv golden: DM1..DM3 Taylor residual vs reference");
    check_residual_golden("dmtaylor.par", "ref_dmtaylor_res.dat");

    testkit::section("G6-dmderiv golden: DM_SERIES POLY residual vs reference");
    check_residual_golden("dmpoly.par", "ref_dmpoly_res.dat");

    // --- fit golden -------------------------------------------------------------
    testkit::section("G6-dmderiv golden: DM1/DM2 fit columns vs -writeres reference");
    {
        TimingModel model = read_par_file(fixture("dmtfit.par"));
        const TimFile tim = read_tim_file(fixture("coefreq.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        // Column labels: param_dm 1 / param_dm 2 exist.
        bool saw_dm1 = false, saw_dm2 = false;
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const FitColumnLabel label = fit_column_label(design, j);
            if (label.label == "param_dm" && label.counter == 1) {
                saw_dm1 = true;
            }
            if (label.label == "param_dm" && label.counter == 2) {
                saw_dm2 = true;
            }
        }
        CHECK(saw_dm1 && saw_dm2);

        // Design matrix parity against the reference (columns matched by
        // (label, counter); %lg print precision).
        std::size_t ref_rows = 0, ref_cols = 0;
        const auto ref = read_design_matrix_file(fixture("ref_dmtfit_design.matrix"),
                                                 ref_rows,
                                                 ref_cols);
        const auto ref_labels =
            read_param_labels_file(fixture("ref_dmtfit_param.labels"));
        CHECK(ref_rows == design.data_row_count());
        CHECK(ref_cols == design.columns.size());
        CHECK(ref_labels.size() == design.columns.size());
        double worst = 0.0;
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const FitColumnLabel label = fit_column_label(design, j);
            std::size_t rj = ref_labels.size();
            for (std::size_t k = 0; k < ref_labels.size(); ++k) {
                if (ref_labels[k].first == label.label
                    && ref_labels[k].second == label.counter) {
                    rj = k;
                    break;
                }
            }
            CHECK(rj < ref_labels.size());
            for (std::size_t i = 0; i < ref_rows && rj < ref_cols; ++i) {
                const double a = ref[i][rj];
                const double b = design.columns[j].values[i];
                const double rel =
                    std::fabs(a - b)
                    / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
                if (rel > worst) {
                    worst = rel;
                }
            }
        }
        CHECK(worst < 1.0e-5);

        // Fit with SVD (reference binary has no LAPACK), compare values.
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Svd);
        apply_parameter_updates(model, design, solution);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_outpar_value(fixture("ref_dmtfit_out.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-12);
        const double dm1 = static_cast<double>(model.numeric_or("DM1", 0.0L));
        const double dm1_ref = read_outpar_value(fixture("ref_dmtfit_out.par"), "DM1");
        CHECK(std::fabs(dm1 - dm1_ref) / std::fabs(dm1_ref) < 1e-8);
        const double dm2 = static_cast<double>(model.numeric_or("DM2", 0.0L));
        const double dm2_ref = read_outpar_value(fixture("ref_dmtfit_out.par"), "DM2");
        CHECK(std::fabs(dm2 - dm2_ref) / std::fabs(dm2_ref) < 1e-8);
    }

    // --- outpar echo ------------------------------------------------------------
    testkit::section("outpar DM_SERIES and DM1..DM9 echoes");
    {
        const TimingModel taylor = read_par_file(fixture("dmtaylor.par"));
        const TimFile tim = read_tim_file(fixture("coefreq.tim"));
        const std::map<std::string, double> uncertainties;
        const std::string scratch = temp_path("out.par");
        write_par_file(taylor, scratch, uncertainties, &tim.toas);
        std::string text;
        {
            std::ifstream in(scratch);
            std::ostringstream ss;
            ss << in.rdbuf();
            text = ss.str();
        }
        CHECK(text.find("DM_SERIES TAYLOR") != std::string::npos);
        CHECK(text.find("\nDM1 ") != std::string::npos);
        CHECK(text.find("\nDM2 ") != std::string::npos);
        CHECK(text.find("\nDM3 ") != std::string::npos);
        std::remove(scratch.c_str());

        const TimingModel poly = read_par_file(fixture("dmpoly.par"));
        write_par_file(poly, scratch, uncertainties, &tim.toas);
        {
            std::ifstream in(scratch);
            std::ostringstream ss;
            ss << in.rdbuf();
            text = ss.str();
        }
        CHECK(text.find("DM_SERIES POLY") != std::string::npos);
        std::remove(scratch.c_str());
    }

    const int status = testkit::report("test_dmderiv");
    return status;
}
