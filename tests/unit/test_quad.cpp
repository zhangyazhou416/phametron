// Quadrupole families (PARITY §13.2): the QUAD polar function (QUAD_OM /
// QUAD_POS / QUAD_EPOCH / QUAD<n>) and the QIFUNC_p / QIFUNC_c tables
// (SQIFUNC_p/c geometry modes 0/1/2/3, CONSTRAIN QIFUNC_* and AUTO rows,
// fit columns + updates).  Golden fixtures on the 12-TOA 'coe' four-frequency
// tim against tempo2 references; the QUAD_OM fit columns are compared with
// values from the reference t2FitFunc_quad_om (the reference binary itself
// aborts on a QUAD_OM fit via its unset-paramIndex assert — DEVIATIONS #53).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/quad.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_quad/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_quad_" + tag;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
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

/// Residual golden: the reference's residuals.dat is produced by the second
/// formResiduals pass of tempo2's main loop, so run compute_residuals twice
/// on the same model (the QIFUNC mode-2 geometry cache persists across
/// passes — see quad.hpp).
void check_residual_golden(const std::string& par_name, const std::string& ref_name)
{
    phametron::TimingModel model = phametron::read_par_file(fixture(par_name));
    const phametron::TimFile tim = phametron::read_tim_file(fixture("quad.tim"));
    const std::unique_ptr<phametron::Ephemeris> ephemeris = open_ephemeris(model);
    std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephemeris.get());
    caches = phametron::compute_residuals(model, tim.toas, ephemeris.get());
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

/// Numeric tokens after a keyword in an outpar file.
std::vector<double> read_par_tokens(const std::string& path, const std::string& name)
{
    std::ifstream in(path);
    std::string line;
    std::vector<double> out;
    while (std::getline(in, line)) {
        if (line.rfind(name + " ", 0) == 0 || line.rfind(name + "\t", 0) == 0) {
            std::istringstream stream(line.substr(name.size()));
            std::string token;
            while (stream >> token) {
                out.push_back(std::atof(token.c_str()));
            }
        }
    }
    return out;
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

/// Reference design.matrix: data rows only, columns (i, j) -> raw value
/// (column 3 of each line; unweighted mode 0 so raw == white).
std::map<std::pair<int, int>, double>
read_design_matrix_file(const std::string& path, int& rows, int& cols)
{
    std::map<std::pair<int, int>, double> values;
    rows = 0;
    cols = 0;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int i = 0, j = 0;
        double raw = 0, white = 0;
        if (stream >> i >> j >> raw >> white) {
            values[{ i, j }] = raw;
            rows = std::max(rows, i + 1);
            cols = std::max(cols, j + 1);
        }
    }
    return values;
}

std::map<std::pair<int, int>, double>
read_constraints_file(const std::string& path, int& rows, int& cols)
{
    std::map<std::pair<int, int>, double> values;
    rows = 0;
    cols = 0;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int i = 0, j = 0;
        double w = 0;
        if (stream >> i >> j >> w) {
            values[{ i, j }] = w;
            rows = std::max(rows, i + 1);
            cols = std::max(cols, j + 1);
        }
    }
    return values;
}

void check_fit_golden(const std::string& tag)
{
    using namespace phametron;
    TimingModel model = read_par_file(fixture(tag + ".par"));
    const TimFile tim = read_tim_file(fixture("quad.tim"));
    const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
    const std::vector<ToaCache> caches =
        compute_residuals(model, tim.toas, ephemeris.get());
    const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

    // param.labels: exact label/counter sequence.
    const auto ref_labels =
        read_param_labels_file(fixture("ref_" + tag + "_param.labels"));
    CHECK(ref_labels.size() == design.columns.size());
    for (std::size_t j = 0; j < design.columns.size() && j < ref_labels.size(); ++j) {
        const FitColumnLabel label = fit_column_label(design, j);
        CHECK(label.label == ref_labels[j].first);
        CHECK(label.counter == ref_labels[j].second);
    }

    // Design matrix vs the reference -writeres matrix (%lg print precision).
    int ref_rows = 0, ref_cols = 0;
    const auto ref_design =
        read_design_matrix_file(fixture("ref_" + tag + "_design.matrix"),
                                ref_rows,
                                ref_cols);
    CHECK(ref_rows == static_cast<int>(design.data_row_count()));
    CHECK(ref_cols == static_cast<int>(design.columns.size()));
    double worst_design = 0.0;
    for (int i = 0; i < ref_rows; ++i) {
        for (int j = 0; j < ref_cols; ++j) {
            const double a = ref_design.at({ i, j });
            const double b = design.columns[static_cast<std::size_t>(j)]
                                 .values[static_cast<std::size_t>(i)];
            const double rel =
                std::fabs(a - b) / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
            worst_design = std::max(worst_design, rel);
        }
    }
    CHECK(worst_design < 1.0e-5);

    // Constraints matrix (rows include AUG rows; %g print precision).
    int cr = 0, cc = 0;
    const auto ref_cons =
        read_constraints_file(fixture("ref_" + tag + "_constraints.matrix"), cr, cc);
    CHECK(cr == static_cast<int>(design.residuals.size() - design.data_row_count()));
    CHECK(cc == static_cast<int>(design.columns.size()));
    double worst_cons = 0.0;
    for (int i = 0; i < cr; ++i) {
        for (int j = 0; j < cc; ++j) {
            const double a = ref_cons.count({ i, j }) ? ref_cons.at({ i, j }) : 0.0;
            const double b =
                design.columns[static_cast<std::size_t>(j)]
                    .values[design.data_row_count() + static_cast<std::size_t>(i)];
            // EFACTOR-scaled rows reach ~1e20; the reference prints %g (6
            // significant digits), so compare relatively with an absolute
            // floor for the zero entries.
            const double diff = std::fabs(a - b);
            if (diff > 1e-9) {
                worst_cons =
                    std::max(worst_cons, diff / std::max(std::fabs(a), std::fabs(b)));
            }
        }
    }
    CHECK(worst_cons < 1.0e-5);

    // Solve with SVD (the reference binary has no LAPACK) and compare the
    // fitted F0/F1 values and errors.
    const FitSolution solution = solve_least_squares_svd(design, true);
    apply_parameter_updates(model, design, solution);
    const std::string ref_out = fixture("ref_" + tag + "_out.par");
    const std::vector<double> f0_ref = read_par_tokens(ref_out, "F0");
    const std::vector<double> f1_ref = read_par_tokens(ref_out, "F1");
    CHECK(f0_ref.size() >= 3 && f1_ref.size() >= 3);
    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
    CHECK(std::fabs(f0 - f0_ref[0]) / std::fabs(f0_ref[0]) < 1e-11);
    CHECK(std::fabs(f1 - f1_ref[0]) / std::fabs(f1_ref[0]) < 1e-9);
    CHECK(std::fabs(static_cast<double>(model.find_parameter("F0")->uncertainty)
                    - f0_ref[2])
              / f0_ref[2]
          < 1e-8);
    CHECK(std::fabs(static_cast<double>(model.find_parameter("F1")->uncertainty)
                    - f1_ref[2])
              / f1_ref[2]
          < 1e-8);

    // Updated QIFUNC_p / QIFUNC_c table values against the reference
    // aplus_t2.dat / across_t2.dat rows (`%.2f %.10g %.10g`).
    const QuadIfuncState& qi = model.quad_ifunc_state();
    for (const bool cross : { false, true }) {
        const std::string path =
            fixture("ref_" + tag + (cross ? "_across_t2.dat" : "_aplus_t2.dat"));
        std::ifstream in(path);
        CHECK(static_cast<bool>(in));
        std::string line;
        const IfuncState& table = cross ? qi.cross : qi.plus;
        std::size_t row = 0;
        while (std::getline(in, line)) {
            std::istringstream stream(line);
            double t = 0, v = 0, e = 0;
            if (!(stream >> t >> v >> e)) {
                continue;
            }
            CHECK(row < table.v.size());
            CHECK(std::fabs(static_cast<double>(table.v[row]) - v)
                  <= 1e-8 * std::max(1e-10, std::fabs(v)));
            CHECK(std::fabs(static_cast<double>(table.e[row]) - e)
                  <= 1e-7 * std::max(1e-10, std::fabs(e)));
            ++row;
        }
        CHECK(row == table.v.size());
    }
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

    // --- residual goldens ---------------------------------------------------
    testkit::section("G6-quad residual: QUAD polar function vs tempo2");
    check_residual_golden("quad.par", "ref_quad_res.dat");

    testkit::section("G6-quad residual: QIFUNC_p mode 1 (GW-matrix geometry)");
    check_residual_golden("qif_p.par", "ref_qif_p_res.dat");

    testkit::section(
        "G6-quad residual: QIFUNC_p mode 2 (Ryan geometry, cached double-count)");
    check_residual_golden("qif_p2.par", "ref_qif_p2_res.dat");

    testkit::section("G6-quad residual: QIFUNC_p mode 3 (unit geometry)");
    check_residual_golden("qif_m3.par", "ref_qif_m3_res.dat");

    testkit::section("G6-quad residual: QIFUNC_c mode 1 (cross geometry)");
    check_residual_golden("qif_c.par", "ref_qif_c_res.dat");

    testkit::section("G6-quad residual: QIFUNC_c mode 2");
    check_residual_golden("qif_c2.par", "ref_qif_c2_res.dat");

    // --- fit goldens --------------------------------------------------------
    testkit::section("G6-quad fit: QIFUNC_p + QIFUNC_c explicit CONSTRAIN rows");
    check_fit_golden("qif_pc_fit");

    testkit::section("G6-quad fit: QIFUNC_p + QIFUNC_c CONSTRAIN AUTO rows");
    check_fit_golden("qif_auto");

    // --- QUAD_OM fit columns (reference t2FitFunc_quad_om values) -----------
    testkit::section("G6-quad fit columns: QUAD_OM 4*nQuad derivatives vs reference");
    {
        TimingModel model = read_par_file(fixture("quadfit.par"));
        const TimFile tim = read_tim_file(fixture("quad.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        // Reference columns: lines "<toa> <k> <value>".
        std::map<std::pair<int, int>, double> ref;
        {
            std::ifstream in(fixture("ref_quadfit_cols.txt"));
            std::string line;
            while (std::getline(in, line)) {
                std::istringstream stream(line);
                int i = 0, k = 0;
                double v = 0;
                if (stream >> i >> k >> v) {
                    ref[{ i, k }] = v;
                }
            }
        }
        CHECK(ref.size() == tim.toas.size() * 8);

        int found = 0;
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const FitColumn& column = design.columns[j];
            if (column.parameter_name != "QUAD_OM") {
                continue;
            }
            const int k = column.element;
            CHECK(k >= 0 && k < 8);
            for (std::size_t i = 0; i < caches.size(); ++i) {
                const double expected = ref.at({ static_cast<int>(i), k });
                const double got = column.values[i];
                CHECK(std::fabs(got - expected)
                      <= 1e-8 * std::max(1e-12, std::fabs(expected)));
            }
            ++found;
        }
        CHECK(found == 8);

        // The fitted QUAD_OM solve applies the t2UpdateFunc_quad_om minus
        // updates to the amplitude arrays (and their error slots).
        const double before = model.quad_state().aplus_r[0];
        const FitSolution solution = solve_least_squares_svd(design, true);
        apply_parameter_updates(model, design, solution);
        const double after = model.quad_state().aplus_r[0];
        CHECK(std::isfinite(after));
        CHECK(std::fabs(after - before) > 0.0);
        CHECK(model.quad_state().aplus_r_e[0] == solution.uncertainties[1]);
        CHECK(model.quad_state().aplus_i_e[1] == solution.uncertainties[6]);
    }

    // --- outpar echo --------------------------------------------------------
    testkit::section("outpar echoes QUAD_OM / QIFUNC_p / QIFUNC_c");
    {
        TimingModel model = read_par_file(fixture("qif_pc_fit.par"));
        const TimFile tim = read_tim_file(fixture("quad.tim"));
        const std::map<std::string, double> uncertainties;
        const std::string scratch = temp_path("out.par");
        write_par_file(model, scratch, uncertainties, &tim.toas);
        std::string text;
        {
            std::ifstream in(scratch);
            std::ostringstream ss;
            ss << in.rdbuf();
            text = ss.str();
        }
        CHECK(text.find("\nQIFUNC_p ") != std::string::npos);
        CHECK(text.find("\nQIFUNC_c ") != std::string::npos);
        // Reference outpar does not echo the QIFUNC tables nor QUAD_POS.
        CHECK(text.find("QIFUNC_POS_p") == std::string::npos);
        CHECK(text.find("QIFUNC_p1") == std::string::npos);
        std::remove(scratch.c_str());

        TimingModel q = read_par_file(fixture("quad.par"));
        write_par_file(q, scratch, uncertainties, &tim.toas);
        {
            std::ifstream in(scratch);
            std::ostringstream ss;
            ss << in.rdbuf();
            text = ss.str();
        }
        CHECK(text.find("\nQUAD_OM ") != std::string::npos);
        CHECK(text.find("QUAD_POS") == std::string::npos);
        CHECK(text.find("\nQUAD1 ") == std::string::npos);
        std::remove(scratch.c_str());
    }

    const int status = testkit::report("test_quad");
    return status;
}
