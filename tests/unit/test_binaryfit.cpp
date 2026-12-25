// Binary-model fit goldens (M5z): the eight derivative/update models
// (BTJ/BTX/ELL1k/MSS/DDH/ELL1H/DDGR/DDK) fitted against the committed
// tempo2 -writeres references. The design matrix (per the (param label,
// counter) pair) is the exact-parity artifact; the fitted values compare
// at solver-rounding level (QR here vs the reference SVD), with wider
// tolerances for the weak directions of the chaotic BTX system
// (DEVIATIONS #14) and the MSS secular terms.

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
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g4_fit/" + name;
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
double check_design_against_reference(const phametron::DesignMatrix& design,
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
    return worst;
}

/// Value of one parameter in an outpar file (first numeric token after the
/// keyword; the keyword match is case-insensitive).
double read_outpar_value(const std::string& path, const std::string& keyword)
{
    std::ifstream in(path);
    std::string line;
    std::string upper_keyword;
    for (char c : keyword) {
        upper_keyword.push_back(
            static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name)) {
            continue;
        }
        std::string upper_name;
        for (char c : name) {
            upper_name.push_back(
                static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
        }
        if (upper_name != upper_keyword) {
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

/// Open the par's solar-system ephemeris (the fixtures run real 'coe'
/// sites, so the residual chain needs it — same helper as test_extras).
std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

/// One fit iteration, then a per-model check of the fitted values against
/// the committed reference outpar.
void check_model(const std::string& model,
                 const std::vector<std::pair<std::string, double>>& tolerances)
{
    phametron::TimingModel fit_model =
        phametron::read_par_file(fixture("t2fit_" + model + ".par"));
    const phametron::TimFile tim = phametron::read_tim_file(
        std::string(PHAMETRON_TEST_DATA) + "/golden/g4_binary/minimal.tim");
    const std::unique_ptr<phametron::Ephemeris> ephemeris = open_ephemeris(fit_model);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(fit_model, tim.toas, ephemeris.get());
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(fit_model, tim.toas, caches);
    check_design_against_reference(design,
                                   fixture("t2fit_" + model + "_design.matrix"),
                                   fixture("t2fit_" + model + "_param.labels"));

    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(fit_model, design, solution);

    for (const auto& [param, tolerance] : tolerances) {
        const double got = static_cast<double>(fit_model.numeric_or(param, 0.0L));
        const double ref =
            read_outpar_value(fixture("t2fit_" + model + "_out.par"), param);
        const double diff = std::fabs(got - ref);
        CHECK(diff <= tolerance * std::max(1.0, std::fabs(ref)));
    }
}

} // namespace

int main()
{
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // Design matrices are bit-identical at the reference's %lg print
    // precision for all eight models; the fitted values sit at the QR-vs-SVD
    // rounding level except where noted.
    testkit::section("BTJ fit golden (incl. the BPJPH_1 jump column)");
    check_model("btj",
                { { "F0", 1e-15 },
                  { "A1", 1e-12 },
                  { "ECC", 1e-12 },
                  { "OM", 1e-12 },
                  { "GAMMA", 1e-12 },
                  { "BPJPH_1", 1e-12 } });

    testkit::section("BTX fit golden (chaotic 4M-orbit system, DEVIATIONS #14)");
    // The high-oscillation orbit amplifies the QR-vs-SVD rounding split
    // into weak directions — the design matrix above is the exact artifact.
    check_model("btx",
                { { "F0", 1e-9 },
                  { "A1", 1e-4 },
                  { "ECC", 1e-2 },
                  { "OM", 1e-4 },
                  { "FB1", 1e-3 } });

    testkit::section("ELL1k fit golden");
    check_model("ell1k",
                { { "F0", 1e-14 },
                  { "A1", 1e-12 },
                  { "EPS1", 1e-12 },
                  { "EPS2", 1e-12 },
                  { "SINI", 1e-12 } });

    testkit::section("MSS fit golden (secular terms + SHAPMAX)");
    check_model("mss",
                { { "F0", 1e-14 },
                  { "A1", 1e-4 },
                  { "ECC", 1e-5 },
                  { "OM", 1e-4 },
                  { "SHAPMAX", 1e-12 },
                  { "M2", 1e-12 } });

    testkit::section("DDH fit golden (FW10 H3/STIG partials)");
    check_model("ddh",
                { { "F0", 1e-14 },
                  { "A1", 1e-12 },
                  { "ECC", 1e-11 },
                  { "H3", 1e-9 },
                  { "STIG", 1e-12 } });

    testkit::section("ELL1H fit golden (mode-2 H3/H4 partials)");
    check_model("ell1h",
                { { "F0", 1e-14 }, { "A1", 1e-13 }, { "H3", 1e-13 }, { "H4", 1e-13 } });

    testkit::section("DDGR fit golden (GR mass-derivative chain)");
    check_model("ddgr",
                { { "F0", 1e-14 },
                  { "A1", 1e-12 },
                  { "ECC", 1e-12 },
                  { "M2", 1e-12 },
                  { "MTOT", 1e-12 } });

    testkit::section("DDK fit golden (Kopeikin KIN/KOM partials)");
    check_model("ddk",
                { { "F0", 1e-14 },
                  { "A1", 1e-12 },
                  { "ECC", 1e-11 },
                  { "KIN", 1e-12 },
                  { "KOM", 1e-12 } });

    const int status = testkit::report("test_binaryfit");
    return status;
}
