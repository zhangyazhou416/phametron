// CONSTRAIN IFUNC* constraint families and the IFUNC rows of CONSTRAIN
// AUTO (M5z, PARITY #13.5 item 5): parsing, the constraint-row assembly
// (weights against the committed tempo2 -writeres references) and the
// fitted values. The reference binary has no LAPACK and solves these
// augmented systems with its SVD branch, so the fit comparison uses
// SolverKind::Svd; the design/constraint matrices are the exact artifacts
// (the EFACTOR=1e15 rows make the augmented system ill-conditioned —
// DEVIATIONS #44(a) class — so the weak fitted directions are compared at
// the solver-rounding tolerance).

#include "check.hpp"

#include "phametron/core/error.hpp"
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
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_ifunccon/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_ifunccon_" + tag;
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

/// Read a reference constraints.matrix (`ic j value` rows, blank-line
/// separated) into a dense matrix.
std::vector<std::vector<double>> read_constraints_matrix_file(const std::string& path,
                                                              std::size_t& rows,
                                                              std::size_t& cols)
{
    std::ifstream in(path);
    std::string line;
    std::vector<std::vector<double>> values;
    rows = 0;
    std::size_t max_col = 0;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::size_t i = 0, j = 0;
        double value = 0;
        if (stream >> i >> j >> value) {
            if (i + 1 > rows) {
                rows = i + 1;
            }
            if (j + 1 > max_col) {
                max_col = j + 1;
            }
            values.resize(rows);
            values[i].resize(max_col, 0.0);
            values[i][j] = value;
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

/// Map phametron's columns onto the reference column order by the
/// (param label, counter) pair; CHECK the sets match and fill ref_of[j].
std::vector<int> match_columns(const phametron::DesignMatrix& design,
                               const std::vector<std::pair<std::string, int>>& ref_labels)
{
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
    return ref_of;
}

/// Value token of an outpar line (first fully-numeric token after the
/// keyword; case-insensitive match).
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

/// The IFUNC table values printed by the reference outpar (IFUNC<n> <T>
/// <V> <E> rows).
std::vector<double> read_outpar_ifunc_values(const std::string& path)
{
    std::vector<double> values;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string keyword;
        if (!(stream >> keyword)) {
            continue;
        }
        if (keyword.rfind("IFUNC", 0) != 0 || keyword == "SIFUNC") {
            continue;
        }
        double t = 0, v = 0, e = 0;
        if (stream >> t >> v >> e) {
            values.push_back(v);
        }
    }
    return values;
}

/// One constraint variant: assemble the design matrix, compare the design
/// matrix + param.labels + constraints.matrix against the tempo2 -writeres
/// reference (cell-for-cell at the reference's %lg print precision), solve
/// with SVD and compare the fitted F0/F1/table values against the outpar.
void check_variant(const std::string& tag,
                   double f0_rel_tol,
                   double f1_rel_tol,
                   double table_abs_tol)
{
    phametron::TimingModel model =
        phametron::read_par_file(fixture("t2fit_ifunc_" + tag + ".par"));
    const phametron::TimFile tim = phametron::read_tim_file(fixture("ifunc.tim"));
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, tim.toas, caches);

    // --- param.labels + design matrix parity ---
    const auto ref_labels =
        read_param_labels_file(fixture("t2_ifunc_" + tag + "_param.labels"));
    const std::vector<int> ref_of = match_columns(design, ref_labels);
    std::size_t ref_rows = 0, ref_cols = 0;
    const auto ref_design =
        read_design_matrix_file(fixture("t2_ifunc_" + tag + "_design.matrix"),
                                ref_rows,
                                ref_cols);
    CHECK(ref_rows == design.data_row_count());
    CHECK(ref_cols == design.columns.size());
    double worst_design = 0.0;
    for (std::size_t i = 0; i < ref_rows && i < design.data_row_count(); ++i) {
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            if (ref_of[j] < 0) {
                continue;
            }
            const double a = ref_design[i][static_cast<std::size_t>(ref_of[j])];
            const double b = design.columns[j].values[i];
            const double rel =
                std::fabs(a - b) / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
            if (rel > worst_design) {
                worst_design = rel;
            }
        }
    }
    CHECK(worst_design < 1.0e-5);

    // --- constraints.matrix parity (row order: the par/autoConstraints
    // order, identical for IFUNC-only parses) ---
    std::size_t ref_crows = 0, ref_ccols = 0;
    const auto ref_constraints =
        read_constraints_matrix_file(fixture("t2_ifunc_" + tag + "_constraints.matrix"),
                                     ref_crows,
                                     ref_ccols);
    CHECK(ref_crows + design.data_row_count() == design.residuals.size());
    CHECK(ref_ccols == design.columns.size());
    double worst_constraint = 0.0;
    for (std::size_t ic = 0; ic < ref_crows; ++ic) {
        const std::size_t row = design.data_row_count() + ic;
        // RHS: every IFUNC constraint row is inhomogeneous-side zero.
        CHECK(design.residuals[row] == 0.0);
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            if (ref_of[j] < 0) {
                continue;
            }
            const double a = ref_constraints[ic][static_cast<std::size_t>(ref_of[j])];
            const double b = design.columns[j].values[row];
            const double rel =
                std::fabs(a - b) / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
            if (rel > worst_constraint) {
                worst_constraint = rel;
            }
        }
    }
    CHECK(worst_constraint < 1.0e-5);

    // --- fitted values (SVD — the reference has no LAPACK on this build) ---
    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Svd);
    phametron::apply_parameter_updates(model, design, solution);

    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double f0_ref =
        read_outpar_value(fixture("t2_ifunc_" + tag + "_out.par"), "F0");
    CHECK(std::fabs(f0 - f0_ref) / f0_ref < f0_rel_tol);
    const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
    const double f1_ref =
        read_outpar_value(fixture("t2_ifunc_" + tag + "_out.par"), "F1");
    CHECK(std::fabs(f1 - f1_ref) / std::fabs(f1_ref) < f1_rel_tol);

    const std::vector<double> table_ref =
        read_outpar_ifunc_values(fixture("t2_ifunc_" + tag + "_out.par"));
    const phametron::IfuncState& table = model.ifunc_table();
    CHECK(table_ref.size() == table.v.size());
    for (std::size_t k = 0; k < table_ref.size() && k < table.v.size(); ++k) {
        CHECK(std::fabs(static_cast<double>(table.v[k]) - table_ref[k]) <= table_abs_tol);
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

    // --- parsing of the five explicit families --------------------------------
    testkit::section("CONSTRAIN IFUNC* parsing: row kinds and par order");
    {
        const std::string par_path = temp_path("parse.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "CONSTRAIN IFUNC\n";
        }
        const TimingModel model = read_par_file(par_path);
        const auto& rows = model.config().ifunc_constraints;
        CHECK(rows.size() == 9); // Poly 0,1,2 + Year 0..5
        CHECK(rows[0].kind == IfuncConstraintRow::Kind::Poly && rows[0].order == 0);
        CHECK(rows[1].kind == IfuncConstraintRow::Kind::Poly && rows[1].order == 1);
        CHECK(rows[2].kind == IfuncConstraintRow::Kind::Poly && rows[2].order == 2);
        for (int o = 0; o < 6; ++o) {
            CHECK(rows[3 + static_cast<std::size_t>(o)].kind
                  == IfuncConstraintRow::Kind::Year);
            CHECK(rows[3 + static_cast<std::size_t>(o)].order == o);
        }
        std::remove(par_path.c_str());
    }
    {
        const std::string par_path = temp_path("onlyf0f1.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nCONSTRAIN IFUNC_ONLYF0F1\n";
        }
        const TimingModel model = read_par_file(par_path);
        const auto& rows = model.config().ifunc_constraints;
        CHECK(rows.size() == 3);
        CHECK(rows[0].kind == IfuncConstraintRow::Kind::Poly && rows[0].order == 0);
        CHECK(rows[1].kind == IfuncConstraintRow::Kind::Poly && rows[1].order == 1);
        CHECK(rows[2].kind == IfuncConstraintRow::Kind::Poly && rows[2].order == 2);
        std::remove(par_path.c_str());
    }
    {
        const std::string par_path = temp_path("onlyphi0.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nCONSTRAIN IFUNC_ONLYPHI0\n";
        }
        const TimingModel model = read_par_file(par_path);
        const auto& rows = model.config().ifunc_constraints;
        CHECK(rows.size() == 1);
        CHECK(rows[0].kind == IfuncConstraintRow::Kind::Poly && rows[0].order == 0);
        std::remove(par_path.c_str());
    }
    {
        const std::string par_path = temp_path("nof0f1.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nCONSTRAIN IFUNC_NOF0F1\n";
        }
        const TimingModel model = read_par_file(par_path);
        const auto& rows = model.config().ifunc_constraints;
        CHECK(rows.size() == 7); // Poly 0 + Year 0..5
        CHECK(rows[0].kind == IfuncConstraintRow::Kind::Poly && rows[0].order == 0);
        for (int o = 0; o < 6; ++o) {
            CHECK(rows[1 + static_cast<std::size_t>(o)].kind
                  == IfuncConstraintRow::Kind::Year);
            CHECK(rows[1 + static_cast<std::size_t>(o)].order == o);
        }
        std::remove(par_path.c_str());
    }
    {
        const std::string par_path = temp_path("xzero.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nCONSTRAIN IFUNC_XZERO\n";
        }
        const TimingModel model = read_par_file(par_path);
        const auto& rows = model.config().ifunc_constraints;
        CHECK(rows.size() == 1);
        CHECK(rows[0].kind == IfuncConstraintRow::Kind::X0);
        std::remove(par_path.c_str());
    }

    // --- golden variants -------------------------------------------------------
    // Design + constraints matrices at the %lg print precision; fit values at
    // the ill-conditioned-system solver tolerance (the constrained variants
    // with full year coverage pin the table exactly; ONLYF0F1/AUTO leave the
    // weak F1/table directions at the EFACTOR=1e15 rounding floor).
    testkit::section("G6-ifunccon golden: CONSTRAIN IFUNC");
    check_variant("IFUNC", 1e-12, 1e-5, 1e-9);

    testkit::section("G6-ifunccon golden: CONSTRAIN IFUNC_ONLYF0F1");
    check_variant("ONLYF0F1", 1e-12, 1e-3, 1e-5);

    testkit::section("G6-ifunccon golden: CONSTRAIN IFUNC_ONLYPHI0");
    check_variant("ONLYPHI0", 1e-12, 1e-6, 1e-9);

    testkit::section("G6-ifunccon golden: CONSTRAIN IFUNC_NOF0F1");
    check_variant("NOF0F1", 1e-12, 1e-6, 1e-9);

    testkit::section("G6-ifunccon golden: CONSTRAIN IFUNC_XZERO");
    check_variant("XZERO", 1e-12, 1e-6, 1e-9);

    testkit::section("G6-ifunccon golden: CONSTRAIN AUTO (IFUNC rows)");
    check_variant("AUTO", 1e-12, 1e-3, 1e-5);

    // --- AUTO gating: the year rows follow the fitted-parameter groups ---------
    testkit::section("CONSTRAIN AUTO: IFUNC year rows gated by the fit flags");
    {
        // Build a par with the IFUNC table fitted and RAJ/DECJ/PMRA/PMDEC/PX
        // also flagged: AUTO must append Poly 0..2, Year sin/cos (RAJ|DECJ),
        // Year xsin/xcos (PMRA|PMDEC), Year sin2/cos2 (PX) — 9 rows.
        const std::string par_path = temp_path("auto_year.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "RAJ 00:00:00.0000 1\n";
            out << "DECJ +00:00:00.0000 1\n";
            out << "PMRA 0.0 1\n";
            out << "PMDEC 0.0 1\n";
            out << "PX 0.0 1\n";
            out << "F0 205.93089372975930 1\n";
            out << "F1 -4.8737e-16 1\n";
            out << "PEPOCH 55264.000000\n";
            out << "TZRMJD 55264.50000000000\n";
            out << "TZRSITE @\n";
            out << "TZRFREQ 1400.000000\n";
            out << "REFPHS TZR\n";
            out << "IFUNC1 55264.5000000000 0.0000003000 0.0001\n";
            out << "IFUNC2 55266.0000000000 -0.0000005000 0.0001\n";
            out << "IFUNC3 55267.5000000000 0.0000004000 0.0001\n";
            out << "IFUNC4 55269.0000000000 -0.0000002000 0.0001\n";
            out << "IFUNC5 55270.5000000000 0.0000001000 0.0001\n";
            out << "SIFUNC 1 1\n";
            out << "CONSTRAIN AUTO\n";
        }
        TimingModel model = read_par_file(par_path);
        const TimFile tim = read_tim_file(fixture("ifunc.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        // 12 data rows + 9 IFUNC constraint rows.
        CHECK(design.residuals.size() == tim.toas.size() + 9);
        CHECK(design.data_rows == tim.toas.size());
        // Row 0 (Poly 0): weight 1/5 on each IFUNC column.
        const std::size_t n = model.ifunc_table().t.size();
        CHECK(n == 5);
        const double efactor = model.config().constraint_efactor;
        for (const FitColumn& column : design.columns) {
            const double got = column.values[tim.toas.size()];
            if (column.parameter_name == "IFUNC") {
                CHECK(std::fabs(got - 1.0 / 5.0 * efactor) / (efactor / 5.0) < 1e-12);
            } else {
                CHECK(got == 0.0);
            }
        }
        // Row 3 (Year sin): weight (1/5)·sin(2π(T[k]-PEPOCH)/365.25)·EFACTOR
        // — the reference's double 2.0*M_PI product promotion.
        const long_double pepoch = model.numeric_or("PEPOCH", 0.0L);
        for (const FitColumn& column : design.columns) {
            const double got = column.values[tim.toas.size() + 3];
            if (column.parameter_name == "IFUNC") {
                const std::size_t el = static_cast<std::size_t>(column.element);
                const long_double t = static_cast<long_double>(
                                          static_cast<double>(model.ifunc_table().t[el]))
                                      - pepoch;
                const long_double x = (2.0 * M_PI) * t / 365.25;
                const double want =
                    static_cast<double>(1.0L / 5.0L * std::sin(x)) * efactor;
                CHECK(std::fabs(got - want) / std::max(1.0, std::fabs(want)) < 1e-12);
            } else {
                CHECK(got == 0.0);
            }
        }
        std::remove(par_path.c_str());
    }

    const int status = testkit::report("test_ifunccon");
    return status;
}
