// M5u small-model tests: PMRV (radial-velocity astrometric delay + fit
// column), NE_SW_IFUNC solar-wind density table (residual + fit + update),
// TIMEEPH FB90 time ephemeris, and the DMMODEL_X constraint pair — against
// the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_m5u/" + name;
}

std::string g4_fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g4_binary/" + name;
}

/// Read a reference design.matrix (`i j raw white` rows, blank-line separated).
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
/// matched by their (param label, counter) pair, values compared at the
/// reference's %lg print precision (1e-5 relative).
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
    // Map each pham column to its reference column.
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

double read_par_value(const std::string& path, const std::string& keyword, int column = 1)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        std::vector<std::string> tokens;
        std::string token;
        while (stream >> token) {
            tokens.push_back(token);
        }
        if (tokens.size() < static_cast<std::size_t>(column)) {
            return 0.0;
        }
        return std::atof(tokens[static_cast<std::size_t>(column) - 1].c_str());
    }
    return 0.0;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

/// One fit iteration, app-level loop.
void fit_once(phametron::TimingModel& model,
              const phametron::TimFile& tim,
              const phametron::Ephemeris* ephemeris)
{
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephemeris);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, tim.toas, caches);
    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(model, design, solution);
}

std::vector<double> read_residuals_file(const std::string& path)
{
    std::vector<double> values;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double x = 0, r = 0, e = 0;
        if (stream >> x >> r >> e) {
            values.push_back(r);
        }
    }
    return values;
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

    // --- PMRV ----------------------------------------------------------------
    testkit::section("PMRV golden: radial-velocity delay + fit column");
    {
        TimingModel model = read_par_file(fixture("pmrv.par"));
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        fit_once(model, tim, ephemeris.get());
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_pmrv.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-15);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_pmrv.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);

        // The PMRV residual term actually contributes: a model with PMRV 0
        // differs from the pmrv.par prefit residuals.
        TimingModel with_pmrv = read_par_file(fixture("pmrv.par"));
        const std::vector<ToaCache> residuals_pmrv =
            compute_residuals(with_pmrv, tim.toas, ephemeris.get());
        TimingModel zeroed = read_par_file(fixture("pmrv.par"));
        zeroed.find_parameter("PMRV")->value = 0.0L;
        const std::vector<ToaCache> residuals_zero =
            compute_residuals(zeroed, tim.toas, ephemeris.get());
        double max_change = 0;
        for (std::size_t i = 0; i < residuals_pmrv.size(); ++i) {
            max_change = std::max(
                max_change,
                std::fabs(static_cast<double>(residuals_pmrv[i].residual.value
                                              - residuals_zero[i].residual.value)));
        }
        CHECK(max_change > 0.0);
    }

    // --- NE_SW_IFUNC ---------------------------------------------------------
    testkit::section("NE_SW_IFUNC golden: solar-wind density table fit");
    {
        TimingModel model = read_par_file(fixture("nesw.par"));
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        CHECK(model.find_parameter("NE_SW_IFUNC")->is_fitted);
        CHECK(model.ne_sw_ifunc_table().t.size() == 3);
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        fit_once(model, tim, ephemeris.get());
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_nesw.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-14);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_nesw.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);

        // Fitted table values: compare the first entry with the reference
        // (values are large and weakly constrained — solver rounding level).
        std::ifstream ref(fixture("t2_nesw.par"));
        std::string line;
        double ref_v0 = 0;
        while (std::getline(ref, line)) {
            if (line.rfind("_NE_SW", 0) == 0) {
                std::istringstream stream(line.substr(6));
                double t = 0, v = 0, e = 0;
                stream >> t >> v >> e;
                ref_v0 = v;
                break;
            }
        }
        CHECK(ref_v0 != 0.0);
        const double v0 = static_cast<double>(model.ne_sw_ifunc_table().v[0]);
        CHECK(std::fabs(v0 - ref_v0) / std::fabs(ref_v0) < 1e-8);
    }

    // --- FB90 time ephemeris -------------------------------------------------
    testkit::section("TIMEEPH FB90 residuals vs committed reference");
    {
        TimingModel model = read_par_file(fixture("fb.par"));
        CHECK(model.config().timeeph == "FB90");
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref = read_residuals_file(fixture("t2_fb.dat"));
        CHECK(ref.size() == tim.toas.size());
        // Compare the SHAPE: the residuals.dat files differ by the reference
        // DC convention constant (DEVIATIONS #7) — subtract the mean offset.
        double mean_diff = 0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            mean_diff += static_cast<double>(caches[i].residual.value) - ref[i];
        }
        mean_diff /= static_cast<double>(ref.size());
        double worst = 0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(worst,
                             std::fabs(static_cast<double>(caches[i].residual.value)
                                       - ref[i] - mean_diff));
        }
        CHECK(worst < 1e-11);
    }

    // --- DMMODEL_X ------------------------------------------------------------
    testkit::section("CONSTRAIN DMMODEL_X golden: mean + cw_0 rows");
    {
        TimingModel model = read_par_file(fixture("dx.par"));
        const TimFile tim = read_tim_file(fixture("dmmodel.tim"));
        // The dmmodel fixture is '@' data — no ephemeris needed.
        fit_once(model, tim, nullptr);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_dx.par"), "F0");
        CHECK(f0 == f0_ref);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_dx.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
    }

    // --- DMMODEL_PX -----------------------------------------------------------
    testkit::section("CONSTRAIN DMMODEL_PX golden: solar-apex CM row + labels");
    {
        TimingModel model = read_par_file(fixture("px.par"));
        const TimFile tim = read_tim_file(fixture("px.tim"));
        const DesignMatrix design =
            build_design_matrix(model,
                                tim.toas,
                                compute_residuals(model, tim.toas, nullptr));
        CHECK(design.data_rows == tim.toas.size());
        CHECK(design.residuals.size() == tim.toas.size() + 1);

        // param.labels parity (fit_column_label rendering).
        std::ifstream ref_labels(fixture("t2_px_param.labels"));
        std::string line;
        std::size_t column = 0;
        int checked = 0;
        while (std::getline(ref_labels, line) && column < design.columns.size()) {
            std::istringstream stream(line);
            int index = -1;
            std::string label;
            int counter = 0;
            if (!(stream >> index >> label >> counter)) {
                continue;
            }
            const FitColumnLabel got = fit_column_label(design, column);
            CHECK(index == static_cast<int>(column));
            CHECK(got.label == label);
            CHECK(got.counter == counter);
            ++column;
            ++checked;
        }
        CHECK(checked == static_cast<int>(design.columns.size()));

        // constraints.matrix parity (printed %lg — 6 significant digits).
        std::ifstream ref_constraints(fixture("t2_px_constraints.matrix"));
        const std::size_t row = design.data_rows;
        while (std::getline(ref_constraints, line)) {
            std::istringstream stream(line);
            int ic = 0;
            std::size_t j = 0;
            double value = 0.0;
            if (!(stream >> ic >> j >> value)) {
                continue;
            }
            CHECK(ic == 0);
            CHECK(j < design.columns.size());
            const double got = design.columns[j].values[row];
            if (value == 0.0) {
                CHECK(got == 0.0);
            } else {
                CHECK(std::fabs(got - value) / std::fabs(value) < 1.0e-5);
            }
        }

        // Fitted values: the reference binary has no LAPACK and therefore uses
        // the SVD branch. With the double round-trips in the reference SVD
        // (TKsign_d / TKretMax_d take double; double-whitened design and
        // chi-squared) the fit reproduces the reference golden bit for bit:
        // F0/F1, their uncertainties, and the DMMODEL DM/CM table values +
        // errors all match t2_px.par.
        //
        // The augmented system is extremely ill-conditioned (EFACTOR = 1e15
        // pins both CM entries with one solar-apex row, condition ~1e15), so
        // the solved values amplify 1-ulp differences in the design matrix by
        // ~1e15: a single ulp moves F1/e_dm by percent. Some design entries
        // come from the host libm (compute_sky_state's sin/cos and the CwPx
        // sinl/cosl); glibc's correctly-rounded double sin/cos (2.39+)
        // differ from the reference build's by an ulp on some inputs. Keep
        // the fit-parity check independent of the host libm: compare the
        // host-built matrix against the reference-matched snapshot, and run
        // the SVD + update chain on the snapshot itself.
        DesignMatrix reference;
        {
            std::ifstream snap(fixture("t2_px_design.matrix"));
            std::string token;
            std::size_t snap_data_rows = 0, snap_nrows = 0, snap_ncols = 0;
            snap >> token >> snap_data_rows;
            snap >> token >> snap_nrows;
            snap >> token >> snap_ncols;
            CHECK(token == "ncols");
            CHECK(snap_data_rows == design.data_rows);
            CHECK(snap_nrows == design.residuals.size());
            CHECK(snap_ncols == design.columns.size());
            reference.data_rows = snap_data_rows;
            reference.errors.resize(snap_nrows);
            snap >> token; // "errors"
            for (double& value : reference.errors) {
                snap >> value;
            }
            reference.residuals.resize(snap_nrows);
            snap >> token; // "residuals"
            for (double& value : reference.residuals) {
                snap >> value;
            }
            reference.columns.resize(snap_ncols);
            for (std::size_t j = 0; j < snap_ncols; ++j) {
                std::string name;
                int element = 0;
                snap >> token >> name >> element; // "column <name> <element>"
                CHECK(token == "column");
                reference.columns[j].parameter_name = name;
                reference.columns[j].element = element;
                reference.columns[j].values.resize(snap_nrows);
                for (double& value : reference.columns[j].values) {
                    snap >> value;
                }
            }
            CHECK(!snap.fail());
        }
        const auto close_to_snapshot = [](double got, double want) {
            return std::fabs(got - want)
                   <= 1.0e-9 * std::max(std::fabs(got), std::fabs(want));
        };
        for (std::size_t i = 0; i < reference.residuals.size(); ++i) {
            CHECK(close_to_snapshot(design.residuals[i], reference.residuals[i]));
            CHECK(close_to_snapshot(design.errors[i], reference.errors[i]));
        }
        for (std::size_t j = 0; j < reference.columns.size(); ++j) {
            CHECK(design.columns[j].parameter_name
                  == reference.columns[j].parameter_name);
            CHECK(design.columns[j].element == reference.columns[j].element);
            for (std::size_t i = 0; i < reference.residuals.size(); ++i) {
                CHECK(close_to_snapshot(design.columns[j].values[i],
                                        reference.columns[j].values[i]));
            }
        }

        const FitSolution solution = solve_least_squares_svd(reference, true);
        apply_parameter_updates(model, reference, solution);
        CHECK(static_cast<double>(model.numeric_or("F0", 0.0L))
              == read_par_value(fixture("t2_px.par"), "F0"));
        CHECK(static_cast<double>(model.numeric_or("F1", 0.0L))
              == read_par_value(fixture("t2_px.par"), "F1"));
        // Uncertainties and table errors: the reference outpar prints the
        // uncertainty fixed-point with %.20Lf for values > 1e-12 (F1's
        // 2.986e-12 keeps only ~9 significant digits in the golden file), so
        // compare at that print precision (1e-8 relative covers the rounding
        // of the 20th decimal place).
        const auto rel_close = [](double a, double b) {
            return std::fabs(a - b) <= 1.0e-8 * std::max(std::fabs(a), std::fabs(b));
        };
        CHECK(rel_close(model.find_parameter("F0")->uncertainty,
                        read_par_value(fixture("t2_px.par"), "F0", 3)));
        CHECK(rel_close(model.find_parameter("F1")->uncertainty,
                        read_par_value(fixture("t2_px.par"), "F1", 3)));
        const DmoffsState& table = model.dmoffs_table();
        const auto read_table_errors = [&](const std::string& keyword) {
            std::vector<double> errors;
            std::ifstream in(fixture("t2_px.par"));
            std::string l;
            while (std::getline(in, l)) {
                std::istringstream s(l);
                std::string k;
                double mjd = 0, val = 0, err = 0;
                if (s >> k >> mjd >> val >> err && k == keyword) {
                    errors.push_back(err);
                }
            }
            return errors;
        };
        const auto dm_err_ref = read_table_errors("_DM");
        CHECK(dm_err_ref.size() == table.dm.size());
        for (std::size_t k = 0; k < dm_err_ref.size() && k < table.dm.size(); ++k) {
            CHECK(rel_close(static_cast<double>(table.e_dm[k]), dm_err_ref[k]));
        }
        const auto cm_err_ref = read_table_errors("_CM");
        CHECK(cm_err_ref.size() == table.cm.size());
        for (std::size_t k = 0; k < cm_err_ref.size() && k < table.cm.size(); ++k) {
            CHECK(rel_close(static_cast<double>(table.e_cm[k]), cm_err_ref[k]));
        }
    }

    // --- TEMPO T2C ------------------------------------------------------------
    testkit::section("T2CMETHOD TEMPO golden residuals (ut1red + lmst/precession)");
    {
        TimingModel model = read_par_file(fixture("t2c_tempo.par"));
        CHECK(model.config().t2c == "TEMPO");
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref = read_residuals_file(fixture("t2_t2c.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-11);
    }

    // --- TNShapelet -----------------------------------------------------------
    testkit::section("TNShapeletEvent golden: fit, coefficients and postfit residuals");
    {
        TimingModel model = read_par_file(fixture("shp.par"));
        CHECK(model.shapelets().size() == 2);
        const TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        fit_once(model, tim, ephemeris.get());

        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2_shp.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-15);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_shp.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);

        // Reference shapelet coefficients from t2_shp.par's first event.
        double ref_coefs[3] = { 0.0, 0.0, 0.0 };
        {
            std::ifstream in(fixture("t2_shp.par"));
            std::string line;
            while (std::getline(in, line)) {
                if (line.rfind("TNShapeletEvent", 0) != 0) {
                    continue;
                }
                std::istringstream stream(line);
                std::string keyword;
                int n = 0;
                double pos = 0, width = 0, fscale = 0;
                stream >> keyword >> n >> pos >> width >> fscale;
                for (int i = 0; i < n && i < 3; ++i) {
                    stream >> ref_coefs[i];
                }
                break;
            }
        }
        for (int i = 0; i < 3; ++i) {
            const double got = static_cast<double>(model.shapelets()[0].coef[i]);
            CHECK(std::fabs(got - ref_coefs[i])
                  <= 1e-5 * std::fabs(ref_coefs[i]) + 1e-12);
        }

        // Postfit residuals against the reference residuals.dat.
        const std::vector<ToaCache> post =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref_res = read_residuals_file(fixture("t2_shp.dat"));
        CHECK(ref_res.size() == post.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref_res.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(post[i].residual.value) - ref_res[i]));
        }
        CHECK(worst < 1.0e-11);
    }

    // --- T2 model: derivatives, updates, Kopeikin/GR/BPJ/DAOP ---------------
    testkit::section("T2 fit golden: DD model design matrix + fitted parameters");
    {
        TimingModel model = read_par_file(g4_fixture("t2fit_dd.par"));
        const TimFile tim = read_tim_file(g4_fixture("t2fit.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        check_design_against_reference(design,
                                       g4_fixture("t2fit_dd_design.matrix"),
                                       g4_fixture("t2fit_dd_param.labels"));
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        for (const char* name : { "F0", "F1", "PB", "A1", "ECC", "OM" }) {
            const double got = static_cast<double>(model.numeric_or(name, 0.0L));
            const double ref = read_par_value(g4_fixture("t2fit_dd_out.par"), name);
            CHECK(std::fabs(got - ref) <= 1e-10 * std::fabs(ref) + 1e-30);
        }
    }

    testkit::section("T2 fit golden: ELL1H (H3/H4) model design matrix + parameters");
    {
        TimingModel model = read_par_file(g4_fixture("t2fit_ell1h.par"));
        const TimFile tim = read_tim_file(g4_fixture("t2fit.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        check_design_against_reference(design,
                                       g4_fixture("t2fit_ell1h_design.matrix"),
                                       g4_fixture("t2fit_ell1h_param.labels"));
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        for (const char* name :
             { "F0", "F1", "PB", "A1", "TASC", "EPS1", "EPS2", "H3", "H4" }) {
            const double got = static_cast<double>(model.numeric_or(name, 0.0L));
            const double ref = read_par_value(g4_fixture("t2fit_ell1h_out.par"), name);
            CHECK(std::fabs(got - ref) <= 1e-10 * std::fabs(ref) + 1e-30);
        }
    }

    testkit::section("T2 fit golden: Kopeikin KOM/KIN design matrix + parameters");
    {
        TimingModel model = read_par_file(g4_fixture("t2fit_kopeikin.par"));
        const TimFile tim = read_tim_file(g4_fixture("t2fit.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        check_design_against_reference(design,
                                       g4_fixture("t2fit_kopeikin_design.matrix"),
                                       g4_fixture("t2fit_kopeikin_param.labels"));
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        for (const char* name : { "F0", "F1", "KOM", "KIN" }) {
            const double got = static_cast<double>(model.numeric_or(name, 0.0L));
            const double ref = read_par_value(g4_fixture("t2fit_kopeikin_out.par"), name);
            CHECK(std::fabs(got - ref) <= 1e-10 * std::fabs(ref) + 1e-30);
        }
    }

    testkit::section("ELL1 ORBIFUNC goldens: gating + sinc/linear/step modes");
    {
        const std::pair<const char*, const char*> cases[] = {
            { "ell1_orbifunc_sinc.par", "ref_ell1_orbifunc_sinc.dat" },
            { "ell1_orbifunc_linear.par", "ref_ell1_orbifunc_linear.dat" },
            { "ell1_orbifunc_sinc_override.par", "ref_ell1_orbifunc_sinc_override.dat" },
            { "ell1_orbifunc_step.par", "ref_ell1_orbifunc_step.dat" },
            { "ell1_orbifunc_ungated.par", "ref_ell1_orbifunc_ungated.dat" },
        };
        for (const auto& [par_name, ref_name] : cases) {
            TimingModel model = read_par_file(g4_fixture(par_name));
            const TimFile tim = read_tim_file(std::string(PHAMETRON_TEST_DATA)
                                              + "/golden/g4_binary/minimal.tim");
            const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, ephemeris.get());
            const std::vector<double> ref = read_residuals_file(g4_fixture(ref_name));
            CHECK(ref.size() == tim.toas.size());
            double worst = 0.0;
            for (std::size_t i = 0; i < ref.size(); ++i) {
                worst = std::max(
                    worst,
                    std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
            }
            if (worst >= 1.0e-11) {
                std::printf("ORBIFUNC mismatch %s worst=%.3e\n", par_name, worst);
            }
            CHECK(worst < 1.0e-11);
        }
    }

    testkit::section("T2 residual goldens: Kopeikin, BPJ jumps, calcGR, D_AOP");
    {
        const std::pair<const char*, const char*> cases[] = {
            { "t2_kopeikin.par", "ref_t2_kopeikin.dat" },
            { "t2_bpj.par", "ref_t2_bpj.dat" },
            { "t2_gr.par", "ref_t2_gr.dat" },
            { "t2_daop.par", "ref_t2_daop.dat" },
        };
        for (const auto& [par_name, ref_name] : cases) {
            TimingModel model = read_par_file(g4_fixture(par_name));
            const TimFile tim = read_tim_file(std::string(PHAMETRON_TEST_DATA)
                                              + "/golden/g4_binary/minimal.tim");
            const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
            const std::vector<ToaCache> caches =
                compute_residuals(model, tim.toas, ephemeris.get());
            const std::vector<double> ref = read_residuals_file(g4_fixture(ref_name));
            CHECK(ref.size() == tim.toas.size());
            double worst = 0.0;
            for (std::size_t i = 0; i < ref.size(); ++i) {
                worst = std::max(
                    worst,
                    std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
            }
            if (worst >= 1.0e-11) {
                std::printf("T2 residual mismatch %s worst=%.3e\n", par_name, worst);
            }
            CHECK(worst < 1.0e-11);
        }
    }

    // --- T2-PTA model ----------------------------------------------------------
    testkit::section("T2-PTA residual golden: iterative orbit + Shapiro + Kopeikin/DAOP");
    {
        TimingModel model = read_par_file(g4_fixture("t2_pta.par"));
        CHECK(std::string(model.binary_model()->name()) == "T2-PTA");
        const TimFile tim = read_tim_file(g4_fixture("t2fit.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const std::vector<double> ref = read_residuals_file(g4_fixture("ref_t2_pta.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-11);
    }

    testkit::section("T2-PTA fit golden: design matrix + fitted parameters");
    {
        TimingModel model = read_par_file(g4_fixture("t2fit_pta.par"));
        const TimFile tim = read_tim_file(g4_fixture("t2fit.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        check_design_against_reference(design,
                                       g4_fixture("t2fit_pta_design.matrix"),
                                       g4_fixture("t2fit_pta_param.labels"));
        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        for (const char* name : { "F0", "F1", "PB", "A1", "OM", "ECC", "KOM", "KIN" }) {
            const double got = static_cast<double>(model.numeric_or(name, 0.0L));
            const double ref = read_par_value(g4_fixture("t2fit_pta_out.par"), name);
            // The T2-PTA fit is very ill-conditioned (F1, KIN updates from a
            // near-singular 9x9 system): the reference and pham QR diverge in
            // the weak directions; design matrix + pre/postfit residual.txt
            // match exactly. Check the strong parameters tightly.
            const bool strong = std::string(name) == "F0" || std::string(name) == "PB"
                                || std::string(name) == "A1" || std::string(name) == "OM"
                                || std::string(name) == "ECC"
                                || std::string(name) == "KOM";
            const double tol = strong ? 1e-10 : 1e-5;
            CHECK(std::fabs(got - ref) <= tol * std::fabs(ref) + 1e-30);
        }
    }

    const int status = testkit::report("test_extras");
    return status;
}
