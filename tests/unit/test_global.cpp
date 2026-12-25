// Global-fit tests: the G7 golden fixture — two pulsars fitted jointly
// (local F1 + a globally-shared F0 through -global) vs the committed
// tempo2 reference (t2fit.C:356-534's augmented assembly).

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g7_global/" + name;
}

double read_par_value(const std::string& path, const std::string& name)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(name + " ", 0) == 0 || line.rfind(name + "\t", 0) == 0) {
            std::istringstream stream(line.substr(name.size()));
            std::string value_text;
            stream >> value_text;
            return std::atof(value_text.c_str());
        }
    }
    return 0.0;
}


struct GlobalRunResult {
    phametron::TimingModel model_a;
    phametron::TimingModel model_b;
};

/// Run the app-level -global pipeline (per-model residuals + design, the
/// joint augmented solve, update through the detangled column map) for a
/// (par_a, tim_a, par_b, tim_b, global par) session.
GlobalRunResult run_global_case(const std::string& par_a,
                                const std::string& tim_a,
                                const std::string& par_b,
                                const std::string& tim_b,
                                const std::string& global_par)
{
    using namespace phametron;
    TimingModel model_a = read_par_file(fixture(par_a));
    TimingModel model_b = read_par_file(fixture(par_b));
    TimFile tim_a_file = read_tim_file(fixture(tim_a));
    TimFile tim_b_file = read_tim_file(fixture(tim_b));
    const auto global_lines = tokenize_par_file(fixture(global_par));
    for (TimingModel* model : { &model_a, &model_b }) {
        model->config().global_fit = true;
        for (const auto& [raw_line, parsed] : global_lines) {
            apply_par_line_to_model(*model,
                                    raw_line,
                                    parsed,
                                    fixture(global_par),
                                    parsed.line_number);
        }
    }
    // autoConstraints' ifunc/qifunc/tel gates test ipsr==0 for fitFlag 2.
    model_a.config().global_first_model = true;
    model_b.config().global_first_model = false;

    const auto open_if_needed = [](const TimingModel& model, const TimFile& tim) {
        for (const ToaInput& toa : tim.toas) {
            if (toa.observatory_id != "@") {
                const std::string name = model.config().ephem.empty()
                                             ? std::string("DE405")
                                             : model.config().ephem;
                return Ephemeris::open(resolve_ephemeris_path(name),
                                       model.config().units != "TDB");
            }
        }
        return std::unique_ptr<Ephemeris>();
    };
    const std::unique_ptr<Ephemeris> eph_a = open_if_needed(model_a, tim_a_file);
    const std::unique_ptr<Ephemeris> eph_b = open_if_needed(model_b, tim_b_file);

    std::vector<DesignMatrix> designs;
    const std::vector<ToaCache> caches_a =
        compute_residuals(model_a, tim_a_file.toas, eph_a.get());
    designs.push_back(build_design_matrix(model_a, tim_a_file.toas, caches_a));
    const std::vector<ToaCache> caches_b =
        compute_residuals(model_b, tim_b_file.toas, eph_b.get());
    designs.push_back(build_design_matrix(model_b, tim_b_file.toas, caches_b));

    const GlobalFitSolution global = solve_global_fit(designs, true);
    for (std::size_t index = 0; index < 2; ++index) {
        TimingModel& model = index == 0 ? model_a : model_b;
        const auto& map = global.model_column_map[index];
        FitSolution mapped;
        mapped.updates.resize(map.size());
        mapped.uncertainties.resize(map.size());
        for (std::size_t k = 0; k < map.size(); ++k) {
            mapped.updates[k] = global.solution.updates[map[k]];
            mapped.uncertainties[k] = global.solution.uncertainties[map[k]];
        }
        apply_parameter_updates(model, designs[index], mapped);
    }
    return GlobalRunResult{ std::move(model_a), std::move(model_b) };
}

/// Numeric tokens after a keyword in an outpar file (name value [flag] [err]).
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

/// Compare a model's F0/F1 values and errors against an outpar reference.
void check_f0_f1(const phametron::TimingModel& model,
                 const std::string& ref_path,
                 double value_tol,
                 double error_tol)
{
    const std::vector<double> f0_ref = read_par_tokens(ref_path, "F0");
    const std::vector<double> f1_ref = read_par_tokens(ref_path, "F1");
    CHECK(!f0_ref.empty() && f1_ref.size() >= 3);
    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
    const double f1 = static_cast<double>(model.numeric_or("F1", 0.0L));
    CHECK(std::fabs(f0 - f0_ref[0]) / std::fabs(f0_ref[0]) < value_tol);
    CHECK(std::fabs(f1 - f1_ref[0]) / std::fabs(f1_ref[0]) < value_tol);
    // A globally-fitted (flag 2) F0 echoes its value alone in tempo2's
    // outpar (no flag/error columns); F1 is a local flag-1 fit.
    if (f0_ref.size() >= 3) {
        const auto f0_err = model.find_parameter("F0")->uncertainty;
        CHECK(std::fabs(static_cast<double>(f0_err) - f0_ref[2]) / f0_ref[2] < error_tol);
    }
    const auto f1_err = model.find_parameter("F1")->uncertainty;
    CHECK(std::fabs(static_cast<double>(f1_err) - f1_ref[2]) / f1_ref[2] < error_tol);
}

/// Compare an IFUNC table (T/V/E) against the outpar's IFUNC<n> rows.
void check_ifunc_table(const phametron::TimingModel& model,
                       const std::string& ref_path,
                       double rel_tol)
{
    const phametron::IfuncState& table = model.ifunc_table();
    for (std::size_t k = 0; k < table.t.size(); ++k) {
        const std::string key = "IFUNC" + std::to_string(k + 1);
        const std::vector<double> ref = read_par_tokens(ref_path, key);
        CHECK(ref.size() >= 3);
        // The reference outpar prints the table at %.10f (resolution
        // 5e-11) — allow that printing floor on top of the relative check.
        CHECK(std::fabs(static_cast<double>(table.v[k]) - ref[1])
              <= 5.1e-11 + rel_tol * std::max(1e-12, std::fabs(ref[1])));
        CHECK(std::fabs(static_cast<double>(table.e[k]) - ref[2])
              <= 5.1e-11 + rel_tol * std::max(1e-12, std::fabs(ref[2])));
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

    testkit::section("G7 golden: -global joint fit vs committed tempo2 reference");

    // The app-level -global loop (apps/pham.cpp): per-model residuals +
    // design, the joint augmented solve, per-model updates through the
    // detangled column map, and the postfit projection.
    TimingModel model_a = read_par_file(fixture("psr_a.par"));
    TimingModel model_b = read_par_file(fixture("psr_b.par"));
    TimFile tim_a = read_tim_file(fixture("psr_a.tim"));
    TimFile tim_b = read_tim_file(fixture("psr_b.tim"));

    // The -global merge (readParfileGlobal): the global par applies to
    // every model; its flag-2 lines mark the globally-shared parameters.
    const auto global_lines = tokenize_par_file(fixture("global.par"));
    for (TimingModel* model : { &model_a, &model_b }) {
        model->config().global_fit = true;
        for (const auto& [raw_line, parsed] : global_lines) {
            apply_par_line_to_model(*model,
                                    raw_line,
                                    parsed,
                                    fixture("global.par"),
                                    parsed.line_number);
        }
    }

    std::vector<DesignMatrix> designs;
    const std::vector<ToaCache> caches_a =
        compute_residuals(model_a, tim_a.toas, nullptr);
    designs.push_back(build_design_matrix(model_a, tim_a.toas, caches_a));
    const std::vector<ToaCache> caches_b =
        compute_residuals(model_b, tim_b.toas, nullptr);
    designs.push_back(build_design_matrix(model_b, tim_b.toas, caches_b));

    const GlobalFitSolution global = solve_global_fit(designs, true);

    auto apply = [&](TimingModel& model, std::size_t index) {
        const auto& map = global.model_column_map[index];
        FitSolution mapped;
        mapped.updates.resize(map.size());
        mapped.uncertainties.resize(map.size());
        for (std::size_t k = 0; k < map.size(); ++k) {
            mapped.updates[k] = global.solution.updates[map[k]];
            mapped.uncertainties[k] = global.solution.uncertainties[map[k]];
        }
        apply_parameter_updates(model, designs[index], mapped);
    };
    apply(model_a, 0);
    apply(model_b, 1);

    const double f0_ref = read_par_value(fixture("t2_out.par_1"), "F0");
    const double f1_ref = read_par_value(fixture("t2_out.par_1"), "F1");
    const double f1b_ref = read_par_value(fixture("t2_out.par_2"), "F1");

    // The globally-shared F0: bit-exact (both pulsars carry the same value).
    const double f0_a = static_cast<double>(model_a.numeric_or("F0", 0.0L));
    const double f0_b = static_cast<double>(model_b.numeric_or("F0", 0.0L));
    CHECK(f0_a == f0_ref);
    CHECK(f0_b == f0_ref);
    CHECK(f0_a == f0_b);

    // The weakly-constrained F1 sits at the shared-solve rounding floor.
    const double f1_a = static_cast<double>(model_a.numeric_or("F1", 0.0L));
    const double f1_b = static_cast<double>(model_b.numeric_or("F1", 0.0L));
    CHECK(std::fabs(f1_a - f1_ref) / std::fabs(f1_ref) < 1e-7);
    CHECK(std::fabs(f1_b - f1b_ref) / std::fabs(f1b_ref) < 1e-7);


    // --- Global IFUNC (explicit CONSTRAIN IFUNC, fit-flag-2 IFUNC) ----------
    testkit::section("G7 global IFUNC: explicit CONSTRAIN IFUNC vs tempo2");
    {
        const GlobalRunResult result = run_global_case("psr_a.par",
                                                       "psr_a.tim",
                                                       "psr_b.par",
                                                       "psr_b.tim",
                                                       "global_ifunc.par");
        check_f0_f1(result.model_a, fixture("t2_ifunc_out.par_1"), 1e-12, 1e-10);
        check_f0_f1(result.model_b, fixture("t2_ifunc_out.par_2"), 1e-12, 1e-10);
        check_ifunc_table(result.model_a, fixture("t2_ifunc_out.par_1"), 1e-8);
        // F0 is shared bit-exactly across the session.
        CHECK(result.model_a.numeric_or("F0", 0.0L)
              == result.model_b.numeric_or("F0", 0.0L));
    }

    // --- Global IFUNC with CONSTRAIN AUTO (only ipsr==0 gets IFUNC rows) ----
    testkit::section("G7 global IFUNC: CONSTRAIN AUTO vs tempo2");
    {
        const GlobalRunResult result = run_global_case("psr_a.par",
                                                       "psr_a.tim",
                                                       "psr_b.par",
                                                       "psr_b.tim",
                                                       "global_ifunc_auto.par");
        check_f0_f1(result.model_a, fixture("t2_ifunc_auto_out.par_1"), 1e-12, 1e-10);
        check_f0_f1(result.model_b, fixture("t2_ifunc_auto_out.par_2"), 1e-12, 1e-10);
        // The second pulsar's outpar matches the first pulsar's fit values
        // because the global parameters (F0 + IFUNC table) are shared.
        CHECK(std::fabs(static_cast<double>(result.model_a.ifunc_table().v[0])
                        - static_cast<double>(result.model_b.ifunc_table().v[0]))
              < 1e-12);
    }

    // --- Global DMMODEL (AUTO, multi-frequency TOAs) ------------------------
    testkit::section("G7 global DMMODEL: AUTO fit vs tempo2");
    {
        const GlobalRunResult result = run_global_case("psr_dm_a.par",
                                                       "coefreq.tim",
                                                       "psr_dm_b.par",
                                                       "coefreq.tim",
                                                       "global_dm.par");
        check_f0_f1(result.model_a, fixture("t2_dm_out.par_1"), 1e-12, 1e-10);
        check_f0_f1(result.model_b, fixture("t2_dm_out.par_2"), 1e-12, 1e-10);
        // _DM table values + errors vs the reference outpar rows.
        std::ifstream in(fixture("t2_dm_out.par_1"));
        std::string line;
        const phametron::DmoffsState& dm = result.model_a.dmoffs_table();
        std::size_t row = 0;
        while (std::getline(in, line)) {
            if (line.rfind("_DM", 0) != 0) {
                continue;
            }
            std::istringstream stream(line);
            std::string keyword;
            double t = 0, v = 0, e = 0;
            CHECK(static_cast<bool>(stream >> keyword >> t >> v >> e));
            CHECK(row < dm.dm.size());
            CHECK(std::fabs(static_cast<double>(dm.dm_mjd[row]) - t) < 1e-8);
            CHECK(std::fabs(static_cast<double>(dm.dm[row]) - v)
                  <= 1e-9 * std::max(1.0, std::fabs(v)));
            CHECK(std::fabs(static_cast<double>(dm.e_dm[row]) - e)
                  <= 1e-9 * std::max(1e-12, std::fabs(e)));
            ++row;
        }
        CHECK(row == dm.dm.size());
    }

    // --- Global QIFUNC_p (fit-flag-2 table, explicit CONSTRAIN QIFUNC_p) ----
    testkit::section("G7 global QIFUNC_p: explicit CONSTRAIN vs tempo2");
    {
        // CONSTRAINT_EFACTOR 1 keeps the augmented system well conditioned
        // (the default 1e15 scaling leaves the smallest singular direction
        // at the SVD rounding floor; the matrices themselves match).
        const GlobalRunResult result = run_global_case("psr_a.par",
                                                       "psr_a.tim",
                                                       "psr_b.par",
                                                       "psr_b.tim",
                                                       "global_qifunc.par");
        check_f0_f1(result.model_a, fixture("t2_qifunc_out.par_1"), 1e-11, 1e-9);
        check_f0_f1(result.model_b, fixture("t2_qifunc_out.par_2"), 1e-11, 1e-9);
        // Updated QIFUNC_p table values vs the reference aplus_t2.dat
        // (`%.2f %.10g %.10g`).
        std::ifstream in(fixture("t2_qifunc_aplus_t2.dat"));
        std::string line;
        const phametron::IfuncState& table = result.model_a.quad_ifunc_state().plus;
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


    // --- Global CONSTRAIN PARAM on a globally-fitted parameter ------------
    testkit::section("G7 global CONSTRAIN PARAM F0 (RHS=0): couples the global column");
    {
        // The reference's SVD path drops the constraint RHS (DEVIATIONS
        // #34), so a zero-RHS prior (target == current) is the comparable
        // case; pham applies the RHS per the reference's QR branch.
        const GlobalRunResult result = run_global_case("psr_a.par",
                                                       "psr_a.tim",
                                                       "psr_b.par",
                                                       "psr_b.tim",
                                                       "global_param_f0.par");
        check_f0_f1(result.model_a, fixture("t2_param_f0_out.par_1"), 1e-12, 1e-9);
        check_f0_f1(result.model_b, fixture("t2_param_f0_out.par_2"), 1e-12, 1e-9);
    }

    const int status = testkit::report("test_global");
    return status;
}
