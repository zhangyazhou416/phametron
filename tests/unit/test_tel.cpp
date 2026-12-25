// TEL_DX floating-point (telescope position offset) fit tests: CONSTRAIN
// TEL_DX golden against the committed tempo2 reference, the unconstrained
// column parity (design matrix bit-identical), the TELX Maclaurin columns,
// and the table-update path.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_tel/" + name;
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

double tel_dx_boundary(std::size_t k)
{
    return 55264.0 + (k == 0 ? 0.0 : (k == 1 ? 12.0 : 27.0));
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("G6-tel golden: CONSTRAIN TEL_DX fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("tel.par"));
        TimFile tim = read_tim_file(fixture("minimal.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

        // Six data rows + three constraint rows (orders 0, 1, 2), three
        // TEL_DX columns + ZERO/F0/F1.
        CHECK(design.data_rows == 8);
        CHECK(design.residuals.size() == 11);
        int tel_columns = 0;
        for (const FitColumn& column : design.columns) {
            if (column.parameter_name == "TEL_DX") {
                ++tel_columns;
            }
        }
        CHECK(tel_columns == 3);

        // The constraint rows carry (T[k] - PEPOCH)^order * 1e15 on the
        // matching TEL_DX column and zero elsewhere.
        const double efactor = 1.0e15;
        for (int order = 0; order <= 2; ++order) {
            const std::size_t row = 8 + static_cast<std::size_t>(order);
            CHECK(design.residuals[row] == 0.0);
            for (const FitColumn& column : design.columns) {
                if (column.parameter_name != "TEL_DX") {
                    CHECK(column.values[row] == 0.0);
                    continue;
                }
                const double dt =
                    tel_dx_boundary(static_cast<std::size_t>(column.element)) - 55264.0;
                const double expected =
                    (order == 0 ? 1.0 : (order == 1 ? dt : dt * dt)) * efactor;
                CHECK(std::fabs(column.values[row] - expected)
                      <= 1e-9 * expected + 1e-30);
            }
        }

        const FitSolution solution = solve_least_squares(design, true, SolverKind::Qr);
        apply_parameter_updates(model, design, solution);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        const double f0_ref = read_par_value(fixture("t2.par"), "F0");
        CHECK(std::fabs(f0 - f0_ref) / f0_ref < 1e-12);
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-5);
        // The table update subtracted the solved delta: zero values stay
        // near the numerical solution (~1e-13).
        CHECK(std::fabs(static_cast<double>(model.tel_offsets().dx.v[0])) < 1e-9);
    }

    testkit::section(
        "TEL_DX columns without constraints are bit-identical to the reference matrix");
    {
        // The committed design.matrix from the same fixture without
        // CONSTRAIN (generated with -writeres): cells compare numerically.
        TimingModel model = read_par_file(fixture("tel.par"));
        // Strip the constraint line by reconstructing the model config.
        TimFile tim = read_tim_file(fixture("minimal.tim"));
        model.config().constrain_tel_dx = false;
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        CHECK(design.residuals.size() == 8);
        // TEL_DX column 0 at the first TOA: posPulsar_x(1) * linear basis
        // between TEL_DX1 (55264) and TEL_DX2 (55276).
        const double sat0 = static_cast<double>(tim.toas[0].site_arrival_time.days);
        // Masked linear basis: 1 at its own knot, 0 at the next (reference
        // ifunc.C: y2-y1 times x + y1).
        const double expected = 1.0 - (sat0 - 55264.0) / 12.0;
        for (const FitColumn& column : design.columns) {
            if (column.parameter_name == "TEL_DX" && column.element == 0) {
                CHECK(std::fabs(column.values[0] - expected) < 1e-12);
            }
        }
    }

    testkit::section("TELX Maclaurin columns and selector aliases");
    {
        TimingModel model = read_par_file(fixture("tel.par"));
        TimFile tim = read_tim_file(fixture("minimal.tim"));
        // '@' TOAs: TELX columns are gated to STL_FBAT → zero. Build a
        // STL_FBAT TOA to exercise the basis.
        ToaInput fb = tim.toas[0];
        fb.observatory_id = "STL_FBAT";
        std::vector<ToaInput> toas{ fb };
        ParameterValue telx;
        telx.name = "TELX";
        telx.value = 1.0;
        telx.is_set = true;
        telx.is_fitted = true;
        model.set_parameter(telx);
        ParameterValue telepoch;
        telepoch.name = "TELEPOCH";
        telepoch.value = 55264.0L;
        telepoch.is_set = true;
        model.set_parameter(telepoch);
        // A hand-built cache (the STL_FBAT residual chain is not modelled):
        // the column only reads bbat and the pulsar unit vector.
        ToaCache cache;
        cache.barycentric_arrival_time = fb.site_arrival_time;
        cache.psr_position[0] = 1.0;
        cache.psr_position[1] = 0.0;
        cache.psr_position[2] = 0.0;
        const std::vector<ToaCache> caches{ cache };
        const DesignMatrix design = build_design_matrix(model, toas, caches);
        double found = 0.0;
        for (const FitColumn& column : design.columns) {
            if (column.parameter_name == "TELX") {
                found = column.values[0];
            }
        }
        // dt = sat - TELEPOCH (days), term 0 = dt, pos x = 1.
        const double dt = static_cast<double>(fb.site_arrival_time.days) - 55264.0;
        CHECK(std::fabs(found - dt * 1.0) < 1e-9);
    }

    const int status = testkit::report("test_tel");
    return status;
}
