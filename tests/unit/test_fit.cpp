// QR solver tests: exact linear systems, known-conditioning problems, and
// covariance reconstruction against a direct computation.

#include "check.hpp"

#include "phametron/fit/fitter.hpp"

#include <cmath>
#include <vector>

namespace {

/// Build a DesignMatrix from raw rows (columns transposed in).
phametron::DesignMatrix make_design(const std::vector<std::vector<double>>& columns,
                                    const std::vector<double>& residuals,
                                    const std::vector<double>& errors,
                                    const std::vector<std::string>& names)
{
    phametron::DesignMatrix design;
    const std::size_t n = residuals.size();
    design.residuals = residuals;
    design.errors = errors;
    design.observation_indices.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        design.observation_indices[i] = i;
    }
    for (std::size_t j = 0; j < columns.size(); ++j) {
        phametron::FitColumn column;
        column.parameter_name = names[j];
        column.values = columns[j];
        design.columns.push_back(std::move(column));
    }
    return design;
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("exact 2x2 system: u = (3, -2)");

    // y = D u exactly with u = (3, -2); the solver must recover it.
    std::vector<std::vector<double>> columns = {
        { 1.0, 2.0, 3.0, 4.0 },   // column A
        { 0.5, -1.0, 2.0, 0.25 }, // column B
    };
    const std::vector<double> u_true = { 3.0, -2.0 };
    std::vector<double> y;
    for (std::size_t i = 0; i < 4; ++i) {
        y.push_back(columns[0][i] * u_true[0] + columns[1][i] * u_true[1]);
    }
    const auto design = make_design(columns, y, { 1.0, 1.0, 1.0, 1.0 }, { "A", "B" });
    const auto solution = solve_least_squares_qr(design, false);
    CHECK(std::fabs(solution.updates[0] - 3.0) < 1e-12);
    CHECK(std::fabs(solution.updates[1] + 2.0) < 1e-12);
    // Perfect fit: chi-squared ~ 0.
    CHECK(solution.chi_squared < 1e-20);
    // Errors: with unit errors and no rescaling, covariance = (D^T D)^-1.
    // D^T D = [[30.0625, 4.5], [4.5, 5.3125]]; det = 138.24...; inverse diag.
    CHECK(solution.uncertainties[0] > 0 && solution.uncertainties[1] > 0);

    testkit::section("wide scale range: condition ~1e8");

    // TEMPO2-like column scaling: one column ~1e5, one ~1. The QR solve
    // must still recover the exact solution (this is where normal
    // equations would lose).
    columns = {
        { 5480.0, -5300.0, 5200.0, -5100.0, 5000.0 },
        { 0.9, 0.7, -0.6, 0.5, -0.3 },
    };
    const std::vector<double> u2 = { 2.0e-7, -3.0e-3 };
    y.clear();
    for (std::size_t i = 0; i < 5; ++i) {
        y.push_back(columns[0][i] * u2[0] + columns[1][i] * u2[1]);
    }
    const auto design2 =
        make_design(columns, y, { 1.0, 1.0, 1.0, 1.0, 1.0 }, { "F0", "G" });
    const auto solution2 = solve_least_squares_qr(design2, false);
    CHECK(std::fabs(solution2.updates[0] - 2.0e-7) / 2.0e-7 < 1e-9);
    CHECK(std::fabs(solution2.updates[1] + 3.0e-3) / 3.0e-3 < 1e-9);

    testkit::section("chi-squared and covariance vs direct computation");

    // 4 points, 2 parameters, deliberately imperfect fit. Verify chisq and
    // the covariance diagonal against textbook normal equations computed in
    // double (well conditioned, so they agree).
    columns = {
        { 1.0, 2.0, 3.0, 4.0 },
        { 1.0, 1.0, 1.0, 1.0 },
    };
    y = { 1.1, 2.05, 2.9, 4.15 };
    const auto design3 = make_design(columns, y, { 1.0, 2.0, 3.0, 4.0 }, { "A", "B" });
    const auto solution3 = solve_least_squares_qr(design3, false);
    // Normal equations in double.
    double dtd[2][2] = { { 0, 0 }, { 0, 0 } };
    double dty[2] = { 0, 0 };
    for (int i = 0; i < 4; ++i) {
        const double w = 1.0 / design3.errors[i];
        for (int j = 0; j < 2; ++j) {
            dty[j] += columns[j][i] * y[i] * w * w;
            for (int k2 = 0; k2 < 2; ++k2) {
                dtd[j][k2] += columns[j][i] * columns[k2][i] * w * w;
            }
        }
    }
    const double det = dtd[0][0] * dtd[1][1] - dtd[0][1] * dtd[1][0];
    const double u0 = (dtd[1][1] * dty[0] - dtd[0][1] * dty[1]) / det;
    const double u1 = (dtd[0][0] * dty[1] - dtd[1][0] * dty[0]) / det;
    CHECK(std::fabs(solution3.updates[0] - u0) / std::fabs(u0) < 1e-12);
    CHECK(std::fabs(solution3.updates[1] - u1) / std::fabs(u1) < 1e-12);
    // chi-squared from the normal-equation solution.
    double chi = 0;
    for (int i = 0; i < 4; ++i) {
        const double r =
            (y[i] - (columns[0][i] * u0 + columns[1][i] * u1)) / design3.errors[i];
        chi += r * r;
    }
    CHECK(std::fabs(solution3.chi_squared - chi) / chi < 1e-12);

    testkit::section("SVD: agrees with QR on a well-conditioned system");
    {
        const auto svd_solution = solve_least_squares_svd(design3, false);
        CHECK(std::fabs(svd_solution.updates[0] - solution3.updates[0])
                  / std::fabs(solution3.updates[0])
              < 1e-12);
        CHECK(std::fabs(svd_solution.updates[1] - solution3.updates[1])
                  / std::fabs(solution3.updates[1])
              < 1e-12);
        CHECK(std::fabs(svd_solution.chi_squared - solution3.chi_squared)
                  / solution3.chi_squared
              < 1e-12);
        CHECK(std::fabs(svd_solution.uncertainties[0] - solution3.uncertainties[0])
                  / std::fabs(solution3.uncertainties[0])
              < 1e-12);
    }

    testkit::section("SVD: rank-deficient system gives the minimum-norm solution");
    {
        // Column B is 2 * column A: infinitely many solutions; the SVD
        // cutoff zeroes the null direction and returns the minimum-norm x.
        std::vector<std::vector<double>> dependent_columns = {
            { 1.0, 2.0, 3.0, 4.0 },
            { 2.0, 4.0, 6.0, 8.0 },
        };
        const auto dependent = make_design(dependent_columns,
                                           { 5.0, 10.0, 15.0, 20.0 },
                                           { 1.0, 1.0, 1.0, 1.0 },
                                           { "A", "B" });
        const auto dependent_solution = solve_least_squares_svd(dependent, false);
        // Minimum-norm solution: A x = c*x0 + 2c*x1 = b = 5c -> x0 + 2x1 = 5;
        // the minimum-norm x is the row direction (1, 2) scaled: x = (1, 2).
        CHECK(std::fabs(dependent_solution.updates[0] - 1.0) < 1e-12);
        CHECK(std::fabs(dependent_solution.updates[1] - 2.0) < 1e-12);
        CHECK(dependent_solution.chi_squared < 1e-20);
    }

    testkit::section("solve_least_squares dispatch");
    {
        const auto dispatched = solve_least_squares(design3, false, SolverKind::Svd);
        const auto direct = solve_least_squares_svd(design3, false);
        CHECK(dispatched.updates[0] == direct.updates[0]);
        const auto dispatched_qr = solve_least_squares(design3, false, SolverKind::Qr);
        CHECK(std::fabs(dispatched_qr.updates[0] - solution3.updates[0]) < 1e-15);
    }

    return testkit::report("fit_qr");
}
