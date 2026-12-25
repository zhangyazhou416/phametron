// QR solver tests: exact linear systems, known-conditioning problems, and
// covariance reconstruction against a direct computation.

#include "check.hpp"

#include "phametron/fit/fitter.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#ifndef _WIN32
#include <unistd.h>
#endif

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

    testkit::section("SVD: rank-deficient system matches the reference solver");
    {
        // Column B is 2 * column A: the matrix is rank 1, but the numerically
        // computed smallest singular value (~1e-16 relative) sits ABOVE the
        // T2_SVD_TOL = 1e-27 cutoff, so it is not zeroed and the solution
        // acquires a null-space component. The reference solver returns the
        // same values bit-for-bit (sign_of/TKsign_d and the norm scale
        // TKretMax_d round through double there, which is why these are
        // reproduced rather than the analytic minimum-norm (1, 2)).
        std::vector<std::vector<double>> dependent_columns = {
            { 1.0, 2.0, 3.0, 4.0 },
            { 2.0, 4.0, 6.0, 8.0 },
        };
        const auto dependent = make_design(dependent_columns,
                                           { 5.0, 10.0, 15.0, 20.0 },
                                           { 1.0, 1.0, 1.0, 1.0 },
                                           { "A", "B" });
        const auto dependent_solution = solve_least_squares_svd(dependent, false);
        CHECK(std::fabs(dependent_solution.updates[0] - 2487.5075909797661) < 1e-9);
        CHECK(std::fabs(dependent_solution.updates[1] - -1241.253795489883) < 1e-9);
        CHECK(dependent_solution.chi_squared < 1e-20);

        // A direction genuinely below the cutoff (1e-20-scaled column) IS
        // zeroed and yields the minimum-norm-like answer (5, 0).
        std::vector<std::vector<double>> tiny_dependent = {
            { 1.0, 2.0, 3.0, 4.0 },
            { 1e-20, 2e-20, 3e-20, 4e-20 },
        };
        const auto tiny = make_design(tiny_dependent,
                                      { 5.0, 10.0, 15.0, 20.0 },
                                      { 1.0, 1.0, 1.0, 1.0 },
                                      { "A", "B" });
        const auto tiny_solution = solve_least_squares_svd(tiny, false);
        CHECK(std::fabs(tiny_solution.updates[0] - 5.0) < 1e-12);
        CHECK(std::fabs(tiny_solution.updates[1]) < 1e-15);
        CHECK(tiny_solution.chi_squared < 1e-20);
    }

    testkit::section("solve_least_squares dispatch");
    {
        const auto dispatched = solve_least_squares(design3, false, SolverKind::Svd);
        const auto direct = solve_least_squares_svd(design3, false);
        CHECK(dispatched.updates[0] == direct.updates[0]);
        const auto dispatched_qr = solve_least_squares(design3, false, SolverKind::Qr);
        CHECK(std::fabs(dispatched_qr.updates[0] - solution3.updates[0]) < 1e-15);
    }

    testkit::section("write_fit_diagnostic_files (-writeres formats)");
#ifndef _WIN32
    {
        // Build a design with one constraint row: columns ZERO, F0, F1.
        std::vector<std::vector<double>> cols = {
            { 1.0, 1.0, 1.0, 1.0 },
            { 10.0, 20.0, 30.0, 40.0 },
            { 0.5, -1.0, 2.0, 0.25 },
        };
        const std::vector<double> y = { 1.2, 1.9, 2.7, 4.4 };
        DesignMatrix design =
            make_design(cols, y, { 1.0, 2.0, 3.0, 4.0 }, { "ZERO", "F0", "F1" });
        design.data_rows = 4;
        const double constraint_values[3] = { 1.5, -2.0, 0.0 };
        for (std::size_t j = 0; j < 3; ++j) {
            design.columns[j].values.push_back(constraint_values[j]);
        }
        design.residuals.push_back(0.25);
        design.errors.push_back(1.0);
        design.x_days.push_back(0.0);
        design.observation_indices.push_back(SIZE_MAX);

        const DesignMatrix whitened = whiten_design_diagonal(design);
        const FitSolution sol = solve_least_squares_qr(design, true);
        CHECK(sol.covariance.size() == 9);

        char tmpl[] = "/tmp/pham_wr_XXXXXX";
        const char* dir = mkdtemp(tmpl);
        CHECK(dir != nullptr);
        const std::string old_cwd = [] {
            std::vector<char> buffer(4096);
            return std::string(getcwd(buffer.data(), buffer.size()));
        }();
        CHECK(chdir(dir) == 0);
        write_fit_diagnostic_files(design, whitened, sol, true);

        auto read_all = [](const char* path) {
            std::ifstream in(path);
            std::ostringstream out;
            out << in.rdbuf();
            return out.str();
        };
        // param.labels: ZERO, F0 (param_f 0), F1 (param_f 1).
        CHECK(read_all("param.labels") == "0 param_ZERO 0\n1 param_f 0\n2 param_f 1\n");

        // prefit.res: `i raw white` with white = raw / error.
        {
            std::istringstream in(read_all("prefit.res"));
            for (std::size_t i = 0; i < 4; ++i) {
                std::size_t idx = 99;
                double raw = 0, white = 0;
                CHECK(static_cast<bool>(in >> idx >> raw >> white));
                CHECK(idx == i);
                CHECK(raw == design.residuals[i]);
                CHECK(std::fabs(white - design.residuals[i] / design.errors[i]) < 1e-15);
            }
        }
        // design.matrix: 4 data rows x 3 columns, blank line after each row.
        {
            std::istringstream in(read_all("design.matrix"));
            std::string line;
            for (std::size_t i = 0; i < 4; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    std::getline(in, line);
                    std::istringstream cell(line);
                    std::size_t ii = 0, jj = 0;
                    double raw = 0, white = 0;
                    CHECK(static_cast<bool>(cell >> ii >> jj >> raw >> white));
                    CHECK(ii == i && jj == j);
                    const double raw_expected = design.columns[j].values[i];
                    const double white_expected = whitened.columns[j].values[i];
                    CHECK(std::fabs(raw - raw_expected)
                          <= 1e-5 * std::fabs(raw_expected) + 1e-12);
                    CHECK(std::fabs(white - white_expected)
                          <= 1e-5 * std::fabs(white_expected) + 1e-12);
                }
                CHECK(std::getline(in, line));
                CHECK(line.empty());
            }
        }
        // constraints.matrix: one row with the raw constraint coefficients.
        {
            std::istringstream in(read_all("constraints.matrix"));
            std::string line;
            for (std::size_t j = 0; j < 3; ++j) {
                std::getline(in, line);
                std::istringstream cell(line);
                std::size_t ic = 9, jj = 9;
                double value = 0;
                CHECK(static_cast<bool>(cell >> ic >> jj >> value));
                CHECK(ic == 0 && jj == j);
                CHECK(value == constraint_values[j]);
            }
            CHECK(std::getline(in, line) && line.empty());
        }
        // postfit.res: residual - design * outP (raw and whitened).
        {
            std::istringstream in(read_all("postfit.res"));
            for (std::size_t i = 0; i < 4; ++i) {
                std::size_t idx = 99;
                double raw = 0, white = 0;
                CHECK(static_cast<bool>(in >> idx >> raw >> white));
                double sum = 0, sum_w = 0;
                for (std::size_t j = 0; j < 3; ++j) {
                    sum += design.columns[j].values[i] * sol.updates[j];
                    sum_w += whitened.columns[j].values[i] * sol.updates[j];
                }
                const double raw_expected = design.residuals[i] - sum;
                const double white_expected = whitened.residuals[i] - sum_w;
                CHECK(std::fabs(raw - raw_expected)
                      <= 1e-5 * std::fabs(raw_expected) + 1e-12);
                CHECK(std::fabs(white - white_expected)
                      <= 1e-5 * std::fabs(white_expected) + 1e-12);
            }
        }
        // param.vals: one %g value per solved update.
        {
            std::ifstream in("param.vals");
            for (std::size_t j = 0; j < 3; ++j) {
                double value = 0;
                CHECK(static_cast<bool>(in >> value));
                CHECK(std::fabs(value - sol.updates[j])
                      <= 1e-5 * std::fabs(sol.updates[j]) + 1e-300);
            }
        }
        // cov.matrix: unscaled covariance; uncertainties carry the rescale.
        {
            std::ifstream in("cov.matrix");
            std::vector<std::vector<double>> cov(3, std::vector<double>(3));
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    CHECK(static_cast<bool>(in >> cov[i][j]));
                }
            }
            const double chisq = sol.chi_squared;
            const double rescale = std::sqrt(chisq / static_cast<double>(5 - 3));
            for (std::size_t j = 0; j < 3; ++j) {
                const double expected = std::sqrt(std::fabs(cov[j][j])) * rescale;
                CHECK(std::fabs(expected - sol.uncertainties[j])
                      <= 1e-5 * std::fabs(sol.uncertainties[j]) + 1e-12);
            }
        }
        // adesign.matrix / awhite.res: whitened data rows followed by the
        // raw constraint row (TKfit's augmented QR system).
        {
            std::istringstream in(read_all("adesign.matrix"));
            std::string line;
            for (std::size_t i = 0; i < 5; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    std::getline(in, line);
                    std::istringstream cell(line);
                    std::size_t ii = 99, jj = 99;
                    double value = 0;
                    CHECK(static_cast<bool>(cell >> ii >> jj >> value));
                    CHECK(ii == i && jj == j);
                    const double expected = i < 4 ? whitened.columns[j].values[i]
                                                  : design.columns[j].values[i];
                    CHECK(std::fabs(value - expected)
                          <= 1e-5 * std::fabs(expected) + 1e-12);
                }
                CHECK(std::getline(in, line));
                CHECK(line.empty());
            }
        }
        {
            std::istringstream in(read_all("awhite.res"));
            std::string line;
            for (std::size_t i = 0; i < 5; ++i) {
                std::getline(in, line);
                std::istringstream cell(line);
                std::size_t ii = 99;
                double value = 0;
                CHECK(static_cast<bool>(cell >> ii >> value));
                CHECK(ii == i);
                const double expected =
                    i < 4 ? whitened.residuals[i] : design.residuals[i];
                CHECK(std::fabs(value - expected) <= 1e-5 * std::fabs(expected) + 1e-12);
            }
        }
        // cvm.matrix (-debug): normalized covariance lower triangle.
        {
            std::istringstream in(read_all("cvm.matrix"));
            std::string line;
            for (std::size_t i = 0; i < 3; ++i) {
                CHECK(std::getline(in, line));
                std::istringstream row(line);
                for (std::size_t j = 0; j <= i; ++j) {
                    double value = 0;
                    CHECK(static_cast<bool>(row >> value));
                    const double expected = sol.covariance[i * 3 + j]
                                            / std::sqrt(sol.covariance[i * 3 + i]
                                                        * sol.covariance[j * 3 + j]);
                    CHECK(std::fabs(value - expected) <= 1e-7);
                }
            }
        }
        CHECK(chdir(old_cwd.c_str()) == 0);
    }
#endif

    return testkit::report("fit_qr");
}
