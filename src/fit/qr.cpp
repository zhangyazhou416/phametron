// Householder QR least squares — the M4 solver.
//
// Solves min ||W(D u - y)|| by QR-factorising the whitened design matrix
// (W D = Q R) and back-substituting R u = Q^T (W y). The covariance matrix
// is (R^T R)^-1 = R^-1 (R^-1)^T, rescaled by the reduced chi-squared when
// TEMPO2's fitMode requests it.
//
// Why QR and not normal equations: the TEMPO2 column scalings leave a
// condition number around 1e7 for typical spin+binary fits; normal
// equations square that (1e14) and lose the digits the golden comparison
// needs. QR keeps the condition number linear.
//
// This is the numerical workhorse TEMPO2 replaces with its own SVD
// (TKsvd.C); for well-conditioned column scalings both agree to double
// rounding (docs/DEVIATIONS.md notes on the fit comparisons).

#include "phametron/fit/fitter.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

/// Solve the triangular system R x = b (upper triangular, diagonal diag).
std::vector<long_double> back_substitute(const std::vector<std::vector<long_double>>& r,
                                         const std::vector<long_double>& diag,
                                         const std::vector<long_double>& b)
{
    const std::size_t n = diag.size();
    std::vector<long_double> x(n, 0.0);
    for (std::size_t i = n; i-- > 0;) {
        if (diag[i] == 0.0) {
            x[i] = 0.0;
            continue;
        }
        double value = b[i];
        for (std::size_t j = i + 1; j < n; ++j) {
            value -= r[i][j] * x[j];
        }
        x[i] = value / diag[i];
    }
    return x;
}

/// Solve the triangular system R^T x = b (lower triangular in the same
/// storage).
std::vector<long_double>
forward_substitute_transposed(const std::vector<std::vector<long_double>>& r,
                              const std::vector<long_double>& diag,
                              const std::vector<long_double>& b)
{
    const std::size_t n = diag.size();
    std::vector<long_double> x(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        if (diag[i] == 0.0) {
            x[i] = 0.0;
            continue;
        }
        double value = b[i];
        for (std::size_t j = 0; j < i; ++j) {
            value -= r[j][i] * x[j]; // R^T[i][j] = R[j][i]
        }
        x[i] = value / diag[i];
    }
    return x;
}

} // namespace

FitSolution solve_least_squares_qr(const DesignMatrix& design, bool rescale_by_chisq)
{
    // Augmented row count: TOA rows (whitened) + constraint rows (raw).
    const std::size_t nrows = design.residuals.size();
    const std::size_t ndata = design.data_row_count();
    // The Householder factorisation spans EVERY row — data rows and
    // constraint rows alike (the augmented least-squares system of TKfit).
    // `ndata` bounds only the whitening and the post-fit chi-squared.
    const std::size_t nparams = design.columns.size();
    if (nrows < nparams) {
        PHAMETRON_THROW(ConvergenceError,
                        "underdetermined fit: {} data points vs {} parameters",
                        nrows,
                        nparams);
    }

    // Whitened copies: y/e and row/e for the TOA rows (TEMPO2's
    // diagonal-cholesky whitening path — cholesky_L[0][i] == toaErr in that
    // branch); constraint rows pass through unwhitened (TKfit appends them
    // after whitening). The factorisation runs in long double: TEMPO2's own
    // SVD path (double) carries a ~1e-11 relative uncertainty from the
    // column-conditioned system, and the golden comparison needs the QR
    // solve not to add more.
    std::vector<std::vector<long_double>> r(nrows, std::vector<long_double>(nparams));
    std::vector<long_double> rhs(nrows);
    for (std::size_t i = 0; i < ndata; ++i) {
        const long_double error_i = design.errors[i];
        rhs[i] = design.residuals[i] / error_i;
        for (std::size_t j = 0; j < nparams; ++j) {
            r[i][j] = design.columns[j].values[i] / error_i;
        }
    }
    for (std::size_t i = ndata; i < nrows; ++i) { // constraint rows: raw
        rhs[i] = design.residuals[i];
        for (std::size_t j = 0; j < nparams; ++j) {
            r[i][j] = design.columns[j].values[i];
        }
    }

    // Householder QR in place with the v[k] = 1 convention: after column
    // k's reflection, r[k][k] holds R[k][k] (the diagonal), r[i][k] for
    // i > k holds v_hat[i] (the reflector tail with v_hat[k] implicit), and
    // reflector_norm2[k] = v_hat^T v_hat.
    //
    // The reflection H = I - beta v v^T with v = col - alpha e_k has
    // beta = 2/(v^T v); dividing v by v[k] gives H = I - beta' v_hat v_hat^T
    // with beta' = 2/(v_hat^T v_hat) and (v_hat . x) directly usable.
    std::vector<long_double> diag(nparams, 0.0);
    std::vector<long_double> reflector_norm2(nparams, 0.0);
    for (std::size_t k = 0; k < nparams; ++k) {
        double column_norm2 = 0;
        for (std::size_t i = k; i < nrows; ++i) {
            column_norm2 += r[i][k] * r[i][k];
        }
        if (column_norm2 == 0.0) {
            // Rank deficiency: TEMPO2's SVD zeroes this direction; we zero
            // the update and its uncertainty instead.
            diag[k] = 0.0;
            reflector_norm2[k] = 0.0;
            continue;
        }
        // Sign chosen to avoid cancellation: alpha = -sign(r[k][k]) * ||col||.
        const double alpha =
            (r[k][k] > 0) ? -std::sqrt(column_norm2) : std::sqrt(column_norm2);
        diag[k] = alpha;
        const double v0 = r[k][k] - alpha; // v[k] = col[k] - alpha
        r[k][k] = 1.0;                     // v_hat[k] = 1 (implicit in use)
        reflector_norm2[k] = 1.0;
        for (std::size_t i = k + 1; i < nrows; ++i) {
            r[i][k] /= v0; // v_hat[i] = col[i] / v[k]
            reflector_norm2[k] += r[i][k] * r[i][k];
        }
        const double beta = 2.0 / reflector_norm2[k];

        // Apply H = I - beta v_hat v_hat^T to the trailing columns and rhs.
        for (std::size_t j = k + 1; j < nparams; ++j) {
            double dot = r[k][j]; // v_hat[k] = 1
            for (std::size_t i = k + 1; i < nrows; ++i) {
                dot += r[i][j] * r[i][k];
            }
            const double factor = beta * dot;
            r[k][j] -= factor;
            for (std::size_t i = k + 1; i < nrows; ++i) {
                r[i][j] -= factor * r[i][k];
            }
        }
        double rhs_dot = rhs[k];
        for (std::size_t i = k + 1; i < nrows; ++i) {
            rhs_dot += rhs[i] * r[i][k];
        }
        const double rhs_factor = beta * rhs_dot;
        rhs[k] -= rhs_factor;
        for (std::size_t i = k + 1; i < nrows; ++i) {
            rhs[i] -= rhs_factor * r[i][k];
        }
    }

    // R u = Q^T (W y): the transformed rhs[k] entries are Q^T (W y).
    FitSolution solution;
    solution.ndata = static_cast<unsigned int>(nrows);
    solution.nparams = static_cast<unsigned int>(nparams);
    solution.updates.assign(nparams, 0.0);
    solution.uncertainties.assign(nparams, 0.0);
    {
        const std::vector<long_double> rhs_head(rhs.begin(), rhs.begin() + nparams);
        const std::vector<long_double> updates_ld = back_substitute(r, diag, rhs_head);
        solution.updates.assign(nparams, 0.0);
        for (std::size_t j = 0; j < nparams; ++j) {
            solution.updates[j] = static_cast<double>(updates_ld[j]);
        }
    }

    // Post-fit chi-squared: ||W y - W D x||^2 over the TOA rows only
    // (TKfit sums j < ndata; constraint rows do not contribute).
    long_double chi_squared = 0;
    for (std::size_t i = 0; i < ndata; ++i) {
        const long_double error_i = design.errors[i];
        long_double model = 0;
        for (std::size_t j = 0; j < nparams; ++j) {
            model += design.columns[j].values[i] / error_i * solution.updates[j];
        }
        const long_double residual = design.residuals[i] / error_i - model;
        chi_squared += residual * residual;
    }
    solution.chi_squared = static_cast<double>(chi_squared);

    // Covariance = (R^T R)^-1; uncertainties = sqrt(diagonal), rescaled by
    // sqrt(reduced chi-squared) when TEMPO2's fitMode asks for it. The
    // diagonal of R^-1 (R^-1)^T: solve R^T z = e_j, then R c = z.
    // Degrees of freedom include the constraint rows (TKfit:
    // chisq/(ndata+nconstraints-nparams)).
    const long_double rescale =
        (rescale_by_chisq && nrows > nparams)
            ? std::sqrt(chi_squared / static_cast<long_double>(nrows - nparams))
            : 1.0L;
    bool full_rank = true;
    for (std::size_t j = 0; j < nparams; ++j) {
        full_rank = full_rank && diag[j] != 0.0;
    }
    if (full_rank) {
        // Full unscaled covariance C = R^-1 R^-T: column j of C is
        // c = R^-1 (R^-T e_j). Uncertainties are sqrt(diag(C)) * rescale.
        solution.covariance.assign(nparams * nparams, 0.0);
    }
    for (std::size_t j = 0; j < nparams; ++j) {
        if (diag[j] == 0.0) {
            solution.uncertainties[j] = 0.0;
            continue;
        }
        std::vector<long_double> e_j(nparams, 0.0);
        e_j[j] = 1.0;
        const std::vector<long_double> z = forward_substitute_transposed(r, diag, e_j);
        const std::vector<long_double> c = back_substitute(r, diag, z);
        if (full_rank) {
            for (std::size_t k = 0; k < nparams; ++k) {
                solution.covariance[k * nparams + j] = static_cast<double>(c[k]);
            }
        }
        solution.uncertainties[j] =
            static_cast<double>(std::sqrt(std::fabs(c[j])) * rescale);
    }
    return solution;
}

} // namespace phametron
