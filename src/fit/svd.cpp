// Singular value decomposition least-squares solver — faithful port of the
// Golub-Reinsch SVD chain used for the `-svdfit` path:
//   bidiagonalisation (Householder reflections, EISPACK-style)
//   QR iteration on the bidiagonal form (Golub & Reinsch 1970)
//   singular-value cutoff at 1e-27 * wmax, back-substitution
//   x = V diag(1/w) U^T b, covariance V diag(1/w^2) V^T
//
// All work runs in long double, as in the original. On a rank-deficient
// system the cutoff zeroes the null-space directions and the solution is
// the minimum-norm one (unlike QR, which drops the direction from the
// update instead).

#include "phametron/fit/fitter.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace phametron {

namespace {

using Matrix = std::vector<std::vector<long_double>>;

constexpr long_double kSvdTolerance = 1.0e-27L; // T2_SVD_TOL

long_double sign_of(long_double magnitude, long_double reference)
{
    return reference >= 0.0L ? std::fabs(magnitude) : -std::fabs(magnitude);
}

long_double pythag(long_double a, long_double b)
{
    // Numerical Recipes pythag: overflow-safe hypot computed in long double.
    const long_double abs_a = std::fabs(a);
    const long_double abs_b = std::fabs(b);
    if (abs_a > abs_b) {
        return abs_a * std::sqrt(1.0L + (abs_b / abs_a) * (abs_b / abs_a));
    }
    if (abs_b == 0.0L) {
        return 0.0L;
    }
    return abs_b * std::sqrt(1.0L + (abs_a / abs_b) * (abs_a / abs_b));
}

/// Bidiagonalisation by Householder reflections (Golub & Reinsch).
/// On return: `a` holds the left singular vectors U (ndata x nfit), `v`
/// holds the right singular vectors V^T (nfit x nfit), `w` the singular
/// values, `rv1` the superdiagonal, and `anorm` the largest entry.
void bidiagonalise(Matrix& a,
                   Matrix& v,
                   std::vector<long_double>& w,
                   std::vector<long_double>& rv1,
                   long_double& anorm,
                   int ndata,
                   int nfit)
{
    long_double g = 0.0L;
    long_double scale = 0.0L;
    long_double an = 0.0L;

    for (int i = 0; i < nfit; ++i) {
        int l = i + 1;
        rv1[static_cast<std::size_t>(i)] = scale * g;
        g = 0.0L;
        long_double s = 0.0L;
        scale = 0.0L;
        if (i <= ndata) {
            for (int k = i; k < ndata; ++k) {
                scale += std::fabs(
                    a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]);
            }
            if (scale != 0.0L) {
                for (int k = i; k < ndata; ++k) {
                    a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] /= scale;
                    s += a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                         * a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
                long_double f =
                    a[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
                g = -sign_of(std::sqrt(s), f);
                long_double h = f * g - s;
                a[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = f - g;
                for (int j = l; j < nfit; ++j) {
                    s = 0.0L;
                    for (int k = i; k < ndata; ++k) {
                        s +=
                            a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                            * a[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                    }
                    f = s / h;
                    for (int k = i; k < ndata; ++k) {
                        a[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                            f
                            * a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                    }
                }
                for (int k = i; k < ndata; ++k) {
                    a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] *= scale;
                }
            }
        }

        w[static_cast<std::size_t>(i)] = scale * g;
        g = 0.0L;
        s = 0.0L;
        scale = 0.0L;
        // TEMPO2's guard is `i != nfit`, always true inside this loop.
        if (i <= ndata) {
            for (int k = l; k < nfit; ++k) {
                scale += std::fabs(
                    a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]);
            }
            if (scale != 0.0L) {
                for (int k = l; k < nfit; ++k) {
                    a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] /= scale;
                    s += a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                         * a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                }
                const long_double f =
                    a[static_cast<std::size_t>(i)][static_cast<std::size_t>(l)];
                g = -sign_of(std::sqrt(s), f);
                const long_double h = f * g - s;
                a[static_cast<std::size_t>(i)][static_cast<std::size_t>(l)] = f - g;
                for (int k = l; k < nfit; ++k) {
                    rv1[static_cast<std::size_t>(k)] =
                        a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] / h;
                }
                for (int j = l; j < ndata; ++j) {
                    s = 0.0L;
                    for (int k = l; k < nfit; ++k) {
                        s +=
                            a[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)]
                            * a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                    }
                    for (int k = l; k < nfit; ++k) {
                        a[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] +=
                            s * rv1[static_cast<std::size_t>(k)];
                    }
                }
                for (int k = l; k < nfit; ++k) {
                    a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] *= scale;
                }
            }
        }
        an = std::max(an,
                      std::fabs(w[static_cast<std::size_t>(i)])
                          + std::fabs(rv1[static_cast<std::size_t>(i)]));
    }

    // Accumulation of right-hand transformations.
    for (int i = nfit - 1; i >= 0; --i) {
        if (i < nfit - 1) {
            if (g != 0.0L) {
                for (int j = i + 1; j < nfit; ++j) {
                    v[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                        (a[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]
                         / a[static_cast<std::size_t>(i)]
                            [static_cast<std::size_t>(i + 1)])
                        / g;
                }
                for (int j = i + 1; j < nfit; ++j) {
                    long_double s = 0.0L;
                    for (int k = i + 1; k < nfit; ++k) {
                        s +=
                            a[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                            * v[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                    }
                    for (int k = i + 1; k < nfit; ++k) {
                        v[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                            s
                            * v[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                    }
                }
            }
            for (int j = i + 1; j < nfit; ++j) {
                v[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 0.0L;
                v[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = 0.0L;
            }
        }
        v[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = 1.0L;
        g = rv1[static_cast<std::size_t>(i)];
    }

    // Accumulation of left-hand transformations.
    for (int i = std::min(ndata, nfit) - 1; i >= 0; --i) {
        const int l = i + 1;
        g = w[static_cast<std::size_t>(i)];
        for (int j = l; j < nfit; ++j) {
            a[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 0.0L;
        }
        if (g != 0.0L) {
            g = 1.0L / g;
            for (int j = l; j < nfit; ++j) {
                long_double s = 0.0L;
                for (int k = l; k < ndata; ++k) {
                    s += a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                         * a[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                }
                const long_double f =
                    (s / a[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)]) * g;
                for (int k = i; k < ndata; ++k) {
                    a[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                        f * a[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
            }
            for (int j = i; j < ndata; ++j) {
                a[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] *= g;
            }
        } else {
            for (int j = i; j < ndata; ++j) {
                a[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = 0.0L;
            }
        }
        a[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] += 1.0L;
    }

    anorm = an;
}

/// Diagonalise the bidiagonal form with Givens and Householder rotations
/// (Golub & Reinsch QR iteration, max 40 sweeps per singular value).
void diagonalise(Matrix& a,
                 Matrix& v,
                 std::vector<long_double>& w,
                 std::vector<long_double>& rv1,
                 long_double anorm,
                 int ndata,
                 int nfit)
{
    constexpr int kMaxSweeps = 40;
    for (int k = nfit - 1; k >= 0; --k) {
        int l = 0;
        int nm = 0;
        int iter = 0;
        for (iter = 1; iter <= kMaxSweeps; ++iter) {
            // Test for splitting: rv1[l] = 0 (position 2) or w[k-1] = 0 (1).
            int pos = 0;
            for (l = k; l >= 0; --l) {
                nm = l - 1;
                if (std::fabs(rv1[static_cast<std::size_t>(l)]) + anorm == anorm) {
                    pos = 2;
                    break;
                }
                if (std::fabs(w[static_cast<std::size_t>(nm)]) + anorm == anorm) {
                    pos = 1;
                    break;
                }
            }
            if (pos != 2) {
                long_double c = 0.0L;
                long_double s = 1.0L;
                for (int i = l; i <= k; ++i) {
                    long_double f = s * rv1[static_cast<std::size_t>(i)];
                    rv1[static_cast<std::size_t>(i)] =
                        c * rv1[static_cast<std::size_t>(i)];
                    if (std::fabs(f) + anorm == anorm) {
                        break;
                    }
                    long_double g = w[static_cast<std::size_t>(i)];
                    long_double h = pythag(f, g);
                    w[static_cast<std::size_t>(i)] = h;
                    h = 1.0L / h;
                    c = g * h;
                    s = -(f * h);
                    for (int j = 0; j < ndata; ++j) {
                        const long_double y =
                            a[static_cast<std::size_t>(j)][static_cast<std::size_t>(nm)];
                        const long_double z =
                            a[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
                        a[static_cast<std::size_t>(j)][static_cast<std::size_t>(nm)] =
                            y * c + z * s;
                        a[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                            -(y * s) + z * c;
                    }
                }
            }
            long_double z = w[static_cast<std::size_t>(k)];
            if (l == k) {
                if (z < 0.0L) {
                    w[static_cast<std::size_t>(k)] = -z;
                    for (int j = 0; j < nfit; ++j) {
                        v[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] =
                            -v[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)];
                    }
                }
                break;
            }
            if (iter == 30) {
                PHAMETRON_THROW(ConvergenceError,
                                "SVD: no convergence after 30 iterations "
                                "(singular value {})",
                                k);
            }
            long_double x = w[static_cast<std::size_t>(l)];
            nm = k - 1;
            long_double y = w[static_cast<std::size_t>(nm)];
            long_double g = rv1[static_cast<std::size_t>(nm)];
            long_double h = rv1[static_cast<std::size_t>(k)];
            long_double f = ((y - z) * (y + z) + (g - h) * (g + h)) / (2.0L * h * y);
            g = pythag(f, 1.0L);
            f = ((x - z) * (x + z) + h * ((y / (f + sign_of(g, f))) - h)) / x;
            long_double c = 1.0L;
            long_double s = 1.0L;
            for (int j = l; j <= nm; ++j) {
                const int i = j + 1;
                g = rv1[static_cast<std::size_t>(i)];
                y = w[static_cast<std::size_t>(i)];
                h = s * g;
                g = c * g;
                z = pythag(f, h);
                rv1[static_cast<std::size_t>(j)] = z;
                c = f / z;
                s = h / z;
                f = x * c + g * s;
                g = -(x * s) + g * c;
                h = y * s;
                y = y * c;
                for (int jj = 0; jj < nfit; ++jj) {
                    const long_double vx =
                        v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)];
                    const long_double vz =
                        v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)];
                    v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)] =
                        vx * c + vz * s;
                    v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)] =
                        -(vx * s) + vz * c;
                }
                z = pythag(f, h);
                w[static_cast<std::size_t>(j)] = z;
                if (z != 0.0L) {
                    z = 1.0L / z;
                    c = f * z;
                    s = h * z;
                }
                f = c * g + s * y;
                x = -(s * g) + c * y;
                for (int jj = 0; jj < ndata; ++jj) {
                    const long_double ay =
                        a[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)];
                    const long_double az =
                        a[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)];
                    a[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)] =
                        ay * c + az * s;
                    a[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)] =
                        -(ay * s) + az * c;
                }
            }
            rv1[static_cast<std::size_t>(l)] = 0.0L;
            rv1[static_cast<std::size_t>(k)] = f;
            w[static_cast<std::size_t>(k)] = x;
        }
    }
}

} // namespace

FitSolution solve_least_squares_svd(const DesignMatrix& design, bool rescale_by_chisq)
{
    const int ndata = static_cast<int>(design.residuals.size());
    const int nparams = static_cast<int>(design.columns.size());
    if (ndata < nparams) {
        PHAMETRON_THROW(ConvergenceError,
                        "underdetermined fit: {} data points vs {} parameters",
                        ndata,
                        nparams);
    }

    // Whitened design matrix A and data vector b (both long double).
    Matrix a(static_cast<std::size_t>(ndata),
             std::vector<long_double>(static_cast<std::size_t>(nparams)));
    std::vector<long_double> b(static_cast<std::size_t>(ndata));
    for (int i = 0; i < ndata; ++i) {
        const long_double error_i = design.errors[static_cast<std::size_t>(i)];
        b[static_cast<std::size_t>(i)] =
            design.residuals[static_cast<std::size_t>(i)] / error_i;
        for (int j = 0; j < nparams; ++j) {
            a[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                design.columns[static_cast<std::size_t>(j)]
                    .values[static_cast<std::size_t>(i)]
                / error_i;
        }
    }

    Matrix v(static_cast<std::size_t>(nparams),
             std::vector<long_double>(static_cast<std::size_t>(nparams), 0.0L));
    std::vector<long_double> w(static_cast<std::size_t>(nparams), 0.0L);
    std::vector<long_double> rv1(static_cast<std::size_t>(nparams), 0.0L);
    long_double anorm = 0.0L;
    bidiagonalise(a, v, w, rv1, anorm, ndata, nparams);
    diagonalise(a, v, w, rv1, anorm, ndata, nparams);

    // Singular-value cutoff (T2_SVD_TOL * wmax).
    long_double wmax = 0.0L;
    for (const long_double value : w) {
        wmax = std::max(wmax, std::fabs(value));
    }
    for (long_double& value : w) {
        if (value < kSvdTolerance * wmax) {
            value = 0.0L;
        }
    }

    FitSolution solution;
    solution.ndata = static_cast<unsigned int>(ndata);
    solution.nparams = static_cast<unsigned int>(nparams);
    solution.updates.assign(static_cast<std::size_t>(nparams), 0.0);
    solution.uncertainties.assign(static_cast<std::size_t>(nparams), 0.0);

    // x = V diag(1/w) (U^T b); zero w entries contribute nothing.
    std::vector<long_double> uTb(static_cast<std::size_t>(nparams), 0.0L);
    for (int i = 0; i < nparams; ++i) {
        if (w[static_cast<std::size_t>(i)] == 0.0L) {
            continue;
        }
        long_double sum = 0.0L;
        for (int j = 0; j < ndata; ++j) {
            sum += a[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)]
                   * b[static_cast<std::size_t>(j)];
        }
        uTb[static_cast<std::size_t>(i)] = sum / w[static_cast<std::size_t>(i)];
    }
    for (int i = 0; i < nparams; ++i) {
        long_double value = 0.0L;
        for (int j = 0; j < nparams; ++j) {
            value += v[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]
                     * uTb[static_cast<std::size_t>(j)];
        }
        solution.updates[static_cast<std::size_t>(i)] = static_cast<double>(value);
    }

    // Post-fit chi-squared: ||W y - W D x||^2 over the fitted rows, using
    // the unmodified design matrix (`a` now holds U, not the input).
    long_double chi_squared = 0.0L;
    for (int i = 0; i < ndata; ++i) {
        const long_double error_i = design.errors[static_cast<std::size_t>(i)];
        const long_double y_i = design.residuals[static_cast<std::size_t>(i)] / error_i;
        long_double model = 0.0L;
        for (int j = 0; j < nparams; ++j) {
            model += design.columns[static_cast<std::size_t>(j)]
                         .values[static_cast<std::size_t>(i)]
                     / error_i * solution.updates[static_cast<std::size_t>(j)];
        }
        const long_double residual = y_i - model;
        chi_squared += residual * residual;
    }
    solution.chi_squared = static_cast<double>(chi_squared);

    // Covariance = V diag(1/w^2) V^T; errors = sqrt(diagonal), rescaled by
    // sqrt(reduced chi-squared) when requested.
    const long_double rescale =
        (rescale_by_chisq && ndata > nparams)
            ? std::sqrt(chi_squared / static_cast<long_double>(ndata - nparams))
            : 1.0L;
    for (int i = 0; i < nparams; ++i) {
        long_double diagonal = 0.0L;
        for (int k = 0; k < nparams; ++k) {
            if (w[static_cast<std::size_t>(k)] == 0.0L) {
                continue;
            }
            const long_double weight =
                1.0L / (w[static_cast<std::size_t>(k)] * w[static_cast<std::size_t>(k)]);
            const long_double vi =
                v[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
            diagonal += vi * vi * weight;
        }
        solution.uncertainties[static_cast<std::size_t>(i)] =
            static_cast<double>(std::sqrt(std::fabs(diagonal)) * rescale);
    }
    return solution;
}

FitSolution
solve_least_squares(const DesignMatrix& design, bool rescale_by_chisq, SolverKind kind)
{
    switch (kind) {
    case SolverKind::Svd:
        return solve_least_squares_svd(design, rescale_by_chisq);
    case SolverKind::Qr:
        return solve_least_squares_qr(design, rescale_by_chisq);
    }
    return solve_least_squares_qr(design, rescale_by_chisq);
}

} // namespace phametron
