// Singular value decomposition least-squares solver — faithful port of the
// Golub-Reinsch SVD chain used for the `-svdfit` path:
//   bidiagonalisation (Householder reflections, EISPACK-style)
//   QR iteration on the bidiagonal form (Golub & Reinsch 1970)
//   singular-value cutoff at 1e-27 * max, back-substitution
//   x = V diag(1/w) U^T b, covariance V diag(1/w^2) V^T
//
// All work runs in long double, as in the original. On a rank-deficient
// system the cutoff zeroes the null-space directions and the solution is
// the minimum-norm one (unlike QR, which drops the direction from the
// update instead).
//
// The two algorithm functions are a rename-only port of the reference
// implementation: every operation and its order is the reference's (the
// bit-exact golden comparisons depend on it); only the names and comments
// differ. Original variable mapping: a->u, v->v, w->values, rv1->superdiag,
// anorm->frobenius/norm_scale, ndata->row_count, nfit/nparams->column_count.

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
    // The reference's TKsign_d is prototyped `double TKsign_d(double,
    // double)`, so the long-double arguments are truncated to double at the
    // call. This is observable for very ill-conditioned systems (the
    // DMMODEL_PX fit); keep the truncation.
    const double mag = static_cast<double>(magnitude);
    const double ref = static_cast<double>(reference);
    const double result = ref >= 0.0 ? std::fabs(mag) : -std::fabs(mag);
    return static_cast<long_double>(result);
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

/// Negligible-value test used throughout the QR iteration: adding the value
/// to the matrix norm leaves the norm unchanged, i.e. the value is below
/// the working precision of the current scale. (The reference implementation
/// spells this `fabs(x) + anorm == anorm`.)
bool negligible(long_double value, long_double norm_scale)
{
    return std::fabs(value) + norm_scale == norm_scale;
}

/// Stage 1 — bidiagonalisation by Householder reflections
/// (Golub & Reinsch 1970; the reference implementation's TKsvd.C loop).
///
/// Input:  u         = the whitened design matrix (row_count x column_count)
/// Output: u         = the left singular vectors U (overwritten in place)
///         v         = the right singular vectors V (accumulated below)
///         values    = the diagonal of the bidiagonal form (singular values)
///         superdiag = the superdiagonal of the bidiagonal form
///         frobenius = the scale max(|values[i]|+|superdiag[i]|), later used
///                     as the "negligible" yardstick of the QR iteration
///
/// Each column i gets two reflections: a LEFT one annihilating the entries
/// below the diagonal (folding into u), a RIGHT one annihilating the entries
/// right of the superdiagonal (folding into u and `superdiag`). The scalars
/// `shift` and `column_norm` carry across iterations exactly as in the
/// reference implementation — `superdiag[i]` is written from the PREVIOUS
/// column's right reflection at the top of the loop.
void bidiagonalise(Matrix& u,
                   Matrix& v,
                   std::vector<long_double>& values,
                   std::vector<long_double>& superdiag,
                   long_double& frobenius,
                   int row_count,
                   int column_count)
{
    long_double shift = 0.0L;       // carried: last reflection's shift
    long_double column_norm = 0.0L; // carried: last reflection's scale
    long_double norm = 0.0L;        // running max of |values|+|superdiag|

    for (int i = 0; i < column_count; ++i) {
        const int next = i + 1;
        superdiag[static_cast<std::size_t>(i)] = column_norm * shift;

        // ---- LEFT reflection: zero u[next..][i] -------------------------
        shift = 0.0L;
        long_double sum_squares = 0.0L;
        column_norm = 0.0L;
        if (i <= row_count) {
            for (int k = i; k < row_count; ++k) {
                column_norm += std::fabs(
                    u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]);
            }
            if (column_norm != 0.0L) {
                for (int k = i; k < row_count; ++k) {
                    u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] /=
                        column_norm;
                    sum_squares +=
                        u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                        * u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
                long_double pivot =
                    u[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
                shift = -sign_of(std::sqrt(sum_squares), pivot);
                long_double denominator = pivot * shift - sum_squares;
                u[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] =
                    pivot - shift;
                for (int j = next; j < column_count; ++j) {
                    long_double dot = 0.0L;
                    for (int k = i; k < row_count; ++k) {
                        dot +=
                            u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                            * u[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                    }
                    pivot = dot / denominator;
                    for (int k = i; k < row_count; ++k) {
                        u[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                            pivot
                            * u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                    }
                }
                for (int k = i; k < row_count; ++k) {
                    u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] *=
                        column_norm;
                }
            }
        }
        values[static_cast<std::size_t>(i)] = column_norm * shift;

        // ---- RIGHT reflection: zero u[i][next..] ------------------------
        shift = 0.0L;
        sum_squares = 0.0L;
        column_norm = 0.0L;
        // TEMPO2's guard is `i != column_count`, always true inside this loop.
        if (i <= row_count) {
            for (int k = next; k < column_count; ++k) {
                column_norm += std::fabs(
                    u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]);
            }
            if (column_norm != 0.0L) {
                for (int k = next; k < column_count; ++k) {
                    u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] /=
                        column_norm;
                    sum_squares +=
                        u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                        * u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                }
                const long_double pivot =
                    u[static_cast<std::size_t>(i)][static_cast<std::size_t>(next)];
                shift = -sign_of(std::sqrt(sum_squares), pivot);
                const long_double denominator = pivot * shift - sum_squares;
                u[static_cast<std::size_t>(i)][static_cast<std::size_t>(next)] =
                    pivot - shift;
                for (int k = next; k < column_count; ++k) {
                    superdiag[static_cast<std::size_t>(k)] =
                        u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                        / denominator;
                }
                for (int j = next; j < row_count; ++j) {
                    long_double dot = 0.0L;
                    for (int k = next; k < column_count; ++k) {
                        dot +=
                            u[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)]
                            * u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)];
                    }
                    for (int k = next; k < column_count; ++k) {
                        u[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)] +=
                            dot * superdiag[static_cast<std::size_t>(k)];
                    }
                }
                for (int k = next; k < column_count; ++k) {
                    u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] *=
                        column_norm;
                }
            }
        }
        // Reference: `*an = TKretMax_d(*an, (fabs(w[i])+fabs(rv1[i])))`.
        // TKretMax_d takes/returns double, so the running norm is rounded to
        // double and promoted back (observable in the ill-conditioned
        // DMMODEL_PX fit). Mirror the double round-trip.
        const double candidate =
            static_cast<double>(std::fabs(values[static_cast<std::size_t>(i)])
                                + std::fabs(superdiag[static_cast<std::size_t>(i)]));
        const double current = static_cast<double>(norm);
        norm = static_cast<long_double>(current > candidate ? current : candidate);
    }
    frobenius = norm;

    // ---- Accumulate the right transformations into V --------------------
    // `shift` still holds the producer of superdiag[0] from the loop above.
    for (int i = column_count - 1; i >= 0; --i) {
        if (i < column_count - 1) {
            if (shift != 0.0L) {
                for (int j = i + 1; j < column_count; ++j) {
                    v[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                        (u[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]
                         / u[static_cast<std::size_t>(i)]
                            [static_cast<std::size_t>(i + 1)])
                        / shift;
                }
                for (int j = i + 1; j < column_count; ++j) {
                    long_double dot = 0.0L;
                    for (int k = i + 1; k < column_count; ++k) {
                        dot +=
                            u[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                            * v[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                    }
                    for (int k = i + 1; k < column_count; ++k) {
                        v[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                            dot
                            * v[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                    }
                }
            }
            for (int j = i + 1; j < column_count; ++j) {
                v[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 0.0L;
                v[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = 0.0L;
            }
        }
        v[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = 1.0L;
        shift = superdiag[static_cast<std::size_t>(i)];
    }

    // ---- Accumulate the left transformations into U ---------------------
    for (int i = std::min(row_count, column_count) - 1; i >= 0; --i) {
        const int next = i + 1;
        shift = values[static_cast<std::size_t>(i)];
        for (int j = next; j < column_count; ++j) {
            u[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = 0.0L;
        }
        if (shift != 0.0L) {
            shift = 1.0L / shift;
            for (int j = next; j < column_count; ++j) {
                long_double dot = 0.0L;
                for (int k = next; k < row_count; ++k) {
                    dot += u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)]
                           * u[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)];
                }
                const long_double scale_factor =
                    (dot / u[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)])
                    * shift;
                for (int k = i; k < row_count; ++k) {
                    u[static_cast<std::size_t>(k)][static_cast<std::size_t>(j)] +=
                        scale_factor
                        * u[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)];
                }
            }
            for (int j = i; j < row_count; ++j) {
                u[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] *= shift;
            }
        } else {
            for (int j = i; j < row_count; ++j) {
                u[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] = 0.0L;
            }
        }
        u[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] += 1.0L;
    }
}

/// Stage 2 — diagonalise the bidiagonal form by the Golub-Reinsch QR
/// iteration: Givens rotations chase the superdiagonal entries until every
/// singular value is isolated (at most 40 sweeps per value; no convergence
/// after 30 raises, as in the reference implementation).
///
/// Input:  u         = U from bidiagonalise (row_count x column_count)
///         v         = V from bidiagonalise (column_count x column_count)
///         values    = bidiagonal diagonal
///         superdiag = bidiagonal superdiagonal
///         norm_scale= the "negligible" yardstick from bidiagonalise
/// Output: values    = the singular values (sign-fixed positive)
///         u, v      = rotated so that u = U * diag(values) * v^T still holds
///
/// Per target sweep, in order:
///   1. find the split position — the first negligible entry scanning back
///      from `target` (a zero superdiagonal, or a zero diagonal),
///   2. if the split sits at a superdiagonal entry, cancel it with Givens
///      rotations on U's rows,
///   3. if the split isolates `target` itself, fix the sign and finish,
///   4. otherwise run one chasing sweep: the Golub-Reinsch shift, then
///      Givens rotations on V's columns and U's rows per intermediate index.
///
/// The shift arithmetic reuses a handful of scalars sequentially (as the
/// original does); each reuse is annotated with its role at that step.
void diagonalise(Matrix& u,
                 Matrix& v,
                 std::vector<long_double>& values,
                 std::vector<long_double>& superdiag,
                 long_double norm_scale,
                 int row_count,
                 int column_count)
{
    constexpr int kMaxSweeps = 40;
    // `target` walks the singular values from last to first.
    for (int target = column_count - 1; target >= 0; --target) {
        int split = 0;
        int prev = 0;
        int sweep = 0;
        for (sweep = 1; sweep <= kMaxSweeps; ++sweep) {
            // 1. Splitting test: scan back from `target` for the first
            //    negligible entry. The loop always evaluates the split == 0
            //    iteration (the reference relies on that final pass).
            int split_case = 0;
            for (split = target; split >= 0; --split) {
                prev = split - 1;
                if (negligible(superdiag[static_cast<std::size_t>(split)], norm_scale)) {
                    split_case = 2;
                    break;
                }
                if (negligible(values[static_cast<std::size_t>(prev)], norm_scale)) {
                    split_case = 1;
                    break;
                }
            }

            // 2. Cancel the superdiagonal above the split: Givens rotations
            //    on U's rows (columns `prev` and i); f/g/h/c/s here are the
            //    rotation's chase value, diagonal entry, hypotenuse and
            //    cos/sin respectively.
            if (split_case != 2) {
                long_double cosine = 0.0L;
                long_double sine = 1.0L;
                for (int i = split; i <= target; ++i) {
                    const long_double chase =
                        sine * superdiag[static_cast<std::size_t>(i)];
                    superdiag[static_cast<std::size_t>(i)] =
                        cosine * superdiag[static_cast<std::size_t>(i)];
                    if (negligible(chase, norm_scale)) {
                        break;
                    }
                    long_double diagonal = values[static_cast<std::size_t>(i)];
                    long_double hypotenuse = pythag(chase, diagonal);
                    values[static_cast<std::size_t>(i)] = hypotenuse;
                    hypotenuse = 1.0L / hypotenuse;
                    cosine = diagonal * hypotenuse;
                    sine = -(chase * hypotenuse);
                    for (int j = 0; j < row_count; ++j) {
                        const long_double left = u[static_cast<std::size_t>(j)]
                                                  [static_cast<std::size_t>(prev)];
                        const long_double right =
                            u[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)];
                        u[static_cast<std::size_t>(j)][static_cast<std::size_t>(prev)] =
                            left * cosine + right * sine;
                        u[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)] =
                            -(left * sine) + right * cosine;
                    }
                }
            }

            // 3. Isolated? Flip a negative singular value's sign (and V's
            //    column with it), then move to the next target.
            long_double current = values[static_cast<std::size_t>(target)];
            if (split == target) {
                if (current < 0.0L) {
                    values[static_cast<std::size_t>(target)] = -current;
                    for (int j = 0; j < column_count; ++j) {
                        v[static_cast<std::size_t>(j)][static_cast<std::size_t>(target)] =
                            -v[static_cast<std::size_t>(j)]
                              [static_cast<std::size_t>(target)];
                    }
                }
                break;
            }
            if (sweep == 30) {
                PHAMETRON_THROW(ConvergenceError,
                                "SVD: no convergence after 30 iterations "
                                "(singular value {})",
                                target);
            }

            // 4. One chasing sweep. Scalar roles at each step are annotated
            //    inline: `shift_coef` carries the Wilkinson-style shift into
            //    the sweep and each intermediate rotation's input afterwards.
            long_double first_value = values[static_cast<std::size_t>(split)];
            prev = target - 1;
            long_double prev_value = values[static_cast<std::size_t>(prev)];
            long_double prev_super = superdiag[static_cast<std::size_t>(prev)];
            long_double target_super = superdiag[static_cast<std::size_t>(target)];
            long_double shift_coef =
                ((prev_value - current) * (prev_value + current)
                 + (prev_super - target_super) * (prev_super + target_super))
                / (2.0L * target_super * prev_value);
            long_double shift_gain = pythag(shift_coef, 1.0L);
            shift_coef =
                ((first_value - current) * (first_value + current)
                 + target_super
                       * ((prev_value / (shift_coef + sign_of(shift_gain, shift_coef)))
                          - target_super))
                / first_value;
            long_double cosine = 1.0L;
            long_double sine = 1.0L;
            for (int j = split; j <= prev; ++j) {
                const int i = j + 1;
                long_double next_super = superdiag[static_cast<std::size_t>(i)];
                long_double next_value = values[static_cast<std::size_t>(i)];
                long_double h = sine * next_super;     // rotated superdiag
                long_double g = cosine * next_super;   // rotated value part
                long_double z = pythag(shift_coef, h); // new superdiag[j]
                superdiag[static_cast<std::size_t>(j)] = z;
                cosine = shift_coef / z;
                sine = h / z;
                shift_coef = first_value * cosine + g * sine;
                g = -(first_value * sine) + g * cosine;
                h = next_value * sine;
                next_value = next_value * cosine;
                for (int jj = 0; jj < column_count; ++jj) {
                    const long_double left =
                        v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)];
                    const long_double right =
                        v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)];
                    v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)] =
                        left * cosine + right * sine;
                    v[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)] =
                        -(left * sine) + right * cosine;
                }
                z = pythag(shift_coef, h); // new values[j]
                values[static_cast<std::size_t>(j)] = z;
                if (z != 0.0L) {
                    z = 1.0L / z;
                    cosine = shift_coef * z;
                    sine = h * z;
                }
                shift_coef = cosine * g + sine * next_value;
                first_value = -(sine * g) + cosine * next_value;
                for (int jj = 0; jj < row_count; ++jj) {
                    const long_double left =
                        u[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)];
                    const long_double right =
                        u[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)];
                    u[static_cast<std::size_t>(jj)][static_cast<std::size_t>(j)] =
                        left * cosine + right * sine;
                    u[static_cast<std::size_t>(jj)][static_cast<std::size_t>(i)] =
                        -(left * sine) + right * cosine;
                }
            }
            superdiag[static_cast<std::size_t>(split)] = 0.0L;
            superdiag[static_cast<std::size_t>(target)] = shift_coef;
            values[static_cast<std::size_t>(target)] = first_value;
        }
    }
}

} // namespace

FitSolution solve_least_squares_svd(const DesignMatrix& design, bool rescale_by_chisq)
{
    // Augmented row count: TOA rows (whitened) + constraint rows (raw).
    const int nrows = static_cast<int>(design.residuals.size());
    const int ndata = static_cast<int>(design.data_row_count());
    const int nparams = static_cast<int>(design.columns.size());
    if (nrows < nparams) {
        PHAMETRON_THROW(ConvergenceError,
                        "underdetermined fit: {} data points vs {} parameters",
                        nrows,
                        nparams);
    }

    // Whitened design matrix A and data vector b (both long double). Data
    // rows divide by the TOA error; constraint rows pass through unwhitened
    // (TKfit appends them after whitening).
    Matrix u(static_cast<std::size_t>(nrows),
             std::vector<long_double>(static_cast<std::size_t>(nparams)));
    std::vector<long_double> b(static_cast<std::size_t>(nrows));
    for (int i = 0; i < ndata; ++i) {
        // Reference TKfit.C whitening is double arithmetic:
        // `psr_white_y[i] = psr_y[i]/cholesky_L[0][i]` and
        // `white_designMatrix[i][j] = designMatrix[i][j]/cholesky_L[0][i]`,
        // then promoted to longdouble for the SVD. Keep the double rounding
        // (for ill-conditioned systems it is observable).
        const double error_i = design.errors[static_cast<std::size_t>(i)];
        b[static_cast<std::size_t>(i)] = static_cast<long_double>(
            design.residuals[static_cast<std::size_t>(i)] / error_i);
        for (int j = 0; j < nparams; ++j) {
            u[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                static_cast<long_double>(design.columns[static_cast<std::size_t>(j)]
                                             .values[static_cast<std::size_t>(i)]
                                         / error_i);
        }
    }
    for (int i = ndata; i < nrows; ++i) {
        b[static_cast<std::size_t>(i)] = design.residuals[static_cast<std::size_t>(i)];
        for (int j = 0; j < nparams; ++j) {
            u[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                design.columns[static_cast<std::size_t>(j)]
                    .values[static_cast<std::size_t>(i)];
        }
    }

    Matrix v_matrix(static_cast<std::size_t>(nparams),
                    std::vector<long_double>(static_cast<std::size_t>(nparams), 0.0L));
    std::vector<long_double> values(static_cast<std::size_t>(nparams), 0.0L);
    std::vector<long_double> superdiag(static_cast<std::size_t>(nparams), 0.0L);
    long_double frobenius = 0.0L;
    bidiagonalise(u, v_matrix, values, superdiag, frobenius, nrows, nparams);
    diagonalise(u, v_matrix, values, superdiag, frobenius, nrows, nparams);

    // Singular-value cutoff (T2_SVD_TOL * max).
    long_double value_max = 0.0L;
    for (const long_double value : values) {
        value_max = std::max(value_max, std::fabs(value));
    }
    for (long_double& value : values) {
        if (value < kSvdTolerance * value_max) {
            value = 0.0L;
        }
    }

    FitSolution solution;
    solution.ndata = static_cast<unsigned int>(nrows);
    solution.nparams = static_cast<unsigned int>(nparams);
    solution.updates.assign(static_cast<std::size_t>(nparams), 0.0);
    solution.uncertainties.assign(static_cast<std::size_t>(nparams), 0.0);

    // x = V diag(1/w) (U^T b); zero w entries contribute nothing.
    std::vector<long_double> uTb(static_cast<std::size_t>(nparams), 0.0L);
    for (int i = 0; i < nparams; ++i) {
        if (values[static_cast<std::size_t>(i)] == 0.0L) {
            continue;
        }
        long_double sum = 0.0L;
        for (int j = 0; j < nrows; ++j) {
            sum += u[static_cast<std::size_t>(j)][static_cast<std::size_t>(i)]
                   * b[static_cast<std::size_t>(j)];
        }
        uTb[static_cast<std::size_t>(i)] = sum / values[static_cast<std::size_t>(i)];
    }
    // The reference back-substitution writes the long-double solution back into
    // `p` and only casts to `double` at output (`outP[k]=(double)(p[k])`). The
    // post-fit chi-squared below is computed with the long-double `p`, so keep
    // a long-double copy of the solution alongside the public double vector.
    std::vector<long_double> updates_ld(static_cast<std::size_t>(nparams), 0.0L);
    for (int i = 0; i < nparams; ++i) {
        long_double value = 0.0L;
        for (int j = 0; j < nparams; ++j) {
            value += v_matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)]
                     * uTb[static_cast<std::size_t>(j)];
        }
        updates_ld[static_cast<std::size_t>(i)] = value;
        solution.updates[static_cast<std::size_t>(i)] = static_cast<double>(value);
    }

    // Post-fit chi-squared: ||W y - W D x||^2 over the TOA rows only
    // (TKfit sums j < ndata; constraint rows do not contribute), using the
    // unmodified design matrix (`u` now holds U, not the input). The
    // reference computes it from the *double-rounded* whitened values
    // (`white_data[j]`, `white_designMatrix[j][k]`) with the long-double `p`
    // and accumulates into a plain `double chisq`, so mirror both roundings.
    double chi_squared = 0.0;
    for (int i = 0; i < ndata; ++i) {
        const double error_i = design.errors[static_cast<std::size_t>(i)];
        const double y_i = design.residuals[static_cast<std::size_t>(i)] / error_i;
        long_double model = 0.0L;
        for (int j = 0; j < nparams; ++j) {
            const double white_column = design.columns[static_cast<std::size_t>(j)]
                                            .values[static_cast<std::size_t>(i)]
                                        / error_i;
            model += static_cast<long_double>(white_column)
                     * updates_ld[static_cast<std::size_t>(j)];
        }
        const long_double residual = static_cast<long_double>(y_i) - model;
        chi_squared += static_cast<double>(residual * residual);
    }
    solution.chi_squared = chi_squared;

    // Covariance = V diag(1/values^2) V^T; errors = sqrt(diagonal), rescaled by
    // sqrt(reduced chi-squared) when requested. The full unscaled matrix is
    // kept in solution.covariance (TKfit's cvm, written by -writeres).
    const long_double rescale =
        (rescale_by_chisq && nrows > nparams)
            ? std::sqrt(static_cast<long_double>(chi_squared)
                        / static_cast<long_double>(nrows - nparams))
            : 1.0L;
    solution.covariance.assign(static_cast<std::size_t>(nparams)
                                   * static_cast<std::size_t>(nparams),
                               0.0);
    for (int i = 0; i < nparams; ++i) {
        long_double diagonal = 0.0L;
        for (int j = 0; j <= i; ++j) {
            long_double sum = 0.0L;
            for (int k = 0; k < nparams; ++k) {
                if (values[static_cast<std::size_t>(k)] == 0.0L) {
                    continue;
                }
                const long_double wt = 1.0L
                                       / (values[static_cast<std::size_t>(k)]
                                          * values[static_cast<std::size_t>(k)]);
                sum +=
                    v_matrix[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)]
                    * v_matrix[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)]
                    * wt;
            }
            if (i == j) {
                diagonal = sum;
            }
            const double value = static_cast<double>(sum);
            solution.covariance[static_cast<std::size_t>(i)
                                    * static_cast<std::size_t>(nparams)
                                + static_cast<std::size_t>(j)] = value;
            solution.covariance[static_cast<std::size_t>(j)
                                    * static_cast<std::size_t>(nparams)
                                + static_cast<std::size_t>(i)] = value;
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
