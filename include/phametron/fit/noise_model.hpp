#pragma once

// GLS (correlated-noise) fitting — the TEMPO2 -dcf/-chol cholesky path.
//
// TEMPO2's cholesky fit (cholesky.C getCholeskyMatrix + choleskyRoutines.C
// T2cholDecomposition + TKfit.C whitening) works on a covariance function
// file: values of C(tau) in s^2 at INTEGER-day lags 0..ndays (first token of
// the file is a legacy "error scale factor" that is read and then ignored).
// The full matrix is formed by linear interpolation on |x_i - x_j| (x in
// days since PEPOCH), the measurement errors (already EFAC/EQUAD-inflated
// by model/noise.hpp) go on the diagonal, a Cholesky factor L whitens the
// residuals and design matrix, and the whitened system is solved by the
// same long-double SVD as the standard fit. Errors are rescaled by
// sqrt(reduced chisq) unless -norescale (the cholesky path forces
// fitMode=1, where rescaling is the default-on branch).
//
// Only the plain covariance-function format is implemented: TEMPO2
// dispatches on the first character of the file — a digit means the plain
// DCF layout, anything else means the MODEL keyword script (T2PowerLaw,
// ECM, INCLUDE, ...), which is not part of this milestone and errors out.
// The autoSpectralFit/spectralModel plugins write plain DCF files
// (covarFunc.dat_<PSR>), so the standard toolchain round-trips.

#include "phametron/fit/fitter.hpp"

#include <string>
#include <vector>

namespace phametron {

/// Read a plain covariance-function file: `<escaleFactor> <C(0)> <C(1)> ...
/// <C(ndays)>` in s^2 at integer-day lags (cholesky_readFromCovariance-
/// Function port). `span_days` is resx[last]-resx[0]; ndays is derived as
/// ceil(span + 1e-10). The escale factor is returned for logging only —
/// TEMPO2 ignores it unless it equals 1.
/// Throws FileNotFound / ParFileError (short file).
struct CovarianceFunction {
    double escale_factor = 1.0;
    std::vector<double> values; ///< C(0)..C(ndays), s^2
    int ndays = 0;
};
CovarianceFunction read_covariance_function(const std::string& path, double span_days);

/// Build the dense covariance matrix (s^2) from the covariance function:
/// linear interpolation at lag |x_i - x_j| plus e_i^2 on the diagonal
/// (cholesky_covarFunc2matrix + getCholeskyMatrix's "Adding errors" step).
/// `errors` are the toaErr*1e-6 values in fit-row order.
std::vector<std::vector<double>>
build_covariance_matrix(const CovarianceFunction& covar,
                        const std::vector<double>& x_days,
                        const std::vector<double>& errors);

/// Lower-triangular Cholesky factor of a dense matrix — T2cholDecomposition
/// port: Numerical-Recipes choldc loop order, long-double accumulator,
/// double storage, hard failure on a non-positive-definite matrix
/// ("Failed - the matrix is not positive definite").
struct CholeskyFactor {
    std::vector<std::vector<double>> lower; ///< L, lower triangle
    std::vector<double> diagonal;           ///< sqrt of the reduced pivots
};
CholeskyFactor cholesky_decompose(const std::vector<std::vector<double>>& matrix);

/// Solve L x = b by forward substitution in double (TKforwardSubVec).
std::vector<double> forward_substitute(const CholeskyFactor& l,
                                       const std::vector<double>& b);

/// The full GLS entry point (-dcf): read the covariance file, whiten, solve
/// by SVD. Declared in fitter.hpp.
// FitSolution solve_least_squares_gls(const DesignMatrix&, const std::string&, bool);

} // namespace phametron
