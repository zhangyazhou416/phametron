// GLS (correlated-noise) fitting implementation — see fit/noise_model.hpp.
// Every numeric step mirrors the reference implementation line by line:
// cholesky.C:378-482 (covariance-function file -> dense matrix),
// choleskyRoutines.C:934-976 (T2cholDecomposition), TKmatrix.C:12-27
// (TKforwardSubVec), and TKfit.C's whitened-SVD assembly.

#include "phametron/fit/noise_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/long_double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>

namespace phametron {

namespace {

constexpr double kSpanFudge = 1e-10; // cholesky.C:381's +1e-10 in ndays

} // namespace

CovarianceFunction read_covariance_function(const std::string& path, double span_days)
{
    const int ndays = static_cast<int>(std::ceil(span_days + kSpanFudge));
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "Unable to open covariance function file: {}",
                        path);
    }

    CovarianceFunction covar;
    covar.ndays = ndays;
    if (!(file >> covar.escale_factor)) {
        PHAMETRON_THROW(ParFileError,
                        "covariance function file '{}' has no error scale factor",
                        path);
    }
    if (covar.escale_factor != 1.0) {
        PHAMETRON_LOG_WARN("fit.gls",
                           "Ignoring 'error scale factor': {:g}",
                           covar.escale_factor);
    }
    covar.values.resize(static_cast<std::size_t>(ndays) + 1);
    for (std::size_t i = 0; i < covar.values.size(); ++i) {
        if (!(file >> covar.values[i])) {
            PHAMETRON_THROW(ParFileError,
                            "Incorrect number of days in the Cholesky matrix: {}, "
                            "trying to read {} days",
                            path,
                            ndays);
        }
    }
    return covar;
}

std::vector<std::vector<double>>
build_covariance_matrix(const CovarianceFunction& covar,
                        const std::vector<double>& x_days,
                        const std::vector<double>& errors)
{
    const std::size_t n = x_days.size();
    if (errors.size() != n) {
        PHAMETRON_THROW(InvalidState, "covariance matrix: errors/x size mismatch");
    }
    const int ndays = covar.ndays;
    std::vector<std::vector<double>> m(n, std::vector<double>(n, 0.0));
    for (std::size_t ix = 0; ix < n; ++ix) {
        for (std::size_t iy = 0; iy < n; ++iy) {
            // cholesky_covarFunc2matrix: lag in days, linear interpolation
            // between the bracketing integer lags of the tabulated function.
            const double t0 = std::fabs(x_days[ix] - x_days[iy]);
            const int t1 = static_cast<int>(std::floor(t0));
            const int t2 = t1 + 1;
            if (t1 > ndays || t2 > ndays) {
                PHAMETRON_THROW(ParFileError,
                                "Problem that t1 or t2 > ndays: t1 = {}, t2 = {}, "
                                "ndays = {}, ix = {}, iy = {}, np = {}",
                                t1,
                                t2,
                                ndays,
                                ix,
                                iy,
                                n);
            }
            const double t = t0 - static_cast<double>(t1);
            m[ix][iy] = covar.values[static_cast<std::size_t>(t1)] * (1.0 - t)
                        + covar.values[static_cast<std::size_t>(t2)] * t;
        }
        // getCholeskyMatrix's "Adding errors" step: measurement noise on the
        // diagonal (rese = toaErr*1e-6, EFAC/EQUAD-inflated upstream).
        m[ix][ix] += errors[ix] * errors[ix];
    }
    return m;
}

CholeskyFactor cholesky_decompose(const std::vector<std::vector<double>>& matrix)
{
    const std::size_t n = matrix.size();
    // Working copy: T2cholDecomposition overwrites the strict lower triangle
    // of its argument with the factor while reading the upper part.
    std::vector<std::vector<double>> a = matrix;
    CholeskyFactor factor;
    factor.diagonal.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i; j < n; ++j) {
            long_double sum = a[i][j];
            for (std::size_t k = i; k-- > 0;) {
                sum -=
                    static_cast<long_double>(a[i][k]) * static_cast<long double>(a[j][k]);
            }
            if (i == j) {
                if (sum <= 0.0L) {
                    PHAMETRON_THROW(ConvergenceError,
                                    "Failed - the matrix is not positive definite");
                }
                factor.diagonal[i] = static_cast<double>(std::sqrt(sum));
            } else {
                a[j][i] = static_cast<double>(
                    sum / static_cast<long double>(factor.diagonal[i]));
            }
        }
    }
    factor.lower.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        factor.lower[i].assign(i + 1, 0.0);
        for (std::size_t j = 0; j < i; ++j) {
            factor.lower[i][j] = a[i][j];
        }
        factor.lower[i][i] = factor.diagonal[i];
    }
    return factor;
}

std::vector<double> forward_substitute(const CholeskyFactor& l,
                                       const std::vector<double>& b)
{
    const std::size_t n = b.size();
    std::vector<double> x(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double s = 0;
        for (std::size_t j = 0; j < i; ++j) {
            s += l.lower[i][j] * x[j];
        }
        x[i] = (b[i] - s) / l.diagonal[i];
    }
    return x;
}

FitSolution solve_least_squares_gls(const DesignMatrix& design,
                                    const std::string& covariance_file,
                                    bool rescale_by_chisq,
                                    const std::vector<double>& row_sats,
                                    const std::vector<double>& row_freqs_mhz,
                                    const std::string& pulsar_name)
{
    const DesignMatrix whitened =
        whiten_design_gls(design, covariance_file, row_sats, row_freqs_mhz, pulsar_name);
    return solve_least_squares_svd(whitened, rescale_by_chisq);
}

DesignMatrix whiten_design_gls(const DesignMatrix& design,
                               const std::string& covariance_file,
                               const std::vector<double>& row_sats,
                               const std::vector<double>& row_freqs_mhz,
                               const std::string& pulsar_name)
{
    const std::size_t nrows = design.residuals.size();
    const std::size_t ndata = design.data_row_count();
    PHAMETRON_LOG_INFO("fit.gls", "Doing a FULL COVARIANCE MATRIX fit");

    if (design.x_days.size() != ndata || ndata == 0
        || design.x_days[ndata - 1] < design.x_days.front()) {
        PHAMETRON_THROW(InvalidState,
                        "GLS fit needs TOAs sorted by SAT (-dcf covariance "
                        "interpolation assumes ascending x)");
    }
    const auto first = [](const std::vector<double>& v, std::size_t n) {
        return std::vector<double>(v.begin(), v.begin() + static_cast<std::ptrdiff_t>(n));
    };
    const std::vector<double> x_data = first(design.x_days, ndata);
    const std::vector<double> e_data = first(design.errors, ndata);
    // The covariance description (plain DCF or MODEL script — the reader
    // dispatches on the first line) -> C + diag(errors) -> L. The plain-DCF
    // branch reproduces the previous two-step call bit-for-bit: the same
    // read, the same interpolation, the errors added on the diagonal
    // afterwards (addition is order-free here because the interpolated
    // value is computed identically and the increment is a single +).
    const CholeskyFactor l = build_covariance_cholesky(covariance_file,
                                                       x_data,
                                                       e_data,
                                                       row_sats,
                                                       row_freqs_mhz,
                                                       pulsar_name);

    // Whiten the TOA rows (TKforwardSub / TKforwardSubVec); constraint rows
    // (beyond data_rows) pass through unwhitened, exactly as TKfit appends
    // them to the whitened arrays.
    DesignMatrix whitened;
    whitened.residuals = forward_substitute(l, first(design.residuals, ndata));
    whitened.residuals.insert(whitened.residuals.end(),
                              design.residuals.begin()
                                  + static_cast<std::ptrdiff_t>(ndata),
                              design.residuals.end());
    whitened.x_days = design.x_days;
    whitened.observation_indices = design.observation_indices;
    whitened.errors.assign(nrows, 1.0); // the system is already whitened
    whitened.data_rows = ndata;
    whitened.columns = design.columns;
    for (std::size_t j = 0; j < whitened.columns.size(); ++j) {
        FitColumn& column = whitened.columns[j];
        const FitColumn& source = design.columns[j];
        column.values = forward_substitute(l, first(source.values, ndata));
        column.values.insert(column.values.end(),
                             source.values.begin() + static_cast<std::ptrdiff_t>(ndata),
                             source.values.end());
    }
    return whitened;
}

} // namespace phametron
