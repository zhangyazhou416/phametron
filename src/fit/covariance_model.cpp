// Covariance-model machinery — the MODEL keyword scripts behind -dcf and
// CONSTRAIN IFUNC_COV (cholesky.C's getCholeskyMatrix /
// cholesky_readT2CholModel / cholesky_readFromCovarianceFunction and the
// choleskyRoutines.C spectral generators, ported line by line).
//
// Processing pipeline (the reference's getCholeskyMatrix, minus its detL
// bookkeeping — DEVIATIONS #26):
//
//   1. dispatch on the first line: a digit -> plain DCF file, else script;
//   2. the script accumulates covariance contributions into ONE dense
//      matrix m (each entry generated into a scratch matrix `addend`, then
//      add_covar-ed into m under the current PSR/MJD scope);
//   3. m[i][i] += error_i^2 once at the top (the reference adds the
//      measurement noise AFTER the whole model assembly, never inside the
//      generators);
//   4. Cholesky-decompose m into the lower-triangular L that whitens the
//      fit (with the reference's one 0.0001%-diagonal-inflation retry).
//
// Script keywords (cholesky.C dispatch, all verbatim):
//
//   CLEAR | END            reset the pulsar filter and MJD window
//   PSR <name>             apply the following entries to this pulsar only
//   MJD <start> <end>      MJD window for the following entries (addCovar)
//   INCLUDE <file>         recursive script read (carries the scope down)
//   DCF <file>             plain covariance function, added in-window
//   ECM <file>             raw n x n covariance matrix, added in-window
//   MODEL <type> <params>  analytic spectral model, added in-window
//
// MODEL types: T2PowerLaw, T2PowerLaw_QPc, T2PowerLaw_RedPink,
// T2YrPowerLaw, T2YrPowerLaw_X, T2YrPowerLawDM, T2PowerLawDM, T2SqExp,
// T2SqExpDM, T2Matern1.5, T2Matern1.5DM, T2Matern2.5, T2Matern2.5DM, DM,
// DMCovarParam, 1 and 2 (multi-line continuation formats), T2 (no-op).
//
// A source whose first line starts with "MODEL" is treated as an INLINE
// script (the reference passes the string itself as the content) — kept.

#include "phametron/fit/noise_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <functional>
#include <iterator>
#include <sstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

constexpr double kSpanFudge = 1e-10; // cholesky.C's +1e-10 in ndays
constexpr double kVarScale = 1.0;    // varScaleFactor ("test mjk 2013")

/// The per-generator context: the lag axis, the SATs and observing
/// frequencies of the fit rows (for addCovar's MJD gating and cov2dm), and
/// the pulsar name (the script's PSR filter). `sats` empty reproduces the
/// reference's ip==NULL branch (CONSTRAIN IFUNC_COV): no MJD gating.
struct ScriptContext {
    const std::vector<double>* x_days;    ///< lag axis (days)
    const std::vector<double>* sats;      ///< SAT per row; empty = no gating
    const std::vector<double>* freqs_mhz; ///< observing frequency per row
    std::string pulsar_name;
    std::size_t n = 0; ///< rows
};

/// The generator grid span: ceil(x_last - x_first + 1e-10), the ndays every
/// covarFunc table covers (the +1e-10 keeps an exact-day span inclusive).
int span_ndays(const ScriptContext& rows)
{
    return static_cast<int>(
        std::ceil((*rows.x_days)[rows.n - 1] - (*rows.x_days).front() + kSpanFudge));
}

/// TK_fft verbatim (TKspectrum.C:963-1031) — an in-place radix-2 complex
/// FFT over n=2^m points (m derived from log2 with the +0.1 rounding the
/// original uses). x holds the real part, y the imaginary.
///
/// dir=1 is the FORWARD transform and divides by n at the end; dir=0 is
/// the unscaled inverse. The generators all call it with dir=1 on a
/// two-sided (even-symmetric) real spectrum, so the output x[] is the
/// normalised autocorrelation: C(tau) = (1/N) sum_k P_k e^{2 pi i k tau/N}.
/// The bit-reversal permutation precedes the butterfly passes; the twiddle
/// factors are accumulated multiplicatively (u1,u2) rather than
/// recomputed — both kept exactly as written, since the double-rounding
/// order is observable in the resulting covariance values.
int tk_fft(short dir, long n, double* x, double* y)
{
    long i, i1, j, k, i2, l, l1, l2;
    double c1, c2, tx, ty, t1, t2, u1, u2, z;
    int m;

    m = static_cast<int>(std::log(static_cast<double>(n)) / std::log(2.0) + 0.1);

    // Bit reversal: reorder the input indices so the butterfly passes can
    // run in place (i <-> j whenever their m-bit indices are mirrors).
    i2 = n >> 1;
    j = 0;
    for (i = 0; i < n - 1; i++) {
        if (i < j) {
            tx = x[i];
            ty = y[i];
            x[i] = x[j];
            y[i] = y[j];
            x[j] = tx;
            y[j] = ty;
        }
        k = i2;
        while (k <= j) {
            j -= k;
            k >>= 1;
        }
        j += k;
    }

    // The FFT butterfly: m passes with doubling span l2; c1/c2 track
    // cos/sin(pi/2^pass) and u1/u2 the rotating twiddle. dir==1 negates
    // c2 (the forward sign convention) and applies the 1/n scaling below.
    c1 = -1.0;
    c2 = 0.0;
    l2 = 1;
    for (l = 0; l < m; l++) {
        l1 = l2;
        l2 <<= 1;
        u1 = 1.0;
        u2 = 0.0;
        for (j = 0; j < l1; j++) {
            for (i = j; i < n; i += l2) {
                i1 = i + l1;
                t1 = u1 * x[i1] - u2 * y[i1];
                t2 = u1 * y[i1] + u2 * x[i1];
                x[i1] = x[i] - t1;
                y[i1] = y[i] - t2;
                x[i] += t1;
                y[i] += t2;
            }
            z = u1 * c1 - u2 * c2;
            u2 = u1 * c2 + u2 * c1;
            u1 = z;
        }
        c2 = std::sqrt((1.0 - c1) / 2.0);
        if (dir == 1) {
            c2 = -c2;
        }
        c1 = std::sqrt((1.0 + c1) / 2.0);
    }

    // Forward transform scaling (the inverse runs unscaled).
    if (dir == 1) {
        for (i = 0; i < n; i++) {
            x[i] /= n;
            y[i] /= n;
        }
    }
    return 0;
}

/// T2calculateCovarFunc (choleskyRoutines.C:662-724): a two-sided power-law
/// PSD -> covariance function on the integer-day grid, by inverse FFT.
///
///   P(f) = A / (1 + (f/fc)^2)^(alpha/2)               (use_beta = false)
///   P(f) = A * (f/fc)^beta / (1 + (f/fc)^2)^(alpha/2)  (use_beta = true —
///          the "withBeta"/MODEL-2 shape, extra low-frequency steepening)
///
/// Grid construction (all verbatim):
///   - npts starts at 128 and doubles until it covers BOTH twice the
///     covariance span ((ndays+1)*2 points of the real autocorrelation)
///     AND the yearly Nyquist requirement (2*365.25/fc) — a tiny fc grows
///     the FFT well past ndays;
///   - delta = 1/365.25 day^-1: the spectrum is tabulated per YEAR, the
///     covariance per DAY, so the frequency of bin i is i/(npts*delta);
///   - the PSD is mirrored (p_r[npts-i] = p_r[i], zero imaginary) because
///     a real two-sided spectrum needs the symmetric half;
///   - after the FFT the first ndays+1 lags are scaled by
///     (86400*365.25)^2 * 365.25: the PSD integral carries yr^3 (phase^2)
///     units which convert to s^2 at day lags — this constant is the
///     observable amplitude normalisation of every power-law MODEL.
///
/// `cov_func` must hold span_ndays(rows)+1 doubles.
int calculate_covar_func(double model_alpha,
                         double model_fc,
                         double model_a,
                         bool use_beta,
                         double beta_val,
                         double* cov_func,
                         const ScriptContext& rows)
{
    const int ndays = span_ndays(rows);
    long npts = 128;
    while (static_cast<double>(npts) < static_cast<double>(ndays + 1) * 2.0
           || static_cast<double>(npts) < (2.0 * 365.25 / model_fc)) {
        npts *= 2;
    }

    std::vector<double> p_r(static_cast<std::size_t>(npts), 0.0);
    std::vector<double> p_i(static_cast<std::size_t>(npts), 0.0);

    PHAMETRON_LOG_DEBUG("fit.gls",
                        "Generating powerlaw model covariance function. "
                        "nday={} npts={}",
                        ndays,
                        npts);

    const double delta = 1.0 / 365.25;
    const double npts_d = static_cast<double>(npts);

    if (!use_beta) {
        p_r[0] =
            model_a
            / std::pow(1.0 + std::pow(std::fabs(0) / model_fc, 2), model_alpha / 2.0);
    } else {
        p_r[0] =
            model_a * std::pow(std::fabs(0) / model_fc, beta_val)
            / std::pow(1.0 + std::pow(std::fabs(0) / model_fc, 2), model_alpha / 2.0);
    }
    for (long i = 1; i <= npts / 2; i++) {
        const double freq = static_cast<double>(i) / (npts_d * delta);
        double p = 0;
        if (!use_beta) {
            p = model_a
                / std::pow(1.0 + std::pow(std::fabs(freq) / model_fc, 2),
                           model_alpha / 2.0);
        } else {
            p = model_a * std::pow(std::fabs(freq) / model_fc, beta_val)
                / std::pow(1.0 + std::pow(std::fabs(freq) / model_fc, 2),
                           model_alpha / 2.0);
        }
        // The tempo2 PSD is two-sided: mirror into the upper half.
        p_r[static_cast<std::size_t>(i)] = p;
        p_r[static_cast<std::size_t>(npts - i)] = p;
    }
    tk_fft(1, npts, p_r.data(), p_i.data());
    for (int i = 0; i <= ndays; i++) {
        cov_func[i] = p_r[static_cast<std::size_t>(i)] * std::pow(86400.0 * 365.25, 2)
                      * 365.25 * kVarScale;
    }
    return ndays;
}

/// qp_term (choleskyRoutines.C:541-558): the quasi-periodic spectral lump
/// of the enterprise QP kernel (MJK2021) — ten decaying Gaussian harmonics
/// centred at f0, 2*f0, ..., 10*f0:
///
///   A * sum_{ih=1..10} exp(-(ih-1)/lam) * exp(-(f-ih*f0)^2 / (2 (ih sigf0)^2)) / ih
///
/// with A = 10^logP and sigf0 = max(f0*sig, df/2) (the linewidth never
/// narrows below half the grid step). Frequencies below the point where
/// f0^2 - 16 sigf0^2 turns negative return 0 — the reference's guard
/// against the "unpleasant" low-frequency upturn of the wide-line regime.
/// `df` is the spectrum's grid step (1/ndays in the caller).
double
qp_term(double freq_days, double log_p, double f0, double sig, double lam, double df)
{
    const double a = std::pow(10.0, log_p);
    const double sigf0 = std::fmax(f0 * sig, 0.5 * df);
    double ret = 0;
    if (freq_days > 0.5 * (f0 - std::sqrt(f0 * f0 - 16 * sigf0 * sigf0))) {
        // Cut off low frequencies as they come back up in an unpleasant way.
        for (int ih = 1; ih <= 10; ++ih) {
            ret += a * std::exp(-(ih - 1) / lam)
                   * std::exp(-std::pow(freq_days - f0 * ih, 2)
                              / (2 * std::pow(ih * sigf0, 2)))
                   / ih;
        }
    }
    return ret;
}

/// T2calculateCovarFunc_with_QP (choleskyRoutines.C:594-660): the red
/// power law of calculate_covar_func PLUS the QP lump, evaluated per year
/// grid bin as
///
///   P(f) = P_red(f) + (f_day/f0)^-4 * qp_term(f_day, log_QP, ...)
///
/// (the f^-4 prefactor maps the DM-domain QP onto the time grid). The QP
/// amplitude is anchored to the red PSD at the fundamental: log_QP =
/// log_qp_ratio + log10(P_red(f0_yr)) — f0 arrives per DAY from the script
/// and is scaled by 365.25 into the PSD's per-year grid.
int calculate_covar_func_with_qp(double model_alpha,
                                 double model_fc,
                                 double model_a,
                                 double log_qp_ratio,
                                 double f0,
                                 double sig,
                                 double lam,
                                 double* cov_func,
                                 const ScriptContext& rows)
{
    const int ndays = span_ndays(rows);
    long npts = 128;
    while (static_cast<double>(npts) < static_cast<double>(ndays + 1) * 2.0
           || static_cast<double>(npts) < (2.0 * 365.25 / model_fc)) {
        npts *= 2;
    }
    std::vector<double> p_r(static_cast<std::size_t>(npts), 0.0);
    std::vector<double> p_i(static_cast<std::size_t>(npts), 0.0);

    const double delta = 1.0 / 365.25;
    const double npts_d = static_cast<double>(npts);

    // The QP amplitude: relative to the red PSD at the fundamental.
    const double log_qp =
        log_qp_ratio
        + std::log10(model_a
                     / std::pow(1.0 + std::pow(std::fabs(f0 * 365.25) / model_fc, 2),
                                model_alpha / 2.0));

    p_r[0] =
        model_a / std::pow(1.0 + std::pow(std::fabs(0) / model_fc, 2), model_alpha / 2.0);
    for (long i = 1; i <= npts / 2; i++) {
        const double freq = static_cast<double>(i) / (npts_d * delta);
        const double freq_per_day = freq / 365.25;
        double p = model_a
                   / std::pow(1.0 + std::pow(std::fabs(freq) / model_fc, 2),
                              model_alpha / 2.0); // red part
        p += std::pow(freq_per_day / f0, -4)
             * qp_term(freq_per_day, log_qp, f0, sig, lam, 1.0 / ndays);
        p_r[static_cast<std::size_t>(i)] = p;
        p_r[static_cast<std::size_t>(npts - i)] = p;
    }
    tk_fft(1, npts, p_r.data(), p_i.data());
    for (int i = 0; i <= ndays; i++) {
        cov_func[i] = p_r[static_cast<std::size_t>(i)] * std::pow(86400.0 * 365.25, 2)
                      * 365.25 * kVarScale;
    }
    return ndays;
}

/// T2calculateCovarFunc_redpink (choleskyRoutines.C:512-586): red + pink
/// mixture — a power law above fc plus a second power law kneeing at
/// freq_knee, the second component's amplitude fixed relative to the
/// first AT the knee so the two join continuously:
///
///   P(f) = A/(1+(f/fc)^2)^(alpha1/2)
///        + A (1+(fknee/fc)^2)^(-alpha1/2) (1+(f/fknee)^2)^(-alpha2/2)
///
/// Same grid, mirroring, FFT and scaling as calculate_covar_func.
int calculate_covar_func_redpink(double alpha1,
                                 double model_fc,
                                 double model_a,
                                 double alpha2,
                                 double freq_knee,
                                 double* cov_func,
                                 const ScriptContext& rows)
{
    const int ndays = span_ndays(rows);
    long npts = 128;
    while (static_cast<double>(npts) < static_cast<double>(ndays + 1) * 2.0
           || static_cast<double>(npts) < (2.0 * 365.25 / model_fc)) {
        npts *= 2;
    }
    std::vector<double> p_r(static_cast<std::size_t>(npts), 0.0);
    std::vector<double> p_i(static_cast<std::size_t>(npts), 0.0);

    const double delta = 1.0 / 365.25;
    const double npts_d = static_cast<double>(npts);

    p_r[0] = model_a / std::pow(1.0 + std::pow(std::fabs(0) / model_fc, 2), alpha1 / 2.0)
             + model_a * std::pow(1.0 + std::pow(freq_knee / model_fc, 2), -alpha1 / 2.0)
                   * std::pow(1.0 + std::pow(std::fabs(0) / freq_knee, 2), -alpha2 / 2.0);
    for (long i = 1; i <= npts / 2; i++) {
        const double freq = static_cast<double>(i) / (npts_d * delta);
        const double p =
            model_a
                * std::pow(1.0 + std::pow(std::fabs(freq) / model_fc, 2), -alpha1 / 2.0)
            + model_a * std::pow(1.0 + std::pow(freq_knee / model_fc, 2), -alpha1 / 2.0)
                  * std::pow(1.0 + std::pow(std::fabs(freq) / freq_knee, 2),
                             -alpha2 / 2.0);
        p_r[static_cast<std::size_t>(i)] = p;
        p_r[static_cast<std::size_t>(npts - i)] = p;
    }
    tk_fft(1, npts, p_r.data(), p_i.data());
    for (int i = 0; i <= ndays; i++) {
        cov_func[i] = p_r[static_cast<std::size_t>(i)] * std::pow(86400.0 * 365.25, 2)
                      * 365.25 * kVarScale;
    }
    return ndays;
}

/// cholesky_covarFunc2matrix (nc = 0): build the dense matrix by LINEAR
/// interpolation of the tabulated C(tau) at each pair lag |x_i - x_j|
/// (x in days): t1 = floor(tau), t = the fraction, value
/// C(t1)*(1-t) + C(t1+1)*t. A lag past the table raises the reference's
/// "Problem that t1 or t2 > ndays" verbatim. The (np+nc) constraint-row
/// zeroing of the original never applies here: both consumers (-dcf and
/// IFUNC_COV) run with nc = 0. Errors are NOT added here — the script
/// path adds them once at the top (getCholeskyMatrix's ordering).
void covariance_function_to_matrix(const double* covar_func,
                                   int ndays,
                                   std::vector<std::vector<double>>& m,
                                   const ScriptContext& rows)
{
    const std::size_t n = rows.n;
    for (std::size_t ix = 0; ix < n; ++ix) {
        for (std::size_t iy = 0; iy < n; ++iy) {
            const double t0 = std::fabs((*rows.x_days)[ix] - (*rows.x_days)[iy]);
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
            m[ix][iy] = covar_func[static_cast<std::size_t>(t1)] * (1.0 - t)
                        + covar_func[static_cast<std::size_t>(t2)] * t;
        }
    }
}

/// The lag-domain kernel generators (T2SqExp / T2Matern1.5 / T2Matern2.5):
/// unlike the power-law family these have CLOSED forms at integer-day
/// lags, so the reference simply tabulates the kernel at 0..ndays days and
/// feeds the same interpolator. Kernels (A = amp, s = sigma):
///   SqExp     C(tau) = A * exp(-tau^2 / (2 s^2))
///   Matern1.5 C(tau) = A * (1 + sqrt(3) tau/s) * exp(-sqrt(3) tau/s)
///   Matern2.5 C(tau) = A * (1 + sqrt(5) tau/s + 5 tau^2/(3 s^2))
///                       * exp(-sqrt(5) tau/s)
/// (Matern nu=3/2 and nu=5/2 covariance functions of a Gaussian process.)
void kernel_to_matrix(std::vector<std::vector<double>>& m,
                      const std::function<double(double)>& kernel,
                      const ScriptContext& rows)
{
    const int ndays = span_ndays(rows);
    std::vector<double> covar_func(static_cast<std::size_t>(ndays) + 1);
    for (int i = 0; i <= ndays; ++i) {
        covar_func[static_cast<std::size_t>(i)] = kernel(static_cast<double>(i));
    }
    covariance_function_to_matrix(covar_func.data(), ndays, m, rows);
}

/// addCovar (cholesky.C:711-788): accumulate one generated matrix into the
/// running total, gated on the script's MJD window. The gate exists so a
/// script can describe noise that only applies to an observing epoch
/// ("MJD 53358 53481" then a MODEL line); pairs outside the window take
/// the value of the nearest IN-window element, which is what the nine
/// boundary cases encode:
///
///   1 both rows in window            -> the plain entry [i][j]
///   2 both before start              -> [istart][istart] (start clamp)
///   3 both after end                 -> [iend][iend]      (end clamp)
///   4/5 one before start, one after  -> [istart][iend]   (span)
///   6 j after end, i in window       -> [i][iend]
///   7 j before start, i in window    -> [i][istart]
///   8 i after end, j in window       -> [iend][j]
///   9 i before start, j in window    -> [istart][j]
///
/// istart = the FIRST row with sat > mjd_start, iend = the LAST row with
/// sat < mjd_end (the reference's exact scan order; rows are SAT-sorted
/// upstream, so these are the window-edge observations). Without SATs
/// (CONSTRAIN IFUNC_COV — the ip==NULL branch) the matrix is added
/// ungated.
void add_covar(std::vector<std::vector<double>>& m,
               const std::vector<std::vector<double>>& addend,
               const ScriptContext& rows,
               double mjd_start,
               double mjd_end)
{
    const std::size_t n = rows.n;
    if (rows.sats == nullptr || rows.sats->empty()) {
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                m[i][j] += addend[i][j];
            }
        }
        return;
    }
    const std::vector<double>& sats = *rows.sats;
    std::size_t istart = 0;
    std::size_t iend = 0;
    for (std::size_t i = 0; i < n; ++i) {
        if (sats[i] > mjd_start) {
            istart = i;
            break;
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        if (sats[i] < mjd_end) {
            iend = i;
            break;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const bool i_in = sats[i] > mjd_start && sats[i] < mjd_end;
            const bool j_in = sats[j] > mjd_start && sats[j] < mjd_end;
            if (i_in && j_in) {
                m[i][j] += addend[i][j]; // 1
            } else if (sats[j] < mjd_start && sats[i] < mjd_start) {
                m[i][j] += addend[istart][istart]; // 2
            } else if (sats[j] > mjd_end && sats[i] > mjd_end) {
                m[i][j] += addend[iend][iend]; // 3
            } else if (sats[j] < mjd_start && sats[i] > mjd_end) {
                m[i][j] += addend[istart][iend]; // 4
            } else if (sats[j] > mjd_end && sats[i] < mjd_start) {
                m[i][j] += addend[istart][iend]; // 5
            } else if (sats[j] > mjd_end && i_in) {
                m[i][j] += addend[i][iend]; // 6
            } else if (sats[j] < mjd_start && i_in) {
                m[i][j] += addend[i][istart]; // 7
            } else if (sats[i] > mjd_end && j_in) {
                m[i][j] += addend[iend][j]; // 8
            } else if (sats[i] < mjd_start && j_in) {
                m[i][j] += addend[istart][j]; // 9
            }
        }
    }
}

/// cholesky_readFromCovarianceFunction: the plain DCF file
/// (`<escale> <C(0)> ... <C(ndays)>`, s^2 at integer-day lags) into `m`.
/// The leading "error scale factor" is read and then IGNORED (warned, as
/// the reference does — every producer writes 1). ndays follows the same
/// span formula as the generators. No errors here — getCholeskyMatrix
/// adds them once at the top.
void read_covariance_function_into(const std::string& path,
                                   std::vector<std::vector<double>>& m,
                                   const ScriptContext& rows)
{
    // Pass the RAW span: read_covariance_function applies its own
    // ceil(+1e-10) (a pre-rounded span would ceil once more and read one
    // value past the file).
    const double span = (*rows.x_days)[rows.n - 1] - (*rows.x_days).front();
    const CovarianceFunction covar = read_covariance_function(path, span);
    covariance_function_to_matrix(covar.values.data(), covar.ndays, m, rows);
}

/// cholesky_ecm ("extra covariance matrix"): a raw n x n block of doubles
/// read row-major into `m`. The reference reads np+nc rows and WARNS when
/// the file holds yet another element; np+nc == n for both consumers
/// here. Unlike a DCF entry an ECM carries absolute covariance values, so
/// no interpolation or PSD normalisation applies.
void read_ecm_into(const std::string& path,
                   std::vector<std::vector<double>>& m,
                   const ScriptContext& rows)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound, "Unable to open ECM file: {}", path);
    }
    PHAMETRON_LOG_INFO("fit.gls", "Using extra covariance matrix from: {}", path);
    const std::size_t n = rows.n;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (!(file >> m[i][j])) {
                PHAMETRON_THROW(ParFileError,
                                "Error reading element ({},{}) from {}",
                                i,
                                j,
                                path);
            }
        }
    }
    double extra = 0;
    if (file >> extra) {
        PHAMETRON_LOG_WARN("fit.gls",
                           "WARNING: {} seems to have too many elements",
                           path);
    }
}

/// cholesky_cov2dm: convert a time-domain covariance into the DM domain:
/// a delta-DM fluctuation moves the TOA by g = 1/(DM_CONST f_MHz^2), so a
/// time covariance C_t becomes C_dm[i][j] = C_t[i][j] * g_i * g_j. The
/// frequencies are the OBSERVING frequencies in MHz (obsn.freq — NOT
/// freqSSB; the same MHz convention as the standard DM fit column). The
/// *DM MODEL suffixes apply this to the generated matrix BEFORE it is
/// added (reference order: generate -> cov2dm -> addCovar).
void cov_to_dm(std::vector<std::vector<double>>& m, const ScriptContext& rows)
{
    constexpr double kDispersionConstantLegacy = 2.41e-4;
    const std::size_t n = rows.n;
    const std::vector<double>& freqs = *rows.freqs_mhz;
    for (std::size_t i = 0; i < n; ++i) {
        const double f1 = freqs[i];
        const double g1 = 1.0 / (kDispersionConstantLegacy * f1 * f1);
        for (std::size_t j = 0; j < n; ++j) {
            const double f2 = freqs[j];
            const double g2 = 1.0 / (kDispersionConstantLegacy * f2 * f2);
            m[i][j] *= g1 * g2;
        }
    }
}

/// cholesky_dmModel: a Kolmogorov DM fluctuation model parameterised by a
/// structure-function level D (us^2 at scale d days) — Keith et al. 2012
/// Eq. 12: the structure-function amplitude 0.0112 * D * d^(-5/3) at 1 yr
/// converts into the PSD value at 1 yr^-1 (0.0112 is the Kolmogorov
/// scaling constant), which is then pushed to the corner frequency
/// fc = 1/tobs with the Kolmogorov index alpha = 8/3 and handed to the
/// power-law generator. D scales us->s, d days->s. ref_freq is parsed and
/// IGNORED (the reference warns "currently ignores ref_freq" — kept).
void dm_model(std::vector<std::vector<double>>& m,
              double d_d,
              double d,
              double /*ref_freq — ignored, as in the reference*/,
              const ScriptContext& rows)
{
    const double secperyear = 365.25 * 86400.0;
    const double tobs =
        std::ceil((*rows.x_days)[rows.n - 1] - (*rows.x_days).front()) / 365.25;
    const double alpha = 8.0 / 3.0;
    d_d *= 1e-12; // us -> s
    d *= 86400.0; // days -> s

    PHAMETRON_LOG_WARN("fit.gls",
                       "Warning: cholesky DM model currently ignores ref_freq");

    // Power at 1 year, Equation 12 from Keith et al. (2012); 0.0112 scales
    // a structure function into a power spectrum.
    double pism =
        0.0112 * d_d * std::pow(d, -5.0 / 3.0) * std::pow(secperyear, -1.0 / 3.0);
    const double fc = 1.0 / tobs;
    pism *= std::pow(fc, -alpha);
    std::vector<double> covar_func(static_cast<std::size_t>(span_ndays(rows)) + 1);
    calculate_covar_func(alpha, fc, pism, false, 0.0, covar_func.data(), rows);
    covariance_function_to_matrix(covar_func.data(), span_ndays(rows), m, rows);
}

/// cholesky_dmModelCovarParam (Reardon & Hobbs): the stretched-exponential
/// structure-function form C(tau) = a * exp(-(tau/b)^alpha) tabulated at
/// integer days (a in s^2, b in days; the +1e-10 in the argument matches
/// the reference's x = i + 1e-10 grid offset).
void dm_covar_param(std::vector<std::vector<double>>& m,
                    double alpha,
                    double a,
                    double b,
                    const ScriptContext& rows)
{
    const int ndays = span_ndays(rows);
    std::vector<double> covar_func(static_cast<std::size_t>(ndays) + 1);
    for (int i = 0; i <= ndays; ++i) {
        const double x = static_cast<double>(i) + 1e-10;
        covar_func[static_cast<std::size_t>(i)] = a * std::exp(-std::pow(x / b, alpha));
    }
    covariance_function_to_matrix(covar_func.data(), ndays, m, rows);
}

/// Build the matrix from a calculated covariance-function table and add it
/// into `m` in-window (the shared tail of every single-line MODEL
/// generator: interpolate, then addCovar).
void add_generated_matrix(std::vector<std::vector<double>>& m,
                          std::vector<std::vector<double>>& addend,
                          const std::vector<double>& covar_func,
                          const ScriptContext& rows,
                          double mjd_start,
                          double mjd_end)
{
    covariance_function_to_matrix(covar_func.data(), span_ndays(rows), addend, rows);
    add_covar(m, addend, rows, mjd_start, mjd_end);
}

/// One MODEL <type> entry: fill the scratch matrix `addend` from the
/// parsed parameters and add it into `m` in-window. `params_text` is the
/// whole script line (the parameters follow the MODEL+type tokens);
/// `stream` carries the rest of the script — the MODEL 1/2 formats are
/// NOT one-line: they consume their alpha/fc/... parameters from the
/// FOLLOWING lines via getline, exactly as the reference's stringstream
/// reads them (this is why the parser hands the stream down).
void apply_model_entry(std::vector<std::vector<double>>& m,
                       std::vector<std::vector<double>>& addend,
                       std::istream& stream,
                       const std::string& type,
                       const std::string& params_text,
                       const ScriptContext& rows,
                       double mjd_start,
                       double mjd_end)
{
    std::istringstream parse(params_text);
    std::string dmy;
    parse >> dmy >> dmy; // "MODEL" <type>
    auto next_double = [&parse, &type](const char* what) {
        double value = 0;
        if (!(parse >> value)) {
            PHAMETRON_THROW(ParFileError, "MODEL {}: missing {} value", type, what);
        }
        return value;
    };
    auto powerlaw_cf =
        [&](double alpha, double fc, double amp, bool use_beta, double beta) {
            std::vector<double> covar_func(static_cast<std::size_t>(span_ndays(rows))
                                           + 1);
            calculate_covar_func(alpha, fc, amp, use_beta, beta, covar_func.data(), rows);
            return covar_func;
        };

    if (type == "T2PowerLaw") {
        const double alpha = next_double("alpha");
        const double amp = next_double("amp");
        const double fc = next_double("fc");
        add_generated_matrix(m,
                             addend,
                             powerlaw_cf(alpha, fc, amp, false, 0.0),
                             rows,
                             mjd_start,
                             mjd_end);
        return;
    }
    if (type == "T2PowerLaw_QPc") {
        const double alpha = next_double("alpha");
        const double amp = next_double("amp");
        const double fc = next_double("fc");
        const double log_qp_ratio = next_double("log_qp_ratio");
        const double qp_f0 = next_double("qp_f0");
        const double sig = next_double("sig");
        const double lam = next_double("lam");
        std::vector<double> covar_func(static_cast<std::size_t>(span_ndays(rows)) + 1);
        calculate_covar_func_with_qp(alpha,
                                     fc,
                                     amp,
                                     log_qp_ratio,
                                     qp_f0,
                                     sig,
                                     lam,
                                     covar_func.data(),
                                     rows);
        add_generated_matrix(m, addend, covar_func, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "T2PowerLaw_RedPink") {
        const double alpha = next_double("alpha");
        const double amp = next_double("amp");
        const double fc = next_double("fc");
        const double alpha2 = next_double("alpha2");
        const double fknee = next_double("fknee");
        std::vector<double> covar_func(static_cast<std::size_t>(span_ndays(rows)) + 1);
        calculate_covar_func_redpink(alpha,
                                     fc,
                                     amp,
                                     alpha2,
                                     fknee,
                                     covar_func.data(),
                                     rows);
        add_generated_matrix(m, addend, covar_func, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "T2YrPowerLaw_X" || type == "T2YrPowerLaw") {
        const double alpha = next_double("alpha");
        const double amp = next_double("amp");
        // The _X variant hardwires fc = 0.05/yr (the reference's inline
        // assignment); both scale the amplitude to the corner:
        // A_eff = A * fc^-alpha.
        const double fc = type == "T2YrPowerLaw_X" ? 0.05 : next_double("fc");
        add_generated_matrix(
            m,
            addend,
            powerlaw_cf(alpha, fc, amp * std::pow(fc, -alpha), false, 0.0),
            rows,
            mjd_start,
            mjd_end);
        return;
    }
    if (type == "T2PowerLawDM" || type == "T2YrPowerLawDM") {
        const double alpha = next_double("alpha");
        const double amp = next_double("amp");
        const double fc = next_double("fc");
        const std::vector<double> covar_func =
            type == "T2YrPowerLawDM"
                ? powerlaw_cf(alpha, fc, amp * std::pow(fc, -alpha), false, 0.0)
                : powerlaw_cf(alpha, fc, amp, false, 0.0);
        // Reference order: power law -> cov2dm -> addCovar.
        covariance_function_to_matrix(covar_func.data(), span_ndays(rows), addend, rows);
        cov_to_dm(addend, rows);
        add_covar(m, addend, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "T2SqExp" || type == "T2SqExpDM" || type == "T2Matern1.5"
        || type == "T2Matern1.5DM" || type == "T2Matern2.5" || type == "T2Matern2.5DM") {
        const double amp = next_double("amp");
        const double sigma = next_double("sigma");
        if (type == "T2SqExp" || type == "T2SqExpDM") {
            const double k = 1.0 / (2.0 * sigma * sigma);
            kernel_to_matrix(
                addend,
                [amp, k](double x) { return amp * std::exp(-x * x * k); },
                rows);
        } else if (type == "T2Matern1.5" || type == "T2Matern1.5DM") {
            const double k1 = std::sqrt(3.0) / sigma;
            kernel_to_matrix(
                addend,
                [amp, k1](double x) { return amp * (1.0 + k1 * x) * std::exp(-x * k1); },
                rows);
        } else {
            const double k1 = std::sqrt(5.0) / sigma;
            const double k2 = 5.0 / sigma / sigma / 3.0;
            kernel_to_matrix(
                addend,
                [amp, k1, k2](double x) {
                    return amp * (1.0 + k1 * x + k2 * x * x) * std::exp(-x * k1);
                },
                rows);
        }
        if (type.size() > 2 && type.compare(type.size() - 2, 2, "DM") == 0) {
            cov_to_dm(addend, rows);
        }
        add_covar(m, addend, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "DM") {
        const double d_d = next_double("D");
        const double d = next_double("d");
        const double ref_freq = next_double("ref_freq");
        dm_model(addend, d_d, d, ref_freq, rows);
        add_covar(m, addend, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "DMCovarParam") {
        const double alpha = next_double("alpha");
        const double a = next_double("a");
        const double b = next_double("b");
        dm_covar_param(addend, alpha, a, b, rows);
        add_covar(m, addend, rows, mjd_start, mjd_end);
        return;
    }
    if (type == "1") {
        // cholesky_readT2Model1: three continuation lines alpha/fc/amp
        // ("<key> <value>" each, the key ignored).
        double alpha = 0, fc = 0, amp = 0;
        std::string line;
        for (double* out : { &alpha, &fc, &amp }) {
            if (!std::getline(stream, line)) {
                PHAMETRON_THROW(ParFileError, "MODEL 1 needs alpha/fc/amp lines");
            }
            std::istringstream(line) >> dmy >> *out;
        }
        add_generated_matrix(m,
                             addend,
                             powerlaw_cf(alpha, fc, amp, false, 0.0),
                             rows,
                             mjd_start,
                             mjd_end);
        return;
    }
    if (type == "2") {
        // cholesky_readT2Model2: alpha/beta/fc/amp continuation lines and
        // the beta-exponent power law.
        double alpha = 0, beta = 0, fc = 0, amp = 0;
        std::string line;
        for (double* out : { &alpha, &beta, &fc, &amp }) {
            if (!std::getline(stream, line)) {
                PHAMETRON_THROW(ParFileError, "MODEL 2 needs alpha/beta/fc/amp lines");
            }
            std::istringstream(line) >> dmy >> *out;
        }
        add_generated_matrix(m,
                             addend,
                             powerlaw_cf(alpha, fc, amp, true, beta),
                             rows,
                             mjd_start,
                             mjd_end);
        return;
    }
    if (type == "T2") {
        return; // the reference treats this as a no-op marker
    }
    PHAMETRON_THROW(ParFileError, "Model type '{}' not understood", type);
}

/// cholesky_readT2CholModel_R: walk one script (or file) and accumulate
/// into `m`. Scope state carried down the recursion:
///   psr_filter — set by "PSR <name>"; while set, entries for another
///                pulsar are skipped (the filter also propagates INTO
///                INCLUDEs, as the reference passes psrJ down);
///   mjd_start/mjd_end — the add_covar window ("MJD <s> <e>").
/// "CLEAR"/"END" reset both (so one script can serve several pulsars).
///
/// Line handling (reference order): the FIRST line decides plain-DCF vs
/// script by isdigit on the UNstripped first character; '#' comments and
/// blank lines are skipped; unknown keywords are silently ignored (the
/// reference has no final else).
void read_script(std::vector<std::vector<double>>& m,
                 std::vector<std::vector<double>>& addend,
                 const std::string& fname,
                 const ScriptContext& rows,
                 std::string psr_filter,
                 double mjd_start,
                 double mjd_end,
                 int recursion)
{
    // The inline-script quirk: a source starting with "MODEL" IS the
    // script content; anything else is a file path. Leading whitespace is
    // stripped first (getCholeskyMatrix hands IFUNC_COV's constraint text
    // straight through, spaces included — a plain fopen would keep them
    // and fail).
    std::string trimmed = fname;
    while (!trimmed.empty() && (trimmed.front() == ' ' || trimmed.front() == '\t')) {
        trimmed.erase(0, 1);
    }
    std::istringstream content;
    std::ifstream file;
    if (trimmed.rfind("MODEL", 0) == 0) {
        content.str(trimmed);
    } else {
        file.open(trimmed);
        if (!file) {
            PHAMETRON_THROW(FileNotFound, "cannot open covariance model '{}'", trimmed);
        }
        content.str(std::string(std::istreambuf_iterator<char>(file),
                                std::istreambuf_iterator<char>()));
    }
    (void)recursion; // depth is unbounded here; the reference counts it for
                     // debug logging only

    bool first = true;
    std::string line;
    while (std::getline(content, line)) {
        std::string view = line;
        while (!view.empty() && (view.front() == ' ' || view.front() == '\t')) {
            view.erase(0, 1);
        }
        if (first) {
            first = false;
            // A first character that is a numeric digit means a plain DCF
            // file: read it directly into `m` (errors added at the top).
            // The isdigit runs on the UNstripped line, as in the reference.
            if (!line.empty() && std::isdigit(static_cast<unsigned char>(line[0]))) {
                read_covariance_function_into(trimmed, m, rows);
                return;
            }
            PHAMETRON_LOG_INFO("fit.gls",
                               "Reading a covariance MODEL file: '{}'",
                               trimmed);
        }
        if (view.empty() || view[0] == '#') {
            continue;
        }
        std::istringstream tokens(view);
        std::string key;
        if (!(tokens >> key)) {
            continue;
        }

        if (key == "CLEAR" || key == "END") {
            psr_filter.clear();
            mjd_start = 0.0;
            mjd_end = 99999.0;
            continue;
        }
        if (key == "PSR") {
            tokens >> psr_filter;
        }
        // The scope filter applies to every entry after the PSR line
        // (including the MJD/INCLUDE handling below on the SAME line walk).
        if (!psr_filter.empty() && psr_filter != rows.pulsar_name) {
            continue;
        }
        if (key == "MJD") {
            if (!(tokens >> mjd_start >> mjd_end)) {
                PHAMETRON_THROW(ParFileError, "MJD needs <start> <end>");
            }
            continue;
        }
        if (key == "INCLUDE") {
            std::string nested;
            if (!(tokens >> nested)) {
                PHAMETRON_THROW(ParFileError, "INCLUDE needs a file name");
            }
            read_script(m,
                        addend,
                        nested,
                        rows,
                        psr_filter,
                        mjd_start,
                        mjd_end,
                        recursion + 1);
            continue;
        }
        if (key == "DCF") {
            std::string nested;
            if (!(tokens >> nested)) {
                PHAMETRON_THROW(ParFileError, "DCF needs a file name");
            }
            read_covariance_function_into(nested, addend, rows);
            add_covar(m, addend, rows, mjd_start, mjd_end);
            continue;
        }
        if (key == "ECM") {
            std::string nested;
            if (!(tokens >> nested)) {
                PHAMETRON_THROW(ParFileError, "ECM needs a file name");
            }
            read_ecm_into(nested, addend, rows);
            add_covar(m, addend, rows, mjd_start, mjd_end);
            continue;
        }
        if (key == "MODEL") {
            std::string type;
            if (!(tokens >> type)) {
                PHAMETRON_THROW(ParFileError, "MODEL needs a type");
            }
            apply_model_entry(m, addend, content, type, view, rows, mjd_start, mjd_end);
            continue;
        }
        // Unknown keys are silently ignored, as in the reference.
    }
}

/// cholesky_formL's failure retry (getCholeskyMatrix): when the assembled
/// matrix is not positive definite (T2cholDecomposition hits a non-positive
/// pivot), the reference inflates every diagonal element by 0.0001%
/// (x1.000001) and retries ONCE before dying — usually enough for a
/// covariance that is PSD but numerically singular. A second failure
/// propagates the "not positive definite" error.
CholeskyFactor decompose_with_retry(std::vector<std::vector<double>> m)
{
    try {
        return cholesky_decompose(m);
    } catch (const Error& error) {
        if (error.code() != ErrorCode::ConvergenceError) {
            throw;
        }
        PHAMETRON_LOG_WARN("fit.gls", "Error with formL... adding 0.0001% to diagonal");
        for (std::size_t i = 0; i < m.size(); ++i) {
            m[i][i] *= 1.000001;
        }
        return cholesky_decompose(m);
    }
}

} // namespace

/// The shared entry (see noise_model.hpp): dispatch + assembly + error
/// diagonal + Cholesky, i.e. everything getCholeskyMatrix does for the
/// full-matrix (non-diagonal) branch. `row_sats`/`row_freqs_mhz` stay
/// empty for CONSTRAIN IFUNC_COV (the reference's ip==NULL path — no MJD
/// gating, no cov2dm) and are the fit-row SAT/frequency lists for -dcf.
CholeskyFactor build_covariance_cholesky(const std::string& source,
                                         const std::vector<double>& x_days,
                                         const std::vector<double>& errors,
                                         const std::vector<double>& row_sats,
                                         const std::vector<double>& row_freqs_mhz,
                                         const std::string& pulsar_name)
{
    const std::size_t n = x_days.size();
    if (errors.size() != n) {
        PHAMETRON_THROW(InvalidState, "covariance model: errors/x size mismatch");
    }
    ScriptContext rows;
    rows.x_days = &x_days;
    rows.sats = &row_sats;
    rows.freqs_mhz = &row_freqs_mhz;
    rows.pulsar_name = pulsar_name;
    rows.n = n;

    std::vector<std::vector<double>> m(n, std::vector<double>(n, 0.0));
    std::vector<std::vector<double>> addend(n, std::vector<double>(n, 0.0));
    read_script(m, addend, source, rows, "", 0.0, 99999.0, 0);

    // getCholeskyMatrix's "Adding errors" step, after the model assembly.
    for (std::size_t i = 0; i < n; ++i) {
        m[i][i] += errors[i] * errors[i];
    }
    return decompose_with_retry(std::move(m));
}

} // namespace phametron
