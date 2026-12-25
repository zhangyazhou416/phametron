// Design matrix assembly — port of TEMPO2's t2Fit_getFitData +
// t2Fit_buildDesignMatrix + the per-parameter column builders.
//
// Column conventions (all verified against the TEMPO2 originals; the
// scalings are observable behaviour — see fitter.hpp):
//
//   x        = bbat - PEPOCH (days)
//   zero     : 1.0
//   F0       : x*86400/F0                       (t2FitFunc_stdFreq k=0)
//   F1       : x^2/2                            (k=1)
//   F2       : x^3/6/1e9                        (k=2)
//   F3..F9   : x^(k+1)/((k+1)!*1e18)            (k=3..9)
//   F10+     : x^(k+1)/((k+1)!/11!/... *1e23)   (k>=10; the original
//              accumulates the 11,12,13... divisors one per order)
//   RAJ/DECJ : t2FitFunc_stdPosition (seconds per radian)
//   PMRA/PMDEC : position derivative * (bbat - POSEPOCH) in days
//   PX       : 0.5*pxconv*(rr - rcos1^2)/AULTSC
//   DM       : 1/(DM_CONST*(freqSSB/1e6)^2) with freqSSB in MHz for
//              chain-site TOAs (TEMPO2's unit inconsistency preserved)
//   binary   : per-model param>=0 branch via
//              BinaryModel::delay_derivative_seconds

#include "phametron/core/units.hpp"
#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/noise_model.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/model/glitch.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/shapelet.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/wave.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>

namespace phametron {

double fit_column_std_freq(const TimingModel& model, double x_days, int k)
{
    // t2FitFunc_stdFreq verbatim (the brake-index branch is dead in TEMPO2:
    // bindex = 0).
    const long_double f0 = model.numeric_or("F0", 0.0L);
    switch (k) {
    case 0:
        return static_cast<double>(x_days * 24.0L * 3600.0L / f0);
    case 1:
        return 0.5 * x_days * x_days;
    case 2:
        return 1.0 / 6.0 * x_days * x_days * x_days / 1.0e9;
    case 3:
        return 1.0 / 24.0 * x_days / 1.0e18 * x_days * x_days * x_days;
    case 4:
        return 1.0 / 120.0 * std::pow(x_days, 5.0) / 1.0e18;
    case 5:
        return 1.0 / 720.0 * std::pow(x_days, 6.0) / 1.0e18;
    case 6:
        return 1.0 / 5040.0 * std::pow(x_days, 7.0) / 1.0e18;
    case 7:
        return 1.0 / 40320.0 * std::pow(x_days, 8.0) / 1.0e18;
    case 8:
        return 1.0 / 362880.0 * std::pow(x_days, 9.0) / 1.0e18;
    case 9:
        return 1.0 / 3628800.0 * std::pow(x_days, 10.0) / 1.0e18;
    case 10:
        return 1.0 / 3628800.0 / 11.0 * std::pow(x_days, 11.0) / 1.0e23;
    case 11:
        return 1.0 / 3628800.0 / 11.0 / 12.0 * std::pow(x_days, 12.0) / 1.0e23;
    case 12:
        return 1.0 / 3628800.0 / 11.0 / 12.0 / 13.0 * std::pow(x_days, 13.0) / 1.0e23;
    default: {
        // The original's best effort at bigger powers.
        long_double value = 1.0 / 3628800.0L / 11.0L / 12.0L / 13.0L / 14.0L;
        value *= std::pow(x_days / static_cast<long double>(k),
                          static_cast<long double>(k + 1))
                 / 1.0e23L;
        return static_cast<double>(value);
    }
    }
}

double fit_column_std_position(const TimingModel& model,
                               const ToaCache& cache,
                               const std::string& canonical_name)
{
    // t2FitFunc_stdPosition verbatim: Earth-direction geometry from
    // earth_ssb, pulsar direction from RAJ/DECJ, per-TOA from the cache.
    double rce[3] = { cache.earth_ssb[0], cache.earth_ssb[1], cache.earth_ssb[2] };
    const double re = std::sqrt(rce[0] * rce[0] + rce[1] * rce[1] + rce[2] * rce[2]);

    // TEMPO2: axy = rce[2]/AULTSC; s = axy/(re/AULTSC); deltae = atan2(s,
    // sqrt(1-s^2)) — the comment asks "why AULT and not AULTSC?" but both
    // cancel in the ratio.
    constexpr double kAuLightSeconds = 499.00478364;
    const double axy = rce[2] / kAuLightSeconds;
    const double s_ratio = axy / (re / kAuLightSeconds);
    const double deltae = std::atan2(s_ratio, std::sqrt(1.0 - s_ratio * s_ratio));
    const double alphae = std::atan2(rce[1], rce[0]);

    const double psrra = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double psrdec = static_cast<double>(model.numeric_or("DECJ", 0.0L));

    const double raj_term =
        re * std::cos(deltae) * std::cos(psrdec) * std::sin(psrra - alphae);
    const double decj_term =
        re
        * (std::cos(deltae) * std::sin(psrdec) * std::cos(psrra - alphae)
           - std::sin(deltae) * std::cos(psrdec));

    // t0 = bbat - POSEPOCH in days (x + PEPOCH - POSEPOCH, with x = bbat -
    // PEPOCH).
    const long_double posepoch = model.position_reference_epoch().days;
    const long_double t0_ld = cache.barycentric_arrival_time.days - posepoch;
    const double t0 = static_cast<double>(t0_ld);

    if (canonical_name == "RAJ")
        return raj_term;
    if (canonical_name == "DECJ")
        return decj_term;
    if (canonical_name == "PMRA")
        return raj_term * t0;
    if (canonical_name == "PMDEC")
        return decj_term * t0;
    if (canonical_name == "PMRA2")
        return raj_term * t0 * t0 / 2.0;
    if (canonical_name == "PMDEC2")
        return decj_term * t0 * t0 / 2.0;
    if (canonical_name == "PX") {
        // t2FitFunc_stdPosition's PX branch (the DSHK-link extension —
        // PX linked from DSHK — is not ported; parameter links arrive with
        // the constraints work).
        constexpr double pxconv = 1.74532925199432958E-2 / 3600.0e3;
        // rca = earth_ssb + observatory_earth; observatory_earth is zero for
        // '@'/'coe' (real-site values join in M2b).
        const double rca[3] = { cache.earth_ssb[0],
                                cache.earth_ssb[1],
                                cache.earth_ssb[2] };
        const double rr = rca[0] * rca[0] + rca[1] * rca[1] + rca[2] * rca[2];
        const double rcos1 = cache.psr_position[0] * rca[0]
                             + cache.psr_position[1] * rca[1]
                             + cache.psr_position[2] * rca[2];
        return 0.5 * pxconv * (rr - rcos1 * rcos1) / 499.00478364;
    }
    if (canonical_name == "DSHK") {
        // t2fit_position.C param_dshk: t0 = (bbat - POSEPOCH)*86400 s;
        // dResidual/dDSHK = t0^2/2/c * (PMRA^2+PMDEC^2)*mas_yr2rad_s^2 * kpc2m.
        constexpr long_double kKpcToMetres = 3.08568025e19L;
        constexpr long_double kMasPerYearToRadPerSec = 1.536281850e-16L;
        const long_double t0_seconds = t0_ld * 86400.0L;
        const long_double pmra = model.numeric_or("PMRA", 0.0L);
        const long_double pmdec = model.numeric_or("PMDEC", 0.0L);
        return static_cast<double>(
            t0_seconds * t0_seconds / 2.0L / kSpeedOfLight
            * (pmra * pmra * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec
               + pmdec * pmdec * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec)
            * kKpcToMetres);
    }
    return 0.0;
}

// The DM column builder needs the same SolarWindInput geometry as the
// delay path; it is implemented in the pipeline translation unit where
// those helpers live.
double fit_column_std_dm(const ToaCache& cache)
{
    // t2FitFunc_stdDm k=0: 1/(DM_CONST * (freqSSB/1e6)^2) with the LEGACY
    // DM_CONST = 2.41e-4 (tempo2.h:116) — not DM_CONST_SI, which belongs to
    // the solar-wind path. freq==0 means infinite frequency: no column.
    constexpr double kDmConstLegacy = 2.41e-4;
    if (cache.freq_ssb_hz == 0.0) {
        return 0.0;
    }
    const double freq_mhz = cache.freq_ssb_hz / 1.0e6;
    return 1.0 / (kDmConstLegacy * freq_mhz * freq_mhz);
}

/// t2FitFunc_stdDm for the DM1..DM9 derivative columns (k >= 1,
/// t2fit_stdFitFuncs.C:199-215):
///   1/(DM_CONST * pow(freqSSB/1e6, 2)) * pow(yrs, k) / series_factor
/// where yrs = (sat - DMEPOCH)/365.25 (the long-double difference promoted,
/// truncated to double like the reference) and series_factor = k! for
/// TAYLOR, 1 for POLY (DM_SERIES). All double arithmetic, like the
/// reference.
double fit_column_std_dm_k(const TimingModel& model,
                           const ToaInput& toa,
                           const ToaCache& cache,
                           int k)
{
    constexpr double kDmConstLegacy = 2.41e-4;
    if (cache.freq_ssb_hz == 0.0) {
        return 0.0;
    }
    const double freq_mhz = cache.freq_ssb_hz / 1.0e6;
    const long_double dm_epoch = model.numeric_or("DMEPOCH", 0.0L);
    const double yrs =
        static_cast<double>((toa.site_arrival_time.days - dm_epoch) / 365.25L);
    double series_factor = 1.0;
    if (!model.config().dm_series_poly) {
        for (int i = 1; i <= k; ++i) {
            series_factor *= i;
        }
    }
    return 1.0 / (kDmConstLegacy * std::pow(freq_mhz, 2.0)) * std::pow(yrs, k)
           / series_factor;
}

/// t2FitFunc_dmsinusoids (t2fit_dmother.C:46-59): the annual DM sinusoid
/// column — long-double 1/(DM_CONST·pow(freqSSB/1e6, 2)) times
/// sin/cos(2·pi/365.25·(sat − DMEPOCH)) (long-double trig; DMEPOCH defaults
/// to PEPOCH through the read_par_file copyParam).
double dm_sinusoid_column(const TimingModel& model,
                          const ToaInput& toa,
                          const ToaCache& cache,
                          bool is_sin)
{
    const double freq_mhz = cache.freq_ssb_hz / 1.0e6;
    const long_double dm_epoch = model.numeric_or("DMEPOCH", 0.0L);
    const long_double arg = static_cast<long double>(2.0 * M_PI / 365.25)
                            * (toa.site_arrival_time.days - dm_epoch);
    const long_double trig = is_sin ? std::sin(arg) : std::cos(arg);
    const long_double base = 1.0L
                             / (static_cast<long double>(2.41e-4)
                                * std::pow(static_cast<long double>(freq_mhz), 2.0L));
    return static_cast<double>(base * trig);
}

/// t2fit.C 899-902: an unset START/FINISH bound becomes the data-span
/// value, stored as a set parameter (fit flag cleared) so -outpar and the
/// glitch gate see the effective range.
ParameterValue*
write_back_bound(TimingModel& model, const char* name, long_double effective)
{
    ParameterValue* slot = model.find_parameter(name);
    if (slot != nullptr) {
        slot->value = effective;
        slot->is_set = true;
        return slot;
    }
    ParameterValue fresh;
    fresh.name = name;
    fresh.value = effective;
    fresh.is_set = true; // paramSet = 1
    fresh.fit_flag = 0;
    model.set_parameter(std::move(fresh));
    return model.find_parameter(name);
}

// ---------------------------------------------------------------------------
// TempoNest Fourier-GP columns + Gaussian-prior constraints
// (t2Fit_fillFitInfo's nestlike section + t2FitFunc_nestlike_red +
// constraints_nestlike_red, verbatim; f1yr is the reference file's
// seconds-per-year constant 1/3.16e7 — deliberately not 365.25 days).
// ---------------------------------------------------------------------------

constexpr double kFourierF1yr = 1.0 / 3.16e7;
constexpr double kDmConstNestlike = 2.41e-4; // legacy DM_CONST (tempo2.h:116)

double legendre_poly(double x, int n)
{
    switch (n) {
    case 0:
        return 1.0;
    case 1:
        return x;
    case 2:
        return 0.5 * (3 * x * x - 1);
    case 3:
        return 0.5 * (5 * x * x * x - 3 * x);
    default:
        return 0.0; // t2fit_nestlike supports orders 0..3 only
    }
}

/// t2FitFunc_nestlike_red's frequency ladder: TNRedC linear harmonics at
/// flow*(k+1)/Tspan, then TNRed_log_freqs log-spaced modes.
double nestlike_red_freq(const NoiseParameters& noise, int k, double maxtspan)
{
    const double red_flow = std::pow(10.0, noise.tn_red_flow);
    if (k >= noise.tn_red_c) { // log freq zone
        const int subharm = k - noise.tn_red_c + 1;
        const double freq0 = red_flow * (1.0 / maxtspan);
        return freq0 * std::pow(noise.tn_red_log_factor, -subharm);
    }
    return red_flow * (static_cast<double>(k) + 1.0) / maxtspan;
}

/// t2FitFunc_nestlike_red_dm's ladder: no FLow factor, flow = 1/Tspan.
double nestlike_dm_freq(const NoiseParameters& noise, int k, double maxtspan)
{
    if (k >= noise.tn_dm_c) {
        const int subharm = k - noise.tn_dm_c + 1;
        const double freq0 = 1.0 / maxtspan;
        return freq0 * std::pow(noise.tn_dm_log_factor, -subharm);
    }
    return (static_cast<double>(k) + 1.0) / maxtspan;
}

/// computePolySubtractCoeffs port (t2fit_nestlike.C:37-113): best-fit
/// Legendre coefficients of the pure trig basis over ALL observations
/// (deleted included — the original loops i < psr->nobs), by normal
/// equations + Gauss-Jordan with partial pivoting. Recomputed fresh per
/// column build; the original caches per (pulsar, k, label) but the values
/// are a deterministic function of the same inputs.
void legendre_subtract_coeffs(const std::vector<ToaInput>& toas,
                              const std::vector<ToaCache>& caches,
                              double freq,
                              bool is_cos,
                              double alpha,
                              double beta,
                              double pepoch,
                              int max_order,
                              double c[4])
{
    for (int n = 0; n < 4; ++n) {
        c[n] = 0.0;
    }
    const int n = static_cast<int>(toas.size());
    if (n < 2 || alpha == 0.0) {
        return;
    }
    max_order = max_order < 0 ? 0 : max_order > 3 ? 3 : max_order;
    const int nfit = max_order + 1;

    std::vector<double> xi(n);
    std::vector<double> f(n);
    for (int i = 0; i < n; ++i) {
        const double xj =
            static_cast<double>(caches[i].barycentric_arrival_time.days) - pepoch;
        xi[i] = (xj - beta) / alpha;
        f[i] =
            is_cos ? std::cos(2.0 * M_PI * freq * xj) : std::sin(2.0 * M_PI * freq * xj);
    }

    double ata[4][4] = { { 0 } };
    double atf[4] = { 0 };
    for (int i = 0; i < n; ++i) {
        double p[4];
        for (int j = 0; j < nfit; ++j) {
            p[j] = legendre_poly(xi[i], j);
        }
        for (int j = 0; j < nfit; ++j) {
            atf[j] += p[j] * f[i];
            for (int l = 0; l < nfit; ++l) {
                ata[j][l] += p[j] * p[l];
            }
        }
    }

    double aug[4][5] = { { 0 } };
    for (int j = 0; j < nfit; ++j) {
        for (int l = 0; l < nfit; ++l) {
            aug[j][l] = ata[j][l];
        }
        aug[j][nfit] = atf[j];
    }
    for (int col = 0; col < nfit; ++col) {
        int pivot = col;
        for (int row = col + 1; row < nfit; ++row) {
            if (std::fabs(aug[row][col]) > std::fabs(aug[pivot][col])) {
                pivot = row;
            }
        }
        for (int l = 0; l <= nfit; ++l) {
            std::swap(aug[col][l], aug[pivot][l]);
        }
        if (std::fabs(aug[col][col]) < 1e-14) {
            continue; // singular column
        }
        const double inv = 1.0 / aug[col][col];
        for (int row = 0; row < nfit; ++row) {
            if (row == col) {
                continue;
            }
            const double factor = aug[row][col] * inv;
            for (int l = col; l <= nfit; ++l) {
                aug[row][l] -= factor * aug[col][l];
            }
        }
        for (int l = col + 1; l <= nfit; ++l) {
            aug[col][l] *= inv;
        }
        aug[col][col] = 1.0;
    }
    for (int j = 0; j < nfit; ++j) {
        c[j] = aug[j][nfit];
    }
}

double nestlike_red_column(const TimingModel& model,
                           const NoiseParameters& noise,
                           const std::vector<ToaInput>& toas,
                           const std::vector<ToaCache>& caches,
                           int k,
                           bool is_cos,
                           double x);
double nestlike_dm_column(const TimingModel& model,
                          const NoiseParameters& noise,
                          int k,
                          bool is_cos,
                          double x,
                          double freq_ssb);
double nestlike_red_prior(const NoiseParameters& noise, int k, double maxtspan);
double nestlike_dm_prior(const NoiseParameters& noise, int k, double maxtspan);

/// One Fourier basis kind: red noise (seconds) or its DM analogue.
enum class FourierKind { Red, Dm };

/// Column basis value for (kind, k, sin/cos) at one TOA row.
double nestlike_column_value(FourierKind kind,
                             const TimingModel& model,
                             const NoiseParameters& noise,
                             const std::vector<ToaInput>& toas,
                             const std::vector<ToaCache>& caches,
                             int k,
                             bool is_cos,
                             double x,
                             double freq_ssb_hz)
{
    if (kind == FourierKind::Dm) {
        return nestlike_dm_column(model, noise, k, is_cos, x, freq_ssb_hz);
    }
    return nestlike_red_column(model, noise, toas, caches, k, is_cos, x);
}

/// Gaussian-prior weight 1/sqrt(rho) of harmonic k.
double nestlike_prior_weight(FourierKind kind,
                             const NoiseParameters& noise,
                             int k,
                             double maxtspan)
{
    return kind == FourierKind::Dm ? nestlike_dm_prior(noise, k, maxtspan)
                                   : nestlike_red_prior(noise, k, maxtspan);
}

/// Append one row to the augmented system: RHS = 0 (constraintValue), the
/// matched column carrying the prior weight.
void append_prior_row(DesignMatrix& design, int matched_column, double weight)
{
    design.residuals.push_back(0.0);
    design.errors.push_back(1.0);
    design.x_days.push_back(0.0);
    design.observation_indices.push_back(SIZE_MAX);
    const int nparams = static_cast<int>(design.columns.size());
    for (int j = 0; j < nparams; ++j) {
        design.columns[static_cast<std::size_t>(j)].values.push_back(
            j == matched_column ? weight : 0.0);
    }
}

/// Flag-name match for the TNGroupNoise gate: pham stores .tim flag names
/// without the leading '-', spec lines keep it — the same equality relation
/// flag_id_matches gives model/noise.cpp (local copy: anonymous-namespace
/// there).
bool tn_group_flag_matches(const std::string& toa_flag_name, const std::string& spec_id)
{
    std::string spec = spec_id;
    if (!spec.empty() && spec.front() == '-') {
        spec.erase(0, 1);
    }
    return toa_flag_name == spec;
}

/// --- TNChrom / SWGP / TNBand / TNGroup --------------------------------------
/// t2FitFunc_nestlike_red_chrom / _swgp / _band / _group and their
/// constraints_nestlike_* priors (all verbatim). The four families share the
/// harmonic ladder freq = (ichan+1)/maxtspan and differ in the per-TOA gate.

/// t2FitFunc_nestlike_red_chrom: the harmonic trig divided by
/// (freqSSB/1.4 GHz)^TNChromIdx, with the TNsubtractPoly&2 Legendre
/// orthogonalisation (order from TNsubtractPoly bits 24-31) against the
/// chromatic frequency ladder.
double tn_chrom_column(const TimingModel& model,
                       const NoiseParameters& noise,
                       const std::vector<ToaInput>& toas,
                       const std::vector<ToaCache>& caches,
                       int k,
                       bool is_cos,
                       double x,
                       std::size_t obs)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    double freq = 0;
    if (k >= noise.tn_chrom_c) { // log-frequency zone
        const int subharm = k - noise.tn_chrom_c + 1;
        freq = (1.0 / maxtspan) * std::pow(noise.tn_chrom_log_factor, -subharm);
    } else {
        freq = (static_cast<double>(k) + 1.0) / maxtspan;
    }
    double trig =
        is_cos ? std::cos(2.0 * M_PI * freq * x) : std::sin(2.0 * M_PI * freq * x);
    if ((noise.tn_subtract_poly & 2) != 0U) {
        const double pepoch = static_cast<double>(model.numeric_or("PEPOCH", 0.0L));
        const double a = static_cast<double>(model.numeric_or("START", 0.0L)) - pepoch;
        const double b = static_cast<double>(model.numeric_or("FINISH", 0.0L)) - pepoch;
        const double alpha = (b - a) / 2.0;
        const double beta = (b + a) / 2.0;
        const int order = static_cast<int>((noise.tn_subtract_poly >> 24) & 0xFFULL);
        double c[4];
        legendre_subtract_coeffs(toas,
                                 caches,
                                 freq,
                                 is_cos,
                                 alpha,
                                 beta,
                                 pepoch,
                                 order,
                                 c);
        if (alpha != 0.0) {
            const double xi_val = (x - beta) / alpha;
            for (int n = 0; n < 4; ++n) {
                trig -= c[n] * legendre_poly(xi_val, n);
            }
        }
    }
    // The chromatic prefactor: freqSSB (Hz; '@' TOAs carry MHz — the same
    // reference unit quirk the DM nestlike column has).
    const double freq_ssb = caches[obs].freq_ssb_hz;
    return trig / std::pow(freq_ssb / 1.4e9, noise.tn_chrom_idx);
}

/// constraints_nestlike_red_chrom: the red prior's ladder/df structure with
/// the chromatic amplitude — the spectral exponent is TNChromGam (the
/// reference names it ChromIndex here; the COLUMN exponent is TNChromIdx).
double tn_chrom_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    const double chrom_amp = std::pow(10.0, noise.tn_chrom_amp);
    const double chrom_index = noise.tn_chrom_gam;
    const double chrom_flow = 1.0;
    const double freq0 = chrom_flow * (1.0 / maxtspan);
    double freq = (static_cast<double>(k) + 1.0) / maxtspan;
    double df = freq0 / 86400.0; // per second
    if (k == 0 && noise.tn_chrom_log_freqs > 0) {
        df = (freq - freq0 * std::pow(noise.tn_chrom_log_factor, -1)) / 86400.0;
    }
    if (k >= noise.tn_chrom_c) { // log-frequency zone
        const int subharm = k - noise.tn_chrom_c + 1;
        freq = freq0 * std::pow(noise.tn_chrom_log_factor, -subharm);
        if (subharm == noise.tn_chrom_log_freqs) {
            df = freq / 86400.0;
        } else {
            df = (freq - freq0 * std::pow(noise.tn_chrom_log_factor, -subharm - 1))
                 / 86400.0;
        }
    }
    const double rho = (chrom_amp * chrom_amp) / 12.0 / (M_PI * M_PI)
                       * std::pow(kFourierF1yr, -3.0)
                       * std::pow(freq * 365.25, -chrom_index) * df;
    return 1.0 / std::sqrt(rho);
}

/// constraints_nestlike_swgp: the enterprise-form power-law prior
/// (1/(12 pi^2)) on the harmonic coefficients; the solar-wind geometry
/// lives in the column, not the prior.
double tn_swgp_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    const double sw_amp = std::pow(10.0, noise.swgp_amp);
    const double sw_index = noise.swgp_gam;
    const double freq = (static_cast<double>(k) + 1.0) / maxtspan;
    const double df = (1.0 / maxtspan) / 86400.0;
    const double rho = (sw_amp * sw_amp) / 12.0 / (M_PI * M_PI)
                       * std::pow(kFourierF1yr, -3.0) * std::pow(freq * 365.25, -sw_index)
                       * df;
    return 1.0 / std::sqrt(rho);
}

/// constraints_nestlike_band: the band prior adds an extra
/// /(maxtspan*86400) to the red shape ("Copied from LL's code MJK2016").
double tn_band_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    // Locate the band owning global coefficient k.
    int iband = 0;
    int ichan = k;
    while (iband < static_cast<int>(noise.band.size())
           && ichan >= noise.band[static_cast<std::size_t>(iband)].c) {
        ichan -= noise.band[static_cast<std::size_t>(iband)].c;
        ++iband;
    }
    const NoiseParameters::BandNoiseSpec& spec = noise.band[static_cast<std::size_t>(
        std::min(iband, static_cast<int>(noise.band.size()) - 1))];
    const double band_amp = std::pow(10.0, spec.amp);
    const double band_spec = spec.gam;
    const double freq = (static_cast<double>(ichan) + 1.0) / maxtspan;
    const double rho = (band_amp * band_amp / 12.0 / (M_PI * M_PI))
                       * std::pow(kFourierF1yr, -3.0)
                       * std::pow(freq * 365.25, -band_spec) / (maxtspan * 24 * 60 * 60);
    return 1.0 / std::sqrt(rho);
}

/// constraints_nestlike_group: the same shape as the band prior over the
/// flag-selected groups.
double tn_group_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    int igroup = 0;
    int ichan = k;
    while (igroup < static_cast<int>(noise.group.size())
           && ichan >= noise.group[static_cast<std::size_t>(igroup)].c) {
        ichan -= noise.group[static_cast<std::size_t>(igroup)].c;
        ++igroup;
    }
    const NoiseParameters::GroupNoiseSpec& spec = noise.group[static_cast<std::size_t>(
        std::min(igroup, static_cast<int>(noise.group.size()) - 1))];
    const double group_amp = std::pow(10.0, spec.amp);
    const double group_spec = spec.gam;
    const double freq = (static_cast<double>(ichan) + 1.0) / maxtspan;
    const double rho = (group_amp * group_amp / 12.0 / (M_PI * M_PI))
                       * std::pow(kFourierF1yr, -3.0)
                       * std::pow(freq * 365.25, -group_spec) / (maxtspan * 24 * 60 * 60);
    return 1.0 / std::sqrt(rho);
}

/// Generic family appender for the four new TN families: `count` harmonic
/// columns (sin k, cos k) valued by `basis`, then interleaved prior rows
/// valued by `prior` — the same layout append_fourier_family gives the
/// red/dm families.
void append_tn_family(
    DesignMatrix& design,
    const TimingModel& model,
    const NoiseParameters& noise,
    const std::vector<ToaInput>& toas,
    const std::vector<ToaCache>& caches,
    double pepoch,
    const char* sin_name,
    const char* cos_name,
    int count,
    const std::function<double(std::size_t obs, int k, bool is_cos, double x)>& basis,
    const std::function<double(int k)>& prior)
{
    const std::size_t nfit = design.data_row_count();
    const std::size_t existing_rows = design.residuals.size();
    const char* names[2] = { sin_name, cos_name };
    const int base_column = static_cast<int>(design.columns.size());
    for (int which = 0; which < 2; ++which) {
        for (int k = 0; k < count; ++k) {
            FitColumn column;
            column.parameter_name = names[which];
            column.element = k;
            column.values.assign(existing_rows, 0.0);
            for (std::size_t row = 0; row < nfit; ++row) {
                const std::size_t obs = design.observation_indices[row];
                const double x = static_cast<double>(
                    caches[obs].barycentric_arrival_time.days - pepoch);
                column.values[row] = basis(obs, k, which == 1, x);
            }
            design.columns.push_back(std::move(column));
        }
    }
    for (int k = 0; k < count; ++k) {
        const double weight = prior(k);
        append_prior_row(design, base_column + k, weight);         // sin k
        append_prior_row(design, base_column + count + k, weight); // cos k
    }
    (void)model;
    (void)noise;
    (void)toas;
}

/// Append one Fourier family: sin columns k=0..count-1, then cos columns
/// k=0..count-1 (t2Fit_fillFitInfo_INNER's enum walk), then one prior row
/// per amplitude (sin k, cos k interleaved — fillFitInfo's constraint
/// order). Column order matters: the SVD rounding depends on it.
void append_fourier_family(DesignMatrix& design,
                           FourierKind kind,
                           const TimingModel& model,
                           const NoiseParameters& noise,
                           const std::vector<ToaInput>& toas,
                           const std::vector<ToaCache>& caches,
                           const std::vector<std::size_t>& observation_indices,
                           double pepoch,
                           const char* sin_name,
                           const char* cos_name,
                           int count,
                           double maxtspan)
{
    // Basis values cover the DATA rows only — observation_indices already
    // includes earlier families' constraint rows, so the count comes from
    // the design, not from the index list.
    const std::size_t nfit = design.data_row_count();
    // Rows added by earlier families' constraint rows carry no coupling to
    // this family — the new columns must span the full current row count.
    const std::size_t existing_rows = design.residuals.size();
    const char* names[2] = { sin_name, cos_name };
    const int base_column = static_cast<int>(design.columns.size());
    for (int which = 0; which < 2; ++which) {
        for (int k = 0; k < count; ++k) {
            FitColumn column;
            column.parameter_name = names[which];
            column.element = k;
            column.values.assign(existing_rows, 0.0);
            for (std::size_t row = 0; row < nfit; ++row) {
                const std::size_t obs = observation_indices[row];
                const double x = static_cast<double>(
                    caches[obs].barycentric_arrival_time.days - pepoch);
                column.values[row] = nestlike_column_value(kind,
                                                           model,
                                                           noise,
                                                           toas,
                                                           caches,
                                                           k,
                                                           which == 1,
                                                           x,
                                                           caches[obs].freq_ssb_hz);
            }
            design.columns.push_back(std::move(column));
        }
    }
    for (int k = 0; k < count; ++k) {
        const double weight = nestlike_prior_weight(kind, noise, k, maxtspan);
        append_prior_row(design, base_column + k, weight);         // sin k
        append_prior_row(design, base_column + count + k, weight); // cos k
    }
}

/// Append the ECORR/TNSECORR jitter columns in first-encounter order over the
/// fit rows (t2fit.C's "ECORR parameters" / "TNSECORR" blocks). Each column
/// carries 1.0 on the fit rows whose TOA belongs to the group and 0.0
/// elsewhere (including earlier Fourier-constraint rows). Returns the
/// (group id, column index) pairs so the constraint rows can be appended
/// after the DM Fourier family — matching the reference column/constraint
/// order (param_jitter sits between param_red_cos and param_red_dm_sin).
std::vector<std::pair<int, int>> append_ecorr_jitter_columns(DesignMatrix& design,
                                                             const NoiseParameters& noise,
                                                             std::size_t nfit)
{
    std::vector<int> groups;
    for (std::size_t row = 0; row < nfit; ++row) {
        const std::size_t obs = design.observation_indices[row];
        const int group = noise.tn_jitter_group[obs];
        if (group < 0) {
            continue;
        }
        if (std::find(groups.begin(), groups.end(), group) == groups.end()) {
            groups.push_back(group);
        }
    }
    std::vector<std::pair<int, int>> columns;
    const std::size_t existing_rows = design.residuals.size();
    for (const int group : groups) {
        FitColumn column;
        column.parameter_name = "JITTER";
        column.element = group;
        column.values.assign(existing_rows, 0.0);
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            if (noise.tn_jitter_group[obs] == group) {
                column.values[row] = 1.0;
            }
        }
        columns.emplace_back(group, static_cast<int>(design.columns.size()));
        design.columns.push_back(std::move(column));
    }
    return columns;
}

/// Append the ECORR/TNSECORR prior rows (constraints_nestlike_jitter):
/// one row per group pinning the jitter parameter to zero with weight
/// 1e6 / ecorrval (ecorrval in microseconds, so the weight is 1/sigma in
/// seconds). The representative TOA is the first non-deleted observation
/// of the group; the TNSECORR scaling reads its -tobs flag.
void append_ecorr_jitter_constraints(DesignMatrix& design,
                                     const NoiseParameters& noise,
                                     const std::vector<ToaInput>& toas,
                                     const std::vector<std::pair<int, int>>& columns)
{
    for (const auto& [group, column_index] : columns) {
        std::size_t representative = toas.size();
        for (std::size_t i = 0; i < toas.size(); ++i) {
            if (!toas[i].is_deleted && noise.tn_jitter_group[i] == group) {
                representative = i;
                break;
            }
        }
        if (representative == toas.size()) {
            PHAMETRON_THROW(InvalidState,
                            "No unique TNECORR/TNSECORR selector for jitter group {}",
                            group);
        }
        const double ecorrval = ecorr_jitter_value_us(noise, toas[representative], group);
        append_prior_row(design, column_index, 1.0e6 / ecorrval);
    }
}

/// t2FitFunc_nestlike_red verbatim: trig basis (optionally orthogonalised
/// against the fitted Legendre orders when TNsubtractPoly&2).
double nestlike_red_column(const TimingModel& model,
                           const NoiseParameters& noise,
                           const std::vector<ToaInput>& toas,
                           const std::vector<ToaCache>& caches,
                           int k,
                           bool is_cos,
                           double x)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    const double freq = nestlike_red_freq(noise, k, maxtspan);
    double trig =
        is_cos ? std::cos(2.0 * M_PI * freq * x) : std::sin(2.0 * M_PI * freq * x);
    if ((noise.tn_subtract_poly & 2) != 0U) {
        const double pepoch = static_cast<double>(model.numeric_or("PEPOCH", 0.0L));
        const double a = static_cast<double>(model.numeric_or("START", 0.0L)) - pepoch;
        const double b = static_cast<double>(model.numeric_or("FINISH", 0.0L)) - pepoch;
        const double alpha = (b - a) / 2.0;
        const double beta = (b + a) / 2.0;
        const int order = static_cast<int>((noise.tn_subtract_poly >> 8) & 0xFFULL);
        double c[4];
        legendre_subtract_coeffs(toas,
                                 caches,
                                 freq,
                                 is_cos,
                                 alpha,
                                 beta,
                                 pepoch,
                                 order,
                                 c);
        if (alpha != 0.0) {
            const double xi_val = (x - beta) / alpha;
            for (int n = 0; n < 4; ++n) {
                trig -= c[n] * legendre_poly(xi_val, n);
            }
        }
    }
    return trig;
}

/// t2FitFunc_nestlike_red_dm verbatim: same basis, no FLow, divided by
/// DM_CONST*1e-12*freqSSB^2 — freqSSB taken RAW (no /1e6; unlike the
/// standard DM column, the nestlike DM divisor keeps the observatory
/// path's own units, MHz on '@' TOAs and Hz on chain TOAs).
double nestlike_dm_column(const TimingModel& model,
                          const NoiseParameters& noise,
                          int k,
                          bool is_cos,
                          double x,
                          double freq_ssb)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    const double freq = nestlike_dm_freq(noise, k, maxtspan);
    const double trig =
        is_cos ? std::cos(2.0 * M_PI * freq * x) : std::sin(2.0 * M_PI * freq * x);
    const double kappa = kDmConstNestlike * 1e-12;
    return trig / (kappa * freq_ssb * freq_ssb);
}

/// constraints_nestlike_red verbatim: the Gaussian-prior weight
/// 1/sqrt(rho) of harmonic k, including the log-zone df cases, the corner
/// frequency, the second power law and the quasi-periodic term.
double nestlike_red_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    const double red_flow = std::pow(10.0, noise.tn_red_flow);
    const double freq0 = red_flow * (1.0 / maxtspan);
    double freq = freq0 * (static_cast<double>(k) + 1.0);
    double df = red_flow / (maxtspan * 86400.0); // per second

    const double red_amp = std::pow(10.0, noise.tn_red_amp);
    const double red_index = noise.tn_red_gam;
    const double red_amp2 = std::pow(10.0, noise.tn_red_amp2);
    const double red_index2 = noise.tn_red_gam2;
    const bool have2powerlaw = noise.tn_red_amp2 != 0;
    if (k == 0 && noise.tn_red_log_freqs > 0) {
        df = (freq - freq0 * std::pow(noise.tn_red_log_factor, -1)) / 86400.0;
    }
    if (k >= noise.tn_red_c) { // log freq zone
        const int subharm = k - noise.tn_red_c + 1;
        freq = freq0 * std::pow(noise.tn_red_log_factor, -subharm);
        if (subharm == noise.tn_red_log_freqs) {
            df = freq / 86400.0; // difference from zero
        } else {
            df = (freq - freq0 * std::pow(noise.tn_red_log_factor, -subharm - 1))
                 / 86400.0;
        }
    }
    double rho;
    if (noise.tn_red_corner > 0) {
        const double red_corner = noise.tn_red_corner / maxtspan;
        rho = std::pow((1 + (std::pow((1.0 / 365.25) / red_corner, red_index / 2))), 2)
              * (red_amp * red_amp / 12.0 / (M_PI * M_PI))
              / std::pow((1 + (std::pow(freq / red_corner, red_index / 2))), 2) * df
              * std::pow(kFourierF1yr, -3.0);
        if (have2powerlaw) {
            rho +=
                std::pow((1 + (std::pow((1.0 / 365.25) / red_corner, red_index2 / 2))), 2)
                * (red_amp2 * red_amp2 / 12.0 / (M_PI * M_PI))
                / std::pow((1 + (std::pow(freq / red_corner, red_index2 / 2))), 2) * df
                * std::pow(kFourierF1yr, -3.0);
        }
    } else {
        rho = (red_amp * red_amp / 12.0 / (M_PI * M_PI)) * std::pow(kFourierF1yr, -3.0)
              * std::pow(freq * 365.25, -red_index) * df;
        if (have2powerlaw) {
            rho += (red_amp2 * red_amp2 / 12.0 / (M_PI * M_PI))
                   * std::pow(kFourierF1yr, -3.0) * std::pow(freq * 365.25, -red_index2)
                   * df;
        }
    }
    if (noise.tn_qp_period > 0) {
        const double qp_f0 = 1.0 / noise.tn_qp_period;
        double log_p_qp = noise.tn_qp_ratio
                          + std::log10((red_amp * red_amp / 12.0 / (M_PI * M_PI))
                                       * std::pow(kFourierF1yr, -3.0)
                                       * std::pow(qp_f0 * 365.25, -red_index) * df);
        if (have2powerlaw) {
            log_p_qp += std::log10((red_amp2 * red_amp2 / 12.0 / (M_PI * M_PI))
                                   * std::pow(kFourierF1yr, -3.0)
                                   * std::pow(qp_f0 * 365.25, -red_index2) * df);
        }
        // qp_term_cutoff (constraints_nestlike.C:7-18)
        const double a = std::pow(10.0, log_p_qp);
        const double sig_f0 = std::fmax(qp_f0 * noise.tn_qp_sig, 0.5 * df);
        double qp = 0.0;
        if (freq > 0.5 * (qp_f0 - std::sqrt(qp_f0 * qp_f0 - 16 * sig_f0 * sig_f0))) {
            for (int ih = 1; ih <= 10; ++ih) {
                qp += a * std::exp(-(ih - 1) / noise.tn_qp_lam)
                      * std::exp(-std::pow(freq - qp_f0 * ih, 2)
                                 / (2 * std::pow(ih * sig_f0, 2)))
                      / ih;
            }
        }
        rho += std::pow(freq / qp_f0, -4) * qp;
    }
    return 1.0 / std::sqrt(rho);
}

/// constraints_nestlike_red_dm verbatim (no corner, no second power law,
/// no 12pi^2 in rho).
double nestlike_dm_prior(const NoiseParameters& noise, int k, double maxtspan)
{
    const double dm_amp = std::pow(10.0, noise.tn_dm_amp);
    double freq = (static_cast<double>(k) + 1.0) / maxtspan;
    const double freq0 = 1.0 / maxtspan;
    const double dm_index = noise.tn_dm_gam;
    double df = freq0 / 86400.0;
    if (k == 0 && noise.tn_dm_log_freqs > 0) {
        df = (freq - freq0 * std::pow(noise.tn_dm_log_factor, -1)) / 86400.0;
    }
    if (k >= noise.tn_dm_c) {
        const int subharm = k - noise.tn_dm_c + 1;
        freq = freq0 * std::pow(noise.tn_dm_log_factor, -subharm);
        if (subharm == noise.tn_dm_log_freqs) {
            df = freq / 86400.0;
        } else {
            df =
                (freq - freq0 * std::pow(noise.tn_dm_log_factor, -subharm - 1)) / 86400.0;
        }
    }
    const double rho = (dm_amp * dm_amp) * std::pow(kFourierF1yr, -3)
                       * std::pow(freq * 365.25, -dm_index) * df;
    return 1.0 / std::sqrt(rho);
}

// ---------------------------------------------------------------------------
// Column dispatch — t2fit.C fillFitInfo's param->derivative switch, shaped
// as a name -> family -> per-row value function table.
// ---------------------------------------------------------------------------

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c));
    });
}

ColumnFamily fit_column_family(const std::string& name)
{
    // WAVE_OM / DMMODEL are gate parameters: their fit flags enable the
    // fitwaves / table columns (dedicated blocks below), never columns of
    // their own.
    if (name == "WAVE_OM" || name == "DMMODEL" || name == "IFUNC" || name == "NE_SW_IFUNC"
        || name == "GW_SINGLE" || name == "TEL_DX" || name == "TEL_DY" || name == "TEL_DZ"
        || name == "START" || name == "FINISH" || name == "ELONG" || name == "ELAT"
        || name == "PMELONG" || name == "PMELAT") {
        // Range markers / read-time-converted values: no columns (START/
        // FINISH are "not actually fitted for", t2fit.C; ELONG family is
        // converted to RAJ/DECJ at read time).
        return ColumnFamily::Marker;
    }
    if (name.rfind("JUMP", 0) == 0 && all_digits(name.substr(4))) {
        return ColumnFamily::Jump;
    }
    if (name.rfind("FDJUMP", 0) == 0 && all_digits(name.substr(6))) {
        return ColumnFamily::FdJump;
    }
    if (name.rfind("DMX_", 0) == 0 && name.size() == 8 && all_digits(name.substr(4))) {
        return ColumnFamily::Dmx;
    }
    if (parse_glitch_parameter(name).kind != GlitchParamKind::None) {
        return ColumnFamily::Glitch;
    }
    return ColumnFamily::Std; // F*/positions/DM + binary params (value-side
                              // throws when neither applies)
}

/// The pulsar unit vector the TEL columns multiply: cache.psr_position for
/// chain sites; for barycentric '@' TOAs (where the solar-system stage is
/// skipped and psr_position stays zero) the reference's posPulsar is
/// rebuilt from RAJ/DECJ directly (vectorPulsar.C has no PM term).
const double* tel_pulsar_vector(const ColumnContext& ctx, double fallback[3])
{
    if (ctx.cache.psr_position[0] != 0.0 || ctx.cache.psr_position[1] != 0.0
        || ctx.cache.psr_position[2] != 0.0) {
        return ctx.cache.psr_position;
    }
    const double ra = static_cast<double>(ctx.model.numeric_or("RAJ", 0.0L));
    const double dec = static_cast<double>(ctx.model.numeric_or("DECJ", 0.0L));
    fallback[0] = std::cos(ra) * std::cos(dec);
    fallback[1] = std::sin(ra) * std::cos(dec);
    fallback[2] = std::sin(dec);
    return fallback;
}

/// TELX/TELY/TELZ (t2FitFunc_telPos): the Maclaurin terms of the telescope
/// position for the STL_FBAT satellite sites — term k in 0..3 multiplies
/// posPulsar[axis] by dt^(k+1)/(k+1)! with dt = bbat - TELEPOCH (days).
double tel_pos_column(const ColumnContext& ctx, const std::string& name)
{
    std::string base = name;
    int k = 0;
    if (base.size() == 5 && base[4] >= '1' && base[4] <= '3') {
        k = base[4] - '0';
        base.resize(4);
    }
    if (ctx.toa.observatory_id != "STL_FBAT") {
        return 0.0;
    }
    int axis = 0;
    if (base == "TELX") {
        axis = 0;
    } else if (base == "TELY") {
        axis = 1;
    } else {
        axis = 2;
    }
    const long_double telepoch = ctx.model.find_parameter("TELEPOCH") != nullptr
                                     ? ctx.model.numeric_or("TELEPOCH", 0.0L)
                                     : 0.0L;
    const long_double dt = ctx.cache.barycentric_arrival_time.days - telepoch;
    long_double arg = dt;
    for (int i = 0; i < k; ++i) {
        arg *= dt;
    }
    double scale = 1.0;
    if (k == 2) {
        scale = 0.5;
    } else if (k == 3) {
        scale = 1.0 / 6.0;
    }
    arg *= scale;
    double fallback[3];
    return tel_pulsar_vector(ctx, fallback)[axis] * static_cast<double>(arg);
}

/// TEL_DX/DY/DZ element k (t2FitFunc_telPos_delta): the offset basis for the
/// telescope-position table — selector -1: STL_FBAT only,
/// posPulsar/SPEED_LIGHT*1000; selector 2: 1 inside [T[k], T[k+1]);
/// otherwise posPulsar * ifunc(T, sat, N, k).
double tel_delta_column(const ColumnContext& ctx, const std::string& name, int k)
{
    const int axis = name == "TEL_DX" ? 0 : (name == "TEL_DY" ? 1 : 2);
    const std::string axis_key = axis == 0 ? "TEL_DX" : (axis == 1 ? "TEL_DY" : "TEL_DZ");
    const TelOffsetsState& tables = ctx.model.tel_offsets();
    const TelOffsetAxis& table =
        axis == 0 ? tables.dx : (axis == 1 ? tables.dy : tables.dz);
    const int n = static_cast<int>(table.t.size());
    if (n == 0) {
        return 0.0;
    }
    const ParameterValue* selector = ctx.model.find_parameter(axis_key);
    const int mode = selector != nullptr ? static_cast<int>(selector->value) : 0;
    double fallback[3];
    const double pos = tel_pulsar_vector(ctx, fallback)[axis];
    if (mode == -1) {
        if (ctx.toa.observatory_id == "STL_FBAT") {
            return pos / 299792458.0 * 1000.0;
        }
        return 0.0;
    }
    if (mode == 2) {
        const double sat = static_cast<double>(ctx.toa.site_arrival_time.days);
        if (static_cast<std::size_t>(k) + 1 < table.t.size()
            && static_cast<double>(table.t[static_cast<std::size_t>(k)]) <= sat
            && sat < static_cast<double>(table.t[static_cast<std::size_t>(k) + 1])) {
            return pos;
        }
        return 0.0;
    }
    if (k >= n) {
        return 0.0;
    }
    return pos
           * ifunc_basis(table.t,
                         static_cast<long double>(ctx.toa.site_arrival_time.days),
                         static_cast<std::size_t>(n),
                         static_cast<std::size_t>(k));
}

double fit_column_value(ColumnFamily family, const ColumnContext& ctx)
{
    switch (family) {
    case ColumnFamily::Jump: {
        // t2FitFunc_jump: -jumpScale when the TOA matches this jump.
        const int index = std::stoi(ctx.param_name.substr(4)); // 1-based
        for (const auto& [jump_index, scale] : ctx.cache.jump_matches) {
            if (jump_index + 1 == index) {
                return -scale;
            }
        }
        return 0.0;
    }
    case ColumnFamily::FdJump: {
        // t2FitFunc_fdjump: the frequency-scale factor of this fdjump entry
        // when the TOA matches it.
        const int index = std::stoi(ctx.param_name.substr(6)); // 1-based
        return fdjump_fit_column(ctx.model, ctx.cache, index - 1);
    }
    case ColumnFamily::Dmx: {
        // t2FitFunc_dmx: 1/(DM_CONST*(freqSSB/1e6)^2) inside
        // [DMXR1_k, DMXR2_k); LEGACY DM_CONST = 2.41e-4.
        const std::string suffix = ctx.param_name.substr(4);
        const ParameterValue* r1 = ctx.model.find_parameter("DMXR1_" + suffix);
        const ParameterValue* r2 = ctx.model.find_parameter("DMXR2_" + suffix);
        if (r1 == nullptr || !r1->is_set || r2 == nullptr || !r2->is_set) {
            return 0.0;
        }
        const double sat = static_cast<double>(ctx.toa.site_arrival_time.days);
        if (sat > r1->value && sat < r2->value) {
            const double freq_mhz = ctx.cache.freq_ssb_hz / 1.0e6;
            return 1.0 / (2.41e-4 * freq_mhz * freq_mhz);
        }
        return 0.0;
    }
    case ColumnFamily::Glitch:
        return glitch_column_value(ctx.model, ctx.cache, ctx.param_name);
    case ColumnFamily::Std: {
        const std::string& name = ctx.param_name;
        if (name == "ZERO") {
            return 1.0;
        }
        if (name.rfind("F", 0) == 0 && name.size() > 1 && all_digits(name.substr(1))) {
            return fit_column_std_freq(ctx.model, ctx.x_days, std::stoi(name.substr(1)));
        }
        if (name == "RAJ" || name == "DECJ" || name == "PMRA" || name == "PMDEC"
            || name == "PMRA2" || name == "PMDEC2" || name == "PX" || name == "DSHK") {
            return fit_column_std_position(ctx.model, ctx.cache, name);
        }
        if (name == "DM") {
            return fit_column_std_dm(ctx.cache);
        }
        // DM1..DM9 derivative columns (t2FitFunc_stdDm k >= 1).
        if (name.size() > 2 && name.rfind("DM", 0) == 0 && all_digits(name.substr(2))) {
            return fit_column_std_dm_k(ctx.model,
                                       ctx.toa,
                                       ctx.cache,
                                       std::stoi(name.substr(2)));
        }
        if (name == "DM_S1YR" || name == "DM_C1YR") {
            return dm_sinusoid_column(ctx.model, ctx.toa, ctx.cache, name == "DM_S1YR");
        }
        // t2FitFunc_fddc: 1/pow(freqSSB/1e6, (double)fddi.val[0]).
        if (name == "FDDC") {
            return fddc_fit_column(ctx.model, ctx.cache);
        }
        // t2FitFunc_fd: pow(log(freqSSB/1e9), k+1), k the 0-based element
        // (FD<k> names are 1-based).
        if (name.size() > 2 && name.rfind("FD", 0) == 0 && all_digits(name.substr(2))) {
            return fd_fit_column(ctx.cache, std::stoi(name.substr(2)) - 1);
        }
        // t2FitFunc_ne_sw / t2FitFunc_ne_sw_sin (t2fit_solarwind.C): the
        // per-TOA spherical solar-wind prefactor, plain and with the
        // yearly-cycle cosine (t2fit_solarwind.h: epoch 58818.0, period
        // 4018.0 days).
        if (name == "NE_SW") {
            return ctx.cache.spherical_solar_wind;
        }
        if (name == "NE_SW_SIN") {
            constexpr double kSolarCycleEpoch = 58818.0;
            constexpr double kSolarCyclePeriod = 4018.0;
            const double sat_days = static_cast<double>(ctx.toa.site_arrival_time.days);
            return -std::cos(2.0 * M_PI * (sat_days - kSolarCycleEpoch)
                             / kSolarCyclePeriod)
                   * ctx.cache.spherical_solar_wind;
        }
        // TELX/TELY/TELZ Maclaurin columns (t2FitFunc_telPos).
        if (name.rfind("TEL", 0) == 0 && name.rfind("TEL_", 0) != 0) {
            return tel_pos_column(ctx, name);
        }
        // PMRV column (t2fit_position.C param_pmrv branch): delt^2 *
        // dot(velPulsar, rca) with delt measured from POSEPOCH using the
        // reference's hardwired etat = 32.1496183 s and dt_SSB = 0.
        if (name == "PMRV") {
            const PulsarSkyState sky = compute_sky_state(ctx.model);
            double rca[3];
            for (int j = 0; j < 3; ++j) {
                rca[j] = ctx.cache.earth_ssb[j] + ctx.cache.observatory_earth[j];
            }
            const double pmtrans_rcos2 = sky.velocity[0] * rca[0]
                                         + sky.velocity[1] * rca[1]
                                         + sky.velocity[2] * rca[2];
            const double etat = 32.1496183;
            const double sat = static_cast<double>(ctx.toa.site_arrival_time.days);
            const double posepoch =
                static_cast<double>(ctx.model.position_reference_epoch().days);
            const double delt = (sat - posepoch + (etat + 0.0) / 86400.0) / 36525.0;
            return delt * delt * pmtrans_rcos2;
        }
        // DMASSPLANET<k> planet-mass column (t2FitFunc_planet,
        // t2fit_stdFitFuncs.C:194-198): dot(posPulsar, planet_ssb[k-1])
        // where planet_ssb is the body's state w.r.t. SSB (light seconds,
        // cached by the pipeline at the final ephemeris jd).
        if (name.rfind("DMASSPLANET", 0) == 0 && name.size() > 11
            && all_digits(name.substr(11))) {
            const int k = std::stoi(name.substr(11));
            if (k >= 1 && k <= 9) {
                const PulsarSkyState sky = compute_sky_state(ctx.model);
                const double* p = ctx.cache.planet_ssb[k - 1];
                return sky.position[0] * p[0] + sky.position[1] * p[1]
                       + sky.position[2] * p[2];
            }
        }
        // GW amplitude columns (t2fit_gw.C): GWM_AMP/A1/A2, GWCS_A1/A2.
        if (name == "GWM_AMP" || name == "GWM_A1" || name == "GWM_A2" || name == "GWCS_A1"
            || name == "GWCS_A2") {
            return gw_fit_column(ctx.model, ctx.toa, ctx.cache, name, 0);
        }
        // Binary parameters dispatch to the model's derivative branch
        // (t2FitFunc_binaryModels).
        if (ctx.model.binary_model() != nullptr) {
            TimingContext probe_ctx{ ctx.model,
                                     ctx.toa,
                                     const_cast<ToaCache&>(ctx.cache),
                                     ctx.observation_index };
            return static_cast<double>(
                ctx.model.binary_model()->delay_derivative_seconds(probe_ctx, name));
        }
        PHAMETRON_THROW(ParFileError,
                        "no derivative support for fitted parameter '{}'",
                        name);
    }
    case ColumnFamily::Marker:
        break;
    }
    return 0.0;
}

DesignMatrix build_design_matrix(TimingModel& model,
                                 const std::vector<ToaInput>& toas,
                                 const std::vector<ToaCache>& caches)
{
    DesignMatrix design;
    // Per-TOA jump matching precedes everything (columns depend on it).
    match_jumps(model, toas, const_cast<std::vector<ToaCache>&>(caches));
    match_fdjumps(model, toas, const_cast<std::vector<ToaCache>&>(caches));

    // t2fit_prefit: the fitted-realisation state resets at every fit entry
    // (the Fourier update handlers of THIS iteration re-accumulate it).
    NoiseParameters& fit_noise = model.noise();
    if ((fit_noise.tn_red_amp != 0 && fit_noise.tn_red_gam != 0)
        || (fit_noise.tn_dm_amp != 0 && fit_noise.tn_dm_gam != 0)) {
        fit_noise.tn_red_signal.assign(toas.size(), 0.0);
        fit_noise.tn_dm_signal.assign(toas.size(), 0.0);
    }
    if (!fit_noise.ecorr.empty() || !fit_noise.nsecorr.empty()) {
        // ECORR jitter groups + accumulated realisation state, rebuilt at
        // every fit entry (t2fit_prefit resets TNWhiteSignal/TNWhiteErr).
        fit_noise.tn_jitter_group = build_ecorr_jitter_groups(fit_noise, toas);
        fit_noise.tn_white_signal.assign(toas.size(), 0.0);
        fit_noise.tn_white_err_sq.assign(toas.size(), 0.0);
    }
    // t2fit_prefit resets the chromatic and solar-wind realisations too.
    if (fit_noise.tn_chrom_amp != 0 && fit_noise.tn_chrom_gam != 0
        && fit_noise.tn_chrom_idx != 0) {
        fit_noise.tn_chrom_signal.assign(toas.size(), 0.0);
        fit_noise.tn_chrom_err_sq.assign(toas.size(), 0.0);
    }
    if (fit_noise.swgp_amp != 0 && fit_noise.swgp_gam != 0) {
        fit_noise.swgp_signal.assign(toas.size(), 0.0);
        fit_noise.swgp_err_sq.assign(toas.size(), 0.0);
    }
    const std::size_t ndata = toas.size();
    design.residuals.reserve(ndata);
    design.errors.reserve(ndata);
    design.observation_indices.reserve(ndata);

    // t2Fit_getFitData, pass 1 — the only TOA loop: select rows (deleted,
    // START/FINISH bounds), collect y/e and remember the effective range.
    // TEMPO2's default fitMode == 0 is an UNWEIGHTED fit: t2fit.C sets
    // psr_e[i] = 1.0 ("if we are doing an unweighted fit then we should set
    // the errors to 1.0 to give uniform weighting") — the error bars do NOT
    // weight the solve (verified against tempo2: changing every toaErr leaves
    // the post-fit parameters bit-identical). fitMode == 1 weights by the
    // TOA uncertainty in seconds (psr_e[i] = obsn.toaErr*1e-6, us -> s).
    //
    // START/FINISH (raw fit flag 1 = SAT bound, 2 = BAT bound) restrict the
    // fit to [bound - 1e-11, bound + 1e-11] days per side; unset bounds
    // default to the data span (t2fit.C lines 867-902 verbatim).
    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    constexpr long_double kStartFinishDelta = 1.0e-11L;
    const bool start_sat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 1;
    const bool start_bat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 2;
    const bool finish_sat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 1;
    const bool finish_bat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 2;
    const long_double start_given =
        (start_sat_set || start_bat_set) ? start_param->value : 0.0L;
    const long_double finish_given =
        (finish_sat_set || finish_bat_set) ? finish_param->value : 0.0L;

    const bool weighted = model.config().weighted_fit;
    long_double effective_start = 1.0e10L; // t2fit.C's "Y27000000 bug" values
    long_double effective_finish = 0.0L;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const long_double sat = toas[i].site_arrival_time.days;
        const long_double bat = caches[i].barycentric_arrival_time.days;
        if (start_sat_set && sat < start_given - kStartFinishDelta) {
            continue;
        }
        if (finish_sat_set && sat > finish_given + kStartFinishDelta) {
            continue;
        }
        if (start_bat_set && bat < start_given - kStartFinishDelta) {
            continue;
        }
        if (finish_bat_set && bat > finish_given + kStartFinishDelta) {
            continue;
        }
        if (!start_sat_set && !start_bat_set && sat < effective_start) {
            effective_start = sat;
        }
        if (!finish_sat_set && !finish_bat_set && sat > effective_finish) {
            effective_finish = sat;
        }
        design.residuals.push_back(static_cast<double>(caches[i].residual.value));
        design.errors.push_back(weighted ? toas[i].toa_uncertainty_us * 1.0e-6 : 1.0);
        design.observation_indices.push_back(i);
    }
    const std::size_t nfit = design.residuals.size();
    if (nfit == 0) {
        PHAMETRON_THROW(InvalidState, "no fit data (every TOA is deleted)");
    }

    // Write the effective range back (t2fit.C 899-902, unconditional):
    // -outpar shows START/FINISH, and the all-zero glitch-column refusal
    // below is the gate that reads it.
    if (!(start_sat_set || start_bat_set)) {
        write_back_bound(model, "START", effective_start);
    }
    if (!(finish_sat_set || finish_bat_set)) {
        write_back_bound(model, "FINISH", effective_finish);
    }

    // Column 0: the DC offset (t2FitFunc_zero).
    FitColumn zero_column;
    zero_column.parameter_name = "ZERO";
    zero_column.values.assign(nfit, 1.0);
    design.columns.push_back(std::move(zero_column));

    // Column families, pass 2 + 3 — collect the fitted parameters (map
    // order), sort into the historical family order (JUMP, DMX, glitch,
    // then the std/binary parameters; JUMPs keep their par-file order via
    // the jump index), and fill one column per parameter row-wise. Every
    // parameter maps to a family (t2fit.C fillFitInfo's dispatch) and every
    // family is a per-row value function of the cell context.
    const long_double pepoch = model.spin_reference_epoch().days;
    // psr_x of t2Fit_getFitData: (double)(bbat - PEPOCH) in days, one per
    // fit row — the lag axis the -dcf covariance function interpolates on.
    design.x_days.reserve(nfit);
    for (const std::size_t i : design.observation_indices) {
        design.x_days.push_back(
            static_cast<double>(caches[i].barycentric_arrival_time.days - pepoch));
    }
    struct PendingColumn {
        std::string name;
        ColumnFamily family;
        std::size_t jump_index = 0;
    };
    std::vector<PendingColumn> pending;
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_fitted) {
            continue;
        }
        const ColumnFamily family = fit_column_family(name);
        if (family == ColumnFamily::Marker) {
            continue;
        }
        PendingColumn entry{
            name,
            family,
            family == ColumnFamily::Jump
                ? static_cast<std::size_t>(std::stoul(name.substr(4))) - 1
            : family == ColumnFamily::FdJump
                ? static_cast<std::size_t>(std::stoul(name.substr(6))) - 1
                : 0
        };
        pending.push_back(std::move(entry));
    }
    // FDJUMP columns (t2fit.C:1437-1458): one per fitted fdjump entry, in
    // entry order, immediately after the JUMPs. Entries whose column is
    // all-zero are refused at the column loop below.
    {
        const FdJumpState& fd_state = model.fd_jump_state();
        for (std::size_t j = 0; j < fd_state.jumps.size(); ++j) {
            if (!fd_state.jumps[j].fitted) {
                continue;
            }
            pending.push_back(
                { "FDJUMP" + std::to_string(j + 1), ColumnFamily::FdJump, j });
        }
    }
    auto family_rank = [](ColumnFamily family) {
        switch (family) {
        case ColumnFamily::Jump:
            return 0;
        case ColumnFamily::FdJump:
            return 1;
        case ColumnFamily::Dmx:
            return 2;
        case ColumnFamily::Glitch:
            return 3;
        case ColumnFamily::Std:
            return 4;
        case ColumnFamily::Marker:
            return 5;
        }
        return 5;
    };
    std::sort(pending.begin(),
              pending.end(),
              [&](const PendingColumn& a, const PendingColumn& b) {
                  const int ra = family_rank(a.family);
                  const int rb = family_rank(b.family);
                  if (ra != rb) {
                      return ra < rb;
                  }
                  if (a.family == ColumnFamily::Jump && b.family == ColumnFamily::Jump) {
                      return a.jump_index < b.jump_index; // par-file order
                  }
                  if (a.family == ColumnFamily::FdJump
                      && b.family == ColumnFamily::FdJump) {
                      return a.jump_index < b.jump_index; // entry order
                  }
                  return a.name < b.name;
              });
    for (const PendingColumn& entry : pending) {
        const std::string& name = entry.name;
        const ColumnFamily family = entry.family;
        // SATJUMP entries carry no column (t2fit.C: only goodjump non-sat
        // jumps are fitted).
        if (family == ColumnFamily::Jump && entry.jump_index < model.jumps().size()
            && model.jumps()[entry.jump_index].is_sat_jump) {
            continue;
        }

        FitColumn column;
        column.parameter_name = name;
        column.values.assign(design.residuals.size(), 0.0);
        bool nonzero = false;
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            const ColumnContext ctx{
                model,
                toas[obs],
                caches[obs],
                name,
                obs,
                static_cast<double>(caches[obs].barycentric_arrival_time.days - pepoch)
            };
            column.values[row] = fit_column_value(family, ctx);
            nonzero = nonzero || column.values[row] != 0.0;
        }

        // Range-gated families refuse all-zero columns: bad JUMP (warn),
        // empty DMX (silent), glitch outside START/FINISH (warn) — the same
        // refusals t2fit.C makes when the anchor/range excludes every point.
        if (!nonzero && family != ColumnFamily::Std) {
            if (family == ColumnFamily::Jump) {
                const std::string condition =
                    entry.jump_index < model.jumps().size()
                        ? model.jumps()[entry.jump_index].condition_text
                        : name;
                PHAMETRON_LOG_WARN("fit",
                                   "refusing to fit for bad JUMP '{}' — "
                                   "no data points in range",
                                   condition);
                continue;
            }
            if (family == ColumnFamily::FdJump) {
                const FdJumpState& fd_state = model.fd_jump_state();
                const std::string condition =
                    entry.jump_index < fd_state.jumps.size()
                        ? fd_state.jumps[entry.jump_index].raw_text
                        : name;
                PHAMETRON_LOG_WARN("fit",
                                   "refusing to fit for bad FDJUMP '{}' — "
                                   "no data points in range",
                                   condition);
                continue;
            }
            if (family == ColumnFamily::Glitch) {
                const int n = parse_glitch_parameter(name).index;
                const ParameterValue* glep = model.find_parameter(
                    glitch_parameter_name(GlitchParamKind::Epoch, n));
                PHAMETRON_LOG_WARN("fit",
                                   "refusing to fit for glitch {} which is "
                                   "outside of start/finish range ({:.2f})",
                                   n,
                                   glep != nullptr ? static_cast<double>(glep->value)
                                                   : 0.0);
                continue;
            }
            continue; // DMX: empty range skips silently (as before)
        }
        design.columns.push_back(std::move(column));
    }

    // --- CONSTRAIN PARAM rows (t2fit.C constraint_param + constraints_param.C)
    // One Gaussian prior per `CONSTRAIN PARAM <name> <value> <error>` line:
    // the matched fitted column carries 1/err_scaled (err_scaled =
    // err/factor) and the RHS is sign*(target-current)/err — the factor
    // cancels there because val and err scale together. The rows precede
    // every nestlike constraint (fillFitInfo's classical-constraints loop
    // runs first).
    if (!model.config().parameter_priors.empty()) {
        if (design.data_rows == 0) {
            design.data_rows = nfit;
        }
        for (const ParameterPrior& prior : model.config().parameter_priors) {
            const std::string name = normalize_param_name(prior.parameter);
            int matched_column = -1;
            for (std::size_t j = 0; j < design.columns.size(); ++j) {
                if (design.columns[j].parameter_name == name) {
                    matched_column = static_cast<int>(j);
                    break;
                }
            }
            if (matched_column < 0) {
                PHAMETRON_THROW(ParFileError,
                                "CONSTRAIN PARAM '{}' does not name a fitted "
                                "parameter",
                                prior.parameter);
            }

            // Target/current/error in physical parameter units (t2fit.C
            // 1010-1029: RAJ from h:m:s, DECJ from d:m:s, everything else
            // numeric).
            double err = prior.uncertainty;
            double target = 0.0;
            if (name == "RAJ") {
                target = parse_hms_turn(prior.target) * 360.0 * M_PI / 180.0;
                err *= M_PI / 12.0 / 3600.0; // seconds of time -> radians
            } else if (name == "DECJ") {
                target = parse_dms_turn(prior.target) * 360.0 * M_PI / 180.0;
                err *= M_PI / 180.0 / 3600.0; // arcseconds -> radians
            } else {
                target = static_cast<double>(
                    parse_number_strict(prior.target, "CONSTRAIN PARAM value"));
            }
            const double current = static_cast<double>(model.numeric_or(name, 0.0L));

            // Scaled-fit-variable conversion (t2fit.C 1036-1074): the same
            // factors the update functions apply, verbatim — including the
            // missing 1e23 scale for F10+ (the original's constraint factor
            // predates the 1e23 column scaling; DEVIATIONS #34).
            double factor = 1.0;
            double sign = 1.0;
            const auto frequency_index = [&name]() -> int {
                if (name.size() > 1 && name[0] == 'F'
                    && name.find_first_not_of("0123456789", 1) == std::string::npos) {
                    return std::stoi(name.substr(1));
                }
                return -1;
            };
            if (const int k = frequency_index(); k >= 0) {
                sign = -1.0;
                if (k == 0) {
                    factor = 1.0;
                } else {
                    double scale = 1.0;
                    if (k == 2) {
                        scale = 1e9;
                    } else if (k > 2 && k < 10) {
                        scale = 1e18;
                    }
                    const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
                    if (f0 == 0.0) {
                        PHAMETRON_THROW(ParFileError,
                                        "CONSTRAIN PARAM {} needs F0 set",
                                        name);
                    }
                    factor = f0 / std::pow(24.0 * 3600.0, k + 1) / scale;
                }
            } else if (name == "PMRA" || name == "PMDEC" || name == "PMRA2"
                       || name == "PMDEC2") {
                // 180/pi*60*60*1000 converts rad -> mas; SECDAY*365.25/24/3600
                // = 365.25 scales the per-day column to per-year; PMRA keeps
                // the cos(dec) of the RAJ factor.
                const long_double dec = model.numeric_or("DECJ", 0.0L);
                const long_double mas_per_rad = (180.0L / M_PI) * 60.0 * 60.0 * 1000.0;
                const long_double per_year = 86400.0 * 365.25 / 24.0 / 3600.0;
                const long_double cos_dec = std::cos(dec);
                factor = static_cast<double>(
                    mas_per_rad
                    * (name == "PMRA" || name == "PMDEC" ? per_year : per_year * per_year)
                    * (name == "PMRA" || name == "PMRA2" ? cos_dec : 1.0L));
            } else if (name == "OM" || name == "KOM" || name == "KIN") {
                factor = 180.0 / M_PI;
            }

            // The augmented row: matched column at factor/err, RHS at
            // sign*(target-current)/err.
            design.residuals.push_back(sign * (target - current) / err);
            design.errors.push_back(1.0);
            design.x_days.push_back(0.0);
            design.observation_indices.push_back(SIZE_MAX);
            const std::size_t nparams = design.columns.size();
            for (std::size_t j = 0; j < nparams; ++j) {
                design.columns[j].values.push_back(
                    static_cast<int>(j) == matched_column ? factor / err : 0.0);
            }
        }
    }

    // --- TempoNest Fourier-GP columns + Gaussian-prior constraints ---------
    // t2Fit_fillFitInfo's nestlike section: TNRedAmp+TNRedGam enable
    // 2*(TNRedC + TNRed_log_freqs) sin/cos amplitude columns with one
    // Gaussian-prior constraint row per amplitude. The columns sit at
    // param_red_sin/cos's enum position — after every standard family —
    // and the constraint rows are appended beyond data_rows (TKfit's
    // augmented assembly: whitened data rows, unwhitened constraint rows).
    const NoiseParameters& noise = model.noise();
    const bool red_enabled = noise.tn_red_amp != 0 && noise.tn_red_gam != 0;
    const bool dm_enabled = noise.tn_dm_amp != 0 && noise.tn_dm_gam != 0;
    const bool ecorr_enabled = !noise.ecorr.empty() || !noise.nsecorr.empty();
    if (ecorr_enabled) {
        // t2fit.C:346-351: an observation matching more than one selector is
        // fatal before anything is assembled.
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            if (ecorr_selector(noise, toas[obs]) == -2) {
                PHAMETRON_THROW(ParFileError,
                                "Overlapping TNECORR/TNSECORR selectors for "
                                "observation {}",
                                obs);
            }
        }
    }

    // The new TN families (chrom/swgp/band/group) each require the augmented
    // assembly too — they may appear without any TNRed/TNDM/ECORR block.
    const bool chrom_enabled =
        noise.tn_chrom_amp != 0 && noise.tn_chrom_gam != 0 && noise.tn_chrom_idx != 0;
    const bool swgp_enabled =
        noise.swgp_amp != 0 && noise.swgp_gam != 0 && noise.swgp_c > 0;
    const bool band_enabled = !noise.band.empty();
    const bool group_enabled = !noise.group.empty();
    if (red_enabled || dm_enabled || ecorr_enabled || chrom_enabled || swgp_enabled
        || band_enabled || group_enabled) {
        const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                    - model.numeric_or("START", 0.0L));
        design.data_rows = nfit;
        const int red_count = red_enabled ? noise.tn_red_c + noise.tn_red_log_freqs : 0;
        const int dm_count = dm_enabled ? noise.tn_dm_c + noise.tn_dm_log_freqs : 0;
        if (red_count > 0) {
            append_fourier_family(design,
                                  FourierKind::Red,
                                  model,
                                  noise,
                                  toas,
                                  caches,
                                  design.observation_indices,
                                  static_cast<double>(pepoch),
                                  "TNREDSIN",
                                  "TNREDCOS",
                                  red_count,
                                  maxtspan);
        }
        // ECORR/TNSECORR jitter columns sit at param_jitter's enum position:
        // after the red Fourier columns and before the DM Fourier columns.
        std::vector<std::pair<int, int>> jitter_columns;
        if (ecorr_enabled) {
            jitter_columns = append_ecorr_jitter_columns(design, noise, nfit);
        }
        if (dm_count > 0) {
            append_fourier_family(design,
                                  FourierKind::Dm,
                                  model,
                                  noise,
                                  toas,
                                  caches,
                                  design.observation_indices,
                                  static_cast<double>(pepoch),
                                  "TNREDDMSIN",
                                  "TNREDDMCOS",
                                  dm_count,
                                  maxtspan);
        }
        // enum position param_red_chrom_sin/cos (after the DM columns):
        // the chromatic Fourier-GP, gated on TNChromAmp && Gam && Idx.
        const int chrom_count =
            chrom_enabled ? noise.tn_chrom_c + noise.tn_chrom_log_freqs : 0;
        if (chrom_count > 0) {
            append_tn_family(
                design,
                model,
                noise,
                toas,
                caches,
                static_cast<double>(pepoch),
                "TNCHROMSIN",
                "TNCHROMCOS",
                chrom_count,
                [&](std::size_t obs, int k, bool is_cos, double x) {
                    return tn_chrom_column(model, noise, toas, caches, k, is_cos, x, obs);
                },
                [&noise, &maxtspan](int k) {
                    return tn_chrom_prior(noise, k, maxtspan);
                });
        }
        // param_swgp_sin/cos: the solar-wind GP — harmonic basis times the
        // per-TOA spherical solar-wind prefactor (gated SWGPAmp && Gam).
        if (swgp_enabled) {
            append_tn_family(
                design,
                model,
                noise,
                toas,
                caches,
                static_cast<double>(pepoch),
                "SWGPSIN",
                "SWGPCOS",
                noise.swgp_c,
                [&](std::size_t obs, int k, bool is_cos, double x) {
                    const double freq = (static_cast<double>(k) + 1.0) / maxtspan;
                    const double trig = is_cos ? std::cos(2.0 * M_PI * freq * x)
                                               : std::sin(2.0 * M_PI * freq * x);
                    // The reference stores spherical_solar_wind per
                    // observation; '@' TOAs carry 0 (dm_delays skips them).
                    return trig * caches[obs].spherical_solar_wind;
                },
                [&noise, &maxtspan](int k) { return tn_swgp_prior(noise, k, maxtspan); });
        }
        // param_band_red_sin/cos: band-limited GPs — global coefficient k
        // walks (iband, ichan); the basis is gated on the OBSERVING
        // frequency (MHz, obsn.freq) lying inside (LF, HF).
        const int band_count = [&noise]() {
            int total = 0;
            for (const NoiseParameters::BandNoiseSpec& b : noise.band) {
                total += b.c;
            }
            return total;
        }();
        if (band_count > 0) {
            append_tn_family(
                design,
                model,
                noise,
                toas,
                caches,
                static_cast<double>(pepoch),
                "TNBANDSIN",
                "TNBANDCOS",
                band_count,
                [&](std::size_t obs, int k, bool is_cos, double x) {
                    int iband = 0;
                    int ichan = k;
                    while (iband < static_cast<int>(noise.band.size())
                           && ichan >= noise.band[static_cast<std::size_t>(iband)].c) {
                        ichan -= noise.band[static_cast<std::size_t>(iband)].c;
                        ++iband;
                    }
                    const NoiseParameters::BandNoiseSpec& spec =
                        noise.band[static_cast<std::size_t>(
                            std::min(iband, static_cast<int>(noise.band.size()) - 1))];
                    const double freq_mhz = toas[obs].observing_frequency_mhz;
                    if (!(freq_mhz > spec.lf && freq_mhz < spec.hf)) {
                        return 0.0;
                    }
                    const double freq = (static_cast<double>(ichan) + 1.0) / maxtspan;
                    return is_cos ? std::cos(2.0 * M_PI * freq * x)
                                  : std::sin(2.0 * M_PI * freq * x);
                },
                [&noise, &maxtspan](int k) { return tn_band_prior(noise, k, maxtspan); });
        }
        // param_group_red_sin/cos: flag-group GPs.
        const int group_count = [&noise]() {
            int total = 0;
            for (const NoiseParameters::GroupNoiseSpec& g : noise.group) {
                total += g.c;
            }
            return total;
        }();
        if (group_count > 0) {
            append_tn_family(
                design,
                model,
                noise,
                toas,
                caches,
                static_cast<double>(pepoch),
                "TNGROUPSIN",
                "TNGROUPCOS",
                group_count,
                [&](std::size_t obs, int k, bool is_cos, double x) {
                    int igroup = 0;
                    int ichan = k;
                    while (igroup < static_cast<int>(noise.group.size())
                           && ichan >= noise.group[static_cast<std::size_t>(igroup)].c) {
                        ichan -= noise.group[static_cast<std::size_t>(igroup)].c;
                        ++igroup;
                    }
                    const NoiseParameters::GroupNoiseSpec& spec =
                        noise.group[static_cast<std::size_t>(
                            std::min(igroup, static_cast<int>(noise.group.size()) - 1))];
                    bool in_group = false;
                    for (const ToaFlag& flag : toas[obs].flags) {
                        if (tn_group_flag_matches(flag.name, spec.flag_id)
                            && flag.value == spec.flag_val) {
                            in_group = true;
                            break;
                        }
                    }
                    if (!in_group) {
                        return 0.0;
                    }
                    const double freq = (static_cast<double>(ichan) + 1.0) / maxtspan;
                    return is_cos ? std::cos(2.0 * M_PI * freq * x)
                                  : std::sin(2.0 * M_PI * freq * x);
                },
                [&noise, &maxtspan](int k) {
                    return tn_group_prior(noise, k, maxtspan);
                });
        }
        if (ecorr_enabled) {
            append_ecorr_jitter_constraints(design, noise, toas, jitter_columns);
        }
    }

    // --- fitwaves columns (t2fit.C param_wave_om + t2FitFunc_fitwaves) -----
    // 2*nWhite columns, even = cos, odd = sin, harmonic floor(k/2)+1,
    // argument (x - Xoff) with Xoff = WAVEEPOCH - PEPOCH. Placed after the
    // Fourier family (the reference's enum position for param_wave_om).
    // The columns register only when WAVE_OM carries fit flag 1
    // (fillFitInfo_INNER's fitFlag==1 gate); without it the wave term
    // still contributes to the phase but is not fitted.
    if (const ParameterValue* om_param = model.find_parameter("WAVE_OM");
        om_param != nullptr && om_param->is_set && om_param->is_fitted
        && !model.wave().sine.empty()) {
        const long double om = om_param->value;
        const long double xoff =
            model.numeric_or("WAVEEPOCH", 0.0L) - model.numeric_or("PEPOCH", 0.0L);
        const bool dm_scale = model.wave().scale == 1;
        const std::size_t n_wave = model.wave().sine.size();
        for (std::size_t kk = 0; kk < 2 * n_wave; ++kk) {
            FitColumn column;
            column.parameter_name = (kk % 2 == 0) ? "WAVECOS" : "WAVESIN";
            column.element = static_cast<int>(kk / 2);
            column.values.assign(design.residuals.size(), 0.0);
            for (std::size_t row = 0; row < nfit; ++row) {
                const std::size_t obs = design.observation_indices[row];
                const long double x =
                    static_cast<long double>(caches[obs].barycentric_arrival_time.days)
                    - pepoch;
                const long double arg =
                    om * (static_cast<long double>(kk / 2) + 1.0L) * (x - xoff);
                long_double value = (kk % 2 == 0) ? std::cos(arg) : std::sin(arg);
                if (dm_scale) {
                    const long double freq =
                        static_cast<long double>(caches[obs].freq_ssb_hz / 1.0e6);
                    value /= kDispersionConstantLegacy * freq * freq;
                }
                column.values[row] = static_cast<double>(value);
            }
            design.columns.push_back(std::move(column));
        }
    }

    // --- IFUNC columns (t2fit.C param_ifunc) --------------------------------
    // ifuncN columns gated on IFUNC's fit flag; SIFUNC mode 1 uses the
    // sinusoidal basis on BAT, otherwise the linear masked basis on SAT.
    // The IFUNC_0 constraint row (CONSTRAIN AUTO) pins the weighted mean.
    {
        const ParameterValue* gate = model.find_parameter("IFUNC");
        const IfuncState& table = model.ifunc_table();
        const std::size_t n = std::min(table.t.size(), table.v.size());
        const bool ifunc_fitted = gate != nullptr && gate->is_set && gate->is_fitted;
        if (ifunc_fitted && n > 0) {
            const int mode = static_cast<int>(gate->value);
            int first_ifunc_column = -1;
            for (std::size_t k = 0; k < n; ++k) {
                FitColumn column;
                column.parameter_name = "IFUNC";
                column.element = static_cast<int>(k);
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    column.values[row] =
                        mode == 1 ? static_cast<double>(
                            sinfunc(table.t,
                                    caches[obs].barycentric_arrival_time.days,
                                    k))
                                  : ifunc_basis(table.t,
                                                static_cast<long double>(
                                                    toas[obs].site_arrival_time.days),
                                                n,
                                                k);
                }
                if (first_ifunc_column < 0) {
                    first_ifunc_column = static_cast<int>(design.columns.size());
                }
                design.columns.push_back(std::move(column));
            }

            // CONSTRAIN IFUNC_COV (t2fit.C:988-1001): one Gaussian-prior
            // block per covariance description. The intent (the reference's
            // constraints_covar_ifunc reads Binv_row[ifuncN] — a row-foreign
            // element and for the last row one past the allocation — see
            // DEVIATIONS #36) is a Cholesky whitening of the table deltas:
            // the covariance of the IFUNC values is built from the
            // description on the TABLE epochs (x = ifuncT, rese = the
            // reference's 1e-5 vector, no MJD gating — the ip==NULL branch),
            // and constraint row ii carries L[ii][k] on table column k.
            // RHS 0 (constraintValue). Multiple files accumulate rows.
            for (const std::string& covar_source : model.config().ifunc_cov_files) {
                if (design.data_rows == 0) {
                    design.data_rows = nfit;
                }
                const std::vector<double> epochs(table.t.begin(),
                                                 table.t.begin()
                                                     + static_cast<std::ptrdiff_t>(n));
                const std::vector<double> prior_errors(n, 1.0e-5);
                const CholeskyFactor l =
                    build_covariance_cholesky(covar_source,
                                              epochs,
                                              prior_errors,
                                              {},
                                              {},
                                              model.config().pulsar_name);
                for (std::size_t ii = 0; ii < n; ++ii) {
                    design.residuals.push_back(0.0);
                    design.errors.push_back(1.0);
                    design.x_days.push_back(0.0);
                    design.observation_indices.push_back(SIZE_MAX);
                    const std::size_t nparams = design.columns.size();
                    for (std::size_t j = 0; j < nparams; ++j) {
                        const FitColumn& column = design.columns[j];
                        double weight = 0.0;
                        const std::size_t element =
                            static_cast<std::size_t>(column.element);
                        // L is lower-triangular: L[ii][k] vanishes for
                        // k > ii (the packed rows hold nothing there —
                        // indexing them reads past the row).
                        if (column.parameter_name == "IFUNC" && element < n
                            && element <= ii) {
                            weight = l.lower[ii][element];
                        }
                        design.columns[j].values.push_back(weight);
                    }
                }
            }

            // CONSTRAIN IFUNC* polynomial/annual rows and the IFUNC rows of
            // CONSTRAIN AUTO (readParfile.C:1357-1394; consFunc_ifunc /
            // consFunc_ifunc_X0 / consFunc_ifunc_year at constraints.C:417-526;
            // autoConstraints constraints.C:577-655). Each row constrains the
            // fitted IFUNC table values V[k] only (the epochs T[k] are fixed
            // table inputs):
            //   Poly : ifunc_weights[k] * (T[k] - PEPOCH)^order  (0/1/2)
            //   Year : ifunc_weights[k] * f_order(x),
            //          x = 2*pi*(T[k] - PEPOCH)/365.25
            //          (0 sin, 1 cos, 2 x sin, 3 x cos, 4 sin 2x, 5 cos 2x)
            //   X0   : 1 on the first table column only (consFunc_ifunc_X0)
            // ifunc_weights[k] = 1/ifuncN (computeConstraintWeights — the
            // ToA-weighted alternative sits behind the undefined
            // CONSTRAINT_WEIGHTS macro), the whole row scaled by
            // CONSTRAINT_EFACTOR; RHS 0 (constraintValue).
            //
            // CONSTRAIN AUTO: the reference's autoConstraints RESETS the
            // constraint list and rebuilds it from the fit flags
            // (psr->nconstraints = 0), so under AUTO only the auto-derived
            // rows are emitted (explicit IFUNC* lines are superseded).
            // Gate: IFUNC fit flag 1 (or 2 on the first pulsar of a global
            // fit). The rows follow the fit-flag groups:
            //   offset -> Poly 0;  F0 -> Poly 1;  F1 -> Poly 2;
            //   RAJ|DECJ -> Year 0,1;  PMRA|PMDEC -> Year 2,3;
            //   PX -> Year 4,5.
            if (!model.config().ifunc_constraints.empty()
                || model.config().constrain_auto) {
                const double efactor = model.config().constraint_efactor;
                const long_double pepoch = model.numeric_or("PEPOCH", 0.0L);
                // computeConstraintWeights: ifunc_weights[k] = 1/ifuncN.
                const long_double w_bar = 1.0L / static_cast<long_double>(n);
                const auto append_ifunc_row = [&](const IfuncConstraintRow& r) {
                    if (design.data_rows == 0) {
                        design.data_rows = nfit;
                    }
                    design.residuals.push_back(0.0);
                    design.errors.push_back(1.0);
                    design.x_days.push_back(0.0);
                    design.observation_indices.push_back(SIZE_MAX);
                    const std::size_t nparams = design.columns.size();
                    for (std::size_t j = 0; j < nparams; ++j) {
                        const FitColumn& column = design.columns[j];
                        const std::size_t el = static_cast<std::size_t>(column.element);
                        long_double weight = 0.0L;
                        if (column.parameter_name == "IFUNC" && el < n) {
                            // ifuncT is double in the reference: the epoch
                            // subtraction promotes to long double.
                            const long_double t =
                                static_cast<long_double>(static_cast<double>(table.t[el]))
                                - pepoch;
                            if (r.kind == IfuncConstraintRow::Kind::X0) {
                                weight = el == 0 ? 1.0L : 0.0L;
                            } else if (r.kind == IfuncConstraintRow::Kind::Poly) {
                                long_double p = 1.0L;
                                for (int o = 0; o < r.order; ++o) {
                                    p *= t;
                                }
                                weight = w_bar * p;
                            } else { // Year
                                // consFunc_ifunc_year: LD_PI is M_PI (a
                                // double), so 2.0*LD_PI is formed in double
                                // before the promotion to long double.
                                const long_double x = (2.0 * M_PI) * t / 365.25;
                                long_double f = 0.0L;
                                switch (r.order) {
                                case 0:
                                    f = std::sin(x);
                                    break;
                                case 1:
                                    f = std::cos(x);
                                    break;
                                case 2:
                                    f = x * std::sin(x);
                                    break;
                                case 3:
                                    f = x * std::cos(x);
                                    break;
                                case 4:
                                    f = std::sin(2.0L * x);
                                    break;
                                case 5:
                                    f = std::cos(2.0L * x);
                                    break;
                                default:
                                    break;
                                }
                                weight = w_bar * f;
                            }
                        }
                        design.columns[j].values.push_back(static_cast<double>(weight)
                                                           * efactor);
                    }
                };
                // Explicit CONSTRAIN IFUNC* families (ignored under AUTO —
                // the reference's autoConstraints rebuilds the list).
                if (!model.config().constrain_auto) {
                    for (const IfuncConstraintRow& r : model.config().ifunc_constraints) {
                        append_ifunc_row(r);
                    }
                }
                if (model.config().constrain_auto) {
                    // autoConstraints: `char ifunc = fitFlag[0]==1 ||
                    // (ipsr==0 && fitFlag[0]==2)`. phametron's single-model
                    // build sees flag 2 as is_global_fit.
                    const bool auto_ifunc = gate->is_fitted || gate->is_global_fit;
                    const auto parameter_fitted = [&](const char* name) {
                        const ParameterValue* p = model.find_parameter(name);
                        return p != nullptr && p->is_set
                               && (p->is_fitted || p->is_global_fit);
                    };
                    if (auto_ifunc) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Poly, 0 });
                    }
                    if (auto_ifunc && parameter_fitted("F0")) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Poly, 1 });
                    }
                    if (auto_ifunc && parameter_fitted("F1")) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Poly, 2 });
                    }
                    if (auto_ifunc
                        && (parameter_fitted("RAJ") || parameter_fitted("DECJ"))) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 0 });
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 1 });
                    }
                    if (auto_ifunc
                        && (parameter_fitted("PMRA") || parameter_fitted("PMDEC"))) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 2 });
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 3 });
                    }
                    if (auto_ifunc && parameter_fitted("PX")) {
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 4 });
                        append_ifunc_row({ IfuncConstraintRow::Kind::Year, 5 });
                    }
                }
            }
        }
    }

    // --- DMMODEL columns (t2fit.C param_dmmodel + t2fit_dmmodel.C) ---------
    {
        const ParameterValue* gate = model.find_parameter("DMMODEL");
        const DmoffsState& table = model.dmoffs_table();
        const std::size_t n_dm = table.dm_mjd.size();
        const std::size_t n_cm = table.cm_mjd.size();
        const bool dm_fitted = gate != nullptr && gate->is_set && gate->is_fitted;
        if (dm_fitted && (n_dm > 0 || n_cm > 0)) {
            for (std::size_t k = 0; k < n_dm; ++k) {
                FitColumn column;
                column.parameter_name = "DMMODELDM";
                column.element = static_cast<int>(k);
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    const double freq_mhz = caches[obs].freq_ssb_hz / 1.0e6;
                    const double dmf = 1.0 / (2.41e-4 * freq_mhz * freq_mhz);
                    column.values[row] =
                        dmf
                        * ifunc_basis(
                            table.dm_mjd,
                            static_cast<long double>(toas[obs].site_arrival_time.days),
                            n_dm,
                            k);
                }
                design.columns.push_back(std::move(column));
            }
            for (std::size_t k = 0; k < n_cm; ++k) {
                FitColumn column;
                column.parameter_name = "DMMODELCM";
                column.element = static_cast<int>(k);
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    column.values[row] = ifunc_basis(
                        table.cm_mjd,
                        static_cast<long double>(toas[obs].site_arrival_time.days),
                        n_cm,
                        k);
                }
                design.columns.push_back(std::move(column));
            }
            // CONSTRAIN DMMODEL family rows (readParfile.C:1305-1365):
            // mean / cw_order / dm1 / annual rows, weights
            // dmoffsDM_weight = 1/nDM and dmoffsCM_weight = 1/nCM
            // (computeConstraintWeights) times CONSTRAINT_EFACTOR.
            // CONSTRAIN AUTO adds mean (nDM > 1) / cw_0 (nCM > 1) rows.
            {
                const double efactor = model.config().constraint_efactor;
                const long_double pepoch_dm = model.numeric_or("PEPOCH", 0.0L);
                const long_double dmepoch = model.numeric_or("DMEPOCH", pepoch_dm);
                const double w_dm = n_dm > 0 ? 1.0 / static_cast<double>(n_dm) : 0.0;
                const double w_cm = n_cm > 0 ? 1.0 / static_cast<double>(n_cm) : 0.0;
                auto append_dmmodel_row = [&](const DmmodelConstraintRow& r) {
                    if (design.data_rows == 0) {
                        design.data_rows = nfit;
                    }
                    design.residuals.push_back(0.0);
                    design.errors.push_back(1.0);
                    design.x_days.push_back(0.0);
                    design.observation_indices.push_back(SIZE_MAX);
                    const std::size_t nparams = design.columns.size();
                    for (std::size_t j = 0; j < nparams; ++j) {
                        const FitColumn& column = design.columns[j];
                        double weight = 0.0;
                        const std::size_t el = static_cast<std::size_t>(column.element);
                        if (r.kind == DmmodelConstraintRow::Kind::MeanDm) {
                            if (column.parameter_name == "DMMODELDM" && el < n_dm) {
                                weight = w_dm;
                            }
                        } else if (r.kind == DmmodelConstraintRow::Kind::Dm1) {
                            if (column.parameter_name == "DMMODELDM" && el < n_dm) {
                                weight =
                                    w_dm
                                    * static_cast<double>(table.dm_mjd[el] - dmepoch);
                            }
                        } else if (r.kind == DmmodelConstraintRow::Kind::Cw) {
                            if (column.parameter_name == "DMMODELCM" && el < n_cm) {
                                const long_double t = table.cm_mjd[el] - pepoch_dm;
                                long_double w = 1.0L;
                                for (int o = 0; o < r.order; ++o) {
                                    w *= t;
                                }
                                weight = w_cm * static_cast<double>(w);
                            }
                        } else if (r.kind == DmmodelConstraintRow::Kind::CwPx) {
                            if (column.parameter_name == "DMMODELCM" && el < n_cm) {
                                // consFunc_dmmodel_cw_year case 6: solar
                                // apex direction model relative to 52995.0.
                                // LD_PI is M_PI in the reference's ld.h build (a
                                // double constant); case 6 spells
                                // `2*LD_PI*t/365.25` — `2*M_PI` is a double product
                                // promoted to long double (not a long-double
                                // product). dmoffsCM_mjd is double in the
                                // reference: the epoch subtraction is double
                                // arithmetic before promotion to longdouble.
                                const double two_pi = 2.0 * M_PI;
                                const long_double t =
                                    static_cast<double>(table.cm_mjd[el]) - 52995.0;
                                const long_double x = two_pi * t / 365.25;
                                const double s[3] = {
                                    static_cast<double>(-500.0L * std::sin(x)),
                                    static_cast<double>(450.0L * std::cos(x)),
                                    static_cast<double>(200.0L * std::cos(x))
                                };
                                const PulsarSkyState sky = compute_sky_state(model);
                                const double dot_ps = sky.position[0] * s[0]
                                                      + sky.position[1] * s[1]
                                                      + sky.position[2] * s[2];
                                const double ps_sq = sky.position[0] * sky.position[0]
                                                     + sky.position[1] * sky.position[1]
                                                     + sky.position[2] * sky.position[2];
                                const double s_sq =
                                    s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
                                const double rc = dot_ps / std::sqrt(ps_sq * s_sq);
                                weight = w_cm * rc;
                            }
                        } else { // Year
                            if (column.parameter_name == "DMMODELCM" && el < n_cm) {
                                constexpr long_double kPiLd =
                                    static_cast<long_double>(M_PI);
                                const long_double t = table.cm_mjd[el] - pepoch_dm;
                                const long_double x = 2.0L * kPiLd * t / 365.25L;
                                long_double f = 0.0L;
                                switch (r.order) {
                                case 0:
                                    f = std::sin(x);
                                    break;
                                case 1:
                                    f = std::cos(x);
                                    break;
                                case 2:
                                    f = x * std::sin(x);
                                    break;
                                case 3:
                                    f = x * std::cos(x);
                                    break;
                                case 4:
                                    f = std::sin(2.0L * x);
                                    break;
                                case 5:
                                    f = std::cos(2.0L * x);
                                    break;
                                default:
                                    break;
                                }
                                weight = w_cm * static_cast<double>(f);
                            }
                        }
                        design.columns[j].values.push_back(weight * efactor);
                    }
                };
                for (const DmmodelConstraintRow& r : model.config().dmmodel_constraints) {
                    append_dmmodel_row(r);
                }
                // AUTO: autoConstraints' dmmodel/cmmodel gates (fitFlag &&
                // count > 1).
                if (model.config().constrain_auto) {
                    if (n_dm > 1) {
                        append_dmmodel_row({ DmmodelConstraintRow::Kind::MeanDm, 0 });
                    }
                    if (n_cm > 1) {
                        append_dmmodel_row({ DmmodelConstraintRow::Kind::Cw, 0 });
                    }
                }
            }
        }
    }

    // --- NE_SW_IFUNC columns (t2fit.C param_ne_sw_ifunc) ---------------------
    // Solar-wind density interpolation table: spherical_solar_wind *
    // ifunc(table, SAT, N, k); updates V[k] += val. The CONSTRAIN
    // NE_SW_IFUNC_SIN/_SIGMA rows pin each table entry with 1/err (RHS =
    // (mean - amp cos(2 pi (T - t0)/p) - V)/err for SIN, 0 for SIGMA).
    {
        const ParameterValue* gate = model.find_parameter("NE_SW_IFUNC");
        const IfuncState& table = model.ne_sw_ifunc_table();
        const std::size_t n = table.t.size();
        const bool fitted = gate != nullptr && gate->is_set && gate->is_fitted;
        if (fitted && n > 0) {
            if (design.data_rows == 0) {
                design.data_rows = nfit;
            }
            const std::size_t base_column = design.columns.size();
            for (std::size_t k = 0; k < n; ++k) {
                FitColumn column;
                column.parameter_name = "NE_SW_IFUNC";
                column.element = static_cast<int>(k);
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    column.values[row] =
                        caches[obs].spherical_solar_wind
                        * ifunc_basis(
                            table.t,
                            static_cast<long double>(toas[obs].site_arrival_time.days),
                            n,
                            k);
                }
                design.columns.push_back(std::move(column));
            }
            for (const NeSwIfuncConstraint& constraint :
                 model.config().ne_sw_ifunc_constraints) {
                for (std::size_t ii = 0; ii < n; ++ii) {
                    double rhs = 0.0;
                    if (constraint.is_sin) {
                        const double pval =
                            constraint.mean
                            - constraint.amp
                                  * std::cos(
                                      2.0 * M_PI
                                      * (static_cast<double>(table.t[ii]) - constraint.t0)
                                      / constraint.period)
                            - static_cast<double>(table.v[ii]);
                        rhs = pval / constraint.err;
                    }
                    design.residuals.push_back(rhs);
                    design.errors.push_back(1.0);
                    design.x_days.push_back(0.0);
                    design.observation_indices.push_back(SIZE_MAX);
                    const std::size_t nparams = design.columns.size();
                    for (std::size_t j = 0; j < nparams; ++j) {
                        const FitColumn& column = design.columns[j];
                        const double weight = (column.parameter_name == "NE_SW_IFUNC"
                                               && j - base_column == ii)
                                                  ? 1.0 / constraint.err
                                                  : 0.0;
                        design.columns[j].values.push_back(weight);
                    }
                }
            }
        }
    }

    // --- TNShapeletEvent columns (t2fit.C param_shapevent) -------------------
    // One column per coefficient of every event whose fit flag is 1; the
    // element counter is ishape * 10 + icoef (MAX_TNShapeCoef).
    for (std::size_t ishape = 0; ishape < model.shapelets().size(); ++ishape) {
        const ShapeletEvent& event = model.shapelets()[ishape];
        if (event.fitflag != 1) {
            continue;
        }
        if (design.data_rows == 0) {
            design.data_rows = nfit;
        }
        for (int icoef = 0; icoef < event.n; ++icoef) {
            FitColumn column;
            column.parameter_name = "SHAPEVENT";
            column.element = static_cast<int>(ishape) * kMaxShapeletCoef + icoef;
            column.values.assign(design.residuals.size(), 0.0);
            for (std::size_t row = 0; row < nfit; ++row) {
                const std::size_t obs = design.observation_indices[row];
                column.values[row] = shapelet_column_value(
                    event,
                    icoef,
                    static_cast<double>(caches[obs].barycentric_arrival_time.days),
                    caches[obs].freq_ssb_hz);
            }
            design.columns.push_back(std::move(column));
        }
    }

    // --- GW_SINGLE columns (t2fit.C param_gwsingle: 4 columns) ---------------
    // The four aplus/across real/imaginary components riding on one fitted
    // GW_SINGLE gate parameter.
    {
        const ParameterValue* gate = model.find_parameter("GW_SINGLE");
        const bool fitted = gate != nullptr && gate->is_set && gate->is_fitted;
        if (fitted && model.gw().gwsingle_set) {
            if (design.data_rows == 0) {
                design.data_rows = nfit;
            }
            for (int k = 0; k < 4; ++k) {
                FitColumn column;
                column.parameter_name = "GW_SINGLE";
                column.element = k;
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    column.values[row] =
                        gw_fit_column(model, toas[obs], caches[obs], "GW_SINGLE", k);
                }
                design.columns.push_back(std::move(column));
            }
        }
    }

    // --- TEL_DX/TEL_DY/TEL_DZ columns (t2fit.C param_tel_dx.. + params) ----
    // One column per table entry (minus one when the selector value is 2),
    // gated on the axis parameter's fit flag. Each axis carries its own
    // CONSTRAINT TEL_DX/DY/DZ rows (0/1/2: weights (T[k]-PEPOCH)^order on
    // table column k, times CONSTRAINT_EFACTOR).
    {
        const auto& tables = model.tel_offsets();
        struct AxisDef {
            const char* name;
            const TelOffsetAxis* table;
            bool constrained;
        };
        const AxisDef axes[3] = {
            { "TEL_DX", &tables.dx, model.config().constrain_tel_dx },
            { "TEL_DY", &tables.dy, model.config().constrain_tel_dy },
            { "TEL_DZ", &tables.dz, model.config().constrain_tel_dz },
        };
        const long_double pepoch_tel = model.numeric_or("PEPOCH", 0.0L);
        for (const AxisDef& axis_def : axes) {
            const ParameterValue* gate = model.find_parameter(axis_def.name);
            const TelOffsetAxis& table = *axis_def.table;
            const std::size_t n = table.t.size();
            const bool fitted = gate != nullptr && gate->is_set && gate->is_fitted;
            if (!fitted || n == 0) {
                continue;
            }
            const int mode = static_cast<int>(gate->value);
            const std::size_t n_columns = mode == 2 && n > 1 ? n - 1 : n;
            if (design.data_rows == 0) {
                design.data_rows = nfit;
            }
            const std::size_t base_column = design.columns.size();
            for (std::size_t k = 0; k < n_columns; ++k) {
                FitColumn column;
                column.parameter_name = axis_def.name;
                column.element = static_cast<int>(k);
                column.values.assign(design.residuals.size(), 0.0);
                for (std::size_t row = 0; row < nfit; ++row) {
                    const std::size_t obs = design.observation_indices[row];
                    const ColumnContext ctx{
                        model,
                        toas[obs],
                        caches[obs],
                        axis_def.name,
                        obs,
                        static_cast<double>(caches[obs].barycentric_arrival_time.days - pepoch)
                    };
                    column.values[row] =
                        tel_delta_column(ctx, axis_def.name, static_cast<int>(k));
                }
                design.columns.push_back(std::move(column));
            }
            if (axis_def.constrained) {
                // Rows order 0, 1, 2: each column k weighted
                // (T[k] - PEPOCH)^order * EFACTOR (constraints.C
                // consFunc_tel_dx, the same for dy/dz).
                for (int order = 0; order <= 2; ++order) {
                    design.residuals.push_back(0.0);
                    design.errors.push_back(1.0);
                    design.x_days.push_back(0.0);
                    design.observation_indices.push_back(SIZE_MAX);
                    const std::size_t nparams = design.columns.size();
                    for (std::size_t j = 0; j < nparams; ++j) {
                        double weight = 0.0;
                        const FitColumn& column = design.columns[j];
                        if (column.parameter_name == axis_def.name
                            && static_cast<std::size_t>(column.element) < n) {
                            const long_double dt =
                                table.t[static_cast<std::size_t>(column.element)]
                                - pepoch_tel;
                            long_double w = 1.0L;
                            for (int o = 0; o < order; ++o) {
                                w *= dt;
                            }
                            weight = static_cast<double>(
                                w
                                * static_cast<long_double>(
                                    model.config().constraint_efactor));
                        }
                        design.columns[j].values.push_back(weight);
                    }
                }
            }
            (void)base_column;
        }
    }

    // --- -global columns: fit-flag-2 parameters, appended LAST -------------
    // (t2fit.C fillFitInfo copies the global fitinfo after the locals; the
    // derivatives are the standard per-parameter functions evaluated on
    // THIS pulsar's data.)
    if (model.config().global_fit) {
        struct PendingGlobal {
            std::string name;
            std::size_t jump_index = 0;
        };
        std::vector<PendingGlobal> globals_pending;
        for (const auto& [name, parameter] : model.parameters()) {
            if (!parameter.is_global_fit) {
                continue;
            }
            const ColumnFamily family = fit_column_family(name);
            if (family == ColumnFamily::Marker) {
                continue;
            }
            globals_pending.push_back(
                { name,
                  family == ColumnFamily::Jump
                      ? static_cast<std::size_t>(std::stoul(name.substr(4))) - 1
                      : 0 });
        }
        std::sort(globals_pending.begin(),
                  globals_pending.end(),
                  [](const PendingGlobal& a, const PendingGlobal& b) {
                      return a.name < b.name;
                  });
        for (const PendingGlobal& entry : globals_pending) {
            const std::string& name = entry.name;
            const ColumnFamily family = fit_column_family(name);
            if (family == ColumnFamily::Jump && entry.jump_index < model.jumps().size()
                && model.jumps()[entry.jump_index].is_sat_jump) {
                continue;
            }
            FitColumn column;
            column.parameter_name = name;
            column.is_global = true;
            column.values.assign(design.residuals.size(), 0.0);
            for (std::size_t row = 0; row < nfit; ++row) {
                const std::size_t obs = design.observation_indices[row];
                const ColumnContext ctx{
                    model,
                    toas[obs],
                    caches[obs],
                    name,
                    obs,
                    static_cast<double>(caches[obs].barycentric_arrival_time.days - pepoch)
                };
                column.values[row] = fit_column_value(family, ctx);
            }
            design.columns.push_back(std::move(column));
        }
    }
    return design;
}

void write_design_matrix(const DesignMatrix& design, const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open design dump '{}'", path);
    }
    for (std::size_t i = 0; i < design.residuals.size(); ++i) {
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            std::fprintf(out,
                         "%zu %zu %lg %lg\n",
                         i,
                         j,
                         design.columns[j].values[i],
                         design.columns[j].values[i] / design.errors[i]);
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

namespace {

std::string lower_ascii(std::string text)
{
    for (char& c : text) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return text;
}

std::string glitch_label(const GlitchParamRef& ref)
{
    switch (ref.kind) {
    case GlitchParamKind::Epoch:
        return "param_glep";
    case GlitchParamKind::Phase:
        return "param_glph";
    case GlitchParamKind::Freq:
        return "param_glf0";
    case GlitchParamKind::FreqDot:
        return "param_glf1";
    case GlitchParamKind::FreqDot2:
        return "param_glf2";
    case GlitchParamKind::Tau:
        return ref.family == 0   ? "param_gltd"
               : ref.family == 1 ? "param_gltd2"
                                 : "param_gltd3";
    case GlitchParamKind::Decay:
        return ref.family == 0   ? "param_glf0d"
               : ref.family == 1 ? "param_glf0d2"
                                 : "param_glf0d3";
    case GlitchParamKind::None:
        break;
    }
    return "param_glf0";
}

} // namespace

FitColumnLabel fit_column_label(const DesignMatrix& design, std::size_t column_index)
{
    const FitColumn& column = design.columns[column_index];
    const std::string& name = column.parameter_name;
    const int element = column.element;
    auto make = [](std::string label, int counter) {
        return FitColumnLabel{ std::move(label), counter };
    };

    // Virtual / marker parameters.
    if (name == "ZERO") {
        return make("param_ZERO", 0);
    }
    // Spin-frequency derivatives F0, F1, ...
    if (name.size() > 1 && name[0] == 'F' && all_digits(name.substr(1))) {
        return make("param_f", std::stoi(name.substr(1)));
    }
    // Jumps (param_JUMP, 1-based jump number as the counter).
    if (name.rfind("JUMP", 0) == 0 && name.size() > 4 && all_digits(name.substr(4))) {
        return make("param_JUMP", std::stoi(name.substr(4)));
    }
    // FD jumps (param_FDJUMP, 1-based entry number as the counter —
    // t2fit.C:1450 paramCounters = i, the 1-based fdjump index).
    if (name.rfind("FDJUMP", 0) == 0 && name.size() > 6 && all_digits(name.substr(6))) {
        return make("param_FDJUMP", std::stoi(name.substr(6)));
    }
    // DMX steps DMX_0001 ... (0-based array index).
    if (name.rfind("DMX_", 0) == 0 && name.size() == 8 && all_digits(name.substr(4))) {
        return make("param_dmx", std::stoi(name.substr(4)) - 1);
    }
    // DM derivative parameters DM1..DM9 (param_dm, counter k).
    if (name.size() > 2 && name.rfind("DM", 0) == 0 && all_digits(name.substr(2))) {
        return make("param_dm", std::stoi(name.substr(2)));
    }
    // Planet-mass offsets DMASSPLANET1..9 (param_dmassplanet, 0-based counter).
    if (name.rfind("DMASSPLANET", 0) == 0 && name.size() > 11
        && all_digits(name.substr(11))) {
        return make("param_dmassplanet", std::stoi(name.substr(11)) - 1);
    }
    // Glitch parameters GLF0_n, GLPH_n, ... (0-based array index).
    const GlitchParamRef glitch = parse_glitch_parameter(name);
    if (glitch.kind != GlitchParamKind::None) {
        return make(glitch_label(glitch), glitch.index - 1);
    }
    // Orbital-frequency polynomial FB0..FB19.
    if (name.size() > 2 && name.rfind("FB", 0) == 0 && all_digits(name.substr(2))) {
        return make("param_fb", std::stoi(name.substr(2)));
    }
    // BTJ orbital jumps BPJEP_1 ... (0-based).
    if (name.rfind("BPJ", 0) == 0) {
        const std::size_t underscore = name.find('_');
        if (underscore != std::string::npos && all_digits(name.substr(underscore + 1))) {
            return make("param_" + lower_ascii(name.substr(0, underscore)),
                        std::stoi(name.substr(underscore + 1)) - 1);
        }
    }
    // Telescope-position Maclaurin parameters TELX/TELX1/TELX2/TELX3.
    if (name.rfind("TELX", 0) == 0 || name.rfind("TELY", 0) == 0
        || name.rfind("TELZ", 0) == 0) {
        const int axis = name[3] == 'X' ? 0 : (name[3] == 'Y' ? 1 : 2);
        const std::string label =
            axis == 0 ? "param_telx" : (axis == 1 ? "param_tely" : "param_telz");
        const int counter = name.size() == 4 ? 0 : std::stoi(name.substr(4));
        return make(label, counter);
    }
    // Telescope-position offsets TEL_DX/DY/DZ.
    if (name == "TEL_DX" || name == "TEL_DY" || name == "TEL_DZ") {
        return make("param_" + lower_ascii(name), element);
    }
    // DMMODEL table entries: DM entries k, then CM entries (dm_count + k).
    if (name == "DMMODELDM") {
        return make("param_dmmodel", element);
    }
    if (name == "DMMODELCM") {
        int dm_count = 0;
        for (const FitColumn& other : design.columns) {
            if (other.parameter_name == "DMMODELDM") {
                ++dm_count;
            }
        }
        return make("param_dmmodel", dm_count + element);
    }
    if (name == "IFUNC") {
        return make("param_ifunc", element);
    }
    if (name == "NE_SW_IFUNC") {
        return make("param_ne_sw_ifunc", element);
    }
    if (name == "SHAPEVENT") {
        return make("param_shapevent", element);
    }
    if (name == "GW_SINGLE") {
        return make("param_gwsingle", element);
    }
    // GW amplitude families: A1 and AMP are element 0, A2 element 1.
    if (name == "GWM_AMP" || name == "GWM_A1") {
        return make("param_gwm_amp", 0);
    }
    if (name == "GWM_A2") {
        return make("param_gwm_amp", 1);
    }
    if (name == "GWCS_A1") {
        return make("param_gwcs_amp", 0);
    }
    if (name == "GWCS_A2") {
        return make("param_gwcs_amp", 1);
    }
    if (name == "GWB_AMP" || name == "GWB_A1") {
        return make("param_gwb_amp", 0);
    }
    if (name == "GWB_A2") {
        return make("param_gwb_amp", 1);
    }
    // fitwaves columns: counter kk, even = cos, odd = sin.
    if (name == "WAVECOS") {
        return make("param_wave_om", 2 * element);
    }
    if (name == "WAVESIN") {
        return make("param_wave_om", 2 * element + 1);
    }
    // TempoNest / noise families.
    if (name == "JITTER") {
        return make("param_jitter", element);
    }
    if (name == "TNREDSIN") {
        return make("param_red_sin", element);
    }
    if (name == "TNREDCOS") {
        return make("param_red_cos", element);
    }
    if (name == "TNREDDMSIN") {
        return make("param_red_dm_sin", element);
    }
    if (name == "TNREDDMCOS") {
        return make("param_red_dm_cos", element);
    }
    if (name == "TNCHROMSIN") {
        return make("param_red_chrom_sin", element);
    }
    if (name == "TNCHROMCOS") {
        return make("param_red_chrom_cos", element);
    }
    if (name == "SWGPSIN") {
        return make("param_swgp_sin", element);
    }
    if (name == "SWGPCOS") {
        return make("param_swgp_cos", element);
    }
    if (name == "TNBANDSIN") {
        return make("param_band_red_sin", element);
    }
    if (name == "TNBANDCOS") {
        return make("param_band_red_cos", element);
    }
    if (name == "TNGROUPSIN") {
        return make("param_group_red_sin", element);
    }
    if (name == "TNGROUPCOS") {
        return make("param_group_red_cos", element);
    }
    // Dispersion-frequency parameters FD<k> (param_fd, element k-1).
    if (name.size() > 2 && name.rfind("FD", 0) == 0 && all_digits(name.substr(2))) {
        return make("param_fd", std::stoi(name.substr(2)) - 1);
    }
    // Annual DM sinusoids (enum names spell "sin"/"cos", not "S"/"C").
    if (name == "DM_S1YR") {
        return make("param_dm_sin1yr", 0);
    }
    if (name == "DM_C1YR") {
        return make("param_dm_cos1yr", 0);
    }
    // Companion-suffixed binary parameters: PB_2, T0_2, A1_2, ECC_2/E_2,
    // OM_2, PBDOT_2, XDOT_2/A1DOT_2, X2DOT_2/A2DOT_2 map to param_<base>
    // with counter = companion index (0-based).
    {
        const std::size_t underscore = name.rfind('_');
        if (underscore != std::string::npos && underscore + 1 < name.size()
            && all_digits(name.substr(underscore + 1))) {
            std::string base = name.substr(0, underscore);
            if (base == "E") {
                base = "ECC";
            } else if (base == "XDOT" || base == "A1DOT") {
                base = "A1DOT";
            } else if (base == "X2DOT" || base == "A2DOT") {
                base = "A2DOT";
            }
            if (base == "PB" || base == "T0" || base == "A1" || base == "ECC"
                || base == "OM" || base == "PBDOT" || base == "A1DOT"
                || base == "A2DOT") {
                return make("param_" + lower_ascii(base),
                            std::stoi(name.substr(underscore + 1)) - 1);
            }
        }
    }
    // Everything else (astrometry, DM, binary models, ...) is the lowercase
    // parameter name after the "param_" prefix.
    return make("param_" + lower_ascii(name), element);
}

DesignMatrix whiten_design_diagonal(const DesignMatrix& design)
{
    DesignMatrix whitened = design;
    const std::size_t ndata = design.data_row_count();
    for (std::size_t i = 0; i < ndata; ++i) {
        const double error_i = design.errors[i];
        whitened.residuals[i] = design.residuals[i] / error_i;
    }
    for (FitColumn& column : whitened.columns) {
        for (std::size_t i = 0; i < ndata; ++i) {
            column.values[i] = column.values[i] / design.errors[i];
        }
    }
    for (std::size_t i = 0; i < ndata; ++i) {
        whitened.errors[i] = 1.0;
    }
    return whitened;
}

void write_param_labels_file(const DesignMatrix& design, const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open param.labels file '{}'", path);
    }
    for (std::size_t ip = 0; ip < design.columns.size(); ++ip) {
        const FitColumnLabel label = fit_column_label(design, ip);
        std::fprintf(out, "%zu %s %d\n", ip, label.label.c_str(), label.counter);
    }
    std::fclose(out);
}

void write_fit_diagnostic_files(const DesignMatrix& design,
                                const DesignMatrix& whitened,
                                const FitSolution& solution)
{
    const std::size_t nrows = design.residuals.size();
    const std::size_t ndata = design.data_row_count();
    const std::size_t nparams = design.columns.size();
    const std::size_t nconstraints = nrows - ndata;

    // --- prefit.res / design.matrix / constraints.matrix (TKfit.C, before
    // the solve; identical content once the solution is known). ---
    if (std::FILE* out = std::fopen("prefit.res", "w")) {
        for (std::size_t i = 0; i < ndata; ++i) {
            std::fprintf(out,
                         "%zu %lg %lg\n",
                         i,
                         design.residuals[i],
                         whitened.residuals[i]);
        }
        std::fclose(out);
    }
    if (std::FILE* out = std::fopen("design.matrix", "w")) {
        for (std::size_t i = 0; i < ndata; ++i) {
            for (std::size_t j = 0; j < nparams; ++j) {
                std::fprintf(out,
                             "%zu %zu %lg %lg\n",
                             i,
                             j,
                             design.columns[j].values[i],
                             whitened.columns[j].values[i]);
            }
            std::fprintf(out, "\n");
        }
        std::fclose(out);
    }
    if (std::FILE* out = std::fopen("constraints.matrix", "w")) {
        for (std::size_t ic = 0; ic < nconstraints; ++ic) {
            const std::size_t row = ndata + ic;
            for (std::size_t j = 0; j < nparams; ++j) {
                std::fprintf(out, "%zu %zu %lg\n", ic, j, design.columns[j].values[row]);
            }
            std::fprintf(out, "\n");
        }
        std::fclose(out);
    }
    write_param_labels_file(design, "param.labels");

    // --- postfit.res (data - design * outP, raw and whitened) ---
    if (std::FILE* out = std::fopen("postfit.res", "w")) {
        for (std::size_t i = 0; i < ndata; ++i) {
            double sum = 0.0;
            double sum_w = 0.0;
            for (std::size_t j = 0; j < nparams && j < solution.updates.size(); ++j) {
                sum += design.columns[j].values[i] * solution.updates[j];
                sum_w += whitened.columns[j].values[i] * solution.updates[j];
            }
            std::fprintf(out,
                         "%zu %lg %lg\n",
                         i,
                         design.residuals[i] - sum,
                         whitened.residuals[i] - sum_w);
        }
        std::fclose(out);
    }
    // --- param.vals: the solved scaled updates ---
    if (std::FILE* out = std::fopen("param.vals", "w")) {
        for (double value : solution.updates) {
            std::fprintf(out, "%g\n", value);
        }
        std::fclose(out);
    }
    // --- cov.matrix: unscaled covariance (TKfit.C writes cvm before the
    // error rescale). Skipped when the solver did not expose one. ---
    if (!solution.covariance.empty() && solution.nparams > 0) {
        if (std::FILE* out = std::fopen("cov.matrix", "w")) {
            const std::size_t n = solution.nparams;
            for (std::size_t i = 0; i < n; ++i) {
                for (std::size_t j = 0; j < n; ++j) {
                    std::fprintf(out, "%g ", solution.covariance[i * n + j]);
                }
                std::fprintf(out, "\n");
            }
            std::fclose(out);
        }
    }
}

bool has_fitted_parameters(const TimingModel& model)
{
    for (const auto& [name, parameter] : model.parameters()) {
        if (parameter.is_fitted) {
            return true;
        }
    }
    return false;
}

} // namespace phametron
