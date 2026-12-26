#pragma once

// Noise parameters — EFAC/EQUAD families and the preProcess error inflation.
//
// TEMPO2 folds every white-noise bookkeeping into obsn[].toaErr once, in
// preProcess (preProcess.C:314-415), before any fitting:
//
//   T2 block  (gated on nT2efac>0 || nT2equad>0 || T2globalEfac!=1):
//     err = toaErr;
//     per TOA flag j (exact string match on flag ID *and* value):
//       T2EQUAD match -> err = sqrt(err^2 + val^2)      (val in us)
//       T2EFAC  match -> err *= val
//     err *= T2globalEfac                              (.tim GLOBAL_EFAC)
//   TN block  (gated on nTNEF>0 || nTNEQ>0 || nTNSQ>0 || TNGlobalEF>0
//              || TNGlobalEQ!=0):
//     if (TNGlobalEF > 0) err *= TNGlobalEF;           // note the > 0 gate
//     if (TNGlobalEQ != 0) err = sqrt(err^2 + (10^(EQ+6))^2); // EQ in log10 s
//     per TOA flag j: TNEF match -> *=; TNEQ match -> quadrature in
//     (10^(val+6))^2 us^2; TNSQ match -> quadrature in (10^(val+6))^2/tobs,
//     tobs from the TOA's own -tobs flag ("UNKNOWN"/missing -> 0, so the
//     TNSQ term degenerates to +inf exactly as in TEMPO2).
//
// The inflated toaErr then feeds the fit (psr_e), the cholesky GLS diagonal
// (rese^2, cholesky.C:126-129), residuals.dat's error column and out.tim.
// Phametron mirrors this with ONE mutation point — ToaInput::
// toa_uncertainty_us — so every downstream consumer sees the same value.
//
// ECORR/TNECORR (and TNSECORR) are not consumed here: in TEMPO2 mainline
// they never touch the preProcess covariance of the standard or -dcf fit;
// they feed the fit's per-epoch jitter constraint path (M5o, see the
// jitter-prior declarations below and DEVIATIONS #33). TNRed*/TNDM* spectral
// parameters are likewise stored as raw par lines until the Fourier-GP
// columns are assembled in fit/design_matrix.

#include "phametron/model/parameter.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace phametron {

class TimingModel;
struct ToaInput;

/// One flag-matched noise entry ("T2EFAC -fe 1400 1.5" scales the error of
/// every TOA whose flag "fe" (leading '-' optional, as in the .tim parser)
/// has value "1400").
struct NoiseSpec {
    std::string flag_id;  ///< flag name as written (leading '-' stripped on match)
    std::string flag_val; ///< flag value, exact string match
    double value = 0;     ///< scale (EFAC) / us (T2EQUAD) / log10 s (TNEQ, TNSQ)
};

/// Storage of the noise parameter families (TEMPO2's psr[] noise fields).
/// Neither these nor ECORR appear as ParameterValues: TEMPO2 keeps them in
/// dedicated fields too, and the .par writer emits them in textOutput's
/// block format.
struct NoiseParameters {
    std::vector<NoiseSpec> t2_efac;  ///< T2EFAC lines (.par and .tim share the pool)
    std::vector<NoiseSpec> t2_equad; ///< T2EQUAD lines
    double t2_global_efac = 1.0;     ///< .tim GLOBAL_EFAC (written as T2GLOBALEFAC is
                                     ///  not read by TEMPO2; default 1)
    std::vector<NoiseSpec> tnef;     ///< TNEF lines
    std::vector<NoiseSpec> tneq;     ///< TNEQ lines (log10 s)
    double tn_global_ef = 0;         ///< TNGlobalEF (gate: > 0)
    double tn_global_eq = 0;         ///< TNGlobalEQ (log10 s; gate: != 0)
    std::vector<NoiseSpec> tnsq;     ///< TNSQ lines (log10 s, quadrature / tobs)
    std::vector<NoiseSpec> ecorr;    ///< ECORR/TNECORR lines (stored; round-trips
                                     ///  back into the .par as "TNECORR")
    std::vector<NoiseSpec> nsecorr;  ///< ESCORR/TNSECORR lines (stored only)

    /// One TNBandNoise line: a band-limited Fourier-GP process acting only
    /// on observations whose (MHz) observing frequency falls in
    /// (lf, hf) — textOutput echoes the five fields back in order.
    struct BandNoiseSpec {
        double lf = 0;  ///< low frequency edge (MHz)
        double hf = 0;  ///< high frequency edge (MHz)
        double amp = 0; ///< log10 amplitude
        double gam = 0; ///< spectral index
        int c = 0;      ///< linear-frequency Fourier modes
    };
    std::vector<BandNoiseSpec> band; ///< TNBandNoise lines

    /// One TNGroupNoise line: a Fourier-GP process on the flag-selected
    /// subset (e.g. one backend/receiver group).
    struct GroupNoiseSpec {
        std::string flag_id;  ///< flag name as written (leading '-' kept on echo)
        std::string flag_val; ///< flag value, exact match
        double amp = 0;       ///< log10 amplitude
        double gam = 0;       ///< spectral index
        int c = 0;            ///< Fourier modes
    };
    std::vector<GroupNoiseSpec> group; ///< TNGroupNoise lines

    /// SWGP: the enterprise solar-wind GP (harmonic basis multiplied by the
    /// per-TOA spherical solar-wind prefactor).
    double swgp_amp = 0; ///< SWGPAmp (log10)
    double swgp_gam = 0; ///< SWGPGam (spectral index)
    int swgp_c = 0;      ///< SWGPC (Fourier modes)

    /// TNChrom: the chromatic Fourier-GP — the red-noise basis divided by
    /// (freqSSB/1.4 GHz)^TNChromIdx.
    double tn_chrom_amp = 0;        ///< TNChromAmp (log10)
    double tn_chrom_gam = 0;        ///< TNChromGam (spectral index of the PRIOR;
                                    ///  quirk: independent of the column's Idx)
    int tn_chrom_c = 0;             ///< TNChromC
    double tn_chrom_idx = 0;        ///< TNChromIdx / CHROM_INDEX (column exponent)
    int tn_chrom_log_freqs = 0;     ///< TNChromFLog
    double tn_chrom_log_factor = 0; ///< TNChromFLog_factor
    int tn_subtract_chrom = 0;      ///< TNsubtractChrom
    int tn_subtract_swgp = 0;       ///< TNsubtractSWGP

    // --- TempoNest spectral hyperparameters (readParfile.C:1784-1860) -------
    // TNRedAmp/Gam enable the Fourier-GP fit: 2*TNRedC linear + 2*TNRed_log_freqs
    // log-spaced sin/cos amplitudes become fitted columns with Gaussian-prior
    // constraint rows (constraints_nestlike_red).
    double tn_red_amp = 0;        ///< TNRedAmp  (log10 amplitude)
    double tn_red_gam = 0;        ///< TNRedGam  (spectral index)
    int tn_red_c = 0;             ///< TNRedC    (linear-frequency modes)
    double tn_red_amp2 = 0;       ///< TNRedAmp2 (second power law)
    double tn_red_gam2 = 0;       ///< TNRedGam2
    double tn_red_flow = 0;       ///< TNRedFLow (log10 of the flow factor)
    int tn_red_log_freqs = 0;     ///< TNRedFLog
    double tn_red_log_factor = 0; ///< TNRedFLog_factor
    double tn_red_corner = 0;     ///< TNRedCorner (in units of 1/Tspan)
    int tn_subtract_red = 0;      ///< TNsubtractRed (subtract the fitted
                                  ///  realisation from residuals)
    double tn_dm_amp = 0;         ///< TNDMAmp
    double tn_dm_gam = 0;         ///< TNDMGam
    int tn_dm_c = 0;              ///< TNDMC
    int tn_dm_log_freqs = 0;      ///< TNDMFLog
    double tn_dm_log_factor = 0;  ///< TNDMFLog_factor
    int tn_subtract_dm = 0;       ///< TNsubtractDM
    double tn_qp_period = 0;      ///< TN_QpPeriod (gate: > 0 adds the QP term)
    double tn_qp_ratio = 0;       ///< TN_QpRatio
    double tn_qp_sig = 0;         ///< TN_QpSig
    double tn_qp_lam = 0;         ///< TN_QpLam
    /// TNsubtractPoly packed word (t2fit_nestlike.h): bits 0-7 flags
    /// (bit0 = postfit subtraction, bit1 = basis subtraction), bits 8-15
    /// red Legendre order, 16-23 DM, 24-31 chromatic. initialise.C:231
    /// default: flags 1, all orders 2.
    std::uint64_t tn_subtract_poly = 1 | (2ULL << 8) | (2ULL << 16) | (2ULL << 24);

    // --- ECORR/TNSECORR jitter-fit state -----------------------------------
    // Every selected ECORR epoch becomes one constrained fitted parameter
    // (t2fit.C's "ECORR parameters" block + t2fit_nestlike_get_jitter_group):
    // observations within the 30 s same-observation window share a group.
    // The group map is per TOA sequence index (-1 = not selected); the
    // accumulated signal/uncertainty mirror obsn.TNWhiteSignal/TNWhiteErr
    // (reset at fit entry, filled by the jitter update handler).
    std::vector<int> tn_jitter_group;
    std::vector<double> tn_white_signal; ///< accumulated fitted jitter (s)
    std::vector<double> tn_white_err_sq; ///< accumulated err^2 (s^2)

    int tn_subtract_white = 0; ///< TNsubtractWhite (stored; residualtn only)

    // Fitted-realisation state for the chromatic and solar-wind families
    // (obsn.TNChromSignal / SWGPSignal): accumulated by their update
    // handlers, reset at fit entry. The chromatic postfit projection
    // (subtractTNPoly on the CM parameter) is a no-op unless CM itself is
    // fitted (the reference's nParams>0 guard); the SWGP postfit removes
    // the mean solar-wind amplitude when NE_SW is fitted.
    std::vector<double> tn_chrom_signal;
    std::vector<double> tn_chrom_err_sq;
    std::vector<double> swgp_signal;
    std::vector<double> swgp_err_sq;

    // Fitted-realisation state (obsn.TNRedSignal/TNDMSignal): accumulated by
    // the Fourier update handlers each fit iteration (zeroed at fit entry —
    // t2fit_prefit), parallel to the TOA sequence. Only consumed by
    // subtract_tn_poly (the polynomial projection removed from F0/F1/DM)
    // and the reference engine's average-residual diagnostic helpers.
    std::vector<double> tn_red_signal;
    std::vector<double> tn_dm_signal;
    /// Accumulated squared 1-sigma errors for the fitted realisations
    /// (obsn.TNRedErr/TNDMErr before t2fit_postfit's sqrt). Chromatic and
    /// solar-wind squared errors live above; together these feed the output
    /// plugins' tn*err tokens.
    std::vector<double> tn_red_err_sq;
    std::vector<double> tn_dm_err_sq;
};

/// Register the noise .par descriptors (T2EFAC, T2EQUAD, TNEF, TNEQ,
/// TNGlobalEF, TNGlobalEQ, TNSQ, ECORR/TNECORR, ESCORR/TNSECORR).
void register_noise_descriptors(ParameterRegistry& registry);

/// Merge the noise entries read from a .tim file (.tim T2EFAC/T2EQUAD/
/// GLOBAL_EFAC share psr[]'s pools with the .par ones; TEMPO2 reads the
/// .par first, so tim entries append after par entries).
void merge_tim_noise(TimingModel& model, const NoiseParameters& tim_noise);

/// ECORR/TNSECORR flag selector for one TOA (t2Fit_nestlike_jitterSelector):
/// the index of the matching ECORR entry, offset by the ECORR count for
/// TNSECORR entries; -1 when none matches, -2 when more than one matches
/// (overlapping selectors — the caller refuses the fit loudly).
int ecorr_selector(const NoiseParameters& noise, const ToaInput& toa);

/// Build the per-TOA jitter group map (t2fit_nestlike_get_jitter_group):
/// within each selector, non-deleted TOAs sorted by SAT form one group per
/// observation, split when consecutive TOAs are more than 30 s apart.
/// Unselected/deleted TOAs carry -1.
std::vector<int> build_ecorr_jitter_groups(const NoiseParameters& noise,
                                           const std::vector<ToaInput>& toas);

/// The prior sigma in microseconds for one jitter group's representative TOA
/// (constraints_nestlike_jitter): the ECORR value as-is, or the TNSECORR
/// value scaled by sqrt(tobs/3600). Throws on invalid -tobs or value.
double ecorr_jitter_value_us(const NoiseParameters& noise,
                             const ToaInput& representative,
                             int group);

/// Fold T2/TN EFAC/EQUAD into toa_uncertainty_us (preProcess.C:314-415
/// port; all TOAs including deleted ones, TEMPO2's obsn loop has no
/// deleted check).
void apply_noise_inflation(const TimingModel& model, std::vector<ToaInput>& toas);

} // namespace phametron
