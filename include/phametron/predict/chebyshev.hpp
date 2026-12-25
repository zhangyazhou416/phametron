#pragma once

// 2D Chebyshev predictive phase model — a faithful port of the reference
// implementation's `-pred "args"` mode (tempo2.C's predictor block,
// tempo2pred.c, cheby2d.c, cheby2d_int.C).
//
// The pulsar's model phase as a function of (MJD, observing frequency) is
// sampled on the Chebyshev node grid of a time-frequency rectangle, with
// the dispersion term removed via a single "dispersion_constant" fitted
// from the middle column of the grid, and expressed as a 2D Chebyshev
// expansion stored in t2pred.dat:
//
//   ChebyModelSet <nsegments> segments
//   ChebyModel BEGIN
//   PSRNAME ... / SITENAME ... / TIME_RANGE ... / FREQ_RANGE ...
//   DISPERSION_CONSTANT ...
//   NCOEFF_TIME <nx> / NCOEFF_FREQ <ny>
//   COEFFS <c> ... (three per line)
//   ChebyModel END
//
// Phase evaluation at (mjd, freq_MHz):
//   phase = sum_{i,j} c_ij T_i(x) T_j(y) + dispersion_constant / freq^2
// with x, y mapping the segment ranges onto [-1, 1]. The file also carries
// the time-derivative coefficients (ChebyModel_Write builds them on read/
// construction) for Doppler-corrected folding tools.
//
// The argument string grammar (getInputs.C/tempo2.C):
//   "sitename mjd1 mjd2 freq1 freq2 ntimecoeff nfreqcoeff seg_length(s)"

#include "phametron/core/long_double.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/model/timing_model.hpp"

#include <string>
#include <vector>

namespace phametron {

/// The parsed `-pred` argument string.
struct PredictorSpec {
    std::string site; ///< observatory code, or '@' for barycentric
    long_double mjd_start = 0;
    long_double mjd_end = 0;
    long_double freq_start = 0;     ///< MHz
    long_double freq_end = 0;       ///< MHz
    int ntimecoeff = 0;             ///< Chebyshev terms in time
    int nfreqcoeff = 0;             ///< Chebyshev terms in frequency
    long_double segment_length = 0; ///< segment length in DAYS
};

/// A 2D Chebyshev coefficient block (cheby2d.c's Cheby2D).
struct Cheby2D {
    int nx = 0;
    int ny = 0;
    std::vector<long_double> coeff; ///< row-major: coeff[j*nx + i]
};

/// One time-frequency segment of the predictor (cheby2d.c's ChebyModel).
struct ChebyModel {
    std::string psrname;
    std::string sitename;
    long_double mjd_start = 0;
    long_double mjd_end = 0;
    long_double freq_start = 0;
    long_double freq_end = 0;
    long_double dispersion_constant = 0;
    Cheby2D cheby;
    Cheby2D frequency_cheby; ///< d/dx coefficients (cycles per half-span)
};

/// The full predictor: one segment per time chunk (ChebyModelSet).
struct ChebyModelSet {
    std::vector<ChebyModel> segments;
};

/// The outcome of the reference's self-test: RMS and max-abs residuals of
/// the Chebyshev approximation against directly evaluated model phases, in
/// SECONDS (phase / F0).
struct PredictorTestResult {
    long_double rms_seconds = 0;
    long_double mav_seconds = 0;
};

/// Evaluate a 2D Chebyshev expansion at normalised coordinates x, y in
/// [-1, 1] (Clenshaw recurrence; the reference's Cheby2D_Evaluate).
long_double cheby2d_evaluate(const Cheby2D& cheby, long_double x, long_double y);

/// Phase (cycles) of one segment at (mjd, freq_MHz): the expansion at the
/// normalised coordinates plus dispersion_constant / freq^2
/// (ChebyModel_GetPhase).
long_double
cheby_model_get_phase(const ChebyModel& segment, long_double mjd, long_double freq_mhz);

/// Instantaneous frequency (Hz) from the derivative block
/// (ChebyModel_GetFrequency: dphase/dx * 2/(mjd_end-mjd_start)/86400).
long_double cheby_model_get_frequency(const ChebyModel& segment,
                                      long_double mjd,
                                      long_double freq_mhz);

/// Phase from the predictor set: the segment covering mjd nearest its
/// centre (the reference's ChebyModelSet_GetNearest — overlapping segment
/// ranges pick the segment whose midpoint is closest to mjd).
long_double cheby_model_set_get_phase(const ChebyModelSet& set,
                                      long_double mjd,
                                      long_double freq_mhz);

/// Build the predictor for `model`, write t2pred.dat (current working
/// directory, as the reference does) and run its self-test. The model is
/// treated as configured (typically pre-fit — the reference runs -pred
/// before the fit loop). Throws ParFileError on a malformed spec / missing
/// TZR parameters (after applying the reference defaults), and ephemeris
/// errors propagate from the pipeline.
///
/// The reference's own messages ("Calculating predictor >site<", the odd-
/// coefficient adjustments, the TZR defaults) go through the logger.
PredictorTestResult write_predictor(TimingModel& model,
                                    const Ephemeris* ephemeris,
                                    const PredictorSpec& spec);

} // namespace phametron
