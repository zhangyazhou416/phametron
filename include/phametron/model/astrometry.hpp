#pragma once

// Astrometry: pulsar sky position handling and the barycentric delay chain.
//
// Everything in this file is a faithful port of the corresponding TEMPO2
// routine (named in each function's comment), with the god-object accesses
// replaced by explicit arguments. Conventions:
//   - angles in radians internally (h:m:s / d:m:s parsed on the way in);
//   - solar system vectors in light seconds (EphemerisState);
//   - all delay arithmetic in `double`, matching TEMPO2's precision choices;
//   - the final BAT assembly in long double (formBats.C).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/model/parameter.hpp"

#include <string>

namespace phametron {

class TimingModel; // forward

/// Parse "hh:mm:ss.s" (or space-separated) into turns of 24h — TEMPO2
/// tempo2Util.C hms_turn. Throws InvalidArgument on unparseable text.
double parse_hms_turn(const std::string& text);

/// Parse "-dd:mm:ss.s" into turns of 360 degrees — TEMPO2 dms_turn.
double parse_dms_turn(const std::string& text);

/// The pulsar's celestial-frame state — TEMPO2 vectorPulsar.C.
/// position: unit vector at (RAJ, DECJ);
/// velocity: from PMRA/PMDEC, in radians per century (zero when unset);
/// acceleration: from PMRA2/PMDEC2, radians per century^2.
struct PulsarSkyState {
    double position[3];
    double velocity[3];
    double acceleration[3];
};

/// Build the sky state from the model's astrometric parameters.
/// TEMPO2 vectorPulsar.C, ported line-for-line (including the PMRA/cos(dec)
/// convention and the mas/yr -> rad/century conversion).
PulsarSkyState compute_sky_state(const TimingModel& model);

/// Per-TOA astrometric quantities computed by the barycentric stage.
/// (TEMPO2 spreads these over pulsar.obsn[]; they live together here.)
struct AstrometricDelays {
    double roemer_seconds = 0;      ///< TEMPO2 obsn.roemer (incl. PM/PX terms)
    double shapiro_sun_seconds = 0; ///< TEMPO2 obsn.shapiroDelaySun
    double psr_position[3] = { 0,
                               0,
                               0 }; ///< TEMPO2 obsn.psrPos (PM-propagated, normalized)
};

/// The Roemer + solar-Shapiro iteration — TEMPO2 calculate_bclt.C, ported
/// line-for-line (double arithmetic, 1e-10 s convergence, 100-iteration cap).
/// @param sky_state      pulsar position/velocity/acceleration
/// @param earth_ssb      Earth centre w.r.t. SSB (light seconds)
/// @param sun_ssb        Sun w.r.t. SSB (light seconds)
/// @param parallax_mas   PX in mas (0 when unset)
/// @param sat_days       the SAT (MJD days) — iteration time reference
/// @param posepoch_days  POSEPOCH (MJD days)
/// @param tt_correction_seconds  getCorrectionTT + correctionTT_TB (0 for M2a)
AstrometricDelays compute_astrometric_delays(const PulsarSkyState& sky_state,
                                             const EphemerisState& earth_ssb,
                                             const EphemerisState& sun_ssb,
                                             long_double parallax_mas,
                                             MJD sat_days,
                                             MJD posepoch_days,
                                             double tt_correction_seconds,
                                             const double* observatory_earth = nullptr,
                                             double pmrv = 0.0,
                                             bool observatory_to_ssb = false);

/// Parameter descriptors owned here: RAJ, DECJ (angle parsing into radians),
/// PMRA, PMDEC, PMRA2, PMDEC2, PX, POSEPOCH.
void register_astrometry_descriptors(ParameterRegistry& registry);

} // namespace phametron
