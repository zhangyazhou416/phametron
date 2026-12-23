#pragma once

// Shared DD-family orbit core — the exact numerical path of TEMPO2
// DDmodel.C, parametrised over the four quantities that vary across the DD
// model family:
//
//   DD   : si/m2 from SINI/M2,     dr/dth from DR/DTH
//   DDH  : si/m2 from H3/STIG,     dr = dth = 0   (Freire & Wex 2010)
//
// The core itself is a verbatim transcription of DDmodel.C (long double
// throughout); callers only choose the inputs.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

namespace phametron {

class TimingModel;

/// Orbit delay (torb, seconds) at `bbat` for the DD-family equations.
/// @param si  sin(inclination) (Shapiro delay)
/// @param m2  companion mass in TEMPO2's internal TSUN units (solar masses
///            times 4.925490947e-6) — exactly the `m2` that DDmodel.C uses
///            after its `am2*SUNMASS` scaling; DDH passes h3/stig^3 directly
/// @param dr  DD delta_r (0 for DDH)
/// @param dth DD delta_theta (0 for DDH)
long_double dd_delay_core(const TimingModel& model, MJD bbat,
                          long_double si, long_double m2_tsun,
                          long_double dr, long_double dth);

} // namespace phametron
