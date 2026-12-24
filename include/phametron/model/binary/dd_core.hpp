#pragma once

// Shared DD-family orbit core — the exact numerical path of TEMPO2
// DDmodel.C, parametrised over the four quantities that vary across the DD
// model family:
//
//   DD   : si/m2 from SINI/M2,     dr/dth from DR/DTH
//   DDH  : si/m2 from H3/STIG,     dr = dth = 0   (Freire & Wex 2010)
//   DDS  : si from SHAPMAX,        dr = dth = 0
//
// The core itself is a verbatim transcription of DDmodel.C (long double
// throughout); callers only choose the inputs. The companion structure
// DDFamilyQuantities exposes the per-TOA intermediates that the derivative
// branches (param >= 0 in the TEMPO2 originals) reuse — csigma/ce/cx/...
// are the DD Eq. 62a-62k partial derivatives.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

namespace phametron {

class TimingModel;

/// Per-TOA intermediates of the DD-family delay path, needed by the
/// derivative branches (DD Eq. 62a-62k partials). Names follow the TEMPO2
/// originals: cu/su = cos/sin of eccentric anomaly, ae = eccentric term of
/// the angle of periastron, brace = Shapiro horizon factor, ...
struct DDFamilyQuantities {
    long_double phase;            // orbital phase (cycles fraction, rad)
    long_double u;                // eccentric anomaly
    long_double su, cu;           // sin/cos of u
    long_double onemecu;          // 1 - ecc*cos(u)
    long_double ae;               // 2*pi*orbits + atan2-term - phase
    long_double omega;            // longitude of periastron at this TOA (rad)
    long_double sw, cw;           // sin/cos of omega
    long_double dre, drep, drepp; // Roemer terms (DD Eq. 46-48)
    long_double anhat;            // an / onemecu
    long_double sqr1me2;          // sqrt(1-ecc^2)
    long_double cume;             // cu - ecc
    long_double brace;            // Shapiro horizon factor (DD Eq. 27)
    long_double dlogbr;           // log(brace)
    long_double si;               // sin(i) actually used (possibly clamped/derived)
    long_double m2_tsun;          // companion mass in TSUN units actually used
    long_double x, ecc;           // apparent A1 and eccentricity at this TOA
};

/// Orbit delay (torb, seconds) at `bbat` for the DD-family equations.
/// @param si          sin(inclination) (Shapiro delay)
/// @param m2_tsun     companion mass in TEMPO2's internal TSUN units (solar
///                    masses times 4.925490947e-6) — exactly the `m2` that
///                    DDmodel.C uses after its `am2*SUNMASS` scaling; DDH
///                    passes h3/stig^3 directly
/// @param dr          DD delta_r (0 for DDH)
/// @param dth         DD delta_theta (0 for DDH)
/// @param quantities  optional output of the per-TOA intermediates
long_double dd_delay_core(const TimingModel& model,
                          MJD bbat,
                          long_double si,
                          long_double m2_tsun,
                          long_double dr,
                          long_double dth,
                          DDFamilyQuantities* quantities = nullptr);

} // namespace phametron
