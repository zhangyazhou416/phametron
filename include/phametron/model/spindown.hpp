#pragma once

// SpindownComponent — the first and simplest phase component: the Taylor
// expansion of the spin frequency, F0..F12, referenced to PEPOCH.
//
// TEMPO2 formResiduals.C (phase1/phase3 accumulation):
//     phase = F0*dt + F1/2*dt^2 + F2/6*dt^3 + ... + F12/13!*dt^13
//     dt    = (BAT - PEPOCH) * 86400   [seconds]
//
// Terms are only added for parameters that are actually set (paramSet==1 in
// TEMPO2); unset higher derivatives contribute nothing.
//
// Reference: Hobbs, Edwards & Manchester 2006, MNRAS 369, 655 (Section 2,
// spin-down expansion); Edwards et al. 2006, MNRAS 372, 1549, Eq. (35).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <vector>

namespace phametron {

/// Maximum number of spin-frequency derivatives supported.
/// TEMPO2: MAX_FREQ_DERIVATIVES (F0 -> F12).
inline constexpr int kMaxFrequencyDerivatives = 13;

/// Pure spin-phase kernel — TEMPO2 formResiduals.C, replicated exactly.
///
/// The F0 term is NOT the naive F0*dt: TEMPO2 splits integer parts to keep
/// precision at huge pulse numbers,
///
///   nf0  = (int)F0,  ff0 = F0 - nf0
///   ntpd = (int)bbat - (int)pepoch
///   ftpd = (bbat - (int)bbat) - (pepoch - (int)pepoch) + torb/86400
///   phase_F0 = (nf0*ftpd + ntpd*ff0 + ftpd*ff0) * 86400
///
/// and the higher derivatives use the plain Taylor form
///
///   phase_Fk = sum_{k>=1} F_k * dt^(k+1) / (k+1)!   (dt in seconds)
///
/// @param frequencies F0..Fk in Hz
/// @param set_flags   which Fk are actually set (unset -> not accumulated)
/// @param bbat        barycentric binary arrival time (days)
/// @param pepoch      PEPOCH (days)
/// @param torb_seconds orbital binary delay (TEMPO2 `torb`) in seconds; it
///                    enters deltaT and ftpd exactly as formResiduals.C does
///                    (0 without a binary model)
long_double spin_phase_cycles(const std::vector<long_double>& frequencies,
                              const std::vector<bool>&        set_flags,
                              MJD                             bbat,
                              MJD                             pepoch,
                              long_double                     torb_seconds = 0);

/// Naive analytic kernel (F0*dt + sum F_k dt^(k+1)/(k+1)!) kept for the
/// derivative unit tests — mathematically identical to spin_phase_cycles,
/// different rounding.
long_double spin_phase_cycles_naive(const std::vector<long_double>& frequencies,
                                    const std::vector<bool>&        set_flags,
                                    Seconds                         delta_t);

/// Analytic phase derivative wrt F_k: dt^(k+1) / (k+1)! cycles per Hz.
/// Unit tests check this against a central-difference numeric derivative.
long_double spin_phase_derivative_cycles_per_hz(const std::vector<long_double>& frequencies,
                                                const std::vector<bool>&        set_flags,
                                                int                             k,
                                                Seconds                         delta_t);

/// The spin phase component. Owns the F0..F12 and PEPOCH parameter
/// descriptors (registered via parameter_registry()).
class SpindownComponent final : public PhaseComponent {
public:
    std::string_view name() const override { return "Spindown"; }

    /// Phase in cycles at the observation BAT, referenced to the model's
    /// PEPOCH. Unset Fk contribute nothing (TEMPO2 paramSet semantics).
    long_double phase(const TimingContext& ctx) const override;
};

} // namespace phametron
