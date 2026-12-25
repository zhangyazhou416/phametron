#pragma once

// Exponential and Gaussian profile events — TEMPO2 formResiduals.C phase4
// (lines 680-737) and t2fit_glitch.C t2FitFunc_expdip/t2FitFunc_gausdip.
//
// The two families are indexed 1..kMaxProfileEvents (TEMPO2 initialise.C
// aSize = 40):
//
//   EXPEP_n     epoch of the exponential dip (MJD, bbat)
//   EXPPH_n     amplitude/phase scale (cycles/Hz-normalised)
//   EXPTAU_n    decay time scale (days)
//   EXPINDEX_n  frequency power-law index (default -2 when unset)
//   GAUSEP_n    epoch of the Gaussian dip (MJD, bbat)
//   GAUSAMP_n   amplitude
//   GAUSSIG_n   Gaussian width (days)
//   GAUSINDEX_n frequency power-law index (default 0 when unset)
//
// Residual contribution (cycles, added to formResiduals' phase4):
//
//   exponential:  dt = bbat - EXPEP_n,  dt > 0 only
//                 phase += EXPPH_n * (freqSSB/1.4e9)^gamma * exp(-dt/EXPTAU_n) * F0
//   Gaussian:     dt = bbat - GAUSEP_n
//                 phase += GAUSAMP_n * (freqSSB/1.4e9)^gamma
//                          * exp(-dt^2 / (2*GAUSSIG_n^2)) * F0
//
// Fit columns use the reference's derivatives in seconds (residual units),
// including its quirks (the Gaussian width derivative has a /6 factor;
// the exponential derivatives use long-double expl for the dt/tau terms).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/toa.hpp"

#include <string>

namespace phametron {

class TimingModel;

/// Maximum index n for the EXP*/GAUS* parameter families (TEMPO2 aSize=40).
inline constexpr int kMaxProfileEvents = 40;

enum class ProfileEventModel {
    None,
    Exp,
    Gaus,
};

enum class ProfileEventKind {
    None,
    Epoch, // EXPEP / GAUSEP
    Phase, // EXPPH
    Tau,   // EXPTAU
    Index, // EXPINDEX / GAUSINDEX
    Amp,   // GAUSAMP
    Sigma, // GAUSSIG
};

struct ProfileEventRef {
    ProfileEventModel model = ProfileEventModel::None;
    ProfileEventKind kind = ProfileEventKind::None;
    int index = 0; // 1-based event number
};

/// Parse a canonical parameter name ("EXPEP_1", "GAUSINDEX_2", ...).
ProfileEventRef parse_profile_event_parameter(const std::string& canonical_name);

/// Canonical parameter name for one event slot ("EXPEP_1", ...).
std::string
profile_event_parameter_name(ProfileEventModel model, ProfileEventKind kind, int index);

/// Add the exponential + Gaussian event phase terms (cycles) to `phase`,
/// in the reference's phase4 addition order (all exponential events, then
/// all Gaussian events). Does nothing when no event epoch is set.
void add_profile_event_phase_cycles(const TimingModel& model,
                                    MJD bbat,
                                    double freq_ssb_hz,
                                    long_double& phase);

/// One design-matrix cell for an event parameter (t2FitFunc_expdip /
/// t2FitFunc_gausdip): residual seconds per unit parameter. Returns 0 for
/// non-event names or before the event epoch.
double profile_event_column_value(const TimingModel& model,
                                  const ToaCache& cache,
                                  const std::string& canonical_name);

/// The phase component wrapper used by TimingModel composition.
class ProfileEventComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "ProfileEvent"; }

    long_double phase(const TimingContext& ctx) const override;
};

/// Register EXPEP_n/EXPPH_n/EXPTAU_n/EXPINDEX_n and
/// GAUSEP_n/GAUSAMP_n/GAUSSIG_n/GAUSINDEX_n descriptors (n = 1..40).
void register_profile_event_descriptors(ParameterRegistry& registry);

} // namespace phametron
