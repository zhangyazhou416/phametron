#pragma once

// GlitchComponent — glitch phase (TEMPO2 formResiduals.C phase4 block).
//
// A glitch n is anchored at GLEP_n (MJD). For observations at or after the
// glitch epoch the accumulated spin phase gains (cycles):
//
//   GLPH_n + GLF0_n*dt1 + GLF1_n*dt1^2/2 + GLF2_n*dt1^3/6
//         + GLF0D_n *GLTD_n *86400*(1-exp(-dt1/86400/GLTD_n ))
//         + GLF0D2_n*GLTD2_n*86400*(1-exp(-dt1/86400/GLTD2_n))
//         + GLF0D3_n*GLTD3_n*86400*(1-exp(-dt1/86400/GLTD3_n))
//
//   dt1 = deltaT - (GLEP_n - PEPOCH)*86400   [seconds]
//   deltaT = (bbat - PEPOCH)*86400 + torb    (the spin-phase deltaT — the
//           glitch gate `tp >= tgl` therefore includes torb, as in TEMPO2)
//
// Unset GLxxx_n contribute zero (TEMPO2 val[] defaults); GLTD_n == 0 makes
// its exponential term vanish (expf = 1). GLF0D_n without GLTD_n therefore
// does nothing — TEMPO2's own algebra, ported as-is. Note the exponential
// decay applies to the accumulated PHASE (Hz * days * 86400 * (1-exp)),
// not as a frequency term.
//
// Parameter spelling (readParfile.C): the underscore is mandatory —
// `GLEP_1 53099.9`, `GLF0D2_1 ...`. Up to 20 glitches (TEMPO2
// initialise.C: aSize = 20 for GLEP/GLPH/GLF0/GLF1/GLF2, 40 for the
// exponential families; 20 covers every published use here).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <string>

namespace phametron {

/// Maximum glitch index n supported (TEMPO2 initialise.C aSize = 20).
inline constexpr int kMaxGlitches = 20;

/// Maximum NUDOT switch index (TEMPO2 initialise.C: param_nudot_epoch/_amp/
/// _transition_time aSize = 32).
inline constexpr int kMaxNudotSwitches = 32;

/// Which glitch parameter a name is (canonical upper-case, "GLF0_1" form).
enum class GlitchParamKind {
    None,
    Epoch,    // GLEP_n
    Phase,    // GLPH_n          (cycles)
    Freq,     // GLF0_n          (Hz)
    FreqDot,  // GLF1_n          (Hz/s)
    FreqDot2, // GLF2_n          (Hz/s^2)
    Tau,      // GLTD_n/2/3      (days)
    Decay,    // GLF0D_n/2/3     (Hz)
};

struct GlitchParamRef {
    GlitchParamKind kind = GlitchParamKind::None;
    int index = 0;  // 1-based glitch number n
    int family = 0; // exponential family 0/1/2 (GLTD_n -> 0 ...)
};

/// Parse a canonical parameter name into its glitch reference; kind None
/// when the name is not a glitch parameter.
GlitchParamRef parse_glitch_parameter(const std::string& canonical_name);

/// Canonical name for a glitch parameter ("GLF0_3").
std::string glitch_parameter_name(GlitchParamKind kind, int index, int family = 0);

/// The glitch phase contribution (cycles) for one observation — TEMPO2
/// formResiduals.C phase4, replicated term-by-term including the
/// long-double/double truncation of the second/third exponentials.
long_double
glitch_phase_cycles(const TimingModel& model, MJD bbat, long_double torb_seconds);

/// The NUDOT-switch phase contribution (cycles) for one observation —
/// formResiduals.C:660-678 verbatim (double arithmetic): a smooth spin-
/// frequency step of NUDOT_AMP_n (Hz/s... the accumulated phase form of a
/// nudot change) starting at NUDOT_EPOCH_n over the transition window
/// NUDOT_TIME_n (days):
///
///   tp <  tgl                   -> 0
///   tgl < tp < tgl + w          -> delta * (tp-tgl)^3 / (6 w)
///   tp >= tgl + w               -> delta*(tp-tgl-w)^2/2
///                                 + delta*w*(tp-tgl-w)/2 + delta*w^2/6
///
/// with tp/tgl in seconds from PEPOCH (the glitch block's tp), w in
/// seconds (0 when NUDOT_TIME_n unset). No fit columns exist in TEMPO2 —
/// the switches are residual-only.
long_double
nudot_phase_cycles(const TimingModel& model, MJD bbat, long_double torb_seconds);

/// One design-matrix cell of the glitch column family (t2FitFunc_stdGlitch
/// port): 0 before GLEP_n, otherwise the per-parameter derivative in the
/// scaled fit units (GLF2 keeps the 1e9 column scaling). `name` is the
/// canonical GLxxx_n parameter.
double glitch_column_value(const TimingModel& model,
                           const ToaCache& cache,
                           const std::string& name);

/// The glitch phase component. Registers no parameters itself — the
/// descriptors live in register_glitch_descriptors (parameter registry).
class GlitchComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "Glitch"; }

    /// Accumulated glitch phase in cycles at the observation (0 before the
    /// first glitch epoch; throws only when glitches are set but PEPOCH is
    /// not).
    long_double phase(const TimingContext& ctx) const override;
};

/// Register the GLEP/GLPH/GLF0/GLF1/GLF2/GLTD(2,3)/GLF0D(2,3) descriptor
/// families (n = 1..kMaxGlitches) with the parameter registry.
void register_glitch_descriptors(ParameterRegistry& registry);

/// Register the NUDOT_EPOCH_n/NUDOT_AMP_n/NUDOT_TIME_n descriptor families
/// (n = 1..kMaxNudotSwitches) plus the bare `NUDOT_AMP` alias whose value
/// fills every element with alternating signs (readParfile.C:737-746; the
/// materialised per-element values are hidden from the .par output).
void register_nudot_descriptors(ParameterRegistry& registry);

} // namespace phametron
