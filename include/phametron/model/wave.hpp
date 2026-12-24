#pragma once

// WAVE family — the "fitwaves" sinusoidal expansion (TEMPO2 param_wave_om
// + wave_sine/wave_cos arrays; t2fit_fitwaves.C + formResiduals.C:812-870).
//
// Par grammar (readParfile.C:1074-1117):
//   WAVEEPOCH <mjd>            expansion epoch (param_waveepoch)
//   WAVE_OM <rad/day>          fundamental angular frequency
//   WAVE_FREQ <yr^-1>          same, converted: val *= 2*pi/365.25
//   WAVE_SCALE <0|1|2>         0 = time wave, 1 = DM wave, 2 = both
//   WAVE_SIN<n> <value>        sine amplitude of harmonic n (glued index;
//                              sscanf(str+8) — a space before the number
//                              is unparseable in TEMPO2 itself)
//   WAVE_COS<n> <value>        cosine amplitude
//   WAVE<n> <sin> <cos>        two-value shorthand for harmonic n
//   WAVDM_OM / WAVDM<n> / WAVEEPOCH_DM — the DM-wave twin family
//
// Phase contribution (formResiduals.C:812-870, folded into phase5):
//   phaseW += [sin_k sin(om (k+1) dt) + cos_k cos(om (k+1) dt)] * F0
//   (scale 1/2: the DM pairs divide by DM_CONST * freq_MHz^2)
// with dt = bbat - WAVEEPOCH in days, om in rad/day, amplitudes in
// seconds, freq in MHz.
//
// Fit columns (t2FitFunc_fitwaves): 2*nWhite columns, even = cos, odd =
// sin, harmonic floor(k/2)+1, argument (x - Xoff) with
// Xoff = WAVEEPOCH - PEPOCH; DM variants carry the 1/(DM_CONST f^2)
// factor. Updates subtract the delta from the amplitudes
// (t2UpdateFunc_fitwaves: wave_cos[k/2] -= val etc.).

#include "phametron/core/long_double.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <string_view>
#include <vector>

namespace phametron {

class ParameterRegistry;
class TimingModel;

/// The wave-family state (TEMPO2's wave_sine/wave_cos arrays and the DM
/// twin), owned by TimingModel.
struct WaveState {
    std::vector<long_double> sine;    ///< wave_sine[k], seconds
    std::vector<long_double> cosine;  ///< wave_cos[k], seconds
    std::vector<long_double> sine_dm; ///< wave_sine_dm[k]
    std::vector<long_double> cosine_dm;
    int scale = 0; ///< waveScale (0 time, 1 DM, 2 both)
};

/// The phase component adding the wave expansion to the model phase
/// (formResiduals.C:812-870 port; reads the wave state via the context's
/// model).
class WaveComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "wave"; }
    long_double phase(const struct TimingContext& ctx) const override;
};

/// Register the WAVEEPOCH/WAVE_OM/WAVE_FREQ parameter descriptors.
void register_wave_descriptors(ParameterRegistry& registry);

/// The model's wave state (TimingModel owns it; defined in timing_model.cpp).
WaveState& wave_state(TimingModel& model);
const WaveState& wave_state(const TimingModel& model);

/// The wave expansion's phase contribution in cycles
/// (formResiduals.C:812-874 port).
long_double wave_component_phase(const TimingModel& model,
                                 const ToaInput& toa,
                                 const ToaCache& cache);

/// The WAVE_SIN<n>/WAVE_COS<n>/WAVE<n>/WAVDM*/WAVE_SCALE special-cased
/// lines: apply one to the model's wave state (called from the par
/// reader's dispatch before the registry lookup, like JUMP). Returns true
/// when the line was a wave-family line.
bool apply_wave_line(const std::string& upper_name,
                     const std::string& raw_line,
                     TimingModel& model);

} // namespace phametron
