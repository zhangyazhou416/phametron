// TimingModel implementation: parameter storage + component composition.

#include "phametron/model/binary/binary_model.hpp"
#include "phametron/model/event.hpp"
#include "phametron/model/glitch.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/shapelet.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

TimingModel::TimingModel()
{
    // M1 composition: spin expansion only. M2 inserts the delay chain
    // (astrometry, solar system) and M3 the binary components — this
    // constructor is where the composition grows, nowhere else changes.
    phase_components_.push_back(std::make_unique<SpindownComponent>());
    // The FD family shares TEMPO2's phaseJ accumulator with the jumps
    // (formResiduals.C:766-799: phaseJ -= FD/FDDC/FDJUMP terms), so it sits
    // directly after the spin/jump component.
    phase_components_.push_back(std::make_unique<FdComponent>());
    phase_components_.push_back(std::make_unique<GlitchComponent>());
    // Exponential/Gaussian profile events share formResiduals.C phase4 with
    // the glitch/NUDOT block; they follow it in the reference accumulation.
    phase_components_.push_back(std::make_unique<ProfileEventComponent>());
    phase_components_.push_back(std::make_unique<WaveComponent>());
    // The clock-offset term shares the reference's phaseW accumulator with
    // the waves (formResiduals.C:1584 follows the fitwaves block).
    phase_components_.push_back(std::make_unique<ClockOffsComponent>());
    phase_components_.push_back(std::make_unique<IfuncComponent>());
    phase_components_.push_back(std::make_unique<GwComponent>());
    phase_components_.push_back(std::make_unique<QuadComponent>());
    phase_components_.push_back(std::make_unique<ShapeletComponent>());
}

void TimingModel::set_parameter(ParameterValue value)
{
    value.prefit_value = value.value; // prefit snapshot == parsed value until a fit runs
    // The map keys are canonical upper-case names (normalize_param_name); the
    // mixed-case outpar spellings (e.g. QIFUNC_p) resolve through
    // find_parameter's normalization.
    parameters_[normalize_param_name(value.name)] = std::move(value);
}

// ---------------------------------------------------------------------------
// Par-file parameter links (readParfile.C:2793-2830 + tempo2Util.C
// getParameterValue). The linked parameter stores the source name in its
// `text` (e.g. SINI KIN → SINI.text = "KIN"); the value is recomputed from
// the source at parse time and after every fit update so that fitted
// source parameters (PX, KIN, STIG, DM) propagate into the derived ones.
// ---------------------------------------------------------------------------
void resolve_parameter_links(TimingModel& model)
{
    // DSHK PX: the Shklovskii distance is the inverse parallax (kpc):
    // getParameterValue param_dshk → 1.0 / param_px.val[0].
    if (ParameterValue* dshk = model.find_parameter("DSHK");
        dshk != nullptr && dshk->is_set && normalize_param_name(dshk->text) == "PX") {
        const ParameterValue* px = model.find_parameter("PX");
        if (px != nullptr && px->is_set) {
            dshk->value = 1.0L / px->value;
        }
    }
    // SINI KIN: sin(i) = sin(KIN in degrees · π/180). getParameterValue:
    // sin(param_kin.val[0]/180*M_PI) — the long-double KIN with the double
    // M_PI constant, promoted in the product.
    if (ParameterValue* sini = model.find_parameter("SINI");
        sini != nullptr && sini->is_set && normalize_param_name(sini->text) == "KIN") {
        const ParameterValue* kin = model.find_parameter("KIN");
        if (kin != nullptr && kin->is_set) {
            sini->value = std::sin(kin->value / 180.0L * static_cast<long_double>(M_PI));
        }
    }
    // KIN STIG: inclination from the orthometric ratio
    // i = asin(2ζ/(1+ζ²)) in degrees (getParameterValue param_kin linkTo
    // param_stig).
    if (ParameterValue* kin = model.find_parameter("KIN");
        kin != nullptr && kin->is_set && normalize_param_name(kin->text) == "STIG") {
        const ParameterValue* stig = model.find_parameter("STIG");
        if (stig != nullptr && stig->is_set) {
            kin->value =
                std::asin((2.0L * stig->value) / (1.0L + stig->value * stig->value))
                * 180.0L / static_cast<long_double>(M_PI);
        }
    }
    // DMMODEL DM: the DMMODEL gate value becomes the DM itself
    // (getParameterValue param_dmmodel linkTo param_dm → param_dm.val[0];
    // dm_delays.C:165 meanDM).
    if (ParameterValue* dmmodel = model.find_parameter("DMMODEL");
        dmmodel != nullptr && dmmodel->is_set
        && normalize_param_name(dmmodel->text) == "DM") {
        const ParameterValue* dm = model.find_parameter("DM");
        if (dm != nullptr && dm->is_set) {
            dmmodel->value = dm->value;
        }
    }
}

const ParameterValue* TimingModel::find_parameter(const std::string& canonical_name) const
{
    auto it = parameters_.find(normalize_param_name(canonical_name));
    if (it == parameters_.end()) {
        it = parameters_.find(canonical_name);
    }
    return (it != parameters_.end()) ? &it->second : nullptr;
}

ParameterValue* TimingModel::find_parameter(const std::string& canonical_name)
{
    auto it = parameters_.find(normalize_param_name(canonical_name));
    if (it == parameters_.end()) {
        it = parameters_.find(canonical_name);
    }
    return (it != parameters_.end()) ? &it->second : nullptr;
}

long_double TimingModel::numeric_or(const std::string& canonical_name,
                                    long_double fallback) const
{
    const ParameterValue* value = find_parameter(canonical_name);
    return (value != nullptr && value->is_set) ? value->value : fallback;
}

std::vector<long_double> TimingModel::spin_frequencies() const
{
    std::vector<long_double> frequencies(kMaxFrequencyDerivatives, 0);
    for (int k = 0; k < kMaxFrequencyDerivatives; ++k) {
        const ParameterValue* value = find_parameter("F" + std::to_string(k));
        if (value != nullptr) {
            frequencies[static_cast<std::size_t>(k)] = value->value;
        }
    }
    return frequencies;
}

std::vector<bool> TimingModel::spin_frequency_set() const
{
    std::vector<bool> set_flags(kMaxFrequencyDerivatives, false);
    for (int k = 0; k < kMaxFrequencyDerivatives; ++k) {
        const ParameterValue* value = find_parameter("F" + std::to_string(k));
        if (value != nullptr && value->is_set) {
            set_flags[static_cast<std::size_t>(k)] = true;
        }
    }
    return set_flags;
}

MJD TimingModel::spin_reference_epoch() const
{
    const ParameterValue* pepoch = find_parameter("PEPOCH");
    if (pepoch == nullptr || !pepoch->is_set) {
        PHAMETRON_THROW(ParFileError, "PEPOCH is missing from the .par file");
    }
    return MJD(pepoch->value);
}

MJD TimingModel::position_reference_epoch() const
{
    const ParameterValue* posepoch = find_parameter("POSEPOCH");
    if (posepoch != nullptr && posepoch->is_set) {
        return MJD(posepoch->value);
    }
    // TEMPO2 readParfile.C: POSEPOCH defaults to PEPOCH (with a message).
    return spin_reference_epoch();
}

void TimingModel::add_orbifunc_entry(int index, double time_mjd, double value_orbits)
{
    // TEMPO2 orbifuncT/V arrays are 1-based (slot n-1); entry n grows the
    // table even when it skips indices (sparse slots read as 0 there — we
    // keep a dense vector, which matches every real table).
    const std::size_t slot = static_cast<std::size_t>(index) - 1;
    if (orbifunc_times_.size() <= slot) {
        orbifunc_times_.resize(slot + 1, 0.0);
        orbifunc_values_.resize(slot + 1, 0.0);
    }
    orbifunc_times_[slot] = time_mjd;
    orbifunc_values_[slot] = value_orbits;
}

void TimingModel::add_jump(JumpSpec jump)
{
    // TEMPO2: jumpVal[k] is read from the JUMP line itself (str4/str3); the
    // fitted parameter is registered as "JUMP<1-based>" in seconds.
    ParameterValue value;
    value.name = "JUMP" + std::to_string(jumps_.size() + 1);
    value.value = jump.value;
    value.is_set = true;
    value.is_fitted = jump.fitted;
    set_parameter(std::move(value));
    jumps_.push_back(std::move(jump));
}

void TimingModel::clear_jumps()
{
    // TEMPO2 -nojump: nJumps=0 drops the jump list; the JUMP<k> value
    // parameters must go with it (stale fitted entries would otherwise
    // resurface in -outpar and the design-matrix bookkeeping).
    jumps_.clear();
    for (auto iterator = parameters_.begin(); iterator != parameters_.end();) {
        if (iterator->first.rfind("JUMP", 0) == 0
            && iterator->first.find_first_not_of("0123456789", 4) == std::string::npos) {
            iterator = parameters_.erase(iterator);
        } else {
            ++iterator;
        }
    }
}

void TimingModel::clear_fit_flags()
{
    for (auto& [name, parameter] : parameters_) {
        (void)name;
        parameter.is_fitted = false;
    }
    // preProcess.C:189-192: -nofit also turns off fitting for fdjumps.
    for (FdJumpSpec& jump : fd_jumps_.jumps) {
        jump.fitted = false;
    }
}

void TimingModel::set_binary_model(const std::string& name)
{
    const std::string normalized = normalize_param_name(name);
    config_.binary_model_name = normalized;
    if (normalized.empty() || normalized == "NONE") {
        binary_model_.reset();
        return;
    }
    binary_model_ = binary_model_registry().create(normalized);
}

long_double TimingModel::binary_delay_seconds(const TimingContext& ctx) const
{
    // TEMPO2 formResiduals.C gates the whole binary section on PB or FB0
    // being set (param_pb / param_fb paramSet[0]).
    const ParameterValue* pb = find_parameter("PB");
    const ParameterValue* fb0 = find_parameter("FB0");
    const bool binary_active =
        (pb != nullptr && pb->is_set) || (fb0 != nullptr && fb0->is_set);
    if (!binary_active) {
        return 0.0L;
    }
    if (binary_model_ == nullptr) {
        PHAMETRON_THROW(
            ParFileError,
            "PB/FB0 is set but no BINARY model is configured in the .par file");
    }
    return binary_model_->delay_seconds(ctx);
}

long_double
TimingModel::phase_at_bat(MJD bat,
                          const std::vector<std::pair<int, double>>& jump_matches,
                          const ToaCache* geometry_cache,
                          const ToaInput* observation) const
{
    // Synthetic observation context (TEMPO2's TZR trick): the dummy
    // input/cache live only for this call. The binary orbit delay is
    // evaluated here too so the spin phase (TTZR included) sees the same
    // torb as a real TOA (TEMPO2 computes torb for every obsn entry).
    ToaInput synthetic;
    synthetic.site_arrival_time = bat;
    if (observation != nullptr) {
        // Binary models read SAT (ELL1 ORBIFUNC linear/step), site and
        // flags from obsn[] in the reference; carry the real TOA fields.
        synthetic = *observation;
    }
    ToaCache synthetic_cache;
    synthetic_cache.barycentric_arrival_time = bat;
    synthetic_cache.barycentric_time_ready = true;
    synthetic_cache.jump_matches = jump_matches;
    // FDJUMP matches ride on the real TOA's cache (the synthetic TZR
    // observation carries none — TEMPO2's TZR obs has obsNfdjump = 0).
    if (geometry_cache != nullptr) {
        synthetic_cache.fdjump_matches = geometry_cache->fdjump_matches;
    }
    // The frequency-dependent (FD/FDDC/FDJUMP) phase terms read
    // obsn.freqSSB: real TOAs carry it in their cache; the synthetic
    // observation takes the observation input's MHz value ('@' TZR
    // semantics — refphs.C sets obs->freq = TZRFRQ).
    synthetic_cache.freq_ssb_hz = geometry_cache != nullptr
                                      ? geometry_cache->freq_ssb_hz
                                      : synthetic.observing_frequency_mhz;
    if (geometry_cache != nullptr) {
        // Kopeikin/KOM/KIN terms and other geometry-dependent binary terms
        // need the observation's ephemeris vectors.
        for (int k = 0; k < 3; ++k) {
            synthetic_cache.psr_position[k] = geometry_cache->psr_position[k];
            synthetic_cache.earth_ssb[k] = geometry_cache->earth_ssb[k];
            synthetic_cache.observatory_earth[k] = geometry_cache->observatory_earth[k];
        }
    }

    long_double total_phase = 0;
    for (const auto& component : phase_components_) {
        // Aggregate init in declaration order: model, input, cache, index.
        TimingContext ctx{ *this, synthetic, synthetic_cache, 0 };
        // The binary orbit delay is evaluated here so the spin phase (TZR
        // included) sees the same torb as a real TOA (TEMPO2 computes torb
        // for every obsn entry).
        synthetic_cache.binary_delay_seconds = binary_delay_seconds(ctx);
        total_phase += component->phase(ctx);
    }
    return total_phase;
}

WaveState& wave_state(TimingModel& model) { return model.wave(); }

const WaveState& wave_state(const TimingModel& model) { return model.wave(); }

IfuncState& ifunc_state(TimingModel& model) { return model.ifunc_table(); }
const IfuncState& ifunc_state(const TimingModel& model) { return model.ifunc_table(); }

DmoffsState& dmoffs_state(TimingModel& model) { return model.dmoffs_table(); }
const DmoffsState& dmoffs_state(const TimingModel& model) { return model.dmoffs_table(); }

TelOffsetsState& tel_offsets_state(TimingModel& model) { return model.tel_offsets(); }
const TelOffsetsState& tel_offsets_state(const TimingModel& model)
{
    return model.tel_offsets();
}

} // namespace phametron
