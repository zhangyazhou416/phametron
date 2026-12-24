// WAVE family implementation — see model/wave.hpp. Every formula is a
// verbatim port of the reference (formResiduals.C:812-870 phase terms,
// t2fit_fitwaves.C columns/updates, textOutput.C:1663-1677 output).

#include "phametron/model/wave.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/units.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <sstream>

namespace phametron {

namespace {

constexpr long double kTwoPi = 6.283185307179586476925286766559L;

} // namespace

// TimingModel integration is declared here to keep WaveState owned by the
// model; the accessors are defined in timing_model.cpp.
long_double wave_component_phase(const TimingModel& model,
                                 const ToaInput& toa,
                                 const ToaCache& cache);

long_double WaveComponent::phase(const TimingContext& ctx) const
{
    return wave_component_phase(ctx.model, ctx.input, ctx.cache);
}

void register_wave_descriptors(ParameterRegistry& registry)
{
    // WAVEEPOCH: the expansion epoch (readValue into param_waveepoch).
    {
        ParameterDescriptor d;
        d.name = "WAVEEPOCH";
        d.units = "\"MJD\"";
        d.description = "fitwaves expansion epoch";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "WAVEEPOCH";
            value.value = parse_number_strict(line.value_text, "WAVEEPOCH");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // WAVE_OM: the fundamental angular frequency (rad/day).
    {
        ParameterDescriptor d;
        d.name = "WAVE_OM";
        d.units = "\"rad/day\"";
        d.description = "fitwaves fundamental angular frequency";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "WAVE_OM";
            value.value = parse_number_strict(line.value_text, "WAVE_OM");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
            wave_state(model).scale = 0; // readParfile.C:1077
        };
        registry.add(std::move(d));
    }
    // WAVE_FREQ: human units yr^-1, converted (readParfile.C:1080-1084).
    {
        ParameterDescriptor d;
        d.name = "WAVE_FREQ";
        d.units = "\"yr^-1\"";
        d.description = "fitwaves fundamental frequency (converted to rad/day)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "WAVE_OM";
            value.value =
                parse_number_strict(line.value_text, "WAVE_FREQ") * (kTwoPi / 365.25L);
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
            wave_state(model).scale = 0;
        };
        registry.add(std::move(d));
    }
}

bool apply_wave_line(const std::string& upper_name,
                     const std::string& raw_line,
                     TimingModel& model)
{
    WaveState& wave = model.wave();

    // WAVE_SCALE (readParfile.C:1086-1087).
    if (upper_name == "WAVE_SCALE") {
        std::istringstream stream(raw_line);
        std::string keyword;
        int scale = 0;
        stream >> keyword >> scale;
        wave.scale = scale;
        return true;
    }

    // WAVE_SIN<n> (glued index: sscanf(str+8) — readParfile.C:1088-1096).
    if (upper_name.rfind("WAVE_SIN", 0) == 0 && upper_name.size() > 8) {
        const int number = std::atoi(upper_name.c_str() + 8);
        std::istringstream stream(raw_line);
        std::string keyword;
        double value = 0;
        stream >> keyword >> value;
        if (wave.sine.size() < static_cast<std::size_t>(number)) {
            wave.sine.resize(static_cast<std::size_t>(number), 0.0L);
        }
        wave.sine[static_cast<std::size_t>(number) - 1] = value;
        return true;
    }
    // WAVE_COS<n>.
    if (upper_name.rfind("WAVE_COS", 0) == 0 && upper_name.size() > 8) {
        const int number = std::atoi(upper_name.c_str() + 8);
        std::istringstream stream(raw_line);
        std::string keyword;
        double value = 0;
        stream >> keyword >> value;
        if (wave.cosine.size() < static_cast<std::size_t>(number)) {
            wave.cosine.resize(static_cast<std::size_t>(number), 0.0L);
        }
        wave.cosine[static_cast<std::size_t>(number) - 1] = value;
        return true;
    }
    // WAVE<n> <sin> <cos> (two-value shorthand).
    if (upper_name.rfind("WAVE", 0) == 0 && upper_name.size() > 4
        && upper_name.find_first_not_of("0123456789", 4) == std::string::npos) {
        const int number = std::atoi(upper_name.c_str() + 4);
        std::istringstream stream(raw_line);
        std::string keyword;
        double sine_value = 0;
        double cos_value = 0;
        stream >> keyword >> sine_value >> cos_value;
        if (wave.sine.size() < static_cast<std::size_t>(number)) {
            wave.sine.resize(static_cast<std::size_t>(number), 0.0L);
            wave.cosine.resize(static_cast<std::size_t>(number), 0.0L);
        }
        wave.sine[static_cast<std::size_t>(number) - 1] = sine_value;
        wave.cosine[static_cast<std::size_t>(number) - 1] = cos_value;
        return true;
    }

    // The DM-wave twin family (WAVDM_OM / WAVDM<n> / WAVEEPOCH_DM).
    if (upper_name == "WAVDM_OM" || upper_name == "WAVEEPOCH_DM"
        || upper_name == "WAVDM_DM") {
        // Stored as parameters for the output round-trip.
        ParameterValue value;
        value.name = upper_name;
        value.value = 0;
        value.is_set = true;
        model.set_parameter(std::move(value));
        return true;
    }
    if (upper_name.rfind("WAVDM", 0) == 0 && upper_name.size() > 5) {
        const int number = std::atoi(upper_name.c_str() + 5);
        std::istringstream stream(raw_line);
        std::string keyword;
        double sine_value = 0;
        double cos_value = 0;
        stream >> keyword >> sine_value >> cos_value;
        if (wave.sine_dm.size() < static_cast<std::size_t>(number)) {
            wave.sine_dm.resize(static_cast<std::size_t>(number), 0.0L);
            wave.cosine_dm.resize(static_cast<std::size_t>(number), 0.0L);
        }
        wave.sine_dm[static_cast<std::size_t>(number) - 1] = sine_value;
        wave.cosine_dm[static_cast<std::size_t>(number) - 1] = cos_value;
        return true;
    }
    return false;
}

long_double
wave_component_phase(const TimingModel& model, const ToaInput& toa, const ToaCache& cache)
{
    const WaveState& wave = model.wave();
    long_double phase_w = 0.0L;
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const long double freq = static_cast<long double>(toa.observing_frequency_mhz);

    // Time wave (formResiduals.C:812-842).
    if (const ParameterValue* om_param = model.find_parameter("WAVE_OM");
        om_param != nullptr && om_param->is_set) {
        const long double dt =
            cache.barycentric_arrival_time.days - model.numeric_or("WAVEEPOCH", 0.0L);
        const long double om = om_param->value;
        for (std::size_t k = 0; k < wave.sine.size() && k < wave.cosine.size(); ++k) {
            const long double om_eff = om * (static_cast<long double>(k) + 1.0L);
            if (wave.scale == 0) {
                // (readParfile's k==0/k!=0 branches compute the same value.)
                phase_w += (wave.sine[k] * std::sin(om_eff * dt)
                            + wave.cosine[k] * std::cos(om_eff * dt))
                           * f0;
            } else if (wave.scale == 1) {
                phase_w +=
                    (wave.sine[k]
                         * std::sin(om * (static_cast<long double>(k) + 1.0L) * dt)
                     + wave.cosine[k]
                           * std::cos(om * (static_cast<long double>(k) + 1.0L) * dt))
                    * f0 / (kDispersionConstantLegacy * freq * freq);
            } else if (wave.scale == 2) {
                phase_w +=
                    wave.sine[k]
                        * std::sin(om * (static_cast<long double>(k) + 1.0L) * dt) * f0
                    + wave.cosine[k]
                          * std::cos(om * (static_cast<long double>(k) + 1.0L) * dt) * f0;
                phase_w +=
                    (wave.sine_dm[k]
                         * std::sin(om * (static_cast<long double>(k) + 1.0L) * dt) * f0
                     + wave.cosine_dm[k]
                           * std::cos(om * (static_cast<long double>(k) + 1.0L) * dt)
                           * f0)
                    / (kDispersionConstantLegacy * freq * freq);
            }
        }
    }

    // The DM-wave twin (formResiduals.C:852-874).
    if (const ParameterValue* om_param = model.find_parameter("WAVDM_OM");
        om_param != nullptr && om_param->is_set) {
        const long double dt =
            cache.barycentric_arrival_time.days - model.numeric_or("WAVEEPOCH_DM", 0.0L);
        const long double om = om_param->value;
        for (std::size_t k = 0; k < wave.sine_dm.size() && k < wave.cosine_dm.size();
             ++k) {
            phase_w +=
                (wave.sine_dm[k]
                     * std::sin(om * (static_cast<long double>(k) + 1.0L) * dt) * f0
                 + wave.cosine_dm[k]
                       * std::cos(om * (static_cast<long double>(k) + 1.0L) * dt) * f0)
                / (kDispersionConstantLegacy * freq * freq);
        }
    }
    return phase_w;
}

} // namespace phametron
