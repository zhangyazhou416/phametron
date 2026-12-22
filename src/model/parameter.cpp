// ParameterRegistry implementation + the global registry assembly.
//
// The global registry aggregates descriptors registered by each component
// file (spindown.cpp, phase_reference.cpp, ...). It is assembled once, on
// first call, and never mutated afterwards — read-only global data.

#include "phametron/model/parameter.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cctype>
#include <cerrno>

namespace phametron {

std::string normalize_param_name(const std::string& name) {
    std::string upper;
    upper.reserve(name.size());
    for (char c : name) {
        if (std::isspace(static_cast<unsigned char>(c)) != 0) {
            continue; // tolerate "F0 " style whitespace
        }
        upper.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(c))));
    }
    return upper;
}

long_double parse_number_strict(const std::string& text, const std::string& context) {
    const char* start = text.c_str();
    char*       end   = nullptr;
    errno             = 0;
    const long_double value = std::strtold(start, &end);
    while (end != nullptr && *end != '\0' &&
           std::isspace(static_cast<unsigned char>(*end)) != 0) {
        ++end;
    }
    if (end == start || (end != nullptr && *end != '\0')) {
        PHAMETRON_THROW(InvalidArgument,
                        "cannot parse numeric value '{}' ({})", text, context);
    }
    return value;
}

void ParameterRegistry::add(ParameterDescriptor descriptor) {
    const std::size_t this_index = owned_.size();
    owned_.push_back(std::move(descriptor));

    // Index the canonical name and every alias to the same descriptor.
    const std::vector<std::string> keys = [&descriptor = owned_.back()]() {
        std::vector<std::string> keys;
        keys.push_back(descriptor.name);
        keys.insert(keys.end(), descriptor.aliases.begin(), descriptor.aliases.end());
        return keys;
    }();
    for (const std::string& key : keys) {
        index_.emplace_back(normalize_param_name(key), this_index);
    }
}

const ParameterDescriptor* ParameterRegistry::lookup(const std::string& name) const {
    const std::string key = normalize_param_name(name);
    for (const auto& [indexed_name, index] : index_) {
        if (indexed_name == key) {
            return &owned_[index];
        }
    }
    return nullptr;
}

namespace {

// Forward declarations of the per-component registration hooks.
void register_core_descriptors(ParameterRegistry& registry);
void register_spindown_descriptors(ParameterRegistry& registry);

const ParameterRegistry& global_registry() {
    static ParameterRegistry instance = []() {
        ParameterRegistry registry;
        register_core_descriptors(registry);
        register_spindown_descriptors(registry);
        register_phase_reference_descriptors(registry);
        return registry;
    }();
    return instance;
}

} // namespace

const ParameterRegistry& parameter_registry() {
    return global_registry();
}

// ---------------------------------------------------------------------------
// Core descriptors: pulsar identity + configuration keywords. These apply
// into TimingModel's PulsarParConfig rather than the parameter map.
// ---------------------------------------------------------------------------

namespace {

// Configuration keyword appliers wire parsed values into PulsarParConfig.

void apply_psrj(TimingModel& model, const ParsedParLine& line) {
    model.config().pulsar_name = line.value_text;
}

void apply_ephem(TimingModel& model, const ParsedParLine& line) {
    model.config().ephem = normalize_param_name(line.value_text);
}

void apply_clk(TimingModel& model, const ParsedParLine& line) {
    model.config().clk = line.value_text;
}

void apply_units(TimingModel& model, const ParsedParLine& line) {
    // TEMPO2 accepts SI (default, "new tempo2 mode") and TDB (tempo1 emulation).
    const std::string units = normalize_param_name(line.value_text);
    if (units != "SI" && units != "TDB") {
        PHAMETRON_THROW(ParFileError,
                        "unknown UNITS '{}' (expected SI or TDB)", line.value_text);
    }
    model.config().units = units;
}

void apply_timeeph(TimingModel& model, const ParsedParLine& line) {
    // TEMPO2: IF99 (Irwin & Fukushima) or FB90 (Fairhead & Bretagnon).
    const std::string value = normalize_param_name(line.value_text);
    if (value != "IF99" && value != "FB90") {
        PHAMETRON_THROW(ParFileError,
                        "unknown TIMEEPH '{}' (expected IF99 or FB90)", line.value_text);
    }
    model.config().timeeph = value;
}

void apply_t2c(TimingModel& model, const ParsedParLine& line) {
    // TEMPO2: IAU2000B (default) or TEMPO (tempo1 emulation transform).
    const std::string value = normalize_param_name(line.value_text);
    if (value != "IAU2000B" && value != "TEMPO") {
        PHAMETRON_THROW(ParFileError,
                        "unknown T2C '{}' (expected IAU2000B or TEMPO)", line.value_text);
    }
    model.config().t2c = value;
}

void register_core_descriptors(ParameterRegistry& registry) {
    {
        ParameterDescriptor d;
        d.name        = "PSRJ";
        d.aliases     = {"PSR", "NAME", "PSRB", "PSR_B"};
        d.units       = "";
        d.kind        = ParamKind::Text;
        d.description = "Pulsar name (J2000 convention preferred)";
        d.apply       = &apply_psrj;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "EPHEM";
        d.kind        = ParamKind::Config;
        d.description = "Solar system ephemeris (DE200, DE405, DE421, DE430, DE440)";
        d.apply       = &apply_ephem;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "CLK";
        d.kind        = ParamKind::Config;
        d.description = "Terrestrial time realization for clock corrections (e.g. TT(BIPM2019))";
        d.apply       = &apply_clk;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "UNITS";
        d.kind        = ParamKind::Config;
        d.units       = "";
        d.description = "Unit convention: SI (TEMPO2 native) or TDB (TEMPO emulation)";
        d.apply       = &apply_units;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "TIMEEPH";
        d.kind        = ParamKind::Config;
        d.description = "Time ephemeris TT-TDB model: IF99 or FB90";
        d.apply       = &apply_timeeph;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "T2C";
        d.kind        = ParamKind::Config;
        d.description = "Terrestrial-to-celestial transformation: IAU2000B or TEMPO";
        d.apply       = &apply_t2c;
        registry.add(std::move(d));
    }
    // RAJ/DECJ arrive with astrometry in M2; registering them now with a
    // storing apply keeps existing .par files parsing without warnings. They
    // live as plain numeric parameters (no physics wired until M2).
    for (const char* astrometry_name : {"RAJ", "DECJ"}) {
        ParameterDescriptor d;
        d.name        = astrometry_name;
        d.units       = astrometry_name == std::string("RAJ") ? "h:m:s" : "d:m:s";
        d.description = std::string("Pulsar ") +
                        (std::string(astrometry_name) == "RAJ" ? "right ascension (J2000)"
                                                               : "declination (J2000)");
        d.reference   = "Edwards et al. 2006, Section 2.2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            // Stored verbatim (sexagesimal text) — M2 parses angles.
            ParameterValue value;
            value.name    = line.name;
            value.text    = line.value_text;
            value.is_set    = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // DM likewise: parsed and stored from M1 (dispersion physics lands in M2).
    {
        ParameterDescriptor d;
        d.name        = "DM";
        d.aliases     = {"DM1", "DM2", "DM3", "DM4", "DM5", "DM6", "DM7", "DM8", "DM9"};
        d.units       = "pc/cm^3";
        d.description = "Dispersion measure (and its time derivatives DM1..DM9)";
        d.reference   = "Hobbs, Edwards & Manchester 2006, Section 3";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name          = normalize_param_name(line.name);
            value.value         = parse_number_strict(line.value_text, "DM value");
            value.is_set        = true;
            value.is_fitted     = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

void register_spindown_descriptors(ParameterRegistry& registry) {
    // F0..F12: one descriptor each, same apply (index comes from the name).
    for (int k = 0; k < kMaxFrequencyDerivatives; ++k) {
        ParameterDescriptor d;
        d.name        = "F" + std::to_string(k);
        d.units       = k == 0 ? "Hz" : "Hz/s^" + std::to_string(k);
        d.description = k == 0
            ? "Spin frequency at PEPOCH"
            : "Spin frequency derivative of order " + std::to_string(k);
        d.reference   = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name        = normalize_param_name(line.name);
            value.value       = parse_number_strict(line.value_text, value.name + " value");
            value.is_set      = true;
            value.is_fitted   = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "PEPOCH";
        d.units       = "MJD";
        d.description = "Epoch of the spin-frequency reference (F0..F12 quoted here)";
        d.reference   = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name        = "PEPOCH";
            value.value       = parse_number_strict(line.value_text, "PEPOCH value");
            value.is_set      = true;
            value.is_fitted   = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

} // namespace

} // namespace phametron
