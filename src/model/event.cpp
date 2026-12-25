// Exponential/Gaussian profile events — port of TEMPO2 formResiduals.C
// phase4 (expdip/gausdip blocks) and t2fit_glitch.C fit functions.

#include "phametron/model/event.hpp"

#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <string>

namespace phametron {

namespace {

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

std::string make_event_name(const char* prefix, int index)
{
    return std::string(prefix) + std::to_string(index);
}

long_double param_value_or_zero(const TimingModel& model, const std::string& name)
{
    return model.numeric_or(name, 0.0L);
}

/// Reference t2FitFunc_expdip: derivative in residual seconds for one
/// exponential-dip parameter. `freq` is the reference's long-double
/// freqSSB/1.4e9 (computed in double then promoted), `dt` is bbat - EXPEP in
/// days.
double exp_dip_column(const TimingModel& model,
                      const ToaCache& cache,
                      const ProfileEventRef& ref)
{
    const std::string idx = std::to_string(ref.index);
    const long_double freq = static_cast<long_double>(cache.freq_ssb_hz / 1.4e9);
    const long_double dt = static_cast<long_double>(cache.barycentric_arrival_time.days)
                           - param_value_or_zero(model, "EXPEP_" + idx);
    const long_double dm = param_value_or_zero(model, "EXPPH_" + idx);
    const long_double tau = param_value_or_zero(model, "EXPTAU_" + idx);
    const ParameterValue* expindex = model.find_parameter("EXPINDEX_" + idx);
    const long_double gamma =
        (expindex != nullptr && expindex->is_set) ? expindex->value : -2.0L;

    if (dt <= 0.0L) {
        return 0.0;
    }
    long_double val = 0;
    switch (ref.kind) {
    case ProfileEventKind::Phase:
        val = powl(freq, gamma) * std::exp(-dt / tau);
        break;
    case ProfileEventKind::Tau:
        val = dm * powl(freq, gamma) * expl(-dt / tau) * dt / tau / tau;
        break;
    case ProfileEventKind::Index:
        val = dm * std::log(freq) * powl(freq, gamma) * expl(-dt / tau);
        break;
    case ProfileEventKind::Epoch:
        val = dm * powl(freq, gamma) * expl(-dt / tau) / tau;
        break;
    default:
        break;
    }
    return static_cast<double>(val);
}

/// Reference t2FitFunc_gausdip.
double gaus_dip_column(const TimingModel& model,
                       const ToaCache& cache,
                       const ProfileEventRef& ref)
{
    const std::string idx = std::to_string(ref.index);
    const long_double freq = static_cast<long_double>(cache.freq_ssb_hz / 1.4e9);
    const long_double dt = static_cast<long_double>(cache.barycentric_arrival_time.days)
                           - param_value_or_zero(model, "GAUSEP_" + idx);
    const long_double amp = param_value_or_zero(model, "GAUSAMP_" + idx);
    const long_double sig = param_value_or_zero(model, "GAUSSIG_" + idx);
    const ParameterValue* gausindex = model.find_parameter("GAUSINDEX_" + idx);
    const long_double gamma =
        (gausindex != nullptr && gausindex->is_set) ? gausindex->value : 0.0L;
    const long_double val =
        amp * powl(freq, gamma) * std::exp(-dt * dt / 2.0L / sig / sig);

    long_double out = 0;
    switch (ref.kind) {
    case ProfileEventKind::Amp:
        out = val / amp;
        break;
    case ProfileEventKind::Epoch:
        out = val * (-dt / sig / sig);
        break;
    case ProfileEventKind::Sigma:
        // Reference quirk: literal 6. factor in the denominator.
        out = val * (dt * dt / 6.0L / sig / sig / sig);
        break;
    case ProfileEventKind::Index:
        out = val * std::log(freq);
        break;
    default:
        break;
    }
    return static_cast<double>(out);
}

} // namespace

ProfileEventRef parse_profile_event_parameter(const std::string& canonical_name)
{
    struct Pattern {
        const char* prefix;
        ProfileEventModel model;
        ProfileEventKind kind;
    };
    // Longest prefixes first (EXPINDEX_ before EXPEP_ etc.).
    static constexpr std::array<Pattern, 8> kPatterns{ {
        { "EXPINDEX_", ProfileEventModel::Exp, ProfileEventKind::Index },
        { "EXPTAU_", ProfileEventModel::Exp, ProfileEventKind::Tau },
        { "EXPPH_", ProfileEventModel::Exp, ProfileEventKind::Phase },
        { "EXPEP_", ProfileEventModel::Exp, ProfileEventKind::Epoch },
        { "GAUSINDEX_", ProfileEventModel::Gaus, ProfileEventKind::Index },
        { "GAUSSIG_", ProfileEventModel::Gaus, ProfileEventKind::Sigma },
        { "GAUSAMP_", ProfileEventModel::Gaus, ProfileEventKind::Amp },
        { "GAUSEP_", ProfileEventModel::Gaus, ProfileEventKind::Epoch },
    } };

    for (const Pattern& pattern : kPatterns) {
        const std::string prefix(pattern.prefix);
        if (canonical_name.rfind(prefix, 0) != 0) {
            continue;
        }
        const std::string suffix = canonical_name.substr(prefix.size());
        if (!all_digits(suffix)) {
            continue;
        }
        const int index = std::stoi(suffix);
        if (index < 1 || index > kMaxProfileEvents) {
            return {};
        }
        ProfileEventRef ref;
        ref.model = pattern.model;
        ref.kind = pattern.kind;
        ref.index = index;
        return ref;
    }
    return {};
}

std::string
profile_event_parameter_name(ProfileEventModel model, ProfileEventKind kind, int index)
{
    if (model == ProfileEventModel::Exp) {
        switch (kind) {
        case ProfileEventKind::Epoch:
            return make_event_name("EXPEP_", index);
        case ProfileEventKind::Phase:
            return make_event_name("EXPPH_", index);
        case ProfileEventKind::Tau:
            return make_event_name("EXPTAU_", index);
        case ProfileEventKind::Index:
            return make_event_name("EXPINDEX_", index);
        default:
            break;
        }
    } else if (model == ProfileEventModel::Gaus) {
        switch (kind) {
        case ProfileEventKind::Epoch:
            return make_event_name("GAUSEP_", index);
        case ProfileEventKind::Amp:
            return make_event_name("GAUSAMP_", index);
        case ProfileEventKind::Sigma:
            return make_event_name("GAUSSIG_", index);
        case ProfileEventKind::Index:
            return make_event_name("GAUSINDEX_", index);
        default:
            break;
        }
    }
    return {};
}

void add_profile_event_phase_cycles(const TimingModel& model,
                                    MJD bbat,
                                    double freq_ssb_hz,
                                    long_double& phase)
{
    const long_double freq = static_cast<long_double>(freq_ssb_hz / 1.4e9);
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const long_double bbat_days = bbat.days;

    // formResiduals.C:680-708: exponential dips (loop k < aSize).
    for (int k = 1; k <= kMaxProfileEvents; ++k) {
        const std::string idx = std::to_string(k);
        const ParameterValue* expep = model.find_parameter("EXPEP_" + idx);
        if (expep == nullptr || !expep->is_set) {
            continue;
        }
        const ParameterValue* expindex = model.find_parameter("EXPINDEX_" + idx);
        const long_double gamma =
            (expindex != nullptr && expindex->is_set) ? expindex->value : -2.0L;
        const long_double dt = bbat_days - expep->value;
        const long_double dm = model.numeric_or("EXPPH_" + idx, 0.0L);
        const long_double tau = model.numeric_or("EXPTAU_" + idx, 0.0L);
        if (dt > 0.0L) {
            phase += dm * powl(freq, gamma) * std::exp(-dt / tau) * f0;
        }
    }

    // formResiduals.C:710-737: Gaussian events (loop k < aSize).
    for (int k = 1; k <= kMaxProfileEvents; ++k) {
        const std::string idx = std::to_string(k);
        const ParameterValue* gausep = model.find_parameter("GAUSEP_" + idx);
        if (gausep == nullptr || !gausep->is_set) {
            continue;
        }
        const ParameterValue* gausindex = model.find_parameter("GAUSINDEX_" + idx);
        const long_double gamma =
            (gausindex != nullptr && gausindex->is_set) ? gausindex->value : 0.0L;
        const long_double dt = bbat_days - gausep->value;
        const long_double amp = model.numeric_or("GAUSAMP_" + idx, 0.0L);
        const long_double sig = model.numeric_or("GAUSSIG_" + idx, 0.0L);
        const long_double val =
            amp * powl(freq, gamma) * std::exp(-dt * dt / 2.0L / sig / sig);
        phase += val * f0;
    }
}

double profile_event_column_value(const TimingModel& model,
                                  const ToaCache& cache,
                                  const std::string& canonical_name)
{
    const ProfileEventRef ref = parse_profile_event_parameter(canonical_name);
    if (ref.kind == ProfileEventKind::None) {
        return 0.0;
    }
    if (ref.model == ProfileEventModel::Exp) {
        return exp_dip_column(model, cache, ref);
    }
    return gaus_dip_column(model, cache, ref);
}

long_double ProfileEventComponent::phase(const TimingContext& ctx) const
{
    long_double phase = 0;
    add_profile_event_phase_cycles(ctx.model,
                                   ctx.cache.barycentric_arrival_time,
                                   ctx.cache.freq_ssb_hz,
                                   phase);
    return phase;
}

void register_profile_event_descriptors(ParameterRegistry& registry)
{
    auto add_numeric = [&](const std::string& name,
                           const std::string& units,
                           const std::string& description) {
        ParameterDescriptor d;
        d.name = name;
        d.units = units;
        d.description = description;
        d.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value = parse_number_strict(line.value_text, name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    };

    for (int k = 1; k <= kMaxProfileEvents; ++k) {
        const std::string idx = std::to_string(k);
        add_numeric("EXPEP_" + idx, "MJD", "Exponential dip " + idx + " epoch");
        add_numeric("EXPPH_" + idx, "cycle", "Exponential dip " + idx + " amplitude");
        add_numeric("EXPTAU_" + idx, "day", "Exponential dip " + idx + " decay time");
        add_numeric("EXPINDEX_" + idx, "", "Exponential dip " + idx + " frequency index");
        add_numeric("GAUSEP_" + idx, "MJD", "Gaussian event " + idx + " epoch");
        add_numeric("GAUSAMP_" + idx, "cycle", "Gaussian event " + idx + " amplitude");
        add_numeric("GAUSSIG_" + idx, "day", "Gaussian event " + idx + " width");
        add_numeric("GAUSINDEX_" + idx, "", "Gaussian event " + idx + " frequency index");
    }
}

} // namespace phametron
