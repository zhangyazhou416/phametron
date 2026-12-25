// Glitch phase — TEMPO2 formResiduals.C phase4 block and readParfile.C
// glitch parsing, replicated line-for-line (see glitch.hpp for the model).
// Fidelity quirks kept deliberately:
//   * the per-glitch phase is one left-to-right sum with the polynomial
//     terms first and the three exponentials last (addition order = bit
//     order);
//   * 1.0/6.0 is a DOUBLE constant in TEMPO2 (0.16666...66 rounded at
//     double precision, then promoted) — not a long-double sixth;
//   * the 2nd/3rd exponentials are truncated to double (only the first
//     family keeps long-double precision).

#include "phametron/model/glitch.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <string>
#include <utility>

namespace phametron {

namespace {

/// Parameter value or 0 when unset (TEMPO2 val[k] defaults to 0).
long_double value_or_zero(const TimingModel& model, const std::string& name)
{
    return model.numeric_or(name, 0.0L);
}

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c));
    });
}

} // namespace

GlitchParamRef parse_glitch_parameter(const std::string& canonical_name)
{
    GlitchParamRef ref;
    // Longest prefixes first (GLF0D3_ before GLF0D_ before GLF0_).
    static constexpr std::array<std::pair<std::string_view, GlitchParamKind>, 11>
        kPrefixes{ {
            { "GLEP_", GlitchParamKind::Epoch },
            { "GLPH_", GlitchParamKind::Phase },
            { "GLF0D3_", GlitchParamKind::Decay },
            { "GLF0D2_", GlitchParamKind::Decay },
            { "GLF0D_", GlitchParamKind::Decay },
            { "GLF0_", GlitchParamKind::Freq },
            { "GLF1_", GlitchParamKind::FreqDot },
            { "GLF2_", GlitchParamKind::FreqDot2 },
            { "GLTD3_", GlitchParamKind::Tau },
            { "GLTD2_", GlitchParamKind::Tau },
            { "GLTD_", GlitchParamKind::Tau },
        } };

    for (const auto& [prefix, kind] : kPrefixes) {
        if (canonical_name.rfind(prefix, 0) != 0) {
            continue;
        }
        const std::string suffix = canonical_name.substr(prefix.size());
        if (!all_digits(suffix)) {
            continue;
        }
        ref.kind = kind;
        ref.index = std::stoi(suffix);
        if (kind == GlitchParamKind::Tau || kind == GlitchParamKind::Decay) {
            // Exponential family 0/1/2 from the digit before the underscore
            // ('_' = base family, '2'/'3' = second/third exponential).
            const char digit = prefix[prefix.size() - 2];
            ref.family = digit == '2' ? 1 : (digit == '3' ? 2 : 0);
        } else {
            ref.family = -1;
        }
        return ref;
    }
    ref.kind = GlitchParamKind::None;
    return ref;
}

std::string glitch_parameter_name(GlitchParamKind kind, int index, int family)
{
    const std::string n = std::to_string(index);
    switch (kind) {
    case GlitchParamKind::Epoch:
        return "GLEP_" + n;
    case GlitchParamKind::Phase:
        return "GLPH_" + n;
    case GlitchParamKind::Freq:
        return "GLF0_" + n;
    case GlitchParamKind::FreqDot:
        return "GLF1_" + n;
    case GlitchParamKind::FreqDot2:
        return "GLF2_" + n;
    case GlitchParamKind::Tau:
        return family == 0 ? "GLTD_" + n : "GLTD" + std::to_string(family + 1) + "_" + n;
    case GlitchParamKind::Decay:
        return family == 0 ? "GLF0D_" + n
                           : "GLF0D" + std::to_string(family + 1) + "_" + n;
    case GlitchParamKind::None:
        break;
    }
    return "";
}

long_double
glitch_phase_cycles(const TimingModel& model, MJD bbat, long_double torb_seconds)
{
    // Any GLEP_n set? If not, the component contributes nothing and PEPOCH
    // is not required (TEMPO2's glitch block sits behind the same gate).
    bool any_glitch = false;
    for (int n = 1; n <= kMaxGlitches; ++n) {
        if (const ParameterValue* glep =
                model.find_parameter(glitch_parameter_name(GlitchParamKind::Epoch, n));
            glep != nullptr && glep->is_set) {
            any_glitch = true;
            break;
        }
    }
    if (!any_glitch) {
        return 0.0L;
    }

    const ParameterValue* pepoch = model.find_parameter("PEPOCH");
    if (pepoch == nullptr || !pepoch->is_set) {
        PHAMETRON_THROW(ParFileError, "PEPOCH is required to evaluate glitch epochs");
    }

    // formResiduals.C: tp = (ntpd+ftpd)*86400 == deltaT ((bbat-PEPOCH)*86400
    // plus torb); tgl uses PEPOCH without torb; the gate is `tp >= tgl`.
    const long_double tp = (bbat.days - pepoch->value) * 86400.0L + torb_seconds;

    long_double phase = 0;
    for (int n = 1; n <= kMaxGlitches; ++n) {
        const ParameterValue* glep =
            model.find_parameter(glitch_parameter_name(GlitchParamKind::Epoch, n));
        if (glep == nullptr || !glep->is_set) {
            continue;
        }
        const long_double tgl = (glep->value - pepoch->value) * 86400.0L;
        if (tp < tgl) {
            continue;
        }
        const long_double dt1 = tp - tgl;

        // Exponential-decay terms (families 0/1/2; family 0 keeps long-double
        // exponential precision, families 1/2 truncate to double). A zero or
        // unset GLTDx contributes exactly 0 (expf = 1 and the factor tau = 0).
        long_double exponential[3] = { 0, 0, 0 };
        for (int family = 0; family < 3; ++family) {
            const long_double tau =
                value_or_zero(model,
                              glitch_parameter_name(GlitchParamKind::Tau, n, family));
            if (tau == 0.0L) {
                continue;
            }
            const long_double decay =
                value_or_zero(model,
                              glitch_parameter_name(GlitchParamKind::Decay, n, family));
            const long_double exponent = -dt1 / 86400.0L / tau;
            const long_double one_minus_exp =
                family == 0 ? 1.0L - std::exp(exponent)
                            : 1.0L
                                  - static_cast<long_double>(
                                      static_cast<double>(std::exp(exponent)));
            exponential[family] = decay * tau * 86400.0L * one_minus_exp;
        }

        // One left-to-right sum, TEMPO2's expression order verbatim:
        // GLPH + GLF0*dt1 + 0.5*GLF1*dt1^2 + (1/6)*GLF2*dt1^3 + exp0 + exp1 + exp2.
        long_double term =
            value_or_zero(model, glitch_parameter_name(GlitchParamKind::Phase, n));
        term +=
            value_or_zero(model, glitch_parameter_name(GlitchParamKind::Freq, n)) * dt1;
        term += 0.5L
                * value_or_zero(model, glitch_parameter_name(GlitchParamKind::FreqDot, n))
                * dt1 * dt1;
        term +=
            (1.0 / 6.0)
            * value_or_zero(model, glitch_parameter_name(GlitchParamKind::FreqDot2, n))
            * dt1 * dt1 * dt1;
        term += exponential[0];
        term += exponential[1];
        term += exponential[2];
        phase += term;
    }
    return phase;
}

double glitch_column_value(const TimingModel& model,
                           const ToaCache& cache,
                           const std::string& name)
{
    const GlitchParamRef ref = parse_glitch_parameter(name);
    if (ref.kind == GlitchParamKind::None || ref.kind == GlitchParamKind::Epoch) {
        return 0.0;
    }
    const ParameterValue* glep =
        model.find_parameter(glitch_parameter_name(GlitchParamKind::Epoch, ref.index));
    if (glep == nullptr || !glep->is_set) {
        return 0.0;
    }
    const long_double bbat = cache.barycentric_arrival_time.days;
    if (bbat < glep->value) {
        return 0.0; // t2FitFunc_stdGlitch: bbat >= GLEP gate (no torb here —
    }               // the fit columns use the plain bbat difference)
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const long_double dt1 = (bbat - glep->value) * 86400.0L;

    switch (ref.kind) {
    case GlitchParamKind::Phase:
        return static_cast<double>(1.0L / f0);
    case GlitchParamKind::Freq:
        return static_cast<double>(dt1 / f0);
    case GlitchParamKind::FreqDot:
        return static_cast<double>(0.5L * dt1 * dt1 / f0);
    case GlitchParamKind::FreqDot2:
        // 1.0L/6.0 here (long double) — the column side of TEMPO2's
        // scaled GLF2 variable (the update factor is 1e27).
        return static_cast<double>((1.0L / 6.0L) * std::pow(dt1 / 1.0e9L, 3) / f0);
    case GlitchParamKind::Decay:
    case GlitchParamKind::Tau: {
        const long_double tau = value_or_zero(
            model,
            glitch_parameter_name(GlitchParamKind::Tau, ref.index, ref.family));
        const long_double decay = value_or_zero(
            model,
            glitch_parameter_name(GlitchParamKind::Decay, ref.index, ref.family));
        const long_double expf = tau != 0.0L ? std::exp(-dt1 / 86400.0L / tau) : 1.0L;
        if (ref.kind == GlitchParamKind::Decay) {
            return static_cast<double>(tau * 86400.0L * (1.0L - expf) / f0);
        }
        return static_cast<double>(decay * 86400.0L
                                   * (1.0L - (1.0L + dt1 / 86400.0L / tau) * expf) / f0);
    }
    case GlitchParamKind::Epoch:
    case GlitchParamKind::None:
        break;
    }
    return 0.0;
}

long_double GlitchComponent::phase(const TimingContext& ctx) const
{
    return glitch_phase_cycles(ctx.model,
                               ctx.cache.barycentric_arrival_time,
                               ctx.cache.binary_delay_seconds)
           + nudot_phase_cycles(ctx.model,
                                ctx.cache.barycentric_arrival_time,
                                ctx.cache.binary_delay_seconds);
}

long_double
nudot_phase_cycles(const TimingModel& model, MJD bbat, long_double torb_seconds)
{
    // Any NUDOT_EPOCH_n set? If not, the block contributes nothing
    // (formResiduals.C:661 gates on the epoch paramSet per element).
    bool any_switch = false;
    for (int n = 1; n <= kMaxNudotSwitches; ++n) {
        if (const ParameterValue* epoch =
                model.find_parameter("NUDOT_EPOCH_" + std::to_string(n));
            epoch != nullptr && epoch->is_set) {
            any_switch = true;
            break;
        }
    }
    if (!any_switch) {
        return 0.0L;
    }

    const ParameterValue* pepoch = model.find_parameter("PEPOCH");
    if (pepoch == nullptr || !pepoch->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "PEPOCH is required to evaluate NUDOT_EPOCH switches");
    }

    // formResiduals.C:660-678 verbatim — the whole nudot block runs in
    // double precision (in contrast to the long-double glitch sum above).
    const double tp =
        static_cast<double>((bbat.days - pepoch->value) * 86400.0L + torb_seconds);

    double phase = 0;
    for (int n = 1; n <= kMaxNudotSwitches; ++n) {
        const ParameterValue* epoch =
            model.find_parameter("NUDOT_EPOCH_" + std::to_string(n));
        if (epoch == nullptr || !epoch->is_set) {
            continue;
        }
        const double w = [&]() {
            const ParameterValue* time =
                model.find_parameter("NUDOT_TIME_" + std::to_string(n));
            return time != nullptr && time->is_set
                       ? static_cast<double>(time->value) * 86400.0
                       : 0.0;
        }();
        const double tgl = static_cast<double>(epoch->value - pepoch->value) * 86400.0;
        const double tgl2 = tgl + w;
        const double delta_nudot = [&]() {
            const ParameterValue* amp =
                model.find_parameter("NUDOT_AMP_" + std::to_string(n));
            return amp != nullptr ? static_cast<double>(amp->value) : 0.0;
        }();
        if (tp > tgl && tp < tgl2) {
            phase += delta_nudot * std::pow(tp - tgl, 3) / 6.0 / w;
        } else if (tp >= tgl2) {
            const double c = delta_nudot * w * w / 6.0;
            phase += delta_nudot * std::pow(tp - tgl2, 2) / 2.0
                     + delta_nudot * w * (tp - tgl2) / 2.0 + c;
        }
    }
    return static_cast<long_double>(phase);
}

void register_nudot_descriptors(ParameterRegistry& registry)
{
    auto add_numeric =
        [&](const std::string& name, bool hidden, const std::string& description) {
            ParameterDescriptor d;
            d.name = name;
            d.units = name.rfind("NUDOT_EPOCH", 0) == 0
                          ? "MJD"
                          : (name.rfind("NUDOT_TIME", 0) == 0 ? "day" : "Hz/s");
            d.description = description;
            d.apply = [name, hidden](TimingModel& model, const ParsedParLine& line) {
                ParameterValue value;
                value.name = name;
                value.value = parse_number_strict(line.value_text, name + " value");
                value.is_set = true;
                value.is_fitted = line.fit_flag > 0;
                value.hide_from_output = hidden;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(d));
        };

    for (int n = 1; n <= kMaxNudotSwitches; ++n) {
        const std::string idx = std::to_string(n);
        add_numeric("NUDOT_EPOCH_" + idx, false, "NUDOT switch " + idx + " epoch");
        add_numeric("NUDOT_AMP_" + idx, false, "NUDOT switch " + idx + " amplitude");
        add_numeric("NUDOT_TIME_" + idx,
                    false,
                    "NUDOT switch " + idx + " transition time");
    }

    // Bare NUDOT_AMP (readParfile.C:737-746): one amplitude for every
    // switch, alternating sign (+,-,+,-,...) — the epochs read later decide
    // which elements are active. The per-element values are materialised
    // but hidden: TEMPO2's outpar prints only paramSet entries, and this
    // path leaves them unset.
    ParameterDescriptor bare;
    bare.name = "NUDOT_AMP";
    bare.units = "Hz/s";
    bare.description = "amplitude for all NUDOT switches (alternating signs)";
    bare.apply = [](TimingModel& model, const ParsedParLine& line) {
        const long_double value = parse_number_strict(line.value_text, "NUDOT_AMP value");
        double sign = 1.0;
        for (int n = 1; n <= kMaxNudotSwitches; ++n) {
            ParameterValue element;
            element.name = "NUDOT_AMP_" + std::to_string(n);
            element.value = static_cast<long_double>(sign) * value;
            element.is_set = true;
            element.is_fitted = false;
            element.hide_from_output = true;
            model.set_parameter(std::move(element));
            sign = -sign;
        }
    };
    registry.add(std::move(bare));
}

void register_glitch_descriptors(ParameterRegistry& registry)
{
    // TEMPO2 initialise.C: GLEP/GLPH/GLF0/GLF1/GLF2 arrays sized 20, the
    // exponential families 40. We support n = 1..20 per family.
    auto add_numeric = [&](const std::string& name,
                           const std::string& units,
                           const std::string& description) {
        ParameterDescriptor d;
        d.name = name;
        d.units = units;
        d.description = description;
        d.reference =
            "Edwards, Hobbs & Manchester 2006, MNRAS 372, 1549 (glitch section)";
        d.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value = parse_number_strict(line.value_text, name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    };

    for (int n = 1; n <= kMaxGlitches; ++n) {
        const std::string idx = std::to_string(n);
        add_numeric("GLEP_" + idx, "MJD", "Glitch " + idx + " epoch");
        add_numeric("GLPH_" + idx, "cycle", "Glitch " + idx + " phase jump");
        add_numeric("GLF0_" + idx,
                    "Hz",
                    "Glitch " + idx + " permanent spin-frequency jump");
        add_numeric("GLF1_" + idx,
                    "Hz/s",
                    "Glitch " + idx + " permanent frequency-derivative jump");
        add_numeric("GLF2_" + idx,
                    "Hz/s^2",
                    "Glitch " + idx + " permanent second-derivative jump");
        for (int family = 0; family < 3; ++family) {
            const std::string suffix = family == 0 ? "" : std::to_string(family + 1);
            add_numeric("GLTD" + suffix + "_" + idx,
                        "day",
                        "Glitch " + idx + " exponential decay time constant"
                            + (suffix.empty() ? "" : " (" + suffix + ")"));
            add_numeric("GLF0D" + suffix + "_" + idx,
                        "Hz",
                        "Glitch " + idx + " decaying exponential frequency amplitude"
                            + (suffix.empty() ? "" : " (" + suffix + ")"));
        }
    }
}

} // namespace phametron
