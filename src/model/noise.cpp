// Noise parameters — descriptor registration + preProcess error inflation.
//
// Every formula here is a verbatim port of TEMPO2 preProcess.C:314-415; the
// flag matching is strcmp (case-sensitive) in TEMPO2 because .tim flags keep
// their leading '-' in flagID while the .par T2EFAC lines carry the same
// "-fe" token. Phametron strips '-' from both sides (the .tim parser already
// stores names without it), which is the same equality relation.

#include "phametron/model/noise.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <functional>

namespace phametron {

namespace {

/// TEMPO2 flag comparison: flagID strings keep the leading '-', phametron's
/// ToaFlag names do not. Equality after stripping one leading '-' from the
/// spec reproduces strcmp(flagID, specFlagID) for all well-formed inputs.
bool flag_id_matches(const std::string& toa_flag_name, const std::string& spec_id)
{
    std::string spec = spec_id;
    if (!spec.empty() && spec[0] == '-') {
        spec.erase(0, 1);
    }
    return toa_flag_name == spec;
}

/// tobs of a TOA from its own -tobs flag (preProcess.C TNSQ block:
/// strcasecmp(flagID,"-tobs")). "UNKNOWN" (case-insensitive) or a missing
/// flag gives 0 — TEMPO2 then divides by it and the TNSQ term degenerates to
/// +inf, failing loudly downstream in both implementations.
double tobs_of(const ToaInput& toa)
{
    double tobs = 0;
    for (const ToaFlag& flag : toa.flags) {
        std::string name = flag.name;
        for (char& c : name) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        if (name != "TOBS") {
            continue;
        }
        std::string value = flag.value;
        for (char& c : value) {
            c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        }
        tobs = value == "UNKNOWN" ? 1 : std::atof(flag.value.c_str());
    }
    return tobs;
}

/// pow(10.0,x+6)*pow(10.0,x+6) verbatim: (10^(x+6))^2 in us^2 — x is
/// log10(seconds), so 10^(x+6) converts s -> us before squaring.
double tn_equad_us_squared(double log10_seconds)
{
    return std::pow(10.0, log10_seconds + 6.0) * std::pow(10.0, log10_seconds + 6.0);
}

std::vector<NoiseSpec>& t2_efac_pool(TimingModel& m) { return m.noise().t2_efac; }
std::vector<NoiseSpec>& t2_equad_pool(TimingModel& m) { return m.noise().t2_equad; }
std::vector<NoiseSpec>& tnef_pool(TimingModel& m) { return m.noise().tnef; }
std::vector<NoiseSpec>& tneq_pool(TimingModel& m) { return m.noise().tneq; }
std::vector<NoiseSpec>& tnsq_pool(TimingModel& m) { return m.noise().tnsq; }
std::vector<NoiseSpec>& ecorr_pool(TimingModel& m) { return m.noise().ecorr; }
std::vector<NoiseSpec>& nsecorr_pool(TimingModel& m) { return m.noise().nsecorr; }
double& tn_global_ef_field(TimingModel& m) { return m.noise().tn_global_ef; }
double& tn_global_eq_field(TimingModel& m) { return m.noise().tn_global_eq; }

/// Build one flag-matched noise descriptor (value = 3rd token: the line
/// reads `NAME <flagID> <flagVal> <value>`).
ParameterDescriptor
make_flag_noise_descriptor(const std::string& name,
                           std::vector<std::string> aliases,
                           std::function<std::vector<NoiseSpec>&(TimingModel&)> pool)
{
    ParameterDescriptor descriptor;
    descriptor.name = name;
    descriptor.aliases = std::move(aliases);
    descriptor.units = "\"\"";
    descriptor.description = "flag-matched white-noise parameter (preProcess inflation)";
    descriptor.apply = [name, pool](TimingModel& model, const ParsedParLine& line) {
        if (line.extra.size() < 2) {
            PHAMETRON_THROW(ParFileError,
                            "{} needs '<flagID> <flagVal> <value>' on the line",
                            line.name);
        }
        NoiseSpec spec;
        spec.flag_id = line.value_text;
        spec.flag_val = line.extra[0];
        spec.value =
            static_cast<double>(parse_number_strict(line.extra[1], name + " value"));
        pool(model).push_back(std::move(spec));
    };
    return descriptor;
}

/// Build one scalar noise descriptor (`NAME <value>`).
ParameterDescriptor
make_scalar_noise_descriptor(const std::string& name,
                             std::function<double&(TimingModel&)> field)
{
    ParameterDescriptor descriptor;
    descriptor.name = name;
    descriptor.units = "\"\"";
    descriptor.description = "scalar white-noise parameter (preProcess inflation)";
    descriptor.apply = [name, field](TimingModel& model, const ParsedParLine& line) {
        field(model) =
            static_cast<double>(parse_number_strict(line.value_text, name + " value"));
    };
    return descriptor;
}

} // namespace

void register_noise_descriptors(ParameterRegistry& registry)
{
    registry.add(make_flag_noise_descriptor("T2EFAC", {}, t2_efac_pool));
    registry.add(make_flag_noise_descriptor("T2EQUAD", {}, t2_equad_pool));
    registry.add(make_flag_noise_descriptor("TNEF", {}, tnef_pool));
    registry.add(make_flag_noise_descriptor("TNEQ", {}, tneq_pool));
    registry.add(make_flag_noise_descriptor("TNSQ", {}, tnsq_pool));
    registry.add(make_flag_noise_descriptor("ECORR", { "TNECORR" }, ecorr_pool));
    registry.add(make_flag_noise_descriptor("TNSECORR", { "ESCORR" }, nsecorr_pool));
    registry.add(make_scalar_noise_descriptor("TNGlobalEF", tn_global_ef_field));
    registry.add(make_scalar_noise_descriptor("TNGlobalEQ", tn_global_eq_field));
}

void merge_tim_noise(TimingModel& model, const NoiseParameters& tim_noise)
{
    NoiseParameters& noise = model.noise();
    noise.t2_efac.insert(noise.t2_efac.end(),
                         tim_noise.t2_efac.begin(),
                         tim_noise.t2_efac.end());
    noise.t2_equad.insert(noise.t2_equad.end(),
                          tim_noise.t2_equad.begin(),
                          tim_noise.t2_equad.end());
    noise.t2_global_efac = tim_noise.t2_global_efac;
}

void apply_noise_inflation(const TimingModel& model, std::vector<ToaInput>& toas)
{
    const NoiseParameters& noise = model.noise();

    // --- T2 block (preProcess.C:314-357) -----------------------------------
    if (!noise.t2_efac.empty() || !noise.t2_equad.empty()
        || noise.t2_global_efac != 1.0) {
        PHAMETRON_LOG_INFO("model.noise",
                           "Updating TOA errors using T2EFAC, T2EQUAD and T2GLOBALEFAC");
        for (ToaInput& toa : toas) {
            double err = toa.toa_uncertainty_us;
            for (const ToaFlag& flag : toa.flags) {
                for (const NoiseSpec& equad : noise.t2_equad) {
                    if (flag_id_matches(flag.name, equad.flag_id)
                        && flag.value == equad.flag_val) {
                        err = std::sqrt(err * err + equad.value * equad.value);
                    }
                }
                for (const NoiseSpec& efac : noise.t2_efac) {
                    if (flag_id_matches(flag.name, efac.flag_id)
                        && flag.value == efac.flag_val) {
                        err *= efac.value;
                    }
                }
            }
            err *= noise.t2_global_efac;
            toa.toa_uncertainty_us = err;
        }
    }

    // --- TN block (preProcess.C:359-415) ------------------------------------
    if (!noise.tnef.empty() || !noise.tneq.empty() || !noise.tnsq.empty()
        || noise.tn_global_ef > 0 || noise.tn_global_eq != 0) {
        PHAMETRON_LOG_INFO("model.noise", "Updating TOA errors using TN parameters.");
        for (ToaInput& toa : toas) {
            double err = toa.toa_uncertainty_us;
            if (noise.tn_global_ef > 0) {
                err *= noise.tn_global_ef;
            }
            if (noise.tn_global_eq != 0) {
                err = std::sqrt(err * err + tn_equad_us_squared(noise.tn_global_eq));
            }
            const double tobs = tobs_of(toa);
            for (const ToaFlag& flag : toa.flags) {
                for (const NoiseSpec& efac : noise.tnef) {
                    if (flag_id_matches(flag.name, efac.flag_id)
                        && flag.value == efac.flag_val) {
                        err *= efac.value;
                    }
                }
                for (const NoiseSpec& equad : noise.tneq) {
                    if (flag_id_matches(flag.name, equad.flag_id)
                        && flag.value == equad.flag_val) {
                        err = std::sqrt(err * err + tn_equad_us_squared(equad.value));
                    }
                }
                for (const NoiseSpec& squad : noise.tnsq) {
                    if (flag_id_matches(flag.name, squad.flag_id)
                        && flag.value == squad.flag_val) {
                        const double tn_squad = tn_equad_us_squared(squad.value) / tobs;
                        err = std::sqrt(err * err + tn_squad);
                    }
                }
            }
            toa.toa_uncertainty_us = err;
        }
    }
}

} // namespace phametron
