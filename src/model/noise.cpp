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

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <string>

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
std::string upper_copy(std::string text)
{
    for (char& c : text) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return text;
}

/// tobs of a TOA from its own -tobs flag (preProcess.C TNSQ block:
/// strcasecmp(flagID,"-tobs")); the loop keeps scanning, so the LAST
/// -tobs wins as in the original. "UNKNOWN" or a missing flag gives 0 —
/// TEMPO2 then divides by it and the TNSQ term degenerates to +inf,
/// failing loudly downstream in both implementations.
double tobs_of(const ToaInput& toa)
{
    double tobs = 0;
    for (const ToaFlag& flag : toa.flags) {
        if (upper_copy(flag.name) != "TOBS") {
            continue;
        }
        tobs = upper_copy(flag.value) == "UNKNOWN" ? 1 : std::atof(flag.value.c_str());
    }
    return tobs;
}

/// pow(10.0,x+6)*pow(10.0,x+6) verbatim: (10^(x+6))^2 in us^2 — x is
/// log10(seconds), so 10^(x+6) converts s -> us before squaring.
double tn_equad_us_squared(double log10_seconds)
{
    return std::pow(10.0, log10_seconds + 6.0) * std::pow(10.0, log10_seconds + 6.0);
}

/// tobs for TNSECORR: preProcess.C's TOBS population block defaults to 1.0
/// (NOT 0 as the TNSQ helper above): a "-tobs" flag value is atof(), and
/// "UNKNOWN" or a missing flag both leave 1.0. The last flag wins.
double tns_ecorr_tobs(const ToaInput& toa)
{
    double tobs = 1.0;
    for (const ToaFlag& flag : toa.flags) {
        if (upper_copy(flag.name) != "TOBS") {
            continue;
        }
        tobs = upper_copy(flag.value) == "UNKNOWN" ? 1.0 : std::atof(flag.value.c_str());
    }
    return tobs;
}

std::vector<NoiseSpec>& t2_efac_pool(TimingModel& m) { return m.noise().t2_efac; }
std::vector<NoiseSpec>& t2_equad_pool(TimingModel& m) { return m.noise().t2_equad; }
std::vector<NoiseSpec>& tnef_pool(TimingModel& m) { return m.noise().tnef; }
std::vector<NoiseSpec>& tneq_pool(TimingModel& m) { return m.noise().tneq; }
std::vector<NoiseSpec>& tnsq_pool(TimingModel& m) { return m.noise().tnsq; }
std::vector<NoiseSpec>& ecorr_pool(TimingModel& m) { return m.noise().ecorr; }
std::vector<NoiseSpec>& nsecorr_pool(TimingModel& m) { return m.noise().nsecorr; }
void tn_global_ef_field(TimingModel& m, double v) { m.noise().tn_global_ef = v; }
void tn_global_eq_field(TimingModel& m, double v) { m.noise().tn_global_eq = v; }

void tn_red_amp_field(TimingModel& m, double v) { m.noise().tn_red_amp = v; }
void tn_red_gam_field(TimingModel& m, double v) { m.noise().tn_red_gam = v; }
void tn_red_amp2_field(TimingModel& m, double v) { m.noise().tn_red_amp2 = v; }
void tn_red_gam2_field(TimingModel& m, double v) { m.noise().tn_red_gam2 = v; }
void tn_red_flow_field(TimingModel& m, double v) { m.noise().tn_red_flow = v; }
void tn_red_log_factor_field(TimingModel& m, double v)
{
    m.noise().tn_red_log_factor = v;
}
void tn_red_corner_field(TimingModel& m, double v) { m.noise().tn_red_corner = v; }
void tn_dm_amp_field(TimingModel& m, double v) { m.noise().tn_dm_amp = v; }
void tn_dm_gam_field(TimingModel& m, double v) { m.noise().tn_dm_gam = v; }
void tn_dm_log_factor_field(TimingModel& m, double v) { m.noise().tn_dm_log_factor = v; }
void tn_qp_period_field(TimingModel& m, double v) { m.noise().tn_qp_period = v; }
void tn_qp_ratio_field(TimingModel& m, double v) { m.noise().tn_qp_ratio = v; }
void tn_qp_sig_field(TimingModel& m, double v) { m.noise().tn_qp_sig = v; }
void tn_qp_lam_field(TimingModel& m, double v) { m.noise().tn_qp_lam = v; }

void tn_red_c_set(TimingModel& m, double v) { m.noise().tn_red_c = static_cast<int>(v); }
void tn_red_log_freqs_set(TimingModel& m, double v)
{
    m.noise().tn_red_log_freqs = static_cast<int>(v);
}
void tn_subtract_red_set(TimingModel& m, double v)
{
    m.noise().tn_subtract_red = static_cast<int>(v);
}
void tn_dm_c_set(TimingModel& m, double v) { m.noise().tn_dm_c = static_cast<int>(v); }
void tn_dm_log_freqs_set(TimingModel& m, double v)
{
    m.noise().tn_dm_log_freqs = static_cast<int>(v);
}
void tn_subtract_dm_set(TimingModel& m, double v)
{
    m.noise().tn_subtract_dm = static_cast<int>(v);
}
void tn_subtract_white_set(TimingModel& m, double v)
{
    m.noise().tn_subtract_white = static_cast<int>(v);
}
void tn_subtract_chrom_set(TimingModel& m, double v)
{
    m.noise().tn_subtract_chrom = static_cast<int>(v);
}
void tn_subtract_swgp_set(TimingModel& m, double v)
{
    m.noise().tn_subtract_swgp = static_cast<int>(v);
}
void swgp_amp_field(TimingModel& m, double v) { m.noise().swgp_amp = v; }
void swgp_gam_field(TimingModel& m, double v) { m.noise().swgp_gam = v; }
void swgp_c_set(TimingModel& m, double v) { m.noise().swgp_c = static_cast<int>(v); }
void tn_chrom_amp_field(TimingModel& m, double v) { m.noise().tn_chrom_amp = v; }
void tn_chrom_gam_field(TimingModel& m, double v) { m.noise().tn_chrom_gam = v; }
void tn_chrom_idx_field(TimingModel& m, double v) { m.noise().tn_chrom_idx = v; }
void tn_chrom_c_set(TimingModel& m, double v)
{
    m.noise().tn_chrom_c = static_cast<int>(v);
}
void tn_chrom_log_freqs_set(TimingModel& m, double v)
{
    m.noise().tn_chrom_log_freqs = static_cast<int>(v);
}
void tn_chrom_log_factor_field(TimingModel& m, double v)
{
    m.noise().tn_chrom_log_factor = v;
}
void tn_subtract_poly_set(TimingModel& m, double v)
{
    // readParfile: strtoull & 0xFF for the flags, preserving the stored
    // per-family Legendre orders.
    const std::uint64_t flags = static_cast<std::uint64_t>(v) & 0xFFULL;
    NoiseParameters& n = m.noise();
    const std::uint64_t red = (n.tn_subtract_poly >> 8) & 0xFFULL;
    const std::uint64_t dm = (n.tn_subtract_poly >> 16) & 0xFFULL;
    const std::uint64_t chrom = (n.tn_subtract_poly >> 24) & 0xFFULL;
    n.tn_subtract_poly = flags | (red << 8) | (dm << 16) | (chrom << 24);
}
void tn_red_sub_poly_ord_set(TimingModel& m, double v)
{
    NoiseParameters& n = m.noise();
    const int order = v < 0 ? 0 : v > 3 ? 3 : static_cast<int>(v);
    n.tn_subtract_poly &= ~(0xFFULL << 8);
    n.tn_subtract_poly |= static_cast<std::uint64_t>(order) << 8;
}
void tn_dm_sub_poly_ord_set(TimingModel& m, double v)
{
    NoiseParameters& n = m.noise();
    const int order = v < 0 ? 0 : v > 3 ? 3 : static_cast<int>(v);
    n.tn_subtract_poly &= ~(0xFFULL << 16);
    n.tn_subtract_poly |= static_cast<std::uint64_t>(order) << 16;
}
void tn_chrom_sub_poly_ord_set(TimingModel& m, double v)
{
    NoiseParameters& n = m.noise();
    const int order = v < 0 ? 0 : v > 3 ? 3 : static_cast<int>(v);
    n.tn_subtract_poly &= ~(0xFFULL << 24);
    n.tn_subtract_poly |= static_cast<std::uint64_t>(order) << 24;
}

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
                             std::function<void(TimingModel&, double)> setter)
{
    ParameterDescriptor descriptor;
    descriptor.name = name;
    descriptor.units = "\"\"";
    descriptor.description = "scalar noise parameter (preProcess/TempoNest)";
    descriptor.apply = [name, setter](TimingModel& model, const ParsedParLine& line) {
        setter(
            model,
            static_cast<double>(parse_number_strict(line.value_text, name + " value")));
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
    // TempoNest red-noise hyperparameters (readParfile.C:1784-1860).
    registry.add(make_scalar_noise_descriptor("TNRedAmp", tn_red_amp_field));
    registry.add(make_scalar_noise_descriptor("TNRedGam", tn_red_gam_field));
    registry.add(make_scalar_noise_descriptor("TNRedC", tn_red_c_set));
    registry.add(make_scalar_noise_descriptor("TNRedAmp2", tn_red_amp2_field));
    registry.add(make_scalar_noise_descriptor("TNRedGam2", tn_red_gam2_field));
    registry.add(make_scalar_noise_descriptor("TNRedFLow", tn_red_flow_field));
    registry.add(make_scalar_noise_descriptor("TNRedFLog", tn_red_log_freqs_set));
    registry.add(
        make_scalar_noise_descriptor("TNRedFLog_factor", tn_red_log_factor_field));
    registry.add(make_scalar_noise_descriptor("TNRedCorner", tn_red_corner_field));
    registry.add(make_scalar_noise_descriptor("TNsubtractRed", tn_subtract_red_set));
    registry.add(make_scalar_noise_descriptor("TN_QpPeriod", tn_qp_period_field));
    registry.add(make_scalar_noise_descriptor("TN_QpRatio", tn_qp_ratio_field));
    registry.add(make_scalar_noise_descriptor("TN_QpSig", tn_qp_sig_field));
    registry.add(make_scalar_noise_descriptor("TN_QpLam", tn_qp_lam_field));
    registry.add(make_scalar_noise_descriptor("TNDMAmp", tn_dm_amp_field));
    registry.add(make_scalar_noise_descriptor("TNDMGam", tn_dm_gam_field));
    registry.add(make_scalar_noise_descriptor("TNDMC", tn_dm_c_set));
    registry.add(make_scalar_noise_descriptor("TNDMFLog", tn_dm_log_freqs_set));
    registry.add(make_scalar_noise_descriptor("TNDMFLog_factor", tn_dm_log_factor_field));
    registry.add(make_scalar_noise_descriptor("TNsubtractDM", tn_subtract_dm_set));
    registry.add(make_scalar_noise_descriptor("TNsubtractWhite", tn_subtract_white_set));
    registry.add(make_scalar_noise_descriptor("TNsubtractChrom", tn_subtract_chrom_set));
    registry.add(make_scalar_noise_descriptor("TNsubtractSWGP", tn_subtract_swgp_set));
    registry.add(make_scalar_noise_descriptor("SWGPAmp", swgp_amp_field));
    registry.add(make_scalar_noise_descriptor("SWGPGam", swgp_gam_field));
    registry.add(make_scalar_noise_descriptor("SWGPC", swgp_c_set));
    registry.add(make_scalar_noise_descriptor("TNChromAmp", tn_chrom_amp_field));
    registry.add(make_scalar_noise_descriptor("TNChromGam", tn_chrom_gam_field));
    registry.add(make_scalar_noise_descriptor("TNChromC", tn_chrom_c_set));
    // CHROM_INDEX is the readParfile alias for TNChromIdx.
    ParameterDescriptor chrom_idx;
    chrom_idx.name = "TNChromIdx";
    chrom_idx.aliases = { "CHROM_INDEX" };
    chrom_idx.units = "";
    chrom_idx.description = "chromatic index of the TNChrom column prefactor";
    chrom_idx.apply = [](TimingModel& model, const ParsedParLine& line) {
        model.noise().tn_chrom_idx =
            static_cast<double>(parse_number_strict(line.value_text, "TNChromIdx value"));
    };
    registry.add(std::move(chrom_idx));
    registry.add(make_scalar_noise_descriptor("TNChromFLog", tn_chrom_log_freqs_set));
    registry.add(
        make_scalar_noise_descriptor("TNChromFLog_factor", tn_chrom_log_factor_field));

    // TNBandNoise <lf> <hf> <amp> <gam> <c> (readParfile.C:1944-1952).
    ParameterDescriptor band;
    band.name = "TNBandNoise";
    band.units = "";
    band.description =
        "band-limited Fourier-GP process: <lf_MHz> <hf_MHz> <log10A> <gam> <C>";
    band.apply = [](TimingModel& model, const ParsedParLine& line) {
        if (line.extra.size() < 4) {
            PHAMETRON_THROW(ParFileError,
                            "TNBandNoise needs '<lf> <hf> <amp> <gam> <c>' on the line");
        }
        NoiseParameters::BandNoiseSpec spec;
        spec.lf =
            static_cast<double>(parse_number_strict(line.value_text, "TNBandNoise lf"));
        spec.hf =
            static_cast<double>(parse_number_strict(line.extra[0], "TNBandNoise hf"));
        spec.amp =
            static_cast<double>(parse_number_strict(line.extra[1], "TNBandNoise amp"));
        spec.gam =
            static_cast<double>(parse_number_strict(line.extra[2], "TNBandNoise gam"));
        spec.c = static_cast<int>(parse_number_strict(line.extra[3], "TNBandNoise c"));
        model.noise().band.push_back(spec);
    };
    registry.add(std::move(band));

    // TNGroupNoise <flagID> <flagVal> <amp> <gam> <c> (readParfile.C:1961-1968).
    ParameterDescriptor group;
    group.name = "TNGroupNoise";
    group.units = "";
    group.description =
        "flag-group Fourier-GP process: <flagID> <flagVal> <log10A> <gam> <C>";
    group.apply = [](TimingModel& model, const ParsedParLine& line) {
        if (line.extra.size() < 4) {
            PHAMETRON_THROW(ParFileError,
                            "TNGroupNoise needs '<flagID> <flagVal> <amp> <gam> <c>' "
                            "on the line");
        }
        NoiseParameters::GroupNoiseSpec spec;
        spec.flag_id = line.value_text;
        spec.flag_val = line.extra[0];
        spec.amp =
            static_cast<double>(parse_number_strict(line.extra[1], "TNGroupNoise amp"));
        spec.gam =
            static_cast<double>(parse_number_strict(line.extra[2], "TNGroupNoise gam"));
        spec.c = static_cast<int>(parse_number_strict(line.extra[3], "TNGroupNoise c"));
        model.noise().group.push_back(spec);
    };
    registry.add(std::move(group));
    registry.add(make_scalar_noise_descriptor("TNsubtractPoly", tn_subtract_poly_set));
    registry.add(
        make_scalar_noise_descriptor("TNRedSubPolyOrd", tn_red_sub_poly_ord_set));
    registry.add(make_scalar_noise_descriptor("TNDMSubPolyOrd", tn_dm_sub_poly_ord_set));
    registry.add(
        make_scalar_noise_descriptor("TNChromSubPolyOrd", tn_chrom_sub_poly_ord_set));
    // RNAMP / RNIDX (readParfile.C:1909-1931): TEMPO red-noise compatibility
    // notation. RNAMP uses a Fortran D exponent and is converted to the
    // TempoNest log10 amplitude; TNRedC becomes 100. RNIDX flips the sign
    // convention into TNRedGam.
    {
        ParameterDescriptor d;
        d.name = "RNAMP";
        d.units = "";
        d.description = "TEMPO red-noise amplitude alias (log10 TNRedAmp, TNRedC=100)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            std::string token = line.value_text;
            for (char& c : token) {
                if (c == 'D' || c == 'd') {
                    c = 'e';
                }
            }
            const double raw =
                static_cast<double>(parse_number_strict(token, "RNAMP value"));
            model.noise().tn_red_amp = std::log10(2.0 * M_PI * std::pow(3.0, 0.5)
                                                  / (86400.0 * 365.25 * 1.0e6) * raw);
            model.noise().tn_red_c = 100;
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "RNIDX";
        d.units = "";
        d.description = "TEMPO red-noise spectral index alias (TNRedGam = -RNIDX)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            const double value =
                static_cast<double>(parse_number_strict(line.value_text, "RNIDX value"));
            model.noise().tn_red_gam = value * -1.0;
        };
        registry.add(std::move(d));
    }
}

int ecorr_selector(const NoiseParameters& noise, const ToaInput& toa)
{
    // t2Fit_nestlike_jitterSelector: count every matching ECORR/TNSECORR
    // entry (flag ID and value exact string match). More than one match is
    // an overlap (return -2) — the fit refuses rather than guessing.
    int selector = -1;
    int matches = 0;
    auto scan = [&](const std::vector<NoiseSpec>& specs, int offset) {
        for (std::size_t entry = 0; entry < specs.size(); ++entry) {
            for (const ToaFlag& flag : toa.flags) {
                if (flag_id_matches(flag.name, specs[entry].flag_id)
                    && flag.value == specs[entry].flag_val) {
                    selector = offset + static_cast<int>(entry);
                    ++matches;
                    break;
                }
            }
        }
    };
    scan(noise.ecorr, 0);
    scan(noise.nsecorr, static_cast<int>(noise.ecorr.size()));
    if (matches > 1) {
        return -2;
    }
    return selector;
}

std::vector<int> build_ecorr_jitter_groups(const NoiseParameters& noise,
                                           const std::vector<ToaInput>& toas)
{
    std::vector<int> groups(toas.size(), -1);
    if (noise.ecorr.empty() && noise.nsecorr.empty()) {
        return groups;
    }
    // t2fit_nestlike_get_jitter_group: per selector, sort the non-deleted
    // TOAs by SAT and start a new group whenever consecutive TOAs are more
    // than ECORR_SAME_OBS_TIME_WINDOW_SECONDS (30 s) apart. Groups are
    // numbered across selectors in ascending selector order.
    constexpr double kSameObsWindowDays = 30.0 / 86400.0;
    std::map<int, std::vector<std::size_t>> selector_indices;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const int selector = ecorr_selector(noise, toas[i]);
        if (selector >= 0) {
            selector_indices[selector].push_back(i);
        }
    }
    int current_group = -1;
    for (auto& entry : selector_indices) {
        std::vector<std::size_t>& indices = entry.second;
        std::sort(indices.begin(), indices.end(), [&](std::size_t a, std::size_t b) {
            return static_cast<double>(toas[a].site_arrival_time.days)
                   < static_cast<double>(toas[b].site_arrival_time.days);
        });
        double last_sat = 0.0;
        bool first = true;
        for (const std::size_t index : indices) {
            const double current_sat =
                static_cast<double>(toas[index].site_arrival_time.days);
            if (first || (current_sat - last_sat) > kSameObsWindowDays) {
                ++current_group;
            }
            first = false;
            groups[index] = current_group;
            last_sat = current_sat;
        }
    }
    return groups;
}

double ecorr_jitter_value_us(const NoiseParameters& noise,
                             const ToaInput& representative,
                             int group)
{
    const int selector = ecorr_selector(noise, representative);
    if (selector < 0) {
        PHAMETRON_THROW(InvalidState,
                        "No unique TNECORR/TNSECORR selector for jitter group {}",
                        group);
    }
    const int n_ecorr = static_cast<int>(noise.ecorr.size());
    double ecorrval = 0.0;
    if (selector < n_ecorr) {
        ecorrval = noise.ecorr[static_cast<std::size_t>(selector)].value;
    } else {
        const std::size_t index = static_cast<std::size_t>(selector - n_ecorr);
        const double tobsval = tns_ecorr_tobs(representative);
        if (!std::isfinite(tobsval) || tobsval <= 0.0) {
            PHAMETRON_THROW(ParFileError,
                            "Invalid -tobs value for TNSECORR jitter group {}: {}",
                            group,
                            tobsval);
        }
        ecorrval = noise.nsecorr[index].value / std::sqrt(tobsval / 3600.0);
    }
    if (!std::isfinite(ecorrval) || ecorrval <= 0.0) {
        PHAMETRON_THROW(ParFileError,
                        "Invalid TNECORR/TNSECORR value for jitter group {}: {}",
                        group,
                        ecorrval);
    }
    return ecorrval;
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

/// First flag matching (spec id, value) — the flag loop reads once per spec.
const ToaFlag* matching_flag(const ToaInput& toa, const NoiseSpec& spec)
{
    for (const ToaFlag& flag : toa.flags) {
        if (flag_id_matches(flag.name, spec.flag_id) && flag.value == spec.flag_val) {
            return &flag;
        }
    }
    return nullptr;
}

/// The T2 block of preProcess.C:314-357 for one TOA: T2EQUAD quadrature
/// (us), T2EFAC scale, then the unconditional T2GLOBALEFAC.
double inflate_t2_error(const ToaInput& toa, const NoiseParameters& noise)
{
    double err = toa.toa_uncertainty_us;
    for (const NoiseSpec& equad : noise.t2_equad) {
        if (matching_flag(toa, equad) != nullptr) {
            err = std::sqrt(err * err + equad.value * equad.value);
        }
    }
    for (const NoiseSpec& efac : noise.t2_efac) {
        if (matching_flag(toa, efac) != nullptr) {
            err *= efac.value;
        }
    }
    return err * noise.t2_global_efac;
}

/// The TN block of preProcess.C:359-415 for one TOA: TNGlobalEF (>0 gate),
/// TNGlobalEQ quadrature, then flag-matched TNEF/TNEQ/TNSQ.
double inflate_tn_error(const ToaInput& toa, const NoiseParameters& noise)
{
    double err = toa.toa_uncertainty_us;
    if (noise.tn_global_ef > 0) {
        err *= noise.tn_global_ef;
    }
    if (noise.tn_global_eq != 0) {
        err = std::sqrt(err * err + tn_equad_us_squared(noise.tn_global_eq));
    }
    const double tobs = tobs_of(toa);
    for (const NoiseSpec& efac : noise.tnef) {
        if (matching_flag(toa, efac) != nullptr) {
            err *= efac.value;
        }
    }
    for (const NoiseSpec& equad : noise.tneq) {
        if (matching_flag(toa, equad) != nullptr) {
            err = std::sqrt(err * err + tn_equad_us_squared(equad.value));
        }
    }
    for (const NoiseSpec& squad : noise.tnsq) {
        if (matching_flag(toa, squad) != nullptr) {
            err = std::sqrt(err * err + tn_equad_us_squared(squad.value) / tobs);
        }
    }
    return err;
}

void apply_noise_inflation(const TimingModel& model, std::vector<ToaInput>& toas)
{
    const NoiseParameters& noise = model.noise();

    // T2 gate: nT2efac>0 || nT2equad>0 || T2globalEfac!=1.
    const bool t2_gate =
        !noise.t2_efac.empty() || !noise.t2_equad.empty() || noise.t2_global_efac != 1.0;
    if (t2_gate) {
        PHAMETRON_LOG_INFO("model.noise",
                           "Updating TOA errors using T2EFAC, T2EQUAD and T2GLOBALEFAC");
        for (ToaInput& toa : toas) {
            toa.toa_uncertainty_us = inflate_t2_error(toa, noise);
        }
    }

    // TN gate: nTNEF>0 || nTNEQ>0 || nTNSQ>0 || TNGlobalEF>0 || TNGlobalEQ!=0.
    const bool tn_gate = !noise.tnef.empty() || !noise.tneq.empty() || !noise.tnsq.empty()
                         || noise.tn_global_ef > 0 || noise.tn_global_eq != 0;
    if (tn_gate) {
        PHAMETRON_LOG_INFO("model.noise", "Updating TOA errors using TN parameters.");
        for (ToaInput& toa : toas) {
            toa.toa_uncertainty_us = inflate_tn_error(toa, noise);
        }
    }

    // WHITE_NOISE_MODEL <file> (preProcess.C:969-1085
    // readWhiteNoiseModelFile): three record types that inflate the TOA
    // errors on top of the EFAC/EQUAD inflation:
    //   JITTER <f1_id> <f1_val> <f2_id> <w0> <t0>
    //       TOAs matching flag pair (f1_id, f1_val) with a numeric f2_id
    //       flag value tobs > -1 get wn = w0*sqrt(t0/tobs):
    //       err = sqrt(e0^2 + wn^2) (e0 in seconds -> the reference's
    //       */1e-6 round trip to microseconds).
    //   START_TIME_JITTER <f1_id> <f1_val> <w0>
    //       err = sqrt(e0^2 + w0^2).
    //   TOAERR_ZERO
    //       every TOA error set to 0.
    if (!model.config().white_noise_model_file.empty()) {
        const std::string& filename = model.config().white_noise_model_file;
        std::ifstream in(filename);
        if (!in) {
            PHAMETRON_THROW(FileNotFound,
                            "Unable to open file white noise model file >{}<",
                            filename);
        }
        PHAMETRON_LOG_INFO("model.noise",
                           "Reading white noise model from >{}<",
                           filename);
        std::string token;
        while (in >> token) {
            if (token == "JITTER") {
                std::string f1_id, f1_val, f2_id;
                double w0 = 0.0, t0 = 0.0;
                if (!(in >> f1_id >> f1_val >> f2_id >> w0 >> t0)) {
                    break;
                }
                for (ToaInput& toa : toas) {
                    bool process = false;
                    for (const ToaFlag& flag : toa.flags) {
                        if (flag_id_matches(flag.name, f1_id) && flag.value == f1_val) {
                            process = true;
                            break;
                        }
                    }
                    if (!process) {
                        continue;
                    }
                    double tobs = -1.0;
                    for (const ToaFlag& flag : toa.flags) {
                        if (flag_id_matches(flag.name, f2_id)) {
                            tobs = std::atof(flag.value.c_str());
                        }
                    }
                    if (tobs > -1.0) {
                        const double e0 = toa.toa_uncertainty_us * 1e-6;
                        const double wn = w0 * std::sqrt(t0 / tobs);
                        toa.toa_uncertainty_us =
                            std::sqrt(std::pow(e0, 2) + std::pow(wn, 2)) / 1e-6;
                    }
                }
            } else if (token == "START_TIME_JITTER") {
                std::string f1_id, f1_val;
                double w0 = 0.0;
                if (!(in >> f1_id >> f1_val >> w0)) {
                    break;
                }
                for (ToaInput& toa : toas) {
                    bool process = false;
                    for (const ToaFlag& flag : toa.flags) {
                        if (flag_id_matches(flag.name, f1_id) && flag.value == f1_val) {
                            process = true;
                            break;
                        }
                    }
                    if (process) {
                        const double e0 = toa.toa_uncertainty_us * 1e-6;
                        toa.toa_uncertainty_us =
                            std::sqrt(std::pow(e0, 2) + std::pow(w0, 2)) / 1e-6;
                    }
                }
            } else if (token == "TOAERR_ZERO") {
                for (ToaInput& toa : toas) {
                    toa.toa_uncertainty_us = 0.0;
                }
            }
        }
    }
}

} // namespace phametron
