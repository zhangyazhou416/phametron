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

std::string normalize_param_name(const std::string& name)
{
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

long_double parse_number_strict(const std::string& text, const std::string& context)
{
    const char* start = text.c_str();
    char* end = nullptr;
    errno = 0;
    const long_double value = std::strtold(start, &end);
    while (end != nullptr && *end != '\0'
           && std::isspace(static_cast<unsigned char>(*end)) != 0) {
        ++end;
    }
    if (end == start || (end != nullptr && *end != '\0')) {
        PHAMETRON_THROW(InvalidArgument,
                        "cannot parse numeric value '{}' ({})",
                        text,
                        context);
    }
    return value;
}

void ParameterRegistry::add(ParameterDescriptor descriptor)
{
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

const ParameterDescriptor* ParameterRegistry::lookup(const std::string& name) const
{
    const std::string key = normalize_param_name(name);
    for (const auto& [indexed_name, index] : index_) {
        if (indexed_name == key) {
            return &owned_[index];
        }
    }
    return nullptr;
}

// Forward declarations of the per-component registration hooks defined in
// other translation units (namespace phametron, not anonymous).
void register_astrometry_descriptors(ParameterRegistry& registry);
void register_binary_descriptors(ParameterRegistry& registry);
void register_fd_descriptors(ParameterRegistry& registry);            // fd.cpp
void register_glitch_descriptors(ParameterRegistry& registry);        // glitch.cpp
void register_nudot_descriptors(ParameterRegistry& registry);         // glitch.cpp
void register_profile_event_descriptors(ParameterRegistry& registry); // event.cpp
void register_noise_descriptors(ParameterRegistry& registry);         // noise.cpp
void register_quad_descriptors(ParameterRegistry& registry);          // quad.cpp

namespace {
// Forward declarations of the per-component registration hooks.
// (register_astrometry_descriptors lives in astrometry.cpp, namespace phametron.)
void register_core_descriptors(ParameterRegistry& registry);
void register_spindown_descriptors(ParameterRegistry& registry);

const ParameterRegistry& global_registry()
{
    static ParameterRegistry instance = []() {
        ParameterRegistry registry;
        register_core_descriptors(registry);
        register_spindown_descriptors(registry);
        register_glitch_descriptors(registry);
        register_nudot_descriptors(registry);
        register_profile_event_descriptors(registry);
        register_phase_reference_descriptors(registry);
        // FDDC/FDDI/FD1..FD9 sit next to the TZR parameters in the
        // reference's enum (param_tzrmjd, param_tzrfrq, param_fddc, ...).
        register_fd_descriptors(registry);
        register_astrometry_descriptors(registry);
        register_binary_descriptors(registry);
        register_noise_descriptors(registry);
        register_wave_descriptors(registry);
        register_ifunc_table_descriptors(registry);
        register_quad_descriptors(registry);
        return registry;
    }();
    return instance;
}

} // namespace

const ParameterRegistry& parameter_registry() { return global_registry(); }

// ---------------------------------------------------------------------------
// Core descriptors: pulsar identity + configuration keywords. These apply
// into TimingModel's PulsarParConfig rather than the parameter map.
// ---------------------------------------------------------------------------

namespace {

// Configuration keyword appliers wire parsed values into PulsarParConfig.

void apply_psrj(TimingModel& model, const ParsedParLine& line)
{
    model.config().pulsar_name = line.value_text;
}

void apply_ephem(TimingModel& model, const ParsedParLine& line)
{
    model.config().ephem = normalize_param_name(line.value_text);
    model.config().ephem_direct = false;
    model.config().eph_file_kw = false;
}

void apply_clk(TimingModel& model, const ParsedParLine& line)
{
    model.config().clk = line.value_text;
}

void apply_units(TimingModel& model, const ParsedParLine& line)
{
    // TEMPO2 accepts SI (default, "new tempo2 mode") and TDB (tempo1 emulation).
    const std::string units = normalize_param_name(line.value_text);
    if (units != "SI" && units != "TDB") {
        PHAMETRON_THROW(ParFileError,
                        "unknown UNITS '{}' (expected SI or TDB)",
                        line.value_text);
    }
    model.config().units = units;
}

void apply_timeeph(TimingModel& model, const ParsedParLine& line)
{
    // TEMPO2: IF99 (Irwin & Fukushima) or FB90 (Fairhead & Bretagnon).
    const std::string value = normalize_param_name(line.value_text);
    if (value != "IF99" && value != "FB90") {
        PHAMETRON_THROW(ParFileError,
                        "unknown TIMEEPH '{}' (expected IF99 or FB90)",
                        line.value_text);
    }
    model.config().timeeph = value;
}

void apply_t2c(TimingModel& model, const ParsedParLine& line)
{
    // TEMPO2: IAU2000B (default) or TEMPO (tempo1 emulation transform).
    const std::string value = normalize_param_name(line.value_text);
    if (value != "IAU2000B" && value != "TEMPO") {
        PHAMETRON_THROW(ParFileError,
                        "unknown T2C '{}' (expected IAU2000B or TEMPO)",
                        line.value_text);
    }
    model.config().t2c = value;
}

void register_core_descriptors(ParameterRegistry& registry)
{
    // START/FINISH (t2Fit.C getFitData): fit-range markers, never fitted
    // themselves (no design-matrix columns). Raw fit flag semantics:
    // 1 = bound applies in SAT, 2 = bound applies in BAT.
    for (const char* name : { "START", "FINISH" }) {
        ParameterDescriptor d;
        d.name = name;
        d.units = "MJD";
        d.description = std::string(name) == "START"
                            ? "Fit range start (raw fit flag: 1 = SAT, 2 = BAT)"
                            : "Fit range end (raw fit flag: 1 = SAT, 2 = BAT)";
        d.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value =
                parse_number_strict(line.value_text, std::string(name) + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            value.fit_flag = line.fit_flag;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PSRJ";
        d.aliases = { "PSR", "NAME", "PSRB", "PSR_B" };
        d.units = "";
        d.kind = ParamKind::Text;
        d.description = "Pulsar name (J2000 convention preferred)";
        d.apply = &apply_psrj;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "EPHEM";
        d.kind = ParamKind::Config;
        d.description = "Solar system ephemeris (DE200, DE405, DE421, DE430, DE440)";
        d.apply = &apply_ephem;
        registry.add(std::move(d));
    }
    {
        // EPHEM_FILE <path> (readParfile.C:472-476): explicit ephemeris path.
        ParameterDescriptor d;
        d.name = "EPHEM_FILE";
        d.kind = ParamKind::Config;
        d.description = "Explicit solar-system ephemeris file path";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().ephem = line.value_text;
            model.config().ephem_direct = true;
            model.config().eph_file_kw = false;
        };
        registry.add(std::move(d));
    }
    {
        // EPH_FILE <path> (readParfile.C:482-494): reference also sets
        // useCalceph=1; pham's only backend reads JPL files, so the path is
        // passed through directly (documented in DEVIATIONS).
        ParameterDescriptor d;
        d.name = "EPH_FILE";
        d.kind = ParamKind::Config;
        d.description = "Explicit ephemeris file path (reference Calceph keyword)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().ephem = line.value_text;
            model.config().ephem_direct = true;
            model.config().eph_file_kw = true;
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "NITS";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Number of fit iterations (default 1; -set NITS overrides)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().nits =
                static_cast<int>(parse_number_strict(line.value_text, "NITS value"));
        };
        registry.add(std::move(d));
    }
    {
        // TEMPO1 (readParfile.C:203-211): valueless legacy-mode preset.
        ParameterDescriptor d;
        d.name = "TEMPO1";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Legacy TEMPO1 emulation preset (valueless keyword)";
        d.apply = [](TimingModel& model, const ParsedParLine&) {
            model.config().units = "TDB";
            model.config().timeeph = "FB90";
            model.config().dilate_freq = false;
            model.config().planet_shapiro = false;
            model.config().t2c = "TEMPO";
            model.config().troposphere = false;
        };
        registry.add(std::move(d));
    }
    {
        // FJUMP <flagID> (readParfile.C:281-283): auto-generate JUMP/FDJUMP
        // for each distinct value of the flag (preProcessSimple3).
        ParameterDescriptor d;
        d.name = "FJUMP";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Auto-create JUMP and FDJUMP per distinct flag value";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().f_jump_flag = line.value_text;
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "CLK";
        d.kind = ParamKind::Config;
        d.description =
            "Terrestrial time realization for clock corrections (e.g. TT(BIPM2019))";
        d.apply = &apply_clk;
        registry.add(std::move(d));
    }
    {
        // readParfile.C:175 (MODE or WEIGHT): fitMode — 0 = unweighted
        // (default), 1 = weighted by the TOA uncertainties. readTimfile.C
        // reads the same directive from .tim files (overrides the par).
        ParameterDescriptor d;
        d.name = "MODE";
        d.aliases = { "WEIGHT" };
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Fitting mode: 0 unweighted (default), 1 weighted by toaErr";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            const long_double value =
                parse_number_strict(line.value_text, "MODE/WEIGHT value");
            model.config().weighted_fit = value != 0.0L;
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "UNITS";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Unit convention: SI or TDB (legacy emulation)";
        d.apply = &apply_units;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "TIMEEPH";
        d.kind = ParamKind::Config;
        d.description = "Time ephemeris TT-TDB model: IF99 or FB90";
        d.apply = &apply_timeeph;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "T2C";
        d.aliases = { "T2CMETHOD" }; // TEMPO2 readParfile spelling
        d.kind = ParamKind::Config;
        d.description = "Terrestrial-to-celestial transformation: IAU2000B or TEMPO";
        d.apply = &apply_t2c;
        registry.add(std::move(d));
    }
    {
        // readParfile.C:168 EOP_FILE — EOP time-series path relative to
        // $TEMPO2 (default /earth/eopc04_IAU2000.62-now).
        ParameterDescriptor d;
        d.name = "EOP_FILE";
        d.kind = ParamKind::Config;
        d.description = "Earth orientation parameter file (relative to $PHAMETRON)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().eop_file = line.value_text;
        };
        registry.add(std::move(d));
    }
    {
        // readParfile.C: EPHVER accepts 2/5 or TEMPO1/TEMPO2 (< 5 selects
        // TEMPO1 emulation, preProcessSimple.C; the CLI then derives the
        // same config set as -tempo1).
        ParameterDescriptor d;
        d.name = "EPHVER";
        d.units = "";
        d.description = "Ephemeris version: 2 (legacy emulation) or 5";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            const std::string upper = normalize_param_name(line.value_text);
            ParameterValue value;
            value.name = "EPHVER";
            if (upper == "2" || upper == "TEMPO1") {
                value.value = 2;
            } else if (upper == "5" || upper == "TEMPO2") {
                value.value = 5;
            } else {
                PHAMETRON_THROW(ParFileError,
                                "unknown EPHVER '{}' (expected 2 or 5)",
                                line.value_text);
            }
            value.is_set = true;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PLANET_SHAPIRO";
        d.kind = ParamKind::Config;
        d.description = "Include Shapiro delays from planets (Y/N, default Y)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().planet_shapiro = line.value_text[0] == '1'
                                            || line.value_text[0] == 'y'
                                            || line.value_text[0] == 'Y';
        };
        registry.add(std::move(d));
    }
    {
        // NO_SS_SHAPIRO (readParfile.C:195-196, calcShapiro = -1): the whole
        // solar-system Shapiro — Sun AND planets (formBats.C:57-63) — is
        // dropped from the BAT assembly.
        ParameterDescriptor d;
        d.name = "NO_SS_SHAPIRO";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Drop the solar-system Shapiro delay (Sun and planets)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            (void)line;
            model.config().no_ss_shapiro = true;
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "DILATEFREQ";
        d.kind = ParamKind::Config;
        d.description = "Apply Einstein-rate frequency dilation (Y/N, default Y)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().dilate_freq = line.value_text[0] == '1'
                                         || line.value_text[0] == 'y'
                                         || line.value_text[0] == 'Y';
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "CORRECT_TROPOSPHERE";
        d.kind = ParamKind::Config;
        d.description = "Tropospheric delay correction (Y/N; wired with real sites, M2b)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            // Stored for M2b; the delay itself is not computed yet.
            model.config().troposphere = line.value_text[0] == '1'
                                         || line.value_text[0] == 'y'
                                         || line.value_text[0] == 'Y';
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        // NE_SW (readValue into param_ne_sw): fittable — the column is the
        // per-TOA spherical solar-wind prefactor. The value feeds both the
        // ParameterValue (fit storage / update target) and the config field
        // the residual path reads.
        ParameterDescriptor ne_sw;
        ne_sw.name = "NE_SW";
        // readParfile.C:243-244: NE1AU / NE_SW / SOLARN0 are the same
        // parameter (readValue into param_ne_sw).
        ne_sw.aliases = { "NE1AU", "SOLARN0" };
        ne_sw.units = "cm^-3";
        ne_sw.description = "Solar wind electron density at 1 AU (spherical model)";
        ne_sw.apply = [](TimingModel& model, const ParsedParLine& line) {
            const long_double value = parse_number_strict(line.value_text, "NE_SW value");
            model.config().ne_sw = static_cast<double>(value);
            ParameterValue stored;
            stored.name = "NE_SW";
            stored.value = value;
            stored.is_set = true;
            stored.is_fitted = line.fit_flag == 1;
            stored.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(stored));
        };
        registry.add(std::move(ne_sw));
    }
    {
        // NE_SW_SIN (t2fit_solarwind.C): yearly solar-cycle modulation of
        // the solar-wind density; the residual path adds
        // -cos(2pi(sat-EPOCH)/PERIOD) * value * spherical_factor to tdis2.
        ParameterDescriptor ne_sw_sin;
        ne_sw_sin.name = "NE_SW_SIN";
        ne_sw_sin.units = "cm^-3";
        ne_sw_sin.description =
            "Solar-cycle sinusoid amplitude of the solar-wind density";
        ne_sw_sin.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue stored;
            stored.name = "NE_SW_SIN";
            stored.value = parse_number_strict(line.value_text, "NE_SW_SIN value");
            stored.is_set = true;
            stored.is_fitted = line.fit_flag == 1;
            stored.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(stored));
        };
        registry.add(std::move(ne_sw_sin));
    }
    // DM: parsed and stored from M1 (dispersion physics lands with the DM
    // work; the value is available to components from here on).
    {
        ParameterDescriptor d;
        d.name = "DM";
        d.aliases = { "DM1", "DM2", "DM3", "DM4", "DM5", "DM6", "DM7", "DM8", "DM9" };
        d.units = "pc/cm^3";
        d.description = "Dispersion measure (and its time derivatives DM1..DM9)";
        d.reference = "Hobbs, Edwards & Manchester 2006, Section 3";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, "DM value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // CM / CM1..CM9 (readParfile.C:975-987): the chromatic (frequency
        // power-law) counterpart of DM; aSize = MAX_DM_DERIVATIVES (10).
        // The value terms only enter the residual when TNChromIdx != 0
        // (dm_delays.C:270-290).
        ParameterDescriptor d;
        d.name = "CM";
        d.aliases = { "CM1", "CM2", "CM3", "CM4", "CM5", "CM6", "CM7", "CM8", "CM9" };
        d.units = "arb";
        d.description = "Chromatic offset (and its time derivatives CM1..CM9)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, "CM value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // CHROMX_<n> / CHROMXR1_<n> / CHROMXR2_<n> (readParfile.C:989-1019):
    // chromatic alternative to DMX (uses TNChromIdx as the frequency
    // exponent); aSize = MAX_DMX (512), shortlabels CHROMX_%04d etc.
    for (int index = 1; index <= 512; ++index) {
        char suffix[8];
        std::snprintf(suffix, sizeof(suffix), "%04d", index);
        const std::string idx = suffix;
        {
            ParameterDescriptor d;
            d.name = "CHROMX_" + idx;
            d.aliases = { "CHROMX_" + std::to_string(index) };
            d.units = "arb";
            d.description = "Chromatic step " + idx + " (valid CHROMXR1_" + idx
                            + " < SAT < CHROMXR2_" + idx + ")";
            d.apply = [chromx_name = "CHROMX_" + idx](TimingModel& model,
                                                      const ParsedParLine& line) {
                ParameterValue value;
                value.name = chromx_name;
                value.value =
                    parse_number_strict(line.value_text, chromx_name + " value");
                value.is_set = true;
                value.is_fitted = line.fit_flag == 1;
                value.is_global_fit = line.fit_flag == 2;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(d));
        }
        for (const std::string bound : { "CHROMXR1_", "CHROMXR2_" }) {
            ParameterDescriptor d;
            d.name = bound + idx;
            d.aliases = { bound + std::to_string(index) };
            d.units = "MJD";
            d.description = "CHROMX step " + idx
                            + (bound == "CHROMXR1_" ? " start epoch" : " end epoch");
            d.apply = [bound_name = bound + idx](TimingModel& model,
                                                 const ParsedParLine& line) {
                ParameterValue value;
                value.name = bound_name;
                value.value = parse_number_strict(line.value_text, bound_name + " value");
                value.is_set = true;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(d));
        }
    }
    {
        // DM_SERIES POLY|TAYLOR (readParfile.C:2368-2388): the DM/CM
        // derivative series convention. P* → POLY (no factorial),
        // T* → TAYLOR (k! denominators); anything else warns and assumes
        // Taylor. Unset defaults to Taylor (preProcess.C:167-176).
        ParameterDescriptor d;
        d.name = "DM_SERIES";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "DM derivative series convention: TAYLOR (default) or POLY";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            const std::string value = normalize_param_name(line.value_text);
            const char first = value.empty() ? 'T' : value[0];
            if (first == 'P') {
                model.config().dm_series_poly = true;
            } else if (first == 'T') {
                model.config().dm_series_poly = false;
            } else {
                PHAMETRON_LOG_WARN("io.parfile",
                                   "Not sure how to interpret '{}' as a "
                                   "DM_SERIES... Assume Taylor.",
                                   line.value_text);
                model.config().dm_series_poly = false;
            }
        };
        registry.add(std::move(d));
    }
    {
        // ROBUST <mode> (readParfile.C:177-187): the reference scans the
        // rest of the line for the first character with ASCII > 47 (i.e.
        // after skipping whitespace, the first non-space printable char):
        // 'H' Huber, 'B' Bisquare, 'W' Welsch, '0' disables; anything else
        // is kept and handled by the robust solver (warn + Huber).
        // `ROBUST Huber` etc. use the first letter, like the reference.
        ParameterDescriptor d;
        d.name = "ROBUST";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Robust fitting mode: 0 off, H Huber, B Bisquare, W Welsch";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            char mode = 0;
            for (char c : line.value_text) {
                if (static_cast<unsigned char>(c) > 47) {
                    mode = c;
                    break;
                }
            }
            if (mode == '0') {
                mode = 0;
            }
            model.config().robust = mode;
        };
        registry.add(std::move(d));
    }
    {
        // IPM (readParfile.C:197-198, default 1): 0 disables the solar-wind
        // (interplanetary) delay.
        ParameterDescriptor d;
        d.name = "IPM";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Interplanetary medium correction switch (0 = off, default 1)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().ipm =
                static_cast<int>(parse_number_strict(line.value_text, "IPM value"));
        };
        registry.add(std::move(d));
    }
    {
        // SWM (readParfile.C:199-200, default 0): 0 = spherical NE_SW solar
        // wind, 1 = Xiaopeng You / Coles current-sheet model (sw_delay.C).
        ParameterDescriptor d;
        d.name = "SWM";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Solar wind model: 0 spherical NE_SW (default), 1 current-sheet";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().swm =
                static_cast<int>(parse_number_strict(line.value_text, "SWM value"));
        };
        registry.add(std::move(d));
    }
    {
        // IBOOT (readParfile.C:219-220): bootstrap count, stored only.
        ParameterDescriptor d;
        d.name = "IBOOT";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Bootstrap iteration count (stored only)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().iboot =
                static_cast<int>(parse_number_strict(line.value_text, "IBOOT value"));
        };
        registry.add(std::move(d));
    }
    {
        // AVERAGERES <flag> <width> (readParfile.C:477-481): average the
        // residuals per flag value in bins of <width> days (writes avg.dat
        // after each residual pass, formResiduals.C:2479-2483).
        ParameterDescriptor d;
        d.name = "AVERAGERES";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "Average residuals per flag value in <width>-day bins";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().average_residuals = true;
            model.config().average_flag = line.value_text;
            if (!line.extra.empty()) {
                model.config().average_epoch_width = static_cast<float>(
                    parse_number_strict(line.extra[0], "AVERAGERES width"));
            }
        };
        registry.add(std::move(d));
    }
    {
        // WHITE_NOISE_MODEL <file> (readParfile.C:191-192; textOutput.C:
        // 1785-1788 echo): white-noise model file read in preProcess
        // (preProcess.C:969-1085 readWhiteNoiseModelFile — JITTER,
        // START_TIME_JITTER and TOAERR_ZERO records inflate the TOA errors).
        ParameterDescriptor d;
        d.name = "WHITE_NOISE_MODEL";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "White noise model file (JITTER / START_TIME_JITTER records)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.config().white_noise_model_file = line.value_text;
        };
        registry.add(std::move(d));
    }
    {
        // TNBandDM <amp> <gam> <c> (readParfile.C:1934-1940): TempoNest band
        // DM noise parameters — stored only (the reference core reads them
        // nowhere; the TempoNest plugin does).
        ParameterDescriptor d;
        d.name = "TNBandDM";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "TempoNest band DM noise (amp gam c) — stored only";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            if (line.extra.size() < 2) {
                PHAMETRON_THROW(ParFileError, "TNBandDM needs '<amp> <gam> <c>'");
            }
            model.config().tn_band_dm_amp =
                static_cast<double>(parse_number_strict(line.value_text, "TNBandDM amp"));
            model.config().tn_band_dm_gam =
                static_cast<double>(parse_number_strict(line.extra[0], "TNBandDM gam"));
            model.config().tn_band_dm_c =
                static_cast<int>(parse_number_strict(line.extra[1], "TNBandDM c"));
        };
        registry.add(std::move(d));
    }
    {
        // TNDMEvent <start> <length> <amp> <gam> <off> <lin> <quad>
        // (readParfile.C:1972-1986): TempoNest DM event — stored only.
        ParameterDescriptor d;
        d.name = "TNDMEvent";
        d.kind = ParamKind::Config;
        d.units = "";
        d.description = "TempoNest DM event row (start length amp gam off lin quad)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            if (line.extra.size() < 6) {
                PHAMETRON_THROW(ParFileError,
                                "TNDMEvent needs '<start> <length> <amp> <gam> "
                                "<off> <lin> <quad>'");
            }
            PulsarParConfig::TndmEventRow row;
            row.start = static_cast<double>(
                parse_number_strict(line.value_text, "TNDMEvent start"));
            row.length = static_cast<double>(
                parse_number_strict(line.extra[0], "TNDMEvent length"));
            row.amp =
                static_cast<double>(parse_number_strict(line.extra[1], "TNDMEvent amp"));
            row.gam =
                static_cast<double>(parse_number_strict(line.extra[2], "TNDMEvent gam"));
            row.off =
                static_cast<int>(parse_number_strict(line.extra[3], "TNDMEvent off"));
            row.lin =
                static_cast<int>(parse_number_strict(line.extra[4], "TNDMEvent lin"));
            row.quad =
                static_cast<int>(parse_number_strict(line.extra[5], "TNDMEvent quad"));
            model.config().tndm_events.push_back(row);
        };
        registry.add(std::move(d));
    }
    {
        // BRAKE (readParfile.C:1675-1676, readValue into param_brake): the
        // braking index. Used in formResiduals.C:582-603 as an extra phase3
        // term; its fit column t2FitFunc_stdFreq hard-codes bindex = 0
        // (t2fit_stdFitFuncs.C:42-61), a reference quirk mirrored in the
        // design matrix.
        ParameterDescriptor d;
        d.name = "BRAKE";
        d.units = "";
        d.description = "Pulsar braking index";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "BRAKE";
            value.value = parse_number_strict(line.value_text, "BRAKE value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // IPERHARM (readParfile.C:1073): harmonic folding period used by the
        // phase wrap in formResiduals.C:2135-2155.
        ParameterDescriptor d;
        d.name = "IPERHARM";
        d.units = "";
        d.description = "Pulsar period harmonic for phase wrapping";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "IPERHARM";
            value.value = parse_number_strict(line.value_text, "IPERHARM value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // TSPAN / NSPAN (readParfile.C:861-862): stored only (reference
        // output echoes TSPAN; no core physics consumer).
        ParameterDescriptor d;
        d.name = "TSPAN";
        d.aliases = { "NSPAN" };
        d.units = "min";
        d.description = "Observation span (stored only)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TSPAN";
            value.value = parse_number_strict(line.value_text, "TSPAN value");
            value.is_set = true;
            value.is_fitted = false;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // TRACK (readParfile.C:189-194): pulse-number tracking mode.
        // preProcess.C:287-288 refuses to fit TRACK with a warning.
        ParameterDescriptor d;
        d.name = "TRACK";
        d.units = "day";
        d.description = "Pulse-phase tracking threshold/mode";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TRACK";
            value.value = parse_number_strict(line.value_text, "TRACK value");
            value.is_set = true;
            if (line.fit_flag == 1) {
                PHAMETRON_LOG_WARN("io.parfile", "Warning: Cannot fit for track");
                value.fit_flag = 0;
                value.is_fitted = false;
            } else {
                value.is_fitted = line.fit_flag == 1;
            }
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // DMASSPLANET<k> (readParfile.C:1078-1085): solar-system planet mass
    // offsets (k = 1..9, Msun) for the ephemeris reflex correction and the
    // planet-mass fit column (t2FitFunc_planet).
    for (int k = 1; k <= 9; ++k) {
        ParameterDescriptor d;
        d.name = "DMASSPLANET" + std::to_string(k);
        d.units = "Msun";
        d.description = "Solar-system planet " + std::to_string(k)
                        + " mass offset (ephemeris reflex)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, value.name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // DM_S1YR / DM_C1YR (readParfile.C:1067-1070, readValue into
    // param_dm_sin1yr / param_dm_cos1yr): annual sinusoid DM terms —
    // dmval += S*sin(2*pi/365.25*(sat - DMEPOCH)) + C*cos(...) in dm_delays
    // (shared by the DM/DMX and DMMODEL branches); fit columns
    // t2FitFunc_dmsinusoids.
    {
        ParameterDescriptor d;
        d.name = "DM_S1YR";
        d.units = "pc/cm^3";
        d.description = "Annual-sinusoid DM amplitude (sine term)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "DM_S1YR";
            value.value = parse_number_strict(line.value_text, "DM_S1YR value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "DM_C1YR";
        d.units = "pc/cm^3";
        d.description = "Annual-sinusoid DM amplitude (cosine term)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "DM_C1YR";
            value.value = parse_number_strict(line.value_text, "DM_C1YR value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

void register_spindown_descriptors(ParameterRegistry& registry)
{
    // F0..F12: one descriptor each, same apply (index comes from the name).
    for (int k = 0; k < kMaxFrequencyDerivatives; ++k) {
        const std::string canonical = "F" + std::to_string(k);
        ParameterDescriptor d;
        d.name = canonical;
        if (k == 0) {
            d.aliases = { "F", "P", "P0" };
        } else if (k == 1) {
            d.aliases = { "Pdot", "P1" };
        }
        d.units = k == 0 ? "Hz" : "Hz/s^" + std::to_string(k);
        d.description = k == 0
                            ? "Spin frequency at PEPOCH"
                            : "Spin frequency derivative of order " + std::to_string(k);
        d.reference = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply = [canonical, k](TimingModel& model, const ParsedParLine& line) {
            const std::string raw_name = normalize_param_name(line.name);
            long_double value =
                parse_number_strict(line.value_text, canonical + " value");
            // readParfile.C:2936-2960: period aliases are converted to
            // frequency units at read time.
            if (k == 0 && (raw_name == "P" || raw_name == "P0")) {
                value = 1.0 / value;
            } else if (k == 1 && (raw_name == "P1" || raw_name == "PDOT")) {
                const ParameterValue* f0 = model.find_parameter("F0");
                if (f0 == nullptr || !f0->is_set) {
                    PHAMETRON_LOG_WARN(
                        "io.parfile",
                        "Error: Tempo2 used frequencies and frequency derivatives "
                        "(instead of P0 and P1 etc.). You must set P0 before using "
                        "P1 (or just use F0 and F1 in any order).");
                    return;
                }
                value = -1.0 * f0->value * f0->value * value * 1.0e-15;
            }
            ParameterValue param_value;
            param_value.name = canonical;
            param_value.value = value;
            param_value.is_set = true;
            param_value.is_fitted = line.fit_flag == 1;
            param_value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(param_value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PEPOCH";
        d.units = "MJD";
        d.description = "Epoch of the spin-frequency reference (F0..F12 quoted here)";
        d.reference = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "PEPOCH";
            value.value = parse_number_strict(line.value_text, "PEPOCH value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

} // namespace

} // namespace phametron
