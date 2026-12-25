// Binary model registry + the binary parameter descriptors.
//
// The descriptors cover the binary parameters shared by the M3a models
// (BT / ELL1 / DD). They are registered into the global ParameterRegistry so
// the .par reader parses them like any other parameter; each model then
// reads the values it needs from the TimingModel.

#include "phametron/model/binary/binary_model.hpp"
#include "phametron/model/binary/bt.hpp"
#include "phametron/model/binary/btj.hpp"
#include "phametron/model/binary/btx.hpp"
#include "phametron/model/binary/dd.hpp"
#include "phametron/model/binary/ddgr.hpp"
#include "phametron/model/binary/ddh.hpp"
#include "phametron/model/binary/ddk.hpp"
#include "phametron/model/binary/dds.hpp"
#include "phametron/model/binary/ell1.hpp"
#include "phametron/model/binary/ell1h.hpp"
#include "phametron/model/binary/ell1k.hpp"
#include "phametron/model/binary/mss.hpp"
#include "phametron/model/binary/t2.hpp"
#include "phametron/model/binary/t2_pta.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>
#include <cstdio>

namespace phametron {

// ---------------------------------------------------------------------------
// Registry
// ---------------------------------------------------------------------------

void BinaryModelRegistry::add(std::string name, Factory factory)
{
    entries_.emplace_back(normalize_param_name(name), factory);
}

std::unique_ptr<BinaryModel> BinaryModelRegistry::create(const std::string& name) const
{
    const std::string key = normalize_param_name(name);
    for (const auto& entry : entries_) {
        if (entry.first == key) {
            return entry.second();
        }
    }
    std::string known;
    for (const auto& entry : entries_) {
        known += entry.first + " ";
    }
    PHAMETRON_THROW(ParFileError,
                    "unsupported binary model '{}' (registered: {})",
                    name,
                    known);
}

std::vector<std::string> BinaryModelRegistry::names() const
{
    std::vector<std::string> out;
    out.reserve(entries_.size());
    for (const auto& entry : entries_) {
        out.push_back(entry.first);
    }
    return out;
}

namespace {
std::unique_ptr<BinaryModel> make_bt() { return std::make_unique<BTModel>(); }
std::unique_ptr<BinaryModel> make_ell1() { return std::make_unique<ELL1Model>(); }
std::unique_ptr<BinaryModel> make_dd() { return std::make_unique<DDModel>(); }
std::unique_ptr<BinaryModel> make_ddgr() { return std::make_unique<DDGRModel>(); }
std::unique_ptr<BinaryModel> make_ddh() { return std::make_unique<DDHModel>(); }
std::unique_ptr<BinaryModel> make_ddk() { return std::make_unique<DDKModel>(); }
std::unique_ptr<BinaryModel> make_dds() { return std::make_unique<DDSModel>(); }
std::unique_ptr<BinaryModel> make_ell1h() { return std::make_unique<ELL1HModel>(); }
std::unique_ptr<BinaryModel> make_btj() { return std::make_unique<BTJModel>(); }
std::unique_ptr<BinaryModel> make_btx() { return std::make_unique<BTXModel>(); }
std::unique_ptr<BinaryModel> make_ell1k() { return std::make_unique<ELL1kModel>(); }
std::unique_ptr<BinaryModel> make_mss() { return std::make_unique<MSSModel>(); }
std::unique_ptr<BinaryModel> make_t2() { return std::make_unique<T2Model>(); }
std::unique_ptr<BinaryModel> make_t2_pta() { return std::make_unique<T2PtaModel>(); }
} // namespace

const BinaryModelRegistry& binary_model_registry()
{
    static const BinaryModelRegistry registry = []() {
        BinaryModelRegistry r;
        r.add("BT", &make_bt);
        r.add("ELL1", &make_ell1);
        r.add("DD", &make_dd);
        r.add("DDGR", &make_ddgr);
        r.add("DDH", &make_ddh);
        r.add("DDK", &make_ddk);
        r.add("DDS", &make_dds);
        r.add("ELL1H", &make_ell1h);
        r.add("BTJ", &make_btj);
        r.add("BTX", &make_btx);
        r.add("ELL1k", &make_ell1k);
        r.add("MSS", &make_mss);
        r.add("T2", &make_t2);
        r.add("T2-PTA", &make_t2_pta);
        return r;
    }();
    return registry;
}

long_double BinaryModel::delay_derivative_seconds(const TimingContext& ctx,
                                                  const std::string& canonical_name) const
{
    (void)ctx;
    (void)canonical_name;
    return 0.0L; // models without ported derivative branches (M4b)
}

// ---------------------------------------------------------------------------
// Parameter descriptors
// ---------------------------------------------------------------------------

namespace {

/// Build a numeric binary-parameter descriptor.
/// @param legacy_rate_scale  TEMPO2 readParfile.C quirk: *_dot parameters with
///        |value| > 1e-7 are assumed to be written in units of 1e-12 and
///        rescaled (old PAR files used 1e-12-relative units).
ParameterDescriptor make_binary_numeric(const std::string& canonical_name,
                                        std::vector<std::string> aliases,
                                        const std::string& units,
                                        const std::string& description,
                                        const std::string& reference,
                                        bool legacy_rate_scale = false)
{
    ParameterDescriptor descriptor;
    descriptor.name = canonical_name;
    descriptor.aliases = std::move(aliases);
    descriptor.units = units;
    descriptor.description = description;
    descriptor.reference = reference;
    descriptor.apply = [canonical_name, legacy_rate_scale](TimingModel& model,
                                                           const ParsedParLine& line) {
        long_double value =
            parse_number_strict(line.value_text, canonical_name + " value");
        if (legacy_rate_scale && std::fabs(value) > 1.0e-7L) {
            value *= 1.0e-12L;
        }
        ParameterValue parameter;
        parameter.name = canonical_name;
        parameter.value = value;
        parameter.is_set = true;
        parameter.is_fitted = line.fit_flag > 0;
        model.set_parameter(std::move(parameter));
    };
    return descriptor;
}

} // namespace

void register_binary_descriptors(ParameterRegistry& registry)
{
    {
        ParameterDescriptor descriptor;
        descriptor.name = "BINARY";
        descriptor.kind = ParamKind::Config;
        descriptor.description = "Binary orbit model name (BT, ELL1, DD, ...)";
        descriptor.apply = [](TimingModel& model, const ParsedParLine& line) {
            model.set_binary_model(line.value_text);
        };
        registry.add(std::move(descriptor));
    }

    // BT / ELL1 / DD core orbital parameters.
    registry.add(
        make_binary_numeric("PB",
                            {},
                            "days",
                            "Orbital period",
                            "Blandford & Teukolsky 1976; Damour & Deruelle 1986"));
    registry.add(make_binary_numeric("T0",
                                     {},
                                     "MJD",
                                     "Epoch of periastron (time of periastron passage)",
                                     "Blandford & Teukolsky 1976"));
    registry.add(make_binary_numeric("TASC",
                                     {},
                                     "MJD",
                                     "Time of ascending node (ELL1 parametrization)",
                                     "Lange et al. 2001, MNRAS 326, 274"));
    registry.add(
        make_binary_numeric("A1",
                            {},
                            "lt-s",
                            "Projected semi-major axis of pulsar orbit, x = a sin i / c",
                            "Blandford & Teukolsky 1976"));
    registry.add(make_binary_numeric("ECC",
                                     { "E" },
                                     "",
                                     "Orbital eccentricity",
                                     "Damour & Deruelle 1986"));
    registry.add(make_binary_numeric("OM",
                                     {},
                                     "deg",
                                     "Longitude of periastron",
                                     "Blandford & Teukolsky 1976"));
    registry.add(make_binary_numeric("OMDOT",
                                     {},
                                     "deg/yr",
                                     "Periastron advance rate",
                                     "Damour & Deruelle 1986; BT post-Keplerian term"));
    registry.add(make_binary_numeric("PBDOT",
                                     {},
                                     "",
                                     "Orbital period derivative",
                                     "Damour & Deruelle 1986",
                                     /*legacy_rate_scale=*/true));
    registry.add(
        make_binary_numeric("XPBDOT",
                            {},
                            "",
                            "Excess orbital period derivative (xdot term of PBDOT)",
                            "Damour & Deruelle 1986",
                            /*legacy_rate_scale=*/true));
    registry.add(make_binary_numeric("A1DOT",
                                     { "XDOT" },
                                     "",
                                     "Projected semi-major axis derivative, dx/dt",
                                     "Damour & Deruelle 1986",
                                     /*legacy_rate_scale=*/true));
    registry.add(make_binary_numeric(
        "GAMMA",
        {},
        "s",
        "Relativistic time-dilation / gravitational-redshift parameter",
        "Damour & Deruelle 1986"));
    registry.add(make_binary_numeric("EDOT",
                                     { "ECCDOT" },
                                     "",
                                     "Eccentricity derivative, de/dt",
                                     "Damour & Deruelle 1986",
                                     /*legacy_rate_scale=*/true));

    // DD post-Keplerian / orbital-shape parameters.
    registry.add(make_binary_numeric(
        "DR",
        {},
        "",
        "Relativistic deformation of the orbit (DD parameter delta_r)",
        "Damour & Deruelle 1986"));
    registry.add(make_binary_numeric(
        "DTH",
        { "DTHETA" },
        "",
        "Relativistic deformation of the orbit (DD parameter delta_theta)",
        "Damour & Deruelle 1986"));
    // Beta-prime parameters (stored only: TEMPO2 T2model.C prints "Beta
    // model not implemented yet" when both BP and BPP are set).
    registry.add(make_binary_numeric("BP",
                                     {},
                                     "",
                                     "Beta-prime orbital parameter (stored only)",
                                     "Damour & Taylor 1992"));
    registry.add(make_binary_numeric("BPP",
                                     {},
                                     "",
                                     "Beta-prime orbital parameter (stored only)",
                                     "Damour & Taylor 1992"));
    {
        // SINI: numeric, or the link keyword KIN (readParfile.C:2801-2810:
        // `SINI KIN` → linkTo param_kin, param_sini.paramSet=1;
        // resolve_parameter_links derives sin(KIN)).
        ParameterDescriptor descriptor;
        descriptor.name = "SINI";
        descriptor.units = "";
        descriptor.description =
            "Sine of the orbital inclination (Shapiro delay) or 'KIN' link";
        descriptor.reference = "Damour & Deruelle 1986";
        descriptor.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue parameter;
            parameter.name = "SINI";
            if (normalize_param_name(line.value_text) == "KIN") {
                parameter.text = "KIN"; // link — resolved by resolve_parameter_links
                parameter.value = 0;
            } else {
                parameter.value = parse_number_strict(line.value_text, "SINI value");
            }
            parameter.is_set = true;
            parameter.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(parameter));
        };
        registry.add(std::move(descriptor));
    }
    registry.add(make_binary_numeric("M2",
                                     {},
                                     "solar masses",
                                     "Mass of the companion star (Shapiro delay)",
                                     "Damour & Deruelle 1986"));

    // ELL1 parameters.
    registry.add(
        make_binary_numeric("EPS1",
                            {},
                            "",
                            "First Laplace-Lagrange eccentricity parameter, e sin(omega)",
                            "Lange et al. 2001, MNRAS 326, 274"));
    registry.add(make_binary_numeric(
        "EPS2",
        {},
        "",
        "Second Laplace-Lagrange eccentricity parameter, e cos(omega)",
        "Lange et al. 2001, MNRAS 326, 274"));
    registry.add(make_binary_numeric("EPS1DOT",
                                     {},
                                     "",
                                     "Derivative of EPS1",
                                     "Lange et al. 2001, MNRAS 326, 274",
                                     /*legacy_rate_scale=*/true));
    registry.add(make_binary_numeric("EPS2DOT",
                                     {},
                                     "",
                                     "Derivative of EPS2",
                                     "Lange et al. 2001, MNRAS 326, 274",
                                     /*legacy_rate_scale=*/true));

    // FW10 harmonic Shapiro parameters (DDH/ELL1H).
    registry.add(
        make_binary_numeric("H3",
                            {},
                            "s",
                            "Third harmonic of the Shapiro delay (Freire & Wex 2010)",
                            "Freire & Wex 2010, MNRAS 409, 199"));
    registry.add(
        make_binary_numeric("H4",
                            {},
                            "s",
                            "Fourth harmonic of the Shapiro delay (Freire & Wex 2010)",
                            "Freire & Wex 2010, MNRAS 409, 199"));
    registry.add(
        make_binary_numeric("STIG",
                            {},
                            "",
                            "Orthometric ratio varsigma = h4/h3 (Freire & Wex 2010)",
                            "Freire & Wex 2010, MNRAS 409, 199"));
    {
        ParameterDescriptor descriptor;
        descriptor.name = "NHARM";
        descriptor.kind = ParamKind::Config;
        descriptor.description = "Number of Shapiro-delay harmonics in ELL1H mode 3";
        descriptor.reference = "Freire & Wex 2010, MNRAS 409, 199";
        descriptor.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "NHARM";
            value.value = parse_number_strict(line.value_text, "NHARM value");
            value.is_set = true;
            value.is_fitted = false;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(descriptor));
    }

    // Kopeikin apparent-parameter geometry (DDK).
    registry.add(make_binary_numeric("KOM",
                                     {},
                                     "deg",
                                     "Longitude of the ascending node (Kopeikin 1996)",
                                     "Kopeikin 1996, ApJ 467, L93"));
    {
        // KIN: numeric (deg), or the link keyword STIG (readParfile.C:
        // 2812-2822: `KIN STIG` → linkTo param_stig, param_kin.paramSet=1;
        // resolve_parameter_links derives asin(2ζ/(1+ζ²)) in degrees).
        ParameterDescriptor descriptor;
        descriptor.name = "KIN";
        descriptor.units = "deg";
        descriptor.description =
            "Orbital inclination angle (Kopeikin 1996) or 'STIG' link";
        descriptor.reference = "Kopeikin 1996, ApJ 467, L93";
        descriptor.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue parameter;
            parameter.name = "KIN";
            if (normalize_param_name(line.value_text) == "STIG") {
                parameter.text = "STIG"; // link — resolved by resolve_parameter_links
                parameter.value = 0;
            } else {
                parameter.value = parse_number_strict(line.value_text, "KIN value");
            }
            parameter.is_set = true;
            parameter.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(parameter));
        };
        registry.add(std::move(descriptor));
    }
    registry.add(make_binary_numeric(
        "SHAPMAX",
        {},
        "",
        "DDS Shapiro-delay shape parameter (sdds = 1 - exp(-SHAPMAX))",
        "Damour & Deruelle 1986 with the DDS parametrisation"));
    registry.add(make_binary_numeric(
        "MTOT",
        {},
        "solar masses",
        "Total system mass (DDGR derives all PK parameters from MTOT/M2)",
        "Taylor & Weisberg 1989, ApJ 345, 434"));

    // JUMP/SATJUMP: raw rest-of-line handled by the par reader's raw-line
    // hook (the descriptors here only register the keyword names).
    {
        ParameterDescriptor d;
        d.name = "JUMP";
        d.kind = ParamKind::Config;
        d.description = "Time jump with condition (MJD/FREQ/NAME/TEL/-flag)";
        d.reference = "Edwards et al. 2006, Section 3";
        registry.add(std::move(d));
        ParameterDescriptor s;
        s.name = "SATJUMP";
        s.kind = ParamKind::Config;
        s.description = "Time jump applied at the SAT level";
        registry.add(std::move(s));
    }
    // DMX_n / DMXR1_n / DMXR2_n: dispersion-measure step intervals
    // (TEMPO2 readParfile.C strncasecmp DMX_/DMXR1_/DMXR2_; MAX_DMX = 400).
    for (int index = 1; index <= 400; ++index) {
        char suffix[8];
        std::snprintf(suffix, sizeof(suffix), "%04d", index);
        const std::string idx = suffix;
        {
            ParameterDescriptor d;
            d.name = "DMX_" + idx;
            d.aliases = { "DMX" + std::to_string(index) };
            d.units = "pc/cm^3";
            d.description = "Dispersion measure step " + idx + " (valid DMXR1_" + idx
                            + " <= SAT < DMXR2_" + idx + ")";
            d.apply = [dmx_name = "DMX_" + idx](TimingModel& model,
                                                const ParsedParLine& line) {
                ParameterValue value;
                value.name = dmx_name;
                value.value = parse_number_strict(line.value_text, dmx_name + " value");
                value.is_set = true;
                value.is_fitted = line.fit_flag > 0;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(d));
        }
        for (const std::string bound : { "DMXR1_", "DMXR2_" }) {
            ParameterDescriptor d;
            d.name = bound + idx;
            d.aliases = { bound + std::to_string(index) };
            d.units = "MJD";
            d.description =
                "DMX step " + idx + (bound == "DMXR1_" ? " start epoch" : " end epoch");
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
    // BTJ orbital-jump parameters (5 sets; TEMPO2 MAX_BPJ_JUMPS = 5).
    for (int index = 1; index <= 5; ++index) {
        const std::string suffix = std::to_string(index);
        const std::vector<std::pair<std::string, std::string>> jump_params = {
            { "BPJEP_" + suffix, "Epoch of orbital jump " + suffix + " (MJD)" },
            { "BPJPH_" + suffix, "Orbital phase jump " + suffix + " (days)" },
            { "BPJA1_" + suffix, "Projected semi-major axis jump " + suffix + " (lt-s)" },
            { "BPJEC_" + suffix, "Eccentricity jump " + suffix },
            { "BPJOM_" + suffix, "Longitude-of-periastron jump " + suffix + " (rad)" },
            { "BPJPB_" + suffix, "Orbital period jump " + suffix + " (days)" },
        };
        for (const auto& [jp_name, jp_desc] : jump_params) {
            ParameterDescriptor d;
            d.name = jp_name;
            d.units = jp_name.find("EP") != std::string::npos ? "MJD" : "";
            d.description = jp_desc;
            d.apply = [jp_name](TimingModel& model, const ParsedParLine& line) {
                ParameterValue value;
                value.name = jp_name;
                value.value = parse_number_strict(line.value_text, jp_name + " value");
                value.is_set = true;
                value.is_fitted = line.fit_flag > 0;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(d));
        }
    }
    // MSS extra secular parameters.
    registry.add(
        make_binary_numeric("A2DOT",
                            { "X2DOT" },
                            "lt-s/yr^2",
                            "Second derivative of the projected semi-major axis (MSS)",
                            "Wex 1998 formalism"));
    // T2 / DDT post-Keplerian extras (T2model.C getPostKeplerian).
    registry.add(make_binary_numeric("PB2DOT",
                                     {},
                                     "s^-1",
                                     "Second derivative of the orbital period",
                                     "Damour & Deruelle 1986"));
    registry.add(make_binary_numeric("XOMDOT",
                                     {},
                                     "deg/yr",
                                     "Excess periastron advance rate (T2/GR alternative)",
                                     "Kopeikin 1996, ApJ 467, L93"));
    registry.add(make_binary_numeric("AFAC",
                                     {},
                                     "",
                                     "Aberration factor scaling the aligned a0 term",
                                     "Kopeikin 1995, ApJ 439, L5"));
    registry.add(make_binary_numeric("A0",
                                     {},
                                     "s",
                                     "Aberration delay coefficient a0",
                                     "Kopeikin 1995, ApJ 439, L5"));
    registry.add(make_binary_numeric("B0",
                                     {},
                                     "s",
                                     "Aberration delay coefficient b0",
                                     "Kopeikin 1995, ApJ 439, L5"));
    {
        // D_AOP: either a numeric AOP distance (kpc) or the keyword PBDOT
        // linking the distance to PBDOT/PMRA/PMDEC (readParfile.C:1071,
        // tempo2Util.C getParameterValue).
        ParameterDescriptor d;
        d.name = "D_AOP";
        d.units = "kpc";
        d.description = "Annual-orbital-parallax distance (kpc) or 'PBDOT' link";
        d.reference = "Kopeikin 1995, ApJ 439, L5";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "D_AOP";
            value.text = normalize_param_name(line.value_text);
            if (value.text == "PBDOT") {
                value.value = 0;
            } else {
                value.value = parse_number_strict(line.value_text, "D_AOP value");
            }
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    registry.add(
        make_binary_numeric("OM2DOT",
                            {},
                            "deg/yr^2",
                            "Second derivative of the longitude of periastron (MSS)",
                            "Wex 1998 formalism"));
    registry.add(make_binary_numeric(
        "E2DOT",
        {},
        "",
        "Second derivative of the eccentricity (MSS; scaled 1e-20 at read)",
        "Wex 1998 formalism"));
    registry.add(make_binary_numeric("ORBPX",
                                     {},
                                     "mas",
                                     "Orbital parallax (MSS; scaled 1/3.086e21 at read)",
                                     "Kopeikin 1995, ApJ 439, L5"));

    // Orbital frequency polynomial FB0..FB19 (TEMPO2 param_fb.aSize = 20);
    // FB is an alias for FB0.
    for (int index = 0; index < 20; ++index) {
        std::string name = "FB" + std::to_string(index);
        std::vector<std::string> aliases;
        if (index == 0) {
            aliases.push_back("FB");
        }
        registry.add(make_binary_numeric(
            name,
            std::move(aliases),
            index == 0 ? "Hz" : "Hz/s^" + std::to_string(index),
            index == 0 ? "Orbital frequency (alternative to PB)"
                       : "Orbital frequency derivative of order " + std::to_string(index),
            "Lange et al. 2001, MNRAS 326, 274"));
    }

    // Multi-companion T2 parameters: PB_2..PB_4, T0_n, A1_n, ECC_n (alias
    // E_n), OM_n, PBDOT_n, XDOT_n (= A1DOT_n), X2DOT_n (= A2DOT_n) —
    // readParfile.C companion-indexed array entries (MAX_COMPANIONS = 4).
    for (int index = 2; index <= 4; ++index) {
        const std::string suffix = "_" + std::to_string(index);
        registry.add(
            make_binary_numeric("PB" + suffix,
                                {},
                                "days",
                                "Orbital period of companion " + std::to_string(index),
                                "Blandford & Teukolsky 1976"));
        registry.add(make_binary_numeric("T0" + suffix,
                                         {},
                                         "MJD",
                                         "Epoch of periastron of companion "
                                             + std::to_string(index),
                                         "Blandford & Teukolsky 1976"));
        registry.add(make_binary_numeric("A1" + suffix,
                                         {},
                                         "lt-s",
                                         "Projected semi-major axis of companion "
                                             + std::to_string(index),
                                         "Blandford & Teukolsky 1976"));
        registry.add(
            make_binary_numeric("ECC" + suffix,
                                { "E" + suffix },
                                "",
                                "Eccentricity of companion " + std::to_string(index),
                                "Damour & Deruelle 1986"));
        registry.add(make_binary_numeric("OM" + suffix,
                                         {},
                                         "deg",
                                         "Longitude of periastron of companion "
                                             + std::to_string(index),
                                         "Blandford & Teukolsky 1976"));
        registry.add(make_binary_numeric("PBDOT" + suffix,
                                         {},
                                         "",
                                         "Orbital period derivative of companion "
                                             + std::to_string(index),
                                         "Damour & Deruelle 1986",
                                         /*legacy_rate_scale=*/false));
        registry.add(make_binary_numeric(
            "XDOT" + suffix,
            { "A1DOT" + suffix },
            "",
            "Projected semi-major axis derivative of companion " + std::to_string(index),
            "Damour & Deruelle 1986"));
        registry.add(make_binary_numeric("X2DOT" + suffix,
                                         { "A2DOT" + suffix },
                                         "",
                                         "Second derivative of A1 of companion "
                                             + std::to_string(index),
                                         "Wex 1998 formalism"));
    }
}

} // namespace phametron
