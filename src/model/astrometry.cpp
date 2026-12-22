// Astrometry implementation — faithful ports of TEMPO2 routines:
//   hms_turn / dms_turn / turn_deg  (tempo2Util.C)
//   vectorPulsar                    (vectorPulsar.C)
//   calculate_bclt Roemer/Shapiro iteration (calculate_bclt.C + shapiro_delay.C)
// Every departure from the original is noted inline; no other liberties taken.

#include "phametron/model/astrometry.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace phametron {

double parse_hms_turn(const std::string& text) {
    // TEMPO2 hms_turn: ':' replaced by spaces, then "hh mm ss.ss" parsed.
    std::string cleaned = text;
    for (char& c : cleaned) {
        if (c == ':') {
            c = ' ';
        }
    }
    double hours = 0, minutes = 0, seconds = 0;
    const int count = std::sscanf(cleaned.c_str(), "%lf %lf %lf", &hours, &minutes, &seconds);
    if (count <= 0 || count > 3) {
        PHAMETRON_THROW(InvalidArgument, "cannot parse RA string '{}'", text);
    }
    double turn = hours / 24.0;
    if (count > 1) turn += minutes / 1440.0;
    if (count > 2) turn += seconds / 86400.0;
    return turn;
}

double parse_dms_turn(const std::string& text) {
    // TEMPO2 dms_turn: sign from a leading '-', ':' as separator.
    std::string cleaned = text;
    for (char& c : cleaned) {
        if (c == ':') {
            c = ' ';
        }
    }
    double sign = 1.0;
    const std::size_t dash = cleaned.find('-');
    if (dash != std::string::npos) {
        cleaned[dash] = ' ';
        sign = -1.0;
    }
    double degrees = 0, minutes = 0, seconds = 0;
    const int count = std::sscanf(cleaned.c_str(), "%lf %lf %lf", &degrees, &minutes, &seconds);
    if (count <= 0 || count > 3) {
        PHAMETRON_THROW(InvalidArgument, "cannot parse DEC string '{}'", text);
    }
    double turn = degrees / 360.0;
    if (count > 1) turn += minutes / 21600.0;
    if (count > 2) turn += seconds / 1296000.0;
    if (turn >= 1.0) turn -= 1.0;
    return turn * sign;
}

namespace {

/// Model parameter accessors used by the ported routines.
long_double numeric_param(const TimingModel& model, const char* canonical_name) {
    const ParameterValue* value = model.find_parameter(canonical_name);
    return (value != nullptr && value->is_set) ? value->value : 0.0L;
}

} // namespace

PulsarSkyState compute_sky_state(const TimingModel& model) {
    // TEMPO2 vectorPulsar.C: alpha/delta in radians; velPulsar/accPulsar in
    // radians per century from PM in mas/yr (mas/yr^2), with PMRA quoted as
    // PM/cos(dec). Unset parameters read as 0 — matching TEMPO2's val[]
    // initialization (unset != 0-valued, but every use multiplies through).
    const double alpha = static_cast<double>(numeric_param(model, "RAJ"));
    const double delta = static_cast<double>(numeric_param(model, "DECJ"));

    const double ca = std::cos(alpha);
    const double sa = std::sin(alpha);
    const double cd = std::cos(delta);
    const double sd = std::sin(delta);

    PulsarSkyState sky;
    sky.position[0] = ca * cd;
    sky.position[1] = sa * cd;
    sky.position[2] = sd;

    const double pmra  = static_cast<double>(numeric_param(model, "PMRA"));
    const double pmdec = static_cast<double>(numeric_param(model, "PMDEC"));
    const double convert_pm = 1.0 / 1000.0 / 60.0 / 60.0 * M_PI / 180.0 * 100.0;
    sky.velocity[0] = convert_pm * (-pmra / std::cos(delta) * sa * cd - pmdec * ca * sd);
    sky.velocity[1] = convert_pm * ( pmra / std::cos(delta) * ca * cd - pmdec * sa * sd);
    sky.velocity[2] = convert_pm * ( pmdec * cd);

    const double pmra2  = static_cast<double>(numeric_param(model, "PMRA2"));
    const double pmdec2 = static_cast<double>(numeric_param(model, "PMDEC2"));
    const double convert_acc = 1.0 / 1000.0 / 60.0 / 60.0 * M_PI / 180.0 * 100.0 * 100.0;
    sky.acceleration[0] = convert_acc * (-pmra2 / std::cos(delta) * sa * cd - pmdec2 * ca * sd);
    sky.acceleration[1] = convert_acc * ( pmra2 / std::cos(delta) * ca * cd - pmdec2 * sa * sd);
    sky.acceleration[2] = convert_acc * ( pmdec2 * cd);

    return sky;
}

AstrometricDelays compute_astrometric_delays(const PulsarSkyState& sky_state,
                                             const EphemerisState& earth_ssb,
                                             const EphemerisState& sun_ssb,
                                             long_double           parallax_mas,
                                             MJD                   sat_days,
                                             MJD                   posepoch_days,
                                             double                tt_correction_seconds) {
    // Port of calculate_bclt.C (delayCorr==1 branch), with:
    //   rca = earth_ssb + observatory_earth  (observatory_earth = 0 for M2a
    //        '@'/'coe' sites; the site-position term joins in M2b);
    //   tdis1/tdis2 = 0 (dispersion chain arrives with the DM work);
    //   planetShapiro = 0 (TEMPO2 default): Sun term only.
    constexpr double kPxConvert    = 1.74532925199432958E-2 / 3600.0e3; // mas -> rad
    constexpr double kAuLightSeconds = 499.00478364;                    // TEMPO2 AULTSC
    constexpr double kGmSunC3        = 4.925490947e-6;                  // TEMPO2 GM_C3

    // Vector from SSB to observatory (light seconds).
    double rca[3];
    for (int j = 0; j < 3; ++j) {
        rca[j] = earth_ssb.state[j]; // + observatory_earth[j] (M2b)
    }

    const double pmrvrad = 0.0; // TEMPO2 param_pmrv — not implemented yet (rare)

    double dt_SSB     = 0.0;
    double dt_SSB_old = 0.0;
    int    loop       = 0;

    AstrometricDelays out;
    do {
        dt_SSB_old = dt_SSB;

        const double rcos1 = sky_state.position[0] * rca[0] +
                             sky_state.position[1] * rca[1] +
                             sky_state.position[2] * rca[2];
        const double rr = rca[0] * rca[0] + rca[1] * rca[1] + rca[2] * rca[2];
        // TEMPO2: delt = (sat - POSEPOCH + (corrTT + TT_TB + dt_SSB)/SECDAY)/36525
        const double delt = static_cast<double>(
            (sat_days.days - posepoch_days.days +
             (tt_correction_seconds + dt_SSB) / 86400.0) / 36525.0);

        const double pmtrans_rcos2 = sky_state.velocity[0] * rca[0] +
                                     sky_state.velocity[1] * rca[1] +
                                     sky_state.velocity[2] * rca[2];
        const double pmtrans = std::sqrt(sky_state.velocity[0] * sky_state.velocity[0] +
                                         sky_state.velocity[1] * sky_state.velocity[1] +
                                         sky_state.velocity[2] * sky_state.velocity[2]);
        const double dt_pm       = delt * pmtrans_rcos2;
        const double dt_pmtt     = -0.5 * pmtrans * pmtrans * delt * delt * rcos1;

        const double acctrans_rcos2 = sky_state.acceleration[0] * rca[0] +
                                      sky_state.acceleration[1] * rca[1] +
                                      sky_state.acceleration[2] * rca[2];
        const double dt_acctrans = 0.5 * delt * delt * acctrans_rcos2;

        const double dt_px = -0.5 * static_cast<double>(parallax_mas) * kPxConvert *
                             (rr - rcos1 * rcos1) / kAuLightSeconds;
        const double dt_pmtr = -delt * delt * pmrvrad * pmtrans_rcos2;

        out.roemer_seconds = rcos1 + dt_pm + dt_pmtt + dt_px + dt_pmtr + dt_acctrans;

        // Shapiro delay, Sun only — port of shapiro_delay.C (planetShapiro=0).
        // psrPos = PM-propagated position unit vector at the observation epoch.
        for (int k = 0; k < 3; ++k) {
            out.psr_position[k] = sky_state.position[k] + delt * sky_state.velocity[k];
        }
        const double pospos = std::sqrt(out.psr_position[0] * out.psr_position[0] +
                                        out.psr_position[1] * out.psr_position[1] +
                                        out.psr_position[2] * out.psr_position[2]);
        for (int k = 0; k < 3; ++k) {
            out.psr_position[k] /= pospos;
        }

        // rsa = vector from the Sun to the observatory (light seconds).
        double rsa[3];
        for (int j = 0; j < 3; ++j) {
            rsa[j] = -sun_ssb.state[j] + earth_ssb.state[j]; // + observatory_earth (M2b)
        }
        const double r = std::sqrt(rsa[0] * rsa[0] + rsa[1] * rsa[1] + rsa[2] * rsa[2]);
        const double ctheta = (out.psr_position[0] * rsa[0] +
                               out.psr_position[1] * rsa[1] +
                               out.psr_position[2] * rsa[2]) / r;
        out.shapiro_sun_seconds = -2.0 * kGmSunC3 *
                                  std::log(r / kAuLightSeconds * (1.0 + ctheta));

        // TEMPO2: dt_SSB = roemer - (tdis1+tdis2) - (shapiroSun + planetShapiro*shapiroJupiter)
        dt_SSB = out.roemer_seconds - out.shapiro_sun_seconds;

        ++loop;
    } while (std::fabs(dt_SSB - dt_SSB_old) > 1.0e-10 && loop < 100);

    if (loop == 100) {
        PHAMETRON_LOG_WARN("pipeline",
                           "Shapiro/Roemer iteration hit the 100-iteration cap (SAT {})",
                           sat_days.days);
    }
    return out;
}

void register_astrometry_descriptors(ParameterRegistry& registry) {
    // RAJ/DECJ: parse h:m:s / d:m:s into radians at read time (TEMPO2
    // readValue: turn_deg(hms_turn(...))*pi/180). Replaces the M1 verbatim
    // storage now that the physics uses the values.
    {
        ParameterDescriptor d;
        d.name        = "RAJ";
        d.aliases     = {"RA"};
        d.units       = "rad";
        d.description = "Pulsar right ascension, J2000, parsed from h:m:s";
        d.reference   = "Edwards et al. 2006, Section 2.2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name    = "RAJ";
            value.value   = parse_hms_turn(line.value_text) * M_PI / 180.0;
            value.text    = line.value_text;      // keep original for .par output
            value.is_set    = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name        = "DECJ";
        d.aliases     = {"DEC"};
        d.units       = "rad";
        d.description = "Pulsar declination, J2000, parsed from d:m:s";
        d.reference   = "Edwards et al. 2006, Section 2.2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name    = "DECJ";
            value.value   = parse_dms_turn(line.value_text) * M_PI / 180.0;
            value.text    = line.value_text;
            value.is_set    = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // PMRA/PMDEC in mas/yr, PMRA2/PMDEC2 in mas/yr^2, PX in mas — plain
    // numeric parameters consumed by compute_sky_state / compute_astrometric_delays.
    for (const char* pm_name : {"PMRA", "PMDEC", "PMRA2", "PMDEC2", "PX"}) {
        ParameterDescriptor d;
        d.name        = pm_name;
        d.units       = std::string(pm_name).rfind("PM", 0) == 0
                            ? (std::string(pm_name).back() == '2' ? "mas/yr^2" : "mas/yr")
                            : "mas";
        d.description = std::string(pm_name) == "PX"
                            ? "Annual parallax"
                            : "Proper motion component (" + std::string(pm_name) + ")";
        d.reference   = "Edwards et al. 2006, Section 2.2";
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
        d.name        = "POSEPOCH";
        d.units       = "MJD";
        d.description = "Epoch of the position (defaults to PEPOCH when unset)";
        d.reference   = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply       = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name        = "POSEPOCH";
            value.value       = parse_number_strict(line.value_text, "POSEPOCH value");
            value.is_set      = true;
            value.is_fitted   = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

} // namespace phametron
