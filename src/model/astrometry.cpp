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

double parse_hms_turn(const std::string& text)
{
    // TEMPO2 hms_turn: ':' replaced by spaces, then "hh mm ss.ss" parsed.
    std::string cleaned = text;
    for (char& c : cleaned) {
        if (c == ':') {
            c = ' ';
        }
    }
    double hours = 0, minutes = 0, seconds = 0;
    const int count =
        std::sscanf(cleaned.c_str(), "%lf %lf %lf", &hours, &minutes, &seconds);
    if (count <= 0 || count > 3) {
        PHAMETRON_THROW(InvalidArgument, "cannot parse RA string '{}'", text);
    }
    double turn = hours / 24.0;
    if (count > 1)
        turn += minutes / 1440.0;
    if (count > 2)
        turn += seconds / 86400.0;
    return turn;
}

double parse_dms_turn(const std::string& text)
{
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
    const int count =
        std::sscanf(cleaned.c_str(), "%lf %lf %lf", &degrees, &minutes, &seconds);
    if (count <= 0 || count > 3) {
        PHAMETRON_THROW(InvalidArgument, "cannot parse DEC string '{}'", text);
    }
    double turn = degrees / 360.0;
    if (count > 1)
        turn += minutes / 21600.0;
    if (count > 2)
        turn += seconds / 1296000.0;
    if (turn >= 1.0)
        turn -= 1.0;
    return turn * sign;
}

namespace {

/// Model parameter accessors used by the ported routines.
long_double numeric_param(const TimingModel& model, const char* canonical_name)
{
    const ParameterValue* value = model.find_parameter(canonical_name);
    return (value != nullptr && value->is_set) ? value->value : 0.0L;
}

} // namespace

PulsarSkyState compute_sky_state(const TimingModel& model)
{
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

    const double pmra = static_cast<double>(numeric_param(model, "PMRA"));
    const double pmdec = static_cast<double>(numeric_param(model, "PMDEC"));
    const double convert_pm = 1.0 / 1000.0 / 60.0 / 60.0 * M_PI / 180.0 * 100.0;
    sky.velocity[0] = convert_pm * (-pmra / std::cos(delta) * sa * cd - pmdec * ca * sd);
    sky.velocity[1] = convert_pm * (pmra / std::cos(delta) * ca * cd - pmdec * sa * sd);
    sky.velocity[2] = convert_pm * (pmdec * cd);

    const double pmra2 = static_cast<double>(numeric_param(model, "PMRA2"));
    const double pmdec2 = static_cast<double>(numeric_param(model, "PMDEC2"));
    const double convert_acc = 1.0 / 1000.0 / 60.0 / 60.0 * M_PI / 180.0 * 100.0 * 100.0;
    sky.acceleration[0] =
        convert_acc * (-pmra2 / std::cos(delta) * sa * cd - pmdec2 * ca * sd);
    sky.acceleration[1] =
        convert_acc * (pmra2 / std::cos(delta) * ca * cd - pmdec2 * sa * sd);
    sky.acceleration[2] = convert_acc * (pmdec2 * cd);

    return sky;
}

AstrometricDelays compute_astrometric_delays(const PulsarSkyState& sky_state,
                                             const EphemerisState& earth_ssb,
                                             const EphemerisState& sun_ssb,
                                             long_double parallax_mas,
                                             MJD sat_days,
                                             MJD posepoch_days,
                                             double tt_correction_seconds,
                                             const double* observatory_earth,
                                             double pmrv,
                                             bool observatory_to_ssb)
{
    // Port of calculate_bclt.C (delayCorr==1 branch), with:
    //   rca = earth_ssb + observatory_earth (STL_FBAT: observatory_earth is
    //        already observatory->SSB, so rca = observatory_earth);
    //   tdis1/tdis2 = 0 (dispersion chain arrives with the DM work);
    //   planetShapiro = 0 (TEMPO2 default): Sun term only.
    constexpr double kPxConvert = 1.74532925199432958E-2 / 3600.0e3; // mas -> rad
    constexpr double kAuLightSeconds = 499.00478364;                 // TEMPO2 AULTSC
    constexpr double kGmSunC3 = 4.925490947e-6;                      // TEMPO2 GM_C3

    const double zero_site[3] = { 0.0, 0.0, 0.0 };
    const double* site = observatory_earth != nullptr ? observatory_earth : zero_site;

    // Vector from SSB to observatory (light seconds).
    double rca[3];
    for (int j = 0; j < 3; ++j) {
        rca[j] = observatory_to_ssb ? site[j] : earth_ssb.state[j] + site[j];
    }

    // Radial velocity contribution (calculate_bclt.C:115-117):
    //   pmrvrad = PMRV * (2 pi / 360) / 36000
    const double pmrvrad = (pmrv != 0.0) ? pmrv * (2.0 * M_PI / 360.0) / 36000.0 : 0.0;

    double dt_SSB = 0.0;
    double dt_SSB_old = 0.0;
    int loop = 0;

    AstrometricDelays out;
    do {
        dt_SSB_old = dt_SSB;

        const double rcos1 = sky_state.position[0] * rca[0]
                             + sky_state.position[1] * rca[1]
                             + sky_state.position[2] * rca[2];
        const double rr = rca[0] * rca[0] + rca[1] * rca[1] + rca[2] * rca[2];
        // TEMPO2: delt = (sat - POSEPOCH + (corrTT + TT_TB + dt_SSB)/SECDAY)/36525
        const double delt =
            static_cast<double>((sat_days.days - posepoch_days.days
                                 + (tt_correction_seconds + dt_SSB) / 86400.0)
                                / 36525.0);

        const double pmtrans_rcos2 = sky_state.velocity[0] * rca[0]
                                     + sky_state.velocity[1] * rca[1]
                                     + sky_state.velocity[2] * rca[2];
        const double pmtrans = std::sqrt(sky_state.velocity[0] * sky_state.velocity[0]
                                         + sky_state.velocity[1] * sky_state.velocity[1]
                                         + sky_state.velocity[2] * sky_state.velocity[2]);
        const double dt_pm = delt * pmtrans_rcos2;
        const double dt_pmtt = -0.5 * pmtrans * pmtrans * delt * delt * rcos1;

        const double acctrans_rcos2 = sky_state.acceleration[0] * rca[0]
                                      + sky_state.acceleration[1] * rca[1]
                                      + sky_state.acceleration[2] * rca[2];
        const double dt_acctrans = 0.5 * delt * delt * acctrans_rcos2;

        const double dt_px = -0.5 * static_cast<double>(parallax_mas) * kPxConvert
                             * (rr - rcos1 * rcos1) / kAuLightSeconds;
        const double dt_pmtr = -delt * delt * pmrvrad * pmtrans_rcos2;

        out.roemer_seconds = rcos1 + dt_pm + dt_pmtt + dt_px + dt_pmtr + dt_acctrans;

        // Shapiro delay, Sun only — port of shapiro_delay.C (planetShapiro=0).
        // psrPos = PM-propagated position unit vector at the observation epoch.
        for (int k = 0; k < 3; ++k) {
            out.psr_position[k] = sky_state.position[k] + delt * sky_state.velocity[k];
        }
        const double pospos = std::sqrt(out.psr_position[0] * out.psr_position[0]
                                        + out.psr_position[1] * out.psr_position[1]
                                        + out.psr_position[2] * out.psr_position[2]);
        for (int k = 0; k < 3; ++k) {
            out.psr_position[k] /= pospos;
        }

        // rsa = vector from the Sun to the observatory (light seconds).
        // STL_FBAT: observatory_earth is already SSB-referenced, so the
        // Earth position is not added (shapiro_delay.C:70-74).
        double rsa[3];
        for (int j = 0; j < 3; ++j) {
            rsa[j] = observatory_to_ssb
                         ? (-sun_ssb.state[j] + site[j])
                         : (-sun_ssb.state[j] + earth_ssb.state[j] + site[j]);
        }
        const double r = std::sqrt(rsa[0] * rsa[0] + rsa[1] * rsa[1] + rsa[2] * rsa[2]);
        const double ctheta = (out.psr_position[0] * rsa[0] + out.psr_position[1] * rsa[1]
                               + out.psr_position[2] * rsa[2])
                              / r;
        out.shapiro_sun_seconds =
            -2.0 * kGmSunC3 * std::log(r / kAuLightSeconds * (1.0 + ctheta));

        // TEMPO2: dt_SSB = roemer - (tdis1+tdis2) - (shapiroSun +
        // planetShapiro*shapiroJupiter)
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

// Ecliptic -> equatorial conversion (see the descriptor block below for the
// rationale). Obliquity 84381.4059 arcsec; arcsec2rad = pi/648000 exactly as
// in tempo2Util.C's equ2ecl/ecl2equ.
void convert_and_store_position(TimingModel& model,
                                long_double elong_deg,
                                long_double elat_deg,
                                bool fitted)
{
    constexpr long_double kArcsecToRad = M_PI / 648000.0L;
    constexpr long_double kObliquityArcsec = 84381.4059L;
    const long_double ce = std::cos(kObliquityArcsec * kArcsecToRad);
    const long_double se = std::sin(kObliquityArcsec * kArcsecToRad);
    const long_double lam = elong_deg * M_PI / 180.0L;
    const long_double beta = elat_deg * M_PI / 180.0L;

    // Direction in the ecliptic frame, rotated into equatorial (ecl2equ:
    // y_eq = ce*y - se*z, z_eq = se*y + ce*z, x unchanged).
    const long_double x = std::cos(beta) * std::cos(lam);
    const long_double y = std::cos(beta) * std::sin(lam);
    const long_double z = std::sin(beta);
    const long_double x_eq = x;
    const long_double y_eq = ce * y - se * z;
    const long_double z_eq = se * y + ce * z;

    ParameterValue raj;
    raj.name = "RAJ";
    raj.value = std::atan2(y_eq, x_eq);
    raj.is_set = true;
    raj.is_fitted = fitted;
    model.set_parameter(std::move(raj));
    ParameterValue decj;
    decj.name = "DECJ";
    decj.value = std::asin(z_eq);
    decj.is_set = true;
    decj.is_fitted = fitted;
    model.set_parameter(std::move(decj));
}

void convert_and_store_pm(TimingModel& model,
                          long_double pmelong,
                          long_double pmelat,
                          bool fitted)
{
    constexpr long_double kArcsecToRad = M_PI / 648000.0L;
    constexpr long_double kObliquityArcsec = 84381.4059L;
    const long_double ce = std::cos(kObliquityArcsec * kArcsecToRad);
    const long_double se = std::sin(kObliquityArcsec * kArcsecToRad);
    const ParameterValue* raj = model.find_parameter("RAJ");
    const ParameterValue* decj = model.find_parameter("DECJ");
    const ParameterValue* elong = model.find_parameter("ELONG");
    const ParameterValue* elat = model.find_parameter("ELAT");
    if (raj == nullptr || !raj->is_set || decj == nullptr || !decj->is_set
        || elong == nullptr || !elong->is_set || elat == nullptr || !elat->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "PMELONG/PMELAT require ELONG/ELAT (position first)");
    }
    const long_double lam = elong->value * M_PI / 180.0L;
    const long_double beta = elat->value * M_PI / 180.0L;

    // Angular-velocity vector in the ecliptic frame (mas/yr carried through):
    // v = mu_lambda * lambda_hat + mu_beta * beta_hat.
    const long_double vx =
        -pmelong * std::sin(lam) - pmelat * std::cos(lam) * std::sin(beta);
    const long_double vy =
        pmelong * std::cos(lam) - pmelat * std::sin(lam) * std::sin(beta);
    const long_double vz = pmelat * std::cos(beta);
    // ecl2equ rotation.
    const long_double vx_eq = vx;
    const long_double vy_eq = ce * vy - se * vz;
    const long_double vz_eq = se * vy + ce * vz;

    // Project onto the equatorial RA/DEC directions.
    const long_double ra_rad = raj->value;
    const long_double dec_rad = decj->value;
    const long_double ra_dot = vx_eq * -std::sin(ra_rad) + vy_eq * std::cos(ra_rad);
    const long_double dec_dot = vx_eq * -std::sin(dec_rad) * std::cos(ra_rad)
                                + vy_eq * -std::sin(dec_rad) * std::sin(ra_rad)
                                + vz_eq * std::cos(dec_rad);

    ParameterValue pmra;
    pmra.name = "PMRA";
    // TEMPO2 PMRA is mu_alpha* = cos(dec) * d(alpha)/dt: the projection of
    // the angular-velocity vector on e_alpha is already mu_alpha* (the
    // vectorPulsar formula divides PMRA by cos(dec) when rebuilding v).
    pmra.value = ra_dot;
    pmra.is_set = true;
    pmra.is_fitted = fitted;
    model.set_parameter(std::move(pmra));
    ParameterValue pmdec;
    pmdec.name = "PMDEC";
    pmdec.value = dec_dot;
    pmdec.is_set = true;
    pmdec.is_fitted = fitted;
    model.set_parameter(std::move(pmdec));
}

void convert_and_store_pm2(TimingModel& model,
                           long_double pmelong2,
                           long_double pmelat2,
                           bool fitted)
{
    // Second-order ecliptic proper motion (PMLAMBDA2/PMELONG2/PMBETA2/
    // PMELAT2): the reference stores the raw values in param_pmra2/
    // param_pmdec2 with eclCoord=1; rotate the ecliptic angular-acceleration
    // vector into the equatorial frame and project onto RA/DEC exactly as
    // the first-order pair does.
    constexpr long_double kArcsecToRad = M_PI / 648000.0L;
    constexpr long_double kObliquityArcsec = 84381.4059L;
    const long_double ce = std::cos(kObliquityArcsec * kArcsecToRad);
    const long_double se = std::sin(kObliquityArcsec * kArcsecToRad);
    const ParameterValue* raj = model.find_parameter("RAJ");
    const ParameterValue* decj = model.find_parameter("DECJ");
    const ParameterValue* elong = model.find_parameter("ELONG");
    const ParameterValue* elat = model.find_parameter("ELAT");
    if (raj == nullptr || !raj->is_set || decj == nullptr || !decj->is_set
        || elong == nullptr || !elong->is_set || elat == nullptr || !elat->is_set) {
        PHAMETRON_THROW(ParFileError,
                        "PMELONG2/PMELAT2 require ELONG/ELAT (position first)");
    }
    const long_double lam = elong->value * M_PI / 180.0L;
    const long_double beta = elat->value * M_PI / 180.0L;
    const long_double vx =
        -pmelong2 * std::sin(lam) - pmelat2 * std::cos(lam) * std::sin(beta);
    const long_double vy =
        pmelong2 * std::cos(lam) - pmelat2 * std::sin(lam) * std::sin(beta);
    const long_double vz = pmelat2 * std::cos(beta);
    const long_double vx_eq = vx;
    const long_double vy_eq = ce * vy - se * vz;
    const long_double vz_eq = se * vy + ce * vz;
    const long_double ra_rad = raj->value;
    const long_double dec_rad = decj->value;
    const long_double ra_dot = vx_eq * -std::sin(ra_rad) + vy_eq * std::cos(ra_rad);
    const long_double dec_dot = vx_eq * -std::sin(dec_rad) * std::cos(ra_rad)
                                + vy_eq * -std::sin(dec_rad) * std::sin(ra_rad)
                                + vz_eq * std::cos(dec_rad);
    ParameterValue pmra;
    pmra.name = "PMRA2";
    pmra.value = ra_dot;
    pmra.is_set = true;
    pmra.is_fitted = fitted;
    model.set_parameter(std::move(pmra));
    ParameterValue pmdec;
    pmdec.name = "PMDEC2";
    pmdec.value = dec_dot;
    pmdec.is_set = true;
    pmdec.is_fitted = fitted;
    model.set_parameter(std::move(pmdec));
}

std::string canonical_ecliptic_name(const std::string& name)
{
    if (name == "LAMBDA") {
        return "ELONG";
    }
    if (name == "BETA") {
        return "ELAT";
    }
    if (name == "PMLAMBDA") {
        return "PMELONG";
    }
    if (name == "PMBETA") {
        return "PMELAT";
    }
    if (name == "PMLAMBDA2") {
        return "PMELONG2";
    }
    if (name == "PMBETA2") {
        return "PMELAT2";
    }
    return name;
}

void apply_ecliptic_pair(TimingModel& model, const ParsedParLine& line)
{
    const std::string name = canonical_ecliptic_name(normalize_param_name(line.name));
    if (!model.config().ecl_coord) {
        // First ecliptic line: reject pre-existing equatorial values
        // (TEMPO2 readParfile "Cannot mix ecliptic and equatorial coordinates").
        for (const char* rival : { "RAJ", "DECJ", "PMRA", "PMDEC" }) {
            const ParameterValue* rival_value = model.find_parameter(rival);
            if (rival_value != nullptr && rival_value->is_set) {
                PHAMETRON_THROW(ParFileError,
                                "cannot mix ecliptic and equatorial coordinates");
            }
        }
        model.config().ecl_coord = true;
    }
    ParameterValue raw;
    raw.name = name;
    raw.value = parse_number_strict(line.value_text, name + " value");
    raw.is_set = true;
    raw.is_fitted = line.fit_flag > 0;
    raw.fit_flag = line.fit_flag;
    raw.hide_from_output = true;
    model.set_parameter(std::move(raw));

    // Convert as soon as both members of a pair are present (any line order).
    const ParameterValue* elong = model.find_parameter("ELONG");
    const ParameterValue* elat = model.find_parameter("ELAT");
    if (elong != nullptr && elong->is_set && elat != nullptr && elat->is_set) {
        convert_and_store_position(model,
                                   elong->value,
                                   elat->value,
                                   elong->is_fitted || elat->is_fitted);
    }
    const ParameterValue* melong = model.find_parameter("PMELONG");
    const ParameterValue* melat = model.find_parameter("PMELAT");
    if (melong != nullptr && melong->is_set && melat != nullptr && melat->is_set) {
        convert_and_store_pm(model,
                             melong->value,
                             melat->value,
                             melong->is_fitted || melat->is_fitted);
    }
    const ParameterValue* melong2 = model.find_parameter("PMELONG2");
    const ParameterValue* melat2 = model.find_parameter("PMELAT2");
    if (melong2 != nullptr && melong2->is_set && melat2 != nullptr && melat2->is_set) {
        convert_and_store_pm2(model,
                              melong2->value,
                              melat2->value,
                              melong2->is_fitted || melat2->is_fitted);
    }
}

void register_astrometry_descriptors(ParameterRegistry& registry)
{
    // RAJ/DECJ: parse h:m:s / d:m:s into radians at read time (TEMPO2
    // readValue: turn_deg(hms_turn(...))*pi/180). Replaces the M1 verbatim
    // storage now that the physics uses the values.
    {
        ParameterDescriptor d;
        d.name = "RAJ";
        d.aliases = { "RA" };
        d.units = "rad";
        d.description = "Pulsar right ascension, J2000, parsed from h:m:s";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            if (model.config().ecl_coord) {
                PHAMETRON_THROW(ParFileError,
                                "cannot mix ecliptic and equatorial coordinates");
            }
            ParameterValue value;
            value.name = "RAJ";
            // turn_deg(hms_turn(...)) * pi / 180: hms_turn returns a TURN
            // (fraction of 24h), turn_deg multiplies by 360 to get degrees.
            value.value = parse_hms_turn(line.value_text) * 360.0 * M_PI / 180.0;
            value.text = line.value_text; // keep original for .par output
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "DECJ";
        d.aliases = { "DEC" };
        d.units = "rad";
        d.description = "Pulsar declination, J2000, parsed from d:m:s";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "DECJ";
            // turn_deg(dms_turn(...)) * pi / 180 (same turn -> degree step).
            value.value = parse_dms_turn(line.value_text) * 360.0 * M_PI / 180.0;
            value.text = line.value_text;
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // PMRA/PMDEC in mas/yr, PMRA2/PMDEC2 in mas/yr^2, PX in mas — plain
    // numeric parameters consumed by compute_sky_state / compute_astrometric_delays.
    for (const char* pm_name : { "PMRA", "PMDEC", "PMRA2", "PMDEC2", "PX" }) {
        ParameterDescriptor d;
        d.name = pm_name;
        d.apply = [pm_name](TimingModel& model, const ParsedParLine& line) {
            if (model.config().ecl_coord) {
                PHAMETRON_THROW(ParFileError,
                                "cannot mix ecliptic and equatorial coordinates");
            }
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, value.name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        d.units = std::string(pm_name).rfind("PM", 0) == 0
                      ? (std::string(pm_name).back() == '2' ? "mas/yr^2" : "mas/yr")
                      : "mas";
        d.description = std::string(pm_name) == "PX"
                            ? "Annual parallax"
                            : "Proper motion component (" + std::string(pm_name) + ")";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, value.name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // PMRV (readParfile.C:564): radial velocity — consumed by the
        // astrometric delay (dt_pmtr) and fit by t2FitFunc_stdPosition's
        // param_pmrv branch.
        ParameterDescriptor d;
        d.name = "PMRV";
        d.units = "mas/yr";
        d.description = "Radial velocity (consumed by the astrometric delay)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = normalize_param_name(line.name);
            value.value = parse_number_strict(line.value_text, value.name + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // Ecliptic coordinates (readParfile.C ELONG/ELAT/PMELONG/PMELAT, aliases
    // LAMBDA/BETA/PMLAMBDA/PMBETA). TEMPO2 stores them verbatim into
    // RAJ/DECJ/PMRA/PMDEC and rotates every solar-system vector by equ2ecl —
    // a rigid rotation, geometrically identical to converting the pulsar
    // direction into true equatorial values, which is what we do here so the
    // downstream chain stays equatorial. Obliquity ECLIPTIC_OBLIQUITY_VAL =
    // 84381.4059 arcsec (tempo2Util.C arcsec2rad = pi/648000).
    {
        ParameterDescriptor d;
        d.name = "ELONG";
        d.aliases = { "LAMBDA" };
        d.units = "deg";
        d.description = "Ecliptic longitude (converted to RAJ at read time)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "ELAT";
        d.aliases = { "BETA" };
        d.units = "deg";
        d.description = "Ecliptic latitude (converted to DECJ at read time)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PMELONG";
        d.aliases = { "PMLAMBDA" };
        d.units = "mas/yr";
        d.description = "Ecliptic proper motion in longitude (converted to PMRA)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PMELAT";
        d.aliases = { "PMBETA" };
        d.units = "mas/yr";
        d.description = "Ecliptic proper motion in latitude (converted to PMDEC)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PMELONG2";
        d.aliases = { "PMLAMBDA2" };
        d.units = "mas/yr^2";
        d.description =
            "Ecliptic second-order proper motion in longitude (converted to PMRA2)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "PMELAT2";
        d.aliases = { "PMBETA2" };
        d.units = "mas/yr^2";
        d.description =
            "Ecliptic second-order proper motion in latitude (converted to PMDEC2)";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = &apply_ecliptic_pair;
        registry.add(std::move(d));
    }
    {
        // readParfile.C:865 — Shklovskii distance (kpc), consumed by the
        // secularMotion port (stage_shklovskii) and fit like a position
        // parameter (t2FitFunc_stdPosition's param_dshk case). The value may
        // also be the link keyword PX (readParfile.C:2790-2799: DSHK PX →
        // linkTo param_px; resolve_parameter_links derives 1/PX).
        ParameterDescriptor d;
        d.name = "DSHK";
        d.units = "kpc";
        d.description = "Shklovskii correction distance (kpc) or 'PX' link";
        d.reference = "Edwards et al. 2006, Section 2.2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "DSHK";
            if (normalize_param_name(line.value_text) == "PX") {
                value.text = "PX"; // link to PX — resolved by resolve_parameter_links
                value.value = 0;
            } else {
                value.value = parse_number_strict(line.value_text, "DSHK value");
            }
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        ParameterDescriptor d;
        d.name = "POSEPOCH";
        d.units = "MJD";
        d.description = "Epoch of the position (defaults to PEPOCH when unset)";
        d.reference = "Hobbs, Edwards & Manchester 2006, Section 2";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "POSEPOCH";
            value.value = parse_number_strict(line.value_text, "POSEPOCH value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    {
        // DMEPOCH (readValue into param_dmepoch): the DM/DM1..9 Taylor and
        // the DM_S1YR/DM_C1YR annual sinusoids reference this epoch. Sits
        // after POSEPOCH to mirror the reference's param enum order (the
        // unset case is materialised from PEPOCH in read_par_file, matching
        // readParfile.C:2486-2492's copyParam).
        ParameterDescriptor d;
        d.name = "DMEPOCH";
        d.units = "MJD";
        d.description = "Epoch of the DM series (defaults to PEPOCH when unset)";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "DMEPOCH";
            value.value = parse_number_strict(line.value_text, "DMEPOCH value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

} // namespace phametron
