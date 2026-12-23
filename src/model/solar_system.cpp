// Solar system media effects — faithful ports of TEMPO2 dm_delays.C
// (spherical solar wind) and shapiro_delay.C (planet Shapiro delays).
// Constants and expression order match the originals (see units.hpp notes).

#include "phametron/model/solar_system.hpp"

#include <cmath>
#include <cstdio>

namespace phametron {

namespace {
// TEMPO2 constants (tempo2.h), verbatim.
constexpr double kAuDist          = 1.49598e11;       // AU_DIST, metres
constexpr double kSpeedOfLight    = 299792458.0;      // SPEED_LIGHT
constexpr double kDmConstSi       = 7.436e6;          // DM_CONST_SI
// GM_body/c^3 in seconds: Venus, Jupiter, Saturn, Uranus, Neptune.
constexpr double kGmPlanetC3[5] = {
    1.2061e-11,   // GMV_C3  (Venus)
    4.70255e-9,   // GMJ_C3  (Jupiter)
    1.40797e-9,   // GMS_C3  (Saturn)
    2.14539e-10,  // GMU_C3  (Uranus)
    2.54488e-10,  // GMN_C3  (Neptune)
};
constexpr double kAuLightSeconds = 499.00478364;      // AULTSC
} // namespace

SolarWindResult compute_solar_wind_delay(const SolarWindInput& input) {
    // TEMPO2 dm_delays.C: pos = psrPos (already propagated+normalized by the
    // shapiro step); rsa = observatory->Sun vector.
    double rsa[3];
    for (int j = 0; j < 3; ++j) {
        rsa[j] = -input.sun_ssb[j] + input.earth_ssb[j] + input.observatory_position[j];
    }
    const double r = std::sqrt(rsa[0] * rsa[0] + rsa[1] * rsa[1] + rsa[2] * rsa[2]);
    double ctheta = (input.psr_position[0] * rsa[0] +
                     input.psr_position[1] * rsa[1] +
                     input.psr_position[2] * rsa[2]) / r;
    // Clamp ctheta into acos' domain: near the solar-conjunction geometry the
    // dot product can land a few ulp outside [-1, 1] and NaN-poison the delay
    // (TEMPO2 does not clamp and got lucky with its rounding order — see
    // docs/DEVIATIONS.md #8).
    if (ctheta > 1.0)  ctheta = 1.0;
    if (ctheta < -1.0) ctheta = -1.0;

    // Line-of-sight velocity correction + Einstein frequency dilation.
    double voverc = input.psr_position[0] * input.earth_velocity[0] +
                    input.psr_position[1] * input.earth_velocity[1] +
                    input.psr_position[2] * input.earth_velocity[2];
    // TEMPO2 adds siteVel to earth velocity before this dot; siteVel is zero
    // for '@'/'coe' and arrives with real sites (M2b).
    double freqf = input.observing_frequency_hz * (1.0 - voverc);
    if (input.dilate_freq && freqf > 0 && input.einstein_rate != 0.0) {
        freqf /= input.einstein_rate;
    }

    SolarWindResult out;
    out.observing_frequency_hz = freqf;
    if (freqf <= 1.0) {
        // TEMPO2: freqf<=1 disables the interplanetary correction.
        out.delay_seconds = 0.0;
        out.spherical_factor = 0.0;
        return out;
    }

    out.spherical_factor = 1.0e6 * kAuDist * kAuDist / kSpeedOfLight / kDmConstSi *
                           std::acos(ctheta) / r /
                           std::sqrt(1.0 - ctheta * ctheta) / freqf / freqf;
    out.delay_seconds = input.ne_sw * out.spherical_factor;
    return out;
}

double compute_planet_shapiro_delay(const double* psr_position,
                                    const double* const planet_earth[5],
                                    const double* observatory_position) {
    // TEMPO2 shapiro_delay.C planet loop: rsa = -planet_earth + observatory.
    double total = 0.0;
    for (int p = 0; p < 5; ++p) {
        double rsa[3];
        for (int j = 0; j < 3; ++j) {
            rsa[j] = -planet_earth[p][j] + observatory_position[j];
        }
        const double r = std::sqrt(rsa[0] * rsa[0] + rsa[1] * rsa[1] + rsa[2] * rsa[2]);
        const double ctheta = (psr_position[0] * rsa[0] +
                               psr_position[1] * rsa[1] +
                               psr_position[2] * rsa[2]) / r;
        const double delay = -2.0 * kGmPlanetC3[p] *
                             std::log(r / kAuLightSeconds * (1.0 + ctheta));
        total += delay;
    }
    return total;
}

} // namespace phametron
