// Gravitational-wave phase terms — see gw.hpp. The response-matrix
// arithmetic is the reference's (formResiduals.C): the polarisation tensor
// entries are computed through long-double trig and stored as double (as
// in the original declarations), the contraction with the pulsar unit
// vector n is double arithmetic assigned to long_double, and the
// finite-distance numerator is divided by 2(1 - cosTheta) with the
// reference's exact-zero guard.
//
// Faithfulness notes:
//   * the reference prints a per-TOA debug line in the single-amplitude
//     GWM block; not emitted here;
//   * the reference's GWM single-amplitude block prefers RAJ/DECJ element
//     1 when set (the "GW position slot"); phametron has one position per
//     pulsar and uses element 0;
//   * GWECC is not ported and errors loudly (needs GWsim.C's eccRes).

#include "phametron/model/gw.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/timing_model.hpp"

#include <cctype>
#include <cmath>
#include <string>
#include <vector>

namespace phametron {

namespace {

constexpr double kSpeedLight = 299792458.0; // m/s (units.C SPEED_LIGHT)
constexpr double kGM = 1.3271243999e20;     // m^3/s^2 (units.C GM)

/// The raw GW response matrix contraction for a source at (lambda, beta):
/// resp = n^T e^+ n, resc = n^T e^x n and cosTheta (the source-pulsar
/// angle cosine), with the reference's numeric types preserved.
struct GwRawResponse {
    long_double resp = 0;
    long_double resc = 0;
    double cosTheta = 0;
};

GwRawResponse gw_raw_response(const TimingModel& model, double lambda, double beta)
{
    const double lambda_p = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double beta_p = static_cast<double>(model.numeric_or("DECJ", 0.0L));

    // Pulsar vector
    const double n1 = cosl(lambda_p) * cosl(beta_p);
    const double n2 = sinl(lambda_p) * cosl(beta_p);
    const double n3 = sinl(beta_p);

    GwRawResponse out;
    out.cosTheta =
        cosl(beta) * cosl(beta_p) * cosl(lambda - lambda_p) + sinl(beta) * sinl(beta_p);

    // Gravitational-wave matrix — plus terms.
    const double e11p = pow(sinl(lambda), 2) - pow(cosl(lambda), 2) * pow(sinl(beta), 2);
    const double e21p = -sinl(lambda) * cosl(lambda) * (pow(sinl(beta), 2) + 1);
    const double e31p = cosl(lambda) * sinl(beta) * cosl(beta);

    const double e12p = -sinl(lambda) * cosl(lambda) * (pow(sinl(beta), 2) + 1);
    const double e22p = pow(cosl(lambda), 2) - pow(sinl(lambda), 2) * pow(sinl(beta), 2);
    const double e32p = sinl(lambda) * sinl(beta) * cosl(beta);

    const double e13p = cosl(lambda) * sinl(beta) * cosl(beta);
    const double e23p = sinl(lambda) * sinl(beta) * cosl(beta);
    const double e33p = -powl(cosl(beta), 2);

    out.resp = (n1 * (n1 * e11p + n2 * e12p + n3 * e13p)
                + n2 * (n1 * e21p + n2 * e22p + n3 * e23p)
                + n3 * (n1 * e31p + n2 * e32p + n3 * e33p));

    // Cross terms.
    const double e11c = sinl(2 * lambda) * sinl(beta);
    const double e21c = -cosl(2 * lambda) * sinl(beta);
    const double e31c = -sinl(lambda) * cosl(beta);

    const double e12c = -cosl(2 * lambda) * sinl(beta);
    const double e22c = -sinl(2 * lambda) * sinl(beta);
    const double e32c = cosl(lambda) * cosl(beta);

    const double e13c = -sinl(lambda) * cosl(beta);
    const double e23c = cosl(lambda) * cosl(beta);
    const double e33c = 0;

    out.resc = (n1 * (n1 * e11c + n2 * e12c + n3 * e13c)
                + n2 * (n1 * e21c + n2 * e22c + n3 * e23c)
                + n3 * (n1 * e31c + n2 * e32c + n3 * e33c));
    return out;
}

/// The finite-distance normalisation the GWM/GWCS/GWB blocks apply to the
/// raw response: 0 when (1 - cosTheta) is exactly zero, else
/// raw / (2 (1 - cosTheta)).
void gw_normalise(long_double& resp, long_double& resc, double cosTheta)
{
    if ((1 - cosTheta) == 0.0) {
        resp = 0.0;
        resc = 0.0;
    } else {
        resp = 1.0L / (2.0L * (1.0L - cosTheta)) * resp;
        resc = 1.0L / (2.0L * (1.0L - cosTheta)) * resc;
    }
}

/// The reference's `double` cos/sin-of-long-double mix for the polarisation
/// vector m and the projection l used by the single-amplitude GWM block.
struct GwmSingleAmpGeometry {
    long_double scale = 0;
    double cosTheta = 0;
};

GwmSingleAmpGeometry gwm_single_amp_geometry(const TimingModel& model, const GwState& gw)
{
    GwmSingleAmpGeometry out;
    const double lambda_p = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double beta_p = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    const double lambda = gw.gwm_raj;
    const double beta = gw.gwm_decj;

    double g1 = -cosl(lambda) * cosl(beta);
    double g2 = -sinl(lambda) * cosl(beta);
    double g3 = -sinl(beta);

    const double n1 = cosl(lambda_p) * cosl(beta_p);
    const double n2 = sinl(lambda_p) * cosl(beta_p);
    const double n3 = sinl(beta_p);
    const double cosTheta = -(cosl(beta) * cosl(beta_p) * cosl(lambda - lambda_p)
                              + sinl(beta) * sinl(beta_p));
    out.cosTheta = cosTheta;

    double d1 = 0, d2 = 0, d3 = 0;
    if (beta == 0.0) {
        d1 = 0.0;
        d2 = 0.0;
        d3 = 1.0;
    }
    if (beta > 0) {
        d1 = g1 * cosl(0.5 * M_PI - beta);
        d2 = g2 * cosl(0.5 * M_PI - beta);
        d3 = 1.0 + g3 * cos(0.5 * M_PI - beta);
        const double md = sqrt(d1 * d1 + d2 * d2 + d3 * d3);
        d1 = d1 / md;
        d2 = d2 / md;
        d3 = d3 / md;
    } else if (beta < 0) {
        d1 = g1 * cosl(-0.5 * M_PI - beta);
        d2 = g2 * cosl(-0.5 * M_PI - beta);
        d3 = -1.0 + g3 * cos(-0.5 * M_PI - beta);
        const double md = sqrt(d1 * d1 + d2 * d2 + d3 * d3);
        d1 = d1 / md;
        d2 = d2 / md;
        d3 = d3 / md;
    }

    double a1 = (d2 * g3 - d3 * g2);
    double a2 = (d3 * g1 - d1 * g3);
    double a3 = (d1 * g2 - d2 * g1);
    const double ma = sqrt(a1 * a1 + a2 * a2 + a3 * a3);
    a1 = a1 / ma;
    a2 = a2 / ma;
    a3 = a3 / ma;

    const double m1 = d1 * cosl(gw.gwm_phi) + a1 * sinl(gw.gwm_phi);
    const double m2 = d2 * cosl(gw.gwm_phi) + a2 * sinl(gw.gwm_phi);
    const double m3 = d3 * cosl(gw.gwm_phi) + a3 * sinl(gw.gwm_phi);

    double cos2Phi = 0;
    if (cosTheta != 1.0 && cosTheta != -1.0) {
        g1 = g1 * cosTheta;
        g2 = g2 * cosTheta;
        g3 = g3 * cosTheta;
        const double l1 = n1 - g1;
        const double l2 = n2 - g2;
        const double l3 = n3 - g3;
        const double cosPhi =
            (l1 * m1 + l2 * m2 + l3 * m3) / sqrt(l1 * l1 + l2 * l2 + l3 * l3);
        cos2Phi = 2 * cosPhi * cosPhi - 1.0;
    } else {
        cos2Phi = 0;
    }
    out.scale = -0.5 * cos2Phi * (1 - cosTheta);
    return out;
}

} // namespace

long_double GwComponent::phase(const TimingContext& ctx) const
{
    const GwState& gw = ctx.model.gw();
    const long_double f0 = ctx.model.numeric_or("F0", 0.0L);
    const long_double bat = ctx.cache.barycentric_arrival_time.days; // bbat
    const long_double sat = ctx.input.site_arrival_time.days;
    long_double phase_w = 0.0L;

    // --- GW_SINGLE / CGW_FREQ ---------------------------------------------------
    if (gw.gwsingle_set || gw.cgw_set) {
        const long_double time = (bat - gw.gwsrc_epoch) * 86400.0L;
        const GwRawResponse raw = gw_raw_response(ctx.model, gw.gwsrc_ra, gw.gwsrc_dec);
        const long_double resp = raw.resp;
        const long_double resc = raw.resc;
        const double cosTheta = raw.cosTheta;
        double omega_g = 0;
        if (gw.gwsingle_set) {
            omega_g = gw.gwsingle;
        } else if (gw.cgw_set) {
            omega_g = gw.cgw;
        }
        long_double res_r = 0, res_i = 0;
        if (gw.gwsingle_set) {
            res_r = (gw.gwsrc_aplus_r * resp + gw.gwsrc_across_r * resc)
                    * sinl(omega_g * time);
            res_i = (gw.gwsrc_aplus_i * resp + gw.gwsrc_across_i * resc)
                    * (cosl(omega_g * time));
            if (gw.gwsrc_psrdist > 0) { // pulsar term
                res_r +=
                    (gw.gwsrc_aplus_r * resp + gw.gwsrc_across_r * resc)
                    * sinl(omega_g * time
                           - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * omega_g);
                res_i +=
                    (gw.gwsrc_aplus_i * resp + gw.gwsrc_across_i * resc)
                    * (cosl(omega_g * time
                            - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * omega_g));
            }
            if ((1 - cosTheta) == 0.0) {
                res_r = 0.0;
                res_i = 0.0;
            } else {
                res_r = 1.0L / (2.0L * omega_g * (1.0L - cosTheta)) * res_r;
                res_i = 1.0L / (2.0L * omega_g * (1.0L - cosTheta)) * res_i;
            }
        } else if (gw.cgw_set) {
            res_r =
                (gw.cgw_h0 / omega_g
                 * ((1 + pow(gw.cgw_cosinc, 2)) * cos(2 * gw.cgw_angpol)
                        * sin(omega_g * time)
                    + 2 * gw.cgw_cosinc * sin(2 * gw.cgw_angpol) * cos(omega_g * time)))
                    * resp
                + (gw.cgw_h0 / omega_g
                   * ((1 + pow(gw.cgw_cosinc, 2)) * sin(2 * gw.cgw_angpol)
                          * sin(omega_g * time)
                      - 2 * gw.cgw_cosinc * cos(2 * gw.cgw_angpol) * cos(omega_g * time)))
                      * resc;
            res_i = 0.0;
            if (gw.gwsrc_psrdist > 0) { // pulsar term (subtracted)
                double omega_prime_g = 0;
                double h0_prime = 0;
                if (gw.cgw_mc == 0) {
                    omega_prime_g = omega_g;
                    h0_prime = gw.cgw_h0;
                } else {
                    omega_prime_g =
                        2 * M_PI
                        * pow((1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * 256.0
                                      / 5.0 / pow(kSpeedLight, 5) * pow(M_PI, 8.0 / 3.0)
                                      * pow(kGM * gw.cgw_mc, 5.0 / 3.0)
                                  + pow(omega_g / 2.0 / M_PI, -8.0 / 3.0),
                              -3.0 / 8.0);
                    h0_prime = gw.cgw_h0 * pow(omega_prime_g / omega_g, 2.0 / 3.0);
                }
                res_r -= ((h0_prime / omega_prime_g
                           * ((1 + pow(gw.cgw_cosinc, 2)) * cos(2 * gw.cgw_angpol)
                                  * sin(omega_prime_g * time
                                        - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight
                                              * omega_prime_g)
                              + 2 * gw.cgw_cosinc * sin(2 * gw.cgw_angpol)
                                    * cos(omega_prime_g * time
                                          - (1 - cosTheta) * gw.gwsrc_psrdist
                                                / kSpeedLight * omega_prime_g)))
                              * resp
                          + (h0_prime / omega_prime_g
                             * ((1 + pow(gw.cgw_cosinc, 2)) * sin(2 * gw.cgw_angpol)
                                    * sin(omega_prime_g * time
                                          - (1 - cosTheta) * gw.gwsrc_psrdist
                                                / kSpeedLight * omega_prime_g)
                                - 2 * gw.cgw_cosinc * cos(2 * gw.cgw_angpol)
                                      * cos(omega_prime_g * time
                                            - (1 - cosTheta) * gw.gwsrc_psrdist
                                                  / kSpeedLight * omega_prime_g)))
                                * resc);
            }
            if ((1 - cosTheta) == 0.0) {
                res_r = 0.0;
                res_i = 0.0;
            } else {
                res_r = -1.0L / (2.0L * (1.0L - cosTheta)) * res_r;
                res_i = -1.0L / (2.0L * (1.0L - cosTheta)) * res_i;
            }
        }
        phase_w += (res_r + res_i) * f0;
    }

    // --- GWM single-amplitude (GWM_AMP only) ------------------------------------
    if (gw.gwm_amp_set[0] && !gw.gwm_amp_set[1]) {
        if (sat >= gw.gwm_epoch) {
            const GwmSingleAmpGeometry geometry = gwm_single_amp_geometry(ctx.model, gw);
            const long_double dt = (sat - gw.gwm_epoch) * 86400.0L;
            // phaseW += scale * (amp * F0) * dt + dphase
            phase_w += geometry.scale * (gw.gwm_amp[0] * f0) * dt + gw.gwm_dphase;
        }
    }

    // --- GWM two-amplitude (GWM_A1 + GWM_A2) ------------------------------------
    if (gw.gwm_amp_set[0] && gw.gwm_amp_set[1]) {
        if (bat >= gw.gwm_epoch) {
            GwRawResponse raw = gw_raw_response(ctx.model, gw.gwm_raj, gw.gwm_decj);
            gw_normalise(raw.resp, raw.resc, raw.cosTheta);
            const long_double dt = (bat - gw.gwm_epoch) * 86400.0L;
            phase_w += f0 * dt * gw.gwm_amp[0] * raw.resp;
            phase_w += f0 * dt * gw.gwm_amp[1] * raw.resc;
        }
    }

    // --- GWCS cosmic-string burst ------------------------------------------------
    if (gw.gwcs_amp_set[0]) {
        GwRawResponse raw = gw_raw_response(ctx.model, gw.gwcs_raj, gw.gwcs_decj);
        gw_normalise(raw.resp, raw.resc, raw.cosTheta);
        const double width = gw.gwcs_width * 86400.0;
        const double width_day = gw.gwcs_width;
        const long_double dt = (sat - gw.gwcs_epoch) * 86400.0L;
        double extra1 = 0, extra2 = 0;
        if (sat < gw.gwcs_epoch - width_day / 2.0) {
            extra1 = 0;
            extra2 = 0;
        } else if (sat <= gw.gwcs_epoch) {
            const long double absdt = std::fabs(static_cast<double>(dt));
            extra1 = gw.gwcs_amp[0]
                     * (3.0 / 4.0
                            * (std::pow(0.5 * width, 4.0 / 3.0)
                               - std::pow(static_cast<double>(absdt), 4.0 / 3.0))
                        - std::pow(0.5 * width, 1.0 / 3.0)
                              * (static_cast<double>(dt) + 0.5 * width));
            extra2 = gw.gwcs_amp[1]
                     * (3.0 / 4.0
                            * (std::pow(0.5 * width, 4.0 / 3.0)
                               - std::pow(static_cast<double>(absdt), 4.0 / 3.0))
                        - std::pow(0.5 * width, 1.0 / 3.0)
                              * (static_cast<double>(dt) + 0.5 * width));
        } else if (sat <= gw.gwcs_epoch + width_day / 2.0) {
            const long double absdt = std::fabs(static_cast<double>(dt));
            extra1 = gw.gwcs_amp[0]
                     * (3.0 / 4.0
                            * (std::pow(0.5 * width, 4.0 / 3.0)
                               + std::pow(static_cast<double>(absdt), 4.0 / 3.0))
                        - std::pow(0.5 * width, 1.0 / 3.0)
                              * (static_cast<double>(dt) + 0.5 * width));
            extra2 = gw.gwcs_amp[1]
                     * (3.0 / 4.0
                            * (std::pow(0.5 * width, 4.0 / 3.0)
                               + std::pow(static_cast<double>(absdt), 4.0 / 3.0))
                        - std::pow(0.5 * width, 1.0 / 3.0)
                              * (static_cast<double>(dt) + 0.5 * width));
        } else {
            extra1 = -0.25
                     * (std::pow(0.5, 1.0 / 3.0) * gw.gwcs_amp[0]
                        * std::pow(width, 4.0 / 3.0));
            extra2 = -0.25
                     * (std::pow(0.5, 1.0 / 3.0) * gw.gwcs_amp[1]
                        * std::pow(width, 4.0 / 3.0));
        }
        phase_w += f0 * (extra1 * raw.resp + extra2 * raw.resc);
    }

    // --- GWB Gaussian burst (GWB_A1 + GWB_A2) -----------------------------------
    if (gw.gwb_amp_set[0] && gw.gwb_amp_set[1]) {
        GwRawResponse raw = gw_raw_response(ctx.model, gw.gwb_raj, gw.gwb_decj);
        gw_normalise(raw.resp, raw.resc, raw.cosTheta);
        const long_double dt = (bat - gw.gwb_epoch) / gw.gwb_width;
        const double prefac_arg = static_cast<double>(-dt * dt / 2.0);
        const long_double prefac = dt * std::exp(prefac_arg);
        phase_w += f0 * prefac * gw.gwb_amp[0] * raw.resp;
        phase_w += f0 * prefac * gw.gwb_amp[1] * raw.resc;
    }

    return phase_w;
}

GwState& gw_state(TimingModel& model) { return model.gw(); }
const GwState& gw_state(const TimingModel& model) { return model.gw(); }

namespace {

/// Split a raw par line into whitespace tokens.
std::vector<std::string> par_tokens(const std::string& raw_line)
{
    std::vector<std::string> tokens;
    std::size_t pos = 0;
    while (pos < raw_line.size()) {
        while (pos < raw_line.size()
               && std::isspace(static_cast<unsigned char>(raw_line[pos])) != 0) {
            ++pos;
        }
        const std::size_t start = pos;
        while (pos < raw_line.size()
               && std::isspace(static_cast<unsigned char>(raw_line[pos])) == 0) {
            ++pos;
        }
        if (pos > start) {
            tokens.push_back(raw_line.substr(start, pos - start));
        }
    }
    return tokens;
}

double gw_number(const std::string& token, const std::string& context)
{
    return static_cast<double>(parse_number_strict(token, context));
}

} // namespace

bool apply_gw_line(const std::string& upper_name,
                   const std::string& raw_line,
                   TimingModel& model)
{
    GwState& gw = gw_state(model);
    const std::vector<std::string> tokens = par_tokens(raw_line);
    if (upper_name.rfind("GWECC", 0) == 0) {
        PHAMETRON_THROW(NotImplemented,
                        "{}: the eccentric-binary GW model (GWECC_*) is not "
                        "ported",
                        upper_name);
    }
    if (tokens.size() < 2) {
        return false;
    }
    auto value = [&tokens]() { return gw_number(tokens[1], tokens[0]); };

    // Scalar GW parameters that carry a fit flag (readValue semantics: the
    // second token is 0/1/2 when present). The GW fit columns are not
    // ported, so a fitted GW parameter later errors in the design matrix —
    // the flag is recorded to make that loud.
    auto store_scalar = [&](const std::string& name, double parsed) {
        ParameterValue pv;
        pv.name = name;
        pv.value = parsed;
        pv.is_set = true;
        if (tokens.size() >= 3) {
            const std::string& flag = tokens[2];
            if (flag == "0" || flag == "1" || flag == "2") {
                pv.fit_flag = flag == "0" ? 0 : (flag == "1" ? 1 : 2);
                pv.is_fitted = flag == "1";
                pv.is_global_fit = flag == "2";
            }
        }
        model.set_parameter(std::move(pv));
    };

    if (upper_name == "GW_SINGLE") {
        gw.gwsingle = value();
        gw.gwsingle_set = true;
        store_scalar("GW_SINGLE", gw.gwsingle);
        return true;
    }
    if (upper_name == "CGW_FREQ") {
        gw.cgw = value();
        gw.cgw_set = true;
        store_scalar("CGW_FREQ", gw.cgw);
        return true;
    }
    if (upper_name == "GW_POSITION") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GW_POSITION needs '<ra> <dec>'");
        }
        gw.gwsrc_ra = gw_number(tokens[1], "GW_POSITION ra");
        gw.gwsrc_dec = gw_number(tokens[2], "GW_POSITION dec");
        return true;
    }
    if (upper_name == "GW_APLUS") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GW_APLUS needs '<re> <im>'");
        }
        gw.gwsrc_aplus_r = gw_number(tokens[1], "GW_APLUS re");
        gw.gwsrc_aplus_i = gw_number(tokens[2], "GW_APLUS im");
        return true;
    }
    if (upper_name == "GW_ACROSS") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GW_ACROSS needs '<re> <im>'");
        }
        gw.gwsrc_across_r = gw_number(tokens[1], "GW_ACROSS re");
        gw.gwsrc_across_i = gw_number(tokens[2], "GW_ACROSS im");
        return true;
    }
    if (upper_name == "GW_EPOCH") {
        gw.gwsrc_epoch = value();
        return true;
    }
    if (upper_name == "GW_PSR_DIST") {
        gw.gwsrc_psrdist = value();
        return true;
    }
    if (upper_name == "CGW_H0") {
        gw.cgw_h0 = value();
        return true;
    }
    if (upper_name == "CGW_COSINC") {
        gw.cgw_cosinc = value();
        return true;
    }
    if (upper_name == "CGW_ANGPOL") {
        gw.cgw_angpol = value();
        return true;
    }
    if (upper_name == "CGW_MC") {
        gw.cgw_mc = value();
        return true;
    }
    if (upper_name == "GWM_AMP" || upper_name == "GWM_A1") {
        gw.gwm_amp[0] = value();
        gw.gwm_amp_set[0] = true;
        store_scalar(upper_name, gw.gwm_amp[0]);
        return true;
    }
    if (upper_name == "GWM_A2") {
        gw.gwm_amp[1] = value();
        gw.gwm_amp_set[1] = true;
        store_scalar("GWM_A2", gw.gwm_amp[1]);
        return true;
    }
    if (upper_name == "GWM_POSITION") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GWM_POSITION needs '<ra> <dec>'");
        }
        gw.gwm_raj = gw_number(tokens[1], "GWM_POSITION ra");
        gw.gwm_decj = gw_number(tokens[2], "GWM_POSITION dec");
        return true;
    }
    if (upper_name == "GWM_EPOCH") {
        gw.gwm_epoch = value();
        return true;
    }
    if (upper_name == "GWM_PHI") {
        gw.gwm_phi = value();
        return true;
    }
    if (upper_name == "GWM_DPHASE") {
        gw.gwm_dphase = value();
        return true;
    }
    if (upper_name == "GWCS_A1") {
        gw.gwcs_amp[0] = value();
        gw.gwcs_amp_set[0] = true;
        store_scalar("GWCS_A1", gw.gwcs_amp[0]);
        return true;
    }
    if (upper_name == "GWCS_A2") {
        gw.gwcs_amp[1] = value();
        gw.gwcs_amp_set[1] = true;
        store_scalar("GWCS_A2", gw.gwcs_amp[1]);
        return true;
    }
    if (upper_name == "GWCS_POSITION") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GWCS_POSITION needs '<ra> <dec>'");
        }
        gw.gwcs_raj = gw_number(tokens[1], "GWCS_POSITION ra");
        gw.gwcs_decj = gw_number(tokens[2], "GWCS_POSITION dec");
        return true;
    }
    if (upper_name == "GWCS_EPOCH") {
        gw.gwcs_epoch = value();
        return true;
    }
    if (upper_name == "GWCS_WIDTH") {
        gw.gwcs_width = value();
        return true;
    }
    if (upper_name == "GWB_AMP" || upper_name == "GWB_A1") {
        gw.gwb_amp[0] = value();
        gw.gwb_amp_set[0] = true;
        store_scalar(upper_name, gw.gwb_amp[0]);
        return true;
    }
    if (upper_name == "GWB_A2") {
        gw.gwb_amp[1] = value();
        gw.gwb_amp_set[1] = true;
        store_scalar("GWB_A2", gw.gwb_amp[1]);
        return true;
    }
    if (upper_name == "GWB_POSITION") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "GWB_POSITION needs '<ra> <dec>'");
        }
        gw.gwb_raj = gw_number(tokens[1], "GWB_POSITION ra");
        gw.gwb_decj = gw_number(tokens[2], "GWB_POSITION dec");
        return true;
    }
    if (upper_name == "GWB_EPOCH") {
        gw.gwb_epoch = value();
        return true;
    }
    if (upper_name == "GWB_WIDTH") {
        gw.gwb_width = value();
        return true;
    }
    return false;
}

} // namespace phametron
