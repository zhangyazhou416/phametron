// T2 binary orbit model — faithful port of TEMPO2 T2model.C
// (single-companion path; the multi-companion PB_2/T0_2 arrays are
// documented as out of scope in docs/DEVIATIONS.md #13).
//
// Evaluation order (T2model.C verbatim):
//   1. Keplerian params (PB/T0/TASC/ECC/OM/A1) + post-Keplerian conversions;
//   2. updateParameters: ecc/x/eps1/eps2 with their time derivatives;
//   3. orbits with the pb2dot cubic term;
//   4. computeU (sqrt-form initial guess, 1e-14 tolerance);
//   5. omega = OM/rad2deg + OMDOT*ae (OMDOT already per-orbit);
//   6. KopeikinTerms (DK011..DK044) when KIN & KOM & (PMRA|PMDEC) set,
//      yielding DAOP/DSR; DOP orbital parallax;
//   7. shape dispatch: ECC -> DD brace / DDS SHAPMAX; EPS1 -> ELL1 brace
//      with the FW10 Shapiro (H3/H4/STIG/NHARM four modes);
//   8. d2bar with the onemecu==0 guard branch.
//
// Reference: Damour & Deruelle 1986; Kopeikin 1995 (ApJ 439, L5) and 1996
// (ApJ 467, L93); Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/t2.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

constexpr double kT2SolarMassTime = 4.925490947e-6;
constexpr double kT2Rad2Deg = 180.0 / M_PI;
constexpr double kT2PxConv = M_PI / 180.0 / 3600.0 * 1e-3; // mas -> rad
constexpr double kT2Aultsc = 499.00478364;

/// TEMPO2 T2model.C computeU: Newton iteration with the sqrt-form initial
/// guess and 1e-14 tolerance (tighter than DD's 1e-12).
double t2_compute_u(double phase, double ecc)
{
    double u = phase
               + ecc * std::sin(phase)
                     / std::sqrt(1.0 - 2.0 * ecc * std::cos(phase) + ecc * ecc);
    double du;
    do {
        du = (phase - (u - ecc * std::sin(u))) / (1.0 - ecc * std::cos(u));
        u += du;
    } while (std::fabs(du) > 1.0e-14);
    return u;
}

/// TEMPO2 T2model.C calcDH: the FW10 harmonic Shapiro sum (modes 2/3).
double t2_calc_dh(double ae, double h3, double h4, int nharm)
{
    const double s = h4 / h3;
    const double sd3 = -4.0 / 3.0 * h3 * std::sin(3.0 * ae);
    const double sd4 = h4 * std::cos(4.0 * ae);
    double sd5 = 0.0;
    double fs = s * std::sin(5.0 * ae) / 5.0;
    double dfsds = std::sin(5.0 * ae) / 5.0;
    double count;
    if (nharm > 5) {
        for (int even_ct = 6; even_ct <= nharm; even_ct += 2) {
            count = static_cast<double>(even_ct);
            fs += std::pow(-1.0, count / 2.0) / count * std::pow(s, count - 4.0)
                  * std::cos(count * ae);
            dfsds += std::pow(-1.0, count / 2.0) / count * std::pow(s, count - 5.0)
                     * std::cos(count * ae) * (count - 4.0);
        }
    }
    if (nharm > 6) {
        for (int odd_ct = 7; odd_ct <= nharm; odd_ct += 2) {
            count = static_cast<double>(odd_ct);
            fs += std::pow(-1.0, (count - 1.0) / 2.0) / count * std::pow(s, count - 4.0)
                  * std::sin(count * ae);
            dfsds += std::pow(-1.0, (count - 1.0) / 2.0) / count
                     * std::pow(s, count - 5.0) * std::sin(count * ae) * (count - 4.0);
        }
    }
    if (nharm > 4) {
        sd5 = 4.0 * h4 * fs;
    }
    return sd3 + sd4 + sd5;
}

} // namespace

namespace {

/// Companion-indexed parameter access (T2model.C getParameter(psr,param,com)):
/// companion 0 uses the plain parameter name, companion k>=1 the `_<k+1>`
/// suffixed parameters (PB_2, T0_2, A1_2, ECC_2, OM_2, PBDOT_2, XDOT_2,
/// X2DOT_2 — the only ones readParfile indexes by companion).
const ParameterValue*
t2_companion_parameter(const TimingModel& model, const std::string& base, int com)
{
    if (com == 0) {
        return model.find_parameter(base);
    }
    std::string name = base;
    if (base == "A1DOT") {
        name = "XDOT";
    } else if (base == "A2DOT") {
        name = "X2DOT";
    }
    name += "_" + std::to_string(com + 1);
    return model.find_parameter(name);
}

double t2_companion_value(const TimingModel& model, const std::string& base, int com)
{
    const ParameterValue* p = t2_companion_parameter(model, base, com);
    return (p != nullptr && p->is_set) ? static_cast<double>(p->value) : 0.0;
}

bool t2_companion_set(const TimingModel& model, const std::string& base, int com)
{
    const ParameterValue* p = t2_companion_parameter(model, base, com);
    return p != nullptr && p->is_set;
}

/// Reference nCompanion: PB sets 1, PB_n raises it to n (n = 2..4).
int t2_companion_count(const TimingModel& model)
{
    int n = 0;
    if (t2_companion_set(model, "PB", 0)) {
        n = 1;
    }
    for (int k = 2; k <= 4; ++k) {
        if (t2_companion_set(model, "PB", k - 1) && k > n) {
            n = k;
        }
    }
    return n;
}

} // namespace

namespace {

double t2_companion_d2bar(const TimingModel& model,
                          const TimingContext& ctx,
                          int com,
                          long_double ct_days)
{

    // --- getPostKeplerian: parameter read-out with unit conversions --------
    const double pbdot = static_cast<double>(t2_companion_value(model, "PBDOT", com));
    const double xpbdot = static_cast<double>(t2_companion_value(model, "XPBDOT", com));
    const double pb2dot = static_cast<double>(t2_companion_value(model, "PB2DOT", com));
    const double edot = static_cast<double>(t2_companion_value(model, "EDOT", com));
    const double xdot = static_cast<double>(t2_companion_value(model, "A1DOT", com));
    const double x2dot = static_cast<double>(t2_companion_value(model, "A2DOT", com));
    const double dr = static_cast<double>(t2_companion_value(model, "DR", com));
    const double dth = static_cast<double>(t2_companion_value(model, "DTH", com));
    const double gamma = static_cast<double>(t2_companion_value(model, "GAMMA", com));
    const double a0 = static_cast<double>(t2_companion_value(model, "A0", com));
    const double b0 = static_cast<double>(t2_companion_value(model, "B0", com));
    const double shapmax = static_cast<double>(t2_companion_value(model, "SHAPMAX", com));
    const double kom_deg = static_cast<double>(t2_companion_value(model, "KOM", com));
    const double kin_deg = static_cast<double>(t2_companion_value(model, "KIN", com));
    const double pmra = static_cast<double>(t2_companion_value(model, "PMRA", com));
    const double pmdec = static_cast<double>(t2_companion_value(model, "PMDEC", com));
    const double px_mas = static_cast<double>(t2_companion_value(model, "PX", com));
    const double mtot_sun = static_cast<double>(t2_companion_value(model, "MTOT", com));
    const double m2_sun = static_cast<double>(t2_companion_value(model, "M2", com));
    const double omdot_deg = static_cast<double>(t2_companion_value(model, "OMDOT", com));
    const double eps1dot = static_cast<double>(t2_companion_value(model, "EPS1DOT", com));
    const double eps2dot = static_cast<double>(t2_companion_value(model, "EPS2DOT", com));

    const bool have_ecc = t2_companion_set(model, "ECC", com);
    const bool have_eps1 = t2_companion_set(model, "EPS1", com);
    if (!have_ecc && !have_eps1) {
        if (com == 0) {
            PHAMETRON_THROW(ParFileError,
                            "T2 model requires ECC or EPS1 in the .par file");
        }
        PHAMETRON_THROW(
            ParFileError,
            "Require eccentricity set or EPS1/EPS2 parameters for companion {}",
            com + 1);
    }

    const double pb_ld = t2_companion_value(model, "PB", com);
    if (!(pb_ld > 0.0L)) {
        PHAMETRON_THROW(ParFileError, "T2 model requires PB > 0 (got {})", pb_ld);
    }
    const double pb = static_cast<double>(pb_ld * 86400.0L);
    const double an = 2.0 * M_PI / pb;

    double si = static_cast<double>(t2_companion_value(model, "SINI", com));
    if (si > 1.0)
        si = 1.0;
    if (si < -1.0)
        si = -1.0;
    double m2 = m2_sun * kT2SolarMassTime; // mutable: FW10 modes 1-3 redefine it
    const double omdot = omdot_deg / (kT2Rad2Deg * 365.25 * 86400.0 * an);
    const double dpara = px_mas * kT2PxConv;
    const double mtot = mtot_sun * kT2SolarMassTime;
    const double m1 = mtot - m2;
    (void)m1;

    // Epoch selection: T0 preferred when both set (T2model.C).
    const bool have_t0 = t2_companion_set(model, "T0", com);
    if (!have_t0 && !have_eps1) {
        // TEMPO2 requires T0 or TASC when ECC is set; EPS1 implies TASC.
        const ParameterValue* tasc = t2_companion_parameter(model, "TASC", com);
        if (have_ecc || tasc == nullptr || !tasc->is_set) {
            PHAMETRON_THROW(ParFileError,
                            "[T2] T0 or TASC needs to be set in the parameter file");
        }
    }
    const double t0_or_tasc =
        have_t0 ? static_cast<double>(t2_companion_value(model, "T0", com))
                : static_cast<double>(t2_companion_value(model, "TASC", com));

    const double ct = static_cast<double>(ct_days);
    double tt0 = (ct - t0_or_tasc) * 86400.0;

    // updateParameters: shape-parameter time derivatives.
    const ParameterValue* ecc_param = t2_companion_parameter(model, "ECC", com);
    double ecc = (have_ecc ? ecc_param->value : 0.0L) + edot * tt0;
    double x = static_cast<double>(t2_companion_value(model, "A1", com)) + xdot * tt0
               + 0.5 * x2dot * tt0 * tt0;
    double eps1 =
        static_cast<double>(t2_companion_value(model, "EPS1", com)) + eps1dot * tt0;
    double eps2 =
        static_cast<double>(t2_companion_value(model, "EPS2", com)) + eps2dot * tt0;

    if (ecc < 0.0) {
        PHAMETRON_LOG_WARN("model.binary", "T2: eccentricity < 0, setting to 0");
        ecc = 0.0;
    }

    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2)
                          - 1.0 / 6.0 * pb2dot * std::pow(tt0 / pb, 3);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    const bool kopeikin_active = t2_companion_set(model, "KIN", com)
                                 && t2_companion_set(model, "KOM", com)
                                 && (t2_companion_set(model, "PMRA", com)
                                     || t2_companion_set(model, "PMDEC", com));

    // KOM-based (epoch-constant) omega basis vectors for the Kopeikin block
    // (T2model.C: sin_omega/cos_omega derive from param_kom, never evolve).
    const double sin_omega_kom = std::sin(kom_deg);
    const double cos_omega_kom = std::cos(kom_deg);
    double omz = static_cast<double>(t2_companion_value(model, "OM", com));

    double DAOP = 0.0;
    double DSR = 0.0;
    double DOP = 0.0;

    double sw = 0.0;
    double cw = 0.0;
    double su = 0.0;
    double cu = 0.0;
    double onemecu = 0.0;
    double ae = 0.0;
    double omega = 0.0;
    double sqr1me2 = 0.0;
    double cume = 0.0;
    double brace = 0.0;
    double dre = 0.0;
    double drep = 0.0;
    double drepp = 0.0;
    double anhat = 0.0;
    double ds = 0.0;
    double da = 0.0;

    const double ki = kin_deg * M_PI / 180.0;

    if (have_ecc) {
        // --- DD shape --------------------------------------------------------
        const double u = t2_compute_u(phase, ecc);
        su = std::sin(u);
        cu = std::cos(u);
        onemecu = 1.0 - ecc * cu;
        const double cae = (cu - ecc) / onemecu;
        const double sae = std::sqrt(1.0 - std::pow(ecc, 2)) * su / onemecu;
        ae = std::atan2(sae, cae);
        if (ae < 0.0)
            ae = ae + 2.0 * M_PI;
        ae = 2.0 * M_PI * orbits + ae - phase;
        omega = omz / kT2Rad2Deg + omdot * ae;
        sw = std::sin(omega);
        cw = std::cos(omega);
        sqr1me2 = std::sqrt(1 - std::pow(ecc, 2));
        cume = cu - ecc;
        const double er = ecc * (1.0 + dr);
        const double eth = ecc * (1.0 + dth);

        if (kopeikin_active) {
            // KopeikinTerms: DK011..DK044 annual-orbital-parallax couplings.
            const double sin_delta = ctx.cache.psr_position[2];
            const double cos_delta = std::cos(std::asin(sin_delta));
            const double sin_alpha = ctx.cache.psr_position[1] / cos_delta;
            const double cos_alpha = ctx.cache.psr_position[0] / cos_delta;
            const double delta_i0 = -ctx.cache.earth_ssb[0] / kT2Aultsc * sin_alpha
                                    + ctx.cache.earth_ssb[1] / kT2Aultsc * cos_alpha;
            const double delta_j0 =
                -ctx.cache.earth_ssb[0] / kT2Aultsc * sin_delta * cos_alpha
                - ctx.cache.earth_ssb[1] / kT2Aultsc * sin_delta * sin_alpha
                + ctx.cache.earth_ssb[2] / kT2Aultsc * cos_delta;
            const double sini_k = std::sin(ki);
            const double cosi_k = std::cos(ki);
            const double tani_k = sini_k / cosi_k;
            const long_double dk011 = -x * dpara / si * delta_i0 * sin_omega_kom;
            const long_double dk012 = -x * dpara / si * delta_j0 * cos_omega_kom;
            const long_double dk021 = x * dpara / tani_k * delta_i0 * cos_omega_kom;
            const long_double dk022 = -x * dpara / tani_k * delta_j0 * sin_omega_kom;
            const long_double dk031 = x * tt0 / si * pmra * sin_omega_kom;
            const long_double dk032 = x * tt0 / si * pmdec * cos_omega_kom;
            const long_double dk041 = x * tt0 / tani_k * pmra * cos_omega_kom;
            const long_double dk042 = -x * tt0 / tani_k * pmdec * sin_omega_kom;
            // T2model.C: C = cw*(cu-er) - sqrt(1-eth^2)*sw*su;
            //            S = sw*(cu-er) + cw*sqrt(1-eth^2)*su.
            const double c_km1 =
                cw * (cu - er) - std::sqrt(1.0 - std::pow(eth, 2)) * sw * su;
            const double s_km1 =
                sw * (cu - er) + cw * std::sqrt(1.0 - std::pow(eth, 2)) * su;
            DAOP = static_cast<double>((dk011 + dk012) * c_km1 - (dk021 + dk022) * s_km1);
            DSR = static_cast<double>((dk031 + dk032) * c_km1 + (dk041 + dk042) * s_km1);
            const double sin_ki = sini_k;
            DOP = static_cast<double>(
                dpara / kT2Aultsc / 2.0 * std::pow(x, 2.0)
                * (std::pow(sin_ki, -2.0) - 0.5
                   + 0.5 * std::pow(ecc, 2.0)
                         * (1 + std::pow(sw, 2.0) - 3.0 / std::pow(sin_ki, 2.0))
                   - 2.0 * ecc * (std::pow(sin_ki, -2.0) - std::pow(sw, 2.0)) * cume
                   - sqr1me2 * 2 * sw * cw * su * cume
                   + 0.5
                         * (std::cos(2.0 * omega)
                            + std::pow(ecc, 2.0)
                                  * (std::pow(sin_ki, -2.0) + std::pow(cu, 2.0)))
                         * std::cos(2.0 * u)));
        }
    } else {
        // --- ELL1 shape (no u computation — phase-driven Roemer) -------------
        dre = x
              * (std::sin(phase)
                 - 0.5 * (eps1 * std::cos(2.0 * phase) - eps2 * std::sin(2.0 * phase)));
        drep = x * std::cos(phase);
        drepp = -x * std::sin(phase);
    }

    // Kopeikin ELL1-shape contributions (T2model.C EPS1 branch, after dre).
    if (!have_ecc && kopeikin_active) {
        const double s_km1 =
            std::sin(phase)
            - 0.5 * (eps1 * std::cos(2.0 * phase) - eps2 * std::sin(2.0 * phase));
        const double c_km1 =
            std::cos(phase)
            + 0.5 * (eps2 * std::cos(2.0 * phase) + eps1 * std::sin(2.0 * phase));
        const double sini_k = std::sin(ki);
        const double cosi_k = std::cos(ki);
        const double tani_k = sini_k / cosi_k;
        const double sin_delta = ctx.cache.psr_position[2];
        const double cos_delta = std::cos(std::asin(sin_delta));
        const double sin_alpha = ctx.cache.psr_position[1] / cos_delta;
        const double cos_alpha = ctx.cache.psr_position[0] / cos_delta;
        const double delta_i0 = -ctx.cache.earth_ssb[0] / kT2Aultsc * sin_alpha
                                + ctx.cache.earth_ssb[1] / kT2Aultsc * cos_alpha;
        const double delta_j0 =
            -ctx.cache.earth_ssb[0] / kT2Aultsc * sin_delta * cos_alpha
            - ctx.cache.earth_ssb[1] / kT2Aultsc * sin_delta * sin_alpha
            + ctx.cache.earth_ssb[2] / kT2Aultsc * cos_delta;
        const long_double dk011 = -x * dpara / si * delta_i0 * sin_omega_kom;
        const long_double dk012 = -x * dpara / si * delta_j0 * cos_omega_kom;
        const long_double dk021 = x * dpara / tani_k * delta_i0 * cos_omega_kom;
        const long_double dk022 = -x * dpara / tani_k * delta_j0 * sin_omega_kom;
        const long_double dk031 = x * tt0 / si * pmra * sin_omega_kom;
        const long_double dk032 = x * tt0 / si * pmdec * cos_omega_kom;
        DAOP = static_cast<double>((dk011 + dk012) * c_km1 - (dk021 + dk022) * s_km1);
        DSR = static_cast<double>((dk031 + dk032) * c_km1);
    }

    // --- shape dispatch: brace / Shapiro -------------------------------------
    if (have_ecc) {
        if (t2_companion_set(model, "SHAPMAX", com)) {
            // DDS branch inline (T2model.C).
            const double sdds = 1.0 - std::exp(-1.0 * shapmax);
            brace = onemecu - sdds * (sw * cume + sqr1me2 * cw * su);
        } else {
            brace = onemecu - si * (sw * cume + sqr1me2 * cw * su);
        }
        // DD equations 46-51 with the final omega (T2model.C computes
        // alpha/beta/dre after the Kopeikin block, unlike plain DD).
        const double alpha = x * sw;
        const double beta = x * std::sqrt(1 - std::pow(ecc * (1.0 + dth), 2)) * cw;
        const double bg = beta + gamma;
        const double er = ecc * (1.0 + dr);
        dre = alpha * (cu - er) + bg * su;
        drep = -alpha * su + bg * cu;
        drepp = -alpha * cu - bg * su;
        anhat = an / onemecu;
        const double dlogbr = std::log(brace);
        ds = -2.0 * m2 * dlogbr;
        da = a0 * (std::sin(omega + ae) + ecc * sw)
             + b0 * (std::cos(omega + ae) + ecc * cw);
    } else {
        // ELL1 shape.
        brace = 1.0 - si * std::sin(phase);
        da = a0 * std::sin(phase) + b0 * std::cos(phase);
        anhat = an;
        ecc = 0.0;

        // FW10 Shapiro selection (T2model.C ELL1H inline branch).
        const ParameterValue* h3_param = model.find_parameter("H3");
        const ParameterValue* h4_param = model.find_parameter("H4");
        const ParameterValue* stig_param = model.find_parameter("STIG");
        const bool h3_set = h3_param != nullptr && h3_param->is_set;
        const bool h4_set = h4_param != nullptr && h4_param->is_set;
        const bool stig_set = stig_param != nullptr && stig_param->is_set;
        const double h3 = h3_set ? static_cast<double>(h3_param->value) : 0.0;
        double h4 = h4_set ? static_cast<double>(h4_param->value) : 0.0;
        double stig = stig_set ? static_cast<double>(stig_param->value) : 0.0;
        int nharm = 4;
        int mode = -1;
        const ParameterValue* nharm_param = model.find_parameter("NHARM");
        if (h4_set) {
            if (nharm_param != nullptr && nharm_param->is_set) {
                nharm = static_cast<int>(nharm_param->value);
                mode = nharm > 4 ? 3 : 2;
            }
            if (stig_set) {
                PHAMETRON_LOG_WARN("model.binary",
                                   "you specified both H4 and STIG — ignoring STIG");
            }
            mode = 2;
        } else {
            if (nharm_param != nullptr && nharm_param->is_set) {
                PHAMETRON_LOG_WARN("model.binary", "ELL1H — cannot use NHARM without H4");
            }
            if (stig_set) {
                mode = 1;
            } else {
                mode = 0;
                nharm = 3;
            }
        }
        if (mode == 1) {
            si = 2.0 * stig / (1.0 + std::pow(stig, 2.0));
            m2 = h3 / std::pow(stig, 3.0);
            if (si > 1.0)
                si = 1.0;
        } else if (mode == 2 || mode == 3) {
            si = 2.0 * h3 * h4 / (h3 * h3 + h4 * h4);
            m2 = std::pow(h3, 4.0) / std::pow(h4, 3.0);
            if (si > 1.0)
                si = 1.0;
        }
        brace = 1.0 - si * std::sin(phase);
        const double dlogbr_ell1h = std::log(brace);
        (void)dlogbr_ell1h;
        const double ecc_now = std::sqrt(eps1 * eps1 + eps2 * eps2);
        (void)ecc_now;
        const double true_anom = phase;
        const double omega_fw = std::atan2(eps1, eps2);
        (void)omega_fw;
        const double fs = 1.0 + stig * stig - 2.0 * stig * std::sin(true_anom);
        const double lgf = std::log(fs);
        const double lsc = lgf + 2.0 * stig * std::sin(true_anom)
                           - stig * stig * std::cos(2.0 * true_anom);
        if (mode == 0) {
            ds = -4.0 / 3.0 * h3 * std::sin(3.0 * true_anom);
        } else if (mode == 1) {
            ds = -2.0 * m2 * lsc;
        } else {
            ds = t2_calc_dh(true_anom, h3, h4, nharm);
        }
    }

    // --- d2bar (Eq. 52) with the onemecu==0 guard branch ----------------------
    double d2bar;
    if (onemecu != 0.0) {
        d2bar = dre
                    * (1 - anhat * drep
                       + 1.0 * std::pow(anhat, 2)
                             * (std::pow(drep, 2) + 0.5 * dre * drepp
                                - 0.5 * ecc * su * dre * drep / onemecu))
                + 1.0 * (ds + da + DAOP + DSR + DOP);
    } else {
        d2bar =
            dre
                * (1 - anhat * drep
                   + 1.0 * std::pow(anhat, 2) * (std::pow(drep, 2) + 0.5 * dre * drepp))
            + 1.0 * (ds + da + DAOP + DSR + DOP);
    }
    return d2bar;
}

} // namespace

long_double T2Model::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    int companion_count = t2_companion_count(model);
    if (companion_count <= 0) {
        companion_count = 1; // keep the single-companion PB error message
    }
    const long_double bbat_days = ctx.cache.barycentric_arrival_time.days;
    double outer_delay = 0.0;
    double torb = 0.0;
    // T2model.C param==-1 loop: outer companions first (com = n-1 .. 0).
    // Each outer companion's d2bar is accumulated in seconds (outer_delay)
    // and subtracted from bbat as days before the inner companion's epoch.
    for (int com = companion_count - 1; com >= 0; --com) {
        const long_double ct_days =
            bbat_days - static_cast<long_double>(outer_delay / 86400.0);
        const double d2bar = t2_companion_d2bar(model, ctx, com, ct_days);
        torb -= d2bar;
        outer_delay += d2bar;
    }
    return static_cast<long_double>(torb);
}

} // namespace phametron
