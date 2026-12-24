// ELL1H binary orbit model — faithful port of TEMPO2 ELL1Hmodel.C: the
// ELL1 orbit with the FW10 harmonic Shapiro parametrisation in four modes
// (see ell1h.hpp). double precision, like the original.
//
// Reference: Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/ell1h.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>

namespace phametron {

namespace {

// TEMPO2 ELL1Hmodel.C calcDH (sel = 0: the Shapiro delay sum). double
// precision and expression order verbatim.
double calc_dh_shapiro(double ae, double h3, double h4, int nharm)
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

long_double ELL1HModel::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;
    const double a0 = 0.0;
    const double b0 = 0.0;

    const ParameterValue* h3_param = model.find_parameter("H3");
    if (h3_param == nullptr || !h3_param->is_set) {
        PHAMETRON_THROW(ParFileError, "cannot use the ELL1H model without H3");
    }
    const double h3 = static_cast<double>(h3_param->value);
    const ParameterValue* h4_param = model.find_parameter("H4");
    const double h4 = (h4_param != nullptr && h4_param->is_set)
                          ? static_cast<double>(h4_param->value)
                          : 0.0;

    // FW10 mode selection, ELL1Hmodel.C verbatim (H4/NHARM/STIG precedence).
    double stig = 0.0;
    int nharm = 4;
    int mode = -1;
    const ParameterValue* nharm_param = model.find_parameter("NHARM");
    const ParameterValue* stig_param = model.find_parameter("STIG");
    if (h4_param != nullptr && h4_param->is_set) {
        if (nharm_param != nullptr && nharm_param->is_set) {
            nharm = static_cast<int>(nharm_param->value);
            mode = nharm > 4 ? 3 : 2;
        }
        if (stig_param != nullptr && stig_param->is_set) {
            PHAMETRON_LOG_WARN("model.binary",
                               "you specified both H4 and STIG — ignoring STIG "
                               "and performing the approximate H4 fit instead");
        }
        mode = 2;
    } else {
        if (nharm_param != nullptr && nharm_param->is_set) {
            PHAMETRON_LOG_WARN("model.binary",
                               "ELL1H — cannot use NHARM without H4; reverting "
                               "to H3 only and nharm=3");
        }
        if (stig_param != nullptr && stig_param->is_set) {
            stig = static_cast<double>(stig_param->value);
            mode = 1;
        } else {
            mode = 0;
            nharm = 3;
        }
    }

    // si/m2 per mode (FW10 Eq. 22/20 for mode 1, Eq. 25/26 for modes 2/3).
    double si = 0.0;
    double m2 = 0.0;
    if (mode == 1) {
        si = 2.0 * stig / (1.0 + std::pow(stig, 2.0));
        m2 = h3 / std::pow(stig, 3.0);
        if (si > 1.0) {
            PHAMETRON_LOG_WARN("model.binary", "ELL1H: SINI > 1.0, setting to 1");
            si = 1.0;
        }
    } else if (mode == 2 || mode == 3) {
        si = 2.0 * h3 * h4 / (h3 * h3 + h4 * h4);
        m2 = std::pow(h3, 4.0) / std::pow(h4, 3.0);
        if (si > 1.0) {
            PHAMETRON_LOG_WARN("model.binary", "ELL1H: SINI > 1.0, setting to 1");
            si = 1.0;
        }
    }
    // mode 0: Shapiro delay from H3 alone (ds below); si/m2 unused.

    double pb;
    const ParameterValue* pb_param = model.find_parameter("PB");
    if (pb_param != nullptr && pb_param->is_set) {
        pb = static_cast<double>(pb_param->value * 86400.0L);
    } else {
        PHAMETRON_THROW(ParFileError, "ELL1H model requires PB > 0");
    }
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double an = 2.0 * M_PI / pb;

    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));
    const double eps1dot = static_cast<double>(model.numeric_or("EPS1DOT", 0.0L));
    const double eps2dot = static_cast<double>(model.numeric_or("EPS2DOT", 0.0L));

    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0asc) * 86400.0;
    const double orbits = tt0 / pb - 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits = norbits - 1;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    const double x = x0 + xdot * tt0;
    const double e1 = eps1 + eps1dot * tt0;
    const double e2 = eps2 + eps2dot * tt0;
    const double dre =
        x
        * (std::sin(phase)
           - 0.5 * (e1 * std::cos(2.0 * phase) - e2 * std::sin(2.0 * phase)));
    const double drep = x * std::cos(phase);
    const double drepp = -x * std::sin(phase);

    const double brace = 1.0 - si * std::sin(phase);
    const double dlogbr = std::log(brace);

    // TrueAnom = phase (the general Kepler expressions are commented out in
    // ELL1Hmodel.C — ELL1 assumes negligible eccentricity).
    const double true_anom = phase;
    const double fs = 1.0 + stig * stig - 2.0 * stig * std::sin(true_anom);
    const double lgf = std::log(fs);
    const double lsc =
        lgf + 2.0 * stig * std::sin(true_anom) - stig * stig * std::cos(2.0 * true_anom);

    double ds;
    if (mode == 0) {
        ds = -4.0 / 3.0 * h3 * std::sin(3.0 * true_anom);
    } else if (mode == 1) {
        ds = -2.0 * m2 * lsc;
    } else {
        ds = calc_dh_shapiro(true_anom, h3, h4, nharm);
    }

    const double da = a0 * std::sin(phase) + b0 * std::cos(phase);

    const double d2bar = dre
                             * (1.0 - an * drep + std::pow(an * drep, 2)
                                + 0.5 * std::pow(an, 2) * dre * drepp)
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

} // namespace phametron
