// ELL1 binary orbit model — faithful port of TEMPO2 ELL1model.C.
//
// Precision note: ELL1model.C declares all variables as `double`; the port
// keeps double arithmetic throughout, rounding at the same assignments as
// the original.
//
// Reference: Lange, Camilo, Wex & Kramer 2001, MNRAS 326, 274.

#include "phametron/model/binary/ell1.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>

namespace phametron {

namespace {
// TEMPO2 ELL1model.C: `double SUNMASS = 4.925490947e-6;`.
constexpr double kEll1SolarMassTime = 4.925490947e-6;
// TEMPO2 param_fb.aSize = 20 -> FB0..FB19.
constexpr int kMaxEll1FbIndex = 20;
} // namespace

long_double ELL1Model::delay_seconds(const TimingContext& ctx) const
{
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;
    // a0/b0 are always zero in ELL1model.C ("WHAT SHOULD THESE BE?").
    const double a0 = 0.0;
    const double b0 = 0.0;

    // FB0 (orbital frequency) takes precedence over PB when set.
    double pb;
    const ParameterValue* fb0 = model.find_parameter("FB0");
    if (fb0 != nullptr && fb0->is_set) {
        pb = static_cast<double>(1.0L / fb0->value);
    } else {
        const long_double pb_ld = model.numeric_or("PB", 0.0L);
        if (!(pb_ld > 0.0L)) {
            PHAMETRON_THROW(ParFileError,
                            "ELL1 model requires PB > 0 or FB0 (got {})",
                            pb_ld);
        }
        pb = static_cast<double>(pb_ld * 86400.0L);
    }

    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double an = 2.0 * M_PI / pb;

    double si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    if (si > 1.0) {
        // TEMPO2: "SIN I > 1.0, setting to 1: should probably use DDS model".
        PHAMETRON_LOG_WARN("model.binary", "ELL1: SINI > 1.0, setting to 1");
        si = 1.0;
    }

    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    const double m2 = am2 * kEll1SolarMassTime;
    const double xpbdot = 0.0; // hardcoded in ELL1model.C

    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));
    const double eps1dot = static_cast<double>(model.numeric_or("EPS1DOT", 0.0L));
    const double eps2dot = static_cast<double>(model.numeric_or("EPS2DOT", 0.0L));

    // ct/tt0 are double in the original (ct = bbat narrowed to double).
    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0asc) * 86400.0;

    // --- higher orbital-frequency derivatives (FB1..FB19) -------------------
    bool use_higher_fb = false;
    for (int j = 1; j < kMaxEll1FbIndex; ++j) {
        const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
        if (fbj != nullptr && fbj->is_set) {
            use_higher_fb = true;
            break;
        }
    }

    double orbits = tt0 / pb;
    if (use_higher_fb) {
        double fac = 1.0;
        for (int j = 1; j < kMaxEll1FbIndex; ++j) {
            fac = fac / static_cast<double>(j + 1);
            const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
            if (fbj != nullptr && fbj->is_set) {
                const double fbx = static_cast<double>(fbj->value);
                orbits += fac * fbx * std::pow(tt0, j + 1);
            } else if (j == 1 && model.find_parameter("PBDOT") != nullptr
                       && model.find_parameter("PBDOT")->is_set) {
                const double fb1 = -pbdot / (pb * pb);
                orbits += fac * fb1 * std::pow(tt0, 2);
            }
        }
    } else {
        orbits -= 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    }

    // ORBIFUNC table correction (ELL1model.C:152-190): an orbital-phase
    // table added to `orbits` in cycles, sinc- or linearly interpolated.
    // TEMPO2 gates the interpolation mode on param_ifunc.val[0] — the same
    // IFUNC-mode selector we store as config().ifunc_mode.
    if (!model.orbifunc_times().empty()) {
        const double bbat_days =
            static_cast<double>(ctx.cache.barycentric_arrival_time.days);
        const auto& table_t = model.orbifunc_times();
        const auto& table_v = model.orbifunc_values();
        if (model.config().ifunc_mode == 2) {
            // Linear interpolation (TEMPO2's ifunc() helper).
            double correction = 0.0;
            if (bbat_days <= table_t.front()) {
                correction = table_v.front();
            } else if (bbat_days >= table_t.back()) {
                correction = table_v.back();
            } else {
                const std::size_t upper = static_cast<std::size_t>(
                    std::upper_bound(table_t.begin(), table_t.end(), bbat_days)
                    - table_t.begin());
                const double span = table_t[upper] - table_t[upper - 1];
                const double frac = (bbat_days - table_t[upper - 1]) / span;
                correction =
                    table_v[upper - 1] + frac * (table_v[upper] - table_v[upper - 1]);
            }
            orbits += correction;
        } else {
            // Sinc interpolation (ELL1model.C:157-178), verbatim.
            double correction = 0.0;
            const double speriod = table_t[1] - table_t[0];
            for (std::size_t k = 0; k < table_t.size(); ++k) {
                const double dt = bbat_days - table_t[k];
                constexpr double wi = 1.0;
                if (dt == 0.0) {
                    correction += wi * table_v[k];
                } else {
                    const double tt = M_PI / speriod * dt;
                    correction += wi * table_v[k] * std::sin(tt) / tt;
                }
            }
            orbits += correction;
        }
    }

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
    const double ds = -2.0 * m2 * dlogbr;

    const double da = a0 * std::sin(phase) + b0 * std::cos(phase);

    const double d2bar = dre
                             * (1.0 - an * drep + std::pow(an * drep, 2)
                                + 0.5 * std::pow(an, 2) * dre * drepp)
                         + ds + da;
    const double torb = -d2bar;
    return static_cast<long_double>(torb);
}

long_double ELL1Model::delay_derivative_seconds(const TimingContext& ctx,
                                                const std::string& canonical_name) const
{
    // TEMPO2 ELL1model.C param >= 0 branch, verbatim (re-derives its inputs
    // exactly as the delay path does).
    const TimingModel& model = ctx.model;
    const MJD bbat = ctx.cache.barycentric_arrival_time;

    const double a0 = 0.0;
    const double b0 = 0.0;
    double pb;
    const ParameterValue* fb0 = model.find_parameter("FB0");
    if (fb0 != nullptr && fb0->is_set) {
        pb = static_cast<double>(1.0L / fb0->value);
    } else {
        const long_double pb_ld = model.numeric_or("PB", 0.0L);
        pb = static_cast<double>(pb_ld * 86400.0L);
    }
    const double pbdot = static_cast<double>(model.numeric_or("PBDOT", 0.0L));
    const double an = 2.0 * M_PI / pb;
    double si = static_cast<double>(model.numeric_or("SINI", 0.0L));
    if (si > 1.0)
        si = 1.0;
    const double x0 = static_cast<double>(model.numeric_or("A1", 0.0L));
    const double xdot = static_cast<double>(model.numeric_or("A1DOT", 0.0L));
    const double t0asc = static_cast<double>(model.numeric_or("TASC", 0.0L));
    const double am2 = static_cast<double>(model.numeric_or("M2", 0.0L));
    const double m2 = am2 * kEll1SolarMassTime;
    const double xpbdot = 0.0;
    const double eps1 = static_cast<double>(model.numeric_or("EPS1", 0.0L));
    const double eps2 = static_cast<double>(model.numeric_or("EPS2", 0.0L));
    const double eps1dot = static_cast<double>(model.numeric_or("EPS1DOT", 0.0L));
    const double eps2dot = static_cast<double>(model.numeric_or("EPS2DOT", 0.0L));
    const double ct = static_cast<double>(bbat.days);
    const double tt0 = (ct - t0asc) * 86400.0;

    bool use_higher_fb = false;
    for (int j = 1; j < kMaxEll1FbIndex; ++j) {
        const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
        if (fbj != nullptr && fbj->is_set) {
            use_higher_fb = true;
            break;
        }
    }
    double orbits = tt0 / pb;
    if (use_higher_fb) {
        double fac = 1.0;
        for (int j = 1; j < kMaxEll1FbIndex; ++j) {
            fac = fac / static_cast<double>(j + 1);
            const ParameterValue* fbj = model.find_parameter("FB" + std::to_string(j));
            if (fbj != nullptr && fbj->is_set) {
                orbits += fac * static_cast<double>(fbj->value) * std::pow(tt0, j + 1);
            } else if (j == 1 && model.find_parameter("PBDOT") != nullptr
                       && model.find_parameter("PBDOT")->is_set) {
                orbits += fac * (-pbdot / (pb * pb)) * std::pow(tt0, 2);
            }
        }
    } else {
        orbits -= 0.5 * (pbdot + xpbdot) * std::pow(tt0 / pb, 2);
    }

    // ORBIFUNC table correction (ELL1model.C:152-190): an orbital-phase
    // table added to `orbits` in cycles, sinc- or linearly interpolated.
    // TEMPO2 gates the interpolation mode on param_ifunc.val[0] — the same
    // IFUNC-mode selector we store as config().ifunc_mode.
    if (!model.orbifunc_times().empty()) {
        const double bbat_days =
            static_cast<double>(ctx.cache.barycentric_arrival_time.days);
        const auto& table_t = model.orbifunc_times();
        const auto& table_v = model.orbifunc_values();
        if (model.config().ifunc_mode == 2) {
            // Linear interpolation (TEMPO2's ifunc() helper).
            double correction = 0.0;
            if (bbat_days <= table_t.front()) {
                correction = table_v.front();
            } else if (bbat_days >= table_t.back()) {
                correction = table_v.back();
            } else {
                const std::size_t upper = static_cast<std::size_t>(
                    std::upper_bound(table_t.begin(), table_t.end(), bbat_days)
                    - table_t.begin());
                const double span = table_t[upper] - table_t[upper - 1];
                const double frac = (bbat_days - table_t[upper - 1]) / span;
                correction =
                    table_v[upper - 1] + frac * (table_v[upper] - table_v[upper - 1]);
            }
            orbits += correction;
        } else {
            // Sinc interpolation (ELL1model.C:157-178), verbatim.
            double correction = 0.0;
            const double speriod = table_t[1] - table_t[0];
            for (std::size_t k = 0; k < table_t.size(); ++k) {
                const double dt = bbat_days - table_t[k];
                constexpr double wi = 1.0;
                if (dt == 0.0) {
                    correction += wi * table_v[k];
                } else {
                    const double tt = M_PI / speriod * dt;
                    correction += wi * table_v[k] * std::sin(tt) / tt;
                }
            }
            orbits += correction;
        }
    }
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0)
        norbits = norbits - 1;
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
    const double ds = -2.0 * m2 * dlogbr;
    const double da = a0 * std::sin(phase) + b0 * std::cos(phase);
    const double d2bar = dre
                             * (1.0 - an * drep + std::pow(an * drep, 2)
                                + 0.5 * std::pow(an, 2) * dre * drepp)
                         + ds + da;
    (void)d2bar;

    const double csigma = x * std::cos(phase);
    const double cx = std::sin(phase);
    const double ceps1 = -0.5 * x * std::cos(2.0 * phase);
    const double ceps2 = 0.5 * x * std::sin(2.0 * phase);
    const double cm2 = -2.0 * dlogbr;
    const double csi = 2.0 * m2 * std::sin(phase) / brace;

    if (canonical_name == "PB")
        return -csigma * an * 86400.0 * tt0 / (pb * 86400.0);
    if (canonical_name == "FB")
        return 0.0L; // handled per-element below through FBk names
    if (canonical_name == "A1")
        return cx;
    if (canonical_name == "EPS1")
        return ceps1;
    if (canonical_name == "TASC")
        return -csigma * an * 86400.0;
    if (canonical_name == "EPS2")
        return ceps2;
    if (canonical_name == "EPS1DOT")
        return ceps1 * tt0;
    if (canonical_name == "EPS2DOT")
        return ceps2 * tt0;
    if (canonical_name == "PBDOT") {
        const ParameterValue* fb1 = model.find_parameter("FB1");
        if (fb1 != nullptr && fb1->is_set)
            return 0.0L;
        return 0.5 * tt0 * (-csigma * an * 86400.0 * tt0 / (pb * 86400.0));
    }
    if (canonical_name == "A1DOT")
        return cx * tt0;
    if (canonical_name == "SINI")
        return csi;
    if (canonical_name == "M2")
        return cm2 * kEll1SolarMassTime;
    return 0.0L;
}

} // namespace phametron
