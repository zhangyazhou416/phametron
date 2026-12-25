// ELL1 binary orbit model — faithful port of TEMPO2 ELL1model.C.
//
// Precision note: ELL1model.C declares all variables as `double`; the port
// keeps double arithmetic throughout, rounding at the same assignments as
// the original.
//
// Reference: Lange, Camilo, Wex & Kramer 2001, MNRAS 326, 274.

#include "phametron/model/binary/ell1.hpp"
#include "phametron/model/ifunc_table.hpp"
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

/// ELL1model.C:152-200 ORBIFUNC orbital-phase table correction.
///
/// Reference gating and dispatch (verbatim): the block runs only when
/// the ORBIFUNC gate parameter is set (SORBIFUNC wrote param_orbifunc).
/// Then:
///   - param_ifunc.val[0] == 1 (SIFUNC 1): sinc interpolation over the
///     orbifunc table, long double, dt = bbat - T[k], speriod = T[1]-T[0];
///   - else param_orbifunc.val[0] == 2: linear interpolation via ifunc()
///     with the SAT argument;
///   - else param_orbifunc.val[0] == 0: step (first V[k] with
///     sat >= T[k]); the reference loop bound is psr.ifuncN - 1 (the
///     IFUNC table count — a reference quirk kept here: with no IFUNC
///     table the loop body never runs and the correction is zero);
///   - any other mode: no correction.
void ell1_apply_orbifunc(const TimingModel& model,
                         const TimingContext& ctx,
                         double& orbits)
{
    const ParameterValue* orbifunc = model.find_parameter("ORBIFUNC");
    if (orbifunc == nullptr || !orbifunc->is_set) {
        return;
    }
    const std::vector<double>& table_t = model.orbifunc_times();
    const std::vector<double>& table_v = model.orbifunc_values();
    if (table_t.size() < 2) {
        return;
    }
    const int ifunc_mode = model.config().ifunc_mode;
    const int orbifunc_mode = static_cast<int>(orbifunc->value);
    if (ifunc_mode == 1) {
        // Sinc interpolation (ELL1model.C:157-178), long double verbatim.
        const long double bbat = ctx.cache.barycentric_arrival_time.days;
        const std::size_t n = table_t.size();
        const long double speriod =
            static_cast<long double>(table_t[1]) - static_cast<long double>(table_t[0]);
        long double t1 = 0.0L;
        for (std::size_t k = 0; k < n; ++k) {
            const long double dt = bbat - static_cast<long double>(table_t[k]);
            if (dt == 0.0L) {
                t1 += static_cast<long double>(table_v[k]);
            } else {
                const long double tt = M_PI / speriod * dt;
                t1 += static_cast<long double>(table_v[k]) * std::sin(tt) / tt;
            }
        }
        orbits += static_cast<double>(t1);
    } else if (orbifunc_mode == 2) {
        // Linear interpolation via ifunc() with the SAT argument.
        std::vector<long_double> t_ld(table_t.begin(), table_t.end());
        std::vector<long_double> v_ld(table_v.begin(), table_v.end());
        const double ival =
            ifunc_sum(t_ld,
                      v_ld,
                      static_cast<long double>(ctx.input.site_arrival_time.days),
                      table_t.size());
        orbits += ival;
    } else if (orbifunc_mode == 0) {
        // No interpolation / step: reference loop bound is ifuncN - 1 (the
        // IFUNC table count); ival stays 0 unless a knot matched.
        const std::size_t ifunc_n = model.ifunc_table().t.size();
        double ival = 0.0;
        const double sat = static_cast<double>(ctx.input.site_arrival_time.days);
        for (std::size_t k = 0; k + 1 < ifunc_n; ++k) {
            if (k >= table_t.size()) {
                break;
            }
            if (sat >= table_t[k]) {
                ival = table_v[k];
                break;
            }
        }
        orbits += ival;
    }
}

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

    ell1_apply_orbifunc(model, ctx, orbits);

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

    ell1_apply_orbifunc(model, ctx, orbits);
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
