// T2-PTA binary orbit model — faithful port of TEMPO2 T2-PTAmodel.C
// (2026.10.1 source; the 2023.05.1 reference binary carries the same
// routine). All arithmetic is long double (the reference is longdouble
// throughout), matching the reference bit-for-bit on the golden fixtures.
//
// Structure (T2-PTAmodel.C verbatim):
//   - T0/ECC/PB/OM/A1 are required (reference exits with
//     "Must use ... in the binary model");
//   - iterative solve (do { ... } while (fabs(dDB) > 1e-14)):
//       * edot term in e = e0 + edot*dt;
//       * nval = 2 pi/pb + pi*pbdot*dt/pb/pb (PBDOT adds with + sign);
//       * orbits = nval/(2 pi)*dt; norbits = (int)orbits (truncation; -- when
//         orbits < 0); phase = 2 pi (orbits - norbits);
//       * computeU_PTA (the DD initial guess u = phase + e sin(phase)
//         (1 + e cos(phase)), Newton to 1e-14);
//       * Ae = 2 atan2((1+e)^2 tan(u/2), (1-e)^2), wrapped to [0, 2pi);
//       * kval = OMDOT * (pi/180) / (365.25*86400) / nval (0 without OMDOT);
//       * omega = OM*pi/180 + kval*Ae;
//       * Sval = sin(omega)(cos u - e) + cos(omega) sqrt(1-e^2) sin(u);
//       * x = A1 + A1DOT*dt; basicRoemer = x*Sval;
//       * Shapiro: KIN & M2 set -> -2 r log(1 - e cos u - s*(sin(omega)(cos u
//         - e) + sqrt(1-e^2) cos(omega) sin u)) with r = M2*SUNMASS,
//         s = sin(KIN), kin = KIN*pi/180 (note the reference uses the
//         UNCONVERTED `kin` only as angle radians after conversion);
//       * Kopeikin: PMRA & PMDEC & KIN & KOM set -> deltaSR (eq. 73) with
//         Cval and dt0 = (bbat - POSEPOCH)*86400; deltaAOP from the
//         psrPos/earth_ssb geometry (eq. 74) with PX mas -> rad;
//       * model = basicRoemer + deltaSB + deltaSR + deltaAOP;
//       * dDB = model - deltaB; deltaB = model; repeat until |dDB| <= 1e-14;
//   - delay returns -model (the reference's "Why negative sign?").
//
// Derivative branch (param != -1 in T2-PTAmodel.C): the DD Eq. 62a-62k
// partials for PB/PBDOT/A1/A1DOT/OM/OMDOT/KOM/KIN/M2/T0/ECC, with the
// reference's exact expressions (du_dpb omits the pbdot term; dD_de,
// dD_dT0 etc. as written; dD_dicho / dD_dm2 rely on deltaSB's r; the
// Kopeikin dD_dkom uses Cval/Sval; note the reference's `kval` derivation
// uses `nval*180/M_PI*365.25*SECDAY` for domega_domegaDot — kept verbatim).
//
// Reference: Damour & Deruelle 1986; Edwards, Hobbs & Manchester 2006;
// Kopeikin 1995/1996.

#include "phametron/model/binary/t2_pta.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>
#include <string>

namespace phametron {

namespace {

constexpr long_double kPtaSolarMass = 4.925490947e-6L; // T2-PTAmodel.C SUNMASS
constexpr long_double kPtaSecDay = 86400.0L;
constexpr long_double kPtaAultsc = 499.00478364L; // reference AULTSC (double)
constexpr int kPtaMaxIterations = 10000;

/// T2-PTAmodel.C's computeU (the DD-shaped initial guess). The reference's
/// Newton loop has no iteration cap; for an unphysical eccentricity
/// (|ecc| >= 1, e.g. a degenerate fit update) it never converges. Cap the
/// iterations and throw instead of spinning forever.
long_double pta_compute_u(long_double phase, long_double ecc)
{
    long_double u = phase + ecc * std::sin(phase) * (1.0L + ecc * std::cos(phase));
    long_double du;
    int iteration = 0;
    do {
        if (++iteration > kPtaMaxIterations) {
            PHAMETRON_THROW(ConvergenceError,
                            "T2-PTA model: Kepler equation failed to converge "
                            "after {} iterations (ecc = {})",
                            kPtaMaxIterations,
                            static_cast<double>(ecc));
        }
        du = (phase - (u - ecc * std::sin(u))) / (1.0L - ecc * std::cos(u));
        u += du;
    } while (std::fabs(du) > 1.0e-14L);
    return u;
}

struct PtaState {
    long_double t0 = 0.0L;
    long_double e0 = 0.0L;
    long_double edot = 0.0L;
    long_double e = 0.0L;
    long_double pb = 0.0L;
    long_double nval = 0.0L;
    long_double orbits = 0.0L;
    long_double phase = 0.0L;
    long_double u = 0.0L;
    long_double ae = 0.0L;
    long_double kval = 0.0L;
    long_double omega = 0.0L;
    long_double sval = 0.0L;
    long_double x = 0.0L;
    long_double basic_roemer = 0.0L;
    long_double delta_sb = 0.0L;
    long_double delta_sr = 0.0L;
    long_double delta_aop = 0.0L;
    long_double model = 0.0L;
    long_double dt = 0.0L;
    long_double pbdot = 0.0L;
    long_double a1dot = 0.0L;
    long_double kin = 0.0L;
    long_double kom = 0.0L;
    long_double pmra = 0.0L;
    long_double pmdec = 0.0L;
    long_double cval = 0.0L;
    long_double r = 0.0L;
    long_double s = 0.0L;
    long_double xval = 0.0L;
    long_double dt0 = 0.0L;
    bool have_omdot = false;
    bool have_kin = false;
    bool have_m2 = false;
    bool have_kom = false;
    bool have_kopeikin = false;
};

/// Evaluate T2_PTAmodel(psr, p, ipos, param=-1): the delay part. Returns the
/// reference's `model` (the iterative deltaB value) before the final negation.
PtaState pta_eval(const TimingModel& model, const TimingContext& ctx)
{
    PtaState st;

    const ParameterValue* t0p = model.find_parameter("T0");
    if (t0p == nullptr || !t0p->is_set) {
        PHAMETRON_THROW(ParFileError, "T2-PTA model requires T0 in the .par file");
    }
    st.t0 = t0p->value;

    const ParameterValue* eccp = model.find_parameter("ECC");
    if (eccp == nullptr || !eccp->is_set) {
        PHAMETRON_THROW(ParFileError, "T2-PTA model requires ECC in the .par file");
    }
    st.e0 = eccp->value;

    const ParameterValue* pbv = model.find_parameter("PB");
    if (pbv == nullptr || !pbv->is_set) {
        PHAMETRON_THROW(ParFileError, "T2-PTA model requires PB in the .par file");
    }
    const ParameterValue* omp = model.find_parameter("OM");
    if (omp == nullptr || !omp->is_set) {
        PHAMETRON_THROW(ParFileError, "T2-PTA model requires OM in the .par file");
    }
    const ParameterValue* a1p = model.find_parameter("A1");
    if (a1p == nullptr || !a1p->is_set) {
        PHAMETRON_THROW(ParFileError, "T2-PTA model requires A1 in the .par file");
    }

    const ParameterValue* edotp = model.find_parameter("EDOT");
    if (edotp != nullptr && edotp->is_set) {
        st.edot = edotp->value;
    } else {
        st.edot = 0.0L;
    }

    const ParameterValue* pbdotp = model.find_parameter("PBDOT");
    if (pbdotp != nullptr && pbdotp->is_set) {
        st.pbdot = pbdotp->value;
    }
    const ParameterValue* a1dotp = model.find_parameter("A1DOT");
    if (a1dotp != nullptr && a1dotp->is_set) {
        st.a1dot = a1dotp->value;
    }
    const ParameterValue* omdotp = model.find_parameter("OMDOT");
    st.have_omdot = omdotp != nullptr && omdotp->is_set;
    const ParameterValue* kinp = model.find_parameter("KIN");
    st.have_kin = kinp != nullptr && kinp->is_set;
    const ParameterValue* m2p = model.find_parameter("M2");
    st.have_m2 = m2p != nullptr && m2p->is_set;
    const ParameterValue* komp = model.find_parameter("KOM");
    st.have_kom = komp != nullptr && komp->is_set;
    const ParameterValue* pmrap = model.find_parameter("PMRA");
    const ParameterValue* pmdecp = model.find_parameter("PMDEC");
    const ParameterValue* posepochp = model.find_parameter("POSEPOCH");
    const bool have_kopeikin = pmrap != nullptr && pmrap->is_set && pmdecp != nullptr
                               && pmdecp->is_set && st.have_kin && st.have_kom;
    st.have_kopeikin = have_kopeikin;

    const long_double bbat = ctx.cache.barycentric_arrival_time.days;
    const long_double aultsc = kPtaAultsc;
    const long_double sunmass = kPtaSolarMass;

    long_double delta_b = 0.0L;
    long_double model_value = 0.0L;
    long_double basic_roemer = 0.0L;
    long_double u = 0.0L;
    long_double ae = 0.0L;
    long_double nval = 0.0L;
    long_double delta_sr = 0.0L;
    long_double delta_aop = 0.0L;
    long_double omega = 0.0L;
    long_double e = st.e0;
    long_double sval = 0.0L;
    long_double x = a1p->value;
    long_double delta_sb = 0.0L;
    long_double r = 0.0L;
    long_double s = 0.0L;
    long_double kin = 0.0L;
    long_double kom = 0.0L;
    long_double pmra = 0.0L;
    long_double pmdec = 0.0L;
    long_double cval = 0.0L;
    long_double dt = 0.0L;
    long_double dt0 = 0.0L;
    long_double kval = 0.0L;

    int iteration = 0;
    long_double ddb = 0.0L;
    do {
        if (++iteration > kPtaMaxIterations) {
            PHAMETRON_THROW(ConvergenceError,
                            "T2-PTA model: iterative bbat shift failed to converge "
                            "after {} iterations (last dDB = {})",
                            kPtaMaxIterations,
                            static_cast<double>(ddb));
        }
        const long_double tbbat = bbat - delta_b / kPtaSecDay;
        dt = (tbbat - st.t0) * kPtaSecDay;

        // Eccentricity (Eq. 64).
        e = st.e0 + st.edot * dt;

        // Eq. 61.
        const long_double pb = pbv->value * kPtaSecDay;
        nval = 2.0L * static_cast<long_double>(M_PI) / pb;
        if (pbdotp != nullptr && pbdotp->is_set) {
            nval += static_cast<long_double>(M_PI) * st.pbdot * dt / pb / pb;
        }

        const long_double orbits = nval / 2.0L / static_cast<long_double>(M_PI) * dt;
        int norbits = static_cast<int>(orbits);
        if (orbits < 0.0L) {
            norbits--;
        }
        const long_double phase = 2.0L * static_cast<long_double>(M_PI)
                                  * (orbits - static_cast<long_double>(norbits));

        // Eq. 56: solve for u.
        u = pta_compute_u(phase, e);

        // Eq. 58: true anomaly.
        const long_double one_plus_e = 1.0L + e;
        const long_double one_minus_e = 1.0L - e;
        ae = 2.0L
             * std::atan2(one_plus_e * one_plus_e * std::tan(u / 2.0L),
                          one_minus_e * one_minus_e);
        if (ae < 0.0L) {
            ae += 2.0L * static_cast<long_double>(M_PI);
        }

        // Eq. 63.
        if (st.have_omdot) {
            kval = omdotp->value * static_cast<long_double>(M_PI) / 180.0L
                   / (365.25L * kPtaSecDay) / nval;
        } else {
            kval = 0.0L;
        }

        // Eq. 62.
        omega = omp->value * static_cast<long_double>(M_PI) / 180.0L + kval * ae;

        // Eq. 65.
        sval = std::sin(omega) * (std::cos(u) - e)
               + std::cos(omega) * std::sqrt(1.0L - e * e) * std::sin(u);

        // Eq. 71 (x = A1 + A1DOT*dt).
        x = a1p->value;
        if (a1dotp != nullptr && a1dotp->is_set) {
            x += st.a1dot * dt;
        }

        // Eq. 70.
        basic_roemer = x * sval;

        // Shapiro delay (KIN + M2; reference uses KIN, not sin(i)).
        delta_sb = 0.0L;
        r = 0.0L;
        s = 0.0L;
        kin = st.have_kin ? kinp->value * static_cast<long_double>(M_PI) / 180.0L : 0.0L;
        if (st.have_kin && st.have_m2) {
            s = std::sin(kin);
            r = m2p->value * sunmass;
            delta_sb = -2.0L * r
                       * std::log(1.0L - e * std::cos(u)
                                  - s
                                        * (std::sin(omega) * (std::cos(u) - e)
                                           + std::sqrt(1.0L - e * e) * std::cos(omega)
                                                 * std::sin(u)));
        }

        // Kopeikin terms (Eqs. 73/74) when PMRA & PMDEC & KIN & KOM set.
        delta_sr = 0.0L;
        delta_aop = 0.0L;
        cval = 0.0L;
        dt0 = 0.0L;
        pmra = 0.0L;
        pmdec = 0.0L;
        kom = 0.0L;
        if (have_kopeikin) {
            const long_double posepoch =
                posepochp != nullptr && posepochp->is_set ? posepochp->value : 0.0L;
            dt0 = (bbat - posepoch) * kPtaSecDay;

            kom = komp->value * static_cast<long_double>(M_PI) / 180.0L;
            pmra = pmrap->value * static_cast<long_double>(M_PI) / (180.0L * 3600.0e3L)
                   / (365.25L * kPtaSecDay);
            pmdec = pmdecp->value * static_cast<long_double>(M_PI) / (180.0L * 3600.0e3L)
                    / (365.25L * kPtaSecDay);

            cval = std::cos(omega) * (std::cos(u) - e)
                   - std::sin(omega) * std::sqrt(1.0L - e * e) * std::sin(u);

            // Eq. 73.
            delta_sr =
                x * dt0
                * ((pmra * std::sin(kom) + pmdec * std::cos(kom)) * cval / std::sin(kin)
                   + (pmra * std::cos(kom) - pmdec * std::sin(kom)) * sval
                         / std::tan(kin));

            // Eq. 74 (DAOP).
            const long_double sin_delta = ctx.cache.psr_position[2];
            const long_double cos_delta = std::cos(std::asin(sin_delta));
            const long_double sin_alpha = ctx.cache.psr_position[1] / cos_delta;
            const long_double cos_alpha = ctx.cache.psr_position[0] / cos_delta;

            const long_double rdote1 = -ctx.cache.earth_ssb[0] / aultsc * sin_alpha
                                       + ctx.cache.earth_ssb[1] / aultsc * cos_alpha;
            const long_double rdote2 =
                -ctx.cache.earth_ssb[0] / aultsc * sin_delta * cos_alpha
                - ctx.cache.earth_ssb[1] / aultsc * sin_delta * sin_alpha
                + ctx.cache.earth_ssb[2] / aultsc * cos_delta;

            const long_double px = model.numeric_or("PX", 0.0L);
            const long_double pi_daop =
                px * static_cast<long_double>(M_PI) / 180.0L / 3600.0L * 1e-3L;
            delta_aop = -x * pi_daop
                        * ((rdote1 * std::sin(kom) + rdote2 * std::cos(kom)) * cval
                               / std::sin(kin)
                           + (rdote1 * std::cos(kom) - rdote2 * std::sin(kom)) * sval
                                 / std::tan(kin));
        }

        model_value = basic_roemer + delta_sb + delta_sr + delta_aop;
        ddb = model_value - delta_b;
        delta_b = model_value;
    } while (std::fabs(ddb) > 1.0e-14L);

    st.e = e;
    st.pb = pbv->value * kPtaSecDay;
    st.nval = nval;
    st.orbits = nval / 2.0L / static_cast<long_double>(M_PI) * dt;
    st.phase = 2.0L * static_cast<long_double>(M_PI)
               * (st.orbits
                  - static_cast<long_double>(static_cast<int>(st.orbits)
                                             - (st.orbits < 0.0L ? 1 : 0)));
    st.u = u;
    st.ae = ae;
    st.kval = kval;
    st.omega = omega;
    st.sval = sval;
    st.x = x;
    st.basic_roemer = basic_roemer;
    st.delta_sb = delta_sb;
    st.delta_sr = delta_sr;
    st.delta_aop = delta_aop;
    st.model = model_value;
    st.dt = dt;
    st.pbdot = st.pbdot;
    st.a1dot = st.a1dot;
    st.kin = kin;
    st.kom = kom;
    st.pmra = pmra;
    st.pmdec = pmdec;
    st.cval = cval;
    st.r = r;
    st.s = s;
    st.xval = x;
    st.dt0 = dt0;
    return st;
}

} // namespace

long_double T2PtaModel::delay_seconds(const TimingContext& ctx) const
{
    // T2_PTAmodel(psr, p, ipos, -1, 0): the reference returns -model.
    const PtaState st = pta_eval(ctx.model, ctx);
    return -st.model;
}

long_double T2PtaModel::delay_derivative_seconds(const TimingContext& ctx,
                                                 const std::string& canonical_name) const
{
    const TimingModel& model = ctx.model;
    const PtaState st = pta_eval(model, ctx);
    const std::string& param = canonical_name;
    const long_double e = st.e;
    const long_double u = st.u;
    const long_double ae = st.ae;
    const long_double nval = st.nval;
    const long_double pb = st.pb;
    const long_double x = st.xval;
    const long_double omega = st.omega;
    const long_double dt = st.dt;

    const long_double du_dpb = (-2.0L * static_cast<long_double>(M_PI) * dt / pb / pb)
                               / (1.0L - e * std::cos(u));
    const long_double du_dT0 =
        -2.0L * static_cast<long_double>(M_PI) / pb / (1.0L - e * std::cos(u));
    const long_double du_de = std::sin(u) / (1.0L - e * std::cos(u));
    // -ve sign in DDmodel.C
    const long_double du_dpdot =
        static_cast<long_double>(M_PI) * dt * dt / pb / pb / (1.0L - e * std::cos(u));

    // This seems odd (reference: `Ae/(nval*180.0/M_PI*365.25*SECDAY)`).
    const long_double domega_domegaDot =
        ae / (nval * 180.0L / static_cast<long_double>(M_PI) * 365.25L * kPtaSecDay);

    const long_double dD_da1 = std::sin(omega) * (std::cos(u) - e)
                               + std::cos(omega) * std::sqrt(1.0L - e * e) * std::sin(u);
    const long_double dD_de =
        -x * std::sin(omega) * std::sin(u) * du_de - x * std::sin(omega)
        - x * std::cos(omega) / std::sqrt(1.0L - e * e) * e * std::sin(u)
        + x * std::cos(omega) * std::sqrt(1.0L - e * e) * std::cos(u) * du_de;
    const long_double common =
        -x * std::sin(omega) * std::sin(u)
        + x * std::cos(omega) * std::sqrt(1.0L - e * e) * std::cos(u);
    const long_double dD_dT0 = common * du_dT0;
    const long_double dD_dpb = common * du_dpb;
    const long_double dD_dpdot = common * du_dpdot;
    const long_double dD_domega =
        x * (std::cos(u) - e) * std::cos(omega)
        - x * std::sqrt(1.0L - e * e) * std::sin(u) * std::sin(omega);
    const long_double dD_domegaDot = dD_domega * domega_domegaDot;

    // Currently only including the Shapiro term (T2-PTAmodel.C).
    const long_double dD_dm2 = st.r != 0.0L ? st.delta_sb / st.r : 0.0L;
    long_double dD_di = 0.0L;
    if (st.have_kin && st.have_m2) {
        const long_double brace =
            1.0L - e * std::cos(u)
            - st.s
                  * (std::sin(omega) * (std::cos(u) - e)
                     + std::sqrt(1.0L - e * e) * std::cos(omega) * std::sin(u));
        dD_di = -2.0L * st.r / brace
                * (-std::cos(st.kin)
                   * (std::sin(omega) * (std::cos(u) - e)
                      + std::sqrt(1.0L - e * e) * std::cos(omega) * std::sin(u)));
    }

    if (param == "KOM") {
        return x * st.dt0
               * (st.cval / std::sin(st.kin)
                      * (st.pmra * std::cos(st.kom) - st.pmdec * std::sin(st.kom))
                  + (st.sval / std::tan(st.kin)
                     * (-st.pmra * std::sin(st.kom) - st.pmdec * std::cos(st.kom))));
    }
    if (param == "PB") {
        return dD_dpb;
    }
    if (param == "PBDOT") {
        return dD_dpdot;
    }
    if (param == "A1") {
        return dD_da1;
    }
    if (param == "A1DOT") {
        return dD_da1 * dt;
    }
    if (param == "OM") {
        return dD_domega;
    }
    if (param == "OMDOT") {
        return dD_domegaDot;
    }
    if (param == "KIN") {
        return dD_di;
    }
    if (param == "M2") {
        return dD_dm2;
    }
    if (param == "T0") {
        return dD_dT0 * kPtaSecDay;
    }
    if (param == "ECC") {
        return dD_de;
    }
    return 0.0L;
}

} // namespace phametron
