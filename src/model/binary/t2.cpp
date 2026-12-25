// T2 binary orbit model — faithful port of TEMPO2 T2model.C (2026.10.1
// source): the "everything" model that dispatches internally to the DD or
// ELL1 delay shape, with extra post-Keplerian extensions.
//
// Evaluation order (T2model.C verbatim, per companion):
//   1. getKeplerian (PB/T0/TASC/ECC/OM/A1/EPS1/EPS2/SHAPMAX/KOM/KIN);
//   2. addKeplerianJumps: BPJEP_i jumps (bbat > epoch) modify torb, x,
//      ecc, omz and pb;
//   3. deriveKeplerian: an = 2 pi / pb (pb in seconds), sin/cos(kom);
//   4. getPostKeplerian: all parameter read-outs with unit conversions;
//   5. MTOT set -> calcGR: dr/dth/si/gamma/pbdot/a0/b0 from GR, and
//      omdot = xomdot + xk;
//   6. derivePostKeplerian: er = ecc*(1+dr), eth = ecc*(1+dth) — computed
//      BEFORE updateParameters (edot*tt0 is applied afterwards!);
//   7. ct = bbat - outer_delay/86400; tt0 = (ct - T0 or TASC)*86400;
//   8. updateParameters: ecc/x/eps1/eps2 with their time derivatives;
//   9. orbits with the (pbdot+xpbdot) and pb2dot terms;
//  10. computeU (sqrt-form initial guess, 1e-14 tolerance);
//  11. ECC branch: DD shape, Kopeikin terms when KIN & KOM & (PMRA|PMDEC)
//      set, SHAPMAX/DDS brace; ELL1 branch: ELL1 shape, Kopeikin terms,
//      FW10 Shapiro only when H3 is set together with STIG or H4;
//  12. d2bar with the onemecu==0 guard branch; torb -= d2bar;
//      outer_delay += d2bar.
//
// Multi-companion support (PB_2..PB_4, T0_2, A1_2, ECC_2/E_2, OM_2,
// PBDOT_2, XDOT_2, X2DOT_2): companions are evaluated outer-first with each
// outer companion's d2bar accumulated in outer_delay and subtracted from
// bbat (as days) before the inner companion's epoch — T2model.C's
// param==-1 loop. Parameter access is companion-indexed through
// t2_companion_parameter.
//
// Derivative branch (param != -1 in T2model.C): DD Eq. 62a–62k partials
// relative to each fitted parameter, multiplied by fac = 1 +
// inner_derivative_dT0 (the Doppler coupling of inner companions' T0
// derivatives, summed over com_inner < arr), plus the H3/H4/STIG/KOM/KIN
// and BPJ-jump derivatives. t2_derivative_seconds below is a verbatim port
// of that branch; T2Model::delay_derivative_seconds parses companion
// suffixes off the canonical parameter name.
//
// Reference: Damour & Deruelle 1986; Kopeikin 1995 (ApJ 439, L5) and 1996
// (ApJ 467, L93); Freire & Wex 2010, MNRAS 409, 199.

#include "phametron/model/binary/t2.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

namespace phametron {

namespace {

constexpr double kT2SolarMassTime = 4.925490947e-6;
constexpr double kT2Rad2Deg = 180.0 / M_PI;
constexpr double kT2PxConv = M_PI / 180.0 / 3600.0 * 1e-3; // mas -> rad
constexpr double kT2Aultsc = 499.00478364;
constexpr double kT2SpeedLight = 299792458.0;             // m/s (SPEED_LIGHT)
constexpr double kT2Pcm = 3.08568025e16;                  // one parsec in metres
constexpr double kT2Masyr2rads = 1.53628185004416045e-16; // mas/yr -> rad/s
constexpr int kT2MaxBpjJumps = 5;                         // TEMPO2 MAX_BPJ_JUMPS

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

/// TEMPO2 T2model.C calcDH: the FW10 harmonic Shapiro sum.
/// sel = 0: the Shapiro delay itself; sel = 3/4: derivatives for H3/H4.
double t2_calc_dh(double ae, double h3, double h4, int nharm, int sel)
{
    const double s = h4 / h3;
    const double first_h3 = -4.0 / 3.0 * std::sin(3.0 * ae);
    double second_h3 = 0.0;
    const double first_h4 = std::cos(4.0 * ae);
    double second_h4 = 0.0;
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
        second_h3 = -4.0 * dfsds * s * s;
        second_h4 = 4.0 * (fs + dfsds * s);
        sd5 = 4.0 * h4 * fs;
    }
    if (sel == 3) {
        return first_h3 + second_h3;
    }
    if (sel == 4) {
        return first_h4 + second_h4;
    }
    if (sel == 0) {
        return sd3 + sd4 + sd5;
    }
    return 0.0;
}

/// The outputs of T2model.C calcGR (GR-implied post-Keplerian parameters
/// when MTOT is set).
struct T2GrResult {
    double dr = 0.0;
    double dth = 0.0;
    double er = 0.0;
    double eth = 0.0;
    double xk = 0.0;
    double si = 0.0;
    double gamma = 0.0;
    double pbdot = 0.0;
    double a0 = 0.0;
    double b0 = 0.0;
};

/// TEMPO2 T2model.C calcGR: solves iteratively for the relative semi-major
/// axis and returns the GR relations. double precision verbatim.
void t2_calc_gr(double mtot,
                double m2,
                double x,
                double ecc,
                double an,
                double afac,
                double f0,
                T2GrResult& out)
{
    constexpr double arrtol = 1.0e-10;
    const double m1 = mtot - m2;
    if (mtot < 0) {
        PHAMETRON_THROW(ParFileError, "problem in DDGR model (mtot < 0)");
    }
    const double arr0 = std::pow(mtot / (an * an), 1.0 / 3.0);
    double arr = arr0;
    double arrold;
    do {
        arrold = arr;
        arr = arr0
              * std::pow(1.0 + (m1 * m2 / std::pow(mtot, 2) - 9.0) * 0.5 * mtot / arr,
                         2.0 / 3.0);
    } while (std::fabs((arr - arrold) / arr) > arrtol);
    arr = arr0
          * std::pow(1.0 + (m1 * m2 / std::pow(mtot, 2) - 9.0) * 0.5 * mtot / arr,
                     2.0 / 3.0);
    const double ar = arr * m2 / mtot;

    out.si = x / ar;
    out.xk = 3.0 * mtot / (arr * (1.0 - ecc * ecc));
    out.gamma = ecc * m2 * (m1 + 2.0 * m2) / (an * arr * mtot);
    out.pbdot =
        -(96.0 * 2.0 * M_PI / 5.0) * std::pow(an, 5.0 / 3.0)
        * std::pow(1.0 - std::pow(ecc, 2), -3.5)
        * (1.0 + (73.0 / 24.0) * std::pow(ecc, 2) + (37.0 / 96.0) * std::pow(ecc, 4)) * m1
        * m2 * std::pow(mtot, -1.0 / 3.0);
    out.dr =
        (3.0 * std::pow(m1, 2) + 6.0 * m1 * m2 + 2.0 * std::pow(m2, 2)) / (arr * mtot);
    out.er = ecc * (1.0 + out.dr);
    out.dth = (3.5 * m1 * m1 + 6.0 * m1 * m2 + 2.0 * m2 * m2) / (arr * mtot);
    out.eth = ecc * (1.0 + out.dth);

    const double a0aligned =
        an * ar / (2.0 * M_PI * f0 * (out.si) * (std::sqrt(1.0 - ecc * ecc)));
    out.a0 = afac * a0aligned;
    out.b0 = 0.0;
}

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

long_double
t2_companion_value_ld(const TimingModel& model, const std::string& base, int com)
{
    const ParameterValue* p = t2_companion_parameter(model, base, com);
    return (p != nullptr && p->is_set) ? p->value : 0.0L;
}

double t2_companion_value(const TimingModel& model, const std::string& base, int com)
{
    return static_cast<double>(t2_companion_value_ld(model, base, com));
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

/// getParameterValue link semantics for D_AOP: the par line `D_AOP PBDOT`
/// stores the text "PBDOT" and the AOP distance is derived from PBDOT,
/// PB, PMRA and PMDEC (tempo2Util.C getParameterValue).
double t2_daop_value(const TimingModel& model)
{
    const ParameterValue* p = model.find_parameter("D_AOP");
    if (p == nullptr || !p->is_set) {
        return 0.0;
    }
    long_double raw = p->value;
    if (normalize_param_name(p->text) == "PBDOT") {
        const long_double pbdot_v = model.numeric_or("PBDOT", 0.0L);
        const long_double pb_days = model.numeric_or("PB", 0.0L);
        const long_double pmra_v = model.numeric_or("PMRA", 0.0L) * kT2Masyr2rads;
        const long_double pmdec_v = model.numeric_or("PMDEC", 0.0L) * kT2Masyr2rads;
        raw = (pbdot_v * kT2SpeedLight
               / (pb_days * 86400.0 * (pmra_v * pmra_v + pmdec_v * pmdec_v)))
              / kT2Pcm;
    }
    return static_cast<double>(raw * 1e-3 / kT2PxConv);
}

/// Everything one companion evaluation produces (and the derivative branch
/// consumes). Mirrors the locals of T2model.C's per-companion body.
struct T2State {
    double d2bar = 0.0;
    double jump_torb = 0.0; ///< addKeplerianJumps contribution to torb

    bool have_ecc = false;
    bool have_eps1 = false;
    bool kopeikin_active = false;
    bool shapmax_set = false;
    bool have_daop = false;

    double pb = 0.0; ///< seconds
    double an = 0.0; ///< rad/s
    long_double tt0 = 0.0L;
    double x = 0.0;
    double ecc = 0.0;
    double eps1 = 0.0;
    double eps2 = 0.0;
    double phase = 0.0;
    double orbits = 0.0;
    double u = 0.0;

    double si = 0.0;
    double m2 = 0.0;
    double omdot = 0.0;
    double dpara = 0.0;
    double daop = 0.0;
    double ki = 0.0;   ///< radians
    double kom = 0.0;  ///< radians
    double pmra = 0.0; // rad/s
    double pmdec = 0.0;

    double pbdot = 0.0;
    double xpbdot = 0.0;
    double pb2dot = 0.0;
    double edot = 0.0;
    double xdot = 0.0;
    double x2dot = 0.0;
    double eps1dot = 0.0;
    double eps2dot = 0.0;

    double dr = 0.0;
    double dth = 0.0;
    double er = 0.0;
    double eth = 0.0;
    double gamma = 0.0;
    double a0 = 0.0;
    double b0 = 0.0;
    double shapmax = 0.0;
    double omz = 0.0;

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
    double dlogbr = 0.0;
    double sdds = 0.0;
    double dre = 0.0;
    double drep = 0.0;
    double drepp = 0.0;
    double anhat = 0.0;
    double ds = 0.0;
    double da = 0.0;

    // ELL1H Shapiro
    double h3 = 0.0;
    double h4 = 0.0;
    double stig = 0.0;
    double fs = 0.0;
    double lgf = 0.0;
    double lsc = 0.0;
    double true_anom = 0.0;
    int mode = -1;
    int nharm = 4;

    // Kopeikin
    long_double C = 0.0L;
    long_double S = 0.0L;
    long_double dk011 = 0.0L, dk012 = 0.0L, dk021 = 0.0L, dk022 = 0.0L;
    long_double dk031 = 0.0L, dk032 = 0.0L, dk041 = 0.0L, dk042 = 0.0L;
    long_double dk013 = 0.0L, dk014 = 0.0L, dk023 = 0.0L, dk024 = 0.0L;
    long_double dk033 = 0.0L, dk034 = 0.0L, dk043 = 0.0L, dk044 = 0.0L;
    long_double DAOP = 0.0L;
    long_double DSR = 0.0L;
    long_double DOP = 0.0L;
};

/// One companion's full evaluation — the body of T2model.C's companion loop
/// (without the companion/derivative testing). `ct_days` is
/// bbat - outer_delay/86400 (long double); `bbat_days` is used for the BPJ
/// jump epoch test.
T2State t2_companion_eval(const TimingModel& model,
                          const TimingContext& ctx,
                          int com,
                          long_double ct_days)
{
    T2State st;

    // --- getKeplerian read-outs -------------------------------------------
    const long_double pb_ld = t2_companion_value_ld(model, "PB", com);
    double pb = static_cast<double>(pb_ld * 86400.0L); // reference: val*SECDAY
    double omz = t2_companion_value(model, "OM", com);
    double x = t2_companion_value(model, "A1", com);
    double ecc_pre =
        t2_companion_set(model, "ECC", com)
            ? static_cast<double>(t2_companion_parameter(model, "ECC", com)->value)
            : 0.0;
    double eps1_pre = t2_companion_value(model, "EPS1", com);
    double eps2_pre = t2_companion_value(model, "EPS2", com);

    const long_double t0_ld = t2_companion_value_ld(model, "T0", com);
    const long_double tasc_ld = t2_companion_value_ld(model, "TASC", com);
    st.kom = t2_companion_value(model, "KOM", com) * M_PI / 180.0;
    st.ki = t2_companion_value(model, "KIN", com) * M_PI / 180.0;

    const bool have_ecc = t2_companion_set(model, "ECC", com);
    const bool have_eps1 = t2_companion_set(model, "EPS1", com);
    st.have_ecc = have_ecc;
    st.have_eps1 = have_eps1;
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

    // --- addKeplerianJumps (T2model.C): BPJEP_i jumps ----------------------
    {
        const long_double bbat_days = ctx.cache.barycentric_arrival_time.days;
        const long_double f0_ld = model.numeric_or("F0", 0.0L);
        for (int i = 0; i < kT2MaxBpjJumps; ++i) {
            const std::string idx = std::to_string(i + 1);
            const ParameterValue* bpjep = model.find_parameter("BPJEP_" + idx);
            if (bpjep == nullptr || !bpjep->is_set || !(bbat_days > bpjep->value)) {
                continue;
            }
            const auto bpj = [&model, &idx](const char* base) -> long_double {
                const ParameterValue* p =
                    model.find_parameter(std::string(base) + "_" + idx);
                return (p != nullptr && p->is_set) ? p->value : 0.0L;
            };
            st.jump_torb -= static_cast<double>(bpj("BPJPH") / f0_ld);
            x += static_cast<double>(bpj("BPJA1"));
            ecc_pre += static_cast<double>(bpj("BPJEC"));
            omz += static_cast<double>(bpj("BPJOM"));
            pb += static_cast<double>(bpj("BPJPB")) * 86400.0;
        }
    }

    if (!(pb > 0.0)) {
        PHAMETRON_THROW(ParFileError, "T2 model requires PB > 0 (got {})", pb);
    }
    const double an = 2.0 * M_PI / pb;

    // --- getPostKeplerian read-outs (unit conversions) --------------------
    double si = t2_companion_value(model, "SINI", com);
    if (si > 1.0) {
        // T2model.C getPostKeplerian writes the clamped value back into
        // param_sini.val[0] (the timing model is mutated during evaluation —
        // the fit then updates from the clamped value).
        si = 1.0;
        ParameterValue* sinip = const_cast<TimingModel&>(model).find_parameter("SINI");
        if (sinip != nullptr) {
            sinip->value = si;
        }
    }
    if (si < -1.0) {
        si = -1.0;
        ParameterValue* sinip = const_cast<TimingModel&>(model).find_parameter("SINI");
        if (sinip != nullptr) {
            sinip->value = si;
        }
    }
    double m2 =
        static_cast<double>(t2_companion_value_ld(model, "M2", com) * kT2SolarMassTime);
    const double mtot_ld_val = t2_companion_value_ld(model, "MTOT", com);
    const double mtot = static_cast<double>(mtot_ld_val * kT2SolarMassTime);
    double omdot = static_cast<double>(t2_companion_value_ld(model, "OMDOT", com)
                                       / (kT2Rad2Deg * 365.25 * 86400.0 * an));
    double gamma = t2_companion_value(model, "GAMMA", com);
    const double xdot = t2_companion_value(model, "A1DOT", com);
    const double x2dot = t2_companion_value(model, "A2DOT", com);
    const double xpbdot = t2_companion_value(model, "XPBDOT", com);
    double pbdot = t2_companion_value(model, "PBDOT", com);
    const double pb2dot = t2_companion_value(model, "PB2DOT", com);
    const double edot = t2_companion_value(model, "EDOT", com);
    const double pmra =
        static_cast<double>(t2_companion_value_ld(model, "PMRA", com) * M_PI
                            / (180.0 * 3600.0e3) / (365.25 * 86400.0));
    const double pmdec =
        static_cast<double>(t2_companion_value_ld(model, "PMDEC", com) * M_PI
                            / (180.0 * 3600.0e3) / (365.25 * 86400.0));
    const double dpara =
        static_cast<double>(t2_companion_value_ld(model, "PX", com) * kT2PxConv);
    const double daop = t2_daop_value(model);
    double dr = t2_companion_value(model, "DR", com);
    double dth = t2_companion_value(model, "DTH", com);
    double a0 = t2_companion_value(model, "A0", com);
    double b0 = t2_companion_value(model, "B0", com);
    const double xomdot = static_cast<double>(t2_companion_value_ld(model, "XOMDOT", com)
                                              / (an * kT2Rad2Deg * 365.25 * 86400.0));
    const double afac = t2_companion_value(model, "AFAC", com);
    const double eps1dot = t2_companion_value(model, "EPS1DOT", com);
    const double eps2dot = t2_companion_value(model, "EPS2DOT", com);
    const double shapmax = t2_companion_value(model, "SHAPMAX", com);
    const bool shapmax_set = t2_companion_set(model, "SHAPMAX", com);

    // --- MTOT set -> calcGR -------------------------------------------------
    if (t2_companion_set(model, "MTOT", com)) {
        T2GrResult gr;
        t2_calc_gr(mtot,
                   m2,
                   x,
                   ecc_pre,
                   an,
                   afac,
                   static_cast<double>(model.numeric_or("F0", 0.0L)),
                   gr);
        dr = gr.dr;
        dth = gr.dth;
        si = gr.si;
        gamma = gr.gamma;
        pbdot = gr.pbdot;
        a0 = gr.a0;
        b0 = gr.b0;
        omdot = xomdot + gr.xk;
    }
    // derivePostKeplerian: er/eth from ecc BEFORE updateParameters.
    const double er = ecc_pre * (1.0 + dr);
    const double eth = ecc_pre * (1.0 + dth);
    const double m1 = mtot - m2;
    (void)m1;

    // --- epoch: T0 preferred when set, else TASC --------------------------
    const bool have_t0 = t2_companion_set(model, "T0", com);
    if (!have_t0 && !have_eps1) {
        const ParameterValue* tasc = t2_companion_parameter(model, "TASC", com);
        if (have_ecc || tasc == nullptr || !tasc->is_set) {
            PHAMETRON_THROW(ParFileError,
                            "[T2] T0 or TASC needs to be set in the parameter file");
        }
    }
    const long_double t0_or_tasc = have_t0 ? t0_ld : tasc_ld;
    const long_double tt0 = (ct_days - t0_or_tasc) * 86400.0L;

    // --- updateParameters ------------------------------------------------
    double ecc = ecc_pre;
    double x_cur = x;
    double eps1 = eps1_pre;
    double eps2 = eps2_pre;
    ecc = static_cast<double>(static_cast<long_double>(ecc)
                              + static_cast<long_double>(edot) * tt0);
    x_cur = static_cast<double>(static_cast<long_double>(x_cur)
                                + static_cast<long_double>(xdot) * tt0
                                + 0.5 * static_cast<long_double>(x2dot) * tt0 * tt0);
    eps1 = static_cast<double>(static_cast<long_double>(eps1)
                               + static_cast<long_double>(eps1dot) * tt0);
    eps2 = static_cast<double>(static_cast<long_double>(eps2)
                               + static_cast<long_double>(eps2dot) * tt0);

    if (ecc < 0.0 || ecc > 1.0) {
        PHAMETRON_LOG_WARN("model.binary", "T2: eccentricity < 0, setting to 0");
        ecc = 0.0;
        if (com == 0) {
            ParameterValue* ecc_param_mut =
                const_cast<TimingModel&>(model).find_parameter("ECC");
            if (ecc_param_mut != nullptr) {
                ecc_param_mut->value = 0.0L;
            }
        }
    }

    const long_double ratio = tt0 / pb;
    const double orbits =
        static_cast<double>(ratio - 0.5 * (pbdot + xpbdot) * std::pow(ratio, 2)
                            - 1.0 / 6.0 * pb2dot * std::pow(ratio, 3));
    int norbits = static_cast<int>(orbits);
    if (orbits < 0.0) {
        norbits--;
    }
    const double phase = 2.0 * M_PI * (orbits - norbits);

    const bool kopeikin_active = t2_companion_set(model, "KIN", com)
                                 && t2_companion_set(model, "KOM", com)
                                 && (t2_companion_set(model, "PMRA", com)
                                     || t2_companion_set(model, "PMDEC", com));
    const bool have_daop =
        model.find_parameter("D_AOP") != nullptr && model.find_parameter("D_AOP")->is_set;

    // KOM-based (epoch-constant) omega basis vectors for the Kopeikin block
    // (T2model.C: sin_omega/cos_omega derive from param_kom, radians).
    const double sin_omega = std::sin(st.kom);
    const double cos_omega = std::cos(st.kom);
    const double ki = st.ki;

    long_double DAOP = 0.0L;
    long_double DSR = 0.0L;
    long_double DOP = 0.0L;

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
    double dlogbr = 0.0;
    double sdds = 0.0;
    double dre = 0.0;
    double drep = 0.0;
    double drepp = 0.0;
    double anhat = 0.0;
    double ds = 0.0;
    double da = 0.0;
    double u = 0.0;

    // Kopeikin terms storage/state
    long_double dk011 = 0.0L, dk012 = 0.0L, dk021 = 0.0L, dk022 = 0.0L;
    long_double dk031 = 0.0L, dk032 = 0.0L, dk041 = 0.0L, dk042 = 0.0L;
    long_double dk013 = 0.0L, dk014 = 0.0L, dk023 = 0.0L, dk024 = 0.0L;
    long_double dk033 = 0.0L, dk034 = 0.0L, dk043 = 0.0L, dk044 = 0.0L;
    long_double C_km = 0.0L;
    long_double S_km = 0.0L;

    // The KopeikinTerms body, as a lambda so both branches can call it.
    const auto kopeikin_terms = [&]() {
        const double sini = std::sin(ki);
        const double cosi = std::cos(ki);
        const double tani = sini / cosi;
        // KopeikinTerms overwrites its `si` argument with sin(ki).
        const double si_k = sini;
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
        if (have_daop) {
            dk011 = static_cast<long_double>(-x_cur / daop / si_k * delta_i0 * sin_omega);
            dk012 = static_cast<long_double>(-x_cur / daop / si_k * delta_j0 * cos_omega);
            dk013 = static_cast<long_double>(-x_cur / daop / si_k * delta_i0 * cos_omega);
            dk014 = static_cast<long_double>(x_cur / daop / si_k * delta_j0 * sin_omega);
            dk021 = static_cast<long_double>(x_cur / daop / tani * delta_i0 * cos_omega);
            dk022 = static_cast<long_double>(-x_cur / daop / tani * delta_j0 * sin_omega);
            dk023 = static_cast<long_double>(x_cur / daop / tani * delta_i0 * sin_omega);
            dk024 = static_cast<long_double>(x_cur / daop / tani * delta_j0 * cos_omega);
        } else {
            dk011 =
                static_cast<long_double>(-x_cur * dpara / si_k * delta_i0 * sin_omega);
            dk012 =
                static_cast<long_double>(-x_cur * dpara / si_k * delta_j0 * cos_omega);
            dk013 =
                static_cast<long_double>(-x_cur * dpara / si_k * delta_i0 * cos_omega);
            dk014 = static_cast<long_double>(x_cur * dpara / si_k * delta_j0 * sin_omega);
            dk021 = static_cast<long_double>(x_cur * dpara / tani * delta_i0 * cos_omega);
            dk022 =
                static_cast<long_double>(-x_cur * dpara / tani * delta_j0 * sin_omega);
            dk023 = static_cast<long_double>(x_cur * dpara / tani * delta_i0 * sin_omega);
            dk024 = static_cast<long_double>(x_cur * dpara / tani * delta_j0 * cos_omega);
        }
        dk031 = static_cast<long_double>(x_cur * tt0 / si_k * pmra * sin_omega);
        dk032 = static_cast<long_double>(x_cur * tt0 / si_k * pmdec * cos_omega);
        dk033 = static_cast<long_double>(x_cur * tt0 / si_k * pmra * cos_omega);
        dk034 = static_cast<long_double>(-x_cur * tt0 / si_k * pmdec * sin_omega);
        dk041 = static_cast<long_double>(x_cur * tt0 / tani * pmra * cos_omega);
        dk042 = static_cast<long_double>(-x_cur * tt0 / tani * pmdec * sin_omega);
        dk043 = static_cast<long_double>(-x_cur * tt0 / tani * pmra * sin_omega);
        dk044 = static_cast<long_double>(-x_cur * tt0 / tani * pmdec * cos_omega);
    };

    if (have_ecc) {
        // --- DD shape --------------------------------------------------------
        u = t2_compute_u(phase, ecc);
        su = std::sin(u);
        cu = std::cos(u);
        onemecu = 1.0 - ecc * cu;
        const double cae = (cu - ecc) / onemecu;
        const double sae = std::sqrt(1.0 - std::pow(ecc, 2)) * su / onemecu;
        ae = std::atan2(sae, cae);
        if (ae < 0.0) {
            ae = ae + 2.0 * M_PI;
        }
        ae = 2.0 * M_PI * orbits + ae - phase;
        omega = omz / kT2Rad2Deg + omdot * ae;
        sw = std::sin(omega);
        cw = std::cos(omega);
        sqr1me2 = std::sqrt(1.0 - std::pow(ecc, 2));
        cume = cu - ecc;

        if (kopeikin_active) {
            // KopeikinTerms + C/S + DAOP/DSR/DOP (T2model.C).
            kopeikin_terms();
            C_km = static_cast<long_double>(
                cw * (cu - er) - std::sqrt(1.0 - std::pow(eth, 2)) * sw * su);
            S_km = static_cast<long_double>(
                sw * (cu - er) + cw * std::sqrt(1.0 - std::pow(eth, 2)) * su);
            DAOP = (dk011 + dk012) * C_km - (dk021 + dk022) * S_km;
            DSR = (dk031 + dk032) * C_km + (dk041 + dk042) * S_km;
            DOP =
                dpara / kT2Aultsc / 2.0 * std::pow(x_cur, 2.0)
                * (std::pow(std::sin(ki), -2.0) - 0.5
                   + 0.5 * std::pow(ecc, 2.0)
                         * (1.0 + std::pow(sw, 2.0) - 3.0 / std::pow(std::sin(ki), 2.0))
                   - 2.0 * ecc * (std::pow(std::sin(ki), -2.0) - std::pow(sw, 2.0)) * cume
                   - sqr1me2 * 2.0 * sw * cw * su * cume
                   + 0.5
                         * (std::cos(2.0 * omega)
                            + std::pow(ecc, 2.0)
                                  * (std::pow(std::sin(ki), -2.0) + std::pow(cu, 2.0)))
                         * std::cos(2.0 * u));
        }

        if (shapmax_set) {
            sdds = 1.0 - std::exp(-1.0 * shapmax);
            brace = onemecu - sdds * (sw * cume + sqr1me2 * cw * su);
        } else {
            brace = onemecu - si * (sw * cume + sqr1me2 * cw * su);
        }

        da = a0 * (std::sin(omega + ae) + ecc * sw)
             + b0 * (std::cos(omega + ae) + ecc * cw);
        const double alpha = x_cur * sw;
        const double beta = x_cur * std::sqrt(1.0 - std::pow(eth, 2)) * cw;
        const double bg = beta + gamma;
        dre = alpha * (cu - er) + bg * su;
        drep = -alpha * su + bg * cu;
        drepp = -alpha * cu - bg * su;
        anhat = an / onemecu;
        dlogbr = std::log(brace);
        ds = -2.0 * m2 * dlogbr;
    } else {
        // --- ELL1 shape ------------------------------------------------------
        dre = x_cur
              * (std::sin(phase)
                 - 0.5 * (eps1 * std::cos(2.0 * phase) - eps2 * std::sin(2.0 * phase)));
        drep = x_cur * std::cos(phase);
        drepp = -x_cur * std::sin(phase);

        if (kopeikin_active) {
            // T2model.C ELL1 branch: S/C are the ELL1 shape sines/cosines.
            S_km = static_cast<long_double>(
                std::sin(phase)
                - 0.5 * (eps1 * std::cos(2.0 * phase) - eps2 * std::sin(2.0 * phase)));
            C_km = static_cast<long_double>(
                std::cos(phase)
                + 0.5 * (eps2 * std::cos(2.0 * phase) + eps1 * std::sin(2.0 * phase)));
            kopeikin_terms();
            DAOP = (dk011 + dk012) * C_km - (dk021 + dk022) * S_km;
            DSR = (dk031 + dk032) * C_km + (dk041 + dk042) * S_km;
        }

        brace = 1.0 - si * std::sin(phase);
        da = a0 * std::sin(phase) + b0 * std::cos(phase);
        anhat = an;
        ecc = 0.0;

        // FW10 Shapiro: reference gate is H3 set AND (STIG or H4 set).
        const ParameterValue* h3_param = model.find_parameter("H3");
        const ParameterValue* h4_param = model.find_parameter("H4");
        const ParameterValue* stig_param = model.find_parameter("STIG");
        const bool h3_set = h3_param != nullptr && h3_param->is_set;
        const bool h4_set = h4_param != nullptr && h4_param->is_set;
        const bool stig_set = stig_param != nullptr && stig_param->is_set;
        double h3 = h3_set ? static_cast<double>(h3_param->value) : 0.0;
        double h4 = h4_set ? static_cast<double>(h4_param->value) : 0.0;
        double stig = stig_set ? static_cast<double>(stig_param->value) : 0.0;
        int nharm = 4;
        int mode = -1;
        const ParameterValue* nharm_param = model.find_parameter("NHARM");
        if (h3_set && (stig_set || h4_set)) {
            if (h4_set) {
                if (nharm_param != nullptr && nharm_param->is_set) {
                    nharm = static_cast<int>(nharm_param->value);
                    if (nharm > 4) {
                        mode = 3;
                    } else {
                        mode = 2;
                    }
                }
                if (stig_set) {
                    PHAMETRON_LOG_WARN("model.binary",
                                       "you specified both H4 and STIG — ignoring STIG");
                }
                mode = 2;
            } else {
                if (nharm_param != nullptr && nharm_param->is_set) {
                    PHAMETRON_LOG_WARN("model.binary",
                                       "ELL1H — cannot use NHARM without H4");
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
                if (si > 1.0) {
                    si = 1.0;
                    ParameterValue* sinip =
                        const_cast<TimingModel&>(model).find_parameter("SINI");
                    if (sinip != nullptr) {
                        sinip->value = si;
                    }
                }
            } else if (mode == 2 || mode == 3) {
                si = 2.0 * h3 * h4 / (h3 * h3 + h4 * h4);
                m2 = std::pow(h3, 4.0) / std::pow(h4, 3.0);
                if (si > 1.0) {
                    si = 1.0;
                    ParameterValue* sinip =
                        const_cast<TimingModel&>(model).find_parameter("SINI");
                    if (sinip != nullptr) {
                        sinip->value = si;
                    }
                }
            }
            brace = 1.0 - si * std::sin(phase);
            dlogbr = std::log(brace);
            ecc = std::sqrt(eps1 * eps1 + eps2 * eps2);
            const double true_anom = phase;
            const double fs = 1.0 + stig * stig - 2.0 * stig * std::sin(true_anom);
            const double lgf = std::log(fs);
            const double lsc = lgf + 2.0 * stig * std::sin(true_anom)
                               - stig * stig * std::cos(2.0 * true_anom);
            if (mode == 0) {
                ds = -4.0 / 3.0 * h3 * std::sin(3.0 * true_anom);
            } else if (mode == 1) {
                ds = -2.0 * m2 * lsc;
            } else {
                ds = t2_calc_dh(true_anom, h3, h4, nharm, 0);
            }
            st.h3 = h3;
            st.h4 = h4;
            st.stig = stig;
            st.fs = fs;
            st.lgf = lgf;
            st.lsc = lsc;
            st.true_anom = true_anom;
            st.mode = mode;
            st.nharm = nharm;
        } else {
            dlogbr = std::log(brace);
            ds = -2.0 * m2 * dlogbr;
        }
    }

    // --- d2bar (Eq. 52) with the onemecu==0 guard branch --------------------
    double d2bar;
    if (onemecu != 0.0) {
        d2bar =
            static_cast<double>(dre
                                    * (1.0 - anhat * drep
                                       + 1.0 * std::pow(anhat, 2)
                                             * (std::pow(drep, 2) + 0.5 * dre * drepp
                                                - 0.5 * ecc * su * dre * drep / onemecu))
                                + 1.0 * (ds + da + DAOP + DSR + DOP));
    } else {
        d2bar = static_cast<double>(
            dre
                * (1.0 - anhat * drep
                   + 1.0 * std::pow(anhat, 2) * (std::pow(drep, 2) + 0.5 * dre * drepp))
            + 1.0 * (ds + da + DAOP + DSR + DOP));
    }

    // Fill the state.
    st.d2bar = d2bar;
    st.pb = pb;
    st.an = an;
    st.tt0 = tt0;
    st.x = x_cur;
    st.ecc = ecc;
    st.eps1 = eps1;
    st.eps2 = eps2;
    st.phase = phase;
    st.orbits = orbits;
    st.u = u;
    st.si = si;
    st.m2 = m2;
    st.omdot = omdot;
    st.dpara = dpara;
    st.daop = daop;
    st.pmra = pmra;
    st.pmdec = pmdec;
    st.pbdot = pbdot;
    st.xpbdot = xpbdot;
    st.pb2dot = pb2dot;
    st.edot = edot;
    st.xdot = xdot;
    st.x2dot = x2dot;
    st.eps1dot = eps1dot;
    st.eps2dot = eps2dot;
    st.dr = dr;
    st.dth = dth;
    st.er = er;
    st.eth = eth;
    st.gamma = gamma;
    st.a0 = a0;
    st.b0 = b0;
    st.shapmax = shapmax;
    st.shapmax_set = shapmax_set;
    st.omz = omz;
    st.sw = sw;
    st.cw = cw;
    st.su = su;
    st.cu = cu;
    st.onemecu = onemecu;
    st.ae = ae;
    st.omega = omega;
    st.sqr1me2 = sqr1me2;
    st.cume = cume;
    st.brace = brace;
    st.dlogbr = dlogbr;
    st.sdds = sdds;
    st.dre = dre;
    st.drep = drep;
    st.drepp = drepp;
    st.anhat = anhat;
    st.ds = ds;
    st.da = da;
    st.kopeikin_active = kopeikin_active;
    st.have_daop = have_daop;
    st.C = C_km;
    st.S = S_km;
    st.dk011 = dk011;
    st.dk012 = dk012;
    st.dk021 = dk021;
    st.dk022 = dk022;
    st.dk031 = dk031;
    st.dk032 = dk032;
    st.dk041 = dk041;
    st.dk042 = dk042;
    st.dk013 = dk013;
    st.dk014 = dk014;
    st.dk023 = dk023;
    st.dk024 = dk024;
    st.dk033 = dk033;
    st.dk034 = dk034;
    st.dk043 = dk043;
    st.dk044 = dk044;
    st.DAOP = DAOP;
    st.DSR = DSR;
    st.DOP = DOP;
    return st;
}

/// T2model.C's param!= -1 derivative branch, evaluated for companion `arr`
/// (0-based). `base` is the canonical (suffix-stripped) parameter name.
double t2_derivative_seconds(const TimingModel& model,
                             const TimingContext& ctx,
                             const std::string& base,
                             int arr)
{
    int n = t2_companion_count(model);
    if (n <= 0) {
        n = 1;
    }
    if (arr < 0 || arr >= n) {
        return 0.0;
    }
    const long_double bbat_days = ctx.cache.barycentric_arrival_time.days;
    double outer_delay = 0.0;

    for (int com = n - 1; com >= arr; --com) {
        const long_double ct_days =
            bbat_days - static_cast<long_double>(outer_delay / 86400.0);
        const T2State st = t2_companion_eval(model, ctx, com, ct_days);
        outer_delay += st.d2bar;
        if (com != arr) {
            continue;
        }

        // inner_derivative_dT0: sum over inner companions (com_inner < arr).
        double inner_derivative_dT0 = 0.0;
        for (int com_inner = 0; com_inner < arr; ++com_inner) {
            inner_derivative_dT0 +=
                t2_derivative_seconds(model, ctx, "T0", com_inner) / 86400.0;
        }

        double csigma = 0.0;
        double ce = 0.0;
        double cx = 0.0;
        double comega = 0.0;
        double cgamma = 0.0;
        double cm2 = 0.0;
        double csi = 0.0;
        double cshapmax = 0.0;
        double ceps1 = 0.0;
        double ceps2 = 0.0;

        if (st.have_ecc) {
            csigma = st.x * (-st.sw * st.su + st.sqr1me2 * st.cw * st.cu) / st.onemecu;
            ce = st.su * csigma - st.x * st.sw
                 - st.ecc * st.x * st.cw * st.su / st.sqr1me2;
            cx = st.sw * st.cume + st.sqr1me2 * st.cw * st.su;
            comega = st.x * (st.cw * st.cume - st.sqr1me2 * st.sw * st.su);
            cgamma = st.su;
            cm2 = -2.0 * st.dlogbr;
            if (st.shapmax_set) {
                cshapmax = 2.0 * st.m2 * (st.sw * st.cume + st.sqr1me2 * st.cw * st.su)
                           / st.brace * (1.0 - st.sdds);
            } else {
                csi = 2.0 * st.m2 * (st.sw * st.cume + st.sqr1me2 * st.cw * st.su)
                      / st.brace;
            }
        } else if (st.have_eps1) {
            csigma = st.x * std::cos(st.phase);
            cx = std::sin(st.phase);
            ceps1 = -0.5 * st.x * std::cos(2.0 * st.phase);
            ceps2 = 0.5 * st.x * std::sin(2.0 * st.phase);
            cm2 = -2.0 * st.dlogbr;
            csi = 2.0 * st.m2 * std::sin(st.phase) / st.brace;
        }

        const double fac = 1.0 + inner_derivative_dT0;
        const long_double tt0 = st.tt0;
        const double an = st.an;
        const double pb = st.pb;

        if (base == "PB") {
            return static_cast<double>((-csigma) * an * 86400.0 * tt0 / pb * fac);
        }
        if (base == "A1") {
            return cx * fac;
        }
        if (base == "ECC") {
            return ce * fac;
        }
        if (base == "EDOT") {
            return static_cast<double>(ce * tt0 * fac);
        }
        if (base == "OM") {
            return comega * fac;
        }
        if (base == "OMDOT") {
            return st.ae * comega / (an * 360.0 / (2.0 * M_PI) * 365.25 * 86400.0) * fac;
        }
        if (base == "T0") {
            return -csigma * an * 86400.0 * fac;
        }
        if (base == "PBDOT") {
            return static_cast<double>(
                0.5 * tt0 * ((-csigma) * an * 86400.0 * tt0 / (pb * 86400.0)) * fac);
        }
        if (base == "PB2DOT") {
            return static_cast<double>(1.0 / 6.0 * tt0 * tt0 * ((-csigma) * an * tt0 / pb)
                                       * fac);
        }
        if (base == "SINI") {
            return csi * fac;
        }
        if (base == "GAMMA") {
            return cgamma * fac;
        }
        if (base == "M2") {
            return cm2 * kT2SolarMassTime * fac;
        }
        if (base == "A1DOT") {
            return static_cast<double>(cx * tt0 * fac);
        }
        if (base == "A2DOT") {
            return static_cast<double>(0.5 * cx * tt0 * tt0 * fac);
        }
        if (base == "EPS1") {
            return ceps1 * fac;
        }
        if (base == "EPS1DOT") {
            return static_cast<double>(ceps1 * tt0 * fac);
        }
        if (base == "EPS2DOT") {
            return static_cast<double>(ceps2 * tt0 * fac);
        }
        if (base == "EPS2") {
            return ceps2 * fac;
        }
        if (base == "TASC") {
            return -csigma * an * 86400.0 * fac;
        }
        if (base == "SHAPMAX") {
            return cshapmax * fac;
        }
        if (base == "STIG") {
            return -2.0 * st.m2 / st.stig
                       * (1.0 - 3.0 * st.lgf - (1.0 - st.stig * st.stig) / st.fs)
                   + 2.0 * st.m2
                         * (4.0 * std::sin(st.true_anom)
                            - st.stig * std::cos(2.0 * st.true_anom));
        }
        if (base == "H3") {
            if (st.mode == 0 || st.mode == 2) {
                return -4.0 / 3.0 * std::sin(3.0 * st.true_anom);
            }
            if (st.mode == 1) {
                return -2.0 * st.lsc / std::pow(st.stig, 3.0);
            }
            if (st.mode == 3) {
                return t2_calc_dh(st.true_anom, st.h3, st.h4, st.nharm, 3);
            }
            return 0.0;
        }
        if (base == "H4") {
            if (st.mode == 2) {
                return std::cos(4.0 * st.true_anom);
            }
            return t2_calc_dh(st.true_anom, st.h3, st.h4, st.nharm, 4);
        }
        if (base == "KOM") {
            const double ckom =
                static_cast<double>(st.C * (st.dk033 + st.dk034 + st.dk013 + st.dk014)
                                    + st.S * (st.dk043 + st.dk044 + st.dk023 + st.dk024));
            return ckom;
        }
        if (base == "KIN") {
            double ckin = static_cast<double>(
                st.C / std::sin(st.ki) * (st.dk043 + st.dk044 + st.dk023 + st.dk024)
                - st.S / std::sin(st.ki) * (st.dk013 + st.dk014 + st.dk033 + st.dk034));
            if (st.have_ecc) {
                ckin += st.dpara / kT2Aultsc / 2.0 * std::pow(st.x, 2.0) * std::cos(st.ki)
                        * std::pow(std::sin(st.ki), -3.0)
                        * (std::pow(st.ecc, 2.0) * (3.0 - std::cos(2.0 * st.u))
                           + 4.0 * st.ecc * st.cume - 2.0);
            }
            return ckin;
        }

        // Binary parameter jumps (BPJPH/BPJA1/BPJEC/BPJOM/BPJPB).
        const ParameterValue* bpjep =
            model.find_parameter("BPJEP_" + std::to_string(arr + 1));
        if (bpjep != nullptr && bpjep->is_set && bbat_days > bpjep->value) {
            if (base == "BPJPH") {
                return 1.0 / static_cast<double>(model.numeric_or("F0", 0.0L));
            }
            if (base == "BPJA1") {
                return cx;
            }
            if (base == "BPJEC") {
                return ce;
            }
            if (base == "BPJOM") {
                return comega;
            }
            if (base == "BPJPB") {
                return static_cast<double>((-csigma) * an * 86400.0 * tt0
                                           / (pb * 86400.0));
            }
        }
        return 0.0;
    }
    return 0.0;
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
        const T2State st = t2_companion_eval(model, ctx, com, ct_days);
        torb += st.jump_torb;
        torb -= st.d2bar;
        outer_delay += st.d2bar;
    }
    return static_cast<long_double>(torb);
}

long_double T2Model::delay_derivative_seconds(const TimingContext& ctx,
                                              const std::string& canonical_name) const
{
    const TimingModel& model = ctx.model;

    // Split a companion-indexed suffix `_<n>` (n = 2..4 from the companion
    // descriptors; BPJ names carry `_<jump>` where jump index == companion
    // index in the reference's BPJEP.paramSet[arr] test).
    std::string base = canonical_name;
    int arr = 0;
    const std::size_t underscore = base.rfind('_');
    if (underscore != std::string::npos && underscore + 1 < base.size()) {
        const std::string suffix = base.substr(underscore + 1);
        bool all_digits = true;
        for (char c : suffix) {
            if (c < '0' || c > '9') {
                all_digits = false;
                break;
            }
        }
        if (all_digits) {
            const int n = std::stoi(suffix);
            if (n >= 1) {
                arr = n - 1;
                base = base.substr(0, underscore);
            }
        }
    }
    if (base == "E") {
        base = "ECC";
    } else if (base == "XDOT") {
        base = "A1DOT";
    } else if (base == "X2DOT") {
        base = "A2DOT";
    }
    return static_cast<long_double>(t2_derivative_seconds(model, ctx, base, arr));
}

} // namespace phametron
