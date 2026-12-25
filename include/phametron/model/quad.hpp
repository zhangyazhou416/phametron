#pragma once

// Quadrupole families — the QUAD polar function and the QIFUNC (quadrupolar
// interpolation-function) plus/cross tables.
//
// Par grammar (readParfile.C):
//   QUAD_OM <value> [flag] [err]   fundamental frequency (rad/s); the
//                                  param_quad_om gate (paramSet[0]) enables
//                                  the QUAD polar phase term; fitFlag 1 adds
//                                  4*nQuad columns (t2FitFunc_quad_om).
//   QUAD_POS <ra> <dec>            quadrupole direction (radians, raw).
//   QUAD_EPOCH <mjd>               epoch of the quadrupole signal.
//   QUAD<n> <aplus_r> <aplus_i> <across_r> <across_i>
//                                  4*nQuad amplitude rows (nQuad = max n).
//   SQIFUNC_p <mode> [flag] [err]  readValue into param_quad_ifunc_p (label
//                                  QIFUNC_p): 0/1/3 = GW-matrix geometric
//                                  factor, 2 = "Ryan's" geometric function.
//   SQIFUNC_c <mode> [flag] [err]  same for the cross term (QIFUNC_c).
//   QIFUNC_POS_p <ra> <dec>        source direction for the plus geometry.
//   QIFUNC_POS_c <ra> <dec>        source direction for the cross geometry.
//   QIFUNC_p<n> <T> <V> <E>        plus interpolation table rows.
//   QIFUNC_c<n> <T> <V> <E>        cross interpolation table rows.
//
// Residual phase (formResiduals.C):
//   QUAD polar (892-980): gate param_quad_om.paramSet[0].  For every k <
//     nQuad: phase += (res_r + res_i) * F0 with
//       res_r = (aplus_r[k]*resp + across_r[k]*resc) * sinl(w_g*(bbat-quadEpoch)*86400)
//       res_i = (aplus_i[k]*resp + across_i[k]*resc) * cosl(w_g*dt)
//     divided by 2 w_g (1 - cosTheta) (zero when 1-cosTheta == 0), w_g =
//     quad_om*(k+1); optional pulsar term when GW_PSR_DIST > 0.  The
//     response matrix is the same polarisation tensor as the GW blocks but
//     with the reference's double/long-double trig mix (cross terms use
//     double sin/cos).
//   QIFUNC (1652-1960): gate param_quad_ifunc_{p,c}.paramSet[0].  The
//     geometric factor quad_ifunc_geom_{p,c} is computed ONCE (whenever it
//     is still zero) from QIFUNC_POS_* and RAJ/DECJ (modes 0/1/3: the
//     plus/cross GW response divided by 2(1-cosTheta), mode 3: 1) or from
//     Ryan's geometric fitting function (mode 2).  phase += F0 * ival *
//     geom with ival = ifunc(T, V, sat, N).  Reference quirk replicated:
//     the mode-2 blocks add their own F0*ival*geom on top of the generic
//     block, so once the cached geometry is set each TOA contributes TWICE
//     (the very first TOA of a fresh model sees geom==0 in the generic
//     block and contributes once).
//
// Fit columns (t2fit_gw.C / t2fit_ifunc.C):
//   QUAD_OM  : 4*nQuad columns (element k: k%4 selects aplus_r / aplus_i /
//              across_r / across_i; k/4 selects the harmonic (k/4)+1).
//              Reference quirk: the t2FitFunc_quad_om assert on paramIndex
//              aborts for k>=1 (paramIndex is left at 0 by fillOneParameter-
//              FitInfo) — phametron implements the intended columns and does
//              not abort (DEVIATIONS #53).
//   QIFUNC_p : n table columns geom_plus * ifunc_basis(T, sat, N, k).
//   QIFUNC_c : n table columns geom_cross * ifunc_basis(T, sat, N, k).
//
// Constraints (readParfile.C:1410-1440; constraints.C):
//   CONSTRAIN QIFUNC_p / QIFUNC_p_offset / QIFUNC_p_F0F1 / QIFUNC_p_YEAR
//   (and the QIFUNC_c spellings) add the Poly order 0/1/2 and Year
//   order 0..5 rows (weights (T[k]-PEPOCH)^order and the annual f_order(x),
//   NO 1/N table weights — unlike IFUNC), multiplied by CONSTRAINT_EFACTOR.
//   CONSTRAIN AUTO adds the offset/F0/F1/RA|DEC/PMRA|PMDEC rows in the
//   reference's fit-flag group order.

#include "phametron/core/long_double.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/ifunc_table.hpp"

#include <string>
#include <vector>

namespace phametron {

class ParameterRegistry;
class TimingModel;
struct ToaInput;
struct ToaCache;
struct TimingContext;

/// Quadrupole polar-function state (reference psr->quad_* fields).
struct QuadState {
    double ra = 0.0;               ///< QUAD_POS right ascension (rad)
    double dec = 0.0;              ///< QUAD_POS declination (rad)
    double epoch = 0.0;            ///< QUAD_EPOCH (MJD)
    std::vector<double> aplus_r;   ///< QUAD<n> amplitudes (nQuad rows)
    std::vector<double> aplus_i;   ///< ... imaginary plus
    std::vector<double> across_r;  ///< ... real cross
    std::vector<double> across_i;  ///< ... imaginary cross
    std::vector<double> aplus_r_e; ///< fit errors (t2UpdateFunc_quad_om)
    std::vector<double> aplus_i_e;
    std::vector<double> across_r_e;
    std::vector<double> across_i_e;
};

/// Quadrupolar IFUNC state (reference psr->quad_ifunc* fields).
struct QuadIfuncState {
    IfuncState plus;      ///< quad_ifuncT/V/E_p (QIFUNC_p<n>)
    IfuncState cross;     ///< quad_ifuncT/V/E_c (QIFUNC_c<n>)
    double plus_ra = 0.0; ///< QIFUNC_POS_p
    double plus_dec = 0.0;
    double cross_ra = 0.0; ///< QIFUNC_POS_c
    double cross_dec = 0.0;
    /// Cached geometric factors (reference psr->quad_ifunc_geom_p/c, which
    /// are double fields).  They persist across TOAs and residual passes
    /// (computed only while zero); mutable because phase() runs under a
    /// const model.
    mutable double geom_plus = 0.0;
    mutable double geom_cross = 0.0;
};

/// QUAD polar-function phase contribution (cycles) for one TOA
/// (formResiduals.C:892-980). Zero unless the QUAD_OM gate is set.
long_double quad_polar_phase(const TimingModel& model, const ToaCache& cache);

/// QIFUNC_p / QIFUNC_c phase contribution (cycles) for one TOA
/// (formResiduals.C:1652-1960), including the cached geometric factors and
/// the reference's mode-2 double-count quirk.
long_double quad_ifunc_phase(const TimingModel& model, const ToaInput& toa);

/// One cell of the QUAD_OM fit column family (t2FitFunc_quad_om,
/// t2fit_gw.C:238-315). `k` = 0..4*nQuad-1.
double quad_om_fit_column(const TimingModel& model,
                          const ToaInput& toa,
                          const ToaCache& cache,
                          int k);

/// One cell of the QIFUNC_p (cross=false) / QIFUNC_c (cross=true) fit column
/// family (t2FitFunc_ifunc, t2fit_ifunc.C:29-48): geom * ifunc_basis(...).
double
quad_ifunc_fit_column(const TimingModel& model, const ToaInput& toa, bool cross, int k);

/// The phase component adding the QUAD polar and QIFUNC terms to phaseW.
class QuadComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "quad"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// Register QUAD_OM / QIFUNC_p (alias SQIFUNC_p) / QIFUNC_c (alias
/// SQIFUNC_c) descriptors.
void register_quad_descriptors(ParameterRegistry& registry);

/// Handle the QUAD_POS / QUAD_EPOCH / QUAD<n> / QIFUNC_POS_p / QIFUNC_POS_c
/// / QIFUNC_p<n> / QIFUNC_c<n> raw lines. Returns true when the line was
/// consumed.
bool apply_quad_line(const std::string& upper_name,
                     const std::string& raw_line,
                     TimingModel& model);

} // namespace phametron
