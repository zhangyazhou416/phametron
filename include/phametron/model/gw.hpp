#pragma once

// Gravitational-wave model family — the single-source (GW_SINGLE/CGW_FREQ),
// memory (GWM_*), cosmic-string (GWCS_*) and burst (GWB_*) phase terms of
// the reference's formResiduals.C (the "phaseW" GW blocks) plus their par
// parsing (readParfile.C:1445-1549).
//
// All models share the GW response matrix built from the pulsar direction
// (RAJ/DECJ) and the source direction (lambda, beta):
//
//   e^+_ij (plus) and e^x_ij (cross) polarisation tensors, contracted with
//   the pulsar unit vector n: resp = n^T e^+ n, resc = n^T e^x n, divided
//   by 2(1 - cosTheta) (the finite-distance response) — each block applies
//   its own normalisation exactly as the reference does.
//
// Models (reference order / gates):
//   GW_SINGLE (or CGW_FREQ): continuous-wave source
//     GW_OMEGA = GW_SINGLE value, GW_POSITION / GW_APLUS / GW_ACROSS /
//     GW_EPOCH / GW_PSR_DIST; CGW_H0/COSINC/ANGPOL/MC for the circular
//     binary variant (CGW_FREQ value).
//   GWM_AMP (single-amplitude memory): GWM_POSITION / GWM_EPOCH / GWM_PHI /
//     GWM_DPHASE; phaseW += scale * AMP * F0 * dt + DPHASE with the
//     reference's own d/a/m vector construction.
//   GWM_A1 + GWM_A2 (two-amplitude): phaseW += F0*dt*(A1*geom_p + A2*geom_c).
//   GWCS_A1 (+ GWCS_A2): cosmic-string burst over a width GWCS_WIDTH;
//     piecewise extra1/extra2 polynomials.
//   GWB_A1 + GWB_A2: Gaussian burst with GWB_WIDTH.
//   GWECC: eccentric binary black hole (Vikram Ravi's GWsim.C eccRes port).
//     GWECC_AMP (fit flag stored, residual-only), GWECC_POSITION, GWECC_E,
//     GWECC_MASS m1 m2, GWECC_INC, GWECC_THETA_NODES, GWECC_NODES_ORIENTATION,
//     GWECC_THETA_0, GWECC_ORBITAL_PERIOD (yr), GWECC_Z, GWECC_DIST (Mpc),
//     GWECC_EPOCH (MJD), GWECC_PSR_DIST (kpc), GWECC_PSRTERM (0 Earth only,
//     1 Earth+pulsar, 2 pulsar only). The eccentric-orbit evolution is a
//     sequential RK4 integration whose state (prev_p/e/a/epoch/theta for
//     both the Earth and the pulsar term) carries from TOA to TOA within
//     one residual pass — see gwecc_phase_cycles().
//
// Notes:
//   * The reference's per-TOA debug printf in the single-amplitude GWM
//     block ("%s scale = ...") is not emitted (it would pollute stdout).
//   * The reference's GWM single-amplitude block prefers RAJ/DECJ element 1
//     (aSize 2, "GW work") when set; phametron keeps one position per
//     pulsar and always uses element 0 (DEVIATIONS #39).
//   * GWECC's own debug printfs (initial angles, coreshift "Have time",
//     "Have pert", coalescence banner) are not emitted.
//   * GWECC_AMP has no fit derivative in the reference either (t2fit.C
//     case param_gwecc only appends a column with a null derivative), so a
//     fitted GWECC_AMP errors in the design matrix.
//   * GWECC phase is accumulated in the pipeline (stage_gwecc_phase), not
//     in GwComponent::phase, because it needs the sequential state and the
//     previous residual pass's residuals (obsn.residual in eccRes).

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"

#include <array>
#include <vector>

namespace phametron {

class ParameterRegistry;
class TimingModel;

/// The GW model state (reference psr fields: gwsrc_*, cgw_*, gwm_*,
/// gwcs_*, gwb_*). The `*_set` flags mirror the reference's paramSet[].
struct GwState {
    // --- GW_SINGLE / CGW_FREQ -------------------------------------------------
    bool gwsingle_set = false; ///< GW_SINGLE given (value = omega_g, rad/s)
    double gwsingle = 0;
    bool cgw_set = false; ///< CGW_FREQ given
    double cgw = 0;
    double gwsrc_ra = 0, gwsrc_dec = 0;            ///< GW_POSITION
    double gwsrc_aplus_r = 0, gwsrc_aplus_i = 0;   ///< GW_APLUS
    double gwsrc_across_r = 0, gwsrc_across_i = 0; ///< GW_ACROSS
    double gwsrc_epoch = 0, gwsrc_psrdist = 0;     ///< GW_EPOCH / GW_PSR_DIST
    double cgw_h0 = 0, cgw_cosinc = 0, cgw_angpol = 0, cgw_mc = 0;

    // --- GWM (memory) ---------------------------------------------------------
    std::array<double, 2> gwm_amp{}; ///< GWM_AMP/GWM_A1 (0), GWM_A2 (1)
    std::array<bool, 2> gwm_amp_set{};
    double gwm_epoch = 0;
    double gwm_raj = 0, gwm_decj = 0; ///< GWM_POSITION
    double gwm_phi = 0;               ///< GWM_PHI
    double gwm_dphase = 0;            ///< GWM_DPHASE

    // --- GWCS (cosmic string) -------------------------------------------------
    std::array<double, 2> gwcs_amp{}; ///< GWCS_A1 (0), GWCS_A2 (1)
    std::array<bool, 2> gwcs_amp_set{};
    double gwcs_raj = 0, gwcs_decj = 0; ///< GWCS_POSITION
    double gwcs_epoch = 0;
    double gwcs_width = 0; ///< days

    // --- GWB (burst) ----------------------------------------------------------
    std::array<double, 2> gwb_amp{}; ///< GWB_AMP/GWB_A1 (0), GWB_A2 (1)
    std::array<bool, 2> gwb_amp_set{};
    double gwb_raj = 0, gwb_decj = 0; ///< GWB_POSITION
    double gwb_epoch = 0;
    double gwb_width = 0; ///< days

    // --- GWECC (eccentric binary) ---------------------------------------------
    bool gwecc_set = false;             ///< GWECC_AMP given (param_gwecc paramSet)
    double gwecc_amp = 0;               ///< GWECC_AMP (phase scale)
    double gwecc_ra = 0, gwecc_dec = 0; ///< GWECC_POSITION
    double gwecc_e = 0;                 ///< GWECC_E
    double gwecc_m1 = 0, gwecc_m2 = 0;  ///< GWECC_MASS (solar masses)
    double gwecc_inc = 0;               ///< GWECC_INC
    double gwecc_theta_nodes = 0;       ///< GWECC_THETA_NODES
    double gwecc_nodes_orientation = 0; ///< GWECC_NODES_ORIENTATION
    double gwecc_theta_0 = 0;           ///< GWECC_THETA_0
    double gwecc_orbital_period = 0;    ///< GWECC_ORBITAL_PERIOD (years)
    double gwecc_redshift = 0;          ///< GWECC_Z
    double gwecc_distance = 0;          ///< GWECC_DIST (Mpc)
    double gwecc_epoch = 0;             ///< GWECC_EPOCH (MJD)
    double gwecc_psrdist = 0;           ///< GWECC_PSR_DIST (kpc)
    int gwecc_pulsar_term_on = 0;       ///< GWECC_PSRTERM (0/1/2)
};

/// The GWECC phaseW contribution (cycles) for every TOA, evaluated in TOA
/// order with the reference's sequential RK4 state (GWsim.C eccRes). The
/// state starts fresh on each call (i == 0 initialization from the GWECC
/// parameters), so call this once per residual pass. `previous_residuals`
/// supplies obsn[].residual as seen by eccRes (the previous pass's residual
/// in seconds; zeros/null on the first pass). Returns one value per TOA
/// (zeros when GWECC is not set).
std::vector<long_double>
gwecc_phase_cycles(const TimingModel& model,
                   const std::vector<struct ToaInput>& toas,
                   const std::vector<struct ToaCache>& caches,
                   const std::vector<Seconds>* previous_residuals);

/// GWECC phaseW (cycles) for one synthetic reference-phase observation
/// appended AFTER the real TOA sequence (REFPHS TZR): the RK4 state is
/// advanced through every real TOA exactly as gwecc_phase_cycles does and
/// then one more eccRes call is made at `extra_sat_days` (the TZR SAT) with
/// `extra_residual` (the TZR observation's residual from the previous pass,
/// 0 on the first pass — the reference appends the TZR obs at the end of
/// obsn[] and its loop carries the state through it).
long_double gwecc_tzr_phase_cycles(const TimingModel& model,
                                   const std::vector<struct ToaInput>& toas,
                                   const std::vector<struct ToaCache>& caches,
                                   const std::vector<Seconds>* previous_residuals,
                                   double extra_sat_days,
                                   long_double extra_residual);

/// One design-matrix cell of the GW fit columns (t2fit_gw.C's
/// t2FitFunc_gwm_amp / _gwcs_amp / _gwsingle): `name` is the parameter
/// keyword (GWM_AMP/GWM_A1/GWM_A2, GWCS_A1/GWCS_A2, GW_SINGLE with
/// `element` 0..3 for the four aplus/across components).
double gw_fit_column(const TimingModel& model,
                     const struct ToaInput& toa,
                     const struct ToaCache& cache,
                     const std::string& name,
                     int element);

/// The phase component adding all active GW terms to phaseW (cycles).
class GwComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "gw"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// Handle the GW par keywords (GWM_*, GWCS_*, GWB_*, GW_*, CGW_*; any
/// GWECC_* errors loudly as not ported). Called from the par reader's
/// dispatch before the registry lookup because the two-value lines
/// (positions, GW_APLUS/GW_ACROSS) and the element-indexed amplitude lines
/// (GWM_A1/A2, GWCS_A1/A2, GWB_A1/A2) do not fit the one-value descriptor
/// shape. Returns true when the line belonged to the GW family.
bool apply_gw_line(const std::string& upper_name,
                   const std::string& raw_line,
                   TimingModel& model);

/// The model's GW state (TimingModel owns it; defined in timing_model.cpp).
GwState& gw_state(TimingModel& model);
const GwState& gw_state(const TimingModel& model);

} // namespace phametron
