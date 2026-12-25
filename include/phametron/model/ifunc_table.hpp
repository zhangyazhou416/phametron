#pragma once

// Tabulated-function families: IFUNC (phase interpolation table),
// DMMODEL (DM-offset table) and TEL_DX/DY/Z (telescope position tables).
//
// Par grammar (readParfile.C):
//   SIFUNC <mode>              1 = sinc, 2 = linear, 0 = step (stored)
//   IFUNC<n> <mjd> <val> <err> glued index (sscanf str+5); val in seconds;
//                              ifuncN = max n; weights default 1
//   DMMODEL <value>            enables the DM-offset table (param_dmmodel;
//                              also the CONSTRAIN AUTO gate: fitFlag)
//   DMOFF <mjd> <v> <err>      fills BOTH the DM and CM tables (CM = 0)
//   _DM <mjd> <v> <err>        DM table only
//   _CM <mjd> <v> <err>        CM table only
//   TEL_DX<n> <t> <v> <e>      telescope X-offset table (also _DY/_DZ)
//
// Residual injection:
//   IFUNC  -> phase (formResiduals.C:1592-1637): mode 1 sinc
//             t1 = sum_k V[k] sinc(pi (bbat-T[k]) / (T[1]-T[0])),
//             mode 2 linear = ifunc(T,V,sat,N) (piecewise linear with
//             edge clamping), mode 0 = last V[k] with T[k] <= sat;
//             phaseW += F0 * t1
//   DMMODEL-> dispersion (dm_delays.C:198): dmval = DM + ifunc(table, sat)
//             (replaces the DMX branch when DMMODEL is set)
//   TEL_DX -> observatory_earth[0] += interp (get_obsCoord.C:243-270):
//             selector val 0/1 = linear m*sat+c between bracketing points,
//             2 = the left table value
//
// Fit columns (t2fit_ifunc.C / t2fit_dmmodel.C / t2fit_stdFitFuncs.C):
//   IFUNC   : ifuncN columns, each = ifunc(T, sat, N, k) masked basis
//             (sinfunc(T, bat, k) in SIFUNC mode); update: V[k] -= val
//   DMMODEL : dmoffsDMnum DM columns dmf * basis with
//             dmf = 1/(DM_CONST (freqSSB/1e6)^2) + dmoffsCMnum CM columns
//             plain basis; updates: DM[k] += val, CM[k] = val
//   TEL_DX  : nTelDX columns posPulsar[xyz] * basis (satellite-specific;
//             the position residual path is ported, the fit columns are
//             deferred — DEVIATIONS #32)
//
// Constraints (CONSTRAIN AUTO / CONSTRAIN DMMODEL_MEAN / CONSTRAIN IFUNC_0):
//   one row per family over its columns (dmmodel_mean = the dmoffsDM
//   weights; ifunc_0 = weight * (T[k]-PEPOCH)^0); value = 0.

#include "phametron/core/long_double.hpp"
#include "phametron/model/component.hpp"

#include <string_view>
#include <vector>

namespace phametron {

class ParameterRegistry;
class TimingModel;
struct ToaInput;
struct ToaCache;
struct TimingContext;

/// IFUNC table state (ifuncT/ifuncV/ifuncE; ifuncN = T.size()).
struct IfuncState {
    std::vector<long_double> t; ///< table epochs (MJD)
    std::vector<long_double> v; ///< values (seconds)
    std::vector<long_double> e; ///< table errors
    /// ifunc_weights: parser default 1.0 per row; computeConstraintWeights
    /// resets them to 1/ifuncN when a fit carries constraints (textOutput.C
    /// writes this array to ifunc.dat).
    std::vector<long_double> weights;
};

/// DMMODEL DM/CM offset tables (dmoffsDM_* / dmoffsCM_*).
struct DmoffsState {
    std::vector<long_double> dm_mjd;
    std::vector<long_double> dm;
    std::vector<long_double> cm_mjd;
    std::vector<long_double> cm;
    std::vector<long_double> e_dm; ///< dmoffsDM_error
    std::vector<long_double> e_cm; ///< dmoffsCM_error
    /// dmoffsDM_weight / dmoffsCM_weight: parser default 1.0; reset to
    /// 1/nDM and 1/nCM by computeConstraintWeights when a fit has
    /// constraints (written to <PSR>.dm / <PSR>.cm).
    std::vector<long_double> dm_weights;
    std::vector<long_double> cm_weights;
};

/// One telescope-position offset table (t/v/e per axis).
struct TelOffsetAxis {
    std::vector<long_double> t;
    std::vector<long_double> v;
    std::vector<long_double> e;
};

/// TEL_DX/DY/Z tables (get_obsCoord.C's telDX/DY/Z arrays).
struct TelOffsetsState {
    TelOffsetAxis dx;
    TelOffsetAxis dy;
    TelOffsetAxis dz;
};

/// The masked linear-interpolation basis: ifunc(mjd, t, N, k) —
/// piecewise-linear between the bracketing table points with edge
/// clamping (ifunc.C:20-45).
double ifunc_basis(const std::vector<long_double>& mjd,
                   long double t,
                   std::size_t n,
                   std::size_t k);

/// The summed interpolation: ifunc(mjd, yoffs, t, N) with yoffs = v.
double ifunc_sum(const std::vector<long_double>& mjd,
                 const std::vector<long_double>& v,
                 long double t,
                 std::size_t n);

/// sinfunc: sinc(pi (bat - T[k]) / (T[1] - T[0])) (ifunc.C:47-56).
double sinfunc(const std::vector<long_double>& t, long double bat, std::size_t k);

/// The IFUNC phase contribution in cycles (formResiduals.C:1592-1637).
long_double ifunc_component_phase(const TimingModel& model,
                                  const ToaInput& toa,
                                  const ToaCache& cache);

/// The DMMODEL DM offset at a SAT: ifunc(dmoffsDM, sat) in pc/cm^3
/// (dm_delays.C:198), or NaN-equivalent 0 when the table is absent.
double dmmodel_offset_value(const TimingModel& model, double sat_days);

/// The TEL_DX/DY/Z interpolated offsets (get_obsCoord.C:243-310, satellite
/// branch): fills dx/dy/dz with the values to ADD to the observatory
/// position in light seconds (raw table values, no unit conversion).
void tel_offset_values(const TimingModel& model,
                       double sat_days,
                       double& dx,
                       double& dy,
                       double& dz);

/// readEphemeris.C:402-450: the TEL_DX/DY/DZ tables' linear interpolation
/// (selector mode ignored in this second application) added to earth_ssb
/// for every observation, satellites included.
void tel_offset_earth_ssb(const TimingModel& model,
                          double sat_days,
                          double& dx,
                          double& dy,
                          double& dz);

/// The phase component for the IFUNC table.
class IfuncComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "ifunc"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// The satellite clock-offset phase term (formResiduals.C:1584-1595):
/// when the STEL_CLK_OFFS gate is set, the first table interval
/// [T[j], T[j+1]) containing the BAT contributes V[j] * F0 cycles.
class ClockOffsComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "clk_offs"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// Register the DMMODEL descriptor (the gate parameter with its value).
void register_ifunc_table_descriptors(ParameterRegistry& registry);

/// The IFUNC<n>/DMOFF/_DM/_CM/TEL_DX<n>/... special-cased lines. Returns
/// true when the line belonged to a table family.
bool apply_table_line(const std::string& upper_name,
                      const std::string& raw_line,
                      TimingModel& model);

/// The satellite clock-offset table rows: STEL_CLK_OFFS<n> / TEL_CLK_OFFS<n>
/// `<T> <V> <E>` (readParfile.C:1579-1589, sscanf(str+12) glued index) and
/// the dead TEL_VX<n>/TEL_VY<n>/TEL_VZ<n> velocity rows (readParfile.C:
/// 1598-1650 — stored in the reference's telDX_vel arrays with no
/// consumer). Returns true when the line belonged to one of these families.
bool apply_clk_offs_line(const std::string& upper_name,
                         const std::string& raw_line,
                         TimingModel& model);

} // namespace phametron
