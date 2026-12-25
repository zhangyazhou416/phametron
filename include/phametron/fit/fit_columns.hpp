#pragma once

// Design-matrix column builders — TEMPO2 fit-variable conventions.
//
// Each builder reproduces one t2Fit_* derivative routine with the original
// scaled-variable conventions (the scalings are observable behaviour: they
// condition the solve and interact with TEMPO2's SVD cutoff).
//
// Reference conventions (verified against t2fit.C):
//   x    = bbat - PEPOCH (days)
//   F0 column:  x*86400/F0              (update: F0 -= val)
//   F1 column:  x^2/2                   (update: F1 -= F0*val/86400^2)
//   Fk column:  x^(k+1)/((k+1)!*scale), scale = 1e9 (k=2), 1e18 (3..9),
//               1e23 (k>=10, with the extra /11, /12... factors folded in)
//   position columns: t2FitFunc_stdPosition (seconds per radian)
//   binary columns: per-model param>=0 branches (seconds per model unit)

#include "phametron/core/long_double.hpp"
#include "phametron/fit/fitter.hpp"

namespace phametron {

class TimingModel;

/// Spin-frequency derivative column (t2FitFunc_stdFreq) for element k.
double fit_column_std_freq(const TimingModel& model, double x_days, int k);

/// Astrometric derivative columns (t2FitFunc_stdPosition) for one TOA.
/// `psr_position` is the PM-propagated unit vector; `earth_ssb` the
/// second-pass Earth state (light seconds). Returns the column value for
/// the requested canonical name (RAJ/DECJ/PMRA/PMDEC/PMRA2/PMDEC2/PX/DSHK).
double fit_column_std_position(const TimingModel& model,
                               const ToaCache& cache,
                               const std::string& canonical_name);

/// t2FitFunc_stdDm k = 0 (the constant DM column).
double fit_column_std_dm(const ToaCache& cache);

/// t2FitFunc_stdDm k >= 1 (DM1..DM9 derivative columns).
double fit_column_std_dm_k(const TimingModel& model,
                           const ToaInput& toa,
                           const ToaCache& cache,
                           int k);

/// t2FitFunc_stdCm: chromatic frequency power law times the DM-style
/// derivative series (k = 0 is CM, k >= 1 is CM1..CM9).
double fit_column_std_cm(const TimingModel& model,
                         const ToaInput& toa,
                         const ToaCache& cache,
                         int k);

// ---------------------------------------------------------------------------
// Table-driven column dispatch (t2fit.C fillFitInfo's param->derivative
// switch, table-shaped): every fitted parameter maps to one family, and
// every family is a per-row value function of the cell context.
// ---------------------------------------------------------------------------

/// Everything one design-matrix cell needs (the t2FitFunc_* signature).
struct ColumnContext {
    const TimingModel& model;      ///< full model (ranges, F0, binary)
    const ToaInput& toa;           ///< observer data (SAT for ranges)
    const ToaCache& cache;         ///< derived data (BAT, matches, vectors)
    const std::string& param_name; ///< canonical name of the column
    std::size_t observation_index; ///< position in the TOA sequence
    double x_days;                 ///< bbat - PEPOCH (days)
};

enum class ColumnFamily {
    Std,    ///< F*/RAJ/DECJ/PM*/PX/DSHK/DM/FD/FDDC/binary (t2FitFunc_std*)
    Jump,   ///< JUMP<k> (t2FitFunc_jump)
    FdJump, ///< FDJUMP<k> (t2FitFunc_fdjump)
    Dmx,    ///< DMX_<nnnn> (t2FitFunc_dmx)
    Glitch, ///< GLxxx_n (t2FitFunc_stdGlitch)
    Marker, ///< START/FINISH/ELONG family: range markers, never columns
};

/// Map a canonical parameter name to its column family.
ColumnFamily fit_column_family(const std::string& canonical_name);

/// One cell's column value.
double fit_column_value(ColumnFamily family, const ColumnContext& ctx);

} // namespace phametron
