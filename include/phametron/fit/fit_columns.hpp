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
/// the requested canonical name (RAJ/DECJ/PMRA/PMDEC/PX).
double fit_column_std_position(const TimingModel& model,
                               const ToaCache& cache,
                               const std::string& canonical_name,
                               double x_days);

/// Binary-model derivative column: dispatches to the active model's
/// param>=0 branch (TEMPO2 t2FitFunc_binaryModels). Returns 0 when the
/// model has no derivative for that parameter.
long_double fit_column_binary(const TimingModel& model,
                              const ToaCache& cache,
                              const std::string& canonical_name,
                              double x_days);

} // namespace phametron
