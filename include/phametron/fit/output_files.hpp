#pragma once

// Side output files written by TEMPO2's textOutput.C outside the main
// residuals/outpar files:
//   ifunc.dat        IFUNC table with its constraint weights
//   clockOffset.dat  STEL_CLK_OFFS satellite clock-offset table
//   telescopeXYZ.dat TEL_DX/DY/DZ telescope position offset tables
//   <PSR>.dm/.cm     DMMODEL DM/CM offset tables with errors and weights
//   global_covar.cvm correlation matrix + column headers of a -global fit
//   aplus_across.cvm QIFUNC_p/c covariance entries of a -global fit
// (aplus_t2.dat/across_t2.dat stay in the CLI with the other quadrupole
// outputs).
//
// Table weights mirror computeConstraintWeights (constraints.C:249-258):
// 1.0 from the parser until a fit with constraints resets them to 1/N
// (done in build_design_matrix).

#include "phametron/fit/fitter.hpp"

namespace phametron {

class TimingModel;

/// Write ifunc.dat, clockOffset.dat, telescopeXYZ.dat and <PSR>.dm/.cm for
/// one model into the current working directory (gated on each family's
/// parameter-set flag, like textOutput.C:539-640).
void write_parameter_table_outputs(const TimingModel& model);

/// Write global_covar.cvm for a solved -global fit (solve columns in
/// solve order) and, when the lead pulsar carries QIFUNC_p/c, the
/// aplus_across.cvm covariance entries (textOutput.C:1155-1228). Only the
/// lead pulsar (p==0) calls this; the reference writes both files once.
void write_global_covariance_outputs(const TimingModel& lead_model,
                                     const GlobalFitSolution& global);

} // namespace phametron
