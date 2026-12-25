#pragma once

// Linearised least-squares fitting — the TEMPO2 fit convention.
//
// TEMPO2 fits in a scaled-parameter space: each design-matrix column is the
// residual derivative wrt a *scaled* fit variable, and the matching update
// function converts the solved delta back to physical parameter units. The
// scaling is part of the observable behaviour (it conditions the SVD/QR and
// the SVD cutoff interacts with it), so Phametron replicates it column by
// column — see the per-parameter notes in fit_columns.hpp.
//
// Conventions verified against t2fit.C:
//   x    = bbat - PEPOCH (days)
//   y    = prefit residuals (seconds)
//   e    = toaErr * 1e-6 (seconds); whitening divides y and each row of the
//          design matrix by e
//   col 0 is the DC offset (all ones); TEMPO2 always fits it and reports it
//          as psr.offset but never applies it to the residuals
//   errors = sqrt(diag(covariance)) * sqrt(reduced chi-squared) when
//          rescaling is on (TEMPO2 fitMode == 0 default)

#include "phametron/core/long_double.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <string>
#include <vector>

namespace phametron {

/// One column of the design matrix: which parameter (canonical name) and,
/// for array parameters, which element.
struct FitColumn {
    std::string parameter_name; ///< canonical name ("F0", "PB", "RAJ", ...)
    int element = 0;            ///< element index for array parameters
    bool is_global = false;     ///< -global column (appended last per model)
    std::vector<double> values; ///< one entry per fitted TOA
};

/// The assembled linearised problem (unwhitened; the fitter whitens).
/// Rows [0, data_rows) are TOA rows (whitened by `errors` / the -dcf
/// cholesky factor); rows [data_rows, residuals.size()) are Gaussian-prior
/// constraint rows appended AFTER whitening (TEMPO2's TKfit augmented
/// assembly: unwhitened constraint equations with RHS `constraintValue`).
struct DesignMatrix {
    std::vector<FitColumn> columns;               ///< includes the DC-offset column 0
    std::vector<double> residuals;                ///< prefit residuals (seconds);
                                                  ///  constraint rows carry their RHS
    std::vector<double> errors;                   ///< toaErr * 1e-6 (seconds)
    std::vector<double> x_days;                   ///< bbat - PEPOCH (days) per row —
                                                  ///  the lag axis of the -dcf
                                                  ///  covariance function
    std::vector<std::size_t> observation_indices; ///< into the TOA sequence
    std::size_t data_rows = 0;                    ///< TOA rows; 0 = all rows are data
                                                  ///  (set by build_design_matrix)

    /// Number of TOA (whitenable) rows.
    std::size_t data_row_count() const
    {
        return data_rows == 0 ? residuals.size() : data_rows;
    }
};

/// Solved updates in the *scaled fit-variable* space plus per-column
/// uncertainties. Callers apply them through the update functions.
struct FitSolution {
    std::vector<double> updates;       ///< one per column
    std::vector<double> uncertainties; ///< one per column (rescaled)
    double chi_squared = 0;            ///< post-fit chi-squared
    unsigned int ndata = 0;
    unsigned int nparams = 0;
    /// Unscaled covariance matrix, row-major nparams x nparams (the
    /// reference's cvm before the sqrt(reduced chisq) rescale — TKfit.C
    /// writes it raw in -writeres cov.matrix). Empty when not available
    /// (e.g. the detangled per-model solution of a -global fit).
    std::vector<double> covariance;
};

/// Which least-squares solver to use (`-qrfit` vs `-svdfit`).
enum class SolverKind {
    Qr,  ///< Householder QR (default; fast, well-conditioned fits)
    Svd, ///< Golub-Reinsch SVD with a 1e-27 singular-value cutoff
};

/// Linear least squares by Householder QR on the whitened system.
/// (For the well-conditioned column scalings QR and SVD share the same
/// solution to double rounding — see docs/DEVIATIONS.md notes.)
FitSolution solve_least_squares_qr(const DesignMatrix& design, bool rescale_by_chisq);

/// Linear least squares by singular value decomposition — port of the
/// Golub-Reinsch SVD least-squares routine (bidiagonalisation + QR
/// iteration in long double, T2_SVD_TOL = 1e-27 cutoff, covariance from
/// V D^-2 V^T). Gives the minimum-norm solution on rank-deficient systems.
FitSolution solve_least_squares_svd(const DesignMatrix& design, bool rescale_by_chisq);

/// Generalised least squares (-dcf/-chol): the covariance file (plain DCF
/// layout, or a MODEL keyword script — see fit/covariance_model.cpp) gives
/// C(t_i - t_j) on integer-day lags; measurement errors go on the
/// diagonal; a Cholesky factor L whitens residuals and design matrix; the
/// whitened system is solved by the SVD routine above (TKfit's cholesky
/// path always uses the SVD solver). See fit/noise_model.hpp.
/// `row_sats`/`row_freqs_mhz` (fit-row order) enable the MODEL script's
/// MJD gating and cov2dm; `pulsar_name` feeds the script's PSR filter.
/// Throws ParFileError/FileNotFound for the file, ConvergenceError when the
/// covariance matrix is not positive definite.
FitSolution solve_least_squares_gls(const DesignMatrix& design,
                                    const std::string& covariance_file,
                                    bool rescale_by_chisq,
                                    const std::vector<double>& row_sats = {},
                                    const std::vector<double>& row_freqs_mhz = {},
                                    const std::string& pulsar_name = {});

/// Solve with the requested solver kind.
FitSolution
solve_least_squares(const DesignMatrix& design, bool rescale_by_chisq, SolverKind kind);

/// Robust reweighted least squares (port of TEMPO2 TKrobust.C, selected by
/// the par `ROBUST <mode>`): 'H' Huber, 'B' Bisquare, 'W' Welsch; any other
/// non-'0' char warns and falls back to Huber. Iterates the MAD scale
/// sigma = median(|resid|)/0.6745 with Huber reweighting until convergence
/// (|sigma_old - sigma| <= 1e-5, max 16 iterations), then does the final
/// reweighted solve and reports robust_chisq = sigma^2 n^2 sum_phi_sq /
/// sum_dphi^2. Uncertainties are sqrt(diag(cvm_loop) * robust_chisq/nfree)
/// when rescaling, where cvm_loop is the last Huber-loop solve covariance
/// (reference quirk: its outer `cvm` keeps the last loop iteration's matrix,
/// not the final robust-weight solve); the returned covariance is the first
/// plain-LS cvm (reference Ocvm = cvm_ls quirk).
FitSolution solve_least_squares_robust(const DesignMatrix& design,
                                       bool rescale_by_chisq,
                                       SolverKind kind,
                                       char robust_mode);

/// Assemble the design matrix + residual vector for the model's fitted
/// parameters (TEMPO2 t2Fit_getFitData + t2Fit_buildDesignMatrix port).
/// `caches` must come from a fresh prefit pipeline run (residuals ready).
/// Throws ParFileError when a fitted parameter has no derivative support.
/// Mutates the model: unset START/FINISH bounds are auto-filled with the
/// data span and written back (t2fit.C getFitData semantics).
DesignMatrix build_design_matrix(TimingModel& model,
                                 const std::vector<ToaInput>& toas,
                                 const std::vector<ToaCache>& caches);

/// Per-TOA jump matching (TEMPO2 preProcessSimple.C "CHECK JUMPS" port):
/// each JUMP condition is evaluated against the TOA; matches append
/// (jump_index 0-based, jumpScale) pairs to cache.jump_matches. SAT jumps
/// go to cache.sat_jump_matches.
void match_jumps(const TimingModel& model,
                 const std::vector<ToaInput>& toas,
                 std::vector<ToaCache>& caches);

/// Apply solved updates to the model (TEMPO2 update-function semantics:
/// per-parameter unit conversions and the F0 multiplicative form).
/// `write_diagnostics` mirrors the reference's writeResiduals&4: the
/// TempoNest Fourier update handlers emit tnred.meta / tnreddm.meta /
/// swgp.meta at k==0 on their SIN column (t2fit_nestlike.C:336-458).
void apply_parameter_updates(TimingModel& model,
                             const DesignMatrix& design,
                             const FitSolution& solution,
                             bool write_diagnostics = false);

/// One solve-order column of a global fit (the reference's
/// fitinfo.output.indexParam/indexCounter/indexPsr arrays). The output
/// global_covar.cvm header walks these in solve order:
/// `# jj indexParam indexCounter param_name GLOBAL|<pulsar>`.
struct GlobalFitColumn {
    std::string label;       ///< e.g. "param_f" (label_str[paramIndex])
    int index_param = -1;    ///< reference enum label numeric value
    int counter = 0;         ///< paramCounters entry
    bool is_global = false;  ///< true: indexPsr == -1 (printed as GLOBAL)
    std::string pulsar_name; ///< owning pulsar for local columns
};

/// Solve the multi-model (-global) fit: each design carries
/// [locals..., globals...] columns (the globals marked is_global, LAST per
/// model as in fillFitInfo); the solve matrix orders them [globals, model-0
/// locals, model-1 locals, ...] with rows concatenated per model (whitened
/// by each model's own errors; constraint rows appended raw). Returns the
/// solve-order solution plus, per model, the solve-column index of each of
/// its design columns (t2fit.C:356-534's detangling in reverse).
struct GlobalFitSolution {
    FitSolution solution;
    std::vector<std::vector<std::size_t>> model_column_map;
    /// Solve-order column metadata ([globals, model-0 locals, ...]).
    std::vector<GlobalFitColumn> columns;
};

GlobalFitSolution solve_global_fit(const std::vector<DesignMatrix>& designs,
                                   bool rescale_by_chisq,
                                   char robust = 0,
                                   const std::vector<std::string>& pulsar_names = {});

/// Postfit step of the TempoNest Fourier-GP fit (t2fit_postfit +
/// subtractTNPoly, t2fit.C:560-745): with TNsubtractPoly&1 (the default),
/// the polynomial projection of the accumulated red-noise realisation is
/// removed from F0/F1 (and the DM analogue from DM). Refits the standard
/// F0/F1/DM columns (+ a constant for the spin family) against the
/// realisation with the errors as weights, then applies the solution
/// through the ordinary update functions. Runs once per fit iteration,
/// after apply_parameter_updates.
void subtract_tn_poly(TimingModel& model,
                      const std::vector<ToaInput>& toas,
                      const std::vector<ToaCache>& caches,
                      bool write_diagnostics = false);

/// Dump the design matrix to a text file: one `i j value white` line per
/// cell, rows separated by blank lines (the `--dump-design` format).
void write_design_matrix(const DesignMatrix& design, const std::string& path);

/// Reference fit-variable label for one design-matrix column: the enum name
/// from tempo2.h's `enum label` (rendered with "param_" prefix, e.g.
/// "param_f") plus the element counter (t2fit.C fillFitInfo's
/// paramIndex/paramCounters, written by -writeres param.labels).
struct FitColumnLabel {
    std::string label; ///< e.g. "param_ZERO", "param_f", "param_JUMP"
    int counter = 0;   ///< element index / jump number / table entry
};
FitColumnLabel fit_column_label(const DesignMatrix& design, std::size_t column_index);

/// Numeric value of the reference tempo2.h `enum label` entry named by
/// `label` ("param_ZERO" -> 163, "param_f" -> 2, ...). Used by the
/// global_covar.cvm headers; -1 when the label is not a reference enum name.
int reference_param_label_index(const std::string& label);

/// The diagonal-whitened form of a design matrix (the non-GLS path):
/// data rows divided by `errors`, constraint rows passed through raw.
DesignMatrix whiten_design_diagonal(const DesignMatrix& design);

/// Write the -writeres diagnostic files for one pulsar's fit (TKfit.C's
/// writeResiduals block + t2fit.C's param.labels):
///   param.labels       `ip param_<enum> counter`
///   prefit.res         `i data white_data`
///   design.matrix      `i j raw_value white_value` (blank line per row)
///   constraints.matrix `ic j value` (blank line per row)
///   postfit.res        `i data-sum white_data-sum_w`
///   param.vals         `outP[i]` (%g)
///   cov.matrix         unscaled covariance (%g), when solution.covariance
///                      is populated
///   adesign.matrix     `i j value` whitened data + raw constraint rows
///                      (TKfit.C's QR acceleration branch, writeResiduals&2)
///   awhite.res         `i value` whitened data + constraint RHS
///   cvm.matrix         normalized lower triangle `%+.8f ` when `debug` and
///                      the solver exposed a covariance (TKfit's debugFlag)
/// `design` is the unwhitened system and `whitened` its whitened copy
/// (diagonal errors or the -dcf Cholesky factor). Files are written into
/// the current working directory, matching the reference.
void write_fit_diagnostic_files(const DesignMatrix& design,
                                const DesignMatrix& whitened,
                                const FitSolution& solution,
                                bool debug = false);

/// Write only param.labels (t2fit.C writes it before whitening; used by the
/// -global path where no per-pulsar diagnostic solve exists).
void write_param_labels_file(const DesignMatrix& design, const std::string& path);

/// Was anything fitted? (fitFlag parameters besides the implicit DC offset.)
bool has_fitted_parameters(const TimingModel& model);

} // namespace phametron
