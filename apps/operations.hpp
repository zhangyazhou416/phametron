#pragma once

// pham operations — the implementation behind each named step in
// apps/pham.cpp. pham.cpp reads as the pipeline (model edits → residuals →
// design matrix → QR solve → parameter update → reports → outputs); this
// header is the vocabulary it calls.

#include "cli.hpp"

#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/plugin/plugin_manager.hpp"
#include "phametron/predict/chebyshev.hpp"
#include "phametron/predict/polyco.hpp"

#include <memory>
#include <string>
#include <vector>

namespace phametron::cli {

/// Whole-run option effects: log levels, -debug logging + residuals.dat and
/// the -f pair-count check.
/// Returns 0 to continue, otherwise the process exit code.
int prepare_run(Options& options);

/// -set <NAME> <value> tokens: overwrite value/prefit and mark the parameter
/// set. Returns the NITS iteration count (`-set NITS n`), default 1.
long long apply_set_tokens(TimingModel& model, const std::vector<std::string>& tokens);

/// -del, -filter, -pass plus par TOFFSET phase/time offsets: pre-process
/// TOA selection and time offsets (preProcessSimple2 order).
void apply_toa_selection(const TimingModel& model,
                         std::vector<ToaInput>& toas,
                         const Options& options);

/// Fold the EFAC/EQUAD noise families into the TOA errors (preProcess's
/// position: after -filter/-pass, before -modify/-select).
void apply_noise_inflation(const TimingModel& model, std::vector<ToaInput>& toas);

/// -modify, -select: rewrite flags / apply the selection file
/// (preProcessSimple2/3 position in the pre-process chain).
void apply_toa_modifications(std::vector<ToaInput>& toas, const Options& options);

/// Merge a -global parameter file into an already-built model: every line
/// applies through the read_par_file path; lines with fit flag 2 mark
/// globally-fitted parameters (readParfileGlobal semantics).
void merge_global_par(phametron::TimingModel& model,
                      const std::string& path,
                      bool strict_unknown = false);

/// Parse the -polyco argument string
/// "MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ" (getInputs.C:206-208).
phametron::PolycoSpec parse_polyco_spec(const std::string& spec_text);

/// Parse the -pred argument string
/// "sitename mjd1 mjd2 freq1 freq2 ntimecoeff nfreqcoeff seg_length(s)"
/// (tempo2.C:439-453). Odd coefficient counts are bumped to even (the
/// reference's "Adjusting ... must be even" behaviour); seg_length is
/// converted seconds -> days.
phametron::PredictorSpec parse_predictor_spec(const std::string& spec_text);

/// Sort the TOA sequence ascending in SAT — the permanent obsn reordering
/// the reference engine performs once before a -dcf cholesky fit
/// (sortToAs, guarded by psr.sorted). Fit rows, out.tim and residuals.dat
/// all come out in this order.
void sort_toas_by_sat(std::vector<ToaInput>& toas);

/// -fit <NAME> (create with value 0 when unset) and -nofit (clear every fit).
void apply_fit_selection(TimingModel& model, const Options& options);

/// -nojump, -clock, -clkdir, -epoch and -tempo1 (or par EPHVER < 5) edits.
void apply_model_overrides(TimingModel& model,
                           const TimFile& tim,
                           const Options& options);

/// Open the solar system ephemeris (par EPHEM or the -ephemeris override).
/// Returns nullptr when unavailable: '@'-only datasets still work without it.
std::unique_ptr<Ephemeris> open_ephemeris(TimingModel& model,
                                          const std::string& override_name);

/// Write the design matrix in the --dump-design text format and log it.
void dump_design_matrix(const DesignMatrix& design, const std::string& path);

/// Log the post-fit RMS line after the fit loop.
void log_fit_result(const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    long long nits);

/// Print the --trace report of one TOA (when --trace was requested).
void print_trace(long long trace_index,
                 const std::vector<ToaInput>& toas,
                 const std::vector<ToaCache>& caches);

/// Print the --list report: loaded parameters plus an observation /
/// ephemeris / extra-delay table (pham-format counterpart of the
/// reference's displayParameters; see docs/DEVIATIONS.md). `caches` may be
/// empty, in which case the per-TOA tables are omitted.
void print_parameter_listing(const TimingModel& model,
                             const std::vector<ToaInput>& toas,
                             const std::vector<ToaCache>& caches);

/// Log the prefit/postfit residual summary line (mean and rms, us).
void log_residual_summary(const std::vector<ToaInput>& toas,
                          const std::vector<ToaCache>& caches,
                          bool postfit);

/// Print the per-stage timing table collected by the last residual pass
/// (-tcheck): one line per stage with its elapsed milliseconds.
void print_stage_timings(const std::vector<StageTiming>& timings);

/// Print built-in and discovered runtime plugins (--list-plugins).
void print_plugins(const Options& options);

/// Print extended help (-H): environment variables and plugin list.
void print_help_extra(const Options& options);

/// Print the residual pipeline stage order (--print-pipeline).
void print_pipeline();

/// Render one pulsar's result as a JSON object (--format json).
std::string format_json_result(const TimingModel& model,
                               const TimFile& tim,
                               const std::vector<ToaCache>& caches,
                               bool fitted);

/// Global-fit output context: present for every pulsar of a -global
/// session. Only the first model carries the solved covariance (the
/// reference writes global_covar.cvm / aplus_across.cvm only when p==0).
struct GlobalOutputContext {
    const phametron::GlobalFitSolution* solution = nullptr;
    bool first_model = false;
};

/// Build the plugin fit snapshot (covariance + TEMPO2 matrix display labels)
/// for one solved design/solution pair.
phametron::PluginFitInfo make_fit_snapshot(const TimingModel& model,
                                           const DesignMatrix& design,
                                           const FitSolution& solution);

/// Build the per-model fit snapshot of a -global solve: global columns first
/// (as in the reference matrix plugin), then this model's local columns.
phametron::PluginFitInfo make_global_fit_snapshot(const TimingModel& model,
                                                  const DesignMatrix& design,
                                                  const GlobalFitSolution& global,
                                                  std::size_t model_index);

/// Write the requested output files: --resid, -residuals, --plot, -o,
/// -newpar, -writetim, the textOutput side files (ifunc.dat,
/// clockOffset.dat, telescopeXYZ.dat, <PSR>.dm/.cm, aplus_t2/across_t2),
/// and — with a global context — global_covar.cvm / aplus_across.cvm.
/// `prefit_residual_seconds` (when non-null and sized to the TOA sequence)
/// supplies TEMPO2's obsn.prefitResidual to plugins (general2 `{pre}`).
/// `fit` (when non-null) supplies the pham_fit_info_v1 snapshot (matrix).
void write_outputs(TimingModel& model,
                   TimFile& tim,
                   std::vector<ToaCache>& caches,
                   const Options& options,
                   const GlobalOutputContext* global = nullptr,
                   const std::vector<long double>* prefit_residual_seconds = nullptr,
                   const phametron::PluginFitInfo* fit = nullptr,
                   const Ephemeris* ephemeris = nullptr,
                   int batch_index = 0,
                   int batch_count = 1,
                   const std::string& par_path = "",
                   const std::string& tim_path = "");

} // namespace phametron::cli
