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

#include <memory>
#include <string>
#include <vector>

namespace phametron::cli {

/// Whole-run option effects: log levels, -debug logging + residuals.dat,
/// -svdfit warning, -dcf error and the -f pair-count check.
/// Returns 0 to continue, otherwise the process exit code.
int prepare_run(Options& options);

/// -set <NAME> <value> tokens: overwrite value/prefit and mark the parameter
/// set. Returns the NITS iteration count (`-set NITS n`), default 1.
long long apply_set_tokens(TimingModel& model, const std::vector<std::string>& tokens);

/// -del, -filter, -pass, -modify, -select: mark TOAs deleted / rewrite
/// flags before the pipeline runs.
void apply_toa_selection(std::vector<ToaInput>& toas, const Options& options);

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

/// Log the prefit/postfit residual summary line (mean and rms, us).
void log_residual_summary(const std::vector<ToaInput>& toas,
                          const std::vector<ToaCache>& caches,
                          bool postfit);

/// Print the per-stage timing table collected by the last residual pass
/// (-tcheck): one line per stage with its elapsed milliseconds.
void print_stage_timings(const std::vector<StageTiming>& timings);

/// Write the requested output files: --resid, -residuals, --plot, -o,
/// -newpar and -writetim.
void write_outputs(const TimingModel& model,
                   const TimFile& tim,
                   const std::vector<ToaCache>& caches,
                   const Options& options);

} // namespace phametron::cli
