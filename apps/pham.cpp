// pham — the Phametron command line front end.
//
// This file is the readable spine of the executable: the whole run is laid
// out here in order, one named call per step —
//
//   1. command line         cli.cpp: options → Options struct
//   2. model edits          -set / -fit / -nojump / -clock / -epoch / -tempo1
//   3. solar system         ephemeris open
//   4. residuals + fit      compute_residuals → build_design_matrix →
//                           solve_least_squares_qr → apply_parameter_updates
//   5. report + outputs     --trace, summary line, --resid / -residuals /
//                           --plot / -outpar / -writetim
//
// The implementation of each step lives in operations.cpp; the numerical
// work lives in the library. Compatibility matrix: docs/PARITY.md §9.

#include "cli.hpp"
#include "operations.hpp"

#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <CLI/CLI.hpp>

#include <cstdio>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr const char* kVersion = "0.1.0";

} // namespace

int main(int argc, char** argv)
{
    // --- 1. command line ---------------------------------------------------
    std::vector<std::string> rewritten;
    phametron::cli::rewrite_single_dash_options(argc, argv, rewritten);
    phametron::cli::init_logging();

    phametron::cli::Options options;
    CLI::App app{ "pham — pulsar timing engine (Phametron)" };
    phametron::cli::configure_cli(app, options);
    if (argc < 2) {
        std::printf("%s\n", app.help().c_str());
        return 0;
    }
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }
    if (options.version) {
        std::printf("pham %s (Phametron: pulsar timing engine)\n", kVersion);
        return 0;
    }
    if (options.par_tim.empty()) {
        std::printf("%s\n", app.help().c_str());
        return 1;
    }
    if (const int status = phametron::cli::prepare_run(options); status != 0) {
        return status;
    }

    // --- one run per -f par tim pair ---------------------------------------
    int failures = 0;
    for (std::size_t i = 0; i + 1 < options.par_tim.size(); i += 2) {
        try {
            phametron::TimingModel model = phametron::read_par_file(options.par_tim[i]);
            phametron::TimFile tim = phametron::read_tim_file(options.par_tim[i + 1]);

            // --- 2. TOA selection + model edits (preProcess) ---------------
            phametron::cli::apply_toa_selection(tim.toas, options);
            const long long nits =
                phametron::cli::apply_set_tokens(model, options.set_tokens);
            phametron::cli::apply_fit_selection(model, options);
            phametron::cli::apply_model_overrides(model, tim, options);

            // --- 3. solar system ephemeris ---------------------------------
            std::unique_ptr<phametron::Ephemeris> ephemeris =
                phametron::cli::open_ephemeris(model, options.ephemeris_override);

            // --- 4. residuals + linearised fit loop ------------------------
            model.config().weighted_fit = options.weighted;
            model.config().all_glitch_fit = options.allglitch;
            const bool do_fit = !options.nofit && phametron::has_fitted_parameters(model);
            std::vector<phametron::ToaCache> caches;
            std::vector<phametron::StageTiming> timings; // filled when -tcheck
            if (do_fit) {
                for (long long iteration = 0; iteration < nits; ++iteration) {
                    // residuals at the current model
                    caches = phametron::compute_residuals(model,
                                                          tim.toas,
                                                          ephemeris.get(),
                                                          options.trace_index);
                    // linearised design matrix (derivatives wrt each fit parameter)
                    const phametron::DesignMatrix design =
                        phametron::build_design_matrix(model, tim.toas, caches);
                    if (!options.design_dump_path.empty() && iteration == nits - 1) {
                        phametron::cli::dump_design_matrix(design,
                                                           options.design_dump_path);
                    }
                    // least-squares solve (-svdfit selects the SVD solver)
                    // + parameter update
                    const phametron::SolverKind solver = options.svdfit
                                                             ? phametron::SolverKind::Svd
                                                             : phametron::SolverKind::Qr;
                    const phametron::FitSolution solution =
                        phametron::solve_least_squares(design,
                                                       !options.norescale,
                                                       solver);
                    phametron::apply_parameter_updates(model, design, solution);
                }
                // post-fit residuals at the updated parameters
                caches =
                    phametron::compute_residuals(model,
                                                 tim.toas,
                                                 ephemeris.get(),
                                                 options.trace_index,
                                                 options.tcheck ? &timings : nullptr);
                phametron::cli::log_fit_result(tim.toas, caches, nits);
            } else {
                // prefit residuals only (-nofit or nothing to fit)
                caches =
                    phametron::compute_residuals(model,
                                                 tim.toas,
                                                 ephemeris.get(),
                                                 options.trace_index,
                                                 options.tcheck ? &timings : nullptr);
            }

            // --- 5. report + outputs ---------------------------------------
            if (options.tcheck) {
                phametron::cli::print_stage_timings(timings);
            }
            phametron::cli::print_trace(options.trace_index, tim.toas, caches);
            phametron::cli::log_residual_summary(tim.toas, caches, do_fit);
            phametron::cli::write_outputs(model, tim, caches, options);
        } catch (const phametron::Error&) {
            ++failures; // PHAMETRON_THROW already logged the message at error level
        }
    }

    phametron::log::flush();
    return failures > 0 ? 1 : 0;
}
