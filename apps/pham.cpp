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
#include "phametron/fit/noise_model.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/predict/chebyshev.hpp"
#include "phametron/predict/polyco.hpp"

#include "internal/log_macros.hpp"

#include <CLI/CLI.hpp>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace {

constexpr const char* kVersion = "0.1.0";

phametron::TimFile read_tim_for_options(const phametron::cli::Options& options,
                                        const std::string& path)
{
    if (options.jbo) {
        return phametron::read_jbo_tim_file(path);
    }
    return phametron::read_tim_file(path);
}

bool has_fitted_fjump_parameter(const phametron::TimingModel& model)
{
    for (const auto& [name, parameter] : model.parameters()) {
        if (parameter.is_fitted && name.rfind("JUMP", 0) == 0
            && name.find_first_not_of("0123456789", 4) == std::string::npos) {
            return true;
        }
    }
    return false;
}

} // namespace

int main(int argc, char** argv)
{
    // Keep the original command line for -reminder (the reference records
    // argv before any option parsing).
    const std::vector<std::string> original_args(argv + 1, argv + argc);

    // --- 1. command line ---------------------------------------------------
    // (single-dash option rewriting happens after graphical-plugin detection
    // below so plugin-specific options are not claimed by pham options)
    std::vector<std::string> rewritten;
    phametron::cli::init_logging();

    phametron::cli::Options options;
    CLI::App app{ "pham — pulsar timing engine (Phametron)" };
    phametron::cli::configure_cli(app, options);

    // Detect -gr/-gr2 early: reference-style graphical plugin invocations mix
    // plugin options (e.g. -g out.ps/cps, -xplot 7, -plot 1, -us) with pham
    // options on the same command line. Split them before CLI11 sees them so
    // short pham options (e.g. -o/-f) cannot swallow plugin tokens.
    bool graphical_plugin_mode = false;
    std::string graphical_name;
    for (std::size_t i = 0; i < original_args.size(); ++i) {
        const std::string& token = original_args[i];
        if (token == "-gr" || token == "--gr" || token == "-gr2" || token == "--gr2") {
            graphical_plugin_mode = true;
            if (i + 1 < original_args.size()) {
                graphical_name = original_args[i + 1];
            }
            break;
        }
        if (token.rfind("--gr=", 0) == 0) {
            graphical_plugin_mode = true;
            graphical_name = token.substr(5);
            break;
        }
        if (token.rfind("-gr=", 0) == 0) {
            graphical_plugin_mode = true;
            graphical_name = token.substr(4);
            break;
        }
    }

    std::vector<std::string> graphical_pham_args;
    if (graphical_plugin_mode) {
        // Option metadata from CLI11: names and expected argument counts.
        std::map<std::string, const CLI::Option*> long_opts;
        std::map<std::string, const CLI::Option*> short_opts;
        for (const CLI::Option* option : app.get_options()) {
            for (const std::string& name : option->get_lnames()) {
                long_opts[name] = option;
            }
            for (const std::string& name : option->get_snames()) {
                short_opts[name] = option;
            }
        }
        bool next_is_plugin_value = false;
        for (std::size_t idx = 0; idx < original_args.size(); ++idx) {
            const std::string token = original_args[idx];
            if (next_is_plugin_value) {
                options.plugin_args.push_back(token);
                next_is_plugin_value = false;
                continue;
            }
            if (token.empty() || token[0] != '-' || token == "-") {
                options.plugin_args.push_back(token);
                continue;
            }
            const bool is_long_prefix = token.rfind("--", 0) == 0;
            std::string body = is_long_prefix ? token.substr(2) : token.substr(1);
            std::string value;
            bool has_equals = false;
            const std::size_t eq = body.find('=');
            if (eq != std::string::npos) {
                value = body.substr(eq + 1);
                body = body.substr(0, eq);
                has_equals = true;
            }
            const CLI::Option* pham_option = nullptr;
            if (is_long_prefix || token.size() > 2) {
                auto it = long_opts.find(body);
                if (it != long_opts.end()) {
                    pham_option = it->second;
                }
            }
            if (!is_long_prefix && token.size() == 2) {
                auto it = short_opts.find(body);
                if (it != short_opts.end()) {
                    pham_option = it->second;
                }
            }
            // Reference fixData uses -plot <n>, which clashes with pham's
            // --plot <pgplot-device>; in graphical mode it belongs to plugin.
            if (graphical_name == "fixData" && body == "plot") {
                pham_option = nullptr;
            }
            if (pham_option == nullptr) {
                options.plugin_args.push_back(token);
                if (body == "flag" || body == "addFlag") {
                    next_is_plugin_value = true;
                }
                continue;
            }
            if (!is_long_prefix && token.size() > 2) {
                graphical_pham_args.push_back("--" + body
                                              + (has_equals ? "=" + value : ""));
            } else {
                graphical_pham_args.push_back(token);
            }
            if (has_equals) {
                continue;
            }
            const int min_args = pham_option->get_expected_min();
            const int max_args = pham_option->get_expected_max();
            if (max_args == 0) {
                continue;
            }
            if (min_args == max_args) {
                for (int k = 0; k < min_args && idx + 1 < original_args.size(); ++k) {
                    graphical_pham_args.push_back(original_args[++idx]);
                }
            } else {
                // Vector option (e.g. -f par tim): consume non-option tokens
                // until the next option-like token.
                while (idx + 1 < original_args.size()) {
                    const std::string& nxt = original_args[idx + 1];
                    if (nxt.size() > 1 && nxt[0] == '-') {
                        break;
                    }
                    graphical_pham_args.push_back(nxt);
                    ++idx;
                }
            }
        }
    } else {
        phametron::cli::rewrite_single_dash_options(argc, argv, rewritten);
    }
    if (argc < 2) {
        std::printf("%s\n", app.help().c_str());
        return 0;
    }
    try {
        if (graphical_plugin_mode) {
            // CLI11's vector overload expects the arguments in reverse order.
            std::reverse(graphical_pham_args.begin(), graphical_pham_args.end());
            app.parse(graphical_pham_args);
        } else {
            app.parse(argc, argv);
        }
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }
    if (options.version) {
        std::printf("pham %s (Phametron: pulsar timing engine)\n", kVersion);
        return 0;
    }
    if (options.help_extra) {
        std::printf("%s\n", app.help().c_str());
        phametron::cli::print_help_extra(options);
        return 0;
    }
    if (options.print_pipeline) {
        phametron::cli::print_pipeline();
        return 0;
    }
    // tempo2.C:200-221: -reminder appends "[date]>> <argv...>" to
    // T2command.input (a log of invocations).
    if (options.reminder) {
        std::ofstream out("T2command.input", std::ios::app);
        if (out) {
            const std::time_t now = std::time(nullptr);
            std::string text = std::asctime(std::localtime(&now));
            if (!text.empty() && text.back() == '\n') {
                text.pop_back();
            }
            out << "[" << text << "]>> ";
            out << argv[0] << " ";
            for (const std::string& arg : original_args) {
                out << " " << arg << " ";
            }
            out << "\n";
        }
    }
    if (options.all_par_tim) {
        // getInputs.C:132-159: pair every *.par in the CWD with its
        // matching *.tim (ls | sed pipeline equivalent, sorted by name).
        std::vector<std::string> stems;
        std::error_code ec;
        for (const auto& entry : std::filesystem::directory_iterator(".", ec)) {
            const std::string name = entry.path().filename().string();
            if (name.size() > 4 && name.compare(name.size() - 4, 4, ".par") == 0) {
                const std::string stem = name.substr(0, name.size() - 4);
                if (std::filesystem::exists(stem + ".tim", ec)) {
                    stems.push_back(stem);
                }
            }
        }
        std::sort(stems.begin(), stems.end());
        std::printf("Using all available .par and .tim files\n");
        for (const std::string& stem : stems) {
            options.par_tim.push_back(stem + ".par");
            options.par_tim.push_back(stem + ".tim");
        }
        std::printf("Obtained files for %zu pulsars\n", stems.size());
    }
    if (options.list_plugins) {
        phametron::cli::print_plugins(options);
        return 0;
    }
    if (options.par_tim.empty()) {
        std::printf("%s\n", app.help().c_str());
        return 1;
    }
    if (const int status = phametron::cli::prepare_run(options); status != 0) {
        return status;
    }

    const bool json_output = options.output_format == "json";
    std::vector<std::string> json_reports;
    const auto emit_json_reports = [&json_output, &json_reports]() {
        if (!json_output || json_reports.empty()) {
            return;
        }
        if (json_reports.size() == 1) {
            std::printf("%s\n", json_reports.front().c_str());
            return;
        }
        std::printf("[\n");
        for (std::size_t j = 0; j < json_reports.size(); ++j) {
            if (j != 0) {
                std::printf(",\n");
            }
            std::printf("%s", json_reports[j].c_str());
        }
        std::printf("\n]\n");
    };

    // --- -global session: all -f pairs fit jointly --------------------------
    // (readParfileGlobal merges the global par into every pulsar; t2fit.C's
    // doGlobalFit branch assembles [globals, per-pulsar locals] into ONE
    // augmented SVD, then detangles the estimates per pulsar.)
    if (!options.global_par.empty()) {
        if (!options.covariance_file.empty()) {
            std::fprintf(stderr,
                         "pham: -global with -dcf covariance fitting is not "
                         "supported yet\n");
            return 1;
        }
        if (options.par_tim.size() < 2) {
            std::fprintf(stderr, "pham: -global needs at least one -f par tim pair\n");
            return 1;
        }
        int session_failures = 0;
        try {
            struct SessionModel {
                phametron::TimingModel model;
                phametron::TimFile tim;
                std::vector<phametron::ToaCache> caches;
                std::vector<phametron::StageTiming> timings;
                std::string par_path;
                std::string tim_path;
            };
            std::vector<SessionModel> session(options.par_tim.size() / 2);

            long long nits = 1;
            std::unique_ptr<phametron::Ephemeris> ephemeris;
            for (std::size_t i = 0; i + 1 < options.par_tim.size(); i += 2) {
                SessionModel& entry = session[i / 2];
                entry.par_path = options.par_tim[i];
                entry.tim_path = options.par_tim[i + 1];
                entry.model =
                    phametron::read_par_file(options.par_tim[i], options.strict_par);
                entry.tim = read_tim_for_options(options, options.par_tim[i + 1]);
                phametron::merge_tim_phase_jumps(entry.model, entry.tim.header);

                phametron::merge_tim_noise(entry.model, entry.tim.header.noise);
                phametron::cli::apply_toa_selection(entry.model, entry.tim.toas, options);
                phametron::cli::apply_noise_inflation(entry.model, entry.tim.toas);
                phametron::cli::apply_toa_modifications(entry.tim.toas, options);
                const long long model_nits =
                    phametron::cli::apply_set_tokens(entry.model, options.set_tokens);
                if (i == 0) {
                    nits = model_nits;
                }
                phametron::cli::apply_fit_selection(entry.model, options);
                phametron::cli::apply_model_overrides(entry.model, entry.tim, options);
                entry.model.config().global_fit = true;
                entry.model.config().weighted_fit =
                    options.weighted || entry.model.config().weighted_fit;
                entry.model.config().all_glitch_fit = options.allglitch;
                if (i == 0) {
                    ephemeris =
                        phametron::cli::open_ephemeris(entry.model,
                                                       options.ephemeris_override);
                }
            }
            // readParfileGlobal: the global file merges into EVERY pulsar.
            for (SessionModel& entry : session) {
                phametron::cli::merge_global_par(entry.model,
                                                 options.global_par,
                                                 options.strict_par);
            }
            // autoConstraints' ifunc/qifunc/tel gates test `ipsr==0` for
            // fit-flag-2 parameters: only the first pulsar gets those rows.
            for (std::size_t m = 0; m < session.size(); ++m) {
                session[m].model.config().global_first_model = (m == 0);
            }
            // solve_global_fit's column metadata carries the pulsar name
            // for each local column (global_covar.cvm headers).
            std::vector<std::string> session_names(session.size());
            for (std::size_t m = 0; m < session.size(); ++m) {
                session_names[m] = session[m].model.config().pulsar_name;
            }
            if (options.list_params && !json_output) {
                for (SessionModel& entry : session) {
                    phametron::cli::print_parameter_listing(entry.model,
                                                            entry.tim.toas,
                                                            entry.caches);
                }
            }

            std::unique_ptr<phametron::GlobalFitSolution> last_global_solution;
            std::vector<std::vector<long double>> session_prefit(session.size());
            std::vector<std::optional<phametron::PluginFitInfo>> session_fit(
                session.size());
            bool do_fit =
                !options.nofit && phametron::has_fitted_parameters(session[0].model);
            if (!do_fit && options.nofit && !session[0].model.config().f_jump_flag.empty()
                && has_fitted_fjump_parameter(session[0].model)) {
                // TEMPO2 preProcessSimple3 runs FJUMP after -nofit cleared the
                // fit flags, re-enabling fitJump/fitfdJump for the generated
                // entries; the reference therefore fits them even with -nofit.
                do_fit = true;
            }
            if (do_fit) {
                for (long long iteration = 0; iteration < nits; ++iteration) {
                    std::vector<phametron::DesignMatrix> designs;
                    for (std::size_t m = 0; m < session.size(); ++m) {
                        SessionModel& entry = session[m];
                        std::vector<phametron::Seconds> previous(entry.tim.toas.size());
                        if (entry.caches.size() == entry.tim.toas.size()) {
                            for (std::size_t i = 0; i < entry.tim.toas.size(); ++i) {
                                previous[i] = entry.caches[i].residual;
                            }
                        }
                        entry.caches = phametron::compute_residuals(
                            entry.model,
                            entry.tim.toas,
                            ephemeris.get(),
                            -1,
                            nullptr,
                            entry.caches.empty() ? nullptr : &previous);
                        if (iteration == 0) {
                            session_prefit[m].resize(entry.caches.size());
                            for (std::size_t i = 0; i < entry.caches.size(); ++i) {
                                session_prefit[m][i] = static_cast<long double>(
                                    entry.caches[i].residual.value);
                            }
                        }
                        designs.push_back(phametron::build_design_matrix(entry.model,
                                                                         entry.tim.toas,
                                                                         entry.caches));
                    }
                    if (options.writeres_flag) {
                        // t2Fit writes param.labels for each pulsar before
                        // the global solve; no per-pulsar diagnostics exist.
                        for (const phametron::DesignMatrix& design : designs) {
                            phametron::write_param_labels_file(design, "param.labels");
                        }
                    }
                    // TEMPO2 t2fit.C:475: rescale_by_chisq = (fitMode==0 ||
                    // (fitMode==1 && rescaleErrChisq==1)); -norescale only
                    // clears rescaleErrChisq per pulsar (getInputs.C:163), so
                    // an unweighted (fitMode 0) fit always rescales.
                    const bool global_rescale =
                        !session[0].model.config().weighted_fit || !options.norescale;
                    const phametron::GlobalFitSolution global =
                        phametron::solve_global_fit(designs,
                                                    global_rescale,
                                                    session[0].model.config().robust,
                                                    session_names);
                    if (iteration + 1 == nits) {
                        last_global_solution =
                            std::make_unique<phametron::GlobalFitSolution>(global);
                        for (std::size_t m = 0; m < session.size(); ++m) {
                            session_fit[m] =
                                phametron::cli::make_global_fit_snapshot(session[m].model,
                                                                         designs[m],
                                                                         global,
                                                                         m);
                        }
                    }
                    for (std::size_t m = 0; m < session.size(); ++m) {
                        SessionModel& entry = session[m];
                        phametron::FitSolution mapped;
                        const auto& map = global.model_column_map[m];
                        mapped.updates.resize(map.size());
                        mapped.uncertainties.resize(map.size());
                        for (std::size_t k = 0; k < map.size(); ++k) {
                            mapped.updates[k] = global.solution.updates[map[k]];
                            mapped.uncertainties[k] =
                                global.solution.uncertainties[map[k]];
                        }
                        mapped.chi_squared = global.solution.chi_squared;
                        mapped.ndata = global.solution.ndata;
                        mapped.nparams = global.solution.nparams;
                        phametron::apply_parameter_updates(entry.model,
                                                           designs[m],
                                                           mapped,
                                                           options.writeres_flag);
                        phametron::subtract_tn_poly(entry.model,
                                                    entry.tim.toas,
                                                    entry.caches,
                                                    options.writeres_flag);
                    }
                }
            }
            for (std::size_t m = 0; m < session.size(); ++m) {
                SessionModel& entry = session[m];
                std::vector<phametron::Seconds> previous(entry.tim.toas.size());
                if (do_fit && entry.caches.size() == entry.tim.toas.size()) {
                    for (std::size_t i = 0; i < entry.tim.toas.size(); ++i) {
                        previous[i] = entry.caches[i].residual;
                    }
                }
                // -pre keeps the pre-fit residuals from the fit loop.
                if (!(options.onlypre && do_fit
                      && entry.caches.size() == entry.tim.toas.size())) {
                    entry.caches = phametron::compute_residuals(
                        entry.model,
                        entry.tim.toas,
                        ephemeris.get(),
                        options.trace_index,
                        options.tcheck ? &entry.timings : nullptr,
                        (do_fit && previous.size() == entry.tim.toas.size()) ? &previous
                                                                             : nullptr);
                }
                if (options.tcheck) {
                    phametron::cli::print_stage_timings(entry.timings);
                }
                if (!json_output) {
                    phametron::cli::print_trace(options.trace_index,
                                                entry.tim.toas,
                                                entry.caches);
                }
                phametron::cli::log_residual_summary(entry.tim.toas,
                                                     entry.caches,
                                                     do_fit);
                // Per-model outputs: the reference names multi-pulsar
                // outpars NAME_1, NAME_2, ... (textOutput.C:1246).
                phametron::cli::Options model_options = options;
                if (!model_options.outpar_path.empty() && session.size() > 1) {
                    model_options.outpar_path += "_" + std::to_string(m + 1);
                }
                phametron::cli::GlobalOutputContext global_output;
                global_output.solution = (m == 0) ? last_global_solution.get() : nullptr;
                global_output.first_model = (m == 0);
                if (session_prefit[m].empty()) {
                    // TEMPO2 t2Fit copies obsn.residual to obsn.prefitResidual
                    // even when no parameter is fitted (-nofit): report the
                    // current residuals as the prefit vector.
                    session_prefit[m].resize(entry.caches.size());
                    for (std::size_t i = 0; i < entry.caches.size(); ++i) {
                        session_prefit[m][i] =
                            static_cast<long double>(entry.caches[i].residual.value);
                    }
                }
                phametron::cli::write_outputs(
                    entry.model,
                    entry.tim,
                    entry.caches,
                    model_options,
                    &global_output,
                    session_prefit[m].empty() ? nullptr : &session_prefit[m],
                    session_fit[m].has_value() ? &*session_fit[m] : nullptr,
                    ephemeris.get(),
                    static_cast<int>(m),
                    static_cast<int>(session.size()),
                    entry.par_path,
                    entry.tim_path);
                if (json_output) {
                    json_reports.push_back(
                        phametron::cli::format_json_result(entry.model,
                                                           entry.tim,
                                                           entry.caches,
                                                           do_fit));
                }
            }
        } catch (const phametron::Error&) {
            ++session_failures;
        }
        emit_json_reports();
        phametron::log::flush();
        return session_failures > 0 ? 1 : 0;
    }

    // --- one run per -f par tim pair ---------------------------------------
    int failures = 0;
    for (std::size_t i = 0; i + 1 < options.par_tim.size(); i += 2) {
        try {
            phametron::TimingModel model =
                phametron::read_par_file(options.par_tim[i], options.strict_par);
            phametron::TimFile tim =
                read_tim_for_options(options, options.par_tim[i + 1]);
            phametron::merge_tim_phase_jumps(model, tim.header);

            // --- 2. TOA selection + model edits (preProcess) ---------------
            // The .tim noise directives share the model's pools (read order:
            // .par first, .tim entries appended after).
            phametron::merge_tim_noise(model, tim.header.noise);
            phametron::cli::apply_toa_selection(model, tim.toas, options);
            phametron::cli::apply_noise_inflation(model, tim.toas);
            phametron::cli::apply_toa_modifications(tim.toas, options);
            const long long nits =
                phametron::cli::apply_set_tokens(model, options.set_tokens);
            phametron::cli::apply_fit_selection(model, options);
            phametron::cli::apply_model_overrides(model, tim, options);

            // -dcf/-chol GLS: the cholesky path sorts the TOA sequence once
            // (sortToAs, psr.sorted).
            const bool gls_fit = !options.covariance_file.empty();
            if (gls_fit) {
                phametron::cli::sort_toas_by_sat(tim.toas);
            }

            // --- 3. solar system ephemeris ---------------------------------
            std::unique_ptr<phametron::Ephemeris> ephemeris =
                phametron::cli::open_ephemeris(model, options.ephemeris_override);

            // --- 4. residuals + linearised fit loop ------------------------
            // The cholesky path forces fitMode=1 (t2fit.C:168 "the Cholesky
            // fit is a weighted fit") — real errors in psr_e/ rese and MODE 1
            // in out.tim.
            // --- 6. polyco generation (first pulsar, PREFIT model — the
            // reference engine runs its -polyco block before the fit loop) --
            if (i == 0 && !options.polyco_spec.empty()) {
                phametron::PolycoSpec spec =
                    phametron::cli::parse_polyco_spec(options.polyco_spec);
                spec.file_prefix = options.polyco_file;
                phametron::write_polyco(model, ephemeris.get(), spec);
            }
            // 2D Chebyshev predictor (-pred, tempo2.C:425-500): also runs
            // on the prefit model next to -polyco, writing t2pred.dat.
            if (i == 0 && !options.pred_spec.empty()) {
                const phametron::PredictorSpec spec =
                    phametron::cli::parse_predictor_spec(options.pred_spec);
                phametron::write_predictor(model, ephemeris.get(), spec);
                // tempo2.C:496-498: the -pred mode returns straight after
                // writing t2pred.dat (no fit, no residual outputs).
                phametron::log::flush();
                return 0;
            }

            model.config().weighted_fit =
                options.weighted || gls_fit || model.config().weighted_fit;
            model.config().all_glitch_fit = options.allglitch;
            bool do_fit = !options.nofit && phametron::has_fitted_parameters(model);
            if (!do_fit && options.nofit && !model.config().f_jump_flag.empty()
                && has_fitted_fjump_parameter(model)) {
                // Reference quirk: FJUMP generation follows the -nofit flag
                // clearing, so the generated JUMP/FDJUMP entries stay fitted.
                do_fit = true;
            }
            std::vector<phametron::ToaCache> caches;
            std::vector<phametron::StageTiming> timings; // filled when -tcheck
            std::vector<phametron::Seconds> previous_residuals;
            std::vector<long double> prefit_residual_seconds;
            std::optional<phametron::PluginFitInfo> fit_info;
            if (do_fit) {
                for (long long iteration = 0; iteration < nits; ++iteration) {
                    // residuals at the current model
                    caches = phametron::compute_residuals(
                        model,
                        tim.toas,
                        ephemeris.get(),
                        options.trace_index,
                        nullptr,
                        previous_residuals.empty() ? nullptr : &previous_residuals);
                    previous_residuals.resize(caches.size());
                    for (std::size_t k = 0; k < caches.size(); ++k) {
                        previous_residuals[k] = caches[k].residual;
                    }
                    if (iteration == 0) {
                        prefit_residual_seconds.resize(caches.size());
                        for (std::size_t k = 0; k < caches.size(); ++k) {
                            prefit_residual_seconds[k] =
                                static_cast<long double>(caches[k].residual.value);
                        }
                    }
                    if (options.list_params && !json_output && iteration == 0) {
                        // tempo2.C:559: displayParameters(13, ...) runs once,
                        // after the initial residuals and before the fit.
                        phametron::cli::print_parameter_listing(model, tim.toas, caches);
                    }
                    // linearised design matrix (derivatives wrt each fit parameter)
                    const phametron::DesignMatrix design =
                        phametron::build_design_matrix(model, tim.toas, caches);
                    if (!options.design_dump_path.empty() && iteration == nits - 1) {
                        phametron::cli::dump_design_matrix(design,
                                                           options.design_dump_path);
                    }
                    // least-squares solve: -dcf always takes the GLS path
                    // (the cholesky whitening is followed by the SVD solver
                    // in the reference engine regardless of -svdfit);
                    // otherwise -svdfit selects the SVD solver.
                    // + parameter update
                    const phametron::SolverKind solver = options.svdfit
                                                             ? phametron::SolverKind::Svd
                                                             : phametron::SolverKind::Qr;
                    // The MODEL-script machinery needs the fit rows' SATs
                    // (MJD gating), observing frequencies (cov2dm) and the
                    // pulsar name (PSR filter); the plain-DCF path ignores
                    // them.
                    std::vector<double> row_sats;
                    std::vector<double> row_freqs;
                    if (gls_fit) {
                        row_sats.reserve(design.data_row_count());
                        row_freqs.reserve(design.data_row_count());
                        for (const std::size_t obs : design.observation_indices) {
                            row_sats.push_back(static_cast<double>(
                                tim.toas[obs].site_arrival_time.days));
                            row_freqs.push_back(tim.toas[obs].observing_frequency_mhz);
                        }
                    }
                    // The whitened system: the -dcf path forward-substitutes
                    // through the Cholesky factor (and feeds the solver);
                    // the plain path divides by the diagonal errors. -writeres
                    // also dumps this boxed form as white_data/white_designMatrix.
                    phametron::DesignMatrix whitened;
                    if (gls_fit) {
                        whitened =
                            phametron::whiten_design_gls(design,
                                                         options.covariance_file,
                                                         row_sats,
                                                         row_freqs,
                                                         model.config().pulsar_name);
                    } else if (options.writeres_flag) {
                        whitened = phametron::whiten_design_diagonal(design);
                    }
                    // ROBUST <mode> (TKrobust.C): the reweighting runs on
                    // the whitened system — the -dcf path passes the already
                    // Cholesky-whitened matrix (errors 1), the plain path the
                    // raw design (the robust solver whitens it itself).
                    // TEMPO2 t2fit.C:309: rescale_by_chisq = (fitMode==0 ||
                    // (fitMode==1 && rescaleErrChisq==1)); -norescale only
                    // clears rescaleErrChisq (getInputs.C:163), so an
                    // unweighted (fitMode 0) fit always rescales.
                    const bool rescale_by_chisq =
                        !model.config().weighted_fit || !options.norescale;
                    const char robust_mode = model.config().robust;
                    const phametron::FitSolution solution =
                        gls_fit
                            ? (robust_mode != 0
                                   ? phametron::solve_least_squares_robust(
                                       whitened,
                                       rescale_by_chisq,
                                       phametron::SolverKind::Svd,
                                       robust_mode)
                                   : phametron::solve_least_squares_svd(whitened,
                                                                        rescale_by_chisq))
                            : (robust_mode != 0
                                   ? phametron::solve_least_squares_robust(
                                       design,
                                       rescale_by_chisq,
                                       solver,
                                       robust_mode)
                                   : phametron::solve_least_squares(design,
                                                                    rescale_by_chisq,
                                                                    solver));
                    if (iteration + 1 == nits) {
                        fit_info =
                            phametron::cli::make_fit_snapshot(model, design, solution);
                    }
                    if (options.writeres_flag) {
                        // TKfit.C's writeResiduals block: param.labels,
                        // prefit.res, design.matrix, constraints.matrix,
                        // postfit.res, param.vals, cov.matrix.
                        phametron::write_fit_diagnostic_files(design,
                                                              whitened,
                                                              solution,
                                                              options.debug);
                        PHAMETRON_LOG_INFO("cli",
                                           "wrote -writeres diagnostics to the "
                                           "current directory");
                    }
                    phametron::apply_parameter_updates(model,
                                                       design,
                                                       solution,
                                                       options.writeres_flag);
                    // t2fit_postfit: the Fourier-GP realisation's polynomial
                    // projection leaves F0/F1/DM before the next iteration's
                    // residuals (and the reported post-fit values).
                    phametron::subtract_tn_poly(model,
                                                tim.toas,
                                                caches,
                                                options.writeres_flag);
                }
                // post-fit residuals at the updated parameters. -pre keeps
                // the pre-fit residuals (tempo2.C:617 onlypre skips the
                // post-fit pass; textOutput runs right after the fit on the
                // iteration-0 residuals).
                if (!options.onlypre) {
                    caches = phametron::compute_residuals(
                        model,
                        tim.toas,
                        ephemeris.get(),
                        options.trace_index,
                        options.tcheck ? &timings : nullptr,
                        previous_residuals.empty() ? nullptr : &previous_residuals);
                }
                phametron::cli::log_fit_result(tim.toas, caches, nits);
            } else {
                // prefit residuals only (-nofit or nothing to fit)
                caches =
                    phametron::compute_residuals(model,
                                                 tim.toas,
                                                 ephemeris.get(),
                                                 options.trace_index,
                                                 options.tcheck ? &timings : nullptr);
                const phametron::ParameterValue* qif_p = model.find_parameter("QIFUNC_p");
                const phametron::ParameterValue* qif_c = model.find_parameter("QIFUNC_c");
                const bool quad_qifunc_mode2 =
                    (qif_p != nullptr && qif_p->is_set && qif_p->value == 2)
                    || (qif_c != nullptr && qif_c->is_set && qif_c->value == 2);
                if (model.gw().gwecc_set || quad_qifunc_mode2) {
                    // TEMPO2's main loop always calls formResiduals twice;
                    // the second pass's GWECC eccRes reads obsn.residual from
                    // the first pass, and the QIFUNC mode-2 geometric cache
                    // (quad_ifunc_geom_*) persists across passes (the first
                    // TOA contributes once on the first pass and twice on
                    // every later pass — reference quirk). Re-run so the
                    // reported prefit residuals match the reference.
                    std::vector<phametron::Seconds> first_pass(caches.size());
                    for (std::size_t k = 0; k < caches.size(); ++k) {
                        first_pass[k] = caches[k].residual;
                    }
                    caches =
                        phametron::compute_residuals(model,
                                                     tim.toas,
                                                     ephemeris.get(),
                                                     options.trace_index,
                                                     options.tcheck ? &timings : nullptr,
                                                     &first_pass);
                }
                if (options.list_params && !json_output) {
                    phametron::cli::print_parameter_listing(model, tim.toas, caches);
                }
            }

            // --- 5. report + outputs ---------------------------------------
            if (options.tcheck) {
                phametron::cli::print_stage_timings(timings);
            }
            if (!json_output) {
                phametron::cli::print_trace(options.trace_index, tim.toas, caches);
            }
            phametron::cli::log_residual_summary(tim.toas, caches, do_fit);
            if (!fit_info.has_value()
                && std::find(options.plugins.begin(), options.plugins.end(), "matrix")
                       != options.plugins.end()) {
                // nofit path: TEMPO2's t2Fit still builds the DC-offset-only
                // design and solves it, so matrix can report YOFF/covariance.
                std::vector<phametron::ToaCache> caches_for_design = caches;
                const phametron::DesignMatrix design =
                    phametron::build_design_matrix(model, tim.toas, caches_for_design);
                const phametron::SolverKind solver = options.svdfit
                                                         ? phametron::SolverKind::Svd
                                                         : phametron::SolverKind::Qr;
                const phametron::FitSolution solution = phametron::solve_least_squares(
                    design,
                    !model.config().weighted_fit || !options.norescale,
                    solver);
                fit_info = phametron::cli::make_fit_snapshot(model, design, solution);
            }
            if (prefit_residual_seconds.empty()) {
                // -nofit: TEMPO2's t2Fit still snapshots the residuals into
                // obsn.prefitResidual before finding no fitted parameters.
                prefit_residual_seconds.resize(caches.size());
                for (std::size_t k = 0; k < caches.size(); ++k) {
                    prefit_residual_seconds[k] =
                        static_cast<long double>(caches[k].residual.value);
                }
            }
            phametron::cli::write_outputs(
                model,
                tim,
                caches,
                options,
                nullptr,
                prefit_residual_seconds.empty() ? nullptr : &prefit_residual_seconds,
                fit_info.has_value() ? &*fit_info : nullptr,
                ephemeris.get(),
                static_cast<int>(i / 2),
                static_cast<int>(options.par_tim.size() / 2),
                options.par_tim[i],
                options.par_tim[i + 1]);
            if (json_output) {
                json_reports.push_back(
                    phametron::cli::format_json_result(model, tim, caches, do_fit));
            }

        } catch (const phametron::Error&) {
            ++failures; // PHAMETRON_THROW already logged the message at error level
        }
    }

    emit_json_reports();
    phametron::log::flush();
    return failures > 0 ? 1 : 0;
}
