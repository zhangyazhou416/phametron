// pham — the Phametron command line front end.
//
// Deliberately thin and linear: one pass through main — options in, per
// -f pair one straight-line pipeline run, report out. All real logic lives
// in the library (io / model / fit / pipeline / plot); this file only maps
// TEMPO2-compatible command line options onto library calls. The
// compatibility matrix lives in docs/PARITY.md §9.

#include "phametron/clock/clock_chain.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/residual_file.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/update_epoch.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/plot/plot.hpp"

#include <memory>

#include <CLI/CLI.hpp>

#include "internal/log_macros.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

int main(int argc, char** argv)
{
    // TEMPO2 spells long options with one dash (-clock, -fit, -residuals
    // ...); CLI11 requires two. Rewrite "-word" -> "--word" in place before
    // parsing. Left untouched: single-character shorts (-f, -n, -w, -o, -v),
    // "--word" tokens, and "-<digit>" (negative option VALUES, e.g.
    // `-set F0 -3.5`).
    std::vector<std::string> rewritten;
    rewritten.reserve(static_cast<std::size_t>(argc)); // stable .data() below
    for (int i = 1; i < argc; ++i) {
        const std::string token = argv[i];
        if (token.size() > 2 && token[0] == '-' && token[1] != '-'
            && !std::isdigit(static_cast<unsigned char>(token[1]))) {
            rewritten.push_back("--" + token.substr(1));
            argv[i] = rewritten.back().data();
        }
    }

    // Library default is quiet; the CLI is user-facing, so start at Info.
    phametron::log::Config log_config;
    log_config.default_level = phametron::log::Level::Info;
    log_config.color = false; // plain stderr: pipable, diffable
    phametron::log::init(log_config);

    // --- options (flat locals; one row per CLI option) ------------------------
    std::vector<std::string> par_tim_values; // -f par tim (repeatable)
    std::string log_level_spec;              // --log-level
    std::string resid_path;                  // --resid (pham layout)
    std::string outpar_path;                 // -o (TEMPO2 -outpar)
    std::string design_dump_path;            // --dump-design
    std::string plot_device;                 // --plot
    std::string plot_kind_text = "time";     // --plot-kind
    long long trace_index = -1;              // --trace
    bool nofit = false;                      // -n
    bool weighted = false;                   // -w
    std::string clock_realization;           // -clock
    std::vector<std::string> clock_dirs;     // -clkdir (repeatable)
    std::string ephemeris_override;          // -ephemeris
    std::vector<std::string> fit_params;     // -fit (repeatable)
    std::vector<std::string> set_tokens;     // -set name value (repeatable)
    bool nojump = false;                     // -nojump
    bool norescale = false;                  // -norescale
    std::string epoch_spec;                  // -epoch centre|left|right|MJD
    bool residuals_flag = false;             // -residuals -> residuals.dat
    bool write_tim = false;                  // -writetim  -> out.tim
    bool newpar_default = false;             // -newpar    -> new.par
    bool qrfit = false;                      // -qrfit (accepted; QR is default)
    bool svdfit = false;                     // -svdfit (warn: QR used)
    std::string covariance_file;             // -dcf/-chol (error: M5+)
    bool allglitch = false;                  // -allglitch (fit glitches anywhere)
    bool tempo1 = false;                     // -tempo1 (TEMPO1 emulation)
    bool debug_flag = false;                 // -debug/-tcheck
    bool want_version = false;               // -v

    CLI::App app{ "pham — pulsar timing engine (Phametron)" };
    // TEMPO2 spells long options with ONE dash; main() rewrote them to the
    // two-dash spelling CLI11 needs, so every option below accepts the
    // TEMPO2 form verbatim. Help lines record the TEMPO2 name.
    app.add_option("-f,--parfile",
                   par_tim_values,
                   "par and tim file pair, repeatable: -f <par> <tim>");
    app.add_option("--trace",
                   trace_index,
                   "trace one TOA (0-based index) through every pipeline stage");
    app.add_option(
        "--log-level",
        log_level_spec,
        "log level spec: 'debug' or 'module:level,...' (e.g. 'io.parfile:debug')");
    app.add_option("--resid", resid_path, "write residuals to this file");
    app.add_option("-o,--outpar",
                   outpar_path,
                   "write post-fit par file (TEMPO2 -outpar)");
    app.add_option("--dump-design",
                   design_dump_path,
                   "write the fit design matrix (TEMPO2 -writeres format)");
    app.add_option("--plot",
                   plot_device,
                   "plot residuals to this PGPLOT device (e.g. /tmp/r.ps/cps)");
    app.add_option("--plot-kind",
                   plot_kind_text,
                   "plot kind: 'time' (default) or 'freq'");
    app.add_flag("-n,--nofit", nofit, "disable fitting (TEMPO2 -nofit)");
    app.add_flag("-w,--weighted",
                 weighted,
                 "weighted fit, psr_e = toaErr (TEMPO2 fitMode 1; default unweighted)");
    app.add_option("--clock",
                   clock_realization,
                   "clock realization override (TEMPO2 -clock, beats par CLK)");
    app.add_option("--clkdir",
                   clock_dirs,
                   "extra clock-file search directory (TEMPO2 -clkdir, repeatable)");
    app.add_option("--ephemeris",
                   ephemeris_override,
                   "solar system ephemeris name (DE440) or explicit file path");
    app.add_option(
        "--fit",
        fit_params,
        "add a parameter to the fit set, value 0 if unset (TEMPO2 -fit, repeatable)");
    app.add_option(
           "--set",
           set_tokens,
           "set a parameter: -set <NAME> <value>; NITS sets fit iterations (repeatable)")
        ->expected(2);
    app.add_flag("--nojump", nojump, "remove all JUMPs (TEMPO2 -nojump)");
    app.add_flag("--norescale",
                 norescale,
                 "do not rescale errors by sqrt(chisq/ndof) (TEMPO2 -norescale)");
    app.add_option(
        "--epoch",
        epoch_spec,
        "re-reference the model: centre|center|left|right|MJD (TEMPO2 -epoch)");
    app.add_flag("--residuals",
                 residuals_flag,
                 "write residuals.dat in the TEMPO2 -residuals format");
    app.add_flag("--writetim",
                 write_tim,
                 "write the TOAs back to out.tim (TEMPO2 -writetim)");
    app.add_flag("--newpar",
                 newpar_default,
                 "write the post-fit par to new.par (TEMPO2 -newpar)");
    app.add_flag("--qrfit", qrfit, "accepted; QR is already the solver (TEMPO2 -qrfit)");
    app.add_flag("--svdfit",
                 svdfit,
                 "SVD solver requested — not implemented, QR is used with a warning");
    app.add_option("--dcf,--chol",
                   covariance_file,
                   "covariance function file for cholesky fitting (M5+ — errors out)");
    app.add_flag("--allglitch",
                 allglitch,
                 "fit glitch parameters even outside the data span (TEMPO2 -allglitch)");
    app.add_flag("--tempo1", tempo1, "TEMPO1 emulation mode (TEMPO2 -tempo1)");
    app.add_flag("--debug",
                 debug_flag,
                 "full debug logging + residuals.dat (TEMPO2 -debug)");
    app.add_flag("--tcheck", debug_flag, "stage timing (accepted; not implemented yet)");
    // Accepted and ignored — no fixed pulsar/observation arrays to size.
    int ignored_alloc = 0;
    app.add_option("--npsr",
                   ignored_alloc,
                   "accepted, ignored (no fixed array; TEMPO2 -npsr)");
    app.add_option("--nobs",
                   ignored_alloc,
                   "accepted, ignored (no fixed array; TEMPO2 -nobs)");
    app.add_flag("-v,--version", want_version, "print version");

    if (argc < 2) {
        // No arguments: TEMPO2-style help (tempo2 with no args prints help).
        std::printf("%s\n", app.help().c_str());
        return 0;
    }
    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    try {
        phametron::log::configure_levels(log_level_spec.empty() ? "info"
                                                                : log_level_spec);
    } catch (const phametron::Error& error) {
        std::fprintf(stderr, "pham: %s\n", error.what());
        return 2;
    }

    if (want_version) {
        std::printf("pham %s (Phametron: TEMPO2-parity pulsar timing engine)\n", "0.1.0");
        return 0;
    }

    // -debug implies full debug logging and the residuals output (TEMPO2:
    // debugFlag=1, tcheck=1, writeResiduals=0xff).
    if (debug_flag && log_level_spec.empty()) {
        phametron::log::configure_levels("debug");
    }
    if (debug_flag) {
        residuals_flag = true;
    }
    // Compatibility warnings for requested-but-absent machinery.
    if (svdfit) {
        PHAMETRON_LOG_WARN(
            "cli",
            "-svdfit: SVD solver not implemented; the QR solver is used "
            "(singular systems may pick a different minimum-norm solution)");
    }
    if (!covariance_file.empty()) {
        PHAMETRON_THROW(NotImplemented,
                        "-dcf/-chol covariance fitting arrives with the M5 noise "
                        "milestone; file '{}' not applied",
                        covariance_file);
    }

    // Pair the flat -f values (TEMPO2's getInputs.C pairing: par, then the
    // following non-option token as its tim). A trailing lone file (par
    // without tim) errors — model-only runs are polyco territory.
    if (par_tim_values.size() % 2 != 0) {
        std::fprintf(stderr,
                     "pham: -f expects par+tim pairs; got an odd count (%zu)\n",
                     par_tim_values.size());
        return 1;
    }
    if (par_tim_values.empty()) {
        std::printf("%s\n", app.help().c_str());
        return 1;
    }

    // --- the trunk: one straight-line run per -f pair --------------------------
    int failures = 0;
    for (std::size_t pair_index = 0; pair_index + 1 < par_tim_values.size();
         pair_index += 2) {
        const std::string& par_path = par_tim_values[pair_index];
        const std::string& tim_path = par_tim_values[pair_index + 1];
        try {
            phametron::TimingModel model = phametron::read_par_file(par_path);
            const phametron::TimFile tim = phametron::read_tim_file(tim_path);
            long long nits = 1; // fit iterations (-set NITS; TEMPO2 default 1)

            // --- preProcess (TEMPO2 preProcess.C order) ------------------------
            // -set <param> <value>: overwrite value/prefit, mark set.
            for (std::size_t i = 0; i + 1 < set_tokens.size(); i += 2) {
                std::string name = set_tokens[i];
                for (char& c : name) {
                    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                }
                if (name == "NITS") {
                    nits = std::stoll(set_tokens[i + 1]);
                    PHAMETRON_LOG_INFO("cli", "-set NITS {} fit iterations", nits);
                    continue;
                }
                phametron::ParameterValue value;
                value.name = name;
                const std::string& raw_value = set_tokens[i + 1];
                try {
                    std::size_t consumed = 0;
                    value.value = std::stold(raw_value, &consumed);
                    if (consumed != raw_value.size()) {
                        throw std::invalid_argument("trailing characters");
                    }
                } catch (const std::exception&) {
                    PHAMETRON_THROW(ParFileError,
                                    "-set {}: '{}' is not a number",
                                    name,
                                    raw_value);
                }
                value.is_set = true;
                value.is_fitted = false;
                model.set_parameter(std::move(value));
                PHAMETRON_LOG_INFO("cli", "-set {} = {}", name, raw_value);
            }
            // -fit <param>: fitFlag=1; when never set, create with value 0
            // (TEMPO2 preProcess.C: paramSet[k]=1, val[k]=0).
            for (const std::string& raw_name : fit_params) {
                std::string name = raw_name;
                for (char& c : name) {
                    c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
                }
                if (phametron::ParameterValue* parameter = model.find_parameter(name)) {
                    parameter->is_fitted = true;
                } else {
                    phametron::ParameterValue created;
                    created.name = name;
                    created.value = 0;
                    created.is_set = true;
                    created.is_fitted = true;
                    model.set_parameter(std::move(created));
                }
                PHAMETRON_LOG_INFO("cli", "-fit {}", name);
            }
            // -nofit: every fit flag off (TEMPO2 clears all fitFlag).
            if (nofit) {
                for (const auto& [name, parameter] : model.parameters()) {
                    (void)parameter;
                    if (phametron::ParameterValue* slot = model.find_parameter(name)) {
                        slot->is_fitted = false;
                    }
                }
            }
            // -nojump: drop the jumps entirely (TEMPO2 nJumps=0).
            if (nojump) {
                const std::size_t removed = model.jump_count();
                model.clear_jumps();
                PHAMETRON_LOG_INFO("cli", "-nojump: {} jump(s) removed", removed);
            }
            // -clock / -clkdir override the runtime data selection.
            if (!clock_realization.empty()) {
                model.config().clk = clock_realization;
            }
            for (const std::string& dir : clock_dirs) {
                phametron::add_clock_search_path(dir);
            }
            // -epoch: re-reference the expansions (updateEpoch port).
            if (!epoch_spec.empty()) {
                const phametron::MJD new_epoch =
                    phametron::resolve_epoch_specification(model, tim.toas, epoch_spec);
                phametron::update_epoch(model, new_epoch);
                PHAMETRON_LOG_INFO("cli",
                                   "-epoch {}: PEPOCH re-set to {:.8f}",
                                   epoch_spec,
                                   static_cast<double>(new_epoch.days));
            }

            // -tempo1 / EPHVER < 5: TEMPO1 emulation (preProcessSimple.C
            // verbatim): TDB units, FB90 time ephemeris, TEMPO T2C, no
            // dilation, no planet Shapiro, no troposphere, NE_SW = 9.961.
            // Units TDB switches the TT-TB formula and the ephemeris AU
            // scaling (SI: one_au *= IFTE_K); FB90 and TEMPO T2C are
            // recorded config only — the chain stays IF99/IAU2000B (their
            // contribution is below the base difference; see DEVIATIONS).
            if (tempo1
                || (model.find_parameter("EPHVER") != nullptr
                    && model.find_parameter("EPHVER")->is_set
                    && model.find_parameter("EPHVER")->value < 5.0)) {
                model.config().units = "TDB";
                model.config().timeeph = "FB90";
                model.config().dilate_freq = false;
                model.config().planet_shapiro = false;
                model.config().t2c = "TEMPO";
                model.config().troposphere = false;
                model.config().ne_sw = 9.961;
            }

            // --- solar system ephemeris -----------------------------------------
            // EPHEM par keyword -> $TEMPO2 path; -ephemeris overrides (name or
            // path). Optional for '@'-only datasets (TEMPO2 opens it
            // unconditionally, we warn).
            std::unique_ptr<phametron::Ephemeris> ephemeris;
            try {
                std::string ephem_name = model.config().ephem.empty()
                                             ? std::string("DE405")
                                             : model.config().ephem;
                if (!ephemeris_override.empty()) {
                    ephem_name = ephemeris_override;
                    model.config().ephem = ephem_name;
                }
                std::string ephem_path = ephem_name;
                if (ephem_name.find('/') == std::string::npos) {
                    ephem_path = phametron::resolve_ephemeris_path(ephem_name);
                }
                // readEphemeris.C: one_au *= IFTE_K only in SI_UNITS.
                ephemeris =
                    phametron::Ephemeris::open(ephem_path, model.config().units != "TDB");
            } catch (const phametron::Error& error) {
                PHAMETRON_LOG_WARN("cli",
                                   "ephemeris unavailable ({}); '@'-only datasets "
                                   "still work without it",
                                   error.what());
            }

            // --- fit loop (TEMPO2 t2Fit: nits linearised iterations, each
            // re-forms residuals + design matrix from the updated parameters) --
            model.config().weighted_fit = weighted;
            model.config().all_glitch_fit = allglitch;
            const bool do_fit = !nofit && phametron::has_fitted_parameters(model);
            std::vector<phametron::ToaCache> caches =
                phametron::compute_residuals(model,
                                             tim.toas,
                                             ephemeris.get(),
                                             trace_index);
            if (do_fit) {
                for (long long iteration = 0; iteration < nits; ++iteration) {
                    caches = phametron::compute_residuals(model,
                                                          tim.toas,
                                                          ephemeris.get(),
                                                          trace_index);
                    phametron::DesignMatrix design =
                        phametron::build_design_matrix(model, tim.toas, caches);
                    if (!design_dump_path.empty() && iteration == nits - 1) {
                        // TEMPO2 -writeres design.matrix format: i j design
                        // white (unweighted: the two columns are identical).
                        std::FILE* out = std::fopen(design_dump_path.c_str(), "w");
                        if (out == nullptr) {
                            PHAMETRON_THROW(IoError,
                                            "cannot open design dump '{}'",
                                            design_dump_path);
                        }
                        for (std::size_t i = 0; i < design.residuals.size(); ++i) {
                            for (std::size_t j = 0; j < design.columns.size(); ++j) {
                                std::fprintf(out,
                                             "%zu %zu %lg %lg\n",
                                             i,
                                             j,
                                             design.columns[j].values[i],
                                             design.columns[j].values[i]
                                                 / design.errors[i]);
                            }
                            std::fprintf(out, "\n");
                        }
                        std::fclose(out);
                        PHAMETRON_LOG_INFO("cli",
                                           "wrote design matrix to {}",
                                           design_dump_path);
                    }
                    const phametron::FitSolution solution =
                        phametron::solve_least_squares_qr(design, !norescale);
                    phametron::apply_parameter_updates(model, design, solution);
                }

                // Post-fit residuals with the updated parameters (TEMPO2
                // re-runs formBatsAll+formResiduals after the fit loop).
                caches = phametron::compute_residuals(model,
                                                      tim.toas,
                                                      ephemeris.get(),
                                                      trace_index);
                double rms_us = 0;
                {
                    double s2 = 0;
                    std::size_t n = 0;
                    for (std::size_t i = 0; i < tim.toas.size(); ++i) {
                        if (tim.toas[i].is_deleted) {
                            continue;
                        }
                        const double r = caches[i].residual.value * 1e6;
                        s2 += r * r;
                        ++n;
                    }
                    rms_us = n > 0 ? std::sqrt(s2 / n) : 0.0;
                }
                PHAMETRON_LOG_INFO("cli",
                                   "fit: {} iterations, rms postfit = {:.3f} us",
                                   nits,
                                   rms_us);
            }

            if (trace_index >= 0) {
                const std::size_t index = static_cast<std::size_t>(trace_index);
                std::printf("%s",
                            phametron::format_trace(index, tim.toas[index], caches[index])
                                .c_str());
            }

            // --- summary (mirrors tempo2's prefit/postfit RMS line) ------------
            {
                double sum_residual = 0;
                double sum_residual2 = 0;
                std::size_t used = 0;
                for (std::size_t i = 0; i < tim.toas.size(); ++i) {
                    if (tim.toas[i].is_deleted) {
                        continue;
                    }
                    const double residual_us =
                        static_cast<double>(caches[i].residual.value) * 1e6;
                    sum_residual += residual_us;
                    sum_residual2 += residual_us * residual_us;
                    ++used;
                }
                if (used > 0) {
                    const double mean_us = sum_residual / used;
                    const double variance = sum_residual2 / used - mean_us * mean_us;
                    PHAMETRON_LOG_INFO(
                        "cli",
                        "{} residuals: {} TOAs, mean = {:.3f} us, rms = {:.3f} us",
                        do_fit ? "postfit" : "prefit",
                        used,
                        mean_us,
                        std::sqrt(variance > 0 ? variance : 0));
                }
            }

            // --- outputs --------------------------------------------------------
            if (!resid_path.empty()) {
                // Phametron layout (freq sat residual err site); the
                // TEMPO2-exact file is written by -residuals below.
                std::FILE* out = std::fopen(resid_path.c_str(), "w");
                if (out == nullptr) {
                    PHAMETRON_THROW(IoError,
                                    "cannot open residual output '{}'",
                                    resid_path);
                }
                for (std::size_t i = 0; i < tim.toas.size(); ++i) {
                    if (tim.toas[i].is_deleted) {
                        continue;
                    }
                    std::fprintf(out,
                                 "%.4lf %.17Lg %.17Lg %.4lf %s\n",
                                 tim.toas[i].observing_frequency_mhz,
                                 tim.toas[i].site_arrival_time.days,
                                 caches[i].residual.value,
                                 tim.toas[i].toa_uncertainty_us,
                                 tim.toas[i].observatory_id.c_str());
                }
                std::fclose(out);
                PHAMETRON_LOG_INFO("cli", "wrote residuals to {}", resid_path);
            }
            if (residuals_flag) {
                // -residuals: residuals.dat, "%.10g %.10g %.10g".
                phametron::write_residuals_file(tim.toas,
                                                caches,
                                                model.numeric_or("PEPOCH", 0.0L),
                                                "residuals.dat");
                PHAMETRON_LOG_INFO("cli", "wrote residuals.dat (-residuals format)");
            }
            if (!plot_device.empty()) {
                phametron::plot_residuals(phametron::parse_plot_kind(plot_kind_text),
                                          tim.toas,
                                          caches,
                                          plot_device,
                                          model.config().pulsar_name);
            }
            if (!outpar_path.empty() || newpar_default) {
                // TEMPO2 -outpar/-newpar: post-fit par with updated values and
                // display uncertainties (read back from the model after the
                // updates: per-parameter unit conversions already applied).
                std::map<std::string, double> uncertainties;
                for (const auto& [name, parameter] : model.parameters()) {
                    if (parameter.is_fitted && parameter.uncertainty > 0) {
                        uncertainties[name] = parameter.uncertainty;
                    }
                }
                if (!outpar_path.empty()) {
                    phametron::write_par_file(model, outpar_path, uncertainties);
                    PHAMETRON_LOG_INFO("cli", "wrote post-fit par to {}", outpar_path);
                }
                if (newpar_default) {
                    phametron::write_par_file(model, "new.par", uncertainties);
                    PHAMETRON_LOG_INFO("cli", "wrote new.par (-newpar)");
                }
            }
            if (write_tim) {
                // -writetim: out.tim (FORMAT 1; MODE 1 when weighted).
                phametron::write_tim_file(tim.toas,
                                          "out.tim",
                                          model.config().weighted_fit);
                PHAMETRON_LOG_INFO("cli", "wrote out.tim (-writetim)");
            }
        } catch (const phametron::Error& error) {
            // PHAMETRON_THROW already logged the message once at error level.
            ++failures;
        }
    }

    phametron::log::flush();
    return failures > 0 ? 1 : 0;
}
