// pham CLI definition — see cli.hpp.

#include "cli.hpp"

#include "phametron/core/log.hpp"

#include <cctype>

namespace phametron::cli {

void init_logging()
{
    // Library default is quiet; the CLI is user-facing, so start at Info.
    phametron::log::Config log_config;
    log_config.default_level = phametron::log::Level::Info;
    log_config.color = false; // plain stderr: pipable, diffable
    phametron::log::init(log_config);
}

namespace {

/// Long option names accepted in the single-dash spelling (`-clock`).
bool is_known_long_option(const std::string& name)
{
    static const char* const kNames[] = {
        "parfile",     "trace",        "log-level",      "resid",     "outpar",
        "dump-design", "plot",         "plot-kind",      "nofit",     "weighted",
        "clock",       "clkdir",       "ephemeris",      "fit",       "set",
        "nojump",      "norescale",    "epoch",          "residuals", "writetim",
        "newpar",      "qrfit",        "svdfit",         "dcf",       "chol",
        "allglitch",   "tempo1",       "debug",          "tcheck",    "npsr",
        "nobs",        "filter",       "pass",           "del",       "select",
        "modify",      "polyco",       "polyco_file",    "pred",      "global",
        "reminder",    "allParTim",    "writeres",       "allInfo",   "list",
        "name",        "pre",          "last",           "setdm",     "trimonly",
        "simulate",    "dcm",          "oldfit",         "newfit",    "veryfast",
        "noaccel",     "version",      "help",           "jbo",       "plugin",
        "plugin-dir",  "list-plugins", "noWarnings",     "fitfunc",   "splug",
        "gr",          "gr2",          "model",          "machine",   "output",
        "test",        "strict-par",   "print-pipeline", "format",    "plugin-arg",
        "file",        "outfile",
    };
    for (const char* candidate : kNames) {
        if (name == candidate) {
            return true;
        }
    }
    return false;
}

} // namespace

void rewrite_single_dash_options(int argc, char** argv, std::vector<std::string>& storage)
{
    storage.reserve(static_cast<std::size_t>(argc)); // stable .data() below
    for (int i = 1; i < argc; ++i) {
        const std::string token = argv[i];
        if (token.size() <= 2 || token[0] != '-' || token[1] == '-') {
            continue;
        }
        // Only known option names are rewritten; option VALUES may start
        // with a dash too (`-filter "-fe L-wide"`, `-set F0 -3.5`).
        const std::string body = token.substr(1);
        const std::size_t equals = body.find('=');
        const std::string name =
            equals == std::string::npos ? body : body.substr(0, equals);
        if (!is_known_long_option(name)) {
            continue;
        }
        storage.push_back("--" + body);
        argv[i] = storage.back().data();
    }
}

void configure_cli(CLI::App& app, Options& options)
{
    app.add_option("-f,--parfile",
                   options.par_tim,
                   "par and tim file pair, repeatable: -f <par> <tim>");
    app.add_option("--trace",
                   options.trace_index,
                   "trace one TOA (0-based index) through every pipeline stage");
    app.add_option(
        "--log-level",
        options.log_level,
        "log level spec: 'debug' or 'module:level,...' (e.g. 'io.parfile:debug')");
    app.add_option("--resid", options.resid_path, "write residuals to this file");
    app.add_option("-o,--outpar", options.outpar_path, "write post-fit par file");
    app.add_option("--dump-design",
                   options.design_dump_path,
                   "write the fit design matrix");
    app.add_option("--plot",
                   options.plot_device,
                   "plot residuals to this PGPLOT device (e.g. /tmp/r.ps/cps)");
    app.add_option("--plot-kind",
                   options.plot_kind,
                   "plot kind: 'time' (default) or 'freq'");
    app.add_flag("-n,--nofit", options.nofit, "disable fitting");
    app.add_flag("-w,--weighted",
                 options.weighted,
                 "weighted fit, psr_e = toaErr (default unweighted)");
    app.add_option("--clock",
                   options.clock_realization,
                   "clock realization override (beats par CLK)");
    app.add_option("--clkdir",
                   options.clock_dirs,
                   "extra clock-file search directory (repeatable)");
    app.add_option("--ephemeris",
                   options.ephemeris_override,
                   "solar system ephemeris name (DE440) or explicit file path");
    app.add_option("--fit",
                   options.fit_params,
                   "add a parameter to the fit set, value 0 if unset (repeatable)");
    app.add_option(
           "--set",
           options.set_tokens,
           "set a parameter: -set <NAME> <value>; NITS sets fit iterations (repeatable)")
        ->expected(2);
    app.add_flag("--nojump", options.nojump, "remove all JUMPs");
    app.add_flag("--norescale",
                 options.norescale,
                 "do not rescale errors by sqrt(chisq/ndof)");
    app.add_option("--epoch",
                   options.epoch_spec,
                   "re-reference the model: centre|center|left|right|MJD");
    app.add_flag("--residuals",
                 options.residuals_flag,
                 "write residuals.dat (bat-PEPOCH, residual, error)");
    app.add_flag("--writetim", options.write_tim, "write the TOAs back to out.tim");
    app.add_flag("--newpar", options.newpar, "write the post-fit par to new.par");
    app.add_flag("--qrfit", options.qrfit, "accepted; QR is already the solver");
    app.add_flag("--svdfit", options.svdfit, "solve by SVD instead of QR");
    app.add_option("--dcf,--chol",
                   options.covariance_file,
                   "covariance function file for generalised least squares fitting");
    app.add_option("--global",
                   options.global_par,
                   "global parameter file: lines with fit flag 2 fit jointly "
                   "across all -f pairs");
    app.add_option("--polyco",
                   options.polyco_spec,
                   "create a TEMPO1-style polyco file: \"MJD1 MJD2 NSPAN NCOEFF "
                   "MAXHA SITE FREQ\"");
    app.add_option("--polyco_file",
                   options.polyco_file,
                   "leading string for polyco output file names");
    app.add_option("--pred",
                   options.pred_spec,
                   "create a 2D Chebyshev predictor (t2pred.dat): \"site mjd1 "
                   "mjd2 freq1 freq2 ntimecoeff nfreqcoeff seg_length(s)\"");
    app.add_flag("--allglitch",
                 options.allglitch,
                 "fit glitch parameters even outside the data span");
    app.add_flag("--tempo1", options.tempo1, "legacy TEMPO1 emulation mode");
    app.add_option(
        "--filter",
        options.filter_flags,
        "delete TOAs matching a -flag value pair, repeatable (e.g. '-f L-wide')");
    app.add_option(
        "--pass",
        options.pass_flags,
        "keep only TOAs matching a -flag value pair, repeatable (e.g. '-f L-wide')");
    app.add_option("--del",
                   options.delete_file,
                   "delete TOAs listed by SAT MJD in this file");
    app.add_option("--select", options.select_file, "apply a PASS/REJECT selection file");
    app.add_option("--modify", options.modify_file, "rewrite flags from a modify file");
    app.add_flag("--debug", options.debug, "full debug logging + residuals.dat");
    app.add_flag("--writeres",
                 options.writeres_flag,
                 "write fit diagnostics: param.labels, prefit.res, design.matrix, "
                 "constraints.matrix, postfit.res, param.vals, cov.matrix");
    app.add_flag("--allInfo",
                 options.all_info,
                 "accepted; show all informational messages/warnings");
    app.add_flag("--list",
                 options.list_params,
                 "print the loaded parameters and observations before fitting");
    app.add_flag("--tcheck", options.tcheck, "print the per-stage timing table");
    // Accepted and ignored — no fixed pulsar/observation arrays to size.
    int ignored_alloc = 0;
    app.add_option("--npsr", ignored_alloc, "accepted, ignored (no fixed array)");
    app.add_option("--nobs", ignored_alloc, "accepted, ignored (no fixed array)");
    app.add_flag("--reminder",
                 options.reminder,
                 "append the command line to T2command.input (reference format)");
    app.add_flag("--allParTim",
                 options.all_par_tim,
                 "load every *.par in the current directory with its matching *.tim");
    app.add_option("--name",
                   options.name_override,
                   "override PSRJ/JNAME for every processed par file");
    app.add_flag("--pre",
                 options.onlypre,
                 "fit once and report the pre-fit residuals (skip the post-fit "
                 "residual pass)");
    app.add_option("--last",
                   options.last_days,
                   "fit START = last TOA SAT - <days> (SAT range)");
    app.add_option("--setdm",
                   options.setdm_file,
                   "DM file (MJD DM rows) -> per-TOA -dm flags / trim");
    app.add_flag("--trimonly",
                 options.trimonly,
                 "with -setdm: trim TOAs only, do not add -dm flags");
    app.add_option("--simulate",
                   options.simulate_amp,
                   "add <amp>/86400*sin(0.003*SAT) days to every TOA SAT");
    app.add_flag("--jbo", options.jbo, "read the .tim as a JBO binary BAT file");
    app.add_option("--plugin-dir",
                   options.plugin_dirs,
                   "extra runtime analysis-plugin search directory (repeatable; also "
                   "PHAM_PLUGIN_PATH and $PHAMETRON/plugins)");
    app.add_option(
        "--plugin",
        options.plugins,
        "run an analysis plugin after outputs: built-in name or shared-library "
        "path (repeatable)");
    app.add_option("--plugin-arg",
                   options.plugin_args,
                   "raw argument passed to every selected plugin (repeatable; use "
                   "--plugin-arg=-s when the value starts with a dash)");
    app.add_option("-s,--plugin-string",
                   options.plugin_string,
                   "template string for output plugins (legacy general2 -s)");
    app.add_option("--file",
                   options.plugin_file,
                   "template file for output plugins (legacy general2 -file)");
    app.add_option("--outfile",
                   options.plugin_outfile,
                   "output file for output plugins (legacy general2 -outfile)");
    app.add_flag("--list-plugins",
                 options.list_plugins,
                 "list built-in and discoverable runtime plugins and exit");
    app.add_flag("--noWarnings",
                 options.no_warnings,
                 "suppress warning log messages (-noWarnings compatibility)");
    app.add_option("--fitfunc",
                   options.fitfunc,
                   "legacy TEMPO2 fitFunc plugin name (only 'default' is "
                   "supported; other names report an explicit error)");
    app.add_option("--splug",
                   options.splug,
                   "legacy TEMPO2 selection plugin name (unsupported; use "
                   "-select/-filter)");
    app.add_option("--gr",
                   options.gr_plugin,
                   "legacy TEMPO2 graphical plugin name (unsupported)");
    app.add_option("--gr2",
                   options.gr2_plugin,
                   "legacy TEMPO2 ./ local graphical plugin (unsupported)");
    app.add_flag("--model",
                 options.model_flag,
                 "accepted, ignored (reference -model is a deprecated no-op)");
    app.add_option("--machine",
                   options.machine_type,
                   "accepted, ignored (TEMPO2 GUI plugin architecture tag)");
    app.add_option("--output",
                   options.output_plugin,
                   "legacy -output NAME: mapped to a pham analysis plugin "
                   "(same as --plugin NAME)");
    app.add_flag("--test",
                 options.test_env,
                 "use $TEMPO2_TEST as the runtime data root (TEMPO2 -test)");
    app.add_flag("-H,--help-extra",
                 options.help_extra,
                 "show extended help, environment variables and plugins");
    app.add_flag("--strict-par",
                 options.strict_par,
                 "treat unknown .par keywords as a parse error instead of "
                 "warning + verbatim retention");
    app.add_flag("--print-pipeline",
                 options.print_pipeline,
                 "print the residual pipeline stage order and exit");
    app.add_option("--format",
                   options.output_format,
                   "result output format: 'text' (default) or 'json'");
    // Reference flags accepted and ignored: dead variables (-dcm/-oldfit/
    // -newfit) or T2accel controls with no phametron analogue
    // (-veryfast/-noaccel).
    app.add_flag("--dcm", options.dcm, "accepted, ignored (reference dead flag)");
    app.add_flag("--oldfit", options.oldfit, "accepted, ignored (reference dead flag)");
    app.add_flag("--newfit", options.newfit, "accepted, ignored (reference dead flag)");
    app.add_flag("--veryfast", options.veryfast, "accepted, ignored (no accel path)");
    app.add_flag("--noaccel", options.noaccel, "accepted, ignored (no accel path)");
    app.add_flag("-v,--version", options.version, "print version");
}

} // namespace phametron::cli
