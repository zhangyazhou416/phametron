#pragma once

// pham CLI definition — the command line surface only: option storage,
// CLI11 registration and argv normalisation. Execution lives in runner.hpp.

#include <CLI/CLI.hpp>

#include <string>
#include <vector>

namespace phametron::cli {

/// Flat option storage: one field per CLI flag (filled by configure_cli).
struct Options {
    std::vector<std::string> par_tim;    // -f par tim (repeatable)
    std::string log_level;               // --log-level
    std::string resid_path;              // --resid
    std::string outpar_path;             // -o/--outpar
    std::string design_dump_path;        // --dump-design
    std::string plot_device;             // --plot
    std::string plot_kind = "time";      // --plot-kind
    long long trace_index = -1;          // --trace
    bool nofit = false;                  // -n
    bool weighted = false;               // -w
    std::string clock_realization;       // --clock
    std::vector<std::string> clock_dirs; // --clkdir (repeatable)
    std::string ephemeris_override;      // --ephemeris
    std::vector<std::string> fit_params; // --fit (repeatable)
    std::vector<std::string> set_tokens; // --set NAME VALUE (repeatable)
    bool nojump = false;                 // --nojump
    bool norescale = false;              // --norescale
    std::string epoch_spec;              // --epoch centre|left|right|MJD
    bool residuals_flag = false;         // --residuals -> residuals.dat
    bool write_tim = false;              // --writetim  -> out.tim
    bool newpar = false;                 // --newpar    -> new.par
    bool qrfit = false;                  // --qrfit (accepted; QR is the solver)
    bool svdfit = false;                 // --svdfit (warn: QR used)
    std::string covariance_file;
    std::string global_par;  ///< -global: parameter file whose flag-2 lines
                             ///< fit jointly across all -f pairs
    std::string polyco_spec; ///< -polyco "MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ"
    std::string polyco_file; ///< -polyco_file output name prefix
    std::string pred_spec;   ///< -pred "site mjd1 mjd2 freq1 freq2 nt nf seglen(s)"
    bool allglitch = false;  // --allglitch (fit glitches anywhere)
    bool tempo1 = false;     // --tempo1 (legacy emulation mode)
    std::vector<std::string> filter_flags; // --filter (repeatable)
    std::vector<std::string> pass_flags;   // --pass (repeatable)
    std::string delete_file;               // --del
    std::string select_file;               // --select
    std::string modify_file;               // --modify
    bool debug = false;                    // --debug
    bool writeres_flag = false;            // --writeres (fit diagnostics)
    bool all_info = false;                 // --allInfo (warnings verbosity)
    bool list_params = false;              // --list (parameter/observation dump)
    bool tcheck = false;                   // --tcheck (stage timing table)
    bool reminder = false;                 // --reminder (append T2command.input)
    bool all_par_tim = false;              // --allParTim (pair every par with its tim)
    std::string name_override;             // --name <JNAME> (override PSRJ)
    bool onlypre = false;                  // -pre: fit, keep prefit residuals
    double last_days = 0.0;                // -last <days>: START = last SAT - days
    std::string setdm_file;                // -setdm <file>: per-TOA -dm flags
    bool trimonly = false;                 // -trimonly: -setdm trims only
    double simulate_amp = 0.0;             // -simulate <amp>: SAT jitter
    bool jbo = false;                      // -jbo: read JBO binary BAT .tim
    std::vector<std::string> plugin_dirs;  // --plugin-dir (repeatable)
    std::vector<std::string> plugins;      // --plugin NAME|path (repeatable)
    std::vector<std::string> plugin_args;  // --plugin-arg (repeatable raw tokens)
    std::string plugin_string;             // -s legacy general/general2 template
    std::string plugin_file;               // -file legacy general/general2 template file
    std::string plugin_outfile;            // -outfile legacy output-plugin output file
    bool list_plugins = false;             // --list-plugins
    bool no_warnings = false;              // -noWarnings (suppress warn logs)
    std::string fitfunc;                   // -fitfunc NAME (legacy fit plugin)
    std::string splug;                     // -splug NAME (legacy select plugin)
    std::string gr_plugin;                 // -gr NAME (legacy GUI plugin)
    std::string gr2_plugin;                // -gr2 NAME (legacy GUI plugin)
    bool model_flag = false;               // -model (reference deprecated no-op)
    std::string machine_type;              // -machine (legacy GUI plugin arch)
    std::string output_plugin;             // -output NAME (maps to --plugin)
    bool test_env = false;                 // -test: use $TEMPO2_TEST runtime root
    bool help_extra = false;               // -H extended help + env + plugins
    bool strict_par = false;               // --strict-par: unknown par keyword errors
    bool print_pipeline = false;           // --print-pipeline: stages + exit
    std::string output_format = "text";    // --format: text | json
    // Reference no-ops accepted for CLI compatibility (dead / acceleration
    // flags with no phametron analogue).
    bool dcm = false;
    bool oldfit = false;
    bool newfit = false;
    bool veryfast = false;
    bool noaccel = false;
    bool version = false; // -v
};

/// Initialise the CLI logging defaults (Info level, plain stderr).
void init_logging();

/// Rewrite single-dash long options (`-clock`) into the `--clock` spelling
/// CLI11 requires. Untouched: single-character shorts (-f, -n, -w, -o, -v),
/// `--word` tokens and negative numbers (`-set F0 -3.5`).
void rewrite_single_dash_options(int argc,
                                 char** argv,
                                 std::vector<std::string>& storage);

/// Register every CLI option on `app`, filling `options`.
void configure_cli(CLI::App& app, Options& options);

} // namespace phametron::cli
