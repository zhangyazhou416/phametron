// pham operations — see operations.hpp. All numerical work lives in the
// library; each function here maps Options onto library calls.

#include "operations.hpp"

#include "phametron/clock/clock_chain.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/auto_dm.hpp"
#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/output_files.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/residual_file.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/model/update_epoch.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/plot/plot.hpp"
#include "phametron/plugin/plugin_manager.hpp"

#include "internal/log_macros.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

namespace phametron::cli {

namespace {

std::string upper_case(std::string text)
{
    for (char& c : text) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return text;
}

phametron::long_double parse_set_value(const std::string& name, const std::string& text)
{
    try {
        std::size_t consumed = 0;
        const phametron::long_double value = std::stold(text, &consumed);
        if (consumed == text.size()) {
            return value;
        }
    } catch (const std::exception&) {
    }
    PHAMETRON_THROW(ParFileError, "-set {}: '{}' is not a number", name, text);
}

std::map<std::string, double> fitted_uncertainties(const TimingModel& model)
{
    std::map<std::string, double> uncertainties;
    for (const auto& [name, parameter] : model.parameters()) {
        if ((parameter.is_fitted || parameter.is_global_fit)
            && parameter.uncertainty > 0) {
            uncertainties[name] = parameter.uncertainty;
        }
    }
    return uncertainties;
}

} // namespace

int prepare_run(Options& options)
{
    try {
        phametron::log::configure_levels(options.log_level.empty() ? "info"
                                                                   : options.log_level);
    } catch (const phametron::Error& error) {
        std::fprintf(stderr, "pham: %s\n", error.what());
        return 2;
    }

    // -debug implies full debug logging, the residuals output and timing.
    if (options.debug) {
        if (options.log_level.empty()) {
            phametron::log::configure_levels("debug");
        }
        options.residuals_flag = true;
        options.tcheck = true;
        // tempo2.C:105-108: -debug also sets writeResiduals=0xff.
        options.writeres_flag = true;
    }
    if (options.all_info) {
        // tempo2.C:151: -allInfo sets noWarnings=0 (show every warning).
        // pham already logs warnings at Info level, so this is accepted as
        // a verbosity hint only.
        PHAMETRON_LOG_INFO("cli", "-allInfo: warnings enabled");
    }
    if (options.no_warnings) {
        // tempo2.C:149-150: -noWarnings sets noWarnings=2 (suppress warning
        // messages); errors/info logs remain.
        phametron::log::set_warnings_suppressed(true);
    }
    if (!options.output_plugin.empty()) {
        // TEMPO2's -output plugin replaces textOutput; pham maps it onto the
        // runtime analysis plugin hook (standard outputs are still written).
        PHAMETRON_LOG_INFO("cli",
                           "-output {}: mapped to analysis plugin (same as "
                           "--plugin {})",
                           options.output_plugin,
                           options.output_plugin);
        options.plugins.push_back(options.output_plugin);
    }
    if (!options.fitfunc.empty() && options.fitfunc != "default") {
        std::fprintf(stderr,
                     "pham: -fitfunc %s: TEMPO2 .t2 fitFunc plugins are not "
                     "supported; use the phametron C++/C ABI libraries\n",
                     options.fitfunc.c_str());
        return 2;
    }
    if (!options.splug.empty()) {
        std::fprintf(stderr,
                     "pham: -splug %s: TEMPO2 .t2 selection plugins are not "
                     "supported; use -select/-filter or --plugin\n",
                     options.splug.c_str());
        return 2;
    }
    if (!options.gr_plugin.empty() || !options.gr2_plugin.empty()) {
        std::fprintf(stderr,
                     "pham: -gr/-gr2: TEMPO2 graphical plugins are not "
                     "supported\n");
        return 2;
    }
    if (options.model_flag) {
        PHAMETRON_LOG_DEBUG("cli",
                            "-model accepted, ignored (reference deprecated "
                            "no-op)");
    }
    if (!options.machine_type.empty()) {
        PHAMETRON_LOG_DEBUG("cli",
                            "-machine {} accepted, ignored (no .t2 plugin "
                            "architecture tag)",
                            options.machine_type);
    }
    if (options.test_env) {
        const char* test_root = std::getenv("TEMPO2_TEST");
        if (test_root == nullptr || test_root[0] == '\0') {
            std::fprintf(stderr,
                         "pham: -test requires the TEMPO2_TEST environment "
                         "variable\n");
            return 2;
        }
#if defined(_WIN32)
        _putenv_s("PHAMETRON", test_root);
#else
        setenv("PHAMETRON", test_root, 1);
#endif
        PHAMETRON_LOG_INFO("cli", "-test: runtime data root = {}", test_root);
    }

    if (options.output_format != "text" && options.output_format != "json") {
        std::fprintf(stderr,
                     "pham: --format must be 'text' or 'json' (got '%s')\n",
                     options.output_format.c_str());
        return 2;
    }

    if (options.output_format == "json") {
        bool general2_outfile = !options.plugin_outfile.empty();
        for (std::size_t i = 0; i + 1 < options.plugin_args.size(); ++i) {
            if (options.plugin_args[i] == "-outfile"
                && !options.plugin_args[i + 1].empty()) {
                general2_outfile = true;
            }
        }
        for (const std::string& plugin : options.plugins) {
            if (plugin == "matrix" || plugin == "flagOutliers") {
                std::fprintf(stderr,
                             "pham: --format json cannot be combined with plugin '%s' "
                             "because it writes summary text to stdout; use --format "
                             "text\n",
                             plugin.c_str());
                return 2;
            }
            if (plugin == "general2" && !general2_outfile) {
                std::fprintf(stderr,
                             "pham: --format json requires general2 to write to a file "
                             "(-outfile PATH); otherwise its template output would mix "
                             "with the JSON document\n");
                return 2;
            }
        }
    }

    if (options.par_tim.size() % 2 != 0) {
        std::fprintf(stderr,
                     "pham: -f expects par+tim pairs; got an odd count (%zu)\n",
                     options.par_tim.size());
        return 1;
    }

    // Compatibility errors for requested-but-absent machinery: none left in
    // the -dcf wave (-dcf/-chol GLS fitting landed with the noise milestone).
    return 0;
}

long long apply_set_tokens(phametron::TimingModel& model,
                           const std::vector<std::string>& tokens)
{
    long long nits = model.config().nits > 0 ? model.config().nits : 1;
    for (std::size_t i = 0; i + 1 < tokens.size(); i += 2) {
        const std::string name = upper_case(tokens[i]);
        const std::string& raw_value = tokens[i + 1];
        if (name == "NITS") {
            nits = std::stoll(raw_value);
            PHAMETRON_LOG_INFO("cli", "-set NITS {} fit iterations", nits);
            continue;
        }
        phametron::ParameterValue value;
        value.name = name;
        value.value = parse_set_value(name, raw_value);
        value.is_set = true;
        value.is_fitted = false;
        model.set_parameter(std::move(value));
        PHAMETRON_LOG_INFO("cli", "-set {} = {}", name, raw_value);
    }
    // -set of a linked source (e.g. -set PX) re-derives the dependent
    // parameters (DSHK PX / SINI KIN / KIN STIG / DMMODEL DM).
    phametron::resolve_parameter_links(model);
    return nits;
}

void apply_toa_selection(const TimingModel& model,
                         std::vector<ToaInput>& toas,
                         const Options& options)
{
    // -simulate <amp> (preProcess.C:214-218): every TOA's SAT gets a
    // sinusoidal jitter  amp/SECDAY * sin(0.003 * sat)  days — applied
    // before the selection filters, like the reference (preProcess runs it
    // ahead of preProcessSimple1).
    if (options.simulate_amp != 0.0) {
        for (ToaInput& toa : toas) {
            const phametron::long_double sat = toa.site_arrival_time.days;
            const phametron::long_double delta =
                (options.simulate_amp / 86400.0) * std::sin(0.003 * sat);
            toa.site_arrival_time = phametron::MJD(sat + delta);
        }
        PHAMETRON_LOG_INFO("cli", "-simulate {}", options.simulate_amp);
    }
    // Order follows the pre-process chain: -del (tim read), then
    // -filter/-pass (preProcessSimple1). The noise inflation sits between
    // this and apply_toa_modifications; -modify/-select come last.
    if (!options.delete_file.empty()) {
        apply_delete_file(toas, options.delete_file);
        PHAMETRON_LOG_INFO("cli", "-del {}", options.delete_file);
    }
    // preProcessSimple2: phaseOffset/TOFFSET time offsets are applied before
    // the filter/pass checks and jump matching.
    phametron::apply_par_toa_offsets(model, toas);
    if (!options.filter_flags.empty()) {
        apply_filter_flags(toas, options.filter_flags);
        PHAMETRON_LOG_INFO("cli", "-filter applied");
    }
    if (!options.pass_flags.empty()) {
        apply_pass_flags(toas, options.pass_flags);
        PHAMETRON_LOG_INFO("cli", "-pass applied");
    }
}

void apply_toa_modifications(std::vector<ToaInput>& toas, const Options& options)
{
    if (!options.modify_file.empty()) {
        apply_modify_file(toas, options.modify_file);
        PHAMETRON_LOG_INFO("cli", "-modify {}", options.modify_file);
    }
    // preProcessSimple2: `-to <seconds>` TOA flags adjust SAT after jump
    // matching and before setdm/select.
    phametron::apply_toa_flag_time_offsets(toas);
    // -setdm <file> / -trimonly (preProcess.C:288-310 + preProcessSimple.C:
    // 390-419): the file holds `<MJD> <DM>` rows ('#' comments skipped); the
    // first row's MJD is the start epoch. Per TOA, idx = (int)(sat − start +
    // 0.5): idx <= 0 or idx >= ndm marks the TOA deleted; otherwise, unless
    // -trimonly, the TOA receives the flag `-dm` with value "%g" of
    // dmvals[idx] (which the dispersion branch reads as an exact DM
    // override).
    if (!options.setdm_file.empty()) {
        std::ifstream in(options.setdm_file);
        if (!in) {
            PHAMETRON_THROW(FileNotFound, "cannot open DM file '{}'", options.setdm_file);
        }
        float startdmmjd = 0.0f;
        std::vector<float> dmvals;
        std::string line;
        while (std::getline(in, line)) {
            const std::size_t first = line.find_first_not_of(" \t\r");
            if (first == std::string::npos || line[first] == '#') {
                continue;
            }
            float tt = 0.0f;
            float dm = 0.0f;
            if (std::sscanf(line.c_str(), "%f %f", &tt, &dm) == 2) {
                if (dmvals.empty()) {
                    startdmmjd = tt;
                }
                dmvals.push_back(dm);
            }
        }
        for (ToaInput& toa : toas) {
            const int idx = static_cast<int>(
                toa.site_arrival_time.days
                - static_cast<phametron::long_double>(startdmmjd) + 0.5L);
            if (idx > 0) {
                if (idx >= static_cast<int>(dmvals.size())) {
                    toa.is_deleted = true;
                } else if (!options.trimonly) {
                    char buffer[64];
                    std::snprintf(
                        buffer,
                        sizeof(buffer),
                        "%g",
                        static_cast<double>(dmvals[static_cast<std::size_t>(idx)]));
                    toa.flags.push_back({ "dm", buffer });
                }
            } else {
                toa.is_deleted = true;
            }
        }
        PHAMETRON_LOG_INFO("cli", "-setdm {}", options.setdm_file);
    }
    if (!options.select_file.empty()) {
        apply_select_file(toas, options.select_file);
        PHAMETRON_LOG_INFO("cli", "-select {}", options.select_file);
    }
}

void apply_noise_inflation(const TimingModel& model, std::vector<ToaInput>& toas)
{
    phametron::apply_noise_inflation(model, toas);
}

void merge_global_par(phametron::TimingModel& model,
                      const std::string& path,
                      bool strict_unknown)
{
    const auto lines = phametron::tokenize_par_file(path);
    for (const auto& [raw_line, parsed] : lines) {
        phametron::apply_par_line_to_model(model,
                                           raw_line,
                                           parsed,
                                           path,
                                           parsed.line_number,
                                           strict_unknown);
    }
    phametron::resolve_parameter_links(model);
    PHAMETRON_LOG_INFO("cli", "merged global par {}: {} lines", path, lines.size());
}

phametron::PolycoSpec parse_polyco_spec(const std::string& spec_text)
{
    // getInputs.C: sscanf("%s %s %d %d %s %s %s") — seven whitespace
    // separated tokens, the numbers parsed with the long-double reader.
    std::istringstream stream(spec_text);
    std::string s1, s2, s3, site, s4, s5, s6;
    int nspan = 0;
    int ncoeff = 0;
    if (!(stream >> s1 >> s2 >> nspan >> ncoeff >> s3 >> site >> s5)) {
        PHAMETRON_THROW(InvalidArgument,
                        "error parsing --polyco arguments! Have: \"{}\" "
                        "(expected \"MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ\")",
                        spec_text);
    }
    phametron::PolycoSpec spec;
    spec.mjd_start = parse_set_value("MJD1", s1);
    spec.mjd_end = parse_set_value("MJD2", s2);
    spec.nspan = nspan;
    spec.ncoeff = ncoeff;
    spec.maxha = parse_set_value("MAXHA", s3);
    spec.site = site;
    spec.freq = parse_set_value("FREQ", s5);
    return spec;
}

phametron::PredictorSpec parse_predictor_spec(const std::string& spec_text)
{
    // tempo2.C:439-453: sscanf("%s %s %s %s %s %d %d %s") — eight tokens.
    std::istringstream stream(spec_text);
    std::string site, s1, s2, s3, s4, s5;
    int ntimecoeff = 0;
    int nfreqcoeff = 0;
    if (!(stream >> site >> s1 >> s2 >> s3 >> s4 >> ntimecoeff >> nfreqcoeff >> s5)) {
        PHAMETRON_LOG_ERROR("cli",
                            "error parsing --pred arguments! See pham -h. Have: \"{}\"",
                            spec_text);
        PHAMETRON_THROW(InvalidArgument,
                        "error parsing --pred arguments! Have: \"{}\" (expected "
                        "\"site mjd1 mjd2 freq1 freq2 ntimecoeff nfreqcoeff "
                        "seg_length(s)\")",
                        spec_text);
    }
    phametron::PredictorSpec spec;
    spec.site = site;
    spec.mjd_start = parse_set_value("MJD1", s1);
    spec.mjd_end = parse_set_value("MJD2", s2);
    spec.freq_start = parse_set_value("FREQ1", s3);
    spec.freq_end = parse_set_value("FREQ2", s4);
    spec.ntimecoeff = ntimecoeff;
    spec.nfreqcoeff = nfreqcoeff;
    if (spec.ntimecoeff % 2) {
        spec.ntimecoeff++;
        PHAMETRON_LOG_INFO("cli",
                           "Adjusting number of coefficients (time axis) to {} "
                           "(must be even)",
                           spec.ntimecoeff);
    }
    if (spec.nfreqcoeff % 2) {
        spec.nfreqcoeff++;
        PHAMETRON_LOG_INFO("cli",
                           "Adjusting number of coefficients (frequency axis) to {} "
                           "(must be even)",
                           spec.nfreqcoeff);
    }
    // seg_length / SECDAYl (38400 seconds -> days).
    spec.segment_length = parse_set_value("SEG_LENGTH", s5) / 86400.0L;
    return spec;
}

void sort_toas_by_sat(std::vector<ToaInput>& toas)
{
    std::sort(toas.begin(), toas.end(), [](const ToaInput& a, const ToaInput& b) {
        return a.site_arrival_time.days < b.site_arrival_time.days;
    });
}

void apply_fit_selection(phametron::TimingModel& model, const Options& options)
{
    for (const std::string& raw_name : options.fit_params) {
        const std::string name = upper_case(raw_name);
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
    if (options.nofit) {
        model.clear_fit_flags();
    }
}

void apply_model_overrides(phametron::TimingModel& model,
                           const phametron::TimFile& tim,
                           const Options& options)
{
    // readTimfile.C:593-596: a .tim MODE directive sets fitMode (0/1) and,
    // read after the par, overrides the par MODE/WEIGHT line.
    if (tim.header.mode_set) {
        model.config().weighted_fit = tim.header.mode != 0;
    }
    if (!options.name_override.empty()) {
        // preProcess.C:156: -name sets psr->name for every pulsar.
        model.config().pulsar_name = options.name_override;
    }
    if (options.nojump) {
        const std::size_t removed = model.jump_count();
        model.clear_jumps();
        PHAMETRON_LOG_INFO("cli", "-nojump: {} jump(s) removed", removed);
    }
    if (!options.clock_realization.empty()) {
        model.config().clk = options.clock_realization;
    }
    for (const std::string& dir : options.clock_dirs) {
        phametron::add_clock_search_path(dir);
    }
    if (options.last_days > 0.0 && !tim.toas.empty()) {
        // -last <days> (preProcessSimple.C:112-118): START = the last TOA's
        // SAT - last days, bound in SAT (fit flag 1).
        phametron::ParameterValue start;
        start.name = "START";
        start.value = tim.toas.back().site_arrival_time.days
                      - static_cast<phametron::long_double>(options.last_days);
        start.is_set = true;
        start.fit_flag = 1;
        start.is_fitted = true;
        model.set_parameter(std::move(start));
        PHAMETRON_LOG_INFO("cli",
                           "-last {}: START = {:.8f}",
                           options.last_days,
                           static_cast<double>(start.value));
    }
    if (!options.epoch_spec.empty()) {
        const phametron::MJD new_epoch =
            phametron::resolve_epoch_specification(model, tim.toas, options.epoch_spec);
        phametron::update_epoch(model, new_epoch);
        PHAMETRON_LOG_INFO("cli",
                           "-epoch {}: PEPOCH re-set to {:.8f}",
                           options.epoch_spec,
                           static_cast<double>(new_epoch.days));
    }

    // preProcessSimple3 FJUMP after -nojump and after selection filters:
    // append JUMP/FDJUMP entries for every distinct value of the FJUMP flag.
    phametron::generate_fjump(model, tim.toas);

    // EPHVER < 5: legacy emulation mode — TDB units, FB90 time ephemeris,
    // TEMPO T2C, no dilation, no planet Shapiro, no troposphere, NE_SW 9.961.
    const phametron::ParameterValue* ephver = model.find_parameter("EPHVER");
    const bool emulate =
        options.tempo1 || (ephver != nullptr && ephver->is_set && ephver->value < 5.0);
    if (!emulate) {
        return;
    }
    model.config().units = "TDB";
    model.config().timeeph = "FB90";
    model.config().dilate_freq = false;
    model.config().planet_shapiro = false;
    model.config().t2c = "TEMPO";
    model.config().troposphere = false;
    model.config().ne_sw = 9.961;
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(phametron::TimingModel& model,
                                                     const std::string& override_name)
{
    try {
        std::string ephem_name =
            model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
        if (!override_name.empty()) {
            ephem_name = override_name;
            model.config().ephem = ephem_name;
        }
        const std::string path =
            (model.config().ephem_direct || ephem_name.find('/') != std::string::npos)
                ? ephem_name
                : phametron::resolve_ephemeris_path(ephem_name);
        // readEphemeris.C: one_au *= IFTE_K only in SI units.
        return phametron::Ephemeris::open(path, model.config().units != "TDB");
    } catch (const phametron::Error& error) {
        PHAMETRON_LOG_WARN(
            "cli",
            "ephemeris unavailable ({}); '@'-only datasets still work without it",
            error.what());
        return nullptr;
    }
}

void dump_design_matrix(const DesignMatrix& design, const std::string& path)
{
    phametron::write_design_matrix(design, path);
    PHAMETRON_LOG_INFO("cli", "wrote design matrix to {}", path);
}

void log_fit_result(const std::vector<ToaInput>& toas,
                    const std::vector<ToaCache>& caches,
                    long long nits)
{
    const phametron::ResidualSummary summary =
        phametron::summarize_residuals(toas, caches);
    const double rms_about_zero =
        std::sqrt(summary.rms_us * summary.rms_us + summary.mean_us * summary.mean_us);
    PHAMETRON_LOG_INFO("cli",
                       "fit: {} iterations, rms postfit = {:.3f} us",
                       nits,
                       rms_about_zero);
}

void print_trace(long long trace_index,
                 const std::vector<ToaInput>& toas,
                 const std::vector<ToaCache>& caches)
{
    if (trace_index < 0) {
        return;
    }
    const auto index = static_cast<std::size_t>(trace_index);
    std::printf("%s", phametron::format_trace(index, toas[index], caches[index]).c_str());
}

void log_residual_summary(const std::vector<ToaInput>& toas,
                          const std::vector<ToaCache>& caches,
                          bool postfit)
{
    const phametron::ResidualSummary summary =
        phametron::summarize_residuals(toas, caches);
    if (summary.count == 0) {
        return;
    }
    PHAMETRON_LOG_INFO("cli",
                       "{} residuals: {} TOAs, mean = {:.3f} us, rms = {:.3f} us",
                       postfit ? "postfit" : "prefit",
                       summary.count,
                       summary.mean_us,
                       summary.rms_us);
}

void print_stage_timings(const std::vector<StageTiming>& timings)
{
    if (timings.empty()) {
        return;
    }
    double total_ms = 0.0;
    for (const StageTiming& timing : timings) {
        total_ms += timing.milliseconds;
    }
    PHAMETRON_LOG_INFO("cli", "stage timing:");
    for (const StageTiming& timing : timings) {
        PHAMETRON_LOG_INFO("cli",
                           "  {:<22} {:8.3f} ms  ({:5.1f}%)",
                           timing.stage,
                           timing.milliseconds,
                           total_ms > 0.0 ? 100.0 * timing.milliseconds / total_ms : 0.0);
    }
    PHAMETRON_LOG_INFO("cli", "  {:<22} {:8.3f} ms", "total", total_ms);
}

void print_parameter_listing(const phametron::TimingModel& model,
                             const std::vector<phametron::ToaInput>& toas,
                             const std::vector<phametron::ToaCache>& caches)
{
    // Reference: tempo2.C:559 calls displayParameters(13, ...) at iteration 0
    // when -list is given. The reference dump prints observation/clock/
    // ephemeris tables but not the parameter values themselves; pham prints
    // the parameter table as well (see docs/DEVIATIONS.md).
    std::printf("\n\n");
    std::printf("Parameter values and observation tables (-list):\n\n");
    std::printf("Pulsar Parameters:\n\n");
    std::printf("Pulsar name          = %s\n", model.config().pulsar_name.c_str());
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_set) {
            continue;
        }
        char value_text[64];
        std::snprintf(value_text,
                      sizeof(value_text),
                      "%.15g",
                      static_cast<double>(parameter.value));
        if (parameter.uncertainty > 0) {
            std::printf("%-12s = %-24s fit=%d err=%.6g\n",
                        name.c_str(),
                        value_text,
                        parameter.is_fitted ? 1 : 0,
                        static_cast<double>(parameter.uncertainty));
        } else {
            std::printf("%-12s = %-24s fit=%d\n",
                        name.c_str(),
                        value_text,
                        parameter.is_fitted ? 1 : 0);
        }
    }

    std::printf("\n\nObservations:\n\n");
    std::printf("Number of observations = %zu\n", toas.size());
    std::printf("------------------------------------------------------------------------"
                "--------\n");
    std::printf("   #  | SAT                  | Clock correction(s) |\n");
    std::printf("------------------------------------------------------------------------"
                "--------\n");
    for (std::size_t i = 0; i < toas.size(); ++i) {
        char sat_text[64];
        std::snprintf(sat_text,
                      sizeof(sat_text),
                      "%.15Lf",
                      static_cast<long double>(toas[i].site_arrival_time.days));
        const double clock = i < caches.size() ? caches[i].clock_correction_seconds : 0.0;
        std::printf("|%4zu | %-20s | %-14.7g |%s\n",
                    i + 1,
                    sat_text,
                    clock,
                    toas[i].is_deleted ? " (deleted)" : "");
    }
    std::printf("------------------------------------------------------------------------"
                "--------\n");

    if (!caches.empty() && caches.size() == toas.size()) {
        std::printf("\n");
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        std::printf("MJD                 OBS->EARTH1   OBS->EARTH2  OBS->EARTH3  "
                    "SITEVEL1    SITEVEL2     SITEVEL3\n");
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        for (std::size_t i = 0; i < toas.size(); ++i) {
            char mjd_text[64];
            std::snprintf(mjd_text,
                          sizeof(mjd_text),
                          "%.5Lf",
                          static_cast<long double>(toas[i].site_arrival_time.days));
            std::printf("%s %12.5e %-12.5e %-12.5e %-12.5e %-12.5e %-12.5e\n",
                        mjd_text,
                        caches[i].observatory_earth[0],
                        caches[i].observatory_earth[1],
                        caches[i].observatory_earth[2],
                        caches[i].site_velocity[0],
                        caches[i].site_velocity[1],
                        caches[i].site_velocity[2]);
        }
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        std::printf("\nExtra Delays:\n\n");
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        std::printf("MJD                  ShapiroSun          TDIS               Roemer  "
                    "         BAT\n");
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        for (std::size_t i = 0; i < toas.size(); ++i) {
            char sat_text[64];
            std::snprintf(sat_text,
                          sizeof(sat_text),
                          "%.15Lf",
                          static_cast<long double>(toas[i].site_arrival_time.days));
            std::printf("%s %.12e %.12e %.10f %.10f\n",
                        sat_text,
                        caches[i].shapiro_sun_seconds,
                        caches[i].tdis1_seconds + caches[i].tdis2_seconds,
                        caches[i].roemer_seconds,
                        static_cast<double>(caches[i].barycentric_arrival_time.days));
        }
        std::printf("--------------------------------------------------------------------"
                    "------------------------------------------\n");
        std::printf("\nEphemeris information:\n\n");
        std::printf("3-vector pointing at pulsar       = (%-13.13f,%-13.13f,%13.13f)\n",
                    caches[0].psr_position[0],
                    caches[0].psr_position[1],
                    caches[0].psr_position[2]);
    }
}

void print_plugins(const Options& options)
{
    phametron::PluginManager manager;
    for (const std::string& directory : options.plugin_dirs) {
        manager.add_search_path(directory);
    }
    manager.discover();
    const std::vector<phametron::PluginInfo> plugins = manager.list();
    std::printf("Available plugins (%zu):\n", plugins.size());
    for (const phametron::PluginInfo& plugin : plugins) {
        if (plugin.builtin) {
            std::printf("  %-20s %-10s [builtin] %s\n",
                        plugin.name.c_str(),
                        plugin.version.c_str(),
                        plugin.description.c_str());
        } else {
            std::printf("  %-20s %-10s %s  (%s)\n",
                        plugin.name.c_str(),
                        plugin.version.c_str(),
                        plugin.description.c_str(),
                        plugin.path.c_str());
        }
    }
}

void print_help_extra(const Options& options)
{
    std::printf("\nCurrent Environment:\n");
    auto show_env = [](const char* name) {
        const char* value = std::getenv(name);
        if (value != nullptr && value[0] != '\0') {
            std::printf("   $%s='%s'\n", name, value);
        } else {
            std::printf("   $%s is unset\n", name);
        }
    };
    show_env("PHAMETRON");
    show_env("PHAMETRON_LOG_LEVEL");
    show_env("TEMPO2_CLOCK_DIR");
    show_env("TEMPO2_ALIAS");
    show_env("PHAM_PLUGIN_PATH");
    show_env("TEMPO2_PLUG_PATH");
    std::printf("\n");
    print_plugins(options);
}

void print_pipeline()
{
    std::printf("Residual pipeline stage order (phametron/pipeline):\n");
    std::printf("  1. clock_corrections   site clock -> target clock (skipped for "
                "@/satellite)\n");
    std::printf("  2. solar_system        ephemeris lookup/TT-TDB/Roemer/Shapiro/BAT\n");
    std::printf("  3. shklovskii          Shklovskii secular delay\n");
    std::printf(
        "  4. binary_delay        binary orbit delay (configured BINARY model)\n");
    std::printf("  5. match_jumps         JUMP condition matching\n");
    std::printf("  6. match_fdjumps       frequency-dependent JUMP matching\n");
    std::printf("  7. spin_phase          spin + phase components\n");
    std::printf("  8. gwecc_phase         GWECC eccentric binary (conditional)\n");
    std::printf("  9. residual_formation  TZR/MEAN reference, fold, /F0, phase jumps\n");
}

namespace {

std::string json_escape(const std::string& text)
{
    std::string out;
    out.reserve(text.size() + 2);
    for (char c : text) {
        switch (c) {
        case '\"':
            out += "\\\"";
            break;
        case '\\':
            out += "\\\\";
            break;
        case '\n':
            out += "\\n";
            break;
        case '\r':
            out += "\\r";
            break;
        case '\t':
            out += "\\t";
            break;
        default:
            if (static_cast<unsigned char>(c) < 0x20) {
                char buf[8];
                std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                out += buf;
            } else {
                out.push_back(c);
            }
        }
    }
    return out;
}

void append_json_number(std::string& out, double value)
{
    if (!std::isfinite(value)) {
        out += "null";
        return;
    }
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", value);
    out += buf;
}

} // namespace

std::string format_json_result(const phametron::TimingModel& model,
                               const phametron::TimFile& tim,
                               const std::vector<phametron::ToaCache>& caches,
                               bool fitted)
{
    const phametron::ResidualSummary summary =
        phametron::summarize_residuals(tim.toas, caches);
    const double rms_about_zero =
        std::sqrt(summary.rms_us * summary.rms_us + summary.mean_us * summary.mean_us);
    std::string out;
    out.reserve(4096);
    out += "{\n";
    out += "  \"pulsar\": \"" + json_escape(model.config().pulsar_name) + "\",\n";
    out += "  \"n_toas\": " + std::to_string(tim.toas.size()) + ",\n";
    out += "  \"n_used\": " + std::to_string(summary.count) + ",\n";
    out += "  \"residuals\": {\"mean_us\": ";
    append_json_number(out, summary.mean_us);
    out += ", \"rms_us\": ";
    append_json_number(out, summary.rms_us);
    out += ", \"rms_about_zero_us\": ";
    append_json_number(out, rms_about_zero);
    out += "},\n";

    out += "  \"parameters\": {";
    bool first_param = true;
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_set) {
            continue;
        }
        out += first_param ? "\n" : ",\n";
        first_param = false;
        out += "    \"" + json_escape(name) + "\": {\"value\": ";
        append_json_number(out, static_cast<double>(parameter.value));
        out += ", \"uncertainty\": ";
        append_json_number(out, static_cast<double>(parameter.uncertainty));
        const int effective_fit =
            parameter.is_global_fit ? 2 : (parameter.is_fitted ? 1 : parameter.fit_flag);
        out += ", \"fit_flag\": " + std::to_string(effective_fit);
        out += ", \"is_fitted\": ";
        out += parameter.is_fitted ? "true" : "false";
        out += "}";
    }
    if (!first_param) {
        out += "\n  ";
    }
    out += "},\n";

    out += "  \"fit\": {\"performed\": ";
    out += fitted ? "true" : "false";
    out += ", \"fitted_parameters\": [";
    bool first_fit = true;
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_fitted && !parameter.is_global_fit) {
            continue;
        }
        if (!first_fit) {
            out += ", ";
        }
        first_fit = false;
        out += "\"" + json_escape(name) + "\"";
    }
    out += "]},\n";

    out += "  \"toas\": [";
    for (std::size_t i = 0; i < tim.toas.size(); ++i) {
        out += i == 0 ? "\n" : ",\n";
        out += "    {\"sat_mjd\": ";
        append_json_number(out, static_cast<double>(tim.toas[i].site_arrival_time.days));
        out += ", \"bat_mjd\": ";
        if (i < caches.size()) {
            append_json_number(
                out,
                static_cast<double>(caches[i].barycentric_arrival_time.days));
        } else {
            out += "null";
        }
        out += ", \"residual_s\": ";
        if (i < caches.size()) {
            append_json_number(out, static_cast<double>(caches[i].residual.value));
        } else {
            out += "null";
        }
        out += ", \"error_s\": ";
        append_json_number(out,
                           static_cast<double>(tim.toas[i].toa_uncertainty_us) * 1.0e-6);
        out += ", \"freq_mhz\": ";
        append_json_number(out, tim.toas[i].observing_frequency_mhz);
        out += ", \"deleted\": ";
        out += tim.toas[i].is_deleted ? "true" : "false";
        out += ", \"site\": \"" + json_escape(tim.toas[i].observatory_id) + "\"}";
    }
    if (!tim.toas.empty()) {
        out += "\n  ";
    }
    out += "]\n}";
    return out;
}

namespace {

std::string format_int(const char* fmt, int value)
{
    char buffer[128];
    std::snprintf(buffer, sizeof(buffer), fmt, value);
    return buffer;
}

/// Reference getLabel() display name for a matrix column (TEMPO2
/// matrix_plug.C): YOFF, JUMP_<n>, _DM_/_CM_<mjd>, or the parameter's
/// shortlabel with the reference's array/fallback conventions.
std::string reference_display_label(const phametron::TimingModel& model,
                                    const std::string& enum_label,
                                    int counter)
{
    if (enum_label == "param_ZERO") {
        return "YOFF";
    }
    if (enum_label == "param_JUMP") {
        return "JUMP_" + std::to_string(counter);
    }
    if (enum_label == "param_FDJUMP") {
        return "FDJUMP_" + std::to_string(counter);
    }
    if (enum_label == "param_dmmodel") {
        const phametron::DmoffsState& table = model.dmoffs_table();
        if (counter >= 0 && static_cast<std::size_t>(counter) < table.dm_mjd.size()) {
            char buffer[64];
            std::snprintf(
                buffer,
                sizeof(buffer),
                "_DM_%.1f",
                static_cast<double>(table.dm_mjd[static_cast<std::size_t>(counter)]));
            return buffer;
        }
        const int cm_index = counter - static_cast<int>(table.dm_mjd.size());
        if (cm_index >= 0 && static_cast<std::size_t>(cm_index) < table.cm_mjd.size()) {
            char buffer[64];
            std::snprintf(
                buffer,
                sizeof(buffer),
                "_CM_%.1f",
                static_cast<double>(table.cm_mjd[static_cast<std::size_t>(cm_index)]));
            return buffer;
        }
        return "DMMODEL";
    }
    const std::string name =
        enum_label.rfind("param_", 0) == 0 ? enum_label.substr(6) : enum_label;
    if (name == "f") {
        return "F" + std::to_string(counter);
    }
    if (name == "fb") {
        return "FB" + std::to_string(counter);
    }
    if (name == "dm") {
        return counter == 0 ? "DM" : "DM" + std::to_string(counter);
    }
    if (name == "cm") {
        return counter == 0 ? "CM" : "CM" + std::to_string(counter);
    }
    if (name == "fd") {
        return "FD" + std::to_string(counter + 1);
    }
    if (name == "dmx") {
        return format_int("DMX_%04d", counter + 1);
    }
    if (name == "chromx") {
        return format_int("CHROMX_%04d", counter + 1);
    }
    if (name == "sx") {
        return format_int("SX_%04d", counter + 1);
    }
    if (name == "dmassplanet") {
        return "DMASSPLANET" + std::to_string(counter + 1);
    }
    if (name == "dphaseplanet") {
        return "DPHASEPLANET" + std::to_string(counter + 1);
    }
    if (name == "bpjep" || name == "bpjph" || name == "bpja1" || name == "bpjec"
        || name == "bpjom" || name == "bpjpb") {
        std::string base;
        if (name == "bpjep")
            base = "BPJEP_";
        else if (name == "bpjph")
            base = "BPJPH_";
        else if (name == "bpja1")
            base = "BPJA1_";
        else if (name == "bpjec")
            base = "BPJEC_";
        else if (name == "bpjom")
            base = "BPJOM_";
        else
            base = "BPJPB_";
        return base + std::to_string(counter + 1);
    }
    {
        const std::map<std::string, std::string> glitch = {
            { "glep", "GLEP_" },   { "glph", "GLPH_" },
            { "glf0", "GLF0_" },   { "glf1", "GLF1_" },
            { "glf2", "GLF2_" },   { "glf0d", "GLF0D_" },
            { "gltd", "GLTD_" },   { "glf0d2", "GLF0D2_" },
            { "gltd2", "GLTD2_" }, { "glf0d3", "GLF0D3_" },
            { "gltd3", "GLTD3_" }, { "stateSwitchT", "SWITCH_" },
        };
        const auto it = glitch.find(name);
        if (it != glitch.end()) {
            return it->second + std::to_string(counter + 1);
        }
        const std::map<std::string, std::string> event = {
            { "expep", "EXPEP_" },
            { "expph", "EXPPH_" },
            { "exptau", "EXPTAU_" },
            { "expindex", "EXPINDEX_" },
            { "gausep", "GAUSEP_" },
            { "gausamp", "GAUSAMP_" },
            { "gaussig", "GAUSSIG_" },
            { "gausindex", "GAUSINDEX_" },
            { "nudot_epoch", "NUDOT_EPOCH_" },
            { "nudot_amp", "NUDOT_AMP_" },
            { "nudot_transition_time", "NUDOT_TIME_" },
        };
        const auto eit = event.find(name);
        if (eit != event.end()) {
            return eit->second + std::to_string(counter + 1);
        }
    }
    if (name == "t0" || name == "pb" || name == "ecc" || name == "om" || name == "a1"
        || name == "a1dot" || name == "a2dot" || name == "pbdot") {
        static const std::map<std::string, std::string> base = {
            { "t0", "T0" },       { "pb", "PB" },       { "ecc", "ECC" },
            { "om", "OM" },       { "a1", "A1" },       { "a1dot", "XDOT" },
            { "a2dot", "X2DOT" }, { "pbdot", "PBDOT" },
        };
        const std::string& b = base.at(name);
        return counter == 0 ? b : b + "_" + std::to_string(counter + 1);
    }
    if (name == "gwm_amp") {
        return counter == 0 ? "GWM_AMP" : (counter == 1 ? "GWM_AMP_2" : "");
    }
    if (name == "gwcs_amp") {
        return counter == 0 ? "GWCS_AMP1" : (counter == 1 ? "GWCS_AMP2" : "");
    }
    if (name == "gwb_amp") {
        return counter == 0 ? "GWB_AMP" : (counter == 1 ? "GWB_AMP_2" : "");
    }
    if (name == "raj" || name == "decj" || name == "tel_dx" || name == "tel_dy"
        || name == "tel_dz" || name == "gwecc") {
        static const std::map<std::string, std::string> base = {
            { "raj", "RAJ" },       { "decj", "DECJ" },     { "tel_dx", "TEL_DX" },
            { "tel_dy", "TEL_DY" }, { "tel_dz", "TEL_DZ" }, { "gwecc", "GWECC_AMP" },
        };
        return counter == 0 ? base.at(name) : "";
    }
    if (name == "telx" || name == "tely" || name == "telz") {
        const std::string base =
            name == "telx" ? "TELX" : (name == "tely" ? "TELY" : "TELZ");
        return counter == 0 ? base : base + std::to_string(counter);
    }
    static const std::map<std::string, std::string> kBase = {
        { "raj", "RAJ" },
        { "decj", "DECJ" },
        { "fddi", "FDDI" },
        { "fddc", "FDDC" },
        { "dm", "DM" },
        { "cm", "CM" },
        { "px", "PX" },
        { "dm_sin1yr", "DM_S1YR" },
        { "dm_cos1yr", "DM_C1YR" },
        { "daop", "IPERHARM" },
        { "pmrv", "PMRV" },
        { "tres", "TRES" },
        { "ephver", "EPHVER" },
        { "pmra", "PMRA" },
        { "pmdec", "PMDEC" },
        { "pmra2", "PMRA2" },
        { "pmdec2", "PMDEC2" },
        { "posepoch", "POSEPOCH" },
        { "waveepoch", "WAVEEPOCH" },
        { "waveepoch_dm", "WAVEEPOCHD" },
        { "gwm_amp", "GWM_AMP" },
        { "gwcs_amp", "GWCS_AMP1" },
        { "gwb_amp", "GWB_AMP" },
        { "gwecc", "GWECC_AMP" },
        { "tel_dx", "TEL_DX" },
        { "tel_dy", "TEL_DY" },
        { "tel_dz", "TEL_DZ" },
        { "tel_vx", "TEL_VX" },
        { "tel_vy", "TEL_VY" },
        { "tel_vz", "TEL_VZ" },
        { "tel_x0", "TEL_X0" },
        { "tel_y0", "TEL_Y0" },
        { "tel_z0", "TEL_Z0" },
        { "ifunc", "IFUNC" },
        { "orbifunc", "ORBIFUNC" },
        { "df1", "DF1" },
        { "clk_offs", "CLK_OFFS" },
        { "quad_ifunc_p", "QIFUNC_p" },
        { "quad_ifunc_c", "QIFUNC_c" },
        { "pepoch", "PEPOCH" },
        { "dmepoch", "DMEPOCH" },
        { "start", "START" },
        { "finish", "FINISH" },
        { "track", "TRACK" },
        { "dshk", "DSHK" },
        { "iperharm", "IPERHARM" },
        { "telx", "TELX" },
        { "tely", "TELY" },
        { "telz", "TELZ" },
        { "telEpoch", "TELEPOCH" },
        { "t0", "T0" },
        { "pb", "PB" },
        { "a1", "A1" },
        { "om", "OM" },
        { "e2dot", "E2DOT" },
        { "edot", "EDOT" },
        { "ecc", "ECC" },
        { "kom", "KOM" },
        { "kin", "KIN" },
        { "shapmax", "SHAPMAX" },
        { "m2", "M2" },
        { "mtot", "MTOT" },
        { "dr", "DR" },
        { "dth", "DTH" },
        { "a0", "A0" },
        { "b0", "B0" },
        { "bp", "BP" },
        { "bpp", "BPP" },
        { "dtheta", "DTHETA" },
        { "sini", "SINI" },
        { "h3", "H3" },
        { "stig", "STIG" },
        { "h4", "H4" },
        { "nharm", "NHARM" },
        { "gamma", "GAMMA" },
        { "pbdot", "PBDOT" },
        { "pb2dot", "PB2DOT" },
        { "xpbdot", "XPBDOT" },
        { "a1dot", "XDOT" },
        { "a2dot", "X2DOT" },
        { "xomdot", "XOMDOT" },
        { "afac", "AFAC" },
        { "omdot", "OMDOT" },
        { "om2dot", "OM2DOT" },
        { "orbpx", "ORBPX" },
        { "tasc", "TASC" },
        { "eps1", "EPS1" },
        { "eps1dot", "EPS1DOT" },
        { "eps2", "EPS2" },
        { "eps2dot", "EPS2DOT" },
        { "tzrmjd", "TZRMJD" },
        { "tzrfrq", "TZRFRQ" },
        { "tspan", "TSPAN" },
        { "brake", "BRAKE" },
        { "ne_sw", "NE_SW" },
        { "ne_sw_sin", "NE_SW_SIN" },
        { "ne_sw_ifunc", "NE_SW_IFUNC" },
        { "wave_om", "WAVE_OM" },
        { "wave_dm", "WAVE_DM" },
        { "quad_om", "QUAD_OM" },
        { "dmmodel", "DMMODEL" },
        { "gwsingle", "GW_OMEGA" },
    };
    const auto it = kBase.find(name);
    if (it != kBase.end()) {
        return counter == 0 ? it->second : it->second + "_" + std::to_string(counter);
    }
    // Parameters whose reference shortlabel is never initialised (noise
    // families, shapevent, etc.): aSize is 1, so counter 0 prints an empty
    // label and counters >= 1 fall back to shortlabel[0]_<counter> ("_1").
    return counter == 0 ? "" : "_" + std::to_string(counter);
}


phametron::PluginDataset
make_plugin_dataset(const phametron::TimingModel& model,
                    const phametron::TimFile& tim,
                    const std::vector<phametron::ToaCache>& caches,
                    const std::vector<long double>* prefit_residual_seconds)
{
    phametron::PluginDataset dataset;
    dataset.pulsar_name = model.config().pulsar_name;
    const std::size_t n = tim.toas.size();

    // Base snapshot (ABI v1 core arrays).
    dataset.sat_mjd.resize(n);
    dataset.bat_mjd.assign(n, 0.0);
    dataset.residual_seconds.assign(n, 0.0);
    dataset.error_seconds.resize(n);
    dataset.freq_mhz.resize(n);
    dataset.deleted.resize(n);
    dataset.sites.resize(n);

    // Extended snapshot arrays (all sized to n; the manager exposes each as a
    // pointer only when its size matches the dataset).
    dataset.sat_mjd_ld.resize(n);
    dataset.bat_mjd_ld.resize(n);
    dataset.bbat_mjd_ld.resize(n);
    dataset.pet_mjd_ld.resize(n);
    dataset.torb_seconds_ld.resize(n);
    dataset.residual_seconds_ld.resize(n);
    dataset.residualtn_seconds_ld.resize(n);
    dataset.phase_cycles.resize(n);
    dataset.tt_tb_correction_seconds_ld.resize(n);
    dataset.ut1_correction_seconds_ld.resize(n);
    dataset.roemer_seconds_ld.resize(n);
    dataset.pulse_number.resize(n);
    dataset.prefit_residual_seconds_ld.assign(n, 0.0L);
    if (prefit_residual_seconds != nullptr && prefit_residual_seconds->size() == n) {
        dataset.prefit_residual_seconds_ld = *prefit_residual_seconds;
    }
    dataset.archive.resize(n);
    dataset.flag_offsets.reserve(n + 1);
    dataset.flag_offsets.push_back(0);
    dataset.clock_step_offsets.reserve(n + 1);
    dataset.clock_step_offsets.push_back(0);
    dataset.clock_correction_seconds.resize(n);
    dataset.error_us.resize(n);
    dataset.freq_ssb_hz.resize(n);
    dataset.einstein_rate.resize(n);
    dataset.shapiro_sun_seconds.resize(n);
    dataset.shapiro_planet_seconds.assign(n * 5, 0.0);
    dataset.troposphere_seconds.resize(n);
    dataset.tdis1_seconds.resize(n);
    dataset.tdis2_seconds.resize(n);
    dataset.spherical_solar_wind.resize(n);
    dataset.average_residual_seconds.resize(n);
    dataset.average_error_seconds.resize(n);
    dataset.earth_ssb.assign(n * 3, 0.0);
    dataset.earth_ssb_velocity.assign(n * 3, 0.0);
    dataset.sun_ssb.assign(n * 3, 0.0);
    dataset.sun_earth.assign(n * 3, 0.0);
    dataset.observatory_earth.assign(n * 3, 0.0);
    dataset.site_velocity.assign(n * 3, 0.0);
    dataset.zenith.assign(n * 3, 0.0);
    dataset.psr_position.assign(n * 3, 0.0);

    for (std::size_t i = 0; i < n; ++i) {
        const phametron::ToaInput& toa = tim.toas[i];
        dataset.sat_mjd[i] = static_cast<double>(toa.site_arrival_time.days);
        dataset.sat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.bat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.bbat_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.pet_mjd_ld[i] = toa.site_arrival_time.days;
        dataset.archive[i] = toa.source_archive;
        for (const phametron::ToaFlag& flag : toa.flags) {
            std::string name = flag.name;
            if (name.empty() || name[0] != '-') {
                name = "-" + name;
            }
            dataset.flag_names.push_back(std::move(name));
            dataset.flag_values.push_back(flag.value);
        }
        dataset.flag_offsets.push_back(
            static_cast<std::uint32_t>(dataset.flag_names.size()));
        if (i < caches.size()) {
            const phametron::ToaCache& cache = caches[i];
            dataset.bat_mjd[i] = static_cast<double>(cache.barycentric_arrival_time.days);
            dataset.residual_seconds[i] = static_cast<double>(cache.residual.value);
            dataset.bat_mjd_ld[i] = cache.bat_before_shklovskii.days;
            dataset.bbat_mjd_ld[i] = cache.barycentric_arrival_time.days;
            dataset.torb_seconds_ld[i] = cache.binary_delay_seconds;
            dataset.pet_mjd_ld[i] =
                cache.barycentric_arrival_time.days
                - cache.binary_delay_seconds / static_cast<long double>(86400.0);
            dataset.residual_seconds_ld[i] = cache.residual.value;
            dataset.residualtn_seconds_ld[i] = cache.residualtn_seconds;
            dataset.phase_cycles[i] = cache.phase_cycles;
            dataset.tt_tb_correction_seconds_ld[i] = cache.tt_tb_correction_seconds;
            dataset.ut1_correction_seconds_ld[i] =
                static_cast<long double>(cache.ut1_correction_seconds);
            dataset.roemer_seconds_ld[i] = static_cast<long double>(cache.roemer_seconds);
            dataset.pulse_number[i] = cache.pulse_number;
            dataset.clock_correction_seconds[i] = cache.clock_correction_seconds;
            for (const phametron::ToaClockStep& step : cache.clock_steps) {
                dataset.clock_step_corrections.push_back(step.correction);
                dataset.clock_step_corrects_to.push_back(step.corrects_to);
            }
            dataset.clock_step_offsets.push_back(
                static_cast<std::uint32_t>(dataset.clock_step_corrections.size()));
            dataset.freq_ssb_hz[i] = cache.freq_ssb_hz;
            dataset.einstein_rate[i] = cache.einstein_rate;
            dataset.shapiro_sun_seconds[i] = cache.shapiro_sun_seconds;
            for (int k = 0; k < 5; ++k) {
                dataset.shapiro_planet_seconds[i * 5 + static_cast<std::size_t>(k)] =
                    cache.shapiro_planet_seconds[k];
            }
            dataset.troposphere_seconds[i] = cache.troposphere_seconds;
            dataset.tdis1_seconds[i] = cache.tdis1_seconds;
            dataset.tdis2_seconds[i] = cache.tdis2_seconds;
            dataset.spherical_solar_wind[i] = cache.spherical_solar_wind;
            dataset.average_residual_seconds[i] = cache.average_residual_seconds;
            dataset.average_error_seconds[i] = cache.average_error_seconds;
            for (std::size_t k = 0; k < 3; ++k) {
                const std::size_t j = i * 3 + k;
                dataset.earth_ssb[j] = cache.earth_ssb[k];
                dataset.earth_ssb_velocity[j] = cache.earth_ssb_velocity[k];
                dataset.sun_ssb[j] = cache.sun_ssb[k];
                dataset.sun_earth[j] = cache.sun_earth[k];
                dataset.observatory_earth[j] = cache.observatory_earth[k];
                dataset.site_velocity[j] = cache.site_velocity[k];
                dataset.zenith[j] = cache.zenith[k];
                dataset.psr_position[j] = cache.psr_position[k];
            }
        } else {
            dataset.clock_step_offsets.push_back(
                static_cast<std::uint32_t>(dataset.clock_step_corrections.size()));
        }
        dataset.error_seconds[i] = toa.toa_uncertainty_us * 1.0e-6;
        dataset.error_us[i] = toa.toa_uncertainty_us;
        dataset.freq_mhz[i] = toa.observing_frequency_mhz;
        dataset.deleted[i] = toa.is_deleted ? 1 : 0;
        dataset.sites[i] = toa.observatory_id;
    }

    // TempoNest fitted realisations/errors (exposed only when sized to the
    // TOA sequence; squared accumulators are square-rooted like t2fit_postfit).
    const phametron::NoiseParameters& noise = model.noise();
    auto copy_if_sized = [n](const std::vector<double>& source,
                             std::vector<double>& target,
                             bool sqrt_values = false) {
        target.assign(n, 0.0);
        if (source.size() != n) {
            return;
        }
        for (std::size_t i = 0; i < n; ++i) {
            target[i] = sqrt_values ? std::sqrt(std::max(0.0, source[i])) : source[i];
        }
    };
    copy_if_sized(noise.tn_red_signal, dataset.tn_red_signal);
    copy_if_sized(noise.tn_dm_signal, dataset.tn_dm_signal);
    copy_if_sized(noise.tn_chrom_signal, dataset.tn_chrom_signal);
    copy_if_sized(noise.swgp_signal, dataset.swgp_signal);
    copy_if_sized(noise.tn_white_signal, dataset.tn_white_signal);
    copy_if_sized(noise.tn_red_err_sq, dataset.tn_red_err, true);
    copy_if_sized(noise.tn_dm_err_sq, dataset.tn_dm_err, true);
    copy_if_sized(noise.tn_chrom_err_sq, dataset.tn_chrom_err, true);
    copy_if_sized(noise.swgp_err_sq, dataset.swgp_err, true);
    copy_if_sized(noise.tn_white_err_sq, dataset.tn_white_err, true);

    // Host callbacks: parameter lookup, model-level sky state and design
    // matrix derivatives (general2's d_<param> token).
    dataset.get_parameter = [&model](const std::string& raw,
                                     phametron::PluginParameter& out) {
        const std::string name = upper_case(raw);
        const phametron::ParameterValue* parameter = model.find_parameter(name);
        if (parameter == nullptr) {
            return false;
        }
        out.value = parameter->value;
        out.uncertainty = static_cast<double>(parameter->uncertainty);
        out.is_set = parameter->is_set;
        out.fit_flag = parameter->fit_flag;
        return true;
    };
    dataset.get_pulsar_state = [&model](double position[3], double velocity[3]) {
        const phametron::PulsarSkyState sky = phametron::compute_sky_state(model);
        for (int k = 0; k < 3; ++k) {
            position[k] = sky.position[k];
            velocity[k] = sky.velocity[k];
        }
    };
    dataset.get_derivative = [&model, &tim, &caches](std::uint32_t toa_index,
                                                     const std::string& raw,
                                                     double& value) -> bool {
        if (toa_index >= tim.toas.size() || toa_index >= caches.size()) {
            return false;
        }
        const std::string name = upper_case(raw);
        const phametron::ToaInput& toa = tim.toas[toa_index];
        const phametron::ToaCache& cache = caches[toa_index];
        const double x_days = static_cast<double>(cache.barycentric_arrival_time.days
                                                  - model.numeric_or("PEPOCH", 0.0L));
        const phametron::ColumnContext ctx{ model, toa, cache, name, toa_index, x_days };
        try {
            value = phametron::fit_column_value(phametron::fit_column_family(name), ctx);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.write_tim_with_flag =
        [&model, &tim](const std::string& path,
                       const std::string& flag_name,
                       const std::vector<std::optional<std::string>>& values,
                       const std::string& remove_flag) -> bool {
        std::string normalized_flag = flag_name;
        if (!normalized_flag.empty() && normalized_flag[0] == '-') {
            normalized_flag.erase(0, 1);
        }
        std::string normalized_remove = remove_flag;
        if (!normalized_remove.empty() && normalized_remove[0] == '-') {
            normalized_remove.erase(0, 1);
        }
        std::vector<phametron::ToaInput> toas = tim.toas;
        for (std::size_t i = 0; i < toas.size(); ++i) {
            if (!normalized_remove.empty()) {
                auto& flags = toas[i].flags;
                flags.erase(
                    std::remove_if(flags.begin(),
                                   flags.end(),
                                   [&normalized_remove](const phametron::ToaFlag& flag) {
                                       return flag.name == normalized_remove;
                                   }),
                    flags.end());
            }
            if (i < values.size() && values[i].has_value() && !normalized_flag.empty()) {
                bool replaced = false;
                for (phametron::ToaFlag& flag : toas[i].flags) {
                    if (flag.name == normalized_flag) {
                        flag.value = *values[i];
                        replaced = true;
                        break;
                    }
                }
                if (!replaced) {
                    toas[i].flags.push_back(
                        phametron::ToaFlag{ normalized_flag, *values[i] });
                }
            }
        }
        try {
            phametron::write_tim_file(toas,
                                      path,
                                      model.config().weighted_fit,
                                      model.noise(),
                                      &model);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.write_tim_edited =
        [&model, &tim](const std::string& path,
                       const std::vector<int32_t>& deleted_override,
                       const std::vector<phametron::PluginTimFlagEdit>& edits,
                       const std::vector<std::string>& remove_flags) -> bool {
        auto strip_dash = [](std::string value) {
            if (!value.empty() && value[0] == '-') {
                value.erase(0, 1);
            }
            return value;
        };
        std::vector<phametron::ToaInput> toas = tim.toas;
        if (!deleted_override.empty()) {
            if (deleted_override.size() != toas.size()) {
                return false;
            }
            for (std::size_t i = 0; i < toas.size(); ++i) {
                toas[i].is_deleted = deleted_override[i] != 0;
            }
        }
        auto erase_flag = [](phametron::ToaInput& toa, const std::string& name) {
            auto& flags = toa.flags;
            flags.erase(std::remove_if(flags.begin(),
                                       flags.end(),
                                       [&name](const phametron::ToaFlag& flag) {
                                           return flag.name == name;
                                       }),
                        flags.end());
        };
        std::vector<std::string> remove_names;
        remove_names.reserve(remove_flags.size());
        for (const std::string& name : remove_flags) {
            remove_names.push_back(strip_dash(name));
        }
        std::vector<std::string> edit_names;
        edit_names.reserve(edits.size());
        for (const phametron::PluginTimFlagEdit& edit : edits) {
            edit_names.push_back(strip_dash(edit.flag_name));
        }
        for (std::size_t i = 0; i < toas.size(); ++i) {
            for (const std::string& name : remove_names) {
                if (!name.empty()) {
                    erase_flag(toas[i], name);
                }
            }
            for (std::size_t e = 0; e < edits.size(); ++e) {
                const std::string& name = edit_names[e];
                if (name.empty()) {
                    continue;
                }
                if (edits[e].remove_existing) {
                    erase_flag(toas[i], name);
                }
                if (i >= edits[e].values.size() || !edits[e].values[i].has_value()) {
                    continue;
                }
                const std::string& value = *edits[e].values[i];
                if (value.empty()) {
                    erase_flag(toas[i], name);
                    continue;
                }
                bool replaced = false;
                for (phametron::ToaFlag& flag : toas[i].flags) {
                    if (flag.name == name) {
                        flag.value = value;
                        replaced = true;
                        break;
                    }
                }
                if (!replaced) {
                    toas[i].flags.push_back(phametron::ToaFlag{ name, value });
                }
            }
        }
        try {
            phametron::write_tim_file(toas,
                                      path,
                                      model.config().weighted_fit,
                                      model.noise(),
                                      &model);
            return true;
        } catch (...) {
            return false;
        }
    };
    return dataset;
}

void copy_snapshot_data(phametron::PluginDataset& dst,
                        const phametron::PluginDataset& src)
{
    auto copy_vec = [](auto& target, const auto& source) {
        if (target.size() == source.size()) {
            std::copy(source.begin(), source.end(), target.begin());
        } else {
            target = source;
        }
    };
    copy_vec(dst.sat_mjd, src.sat_mjd);
    copy_vec(dst.bat_mjd, src.bat_mjd);
    copy_vec(dst.residual_seconds, src.residual_seconds);
    copy_vec(dst.error_seconds, src.error_seconds);
    copy_vec(dst.freq_mhz, src.freq_mhz);
    copy_vec(dst.deleted, src.deleted);
    copy_vec(dst.sat_mjd_ld, src.sat_mjd_ld);
    copy_vec(dst.bat_mjd_ld, src.bat_mjd_ld);
    copy_vec(dst.bbat_mjd_ld, src.bbat_mjd_ld);
    copy_vec(dst.pet_mjd_ld, src.pet_mjd_ld);
    copy_vec(dst.torb_seconds_ld, src.torb_seconds_ld);
    copy_vec(dst.residual_seconds_ld, src.residual_seconds_ld);
    copy_vec(dst.prefit_residual_seconds_ld, src.prefit_residual_seconds_ld);
    copy_vec(dst.residualtn_seconds_ld, src.residualtn_seconds_ld);
    copy_vec(dst.phase_cycles, src.phase_cycles);
    copy_vec(dst.tt_tb_correction_seconds_ld, src.tt_tb_correction_seconds_ld);
    copy_vec(dst.ut1_correction_seconds_ld, src.ut1_correction_seconds_ld);
    copy_vec(dst.roemer_seconds_ld, src.roemer_seconds_ld);
    copy_vec(dst.pulse_number, src.pulse_number);
    copy_vec(dst.clock_correction_seconds, src.clock_correction_seconds);
    copy_vec(dst.error_us, src.error_us);
    copy_vec(dst.freq_ssb_hz, src.freq_ssb_hz);
    copy_vec(dst.einstein_rate, src.einstein_rate);
    copy_vec(dst.shapiro_sun_seconds, src.shapiro_sun_seconds);
    copy_vec(dst.shapiro_planet_seconds, src.shapiro_planet_seconds);
    copy_vec(dst.troposphere_seconds, src.troposphere_seconds);
    copy_vec(dst.tdis1_seconds, src.tdis1_seconds);
    copy_vec(dst.tdis2_seconds, src.tdis2_seconds);
    copy_vec(dst.spherical_solar_wind, src.spherical_solar_wind);
    copy_vec(dst.average_residual_seconds, src.average_residual_seconds);
    copy_vec(dst.average_error_seconds, src.average_error_seconds);
    copy_vec(dst.earth_ssb, src.earth_ssb);
    copy_vec(dst.earth_ssb_velocity, src.earth_ssb_velocity);
    copy_vec(dst.sun_ssb, src.sun_ssb);
    copy_vec(dst.sun_earth, src.sun_earth);
    copy_vec(dst.observatory_earth, src.observatory_earth);
    copy_vec(dst.site_velocity, src.site_velocity);
    copy_vec(dst.zenith, src.zenith);
    copy_vec(dst.psr_position, src.psr_position);
    copy_vec(dst.tn_red_signal, src.tn_red_signal);
    copy_vec(dst.tn_dm_signal, src.tn_dm_signal);
    copy_vec(dst.tn_chrom_signal, src.tn_chrom_signal);
    copy_vec(dst.swgp_signal, src.swgp_signal);
    copy_vec(dst.tn_white_signal, src.tn_white_signal);
    copy_vec(dst.tn_red_err, src.tn_red_err);
    copy_vec(dst.tn_dm_err, src.tn_dm_err);
    copy_vec(dst.tn_chrom_err, src.tn_chrom_err);
    copy_vec(dst.swgp_err, src.swgp_err);
    copy_vec(dst.tn_white_err, src.tn_white_err);
}

void run_selected_plugins(phametron::TimingModel& model,
                          phametron::TimFile& tim,
                          std::vector<phametron::ToaCache>& caches,
                          const Options& options,
                          const std::vector<long double>* prefit_residual_seconds,
                          const phametron::PluginFitInfo* fit,
                          const phametron::Ephemeris* ephemeris,
                          int batch_index,
                          int batch_count)
{
    if (options.plugins.empty()) {
        return;
    }
    phametron::PluginManager manager;
    for (const std::string& directory : options.plugin_dirs) {
        manager.add_search_path(directory);
    }
    manager.discover();
    phametron::PluginDataset dataset =
        make_plugin_dataset(model, tim, caches, prefit_residual_seconds);
    if (fit != nullptr) {
        dataset.fit = *fit;
    }
    dataset.batch_index = batch_index;
    dataset.batch_count = batch_count;
    dataset.refit =
        [&dataset, &model, &tim, &caches, &options, prefit_residual_seconds, ephemeris](
            const int32_t* deleted_override,
            uint32_t n_toas) -> bool {
        const std::size_t n = tim.toas.size();
        if (deleted_override != nullptr && n_toas != n) {
            return false;
        }
        std::vector<char> saved_deleted(n, 0);
        for (std::size_t i = 0; i < n; ++i) {
            saved_deleted[i] = tim.toas[i].is_deleted ? 1 : 0;
        }
        auto restore_deleted = [&]() {
            for (std::size_t i = 0; i < n; ++i) {
                tim.toas[i].is_deleted = saved_deleted[i] != 0;
            }
        };
        try {
            if (deleted_override != nullptr) {
                for (std::size_t i = 0; i < n; ++i) {
                    tim.toas[i].is_deleted = deleted_override[i] != 0;
                }
            }
            caches = phametron::compute_residuals(model, tim.toas, ephemeris);
            const phametron::DesignMatrix design =
                phametron::build_design_matrix(model, tim.toas, caches);
            const phametron::SolverKind solver =
                options.svdfit ? phametron::SolverKind::Svd : phametron::SolverKind::Qr;
            const bool rescale = !model.config().weighted_fit || !options.norescale;
            const phametron::FitSolution solution =
                model.config().robust != 0
                    ? phametron::solve_least_squares_robust(design,
                                                            rescale,
                                                            solver,
                                                            model.config().robust)
                    : phametron::solve_least_squares(design, rescale, solver);
            phametron::apply_parameter_updates(model, design, solution, false);
            phametron::subtract_tn_poly(model, tim.toas, caches, false);
            restore_deleted();
            caches = phametron::compute_residuals(model, tim.toas, ephemeris);
            phametron::PluginDataset fresh =
                make_plugin_dataset(model, tim, caches, prefit_residual_seconds);
            copy_snapshot_data(dataset, fresh);
            dataset.fit = phametron::cli::make_fit_snapshot(model, design, solution);
            return true;
        } catch (...) {
            restore_deleted();
            return false;
        }
    };
    dataset.write_par = [&model, &tim](const std::string& path) -> bool {
        try {
            phametron::write_par_file(model,
                                      path,
                                      fitted_uncertainties(model),
                                      &tim.toas);
            return true;
        } catch (...) {
            return false;
        }
    };
    dataset.apply_auto_dm = [&model, &tim, &caches](double dm_dt,
                                                    double cm_dt,
                                                    int32_t mode,
                                                    const std::string& path) -> bool {
        try {
            phametron::configure_auto_dm(model,
                                         tim.toas,
                                         caches,
                                         dm_dt,
                                         cm_dt,
                                         static_cast<int>(mode));
            phametron::write_par_file(model,
                                      path,
                                      fitted_uncertainties(model),
                                      &tim.toas);
            return true;
        } catch (...) {
            return false;
        }
    };
    auto append_arg = [&dataset](const char* flag, const std::string& value) {
        if (!value.empty()) {
            dataset.args.push_back(flag);
            dataset.args.push_back(value);
        }
    };
    // Legacy TEMPO2 output-plugin flags mapped onto the plugin argv.
    append_arg("-file", options.plugin_file);
    append_arg("-s", options.plugin_string);
    append_arg("-outfile", options.plugin_outfile);
    for (const std::string& arg : options.plugin_args) {
        dataset.args.push_back(arg);
    }
    for (const std::string& plugin : options.plugins) {
        manager.run(plugin, dataset, ".");
    }
}

} // namespace

phametron::PluginFitInfo make_fit_snapshot(const TimingModel& model,
                                           const DesignMatrix& design,
                                           const FitSolution& solution)
{
    phametron::PluginFitInfo info;
    info.n_params = static_cast<uint32_t>(design.columns.size());
    info.n_fit = static_cast<uint32_t>(design.data_row_count());
    const std::size_t nrows = design.residuals.size();
    info.n_free = nrows >= design.columns.size()
                      ? static_cast<uint32_t>(nrows - design.columns.size())
                      : 0;
    info.n_global = 0;
    info.chisq = solution.chi_squared;
    info.covariance = solution.covariance;
    info.labels.reserve(design.columns.size());
    for (std::size_t i = 0; i < design.columns.size(); ++i) {
        const phametron::FitColumnLabel label = phametron::fit_column_label(design, i);
        info.labels.push_back(reference_display_label(model, label.label, label.counter));
    }
    return info;
}

phametron::PluginFitInfo make_global_fit_snapshot(const TimingModel& model,
                                                  const DesignMatrix& design,
                                                  const GlobalFitSolution& global,
                                                  std::size_t model_index)
{
    phametron::PluginFitInfo info;
    if (model_index >= global.model_column_map.size()) {
        return info;
    }
    const auto& map = global.model_column_map[model_index];
    std::vector<std::size_t> indices;
    for (std::size_t idx = 0; idx < global.columns.size(); ++idx) {
        if (!global.columns[idx].is_global) {
            continue;
        }
        indices.push_back(idx);
        info.labels.push_back(reference_display_label(model,
                                                      global.columns[idx].label,
                                                      global.columns[idx].counter));
    }
    const std::size_t n_globals = indices.size();
    for (std::size_t j = 0; j < design.columns.size(); ++j) {
        if (design.columns[j].is_global) {
            continue;
        }
        const std::size_t solve_index = j < map.size() ? map[j] : j;
        indices.push_back(solve_index);
        const phametron::FitColumnLabel label = phametron::fit_column_label(design, j);
        info.labels.push_back(reference_display_label(model, label.label, label.counter));
    }
    const std::size_t n = indices.size();
    info.n_params = static_cast<uint32_t>(n);
    info.n_fit = static_cast<uint32_t>(design.data_row_count());
    info.n_global = static_cast<uint32_t>(n_globals);
    const std::size_t total_columns = global.columns.size();
    info.n_free = total_columns > 0 && global.solution.ndata >= total_columns
                      ? static_cast<uint32_t>(global.solution.ndata - total_columns)
                      : 0;
    info.chisq = global.solution.chi_squared;
    if (total_columns > 0
        && global.solution.covariance.size() >= total_columns * total_columns) {
        info.covariance.assign(n * n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                info.covariance[i * n + j] =
                    global.solution.covariance[indices[i] * total_columns + indices[j]];
            }
        }
    }
    return info;
}

void write_outputs(phametron::TimingModel& model,
                   phametron::TimFile& tim,
                   std::vector<phametron::ToaCache>& caches,
                   const Options& options,
                   const GlobalOutputContext* global,
                   const std::vector<long double>* prefit_residual_seconds,
                   const phametron::PluginFitInfo* fit,
                   const phametron::Ephemeris* ephemeris,
                   int batch_index,
                   int batch_count)
{
    if (!options.resid_path.empty()) {
        phametron::write_resid_file(tim.toas, caches, options.resid_path);
        PHAMETRON_LOG_INFO("cli", "wrote residuals to {}", options.resid_path);
    }
    if (options.residuals_flag) {
        phametron::write_residuals_file(tim.toas,
                                        caches,
                                        model.numeric_or("PEPOCH", 0.0L),
                                        "residuals.dat");
        PHAMETRON_LOG_INFO("cli", "wrote residuals.dat (-residuals format)");
    }
    if (!options.plot_device.empty()) {
        phametron::plot_residuals(phametron::parse_plot_kind(options.plot_kind),
                                  tim.toas,
                                  caches,
                                  options.plot_device,
                                  model.config().pulsar_name);
    }
    if (!options.outpar_path.empty() || options.newpar) {
        const std::map<std::string, double> uncertainties = fitted_uncertainties(model);
        if (!options.outpar_path.empty()) {
            phametron::write_par_file(model,
                                      options.outpar_path,
                                      uncertainties,
                                      &tim.toas);
            PHAMETRON_LOG_INFO("cli", "wrote post-fit par to {}", options.outpar_path);
        }
        if (options.newpar) {
            phametron::write_par_file(model, "new.par", uncertainties, &tim.toas);
            PHAMETRON_LOG_INFO("cli", "wrote new.par (-newpar)");
        }
    }
    if (options.write_tim) {
        phametron::write_tim_file(tim.toas,
                                  "out.tim",
                                  model.config().weighted_fit,
                                  model.noise(),
                                  &model);
        PHAMETRON_LOG_INFO("cli", "wrote out.tim (-writetim)");
    }
    // textOutput.C side files: ifunc.dat / clockOffset.dat /
    // telescopeXYZ.dat / <PSR>.dm / <PSR>.cm.
    phametron::write_parameter_table_outputs(model);
    // Quadrupolar IFUNC summary outputs written by the reference's
    // textOutput (textOutput.C:669-703 and 1050-1100): aplus_t2.dat /
    // across_t2.dat (`%.2f %.10g %.10g`, the current table T/V/E — after a
    // fit the E column carries the fitted table uncertainties) and
    // aplus_across.cvm (for a non-global run globalNfit is 0, so only the
    // banner is written; a -global fit writes the QIFUNC_p/c covariance
    // entries for the lead pulsar).
    const phametron::ParameterValue* qif_p = model.find_parameter("QIFUNC_p");
    const phametron::ParameterValue* qif_c = model.find_parameter("QIFUNC_c");
    const bool qif_p_set = qif_p != nullptr && qif_p->is_set;
    const bool qif_c_set = qif_c != nullptr && qif_c->is_set;
    if (qif_p_set) {
        const phametron::IfuncState& table = model.quad_ifunc_state().plus;
        if (std::FILE* out = std::fopen("aplus_t2.dat", "w")) {
            for (std::size_t i = 0; i < table.t.size(); ++i) {
                std::fprintf(out,
                             "%.2f %.10g %.10g\n",
                             static_cast<double>(table.t[i]),
                             static_cast<double>(table.v[i]),
                             static_cast<double>(table.e[i]));
            }
            std::fclose(out);
        }
    }
    if (qif_c_set) {
        const phametron::IfuncState& table = model.quad_ifunc_state().cross;
        if (std::FILE* out = std::fopen("across_t2.dat", "w")) {
            for (std::size_t i = 0; i < table.t.size(); ++i) {
                std::fprintf(out,
                             "%.2f %.10g %.10g\n",
                             static_cast<double>(table.t[i]),
                             static_cast<double>(table.v[i]),
                             static_cast<double>(table.e[i]));
            }
            std::fclose(out);
        }
    }
    if (qif_p_set || qif_c_set) {
        if (global == nullptr) {
            if (std::FILE* out = std::fopen("aplus_across.cvm", "w")) {
                std::fprintf(out, "# globalNfit = 0\n");
                std::fclose(out);
            }
        } else if (global->first_model) {
            if (global->solution != nullptr) {
                // Writes global_covar.cvm and (with QIFUNC_p/c set)
                // aplus_across.cvm with the real covariance entries.
                phametron::write_global_covariance_outputs(model, *global->solution);
            } else if (std::FILE* out = std::fopen("aplus_across.cvm", "w")) {
                std::fprintf(out, "# globalNfit = 0\n");
                std::fclose(out);
            }
        }
    } else if (global != nullptr && global->first_model && global->solution != nullptr) {
        // global_covar.cvm is written even when no QIFUNC table is present.
        phametron::write_global_covariance_outputs(model, *global->solution);
    }
    run_selected_plugins(model,
                         tim,
                         caches,
                         options,
                         prefit_residual_seconds,
                         fit,
                         ephemeris,
                         batch_index,
                         batch_count);
}

} // namespace phametron::cli
