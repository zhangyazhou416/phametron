// pham operations — see operations.hpp. All numerical work lives in the
// library; each function here maps Options onto library calls.

#include "operations.hpp"

#include "phametron/clock/clock_chain.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/output_files.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/residual_file.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/model/update_epoch.hpp"
#include "phametron/pipeline/pipeline.hpp"
#include "phametron/plot/plot.hpp"
#include "phametron/plugin/plugin_manager.hpp"

#include "internal/log_macros.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <memory>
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

phametron::PluginDataset
make_plugin_dataset(const phametron::TimingModel& model,
                    const phametron::TimFile& tim,
                    const std::vector<phametron::ToaCache>& caches)
{
    phametron::PluginDataset dataset;
    dataset.pulsar_name = model.config().pulsar_name;
    const std::size_t n = tim.toas.size();
    dataset.sat_mjd.resize(n);
    dataset.bat_mjd.assign(n, 0.0);
    dataset.residual_seconds.assign(n, 0.0);
    dataset.error_seconds.resize(n);
    dataset.freq_mhz.resize(n);
    dataset.deleted.resize(n);
    dataset.sites.resize(n);
    for (std::size_t i = 0; i < n; ++i) {
        const phametron::ToaInput& toa = tim.toas[i];
        dataset.sat_mjd[i] = static_cast<double>(toa.site_arrival_time.days);
        if (i < caches.size()) {
            dataset.bat_mjd[i] =
                static_cast<double>(caches[i].barycentric_arrival_time.days);
            dataset.residual_seconds[i] = static_cast<double>(caches[i].residual.value);
        }
        dataset.error_seconds[i] = toa.toa_uncertainty_us * 1.0e-6;
        dataset.freq_mhz[i] = toa.observing_frequency_mhz;
        dataset.deleted[i] = toa.is_deleted ? 1 : 0;
        dataset.sites[i] = toa.observatory_id;
    }
    return dataset;
}

void run_selected_plugins(const phametron::TimingModel& model,
                          const phametron::TimFile& tim,
                          const std::vector<phametron::ToaCache>& caches,
                          const Options& options)
{
    if (options.plugins.empty()) {
        return;
    }
    phametron::PluginManager manager;
    for (const std::string& directory : options.plugin_dirs) {
        manager.add_search_path(directory);
    }
    manager.discover();
    const phametron::PluginDataset dataset = make_plugin_dataset(model, tim, caches);
    for (const std::string& plugin : options.plugins) {
        manager.run(plugin, dataset, ".");
    }
}

} // namespace

void write_outputs(const phametron::TimingModel& model,
                   const phametron::TimFile& tim,
                   const std::vector<phametron::ToaCache>& caches,
                   const Options& options,
                   const GlobalOutputContext* global)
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
    run_selected_plugins(model, tim, caches, options);
}

} // namespace phametron::cli
