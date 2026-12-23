// .par reader/writer — registry-driven, ~200 lines where TEMPO2's
// readParfile.C is 3026. Each line: look up the descriptor, apply it.

#include "phametron/io/parfile.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/jump.hpp"

#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

namespace phametron {

namespace {

/// Tokenize one .par line: name, value, optional fit flag, extras.
/// Returns false for blank lines and comments (which are skipped, not errors).
bool tokenize_par_line(const std::string& raw, ParsedParLine& parsed, int line_number) {
    std::istringstream stream(raw);
    std::string        name_token;
    if (!(stream >> name_token)) {
        return false; // blank
    }
    if (name_token[0] == '#') {
        return false; // comment
    }
    parsed.name        = name_token;
    parsed.line_number = line_number;
    parsed.extra.clear();

    std::string value_token;
    if (!(stream >> value_token)) {
        PHAMETRON_THROW(ParFileError,
                        "parameter '{}' at line {} has no value", name_token, line_number);
    }
    parsed.value_text = value_token;

    // Optional trailing fit flag (TEMPO2 convention: 1 = fit, 0 = don't).
    std::string flag_token;
    if (stream >> flag_token) {
        if (flag_token == "0" || flag_token == "1") {
            parsed.fit_flag = flag_token == "0" ? 0 : 1;
        } else {
            // Not a fit flag — it belongs to multi-token parameters (JUMP...).
            parsed.extra.push_back(flag_token);
        }
    }
    std::string rest_token;
    while (stream >> rest_token) {
        parsed.extra.push_back(rest_token);
    }
    return true;
}

} // namespace

TimingModel read_par_file(const std::string& path) {
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open par file '{}' (errno {})", path, errno);
    }

    TimingModel            model;
    const ParameterRegistry& registry = parameter_registry();

    std::string raw_line;
    int         line_number = 0;
    while (std::getline(file, raw_line)) {
        ++line_number;
        ParsedParLine parsed;
        if (!tokenize_par_line(raw_line, parsed, line_number)) {
            continue; // blank or comment
        }

        // JUMP/SATJUMP carry the rest-of-line as the condition+value spec —
        // tokenize before the registry lookup (TEMPO2 reads the raw line).
        const std::string upper_name = normalize_param_name(parsed.name);
        if (upper_name == "JUMP" || upper_name == "SATJUMP") {
            std::string rest = raw_line;
            const std::size_t first = rest.find_first_not_of(" \t");
            if (first != std::string::npos) {
                rest = rest.substr(first);
            }
            // Strip the keyword itself (first token) and pass the remainder.
            const std::size_t keyword_end = rest.find_first_of(" \t");
            if (keyword_end != std::string::npos) {
                rest = rest.substr(keyword_end + 1);
            } else {
                rest.clear();
            }
            try {
                JumpSpec jump = parse_jump_spec(rest);
                if (upper_name == "SATJUMP") {
                    jump.is_sat_jump = true;
                }
                model.add_jump(std::move(jump));
            } catch (const Error& error) {
                PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
            }
            continue;
        }

        const ParameterDescriptor* descriptor = registry.lookup(parsed.name);
        if (descriptor == nullptr) {
            // Unknown parameters are preserved verbatim and echoed on output —
            // never silently dropped (docs/DESIGN.md §11).
            PHAMETRON_LOG_WARN("io.parfile",
                               "unknown parameter '{}' at {}:{} — kept verbatim",
                               parsed.name, path, line_number);
            model.add_unknown_line(raw_line);
            continue;
        }
        try {
            descriptor->apply(model, parsed);
        } catch (const Error& error) {
            // Re-throw with file/line context attached.
            PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
        }
    }

    PHAMETRON_LOG_INFO("io.parfile",
                       "loaded {}: {} parameters, {} unknown lines, name='{}'",
                       path, model.parameters().size(), model.unknown_lines().size(),
                       model.config().pulsar_name);
    return model;
}

void write_par_file(const TimingModel& model, const std::string& path) {
    std::ofstream file(path);
    if (!file) {
        PHAMETRON_THROW(IoError, "cannot open output par file '{}' (errno {})", path, errno);
    }

    if (!model.config().pulsar_name.empty()) {
        file << "PSRJ " << model.config().pulsar_name << "\n";
    }

    // Configuration keywords: only the ones the .par actually set, so pure
    // .par files round-trip without invented defaults.
    if (!model.config().ephem.empty())   file << "EPHEM "   << model.config().ephem   << "\n";
    if (!model.config().clk.empty())     file << "CLK "     << model.config().clk     << "\n";
    if (!model.config().units.empty())   file << "UNITS "   << model.config().units   << "\n";
    if (!model.config().timeeph.empty()) file << "TIMEEPH " << model.config().timeeph << "\n";
    if (!model.config().t2c.empty())     file << "T2C "     << model.config().t2c     << "\n";
    if (!model.config().refphs_text.empty())
        file << "REFPHS " << model.config().refphs_text << "\n";

    // Registration order gives a stable, documented output ordering.
    for (const ParameterDescriptor& descriptor : parameter_registry().all()) {
        const ParameterValue* value = model.find_parameter(descriptor.name);
        if (value == nullptr || !value->is_set || descriptor.kind == ParamKind::Config) {
            continue;
        }
        file << descriptor.name << " ";
        if (descriptor.kind == ParamKind::Numeric) {
            // %.*Lg round-trips long doubles; TEMPO2 prints par values alike.
            const int buffer_size = 128;
            char      buffer[buffer_size];
            std::snprintf(buffer, sizeof(buffer), "%.17Lg", value->value);
            file << buffer;
        } else {
            file << value->text;
        }
        if (value->is_fitted) {
            file << " 1";
        }
        file << "\n";
    }

    for (const std::string& unknown_line : model.unknown_lines()) {
        file << unknown_line << "\n";
    }
    PHAMETRON_LOG_INFO("io.parfile", "wrote {}", path);
}

} // namespace phametron
