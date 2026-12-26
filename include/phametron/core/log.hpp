#pragma once

// Public logging interface for Phametron.
//
// Direct port of the Phasotron logging design (phasotron::log):
//   - Named module loggers ("io.parfile", "clock", "fit", ...) on spdlog.
//   - Every line carries a "[file:function@line] " prefix so the exact call
//     site is visible in the message text itself (see log_macros.hpp).
//   - Levels are checked before formatting, so disabled statements are
//     near-free; trace logs in hot loops stay cheap.
//
// This public header is deliberately dependency-free (no spdlog includes):
// only <string> and <optional>. The macros live in src/internal/log_macros.hpp
// and are visible only to library/CLI sources, never to downstream users.

#include <string_view>
#include <optional>
#include <string>

namespace phametron::log {

enum class Level {
    Trace,
    Debug,
    Info,
    Warn,
    Error,
    Critical,
    Off,
};

struct Config {
    Level default_level = Level::Warn; // Library default stays quiet; CLI sets Info.
    bool color = true;
    std::string log_file; // Optional rotating file sink path.
    std::string pattern = "[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] [%n] %v";
};

/// Initialize or reconfigure Phametron's logging sinks (always writes to stderr, never
/// stdout). Thread-safe and idempotent.
void init(const Config& cfg = {});

/// Set the default log level across all Phametron module loggers.
void set_level(Level level);

/// Suppress or restore Level::Warn messages globally (CLI -noWarnings
/// compatibility: errors and info/debug logs are unaffected).
void set_warnings_suppressed(bool suppressed);
bool warnings_suppressed();

/// Override the log level for a single module (e.g. "io.parfile", "fit", "core").
void set_module_level(std::string_view module, Level level);

/// Parse a spec string such as "debug" or "io.parfile:debug,fit:warn" and apply it.
/// Throws phametron::Error(InvalidArgument) on malformed input.
void configure_levels(std::string_view spec);

/// Parse a level name (case-insensitive: trace/debug/info/warn/warning/error/
/// critical/fatal/off).
std::optional<Level> parse_level(std::string_view text) noexcept;

std::string_view to_string(Level level) noexcept;

/// Whether a message at `level` would currently be emitted on `module`.
/// Used by the PHAMETRON_LOG_* macros to skip formatting for disabled levels.
bool should_log(std::string_view module, Level level);

/// Emit a pre-formatted log line through a named module logger.
void write(std::string_view module, Level level, std::string_view message);

/// Flush all active sinks.
void flush();

} // namespace phametron::log
