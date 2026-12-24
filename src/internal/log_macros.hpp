#pragma once

/// Internal, source-tree-only logging & error macros for Phametron.
///
/// Ported verbatim from Phasotron (which ports Phasar's ergonomics):
///
///  1. Every log line carries a `[file:function@line] ` prefix so the exact
///     call site is visible in the message text itself.
///  2. `PHAMETRON_THROW(code, ...)` is the one-stop failure primitive: it logs
///     the message once at error level (with the location prefix) and then
///     throws `phametron::Error` carrying the *same* message. Never use it for
///     recoverable conditions — use PHAMETRON_LOG_WARN for those.
///  3. Levels are guarded: `should_log()` is checked before any formatting
///     work, so disabled log statements are near-free.
///
/// This header is deliberately NOT installed: it pulls in spdlog, and public
/// Phametron headers must stay dependency-free. Library and CLI sources
/// include it through the BUILD_INTERFACE `src/` include path.

#include <string>

#include <spdlog/fmt/fmt.h>
#include <spdlog/spdlog.h>

#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"

#define PHAMETRON_FILENAME \
    (strrchr(__FILE__, '/') ? strrchr(__FILE__, '/') + 1 : __FILE__)

namespace phametron::log::detail {

/// Fetch (or lazily create) the named spdlog logger owned by Phametron's private
/// registry.
std::shared_ptr<spdlog::logger> get_logger(std::string_view module);

/// Prepend the "[file:function@line] " location tag to a formatted message.
std::string augment_location(const char* file, const char* function, int line);

/// Simple RAII timer for uniform operation timing logs (pipeline stages).
class ScopedTimer
{
public:
    explicit ScopedTimer(std::string module, std::string label)
        : module_(std::move(module)),
          label_(std::move(label)),
          start_(std::chrono::steady_clock::now())
    {
    }

    double elapsed_ms() const noexcept
    {
        const auto now = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::milli>(now - start_).count();
    }

    ~ScopedTimer()
    {
        if (!dismissed_) {
            auto logger = get_logger(module_);
            SPDLOG_LOGGER_DEBUG(logger, "{} completed ({:.2f} ms)", label_, elapsed_ms());
        }
    }

    void dismiss() noexcept { dismissed_ = true; }

private:
    std::string module_;
    std::string label_;
    std::chrono::steady_clock::time_point start_;
    bool dismissed_ = false;
};

} // namespace phametron::log::detail

// ---------------------------------------------------------------------------
// Level-guarded, location-augmented log macros.
//
// Usage:  PHAMETRON_LOG_INFO("io.parfile", "loaded {}: {} parameters",
//                            path, parameter_count);
//
// The should_log() guard runs before fmt::format so disabled statements pay
// only a registry lookup; trace/debug statements in hot loops stay cheap.
// ---------------------------------------------------------------------------
#define PHAMETRON_LOG_TRACE(module, ...)                                            \
    do {                                                                            \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Trace)) { \
            ::phametron::log::write(                                                \
                module,                                                             \
                ::phametron::log::Level::Trace,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,      \
                                                           __FUNCTION__,            \
                                                           __LINE__)                \
                    + fmt::format(__VA_ARGS__));                                    \
        }                                                                           \
    } while (0)

#define PHAMETRON_LOG_DEBUG(module, ...)                                            \
    do {                                                                            \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Debug)) { \
            ::phametron::log::write(                                                \
                module,                                                             \
                ::phametron::log::Level::Debug,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,      \
                                                           __FUNCTION__,            \
                                                           __LINE__)                \
                    + fmt::format(__VA_ARGS__));                                    \
        }                                                                           \
    } while (0)

#define PHAMETRON_LOG_INFO(module, ...)                                            \
    do {                                                                           \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Info)) { \
            ::phametron::log::write(                                               \
                module,                                                            \
                ::phametron::log::Level::Info,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,     \
                                                           __FUNCTION__,           \
                                                           __LINE__)               \
                    + fmt::format(__VA_ARGS__));                                   \
        }                                                                          \
    } while (0)

#define PHAMETRON_LOG_WARN(module, ...)                                            \
    do {                                                                           \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Warn)) { \
            ::phametron::log::write(                                               \
                module,                                                            \
                ::phametron::log::Level::Warn,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,     \
                                                           __FUNCTION__,           \
                                                           __LINE__)               \
                    + fmt::format(__VA_ARGS__));                                   \
        }                                                                          \
    } while (0)

#define PHAMETRON_LOG_ERROR(module, ...)                                            \
    do {                                                                            \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Error)) { \
            ::phametron::log::write(                                                \
                module,                                                             \
                ::phametron::log::Level::Error,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,      \
                                                           __FUNCTION__,            \
                                                           __LINE__)                \
                    + fmt::format(__VA_ARGS__));                                    \
        }                                                                           \
    } while (0)

#define PHAMETRON_LOG_CRITICAL(module, ...)                                            \
    do {                                                                               \
        if (::phametron::log::should_log(module, ::phametron::log::Level::Critical)) { \
            ::phametron::log::write(                                                   \
                module,                                                                \
                ::phametron::log::Level::Critical,                                     \
                ::phametron::log::detail::augment_location(PHAMETRON_FILENAME,         \
                                                           __FUNCTION__,               \
                                                           __LINE__)                   \
                    + fmt::format(__VA_ARGS__));                                       \
        }                                                                              \
    } while (0)

// ---------------------------------------------------------------------------
// PHAMETRON_THROW — the unified "log once, throw once" failure primitive.
//
// Logs the message at error level on the "error" module logger (with the
// [file:function@line] location tag) and throws phametron::Error carrying the
// identical message. The CLI top level therefore never re-logs an Error.
//
// Usage:  PHAMETRON_THROW(ParFileError, "cannot parse value '{}' at line {}",
//                          text, line_number);
// ---------------------------------------------------------------------------
#define PHAMETRON_THROW(error_code, ...)                                   \
    do {                                                                   \
        const std::string phametron_throw_message =                        \
            ::phametron::log::detail::augment_location(PHAMETRON_FILENAME, \
                                                       __FUNCTION__,       \
                                                       __LINE__)           \
            + fmt::format(__VA_ARGS__);                                    \
        ::phametron::log::write("error",                                   \
                                ::phametron::log::Level::Error,            \
                                phametron_throw_message);                  \
        throw ::phametron::Error(::phametron::ErrorCode::error_code,       \
                                 phametron_throw_message);                 \
    } while (0)
