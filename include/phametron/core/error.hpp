#pragma once

// Phametron unified error type.
//
// One exception type for the whole library, one throwing macro
// (PHAMETRON_THROW, defined in src/internal/log_macros.hpp — not installed)
// that logs the message once and throws the same message as an Error.
// Library code must never call exit()/abort(); only throw phametron::Error.
//
// Domain codes carry the failure class; the formatted message must carry the
// context (file:line for parser errors, missing interval for clock gaps...).

#include <string_view>
#include <stdexcept>
#include <string>

namespace phametron {

enum class ErrorCode {
    InvalidArgument,
    OutOfRange,
    FileNotFound,
    IoError,
    UnsupportedFormat,
    InvalidState,
    NumericalError,
    NotImplemented,
    // Phametron domain codes:
    ParFileError,     // .par parse failure (message carries file:line)
    TimFileError,     // .tim parse failure (message carries file:line)
    ClockFileError,   // clock file missing / does not cover the TOA times
    EphemerisError,   // ephemeris missing / time range not covered
    ConvergenceError, // fit failed to converge / singular system
};

inline std::string_view to_string(ErrorCode code) noexcept
{
    switch (code) {
    case ErrorCode::InvalidArgument:
        return "InvalidArgument";
    case ErrorCode::OutOfRange:
        return "OutOfRange";
    case ErrorCode::FileNotFound:
        return "FileNotFound";
    case ErrorCode::IoError:
        return "IoError";
    case ErrorCode::UnsupportedFormat:
        return "UnsupportedFormat";
    case ErrorCode::InvalidState:
        return "InvalidState";
    case ErrorCode::NumericalError:
        return "NumericalError";
    case ErrorCode::NotImplemented:
        return "NotImplemented";
    case ErrorCode::ParFileError:
        return "ParFileError";
    case ErrorCode::TimFileError:
        return "TimFileError";
    case ErrorCode::ClockFileError:
        return "ClockFileError";
    case ErrorCode::EphemerisError:
        return "EphemerisError";
    case ErrorCode::ConvergenceError:
        return "ConvergenceError";
    }
    return "Unknown";
}

class Error : public std::runtime_error
{
public:
    Error(ErrorCode code, const std::string& message)
        : std::runtime_error(message), code_(code)
    {
    }

    ErrorCode code() const noexcept { return code_; }

private:
    ErrorCode code_;
};

} // namespace phametron
