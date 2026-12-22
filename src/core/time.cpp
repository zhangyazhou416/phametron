// Time helpers: strict MJD parsing and long-double-safe formatting.

#include "phametron/core/time.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cstdio>

namespace phametron {

namespace {

/// True when the whole string is a valid C long-double numeric literal.
bool is_fully_numeric(const char* text) {
    if (text == nullptr || *text == '\0') {
        return false;
    }
    char* end = nullptr;
    std::strtold(text, &end);
    while (*end != '\0' && std::isspace(static_cast<unsigned char>(*end)) != 0) {
        ++end; // tolerate trailing whitespace only
    }
    return *end == '\0';
}

} // namespace

MJD parse_mjd(const std::string& text, const std::string& context) {
    if (!is_fully_numeric(text.c_str())) {
        PHAMETRON_THROW(InvalidArgument,
                        "cannot parse MJD '{}' ({})", text, context);
    }
    return MJD(std::strtold(text.c_str(), nullptr));
}

std::string format_mjd(MJD value, int precision) {
    // %.*Lg keeps long-double precision; TEMPO2 prints MJDs the same way.
    const int buffer_size = 128;
    char      buffer[buffer_size];
    std::snprintf(buffer, sizeof(buffer), "%.*Lg", precision, value.days);
    return std::string(buffer);
}

} // namespace phametron
