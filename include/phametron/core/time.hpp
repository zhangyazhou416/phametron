#pragma once

// Strongly typed time quantities.
//
// TEMPO2 carries every time as a bare `long double` of MJD (days) or seconds
// depending on the function, with the unit implicit in the variable name —
// a classic source of day/second mixups. Phametron makes the unit part of the
// type: MJD and Seconds are distinct structs, so mixing them is a compile
// error, and conversion between them only happens through the named helpers
// below.
//
// Time-scale semantics (what clock the number reads on) are NOT part of these
// types: MJD(site) vs MJD(TT) vs MJD(TDB) are all MJD. The pipeline makes the
// time scale explicit at each stage (see docs/DESIGN.md §9); a stage takes and
// returns MJD in the scale its comment states, and the trace log records the
// scale transitions. This mirrors TEMPO2, whose SAT/BAT fields are MJD numbers
// on well-defined scales, and keeps the numerics identical to TEMPO2.

#include "phametron/core/long_double.hpp"

#include <string>

namespace phametron {

/// Seconds in one day — the only legal bridge between MJD and Seconds.
/// TEMPO2: SECDAY. Keep as long_double so day/second conversions stay exact.
inline constexpr long_double kSecondsPerDay = 86400.0L;

/// Modified Julian Day (days). A point in time.
/// TEMPO2 stores SAT/BAT/PEPOCH/TZRMJD in this representation.
struct MJD {
    long_double days = 0;

    MJD() = default;
    explicit MJD(long_double day_value) : days(day_value) {}
};

/// A time interval in seconds. A duration, not a point in time.
/// All internal delay quantities (Roemer, dispersion, binary...) are Seconds.
struct Seconds {
    long_double value = 0;

    Seconds() = default;
    explicit Seconds(long_double second_value) : value(second_value) {}
};

/// Julian years, used for proper-motion style quantities that TEMPO2 quotes
/// in mas/yr. A duration, not a point in time.
struct JulianYears {
    long_double value = 0;

    JulianYears() = default;
    explicit JulianYears(long_double year_value) : value(year_value) {}
};

/// Sum of two durations.
inline Seconds operator+(const Seconds& first, const Seconds& second)
{
    return Seconds(first.value + second.value);
}

/// Difference of two points in time, in seconds.
/// (a - b) is positive when `a` is later than `b`.
inline Seconds operator-(const MJD& later, const MJD& earlier)
{
    return Seconds((later.days - earlier.days) * kSecondsPerDay);
}

/// Shift a point in time by a duration.
inline MJD operator+(const MJD& start, const Seconds& duration)
{
    return MJD(start.days + duration.value / kSecondsPerDay);
}
inline MJD operator-(const MJD& start, const Seconds& duration)
{
    return MJD(start.days - duration.value / kSecondsPerDay);
}

/// Parse an MJD from text strictly: the whole token must be a valid number.
/// Throws phametron::Error(InvalidArgument) with `context` in the message on
/// any trailing garbage; calendar-format dates (yyyymmdd.hh) are rejected —
/// callers that need them convert to MJD before calling this.
MJD parse_mjd(const std::string& text, const std::string& context);

/// Format an MJD with `precision` significant digits (long-double safe).
/// Used for trace output and residual files; TEMPO2 prints MJDs with %Lg.
std::string format_mjd(MJD value, int precision = 17);

} // namespace phametron
