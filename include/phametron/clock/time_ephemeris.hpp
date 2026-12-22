#pragma once

// Time ephemeris (TT-TDB periodic term) — port of TEMPO2 ifteph.C.
//
// Reads the Irwin & Fukushima (1999) time ephemeris file
// `$TEMPO2/ephemeris/TIMEEPH_short.te405` (binary Chebyshev records, the
// IF99 model selected by TIMEEPH IF99 — the TEMPO2 default). The FB90 model
// arrives later (rarely used).

#include "phametron/core/long_double.hpp"

#include <memory>
#include <string>

namespace phametron {

/// The IF99 time ephemeris. One instance per file; stateful (caches the
/// current Chebyshev record) but not thread-safe — like TEMPO2's ifte.
class TimeEphemeris {
public:
    /// Open the named file (typically $TEMPO2/ephemeris/TIMEEPH_short.te405).
    /// Throws phametron::Error(EphemerisError) on failure.
    static std::unique_ptr<TimeEphemeris> open(const std::string& path);
    ~TimeEphemeris();

    /// TT - TDB periodic term in SECONDS at the given Teph Julian Date
    /// (two-part JD: whole days + fraction — TEMPO2 IFTE_DeltaT signature).
    /// TEMPO2's IF_deltaT multiplies this by 86400.
    double delta_t_seconds(double jd_whole, double jd_fraction) const;

    /// (Implementation detail; public so the .cpp free functions can use it.)
    struct Impl;
    Impl* impl_ = nullptr;

private:
    TimeEphemeris() = default;
};

} // namespace phametron
