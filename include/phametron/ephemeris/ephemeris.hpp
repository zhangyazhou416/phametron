#pragma once

// Solar system ephemeris interface.
//
// One implementation for M2: JplEphemeris reading JPL DE binary files
// (DE405/DE421/DE440, the same `DE###.1950.2050` files TEMPO2 ships in
// $TEMPO2/ephemeris/), through the vendored Project Pluto reader
// (third_party/jpleph — the same reader tempo2 uses, copied verbatim so
// interpolated state vectors are bit-identical).
//
// Units (TEMPO2 convention, docs/GLOSSARY.md):
//   positions/velocities in light seconds and light seconds per day,
//   scaled by IFTE_K when SI_UNITS is in effect (tt2tdb.C / readEphemeris.C).
//
// TEMPO2 maps the EPHEM par keyword to `$TEMPO2/ephemeris/<EPHEM>.1950.2050`.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

#include <memory>
#include <string>

namespace phametron {

/// Solar system bodies addressed by the JPL numbering scheme.
/// These mirror the DE file target/center codes (and TEMPO2's jpl_pleph
/// calls) — do not renumber.
enum class EphemerisBody {
    Mercury = 1,
    Venus = 2,
    Earth = 3, ///< Earth centre (derived from EMB minus Moon inside the reader)
    Mars = 4,
    Jupiter = 5,
    Saturn = 6,
    Uranus = 7,
    Neptune = 8,
    Pluto = 9,
    Moon = 10,
    Sun = 11,
    SolarSystemBarycentre = 12,
    EarthMoonBarycentre = 13,
};

/// A solar system state vector: position (light seconds) and velocity
/// (light seconds per day), index 0..2 / 3..5 — the TEMPO2 layout.
struct EphemerisState {
    double state[6];
};

/// Read-only interface over one ephemeris file. Methods throw
/// phametron::Error(EphemerisError) when a body pair is unavailable or the
/// requested time lies outside the file's coverage.
class Ephemeris
{
public:
    virtual ~Ephemeris() = default;

    /// Open the named file (full path). Throws EphemerisError on failure.
    /// @param si_units TEMPO2 UNITS SI scaling: one_au *= IFTE_K
    ///        (readEphemeris.C); false when UNITS TDB (TEMPO1 emulation).
    static std::unique_ptr<Ephemeris> open(const std::string& path, bool si_units = true);

    /// State of `target` relative to `center` at Teph-time `jd_teph`
    /// (Julian Date, ~TDB scale — TEMPO2 passes sat+corrections+2400000.5).
    /// Velocities included (TEMPO2 calls jpl_pleph with calc_velocity=1).
    virtual EphemerisState
    state(EphemerisBody target, EphemerisBody center, double jd_teph) const = 0;

    /// Earth nutation angles (radians) at `jd_teph` — readEphemeris.C's
    /// jpl_pleph target 14 (ntarg=14, ncent=3): out[0] = nutation in
    /// longitude, out[1] = nutation in obliquity, out[2..3] their rates.
    /// Used by the legacy TEMPO T2C path (get_obsCoord.C).
    virtual void nutations(double jd_teph, double out[4]) const = 0;

    /// The file's nominal AU in metres, scaled as TEMPO2 readEphemeris.C
    /// does: au_km * 1000 * IFTE_K (SI_UNITS) or au_km * 1000 (TDB units).
    virtual double astronomical_unit_metres_si() const = 0;
};

/// Resolve an EPHEM par keyword ("DE405", "DE440", ...) to the file path
/// `$TEMPO2/ephemeris/<EPHEM>.1950.2050` — the TEMPO2 convention (the
/// default EPHEM when the par file sets none is DE405). Throws
/// phametron::Error(EphemerisError) when $TEMPO2 is not set.
std::string resolve_ephemeris_path(const std::string& ephem_name);

} // namespace phametron
