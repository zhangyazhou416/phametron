#pragma once

// Physical constants used by the timing models.
//
// Values are copied verbatim from TEMPO2 (tempo2.h) so that numerical results
// match TEMPO2 bit-for-bit; every constant carries its TEMPO2 macro name and
// its units. Do NOT "improve" a value here without also writing a golden
// regression that documents the change against TEMPO2 — see docs/DEVIATIONS.md
// policy in docs/DESIGN.md §12.
//
// Unit convention (restated from docs/GLOSSARY.md):
//   - internal times are Seconds; MJD for calendar points;
//   - ephemeris positions are in light seconds (TEMPO2 convention);
//   - frequencies in Hz; observing frequencies quoted in MHz.

#include "phametron/core/long_double.hpp"

namespace phametron {

// --- Time ------------------------------------------------------------------

/// Julian years in days (Julian year = 365.25 days, the IAU convention).
inline constexpr long_double kDaysPerJulianYear = 365.25L;

// --- Relativity / solar system ----------------------------------------------

/// GM_sun / c^3 in seconds — the solar mass time constant.
/// TEMPO2: TSUN. Central constant of every binary model (masses are quoted
/// in solar masses and converted to seconds through this).
inline constexpr long_double kSolarMassTime = 4.925490947e-6L;

/// GM_jupiter / c^3 in seconds. TEMPO2: GMJ_C3.
inline constexpr long_double kJupiterMassTime = 4.70255e-9L;

/// GM_saturn / c^3 in seconds. TEMPO2: GMS_C3.
inline constexpr long_double kSaturnMassTime = 1.40797e-9L;

/// Speed of light in m/s. TEMPO2: SPEED_LIGHT.
inline constexpr long_double kSpeedOfLight = 299792458.0L;

/// Astronomical unit in metres. TEMPO2: AU_DIST.
inline constexpr long_double kAstronomicalUnitMetres = 1.49598e11L;

/// Light travel time of 1 AU in seconds. TEMPO2: AULTSC.
inline constexpr long_double kLightSecondsPerAstronomicalUnit = 499.00478364L;

/// Mean obliquity of the ecliptic in degrees. TEMPO2: OBLQ.
inline constexpr long_double kEclipticObliquityDegrees = 23.4458333333333333L;

// --- Interstellar dispersion -------------------------------------------------

/// Dispersion constant in the legacy TEMPO2 form: delay[s] =
/// kDispersionConstantLegacy * DM[pc/cm^3] / freq[MHz]^2.
/// TEMPO2: DM_CONST = 2.41e-4. Note this is the *approximate* constant
/// TEMPO2 actually evaluates with; the SI-exact form lives in
/// kDispersionConstantSi and is used where TEMPO2 uses DM_CONST_SI.
inline constexpr long_double kDispersionConstantLegacy = 2.41e-4L;

/// Dispersion constant in SI, s·Hz² per pc/cm³. TEMPO2: DM_CONST_SI = 7.436e6.
inline constexpr long_double kDispersionConstantSi = 7.436e6L;

// --- Angles ------------------------------------------------------------------

/// mas/yr -> rad/s, for proper motions. TEMPO2: MASYR2RADS.
inline constexpr long_double kMasPerYearToRadPerSecond = 1.53628185004416045e-16L;

/// Degrees to radians.
inline constexpr long_double kDegreeToRadian = 0.017453292519943295L;

/// Seconds of arc to radians.
inline constexpr long_double kArcsecondToRadian = kDegreeToRadian / 3600.0L;

} // namespace phametron
