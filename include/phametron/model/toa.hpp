#pragma once

// TOA data model: input (observer-provided, immutable) vs cache (derived,
// rebuildable). This is the TEMPO2 `observation` struct split in two —
// TEMPO2 keeps ~100 mixed fields per observation (inputs, ephemeris cache,
// per-planet Shapiro delays, TempoNest signals...); Phametron separates them
// so caches can be dropped and recomputed without touching the inputs.
//
// docs/DESIGN.md §7.2 for the rationale.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"

#include <string>
#include <vector>

namespace phametron {

/// One `-name value` pair from a .tim file line (e.g. "-f 1369.000 -fe L-wide").
struct ToaFlag {
    std::string name; // includes the leading '-'? No: name is stored WITHOUT
                      // the leading '-', e.g. "f"; value as written.
    std::string value;
};

/// A single TOA as provided by the observer. Contains no derived quantities.
struct ToaInput {
    MJD site_arrival_time{}; ///< SAT as written in the .tim file (UTC clock reading)
    double observing_frequency_mhz = 0; ///< Observation centre frequency (MHz)
    double toa_uncertainty_us = 0;      ///< TOA error bar (microseconds)
    std::string observatory_id;       ///< Observatory code, e.g. "PKS"; "@" = barycentre
    std::string source_archive;       ///< archive/profile file name (FORMAT 1 col 1)
    std::vector<ToaFlag> flags;       ///< -flag value pairs, order preserved
    std::string source_file;          ///< .tim file this line came from (error reporting)
    int source_line = 0;              ///< 1-based line number in that file
    bool is_deleted = false;          ///< '!' prefix (TEMPO1 convention) or FORMAT 2 'D'
    double phase_offset_cycles = 0.0; ///< legacy ITOA column phase offset
    // .tim parse-time directive state (writeTim round-trip / EFAC/EQUAD):
    double parse_efac = 1.0;          ///< obsn.efac from EFAC directive
    double parse_equad = 0.0;         ///< obsn.equad from EQUAD directive
    double parse_orig_error_us = 0.0; ///< obsn.origErr after .tim directives
    int tim_jump_index = 0;           ///< jumpVal at this TOA from `.tim JUMP`
    bool barycentric_input = false;   ///< JBO BAT record: clockCorr=0/delayCorr=0
};

/// One resolved clock-correction step (TEMPO2 obsn.correctionsTT[] entry).
/// Stored on the cache so output plugins can expose the individual chain
/// terms (general2's clock0..clock4 / clkchain / clk_corrA tokens).
struct ToaClockStep {
    double correction = 0; ///< seconds
    std::string corrects_to;
};

/// Derived quantities for one TOA, filled by pipeline stages in order.
/// Any stage may be re-run by clearing the relevant fields; the whole cache
/// is discardable state — no stage may write into ToaInput.
struct ToaCache {
    // --- clock_corrections stage ----------------------------------------------
    double clock_correction_seconds = 0;   ///< TEMPO2 getCorrectionTT (site → TT(TAI))
    std::vector<ToaClockStep> clock_steps; ///< TEMPO2 correctionsTT[] chain

    // --- ephemeris_lookup stage (final pass) -----------------------------------
    double earth_ssb[3] = { 0, 0, 0 }; ///< Earth centre w.r.t. SSB (light seconds)
    double sun_ssb[3] = { 0, 0, 0 };   ///< Sun w.r.t. SSB (light seconds)
    bool ephemeris_ready = false;      ///< set once the state vectors are filled

    // --- tt_tdb stage -----------------------------------------------------------
    long_double teph_correction_seconds = 0;  ///< TEMPO2 correctionTT_Teph
    long_double tt_tb_correction_seconds = 0; ///< TEMPO2 correctionTT_TB
    double einstein_rate = 0;                 ///< dTB/dTT (dilate-frequency path)
    double ut1_correction_seconds = 0;        ///< TEMPO2 correctionUT1 (TEMPO T2C path)

    // --- barycentric_time stage ----------------------------------------------
    MJD barycentric_arrival_time{}; ///< BAT (TEMPO2's `bat`; TDB-ish scale)
    /// TEMPO2 obsn.bat before stage_shklovskii folds the Shklovskii term into
    /// barycentric_arrival_time (which then equals obsn.bbat). Output plugins
    /// need both values (general2's `bat` and `bbat`).
    MJD bat_before_shklovskii{};
    bool barycentric_time_ready = false;
    double shklovskii_seconds = 0;      ///< TEMPO2 obsn.shklovskii (secularMotion;
                                        ///  bbat = bat - shklovskii/86400)
    double roemer_seconds = 0;          ///< TEMPO2 obsn.roemer
    double shapiro_sun_seconds = 0;     ///< TEMPO2 obsn.shapiroDelaySun
    double shapiro_planets_seconds = 0; ///< TEMPO2 planetShapiro * sum(planet terms)
    /// Individual planet Shapiro delays in TEMPO2 token order:
    /// Venus, Jupiter, Saturn, Uranus, Neptune (obsn.shapiroDelayV/J/S/U/N).
    double shapiro_planet_seconds[5] = {};
    double tdis1_seconds = 0;        ///< ISM dispersion delay (obsn.tdis1; DM+DMX)
    double tdis2_seconds = 0;        ///< solar wind delay (TEMPO2 obsn.tdis2)
    double spherical_solar_wind = 0; ///< delay per unit ne_sw
                                     ///  (obsn.spherical_solar_wind; the
                                     ///  SWGP/NE_SW column basis)
    double troposphere_seconds = 0;  ///< tropospheric delay (TEMPO2
                                     ///  obsn.troposphericDelay; tropo.C)
    /// DMASSPLANET planet state vectors w.r.t. SSB (light seconds, lt-s/day)
    /// at the final ephemeris jd — TEMPO2 obsn.planet_ssb[iplanet], fetched
    /// when DMASSPLANET<k> is set (readEphemeris.C:207-219). Index 0..8 =
    /// planets 1..9 (Mercury..Pluto).
    double planet_ssb[9][6] = {};
    double psr_position[3] = { 0, 0, 0 }; ///< PM-propagated unit vector (obsn.psrPos)
    /// Earth velocity w.r.t. SSB (TEMPO2 obsn.earth_ssb[3..5], v/c units;
    /// the ephemeris state's light-seconds/second velocity).
    double earth_ssb_velocity[3] = { 0, 0, 0 };
    /// Sun w.r.t. Earth (TEMPO2 obsn.sun_earth[0..2], light seconds).
    double sun_earth[3] = { 0, 0, 0 };
    double observatory_earth[3] = { 0, 0, 0 }; ///< site position in the CRS
                                               ///< (light seconds; get_obsCoord)
    double site_velocity[3] = { 0, 0, 0 };     ///< site velocity (lt-s/s)
    double zenith[3] = { 0, 0, 0 };            ///< local zenith vector (CRS,
                                               ///< length height_grs80; TEMPO2
                                               ///< obsn.zenith)

    // --- binary_delay stage ----------------------------------------------------
    long_double binary_delay_seconds = 0; ///< TEMPO2 `torb`: orbit delay at bbat (s)
    double freq_ssb_hz = 0;               ///< TEMPO2 obsn.freqSSB (Hz for chain sites;
                                          ///< '@' TOAs carry the MHz value verbatim —
                                          ///  TEMPO2's own unit inconsistency, kept for
                                          ///  parity; see DEVIATIONS)

    // --- jump stage -------------------------------------------------------------
    // Per-TOA jump matches: (jump index 0-based, jumpScale) pairs, filled by
    // the jump-matching stage from the .par JUMP conditions (TEMPO2
    // obsn.jump[]/jumpScale[]/obsNjump).
    std::vector<std::pair<int, double>> jump_matches;
    // SAT-jump corrections (TEMPO2 obsn.correctionsTT SATJUMP entries):
    // applied at the clock-corrections stage when a .tim JUMP directive
    // assigns the TOA to a SATJUMP entry.
    std::vector<std::pair<int, double>> sat_jump_matches;
    // Per-TOA FDJUMP matches (TEMPO2 obsn.fdjump[]/obsNfdjump): 0-based
    // indices into TimingModel's fd-jump list, filled by match_fdjumps.
    std::vector<int> fdjump_matches;

    // --- spin_phase stage ----------------------------------------------------
    long_double model_phase_cycles = 0; ///< model phase at BAT, cycles since PEPOCH
    /// TEMPO2 obsn.phase = floor-part term + phase5 (cycles); filled at
    /// residual formation for the output plugins (`npulse` token).
    long_double phase_cycles = 0;
    /// TEMPO2 obsn.pulseN (integer pulse number, phase jumps applied).
    long long pulse_number = 0;

    // --- residual_formation stage ---------------------------------------------
    long_double residual_cycles = 0; ///< TEMPO2 convention (may reach ±1 cycle, TZR)
    Seconds residual{ 0 };           ///< residual_cycles / F0, in seconds
    /// TEMPO2 obsn.residualtn: residual before TZR/mean when no TNsubtract*
    /// flag is active; otherwise the TN-subtracted, mean-centred residual.
    long_double residualtn_seconds = 0;
    /// AVERAGERES per-TOA outputs (TEMPO2 obsn.averageres / averageerr).
    double average_residual_seconds = 0;
    double average_error_seconds = 0;

    // --- trace log (only when tracing enabled; see docs/DESIGN.md §15.1) -----
    struct TraceEntry {
        std::string stage; ///< stage name, e.g. "clock_corrections"
        std::string label; ///< human-readable one-liner including units
    };
    std::vector<TraceEntry> trace;
};

/// Append a trace entry. Callers only invoke this when tracing is enabled
/// (the pipeline guards it), so the hot path pays nothing for trace strings.
inline void trace_add(ToaCache& cache, std::string stage, std::string label)
{
    cache.trace.push_back({ std::move(stage), std::move(label) });
}

} // namespace phametron
