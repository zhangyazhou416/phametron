#pragma once

// Solar system media effects — ports of TEMPO2 dm_delays.C (spherical solar
// wind, the `tdis2` term) and shapiro_delay.C (planet Shapiro delays).
//
// The solar wind model (TEMPO2 swm==0, the default): a spherical wind with
// density ne_sw at 1 AU,
//
//   spherical = 1e6 * AU_DIST^2 / c / DM_CONST_SI * acos(ctheta) / r
//               / sqrt(1 - ctheta^2) / freqf^2
//   tdis2     = ne_sw * spherical
//
// where rsa is the observatory→Sun vector, ctheta the pulsar angle off that
// vector, and freqf the observing frequency (Hz) corrected for the
// observatory velocity along the line of sight and the einsteinRate dilation.

#include "phametron/core/long_double.hpp"

namespace phametron {

class TimingModel; // forward (dmx_step_value reads DMX/DMXR parameters)
struct ToaInput;   // forward (solar_wind_model reads SAT/RAJ/DECJ)

/// Inputs for the solar wind delay of one observation (all light seconds).
struct SolarWindInput {
    const double* psr_position;         ///< unit vector (PM-propagated, obsn.psrPos)
    const double* sun_ssb;              ///< Sun w.r.t. SSB
    const double* earth_ssb;            ///< Earth w.r.t. SSB (position only)
    const double* earth_velocity;       ///< Earth velocity (light s/day)
    const double* observatory_position; ///< observatory_earth (zeros for '@'/'coe')
    const double* observatory_velocity; ///< siteVel (zeros for '@'/'coe')
    double observing_frequency_hz;
    bool dilate_freq;     ///< TEMPO2 DILATEFREQ (default on)
    double einstein_rate; ///< 0 = no dilation (TEMPO2's sentinel)
    double sat_days = 0;  ///< site arrival time (MJD; the sinusoid phase)
    double ne_sw;         ///< electron density at 1 AU (default 4)
    /// NE_SW_IFUNC interpolated solar-wind density (the _NE_SW table
    /// evaluated at SAT); added like ne_sw_sin: value * spherical_factor.
    double ne_sw_ifunc = 0;
    double ne_sw_sin = 0; ///< solar-cycle sinusoid amplitude (NE_SW_SIN; the
                          ///< reference adds -cos(2pi(sat-EPOCH)/PERIOD)*val
                          ///  * spherical_factor to tdis2 when the param is
                          ///  set — 0 = unset)
};

/// Spherical solar wind dispersion delay (seconds) — TEMPO2 dm_delays.C
/// tdis2 for swm==0. Also returns the per-ne_sw conversion factor.
struct SolarWindResult {
    double delay_seconds;
    double spherical_factor;       ///< delay per unit ne_sw (obsn.spherical_solar_wind)
    double observing_frequency_hz; ///< freqf: the voverc/dilation-corrected
                                   ///< frequency actually used (TEMPO2 obsn.freqSSB)
};
SolarWindResult compute_solar_wind_delay(const SolarWindInput& input);

/// Xiaopeng You / Coles solar-wind model (TEMPO2 sw_delay.C solarWindModel,
/// selected by par `SWM 1`): DM_sun along the line of sight (pc/cm^3) from
/// the current-sheet tables $PHAMETRON/solarWindModel/CS<rotation>.txt.
/// Throws FileNotFound when a CS file is absent (the shipped runtime has
/// none of the CS tables — the reference itself exits with "Unable to open
/// file" on SWM 1).
double solar_wind_model(const TimingModel& model, const ToaInput& toa);

/// Dispersion delay (TEMPO2 dm_delays.C tdis1): dmval/DM_CONST/1e-12/freqf^2
/// with dmval = DM (+ DMX step when the SAT falls in a DMXR1/DMXR2 interval).
/// @param dm_total          DM value (pc/cm^3; DM + DMX step contribution)
/// @param observing_frequency_hz  freqf: voverc/dilation-corrected frequency
double compute_dispersion_delay(double dm_total, double observing_frequency_hz);

/// Evaluate the DMX step value for one TOA (the dmval addition): the first
/// DMX_k whose [DMXR1_k, DMXR2_k) interval contains the SAT.
/// (Mirrors TEMPO2 dm_delays.C:181-186.)
double dmx_step_value(const TimingModel& model, double sat_days);

/// Planet Shapiro delay sum: planetShapiro * (Venus+Jupiter+Saturn+Uranus+Neptune)
/// — TEMPO2 shapiro_delay.C, using each planet's position w.r.t. Earth.
/// @param psr_position   unit vector (obsn.psrPos)
/// @param planet_earth   5 states (Venus, Jupiter, Saturn, Uranus, Neptune
///                       in that order), positions w.r.t. Earth (light seconds)
/// @param observatory_position observatory_earth (zeros for '@'/'coe')
/// @param components optional 5-element output: individual delays in the
///                   order Venus, Jupiter, Saturn, Uranus, Neptune
double compute_planet_shapiro_delay(const double* psr_position,
                                    const double* const planet_earth[5],
                                    const double* observatory_position,
                                    double* components = nullptr);

} // namespace phametron
