// M2 residual pipeline: the full astrometric chain for '@'/'coe' sites.
// Stage functions mirror global.C's formBatsAll ordering, with the two-pass
// ephemeris evaluation made explicit (see pipeline.hpp for the stage list).

#include "phametron/pipeline/pipeline.hpp"

#include "internal/log_macros.hpp"
#include "phametron/clock/clock_chain.hpp"
#include "phametron/clock/time_ephemeris.hpp"
#include "phametron/clock/tt_tdb.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/core/units.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/model/shapelet.hpp"
#include "phametron/model/solar_system.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/troposphere.hpp"
#include "phametron/observatory/observatory.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

using Clock = std::chrono::steady_clock;

double elapsed_ms_since(const Clock::time_point& start)
{
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

/// TEMPO2 readTimfile.C site classification: '@'/'bat' carry their own
/// barycentric time (clockCorr=0, delayCorr=0); everything else needs the
/// full chain (clockCorr=1, delayCorr=1).
bool is_barycentric_site(const std::string& site)
{
    const std::string upper = normalize_param_name(site);
    return upper == "@" || upper == "BAT";
}

bool is_barycentric_input(const ToaInput& input)
{
    return input.barycentric_input || is_barycentric_site(input.observatory_id);
}

/// TEMPO2 tt2tdb.C: the TT-TDB correction is skipped when clockCorr==0 and
/// the site is not a satellite — for '@' TOAs it is identically zero.
bool needs_tt_tdb(const std::string& site) { return !is_barycentric_site(site); }

/// TEMPO2 readTimfile.C:441-451: STL and STL_FBAT are satellite sites —
/// clockCorr=0, delayCorr=1 (the full delay chain runs but no clock
/// corrections). Their position comes from TELX/TELY/TELZ, the
/// -telx/-tely/-telz flags and the TEL_DX/DY/DZ tables instead of the
/// observatory catalogue. STL_FBAT carries an SSB-referenced position
/// (observatory_earth is "observatory to SSB"); STL is Earth-centred.
bool is_satellite_site(const std::string& site)
{
    return site == "STL" || site == "STL_FBAT";
}

bool is_ssb_satellite(const std::string& site) { return site == "STL_FBAT"; }

/// get_obsCoord.C:146-311 satellite branch: fills observatory_earth for a
/// STL / STL_FBAT TOA. siteVel and zenith stay zero.
void satellite_site_coordinates(const TimingModel& model,
                                const ToaInput& input,
                                double obs_earth[3])
{
    obs_earth[0] = obs_earth[1] = obs_earth[2] = 0.0;

    const auto param = [&model](const char* name) -> const ParameterValue* {
        const ParameterValue* p = model.find_parameter(name);
        return (p != nullptr && p->is_set) ? p : nullptr;
    };
    const ParameterValue* telepoch = param("TELEPOCH");
    const long_double t0 = telepoch != nullptr ? telepoch->value : 0.0L;
    const long_double sat_days = input.site_arrival_time.days;

    // TELX / TELY / TELZ Maclaurin Taylor series (all long double in the
    // reference, cast to double when stored).
    const auto axis_maclaurin = [&](const char* name0,
                                    const char* name1,
                                    const char* name2,
                                    const char* name3,
                                    bool require_telepoch,
                                    double& out) {
        const ParameterValue* p0 = param(name0);
        if (p0 == nullptr) {
            return;
        }
        const ParameterValue* p1 = param(name1);
        const ParameterValue* p2 = param(name2);
        const ParameterValue* p3 = param(name3);
        const long_double delta_t = (sat_days - t0) * 86400.0L;
        long_double arg = delta_t;
        long_double pos = p0->value;
        if (p1 != nullptr) {
            if (require_telepoch && telepoch == nullptr) {
                PHAMETRON_THROW(
                    ParFileError,
                    "ERROR: Using telescope velocity without setting telEpoch");
            }
            pos += p1->value * arg;
        }
        arg *= delta_t;
        if (p2 != nullptr) {
            pos += 0.5L * p2->value * arg;
        }
        arg *= delta_t;
        if (p3 != nullptr) {
            pos += (1.0L / 6.0L) * p3->value * arg;
        }
        out = static_cast<double>(pos);
    };
    // Only the TELX block checks TELEPOCH in the reference; TELY/TELZ
    // silently use epoch 0 when TELEPOCH is unset (quirk preserved).
    double xpos = 0.0, ypos = 0.0, zpos = 0.0;
    axis_maclaurin("TELX", "TELX1", "TELX2", "TELX3", true, xpos);
    axis_maclaurin("TELY", "TELY1", "TELY2", "TELY3", false, ypos);
    axis_maclaurin("TELZ", "TELZ1", "TELZ2", "TELZ3", false, zpos);
    if (param("TELX") != nullptr) {
        obs_earth[0] = xpos;
    }
    if (param("TELY") != nullptr) {
        obs_earth[1] = ypos;
    }
    if (param("TELZ") != nullptr) {
        obs_earth[2] = zpos;
    }

    // Per-TOA flags override the axis (get_obsCoord.C:220-239); STL divides
    // the flag value by SPEED_LIGHT (flag in metres), STL_FBAT keeps it.
    constexpr double kSpeedLight = 299792458.0;
    for (const ToaFlag& flag : input.flags) {
        int axis = -1;
        if (flag.name == "telx") {
            axis = 0;
        } else if (flag.name == "tely") {
            axis = 1;
        } else if (flag.name == "telz") {
            axis = 2;
        }
        if (axis < 0) {
            continue;
        }
        char* end = nullptr;
        const double value = std::strtod(flag.value.c_str(), &end);
        if (end == flag.value.c_str()) {
            continue;
        }
        obs_earth[axis] = input.observatory_id == "STL" ? value / kSpeedLight : value;
    }

    // TEL_DX/DY/DZ table offsets: added raw (light seconds) for satellites.
    double tdx = 0.0, tdy = 0.0, tdz = 0.0;
    tel_offset_values(model, static_cast<double>(sat_days), tdx, tdy, tdz);
    obs_earth[0] += tdx;
    obs_earth[1] += tdy;
    obs_earth[2] += tdz;
}

/// TEMPO2 default CLK target when the par file sets none.
constexpr const char* kDefaultClockTarget = "TT(TAI)";

// --- stage: clock corrections ------------------------------------------------

void stage_clock_corrections(const TimingModel& model,
                             const std::vector<ToaInput>& toas,
                             std::vector<ToaCache>& caches,
                             long long traced_index)
{
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (is_barycentric_input(toas[i])) {
            caches[i].clock_correction_seconds = 0.0;
            caches[i].clock_steps.clear();
            if (static_cast<long long>(i) == traced_index) {
                trace_add(caches[i],
                          "clock_corrections",
                          "none — barycentric '@' TOA (SAT already in TT)");
            }
            continue;
        }
        if (is_satellite_site(toas[i].observatory_id)) {
            // readTimfile.C:441-451: clockCorr=0 for STL / STL_FBAT.
            caches[i].clock_correction_seconds = 0.0;
            caches[i].clock_steps.clear();
            if (static_cast<long long>(i) == traced_index) {
                trace_add(caches[i],
                          "clock_corrections",
                          "none — satellite site (clockCorr=0)");
            }
            continue;
        }
        // TEMPO2: chain from the observatory's clock to psr.clock (the CLK
        // par keyword; default "TT(TAI)" per setupParameterFileDefaults).
        const Observatory& site = lookup_observatory(toas[i].observatory_id);
        const std::string target_clock = model.config().clk.empty()
                                             ? std::string(kDefaultClockTarget)
                                             : model.config().clk;
        const ClockCorrectionResult result =
            compute_clock_corrections(site.clock_name,
                                      target_clock,
                                      toas[i].site_arrival_time);
        caches[i].clock_correction_seconds = result.total_seconds;
        caches[i].clock_steps.clear();
        caches[i].clock_steps.reserve(result.steps.size());
        for (const ClockCorrectionStep& step : result.steps) {
            caches[i].clock_steps.push_back({ step.correction, step.corrects_to });
        }

        if (static_cast<long long>(i) == traced_index) {
            std::string chain;
            for (const ClockCorrectionStep& step : result.steps) {
                chain += " -> " + step.corrects_to;
            }
            char total[64];
            std::snprintf(total,
                          sizeof(total),
                          "%.17Lg s",
                          static_cast<long double>(result.total_seconds));
            trace_add(caches[i],
                      "clock_corrections",
                      site.clock_name + chain + "  = " + total);
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "clock_corrections completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: solar system (two-pass ephemeris + TT-TDB + delays + BAT) --------

void stage_solar_system(const TimingModel& model,
                        const Ephemeris& ephemeris,
                        const TimeEphemeris& time_ephemeris,
                        const FbTimeEphemeris* fb_ephemeris,
                        const PulsarSkyState& sky_state,
                        long_double parallax_mas,
                        const std::vector<ToaInput>& toas,
                        std::vector<ToaCache>& caches,
                        long long traced_index)
{
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < toas.size(); ++i) {
        ToaCache& cache = caches[i];
        const ToaInput& input = toas[i];

        if (is_barycentric_input(input)) {
            // TEMPO2 formBats.C: delayCorr==0 -> bat = sat exactly.
            // calculate_bclt.C:82: freqSSB = freq (MHz) in this branch.
            cache.barycentric_arrival_time = input.site_arrival_time;
            cache.bat_before_shklovskii = input.site_arrival_time;
            cache.freq_ssb_hz = input.observing_frequency_mhz;
            cache.roemer_seconds = 0.0;
            cache.shapiro_sun_seconds = 0.0;
            for (int k = 0; k < 5; ++k) {
                cache.shapiro_planet_seconds[k] = 0.0;
            }
            cache.barycentric_time_ready = true;
            cache.spherical_solar_wind = 0.0; // dm_delays skips '@' TOAs
            if (static_cast<long long>(i) == traced_index) {
                trace_add(cache,
                          "barycentric_time",
                          "BAT = SAT as supplied (barycentric '@' TOA)");
            }
            continue;
        }

        const double clock_corr = cache.clock_correction_seconds;
        const bool satellite = is_satellite_site(input.observatory_id);
        const bool ssb_satellite = is_ssb_satellite(input.observatory_id);
        // Ephemeris first pass time (TT + clock correction, no Teph yet —
        // TEMPO2 readEphemeris with the rough pre-tt2tb correction; the
        // omitted Teph is ~2e-8 days and does not move the nutations).
        const double jd_first = static_cast<double>(input.site_arrival_time.days
                                                    + clock_corr / 86400.0L + 2400000.5L);

        // Site coordinates in the celestial frame (get_obsCoord.C port):
        // EOP series + SOFA IAU 2000B c2t00b; the geocentre ('coe') is a
        // ~1 m vector (observatories.dat). STL / STL_FBAT use the satellite
        // branch instead: no observatory lookup, siteVel zero, position from
        // TELX/TELY/TELZ (Maclaurin), the -telx/-tely/-telz flags and the
        // TEL_DX/DY/DZ tables (light seconds; STL_FBAT is observatory->SSB).
        double obs_earth[3] = { 0.0, 0.0, 0.0 };
        double site_vel[3] = { 0.0, 0.0, 0.0 };
        double zenith_vec[3] = { 0.0, 0.0, 0.0 };
        const Observatory* site_ptr = nullptr;
        long_double utc_mjd = input.site_arrival_time.days;
        if (satellite) {
            satellite_site_coordinates(model, input, obs_earth);
        } else {
            const Observatory& site = lookup_observatory(input.observatory_id);
            site_ptr = &site;
            SiteCoordinates site_coords;
            if (model.config().t2c == "TEMPO") {
                // Legacy TEMPO T2C (get_obsCoord.C non-IAU2000B branch):
                // nutations from the ephemeris, correctionUT1 from
                // tai2ut1.C (ut1red + clock correction to TAI).
                double nutations[4] = { 0.0, 0.0, 0.0, 0.0 };
                ephemeris.nutations(jd_first, nutations);
                double correction_ut1 = 0.0;
                if (clock_corr != 0.0) {
                    correction_ut1 =
                        ut1_red(static_cast<double>(input.site_arrival_time.days))
                        + compute_clock_corrections(site.clock_name,
                                                    "TAI",
                                                    input.site_arrival_time)
                              .total_seconds;
                }
                cache.ut1_correction_seconds = correction_ut1;
                const double mjd_ut1 = static_cast<double>(input.site_arrival_time.days)
                                       + correction_ut1 / 86400.0;
                site_coords = compute_site_coordinates_tempo(site,
                                                             mjd_ut1,
                                                             nutations[0],
                                                             nutations[1]);
                utc_mjd = input.site_arrival_time.days;
            } else {
                cache.ut1_correction_seconds = 0.0;
                const ClockCorrectionResult utc_correction =
                    compute_clock_corrections(site.clock_name,
                                              "UTC",
                                              input.site_arrival_time);
                utc_mjd = input.site_arrival_time.days
                          + utc_correction.total_seconds / 86400.0L;
                const long_double tt_mjd =
                    input.site_arrival_time.days + clock_corr / 86400.0L;
                site_coords = compute_site_coordinates(site,
                                                       tt_mjd,
                                                       utc_mjd,
                                                       model.config().eop_file);
            }
            for (int k = 0; k < 3; ++k) {
                obs_earth[k] = site_coords.observatory_earth[k];
                site_vel[k] = site_coords.site_velocity[k];
                zenith_vec[k] = site_coords.zenith[k];
            }
        }
        for (int k = 0; k < 3; ++k) {
            cache.observatory_earth[k] = obs_earth[k];
            cache.site_velocity[k] = site_vel[k];
            cache.zenith[k] = zenith_vec[k];
        }

        // Ephemeris first pass: TT-TDB needs the Earth velocity (readEphemeris
        // runs with correctionTT_Teph still zero at this point in TEMPO2).
        const EphemerisState earth_first =
            ephemeris.state(EphemerisBody::Earth,
                            EphemerisBody::SolarSystemBarycentre,
                            jd_first);

        // tt2tdb (tt2tdb.C port). STL_FBAT (clockCorr==0 and telID != STL)
        // skips the whole block: correctionTT_TB/Teph and einsteinRate stay
        // zero. STL runs the normal calculation with mjd_tt = SAT (no clock
        // correction).
        if (ssb_satellite) {
            cache.teph_correction_seconds = 0.0L;
            cache.tt_tb_correction_seconds = 0.0L;
            cache.einstein_rate = 0.0;
        } else {
            const MJD mjd_tt = input.site_arrival_time + Seconds(clock_corr);
            const TimeEphemeris::EarthVelocity te_vel = time_ephemeris.earth_velocity_dot(
                2400000.0 + static_cast<int>(mjd_tt.days),
                0.5 + static_cast<double>(mjd_tt.days - static_cast<int>(mjd_tt.days)));
            const double delta_t_dot = time_ephemeris.delta_t_dot_seconds_per_day(
                2400000.0 + static_cast<int>(mjd_tt.days),
                0.5 + static_cast<double>(mjd_tt.days - static_cast<int>(mjd_tt.days)));
            const TtTdbInput tt_input{ mjd_tt,       earth_first.state + 3,
                                       obs_earth,    site_vel,
                                       te_vel.v_dot, model.config().dilate_freq,
                                       delta_t_dot,  model.config().units == "TDB",
                                       fb_ephemeris };
            const TtTdbResult tt = compute_tt_tdb(tt_input, time_ephemeris);
            cache.teph_correction_seconds = tt.teph_correction_seconds;
            cache.tt_tb_correction_seconds = tt.tb_correction_seconds;
            cache.einstein_rate = tt.einstein_rate;
        }

        // Ephemeris second pass: with the settled Teph (readEphemeris re-run).
        const double jd_final = static_cast<double>(
            input.site_arrival_time.days + clock_corr / 86400.0L
            + static_cast<double>(cache.teph_correction_seconds) / 86400.0L + 2400000.5L);
        for (int k = 0; k < 3; ++k) {
            cache.earth_ssb[k] = ephemeris
                                     .state(EphemerisBody::Earth,
                                            EphemerisBody::SolarSystemBarycentre,
                                            jd_final)
                                     .state[k];
            cache.sun_ssb[k] = ephemeris
                                   .state(EphemerisBody::Sun,
                                          EphemerisBody::SolarSystemBarycentre,
                                          jd_final)
                                   .state[k];
            cache.sun_earth[k] = cache.sun_ssb[k] - cache.earth_ssb[k];
        }
        // DMASSPLANET<k> (readEphemeris.C:207-219, 337-351): the SSB state
        // is adjusted for the reflex motion due to a planet-mass error:
        //   earth_ssb[icomp] -= DMASSPLANET<k> * planet_ssb[k][icomp]
        // (icomp = 0..5: position AND velocity). planet_ssb[k] is the state
        // of body k+1 (Mercury..Pluto (1..9)) w.r.t. the SSB at jd_final;
        // cached on the TOA for the t2FitFunc_planet column.
        double dmassplanet_vel_delta[3] = { 0.0, 0.0, 0.0 };
        for (int iplanet = 0; iplanet < 9; ++iplanet) {
            const ParameterValue* dmp =
                model.find_parameter("DMASSPLANET" + std::to_string(iplanet + 1));
            if (dmp == nullptr || !dmp->is_set) {
                continue;
            }
            const EphemerisState planet_ssb =
                ephemeris.state(static_cast<EphemerisBody>(iplanet + 1),
                                EphemerisBody::SolarSystemBarycentre,
                                jd_final);
            for (int k = 0; k < 6; ++k) {
                cache.planet_ssb[iplanet][k] = planet_ssb.state[k];
            }
            const double mass_offset = static_cast<double>(dmp->value);
            for (int icomp = 0; icomp < 3; ++icomp) {
                cache.earth_ssb[icomp] -= mass_offset * planet_ssb.state[icomp];
                dmassplanet_vel_delta[icomp] -= mass_offset * planet_ssb.state[icomp + 3];
            }
        }
        // readEphemeris.C:402-450: TEL_DX/DY/DZ tables also add their
        // linear offset to earth_ssb for every observation (in addition to
        // the satellite-branch observatory_earth offset, so satellites get
        // it twice through rca = earth_ssb + observatory_earth).
        {
            double tdx = 0.0, tdy = 0.0, tdz = 0.0;
            tel_offset_earth_ssb(model,
                                 static_cast<double>(input.site_arrival_time.days),
                                 tdx,
                                 tdy,
                                 tdz);
            cache.earth_ssb[0] += tdx;
            cache.earth_ssb[1] += tdy;
            cache.earth_ssb[2] += tdz;
        }
        cache.ephemeris_ready = true;

        // Planet states w.r.t. Earth (for planet Shapiro; TEMPO2 readEphemeris
        // fetches these when PLANET_SHAPIRO is on — its default).
        const int planet_codes[5] = { 2,
                                      5,
                                      6,
                                      7,
                                      8 }; // Venus, Jupiter, Saturn, Uranus, Neptune
        double planet_states[5][6];
        const double* planet_ptrs[5];
        for (int p = 0; p < 5; ++p) {
            for (int k = 0; k < 6; ++k) {
                planet_states[p][k] =
                    ephemeris
                        .state(static_cast<EphemerisBody>(planet_codes[p]),
                               EphemerisBody::Earth,
                               jd_final)
                        .state[k];
            }
            planet_ptrs[p] = planet_states[p];
        }

        // Roemer + Sun-Shapiro iteration (calculate_bclt.C port). The tt
        // correction inside the iteration is getCorrectionTT + correctionTT_TB.
        EphemerisState earth_state; // full state: positions + velocities
        EphemerisState sun_state;   // (velocities feed the solar-wind voverc)
        for (int k = 0; k < 3; ++k) {
            earth_state.state[k] = cache.earth_ssb[k];
            sun_state.state[k] = cache.sun_ssb[k];
        }
        for (int k = 0; k < 3; ++k) {
            earth_state.state[k + 3] = ephemeris
                                           .state(EphemerisBody::Earth,
                                                  EphemerisBody::SolarSystemBarycentre,
                                                  jd_final)
                                           .state[k + 3]
                                       + dmassplanet_vel_delta[k];
            sun_state.state[k + 3] = ephemeris
                                         .state(EphemerisBody::Sun,
                                                EphemerisBody::SolarSystemBarycentre,
                                                jd_final)
                                         .state[k + 3];
            cache.earth_ssb_velocity[k] = earth_state.state[k + 3];
        }
        const AstrometricDelays delays = compute_astrometric_delays(
            sky_state,
            earth_state,
            sun_state,
            parallax_mas,
            input.site_arrival_time,
            model.position_reference_epoch(),
            clock_corr + static_cast<double>(cache.tt_tb_correction_seconds),
            obs_earth,
            static_cast<double>(model.numeric_or("PMRV", 0.0L)),
            ssb_satellite);
        cache.roemer_seconds = delays.roemer_seconds;
        cache.shapiro_sun_seconds = delays.shapiro_sun_seconds;
        for (int k = 0; k < 3; ++k) {
            cache.psr_position[k] = delays.psr_position[k];
        }

        // Planet Shapiro (shapiro_delay.C planet loop; PLANET_SHAPIRO Y
        // default). Skipped for STL_FBAT (shapiro_delay.C:86 guard).
        for (int p = 0; p < 5; ++p) {
            cache.shapiro_planet_seconds[p] = 0.0;
        }
        if (model.config().planet_shapiro && !ssb_satellite) {
            double components[5] = {};
            cache.shapiro_planets_seconds =
                compute_planet_shapiro_delay(cache.psr_position,
                                             planet_ptrs,
                                             obs_earth,
                                             components);
            for (int p = 0; p < 5; ++p) {
                cache.shapiro_planet_seconds[p] = components[p];
            }
        } else {
            cache.shapiro_planets_seconds = 0.0;
        }

        // Solar wind (dm_delays.C tdis2, spherical model with NE_SW default 4).
        const ParameterValue* ne_sw_sin_param = model.find_parameter("NE_SW_SIN");
        const double ne_sw_sin_value =
            ne_sw_sin_param != nullptr && ne_sw_sin_param->is_set
                ? static_cast<double>(ne_sw_sin_param->value)
                : 0.0;
        // dm_delays.C:324: ne_sw_ifunc = ifunc(table, SAT); added to tdis2
        // through the spherical factor.
        double ne_sw_ifunc_value = 0.0;
        {
            const IfuncState& table = model.ne_sw_ifunc_table();
            const std::size_t n_sw = table.t.size();
            if (n_sw > 0) {
                ne_sw_ifunc_value =
                    ifunc_sum(table.t,
                              table.v,
                              static_cast<long double>(input.site_arrival_time.days),
                              n_sw);
            }
        }
        // Solar wind input. STL_FBAT (dm_delays.C:71-99): rsa uses the
        // SSB-referenced observatory_earth without earth_ssb, and vobs is the
        // telescope velocity TELX1/TELY1/TELZ1 (light s/s) when all three are
        // set, else zero.
        const double zero3[3] = { 0.0, 0.0, 0.0 };
        double fbat_vobs[3] = { 0.0, 0.0, 0.0 };
        if (ssb_satellite) {
            const ParameterValue* tx1 = model.find_parameter("TELX1");
            const ParameterValue* ty1 = model.find_parameter("TELY1");
            const ParameterValue* tz1 = model.find_parameter("TELZ1");
            if (tx1 != nullptr && tx1->is_set && ty1 != nullptr && ty1->is_set
                && tz1 != nullptr && tz1->is_set) {
                fbat_vobs[0] = static_cast<double>(tx1->value);
                fbat_vobs[1] = static_cast<double>(ty1->value);
                fbat_vobs[2] = static_cast<double>(tz1->value);
            } else {
                PHAMETRON_LOG_ERROR(
                    "pipeline",
                    "STL_FBAT: setting vobs = 0 (TELX1/TELY1/TELZ1 not all set)");
            }
        }
        const SolarWindInput sw_input{ cache.psr_position,
                                       cache.sun_ssb,
                                       ssb_satellite ? zero3 : cache.earth_ssb,
                                       ssb_satellite ? fbat_vobs : earth_state.state + 3,
                                       obs_earth,
                                       site_vel,
                                       input.observing_frequency_mhz * 1.0e6,
                                       model.config().dilate_freq,
                                       cache.einstein_rate,
                                       static_cast<double>(input.site_arrival_time.days),
                                       model.config().ne_sw,
                                       ne_sw_ifunc_value,
                                       ne_sw_sin_value };
        const SolarWindResult sw = compute_solar_wind_delay(sw_input);
        // dm_delays.C:299-341: freqf<=1.0 or ipm==0 zeroes tdis2 and the
        // spherical basis; otherwise swm==0 = the spherical NE_SW model,
        // swm==1 = the Xiaopeng You / Coles current-sheet model
        // (solarWindModel / DM_CONST / 1e-12 / freqf^2; the spherical basis
        // stays 0 in that branch).
        if (model.config().ipm == 0 || sw.observing_frequency_hz <= 1.0) {
            cache.tdis2_seconds = 0.0;
            cache.spherical_solar_wind = 0.0;
        } else if (model.config().swm == 0) {
            cache.tdis2_seconds = sw.delay_seconds;
            cache.spherical_solar_wind = sw.spherical_factor;
        } else if (model.config().swm == 1) {
            const double dm_sun = solar_wind_model(model, input);
            cache.tdis2_seconds = dm_sun / 2.41e-4 / 1.0e-12 / sw.observing_frequency_hz
                                  / sw.observing_frequency_hz;
            cache.spherical_solar_wind = 0.0;
        } else {
            cache.tdis2_seconds = 0.0;
            cache.spherical_solar_wind = 0.0;
        }
        // dm_delays.C:116: freqSSB = freqf (Hz, barycentric frame).
        cache.freq_ssb_hz = sw.observing_frequency_hz;

        // Dispersion delay (tdis1): the DMMODEL branch replaces the DMX
        // branch (dm_delays.C:198: dmval = meanDM + ifunc(table, sat));
        // otherwise DM + the DMX step when the SAT falls in a DMXR1/DMXR2
        // interval (dm_delays.C:181-186 + :267).
        const double sat_days = static_cast<double>(input.site_arrival_time.days);
        const ParameterValue* dmmodel = model.find_parameter("DMMODEL");
        // dm_delays.C:196-198: meanDM = getParameterValue(param_dmmodel) —
        // the DMMODEL gate's own value (the DM value when the par says
        // `DMMODEL DM`, materialised by resolve_parameter_links).
        double dmval = dmmodel != nullptr && dmmodel->is_set
                           ? static_cast<double>(dmmodel->value)
                                 + dmmodel_offset_value(model, sat_days)
                           : static_cast<double>(model.numeric_or("DM", 0.0L)
                                                 + dmx_step_value(model, sat_days));
        // dm_delays.C:213-229: the -dm / -dmo TOA flags (inside the
        // DM/DMX branch only): -dm overwrites dmval with the flag value,
        // -dmo adds its value. (`-dm` is also what the CLI's -setdm fills.)
        if (dmmodel == nullptr || !dmmodel->is_set) {
            for (const ToaFlag& flag : input.flags) {
                if (flag.name == "dm" || flag.name == "dmo") {
                    const char* start_flag = flag.value.c_str();
                    char* end_flag = nullptr;
                    const double value = std::strtod(start_flag, &end_flag);
                    if (end_flag != start_flag) {
                        dmval = value; // sscanf("%lf") overwrite semantics
                    }
                }
            }
        }
        // dm_delays.C:238-249: DM shapelet events add S(t) to dmval.
        dmval += shapelet_dm_at(model, sat_days);
        // DM/DMEPOCH reference (shared by the Taylor series and the annual
        // sinusoid terms below).
        const ParameterValue* dmepoch = model.find_parameter("DMEPOCH");
        const long_double dm_epoch =
            (dmepoch != nullptr && dmepoch->is_set)
                ? dmepoch->value
                : model.spin_reference_epoch().days; // readParfile copyParam fallback
        // dm_delays.C:118-136: the DM1..DM8 derivative series (dmDot):
        // yrs = (sat - DMEPOCH)/365.25 (long-double quotient truncated to
        // double, like the reference), arg accumulates in long double
        // (arg *= yrs), each term DM_k*arg/series_fac is cast to double and
        // accumulated; series_fac = k! for TAYLOR, 1 for POLY (DM_SERIES).
        // NB the residual loop stops at k = 8 (k < 9) while the fit columns
        // cover DM1..DM9 (t2FitFunc_stdDm over the full aSize) — mirrored.
        {
            const long_double dt = input.site_arrival_time.days - dm_epoch;
            const double yrs = static_cast<double>(dt / 365.25L);
            long_double arg = 1.0L;
            double series_fac = 1.0;
            double dm_dot = 0.0;
            for (int k = 1; k < 9; ++k) {
                arg *= yrs;
                if (!model.config().dm_series_poly) {
                    series_fac *= k;
                }
                const ParameterValue* dmk =
                    model.find_parameter("DM" + std::to_string(k));
                if (dmk != nullptr && dmk->is_set) {
                    dm_dot += static_cast<double>(dmk->value * arg / series_fac);
                }
            }
            dmval += dm_dot;
        }
        // dm_delays.C:254-260: annual sinusoid terms, shared by the
        // DM/DMX and DMMODEL branches. The reference adds long-double
        // products into the double dmval (val[0]*sinl(dt)) — mirrored by
        // the long-double intermediate and the rounding assignment.
        {
            const long_double dt = input.site_arrival_time.days - dm_epoch;
            const long_double arg = (2.0 * M_PI / 365.25) * dt;
            if (const ParameterValue* s1yr = model.find_parameter("DM_S1YR");
                s1yr != nullptr && s1yr->is_set) {
                dmval = static_cast<double>(static_cast<long double>(dmval)
                                            + s1yr->value * std::sin(arg));
            }
            if (const ParameterValue* c1yr = model.find_parameter("DM_C1YR");
                c1yr != nullptr && c1yr->is_set) {
                dmval = static_cast<double>(static_cast<long double>(dmval)
                                            + c1yr->value * std::cos(arg));
            }
        }
        cache.tdis1_seconds = compute_dispersion_delay(dmval, sw.observing_frequency_hz);

        // dm_delays.C:140-155, 270-290: the chromatic offset CM (CM1..CM8
        // Taylor/POLY series, same convention as the DM derivatives) plus
        // the CHROMX_n steps whose [CHROMXR1_n, CHROMXR2_n) interval
        // contains the SAT, scaled by (freqSSB/1.4e9)^(-TNChromIdx) and
        // added to tdis1.  Gated on TNChromIdx != 0 (and freqf >= 1 in the
        // reference; tdis1 itself is zero for freqf <= 1).
        if (model.noise().tn_chrom_idx != 0.0 && sw.observing_frequency_hz >= 1.0) {
            const long_double dt_cm = input.site_arrival_time.days - dm_epoch;
            const double yrs_cm = static_cast<double>(dt_cm / 365.25L);
            long_double arg_cm = 1.0L;
            double series_factor_cm = 1.0;
            long_double cmval = static_cast<long_double>(model.numeric_or("CM", 0.0L));
            for (int k = 1; k < 9; ++k) {
                arg_cm *= yrs_cm;
                if (!model.config().dm_series_poly) {
                    series_factor_cm *= k;
                }
                const ParameterValue* cmk =
                    model.find_parameter("CM" + std::to_string(k));
                if (cmk != nullptr && cmk->is_set) {
                    cmval += static_cast<double>(cmk->value * arg_cm / series_factor_cm);
                }
            }
            for (int k = 1; k <= 512; ++k) {
                char suffix[8];
                std::snprintf(suffix, sizeof(suffix), "%04d", k);
                const std::string idx = suffix;
                const ParameterValue* chromx = model.find_parameter("CHROMX_" + idx);
                const ParameterValue* r1 = model.find_parameter("CHROMXR1_" + idx);
                const ParameterValue* r2 = model.find_parameter("CHROMXR2_" + idx);
                if (chromx == nullptr || !chromx->is_set || r1 == nullptr || !r1->is_set
                    || r2 == nullptr || !r2->is_set) {
                    continue;
                }
                if (static_cast<double>(input.site_arrival_time.days)
                        > static_cast<double>(r1->value)
                    && static_cast<double>(input.site_arrival_time.days)
                           < static_cast<double>(r2->value)) {
                    cmval += chromx->value;
                }
            }
            const double gam = -model.noise().tn_chrom_idx;
            cache.tdis1_seconds = static_cast<double>(
                static_cast<long_double>(cache.tdis1_seconds)
                + cmval * powl(sw.observing_frequency_hz / 1.4e9, gam));
        }

        // Tropospheric delay (tropo.C; 0 for the geocentre COE and for
        // satellite sites: STL_FBAT is skipped explicitly at tropo.C:411,
        // STL has no zenith vector / observatory entry).
        if (model.config().troposphere && site_ptr != nullptr) {
            const TroposphereInput tropo_input{ site_ptr->name,
                                                site_ptr->code,
                                                site_ptr->latitude_grs80,
                                                site_ptr->height_grs80,
                                                static_cast<double>(
                                                    input.site_arrival_time.days),
                                                static_cast<double>(utc_mjd),
                                                cache.zenith,
                                                sky_state.position };
            cache.troposphere_seconds = compute_tropospheric_delay(tropo_input);
        }

        // formBats.C assembly, exact expression order:
        //   bat = sat + getCorrectionTT/SECDAY
        //       + (correctionTT_TB - trop + roemer - shapiro - tdis1 -
        //       tdis2)/SECDAY
        // The corrections are SECONDS; MJD + Seconds performs the /86400
        // days conversion internally — do NOT pre-divide (that bug cost a
        // whole afternoon: bat was off by the full Roemer, -405 s).
        // troposphericDelay = 0 (correctTroposphere off); tdis1/tdis2 = 0 (no DM
        // yet).
        const long_double tt_total = static_cast<long_double>(clock_corr);
        // formBats.C:57-63: calcShapiro == -1 (NO_SS_SHAPIRO) drops the
        // whole solar-system Shapiro — Sun AND planets.
        const long_double shapiro_delay =
            model.config().no_ss_shapiro
                ? 0.0L
                : static_cast<long_double>(cache.shapiro_sun_seconds)
                      + static_cast<long_double>(cache.shapiro_planets_seconds);
        const long_double delay_sum =
            cache.tt_tb_correction_seconds
            - static_cast<long_double>(cache.troposphere_seconds)
            + static_cast<long_double>(cache.roemer_seconds) - shapiro_delay
            - static_cast<long_double>(cache.tdis1_seconds)
            - static_cast<long_double>(cache.tdis2_seconds);
        cache.barycentric_arrival_time =
            input.site_arrival_time + Seconds(tt_total) + Seconds(delay_sum);
        cache.bat_before_shklovskii = cache.barycentric_arrival_time;
        cache.barycentric_time_ready = true;

        if (static_cast<long long>(i) == traced_index) {
            char roemer[64], shapiro[64], bat[96], teph[64], ttb[64];
            std::snprintf(roemer,
                          sizeof(roemer),
                          "%.15Lg s",
                          static_cast<long double>(cache.roemer_seconds));
            std::snprintf(shapiro,
                          sizeof(shapiro),
                          "%.15Lg s",
                          static_cast<long double>(cache.shapiro_sun_seconds));
            std::snprintf(teph, sizeof(teph), "%.15Lg s", cache.teph_correction_seconds);
            std::snprintf(ttb, sizeof(ttb), "%.15Lg s", cache.tt_tb_correction_seconds);
            char planets[64], tdis2[64];
            std::snprintf(planets,
                          sizeof(planets),
                          "%.15Lg s",
                          static_cast<long double>(cache.shapiro_planets_seconds));
            std::snprintf(tdis2,
                          sizeof(tdis2),
                          "%.15Lg s",
                          static_cast<long double>(cache.tdis2_seconds));
            char erate[64];
            std::snprintf(erate,
                          sizeof(erate),
                          "%.15Lg",
                          static_cast<long double>(cache.einstein_rate));
            trace_add(cache,
                      "tt_tdb",
                      "TT-Teph = " + std::string(teph) + ",  TT-TDB = " + ttb
                          + ",  einsteinRate = " + erate);
            char tdis1[64];
            std::snprintf(tdis1,
                          sizeof(tdis1),
                          "%.15Lg s",
                          static_cast<long double>(cache.tdis1_seconds));
            trace_add(cache,
                      "barycentric_time",
                      "roemer = " + std::string(roemer) + ",  shapiro_sun = "
                          + std::string(shapiro) + ",  shapiro_planets = "
                          + std::string(planets) + ",  solar_wind = " + std::string(tdis2)
                          + ",  dispersion = " + std::string(tdis1));
            std::snprintf(bat,
                          sizeof(bat),
                          "%.17Lg",
                          cache.barycentric_arrival_time.days);
            trace_add(cache,
                      "barycentric_time",
                      "BAT = SAT + corrTT/86400 + (TT-TDB + roemer - shapiro)/86400 = "
                          + std::string(bat));
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "solar_system completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: Shklovskii secular motion (secularMotion.C)
// -----------------------
//
// TEMPO2 applies this to EVERY observation (including '@' TOAs): when DSHK
// is set and any proper motion component is set,
//
//   shklovskii = t0^2 / 2 / c * (DSHK * kpc2m) *
//                (PMRA^2 + PMDEC^2) * mas_yr2rad_s^2      [seconds]
//   t0         = (bat - POSEPOCH)*86400    (POSEPOCH defaults to PEPOCH)
//   bbat       = bat - shklovskii/86400
//
// with kpc2m = 3.08568025e19, mas_yr2rad_s = 1.536281850e-16 (the constants
// live verbatim in secularMotion.C). Otherwise bbat = bat unchanged.

void stage_shklovskii(const TimingModel& model,
                      std::vector<ToaCache>& caches,
                      long long traced_index)
{
    const Clock::time_point start = Clock::now();

    const ParameterValue* dshk = model.find_parameter("DSHK");
    const bool has_dshk = dshk != nullptr && dshk->is_set;
    const bool has_pm = [&model]() {
        for (const char* name : { "PMRA", "PMDEC" }) {
            const ParameterValue* p = model.find_parameter(name);
            if (p != nullptr && p->is_set) {
                return true;
            }
        }
        return false;
    }();
    if (!has_dshk || !has_pm) {
        return; // obsn.shklovskii = 0 -> bbat = bat
    }

    constexpr long_double kKpcToMetres = 3.08568025e19L;
    constexpr long_double kMasPerYearToRadPerSec = 1.536281850e-16L;
    const long_double posepoch = model.position_reference_epoch().days;
    const long_double pmra = model.numeric_or("PMRA", 0.0L);
    const long_double pmdec = model.numeric_or("PMDEC", 0.0L);

    for (std::size_t i = 0; i < caches.size(); ++i) {
        const long_double t0 =
            (caches[i].barycentric_arrival_time.days - posepoch) * 86400.0L;
        const long_double shk =
            t0 * t0 / 2.0L / kSpeedOfLight * (dshk->value * kKpcToMetres)
            * (pmra * pmra * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec
               + pmdec * pmdec * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec);
        caches[i].shklovskii_seconds = static_cast<double>(shk);
        caches[i].barycentric_arrival_time =
            MJD(caches[i].barycentric_arrival_time.days - shk / 86400.0L);
        if (static_cast<long long>(i) == traced_index) {
            char shk_buf[64];
            std::snprintf(shk_buf, sizeof(shk_buf), "%.15Lg s", shk);
            trace_add(caches[i],
                      "shklovskii",
                      std::string("bbat = bat - shklovskii/86400; shklovskii = ")
                          + shk_buf);
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "shklovskii completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: binary orbit delay -----------------------------------------------

void stage_binary_delay(const TimingModel& model,
                        const std::vector<ToaInput>& toas,
                        std::vector<ToaCache>& caches,
                        long long traced_index)
{
    const Clock::time_point start = Clock::now();

    const BinaryModel* binary = model.binary_model();
    for (std::size_t i = 0; i < caches.size(); ++i) {
        // TEMPO2 formResiduals.C: torb is evaluated at bbat (== bat while the
        // Shklovskii term is zero) and fed into the spin phase as deltaT.
        TimingContext ctx{ model, toas[i], caches[i], i };
        caches[i].binary_delay_seconds = model.binary_delay_seconds(ctx);
        if (static_cast<long long>(i) == traced_index) {
            if (binary == nullptr) {
                trace_add(caches[i], "binary_delay", "none (no binary model)");
            } else {
                char torb[64];
                std::snprintf(torb,
                              sizeof(torb),
                              "%.17Lg s",
                              caches[i].binary_delay_seconds);
                trace_add(caches[i],
                          "binary_delay",
                          std::string(binary->name()) + " model: torb = " + torb);
            }
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "binary_delay completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: spin phase
// --------------------------------------------------------

void stage_spin_phase(const TimingModel& model,
                      const std::vector<ToaInput>& toas,
                      std::vector<ToaCache>& caches,
                      long long traced_index)
{
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < caches.size(); ++i) {
        // TEMPO2 formResiduals.C uses bbat = bat - shklovskii/86400
        // (stage_shklovskii has applied the secularMotion term).
        caches[i].model_phase_cycles =
            model.phase_at_bat(caches[i].barycentric_arrival_time,
                               caches[i].jump_matches,
                               &caches[i],
                               &toas[i]);
        if (static_cast<long long>(i) == traced_index) {
            const ParameterValue* pepoch = model.find_parameter("PEPOCH");
            // TEMPO2 deltaT = (bbat - PEPOCH)*86400 + torb.
            const Seconds delta_t =
                (caches[i].barycentric_arrival_time - MJD(pepoch->value))
                + Seconds(caches[i].binary_delay_seconds);
            char dt[64], phase[96];
            std::snprintf(dt, sizeof(dt), "%.17Lg s", delta_t.value);
            std::snprintf(phase,
                          sizeof(phase),
                          "%.17Lg cycles",
                          caches[i].model_phase_cycles);
            trace_add(caches[i],
                      "spin_phase",
                      std::string("phase = ") + phase + "  (dt = " + dt
                          + " since PEPOCH)");
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "spin_phase completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: GWECC phase (sequential eccentric-binary state) ----------------
//
// The eccentric-binary GW term (GWsim.C eccRes) maintains a per-pass RK4
// state that advances TOA by TOA in the order the observations appear in
// the .tim file (TEMPO2 formResiduals' i loop). It also reads each TOA's
// residual from the PREVIOUS residual pass, so it cannot live in a stateless
// PhaseComponent. Called after stage_spin_phase and before residual folding.
void stage_gwecc_phase(const TimingModel& model,
                       const std::vector<ToaInput>& toas,
                       std::vector<ToaCache>& caches,
                       const std::vector<Seconds>* previous_residuals,
                       long long traced_index)
{
    if (!model.gw().gwecc_set) {
        return;
    }
    const Clock::time_point start = Clock::now();
    const std::vector<long_double> phase =
        gwecc_phase_cycles(model, toas, caches, previous_residuals);
    for (std::size_t i = 0; i < caches.size(); ++i) {
        caches[i].model_phase_cycles += phase[i];
        if (static_cast<long long>(i) == traced_index) {
            char buffer[96];
            std::snprintf(buffer, sizeof(buffer), "%.17Lg cycles", phase[i]);
            trace_add(caches[i], "gwecc_phase", std::string("GWECC phaseW = ") + buffer);
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline",
                        "gwecc_phase completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

// --- stage: residual formation
// -------------------------------------------------
// averageResiduals (formResiduals.C:228-400): AVERAGERES <flag> <width> —
// average the residuals per flag value in time bins of `width` days
// (mintime = floor(min bat), maxtime = ceil(max bat), bin = floor((bat −
// mintime)/width)) and write avg.dat (`%.9lf %.3e %3e \n`).
// -------------------------------------------------

namespace {

bool average_flag_matches(const std::string& toa_flag_name, const std::string& spec)
{
    std::string a = toa_flag_name;
    std::string b = spec;
    if (!b.empty() && b[0] == '-') {
        b.erase(0, 1);
    }
    if (!a.empty() && a[0] == '-') {
        a.erase(0, 1);
    }
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(a[i]))
            != std::tolower(static_cast<unsigned char>(b[i]))) {
            return false;
        }
    }
    return true;
}

double average_tobs_of(const ToaInput& toa)
{
    double tobs = 0.0;
    for (const ToaFlag& flag : toa.flags) {
        if (average_flag_matches(flag.name, "tobs")) {
            tobs = std::atof(flag.value.c_str());
        }
    }
    return tobs;
}

void write_average_residuals(const TimingModel& model,
                             const std::vector<ToaInput>& toas,
                             std::vector<ToaCache>& caches)
{
    const float timestep = model.config().average_epoch_width;
    const std::string& flag_name = model.config().average_flag;
    if (timestep <= 0.0f) {
        return;
    }
    std::vector<std::string> systemnames;
    double mintime = 100000.0;
    double maxtime = 0.0;
    for (std::size_t o = 0; o < toas.size(); ++o) {
        const double bat = static_cast<double>(caches[o].barycentric_arrival_time.days);
        if (bat > maxtime) {
            maxtime = bat;
        }
        if (bat < mintime) {
            mintime = bat;
        }
        bool found = false;
        for (const ToaFlag& flag : toas[o].flags) {
            if (average_flag_matches(flag.name, flag_name)) {
                found = true;
                bool known = false;
                for (const std::string& existing : systemnames) {
                    if (existing == flag.value) {
                        known = true;
                        break;
                    }
                }
                if (!known) {
                    systemnames.push_back(flag.value);
                }
            }
        }
        if (!found) {
            PHAMETRON_LOG_WARN("pipeline",
                               "Observation {} is missing the '{}' flag, "
                               "please check before continuing",
                               o,
                               flag_name);
        }
    }
    mintime = std::floor(mintime);
    maxtime = std::ceil(maxtime);
    const int systemcount = static_cast<int>(systemnames.size());
    const int numbins =
        static_cast<int>(std::ceil((maxtime - mintime) / static_cast<double>(timestep)));
    if (systemcount == 0 || numbins <= 0) {
        return;
    }
    std::vector<std::vector<double>> average_res(
        static_cast<std::size_t>(systemcount),
        std::vector<double>(static_cast<std::size_t>(numbins), 0.0));
    std::vector<std::vector<double>> average_weight(
        static_cast<std::size_t>(systemcount),
        std::vector<double>(static_cast<std::size_t>(numbins), 0.0));
    std::vector<std::vector<double>> average_bat(
        static_cast<std::size_t>(systemcount),
        std::vector<double>(static_cast<std::size_t>(numbins), 0.0));
    const NoiseParameters& noise = model.noise();
    for (std::size_t o = 0; o < toas.size(); ++o) {
        const double bat = static_cast<double>(caches[o].barycentric_arrival_time.days);
        for (const ToaFlag& flag : toas[o].flags) {
            if (!average_flag_matches(flag.name, flag_name)) {
                continue;
            }
            int flagindex = -1;
            for (int s = 0; s < systemcount; ++s) {
                if (flag.value == systemnames[static_cast<std::size_t>(s)]) {
                    flagindex = s;
                }
            }
            if (flagindex < 0) {
                continue;
            }
            const int bin = static_cast<int>(
                std::floor((bat - mintime) / static_cast<double>(timestep)));
            if (bin < 0 || bin >= numbins) {
                continue;
            }
            const double adjusted_err =
                std::pow(toas[o].toa_uncertainty_us * std::pow(10.0, -6), 2);
            if (adjusted_err == 0.0) {
                continue;
            }
            const std::size_t fi = static_cast<std::size_t>(flagindex);
            const std::size_t bi = static_cast<std::size_t>(bin);
            average_weight[fi][bi] += 1.0 / adjusted_err;
            double resid = static_cast<double>(caches[o].residual.value);
            // TNsubtract* residual adjustments (formResiduals.C:316-336):
            // the fitted noise realisations are removed before averaging.
            if (noise.tn_subtract_red == 1 && o < noise.tn_red_signal.size()) {
                resid -= noise.tn_red_signal[o];
            }
            if (noise.tn_subtract_dm == 1 && o < noise.tn_dm_signal.size()) {
                resid -= noise.tn_dm_signal[o];
            }
            if (noise.tn_subtract_swgp == 1 && o < noise.swgp_signal.size()) {
                resid -= noise.swgp_signal[o];
            }
            if (noise.tn_subtract_chrom == 1 && o < noise.tn_chrom_signal.size()) {
                resid -= noise.tn_chrom_signal[o];
            }
            if (noise.tn_subtract_white == 1 && o < noise.tn_white_signal.size()) {
                resid -= noise.tn_white_signal[o];
            }
            average_res[fi][bi] += resid / adjusted_err;
            average_bat[fi][bi] += bat / adjusted_err;
        }
    }

    std::vector<double> averagebat(toas.size(), 0.0);
    std::vector<double> averageres(toas.size(), 0.0);
    std::vector<double> averageerr(toas.size(), 0.0);
    for (std::size_t o = 0; o < toas.size(); ++o) {
        // ECORR / TNSECORR error terms (formResiduals.C:341-385): exact
        // flag-pair match, value × 1e-6 (TNSECORR ÷ sqrt(tobs/3600)).
        double ecorr_val = 0.0;
        for (const ToaFlag& flag : toas[o].flags) {
            for (const NoiseSpec& spec : noise.ecorr) {
                if (average_flag_matches(flag.name, spec.flag_id)
                    && flag.value == spec.flag_val) {
                    ecorr_val = spec.value * std::pow(10.0, -6);
                }
            }
        }
        double secorr_val = 0.0;
        const double tobs = average_tobs_of(toas[o]);
        for (const ToaFlag& flag : toas[o].flags) {
            for (const NoiseSpec& spec : noise.nsecorr) {
                if (average_flag_matches(flag.name, spec.flag_id)
                    && flag.value == spec.flag_val) {
                    secorr_val =
                        spec.value * std::pow(10.0, -6) / std::sqrt(tobs / 3600.0);
                }
            }
        }
        for (const ToaFlag& flag : toas[o].flags) {
            if (!average_flag_matches(flag.name, flag_name)) {
                continue;
            }
            int flagindex = -1;
            for (int s = 0; s < systemcount; ++s) {
                if (flag.value == systemnames[static_cast<std::size_t>(s)]) {
                    flagindex = s;
                }
            }
            if (flagindex < 0) {
                continue;
            }
            const double bat =
                static_cast<double>(caches[o].barycentric_arrival_time.days);
            const int bin = static_cast<int>(
                std::floor((bat - mintime) / static_cast<double>(timestep)));
            if (bin < 0 || bin >= numbins) {
                continue;
            }
            const std::size_t fi = static_cast<std::size_t>(flagindex);
            const std::size_t bi = static_cast<std::size_t>(bin);
            const double weight = average_weight[fi][bi];
            if (weight == 0.0) {
                continue;
            }
            averagebat[o] = average_bat[fi][bi] / weight;
            averageres[o] = average_res[fi][bi] / weight;
            averageerr[o] = std::sqrt(1.0 / weight + std::pow(ecorr_val, 2)
                                      + std::pow(secorr_val, 2));
            caches[o].average_residual_seconds = averageres[o];
            caches[o].average_error_seconds = averageerr[o];
        }
    }

    std::ofstream out("avg.dat");
    if (!out) {
        PHAMETRON_THROW(IoError, "cannot open avg.dat for writing");
    }
    for (std::size_t o = 0; o < toas.size(); ++o) {
        char line[96];
        std::snprintf(line,
                      sizeof(line),
                      "%.9lf %.3e %3e \n",
                      averagebat[o],
                      averageres[o],
                      averageerr[o]);
        out << line;
    }
}

} // namespace

// -------------------------------------------------

void stage_residual_formation(const TimingModel& model,
                              const Ephemeris* ephemeris,
                              const TimeEphemeris* time_ephemeris,
                              const FbTimeEphemeris* fb_ephemeris,
                              const PulsarSkyState& sky_state,
                              long_double parallax_mas,
                              const std::vector<ToaInput>& toas,
                              std::vector<ToaCache>& caches,
                              long long traced_index,
                              const std::vector<Seconds>* previous_residuals)
{
    const Clock::time_point start = Clock::now();

    const ReferencePolicy policy = model.config().reference_policy;
    const long_double f0 = model.numeric_or("F0", 0.0L);
    if (f0 == 0.0L) {
        PHAMETRON_THROW(ParFileError,
                        "F0 must be set to convert phase to time residuals");
    }

    // Reference phase under TZR: run the full chain for the synthetic TZR
    // observation (its site semantics match a real observation — TEMPO2
    // appends a TZR observation to the TOA list; DEVIATIONS #5).
    long_double tzr_phase = 0;
    if (policy == ReferencePolicy::Tzr) {
        const ParameterValue* tzrmjd = model.find_parameter("TZRMJD");
        if (tzrmjd == nullptr || !tzrmjd->is_set) {
            PHAMETRON_THROW(ParFileError, "REFPHS TZR requires TZRMJD in the .par file");
        }
        const ParameterValue* site_param = model.find_parameter("TZRSITE");
        const std::string tzr_site = (site_param != nullptr && site_param->is_set)
                                         ? site_param->text
                                         : std::string("@");

        if (is_barycentric_site(tzr_site)) {
            // The synthetic TZR observation carries TZRFRQ (refphs.C:24:
            // obs->freq = TZRFRQ); the frequency-dependent phase terms
            // (FD/FDDC) evaluate it like any '@' observation.
            ToaInput tzr_observation;
            tzr_observation.site_arrival_time = MJD(tzrmjd->value);
            tzr_observation.observatory_id = tzr_site;
            tzr_observation.observing_frequency_mhz =
                static_cast<double>(model.numeric_or("TZRFRQ", 0.0L));
            tzr_phase =
                model.phase_at_bat(MJD(tzrmjd->value), {}, nullptr, &tzr_observation);
        } else {
            if (ephemeris == nullptr) {
                PHAMETRON_THROW(EphemerisError,
                                "TZR site '{}' needs the solar system ephemeris",
                                tzr_site);
            }
            const TimeEphemeris* te = time_ephemeris;
            std::unique_ptr<TimeEphemeris> opened_here;
            if (te == nullptr) {
                opened_here = TimeEphemeris::open(runtime_data_root()
                                                  + "/ephemeris/TIMEEPH_short.te405");
                te = opened_here.get();
            }
            ToaInput tzr_input;
            tzr_input.site_arrival_time = MJD(tzrmjd->value);
            tzr_input.observatory_id = tzr_site;
            // refphs.C: obs->freq = TZRFRQ (dispersive/solar-wind terms of
            // the synthetic observation depend on it).
            tzr_input.observing_frequency_mhz =
                static_cast<double>(model.numeric_or("TZRFRQ", 0.0L));
            ToaCache tzr_cache;
            // The TZR synthetic observation runs the SAME stages as a real
            // one — clock corrections first (TEMPO2's TZR obs participates
            // in clock_corrections exactly like a real TOA; STL/STL_FBAT
            // have clockCorr=0, refphs.C:27-37).
            double tzr_clock = 0.0;
            if (!is_satellite_site(tzr_site)) {
                const Observatory& tzr_obs = lookup_observatory(tzr_site);
                const std::string target_clock = model.config().clk.empty()
                                                     ? std::string(kDefaultClockTarget)
                                                     : model.config().clk;
                const ClockCorrectionResult tzr_corr =
                    compute_clock_corrections(tzr_obs.clock_name,
                                              target_clock,
                                              tzr_input.site_arrival_time);
                tzr_clock = tzr_corr.total_seconds;
            }
            tzr_cache.clock_correction_seconds = tzr_clock;

            std::vector<ToaInput> tzr_toas(1, tzr_input);
            std::vector<ToaCache> tzr_caches(1);
            tzr_caches[0].clock_correction_seconds = tzr_clock;
            stage_solar_system(model,
                               *ephemeris,
                               *te,
                               fb_ephemeris,
                               sky_state,
                               parallax_mas,
                               tzr_toas,
                               tzr_caches,
                               -1);
            tzr_phase = model.phase_at_bat(tzr_caches[0].barycentric_arrival_time,
                                           {},
                                           &tzr_caches[0],
                                           &tzr_toas[0]);
        }
        if (model.gw().gwecc_set) {
            // The reference appends the TZR observation at the end of obsn[]
            // and its GWECC loop continues the RK4 state through every real
            // TOA and then the TZR observation (whose residual is zero: the
            // reference reinstate re-memsets the obs at the start of each
            // formResiduals pass).
            tzr_phase += gwecc_tzr_phase_cycles(model,
                                                toas,
                                                caches,
                                                previous_residuals,
                                                static_cast<double>(tzrmjd->value),
                                                0.0L);
        }
    }

    // Exact TEMPO2 algorithm (phas1 -> fold -> TZR shift without refold).
    form_residuals_cycles(policy, tzr_phase, model, toas, caches);

    // The synthetic TZR observation's SAT (reference: obs->sat = TZRMJD,
    // refphs.C) decides whether the TZR residual carries a phase jump.
    const ParameterValue* tzrmjd_param = model.find_parameter("TZRMJD");
    const long_double tzrmjd_sat =
        (tzrmjd_param != nullptr && tzrmjd_param->is_set) ? tzrmjd_param->value : 0.0L;

    // formResiduals.C:2349-2356: PHASE pulse-numbering offsets — every TOA
    // whose SAT exceeds the anchor TOA's SAT (the last TOA before the PHASE
    // MJD, preProcessSimple.C:500-512) gets residual += dir/F0. The TZR
    // policy subtracts the TZR observation's residual (2409-2411), which
    // carries its own phase-jump offset — mirrored as (jump_i - jump_tzr).
    for (std::size_t i = 0; i < toas.size(); ++i) {
        caches[i].residual = Seconds(caches[i].residual_cycles / f0);
        if (static_cast<long long>(i) == traced_index) {
            trace_add(caches[i],
                      "residual_formation",
                      policy == ReferencePolicy::Tzr
                          ? "r = fold(P - frac(P0)) - fold(P_tzr - frac(P0)); "
                            "residual = r/F0"
                          : "r = fold(P - frac(P0)); residual = r/F0");
        }
    }
    if (!model.phase_jumps().empty()) {
        bool warned_unsorted = false;
        std::vector<long_double> offsets(toas.size(), 0.0L);
        for (const PhaseJumpSpec& jump : model.phase_jumps()) {
            if (jump.dir == 0) {
                continue;
            }
            double anchor_sat = 0.0;
            if (jump.anchor_index >= 0) {
                // `.tim PHASE`: phaseJumpID points at the previous stored TOA.
                if (static_cast<std::size_t>(jump.anchor_index) >= toas.size()) {
                    continue;
                }
                anchor_sat =
                    static_cast<double>(toas[static_cast<std::size_t>(jump.anchor_index)]
                                            .site_arrival_time.days);
            } else {
                std::size_t anchor = toas.size();
                for (std::size_t k = 1; k < toas.size(); ++k) {
                    if (static_cast<double>(toas[k].site_arrival_time.days)
                        > static_cast<double>(jump.mjd)) {
                        anchor = k - 1;
                        break;
                    }
                }
                if (anchor >= toas.size()) {
                    // The reference reads obsn[-1] here (undefined); phametron
                    // skips the jump loudly instead.
                    if (!warned_unsorted) {
                        PHAMETRON_LOG_WARN("pipeline",
                                           "Use of phase jumps => .tim file must be "
                                           "sorted in time order");
                        warned_unsorted = true;
                    }
                    continue;
                }
                anchor_sat = static_cast<double>(toas[anchor].site_arrival_time.days);
            }
            const long_double jump_seconds = static_cast<long_double>(jump.dir) / f0;
            const bool tzr_jumped = policy == ReferencePolicy::Tzr
                                    && static_cast<double>(tzrmjd_sat) > anchor_sat;
            for (std::size_t i = 0; i < toas.size(); ++i) {
                const bool jumped =
                    static_cast<double>(toas[i].site_arrival_time.days) > anchor_sat;
                long_double offset = jumped ? jump_seconds : 0.0L;
                if (tzr_jumped) {
                    offset -= jump_seconds;
                }
                offsets[i] += offset;
                if (jumped) {
                    caches[i].pulse_number -= static_cast<long long>(jump.dir);
                }
            }
        }
        for (std::size_t i = 0; i < toas.size(); ++i) {
            if (offsets[i] != 0.0L) {
                caches[i].residual = Seconds(caches[i].residual.value + offsets[i]);
                if (static_cast<long long>(i) == traced_index) {
                    trace_add(caches[i],
                              "phase_jump",
                              "PHASE offset applied (formResiduals.C:2349)");
                }
            }
        }
    }

    // formResiduals.C:2375-2392: tempo2 always calls formResiduals with
    // removeMean=1, subtracting the arithmetic mean of the non-deleted
    // residuals from every TOA. Under REFPHS TZR the mean cancels between
    // the real TOAs and the synthetic TZR observation (the subtraction is
    // done before the TZR residual is removed), so the existing TZR path
    // already equals the reference; apply it for the MEAN policy here.
    if (policy == ReferencePolicy::Mean) {
        long_double sum = 0;
        std::size_t count = 0;
        for (std::size_t i = 0; i < toas.size(); ++i) {
            if (!toas[i].is_deleted) {
                sum += static_cast<long double>(caches[i].residual.value);
                ++count;
            }
        }
        if (count > 0) {
            const long_double mean = sum / static_cast<long double>(count);
            for (std::size_t i = 0; i < toas.size(); ++i) {
                caches[i].residual =
                    Seconds(static_cast<long double>(caches[i].residual.value) - mean);
            }
        }
    }

    // formResiduals.C:2416-2472: when any TNsubtract* flag is set,
    // residualtn is rebuilt from the final residual minus the selected
    // fitted noise realisations, then mean-centred over the non-deleted TOAs.
    {
        const NoiseParameters& noise = model.noise();
        const bool subtract_any = noise.tn_subtract_red == 1 || noise.tn_subtract_dm == 1
                                  || noise.tn_subtract_chrom == 1
                                  || noise.tn_subtract_swgp == 1
                                  || noise.tn_subtract_white == 1;
        if (subtract_any) {
            const DmoffsState& dmoffs = model.dmoffs_table();
            for (std::size_t i = 0; i < toas.size(); ++i) {
                long_double value = static_cast<long_double>(caches[i].residual.value);
                if (noise.tn_subtract_red == 1) {
                    if (i < noise.tn_red_signal.size()) {
                        value -= static_cast<long_double>(noise.tn_red_signal[i]);
                    }
                    if (!dmoffs.cm_mjd.empty()) {
                        value -= static_cast<long_double>(
                            ifunc_sum(dmoffs.cm_mjd,
                                      dmoffs.cm,
                                      toas[i].site_arrival_time.days,
                                      dmoffs.cm_mjd.size()));
                    }
                }
                if (noise.tn_subtract_dm == 1 && i < noise.tn_dm_signal.size()) {
                    value -= static_cast<long_double>(noise.tn_dm_signal[i]);
                }
                if (noise.tn_subtract_swgp == 1 && i < noise.swgp_signal.size()) {
                    value -= static_cast<long_double>(noise.swgp_signal[i]);
                }
                if (noise.tn_subtract_chrom == 1 && i < noise.tn_chrom_signal.size()) {
                    value -= static_cast<long_double>(noise.tn_chrom_signal[i]);
                }
                if (noise.tn_subtract_white == 1 && i < noise.tn_white_signal.size()) {
                    value -= static_cast<long_double>(noise.tn_white_signal[i]);
                }
                caches[i].residualtn_seconds = value;
            }
            long_double sum = 0;
            std::size_t count = 0;
            for (std::size_t i = 0; i < toas.size(); ++i) {
                if (!toas[i].is_deleted) {
                    sum += caches[i].residualtn_seconds;
                    ++count;
                }
            }
            if (count > 0) {
                const long_double mean = sum / static_cast<long_double>(count);
                for (std::size_t i = 0; i < toas.size(); ++i) {
                    caches[i].residualtn_seconds -= mean;
                }
            }
        }
    }

    // AVERAGERES: post-process the residuals into avg.dat (formResiduals.C:
    // 2479-2483 calls averageResiduals at the end of every residual pass).
    if (model.config().average_residuals) {
        write_average_residuals(model, toas, caches);
    }

    PHAMETRON_LOG_DEBUG("pipeline",
                        "residual_formation completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

} // namespace

std::vector<ToaCache> compute_residuals(const TimingModel& model,
                                        const std::vector<ToaInput>& toas,
                                        const Ephemeris* ephemeris,
                                        long long traced_index,
                                        std::vector<StageTiming>* timings,
                                        const std::vector<Seconds>* previous_residuals)
{
    if (toas.empty()) {
        PHAMETRON_THROW(InvalidState, "no TOAs to process");
    }

    std::vector<ToaCache> caches(toas.size());
    // TEMPO2 formBats: barycentric TOAs carry their own observing frequency
    // as freqSSB (the solar-system stage only fills it for chain sites, and
    // is skipped entirely for '@'-only sequences).
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (is_barycentric_input(toas[i])) {
            caches[i].freq_ssb_hz = toas[i].observing_frequency_mhz;
        }
    }
    if (traced_index >= 0 && static_cast<std::size_t>(traced_index) < toas.size()) {
        caches[static_cast<std::size_t>(traced_index)].trace.reserve(16);
    }

    const PulsarSkyState sky_state = compute_sky_state(model);
    const long_double parallax = model.numeric_or("PX", 0.0L);

    const bool any_chain_site = [&toas]() {
        for (const ToaInput& input : toas) {
            if (!is_barycentric_input(input)) {
                return true;
            }
        }
        return false;
    }();

    // The IF99 time ephemeris ($TEMPO2/ephemeris/TIMEEPH_short.te405) is
    // needed by tt2tdb for any non-'@' site; open it lazily.
    std::unique_ptr<TimeEphemeris> time_ephemeris;
    const TimeEphemeris* time_ephemeris_ptr = nullptr;
    std::unique_ptr<FbTimeEphemeris> fb_ephemeris;
    const FbTimeEphemeris* fb_ephemeris_ptr = nullptr;
    if (any_chain_site) {
        const std::string data_root = runtime_data_root();
        if (data_root.empty()) {
            PHAMETRON_THROW(EphemerisError,
                            "PHAMETRON environment path is not set "
                            "(needed for ephemeris/TIMEEPH_short.te405)");
        }
        time_ephemeris =
            TimeEphemeris::open(data_root + "/ephemeris/TIMEEPH_short.te405");
        time_ephemeris_ptr = time_ephemeris.get();
        // TIMEEPH FB90 (tt2tdb.C:96): the deltaT comes from the FB table
        // while the derivative / earth-velocity blocks stay IF99.
        if (model.config().timeeph == "FB90") {
            fb_ephemeris = FbTimeEphemeris::open(data_root + "/ephemeris/TDB.1950.2050");
            fb_ephemeris_ptr = fb_ephemeris.get();
        }
    }

    const Ephemeris* ephem = ephemeris;
    if (any_chain_site && ephem == nullptr) {
        PHAMETRON_THROW(EphemerisError,
                        "a solar system ephemeris is required for non-barycentric sites");
    }

    // One timed call per stage; timings are recorded only when requested.
    const auto timed = [timings](const char* name, const auto& run) {
        if (timings == nullptr) {
            run();
            return;
        }
        const Clock::time_point stage_start = Clock::now();
        run();
        timings->push_back({ name, elapsed_ms_since(stage_start) });
    };

    timed("clock_corrections",
          [&]() { stage_clock_corrections(model, toas, caches, traced_index); });
    timed("solar_system", [&]() {
        if (any_chain_site) {
            stage_solar_system(model,
                               *ephem,
                               *time_ephemeris_ptr,
                               fb_ephemeris_ptr,
                               sky_state,
                               parallax,
                               toas,
                               caches,
                               traced_index);
        } else {
            // '@'-only: bat = sat, no delays — still mark ready for the trace.
            for (std::size_t i = 0; i < toas.size(); ++i) {
                caches[i].barycentric_arrival_time = toas[i].site_arrival_time;
                caches[i].bat_before_shklovskii = toas[i].site_arrival_time;
                caches[i].barycentric_time_ready = true;
                if (static_cast<long long>(i) == traced_index) {
                    trace_add(caches[i],
                              "barycentric_time",
                              "BAT = SAT as supplied (barycentric '@' TOA)");
                }
            }
        }
    });
    timed("shklovskii", [&]() { stage_shklovskii(model, caches, traced_index); });
    timed("binary_delay",
          [&]() { stage_binary_delay(model, toas, caches, traced_index); });
    // Per-TOA jump matching must run for BOTH the fit and no-fit paths: the
    // spin phase (phaseJ) and the design matrix both depend on it. TEMPO2
    // does this in preProcessSimple.C "CHECK JUMPS", before any residuals.
    timed("match_jumps", [&]() { match_jumps(model, toas, caches); });
    // FDJUMP matching (preProcessSimple.C:326-375, same pass as CHECK JUMPS).
    timed("match_fdjumps", [&]() { match_fdjumps(model, toas, caches); });
    timed("spin_phase", [&]() { stage_spin_phase(model, toas, caches, traced_index); });
    if (model.gw().gwecc_set) {
        timed("gwecc_phase", [&]() {
            stage_gwecc_phase(model, toas, caches, previous_residuals, traced_index);
        });
    }
    timed("residual_formation", [&]() {
        stage_residual_formation(model,
                                 ephem,
                                 time_ephemeris_ptr,
                                 fb_ephemeris_ptr,
                                 sky_state,
                                 parallax,
                                 toas,
                                 caches,
                                 traced_index,
                                 previous_residuals);
    });

    return caches;
}

ResidualSummary summarize_residuals(const std::vector<ToaInput>& toas,
                                    const std::vector<ToaCache>& caches)
{
    ResidualSummary summary;
    double sum = 0.0;
    double sum_squares = 0.0;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const double residual_us = static_cast<double>(caches[i].residual.value) * 1e6;
        sum += residual_us;
        sum_squares += residual_us * residual_us;
        ++summary.count;
    }
    if (summary.count > 0) {
        summary.mean_us = sum / summary.count;
        const double variance =
            sum_squares / summary.count - summary.mean_us * summary.mean_us;
        summary.rms_us = std::sqrt(variance > 0.0 ? variance : 0.0);
    }
    return summary;
}

std::string
format_trace(std::size_t observation_index, const ToaInput& input, const ToaCache& cache)
{
    std::string report;
    report += "TOA #" + std::to_string(observation_index) + "  site="
              + input.observatory_id + "  sat=" + format_mjd(input.site_arrival_time, 15)
              + "  freq=" + std::to_string(input.observing_frequency_mhz) + " MHz"
              + "  err=" + std::to_string(input.toa_uncertainty_us) + " us\n";
    for (const ToaCache::TraceEntry& entry : cache.trace) {
        report += "  " + entry.stage
                  + std::string(28 - std::min<std::size_t>(28, entry.stage.size()), ' ')
                  + " " + entry.label + "\n";
    }
    const int buffer_size = 96;
    char buffer[buffer_size];
    std::snprintf(buffer,
                  sizeof(buffer),
                  "residual = %.15Lg s (%.12Lg cycles)",
                  cache.residual.value,
                  cache.residual_cycles);
    report += "  => " + std::string(buffer) + "\n";
    return report;
}

} // namespace phametron
