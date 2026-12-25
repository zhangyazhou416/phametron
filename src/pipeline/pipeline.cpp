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
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/model/solar_system.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/troposphere.hpp"
#include "phametron/observatory/observatory.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>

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

/// TEMPO2 tt2tdb.C: the TT-TDB correction is skipped when clockCorr==0 and
/// the site is not a satellite — for '@' TOAs it is identically zero.
bool needs_tt_tdb(const std::string& site) { return !is_barycentric_site(site); }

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
        if (is_barycentric_site(toas[i].observatory_id)) {
            caches[i].clock_correction_seconds = 0.0;
            if (static_cast<long long>(i) == traced_index) {
                trace_add(caches[i],
                          "clock_corrections",
                          "none — barycentric '@' TOA (SAT already in TT)");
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

        if (is_barycentric_site(input.observatory_id)) {
            // TEMPO2 formBats.C: delayCorr==0 -> bat = sat exactly.
            // calculate_bclt.C:82: freqSSB = freq (MHz) in this branch.
            cache.barycentric_arrival_time = input.site_arrival_time;
            cache.freq_ssb_hz = input.observing_frequency_mhz;
            cache.roemer_seconds = 0.0;
            cache.shapiro_sun_seconds = 0.0;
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

        // Site coordinates in the celestial frame (get_obsCoord.C port):
        // EOP series + SOFA IAU 2000B c2t00b; the geocentre ('coe') is a
        // ~1 m vector (observatories.dat), '@' never reaches this branch.
        const Observatory& site = lookup_observatory(input.observatory_id);
        const ClockCorrectionResult utc_correction =
            compute_clock_corrections(site.clock_name, "UTC", input.site_arrival_time);
        const long_double utc_mjd =
            input.site_arrival_time.days + utc_correction.total_seconds / 86400.0L;
        const long_double tt_mjd = input.site_arrival_time.days + clock_corr / 86400.0L;
        SiteCoordinates site_coords =
            compute_site_coordinates(site, tt_mjd, utc_mjd, model.config().eop_file);
        // get_obsCoord.C:243-270: TEL_DX/DY/Z table offsets add to the
        // observatory position (satellite/intermittent telescopes). The
        // table values are metres; observatory_earth is light seconds.
        {
            double tdx = 0, tdy = 0, tdz = 0;
            tel_offset_values(model,
                              static_cast<double>(input.site_arrival_time.days),
                              tdx,
                              tdy,
                              tdz);
            site_coords.observatory_earth[0] += tdx / 1000.0;
            site_coords.observatory_earth[1] += tdy / 1000.0;
            site_coords.observatory_earth[2] += tdz / 1000.0;
        }
        for (int k = 0; k < 3; ++k) {
            cache.observatory_earth[k] = site_coords.observatory_earth[k];
            cache.site_velocity[k] = site_coords.site_velocity[k];
            cache.zenith[k] = site_coords.zenith[k];
        }

        // Ephemeris first pass: TT-TDB needs the Earth velocity (readEphemeris
        // runs with correctionTT_Teph still zero at this point in TEMPO2).
        const double jd_first = static_cast<double>(input.site_arrival_time.days
                                                    + clock_corr / 86400.0L + 2400000.5L);
        const EphemerisState earth_first =
            ephemeris.state(EphemerisBody::Earth,
                            EphemerisBody::SolarSystemBarycentre,
                            jd_first);

        // tt2tdb (tt2tdb.C port; this branch is real-site only).
        const MJD mjd_tt = input.site_arrival_time + Seconds(clock_corr);
        const TimeEphemeris::EarthVelocity te_vel = time_ephemeris.earth_velocity_dot(
            2400000.0 + static_cast<int>(mjd_tt.days),
            0.5 + static_cast<double>(mjd_tt.days - static_cast<int>(mjd_tt.days)));
        const double delta_t_dot = time_ephemeris.delta_t_dot_seconds_per_day(
            2400000.0 + static_cast<int>(mjd_tt.days),
            0.5 + static_cast<double>(mjd_tt.days - static_cast<int>(mjd_tt.days)));
        const TtTdbInput tt_input{ mjd_tt,
                                   earth_first.state + 3,
                                   site_coords.observatory_earth,
                                   site_coords.site_velocity,
                                   te_vel.v_dot,
                                   model.config().dilate_freq,
                                   delta_t_dot,
                                   model.config().units == "TDB",
                                   fb_ephemeris };
        const TtTdbResult tt = compute_tt_tdb(tt_input, time_ephemeris);
        cache.teph_correction_seconds = tt.teph_correction_seconds;
        cache.tt_tb_correction_seconds = tt.tb_correction_seconds;
        cache.einstein_rate = tt.einstein_rate;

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
                                           .state[k + 3];
            sun_state.state[k + 3] = ephemeris
                                         .state(EphemerisBody::Sun,
                                                EphemerisBody::SolarSystemBarycentre,
                                                jd_final)
                                         .state[k + 3];
        }
        const AstrometricDelays delays = compute_astrometric_delays(
            sky_state,
            earth_state,
            sun_state,
            parallax_mas,
            input.site_arrival_time,
            model.position_reference_epoch(),
            clock_corr + static_cast<double>(cache.tt_tb_correction_seconds),
            site_coords.observatory_earth,
            static_cast<double>(model.numeric_or("PMRV", 0.0L)));
        cache.roemer_seconds = delays.roemer_seconds;
        cache.shapiro_sun_seconds = delays.shapiro_sun_seconds;
        for (int k = 0; k < 3; ++k) {
            cache.psr_position[k] = delays.psr_position[k];
        }

        // Planet Shapiro (shapiro_delay.C planet loop; PLANET_SHAPIRO Y default).
        cache.shapiro_planets_seconds =
            model.config().planet_shapiro
                ? compute_planet_shapiro_delay(cache.psr_position,
                                               planet_ptrs,
                                               site_coords.observatory_earth)
                : 0.0;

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
        const SolarWindInput sw_input{ cache.psr_position,
                                       cache.sun_ssb,
                                       cache.earth_ssb,
                                       earth_state.state
                                           + 3, // earth velocity (second pass)
                                       site_coords.observatory_earth,
                                       site_coords.site_velocity,
                                       input.observing_frequency_mhz * 1.0e6,
                                       model.config().dilate_freq,
                                       cache.einstein_rate,
                                       static_cast<double>(input.site_arrival_time.days),
                                       model.config().ne_sw,
                                       ne_sw_ifunc_value,
                                       ne_sw_sin_value };
        const SolarWindResult sw = compute_solar_wind_delay(sw_input);
        cache.tdis2_seconds = sw.delay_seconds;
        cache.spherical_solar_wind = sw.spherical_factor;
        // dm_delays.C:116: freqSSB = freqf (Hz, barycentric frame).
        cache.freq_ssb_hz = sw.observing_frequency_hz;

        // Dispersion delay (tdis1): the DMMODEL branch replaces the DMX
        // branch (dm_delays.C:198: dmval = meanDM + ifunc(table, sat));
        // otherwise DM + the DMX step when the SAT falls in a DMXR1/DMXR2
        // interval (dm_delays.C:181-186 + :267).
        const double sat_days = static_cast<double>(input.site_arrival_time.days);
        const ParameterValue* dmmodel = model.find_parameter("DMMODEL");
        const double dm_total =
            dmmodel != nullptr && dmmodel->is_set
                ? model.numeric_or("DM", 0.0L) + dmmodel_offset_value(model, sat_days)
                : model.numeric_or("DM", 0.0L) + dmx_step_value(model, sat_days);
        cache.tdis1_seconds =
            compute_dispersion_delay(dm_total, sw.observing_frequency_hz);

        // Tropospheric delay (tropo.C; 0 for the geocentre COE).
        if (model.config().troposphere) {
            const TroposphereInput tropo_input{ site.name,
                                                site.code,
                                                site.latitude_grs80,
                                                site.height_grs80,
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
        const long_double shapiro_delay =
            static_cast<long_double>(cache.shapiro_sun_seconds)
            + static_cast<long_double>(cache.shapiro_planets_seconds);
        const long_double delay_sum =
            cache.tt_tb_correction_seconds
            - static_cast<long_double>(cache.troposphere_seconds)
            + static_cast<long_double>(cache.roemer_seconds) - shapiro_delay
            - static_cast<long_double>(cache.tdis1_seconds)
            - static_cast<long_double>(cache.tdis2_seconds);
        cache.barycentric_arrival_time =
            input.site_arrival_time + Seconds(tt_total) + Seconds(delay_sum);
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
                      std::vector<ToaCache>& caches,
                      long long traced_index)
{
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < caches.size(); ++i) {
        // TEMPO2 formResiduals.C uses bbat = bat - shklovskii/86400
        // (stage_shklovskii has applied the secularMotion term).
        caches[i].model_phase_cycles =
            model.phase_at_bat(caches[i].barycentric_arrival_time,
                               caches[i].jump_matches);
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

// --- stage: residual formation
// -------------------------------------------------

void stage_residual_formation(const TimingModel& model,
                              const Ephemeris* ephemeris,
                              const TimeEphemeris* time_ephemeris,
                              const FbTimeEphemeris* fb_ephemeris,
                              const PulsarSkyState& sky_state,
                              long_double parallax_mas,
                              const std::vector<ToaInput>& toas,
                              std::vector<ToaCache>& caches,
                              long long traced_index)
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
            tzr_phase = model.phase_at_bat(MJD(tzrmjd->value));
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
            ToaCache tzr_cache;
            // The TZR synthetic observation runs the SAME stages as a real
            // one — clock corrections first (TEMPO2's TZR obs participates
            // in clock_corrections exactly like a real TOA).
            const Observatory& tzr_obs = lookup_observatory(tzr_site);
            const std::string target_clock = model.config().clk.empty()
                                                 ? std::string(kDefaultClockTarget)
                                                 : model.config().clk;
            const ClockCorrectionResult tzr_corr =
                compute_clock_corrections(tzr_obs.clock_name,
                                          target_clock,
                                          tzr_input.site_arrival_time);
            tzr_cache.clock_correction_seconds = tzr_corr.total_seconds;

            std::vector<ToaInput> tzr_toas(1, tzr_input);
            std::vector<ToaCache> tzr_caches(1);
            tzr_caches[0].clock_correction_seconds = tzr_corr.total_seconds;
            stage_solar_system(model,
                               *ephemeris,
                               *te,
                               fb_ephemeris,
                               sky_state,
                               parallax_mas,
                               tzr_toas,
                               tzr_caches,
                               -1);
            tzr_phase = model.phase_at_bat(tzr_caches[0].barycentric_arrival_time);
        }
    }

    // Exact TEMPO2 algorithm (phas1 -> fold -> TZR shift without refold).
    form_residuals_cycles(policy, tzr_phase, model, toas, caches);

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
    PHAMETRON_LOG_DEBUG("pipeline",
                        "residual_formation completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

} // namespace

std::vector<ToaCache> compute_residuals(const TimingModel& model,
                                        const std::vector<ToaInput>& toas,
                                        const Ephemeris* ephemeris,
                                        long long traced_index,
                                        std::vector<StageTiming>* timings)
{
    if (toas.empty()) {
        PHAMETRON_THROW(InvalidState, "no TOAs to process");
    }

    std::vector<ToaCache> caches(toas.size());
    // TEMPO2 formBats: barycentric TOAs carry their own observing frequency
    // as freqSSB (the solar-system stage only fills it for chain sites, and
    // is skipped entirely for '@'-only sequences).
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (is_barycentric_site(toas[i].observatory_id)) {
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
            if (!is_barycentric_site(input.observatory_id)) {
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
    timed("spin_phase", [&]() { stage_spin_phase(model, caches, traced_index); });
    timed("residual_formation", [&]() {
        stage_residual_formation(model,
                                 ephem,
                                 time_ephemeris_ptr,
                                 fb_ephemeris_ptr,
                                 sky_state,
                                 parallax,
                                 toas,
                                 caches,
                                 traced_index);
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
