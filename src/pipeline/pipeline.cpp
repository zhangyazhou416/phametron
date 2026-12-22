// M1 residual pipeline: barycentric_time -> spin_phase -> residual_formation.
// Stage functions are free functions here; the PipelineStage interface with
// requires_fields() validation lands with the M2 delay chain (the first stage
// set big enough to need dependency checks).

#include "phametron/pipeline/pipeline.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/model/spindown.hpp"

#include <chrono>
#include <cstdio>

namespace phametron {

namespace {

using Clock = std::chrono::steady_clock;

/// Milliseconds elapsed since `start` (stage timing, TEMPO2 logtchk analogue).
double elapsed_ms_since(const Clock::time_point& start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

/// Barycentric arrival time. M1: only '@'/'bat' (barycentric TOAs supplied by
/// the observer) — the full clock+ephemeris+Roemer chain is milestone M2.
void stage_barycentric_time(const TimingModel&           model,
                            const std::vector<ToaInput>& toas,
                            std::vector<ToaCache>&       caches,
                            long long                    traced_index) {
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < toas.size(); ++i) {
        const std::string& site = toas[i].observatory_id;
        const std::string  upper_site = normalize_param_name(site);
        if (upper_site != "@" && upper_site != "BAT") {
            PHAMETRON_THROW(NotImplemented,
                            "TOA {} has observatory '{}' — the astrometric chain "
                            "(clock corrections, ephemeris, Roemer delay) lands in M2; "
                            "M1 processes barycentric ('@') TOAs only",
                            i, site);
        }
        caches[i].barycentric_arrival_time = toas[i].site_arrival_time;
        caches[i].barycentric_time_ready   = true;
        if (static_cast<long long>(i) == traced_index) {
            trace_add(caches[i], "barycentric_time",
                      "BAT = SAT as supplied (barycentric '@' TOA)");
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline", "barycentric_time completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

void stage_spin_phase(const TimingModel&     model,
                      const std::vector<ToaInput>& toas,
                      std::vector<ToaCache>& caches,
                      long long              traced_index) {
    const Clock::time_point start = Clock::now();

    for (std::size_t i = 0; i < toas.size(); ++i) {
        TimingContext ctx{model, toas[i], caches[i], i};
        caches[i].model_phase_cycles = model.phase_at(caches[i].barycentric_arrival_time,
                                                      toas[i].observatory_id,
                                                      toas[i].observing_frequency_mhz);
        if (static_cast<long long>(i) == traced_index) {
            const ParameterValue* pepoch = model.find_parameter("PEPOCH");
            const Seconds delta_t =
                (caches[i].barycentric_arrival_time - Mjd(pepoch->value));
            char buffer[64];
            std::snprintf(buffer, sizeof(buffer), "%.15Lg s", delta_t.value);
            trace_add(caches[i], "spin_phase",
                      std::string("phase = ") +
                      std::to_string(static_cast<double>(caches[i].model_phase_cycles)) +
                      " cycles  (dt = " + buffer + " since PEPOCH)");
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline", "spin_phase completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

void stage_residual_formation(const TimingModel&           model,
                              const std::vector<ToaInput>& toas,
                              std::vector<ToaCache>&       caches,
                              long long                    traced_index) {
    const Clock::time_point start = Clock::now();

    const ReferencePolicy policy = model.config().reference_policy;
    const long_double reference_phase =
        reference_phase_cycles(model, policy, toas, caches);

    const long_double f0 = model.numeric_or("F0", 0.0L);
    if (f0 == 0.0L) {
        PHAMETRON_THROW(ParFileError, "F0 must be set to convert phase to time residuals");
    }

    for (std::size_t i = 0; i < toas.size(); ++i) {
        // TEMPO2 convention: (phase - reference) folded to the nearest cycle,
        // then residual_seconds = residual_cycles / F0 (formResiduals.C).
        caches[i].residual_cycles =
            fold_phase_cycles(caches[i].model_phase_cycles - reference_phase);
        caches[i].residual = Seconds(caches[i].residual_cycles / f0);

        if (static_cast<long long>(i) == traced_index) {
            trace_add(caches[i], "residual_formation",
                      policy == ReferencePolicy::Tzr
                          ? "residual = (phase - phase@TZRMJD) folded, /F0"
                          : "residual = (phase - frac(phase@first TOA)) folded, /F0");
        }
    }
    PHAMETRON_LOG_DEBUG("pipeline", "residual_formation completed ({:.2f} ms)",
                        elapsed_ms_since(start));
}

} // namespace

std::vector<ToaCache> compute_residuals(const TimingModel&           model,
                                        const std::vector<ToaInput>& toas,
                                        long long                    traced_index) {
    if (toas.empty()) {
        PHAMETRON_THROW(InvalidState, "no TOAs to process");
    }

    std::vector<ToaCache> caches(toas.size());
    if (traced_index >= 0 &&
        static_cast<std::size_t>(traced_index) < toas.size()) {
        // Reserve trace space only on the traced TOA; the others stay empty.
        caches[static_cast<std::size_t>(traced_index)].trace.reserve(16);
    }

    stage_barycentric_time(model, toas, caches, traced_index);
    stage_spin_phase(model, toas, caches, traced_index);
    stage_residual_formation(model, toas, caches, traced_index);

    return caches;
}

std::string format_trace(std::size_t observation_index, const ToaInput& input, const ToaCache& cache) {
    std::string report;
    report += "TOA #" + std::to_string(observation_index) +
              "  site=" + input.observatory_id +
              "  sat=" + format_mjd(input.site_arrival_time, 15) +
              "  freq=" + std::to_string(input.observing_frequency_mhz) + " MHz" +
              "  err=" + std::to_string(input.toa_uncertainty_us) + " us\n";
    for (const ToaCache::TraceEntry& entry : cache.trace) {
        report += "  " + entry.stage + std::string(28 - std::min<std::size_t>(28, entry.stage.size()), ' ') +
                  " " + entry.label + "\n";
    }
    const int buffer_size = 96;
    char      buffer[buffer_size];
    std::snprintf(buffer, sizeof(buffer),
                  "residual = %.15Lg s (%.12Lg cycles)", cache.residual.value,
                  cache.residual_cycles);
    report += "  => " + std::string(buffer) + "\n";
    return report;
}

} // namespace phametron
