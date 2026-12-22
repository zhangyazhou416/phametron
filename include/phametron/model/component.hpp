#pragma once

// Phase and delay component interfaces — the PINT-style decomposition of a
// timing model (docs/DESIGN.md §8.1).
//
// A timing model is a *composition* of components:
//   - DelayComponent   computes a time delay (Roemer, dispersion, binary, ...);
//     delays compose into the barycentric arrival time.
//   - PhaseComponent   computes accumulated phase in cycles (spin down, ...);
//     phases compose into the model pulse number.
//
// M1 ships the first PhaseComponent (SpindownComponent). M2 adds the delay
// chain (astrometry/ephemeris/observatory). Components never see each other's
// internals: they read the model's parameters and the context they are given.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/toa.hpp"

#include <string_view>

namespace phametron {

class TimingModel; // forward

/// Everything a component needs to evaluate one observation.
/// This struct replaces TEMPO2's bare-index signatures
/// (psr, ipos, x, i, k...) — every member has a name and a meaning.
struct TimingContext {
    const TimingModel& model;         ///< the full model (parameters + config)
    const ToaInput&    input;         ///< observer data of the current TOA
    ToaCache&          cache;         ///< derived data so far for this TOA
    std::size_t        observation_index; ///< position in the TOA sequence
};

/// A component contributing accumulated phase (cycles) at an observation time.
class PhaseComponent {
public:
    virtual ~PhaseComponent() = default;

    /// Component name for logs, trace output and documentation.
    virtual std::string_view name() const = 0;

    /// Accumulated phase in cycles at the current observation.
    /// Convention (TEMPO2-compatible): phase = sum_k F_k * dt^(k+1) / (k+1)!
    /// where dt = (BAT - PEPOCH) in seconds; phase is zero at PEPOCH.
    virtual long_double phase(const TimingContext& ctx) const = 0;
};

/// A component contributing a time delay (seconds) at an observation time.
/// Placeholder until M2; the interface is fixed now so the pipeline shape
/// does not change when the astrometric chain lands.
class DelayComponent {
public:
    virtual ~DelayComponent() = default;

    virtual std::string_view name() const = 0;

    /// Delay in seconds (positive = arrival time is delayed).
    virtual Seconds delay(const TimingContext& ctx) const = 0;
};

} // namespace phametron
