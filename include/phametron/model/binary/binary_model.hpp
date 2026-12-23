#pragma once

// Binary orbit models — one interface in front of the TEMPO2 model family.
//
// Each implementation reproduces one TEMPO2 routine line-for-line. The
// originals mix double (BT, ELL1) and long double (DD) arithmetic; the ports
// preserve those precision choices exactly so the orbit delays match TEMPO2
// bit-for-bit (docs/DEVIATIONS.md policy).
//
// Interface (docs/DESIGN.md §8.2):
//   - BinaryModel::delay_seconds(model, bbat) returns the orbit delay (torb)
//     in seconds at the barycentric binary arrival time;
//   - the registry maps a BINARY par keyword ("BT", "ELL1", "DD", ...) to a
//     factory; unknown names throw ParFileError listing the registered names;
//   - a new model = one implementation file + one registry line.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <memory>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace phametron {

class TimingModel;

/// An orbital delay model: orbit delay in seconds for one observation.
/// (TEMPO2 calls each model with param == -1 for the delay-only evaluation.)
/// The TimingContext carries the per-TOA state that Kopeikin-family models
/// need (psrPos, earth_ssb) — models that don't use it simply ignore it.
class BinaryModel {
public:
    virtual ~BinaryModel() = default;

    /// Name as written in the .par BINARY keyword ("BT", "ELL1", "DD").
    virtual std::string_view name() const = 0;

    /// Orbit time delay (TEMPO2's `torb`) in seconds for the observation
    /// described by the context (its cache must have barycentric_time_ready).
    virtual long_double delay_seconds(const TimingContext& ctx) const = 0;

    /// Derivative of the orbit delay wrt a binary parameter (TEMPO2's
    /// param >= 0 branch of each model routine): seconds per *model unit*
    /// (the units of the model's own internal quantities — the update
    /// functions convert). Returns 0 for parameters the model does not
    /// provide derivatives for. Default: not supported.
    virtual long_double delay_derivative_seconds(const TimingContext& ctx,
                                                 const std::string& canonical_name) const;
};

/// Read-only name -> factory registry for binary models.
class BinaryModelRegistry {
public:
    using Factory = std::unique_ptr<BinaryModel> (*)();

    void add(std::string name, Factory factory);

    /// Create a model by name (case-insensitive). Throws
    /// phametron::Error(ParFileError) listing registered names when unknown.
    std::unique_ptr<BinaryModel> create(const std::string& name) const;

    /// Registered names in registration order (for error messages/docs).
    std::vector<std::string> names() const;

private:
    std::vector<std::pair<std::string, Factory>> entries_;
};

/// Global read-only registry, assembled once on first call.
const BinaryModelRegistry& binary_model_registry();

/// Parameter descriptors owned by the binary module: BINARY, PB, T0, TASC,
/// A1, ECC, OM, OMDOT, PBDOT, XPBDOT, A1DOT, GAMMA, EDOT, DR, DTH, SINI, M2,
/// EPS1, EPS2, EPS1DOT, EPS2DOT, FB0..FB19.
void register_binary_descriptors(ParameterRegistry& registry);

} // namespace phametron
