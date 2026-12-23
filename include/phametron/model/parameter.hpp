#pragma once

// Parameters: value objects + the data-driven descriptor registry.
//
// TEMPO2 stores each parameter as 8 parallel hand-malloc'd arrays (val, err,
// fitFlag, paramSet, prefit, prefitErr, label, shortlabel) indexed by a ~150-
// member enum, parsed by a 3000-line if/strcmp chain. Adding a parameter means
// touching 5-6 files. Phametron replaces that with:
//
//   - ParameterValue      — one object per parameter instance (AOS, no
//                           parallel arrays, RAII, no leaks);
//   - ParameterDescriptor — the *metadata* of a parameter kind: name, aliases,
//                           units, one-line description, literature reference,
//                           and how to apply a parsed .par line to the model;
//   - ParameterRegistry   — a read-only lookup table assembled once at startup
//                           from registrations made in the component files.
//
// Adding a parameter = write one descriptor in the owning component's file.
// docs/parameters.md is generated FROM this registry (docs/DESIGN.md §15.2),
// so the code is the single source of parameter documentation.
//
// A read-only registry is not the banned "global mutable state": it is filled
// before main() does any work and never changes afterwards.

#include "phametron/core/long_double.hpp"

#include <functional>
#include <string>
#include <vector>

namespace phametron {

class TimingModel; // forward: descriptors apply lines to the model (defined in timing_model.hpp)

/// One parsed .par line, tokenized. `extra` holds tokens beyond the fit flag
/// (used by multi-token parameters such as JUMP); unused tokens are preserved
/// verbatim so output .par files round-trip.
struct ParsedParLine {
    std::string name;              ///< as written, e.g. "F0", "RAJ"
    std::string value_text;        ///< second token, verbatim
    int         fit_flag = -1;     ///< trailing 0/1; -1 when absent
    std::vector<std::string> extra; ///< remaining tokens, verbatim
    int         line_number = 0;   ///< 1-based line in the .par file
};

/// What kind of value the parameter carries.
enum class ParamKind {
    Numeric,   ///< long-double value; TEMPO2 stores these in param[] arrays
    Text,      ///< string value (e.g. PSRJ, TZRSITE)
    Config,    ///< model configuration keyword (e.g. EPHEM, CLK, UNITS, REFSUB)
};

/// Metadata + parse behaviour of one parameter kind. One instance per
/// parameter, registered by the component that owns it.
struct ParameterDescriptor {
    std::string name;                   ///< canonical name, upper case ("F0")
    std::vector<std::string> aliases;   ///< accepted synonyms ("F" for "F0"? no —
                                        ///< listed explicitly, e.g. "RAJ"/"RA")
    std::string units;                  ///< quoted units ("Hz", "MJD", "deg")
    std::string description;            ///< one-line physical meaning (doc generation)
    std::string reference;              ///< literature origin, e.g. "Edwards et al. 2006, Eq. (35)"
    ParamKind   kind = ParamKind::Numeric;

    /// Apply a parsed line to the model. For Numeric: set value + fit flag.
    /// Must not throw except phametron::Error(ParFileError) on bad values —
    /// the caller's message already carries file:line context.
    /// std::function (not a plain function pointer) so descriptors can carry
    /// per-descriptor state such as their canonical name and unit quirks.
    std::function<void(TimingModel&, const ParsedParLine&)> apply;
};

/// Read-only registry of all known parameter kinds.
class ParameterRegistry {
public:
    /// Register a descriptor. Takes ownership of a copy. The canonical name
    /// and every alias become lookup keys (case-normalized to upper case).
    void add(ParameterDescriptor descriptor);

    /// Look up by name or alias (any case). Returns nullptr when unknown —
    /// unknown parameters are warnings + verbatim retention, not errors.
    const ParameterDescriptor* lookup(const std::string& name) const;

    /// All registered descriptors in registration order (for documentation
    /// generation and for writing output .par files in a stable order).
    const std::vector<ParameterDescriptor>& all() const { return owned_; }

private:
    std::vector<ParameterDescriptor> owned_;
    // key: upper-cased name or alias -> index into owned_
    std::vector<std::pair<std::string, std::size_t>> index_;
};

/// The global registry, assembled once on first call (thread-safe).
/// Order: core (name/config), spindown, phase reference. Later milestones add
/// astrometry, dispersion, binary models — each registers from its own file.
const ParameterRegistry& parameter_registry();

/// Normalize a parameter name for lookup: trim + upper case.
std::string normalize_param_name(const std::string& name);

/// Parse a long double strictly from text (whole token must be numeric).
/// Throws phametron::Error(InvalidArgument) with `context` in the message.
long_double parse_number_strict(const std::string& text, const std::string& context);

} // namespace phametron
