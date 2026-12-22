// ParameterRegistry tests: alias lookup, case normalization, registration order.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/model/parameter.hpp"

int main() {
    using namespace phametron;

    testkit::section("global registry: known parameters");

    // The global registry is assembled from the component files; the M1 set
    // must contain at least the spin parameters and the reference phase set.
    CHECK(parameter_registry().lookup("F0") != nullptr);
    CHECK(parameter_registry().lookup("f0") != nullptr);       // case-insensitive
    CHECK(parameter_registry().lookup("  f12 ") != nullptr);   // trimmed
    CHECK(parameter_registry().lookup("PEPOCH") != nullptr);
    CHECK(parameter_registry().lookup("TZRMJD") != nullptr);
    CHECK(parameter_registry().lookup("TZRFRQ") != nullptr);
    CHECK(parameter_registry().lookup("TZRSITE") != nullptr);
    CHECK(parameter_registry().lookup("REFPHS") != nullptr);
    CHECK(parameter_registry().lookup("DM") != nullptr);
    CHECK(parameter_registry().lookup("RAJ") != nullptr);
    CHECK(parameter_registry().lookup("EPHEM") != nullptr);
    CHECK(parameter_registry().lookup("PSRJ") != nullptr);

    testkit::section("unknown parameters");

    CHECK(parameter_registry().lookup("NO_SUCH_PARAM") == nullptr);
    CHECK(parameter_registry().lookup("XYZZY") == nullptr);

    testkit::section("local registry: aliases and ordering");

    ParameterRegistry local;
    ParameterDescriptor primary;
    primary.name    = "F0";
    primary.aliases = {"FREQ"};
    primary.units   = "Hz";
    primary.kind    = ParamKind::Numeric;
    local.add(primary);

    CHECK(local.lookup("f0") != nullptr);
    CHECK(local.lookup("freq") != nullptr);
    CHECK(local.lookup("f1") == nullptr);

    // Registration order is stable for documentation generation.
    ParameterDescriptor second;
    second.name = "PEPOCH";
    second.kind = ParamKind::Numeric;
    local.add(second);
    CHECK(local.all().size() == 2);
    CHECK(local.all()[0].name == "F0");
    CHECK(local.all()[1].name == "PEPOCH");

    testkit::section("strict numeric parsing");

    CHECK(parse_number_strict("205.93089", "t") == 205.93089L);
    CHECK(parse_number_strict("-4.8737e-16", "t") == -4.8737e-16L);
    bool threw = false;
    try {
        parse_number_strict("12.5abc", "t");
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::InvalidArgument;
    }
    CHECK(threw);

    return testkit::report("parameter_registry");
}
