// Smoke tests for the ported Phasotron logging system.
//
// This intentionally avoids Catch2 for now; the logging layer is the first
// thing to land and must be buildable/testable before the rest of the tree.
// When Catch2 is vendored, these checks move into a TEST_CASE.

#include "check.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"

#include <string>

int main()
{
    using phametron::Error;
    using phametron::ErrorCode;
    using phametron::log::Level;

    testkit::section("level parsing");

    // Level parsing is case-insensitive and tolerates surrounding whitespace.
    CHECK(phametron::log::parse_level("WARN") == Level::Warn);
    CHECK(phametron::log::parse_level(" warning ") == Level::Warn);
    CHECK(phametron::log::parse_level("err") == Level::Error);
    CHECK(phametron::log::parse_level("fatal") == Level::Critical);
    CHECK(!phametron::log::parse_level("bogus").has_value());

    CHECK(phametron::log::to_string(Level::Trace) == "trace");
    CHECK(phametron::log::to_string(Level::Critical) == "critical");

    testkit::section("module levels");

    // Default library level is Warn; module overrides win.
    phametron::log::Config config;
    config.default_level = Level::Warn;
    config.color = false;
    phametron::log::init(config);
    CHECK(phametron::log::should_log("core", Level::Warn));
    CHECK(phametron::log::should_log("core", Level::Error));
    CHECK(!phametron::log::should_log("core", Level::Info));

    phametron::log::set_module_level("core", Level::Debug);
    CHECK(phametron::log::should_log("core", Level::Debug));
    CHECK(!phametron::log::should_log("core", Level::Trace));

    // Multi-module spec: "module:level,level" forms.
    phametron::log::configure_levels("core:off, io.parfile:info");
    CHECK(!phametron::log::should_log("core", Level::Error));
    CHECK(phametron::log::should_log("io.parfile", Level::Info));

    testkit::section("-noWarnings warning suppression");
    {
        phametron::log::init(config);
        CHECK(!phametron::log::warnings_suppressed());
        CHECK(phametron::log::should_log("core", Level::Warn));
        phametron::log::set_warnings_suppressed(true);
        CHECK(phametron::log::warnings_suppressed());
        CHECK(!phametron::log::should_log("core", Level::Warn));
        CHECK(phametron::log::should_log("core", Level::Error));
        phametron::log::set_warnings_suppressed(false);
        CHECK(phametron::log::should_log("core", Level::Warn));
    }

    testkit::section("error primitive");

    // Malformed spec throws the unified Error type.
    phametron::log::init(config);
    bool threw = false;
    try {
        phametron::log::configure_levels("core:nonsense");
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::InvalidArgument;
    }
    CHECK(threw);

    testkit::section("throw macro logs once and carries the code");

    // PHAMETRON_THROW: catch it and verify the code + message location tag.
    auto throwing = []() {
        PHAMETRON_THROW(ParFileError, "synthetic failure at value {}", 42);
    };
    threw = false;
    try {
        throwing();
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::ParFileError && error.what() != nullptr
                && std::string(error.what()).find("synthetic failure at value 42")
                       != std::string::npos;
    }
    CHECK(threw);

    return testkit::report("log_smoke");
}
