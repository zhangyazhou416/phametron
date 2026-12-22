// Time type tests: strong typing, exact day/second bridging, parse/format.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/core/time.hpp"

int main() {
    using phametron::JulianYears;
    using phametron::MJD;
    using phametron::Seconds;

    testkit::section("strong typing");

    // MJD and Seconds are distinct types: the next line would not compile
    // if uncommented — that is the whole point.
    // Seconds oops = MJD(55264.0);

    const MJD  pepoch(55264.0L);
    const MJD  bat(55265.0L);
    const Seconds one_day = bat - pepoch;
    CHECK(one_day.value == 86400.0L);

    // Round trip: point + duration = point, exactly.
    const MJD later = pepoch + Seconds(86400.0L);
    CHECK(later.days == bat.days);

    testkit::section("parse");

    bool threw = false;
    try {
        phametron::parse_mjd("55264.371abc", "test");
    } catch (const phametron::Error& error) {
        threw = error.code() == phametron::ErrorCode::InvalidArgument;
    }
    CHECK(threw);

    const phametron::MJD parsed = phametron::parse_mjd("55264.37123456789", "test");
    CHECK(parsed.days > 55264.3712345678L && parsed.days < 55264.3712345679L);

    testkit::section("format");

    // Default precision (17 significant digits) round-trips long doubles exactly.
    const std::string formatted = phametron::format_mjd(parsed);
    CHECK(formatted.size() > 10);
    const phametron::MJD reparsed = phametron::parse_mjd(formatted, "round trip");
    CHECK(reparsed.days == parsed.days);

    return testkit::report("time_model");
}
