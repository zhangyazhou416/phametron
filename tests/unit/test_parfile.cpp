// .par reader tests: registry-driven parsing, fit flags, config keywords,
// unknown-parameter retention, error paths with file:line.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/io/parfile.hpp"

#include <cstdio>
#include <fstream>
#include <string>

namespace {

/// Write a throwaway .par with the given content; returns the path.
std::string write_temp_par(const std::string& content, const char* tag)
{
    std::string path = std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag + ".par";
    std::ofstream out(path);
    out << content;
    out.close();
    return path;
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("registry-driven parse: fixture file");

    const TimingModel model =
        read_par_file(std::string(PHAMETRON_TEST_DATA) + "/simple.par");

    // F0 parsed with fit flag on, F1 likewise.
    const ParameterValue* f0 = model.find_parameter("F0");
    const ParameterValue* f1 = model.find_parameter("F1");
    CHECK(f0 != nullptr && f0->is_set && f0->is_fitted);
    CHECK(f0->value == 205.93089372975930L);
    CHECK(f0->prefit_value == f0->value);
    CHECK(f1 != nullptr && f1->is_set && f1->is_fitted);

    // Config keywords landed in PulsarParConfig.
    CHECK(model.config().pulsar_name == "J0000+0000");
    CHECK(model.config().reference_policy == ReferencePolicy::Tzr);

    // RAJ/DECJ with fit flag 0: stored but not fitted.
    const ParameterValue* raj = model.find_parameter("RAJ");
    CHECK(raj != nullptr);
    if (raj != nullptr) {
        CHECK(raj->is_set && !raj->is_fitted);
        CHECK(raj->text == "00:00:00.0000");
    }

    testkit::section("unknown parameter retention");

    const std::string path =
        write_temp_par("F0 100.0 1\nTOTALLY_UNKNOWN 42 0\n", "unknown");
    const TimingModel unknown_model = read_par_file(path);
    CHECK(unknown_model.find_parameter("F0") != nullptr);
    CHECK(unknown_model.unknown_lines().size() == 1);
    CHECK(unknown_model.unknown_lines()[0].find("TOTALLY_UNKNOWN") != std::string::npos);

    // --strict-par: the same unknown keyword is a hard parse error with
    // file:line context instead of warning + verbatim retention.
    bool strict_threw = false;
    try {
        read_par_file(path, true);
    } catch (const Error& error) {
        const std::string message = error.what();
        strict_threw = error.code() == ErrorCode::ParFileError
                       && message.find("TOTALLY_UNKNOWN") != std::string::npos
                       && message.find("tmp_unknown.par:2") != std::string::npos;
    }
    CHECK(strict_threw);

    testkit::section("error paths carry file:line");

    const std::string bad_path = write_temp_par("F0 not_a_number 1\n", "bad");
    bool threw = false;
    try {
        read_par_file(bad_path);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::ParFileError
                && std::string(error.what()).find("tmp_bad.par:1") != std::string::npos;
    }
    CHECK(threw);

    const std::string bad_units = write_temp_par("UNITS NOPE\n", "units");
    threw = false;
    try {
        read_par_file(bad_units);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::ParFileError;
    }
    CHECK(threw);

    testkit::section("round trip");

    const std::string out_path = std::string(PHAMETRON_TEST_DATA) + "/tmp_roundtrip.par";
    write_par_file(model, out_path);
    const TimingModel reread = read_par_file(out_path);
    CHECK(reread.find_parameter("F0") != nullptr);
    CHECK(reread.find_parameter("F0")->value == 205.93089372975930L);
    CHECK(reread.config().reference_policy == ReferencePolicy::Tzr);

    std::remove(out_path.c_str());
    std::remove(path.c_str());
    std::remove(bad_path.c_str());
    std::remove(bad_units.c_str());

    return testkit::report("parfile");
}
