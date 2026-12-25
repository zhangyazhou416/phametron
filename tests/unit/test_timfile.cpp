// .tim reader tests: FORMAT 1/2, deletion, flags, directives, errors.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/io/timfile.hpp"

#include <cstdio>
#include <fstream>
#include <string>

namespace {

std::string write_temp_tim(const std::string& content, const char* tag)
{
    std::string path = std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag + ".tim";
    std::ofstream out(path);
    out << content;
    out.close();
    return path;
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("format 1 fixture (archive-first, 5 columns)");

    const TimFile tim = read_tim_file(std::string(PHAMETRON_TEST_DATA) + "/simple.tim");
    CHECK(tim.toas.size() == 3);
    CHECK(tim.header.mode == 0); // no MODE directive: TEMPO2 default fitMode 0
    CHECK(tim.header.format == 1);

    const ToaInput& first = tim.toas[0];
    CHECK(first.source_archive == "arch0");
    CHECK(first.observing_frequency_mhz == 1400.0);
    CHECK(first.site_arrival_time.days == 55264.371234567891L);
    CHECK(first.toa_uncertainty_us == 13.48);
    CHECK(first.observatory_id == "@");
    CHECK(!first.is_deleted);

    // '!' prefix marks a deleted TOA; it is still parsed, flagged, kept.
    CHECK(tim.toas[2].is_deleted);

    testkit::section("format 2 with flags (site-first)");

    const std::string path2 = write_temp_tim(
        "FORMAT 2\n"
        "PKS 1400.000 55264.371234567891 13.48 -f 1400 -fe L-wide -be HOB+H\n"
        "PKS 1400.000 55266.427386503121 12.11 D\n",
        "fmt2");
    const TimFile tim2 = read_tim_file(path2);
    CHECK(tim2.header.format == 2);
    CHECK(tim2.toas.size() == 2);
    CHECK(tim2.toas[0].observatory_id == "PKS");
    CHECK(tim2.toas[0].toa_uncertainty_us == 13.48);
    CHECK(tim2.toas[0].flags.size() == 3);
    CHECK(tim2.toas[0].flags[0].name == "f" && tim2.toas[0].flags[0].value == "1400");
    CHECK(tim2.toas[0].flags[2].name == "be" && tim2.toas[0].flags[2].value == "HOB+H");
    CHECK(tim2.toas[1].is_deleted);
    CHECK(tim2.toas[1].flags.empty());
    std::remove(path2.c_str());

    testkit::section("format 1 trailing flags");

    const std::string path3 =
        write_temp_tim("FORMAT 1\n"
                       "a.rf 1400.000 55264.371234567891 13.48 @ -f 1400 -fe L-wide\n",
                       "fmt1flags");
    const TimFile tim3 = read_tim_file(path3);
    CHECK(tim3.toas.size() == 1);
    CHECK(tim3.toas[0].flags.size() == 2);
    CHECK(tim3.toas[0].flags[1].name == "fe" && tim3.toas[0].flags[1].value == "L-wide");
    std::remove(path3.c_str());

    testkit::section("negative numeric flag values are values, not flags");
    {
        // TEMPO2 readTimfile.C treats '-' as a flag start only when the next
        // character is not a digit; -tely -2000000 keeps its negative value.
        const std::string path4 =
            write_temp_tim("FORMAT 1\n"
                           "a.rf 1400.000 55264.371234567891 13.48 STL "
                           "-telx 1000000 -tely -2000000 -telz 500000\n",
                           "fmt1negflags");
        const TimFile tim4 = read_tim_file(path4);
        CHECK(tim4.toas.size() == 1);
        CHECK(tim4.toas[0].flags.size() == 3);
        CHECK(tim4.toas[0].flags[0].name == "telx"
              && tim4.toas[0].flags[0].value == "1000000");
        CHECK(tim4.toas[0].flags[1].name == "tely"
              && tim4.toas[0].flags[1].value == "-2000000");
        CHECK(tim4.toas[0].flags[2].name == "telz"
              && tim4.toas[0].flags[2].value == "500000");
        std::remove(path4.c_str());
    }

    testkit::section("error paths");

    // Unknown directive is a warning, not an error; unimplemented ones throw.
    const std::string bad_directive =
        write_temp_tim("MODE 1\nJUMP 1.0\n1400.0 55264.0 1.0 @\n", "jump");
    bool threw = false;
    try {
        read_tim_file(bad_directive);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::NotImplemented;
    }
    CHECK(threw);
    std::remove(bad_directive.c_str());

    // TEMPO2 comment prefixes ('C', '#') are skipped silently.
    const std::string commented =
        write_temp_tim("# header\nC comment line\narch.rf 1400.0 55264.0 1.0 @\n",
                       "comment");
    const TimFile tim_c = read_tim_file(commented);
    CHECK(tim_c.toas.size() == 1);
    std::remove(commented.c_str());

    // Calendar-format SAT (yyyymmdd.hh) is rejected with a clear message for now.
    const std::string calendar = write_temp_tim("1400.0 20251222.100000 1.0 @\n", "cal");
    threw = false;
    try {
        read_tim_file(calendar);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::TimFileError;
    }
    CHECK(threw);
    std::remove(calendar.c_str());

    return testkit::report("timfile");
}
