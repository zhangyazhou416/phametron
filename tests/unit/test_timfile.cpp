// .tim reader tests: FORMAT 1/2, deletion, flags, directives, errors.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/io/timfile.hpp"

#include <cmath>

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

    // Unknown directives are ignored with a warning; calendar SATs in free
    // format are still rejected with a clear message.
    {
        const std::string bad_directive = write_temp_tim("FORMAT 1\nUNKNOWN_THING 1.0\n"
                                                         "arch.rf 1400.0 55264.0 1.0 @\n",
                                                         "unknown_dir");
        const TimFile tim_u = read_tim_file(bad_directive);
        CHECK(tim_u.toas.size() == 1);
        std::remove(bad_directive.c_str());
    }

    // TEMPO2 comment prefixes ('C', '#') are skipped silently.
    const std::string commented = write_temp_tim("FORMAT 1\n# header\nC comment line\n"
                                                 "arch.rf 1400.0 55264.0 1.0 @\n",
                                                 "comment");
    const TimFile tim_c = read_tim_file(commented);
    CHECK(tim_c.toas.size() == 1);
    std::remove(commented.c_str());

    // Calendar-format SAT (yyyymmdd.hh) is rejected in free format.
    const std::string calendar =
        write_temp_tim("FORMAT 1\narch.rf 1400.0 20251222.100000 1.0 @\n", "cal");
    bool threw = false;
    try {
        read_tim_file(calendar);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::TimFileError;
    }
    CHECK(threw);
    std::remove(calendar.c_str());

    testkit::section("free-format directives: EFAC/EQUAD/TIME/INFO/SKIP/FMAX/END");
    {
        const std::string path =
            write_temp_tim("FORMAT 1\n"
                           "EFAC 1.1\n"
                           "EQUAD 2.0\n"
                           "TIME 0.5\n"
                           "INFO 7\n"
                           "a.rf 1400.0 55264.700 10.0 @\n"
                           "EFAC 1.0\n"
                           "EQUAD 0.0\n"
                           "SIGMA 5.0\n"
                           "b.rf 2000.0 55265.000 10.0 @ -addsat 1.25\n"
                           "SKIP\n"
                           "c.rf 1400.0 55266.000 10.0 @\n"
                           "NOSKIP\n"
                           "FMAX 2100\n"
                           "d.rf 3000.0 55267.000 10.0 @\n"
                           "e.rf 1400.0 55268.000 10.0 @\n"
                           "END\n"
                           "f.rf 1400.0 55269.000 10.0 @\n",
                           "directives");
        const TimFile tim = read_tim_file(path);
        // c (SKIP) and d (FMAX) are dropped; END stops before f.
        CHECK(tim.toas.size() == 3);
        CHECK(tim.toas[0].source_archive == "a.rf");
        CHECK(tim.toas[0].parse_efac == 1.1);
        CHECK(tim.toas[0].parse_equad == 2.0);
        CHECK(tim.toas[0].flags.size() == 1);
        CHECK(tim.toas[0].flags[0].name == "i" && tim.toas[0].flags[0].value == "7");
        // EQUAD 2.0 -> err sqrt(10^2+2^2)=10.198, EFAC 1.1 -> 11.2178
        CHECK(std::fabs(tim.toas[0].toa_uncertainty_us - std::sqrt(104.0) * 1.1) < 1e-12);
        CHECK(tim.toas[1].parse_efac == 1.0);
        CHECK(tim.toas[1].parse_equad == 0.0);
        CHECK(tim.toas[1].toa_uncertainty_us == 5.0);
        // TIME 0.5 s applied to a and b? a parsed after TIME -> +0.5s; b too.
        CHECK(std::fabs(static_cast<double>(tim.toas[0].site_arrival_time.days)
                        - (55264.700 + 0.5 / 86400.0))
              < 1e-9);
        // -addsat 1.25 s on b (plus TIME 0.5 s)
        CHECK(std::fabs(static_cast<double>(tim.toas[1].site_arrival_time.days)
                        - (55265.000 + 1.75 / 86400.0))
              < 1e-9);
        CHECK(tim.toas[1].flags.size() == 2);
        CHECK(tim.toas[1].flags[0].name == "addsat"
              && tim.toas[1].flags[0].value == "1.25");
        CHECK(tim.toas[2].source_archive == "e.rf");
        std::remove(path.c_str());
    }

    testkit::section("tim PHASE / JUMP directives and INCLUDE recursion");
    {
        const std::string phase_path = write_temp_tim("FORMAT 1\n"
                                                      "a.rf 1400.0 55264.0 10.0 @\n"
                                                      "PHASE -2\n"
                                                      "JUMP\n"
                                                      "b.rf 1400.0 55265.0 10.0 @\n",
                                                      "phasejump");
        const TimFile tim = read_tim_file(phase_path);
        CHECK(tim.toas.size() == 2);
        CHECK(tim.header.phase_jumps.size() == 1);
        CHECK(tim.header.phase_jumps[0].dir == -2);
        CHECK(tim.header.phase_jumps[0].anchor_index == 0);
        CHECK(tim.toas[0].tim_jump_index == 0);
        CHECK(tim.toas[1].tim_jump_index == 1);
        std::remove(phase_path.c_str());

        const std::string inner =
            write_temp_tim("FORMAT 1\nEFAC 1.0\nc.rf 1400.0 55266.0 10.0 @\n",
                           "inc_inner");
        const std::string main_tim =
            write_temp_tim("FORMAT 1\nEFAC 1.5\na.rf 1400.0 55264.0 10.0 @\n"
                           "INCLUDE "
                               + inner
                               + "\n"
                                 "b.rf 1400.0 55265.0 10.0 @\n",
                           "inc_main");
        const TimFile tim_inc = read_tim_file(main_tim);
        CHECK(tim_inc.toas.size() == 3);
        CHECK(tim_inc.toas[0].source_archive == "a.rf");
        CHECK(tim_inc.toas[1].source_archive == "c.rf");
        CHECK(tim_inc.toas[2].source_archive == "b.rf");
        // Included file state resets (EFAC 1.0); parent retains EFAC 1.5.
        CHECK(tim_inc.toas[0].parse_efac == 1.5);
        CHECK(tim_inc.toas[1].parse_efac == 1.0);
        CHECK(tim_inc.toas[2].parse_efac == 1.5);
        std::remove(inner.c_str());
        std::remove(main_tim.c_str());
    }

    testkit::section("legacy fixed-column formats and .tpo HEAD/TOAS");
    {
        const std::string dir = std::string(PHAMETRON_TEST_DATA) + "/golden/g6_tim/";
        const TimFile parkes = read_tim_file(dir + "parkes.tim");
        const TimFile princeton = read_tim_file(dir + "princeton.tim");
        const TimFile itoa = read_tim_file(dir + "itoa.tim");
        const TimFile tpo = read_tim_file(dir + "tpo.tim");
        CHECK(parkes.toas.size() == 4);
        CHECK(princeton.toas.size() == 4);
        CHECK(itoa.toas.size() == 4);
        CHECK(tpo.toas.size() == 4);
        CHECK(parkes.toas[0].source_archive.rfind("pk0.rf", 0) == 0);
        CHECK(parkes.toas[0].observatory_id == "@");
        CHECK(princeton.toas[0].source_archive == "NOT SET");
        CHECK(!princeton.toas[1].flags.empty()
              && princeton.toas[1].flags[0].name == "dmo");
        CHECK(itoa.toas[0].source_archive == "NOT SET");
        CHECK(std::fabs(static_cast<double>(parkes.toas[0].site_arrival_time.days)
                        - 57753.95)
              < 1e-12);
        CHECK(
            std::fabs(static_cast<double>(itoa.toas[2].site_arrival_time.days) - 57754.5)
            < 1e-12);
        CHECK(std::fabs(static_cast<double>(tpo.toas[3].site_arrival_time.days) - 57756.1)
              < 1e-12);
    }

    testkit::section("JBO binary BAT file reader");
    {
        const TimFile jbo = read_jbo_tim_file(std::string(PHAMETRON_TEST_DATA)
                                              + "/golden/g6_tim/jbo.tim");
        CHECK(jbo.toas.size() == 4);
        CHECK(jbo.toas[0].barycentric_input);
        CHECK(std::fabs(static_cast<double>(jbo.toas[0].site_arrival_time.days)
                        - (57754.0 + 3600.0 / 86400.0))
              < 1e-12);
        CHECK(jbo.toas[0].observing_frequency_mhz == 1400.0);
    }

    return testkit::report("timfile");
}
