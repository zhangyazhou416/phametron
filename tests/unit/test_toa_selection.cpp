// TOA selection rule tests: -filter, -pass, -del, -select and -modify
// flag matching semantics.

#include "check.hpp"

#include "phametron/model/toa.hpp"
#include "phametron/model/toa_selection.hpp"

#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace {

using namespace phametron;

ToaInput make_toa(double sat, double freq, double err, std::vector<ToaFlag> flags = {})
{
    ToaInput toa;
    toa.site_arrival_time = MJD(sat);
    toa.observing_frequency_mhz = freq;
    toa.toa_uncertainty_us = err;
    toa.observatory_id = "coe";
    toa.flags = std::move(flags);
    return toa;
}

std::vector<ToaInput> sample_toas()
{
    return {
        make_toa(55264.5, 1400, 10, { { "fe", "L-wide" }, { "be", "Parkes" } }),
        make_toa(55265.5, 1400, 20, { { "fe", "S-wide" } }),
        make_toa(55266.5, 1400, 10, { { "fe", "L-wide" } }),
        make_toa(55267.5, 700, 30, { { "fe", "S-wide" } }),
    };
}

bool deleted(const std::vector<ToaInput>& toas, std::size_t i)
{
    return toas[i].is_deleted;
}

std::string write_temp(const std::string& name, const std::string& content)
{
    std::ofstream out(name);
    out << content;
    return name;
}

} // namespace

int main()
{
    testkit::section("-filter deletes matching flags");
    {
        auto toas = sample_toas();
        apply_filter_flags(toas, { "-fe L-wide" });
        CHECK(deleted(toas, 0));
        CHECK(!deleted(toas, 1));
        CHECK(deleted(toas, 2));
        CHECK(!deleted(toas, 3));
    }

    testkit::section("-pass keeps only matching flags");
    {
        auto toas = sample_toas();
        apply_pass_flags(toas, { "-be Parkes -fe S-wide" });
        CHECK(!deleted(toas, 0));
        CHECK(!deleted(toas, 1));
        CHECK(deleted(toas, 2));
        CHECK(!deleted(toas, 3));
    }

    testkit::section("-del deletes TOAs within 0.001 days of listed SATs");
    {
        auto toas = sample_toas();
        apply_delete_file(toas, write_temp("pham_test_del.txt", "55265.5\n"));
        CHECK(!deleted(toas, 0));
        CHECK(deleted(toas, 1));
        CHECK(!deleted(toas, 2));
    }

    testkit::section("-select PASS/REJECT ranges");
    {
        auto toas = sample_toas();
        apply_select_file(toas,
                          write_temp("pham_test_sel.txt", "PASS MJD 55265 55266.6\n"));
        CHECK(deleted(toas, 0));
        CHECK(!deleted(toas, 1));
        CHECK(!deleted(toas, 2));
        CHECK(deleted(toas, 3));

        auto by_freq = sample_toas();
        apply_select_file(by_freq,
                          write_temp("pham_test_sel2.txt", "PASS FREQ 1000 1500\n"));
        CHECK(deleted(by_freq, 3));  // 700 MHz outside the range
        CHECK(!deleted(by_freq, 0)); // 1400 MHz inside -> kept

        auto by_flag = sample_toas();
        apply_select_file(by_flag, write_temp("pham_test_sel3.txt", "PASS -fe L-wide\n"));
        CHECK(!deleted(by_flag, 0));
        CHECK(deleted(by_flag, 1));
        CHECK(!deleted(by_flag, 2));
        CHECK(deleted(by_flag, 3));
    }

    testkit::section("-select PROCESS/LOGIC clauses");
    {
        auto make = []() {
            std::vector<ToaInput> toas;
            toas.push_back(make_toa(55265.0,
                                    1400,
                                    5.0,
                                    { { "fe", "L" }, { "grp", "A" }, { "num", "2" } }));
            toas.push_back(make_toa(55265.0001,
                                    1400,
                                    8.0,
                                    { { "fe", "S" }, { "grp", "A" }, { "num", "2" } }));
            toas.push_back(make_toa(55267.0,
                                    1400,
                                    6.0,
                                    { { "fe", "L" }, { "grp", "B" }, { "num", "2" } }));
            toas.push_back(make_toa(55267.0001,
                                    1400,
                                    7.0,
                                    { { "fe", "S" }, { "grp", "B" }, { "num", "2" } }));
            toas.push_back(make_toa(55269.0,
                                    1400,
                                    4.0,
                                    { { "fe", "L" }, { "grp", "C" }, { "num", "5" } }));
            toas.push_back(make_toa(55270.0,
                                    1400,
                                    9.0,
                                    { { "fe", "L" }, { "grp", "C" }, { "num", "15" } }));
            return toas;
        };
        auto alive = [](const std::vector<ToaInput>& toas) {
            std::size_t n = 0;
            for (const ToaInput& toa : toas) {
                if (!toa.is_deleted) {
                    ++n;
                }
            }
            return n;
        };
        // PROCESS SIMUL -fe L S only: keeps the four TOAs with an L/S partner.
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_simul.txt", "PROCESS SIMUL -fe L S only\n"));
            CHECK(alive(toas) == 4);
            CHECK(!deleted(toas, 0) && !deleted(toas, 1) && !deleted(toas, 2)
                  && !deleted(toas, 3));
            CHECK(deleted(toas, 4) && deleted(toas, 5));
        }
        // Mode 1 deletes the second TOA of each pair (S), mode 2 the first.
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_simul1.txt", "PROCESS SIMUL -fe L S 1\n"));
            CHECK(deleted(toas, 1) && deleted(toas, 3));
            CHECK(alive(toas) == 4);
        }
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_simul2.txt", "PROCESS SIMUL -fe L S 2\n"));
            CHECK(deleted(toas, 0) && deleted(toas, 2));
            CHECK(alive(toas) == 4);
        }
        // toaerr mode deletes the larger-error TOA of each pair.
        {
            auto toas = make();
            apply_select_file(toas,
                              write_temp("pham_test_sel_simul3.txt",
                                         "PROCESS SIMUL -fe L S toaerr 3600\n"));
            CHECK(deleted(toas, 1) && deleted(toas, 3));
            CHECK(alive(toas) == 4);
        }
        // PROCESS -flag value clause variants.
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_proc1.txt", "PROCESS -fe L reject\n"));
            CHECK(deleted(toas, 0) && deleted(toas, 2) && deleted(toas, 4)
                  && deleted(toas, 5));
            CHECK(alive(toas) == 2);
        }
        {
            auto toas = make();
            apply_select_file(toas,
                              write_temp("pham_test_sel_proc2.txt",
                                         "PROCESS -fe L freqreject 1300 1500\n"));
            CHECK(alive(toas) == 2);
        }
        {
            auto toas = make();
            apply_select_file(toas,
                              write_temp("pham_test_sel_proc3.txt",
                                         "PROCESS -fe L mjdpass 55266 55268\n"));
            CHECK(alive(toas) == 3);
            CHECK(!deleted(toas, 2));
        }
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_proc4.txt", "PROCESS -fe L errreject 5 7\n"));
            // Deletes the -fe L TOAs with error in [5, 7]: t0 (5) and t2 (6).
            CHECK(deleted(toas, 0) && deleted(toas, 2));
            CHECK(alive(toas) == 4);
        }
        // LOGIC -flag clauses.
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_logic1.txt", "LOGIC -grp EXIST REJECT\n"));
            CHECK(alive(toas) == 0);
        }
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_logic2.txt", "LOGIC -grp EXIST PASS\n"));
            CHECK(alive(toas) == 6); // every TOA carries -grp
        }
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_logic3.txt", "LOGIC -num > 10 REJECT\n"));
            CHECK(deleted(toas, 5));
            CHECK(alive(toas) == 5);
        }
        {
            auto toas = make();
            apply_select_file(
                toas,
                write_temp("pham_test_sel_logic4.txt", "LOGIC -num < 10 REJECT\n"));
            CHECK(alive(toas) == 1); // only -num 15 survives
            CHECK(!deleted(toas, 5));
        }
        std::remove("pham_test_sel_simul.txt");
        std::remove("pham_test_sel_simul1.txt");
        std::remove("pham_test_sel_simul2.txt");
        std::remove("pham_test_sel_simul3.txt");
        std::remove("pham_test_sel_proc1.txt");
        std::remove("pham_test_sel_proc2.txt");
        std::remove("pham_test_sel_proc3.txt");
        std::remove("pham_test_sel_proc4.txt");
        std::remove("pham_test_sel_logic1.txt");
        std::remove("pham_test_sel_logic2.txt");
        std::remove("pham_test_sel_logic3.txt");
        std::remove("pham_test_sel_logic4.txt");
    }

    testkit::section("-modify rewrites flag values in the MJD window");
    {
        auto toas = sample_toas();
        apply_modify_file(
            toas,
            write_temp("pham_test_mod.txt", "-fe S-wide 55265 55267 L-wide\n"));
        CHECK(toas[1].flags[0].value == "L-wide");
        CHECK(toas[3].flags[0].value == "S-wide"); // outside (55267, 55267.5)
    }

    std::remove("pham_test_del.txt");
    std::remove("pham_test_sel.txt");
    std::remove("pham_test_sel2.txt");
    std::remove("pham_test_sel3.txt");
    std::remove("pham_test_mod.txt");
    return testkit::report("toa_selection");
}
