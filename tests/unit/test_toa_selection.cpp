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
