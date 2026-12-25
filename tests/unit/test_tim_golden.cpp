// .tim parser golden residuals for directives, INCLUDE, PHASE, legacy
// Parkes/Princeton/ITOA, .tpo HEAD/TOAS and JBO binary files, plus out.tim
// writer parity. All fixtures use the @ events par (no ephemeris needed).

#include "check.hpp"

#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/io/timfile_writer.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa_selection.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_tim/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_timgold_" + tag;
}

std::vector<double> read_reference_residuals(const std::string& path)
{
    std::vector<double> residuals;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double x = 0, residual = 0, err = 0;
        if (stream >> x >> residual >> err) {
            residuals.push_back(residual);
        }
    }
    return residuals;
}

void check_tim_golden(const std::string& tim_name,
                      const std::string& ref_name,
                      bool jbo = false)
{
    phametron::TimingModel model = phametron::read_par_file(fixture("base.par"));
    phametron::TimFile tim = jbo ? phametron::read_jbo_tim_file(fixture(tim_name))
                                 : phametron::read_tim_file(fixture(tim_name));
    phametron::merge_tim_phase_jumps(model, tim.header);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
    CHECK(ref.size() == tim.toas.size());
    double worst = 0.0;
    for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
        worst =
            std::max(worst,
                     std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
    }
    CHECK(worst < 1.0e-10);
}

} // namespace

int main()
{
    using namespace phametron;
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    testkit::section("directives residual golden "
                     "(EFAC/EQUAD/TIME/INFO/SKIP/FMAX/PHASE/PROFILE_DIR/END)");
    check_tim_golden("directives.tim", "ref_directives_res.dat");

    testkit::section("INCLUDE recursion residual golden");
    check_tim_golden("include_main.tim", "ref_include_res.dat");

    testkit::section("tim PHASE explicit-anchor residual golden");
    check_tim_golden("phase.tim", "ref_phase_res.dat");

    testkit::section("tim JUMP directive residual golden");
    {
        phametron::TimingModel model = phametron::read_par_file(fixture("jump.par"));
        phametron::TimFile tim = phametron::read_tim_file(fixture("jump.tim"));
        const std::vector<phametron::ToaCache> caches =
            phametron::compute_residuals(model, tim.toas, nullptr);
        const std::vector<double> ref =
            read_reference_residuals(fixture("ref_jump_res.dat"));
        CHECK(ref.size() == tim.toas.size());
        double worst = 0.0;
        for (std::size_t i = 0; i < ref.size(); ++i) {
            worst = std::max(
                worst,
                std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
        }
        CHECK(worst < 1.0e-10);
    }

    testkit::section("legacy fixed-column residual goldens");
    check_tim_golden("parkes.tim", "ref_parkes_res.dat");
    check_tim_golden("princeton.tim", "ref_princeton_res.dat");
    check_tim_golden("itoa.tim", "ref_itoa_res.dat");
    check_tim_golden("tpo.tim", "ref_tpo_res.dat");

    testkit::section("JBO binary residual golden");
    check_tim_golden("jbo.tim", "ref_jbo_res.dat", true);

    testkit::section("out.tim writer matches reference writeTim");
    {
        TimingModel model = read_par_file(fixture("base.par"));
        TimFile tim = read_tim_file(fixture("directives.tim"));
        const std::string out_path = temp_path("out.tim");
        write_tim_file(tim.toas, out_path, false, tim.header.noise, &model);
        std::ifstream got_in(out_path);
        std::ifstream ref_in(fixture("ref_directives_out.tim"));
        std::ostringstream got;
        std::ostringstream ref;
        got << got_in.rdbuf();
        ref << ref_in.rdbuf();
        CHECK(got.str() == ref.str());
        std::remove(out_path.c_str());
    }

    testkit::section("out.tim reverses TOFFSET / -to / -addsat / phaseOffset");
    {
        TimingModel model = read_par_file(fixture("base.par"));
        TimFile tim = read_tim_file(fixture("directives.tim"));
        // Apply the CLI pre-processing offset stage then write: the stored
        // SAT must return to the values just before write.
        apply_par_toa_offsets(model, tim.toas);
        apply_toa_flag_time_offsets(tim.toas);
        const std::string out_path = temp_path("out2.tim");
        write_tim_file(tim.toas, out_path, false, tim.header.noise, &model);
        std::ifstream got_in(out_path);
        std::ifstream ref_in(fixture("ref_directives_out.tim"));
        std::ostringstream got;
        std::ostringstream ref;
        got << got_in.rdbuf();
        ref << ref_in.rdbuf();
        CHECK(got.str() == ref.str());
        std::remove(out_path.c_str());
    }

    return testkit::report("tim_golden");
}
