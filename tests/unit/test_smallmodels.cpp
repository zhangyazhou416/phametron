// Small-model batch (M5z): PHASE pulse-numbering offsets, the SOLARN0/NE1AU
// NE_SW aliases, NO_SS_SHAPIRO, the STEL_CLK_OFFS satellite clock-offset
// table + its phase term, and the dead TEL_V*/TEL_X0 parameters — golden
// fixtures against the committed tempo2 references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_small/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_small_" + tag;
}

/// Residual column (index 2) of a pham --resid file.
std::vector<double> read_pham_residuals(const std::string& path)
{
    std::vector<double> residuals;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        double freq = 0, sat = 0, residual = 0, err = 0;
        if (stream >> freq >> sat >> residual >> err) {
            residuals.push_back(residual);
        }
    }
    return residuals;
}

/// Residual column (index 1) of a tempo2 residuals.dat reference file.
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

/// Whole-line lookup (exact prefix match, trimmed).
std::string find_line(const std::string& path, const std::string& prefix)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind(prefix, 0) == 0) {
            while (!line.empty() && (line.back() == '\r' || line.back() == ' ')) {
                line.pop_back();
            }
            return line;
        }
    }
    return "";
}

/// Open the par's solar-system ephemeris (the SOLARN0/NO_SS_SHAPIRO
/// fixtures run real 'coe' sites).
std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

void check_golden(const std::string& par_name,
                  const std::string& tim_name,
                  const std::string& ref_name)
{
    const phametron::TimingModel model = phametron::read_par_file(fixture(par_name));
    const phametron::TimFile tim = phametron::read_tim_file(fixture(tim_name));
    const std::unique_ptr<phametron::Ephemeris> ephemeris = open_ephemeris(model);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, ephemeris.get());
    const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
    CHECK(ref.size() == tim.toas.size());
    double worst = 0;
    for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
        worst =
            std::max(worst,
                     std::fabs(static_cast<double>(caches[i].residual.value) - ref[i]));
    }
    CHECK(worst < 1.0e-11);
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

    // --- parsing ---------------------------------------------------------------
    testkit::section("PHASE parse and SOLARN0/NE1AU aliases");
    {
        const std::string par_path = temp_path("parse.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "PHASE 1 55270.5\n";
            out << "PHASE -1 55278.5\n";
            out << "SOLARN0 7.5\n";
            out << "NE1AU 8.25\n";
            out << "TEL_VX 12.5 0\n";
            out << "TEL_X0 -6378.1 0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.phase_jumps().size() == 2);
        CHECK(model.phase_jumps()[0].dir == 1);
        CHECK(model.phase_jumps()[0].mjd == 55270.5L);
        CHECK(model.phase_jumps()[1].dir == -1);
        CHECK(model.phase_jumps()[1].mjd == 55278.5L);
        // SOLARN0/NE1AU alias NE_SW — the later line wins (the alias maps to
        // the NE_SW descriptor; the parameter is stored under NE_SW).
        CHECK(model.numeric_or("NE_SW", 0.0L) == 8.25L);
        // Dead telescope parameters store their values for the outpar echo.
        CHECK(model.numeric_or("TEL_VX", 0.0L) == 12.5L);
        CHECK(model.numeric_or("TEL_X0", 0.0L) == -6378.1L);
        std::remove(par_path.c_str());
    }
    testkit::section("NO_SS_SHAPIRO valueless keyword and CLK_OFFS table");
    {
        const std::string par_path = temp_path("clko.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\n";
            out << "NO_SS_SHAPIRO\n";
            out << "STEL_CLK_OFFS 1\n";
            out << "TEL_CLK_OFFS1 55262.0 0.0000015 0.0\n";
            out << "STEL_CLK_OFFS2 55274.0 -0.0000010 0.0\n";
            out << "STEL_CLK_OFFS3 55286.0 0.0000005 0.0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(model.config().no_ss_shapiro);
        // The gate aliases to the CLK_OFFS canonical name (the reference's
        // outpar spelling).
        CHECK(model.numeric_or("CLK_OFFS", 0.0L) == 1.0L);
        const IfuncState& table = model.clk_offs_table();
        CHECK(table.t.size() == 3);
        CHECK(table.t[0] == 55262.0L);
        CHECK(std::fabs(static_cast<double>(table.v[1]) + 1.0e-6) < 1e-24);
        CHECK(table.t[2] == 55286.0L);
        std::remove(par_path.c_str());
    }

    // --- goldens ----------------------------------------------------------------
    testkit::section("G6-small golden: PHASE pulse-numbering offsets");
    check_golden("pj.par", "pj.tim", "t2_pj_res.dat");

    testkit::section("G6-small golden: SOLARN0 alias (solar wind)");
    check_golden("sn.par", "small.tim", "t2_sn_res.dat");

    testkit::section("G6-small golden: NO_SS_SHAPIRO");
    check_golden("ns.par", "small.tim", "t2_ns_res.dat");

    testkit::section("G6-small golden: STEL_CLK_OFFS clock-offset phase term");
    check_golden("co.par", "pj.tim", "t2_co_res.dat");

    // --- outpar round-trip -------------------------------------------------------
    testkit::section("outpar PHASE echo matches the reference text");
    {
        const TimingModel model = read_par_file(fixture("pj.par"));
        const TimFile tim = read_tim_file(fixture("pj.tim"));
        const std::map<std::string, double> uncertainties;
        const std::string scratch = temp_path("pj_out.par");
        write_par_file(model, scratch, uncertainties, &tim.toas);
        CHECK(find_line(scratch, "PHASE +1")
              == find_line(fixture("t2_pj.par"), "PHASE +1"));
        CHECK(find_line(scratch, "PHASE -1")
              == find_line(fixture("t2_pj.par"), "PHASE -1"));
        std::remove(scratch.c_str());
    }

    const int status = testkit::report("test_smallmodels");
    return status;
}
