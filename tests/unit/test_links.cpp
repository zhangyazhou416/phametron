// Parameter-link tests (M5z, PARITY #13.5 item 6): DSHK PX, SINI KIN,
// KIN STIG, DMMODEL DM (readParfile.C:2793-2846 + tempo2Util.C
// getParameterValue). Parsing stores the link keyword in the parameter's
// text and resolve_parameter_links derives the value; the golden fixtures
// pin the residuals against tempo2 -nofit references.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/timing_model.hpp"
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
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_links/" + name;
}

/// Residual column (index 2) of a pham --resid file (not used — residuals
/// are compared from the cache directly against the reference file).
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

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

void check_golden(const std::string& par_name,
                  const std::string& tim_name,
                  const std::string& ref_name,
                  double tolerance)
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
    CHECK(worst < tolerance);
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

    // --- parsing + derived values ---------------------------------------------
    testkit::section("DSHK PX link: DS = 1/PX");
    {
        TimingModel model = read_par_file(fixture("coe_px.par"));
        const ParameterValue* dshk = model.find_parameter("DSHK");
        CHECK(dshk != nullptr && dshk->is_set);
        CHECK(normalize_param_name(dshk->text) == "PX");
        CHECK(dshk->value == 1.0L / model.numeric_or("PX", 0.0L));
        CHECK(std::fabs(static_cast<double>(dshk->value) - 0.5) < 1e-15);
        // Fitted-source propagation: setting PX re-derives DSHK.
        ParameterValue px = *model.find_parameter("PX");
        px.name = "PX";
        px.value = 4.0L;
        px.is_set = true;
        model.set_parameter(px);
        resolve_parameter_links(model);
        CHECK(std::fabs(static_cast<double>(model.numeric_or("DSHK", 0.0L)) - 0.25)
              < 1e-15);
    }
    testkit::section("SINI KIN link: sin(i) = sin(KIN deg)");
    {
        TimingModel model = read_par_file(fixture("dd_sinikin.par"));
        const ParameterValue* sini = model.find_parameter("SINI");
        CHECK(sini != nullptr && sini->is_set);
        CHECK(normalize_param_name(sini->text) == "KIN");
        const long_double expected =
            std::sin(60.0L / 180.0L * static_cast<long_double>(M_PI));
        CHECK(std::fabs(static_cast<double>(sini->value) - static_cast<double>(expected))
              < 1e-15);
        // Update propagation: KIN changes → SINI follows.
        ParameterValue kin = *model.find_parameter("KIN");
        kin.name = "KIN";
        kin.value = 90.0L;
        kin.is_set = true;
        model.set_parameter(kin);
        resolve_parameter_links(model);
        CHECK(std::fabs(static_cast<double>(model.numeric_or("SINI", 0.0L)) - 1.0)
              < 1e-15);
    }
    testkit::section("KIN STIG link: i = asin(2*STIG/(1+STIG^2)) deg");
    {
        TimingModel model = read_par_file(fixture("ddk_kinstig.par"));
        const ParameterValue* kin = model.find_parameter("KIN");
        CHECK(kin != nullptr && kin->is_set);
        CHECK(normalize_param_name(kin->text) == "STIG");
        const long_double stig = model.numeric_or("STIG", 0.0L);
        const long_double expected = std::asin((2.0L * stig) / (1.0L + stig * stig))
                                     * 180.0L / static_cast<long_double>(M_PI);
        CHECK(std::fabs(static_cast<double>(kin->value) - static_cast<double>(expected))
              < 1e-12);
    }
    testkit::section("DMMODEL DM link: DMMODEL value = DM");
    {
        TimingModel model = read_par_file(fixture("dmmodel_dm.par"));
        const ParameterValue* dmmodel = model.find_parameter("DMMODEL");
        CHECK(dmmodel != nullptr && dmmodel->is_set);
        CHECK(normalize_param_name(dmmodel->text) == "DM");
        CHECK(dmmodel->value == model.numeric_or("DM", 0.0L));
        CHECK(dmmodel->is_fitted); // `DMMODEL DM 1`
        // Update propagation: DM changes → the DMMODEL mean follows.
        ParameterValue dm = *model.find_parameter("DM");
        dm.name = "DM";
        dm.value = 20.0L;
        dm.is_set = true;
        model.set_parameter(dm);
        resolve_parameter_links(model);
        CHECK(model.numeric_or("DMMODEL", 0.0L) == 20.0L);
    }

    // --- golden residual parity -------------------------------------------------
    testkit::section("G6-links golden: DSHK PX residuals vs tempo2 reference");
    check_golden("coe_px.par", "coe.tim", "ref_coe_px.dat", 1e-11);

    testkit::section("G6-links golden: SINI KIN residuals vs tempo2 reference");
    // 1e-8: the known DD model base difference (DEVIATIONS #9, <= 1.03 ns).
    check_golden("dd_sinikin.par", "bin.tim", "ref_dd_sinikin.dat", 1e-8);

    testkit::section("G6-links golden: KIN STIG residuals vs tempo2 reference");
    check_golden("ddk_kinstig.par", "bin.tim", "ref_ddk_kinstig.dat", 1e-11);

    testkit::section("G6-links golden: DMMODEL DM residuals vs tempo2 reference");
    check_golden("dmmodel_dm.par", "coe.tim", "ref_dmmodel_dm.dat", 1e-11);

    const int status = testkit::report("test_links");
    return status;
}
