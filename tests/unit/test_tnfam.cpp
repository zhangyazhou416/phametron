// TNBandNoise / TNGroupNoise / TNChrom / SWGP family tests: golden fits
// against the committed tempo2 references, the round-trip of the new par
// blocks, and the signal-accumulator semantics.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_tnfam/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag;
}

double read_par_value(const std::string& path, const std::string& keyword, int column = 1)
{
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        std::string name;
        if (!(stream >> name) || name != keyword) {
            continue;
        }
        std::vector<std::string> tokens;
        std::string token;
        while (stream >> token) {
            tokens.push_back(token);
        }
        if (tokens.size() < static_cast<std::size_t>(column)) {
            return 0.0;
        }
        return std::atof(tokens[static_cast<std::size_t>(column) - 1].c_str());
    }
    return 0.0;
}

/// Ephemeris opener mirroring apps/operations.cpp open_ephemeris: par
/// EPHEM or the reference's DE405 default (the coe fixtures leave it unset).
std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

/// One fit iteration (the app-level loop; the coe fixtures need the ephemeris).
void fit_step(phametron::TimingModel& model, const std::vector<phametron::ToaInput>& toas)
{
    const std::unique_ptr<phametron::Ephemeris> ephemeris = open_ephemeris(model);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, toas, ephemeris.get());
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, toas, caches);
    const phametron::FitSolution solution =
        phametron::solve_least_squares(design, true, phametron::SolverKind::Qr);
    phametron::apply_parameter_updates(model, design, solution);
    phametron::subtract_tn_poly(model, toas, caches);
}

int family_columns(const phametron::DesignMatrix& design, const std::string& prefix)
{
    int count = 0;
    for (const phametron::FitColumn& column : design.columns) {
        if (column.parameter_name.rfind(prefix, 0) == 0) {
            ++count;
        }
    }
    return count;
}

} // namespace

int main()
{
    using namespace phametron;

    // The coe fixtures need the runtime data tree (EOP series + time
    // ephemeris); point the env at the source config like test_constraint.
#ifdef _WIN32
    _putenv_s("PHAMETRON", PHAMETRON_SOURCE_CONFIG);
#else
    setenv("PHAMETRON", PHAMETRON_SOURCE_CONFIG, 1);
#endif

    // --- TNBandNoise golden ---------------------------------------------------
    testkit::section("G6-tnfam golden: TNBandNoise fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("band.par"));
        TimFile tim = read_tim_file(fixture("nestlike.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        // Two bands x 2 modes x (sin, cos).
        CHECK(family_columns(design, "TNBANDSIN") == 4);
        CHECK(family_columns(design, "TNBANDCOS") == 4);
        fit_step(model, tim.toas);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        CHECK(f0 == read_par_value(fixture("t2_band.par"), "F0")); // bit-exact
    }

    // --- TNGroupNoise golden --------------------------------------------------
    testkit::section("G6-tnfam golden: TNGroupNoise fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("group.par"));
        TimFile tim = read_tim_file(fixture("nestlike_flags.tim"));
        const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        // Two groups x 3 modes x (sin, cos); the -fe L group owns 12 TOAs.
        CHECK(family_columns(design, "TNGROUPSIN") == 6);
        fit_step(model, tim.toas);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        CHECK(f0 == read_par_value(fixture("t2_group.par"), "F0")); // bit-exact
    }

    // --- TNChrom golden (coe TOAs: well-conditioned Hz-scale prefactor) ------
    testkit::section("G6-tnfam golden: TNChrom fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("chrom.par"));
        TimFile tim = read_tim_file(fixture("coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        CHECK(family_columns(design, "TNCHROMSIN") == 4);
        fit_step(model, tim.toas);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        // bit-exact; the error column agrees to 1e-9 (chi-sq rescale rounding).
        CHECK(f0 == read_par_value(fixture("t2_chrom_coe.par"), "F0"));
        const double f0_err =
            static_cast<double>(model.find_parameter("F0")->uncertainty);
        const double f0_err_ref = read_par_value(fixture("t2_chrom_coe.par"), "F0", 3);
        CHECK(std::fabs(f0_err - f0_err_ref) / f0_err_ref < 1e-9);
    }

    // --- SWGP golden (coe TOAs + NE_SW fitted; the postfit mean projection) --
    testkit::section("G6-tnfam golden: SWGP fit vs committed reference");
    {
        TimingModel model = read_par_file(fixture("swgp.par"));
        TimFile tim = read_tim_file(fixture("coe.tim"));
        CHECK(model.find_parameter("NE_SW")->is_fitted);
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        CHECK(family_columns(design, "SWGPSIN") == 4);
        CHECK(family_columns(design, "NESW") == 0); // NE_SW columns named NE_SW
        fit_step(model, tim.toas);
        const double f0 = static_cast<double>(model.numeric_or("F0", 0.0L));
        CHECK(f0 == read_par_value(fixture("t2_swgp.par"), "F0")); // bit-exact
        // The postfit mean projection moved NE_SW.
        const double ne_sw = static_cast<double>(model.numeric_or("NE_SW", 0.0L));
        CHECK(std::fabs(ne_sw - 4.0) > 1e-12);
    }

    // --- par round-trip --------------------------------------------------------
    testkit::section("band/group/chrom/swgp par round-trip");
    {
        const std::string path = temp_path("tnfam_roundtrip.par");
        {
            std::ofstream out(path);
            out << "PSRJ J0000+0000\n"
                << "TNBandNoise 700 900 -13.8 3.0 2\n"
                << "TNGroupNoise -fe L -13.6 2.8 3\n"
                << "SWGPAmp -13.9\n"
                << "SWGPGam 3.3\n"
                << "SWGPC 4\n"
                << "TNsubtractSWGP 1\n"
                << "TNChromAmp -14.2\n"
                << "TNChromGam 3.4\n"
                << "TNChromIdx 2.2\n"
                << "TNChromC 4\n"
                << "TNChromFLog 3\n"
                << "TNChromFLog_factor 1.5\n"
                << "TNsubtractChrom 1\n";
        }
        const TimingModel model = read_par_file(path);
        CHECK(model.noise().band.size() == 1);
        CHECK(model.noise().band[0].lf == 700 && model.noise().band[0].c == 2);
        CHECK(model.noise().group.size() == 1);
        CHECK(model.noise().group[0].flag_val == "L");
        CHECK(model.noise().swgp_c == 4);
        CHECK(model.noise().tn_subtract_swgp == 1);
        CHECK(model.noise().tn_chrom_idx == 2.2);
        CHECK(model.noise().tn_chrom_log_freqs == 3);
        CHECK(model.noise().tn_subtract_chrom == 1);

        const std::string out_path = temp_path("tnfam_out.par");
        write_par_file(model, out_path);
        std::ifstream in(out_path);
        std::ostringstream content;
        content << in.rdbuf();
        CHECK(content.str().find("TNBandNoise 700 900 -13.8 3 2") != std::string::npos);
        CHECK(content.str().find("TNGroupNoise -fe L -13.6 2.8 3") != std::string::npos);
        CHECK(content.str().find("SWGPAmp -13.9") != std::string::npos);
        CHECK(content.str().find("TNChromIdx 2.2") != std::string::npos);
        CHECK(content.str().find("TNsubtractChrom 1") != std::string::npos);
        std::remove(path.c_str());
        std::remove(out_path.c_str());

        // CHROM_INDEX alias round-trip.
        const std::string alias_path = temp_path("tnfam_alias.par");
        {
            std::ofstream out(alias_path);
            out << "PSRJ J0000+0000\nCHROM_INDEX 2.0\n";
        }
        const TimingModel alias_model = read_par_file(alias_path);
        CHECK(alias_model.noise().tn_chrom_idx == 2.0);
        // Without the amp/gam pair the outpar echoes CHROM_INDEX only.
        const std::string alias_out = temp_path("tnfam_alias_out.par");
        write_par_file(alias_model, alias_out);
        std::ifstream alias_in(alias_out);
        std::ostringstream alias_content;
        alias_content << alias_in.rdbuf();
        CHECK(alias_content.str().find("CHROM_INDEX 2") != std::string::npos);
        CHECK(alias_content.str().find("TNChromIdx") == std::string::npos);
        std::remove(alias_path.c_str());
        std::remove(alias_out.c_str());
    }

    const int status = testkit::report("test_tnfam");
    return status;
}
