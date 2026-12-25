// Gravitational-wave model tests: the GWM (single/two amplitude), GWCS,
// GWB, GW_SINGLE and CGW residual blocks against the committed tempo2
// references, the RAJ/DECJ hms/dms -> radian conversion, the par keyword
// state, and the GWECC loud error.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/astrometry.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_gw/" + name;
}

std::string temp_path(const std::string& tag)
{
    return std::string(PHAMETRON_TEST_DATA) + "/tmp_" + tag;
}

/// Second column (residual seconds) of a residuals.dat reference file.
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

/// Run the GW par through the residual pipeline and compare every TOA with
/// the reference residuals file (printed %.10g — compare at 1e-11).
void check_golden(const std::string& name)
{
    const phametron::TimingModel model = phametron::read_par_file(fixture(name + ".par"));
    const phametron::TimFile tim = phametron::read_tim_file(fixture("minimal.tim"));
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    const std::vector<double> ref =
        read_reference_residuals(fixture("ref_" + name + ".dat"));
    CHECK(ref.size() == tim.toas.size());
    double worst = 0;
    for (std::size_t i = 0; i < tim.toas.size() && i < ref.size(); ++i) {
        const double diff = std::fabs(caches[i].residual.value - ref[i]);
        if (diff > worst) {
            worst = diff;
        }
    }
    CHECK(worst < 1.0e-11);
}

/// Two-pass GWECC comparison (the reference formResiduals runs twice; the
/// second pass feeds the first pass's residuals into GWECC's eccRes).
/// With `exact` false, a constant residual offset is allowed — the
/// reference's REFPHS TZR synthetic observation continues the GWECC RK4
/// state, which pham does not model (DEVIATIONS #41); the shape still has
/// to match.
void check_golden_shape(const std::string& name, bool exact = false)
{
    const phametron::TimingModel model = phametron::read_par_file(fixture(name + ".par"));
    const phametron::TimFile tim = phametron::read_tim_file(fixture("minimal.tim"));
    // The reference runs formResiduals twice; its second pass feeds the
    // first pass's residuals into GWECC's eccRes. Mirror that here.
    std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    std::vector<phametron::Seconds> first_pass(caches.size());
    for (std::size_t i = 0; i < caches.size(); ++i) {
        first_pass[i] = caches[i].residual;
    }
    caches =
        phametron::compute_residuals(model, tim.toas, nullptr, -1, nullptr, &first_pass);
    const std::vector<double> ref =
        read_reference_residuals(fixture("ref_" + name + ".dat"));
    CHECK(ref.size() == tim.toas.size());
    const double offset = exact ? 0.0 : (caches[0].residual.value - ref[0]);
    double worst = 0;
    for (std::size_t i = 0; i < tim.toas.size() && i < ref.size(); ++i) {
        const double diff = std::fabs((caches[i].residual.value - offset) - ref[i]);
        if (diff > worst) {
            worst = diff;
        }
    }
    CHECK(worst < 1.0e-11);
}

} // namespace

int main()
{
    using namespace phametron;

    // --- RAJ/DECJ hms/dms -> radian conversion (regression) ------------------
    testkit::section("RAJ/DECJ hms/dms strings convert via turns * 360 * pi/180");
    {
        // 01:23:45.0000 = (1 + 23/60 + 45/3600)/24 turns.
        const double expected_ra =
            (1.0 + 23.0 / 60.0 + 45.0 / 3600.0) / 24.0 * 2.0 * M_PI;
        const double got_ra = parse_hms_turn("01:23:45.0000") * 360.0 * M_PI / 180.0;
        CHECK(std::fabs(got_ra - expected_ra) / expected_ra < 1e-14);
        // +30:15:00.0000 = (30 + 15/60)/360 turns.
        const double expected_dec = (30.0 + 15.0 / 60.0) / 360.0 * 2.0 * M_PI;
        const double got_dec = parse_dms_turn("+30:15:00.0000") * 360.0 * M_PI / 180.0;
        CHECK(std::fabs(got_dec - expected_dec) / expected_dec < 1e-14);
        // Negative declination keeps its sign.
        const double got_neg = parse_dms_turn("-40:00:00.0000") * 360.0 * M_PI / 180.0;
        CHECK(std::fabs(got_neg + 40.0 * M_PI / 180.0) < 1e-14);

        // End-to-end: a par with non-zero RAJ/DECJ stores radians.
        const std::string par_path = temp_path("gw_raj.par");
        {
            std::ofstream out(par_path);
            out << "PSRJ J0000+0000\nRAJ 01:23:45.0000 0\nDECJ +30:15:00.0000 0\n";
        }
        const TimingModel model = read_par_file(par_path);
        CHECK(std::fabs(static_cast<double>(model.numeric_or("RAJ", 0.0L)) - expected_ra)
                  / expected_ra
              < 1e-14);
        CHECK(
            std::fabs(static_cast<double>(model.numeric_or("DECJ", 0.0L)) - expected_dec)
                / expected_dec
            < 1e-14);
        std::remove(par_path.c_str());
    }

    // --- GW residual goldens --------------------------------------------------
    testkit::section("G6-gw golden: GWM two-amplitude (GWM_A1/A2)");
    check_golden("gwm");

    testkit::section("G6-gw golden: GWM single-amplitude (GWM_AMP/PHI/DPHASE)");
    check_golden("gwm1");
    check_golden("gwm_ra"); // non-zero pulsar position

    testkit::section("G6-gw golden: GWCS cosmic-string burst");
    check_golden("gwcs");
    check_golden("gwcs_ra");

    testkit::section("G6-gw golden: GWB Gaussian burst");
    check_golden("gwb");

    testkit::section("G6-gw golden: GW_SINGLE continuous source");
    check_golden("gws");
    check_golden("gws2"); // pulsar-distance (pulsar term) variant

    testkit::section("G6-gw golden: CGW circular binary");
    check_golden("cgw");

    testkit::section("G6-gw golden: GWECC eccentric binary (coalescing)");
    check_golden_shape("gwecc", true);  // PSRTERM 0, source coalesces at last TOA
    check_golden_shape("gwecc1");       // PSRTERM 1, Earth - pulsar
    check_golden_shape("gwecc2");       // PSRTERM 2, pulsar only
    check_golden_shape("gwecc_nocoal"); // no coalescence over the span

    // --- parameter state ------------------------------------------------------
    testkit::section("GW par keyword state");
    {
        TimingModel model = read_par_file(fixture("gwm.par"));
        CHECK(model.gw().gwm_amp_set[0] && model.gw().gwm_amp_set[1]);
        CHECK(model.gw().gwm_amp[0] == 1.0e-8);
        CHECK(model.gw().gwm_amp[1] == -2.0e-8);
        CHECK(model.gw().gwm_raj == 0.5);
        CHECK(model.gw().gwm_decj == 0.3);
        CHECK(model.gw().gwm_epoch == 55270.0);

        TimingModel single = read_par_file(fixture("gwm1.par"));
        CHECK(single.gw().gwm_amp_set[0] && !single.gw().gwm_amp_set[1]);
        CHECK(single.gw().gwm_phi == 0.7);
        CHECK(single.gw().gwm_dphase == 0.01);

        TimingModel cs = read_par_file(fixture("gwcs.par"));
        CHECK(cs.gw().gwcs_amp_set[0] && cs.gw().gwcs_amp_set[1]);
        CHECK(cs.gw().gwcs_width == 2.0);
        CHECK(cs.gw().gwcs_epoch == 55272.0);

        TimingModel gwb = read_par_file(fixture("gwb.par"));
        CHECK(gwb.gw().gwb_amp_set[0] && gwb.gw().gwb_amp_set[1]);
        CHECK(gwb.gw().gwb_width == 2.0);

        TimingModel gws = read_par_file(fixture("gws.par"));
        CHECK(gws.gw().gwsingle_set && gws.gw().gwsingle == 1.0e-7);
        CHECK(gws.gw().gwsrc_aplus_r == 2.0e-8 && gws.gw().gwsrc_aplus_i == 1.0e-8);
        CHECK(gws.gw().gwsrc_across_r == 5.0e-9 && gws.gw().gwsrc_across_i == -3.0e-9);
        CHECK(gws.gw().gwsrc_epoch == 55264.0);

        TimingModel cgw = read_par_file(fixture("cgw.par"));
        CHECK(cgw.gw().cgw_set && cgw.gw().cgw == 1.0e-7);
        CHECK(cgw.gw().cgw_h0 == 1.0e-14);
        CHECK(cgw.gw().cgw_cosinc == 0.5);
        CHECK(cgw.gw().cgw_angpol == 0.3);

        TimingModel ecc = read_par_file(fixture("gwecc1.par"));
        CHECK(ecc.gw().gwecc_set);
        CHECK(ecc.gw().gwecc_amp == 1.0);
        CHECK(ecc.gw().gwecc_ra == 1.0 && ecc.gw().gwecc_dec == 0.5);
        CHECK(ecc.gw().gwecc_e == 0.3);
        CHECK(ecc.gw().gwecc_m1 == 1.0e8 && ecc.gw().gwecc_m2 == 1.0e8);
        CHECK(ecc.gw().gwecc_inc == 1.0);
        CHECK(ecc.gw().gwecc_theta_nodes == 0.3);
        CHECK(ecc.gw().gwecc_nodes_orientation == 0.2);
        CHECK(ecc.gw().gwecc_theta_0 == 0.5);
        CHECK(ecc.gw().gwecc_orbital_period == 0.01);
        CHECK(ecc.gw().gwecc_redshift == 0.01);
        CHECK(ecc.gw().gwecc_distance == 100.0);
        CHECK(ecc.gw().gwecc_epoch == 55264.0);
        CHECK(ecc.gw().gwecc_psrdist == 1.0);
        CHECK(ecc.gw().gwecc_pulsar_term_on == 1);
    }

    // --- fitted GW columns and GWECC fit refusal -----------------------------
    testkit::section("GW fit columns; fitted GWECC_AMP fails loudly");
    {
        // Fitted GWM amplitudes produce non-zero design columns
        // (t2FitFunc_gwm_amp / _gwcs_amp / _gwsingle).
        const std::string fit_path = temp_path("gw_fit.par");
        {
            std::ofstream out(fit_path);
            out << "PSRJ J0000+0000\nRAJ 00:00:00.0000 0\nDECJ +00:00:00.0000 0\n"
                << "F0 205.93089372975930 0\nPEPOCH 55264.0\nTZRMJD 55264.5\n"
                << "TZRSITE @\nTZRFREQ 1400\nREFPHS TZR\nUNITS SI\n"
                << "GWM_A1 1.0e-8 1\nGWM_A2 1.0e-8 1\nGWM_POSITION 0.5 0.3\n"
                << "GWM_EPOCH 55270.0\n";
        }
        TimingModel model = read_par_file(fit_path);
        CHECK(model.find_parameter("GWM_A1") != nullptr);
        CHECK(model.find_parameter("GWM_A1")->is_fitted);
        const TimFile tim = read_tim_file(fixture("minimal.tim"));
        const DesignMatrix design =
            build_design_matrix(model,
                                tim.toas,
                                compute_residuals(model, tim.toas, nullptr));
        bool has_a1 = false;
        bool has_a2 = false;
        for (const FitColumn& column : design.columns) {
            has_a1 = has_a1 || column.parameter_name == "GWM_A1";
            has_a2 = has_a2 || column.parameter_name == "GWM_A2";
        }
        CHECK(has_a1 && has_a2);
        std::remove(fit_path.c_str());

        // GWECC_AMP has no fit derivative in the reference either (t2fit.C
        // case param_gwecc appends a column with a null derivative).
        const std::string ecc_fit_path = temp_path("gw_ecc_fit.par");
        {
            std::ofstream out(ecc_fit_path);
            out << "PSRJ J0000+0000\nF0 205.9 0\nPEPOCH 55264.0\n"
                << "GWECC_AMP 1.0e-8 1\nGWECC_MASS 1.0e5 1.0e5\n";
        }
        TimingModel ecc = read_par_file(ecc_fit_path);
        CHECK(ecc.find_parameter("GWECC_AMP")->is_fitted);
        bool threw = false;
        try {
            build_design_matrix(ecc, tim.toas, compute_residuals(ecc, tim.toas, nullptr));
        } catch (const Error& error) {
            threw = std::string(error.what()).find("no derivative support")
                    != std::string::npos;
        }
        CHECK(threw);
        std::remove(ecc_fit_path.c_str());
    }

    const int status = testkit::report("test_gw");
    return status;
}
