// Exponential/Gaussian profile events, BRAKE residual + fit column,
// IPERHARM wrapping, TRACK pulse tracking and -radd/-padd TOA phase flags
// (formResiduals.C:582-737, 2112-2155, 2225-2347; t2fit_glitch.C).
// Golden fixtures are 12 '@' TOAs with reference tempo2 residual/design
// outputs produced from the same pars.

#include "check.hpp"

#include "phametron/fit/fitter.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/event.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {

std::string fixture(const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/g6_events/" + name;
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

void check_residual_golden(const std::string& par_name,
                           const std::string& tim_name,
                           const std::string& ref_name)
{
    phametron::TimingModel model = phametron::read_par_file(fixture(par_name));
    const phametron::TimFile tim = phametron::read_tim_file(fixture(tim_name));
    // The reference main loop runs formResiduals twice; run twice to match
    // any pass-to-pass state and the residual mean handling.
    phametron::compute_residuals(model, tim.toas, nullptr);
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, tim.toas, nullptr);
    const std::vector<double> ref = read_reference_residuals(fixture(ref_name));
    CHECK(ref.size() == tim.toas.size());
    double worst_scaled = 0;
    for (std::size_t i = 0; i < ref.size() && i < caches.size(); ++i) {
        const double got = static_cast<double>(caches[i].residual.value);
        const double diff = std::fabs(got - ref[i]);
        const double tol = 1.0e-11 + 1.0e-9 * std::fabs(ref[i]);
        worst_scaled = std::max(worst_scaled, diff / tol);
    }
    CHECK(worst_scaled <= 1.0);
}

std::vector<std::pair<std::string, int>> read_param_labels_file(const std::string& path)
{
    std::vector<std::pair<std::string, int>> labels;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int index = 0;
        std::string label;
        int counter = 0;
        if (stream >> index >> label >> counter) {
            labels.emplace_back(label, counter);
        }
    }
    return labels;
}

std::map<std::pair<int, int>, double>
read_design_matrix_file(const std::string& path, int& rows, int& cols)
{
    std::map<std::pair<int, int>, double> values;
    rows = 0;
    cols = 0;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int i = 0, j = 0;
        double raw = 0, white = 0;
        if (stream >> i >> j >> raw >> white) {
            values[{ i, j }] = raw;
            rows = std::max(rows, i + 1);
            cols = std::max(cols, j + 1);
        }
    }
    return values;
}

void check_event_design_golden()
{
    using namespace phametron;
    TimingModel model = read_par_file(fixture("fit.par"));
    const TimFile tim = read_tim_file(fixture("events.tim"));
    const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);
    const DesignMatrix design = build_design_matrix(model, tim.toas, caches);

    const auto ref_labels = read_param_labels_file(fixture("ref_fit_param.labels"));
    CHECK(ref_labels.size() == design.columns.size());

    std::vector<int> ref_of(design.columns.size(), -1);
    for (std::size_t j = 0; j < design.columns.size(); ++j) {
        const FitColumnLabel label = fit_column_label(design, j);
        for (std::size_t k = 0; k < ref_labels.size(); ++k) {
            if (ref_labels[k].first == label.label
                && ref_labels[k].second == label.counter) {
                ref_of[j] = static_cast<int>(k);
                break;
            }
        }
        CHECK(ref_of[j] >= 0);
    }

    int ref_rows = 0, ref_cols = 0;
    const auto ref_design =
        read_design_matrix_file(fixture("ref_fit_design.matrix"), ref_rows, ref_cols);
    CHECK(ref_rows == static_cast<int>(design.data_row_count()));
    CHECK(ref_cols == static_cast<int>(design.columns.size()));
    double worst = 0;
    for (int i = 0; i < ref_rows; ++i) {
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            const double a = ref_design.count({ i, ref_of[j] })
                                 ? ref_design.at({ i, ref_of[j] })
                                 : 0.0;
            const double b = design.columns[j].values[static_cast<std::size_t>(i)];
            const double rel =
                std::fabs(a - b) / std::max(1e-300, std::max(std::fabs(a), std::fabs(b)));
            worst = std::max(worst, rel);
        }
    }
    // The reference design.matrix is printed with %lg (6 significant digits).
    CHECK(worst < 1.0e-5);
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("BRAKE residual term (formResiduals.C:582-603)");
    check_residual_golden("brake.par", "events.tim", "ref_brake_res.dat");

    testkit::section("EXPEVENT residual");
    check_residual_golden("exp.par", "events.tim", "ref_exp_res.dat");

    testkit::section("GAUSSEVENT residual");
    check_residual_golden("gaus.par", "events.tim", "ref_gaus_res.dat");

    testkit::section("IPERHARM phase wrap");
    check_residual_golden("iper.par", "events.tim", "ref_iper_res.dat");

    testkit::section("combined BRAKE + events + IPERHARM residual");
    check_residual_golden("mix.par", "events.tim", "ref_mix_res.dat");

    testkit::section("-radd / -padd TOA phase flags");
    check_residual_golden("radd.par", "radd.tim", "ref_radd_res.dat");

    testkit::section("TRACK modes (MEAN policy, mean-subtracted residuals)");
    check_residual_golden("track_base.par", "events.tim", "ref_track_base_res.dat");
    check_residual_golden("track_pos.par", "events.tim", "ref_track_pos_res.dat");
    check_residual_golden("track_grad.par", "events.tim", "ref_track_grad_res.dat");
    check_residual_golden("track_pn.par", "pn.tim", "ref_track_pn_res.dat");

    testkit::section("BRAKE / EXPEVENT / GAUSSEVENT fit columns and labels");
    check_event_design_golden();

    testkit::section("TRACK / NOTRACK parsing and fit refusal");
    {
        const std::string par_path =
            std::string(PHAMETRON_TEST_DATA) + "/tmp_events_track.par";
        {
            std::ofstream out(par_path);
            out << "PSRJ test\nTRACK 100.0 1\n";
        }
        TimingModel model = read_par_file(par_path);
        const ParameterValue* track = model.find_parameter("TRACK");
        CHECK(track != nullptr && track->is_set);
        CHECK(track->value == 100.0L);
        CHECK(!track->is_fitted); // preProcess.C refuses to fit TRACK
        {
            std::ofstream out(par_path);
            out << "PSRJ test\nTRACK -1.0 0\nNOTRACK\n";
        }
        model = read_par_file(par_path);
        track = model.find_parameter("TRACK");
        CHECK(track != nullptr && !track->is_set); // NOTRACK clears paramSet
        std::remove(par_path.c_str());
    }

    testkit::section("event parameter descriptors");
    {
        const ProfileEventRef exp = parse_profile_event_parameter("EXPPH_2");
        CHECK(exp.model == ProfileEventModel::Exp);
        CHECK(exp.kind == ProfileEventKind::Phase);
        CHECK(exp.index == 2);
        const ProfileEventRef gaus = parse_profile_event_parameter("GAUSSIG_3");
        CHECK(gaus.model == ProfileEventModel::Gaus);
        CHECK(gaus.kind == ProfileEventKind::Sigma);
        CHECK(gaus.index == 3);
        CHECK(parse_profile_event_parameter("EXPPH").kind == ProfileEventKind::None);
        CHECK(parse_profile_event_parameter("GAUSEP_0").kind == ProfileEventKind::None);
        CHECK(
            profile_event_parameter_name(ProfileEventModel::Exp, ProfileEventKind::Tau, 4)
            == "EXPTAU_4");
    }

    return testkit::report("events");
}
