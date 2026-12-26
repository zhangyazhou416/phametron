// Part 4 side output files and diagnostics (M5z): textOutput's
// ifunc.dat / clockOffset.dat / telescopeXYZ.dat / <PSR>.dm/.cm,
// global_covar.cvm / aplus_across.cvm for -global fits, the nestlike
// *_subtract.meta / tnred.meta / tnreddm.meta / swgp.meta diagnostic
// files, and -writeres/-debug augmented design + correlation outputs.
// Expected files in tests/data/golden/g6_outputs were generated with the
// installed tempo2 reference binary on the same fixtures.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/fit/output_files.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/pipeline/pipeline.hpp"

#ifndef _WIN32
#include <unistd.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {

std::string golden(const std::string& group, const std::string& name)
{
    return std::string(PHAMETRON_TEST_DATA) + "/golden/" + group + "/" + name;
}

std::string out_ref(const std::string& name) { return golden("g6_outputs", name); }

std::string read_file(const std::string& path)
{
    std::ifstream in(path);
    std::ostringstream out;
    out << in.rdbuf();
    return out.str();
}

std::unique_ptr<phametron::Ephemeris> open_ephemeris(const phametron::TimingModel& model)
{
    const std::string name =
        model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
    return phametron::Ephemeris::open(phametron::resolve_ephemeris_path(name),
                                      model.config().units != "TDB");
}

class TempCwd
{
public:
    TempCwd()
    {
#ifndef _WIN32
        char tmpl[] = "/tmp/pham_outputs_XXXXXX";
        const char* dir = mkdtemp(tmpl);
        if (dir != nullptr) {
            dir_ = dir;
            char buffer[4096];
            old_ = getcwd(buffer, sizeof(buffer));
            if (chdir(dir_.c_str()) != 0) {
                old_.clear();
            }
        }
#endif
    }
    ~TempCwd()
    {
#ifndef _WIN32
        if (!old_.empty()) {
            (void)chdir(old_.c_str());
        }
#endif
    }
    TempCwd(const TempCwd&) = delete;
    TempCwd& operator=(const TempCwd&) = delete;

private:
    std::string dir_;
    std::string old_;
};

/// One reference-style fit iteration (SVD, as the installed tempo2 binary
/// falls back to it): residuals -> design -> solve -> updates -> postfit.
void fit_iteration(phametron::TimingModel& model,
                   const std::vector<phametron::ToaInput>& toas,
                   phametron::Ephemeris* ephemeris,
                   bool write_diagnostics)
{
    const std::vector<phametron::ToaCache> caches =
        phametron::compute_residuals(model, toas, ephemeris);
    const phametron::DesignMatrix design =
        phametron::build_design_matrix(model, toas, caches);
    const phametron::FitSolution solution =
        phametron::solve_least_squares_svd(design, true);
    phametron::apply_parameter_updates(model, design, solution, write_diagnostics);
    phametron::subtract_tn_poly(model, toas, caches, write_diagnostics);
}

std::vector<std::string> read_lines(const std::string& path)
{
    std::vector<std::string> lines;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        lines.push_back(line);
    }
    return lines;
}

/// DMMODEL table side-output check: the fitted values of the px fixture are
/// ill-conditioned (CONSTRAIN DMMODEL_PX EFACTOR=1e15, DEVIATIONS #44(a) —
/// libm 1-ulp differences move the weak direction by percent on different
/// glibc builds), so the CI-stable assertions are: same line count as the
/// reference golden, the exact textOutput row format applied to the model's
/// current table state, and the 1/N constraint weights (0.5000).
void check_dm_table_output(const std::string& path,
                           const std::string& ref_path,
                           const std::vector<phametron::long_double>& mjd,
                           const std::vector<phametron::long_double>& values,
                           const std::vector<phametron::long_double>& errors,
                           const std::vector<phametron::long_double>& weights)
{
    const std::vector<std::string> lines = read_lines(path);
    const std::vector<std::string> ref_lines = read_lines(ref_path);
    CHECK(lines.size() == mjd.size());
    CHECK(lines.size() == ref_lines.size());
    for (std::size_t i = 0; i < lines.size() && i < mjd.size(); ++i) {
        char expected[160];
        std::snprintf(expected,
                      sizeof(expected),
                      "% 7.1f % 15.7g % 15.7g % 7.4f",
                      static_cast<double>(mjd[i]),
                      static_cast<double>(values[i]),
                      static_cast<double>(errors[i]),
                      static_cast<double>(weights[i]));
        CHECK(lines[i] == expected);
        CHECK(std::fabs(static_cast<double>(weights[i]) - 0.5) < 1e-12);
    }
}

std::map<std::pair<int, int>, double> read_indexed_matrix(const std::string& path,
                                                          int& rows)
{
    std::map<std::pair<int, int>, double> values;
    rows = 0;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream stream(line);
        int i = 0, j = 0;
        double v = 0;
        if (stream >> i >> j >> v) {
            values[{ i, j }] = v;
            rows = std::max(rows, i + 1);
        }
    }
    return values;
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

    // --- table side outputs ------------------------------------------------
    testkit::section("ifunc.dat static table (weights = parser default 1.0)");
    {
        TimingModel model = read_par_file(golden("g6_ifunc", "ifunc.par"));
        TempCwd cwd;
        write_parameter_table_outputs(model);
        CHECK(read_file("ifunc.dat") == read_file(out_ref("ref_ifunc_static.dat")));
    }

    testkit::section("ifunc.dat after IFUNC fit (weights = 1/N, fitted V/E)");
    {
        TimingModel model = read_par_file(golden("g6_ifunccon", "t2fit_ifunc_IFUNC.par"));
        const TimFile tim = read_tim_file(golden("g6_ifunccon", "ifunc.tim"));
        fit_iteration(model, tim.toas, nullptr, false);
        TempCwd cwd;
        write_parameter_table_outputs(model);
        CHECK(read_file("ifunc.dat") == read_file(out_ref("ref_ifunc_fit.dat")));
    }

    testkit::section("<PSR>.dm / <PSR>.cm after DMMODEL fit (weights = 1/N)");
    {
        TimingModel model = read_par_file(golden("g6_m5u", "px.par"));
        const TimFile tim = read_tim_file(golden("g6_m5u", "px.tim"));
        fit_iteration(model, tim.toas, nullptr, false);
        TempCwd cwd;
        write_parameter_table_outputs(model);
        const DmoffsState& table = model.dmoffs_table();
        check_dm_table_output("J0000+0000.dm",
                              out_ref("ref_px_dm.dat"),
                              table.dm_mjd,
                              table.dm,
                              table.e_dm,
                              table.dm_weights);
        check_dm_table_output("J0000+0000.cm",
                              out_ref("ref_px_cm.dat"),
                              table.cm_mjd,
                              table.cm,
                              table.e_cm,
                              table.cm_weights);
    }

    testkit::section("clockOffset.dat (STEL_CLK_OFFS table)");
    {
        TimingModel model = read_par_file(golden("g6_small", "co.par"));
        TempCwd cwd;
        write_parameter_table_outputs(model);
        CHECK(read_file("clockOffset.dat") == read_file(out_ref("ref_clockOffset.dat")));
    }

    testkit::section("telescopeXYZ.dat (TEL_DX/DY/DZ tables)");
    {
        TimingModel model = read_par_file(golden("g6_tel", "stl_earth.par"));
        TempCwd cwd;
        write_parameter_table_outputs(model);
        CHECK(read_file("telescopeXYZ.dat")
              == read_file(out_ref("ref_telescopeXYZ.dat")));
    }

    // --- global covariance outputs ----------------------------------------
    testkit::section("global_covar.cvm / aplus_across.cvm for -global QIFUNC");
    {
        TimingModel model_a = read_par_file(golden("g7_global", "psr_a.par"));
        TimingModel model_b = read_par_file(golden("g7_global", "psr_b.par"));
        const TimFile tim_a = read_tim_file(golden("g7_global", "psr_a.tim"));
        const TimFile tim_b = read_tim_file(golden("g7_global", "psr_b.tim"));
        const auto global_lines =
            tokenize_par_file(golden("g7_global", "global_qifunc.par"));
        for (TimingModel* model : { &model_a, &model_b }) {
            model->config().global_fit = true;
            for (const auto& [raw_line, parsed] : global_lines) {
                apply_par_line_to_model(*model,
                                        raw_line,
                                        parsed,
                                        golden("g7_global", "global_qifunc.par"),
                                        parsed.line_number);
            }
        }
        model_a.config().global_first_model = true;
        model_b.config().global_first_model = false;
        std::vector<DesignMatrix> designs;
        const std::vector<ToaCache> caches_a =
            compute_residuals(model_a, tim_a.toas, nullptr);
        designs.push_back(build_design_matrix(model_a, tim_a.toas, caches_a));
        const std::vector<ToaCache> caches_b =
            compute_residuals(model_b, tim_b.toas, nullptr);
        designs.push_back(build_design_matrix(model_b, tim_b.toas, caches_b));
        const GlobalFitSolution global = solve_global_fit(
            designs,
            true,
            0,
            { model_a.config().pulsar_name, model_b.config().pulsar_name });
        CHECK(global.columns.size() == 8);
        TempCwd cwd;
        write_global_covariance_outputs(model_a, global);

        // global_covar.cvm: header lines exact, correlation values numeric.
        {
            const std::string ours_path = "global_covar.cvm";
            const std::string ref_path = out_ref("ref_qifunc_global_covar.cvm");
            std::vector<std::string> ours_headers, ref_headers;
            for (const std::string& line : [&] {
                     std::vector<std::string> lines;
                     std::istringstream in(read_file(ours_path));
                     std::string l;
                     while (std::getline(in, l)) {
                         lines.push_back(l);
                     }
                     return lines;
                 }()) {
                if (!line.empty() && line[0] == '#') {
                    ours_headers.push_back(line);
                }
            }
            {
                std::istringstream in(read_file(ref_path));
                std::string l;
                while (std::getline(in, l)) {
                    if (!l.empty() && l[0] == '#') {
                        ref_headers.push_back(l);
                    }
                }
            }
            CHECK(ours_headers == ref_headers);
            CHECK(ours_headers.size() == 8);
            int our_rows = 0, ref_rows = 0;
            const auto ours = read_indexed_matrix(ours_path, our_rows);
            const auto ref = read_indexed_matrix(ref_path, ref_rows);
            CHECK(our_rows == 8 && ref_rows == 8);
            const std::size_t n = global.columns.size();
            for (std::size_t ii = 0; ii < n; ++ii) {
                for (std::size_t jj = 0; jj < n; ++jj) {
                    const double a =
                        ref.at({ static_cast<int>(ii), static_cast<int>(jj) });
                    const double b =
                        ours.at({ static_cast<int>(ii), static_cast<int>(jj) });
                    if (std::fabs(a) < 1.0e-9) {
                        CHECK(std::fabs(a - b) <= 5.0e-15);
                    } else {
                        CHECK(std::fabs(a - b)
                              <= 1.0e-5 * std::max(std::fabs(a), std::fabs(b)));
                    }
                }
            }
        }
        // aplus_across.cvm: QIFUNC_p covariance block + banner.
        {
            const std::string ours_path = "aplus_across.cvm";
            const std::string ref_path = out_ref("ref_qifunc_aplus_across.cvm");
            const std::string ours = read_file(ours_path);
            const std::string ref = read_file(ref_path);
            CHECK(ours.find("# globalNfit = 8\n") != std::string::npos);
            CHECK(ref.find("# globalNfit = 8\n") != std::string::npos);
            int our_rows = 0, ref_rows = 0;
            const auto ours_m = read_indexed_matrix(ours_path, our_rows);
            const auto ref_m = read_indexed_matrix(ref_path, ref_rows);
            CHECK(our_rows == ref_rows);
            CHECK(ours_m.size() == ref_m.size());
            for (const auto& [key, ref_value] : ref_m) {
                CHECK(ours_m.count(key) == 1);
                const double got = ours_m.at(key);
                CHECK(std::fabs(got - ref_value)
                      <= 1.0e-12 * std::max(1.0e-12, std::fabs(ref_value)));
            }
        }
    }

    // --- nestlike meta files ----------------------------------------------
    testkit::section("tnred.meta / tnred_subtract.meta (-writeres)");
    {
        TimingModel model = read_par_file(golden("g6_nestlike", "nestlike.par"));
        const TimFile tim = read_tim_file(golden("g6_nestlike", "nestlike.tim"));
        TempCwd cwd;
        fit_iteration(model, tim.toas, nullptr, true);
        CHECK(read_file("tnred.meta") == read_file(out_ref("ref_nestlike_tnred.meta")));
        CHECK(read_file("tnred_subtract.meta")
              == read_file(out_ref("ref_nestlike_tnred_subtract.meta")));
    }

    testkit::section("tnreddm.meta / tnreddm_subtract.meta (fitted DM)");
    {
        TimingModel model = read_par_file(out_ref("nestlike_dm_fit.par"));
        const TimFile tim = read_tim_file(golden("g6_nestlike", "nestlike.tim"));
        TempCwd cwd;
        fit_iteration(model, tim.toas, nullptr, true);
        CHECK(read_file("tnreddm.meta")
              == read_file(out_ref("ref_nestlike_dm_tnreddm.meta")));
        CHECK(read_file("tnreddm_subtract.meta")
              == read_file(out_ref("ref_nestlike_dm_tnreddm_subtract.meta")));
    }

    testkit::section("tnred.meta / tnreddm.meta / tnred_subtract.meta (TNChrom)");
    {
        TimingModel model = read_par_file(golden("g6_tnfam", "chrom.par"));
        const TimFile tim = read_tim_file(golden("g6_tnfam", "coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        TempCwd cwd;
        fit_iteration(model, tim.toas, ephemeris.get(), true);
        CHECK(read_file("tnred.meta") == read_file(out_ref("ref_chrom_tnred.meta")));
        CHECK(read_file("tnreddm.meta") == read_file(out_ref("ref_chrom_tnreddm.meta")));
        CHECK(read_file("tnred_subtract.meta")
              == read_file(out_ref("ref_chrom_tnred_subtract.meta")));
    }

    testkit::section("swgp.meta (-writeres SWGP metadata)");
    {
        TimingModel model = read_par_file(golden("g6_tnfam", "swgp.par"));
        const TimFile tim = read_tim_file(golden("g6_tnfam", "coe.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        TempCwd cwd;
        fit_iteration(model, tim.toas, ephemeris.get(), true);
        CHECK(read_file("swgp.meta") == read_file(out_ref("ref_swgp.meta")));
    }

    testkit::section("tnredcm_subtract.meta (fitted CM chromatic projection)");
    {
        TimingModel model = read_par_file(out_ref("chrom_cm_zero.par"));
        const TimFile tim = read_tim_file(golden("g6_cm", "cm.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        TempCwd cwd;
        fit_iteration(model, tim.toas, ephemeris.get(), true);
        CHECK(read_file("tnredcm_subtract.meta")
              == read_file(out_ref("ref_chrom_cm_zero_tnredcm_subtract.meta")));
    }

    // --- diagnostics: cvm.matrix reference golden -------------------------
    testkit::section("-debug cvm.matrix vs tempo2 reference (qif_pc_fit)");
    {
        TimingModel model = read_par_file(golden("g6_quad", "qif_pc_fit.par"));
        const TimFile tim = read_tim_file(golden("g6_quad", "quad.tim"));
        const std::unique_ptr<Ephemeris> ephemeris = open_ephemeris(model);
        const std::vector<ToaCache> caches =
            compute_residuals(model, tim.toas, ephemeris.get());
        const DesignMatrix design = build_design_matrix(model, tim.toas, caches);
        const DesignMatrix whitened = whiten_design_diagonal(design);
        const FitSolution solution = solve_least_squares_svd(design, true);
        TempCwd cwd;
        write_fit_diagnostic_files(design, whitened, solution, true);
        auto read_lower = [](const std::string& path) {
            std::vector<std::vector<double>> rows;
            std::ifstream in(path);
            std::string line;
            while (std::getline(in, line)) {
                std::istringstream stream(line);
                std::vector<double> row;
                double value = 0;
                while (stream >> value) {
                    row.push_back(value);
                }
                if (!row.empty()) {
                    rows.push_back(row);
                }
            }
            return rows;
        };
        const auto ours = read_lower("cvm.matrix");
        const auto ref = read_lower(out_ref("ref_qif_pc_fit_cvm.matrix"));
        CHECK(!ref.empty());
        CHECK(ours.size() == ref.size());
        for (std::size_t i = 0; i < ref.size() && i < ours.size(); ++i) {
            CHECK(ours[i].size() == ref[i].size());
            for (std::size_t j = 0; j < ref[i].size() && j < ours[i].size(); ++j) {
                CHECK(std::fabs(ours[i][j] - ref[i][j]) <= 1.0e-5);
            }
        }
        // The same -writeres/-debug block writes the augmented design/RHS.
        CHECK(!read_file("adesign.matrix").empty());
        CHECK(!read_file("awhite.res").empty());
    }

    const int status = testkit::report("test_outputs");
    return status;
}
