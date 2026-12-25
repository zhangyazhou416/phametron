// Side output files from TEMPO2's textOutput.C — see
// include/phametron/fit/output_files.hpp.

#include "phametron/fit/output_files.hpp"

#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/timing_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace phametron {

namespace {

double value_at(const std::vector<long_double>& values, std::size_t index)
{
    return index < values.size() ? static_cast<double>(values[index]) : 0.0;
}

double weight_at(const std::vector<long_double>& weights, std::size_t index)
{
    // Parser default (readParfile.C:1189/1193/1576) is 1.0 whenever
    // computeConstraintWeights has not run.
    return index < weights.size() ? static_cast<double>(weights[index]) : 1.0;
}

} // namespace

void write_parameter_table_outputs(const TimingModel& model)
{
    // --- ifunc.dat (textOutput.C:598-614): SIFUNC gate, `%.2f %.10g %.10g
    // %.3f` (T, V, E, ifunc_weights) ---
    const ParameterValue* ifunc = model.find_parameter("IFUNC");
    if (ifunc != nullptr && ifunc->is_set) {
        const IfuncState& table = model.ifunc_table();
        if (std::FILE* out = std::fopen("ifunc.dat", "w")) {
            for (std::size_t i = 0; i < table.t.size(); ++i) {
                std::fprintf(out,
                             "%.2f %.10g %.10g %.3f\n",
                             value_at(table.t, i),
                             value_at(table.v, i),
                             value_at(table.e, i),
                             weight_at(table.weights, i));
            }
            std::fclose(out);
        }
    }

    // --- clockOffset.dat (textOutput.C:581-596): STEL_CLK_OFFS gate,
    // `%.2f %.10g %.10g` ---
    const ParameterValue* clk_offs = model.find_parameter("CLK_OFFS");
    if (clk_offs != nullptr && clk_offs->is_set) {
        const IfuncState& table = model.clk_offs_table();
        if (std::FILE* out = std::fopen("clockOffset.dat", "w")) {
            for (std::size_t i = 0; i < table.t.size(); ++i) {
                std::fprintf(out,
                             "%.2f %.10g %.10g\n",
                             value_at(table.t, i),
                             value_at(table.v, i),
                             value_at(table.e, i));
            }
            std::fclose(out);
        }
    }

    // --- telescopeXYZ.dat (textOutput.C:616-633): TEL_DX gate, loop
    // i < nTelDX over the X table (T, Xv, Xe, Yv, Ye, Zv, Ze) ---
    const ParameterValue* tel_dx = model.find_parameter("TEL_DX");
    if (tel_dx != nullptr && tel_dx->is_set) {
        const TelOffsetsState& tables = model.tel_offsets();
        if (std::FILE* out = std::fopen("telescopeXYZ.dat", "w")) {
            for (std::size_t i = 0; i < tables.dx.t.size(); ++i) {
                std::fprintf(out,
                             "%.2f %.10g %.10g %.10g %.10g %.10g %.10g\n",
                             value_at(tables.dx.t, i),
                             value_at(tables.dx.v, i),
                             value_at(tables.dx.e, i),
                             value_at(tables.dy.v, i),
                             value_at(tables.dy.e, i),
                             value_at(tables.dz.v, i),
                             value_at(tables.dz.e, i));
            }
            std::fclose(out);
        }
    }

    // --- <PSR>.dm / <PSR>.cm (textOutput.C:539-575): DMMODEL gate,
    // `% 7.1f % 15.7g % 15.7g % 7.4f` (MJD, value, error, weight) ---
    const ParameterValue* dmmodel = model.find_parameter("DMMODEL");
    if (dmmodel != nullptr && dmmodel->is_set) {
        const DmoffsState& table = model.dmoffs_table();
        const std::string base = model.config().pulsar_name;
        if (std::FILE* out = std::fopen((base + ".dm").c_str(), "w")) {
            for (std::size_t i = 0; i < table.dm_mjd.size(); ++i) {
                std::fprintf(out,
                             "% 7.1f % 15.7g % 15.7g % 7.4f\n",
                             value_at(table.dm_mjd, i),
                             value_at(table.dm, i),
                             value_at(table.e_dm, i),
                             weight_at(table.dm_weights, i));
            }
            std::fclose(out);
        }
        if (std::FILE* out = std::fopen((base + ".cm").c_str(), "w")) {
            for (std::size_t i = 0; i < table.cm_mjd.size(); ++i) {
                std::fprintf(out,
                             "% 7.1f % 15.7g % 15.7g % 7.4f\n",
                             value_at(table.cm_mjd, i),
                             value_at(table.cm, i),
                             value_at(table.e_cm, i),
                             weight_at(table.cm_weights, i));
            }
            std::fclose(out);
        }
    }
}

void write_global_covariance_outputs(const TimingModel& lead_model,
                                     const GlobalFitSolution& global)
{
    const std::size_t n = global.columns.size();
    const FitSolution& solution = global.solution;
    if (n == 0 || solution.covariance.size() < n * n) {
        return;
    }
    const std::vector<double>& covar = solution.covariance;

    // --- global_covar.cvm (textOutput.C:1163-1200): normalize by the
    // square-root diagonals (nan when either diagonal is 0), blank line
    // after every row, then the `# jj indexParam indexCounter label psr`
    // headers. ---
    if (std::FILE* out = std::fopen("global_covar.cvm", "w")) {
        for (std::size_t ii = 0; ii < n; ++ii) {
            for (std::size_t jj = 0; jj < n; ++jj) {
                const double cii = covar[ii * n + ii];
                const double cjj = covar[jj * n + jj];
                if (cii == 0.0 || cjj == 0.0) {
                    std::fprintf(out, "%zu %zu nan\n", ii, jj);
                } else {
                    std::fprintf(out,
                                 "%zu %zu %g\n",
                                 ii,
                                 jj,
                                 covar[ii * n + jj] / std::sqrt(cii * cjj));
                }
            }
            std::fprintf(out, "\n");
        }
        for (std::size_t jj = 0; jj < n; ++jj) {
            const GlobalFitColumn& column = global.columns[jj];
            std::fprintf(out,
                         "# %zu %d %d %s %s\n",
                         jj,
                         column.index_param,
                         column.counter,
                         column.label.c_str(),
                         column.is_global ? "GLOBAL" : column.pulsar_name.c_str());
        }
        std::fclose(out);
    }

    // --- aplus_across.cvm (textOutput.C:1206-1223): written when the lead
    // pulsar carries QIFUNC_p or QIFUNC_c; every (ii, jj) pair whose solve
    // columns are QIFUNC_p/c entries with the raw covariance, then the
    // `# globalNfit = totalGlobalParams` banner. ---
    const ParameterValue* qif_p = lead_model.find_parameter("QIFUNC_p");
    const ParameterValue* qif_c = lead_model.find_parameter("QIFUNC_c");
    const bool has_qifunc =
        (qif_p != nullptr && qif_p->is_set) || (qif_c != nullptr && qif_c->is_set);
    if (!has_qifunc) {
        return;
    }
    auto is_qifunc_column = [&](std::size_t index) {
        const std::string& label = global.columns[index].label;
        return label == "param_quad_ifunc_p" || label == "param_quad_ifunc_c";
    };
    if (std::FILE* out = std::fopen("aplus_across.cvm", "w")) {
        for (std::size_t ii = 0; ii < n; ++ii) {
            if (!is_qifunc_column(ii)) {
                continue;
            }
            for (std::size_t jj = 0; jj < n; ++jj) {
                if (!is_qifunc_column(jj)) {
                    continue;
                }
                std::fprintf(out, "%zu %zu %.15g\n", ii, jj, covar[ii * n + jj]);
            }
        }
        std::fprintf(out, "# globalNfit = %zu\n", n);
        std::fclose(out);
    }
}

} // namespace phametron
