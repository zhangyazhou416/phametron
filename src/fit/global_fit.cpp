// Multi-model (-global) fit assembly — t2fit.C:356-534 verbatim in shape:
// the solve matrix orders columns [globals, model-0 locals, model-1
// locals, ...], rows concatenate the per-model blocks (each whitened by
// its own errors; constraint rows appended raw after all data rows), and
// one long-double SVD solves the whole augmented system. The caller then
// detangles the estimates per model through model_column_map.

#include "phametron/fit/fitter.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>

namespace phametron {

GlobalFitSolution solve_global_fit(const std::vector<DesignMatrix>& designs,
                                   bool rescale_by_chisq,
                                   char robust,
                                   const std::vector<std::string>& pulsar_names)
{
    if (designs.empty()) {
        PHAMETRON_THROW(InvalidState, "global fit: no models");
    }

    const std::size_t n_globals =
        std::count_if(designs[0].columns.begin(),
                      designs[0].columns.end(),
                      [](const FitColumn& column) { return column.is_global; });
    if (n_globals == 0) {
        PHAMETRON_THROW(InvalidState, "global fit: no global columns in the lead model");
    }

    GlobalFitSolution result;
    result.model_column_map.resize(designs.size());

    // Whitened blocks: data rows divide by their own model's errors;
    // constraint rows pass through raw.
    std::vector<std::vector<std::vector<long double>>> whitened_columns(designs.size());
    std::vector<std::vector<long double>> whitened_residuals(designs.size());
    std::vector<std::vector<std::vector<long double>>> whitened_constraints(
        designs.size());
    std::vector<std::vector<long double>> constraint_values(designs.size());

    std::size_t total_rows = 0;
    std::size_t total_locals = 0;
    std::size_t total_constraints = 0;
    for (std::size_t m = 0; m < designs.size(); ++m) {
        const DesignMatrix& design = designs[m];
        const std::size_t rows = design.residuals.size();
        const std::size_t data_rows = design.data_row_count();
        const std::size_t nparams = design.columns.size();
        if (nparams < n_globals) {
            PHAMETRON_THROW(InvalidState,
                            "global fit: model {} has fewer columns than globals",
                            m);
        }
        const std::size_t n_locals = nparams - n_globals;
        total_rows += rows;
        total_locals += n_locals;
        total_constraints += rows - data_rows;

        whitened_columns[m].resize(nparams, std::vector<long double>(data_rows, 0.0L));
        whitened_residuals[m].assign(data_rows, 0.0L);
        for (std::size_t i = 0; i < data_rows; ++i) {
            const long_double error_i = design.errors[i];
            whitened_residuals[m][i] = design.residuals[i] / error_i;
            for (std::size_t j = 0; j < nparams; ++j) {
                whitened_columns[m][j][i] = design.columns[j].values[i] / error_i;
            }
        }
        for (std::size_t i = data_rows; i < rows; ++i) {
            whitened_constraints[m].push_back({});
            constraint_values[m].push_back(design.residuals[i]);
            for (std::size_t j = 0; j < nparams; ++j) {
                whitened_constraints[m].back().push_back(design.columns[j].values[i]);
            }
        }
    }

    const std::size_t total_params = n_globals + total_locals;
    const std::size_t n_data = total_rows - total_constraints;

    // Assembled solve system (globals first, then each model's locals).
    std::vector<std::vector<long double>> a(total_rows,
                                            std::vector<long_double>(total_params, 0.0L));
    std::vector<long double> b(total_rows, 0.0L);

    std::size_t row_offset = 0;
    std::size_t col_offset = n_globals;
    for (std::size_t m = 0; m < designs.size(); ++m) {
        const DesignMatrix& design = designs[m];
        const std::size_t data_rows = design.data_row_count();
        const std::size_t n_locals = design.columns.size() - n_globals;
        result.model_column_map[m].resize(design.columns.size());

        for (std::size_t j = 0; j < n_locals; ++j) {
            result.model_column_map[m][j] = col_offset + j;
        }
        for (std::size_t c = 0; c < n_globals; ++c) {
            result.model_column_map[m][n_locals + c] = c;
        }

        for (std::size_t i = 0; i < data_rows; ++i) {
            for (std::size_t j = 0; j < n_locals; ++j) {
                a[row_offset + i][col_offset + j] = whitened_columns[m][j][i];
            }
            for (std::size_t c = 0; c < n_globals; ++c) {
                a[row_offset + i][c] = whitened_columns[m][n_locals + c][i];
            }
            b[row_offset + i] = whitened_residuals[m][i];
        }
        row_offset += data_rows;
        col_offset += n_locals;
    }

    // Constraint rows: after ALL data rows, per model, with the same
    // column mapping (t2fit.C:424-440).
    std::size_t constraint_offset = n_data;
    std::size_t constraint_col_offset = n_globals;
    for (std::size_t m = 0; m < designs.size(); ++m) {
        const DesignMatrix& design = designs[m];
        const std::size_t data_rows = design.data_row_count();
        const std::size_t n_locals = design.columns.size() - n_globals;
        for (std::size_t i = 0; i < whitened_constraints[m].size(); ++i) {
            const std::size_t r = constraint_offset + i;
            b[r] = constraint_values[m][i];
            const auto& row_values = whitened_constraints[m][i];
            for (std::size_t j = 0; j < n_locals; ++j) {
                a[r][constraint_col_offset + j] = row_values[j];
            }
            for (std::size_t c = 0; c < n_globals; ++c) {
                a[r][c] = row_values[n_locals + c];
            }
        }
        constraint_offset += whitened_constraints[m].size();
        constraint_col_offset += n_locals;
    }

    // Solve through the shared long-double SVD (data rows pre-whitened, so
    // the errors are all 1; constraint rows sit beyond data_rows).
    DesignMatrix assembled;
    assembled.residuals = std::vector<double>(b.begin(), b.end());
    assembled.errors.assign(total_rows, 1.0);
    assembled.data_rows = n_data;
    assembled.x_days.resize(total_rows, 0.0);
    assembled.observation_indices.resize(total_rows, 0);
    const char* global_prefix = "G:";
    std::size_t col = 0;
    for (std::size_t c = 0; c < n_globals; ++c) {
        FitColumn column;
        column.parameter_name = std::string(global_prefix) + std::to_string(c);
        column.is_global = true;
        column.values.resize(total_rows);
        for (std::size_t i = 0; i < total_rows; ++i) {
            column.values[i] = static_cast<double>(a[i][c]);
        }
        assembled.columns.push_back(std::move(column));
        ++col;
    }
    for (std::size_t m = 0; m < designs.size(); ++m) {
        const std::size_t n_locals = designs[m].columns.size() - n_globals;
        for (std::size_t j = 0; j < n_locals; ++j) {
            FitColumn column;
            column.parameter_name =
                "M" + std::to_string(m) + ":" + designs[m].columns[j].parameter_name;
            column.values.resize(total_rows);
            for (std::size_t i = 0; i < total_rows; ++i) {
                column.values[i] = static_cast<double>(a[i][col]);
            }
            assembled.columns.push_back(std::move(column));
            ++col;
        }
    }
    static_cast<void>(col);

    // psr[0].robust drives the global solve too (t2fit.C:484).
    result.solution = robust != 0 ? solve_least_squares_robust(assembled,
                                                               rescale_by_chisq,
                                                               SolverKind::Svd,
                                                               robust)
                                  : solve_least_squares_svd(assembled, rescale_by_chisq);

    // Solve-order column metadata for global_covar.cvm / aplus_across.cvm
    // (the reference's fitinfo.output.indexParam/indexCounter/indexPsr):
    // globals first (indexPsr == -1), then each model's locals.
    result.columns.reserve(total_params);
    {
        const std::size_t lead_locals = designs[0].columns.size() - n_globals;
        for (std::size_t c = 0; c < n_globals; ++c) {
            const FitColumnLabel label = fit_column_label(designs[0], lead_locals + c);
            result.columns.push_back(
                GlobalFitColumn{ label.label,
                                 reference_param_label_index(label.label),
                                 label.counter,
                                 true,
                                 std::string() });
        }
        for (std::size_t m = 0; m < designs.size(); ++m) {
            const std::size_t n_locals = designs[m].columns.size() - n_globals;
            const std::string pulsar_name =
                m < pulsar_names.size() ? pulsar_names[m] : std::string();
            for (std::size_t j = 0; j < n_locals; ++j) {
                const FitColumnLabel label = fit_column_label(designs[m], j);
                result.columns.push_back(
                    GlobalFitColumn{ label.label,
                                     reference_param_label_index(label.label),
                                     label.counter,
                                     false,
                                     pulsar_name });
            }
        }
    }
    return result;
}

} // namespace phametron
