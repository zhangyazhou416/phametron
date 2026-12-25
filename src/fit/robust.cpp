// Robust least-squares reweighting — faithful port of TEMPO2 TKrobust.C.
//
// Selected by the par keyword ROBUST <mode> (readParfile.C:177-187):
//   'H'  Huber      (default fallback for unknown non-'0' modes)
//   'B'  Bisquare
//   'W'  Welsch
//   '0'  disabled (robust == 0)
// (The header comment names 'R' for Hampel, but the reference switch has no
// 'R' branch — any other mode logs "Robust type ... not supported. (fall
// back to huber!)" and uses Huber; replicated.)
//
// Algorithm (Wang, Keith, Stappers & Zheng 2016, as implemented in
// TKrobust.C):
//   1. Iterate: solve the standard (whitened) least-squares, compute the
//      residuals from the *original* whitened data/design, estimate the
//      robust scale sigma = median(|resid|)/0.6745. After the first pass
//      the Huber weights at the current sigma are applied before solving.
//      Stop when |sigma_old - sigma| <= 1e-5 (or after 16 iterations).
//   2. Final: reweight the whitened system with the selected weight
//      function at the converged sigma and solve once more.
//   3. robust_chisq = sigma^2 * ndata^2 * sum_phi_sq / sum_dphi^2;
//      uncertainties = sqrt(diag(cvm_loop) * (rescale ? robust_chisq/nfree : 1));
//      the reported covariance is the FIRST plain-LS cvm (cvm_ls).
//
// Faithful-reference quirk (TKrobust.C final call passes the caller's Ocvm
// instead of the local cvm matrix): in the reference the final reweighted
// solve writes its covariance straight to Ocvm (psr.covar) and its raw error
// to e, but the outer routine then overwrites both: Ocvm := cvm_ls and
// e[i] := sqrt(cvm[i][i] * ecorrect), where the outer `cvm` still holds the
// covariance of the LAST ITERATION OF THE HUBER LOOP (not the final
// robust-weight solve). Hence the reported errors do not depend on the
// robust weight family (they are the Huber-loop covariance at converged
// sigma, rescaled by the type-specific robust_chisq), while the parameter
// estimates do. Replicated exactly.

#include "phametron/fit/fitter.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace phametron {

namespace {

double median_of(std::vector<double> values)
{
    // TKfindMedian_d: sort ascending; even count -> mean of the two middle.
    std::sort(values.begin(), values.end());
    const std::size_t count = values.size();
    if (count == 0) {
        return 0.0;
    }
    if (count % 2 == 0) {
        return (values[count / 2 - 1] + values[count / 2]) / 2.0;
    }
    return values[(count - 1) / 2];
}

struct ReweightTotals {
    double sum_phi_sq = 0.0;
    double sum_dphi = 0.0;
};

// The reweight helpers divide resid[] by scale in place (as the reference
// does) and multiply the weighted data rows / design rows by the weight.
ReweightTotals reweight_huber(std::vector<double>& resid,
                              std::vector<double>& data,
                              std::vector<std::vector<double>>& columns,
                              double scale,
                              std::size_t ndata)
{
    const double c0 = 1.345;
    ReweightTotals totals;
    for (std::size_t idata = 0; idata < ndata; ++idata) {
        resid[idata] /= scale;
        double weight = 0.0;
        if (std::fabs(resid[idata]) < c0) {
            // phi = r
            weight = 1.0;
            totals.sum_phi_sq += resid[idata] * resid[idata];
            totals.sum_dphi += 1.0;
        } else {
            // phi = c0
            weight = c0 / std::fabs(resid[idata]);
            totals.sum_phi_sq += c0 * c0;
            totals.sum_dphi += 0.0;
        }
        data[idata] *= weight;
        for (std::vector<double>& column : columns) {
            column[idata] *= weight;
        }
    }
    return totals;
}

ReweightTotals reweight_welsch(std::vector<double>& resid,
                               std::vector<double>& data,
                               std::vector<std::vector<double>>& columns,
                               double scale,
                               std::size_t ndata)
{
    const double aWelsch = 2.11;
    ReweightTotals totals;
    for (std::size_t idata = 0; idata < ndata; ++idata) {
        resid[idata] /= scale;
        // phi = a^2[1-exp(-(eta/a)^2)]; weight = 2a*exp(-r^2) (the
        // reference's exp(-pow(resid,2)) — verbatim).
        const double weight = 2 * aWelsch * std::exp(-std::pow(resid[idata], 2));
        totals.sum_phi_sq += std::pow(
            2 * aWelsch * resid[idata] * std::exp(-std::pow(resid[idata] / aWelsch, 2)),
            2);
        totals.sum_dphi += 2 * aWelsch * (1 - 2 * std::pow(resid[idata] / aWelsch, 2))
                           * std::exp(-std::pow(resid[idata] / aWelsch, 2));
        data[idata] *= weight;
        for (std::vector<double>& column : columns) {
            column[idata] *= weight;
        }
    }
    return totals;
}

ReweightTotals reweight_bisquare(std::vector<double>& resid,
                                 std::vector<double>& data,
                                 std::vector<std::vector<double>>& columns,
                                 double scale,
                                 std::size_t ndata)
{
    const double aBisquare = 4.685;
    ReweightTotals totals;
    for (std::size_t idata = 0; idata < ndata; ++idata) {
        resid[idata] /= scale;
        double weight = 0.0;
        if (std::fabs(resid[idata]) < aBisquare) {
            // phi = bisquare
            weight = std::pow(1 - std::pow(resid[idata] / aBisquare, 2), 2);
            totals.sum_phi_sq += std::pow(
                resid[idata] * std::pow(1 - std::pow(resid[idata] / aBisquare, 2), 2),
                2);
            totals.sum_dphi += (1 - 5 * std::pow(resid[idata] / aBisquare, 2))
                               * std::pow(1 - std::pow(resid[idata] / aBisquare, 2), 2);
        } else {
            // phi = 0
            weight = 0.0;
            totals.sum_phi_sq += 0.0;
            totals.sum_dphi += 0.0;
        }
        data[idata] *= weight;
        for (std::vector<double>& column : columns) {
            column[idata] *= weight;
        }
    }
    return totals;
}

} // namespace

FitSolution solve_least_squares_robust(const DesignMatrix& design,
                                       bool rescale_by_chisq,
                                       SolverKind kind,
                                       char robust_mode)
{
    PHAMETRON_LOG_INFO("fit", "Doing robust fit!");

    const std::size_t ndata = design.data_row_count();
    const std::size_t nrows = design.residuals.size();
    const std::size_t nconstraints = nrows - ndata;
    const std::size_t nparams = design.columns.size();

    // Whitened (data rows) / raw (constraint rows) copies — the reference's
    // white_data / white_designMatrix, which the reweighting scales.
    std::vector<double> white_data(nrows, 0.0);
    std::vector<std::vector<double>> white_design(nparams,
                                                  std::vector<double>(nrows, 0.0));
    for (std::size_t i = 0; i < ndata; ++i) {
        const double error_i = design.errors[i];
        white_data[i] = design.residuals[i] / error_i;
        for (std::size_t k = 0; k < nparams; ++k) {
            white_design[k][i] = design.columns[k].values[i] / error_i;
        }
    }
    for (std::size_t i = ndata; i < nrows; ++i) {
        white_data[i] = design.residuals[i];
        for (std::size_t k = 0; k < nparams; ++k) {
            white_design[k][i] = design.columns[k].values[i];
        }
    }

    // Solve the already-whitened system through the ordinary solver
    // (errors = 1 so the diagonal whitening is the identity; rescale is
    // handled by the caller — TKfit reports e rescaled by the robust chisq).
    const auto solve_white = [&](const std::vector<double>& data,
                                 const std::vector<std::vector<double>>& columns) {
        DesignMatrix m;
        m.data_rows = design.data_rows;
        m.residuals = data;
        m.errors.assign(nrows, 1.0);
        m.x_days = design.x_days;
        m.observation_indices = design.observation_indices;
        m.columns.resize(nparams);
        for (std::size_t k = 0; k < nparams; ++k) {
            m.columns[k].parameter_name = design.columns[k].parameter_name;
            m.columns[k].element = design.columns[k].element;
            m.columns[k].is_global = design.columns[k].is_global;
            m.columns[k].values = columns[k];
        }
        return solve_least_squares(m, false, kind);
    };

    std::vector<double> resid(ndata, 0.0);
    std::vector<double> abs_resid(ndata, 0.0);
    std::vector<double> cvm_ls;   // the first plain-LS covariance (Ocvm)
    std::vector<double> cvm_loop; // covariance of the last Huber-loop solve
    double sigma = 1.0;
    double sigma_old = 0.0;
    bool first = true;
    int count = 0;

    while (std::fabs(sigma_old - sigma) > 1e-5) {
        std::vector<double> modified_data = white_data;
        std::vector<std::vector<double>> modified_design = white_design;
        if (!first) {
            // After the first pass, apply the Huber weights at the current
            // sigma (the reference's intermediate reweighting uses Huber
            // regardless of the selected mode).
            (void)reweight_huber(resid, modified_data, modified_design, sigma, ndata);
        }
        const FitSolution solution = solve_white(modified_data, modified_design);
        if (first) {
            cvm_ls = solution.covariance;
            first = false;
        }
        // The reference's outer `cvm` matrix receives the loop-solve
        // covariance through Ocvm on every iteration and is never touched
        // by the final robust-weight call (which writes straight into the
        // caller's psr.covar instead). Keep it for the error column below.
        cvm_loop = solution.covariance;

        for (std::size_t j = 0; j < ndata; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < nparams && k < solution.updates.size(); ++k) {
                sum += solution.updates[k] * white_design[k][j];
            }
            resid[j] = white_data[j] - sum;
            abs_resid[j] = std::fabs(resid[j]);
        }
        const double mad = median_of(abs_resid);
        sigma_old = sigma;
        sigma = mad / 0.6745;
        count += 1;
        if (count > 16) {
            PHAMETRON_LOG_WARN(
                "fit",
                "Warning, robust fit did not converge after 16 iterations, aborting...");
            break;
        }
    }

    // Final fit with the selected weight function at the converged sigma.
    std::vector<double> modified_data = white_data;
    std::vector<std::vector<double>> modified_design = white_design;
    ReweightTotals totals;
    switch (robust_mode) {
    case 'H':
        totals = reweight_huber(resid, modified_data, modified_design, sigma, ndata);
        break;
    case 'B':
        totals = reweight_bisquare(resid, modified_data, modified_design, sigma, ndata);
        break;
    case 'W':
        totals = reweight_welsch(resid, modified_data, modified_design, sigma, ndata);
        break;
    default:
        PHAMETRON_LOG_WARN("fit",
                           "Robust type '{}' not supported. (fall back to huber!)",
                           robust_mode);
        totals = reweight_huber(resid, modified_data, modified_design, sigma, ndata);
        break;
    }
    const FitSolution final_solution = solve_white(modified_data, modified_design);

    const double robust_chisq = sigma * sigma * static_cast<double>(ndata)
                                * static_cast<double>(ndata) * totals.sum_phi_sq
                                / (totals.sum_dphi * totals.sum_dphi);
    const double nfree =
        static_cast<double>(ndata + nconstraints) - static_cast<double>(nparams);
    // The reference reports e rescaled by robust_chisq/nfree itself; the
    // solver's own rescale is bypassed (rescale=false in solve_white).
    const double ecorrect = rescale_by_chisq ? robust_chisq / nfree : 1.0;

    FitSolution out;
    out.updates = final_solution.updates;
    out.uncertainties.resize(nparams, 0.0);
    const std::vector<double>& cvm_for_errors =
        cvm_loop.empty() ? final_solution.covariance : cvm_loop;
    for (std::size_t i = 0; i < nparams; ++i) {
        const double variance =
            (i < cvm_for_errors.size() && cvm_for_errors.size() >= nparams * nparams)
                ? cvm_for_errors[i * nparams + i]
                : 0.0;
        out.uncertainties[i] = std::sqrt(variance * ecorrect);
    }
    // Ocvm = cvm_ls (the first plain-LS covariance), reference quirk. In the
    // reference the final robust-weight solve writes its own covariance to
    // Ocvm (psr.covar) but the outer routine immediately overwrites that
    // with cvm_ls in the loop below — replicated here.
    out.covariance = cvm_ls;
    out.chi_squared = robust_chisq;
    out.ndata = static_cast<unsigned int>(ndata);
    out.nparams = static_cast<unsigned int>(nparams);
    return out;
}

} // namespace phametron
