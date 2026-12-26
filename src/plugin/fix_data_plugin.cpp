// TEMPO2 fixData plugin (plot 1 core port): per-flag white-noise structure
// function, EFAC table and fixData.tim, matching plugin/fixData_plug.C
// doPlugin1 / determine1dStructureFunction. The interactive/simulation
// plot modes (2/3), -summary simulation and PGPLOT display are not ported.

#include "builtin_plugins.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace phametron::plugin_builtins {

namespace {

const pham_toa_extras_v1* extras_of(const pham_dataset_v1* dataset)
{
    if (dataset == nullptr || dataset->struct_size < sizeof(pham_dataset_v1)) {
        return nullptr;
    }
    const pham_toa_extras_v1* extras = dataset->extras;
    if (extras == nullptr
        || extras->struct_size < static_cast<uint32_t>(sizeof(pham_toa_extras_v1))) {
        return nullptr;
    }
    return extras;
}

std::string normalized_flag(std::string name)
{
    if (!name.empty() && name[0] == '-') {
        name.erase(0, 1);
    }
    return name;
}

std::string
flag_value(const pham_toa_extras_v1* extras, uint32_t index, const std::string& wanted)
{
    if (extras == nullptr || extras->flag_offsets == nullptr
        || extras->flag_names == nullptr || extras->flag_values == nullptr) {
        return {};
    }
    const std::string target = normalized_flag(wanted);
    for (uint32_t k = extras->flag_offsets[index]; k < extras->flag_offsets[index + 1];
         ++k) {
        const char* name = extras->flag_names[k];
        const char* value = extras->flag_values[k];
        if (name != nullptr && value != nullptr && normalized_flag(name) == target) {
            return value;
        }
    }
    return {};
}

// TKremovePoly_f(x, y, n, 3): remove a quadratic (3-term polynomial) fitted
// without errors by unweighted least squares (reference uses SVD; the 3x3
// normal equations give the same solution for well-conditioned x spans).
void remove_poly(float* x, float* y, int n, int m)
{
    if (n <= 0 || m <= 0) {
        return;
    }
    std::vector<long double> normal(static_cast<std::size_t>(m * m), 0.0L);
    std::vector<long double> rhs(static_cast<std::size_t>(m), 0.0L);
    std::vector<long double> basis(static_cast<std::size_t>(m));
    for (int i = 0; i < n; ++i) {
        long double term = 1.0L;
        for (int k = 0; k < m; ++k) {
            basis[static_cast<std::size_t>(k)] = term;
            term *= static_cast<long double>(x[i]);
        }
        for (int r = 0; r < m; ++r) {
            rhs[static_cast<std::size_t>(r)] +=
                basis[static_cast<std::size_t>(r)] * static_cast<long double>(y[i]);
            for (int c = 0; c < m; ++c) {
                normal[static_cast<std::size_t>(r * m + c)] +=
                    basis[static_cast<std::size_t>(r)]
                    * basis[static_cast<std::size_t>(c)];
            }
        }
    }
    // Gaussian elimination with partial pivoting.
    std::vector<long double> coef(static_cast<std::size_t>(m), 0.0L);
    for (int col = 0; col < m; ++col) {
        int pivot = col;
        for (int r = col + 1; r < m; ++r) {
            if (std::fabs(normal[static_cast<std::size_t>(r * m + col)])
                > std::fabs(normal[static_cast<std::size_t>(pivot * m + col)])) {
                pivot = r;
            }
        }
        if (pivot != col) {
            for (int c = col; c < m; ++c) {
                std::swap(normal[static_cast<std::size_t>(col * m + c)],
                          normal[static_cast<std::size_t>(pivot * m + c)]);
            }
            std::swap(rhs[static_cast<std::size_t>(col)],
                      rhs[static_cast<std::size_t>(pivot)]);
        }
        const long double diag = normal[static_cast<std::size_t>(col * m + col)];
        if (diag == 0.0L) {
            continue;
        }
        for (int r = col + 1; r < m; ++r) {
            const long double factor =
                normal[static_cast<std::size_t>(r * m + col)] / diag;
            for (int c = col; c < m; ++c) {
                normal[static_cast<std::size_t>(r * m + c)] -=
                    factor * normal[static_cast<std::size_t>(col * m + c)];
            }
            rhs[static_cast<std::size_t>(r)] -=
                factor * rhs[static_cast<std::size_t>(col)];
        }
    }
    for (int r = m - 1; r >= 0; --r) {
        long double sum = rhs[static_cast<std::size_t>(r)];
        for (int c = r + 1; c < m; ++c) {
            sum -= normal[static_cast<std::size_t>(r * m + c)]
                   * coef[static_cast<std::size_t>(c)];
        }
        const long double diag = normal[static_cast<std::size_t>(r * m + r)];
        coef[static_cast<std::size_t>(r)] = diag != 0.0L ? sum / diag : 0.0L;
    }
    for (int i = 0; i < n; ++i) {
        long double term = 1.0L;
        long double value = 0.0L;
        for (int k = 0; k < m; ++k) {
            value += coef[static_cast<std::size_t>(k)] * term;
            term *= static_cast<long double>(x[i]);
        }
        y[i] = static_cast<float>(static_cast<double>(y[i]) - static_cast<double>(value));
    }
}

int structure_function(std::vector<float>& x,
                       std::vector<float>& y,
                       std::vector<float>& ye,
                       int day_gap,
                       double& errfac,
                       double& mvsf,
                       double& mverr)
{
    const int nn = static_cast<int>(x.size());
    bool changed = true;
    do {
        changed = false;
        for (int i = 0; i < nn - 1; ++i) {
            if (x[static_cast<std::size_t>(i + 1)] < x[static_cast<std::size_t>(i)]) {
                const float tt1 = x[static_cast<std::size_t>(i + 1)];
                const float tt2 = y[static_cast<std::size_t>(i + 1)];
                const float tt3 = ye[static_cast<std::size_t>(i + 1)];
                x[static_cast<std::size_t>(i + 1)] = x[static_cast<std::size_t>(i)];
                y[static_cast<std::size_t>(i + 1)] = y[static_cast<std::size_t>(i)];
                ye[static_cast<std::size_t>(i + 1)] = ye[static_cast<std::size_t>(i)];
                x[static_cast<std::size_t>(i)] = tt1;
                y[static_cast<std::size_t>(i)] = tt2;
                ye[static_cast<std::size_t>(i)] = tt3;
                changed = true;
            }
        }
    } while (changed);

    double sf = 0.0;
    double verr = 0.0;
    int n = 0;
    for (int i = 0; i < nn; ++i) {
        verr += std::pow(static_cast<double>(ye[static_cast<std::size_t>(i)]), 2);
    }
    for (int i = 0; i < nn; ++i) {
        for (int j = i + 1; j < nn; ++j) {
            if (std::fabs(x[static_cast<std::size_t>(i)] - x[static_cast<std::size_t>(j)])
                < static_cast<float>(day_gap)) {
                const double diff = static_cast<double>(y[static_cast<std::size_t>(i)])
                                    - static_cast<double>(y[static_cast<std::size_t>(j)]);
                sf += diff * diff;
                ++n;
            } else {
                i += (j - i - 1);
                break;
            }
        }
    }
    if (n == 0 || nn == 0) {
        errfac = std::nan("");
        mvsf = std::nan("");
        mverr = nn > 0 ? verr / nn : std::nan("");
        return n;
    }
    errfac =
        std::sqrt(0.5 * sf / static_cast<double>(n) / (verr / static_cast<double>(nn)));
    mvsf = 0.5 * sf / static_cast<double>(n);
    mverr = verr / static_cast<double>(nn);
    return n;
}

int run_fix_data(const pham_host_v1* host,
                 const pham_dataset_v1* dataset,
                 const char* output_dir)
{
    if (host == nullptr || dataset == nullptr) {
        return 1;
    }
    std::string flag = "-f";
    bool remove_quad = false;
    int plot = 1;
    int day_gap = 1;
    bool summary = false;
    const int argc = host->argc;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        auto next = [&]() -> const char* {
            if (i + 1 >= argc || host->argv[i + 1] == nullptr) {
                return nullptr;
            }
            return host->argv[++i];
        };
        if (std::strcmp(arg, "-f") == 0) {
            next();
            next();
        } else if (std::strcmp(arg, "-flag") == 0) {
            if (const char* value = next()) {
                flag = value;
            }
        } else if (std::strcmp(arg, "-removeQuad") == 0) {
            remove_quad = true;
        } else if (std::strcmp(arg, "-plot") == 0) {
            if (const char* value = next()) {
                plot = std::atoi(value);
            }
        } else if (std::strcmp(arg, "-daygap") == 0) {
            if (const char* value = next()) {
                day_gap = std::atoi(value);
            }
        } else if (std::strcmp(arg, "-summary") == 0) {
            summary = true;
        } else if (std::strcmp(arg, "-h") == 0) {
            std::printf("fixData: -flag <flag> [-plot 1] [-removeQuad] "
                        "[-daygap <days>] [-script]\n");
            return 0;
        }
        // -script, -errstep, -dstep, -numits, -gwamp, -alpha, -plotout are
        // parsed/accepted for CLI compatibility; PGPLOT/simulation parts are
        // not implemented in this port.
    }
    if (summary) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "fixData: -summary is not supported in this port");
        }
        return 2;
    }
    if (plot != 1) {
        if (host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "fixData: only -plot 1 is supported in this port");
        }
        return 2;
    }
    const uint32_t n = dataset->n_toas;
    const pham_toa_extras_v1* extras = extras_of(dataset);
    double pepoch = 0.0;
    if (host->get_parameter != nullptr) {
        pham_parameter_v1 parameter{};
        if (host->get_parameter(host->parameter_user_data, "PEPOCH", &parameter) != 0) {
            pepoch = static_cast<double>(parameter.value);
        }
    }
    auto sat_at = [&](uint32_t i) -> double {
        if (extras != nullptr && extras->sat_mjd != nullptr) {
            return static_cast<double>(extras->sat_mjd[i]);
        }
        return dataset->sat_mjd != nullptr ? dataset->sat_mjd[i] : 0.0;
    };
    auto error_at = [&](uint32_t i) -> double {
        if (extras != nullptr && extras->error_seconds != nullptr) {
            return extras->error_seconds[i];
        }
        return dataset->error_seconds != nullptr ? dataset->error_seconds[i] : 0.0;
    };
    auto residual_at = [&](uint32_t i) -> double {
        if (extras != nullptr && extras->residual_seconds != nullptr) {
            return static_cast<double>(extras->residual_seconds[i]);
        }
        return dataset->residual_seconds != nullptr ? dataset->residual_seconds[i] : 0.0;
    };

    std::vector<std::string> flag_values;
    for (uint32_t i = 0; i < n; ++i) {
        if (dataset->deleted != nullptr && dataset->deleted[i] != 0) {
            continue;
        }
        const std::string value = flag_value(extras, i, flag);
        if (value.empty()) {
            continue;
        }
        if (std::find(flag_values.begin(), flag_values.end(), value)
            == flag_values.end()) {
            flag_values.push_back(value);
        }
    }

    std::printf("------------------------------------------------------------------------"
                "------\n");
    std::printf("%-15s %5s %6s %7s %8s %8s %8s %8s %5s\n",
                "Data set",
                "Npts",
                "Span",
                "Npts sf",
                "W. Var",
                "M. err^2",
                "W. RMS",
                "M. err",
                "EFAC");
    std::printf("%-15s %5s %6s %7s %8s %8s %8s %8s %5s\n",
                "",
                "",
                "(d)",
                "",
                "(s^2)",
                "(s^2)",
                "(s)",
                "(s)",
                "");
    std::printf("------------------------------------------------------------------------"
                "------\n");
    std::vector<double> errfacs(flag_values.size(), 0.0);
    for (std::size_t j = 0; j < flag_values.size(); ++j) {
        std::vector<float> fx;
        std::vector<float> fy;
        std::vector<float> yy;
        std::vector<float> ye;
        for (uint32_t i = 0; i < n; ++i) {
            const std::string value = flag_value(extras, i, flag);
            if (value != flag_values[j]) {
                continue;
            }
            fx.push_back(static_cast<float>(sat_at(i) - pepoch));
            yy.push_back(static_cast<float>(residual_at(i)));
            ye.push_back(static_cast<float>(error_at(i)));
        }
        const int count = static_cast<int>(fx.size());
        float min_x = count > 0 ? fx[0] : 0.0f;
        float max_x = count > 0 ? fx[0] : 0.0f;
        for (int i = 1; i < count; ++i) {
            min_x = std::min(min_x, fx[static_cast<std::size_t>(i)]);
            max_x = std::max(max_x, fx[static_cast<std::size_t>(i)]);
        }
        const float span = max_x - min_x;
        fy.resize(static_cast<std::size_t>(count));
        for (int i = 0; i < count; ++i) {
            fy[static_cast<std::size_t>(i)] = yy[static_cast<std::size_t>(i)];
        }
        if (remove_quad) {
            remove_poly(fx.data(), yy.data(), count, 3);
            remove_poly(fx.data(), fy.data(), count, 3);
        }
        double vsf = 0.0;
        double mverr = 0.0;
        double errfac = 0.0;
        const int npts_sf = structure_function(fx, yy, ye, day_gap, errfac, vsf, mverr);
        errfacs[j] = errfac;
        std::printf("%-15s %5d %6d %7d %8.2e %8.2e %8.2e %8.2e %5.2f \n",
                    flag_values[j].c_str(),
                    count,
                    static_cast<int>(span),
                    npts_sf,
                    vsf,
                    mverr,
                    std::sqrt(vsf),
                    std::sqrt(mverr),
                    errfac);
    }
    std::printf("------------------------------------------------------------------------"
                "------\n");

    // writeTim("fixData.tim", psr, "tempo2") via the host TIM writer.
    if (host->write_tim_edited != nullptr) {
        std::string path =
            (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
        if (path.back() != '/' && path.back() != '\\') {
            path.push_back('/');
        }
        path += "fixData.tim";
        host->write_tim_edited(host->tim_edited_user_data,
                               path.c_str(),
                               nullptr,
                               0,
                               nullptr,
                               0,
                               nullptr,
                               0);
    }
    for (std::size_t j = 0; j < flag_values.size(); ++j) {
        std::printf("T2EFAC %s %s %5.2f\n",
                    flag.c_str(),
                    flag_values[j].c_str(),
                    errfacs[j]);
    }
    std::printf("------------------------------------------------------------------------"
                "------\n");
    return 0;
}

const pham_plugin_v1 kFixDataPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "fixData",
    "1.0.0",
    "per-flag white-noise structure function / EFAC table + fixData.tim (plot 1 core "
    "port)",
    run_fix_data,
    nullptr,
};

} // namespace

const pham_plugin_v1& fix_data_descriptor() { return kFixDataPlugin; }

} // namespace phametron::plugin_builtins
