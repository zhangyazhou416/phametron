// TEMPO2 matrix output plugin (covariance correlations), ported to the
// pure-C plugin ABI. Reads pham_fit_info_v1 from the dataset and writes to
// stdout with the reference's result modes:
//   -result 1  full lower-triangular correlation matrix (default)
//   -result 2  pairs with |correlation| > tol (default tol 0.9)
//   -result 3  correlations with the parameter named by -param

#include "builtin_plugins.hpp"

#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace phametron::plugin_builtins {

namespace {

const pham_fit_info_v1* fit_of(const pham_dataset_v1* dataset)
{
    if (dataset == nullptr || dataset->struct_size < sizeof(pham_dataset_v1)) {
        return nullptr;
    }
    const pham_fit_info_v1* fit = dataset->fit;
    if (fit == nullptr
        || fit->struct_size < static_cast<uint32_t>(sizeof(pham_fit_info_v1))) {
        return nullptr;
    }
    return fit;
}

bool iequals(const char* a, const std::string& b)
{
    if (a == nullptr) {
        return b.empty();
    }
    const std::size_t n = std::strlen(a);
    if (n != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::tolower(static_cast<unsigned char>(a[i]))
            != std::tolower(static_cast<unsigned char>(b[i]))) {
            return false;
        }
    }
    return true;
}

int run_matrix(const pham_host_v1* host, const pham_dataset_v1* dataset, const char*)
{
    if (dataset == nullptr) {
        return 1;
    }
    int result_type = 1;
    double tol = 0.9;
    std::string use_param;
    const int argc = host != nullptr ? host->argc : 0;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        if (std::strcmp(arg, "-result") == 0) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                std::sscanf(host->argv[++i], "%d", &result_type);
            }
        } else if (std::strcmp(arg, "-tol") == 0) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                std::sscanf(host->argv[++i], "%lf", &tol);
            }
        } else if (std::strcmp(arg, "-param") == 0) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                use_param = host->argv[++i];
            }
        }
    }

    const pham_fit_info_v1* fit = fit_of(dataset);
    if (fit == nullptr) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "matrix: no fit information available");
        }
        return 2;
    }

    const uint32_t n = fit->n_params;
    const double* cov = fit->covariance;
    auto label = [fit](uint32_t index) -> const char* {
        if (fit->labels == nullptr || index >= fit->n_params
            || fit->labels[index] == nullptr) {
            return "";
        }
        return fit->labels[index];
    };
    auto correlation = [cov, n](uint32_t i, uint32_t j) -> double {
        if (cov == nullptr) {
            return 0.0;
        }
        const double cii = cov[static_cast<std::size_t>(i) * n + i];
        const double cjj = cov[static_cast<std::size_t>(j) * n + j];
        return cov[static_cast<std::size_t>(i) * n + j] / std::sqrt(cii * cjj);
    };

    const char* pulsar = dataset->pulsar_name != nullptr ? dataset->pulsar_name : "";
    const bool has_batch =
        host != nullptr
        && host->struct_size >= static_cast<uint32_t>(offsetof(pham_host_v1, batch_count)
                                                      + sizeof(host->batch_count));
    const int32_t batch_index = has_batch ? host->batch_index : 0;
    const int32_t batch_count =
        has_batch ? (host->batch_count > 0 ? host->batch_count : 1) : 1;
    if (batch_index == 0) {
        std::printf("\n\n");
    }
    std::printf("Pulsar: %s\n", pulsar);
    std::printf("\n");
    std::printf("Number of parameters in the fit: %u\n", fit->n_params);
    std::printf("Number of data points in the fit: %u\n", fit->n_fit);
    std::printf("chisq of fit: %g\n", fit->chisq);
    const double reduced =
        static_cast<double>(fit->chisq) / static_cast<double>(fit->n_free);
    std::printf("reduced chisq of fit: %g\n", reduced);
    if (fit->n_global > 0) {
        std::printf("global params: %u (listed first)\n", fit->n_global);
    }
    std::printf("\n");

    if (result_type == 1) {
        std::printf("%-11s\t", "Param");
        for (uint32_t j = 0; j < n; ++j) {
            std::printf("%-11s\t", label(j));
        }
        std::printf("\n");
        for (uint32_t i = 0; i < n; ++i) {
            std::printf("%-11s\t", label(i));
            for (uint32_t j = 0; j <= i; ++j) {
                std::printf("%+10.8f\t", correlation(i, j));
            }
            std::printf("\n");
        }
    } else if (result_type == 2) {
        for (uint32_t i = 0; i < n; ++i) {
            for (uint32_t j = 0; j < i; ++j) {
                const double c = correlation(i, j);
                if (c > tol || c < -tol) {
                    std::printf("%s %s %+.8f\n", label(i), label(j), c);
                }
            }
        }
    } else if (result_type == 3) {
        int iuse = -1;
        for (uint32_t i = 0; i < n; ++i) {
            if (iequals(label(i), use_param)) {
                iuse = static_cast<int>(i);
            }
        }
        if (iuse != -1) {
            for (uint32_t j = 0; j < n; ++j) {
                const double c = correlation(static_cast<uint32_t>(iuse), j);
                std::printf("%s-%s: %+.8f\n", use_param.c_str(), label(j), c);
            }
        }
    }
    if (batch_index + 1 >= batch_count) {
        std::printf("\n");
    }
    std::fflush(stdout);
    return 0;
}

const pham_plugin_v1 kMatrixPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "matrix",
    "1.0.0",
    "covariance correlation matrix (TEMPO2 matrix format, -result/-tol/-param)",
    run_matrix,
    nullptr,
};

} // namespace

const pham_plugin_v1& matrix_descriptor() { return kMatrixPlugin; }

} // namespace phametron::plugin_builtins
