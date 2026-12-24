// residuals.dat writer — column orders and printf precisions verbatim from
// the reference engine's textOutput.C; scripts diff these files byte-oriented.

#include "phametron/io/residual_file.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <cstdio>

namespace phametron {

void write_residuals_file(const std::vector<ToaInput>& toas,
                          const std::vector<ToaCache>& caches,
                          long_double pepoch_days,
                          const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open residual output '{}'", path);
    }
    // "%.10g %.10g %.10g" = bat-PEPOCH, residual, toaErr*1e-6. Every
    // observation is written, deleted ones included (residual as computed —
    // the reference forms residuals for all observations regardless).
    for (std::size_t i = 0; i < toas.size(); ++i) {
        const long_double bat_minus_pepoch =
            caches[i].barycentric_arrival_time.days - pepoch_days;
        const double toa_error_seconds =
            static_cast<double>(toas[i].toa_uncertainty_us) * 1.0e-6;
        std::fprintf(out,
                     "%.10g %.10g %.10g\n",
                     static_cast<double>(bat_minus_pepoch),
                     static_cast<double>(caches[i].residual.value),
                     toa_error_seconds);
    }
    std::fclose(out);
}

void write_resid_file(const std::vector<ToaInput>& toas,
                      const std::vector<ToaCache>& caches,
                      const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open residual output '{}'", path);
    }
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        std::fprintf(out,
                     "%.4lf %.17Lg %.17Lg %.4lf %s\n",
                     toas[i].observing_frequency_mhz,
                     toas[i].site_arrival_time.days,
                     caches[i].residual.value,
                     toas[i].toa_uncertainty_us,
                     toas[i].observatory_id.c_str());
    }
    std::fclose(out);
}

} // namespace phametron
