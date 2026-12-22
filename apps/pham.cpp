// pham — the Phametron command line front end.
//
// Thin on purpose: options in, pipeline in, report out. TEMPO2-compatible
// core options (-f par tim, --trace) plus Phametron extensions (--log-level).
// The full compatibility matrix lives in docs/PARITY.md §9.

#include "phametron/core/error.hpp"
#include "phametron/core/log.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <memory>

#include <CLI/CLI.hpp>

#include "internal/log_macros.hpp"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace {

constexpr const char* kVersion = "0.1.0";

void print_version() {
    std::printf("pham %s (Phametron M1: barycentric TOAs, spin-only residuals)\n", kVersion);
}

} // namespace

int main(int argc, char** argv) {
    // Library default is quiet; the CLI is user-facing, so start at Info.
    phametron::log::Config log_config;
    log_config.default_level = phametron::log::Level::Info;
    log_config.color         = false; // plain stderr: pipable, diffable
    phametron::log::init(log_config);

    std::string par_path;
    std::string tim_path;
    std::string log_level_spec;
    std::string resid_path;
    long long   trace_index = -1;
    bool        want_version = false;

    CLI::App app{"pham — pulsar timing engine (Phametron)"};
    app.add_option("-f,--parfile", [&](std::vector<std::string> value) {
           // TEMPO2 style: `-f par tim` pairs. M1 accepts exactly one pair.
           if (value.size() != 2) {
               return "expected two file names: -f <par> <tim>";
           }
           par_path = value[0];
           tim_path = value[1];
           return "";
       }, "par and tim file pair (TEMPO2 syntax)")->expected(0, 2);
    app.add_option("--trace", trace_index,
                   "trace one TOA (0-based index) through every pipeline stage");
    app.add_option("--log-level", log_level_spec,
                   "log level spec: 'debug' or 'module:level,...' (e.g. 'io.parfile:debug')");
    app.add_option("--resid", resid_path, "write residuals to this file");
    app.add_flag("-v,--version", want_version, "print version");
    if (argc < 2) {
        // No arguments: TEMPO2-style help (tempo2 with no args prints help).
        std::printf("%s\n", app.help().c_str());
        return 0;
    }

    try {
        app.parse(argc, argv);
    } catch (const CLI::ParseError& error) {
        return app.exit(error);
    }

    try {
        phametron::log::configure_levels(log_level_spec.empty() ? "info" : log_level_spec);
    } catch (const phametron::Error& error) {
        std::fprintf(stderr, "pham: %s\n", error.what());
        return 2;
    }

    if (want_version) {
        print_version();
        return 0;
    }

    if (par_path.empty() || tim_path.empty()) {
        std::printf("%s\n", app.help().c_str());
        return 1;
    }

    try {
        const phametron::TimingModel model = phametron::read_par_file(par_path);
        const phametron::TimFile     tim   = phametron::read_tim_file(tim_path);

        // Solar system ephemeris: EPHEM par keyword -> $TEMPO2 path; optional
        // for '@'-only datasets (TEMPO2 opens it unconditionally, we warn).
        std::unique_ptr<phametron::Ephemeris> ephemeris;
        try {
            const std::string ephem_name =
                model.config().ephem.empty() ? std::string("DE405") : model.config().ephem;
            ephemeris = phametron::Ephemeris::open(phametron::resolve_ephemeris_path(ephem_name));
        } catch (const phametron::Error& error) {
            PHAMETRON_LOG_WARN("cli", "ephemeris unavailable ({}); '@'-only datasets "
                              "still work without it", error.what());
        }

        const std::vector<phametron::ToaCache> caches =
            phametron::compute_residuals(model, tim.toas, ephemeris.get(), trace_index);

        if (trace_index >= 0) {
            const std::size_t index = static_cast<std::size_t>(trace_index);
            std::printf("%s", phametron::format_trace(index, tim.toas[index], caches[index]).c_str());
        }

        // Prefit summary (fit arrives in M4; this mirrors tempo2's prefit line).
        double  sum_residual  = 0;
        double  sum_residual2 = 0;
        std::size_t used = 0;
        for (std::size_t i = 0; i < tim.toas.size(); ++i) {
            if (tim.toas[i].is_deleted) {
                continue;
            }
            const double residual_us =
                static_cast<double>(caches[i].residual.value) * 1e6;
            sum_residual  += residual_us;
            sum_residual2 += residual_us * residual_us;
            ++used;
        }
        if (used > 0) {
            const double mean_us  = sum_residual / used;
            const double variance = sum_residual2 / used - mean_us * mean_us;
            const double rms_us   = std::sqrt(variance > 0 ? variance : 0);
            PHAMETRON_LOG_INFO("cli",
                               "prefit residuals: {} TOAs, mean = {:.3f} us, rms = {:.3f} us",
                               used, mean_us, rms_us);
        }

        if (!resid_path.empty()) {
            std::FILE* out = std::fopen(resid_path.c_str(), "w");
            if (out == nullptr) {
                PHAMETRON_THROW(IoError,
                                "cannot open residual output '{}'", resid_path);
            }
            // Column order matches tempo2 residuals.dat: freq sat prefit err site.
            for (std::size_t i = 0; i < tim.toas.size(); ++i) {
                if (tim.toas[i].is_deleted) {
                    continue;
                }
                std::fprintf(out, "%.4lf %.17Lg %.17Lg %.4lf %s\n",
                             tim.toas[i].observing_frequency_mhz,
                             tim.toas[i].site_arrival_time.days,
                             caches[i].residual.value,
                             tim.toas[i].toa_uncertainty_us,
                             tim.toas[i].observatory_id.c_str());
            }
            std::fclose(out);
            PHAMETRON_LOG_INFO("cli", "wrote residuals to {}", resid_path);
        }
    } catch (const phametron::Error& error) {
        // PHAMETRON_THROW already logged the message once at error level.
        return 1;
    }

    phametron::log::flush();
    return 0;
}
