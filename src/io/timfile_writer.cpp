// out.tim writer — FORMAT 1 five-column lines verbatim from the reference
// engine's writeTim (readTimfile.C:664-840), including EFAC/EQUAD transition
// lines and the reversal of preProcessSimple time offsets (phaseOffset,
// TOFFSET rows, -to / -addsat flags).

#include "phametron/io/timfile_writer.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/timing_model.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <sstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

bool iequals(const std::string& a, const std::string& b)
{
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(a[i]))
            != std::tolower(static_cast<unsigned char>(b[i]))) {
            return false;
        }
    }
    return true;
}

std::vector<std::string> split_tokens(const std::string& text)
{
    std::vector<std::string> out;
    std::istringstream stream(text);
    std::string token;
    while (stream >> token) {
        out.push_back(token);
    }
    return out;
}

bool toffset_flags_match(const std::string& flags, const ToaInput& toa)
{
    if (flags.empty()) {
        return true;
    }
    const std::vector<std::string> tokens = split_tokens(flags);
    for (std::size_t t = 0; t < tokens.size(); ++t) {
        const std::string& token = tokens[t];
        if (token.empty() || token[0] != '-'
            || (token.size() > 1
                && std::isdigit(static_cast<unsigned char>(token[1])) != 0)) {
            continue;
        }
        if (t + 1 >= tokens.size()) {
            break;
        }
        const std::string& value = tokens[++t];
        for (const ToaFlag& flag : toa.flags) {
            if (("-" + flag.name) == token && flag.value == value) {
                return true;
            }
        }
    }
    return false;
}

} // namespace

void write_tim_file(const std::vector<ToaInput>& toas,
                    const std::string& path,
                    bool weighted_fit,
                    const NoiseParameters& noise,
                    const TimingModel* model)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open tim output '{}'", path);
    }
    // writeTim layout: FORMAT 1, MODE 1 when fitMode==1, then the noise
    // directives (readTimfile.C:685-700: GLOBAL_EFAC, EQUAD pool, EFAC pool).
    std::fprintf(out, "FORMAT 1\n");
    if (weighted_fit) {
        std::fprintf(out, "MODE 1\n");
    }
    if (noise.t2_global_efac != 1.0) {
        std::fprintf(out, "GLOBAL_EFAC %.5g\n", noise.t2_global_efac);
    }
    for (const NoiseSpec& equad : noise.t2_equad) {
        std::fprintf(out,
                     "T2EQUAD %s %s %.5g\n",
                     equad.flag_id.c_str(),
                     equad.flag_val.c_str(),
                     equad.value);
    }
    for (const NoiseSpec& efac : noise.t2_efac) {
        std::fprintf(out,
                     "T2EFAC %s %s %.5g\n",
                     efac.flag_id.c_str(),
                     efac.flag_val.c_str(),
                     efac.value);
    }

    double current_efac = toas.empty() ? 1.0 : toas.front().parse_efac;
    double current_equad = toas.empty() ? 0.0 : toas.front().parse_equad;
    if (current_equad != 0.0) {
        std::fprintf(out, "EQUAD %lf\n", current_equad);
    }
    if (current_efac != 1.0) {
        std::fprintf(out, "EFAC %lf\n", current_efac);
    }

    const long_double f0 = model != nullptr ? model->numeric_or("F0", 0.0L) : 0.0L;
    for (const ToaInput& toa : toas) {
        if (toa.parse_equad != current_equad) {
            std::fprintf(out, "EQUAD %lf\n", toa.parse_equad);
            current_equad = toa.parse_equad;
        }
        if (toa.parse_efac != current_efac) {
            std::fprintf(out, "EFAC %lf\n", toa.parse_efac);
            current_efac = toa.parse_efac;
        }
        if (toa.is_deleted) {
            std::fprintf(out, "C");
        }
        long_double oldsat = toa.site_arrival_time.days;
        if (model != nullptr) {
            // readTimfile.C:713-768: undo phaseOffset, TOFFSET and -to /
            // -addsat flags so a re-read yields the original SAT.
            if (f0 > 0.0L) {
                oldsat -=
                    (static_cast<long_double>(toa.phase_offset_cycles) / f0) / 86400.0L;
            }
            const double sat = static_cast<double>(toa.site_arrival_time.days);
            for (const PulsarParConfig::ToffsetSpec& spec : model->config().toffsets) {
                const double freq = toa.observing_frequency_mhz;
                if (!(spec.f1 == 0.0 || freq > spec.f1)) {
                    continue;
                }
                if (!(spec.f2 == 0.0 || freq < spec.f2)) {
                    continue;
                }
                if (!(spec.t1 == 0.0 || sat > spec.t1)) {
                    continue;
                }
                if (!(spec.t2 == 0.0 || sat < spec.t2)) {
                    continue;
                }
                const std::string offset_site = resolve_observatory_alias(spec.site);
                const std::string obs_site =
                    resolve_observatory_alias(toa.observatory_id);
                if (offset_site != "0" && offset_site != obs_site) {
                    continue;
                }
                if (!toffset_flags_match(spec.flags, toa)) {
                    continue;
                }
                const double delta_days = spec.offset / 86400.0;
                oldsat -= static_cast<long_double>(delta_days);
            }
            for (const ToaFlag& flag : toa.flags) {
                if (flag.name == "to" || flag.name == "addsat") {
                    const long_double value = static_cast<long_double>(
                        std::strtold(flag.value.c_str(), nullptr));
                    oldsat -= value / 86400.0L;
                }
            }
        }
        // writeTim interim_error: origErr / efac, then subtract equad².
        const double orig_error_us = toa.parse_orig_error_us > 0.0
                                         ? toa.parse_orig_error_us
                                         : toa.toa_uncertainty_us;
        double interim_error = orig_error_us / current_efac;
        interim_error =
            std::sqrt(std::pow(interim_error, 2.0) - std::pow(current_equad, 2.0));
        // " %s %.8lf %.17Lf %.5lf %s " then flags — the FORMAT 1 five
        // columns: archive, freq (MHz), SAT, error (us), site.
        std::fprintf(out,
                     " %s %.8lf %.17Lf %.5lf %s ",
                     toa.source_archive.c_str(),
                     toa.observing_frequency_mhz,
                     oldsat,
                     interim_error,
                     toa.observatory_id.c_str());
        for (const ToaFlag& flag : toa.flags) {
            if (iequals(flag.name, "selectAll")) {
                continue;
            }
            std::fprintf(out, "-%s %s ", flag.name.c_str(), flag.value.c_str());
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

} // namespace phametron
