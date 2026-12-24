// out.tim writer — FORMAT 1 five-column lines verbatim from the reference
// engine's writeTim; a round-tripped .tim re-reads identically.

#include "phametron/io/timfile_writer.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/noise.hpp"

#include <cstdio>

namespace phametron {

void write_tim_file(const std::vector<ToaInput>& toas,
                    const std::string& path,
                    bool weighted_fit,
                    const NoiseParameters& noise)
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

    for (const ToaInput& toa : toas) {
        // Deleted rows carry the 'C' comment prefix (obsn.deleted).
        if (toa.is_deleted) {
            std::fprintf(out, "C");
        }
        // " %s %.8lf %.17Lf %.5lf %s " then flags — the FORMAT 1 five
        // columns: archive, freq (MHz), SAT, error (us), site.
        std::fprintf(out,
                     " %s %.8lf %.17Lf %.5lf %s ",
                     toa.source_archive.c_str(),
                     toa.observing_frequency_mhz,
                     toa.site_arrival_time.days,
                     toa.toa_uncertainty_us,
                     toa.observatory_id.c_str());
        for (const ToaFlag& flag : toa.flags) {
            std::fprintf(out, "-%s %s ", flag.name.c_str(), flag.value.c_str());
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

} // namespace phametron
