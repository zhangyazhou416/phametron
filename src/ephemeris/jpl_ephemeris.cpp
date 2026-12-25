// JplEphemeris — implementation of Ephemeris over the vendored Project Pluto
// JPL DE binary reader (third_party/jpleph, the same source file tempo2
// compiles, copied verbatim so Chebyshev interpolation is bit-identical).
//
// Unit handling mirrors tempo2 readEphemeris.C exactly:
//   one_au  = jpl AU in km * 1000        [metres]
//           * IFTE_K                     [SI_UNITS scaling, ifteph.h]
//   state   = pleph_output [AU, AU/day] * one_au / c   -> light seconds,
//   lt-s/day
//
// TEMPO2 evaluates the ephemeris at
//   jd = sat + getCorrectionTT/86400 + correctionTT_Teph/86400 + 2400000.5
// (readEphemeris.C). For M2a ('@' and 'coe' sites) both corrections are zero,
// so the caller passes sat + 2400000.5; the full expression moves into the
// pipeline when the clock chain lands (M2b).

#include "phametron/ephemeris/ephemeris.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/runtime_data.hpp"
#include "phametron/core/units.hpp"

#include <cmath>
#include <cstdlib>

// Vendored reader (C API, verbatim from tempo2).
extern "C" {
#include "jpleph.h"
}

namespace phametron {

namespace {

/// IFTE_K — the TDB->Teph unit-scale factor (ifteph.h in tempo2).
/// Applied to AU-derived quantities whenever SI_UNITS is in effect, which is
/// the TEMPO2 default and the only mode phametron supports until the TDB
/// emulation mode lands.
constexpr long_double kIfteKm1 = 1.55051979176e-8L;
constexpr long_double kIfteK = 1.0L + kIfteKm1;

const char* body_code(EphemerisBody body)
{
    switch (body) {
    case EphemerisBody::Mercury:
        return "Mercury";
    case EphemerisBody::Venus:
        return "Venus";
    case EphemerisBody::Earth:
        return "Earth";
    case EphemerisBody::Mars:
        return "Mars";
    case EphemerisBody::Jupiter:
        return "Jupiter";
    case EphemerisBody::Saturn:
        return "Saturn";
    case EphemerisBody::Uranus:
        return "Uranus";
    case EphemerisBody::Neptune:
        return "Neptune";
    case EphemerisBody::Pluto:
        return "Pluto";
    case EphemerisBody::Moon:
        return "Moon";
    case EphemerisBody::Sun:
        return "Sun";
    case EphemerisBody::SolarSystemBarycentre:
        return "SSB";
    case EphemerisBody::EarthMoonBarycentre:
        return "EMB";
    }
    return "?";
}

class JplEphemeris final : public Ephemeris
{
public:
    explicit JplEphemeris(const std::string& path, bool si_units) : path_(path)
    {
        // jpl_init_ephemeris fills optional constant tables; we pass nulls.
        ephemeris_ = jpl_init_ephemeris(path.c_str(), nullptr, nullptr);
        if (ephemeris_ == nullptr) {
            PHAMETRON_THROW(EphemerisError,
                            "cannot load ephemeris file '{}' (JPL reader returned null)",
                            path);
        }
        const double au_km = jpl_get_double(ephemeris_, JPL_EPHEM_AU_IN_KM);
        if (!(au_km > 0.0)) {
            PHAMETRON_THROW(EphemerisError,
                            "ephemeris '{}' reports invalid AU ({})",
                            path,
                            au_km);
        }
        // TEMPO2 readEphemeris.C: one_au = au_km*1000; if SI_UNITS one_au *=
        // IFTE_K.
        astronomical_unit_metres_ = static_cast<double>(
            static_cast<long_double>(au_km) * 1000.0L * (si_units ? kIfteK : 1.0L));
    }

    ~JplEphemeris() override
    {
        if (ephemeris_ != nullptr) {
            jpl_close_ephemeris(ephemeris_);
        }
    }

    EphemerisState
    state(EphemerisBody target, EphemerisBody center, double jd_teph) const override
    {
        EphemerisState out;
        const int rc = jpl_pleph(ephemeris_,
                                 jd_teph,
                                 static_cast<int>(target),
                                 static_cast<int>(center),
                                 out.state,
                                 1 /* calc_velocity */);
        if (rc != 0) {
            PHAMETRON_THROW(EphemerisError,
                            "ephemeris {} -> {} at JD {} unavailable (rc={})",
                            body_code(center),
                            body_code(target),
                            jd_teph,
                            rc);
        }
        // AU -> light seconds; AU/day -> light seconds per second.
        // Exactly the TEMPO2 post-scaling in readEphemeris.C.
        const double au_per_light_second = astronomical_unit_metres_ / kSpeedOfLight;
        for (int k = 0; k < 3; ++k) {
            out.state[k] *= au_per_light_second;
            out.state[k + 3] *= au_per_light_second / 86400.0;
        }
        return out;
    }

    void nutations(double jd_teph, double out[4]) const override
    {
        for (int k = 0; k < 4; ++k) {
            out[k] = 0.0;
        }
        // readEphemeris.C:407: jpl_pleph(ephem, jd, 14, 3, nutations, 1).
        const int rc = jpl_pleph(ephemeris_, jd_teph, 14, 3, out, 1 /* calc_velocity */);
        if (rc != 0) {
            PHAMETRON_THROW(EphemerisError,
                            "ephemeris nutations at JD {} unavailable (rc={})",
                            jd_teph,
                            rc);
        }
    }

    double astronomical_unit_metres_si() const override
    {
        return astronomical_unit_metres_;
    }

private:
    std::string path_;
    void* ephemeris_ = nullptr;
    double astronomical_unit_metres_ = 0;
};

} // namespace

std::unique_ptr<Ephemeris> Ephemeris::open(const std::string& path, bool si_units)
{
    return std::make_unique<JplEphemeris>(path, si_units);
}

std::string resolve_ephemeris_path(const std::string& ephem_name)
{
    const std::string data_root = runtime_data_root();
    if (data_root.empty()) {
        PHAMETRON_THROW(EphemerisError,
                        "PHAMETRON environment path is not set "
                        "(needed for ephemeris files)");
    }
    // TEMPO2 setupParameterFileDefaults: $TEMPO2/ephemeris/<EPHEM>.1950.2050.
    const std::string name = ephem_name.empty() ? std::string("DE405") : ephem_name;
    return data_root + "/ephemeris/" + name + ".1950.2050";
}

} // namespace phametron
