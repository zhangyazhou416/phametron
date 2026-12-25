#pragma once

// T2-PTA binary orbit model — port of TEMPO2 T2-PTAmodel.C, the T2-family
// model used for pulsar-timing-array pulsars: the Damour-Deruelle shape with
// an iterative bbat shift (do { ... } while (fabs(dDB) > 1e-14)), the
// Edwards et al. 2006 equations 56/58/61-65/70/71/73/74, the Shapiro term
// (KIN + M2), the Kopeikin annual-orbital-parallax terms (PMRA/PMDEC/KOM/KIN
// + PX via the DAOP block), and the DD Eq. 62a-62k derivatives.
//
// Faithful-port notes:
//   - All arithmetic is long double (T2_PTAmodel.C is longdouble throughout:
//     sinl/cosl/tanl/atan2l/sqrtl/logl/asinl, M_PI promoted);
//   - T0, ECC, PB, OM and A1 are required (the reference prints
//     "Must use ... in the binary model" and exit(1)); missing parameters
//     throw ParFileError;
//   - the reference's debug printf statements (basicRoemer, output, dT0,
//     "In here with param_pb") are not emitted;
//   - the iterative orbit solve only converges when the bbat shift is small
//     (the reference loop is unbounded — a non-convergent input would spin
//     forever; we cap the iteration count and throw);
//   - the Kopeikin block needs the per-TOA psrPos/earth_ssb geometry carried
//     in the TimingContext cache (same as T2);
//   - the `domega_domegaDot` divisor has the reference's
//     `an*180/M_PI*365.25*SECDAY` (which looks off by 180/pi, but is kept
//     verbatim since the reference leaflets it that way);
//   - updateT2_PTA lives in fit/updates.cpp.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class T2PtaModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "T2-PTA"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    /// DD Eq. 62a-62k partials (T2-PTAmodel.C param != -1 branch). Returns
    /// seconds per model unit. Parameters without a derivative branch return
    /// 0 (same as the reference).
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
