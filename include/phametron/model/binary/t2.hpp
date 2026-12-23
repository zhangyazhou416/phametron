#pragma once

// T2 binary orbit model — port of TEMPO2 T2model.C: the "everything" model
// that dispatches internally to the DD or ELL1 delay shape depending on
// whether ECC or EPS1 is set, with the Kopeikin apparent-parameter block,
// the FW10 harmonic Shapiro (H3/H4/STIG/NHARM) and the DDS SHAPMAX branch
// all inline. Single-companion support (TEMPO2's multi-companion PB_2/T0_2
// arrays are out of scope — see docs/DEVIATIONS.md).
//
// Key behaviours replicated:
//   - T0 or TASC selects the epoch (T0 preferred when both set);
//   - updateParameters: ecc += edot*tt0; x += xdot*tt0 + x2dot*tt0^2/2;
//     eps1/eps2 += eps1dot/eps2dot*tt0;
//   - orbits include the pb2dot cubic term;
//   - the computeU initial guess (sqrt form) and 1e-14 tolerance;
//   - omega = OM/rad2deg + OMDOT*ae (OMDOT converted per-orbit via an);
//   - the DAOP/DSR/DOP Kopeikin annual-orbital-parallax terms via
//     KopeikinTerms (DK011..DK044) with the DAOP parameter alternative;
//   - d2bar's onemecu==0 guard branch.
//
// Reference: Damour & Deruelle 1986; Kopeikin 1995/1996; Freire & Wex 2010.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class T2Model final : public BinaryModel {
public:
    std::string_view name() const override { return "T2"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
};

} // namespace phametron
