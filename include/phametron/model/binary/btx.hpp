#pragma once

// BTX binary orbit model — port of TEMPO2 BTXmodel.C: the BT orbit with the
// orbital frequency expanded as a polynomial FB0..FB19 (like ELL1's FB
// block; used for e.g. the PSR J1719-1438 / J1807-2459A piecewise orbits).
// NB: PB/PBDOT/A1DOT/OMDOT are NOT used by BTX — only FBn + A1/ECC/OM/T0
// (and EDOT zeroed). double precision.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class BTXModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "BTX"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
