#pragma once

// BTJ binary orbit model — port of TEMPO2 BTJmodel.C: the BT orbit with up
// to 5 orbital-parameter "jumps" (BPJEP/BPJPH/BPJA1/BPJEC/BPJOM/BPJPB_k):
// for each set k whose epoch BPJEP_k is before the TOA, the jump values are
// added to the orbital parameters before evaluating the BT delay (and
// BPJPH_k/FSUN adds a phase jump as -BPJPH_k/F0 seconds). double precision.
//
// Reference: Blandford & Teukolsky 1976 with the orbital-jump extension
// used for pulsars with asteroid companions (e.g. J1719-1438-style systems).

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class BTJModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "BTJ"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
