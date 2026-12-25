#pragma once

// MSS binary orbit model — port of TEMPO2 MSSmodel.C: the DD orbit with the
// Wex-style secular evolution of x/omega (via ae), the SHAPMAX Shapiro
// parametrisation and the orbital-parallax term (ORBPX). double precision.
//
// Reference: Wex 1998 formalism; MSS as implemented in TEMPO2 (MSSmodel.C).

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class MSSModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "MSS"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
