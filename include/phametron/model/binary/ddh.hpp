#pragma once

// DDH binary orbit model — port of TEMPO2 DDHmodel.C: the DD orbit with the
// harmonic Shapiro-delay parametrisation of Freire & Wex 2010 (MNRAS 409, 199;
// "FW10"): the Shapiro delay is described by H3 (and STIG), with
//   si    = 2*stig / (1 + stig^2)      (FW10 Eq. 22)
//   m2    = h3 / stig^3                (FW10 Eq. 20)
// Both H3 and STIG must be set. long double precision, like the original.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class DDHModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "DDH"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
