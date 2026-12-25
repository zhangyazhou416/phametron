#pragma once

// ELL1H binary orbit model — port of TEMPO2 ELL1Hmodel.C: the ELL1 orbit
// with the harmonic Shapiro-delay parametrisation of Freire & Wex 2010.
// Four FW10 modes selected by which of H3/H4/STIG/NHARM appear in the .par:
//   mode 0: H3 only            (incomplete, ds = -4/3 h3 sin(3f))
//   mode 1: H3 + STIG          (exact; si/m2 from FW10 Eq. 22/20)
//   mode 2: H3 + H4            (approx; si/m2 from FW10 Eq. 25/26)
//   mode 3: H3 + H4 + NHARM>=5 (exact harmonic sum via calcDH)
// double precision, like the original.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class ELL1HModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "ELL1H"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
