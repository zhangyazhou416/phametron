#pragma once

// DDS binary orbit model — port of TEMPO2 DDSmodel.C: the DD orbit with the
// Shapiro-delay inclination parametrised by SHAPMAX (sdds = 1 - exp(-shapmax)
// replaces sin(i) in the DD brace term). dr/dth hardcoded zero. long double
// precision, like the original.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class DDSModel final : public BinaryModel {
public:
    std::string_view name() const override { return "DDS"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double delay_derivative_seconds(const TimingContext& ctx,
                                         const std::string& canonical_name) const override;
};

} // namespace phametron
