#pragma once

// BT binary orbit model — port of TEMPO2 BTmodel.C (Blandford & Teukolsky
// 1976, ApJ 205, 580). Runs in double precision, like the original.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class BTModel final : public BinaryModel {
public:
    std::string_view name() const override { return "BT"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double delay_derivative_seconds(const TimingContext& ctx,
                                         const std::string& canonical_name) const override;
};

} // namespace phametron
