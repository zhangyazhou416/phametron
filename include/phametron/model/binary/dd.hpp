#pragma once

// DD binary orbit model — port of TEMPO2 DDmodel.C (Damour & Deruelle 1986,
// Ann. Inst. H. Poincare 44, 263). Runs in long double precision, like the
// original (DDmodel.C declares every intermediate as longdouble).

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class DDModel final : public BinaryModel {
public:
    std::string_view name() const override { return "DD"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double delay_derivative_seconds(const TimingContext& ctx,
                                         const std::string& canonical_name) const override;
};

} // namespace phametron
