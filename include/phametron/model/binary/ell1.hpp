#pragma once

// ELL1 binary orbit model — port of TEMPO2 ELL1model.C (Lange et al. 2001,
// MNRAS 326, 274): the low-eccentricity parametrization with EPS1/EPS2 and
// TASC, including the FBn orbital-frequency polynomial. Runs in double
// precision, like the original.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class ELL1Model final : public BinaryModel {
public:
    std::string_view name() const override { return "ELL1"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double delay_derivative_seconds(const TimingContext& ctx,
                                         const std::string& canonical_name) const override;
};

} // namespace phametron
