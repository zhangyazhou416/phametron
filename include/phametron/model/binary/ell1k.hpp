#pragma once

// ELL1k binary orbit model — port of TEMPO2 ELL1kmodel.C: the ELL1 orbit
// with the secular (periastron-driven) rotation of the Laplace-Lagrange
// parameters: e1/e2 rotate by omdot*tt0 (omdot in rad/s internally), and
// an = 2*pi/pb − omdot. EPS1DOT/EPS2DOT are ignored (overridden by the
// rotation). double precision.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class ELL1kModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "ELL1k"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
