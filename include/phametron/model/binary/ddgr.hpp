#pragma once

// DDGR binary orbit model — port of TEMPO2 DDGRmodel.C: the DD orbit with
// all post-Keplerian parameters derived from the total mass (MTOT) and
// companion mass (M2) under general relativity (Taylor & Weisberg 1989).
// double precision, like the original. Needs F0 (for the aberration-term
// a0aligned) and MTOT in the .par.

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class DDGRModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "DDGR"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
