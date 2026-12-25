#pragma once

// DDK binary orbit model — port of TEMPO2 DDKmodel.C: the DD orbit with the
// Kopeikin apparent-parameter corrections (Kopeikin 1995, ApJ 439, L5;
// Kopeikin 1996, ApJ 467, L93). Needs KOM (ascending node longitude) and
// KIN (inclination) in the .par, plus PMRA/PMDEC (proper motion) and PX
// (parallax) from the astrometric section; uses the per-TOA psrPos and
// earth_ssb from the TimingContext. dr/dth are hardcoded zero (DDKmodel.C).
// Requires the TimingContext overload (Kopeikin terms are per-TOA).

#include "phametron/model/binary/binary_model.hpp"

namespace phametron {

class DDKModel final : public BinaryModel
{
public:
    std::string_view name() const override { return "DDK"; }
    long_double delay_seconds(const TimingContext& ctx) const override;
    long_double
    delay_derivative_seconds(const TimingContext& ctx,
                             const std::string& canonical_name) const override;
};

} // namespace phametron
