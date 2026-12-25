#pragma once

// TempoNest shapelet events (the TNShapeletEvent par lines; shapelet.C +
// formResiduals.C:803-813 + dm_delays.C:238-250 + t2fit_nestlike.C:720-767).
//
// One event is a Gaussian-windowed Hermite expansion
//   S(t) = exp(-0.5 ((t-pos)/width)^2) * sum_c norm_c coeff_c H_c((t-pos)/(sqrt2 width))
// with two flavours selected by the frequency scaling:
//   fscale == 0 : "red" — subtracts S(bat) * F0 cycles from the model phase
//   fscale == 2 : DM   — adds S(bat) pc/cm^3 to the dispersion measure
//
// Fit columns (when the event fit flag is 1): one column per coefficient
// (shapevent counter ishape*10 + icoef), the derivative basis being the
// unit-coefficient expansion (times freqSSB^-2 * 1e12 / DM_CONST for DM
// events); update adds the solved delta to the coefficient.

#include "phametron/core/long_double.hpp"
#include "phametron/model/component.hpp"

#include <array>
#include <vector>

namespace phametron {

class TimingModel;

inline constexpr int kMaxShapeletCoef = 10; // TEMPO2 MAX_TNShapeCoef

struct ShapeletEvent {
    int n = 0;         ///< coefficient count (<= 10)
    double pos = 0;    ///< centre epoch (MJD)
    double width = 0;  ///< width (days)
    double fscale = 0; ///< 0 = red, 2 = DM
    std::array<double, kMaxShapeletCoef> coef{};
    std::array<double, kMaxShapeletCoef> err{};
    int fitflag = 0; ///< fit the coefficients
};

/// evaluateShapelet (shapelet.C:68-80, with the stateful iterative Hermite
/// recurrence emulated exactly — the y0/y1 carry-over across terms is part
/// of the reference arithmetic).
double
shapelet_evaluate(int ncoeff, double pos, double width, const double* coef, double bat);

/// The red-shapelet phase component (fscale == 0 events).
class ShapeletComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "shapelet"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// Total DM-shapelet contribution at `t` (fscale == 2 events; dm_delays.C
/// bat, with the sat fallback when bat is zero).
double shapelet_dm_at(const TimingModel& model, double t);

/// One design-matrix cell of the SHAPEVENT column family: unit-coefficient
/// expansion at `bat`, times freqSSB^-2 * 1e12 / DM_CONST for fscale == 2.
double shapelet_column_value(const ShapeletEvent& event,
                             int icoef,
                             double bat,
                             double freq_ssb_hz);

} // namespace phametron
