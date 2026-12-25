#include "phametron/model/shapelet.hpp"

#include "phametron/model/timing_model.hpp"

#include <cmath>

namespace phametron {

namespace {

constexpr double kShapeletDmConst = 2.41e-4; // DM_CONST

double iter_factorial(unsigned int n)
{
    double ret = 1;
    for (unsigned int i = 1; i <= n; ++i) {
        ret *= i;
    }
    return ret;
}

double iterative_tnothpl(int n, double x, double& y0, double& y1)
{
    if (n == 0) {
        y0 = 1.0;
        return y0;
    }
    if (n == 1) {
        y1 = 2.0 * x;
        return y1;
    }
    const double a = 2.0;
    const double b = 0.0;
    const double sqrt_k = 1.0 / std::sqrt(static_cast<double>(n));
    const double c = 2.0 * (n - 1.0);
    y0 *= sqrt_k;
    y1 *= sqrt_k;
    const double yn = (a * x + b) * y1 - c * y0;
    y0 = y1;
    y1 = yn;
    return yn;
}

} // namespace

double
shapelet_evaluate(int ncoeff, double pos, double width, const double* coef, double bat)
{
    double result = 0;
    const double H = (bat - pos) / (std::sqrt(2.0) * width);
    double y0 = 0;
    double y1 = 0;
    for (int c = 0; c < ncoeff; ++c) {
        const double shape_norm =
            1.0
            / std::sqrt(std::sqrt(2.0 * M_PI) * std::pow(2.0, c)
                        * iter_factorial(static_cast<unsigned int>(c)));
        result += shape_norm * coef[c] * iterative_tnothpl(c, H, y0, y1);
    }
    return result * std::exp(-0.5 * std::pow((bat - pos) / width, 2));
}

long_double ShapeletComponent::phase(const TimingContext& ctx) const
{
    const std::vector<ShapeletEvent>& events = ctx.model.shapelets();
    if (events.empty()) {
        return 0.0L;
    }
    const long_double f0 = ctx.model.numeric_or("F0", 0.0L);
    const double bat = static_cast<double>(ctx.cache.barycentric_arrival_time.days);
    long_double phase_shape = 0.0L;
    for (const ShapeletEvent& event : events) {
        if (event.fscale == 0.0) {
            // formResiduals.C:808-813: phaseShape -= S(bat) * F0.
            phase_shape -=
                shapelet_evaluate(event.n, event.pos, event.width, event.coef.data(), bat)
                * f0;
        }
    }
    return phase_shape;
}

double shapelet_dm_at(const TimingModel& model, double t)
{
    double shapedm = 0.0;
    for (const ShapeletEvent& event : model.shapelets()) {
        if (event.fscale == 2.0) {
            // dm_delays.C:240: evaluated at bat (the pipeline's dispersion
            // stage runs before the BAT exists, equivalent to the reference's
            // bat==0 -> sat fallback on the first pass).
            shapedm +=
                shapelet_evaluate(event.n, event.pos, event.width, event.coef.data(), t);
        }
    }
    return shapedm;
}

double shapelet_column_value(const ShapeletEvent& event,
                             int icoef,
                             double bat,
                             double freq_ssb_hz)
{
    // t2FitFunc_nestlike_shape_red / _shape_dm: N = icoef+1 with a single
    // 1.0 at icoef (evaluateShapelet still sums only terms up to icoef).
    double coef[kMaxShapeletCoef] = { 0 };
    coef[icoef] = 1.0;
    const double shape = shapelet_evaluate(icoef + 1, event.pos, event.width, coef, bat);
    if (event.fscale == 2.0) {
        // t2FitFunc_nestlike_shape_dm: * freqSSB^-2 * 1e12 / DM_CONST.
        return shape * std::pow(freq_ssb_hz, -2) * 1e12 / kShapeletDmConst;
    }
    return shape;
}

} // namespace phametron
