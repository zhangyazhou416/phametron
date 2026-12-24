// Spindown phase tests: exact analytic values, unset-term semantics, and the
// analytic derivative validated against central differences.
//
// These encode TEMPO2's conventions (formResiduals.C phase1/phase3):
//   phase = F0*dt + F1*dt^2/2 + F2*dt^3/6 + ..., dt in seconds.

#include "check.hpp"

#include "phametron/core/time.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/model/spindown.hpp"

#include <cmath>
#include <vector>

namespace {

using phametron::long_double;
using phametron::Seconds;

/// Central-difference derivative of spin_phase_cycles wrt F_k, with the step
/// scaled to the derivative magnitude (relative step keeps the difference
/// term at a sane scale across dt^(k+1) growth).
long_double numeric_derivative(const std::vector<long_double>& f,
                               const std::vector<bool>& set_flags,
                               int k,
                               Seconds dt)
{
    const long_double h = 1e-7L;
    std::vector<long_double> f_plus = f, f_minus = f;
    f_plus[static_cast<std::size_t>(k)] = f[k] + h;
    f_minus[static_cast<std::size_t>(k)] = f[k] - h;
    const long_double phase_plus =
        phametron::spin_phase_cycles_naive(f_plus, set_flags, dt);
    const long_double phase_minus =
        phametron::spin_phase_cycles_naive(f_minus, set_flags, dt);
    return (phase_plus - phase_minus) / (2.0L * h);
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("pure F0: linear phase");

    // F0 Hz for one day: F0 * 86400 cycles.
    const std::vector<long_double> f0_only = { 205.93089372975930L };
    const Seconds one_day(86400.0L);
    CHECK(spin_phase_cycles_naive(f0_only, {}, one_day)
          == 205.93089372975930L * 86400.0L);

    // Negative intervals: phase decreases.
    CHECK(spin_phase_cycles_naive(f0_only, {}, Seconds(-one_day.value))
          == -205.93089372975930L * 86400.0L);

    testkit::section("F0+F1: quadratic term has the 1/2");

    const std::vector<long_double> f01 = { 100.0L, -4.8737e-16L };
    const long_double expected =
        100.0L * 86400.0L + (-4.8737e-16L) * 86400.0L * 86400.0L / 2.0L;
    CHECK(spin_phase_cycles_naive(f01, {}, one_day) == expected);

    testkit::section("F2 coefficient is 1/6 (TEMPO2 convention)");

    const std::vector<long_double> f012 = { 100.0L, 0.0L, 3.7e-24L };
    const Seconds ten_days(10.0L * 86400.0L);
    const long_double dt10 = ten_days.value;
    const long_double expected_f2 = 100.0L * dt10 + 3.7e-24L * dt10 * dt10 * dt10 / 6.0L;
    CHECK(spin_phase_cycles_naive(f012, {}, ten_days) == expected_f2);

    testkit::section("unset terms contribute nothing");

    const std::vector<bool> only_f0 = { true, false, false };
    CHECK(spin_phase_cycles_naive(f012, only_f0, ten_days) == 100.0L * dt10);

    testkit::section("analytic derivative vs central differences");

    const std::vector<long_double> f_all = { 205.93L, -4.87e-16L, 3.7e-24L, 1e-33L };
    const std::vector<bool> all_set(4, true);
    const Seconds thirty_days(30.0L * 86400.0L);
    for (int k = 0; k < 4; ++k) {
        const long_double analytic =
            spin_phase_derivative_cycles_per_hz(f_all, all_set, k, thirty_days);
        const long_double numeric = numeric_derivative(f_all, all_set, k, thirty_days);
        // Relative agreement at 1e-5: numeric differentiation noise floor.
        CHECK(std::fabs(analytic - numeric) / std::fabs(analytic) < 1e-5L);
    }

    testkit::section("folding convention (fortran_nlong semantics)");

    // Round half away from zero, TEMPO2-exact.
    CHECK(round_half_away(0.7L) == 1);
    CHECK(round_half_away(-0.7L) == -1);
    CHECK(round_half_away(0.4L) == 0);
    CHECK(round_half_away(-0.4L) == 0);
    // Folded results compared with a tolerance: decimal literals like 1.3 are
    // not exactly representable in binary long doubles, so 1.3-1 != "0.3"
    // bit-exactly — only numerically.
    CHECK(std::fabs(fold_phase_cycles(1.3L) - 0.3L) < 1e-16L);
    CHECK(std::fabs(fold_phase_cycles(-0.7L) - 0.3L) < 1e-16L); // -0.7 - (-1)
    CHECK(std::fabs(fold_phase_cycles(-0.3L) + 0.3L) < 1e-16L); // in [-0.5, 0.5] band

    return testkit::report("spindown_phase");
}
