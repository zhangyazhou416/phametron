// Pipeline tests: TZR reference makes residual(TZRMJD) zero; MEAN makes the
// residuals are mean-subtracted; trace log populated on demand.
// Analytic spin-only expectations for the '@'-TOA fixture.

#include "check.hpp"

#include "phametron/core/error.hpp"
#include "phametron/io/parfile.hpp"
#include "phametron/io/timfile.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <vector>

int main()
{
    using namespace phametron;

    testkit::section("TZR reference: residual at TZRMJD is zero");

    const TimingModel model =
        read_par_file(std::string(PHAMETRON_TEST_DATA) + "/simple.par");
    const TimFile tim = read_tim_file(std::string(PHAMETRON_TEST_DATA) + "/simple.tim");
    const std::vector<ToaCache> caches = compute_residuals(model, tim.toas, nullptr);

    // TZRMJD = 55264.5; exact TEMPO2 algorithm (phase_reference.hpp):
    //   phas1   = frac(P(first TOA))            [always subtracted]
    //   r_i     = fold(P_i - phas1) - fold(P_tzr - phas1)   [no re-fold!]
    // For TOA 0, P_0 - phas1 is an exact integer, so r_0 = -fold(P_tzr - phas1).
    const long_double f0 = 205.93089372975930L;
    const long_double f1 = -4.8737e-16L;
    auto spin_phase = [f0, f1](long_double bat_days) {
        const long_double dt = (bat_days - 55264.0L) * 86400.0L;
        return f0 * dt + f1 * dt * dt / 2.0L;
    };
    const long_double first_phase = spin_phase(55264.371234567891L);
    const long_double phas1 = first_phase
                              - static_cast<long double>(static_cast<long long>(
                                  first_phase)); // frac, fmod semantics
    const long_double expected_cycles = -fold_phase_cycles(spin_phase(55264.5L) - phas1);
    CHECK(std::fabs(caches[0].residual_cycles - expected_cycles) < 1e-15L);
    CHECK(std::fabs(caches[0].residual.value - expected_cycles / f0) < 1e-21L);

    // TZR-ness, net effect: a TOA exactly at TZRMJD gets residual 0.
    std::vector<ToaInput> at_tzr;
    ToaInput exact;
    exact.site_arrival_time = MJD(55264.5L);
    exact.observing_frequency_mhz = 1400.0;
    exact.toa_uncertainty_us = 1.0;
    exact.observatory_id = "@";
    at_tzr.push_back(exact);
    const std::vector<ToaCache> tzr_caches = compute_residuals(model, at_tzr, nullptr);
    CHECK(std::fabs(tzr_caches[0].residual.value) < 1e-27L);

    testkit::section("deleted TOAs still compute, flagged");

    CHECK(tim.toas[2].is_deleted);
    // Deleted TOAs get caches too (residuals computable for reporting).
    CHECK(!caches.empty());

    testkit::section("MEAN policy: residuals are mean-subtracted (removeMean=1)");

    TimingModel mean_model =
        read_par_file(std::string(PHAMETRON_TEST_DATA) + "/simple.par");
    mean_model.config().reference_policy = ReferencePolicy::Mean;
    const std::vector<ToaCache> mean_caches =
        compute_residuals(mean_model, tim.toas, nullptr);
    // TEMPO2 always calls formResiduals(psr, npsr, 1): non-deleted residuals
    // are mean-subtracted after folding/phase jumps. The first TOA is
    // therefore not zero when the residual spread is non-zero.
    long_double residual_sum = 0;
    int residual_count = 0;
    for (std::size_t i = 0; i < tim.toas.size(); ++i) {
        if (!tim.toas[i].is_deleted) {
            residual_sum += mean_caches[i].residual.value;
            ++residual_count;
        }
    }
    CHECK(residual_count > 0);
    CHECK(std::fabs(residual_sum / residual_count) < 1e-24L);

    testkit::section("trace log on demand");

    const std::vector<ToaCache> traced = compute_residuals(model, tim.toas, nullptr, 0);
    CHECK(traced[0].trace.size() >= 4); // clock, barycentric, spin, residuals
    CHECK(traced[0].trace[0].stage == "clock_corrections");
    CHECK(traced[0].trace[1].stage == "barycentric_time");
    // Untraced TOAs carry no trace.
    CHECK(traced[1].trace.empty());

    const std::string report = format_trace(0, tim.toas[0], traced[0]);
    CHECK(report.find("TOA #0") != std::string::npos);
    CHECK(report.find("residual") != std::string::npos);

    testkit::section("real-site TOAs need the ephemeris");

    // A real site with no ephemeris supplied is an explicit EphemerisError;
    // with TEMPO2 + ephemeris present it runs the full chain (golden G2).

    std::vector<ToaInput> site_toa;
    ToaInput pks;
    pks.site_arrival_time = MJD(55264.5L);
    pks.observing_frequency_mhz = 1400.0;
    pks.observatory_id = "PKS";
    site_toa.push_back(pks);
    bool threw = false;
    try {
        compute_residuals(model, site_toa, nullptr);
    } catch (const Error& error) {
        threw = error.code() == ErrorCode::EphemerisError;
    }
    CHECK(threw);

    return testkit::report("pipeline_residuals");
}
