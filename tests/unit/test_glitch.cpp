// Glitch phase tests: epoch gate, polynomial ramp, exponential decay, and
// the GLTD==0 vanish quirk (TEMPO2 formResiduals.C phase4 semantics).
// The fit-column formulas are validated against central differences of the
// phase model where analytic (GLPH/GLF0/GLF1).

#include "check.hpp"

#include "phametron/core/time.hpp"
#include "phametron/model/glitch.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <cmath>

namespace {

using phametron::long_double;
using phametron::MJD;
using phametron::TimingModel;

constexpr long_double kPepoch = 55264.0L;

/// Minimal model: PEPOCH + one glitch's parameter set.
TimingModel glitch_model(long_double glep,
                         long_double glph,
                         long_double glf0,
                         long_double glf1,
                         long_double gltd,
                         long_double glf0d)
{
    TimingModel model;
    phametron::ParameterValue pepoch;
    pepoch.name = "PEPOCH";
    pepoch.value = kPepoch;
    pepoch.is_set = true;
    model.set_parameter(pepoch);
    const std::initializer_list<std::pair<const char*, long_double>> params = {
        { "GLEP_1", glep }, { "GLPH_1", glph }, { "GLF0_1", glf0 },
        { "GLF1_1", glf1 }, { "GLTD_1", gltd }, { "GLF0D_1", glf0d },
    };
    for (const auto& [name, value] : params) {
        phametron::ParameterValue p;
        p.name = name;
        p.value = value;
        p.is_set = true;
        model.set_parameter(p);
    }
    return model;
}

/// Glitch phase at a barycentric time (no binary delay).
long_double phase_at(const TimingModel& model, long_double bbat)
{
    return phametron::glitch_phase_cycles(model, MJD(bbat), 0.0L);
}

} // namespace

int main()
{
    using namespace phametron;

    testkit::section("name parsing");
    const GlitchParamRef epoch = parse_glitch_parameter("GLEP_3");
    CHECK(epoch.kind == GlitchParamKind::Epoch && epoch.index == 3);
    const GlitchParamRef decay2 = parse_glitch_parameter("GLF0D2_7");
    CHECK(decay2.kind == GlitchParamKind::Decay && decay2.index == 7
          && decay2.family == 1);
    const GlitchParamRef tau3 = parse_glitch_parameter("GLTD3_2");
    CHECK(tau3.kind == GlitchParamKind::Tau && tau3.index == 2 && tau3.family == 2);
    const GlitchParamRef plain_f0 = parse_glitch_parameter("GLF0_");
    CHECK(plain_f0.kind == GlitchParamKind::None);                    // no index
    const GlitchParamRef not_glitch = parse_glitch_parameter("GLF0"); // no underscore
    CHECK(not_glitch.kind == GlitchParamKind::None);
    CHECK(glitch_parameter_name(GlitchParamKind::Decay, 4, 2) == "GLF0D3_4");
    CHECK(glitch_parameter_name(GlitchParamKind::Tau, 4, 1) == "GLTD2_4");

    testkit::section("epoch gate: zero before GLEP, GLPH step after");
    const TimingModel step_model = glitch_model(55270.0L, 0.3L, 0, 0, 0, 0);
    CHECK(phase_at(step_model, 55269.9999L) == 0.0L); // strictly before
    CHECK(phase_at(step_model, 55270.0L) == 0.3L);    // tp >= tgl gate
    CHECK(phase_at(step_model, 55271.0L) == 0.3L);    // GLPH alone is constant

    testkit::section("GLF0 ramp: GLF0 * dt1");
    const TimingModel freq_model = glitch_model(55270.0L, 0, 2.0L, 0, 0, 0);
    // dt1 = (55271 - 55270) days = 86400 s -> phase = 2 Hz * 86400 s.
    CHECK(phase_at(freq_model, 55271.0L) == 2.0L * 86400.0L);
    CHECK(phase_at(freq_model, 55270.0L) == 0.0L);

    testkit::section("GLF1 quadratic: 0.5 * GLF1 * dt1^2");
    const TimingModel f1_model = glitch_model(55270.0L, 0, 0, 2.0L, 0, 0);
    CHECK(phase_at(f1_model, 55271.0L) == 0.5L * 2.0L * 86400.0L * 86400.0L);

    testkit::section("exponential decay: GLF0D*GLTD*86400*(1-exp(-dt1/86400/GLTD))");
    const TimingModel decay_model = glitch_model(55270.0L, 0, 0, 0, 20.0L, 2.0e-6L);
    const long_double dt1 = (55275.0L - 55270.0L) * 86400.0L;
    const long_double expected =
        2.0e-6L * 20.0L * 86400.0L * (1.0L - std::exp(-dt1 / 86400.0L / 20.0L));
    CHECK(phase_at(decay_model, 55275.0L) == expected);

    testkit::section("GLTD == 0 vanishes the GLF0D term (TEMPO2 quirk)");
    const TimingModel no_tau_model = glitch_model(55270.0L, 0, 0, 0, 0.0L, 2.0e-6L);
    CHECK(phase_at(no_tau_model, 55275.0L) == 0.0L);

    testkit::section("torb enters the gate and dt1 (deltaT = bbat-PEPOCH+torb)");
    {
        const TimingModel model = glitch_model(55270.0L, 0, 2.0L, 0, 0, 0);
        // bbat 55269.999 + torb 86400/86400 day = 55270.999 -> dt1 = 0.999 day.
        const long_double torb = 86399.0L;
        const long_double got = glitch_phase_cycles(model, MJD(55269.999L), torb);
        const long_double expected_dt1 =
            (55269.999L - 55264.0L) * 86400.0L + torb - (55270.0L - 55264.0L) * 86400.0L;
        CHECK(got == 2.0L * expected_dt1);
    }

    testkit::section("no glitch parameters -> zero, no PEPOCH requirement");
    {
        TimingModel model; // no PEPOCH either
        CHECK(glitch_phase_cycles(model, MJD(55270.0L), 0.0L) == 0.0L);
    }

    return testkit::report("test_glitch");
}
