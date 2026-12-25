// 2D Chebyshev predictor — see predict/chebyshev.hpp. Every numeric step
// mirrors the reference implementation (cheby2d.c / cheby2d_int.C /
// tempo2pred.c) in long double:
//
//   * the model phase on the Chebyshev node grid of each time-frequency
//     segment is sampled through the normal residual pipeline;
//   * a single dispersion constant is fitted from the two frequencies of
//     the middle time column: c_disp = (phase(lo) - phase(hi)) /
//     (1/f_lo^2 - 1/f_hi^2);
//   * the phase minus the reference phase and the dispersion term is
//     expanded in 2D Chebyshev polynomials (the discrete orthogonality
//     transform c_ij = 4/(nx ny) sum f T_i T_j);
//   * the time-derivative coefficient block is built by the reference's
//     recurrence (used by folding tools for the instantaneous
//     frequency);
//   * the self-test compares the expansion against direct model phases
//     on a uniform sub-grid of every segment.

#include "phametron/predict/chebyshev.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/core/time.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace phametron {

namespace {

/// pi as a long double (the reference's M_PIl fallback).
constexpr long_double kPiL = 3.14159265358979323846264338327950288L;

/// The reference's Cheby2D_Init: allocate the coefficient store.
void cheby2d_init(Cheby2D& cheby, int nx, int ny)
{
    cheby.nx = nx;
    cheby.ny = ny;
    if (nx > 0 && ny > 0) {
        cheby.coeff.assign(static_cast<std::size_t>(nx * ny), 0.0L);
    } else {
        cheby.coeff.clear();
    }
}

/// Cheby2D_Evaluate: Clenshaw's recurrence, inner loop over the time
/// (x) coefficients, outer loop over frequency (y).
long_double cheby2d_evaluate_impl(const Cheby2D& cheby, long_double x, long_double y)
{
    long_double dj = 0.0L, dj1 = 0.0L, dj2 = 0.0L;
    for (int j = cheby.ny - 1; j >= 0; j--) {
        long_double di = 0.0L, di1 = 0.0L, di2 = 0.0L;
        const long_double* coeffcurr =
            cheby.coeff.data() + static_cast<std::size_t>((j + 1) * cheby.nx - 1);
        for (int i = cheby.nx - 1; i > 0; i--) {
            di2 = di1;
            di1 = di;
            di = 2.0L * x * di1 - di2 + *(coeffcurr--);
        }
        // di0, the special c_0/2 term.
        di = x * di - di1 + 0.5L * (*coeffcurr--);
        dj2 = dj1;
        dj1 = dj;
        if (j > 0) {
            dj = 2.0L * y * dj1 - dj2 + di;
        } else {
            dj = y * dj1 - dj2 + 0.5L * di;
        }
    }
    return dj;
}

/// Cheby2D_Construct_x_Derivative: the coefficient recurrence d/dx of the
/// expansion in the same Chebyshev basis (the reference's "frequency"
/// polynomial: derivative of phase with respect to the normalised time
/// coordinate x).
void cheby2d_construct_x_derivative(Cheby2D& dcheby, const Cheby2D& cheby)
{
    cheby2d_init(dcheby, cheby.nx, cheby.ny);
    const int nx = cheby.nx;
    int i = 0;
    for (int iy = 0; iy < cheby.ny; iy++) {
        dcheby.coeff[static_cast<std::size_t>(i + nx - 1)] = 0.0L;
        dcheby.coeff[static_cast<std::size_t>(i + nx - 2)] =
            2.0L * static_cast<long_double>(nx - 1)
            * cheby.coeff[static_cast<std::size_t>(i + nx - 1)];
        for (int ix = nx - 3; ix >= 0; ix--) {
            dcheby.coeff[static_cast<std::size_t>(i + ix)] =
                dcheby.coeff[static_cast<std::size_t>(i + ix + 2)]
                + 2.0L * static_cast<long_double>(ix + 1)
                      * cheby.coeff[static_cast<std::size_t>(i + ix + 1)];
        }
        i += nx;
    }
}

/// The phase the reference's chebyModelFunc computes for one grid
/// observation: the absolute model phase (phaseint + phase5 in the
/// reference) minus the reference observation's phase minus the
/// dispersion term dispersion_constant / freq^2 (freq in MHz, square in
/// double as in the reference).
///
/// The reference evaluates all observations of a segment in one
/// formBatsAll/formResiduals call; the absolute phase of observation k is
///   obsn.phase = (int)F0 * ((int)bbat - (int)PEPOCH) * 86400 + phase5
/// where phase5 is the component sum (the timing-model phase at bbat,
/// what TimingModel::phase_at_bat produces) and the integer part is the
/// reference's phaseint precision split.
std::vector<long_double> observation_phases(const TimingModel& model,
                                            const Ephemeris* ephemeris,
                                            const std::vector<ToaInput>& toas)
{
    const std::vector<ToaCache> caches = compute_residuals(model, toas, ephemeris);
    const int nf0 = static_cast<int>(model.numeric_or("F0", 0.0L));
    const int ntpepoch = static_cast<int>(model.numeric_or("PEPOCH", 0.0L));
    std::vector<long_double> phases(toas.size());
    for (std::size_t i = 0; i < toas.size(); ++i) {
        // phaseint = nf0*ntpd*86400.0 (the reference computes the product
        // in double, exactly representable for these magnitudes).
        const int ntpd =
            static_cast<int>(caches[i].barycentric_arrival_time.days) - ntpepoch;
        const long_double phaseint = static_cast<long_double>(nf0 * ntpd * 86400.0);
        phases[i] = phaseint + caches[i].model_phase_cycles;
    }
    return phases;
}

/// One grid observation: SAT (MJD), observing frequency (MHz) and the
/// observatory code.
struct GridPoint {
    long_double sat = 0;
    long_double freq = 0;
    std::string site;
};

/// Turn a grid (with the reference observation first) into ToaInputs for
/// the residual pipeline. The reference leaves the uncertainty zero and
/// the flags empty.
std::vector<ToaInput> make_toas(const std::vector<GridPoint>& points)
{
    std::vector<ToaInput> toas;
    toas.reserve(points.size());
    for (const GridPoint& point : points) {
        ToaInput toa;
        toa.site_arrival_time = MJD(point.sat);
        toa.observing_frequency_mhz = static_cast<double>(point.freq);
        toa.observatory_id = point.site;
        toa.toa_uncertainty_us = 0.0;
        toas.push_back(std::move(toa));
    }
    return toas;
}

/// Build one segment's ChebyModel from the model phases on `points`
/// (elements 1..nx*ny; element 0 is the reference observation).
///
/// The dispersion constant is estimated only on the first ("construct")
/// call — the reference's compute_dispersion_constant flag: the two
/// reference grid points at obsn indices nx/2 and nx/2 + (ny-1)*nx span
/// the frequency axis at the middle time column.
void fill_segment(ChebyModel& segment,
                  const std::vector<long_double>& phases,
                  const std::vector<ToaInput>& toas,
                  int nx,
                  int ny,
                  bool compute_dispersion_constant)
{
    const long_double rphase = phases[0];
    if (compute_dispersion_constant) {
        const int iref0 = nx / 2;
        const int iref1 = nx / 2 + (ny - 1) * nx;
        const long_double freq_ref0 = static_cast<long_double>(
            toas[static_cast<std::size_t>(iref0)].observing_frequency_mhz);
        const long_double freq_ref1 = static_cast<long_double>(
            toas[static_cast<std::size_t>(iref1)].observing_frequency_mhz);
        const long_double freq_ref0_sq = freq_ref0 * freq_ref0;
        const long_double freq_ref1_sq = freq_ref1 * freq_ref1;
        segment.dispersion_constant = (phases[static_cast<std::size_t>(iref0)]
                                       - phases[static_cast<std::size_t>(iref1)])
                                      / ((1.0L / freq_ref0_sq) - (1.0L / freq_ref1_sq));
    }
    // z[g] = phase[g] - rphase - dispersion_constant / freq^2. The
    // frequency square of the reference is a double product
    // (obsn.freq is a double), converted to long double for the division.
    std::vector<long_double> z(static_cast<std::size_t>(nx * ny));
    for (int g = 0; g < nx * ny; ++g) {
        const double freq = toas[static_cast<std::size_t>(1 + g)].observing_frequency_mhz;
        const double freq_sq = freq * freq;
        z[static_cast<std::size_t>(g)] =
            phases[static_cast<std::size_t>(1 + g)] - rphase
            - segment.dispersion_constant / static_cast<long_double>(freq_sq);
    }

    // Cheby2D_Construct: the discrete orthogonality transform. The node
    // coordinates for the construction are the Chebyshev nodes
    // x_i = cos(pi (i+1/2)/nx); the basis tables are T_i(x_a).
    cheby2d_init(segment.cheby, nx, ny);
    std::vector<long_double> Tx(static_cast<std::size_t>(nx * nx));
    std::vector<long_double> Ty(static_cast<std::size_t>(ny * ny));
    for (int i = 0; i < nx; i++) {
        for (int a = 0; a < nx; a++) {
            Tx[static_cast<std::size_t>(i * nx + a)] = cosl(
                kPiL * static_cast<long_double>(i) * (static_cast<long_double>(a) + 0.5L)
                / static_cast<long_double>(nx));
        }
    }
    for (int j = 0; j < ny; j++) {
        for (int b = 0; b < ny; b++) {
            Ty[static_cast<std::size_t>(j * ny + b)] = cosl(
                kPiL * static_cast<long_double>(j) * (static_cast<long_double>(b) + 0.5L)
                / static_cast<long_double>(ny));
        }
    }
    for (int i = 0; i < nx; i++) {
        for (int j = 0; j < ny; j++) {
            long_double sum = 0.0L;
            for (int b = 0; b < ny; b++) {
                long_double sum2 = 0.0L;
                for (int a = 0; a < nx; a++) {
                    sum2 += z[static_cast<std::size_t>(b * nx + a)]
                            * Tx[static_cast<std::size_t>(i * nx + a)];
                }
                sum += Ty[static_cast<std::size_t>(j * ny + b)] * sum2;
            }
            segment.cheby.coeff[static_cast<std::size_t>(j * nx + i)] =
                4.0L * sum / static_cast<long_double>(nx * ny);
        }
    }
    cheby2d_construct_x_derivative(segment.frequency_cheby, segment.cheby);
}

/// The observation list of one segment: the reference observation first,
/// then the grid in the reference's order (iy outer, ix inner). For
/// construction the nodes are Chebyshev nodes; for the self-test the grid
/// points are uniform mid-band samples (Cheby2D_Test's x/y arrays).
std::vector<GridPoint> make_segment_points(const ChebyModel& segment,
                                           const PredictorSpec& spec,
                                           const std::vector<long_double>& x,
                                           const std::vector<long_double>& y,
                                           long_double tzrmjd,
                                           long_double tzrfrq,
                                           const std::string& tzrsite)
{
    const int nx = segment.cheby.nx;
    const int ny = segment.cheby.ny;
    std::vector<GridPoint> points;
    points.reserve(static_cast<std::size_t>(nx * ny) + 1);
    GridPoint reference;
    reference.sat = tzrmjd;
    reference.freq = tzrfrq;
    reference.site = tzrsite;
    points.push_back(reference);
    for (int iy = 0; iy < ny; iy++) {
        for (int ix = 0; ix < nx; ix++) {
            GridPoint point;
            point.sat = segment.mjd_start
                        + (x[static_cast<std::size_t>(ix)] + 1.0L) * 0.5L
                              * (segment.mjd_end - segment.mjd_start);
            point.freq = segment.freq_start
                         + (y[static_cast<std::size_t>(iy)] + 1.0L) * 0.5L
                               * (segment.freq_end - segment.freq_start);
            point.site = spec.site;
            points.push_back(point);
        }
    }
    return points;
}

ChebyModel construct_segment(const TimingModel& model,
                             const Ephemeris* ephemeris,
                             const PredictorSpec& spec,
                             const std::string& tzrsite,
                             long_double tzrmjd,
                             long_double tzrfrq,
                             long_double mjd_start,
                             long_double mjd_end,
                             int nx,
                             int ny)
{
    ChebyModel segment;
    segment.psrname = model.config().pulsar_name;
    segment.sitename = spec.site;
    segment.mjd_start = mjd_start;
    segment.mjd_end = mjd_end;
    segment.freq_start = spec.freq_start;
    segment.freq_end = spec.freq_end;
    cheby2d_init(segment.cheby, nx, ny);
    cheby2d_init(segment.frequency_cheby, nx, ny);

    std::vector<long_double> x(static_cast<std::size_t>(nx));
    std::vector<long_double> y(static_cast<std::size_t>(ny));
    for (int i = 0; i < nx; i++) {
        x[static_cast<std::size_t>(i)] =
            cosl(kPiL * (static_cast<long_double>(i) + 0.5L) / nx);
    }
    for (int i = 0; i < ny; i++) {
        y[static_cast<std::size_t>(i)] =
            cosl(kPiL * (static_cast<long_double>(i) + 0.5L) / ny);
    }
    const std::vector<GridPoint> points =
        make_segment_points(segment, spec, x, y, tzrmjd, tzrfrq, tzrsite);
    const std::vector<ToaInput> toas = make_toas(points);
    const std::vector<long_double> phases = observation_phases(model, ephemeris, toas);
    fill_segment(segment, phases, toas, nx, ny, true);
    return segment;
}

/// ChebyModel_Test: compare the expansion against direct model phases on
/// a uniform sub-grid of one segment. `combine_into` holds the running
/// set-level statistics (sum of squares, max abs).
void test_segment(const TimingModel& model,
                  const Ephemeris* ephemeris,
                  const PredictorSpec& spec,
                  const ChebyModel& segment,
                  const std::string& tzrsite,
                  long_double tzrmjd,
                  long_double tzrfrq,
                  int nx_test,
                  int ny_test,
                  long_double& sum_rms_sq,
                  long_double& max_mav)
{
    std::vector<long_double> x(static_cast<std::size_t>(nx_test));
    std::vector<long_double> y(static_cast<std::size_t>(ny_test));
    for (int i = 0; i < nx_test; i++) {
        x[static_cast<std::size_t>(i)] =
            -1.0L + 2.0L * (static_cast<long_double>(i) + 0.5L) / nx_test;
    }
    for (int i = 0; i < ny_test; i++) {
        y[static_cast<std::size_t>(i)] =
            -1.0L + 2.0L * (static_cast<long_double>(i) + 0.5L) / ny_test;
    }
    // Test observations: compared against the segment's existing
    // dispersion constant (compute_dispersion_constant = false).
    std::vector<GridPoint> points;
    points.reserve(static_cast<std::size_t>(nx_test * ny_test) + 1);
    GridPoint reference;
    reference.sat = tzrmjd;
    reference.freq = tzrfrq;
    reference.site = tzrsite;
    points.push_back(reference);
    for (int iy = 0; iy < ny_test; iy++) {
        for (int ix = 0; ix < nx_test; ix++) {
            GridPoint point;
            point.sat = segment.mjd_start
                        + (x[static_cast<std::size_t>(ix)] + 1.0L) * 0.5L
                              * (segment.mjd_end - segment.mjd_start);
            point.freq = segment.freq_start
                         + (y[static_cast<std::size_t>(iy)] + 1.0L) * 0.5L
                               * (segment.freq_end - segment.freq_start);
            point.site = spec.site;
            points.push_back(point);
        }
    }
    const std::vector<ToaInput> toas = make_toas(points);
    const std::vector<long_double> phases = observation_phases(model, ephemeris, toas);

    long_double ssdiff = 0.0L;
    long_double maxdiff = 0.0L;
    const long_double rphase = phases[0];
    for (int iy = 0; iy < ny_test; iy++) {
        for (int ix = 0; ix < nx_test; ix++) {
            const std::size_t g = static_cast<std::size_t>(iy * nx_test + ix);
            const double freq = toas[g + 1].observing_frequency_mhz;
            const double freq_sq = freq * freq;
            const long_double z =
                phases[g + 1] - rphase
                - segment.dispersion_constant / static_cast<long_double>(freq_sq);
            const long_double fprime =
                cheby2d_evaluate_impl(segment.cheby,
                                      x[static_cast<std::size_t>(ix)],
                                      y[static_cast<std::size_t>(iy)]);
            const long_double diff = z - fprime;
            if (std::fabs(diff) > maxdiff) {
                maxdiff = std::fabs(diff);
            }
            ssdiff += diff * diff;
        }
    }
    const long_double rms =
        std::sqrt(ssdiff / static_cast<long_double>(nx_test * ny_test));
    sum_rms_sq += rms * rms;
    if (maxdiff > max_mav) {
        max_mav = maxdiff;
    }
}

/// ChebyModel_Write (the exact t2pred.dat layout).
void write_segment(const ChebyModel& segment, std::FILE* out)
{
    std::fprintf(out, "ChebyModel BEGIN\n");
    std::fprintf(out, "PSRNAME %s\n", segment.psrname.c_str());
    std::fprintf(out, "SITENAME %s\n", segment.sitename.c_str());
    std::fprintf(out, "TIME_RANGE %.34Lg %.34Lg\n", segment.mjd_start, segment.mjd_end);
    std::fprintf(out, "FREQ_RANGE %.34Lg %.34Lg\n", segment.freq_start, segment.freq_end);
    std::fprintf(out, "DISPERSION_CONSTANT %.34Lg\n", segment.dispersion_constant);
    std::fprintf(out, "NCOEFF_TIME %d\n", segment.cheby.nx);
    std::fprintf(out, "NCOEFF_FREQ %d\n", segment.cheby.ny);
    const int nx = segment.cheby.nx;
    const int ny = segment.cheby.ny;
    for (int ix = 0; ix < nx; ix++) {
        std::fprintf(out, "COEFFS");
        for (int iy = 0; iy < ny; iy++) {
            std::fprintf(out,
                         " %.25Lg",
                         segment.cheby.coeff[static_cast<std::size_t>(iy * nx + ix)]);
            if ((iy + 1) % 3 == 0) {
                std::fprintf(out, "\n");
            }
        }
        std::fprintf(out, "\n");
    }
    std::fprintf(out, "ChebyModel END\n");
}

} // namespace

long_double cheby2d_evaluate(const Cheby2D& cheby, long_double x, long_double y)
{
    return cheby2d_evaluate_impl(cheby, x, y);
}

long_double
cheby_model_get_phase(const ChebyModel& segment, long_double mjd, long_double freq_mhz)
{
    return cheby2d_evaluate_impl(segment.cheby,
                                 -1.0L
                                     + 2.0L * (mjd - segment.mjd_start)
                                           / (segment.mjd_end - segment.mjd_start),
                                 -1.0L
                                     + 2.0L * (freq_mhz - segment.freq_start)
                                           / (segment.freq_end - segment.freq_start))
           + segment.dispersion_constant / (freq_mhz * freq_mhz);
}

long_double cheby_model_get_frequency(const ChebyModel& segment,
                                      long_double mjd,
                                      long_double freq_mhz)
{
    return cheby2d_evaluate_impl(segment.frequency_cheby,
                                 -1.0L
                                     + 2.0L * (mjd - segment.mjd_start)
                                           / (segment.mjd_end - segment.mjd_start),
                                 -1.0L
                                     + 2.0L * (freq_mhz - segment.freq_start)
                                           / (segment.freq_end - segment.freq_start))
           * 2.0L / (segment.mjd_end - segment.mjd_start) / 86400.0L;
}

long_double
cheby_model_set_get_phase(const ChebyModelSet& set, long_double mjd, long_double freq_mhz)
{
    // ChebyModelSet_GetNearest: among the segments whose [mjd_start,
    // mjd_end] contains mjd, the one whose midpoint is closest.
    int inearest = -1;
    long_double best_offset = 1e6L;
    for (std::size_t iseg = 0; iseg < set.segments.size(); iseg++) {
        const ChebyModel& segment = set.segments[iseg];
        if (mjd < segment.mjd_start || mjd > segment.mjd_end) {
            continue;
        }
        const long_double offset =
            std::fabs((segment.mjd_start + segment.mjd_end) / 2.0L - mjd);
        if (offset < best_offset) {
            inearest = static_cast<int>(iseg);
            best_offset = offset;
        }
    }
    if (inearest < 0) {
        return -1.0L;
    }
    return cheby_model_get_phase(set.segments[static_cast<std::size_t>(inearest)],
                                 mjd,
                                 freq_mhz);
}

PredictorTestResult
write_predictor(TimingModel& model, const Ephemeris* ephemeris, const PredictorSpec& spec)
{
    // tempo2.C:458-480 — the TZR defaults (with the reference's warnings).
    const ParameterValue* tzrmjd_param = model.find_parameter("TZRMJD");
    if (tzrmjd_param == nullptr || !tzrmjd_param->is_set) {
        PHAMETRON_LOG_WARN("predict.chebyshev",
                           "WARNING: tzrmjd not set.  Setting to {}",
                           static_cast<double>(model.numeric_or("PEPOCH", 0.0L)));
        ParameterValue value;
        value.name = "TZRMJD";
        value.value = model.numeric_or("PEPOCH", 0.0L);
        value.is_set = true;
        model.set_parameter(std::move(value));
        tzrmjd_param = model.find_parameter("TZRMJD");
    }
    const ParameterValue* tzrfrq_param = model.find_parameter("TZRFRQ");
    if (tzrfrq_param == nullptr || !tzrfrq_param->is_set) {
        PHAMETRON_LOG_WARN("predict.chebyshev",
                           "WARNING: tzrfrq not set.  Setting to 1400");
        ParameterValue value;
        value.name = "TZRFRQ";
        value.value = 1400.0L;
        value.is_set = true;
        model.set_parameter(std::move(value));
        tzrfrq_param = model.find_parameter("TZRFRQ");
    }
    const ParameterValue* tzrsite_param = model.find_parameter("TZRSITE");
    std::string tzrsite = (tzrsite_param != nullptr && tzrsite_param->is_set)
                              ? tzrsite_param->text
                              : std::string();
    if (tzrsite.empty() || tzrsite == "NULL") {
        // strcmp(psr[0].tzrsite,"NULL")==0 / strlen<1: fall back to the
        // grid site.
        tzrsite = spec.site;
    }

    PHAMETRON_LOG_INFO("predict.chebyshev", "Calculating predictor >{}<", tzrsite);

    const long_double tzrmjd = model.numeric_or("TZRMJD", 0.0L);
    const long_double tzrfrq = model.numeric_or("TZRFRQ", 1400.0L);

    // ChebyModelSet_Construct: segment geometry with 10% overlap.
    const long_double overlap = spec.segment_length * 0.1L;
    const int nsegments = static_cast<int>(
        std::ceil((spec.mjd_end - spec.mjd_start) / (spec.segment_length - overlap)));
    if (nsegments <= 0) {
        PHAMETRON_THROW(InvalidArgument,
                        "predictor needs mjd_end > mjd_start and a positive "
                        "segment length");
    }
    // The derivative recurrence needs at least two time coefficients; the
    // reference's odd-count adjustment never goes below 2 (0 would be
    // out-of-bounds there).
    if (spec.ntimecoeff < 2 || spec.nfreqcoeff < 2) {
        PHAMETRON_THROW(InvalidArgument,
                        "predictor needs at least 2 time and frequency coefficients");
    }

    ChebyModelSet cms;
    cms.segments.reserve(static_cast<std::size_t>(nsegments));
    for (int iseg = 0; iseg < nsegments; iseg++) {
        long_double seg_start = spec.mjd_start + iseg * (spec.segment_length - overlap);
        long_double seg_end = seg_start + spec.segment_length;
        if (seg_end > spec.mjd_end) {
            seg_end = spec.mjd_end;
        }
        cms.segments.push_back(construct_segment(model,
                                                 ephemeris,
                                                 spec,
                                                 tzrsite,
                                                 tzrmjd,
                                                 tzrfrq,
                                                 seg_start,
                                                 seg_end,
                                                 spec.ntimecoeff,
                                                 spec.nfreqcoeff));
    }

    // t2pred.dat (the reference's fixed output name in the CWD).
    std::FILE* out = std::fopen("t2pred.dat", "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "Could not open t2pred.dat for writing!");
    }
    std::fprintf(out, "ChebyModelSet %d segments\n", nsegments);
    for (const ChebyModel& segment : cms.segments) {
        write_segment(segment, out);
    }
    std::fclose(out);

    // ChebyModelSet_Test.
    const int nmjd = spec.ntimecoeff * 5 * nsegments;
    const int nfreq = spec.nfreqcoeff * 5 * nsegments;
    long_double sum_rms_sq = 0.0L;
    long_double max_mav = 0.0L;
    for (const ChebyModel& segment : cms.segments) {
        test_segment(model,
                     ephemeris,
                     spec,
                     segment,
                     tzrsite,
                     tzrmjd,
                     tzrfrq,
                     nmjd / nsegments,
                     nfreq / nsegments,
                     sum_rms_sq,
                     max_mav);
    }

    const long_double f0 = model.numeric_or("F0", 0.0L);
    PredictorTestResult result;
    result.rms_seconds = std::sqrt(sum_rms_sq / static_cast<long_double>(nsegments)) / f0;
    result.mav_seconds = max_mav / f0;
    PHAMETRON_LOG_INFO("predict.chebyshev",
                       "Predictive model constructed and written to t2pred.dat.");
    // The reference prints %.3Lg of both values (3 significant digits).
    char rms_buf[64];
    char mav_buf[64];
    std::snprintf(rms_buf, sizeof(rms_buf), "%.3Lg", result.rms_seconds);
    std::snprintf(mav_buf, sizeof(mav_buf), "%.3Lg", result.mav_seconds);
    PHAMETRON_LOG_INFO("predict.chebyshev",
                       "RMS error = {} s MAV= {} s",
                       rms_buf,
                       mav_buf);
    return result;
}

} // namespace phametron
