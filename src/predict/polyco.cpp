// TEMPO1-style polyco generation — see predict/polyco.hpp.
// Every numeric step mirrors polyco.C line by line: atimfake (fake TOA
// layout around the site transit), the Chebyshev fit of the model phase
// (tzFit + chebpc + pcshft), and the two output files' exact formats.
// The reference's quirks are reproduced deliberately: the +2-minute RA
// rounding, the 1e-8 truncation of the fake epochs, the 31-point Chebyshev
// nodes with the +5-minute padding, and the doppler scaling by 1e6/100.

#include "phametron/predict/polyco.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/observatory/observatory.hpp"
#include "phametron/pipeline/pipeline.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>

namespace phametron {

namespace {

// polyco.C:93 — 1 solar day = 1.002737909 sidereal days.
constexpr long double kSolsid = 1.002737909L;
constexpr int kNodesPerSet = 31; // atimfake's ntoas (30 Chebyshev + padding)
constexpr std::size_t kMaxFakeToas = 800;

long double fortran_mod(long double a, long double p)
{
    return a - std::floor(a / p) * p;
}

/// FORTRAN NINT: nearest integer, halves away from zero.
long double fortran_nint(long double x)
{
    return x >= 0.0L ? std::floor(x + 0.5L) : std::ceil(x - 0.5L);
}

/// The reference truncates fake epochs to 1e-8 day via two integer casts
/// (atimfake's ntmp1/ntmp2 dance) — reproduce bit for bit.
long double truncate_e8(long_double mjd)
{
    const int whole = static_cast<int>(mjd * 1.0e8L);
    const int frac = static_cast<int>((mjd * 1.0e8L - whole) * 100.0L);
    return static_cast<long double>(frac) * 1.0e-10L
           + static_cast<long double>(whole) * 1.0e-8L;
}

bool is_barycentric_name(const std::string& site)
{
    std::string upper = site;
    for (char& c : upper) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return site == "@" || upper == "BAT";
}

/// atimfake port: fake TOA epochs around the site transit. Returns the
/// fake SATs (with the TZR reference first), the per-set time axes in
/// minutes, the set count and the span.
struct FakeLayout {
    std::vector<long_double> sat;
    std::vector<long_double> tmin;
    int nsets = 0;
    int span_minutes = 0;
};

FakeLayout
make_fake_layout(const TimingModel& model, const PolycoSpec& spec, long double afmjd)
{
    FakeLayout layout;
    layout.span_minutes = spec.nspan;

    // Observatory longitude for the transit time (zero at the barycentre).
    long double alng = 0.0L;
    if (!is_barycentric_name(spec.site)) {
        const Observatory site = lookup_observatory(spec.site);
        alng = std::atan2(-site.y, site.x);
    }

    // Local sidereal time of 0h UT + the reference's mysterious 0.154374 h.
    const long double hlst =
        24.0L * fortran_mod(kSolsid * afmjd + 0.154374L - alng / (2.0L * M_PI), 1.0L);
    const long double raj_hours = model.numeric_or("RAJ", 0.0L) / M_PI * 12.0L;
    // The "+2" converts RAJ to the current epoch with one extra minute —
    // carried over verbatim from atimfake.f.
    const long double rax =
        static_cast<long double>(static_cast<int>(raj_hours))
        + static_cast<long double>(
              static_cast<int>((raj_hours - static_cast<int>(raj_hours)) * 60.0L) + 2)
              / 60.0L;
    long double wait = (rax - hlst) / kSolsid; // sidereal -> solar
    if (wait < -spec.maxha) {
        wait += 24.0L / kSolsid;
    }

    long double mjd1 =
        afmjd + (wait - spec.maxha) / 24.0L + spec.nspan / (2.0L * 1440.0L);
    const long double nmjd = std::floor(mjd1);
    mjd1 = fortran_nint(48.0L * (mjd1 - std::floor(mjd1))) / 48.0L;
    layout.nsets =
        static_cast<int>((120.0L * spec.maxha + spec.nspan - 1.0L) / spec.nspan);

    // Truncate the set start to 1e-8 day (the TEMPO-inherited quirk).
    long double mjd2 = truncate_e8(mjd1);
    mjd1 = mjd2;

    // Chebyshev fit bounds: the span plus 5 minutes of padding on each side.
    const long double b = spec.nspan / 2.0L + 5.0L;
    const long double a = -b;
    const long double bma = 0.5L * (b - a);
    const long double bpa = 0.5L * (b + a);

    const std::size_t nfake = static_cast<std::size_t>(kNodesPerSet) * layout.nsets;
    if (nfake + 1 > kMaxFakeToas) {
        PHAMETRON_THROW(InvalidState, "Tspan too small (polyco fake TOA cap)");
    }

    layout.sat.assign(nfake, 0.0L);
    layout.tmin.assign(nfake, 0.0L);
    long double x[kNodesPerSet];
    for (int k = 1; k <= kNodesPerSet; ++k) {
        x[k - 1] = std::cos(M_PI * (k - 0.5L) / kNodesPerSet) * bma + bpa;
    }

    std::size_t index = 0;
    long_double val0 = 0.0L;
    for (int set = 0; set < layout.nsets; ++set) {
        mjd2 = mjd1 + set * spec.nspan / 1440.0L;
        for (int k = 0; k < kNodesPerSet; ++k) {
            long double val = mjd2 + x[k] / 1440.0L;
            val = truncate_e8(val);
            if (index == 0) {
                val0 = val;
            }
            layout.sat[index] = val + nmjd;
            layout.tmin[index] = 1440.0L * (val - val0);
            ++index;
        }
    }
    return layout;
}

/// chebpc port (chebpc.f / Numerical Recipes): Chebyshev coefficients ->
/// polynomial coefficients.
void chebpc(const long double* c, long double* d, int n)
{
    long double dd[50] = { 0 };
    for (int j = 0; j < n; ++j) {
        d[j] = 0.0;
        dd[j] = 0.0;
    }
    d[0] = c[n - 1];
    for (int j = n - 2; j >= 1; --j) {
        for (int k = n - 1 - j; k >= 1; --k) {
            const long double sv = d[k];
            d[k] = 2.0 * d[k - 1] - dd[k];
            dd[k] = sv;
        }
        const long double sv = d[0];
        d[0] = -dd[0] + c[j];
        dd[0] = sv;
    }
    for (int j = n - 1; j >= 1; --j) {
        d[j] = d[j - 1] - dd[j];
    }
    d[0] = -dd[0] + 0.5 * c[0];
}

/// pcshft port: map the polynomial's domain onto [a, b].
void pcshft(long double a, long double b, long double* d, int n)
{
    long double constant_term = 2.0 / (b - a);
    long double fac = constant_term;
    for (int j = 2; j <= n; ++j) {
        d[j - 1] = d[j - 1] * fac;
        fac = fac * constant_term;
    }
    constant_term = 0.5 * (a + b);
    for (int j = 1; j < n; ++j) {
        for (int k = n - 1; k >= j; --k) {
            d[k - 1] = d[k - 1] - constant_term * d[k];
        }
    }
}

/// Fixed month names — the reference formats the set date with strftime's
/// %b in the C locale ("23-Dec-24"); a table keeps us locale-independent.
const char* const kMonthNames[12] = { "Jan", "Feb", "Mar", "Apr", "May", "Jun",
                                      "Jul", "Aug", "Sep", "Oct", "Nov", "Dec" };

/// tzFit port: one file entry per set, from the fake TOAs' model phases.
void write_polyco_sets(const TimingModel& model,
                       const std::vector<ToaCache>& caches,
                       const std::vector<long_double>& sats,
                       const FakeLayout& layout,
                       const PolycoSpec& spec,
                       bool true_dm)
{
    const std::string prefix = spec.file_prefix;
    std::FILE* fout = std::fopen((prefix + "polyco_new.dat").c_str(), "a");
    std::FILE* fout2 = std::fopen((prefix + "newpolyco.dat").c_str(), "a");
    if (fout == nullptr || fout2 == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open polyco output files");
    }

    const int ntoas = kNodesPerSet + 1; // tzFit's counting unit
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const long_double pepoch = model.numeric_or("PEPOCH", 0.0L);
    long_double coeff[32];
    char bin_phase[32];
    std::strcpy(bin_phase, " ");

    // The spin phase the pipeline carries is the reference engine's
    // DECOMPOSED phase (phase5: the (int)F0 x (int)day block excluded, an
    // anti-cancellation trick from TEMPO's phase2). The polyco code reads
    // obsn[].phase = phaseint + phase5 with the integer block re-added
    // (formResiduals.C:2347-2350) AND the first TOA's fractional phase
    // subtracted (phase5 -= phas1, formResiduals.C:2204) — reproduce both.
    const int nf0 = static_cast<int>(f0);
    const long double phas1 = fortran_mod(caches[0].model_phase_cycles, 1.0L);
    auto full_phase = [&](const ToaCache& cache) {
        const int ntpd = static_cast<int>(cache.barycentric_arrival_time.days)
                         - static_cast<int>(pepoch);
        return cache.model_phase_cycles + static_cast<long double>(nf0 * ntpd) * 86400.0L
               - phas1;
    };

    for (int set = 0; set < layout.nsets; ++set) {
        // iref is the reference TOA's OBSERVATION index (obsn-flavoured,
        // 0 = the TZR entry); the layout arrays are 0-based NODE indices,
        // so node = observation index - 1.
        const int iref_obs =
            (set + 1) * (ntoas - 1) - static_cast<int>((ntoas - 1) / 2.0);
        const int iref = iref_obs - 1;
        const long_double rtime = layout.tmin[static_cast<std::size_t>(iref)];
        const long_double sat_ref = sats[static_cast<std::size_t>(iref)];
        const long double afmjd = std::floor(sat_ref);
        const long_double tmid_mjd = sat_ref - afmjd;

        // Set date: "%d-%b-%y" of the set's middle TOA, with a leading
        // zero day turned into a space (the original TEMPO format).
        {
            const std::time_t seconds =
                static_cast<std::time_t>(static_cast<double>(afmjd - 40587.0) * 86400.0);
            std::tm utc_parts = {};
            gmtime_r(&seconds, &utc_parts);
            char date_buf[16];
            std::snprintf(date_buf,
                          sizeof(date_buf),
                          "%2d-%s-%02d",
                          utc_parts.tm_mday,
                          kMonthNames[utc_parts.tm_mon],
                          (utc_parts.tm_year + 1900) % 100);
            if (date_buf[0] == '0') {
                date_buf[0] = ' ';
            }

            const long_double rphase =
                full_phase(caches[static_cast<std::size_t>(iref_obs)]);
            long double t[32], ph[32];
            int i = iref_obs - static_cast<int>((ntoas - 1) / 2.0) - 1;
            for (int j = 1; j < ntoas; ++j) {
                ++i;
                t[j] = layout.tmin[static_cast<std::size_t>(i - 1)] - rtime;
                ph[j] = full_phase(caches[static_cast<std::size_t>(i)]) - rphase
                        - t[j] * f0 * 60.0L;
            }

            // chebft: cosine transform of the detrended phases.
            const long double fac = 2.0L / (ntoas - 1);
            long double c[32];
            for (int j = 1; j < ntoas; ++j) {
                long double sum = 0.0L;
                for (int k = 1; k < ntoas; ++k) {
                    sum +=
                        ph[k]
                        * std::cos(M_PI * (j - 1)
                                   * ((k - 0.5L) / static_cast<long double>(ntoas - 1)));
                }
                c[j - 1] = fac * sum;
            }

            const long double b = layout.span_minutes / 2.0L + 5.0L;
            const long double a = -b;
            chebpc(c, coeff, spec.ncoeff);
            pcshft(a, b, coeff, spec.ncoeff);

            long double sq = 0.0L;
            for (int j = 1; j < ntoas; ++j) {
                long double phtst = coeff[0];
                long double arg = t[j];
                for (int k = 1; k < spec.ncoeff; ++k) {
                    phtst += coeff[k] * arg;
                    arg *= t[j];
                }
                sq += (phtst - ph[j]) * (phtst - ph[j]);
            }
            // The reference stores rms in a double (tzFit's `double rms`),
            // truncating at the store — the printed %7.3f reads a double.
            double rms = static_cast<double>(1.0e6L * std::sqrt(sq / (ntoas - 1))
                                             / f0); // us -> periods below

            // UTC print of the set middle.
            int nut_sec =
                static_cast<int>(fortran_mod(86400.0L * tmid_mjd + 0.005L, 86400.0L));
            const int nut_hrs = static_cast<int>(nut_sec / 3600.0);
            const int nut_min = static_cast<int>((nut_sec - 3600 * nut_hrs) / 60.0);
            const long double uts =
                static_cast<long double>(nut_sec - 3600 * nut_hrs - 60 * nut_min);
            const double utc =
                10000.0 * nut_hrs + 100.0 * nut_min + static_cast<double>(uts);

            // Binary phase (only when PB is set — t2fit gates likewise).
            bin_phase[0] = ' ';
            bin_phase[1] = '\0';
            const ParameterValue* pb = model.find_parameter("PB");
            if (pb != nullptr && pb->is_set) {
                const long double ct2 = caches[1].barycentric_arrival_time.days;
                // obsn[1] is the first fake NODE: node index 0 in the
                // 0-based layout arrays.
                const long double ct =
                    ct2 + (sats[static_cast<std::size_t>(iref_obs - 1)] - sats[0]);
                const long double phi_fac = 8.64e4L / (pb->value * 86400.0L);
                const ParameterValue* t0 = model.find_parameter("T0");
                const long double phi0 = fortran_mod(
                    (ct - (t0 != nullptr ? t0->value : 0.0L)) * phi_fac + 90000.0L,
                    1.0L);
                std::snprintf(bin_phase,
                              sizeof(bin_phase),
                              "%7.4Lf%9.4Lf",
                              phi0,
                              phi_fac);
            }

            const ToaCache& ref_cache = caches[static_cast<std::size_t>(iref_obs)];
            double doppler = static_cast<double>(
                (ref_cache.freq_ssb_hz - static_cast<long double>(spec.freq) * 1.0e6L)
                / (static_cast<long double>(spec.freq) * 1.0e6L));
            doppler *= 1.0e6 / 100.0; // the reference's unexplained scaling
            rms = static_cast<double>(
                std::log10(1.0e-6L * static_cast<long double>(rms) * f0));

            // DM: the par value, or the true-DM recovery from the delays.
            long double dm;
            if (!true_dm) {
                dm = model.numeric_or("DM", 0.0L);
            } else {
                dm = (ref_cache.tdis1_seconds + ref_cache.tdis2_seconds) * 2.41e-4
                     * 1.0e-12 * ref_cache.freq_ssb_hz * ref_cache.freq_ssb_hz;
            }

            // ---- TEMPO1-style entry (polyco_new.dat) -----------------------
            const std::string name = model.config().pulsar_name;
            const std::string print_name =
                !name.empty() && name[0] == 'J' ? name.substr(1) : name;
            std::fprintf(fout, "%-10.10s ", print_name.c_str());
            std::fprintf(fout, "%9.9s", date_buf);
            std::fprintf(fout, "%11.2f", utc);
            std::fprintf(fout, "%20.11f", static_cast<double>(afmjd + tmid_mjd));
            std::fprintf(fout, "%21.6f ", static_cast<double>(dm));
            std::fprintf(fout, "%6.3f", doppler);
            std::fprintf(fout, "%7.3f", rms);
            std::fprintf(fout, "\n");
            std::fprintf(fout, "%20.6Lf", rphase);
            std::fprintf(fout, "%18.12f", static_cast<double>(f0));
            std::fprintf(fout, "%5s", spec.site.c_str());
            std::fprintf(fout, "%5d", layout.span_minutes);
            std::fprintf(fout, "%5d", spec.ncoeff);
            std::fprintf(fout, "%10.3f", static_cast<double>(spec.freq));
            std::fprintf(fout, "%16s", bin_phase);
            std::fprintf(fout, "\n");
            for (int i = 0; i < spec.ncoeff; ++i) {
                std::fprintf(fout, "%25.17le", static_cast<double>(coeff[i]));
                if ((i + 1) % 3 == 0) {
                    std::fprintf(fout, "\n");
                }
            }
            if (spec.ncoeff % 3 != 0) {
                std::fprintf(fout, "\n");
            }

            // ---- TEMPO2 long-format entry (newpolyco.dat) ------------------
            std::fprintf(fout2, "TEMPO2: POLYCO TEMPO1 emulation\n");
            std::fprintf(fout2, "%-10.10s\n", print_name.c_str());
            std::fprintf(fout2, "%-9.9s\n", date_buf);
            std::fprintf(fout2, "%-11.2f\n", utc);
            std::fprintf(fout2, "%-.20Lf\n", afmjd + tmid_mjd);
            std::fprintf(fout2, "%-25.10Lf\n", dm);
            std::fprintf(fout2, "%-10.7f\n", doppler);
            std::fprintf(fout2, "%-7.3f\n", rms);
            std::fprintf(fout2, "%-.15Lf\n", rphase);
            std::fprintf(fout2, "%-.20Lf\n", f0);
            std::fprintf(fout2, "%-5s\n", spec.site.c_str());
            std::fprintf(fout2, "%-5d\n", layout.span_minutes);
            std::fprintf(fout2, "%-5d\n", spec.ncoeff);
            std::fprintf(fout2, "%-10.3f\n", static_cast<double>(spec.freq));
            if (std::strlen(bin_phase) < 2) {
                std::fprintf(fout2, "0.000000 0.00000\n");
            } else {
                std::fprintf(fout2, "%-16s\n", bin_phase);
            }
            for (int i = 0; i < spec.ncoeff; ++i) {
                std::fprintf(fout2, "%-.30Le\n", static_cast<long double>(coeff[i]));
            }
        }
    }
    std::fclose(fout);
    std::fclose(fout2);
}

} // namespace

void write_polyco(TimingModel& model, const Ephemeris* ephemeris, const PolycoSpec& spec)
{
    // The reference's TZR defaults (with its printf warnings).
    ParameterValue* tzrmjd = model.find_parameter("TZRMJD");
    if (tzrmjd == nullptr || !tzrmjd->is_set) {
        PHAMETRON_LOG_WARN("predict.polyco",
                           "tzrmjd not set. Setting to {}",
                           static_cast<double>(model.numeric_or("PEPOCH", 0.0L)));
        ParameterValue value;
        value.name = "TZRMJD";
        value.value = model.numeric_or("PEPOCH", 0.0L);
        value.is_set = true;
        model.set_parameter(std::move(value));
    }
    ParameterValue* tzrfrq = model.find_parameter("TZRFRQ");
    if (tzrfrq == nullptr || !tzrfrq->is_set) {
        PHAMETRON_LOG_WARN("predict.polyco", "tzrfrq not set. Setting to 1400");
        ParameterValue value;
        value.name = "TZRFRQ";
        value.value = 1400.0L;
        value.is_set = true;
        model.set_parameter(std::move(value));
    }

    // Erase any existing outputs (polyco.C:119-121).
    {
        std::FILE* f = std::fopen((spec.file_prefix + "polyco_new.dat").c_str(), "w");
        if (f != nullptr) {
            std::fclose(f);
        }
        f = std::fopen((spec.file_prefix + "newpolyco.dat").c_str(), "w");
        if (f != nullptr) {
            std::fclose(f);
        }
    }

    const bool bary = is_barycentric_name(spec.site);
    const long double tsid = 1.0L / kSolsid;

    // Per-day sweep around the transit (polyco.C:135-159).
    for (long double afmjd = spec.mjd_start; afmjd <= spec.mjd_end; afmjd += tsid) {
        const FakeLayout layout = make_fake_layout(model, spec, afmjd);

        // Fake TOAs: index 0 is the TZR reference (the reference engine's
        // obsn[0]); the rest sit at the Chebyshev nodes with the requested
        // site. Barycentric polycos run every TOA through the '@' semantics
        // (clockCorr=delayCorr=0) — including the TZR reference unless its
        // own site is a real observatory.
        // fakes[0] = the TZR reference; fakes[1..] = the Chebyshev nodes.
        std::vector<ToaInput> fakes(layout.sat.size() + 1);
        const ParameterValue* tzrsite = model.find_parameter("TZRSITE");
        fakes[0].site_arrival_time = MJD(model.numeric_or("TZRMJD", 0.0L));
        fakes[0].observing_frequency_mhz =
            static_cast<double>(model.numeric_or("TZRFRQ", 1400.0L));
        // The TZR reference runs through its OWN site's chain (polyco.C:
        // obsn[0] gets clockCorr/delayCorr=1 unless tzrsite is '@').
        fakes[0].observatory_id =
            tzrsite != nullptr && tzrsite->is_set ? tzrsite->text : std::string("@");
        fakes[0].toa_uncertainty_us = 0.0;
        for (std::size_t i = 0; i < layout.sat.size(); ++i) {
            fakes[i + 1].site_arrival_time = MJD(layout.sat[i]);
            fakes[i + 1].observing_frequency_mhz = static_cast<double>(spec.freq);
            fakes[i + 1].observatory_id = bary ? std::string("@") : spec.site;
            fakes[i + 1].toa_uncertainty_us = 0.0;
        }

        const std::vector<ToaCache> caches = compute_residuals(model, fakes, ephemeris);
        write_polyco_sets(model, caches, layout.sat, layout, spec, true);
    }

    // polyco.C:160-161: the reference warns that TEMPO1-style polycos pair
    // with -tempo1; informational only.
    PHAMETRON_LOG_INFO("predict.polyco",
                       "wrote {}polyco_new.dat and {}newpolyco.dat",
                       spec.file_prefix,
                       spec.file_prefix);
}

} // namespace phametron
