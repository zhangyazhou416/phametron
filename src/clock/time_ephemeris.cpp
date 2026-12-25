// Time ephemeris implementation — faithful port of TEMPO2 ifteph.C
// (IFTE_init / IFTE_get_Vals / IFTEinterp) for the IF99 model.
//
// The file format: a JPL-ephemeris-style binary with a 276-byte text header,
// two Chebyshev coefficient blocks (DeltaT and Earth velocity), one record
// per stepJD interval. All arithmetic is double, as in TEMPO2.

#include "phametron/clock/time_ephemeris.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include "phametron/core/error.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>

namespace phametron {

struct TimeEphemeris::Impl {
    std::FILE* f = nullptr;
    std::string path;

    double start_jd = 0;
    double end_jd = 0;
    double step_jd = 0;
    bool swap_endian = false;
    int reclen = 0;
    int irec = -1;
    double buf[322] = { 0 };

    // ipt[block][...] — start offset, count, subintervals per block
    int ipt[2][3] = { { 0, 0, 0 }, { 0, 0, 0 } };

    // interpolation state (TEMPO2 IFTE_interpolation_info)
    int np = 2;
    int nv = 3;
    double pc[20] = { 1.0, 0.0 };
    double vc[20] = { 0.0, 1.0 };
    double twot = 0;
    double t0 = 0; ///< normalized time within the current record
};

namespace {

void swap4(char* word)
{
    char tmp = word[0];
    word[0] = word[3];
    word[3] = tmp;
    tmp = word[1];
    word[1] = word[2];
    word[2] = tmp;
}

void swap_ints(int* words, int n)
{
    for (int i = 0; i < n; ++i) {
        swap4(reinterpret_cast<char*>(words + i));
    }
}

void swap_doubles(double* values, int n)
{
    // Full 8-byte reversal per word — TEMPO2 IFTswap8: 0<->7, 1<->6, 2<->5,
    // 3<->4. (Swapping two 4-byte halves separately is NOT the same thing.)
    char* bytes = reinterpret_cast<char*>(values);
    for (int i = 0; i < n; ++i) {
        char* w = bytes + 8 * i;
        for (int k = 0; k < 4; ++k) {
            char tmp = w[k];
            w[k] = w[7 - k];
            w[7 - k] = tmp;
        }
    }
}

/// Chebyshev interpolation — port of TEMPO2 IFTEinterp (JPL-style, with the
/// position/velocity bookkeeping the original keeps across calls).
void ifte_interpolate(TimeEphemeris::Impl& ifte,
                      const double* coef,
                      const double t[2],
                      int ncf,
                      int ncm,
                      int na,
                      int ifl,
                      double* posvel)
{
    double dt1 = 0, temp = 0, tc = 0, vfac = 0, temp1 = 0;

    // Sub-interval number and normalized Chebyshev time within it.
    const double dna = static_cast<double>(na);
    std::modf(t[0], &dt1);
    temp = dna * t[0];
    const int l = static_cast<int>(temp - dt1);
    tc = 2.0 * (std::modf(temp, &temp1) + dt1) - 1.0;

    // Recompute polynomials when tc changed (pc[1] caches the previous tc).
    if (tc != ifte.pc[1]) {
        ifte.np = 2;
        ifte.nv = 3;
        ifte.pc[1] = tc;
        ifte.twot = tc + tc;
    }

    if (ifte.np < ncf) {
        double* pc_ptr = ifte.pc + ifte.np;
        for (int i = ncf - ifte.np; i; --i, ++pc_ptr) {
            *pc_ptr = ifte.twot * pc_ptr[-1] - pc_ptr[-2];
        }
        ifte.np = ncf;
    }

    // Position for each component.
    for (int i = 0; i < ncm; ++i) {
        const double* coeff_ptr = coef + ncf * (i + l * ncm + 1);
        const double* pc_ptr = ifte.pc + ncf;
        posvel[i] = 0.0;
        for (int j = ncf; j; --j) {
            posvel[i] += (*--pc_ptr) * (*--coeff_ptr);
        }
    }

    if (ifl <= 1) {
        return;
    }

    // Velocity (derivative polynomials) — TEMPO2 recurrence verbatim.
    vfac = (dna + dna) / t[1];
    ifte.vc[2] = ifte.twot + ifte.twot;
    if (ifte.nv < ncf) {
        double* vc_ptr = ifte.vc + ifte.nv;
        const double* pc_ptr = ifte.pc + ifte.nv - 1;
        for (int i = ncf - ifte.nv; i; --i, ++vc_ptr, ++pc_ptr) {
            *vc_ptr = ifte.twot * vc_ptr[-1] + *pc_ptr + *pc_ptr - vc_ptr[-2];
        }
        ifte.nv = ncf;
    }

    for (int i = 0; i < ncm; ++i) {
        double tval = 0.0;
        const double* coeff_ptr = coef + ncf * (i + l * ncm + 1);
        const double* vc_ptr = ifte.vc + ncf;
        for (int j = ncf; j; --j) {
            tval += (*--vc_ptr) * (*--coeff_ptr);
        }
        posvel[i + ncm] = tval * vfac;
    }
}

} // namespace

std::unique_ptr<TimeEphemeris> TimeEphemeris::open(const std::string& path)
{
    auto impl = std::make_unique<Impl>();
    impl->path = path;
    impl->f = std::fopen(path.c_str(), "r");
    if (impl->f == nullptr) {
        PHAMETRON_THROW(EphemerisError,
                        "cannot open time ephemeris file '{}' (errno {})",
                        path,
                        errno);
    }

    // Header: CHARACTER*6 TTL(14,3) + CHARACTER*6 CNAM(2) = 252+12 bytes of
    // text, then startJD/endJD/stepJD (8 each) and the constant count (4).
    char buffer[252];
    if (std::fread(buffer, 1, 252, impl->f) != 252
        || std::fread(buffer, 1, 12, impl->f) != 12) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' truncated header", path);
    }
    if (std::fread(&impl->start_jd, 8, 1, impl->f) != 1
        || std::fread(&impl->end_jd, 8, 1, impl->f) != 1
        || std::fread(&impl->step_jd, 8, 1, impl->f) != 1) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' truncated JD block", path);
    }
    int ncon = 0;
    if (std::fread(&ncon, 4, 1, impl->f) != 1) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' truncated constants", path);
    }
    impl->swap_endian = (ncon != 2);
    if (impl->swap_endian) {
        swap4(reinterpret_cast<char*>(&ncon));
        if (ncon != 2) {
            std::fclose(impl->f);
            PHAMETRON_THROW(EphemerisError,
                            "cannot understand format of time ephemeris '{}'",
                            path);
        }
        swap_doubles(&impl->start_jd, 1);
        swap_doubles(&impl->end_jd, 1);
        swap_doubles(&impl->step_jd, 1);
    }
    if (std::fread(impl->ipt, 8, 3, impl->f) != 3) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' truncated ipt", path);
    }
    if (impl->swap_endian) {
        swap_ints(&impl->ipt[0][0], 6);
    }

    impl->reclen = 4 * 2 * (impl->ipt[1][0] - 1 + 3 * impl->ipt[1][1] * impl->ipt[1][2]);
    PHAMETRON_LOG_DEBUG("clock",
                        "time ephemeris '{}': startJD={} endJD={} stepJD={} swap={} "
                        "ipt=[{},{},{}|{},{},{}] reclen={}",
                        path,
                        impl->start_jd,
                        impl->end_jd,
                        impl->step_jd,
                        impl->swap_endian,
                        impl->ipt[0][0],
                        impl->ipt[0][1],
                        impl->ipt[0][2],
                        impl->ipt[1][0],
                        impl->ipt[1][1],
                        impl->ipt[1][2],
                        impl->reclen);

    // Constants live in record 2: [ephver, L_C, ...].
    if (std::fseek(impl->f, impl->reclen, SEEK_SET) != 0) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' seek failed", path);
    }
    double double_in = 0, l_c = 0;
    if (std::fread(&double_in, 8, 1, impl->f) != 1
        || std::fread(&l_c, 8, 1, impl->f) != 1) {
        std::fclose(impl->f);
        PHAMETRON_THROW(EphemerisError, "time ephemeris '{}' truncated constants", path);
    }
    if (impl->swap_endian) {
        swap_doubles(&double_in, 1);
        swap_doubles(&l_c, 1);
    }
    (void)double_in; // ephver — IF99 assumed (the file TEMPO2 ships is te405/IF99)
    (void)l_c;

    impl->irec = -1;
    std::unique_ptr<TimeEphemeris> out(new TimeEphemeris());
    out->impl_ = impl.release();
    return out;
}

TimeEphemeris::~TimeEphemeris()
{
    if (impl_ != nullptr) {
        if (impl_->f != nullptr) {
            std::fclose(impl_->f);
        }
        delete impl_;
    }
}

namespace {

/// TEMPO2 IFTE_get_Vals date recombination: fold the two-part JD into
/// (whole, fraction) exactly as the original does; stores the record time
/// into ifte.t0.
void fold_jd_pair(TimeEphemeris::Impl& ifte, const double jd_pair[2])
{
    double whole0 = std::floor(jd_pair[0] - 0.5);
    double frac0 = jd_pair[0] - 0.5 - whole0;
    double whole1 = std::floor(jd_pair[1]);
    double frac1 = jd_pair[1] - whole1;
    whole0 += whole1 + 0.5;
    frac0 += frac1;
    whole1 = std::floor(frac0);
    frac1 = frac0 - whole1;
    whole0 += whole1;

    if (whole0 < ifte.start_jd) {
        PHAMETRON_THROW(EphemerisError,
                        "requested JD {} is less than time ephemeris start {}",
                        whole0,
                        ifte.start_jd);
    }

    // Record number and normalized time inside the interval.
    int irec = static_cast<int>(std::floor((whole0 - ifte.start_jd) / ifte.step_jd)) + 2;
    if (whole0 == ifte.end_jd) {
        --irec;
    }
    ifte.t0 =
        (whole0 - (ifte.start_jd + ifte.step_jd * (irec - 2)) + frac1) / ifte.step_jd;

    const int ncoeff = ifte.reclen / 8;
    if (irec != ifte.irec) {
        if (std::fseek(ifte.f, ifte.reclen * irec, SEEK_SET) != 0) {
            PHAMETRON_THROW(EphemerisError,
                            "time ephemeris seek to record {} failed",
                            irec);
        }
        if (std::fread(ifte.buf, 8, static_cast<std::size_t>(ncoeff), ifte.f)
            != static_cast<std::size_t>(ncoeff)) {
            PHAMETRON_THROW(EphemerisError,
                            "time ephemeris: short read of record {}",
                            irec);
        }
        if (ifte.swap_endian) {
            swap_doubles(ifte.buf, ncoeff);
        }
        ifte.irec = irec;
    }
}

/// Block-1 interpolation (DeltaT and its time derivative) — TEMPO2 kind=1:
/// ncf=ipt[0][1], ncm=1, na=ipt[0][2], ifl=2 (velocity included).
std::pair<double, double>
delta_t_with_dot_impl(TimeEphemeris::Impl& ifte, double jd_whole, double jd_fraction)
{
    const double jd_pair[2] = { jd_whole, jd_fraction };
    fold_jd_pair(ifte, jd_pair);

    const double t[2] = { ifte.t0, ifte.step_jd };
    double res[2] = { 0, 0 };
    ifte_interpolate(ifte,
                     ifte.buf + ifte.ipt[0][0] - 1,
                     t,
                     ifte.ipt[0][1],
                     1,
                     ifte.ipt[0][2],
                     2,
                     res);
    if (std::getenv("PHAMETRON_IFTE_DEBUG")) {
        std::fprintf(stderr,
                     "IFTE DEBUG: t0=%.17g pc1=%.17g res=%.17g\n",
                     ifte.t0,
                     ifte.pc[1],
                     res[0]);
    }
    return { res[0], res[1] };
}

} // namespace

double TimeEphemeris::delta_t_seconds(double jd_whole, double jd_fraction) const
{
    return delta_t_with_dot_impl(*impl_, jd_whole, jd_fraction).first;
}

double TimeEphemeris::delta_t_dot_seconds_per_day(double jd_whole,
                                                  double jd_fraction) const
{
    return delta_t_with_dot_impl(*impl_, jd_whole, jd_fraction).second;
}

TimeEphemeris::EarthVelocity TimeEphemeris::earth_velocity_dot(double jd_whole,
                                                               double jd_fraction) const
{
    Impl& ifte = *impl_;
    // TEMPO2 IFTE_get_Vals kind=2: second coefficient block, ncm=3, ifl=2 —
    // returns vE (res[0..2]) and vEDot (res[3..5]).
    const double jd_pair[2] = { jd_whole, jd_fraction };
    fold_jd_pair(ifte, jd_pair);

    const double t[2] = { ifte.t0, ifte.step_jd };
    double res[6] = { 0, 0, 0, 0, 0, 0 };
    ifte_interpolate(ifte,
                     ifte.buf + ifte.ipt[1][0] - 1,
                     t,
                     ifte.ipt[1][1],
                     3,
                     ifte.ipt[1][2],
                     2,
                     res);
    EarthVelocity out;
    for (int k = 0; k < 3; ++k) {
        out.v[k] = res[k];
        out.v_dot[k] = res[k + 3];
    }
    return out;
}


// ---------------------------------------------------------------------------
// FB90 time ephemeris (the reference's FB_deltaT, tt2tdb.C:217-305).
// File TDB.1950.2050: big-endian header (ttbd1, tdbd2, tdbdt, tdbncf and
// five doubles), then records of tdbncf doubles (Chebyshev coefficients).
// ---------------------------------------------------------------------------

struct FbTimeEphemeris::Impl {
    std::FILE* f = nullptr;
    double tdbd1 = 0;
    double tdbd2 = 0;
    int tdbdt = 0;
    int tdbncf = 0;
    int last_nr = -1;
    double buf[64] = { 0 };
};

namespace {

double read_be_double(std::FILE* f)
{
    unsigned char bytes[8] = { 0 };
    if (std::fread(bytes, 1, 8, f) != 8) {
        return 0.0;
    }
    unsigned long long raw = 0;
    for (int i = 0; i < 8; ++i) {
        raw = (raw << 8) | bytes[i];
    }
    double value = 0;
    std::memcpy(&value, &raw, sizeof(double));
    return value;
}

int read_be_int(std::FILE* f)
{
    unsigned char bytes[4] = { 0 };
    if (std::fread(bytes, 1, 4, f) != 4) {
        return 0;
    }
    unsigned int raw = (static_cast<unsigned int>(bytes[0]) << 24)
                       | (static_cast<unsigned int>(bytes[1]) << 16)
                       | (static_cast<unsigned int>(bytes[2]) << 8)
                       | static_cast<unsigned int>(bytes[3]);
    return static_cast<int>(raw);
}

} // namespace

std::unique_ptr<FbTimeEphemeris> FbTimeEphemeris::open(const std::string& path)
{
    std::FILE* f = std::fopen(path.c_str(), "rb");
    if (f == nullptr) {
        PHAMETRON_THROW(EphemerisError, "cannot open FB90 time ephemeris '{}'", path);
    }
    std::unique_ptr<FbTimeEphemeris> result(new FbTimeEphemeris());
    result->impl_ = new Impl();
    result->impl_->f = f;
    result->impl_->tdbd1 = read_be_double(f);
    result->impl_->tdbd2 = read_be_double(f);
    result->impl_->tdbdt = read_be_int(f);
    result->impl_->tdbncf = read_be_int(f);
    for (int i = 0; i < 5; ++i) {
        (void)read_be_double(f); // header padding (as the reference reads)
    }
    return result;
}

FbTimeEphemeris::~FbTimeEphemeris()
{
    if (impl_ != nullptr) {
        if (impl_->f != nullptr) {
            std::fclose(impl_->f);
        }
        delete impl_;
    }
    impl_ = nullptr;
}

double FbTimeEphemeris::delta_t_seconds(long_double mjd_tt) const
{
    Impl& impl = *impl_;
    // tdt = mjd_tt + 2400000.5 (long double); the reference then splits it
    // into jda/jdb double halves around the half-day boundary.
    const long_double tdt = mjd_tt + 2400000.5L;
    double jda = 0;
    double jdb = 0;
    if (static_cast<double>(tdt) - static_cast<int>(tdt) >= 0.5) {
        jda = static_cast<int>(tdt) + 0.5;
        jdb = static_cast<double>(tdt) - static_cast<int>(tdt) - 0.5;
    } else {
        jda = static_cast<int>(tdt) - 0.5;
        jdb = static_cast<double>(tdt) - static_cast<int>(tdt) + 0.5;
    }
    const int nr = static_cast<int>((jda - impl.tdbd1) / impl.tdbdt) + 2;
    if (nr < 1 || static_cast<double>(tdt) > impl.tdbd2) {
        PHAMETRON_THROW(EphemerisError,
                        "Date {} out of range of TDB-TDT table",
                        static_cast<double>(tdt));
    }
    if (nr != impl.last_nr) {
        impl.last_nr = nr;
        // The reference's skip loop runs (nr-1) times from the start of
        // record 1, leaving the last-read record (nr-1) in buf — the
        // record whose start time is (nr-2)*tdbdt + tdbd1.
        const long offset = 64L + static_cast<long>(nr - 2) * impl.tdbncf * 8L;
        std::fseek(impl.f, offset, SEEK_SET);
        for (int k = 0; k < impl.tdbncf; ++k) {
            impl.buf[k] = read_be_double(impl.f);
        }
    }

    const double t0 = ((jda - ((nr - 2) * impl.tdbdt + impl.tdbd1)) + jdb) / impl.tdbdt;
    // Interpolation: np = 2, twot = 0.
    double pc[64] = { 0 };
    pc[0] = 1.0;
    pc[1] = 0.0;
    const int dt1 = static_cast<int>(t0);
    const double temp = 1.0 * t0;
    const double frac = temp - static_cast<int>(temp / 1.0) * 1.0;
    const double tc = 2.0 * (frac + dt1) - 1.0;
    int np = 2;
    double twot = 0.0;
    if (tc != pc[1]) {
        np = 2;
        pc[1] = tc;
        twot = tc + tc;
    }
    if (np < impl.tdbncf) {
        for (int k = np + 1; k <= impl.tdbncf; ++k) {
            pc[k - 1] = twot * pc[k - 2] - pc[k - 3];
        }
    }
    double ctatv = 0.0;
    for (int j = impl.tdbncf; j >= 1; --j) {
        ctatv = ctatv + pc[j - 1] * impl.buf[j - 1];
    }
    return ctatv;
}

} // namespace phametron
