// Design matrix assembly — port of TEMPO2's t2Fit_getFitData +
// t2Fit_buildDesignMatrix + the per-parameter column builders.
//
// Column conventions (all verified against the TEMPO2 originals; the
// scalings are observable behaviour — see fitter.hpp):
//
//   x        = bbat - PEPOCH (days)
//   zero     : 1.0
//   F0       : x*86400/F0                       (t2FitFunc_stdFreq k=0)
//   F1       : x^2/2                            (k=1)
//   F2       : x^3/6/1e9                        (k=2)
//   F3..F9   : x^(k+1)/((k+1)!*1e18)            (k=3..9)
//   F10+     : x^(k+1)/((k+1)!/11!/... *1e23)   (k>=10; the original
//              accumulates the 11,12,13... divisors one per order)
//   RAJ/DECJ : t2FitFunc_stdPosition (seconds per radian)
//   PMRA/PMDEC : position derivative * (bbat - POSEPOCH) in days
//   PX       : 0.5*pxconv*(rr - rcos1^2)/AULTSC
//   DM       : 1/(DM_CONST*(freqSSB/1e6)^2) with freqSSB in MHz for
//              chain-site TOAs (TEMPO2's unit inconsistency preserved)
//   binary   : per-model param>=0 branch via
//              BinaryModel::delay_derivative_seconds

#include "phametron/core/units.hpp"
#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/model/glitch.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/timing_model.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace phametron {

double fit_column_std_freq(const TimingModel& model, double x_days, int k)
{
    // t2FitFunc_stdFreq verbatim (the brake-index branch is dead in TEMPO2:
    // bindex = 0).
    const long_double f0 = model.numeric_or("F0", 0.0L);
    switch (k) {
    case 0:
        return static_cast<double>(x_days * 24.0L * 3600.0L / f0);
    case 1:
        return 0.5 * x_days * x_days;
    case 2:
        return 1.0 / 6.0 * x_days * x_days * x_days / 1.0e9;
    case 3:
        return 1.0 / 24.0 * x_days / 1.0e18 * x_days * x_days * x_days;
    case 4:
        return 1.0 / 120.0 * std::pow(x_days, 5.0) / 1.0e18;
    case 5:
        return 1.0 / 720.0 * std::pow(x_days, 6.0) / 1.0e18;
    case 6:
        return 1.0 / 5040.0 * std::pow(x_days, 7.0) / 1.0e18;
    case 7:
        return 1.0 / 40320.0 * std::pow(x_days, 8.0) / 1.0e18;
    case 8:
        return 1.0 / 362880.0 * std::pow(x_days, 9.0) / 1.0e18;
    case 9:
        return 1.0 / 3628800.0 * std::pow(x_days, 10.0) / 1.0e18;
    case 10:
        return 1.0 / 3628800.0 / 11.0 * std::pow(x_days, 11.0) / 1.0e23;
    case 11:
        return 1.0 / 3628800.0 / 11.0 / 12.0 * std::pow(x_days, 12.0) / 1.0e23;
    case 12:
        return 1.0 / 3628800.0 / 11.0 / 12.0 / 13.0 * std::pow(x_days, 13.0) / 1.0e23;
    default: {
        // The original's best effort at bigger powers.
        long_double value = 1.0 / 3628800.0L / 11.0L / 12.0L / 13.0L / 14.0L;
        value *= std::pow(x_days / static_cast<long double>(k),
                          static_cast<long double>(k + 1))
                 / 1.0e23L;
        return static_cast<double>(value);
    }
    }
}

double fit_column_std_position(const TimingModel& model,
                               const ToaCache& cache,
                               const std::string& canonical_name)
{
    // t2FitFunc_stdPosition verbatim: Earth-direction geometry from
    // earth_ssb, pulsar direction from RAJ/DECJ, per-TOA from the cache.
    double rce[3] = { cache.earth_ssb[0], cache.earth_ssb[1], cache.earth_ssb[2] };
    const double re = std::sqrt(rce[0] * rce[0] + rce[1] * rce[1] + rce[2] * rce[2]);

    // TEMPO2: axy = rce[2]/AULTSC; s = axy/(re/AULTSC); deltae = atan2(s,
    // sqrt(1-s^2)) — the comment asks "why AULT and not AULTSC?" but both
    // cancel in the ratio.
    constexpr double kAuLightSeconds = 499.00478364;
    const double axy = rce[2] / kAuLightSeconds;
    const double s_ratio = axy / (re / kAuLightSeconds);
    const double deltae = std::atan2(s_ratio, std::sqrt(1.0 - s_ratio * s_ratio));
    const double alphae = std::atan2(rce[1], rce[0]);

    const double psrra = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double psrdec = static_cast<double>(model.numeric_or("DECJ", 0.0L));

    const double raj_term =
        re * std::cos(deltae) * std::cos(psrdec) * std::sin(psrra - alphae);
    const double decj_term =
        re
        * (std::cos(deltae) * std::sin(psrdec) * std::cos(psrra - alphae)
           - std::sin(deltae) * std::cos(psrdec));

    // t0 = bbat - POSEPOCH in days (x + PEPOCH - POSEPOCH, with x = bbat -
    // PEPOCH).
    const long_double posepoch = model.position_reference_epoch().days;
    const long_double t0_ld = cache.barycentric_arrival_time.days - posepoch;
    const double t0 = static_cast<double>(t0_ld);

    if (canonical_name == "RAJ")
        return raj_term;
    if (canonical_name == "DECJ")
        return decj_term;
    if (canonical_name == "PMRA")
        return raj_term * t0;
    if (canonical_name == "PMDEC")
        return decj_term * t0;
    if (canonical_name == "PMRA2")
        return raj_term * t0 * t0 / 2.0;
    if (canonical_name == "PMDEC2")
        return decj_term * t0 * t0 / 2.0;
    if (canonical_name == "PX") {
        // t2FitFunc_stdPosition's PX branch (the DSHK-link extension —
        // PX linked from DSHK — is not ported; parameter links arrive with
        // the constraints work).
        constexpr double pxconv = 1.74532925199432958E-2 / 3600.0e3;
        // rca = earth_ssb + observatory_earth; observatory_earth is zero for
        // '@'/'coe' (real-site values join in M2b).
        const double rca[3] = { cache.earth_ssb[0],
                                cache.earth_ssb[1],
                                cache.earth_ssb[2] };
        const double rr = rca[0] * rca[0] + rca[1] * rca[1] + rca[2] * rca[2];
        const double rcos1 = cache.psr_position[0] * rca[0]
                             + cache.psr_position[1] * rca[1]
                             + cache.psr_position[2] * rca[2];
        return 0.5 * pxconv * (rr - rcos1 * rcos1) / 499.00478364;
    }
    if (canonical_name == "DSHK") {
        // t2fit_position.C param_dshk: t0 = (bbat - POSEPOCH)*86400 s;
        // dResidual/dDSHK = t0^2/2/c * (PMRA^2+PMDEC^2)*mas_yr2rad_s^2 * kpc2m.
        constexpr long_double kKpcToMetres = 3.08568025e19L;
        constexpr long_double kMasPerYearToRadPerSec = 1.536281850e-16L;
        const long_double t0_seconds = t0_ld * 86400.0L;
        const long_double pmra = model.numeric_or("PMRA", 0.0L);
        const long_double pmdec = model.numeric_or("PMDEC", 0.0L);
        return static_cast<double>(
            t0_seconds * t0_seconds / 2.0L / kSpeedOfLight
            * (pmra * pmra * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec
               + pmdec * pmdec * kMasPerYearToRadPerSec * kMasPerYearToRadPerSec)
            * kKpcToMetres);
    }
    return 0.0;
}

// The DM column builder needs the same SolarWindInput geometry as the
// delay path; it is implemented in the pipeline translation unit where
// those helpers live.
double fit_column_std_dm(const ToaCache& cache)
{
    // t2FitFunc_stdDm k=0: 1/(DM_CONST * (freqSSB/1e6)^2) with the LEGACY
    // DM_CONST = 2.41e-4 (tempo2.h:116) — not DM_CONST_SI, which belongs to
    // the solar-wind path. freq==0 means infinite frequency: no column.
    constexpr double kDmConstLegacy = 2.41e-4;
    if (cache.freq_ssb_hz == 0.0) {
        return 0.0;
    }
    const double freq_mhz = cache.freq_ssb_hz / 1.0e6;
    return 1.0 / (kDmConstLegacy * freq_mhz * freq_mhz);
}

/// t2fit.C 899-902: an unset START/FINISH bound becomes the data-span
/// value, stored as a set parameter (fit flag cleared) so -outpar and the
/// glitch gate see the effective range.
ParameterValue*
write_back_bound(TimingModel& model, const char* name, long_double effective)
{
    ParameterValue* slot = model.find_parameter(name);
    if (slot != nullptr) {
        slot->value = effective;
        slot->is_set = true;
        return slot;
    }
    ParameterValue fresh;
    fresh.name = name;
    fresh.value = effective;
    fresh.is_set = true; // paramSet = 1
    fresh.fit_flag = 0;
    model.set_parameter(std::move(fresh));
    return model.find_parameter(name);
}

// ---------------------------------------------------------------------------
// Column dispatch — t2fit.C fillFitInfo's param->derivative switch, shaped
// as a name -> family -> per-row value function table.
// ---------------------------------------------------------------------------

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c));
    });
}

ColumnFamily fit_column_family(const std::string& name)
{
    if (name == "START" || name == "FINISH" || name == "ELONG" || name == "ELAT"
        || name == "PMELONG" || name == "PMELAT") {
        // Range markers / read-time-converted values: no columns (START/
        // FINISH are "not actually fitted for", t2fit.C; ELONG family is
        // converted to RAJ/DECJ at read time).
        return ColumnFamily::Marker;
    }
    if (name.rfind("JUMP", 0) == 0 && all_digits(name.substr(4))) {
        return ColumnFamily::Jump;
    }
    if (name.rfind("DMX_", 0) == 0 && name.size() == 8 && all_digits(name.substr(4))) {
        return ColumnFamily::Dmx;
    }
    if (parse_glitch_parameter(name).kind != GlitchParamKind::None) {
        return ColumnFamily::Glitch;
    }
    return ColumnFamily::Std; // F*/positions/DM + binary params (value-side
                              // throws when neither applies)
}

double fit_column_value(ColumnFamily family, const ColumnContext& ctx)
{
    switch (family) {
    case ColumnFamily::Jump: {
        // t2FitFunc_jump: -jumpScale when the TOA matches this jump.
        const int index = std::stoi(ctx.param_name.substr(4)); // 1-based
        for (const auto& [jump_index, scale] : ctx.cache.jump_matches) {
            if (jump_index + 1 == index) {
                return -scale;
            }
        }
        return 0.0;
    }
    case ColumnFamily::Dmx: {
        // t2FitFunc_dmx: 1/(DM_CONST*(freqSSB/1e6)^2) inside
        // [DMXR1_k, DMXR2_k); LEGACY DM_CONST = 2.41e-4.
        const std::string suffix = ctx.param_name.substr(4);
        const ParameterValue* r1 = ctx.model.find_parameter("DMXR1_" + suffix);
        const ParameterValue* r2 = ctx.model.find_parameter("DMXR2_" + suffix);
        if (r1 == nullptr || !r1->is_set || r2 == nullptr || !r2->is_set) {
            return 0.0;
        }
        const double sat = static_cast<double>(ctx.toa.site_arrival_time.days);
        if (sat > r1->value && sat < r2->value) {
            const double freq_mhz = ctx.cache.freq_ssb_hz / 1.0e6;
            return 1.0 / (2.41e-4 * freq_mhz * freq_mhz);
        }
        return 0.0;
    }
    case ColumnFamily::Glitch:
        return glitch_column_value(ctx.model, ctx.cache, ctx.param_name);
    case ColumnFamily::Std: {
        const std::string& name = ctx.param_name;
        if (name == "ZERO") {
            return 1.0;
        }
        if (name.rfind("F", 0) == 0 && name.size() > 1 && all_digits(name.substr(1))) {
            return fit_column_std_freq(ctx.model, ctx.x_days, std::stoi(name.substr(1)));
        }
        if (name == "RAJ" || name == "DECJ" || name == "PMRA" || name == "PMDEC"
            || name == "PMRA2" || name == "PMDEC2" || name == "PX" || name == "DSHK") {
            return fit_column_std_position(ctx.model, ctx.cache, name);
        }
        if (name == "DM") {
            return fit_column_std_dm(ctx.cache);
        }
        // Binary parameters dispatch to the model's derivative branch
        // (t2FitFunc_binaryModels).
        if (ctx.model.binary_model() != nullptr) {
            TimingContext probe_ctx{ ctx.model,
                                     ctx.toa,
                                     const_cast<ToaCache&>(ctx.cache),
                                     ctx.observation_index };
            return static_cast<double>(
                ctx.model.binary_model()->delay_derivative_seconds(probe_ctx, name));
        }
        PHAMETRON_THROW(ParFileError,
                        "no derivative support for fitted parameter '{}'",
                        name);
    }
    case ColumnFamily::Marker:
        break;
    }
    return 0.0;
}

DesignMatrix build_design_matrix(TimingModel& model,
                                 const std::vector<ToaInput>& toas,
                                 const std::vector<ToaCache>& caches)
{
    DesignMatrix design;
    // Per-TOA jump matching precedes everything (columns depend on it).
    match_jumps(model, toas, const_cast<std::vector<ToaCache>&>(caches));
    const std::size_t ndata = toas.size();
    design.residuals.reserve(ndata);
    design.errors.reserve(ndata);
    design.observation_indices.reserve(ndata);

    // t2Fit_getFitData, pass 1 — the only TOA loop: select rows (deleted,
    // START/FINISH bounds), collect y/e and remember the effective range.
    // TEMPO2's default fitMode == 0 is an UNWEIGHTED fit: t2fit.C sets
    // psr_e[i] = 1.0 ("if we are doing an unweighted fit then we should set
    // the errors to 1.0 to give uniform weighting") — the error bars do NOT
    // weight the solve (verified against tempo2: changing every toaErr leaves
    // the post-fit parameters bit-identical). fitMode == 1 weights by the
    // TOA uncertainty in seconds (psr_e[i] = obsn.toaErr*1e-6, us -> s).
    //
    // START/FINISH (raw fit flag 1 = SAT bound, 2 = BAT bound) restrict the
    // fit to [bound - 1e-11, bound + 1e-11] days per side; unset bounds
    // default to the data span (t2fit.C lines 867-902 verbatim).
    const ParameterValue* start_param = model.find_parameter("START");
    const ParameterValue* finish_param = model.find_parameter("FINISH");
    constexpr long_double kStartFinishDelta = 1.0e-11L;
    const bool start_sat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 1;
    const bool start_bat_set =
        start_param != nullptr && start_param->is_set && start_param->fit_flag == 2;
    const bool finish_sat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 1;
    const bool finish_bat_set =
        finish_param != nullptr && finish_param->is_set && finish_param->fit_flag == 2;
    const long_double start_given =
        (start_sat_set || start_bat_set) ? start_param->value : 0.0L;
    const long_double finish_given =
        (finish_sat_set || finish_bat_set) ? finish_param->value : 0.0L;

    const bool weighted = model.config().weighted_fit;
    long_double effective_start = 1.0e10L; // t2fit.C's "Y27000000 bug" values
    long_double effective_finish = 0.0L;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const long_double sat = toas[i].site_arrival_time.days;
        const long_double bat = caches[i].barycentric_arrival_time.days;
        if (start_sat_set && sat < start_given - kStartFinishDelta) {
            continue;
        }
        if (finish_sat_set && sat > finish_given + kStartFinishDelta) {
            continue;
        }
        if (start_bat_set && bat < start_given - kStartFinishDelta) {
            continue;
        }
        if (finish_bat_set && bat > finish_given + kStartFinishDelta) {
            continue;
        }
        if (!start_sat_set && !start_bat_set && sat < effective_start) {
            effective_start = sat;
        }
        if (!finish_sat_set && !finish_bat_set && sat > effective_finish) {
            effective_finish = sat;
        }
        design.residuals.push_back(static_cast<double>(caches[i].residual.value));
        design.errors.push_back(weighted ? toas[i].toa_uncertainty_us * 1.0e-6 : 1.0);
        design.observation_indices.push_back(i);
    }
    const std::size_t nfit = design.residuals.size();
    if (nfit == 0) {
        PHAMETRON_THROW(InvalidState, "no fit data (every TOA is deleted)");
    }

    // Write the effective range back (t2fit.C 899-902, unconditional):
    // -outpar shows START/FINISH, and the all-zero glitch-column refusal
    // below is the gate that reads it.
    if (!(start_sat_set || start_bat_set)) {
        write_back_bound(model, "START", effective_start);
    }
    if (!(finish_sat_set || finish_bat_set)) {
        write_back_bound(model, "FINISH", effective_finish);
    }

    // Column 0: the DC offset (t2FitFunc_zero).
    FitColumn zero_column;
    zero_column.parameter_name = "ZERO";
    zero_column.values.assign(nfit, 1.0);
    design.columns.push_back(std::move(zero_column));

    // Column families, pass 2 + 3 — collect the fitted parameters (map
    // order), sort into the historical family order (JUMP, DMX, glitch,
    // then the std/binary parameters; JUMPs keep their par-file order via
    // the jump index), and fill one column per parameter row-wise. Every
    // parameter maps to a family (t2fit.C fillFitInfo's dispatch) and every
    // family is a per-row value function of the cell context.
    const long_double pepoch = model.spin_reference_epoch().days;
    // psr_x of t2Fit_getFitData: (double)(bbat - PEPOCH) in days, one per
    // fit row — the lag axis the -dcf covariance function interpolates on.
    design.x_days.reserve(nfit);
    for (const std::size_t i : design.observation_indices) {
        design.x_days.push_back(
            static_cast<double>(caches[i].barycentric_arrival_time.days - pepoch));
    }
    struct PendingColumn {
        std::string name;
        ColumnFamily family;
        std::size_t jump_index = 0;
    };
    std::vector<PendingColumn> pending;
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_fitted) {
            continue;
        }
        const ColumnFamily family = fit_column_family(name);
        if (family == ColumnFamily::Marker) {
            continue;
        }
        PendingColumn entry{ name,
                             family,
                             family == ColumnFamily::Jump
                                 ? static_cast<std::size_t>(std::stoul(name.substr(4)))
                                       - 1
                                 : 0 };
        pending.push_back(std::move(entry));
    }
    auto family_rank = [](ColumnFamily family) {
        switch (family) {
        case ColumnFamily::Jump:
            return 0;
        case ColumnFamily::Dmx:
            return 1;
        case ColumnFamily::Glitch:
            return 2;
        case ColumnFamily::Std:
            return 3;
        case ColumnFamily::Marker:
            return 4;
        }
        return 4;
    };
    std::sort(pending.begin(),
              pending.end(),
              [&](const PendingColumn& a, const PendingColumn& b) {
                  const int ra = family_rank(a.family);
                  const int rb = family_rank(b.family);
                  if (ra != rb) {
                      return ra < rb;
                  }
                  if (a.family == ColumnFamily::Jump && b.family == ColumnFamily::Jump) {
                      return a.jump_index < b.jump_index; // par-file order
                  }
                  return a.name < b.name;
              });
    for (const PendingColumn& entry : pending) {
        const std::string& name = entry.name;
        const ColumnFamily family = entry.family;
        // SATJUMP entries carry no column (t2fit.C: only goodjump non-sat
        // jumps are fitted).
        if (family == ColumnFamily::Jump && entry.jump_index < model.jumps().size()
            && model.jumps()[entry.jump_index].is_sat_jump) {
            continue;
        }

        FitColumn column;
        column.parameter_name = name;
        column.values.resize(nfit);
        bool nonzero = false;
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            const ColumnContext ctx{
                model,
                toas[obs],
                caches[obs],
                name,
                obs,
                static_cast<double>(caches[obs].barycentric_arrival_time.days - pepoch)
            };
            column.values[row] = fit_column_value(family, ctx);
            nonzero = nonzero || column.values[row] != 0.0;
        }

        // Range-gated families refuse all-zero columns: bad JUMP (warn),
        // empty DMX (silent), glitch outside START/FINISH (warn) — the same
        // refusals t2fit.C makes when the anchor/range excludes every point.
        if (!nonzero && family != ColumnFamily::Std) {
            if (family == ColumnFamily::Jump) {
                const std::string condition =
                    entry.jump_index < model.jumps().size()
                        ? model.jumps()[entry.jump_index].condition_text
                        : name;
                PHAMETRON_LOG_WARN("fit",
                                   "refusing to fit for bad JUMP '{}' — "
                                   "no data points in range",
                                   condition);
                continue;
            }
            if (family == ColumnFamily::Glitch) {
                const int n = parse_glitch_parameter(name).index;
                const ParameterValue* glep = model.find_parameter(
                    glitch_parameter_name(GlitchParamKind::Epoch, n));
                PHAMETRON_LOG_WARN("fit",
                                   "refusing to fit for glitch {} which is "
                                   "outside of start/finish range ({:.2f})",
                                   n,
                                   glep != nullptr ? static_cast<double>(glep->value)
                                                   : 0.0);
                continue;
            }
            continue; // DMX: empty range skips silently (as before)
        }
        design.columns.push_back(std::move(column));
    }
    return design;
}

void write_design_matrix(const DesignMatrix& design, const std::string& path)
{
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (out == nullptr) {
        PHAMETRON_THROW(IoError, "cannot open design dump '{}'", path);
    }
    for (std::size_t i = 0; i < design.residuals.size(); ++i) {
        for (std::size_t j = 0; j < design.columns.size(); ++j) {
            std::fprintf(out,
                         "%zu %zu %lg %lg\n",
                         i,
                         j,
                         design.columns[j].values[i],
                         design.columns[j].values[i] / design.errors[i]);
        }
        std::fprintf(out, "\n");
    }
    std::fclose(out);
}

bool has_fitted_parameters(const TimingModel& model)
{
    for (const auto& [name, parameter] : model.parameters()) {
        if (parameter.is_fitted) {
            return true;
        }
    }
    return false;
}

} // namespace phametron
