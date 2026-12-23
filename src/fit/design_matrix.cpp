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

#include "phametron/fit/fitter.hpp"
#include "phametron/fit/fit_columns.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/spindown.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>

namespace phametron {

double fit_column_std_freq(const TimingModel& model, double x_days, int k) {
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
            return 1.0 / 3628800.0 / 11.0 / 12.0 / 13.0 *
                   std::pow(x_days, 13.0) / 1.0e23;
        default: {
            // The original's best effort at bigger powers.
            long_double value = 1.0 / 3628800.0L / 11.0L / 12.0L / 13.0L / 14.0L;
            value *= std::pow(x_days / static_cast<long double>(k),
                              static_cast<long double>(k + 1)) / 1.0e23L;
            return static_cast<double>(value);
        }
    }
}

double fit_column_std_position(const TimingModel& model,
                               const ToaCache& cache,
                               const std::string& canonical_name,
                               double x_days) {
    // t2FitFunc_stdPosition verbatim: Earth-direction geometry from
    // earth_ssb, pulsar direction from RAJ/DECJ, per-TOA from the cache.
    double rce[3] = {cache.earth_ssb[0], cache.earth_ssb[1], cache.earth_ssb[2]};
    const double re = std::sqrt(rce[0] * rce[0] + rce[1] * rce[1] + rce[2] * rce[2]);

    // TEMPO2: axy = rce[2]/AULTSC; s = axy/(re/AULTSC); deltae = atan2(s,
    // sqrt(1-s^2)) — the comment asks "why AULT and not AULTSC?" but both
    // cancel in the ratio.
    constexpr double kAuLightSeconds = 499.00478364;
    const double axy = rce[2] / kAuLightSeconds;
    const double s_ratio = axy / (re / kAuLightSeconds);
    const double deltae = std::atan2(s_ratio, std::sqrt(1.0 - s_ratio * s_ratio));
    const double alphae = std::atan2(rce[1], rce[0]);

    const double psrra  = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double psrdec = static_cast<double>(model.numeric_or("DECJ", 0.0L));

    const double raj_term = re * std::cos(deltae) * std::cos(psrdec) *
                            std::sin(psrra - alphae);
    const double decj_term = re * (std::cos(deltae) * std::sin(psrdec) *
                                   std::cos(psrra - alphae) -
                                   std::sin(deltae) * std::cos(psrdec));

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
        // t2FitFunc_stdPosition's PX branch (the DSHK-link extension is not
        // ported — DSHK arrives with its own parameter work).
        constexpr double pxconv = 1.74532925199432958E-2 / 3600.0e3;
        // rca = earth_ssb + observatory_earth; observatory_earth is zero for
        // '@'/'coe' (real-site values join in M2b).
        const double rca[3] = {cache.earth_ssb[0], cache.earth_ssb[1],
                               cache.earth_ssb[2]};
        const double rr = rca[0] * rca[0] + rca[1] * rca[1] + rca[2] * rca[2];
        const double rcos1 = cache.psr_position[0] * rca[0] +
                             cache.psr_position[1] * rca[1] +
                             cache.psr_position[2] * rca[2];
        return 0.5 * pxconv * (rr - rcos1 * rcos1) / 499.00478364;
    }
    return 0.0;
}

// The DM column builder needs the same SolarWindInput geometry as the
// delay path; it is implemented in the pipeline translation unit where
// those helpers live.
double fit_column_std_dm(const ToaCache& cache) {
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

void match_jumps(const TimingModel&            model,
                 const std::vector<ToaInput>&  toas,
                 std::vector<ToaCache>&        caches) {
    // TEMPO2 preProcessSimple.C "CHECK JUMPS": every TOA x every JUMP;
    // matches append (index, scale) pairs. Scale is 1.0 except when the
    // condition is a -flag whose value carries the per-TOA scale.
    for (std::size_t i = 0; i < toas.size(); ++i) {
        const ToaInput& input = toas[i];
        ToaCache& cache = caches[i];
        const double sat = static_cast<double>(input.site_arrival_time.days);
        for (std::size_t j = 0; j < model.jumps().size(); ++j) {
            const JumpSpec& jump = model.jumps()[j];
            bool matched = false;
            double scale = 1.0;
            switch (jump.kind) {
                case JumpConditionKind::MjdRange:
                    matched = sat >= jump.bound1 && sat < jump.bound2;
                    break;
                case JumpConditionKind::FreqRange:
                    matched = input.observing_frequency_mhz >= jump.bound1 &&
                              input.observing_frequency_mhz < jump.bound2;
                    break;
                case JumpConditionKind::NameMatch:
                    matched = input.source_archive.find(jump.match_name) !=
                              std::string::npos;
                    break;
                case JumpConditionKind::TelMatch:
                    matched = normalize_param_name(input.observatory_id) ==
                              normalize_param_name(jump.match_name);
                    break;
                case JumpConditionKind::FlagMatch:
                case JumpConditionKind::Scaled:
                    for (const ToaFlag& flag : input.flags) {
                        if (("-" + flag.name) == jump.match_name &&
                            flag.value == jump.match_value) {
                            matched = true;
                            // TEMPO2: the -flag value carries the per-TOA scale.
                            try {
                                scale = std::stod(flag.value);
                            } catch (const std::invalid_argument&) {
                                scale = 1.0;
                            }
                            break;
                        }
                    }
                    break;
            }
            if (matched) {
                if (jump.is_sat_jump) {
                    cache.sat_jump_matches.emplace_back(static_cast<int>(j), scale);
                } else {
                    cache.jump_matches.emplace_back(static_cast<int>(j), scale);
                }
            }
        }
    }
}

DesignMatrix build_design_matrix(const TimingModel&          model,
                                 const std::vector<ToaInput>& toas,
                                 const std::vector<ToaCache>& caches) {
    DesignMatrix design;
    const std::size_t ndata = toas.size();
    // Per-TOA jump matching precedes everything (columns depend on it).
    match_jumps(model, toas, const_cast<std::vector<ToaCache>&>(caches));
    design.residuals.reserve(ndata);
    design.errors.reserve(ndata);
    design.observation_indices.reserve(ndata);

    // t2Fit_getFitData: fit the non-deleted TOAs; y = prefit residual (s).
    // TEMPO2's default fitMode == 0 is an UNWEIGHTED fit: t2fit.C sets
    // psr_e[i] = 1.0 ("if we are doing an unweighted fit then we should set
    // the errors to 1.0 to give uniform weighting") — the error bars do NOT
    // weight the solve (verified against tempo2: changing every toaErr leaves
    // the post-fit parameters bit-identical). fitMode == 1 (weighted) joins
    // with the noise-model work in M4b.
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        design.residuals.push_back(static_cast<double>(caches[i].residual.value));
        design.errors.push_back(1.0);
        design.observation_indices.push_back(i);
    }
    const std::size_t nfit = design.residuals.size();
    if (nfit == 0) {
        PHAMETRON_THROW(InvalidState, "no fit data (every TOA is deleted)");
    }

    // Column 0: the DC offset (t2FitFunc_zero).
    FitColumn zero_column;
    zero_column.parameter_name = "ZERO";
    zero_column.values.assign(nfit, 1.0);
    design.columns.push_back(std::move(zero_column));

    // JUMP columns (t2FitFunc_jump): -jumpScale when the TOA belongs to the
    // jump; the SATJUMP variant scales by freq*1e6/freqSSB. Only fitted
    // jumps that match at least one fitted TOA get a column (TEMPO2's
    // goodjump check).
    for (std::size_t j = 0; j < model.jumps().size(); ++j) {
        const JumpSpec& jump = model.jumps()[j];
        if (!jump.fitted || jump.is_sat_jump) {
            continue;
        }
        bool goodjump = false;
        std::vector<double> values(nfit, 0.0);
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            for (const auto& [jump_index, scale] : caches[obs].jump_matches) {
                if (static_cast<std::size_t>(jump_index) == j) {
                    values[row] = -scale;
                    goodjump = true;
                    break;
                }
            }
        }
        if (!goodjump) {
            PHAMETRON_LOG_WARN("fit", "refusing to fit for bad JUMP '{}' — "
                               "no data points in range", jump.condition_text);
            continue;
        }
        FitColumn column;
        column.parameter_name = "JUMP" + std::to_string(j + 1);
        column.values = std::move(values);
        design.columns.push_back(std::move(column));
    }

    // DMX columns (t2FitFunc_dmx): 1/(DM_CONST*(freqSSB/1e6)^2) when the SAT
    // lies inside [DMXR1_k, DMXR2_k); 0 otherwise.
    for (int k = 1; k <= 400; ++k) {
        char suffix[8];
        std::snprintf(suffix, sizeof(suffix), "%04d", k);
        const ParameterValue* dmx = model.find_parameter(std::string("DMX_") + suffix);
        const ParameterValue* r1 = model.find_parameter(std::string("DMXR1_") + suffix);
        const ParameterValue* r2 = model.find_parameter(std::string("DMXR2_") + suffix);
        if (dmx == nullptr || !dmx->is_set || !dmx->is_fitted ||
            r1 == nullptr || !r1->is_set || r2 == nullptr || !r2->is_set) {
            continue;
        }
        bool goodcolumn = false;
        FitColumn column;
        column.parameter_name = "DMX_" + std::string(suffix);
        column.values.resize(nfit);
        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            const double sat = static_cast<double>(toas[obs].site_arrival_time.days);
            const double freq_mhz = caches[obs].freq_ssb_hz / 1.0e6;
            if (sat > r1->value && sat < r2->value) {
                // t2FitFunc_dmx: DM_CONST (2.41e-4, the legacy constant) with
                // freqSSB in MHz — NOT DM_CONST_SI (that one lives in the
                // dm_delays solar-wind path).
                constexpr double kDmConstLegacy = 2.41e-4;
                column.values[row] = 1.0 / (kDmConstLegacy * freq_mhz * freq_mhz);
                goodcolumn = true;
            } else {
                column.values[row] = 0.0;
            }
        }
        if (!goodcolumn) {
            continue;
        }
        design.columns.push_back(std::move(column));
    }

    // Fitted parameters in registration order (TEMPO2's fillFitInfo walks
    // the parameter enum; the registry order is our equivalent).
    const long_double pepoch = model.spin_reference_epoch().days;
    for (const auto& [name, parameter] : model.parameters()) {
        if (!parameter.is_fitted) {
            continue;
        }
        // JUMP<k> and DMX_XXXX columns were appended explicitly above (they
        // carry per-TOA match/range logic the generic dispatch can't express).
        if (name.rfind("JUMP", 0) == 0 || name.rfind("DMX_", 0) == 0) {
            continue;
        }
        FitColumn column;
        column.parameter_name = name;
        column.values.resize(nfit);

        for (std::size_t row = 0; row < nfit; ++row) {
            const std::size_t obs = design.observation_indices[row];
            const ToaCache& cache = caches[obs];
            const double x_days = static_cast<double>(
                cache.barycentric_arrival_time.days - pepoch);

            if (name.rfind("F", 0) == 0 && name.size() > 1 &&
                std::all_of(name.begin() + 1, name.end(),
                            [](char c) { return std::isdigit(static_cast<unsigned char>(c)); })) {
                const int k = std::stoi(name.substr(1));
                column.values[row] = fit_column_std_freq(model, x_days, k);
            } else if (name == "RAJ" || name == "DECJ" || name == "PMRA" ||
                       name == "PMDEC" || name == "PMRA2" || name == "PMDEC2" ||
                       name == "PX") {
                column.values[row] = fit_column_std_position(model, cache, name, x_days);
            } else if (name == "DM") {
                column.values[row] = fit_column_std_dm(cache);
            } else if (name == "ZERO") {
                column.values[row] = 1.0;
            } else if (model.binary_model() != nullptr) {
                // Binary parameters dispatch to the model's derivative
                // branch (t2FitFunc_binaryModels).
                const TimingContext probe_ctx{model, toas[obs],
                                              const_cast<ToaCache&>(cache), obs};
                column.values[row] = static_cast<double>(
                    model.binary_model()->delay_derivative_seconds(probe_ctx, name));
            } else {
                PHAMETRON_THROW(ParFileError,
                                "no derivative support for fitted parameter '{}'", name);
            }
        }
        design.columns.push_back(std::move(column));
    }
    return design;
}

bool has_fitted_parameters(const TimingModel& model) {
    for (const auto& [name, parameter] : model.parameters()) {
        if (parameter.is_fitted) {
            return true;
        }
    }
    return false;
}

} // namespace phametron
