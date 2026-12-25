#pragma once

// Frequency-dependent delay family — TEMPO2's FDDC/FDDI, FD1..FD12 and the
// FDJUMP keyword family (readParfile.C:342-462, formResiduals.C:766-799,
// t2fit_dmother.C:36-44, t2fit_stdFitFuncs.C:374-397, textOutput.C:1457-1491).
//
// Par grammar (readParfile.C):
//   FDDC <value> [fit]         frequency-dependent (chromatic) delay amplitude
//   FDDI <value> [fit]         its frequency exponent (not fittable in the
//                              reference: t2FitFunc_notImplemented)
//   FD<k> <value> [fit]        k = 1..9 (the phase/column-active set —
//                              param_fd.aSize = 9; the parse gate accepts
//                              fval < 13 but FD10+ write past the reference's
//                              array, so they are warned and ignored here);
//                              polynomial in log(freqSSB / 1 GHz), power k
//   FDJUMP<n> <cond...> <value> [fit]
//   FD<n>JUMP <cond...> <value> [fit]   PINT spelling (same entry; forces the
//                              output format FD<n>JUMP + FDJUMPLOG)
//   FDJUMPDM <cond...> <value> [fit]    DM jump (idx = -2, freq^-2 / DM_CONST)
//   FDJUMP_SCALE LINEAR|LOG    frequency scale of the regular FDJUMPs
//   FDJUMPLOG Y|N              PINT spelling of the same switch
// Condition tokens follow the JUMP grammar: MJD <m1> <m2>, FREQ <f1> <f2>,
// NAME <substring>, TEL <site>, -<flag> <value>.
//
// Phase contribution (formResiduals.C:766-799, subtracted into phaseJ — so
// negated here because phase components add into phase5):
//   phase -= FDDC / (freqSSB*1e-6)^FDDI * F0                 (long double)
//   phase -= FD[k] * ln(freqSSB/1e9)^(k+1) * F0              (long double)
//   phase -= FDJUMPS[k] * scale(freqSSB, idx) * F0           (double factor)
// with the FDDC/FD terms gated on freqSSB > 1 (MHz / Hz quirk preserved).
//
// Fit columns (t2FitFunc_fddc / _fd / _fdjump): the positive frequency
// factor (the reference's design-matrix sign convention is -d residual/dp).

#include "phametron/core/long_double.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/parameter.hpp"

#include <string_view>
#include <string>
#include <vector>

namespace phametron {

class ParameterRegistry;
class TimingModel;

/// FD1..FD9 are the phase/column-active set (initialise.C: param_fd.aSize =
/// 9 bounds both the formResiduals loop and the fit-column dispatch).
/// readParfile's parse gate is wider (fval < param_f.aSize = 13), but FD10+
/// land past the reference's 9-slot array — parsed-and-ignored here with a
/// warning (DEVIATIONS #45).
inline constexpr int kMaxFdTerms = 9;

/// One FDJUMP par entry (TEMPO2's fdjumpStr[]/fdjumpVal[]/fdjumpValErr[]/
/// fitfdJump[]/fdjumpIdx[] arrays, collapsed into one value object).
struct FdJumpSpec {
    enum class ConditionKind {
        MjdRange,
        FreqRange,
        NameMatch,
        TelMatch,
        FlagMatch,
        Unknown,
    };

    int index = 0; ///< fdjumpIdx: 1..N (frequency power) or -2 (FDJUMPDM)
    ConditionKind kind = ConditionKind::Unknown;
    std::vector<std::string> condition_tokens; ///< raw condition tokens as written
    double bound1 = 0;                         ///< MJD/FREQ lower bound
    double bound2 = 0;                         ///< MJD/FREQ upper bound
    std::string match_name;  ///< NAME/TEL token or -flag token (with the dash)
    std::string match_value; ///< -flag value
    double value = 0;        ///< fdjumpVal (seconds)
    double uncertainty = 0;  ///< fdjumpValErr (seconds)
    bool fitted = true;      ///< fitfdJump (0 disables)
    std::string raw_text;    ///< fdjumpStr as read (diagnostics)
};

/// FDJUMP shared state (TEMPO2 psr.nfdJumps / fdjump_log / fdjump_pint_format).
struct FdJumpState {
    std::vector<FdJumpSpec> jumps;
    bool log_scale = true;    ///< fdjump_log: initialise.C default 1 (LOG)
    bool pint_format = false; ///< fdjump_pint_format: FD<n>JUMP / FDJUMPLOG
};

/// The frequency-dependent phase component (formResiduals.C:766-799 port).
class FdComponent final : public PhaseComponent
{
public:
    std::string_view name() const override { return "fd"; }
    long_double phase(const TimingContext& ctx) const override;
};

/// Register the FDDC/FDDI/FD1..FD9 parameter descriptors.
void register_fd_descriptors(ParameterRegistry& registry);

/// Apply one FD-family .par line (FDJUMP*/FDJUMP_SCALE/FDJUMPLOG/FD<n>JUMP,
/// plus the out-of-range FD index edge cases). Returns true when consumed;
/// false for the registry-handled FDDC/FDDI/FD1..FD9 lines.
bool apply_fd_line(const std::string& upper_name,
                   const std::string& raw_line,
                   TimingModel& model);

/// The FD family's phase contribution in cycles (formResiduals.C:766-799).
long_double fd_component_phase(const TimingModel& model, const ToaCache& cache);

/// Per-TOA FDJUMP matching (preProcessSimple.C:326-375): fills
/// ToaCache::fdjump_matches with 0-based indices into the model's fd jumps.
void match_fdjumps(const TimingModel& model,
                   const std::vector<ToaInput>& toas,
                   std::vector<ToaCache>& caches);

/// Design-matrix columns: t2FitFunc_fddc / t2FitFunc_fd / t2FitFunc_fdjump.
double fddc_fit_column(const TimingModel& model, const ToaCache& cache);
double fd_fit_column(const ToaCache& cache, int k0);
double
fdjump_fit_column(const TimingModel& model, const ToaCache& cache, int jump_index_0based);

} // namespace phametron
