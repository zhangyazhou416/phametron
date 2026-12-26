// Parameter update functions — ports of the TEMPO2 t2UpdateFunc_* family.
// Each converts a solved scaled-variable delta back to physical parameter
// units and applies it to the model.

#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/model/event.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/model/glitch.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/quad.hpp"
#include "phametron/model/shapelet.hpp"
#include "phametron/model/spindown.hpp"
#include "phametron/model/wave.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace phametron {

namespace {

/// Fetch a mutable parameter; create an is_set entry when absent (updates
/// may touch derived parameters that the .par didn't spell out).
ParameterValue& mutable_parameter(TimingModel& model, const std::string& name)
{
    ParameterValue* existing = model.find_parameter(name);
    if (existing != nullptr) {
        return *existing;
    }
    ParameterValue fresh;
    fresh.name = name;
    fresh.is_set = false;
    model.set_parameter(fresh);
    return *model.find_parameter(name);
}

void add_value(TimingModel& model, const std::string& name, double value, double error)
{
    ParameterValue& parameter = mutable_parameter(model, name);
    parameter.value += value;
    parameter.is_set = true;
    if (error >= 0) {
        parameter.uncertainty = error;
    }
}

} // namespace

namespace {

/// double prefit value of a canonical parameter (reference
/// psr.param[...].prefit[k]); 0 when the parameter was never set.
double saved_prefit(const TimingModel& model, const char* name)
{
    const ParameterValue* parameter = model.find_parameter(name);
    return parameter != nullptr ? static_cast<double>(parameter->prefit_value) : 0.0;
}

/// t2UpdateFunc_nestlike_red's tnred.meta block (writeResiduals&4).
void write_tnred_meta(const TimingModel& model)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    const double red_flow = std::pow(10.0, model.noise().tn_red_flow);
    const double freq = red_flow * 1.0 / maxtspan;
    std::FILE* out = std::fopen("tnred.meta", "w");
    if (out == nullptr) {
        return;
    }
    std::fprintf(out, "RED_OMEGA %lg\n", freq * 2.0 * M_PI);
    std::fprintf(out,
                 "RED_EPOCH %lg\n",
                 static_cast<double>(model.numeric_or("PEPOCH", 0.0L)));
    std::fclose(out);
}

/// t2UpdateFunc_nestlike_red_dm / _red_chrom's shared tnreddm.meta block.
void write_tnreddm_meta(const TimingModel& model)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    const double freq = 1.0 / maxtspan;
    std::FILE* out = std::fopen("tnreddm.meta", "w");
    if (out == nullptr) {
        return;
    }
    std::fprintf(out, "REDDM_OMEGA %lg\n", freq * 2.0 * M_PI);
    std::fprintf(out,
                 "REDDM_EPOCH %lg\n",
                 static_cast<double>(model.numeric_or("PEPOCH", 0.0L)));
    std::fprintf(out,
                 "REDDM_DMEPOCH %lg\n",
                 static_cast<double>(model.numeric_or("DMEPOCH", 0.0L)));
    std::fprintf(out, "REDDM_DM %lg\n", saved_prefit(model, "DM"));
    std::fprintf(out, "REDDM_DM1 %lg\n", saved_prefit(model, "DM1"));
    std::fprintf(out, "REDDM_DM2 %lg\n", saved_prefit(model, "DM2"));
    std::fclose(out);
}

/// t2UpdateFunc_nestlike_swgp's swgp.meta block.
void write_swgp_meta(const TimingModel& model)
{
    const double maxtspan = static_cast<double>(model.numeric_or("FINISH", 0.0L)
                                                - model.numeric_or("START", 0.0L));
    const double freq = 1.0 / maxtspan;
    std::FILE* out = std::fopen("swgp.meta", "w");
    if (out == nullptr) {
        return;
    }
    std::fprintf(out, "SWGP_OMEGA %lg\n", freq * 2.0 * M_PI);
    std::fprintf(out,
                 "SWGP_EPOCH %lg\n",
                 static_cast<double>(model.numeric_or("PEPOCH", 0.0L)));
    std::fclose(out);
}

} // namespace

void apply_parameter_updates(TimingModel& model,
                             const DesignMatrix& design,
                             const FitSolution& solution,
                             bool write_diagnostics)
{
    // Column 0 is the DC offset: TEMPO2 stores it in psr.offset for the
    // summary print and never applies it to any parameter.
    double dc_offset = 0;
    double dc_offset_error = -1;

    for (std::size_t column_index = 0; column_index < design.columns.size();
         ++column_index) {
        const FitColumn& column = design.columns[column_index];
        const double val = solution.updates[column_index];
        const double err = solution.uncertainties[column_index];
        const std::string& name = column.parameter_name;

        if (name == "ZERO") {
            dc_offset = val;
            dc_offset_error = err;
            continue;
        }

        // --- jump parameters (t2UpdateFunc_jump): jumpVal += val ------------
        if (name.rfind("JUMP", 0) == 0 && name.size() > 4
            && std::all_of(name.begin() + 4, name.end(), [](char c) {
                   return std::isdigit(static_cast<unsigned char>(c));
               })) {
            add_value(model, name, val, err);
            continue;
        }
        // --- FDJUMP entries (t2UpdateFunc_fdjump): fdjumpVal += val ---------
        if (name.rfind("FDJUMP", 0) == 0 && name.size() > 6
            && std::all_of(name.begin() + 6, name.end(), [](char c) {
                   return std::isdigit(static_cast<unsigned char>(c));
               })) {
            FdJumpState& fd_state = model.fd_jump_state();
            const std::size_t index =
                static_cast<std::size_t>(std::stoul(name.substr(6))) - 1;
            if (index < fd_state.jumps.size()) {
                fd_state.jumps[index].value += val;
                if (err >= 0) {
                    fd_state.jumps[index].uncertainty = err;
                }
            }
            continue;
        }
        // --- FD family (t2UpdateFunc_simpleAdd): FDDC/FDDI/FD1..FD9 ---------
        if (name == "FDDC" || name == "FDDI"
            || (name.rfind("FD", 0) == 0 && name.size() > 2
                && std::all_of(
                    name.begin() + 2,
                    name.end(),
                    [](char c) { return std::isdigit(static_cast<unsigned char>(c)); })
                && std::stoi(name.substr(2)) <= 9)) {
            add_value(model, name, val, err);
            continue;
        }
        // --- annual DM sinusoids (t2UpdateFunc_simpleAdd) --------------------
        if (name == "DM_S1YR" || name == "DM_C1YR") {
            add_value(model, name, val, err);
            continue;
        }
        // --- CM / CM1..CM9 and CHROMX_#### (t2UpdateFunc_simpleAdd) ---------
        if (name == "CM"
            || (name.size() > 2 && name.rfind("CM", 0) == 0
                && std::all_of(name.begin() + 2, name.end(), [](char c) {
                       return std::isdigit(static_cast<unsigned char>(c));
                   }))) {
            add_value(model, name, val, err);
            continue;
        }
        if (name.rfind("CHROMX_", 0) == 0 && name.size() == 11
            && std::all_of(name.begin() + 7, name.end(), [](char c) {
                   return std::isdigit(static_cast<unsigned char>(c));
               })) {
            add_value(model, name, val, err);
            continue;
        }
        // --- DMASSPLANET<k> planet masses (t2UpdateFunc_simpleAdd) -----------
        if (name.rfind("DMASSPLANET", 0) == 0 && name.size() > 11
            && std::all_of(name.begin() + 11, name.end(), [](char c) {
                   return std::isdigit(static_cast<unsigned char>(c));
               })) {
            add_value(model, name, val, err);
            continue;
        }
        // --- DMX steps (t2UpdateFunc_simpleAdd via param_dmx) ---------------
        if (name.rfind("DMX_", 0) == 0 && name.size() == 8) {
            add_value(model, name, val, err);
            continue;
        }

        // --- glitch parameters (t2UpdateFunc_simpleMinus; GLF2 via
        // t2UpdateFunc_stdGlitch with F = 1e27) ------------------------------
        if (parse_glitch_parameter(name).kind != GlitchParamKind::None) {
            const GlitchParamRef ref = parse_glitch_parameter(name);
            const double factor = ref.kind == GlitchParamKind::FreqDot2 ? 1.0e27 : 1.0;
            ParameterValue& parameter = mutable_parameter(model, name);
            parameter.value -= val * factor;
            parameter.is_set = true;
            if (err >= 0) {
                parameter.uncertainty = err * factor;
            }
            continue;
        }

        // --- profile events and BRAKE (t2UpdateFunc_simpleMinus) -----------
        if (name == "BRAKE"
            || parse_profile_event_parameter(name).kind != ProfileEventKind::None) {
            ParameterValue& parameter = mutable_parameter(model, name);
            parameter.value -= val;
            parameter.is_set = true;
            if (err >= 0) {
                parameter.uncertainty = err;
            }
            continue;
        }

        // --- spin frequencies (t2UpdateFunc_stdFreq) -----------------------
        if (name.rfind("F", 0) == 0 && name.size() > 1
            && std::all_of(name.begin() + 1, name.end(), [](char c) {
                   return std::isdigit(static_cast<unsigned char>(c));
               })) {
            const int k = std::stoi(name.substr(1));
            ParameterValue& frequency = mutable_parameter(model, name);
            if (k == 0) {
                // F0 update is multiplicative: F0 *= (1 - val/F0) == F0 - val.
                frequency.value *= (1.0 - val / frequency.value);
                if (err >= 0) {
                    frequency.uncertainty = err;
                }
            } else {
                // TEMPO2 t2UpdateFunc_stdFreq: the update is referenced to
                // F0 (val[0] in the original), NOT to the parameter itself.
                const long_double f0 = model.numeric_or("F0", 0.0L);
                long_double scale = 1.0L;
                if (k == 2)
                    scale = 1.0e9L;
                else if (k > 2 && k < 10)
                    scale = 1.0e18L;
                else if (k > 9)
                    scale = 1.0e23L;
                const long_double day_seconds = std::pow(86400.0L, k + 1);
                frequency.value -= f0 * (val / day_seconds) / scale;
                if (err >= 0) {
                    frequency.uncertainty = err / day_seconds / scale * f0;
                }
            }
            continue;
        }

        // --- position parameters (t2UpdateFunc_stdPosition) ----------------
        if (name == "RAJ" || name == "DECJ") {
            add_value(model, name, val, err);
            continue;
        }
        if (name == "PMRA") {
            // TEMPO2: val is in rad/day-scaled units; the update converts to
            // mas/yr times cos(dec) — the factor below is verbatim.
            const long_double dec = model.numeric_or("DECJ", 0.0L);
            const long_double factor = 180.0L / M_PI * 60.0 * 60.0 * 1000.0 * 86400.0
                                       * 365.25 / 24.0 / 3600.0 * std::cos(dec);
            ParameterValue& pm = mutable_parameter(model, name);
            pm.value += val * factor;
            pm.is_set = true;
            if (err >= 0) {
                pm.uncertainty = err * factor;
            }
            continue;
        }
        if (name == "PMDEC") {
            const long_double factor =
                180.0L / M_PI * 60.0 * 60.0 * 1000.0 * 86400.0 * 365.25 / 24.0 / 3600.0;
            ParameterValue& pm = mutable_parameter(model, name);
            pm.value += val * factor;
            pm.is_set = true;
            if (err >= 0) {
                pm.uncertainty = err * factor;
            }
            continue;
        }
        if (name == "PMRA2" || name == "PMDEC2") {
            // Same conversion, no cos(dec) for PMDEC2 and (unused) one for
            // PMRA2 — TEMPO2's t2UpdateFunc_stdPosition handles them in the
            // same branches as PMRA/PMDEC; port the PMDEC-shaped ones.
            const long_double dec = model.numeric_or("DECJ", 0.0L);
            const long_double factor_ra = 180.0L / M_PI * 60.0 * 60.0 * 1000.0 * 86400.0
                                          * 365.25 / 24.0 / 3600.0 * std::cos(dec);
            const long_double factor_dec =
                180.0L / M_PI * 60.0 * 60.0 * 1000.0 * 86400.0 * 365.25 / 24.0 / 3600.0;
            const long_double factor = (name == "PMRA2") ? factor_ra : factor_dec;
            ParameterValue& pm = mutable_parameter(model, name);
            pm.value += val * factor;
            pm.is_set = true;
            if (err >= 0) {
                pm.uncertainty = err * factor;
            }
            continue;
        }
        if (name == "PX") {
            add_value(model, name, val, err);
            continue;
        }
        if (name == "DSHK") {
            // t2UpdateFunc_stdPosition default: simple addition (kpc).
            add_value(model, name, val, err);
            continue;
        }
        if (name == "PMRV") {
            // t2UpdateFunc_stdPosition param_pmrv branch:
            //   val += 10 * val * 360 * 60 * 60 / (2 pi)  (same factor on err)
            const double factor = 10.0 * 360.0 * 60.0 * 60.0 / (2.0 * M_PI);
            ParameterValue& pmrv = mutable_parameter(model, name);
            pmrv.value += val * factor;
            pmrv.is_set = true;
            if (err >= 0) {
                pmrv.uncertainty = err * factor;
            }
            continue;
        }
        if (name == "DM"
            || (name.size() > 2 && name.rfind("DM", 0) == 0
                && std::all_of(name.begin() + 2, name.end(), [](char c) {
                       return std::isdigit(static_cast<unsigned char>(c));
                   }))) {
            // t2UpdateFunc_simpleAdd: DM and its DM1..DM9 derivatives
            // (param_dm[k], k = 0..9).
            add_value(model, name, val, err);
            continue;
        }

        // --- binary parameters (per-model update functions) ----------------
        if (model.binary_model() != nullptr) {
            const std::string binary_name(model.binary_model()->name());
            const ParameterValue* pb = model.find_parameter("PB");
            (void)pb;
            // BT (updateBT) / DD (updateDD) / ELL1 (updateELL1) semantics.
            if (binary_name == "BT") {
                if (name == "PB" || name == "A1" || name == "ECC" || name == "T0"
                    || name == "GAMMA" || name == "EDOT" || name == "PBDOT"
                    || name == "A1DOT") {
                    add_value(model, name, val, err);
                } else if (name == "OM") {
                    ParameterValue& om = mutable_parameter(model, name);
                    om.value += val * 180.0 / M_PI;
                    if (err >= 0)
                        om.uncertainty = err * 180.0 / M_PI;
                } else if (name == "OMDOT") {
                    ParameterValue& om = mutable_parameter(model, name);
                    om.value += val * (86400.0 * 365.25) * 180.0 / M_PI;
                    if (err >= 0)
                        om.uncertainty = err * (86400.0 * 365.25) * 180.0 / M_PI;
                } else {
                    PHAMETRON_THROW(ParFileError,
                                    "BT update: unsupported fitted parameter '{}'",
                                    name);
                }
                continue;
            }
            if (binary_name == "DD" || binary_name == "DDS") {
                if (name == "PB") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val / 86400.0L;
                    if (err >= 0)
                        parameter.uncertainty = err / 86400.0L;
                } else if (name == "OM") {
                    ParameterValue& om = mutable_parameter(model, name);
                    om.value += val * 180.0 / M_PI;
                    if (err >= 0)
                        om.uncertainty = err * 180.0 / M_PI;
                } else if (name == "OMDOT") {
                    // DD updateDD adds val directly (the degree-conversion is
                    // commented out in DDmodel.C!).
                    ParameterValue& om = mutable_parameter(model, name);
                    om.value += val;
                    if (err >= 0)
                        om.uncertainty = err;
                } else if (name == "A1" || name == "ECC" || name == "T0" || name == "SINI"
                           || name == "M2" || name == "GAMMA" || name == "EDOT"
                           || name == "PBDOT" || name == "A1DOT") {
                    add_value(model, name, val, err);
                } else {
                    PHAMETRON_THROW(ParFileError,
                                    "{} update: unsupported fitted parameter '{}'",
                                    binary_name,
                                    name);
                }
                continue;
            }
            if (binary_name == "ELL1") {
                if (name == "PB") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val / 86400.0L;
                    if (err >= 0)
                        parameter.uncertainty = err / 86400.0L;
                } else if (name == "OMDOT") {
                    ParameterValue& om = mutable_parameter(model, name);
                    om.value += val * (86400.0 * 365.25) * 180.0 / M_PI;
                    if (err >= 0)
                        om.uncertainty = err * (86400.0 * 365.25) * 180.0 / M_PI;
                } else if (name == "A1" || name == "EPS1" || name == "EPS2"
                           || name == "TASC" || name == "SINI" || name == "M2"
                           || name == "EPS1DOT" || name == "EPS2DOT" || name == "A1DOT"
                           || name == "PBDOT") {
                    add_value(model, name, val, err);
                } else {
                    PHAMETRON_THROW(ParFileError,
                                    "ELL1 update: unsupported fitted parameter '{}'",
                                    name);
                }
                continue;
            }
            if (binary_name == "DDH") {
                // updateDDH (DDHmodel.C:252). Unit conventions: the par
                // stores PB in days and OM/OMDOT in degrees, while the
                // derivative branch works in seconds and radians — hence
                // PB/SECDAY and OM*180/π. OMDOT adds directly: the
                // reference's SECDAY*365.25*180/pi conversion is commented
                // out there (DDHmodel.C verbatim).
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "OM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "A1" || name == "ECC" || name == "T0" || name == "SINI"
                           || name == "M2" || name == "GAMMA" || name == "H3"
                           || name == "STIG" || name == "PBDOT" || name == "A1DOT"
                           || name == "OMDOT") {
                    add_value(model, name, val, err);
                }
                // Other fitted parameters: updateDDH has no branch — the
                // reference silently leaves them unchanged.
                continue;
            }
            if (binary_name == "ELL1H") {
                // updateELL1H (ELL1Hmodel.C:306). PB/SECDAY converts the
                // days->seconds derivative; everything else (A1/EPS1/EPS2/
                // TASC/SINI/M2/EPS1DOT/EPS2DOT/H3/H4/STIG/PBDOT/OMDOT) adds
                // the solved delta directly. A1DOT is special: the reference
                // ACCUMULATES the error (err[0] += err) instead of assigning
                // it — JPWV 15 March 2010, verbatim.
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "A1" || name == "EPS1" || name == "EPS2"
                           || name == "TASC" || name == "SINI" || name == "M2"
                           || name == "EPS1DOT" || name == "EPS2DOT" || name == "H3"
                           || name == "H4" || name == "STIG" || name == "PBDOT"
                           || name == "OMDOT") {
                    add_value(model, name, val, err);
                } else if (name == "A1DOT") {
                    // JPWV 15 March 2010: err accumulates instead of being
                    // assigned (ELL1Hmodel.C verbatim).
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val;
                    parameter.is_set = true;
                    if (err >= 0) {
                        parameter.uncertainty += err;
                    }
                }
                continue;
            }
            if (binary_name == "DDGR") {
                // updateDDGR (DDGRmodel.C:298). PB/SECDAY and OM*180/π as
                // usual; OMDOT gets the full (SECDAY*365.25)*180/π factor
                // (per-year degrees -> per-second radians); A1/ECC/T0/SINI/
                // M2/MTOT/PBDOT/XPBDOT/A1DOT add directly.
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "OM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "OMDOT") {
                    add_value(model,
                              name,
                              val * (86400.0 * 365.25) * 180.0 / M_PI,
                              err * (86400.0 * 365.25) * 180.0 / M_PI);
                } else if (name == "A1" || name == "ECC" || name == "T0" || name == "SINI"
                           || name == "M2" || name == "MTOT" || name == "PBDOT"
                           || name == "XPBDOT" || name == "A1DOT") {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "DDK") {
                // updateDDK (DDKmodel.C:310). PB/SECDAY; the three angles
                // OM/KIN/KOM convert rad -> deg (*180/π); OMDOT adds directly
                // (the reference's conversion is commented out — DDKmodel.C
                // verbatim); A1/ECC/T0/SINI/M2/GAMMA/PBDOT/A1DOT direct.
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "OM" || name == "KIN" || name == "KOM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "A1" || name == "ECC" || name == "T0" || name == "SINI"
                           || name == "M2" || name == "GAMMA" || name == "PBDOT"
                           || name == "A1DOT" || name == "OMDOT") {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "BTJ") {
                // updateBTJ (BTJmodel.C:167). NOTE: PB adds DIRECTLY here —
                // unlike the other models updateBTJ has no /SECDAY on PB
                // (verbatim from the reference); OM*180/π; OMDOT gets the
                // (SECDAY*365.25)*180/π conversion; A1/ECC/T0/GAMMA/EDOT/
                // PBDOT/A1DOT and the BPJ* jump parameters (.val[arr] += val)
                // add directly.
                if (name == "OM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "OMDOT") {
                    add_value(model,
                              name,
                              val * (86400.0 * 365.25) * 180.0 / M_PI,
                              err * (86400.0 * 365.25) * 180.0 / M_PI);
                } else if (name == "PB" || name == "A1" || name == "ECC" || name == "T0"
                           || name == "GAMMA" || name == "EDOT" || name == "PBDOT"
                           || name == "A1DOT" || name.rfind("BPJ", 0) == 0) {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "BTX") {
                // updateBTX (BTXmodel.C:176). The FB_k coefficient is stored
                // scaled: the solved delta enters as val / 1e7^(k+1) (the
                // matching design-matrix column divides by the same scale —
                // DEVIATIONS/columns in design_matrix.cpp). OM*180/π; OMDOT
                // gets the (SECDAY*365.25)*180/π conversion; A1/ECC/T0/GAMMA/
                // EDOT/PBDOT/A1DOT add directly.
                if (name.rfind("FB", 0) == 0 && name.size() > 2
                    && name.find_first_not_of("0123456789", 2) == std::string::npos) {
                    const int k = std::stoi(name.substr(2));
                    const double scale = std::pow(1.0e7, k + 1);
                    add_value(model, name, val / scale, err >= 0 ? err / scale : err);
                } else if (name == "OM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "OMDOT") {
                    add_value(model,
                              name,
                              val * (86400.0 * 365.25) * 180.0 / M_PI,
                              err * (86400.0 * 365.25) * 180.0 / M_PI);
                } else if (name == "A1" || name == "ECC" || name == "T0"
                           || name == "GAMMA" || name == "EDOT" || name == "PBDOT"
                           || name == "A1DOT") {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "ELL1k") {
                // updateELL1k (ELL1kmodel.C:189). PB/SECDAY; OMDOT gets the
                // (SECDAY*365.25)*180/π conversion; A1/EPS1/EPS2/TASC/SINI/
                // M2/EPS1DOT/EPS2DOT/PBDOT/A1DOT add directly.
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "OMDOT") {
                    add_value(model,
                              name,
                              val * (86400.0 * 365.25) * 180.0 / M_PI,
                              err * (86400.0 * 365.25) * 180.0 / M_PI);
                } else if (name == "A1" || name == "EPS1" || name == "EPS2"
                           || name == "TASC" || name == "SINI" || name == "M2"
                           || name == "EPS1DOT" || name == "EPS2DOT" || name == "PBDOT"
                           || name == "A1DOT") {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "MSS") {
                // updateMSS (MSSmodel.C:275). PB/SECDAY; OM*180/π; OMDOT gets
                // the (180/π·365.25·SECDAY) conversion; A1/ECC/T0/PBDOT/A1DOT/
                // A2DOT/OM2DOT/SHAPMAX/M2/SINI/EDOT/E2DOT add directly (the
                // quadratic terms keep the reference's raw-value convention —
                // the solved delta is added to the stored par value as-is);
                // ORBPX has no update branch — silent no-op.
                if (name == "PB") {
                    add_value(model, name, val / 86400.0, err >= 0 ? err / 86400.0 : err);
                } else if (name == "OM") {
                    add_value(model, name, val * 180.0 / M_PI, err * 180.0 / M_PI);
                } else if (name == "OMDOT") {
                    add_value(model,
                              name,
                              val * 180.0 / M_PI * 365.25 * 86400.0,
                              err * 180.0 / M_PI * 365.25 * 86400.0);
                } else if (name == "A1" || name == "ECC" || name == "T0"
                           || name == "PBDOT" || name == "A1DOT" || name == "A2DOT"
                           || name == "OM2DOT" || name == "SHAPMAX" || name == "M2"
                           || name == "SINI" || name == "EDOT" || name == "E2DOT") {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "T2-PTA") {
                // updateT2_PTA (T2-PTAmodel.C): PB / SECDAY; OM/KOM/KIN * 180/pi;
                // M2 / SUNMASS; OMDOT and everything else plain add.
                constexpr long_double kSunMass = 4.925490947e-6L;
                if (name == "PB") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val / 86400.0L;
                    parameter.is_set = true;
                    if (err >= 0) {
                        parameter.uncertainty = err / 86400.0L;
                    }
                } else if (name == "OM" || name == "KOM" || name == "KIN") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val * 180.0 / M_PI;
                    parameter.is_set = true;
                    if (err >= 0) {
                        parameter.uncertainty = err * 180.0 / M_PI;
                    }
                } else if (name == "M2") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val / kSunMass;
                    parameter.is_set = true;
                    if (err >= 0) {
                        parameter.uncertainty = err / kSunMass;
                    }
                } else {
                    add_value(model, name, val, err);
                }
                continue;
            }
            if (binary_name == "T2") {
                // updateT2 (T2model.C): companion-suffixed names update the
                // suffixed parameter; OM/KOM/KIN convert the delta to
                // degrees; OMDOT/PBDOT/PB2DOT/A*DOT/EPS*DOT add directly.
                std::string base = name;
                const std::size_t underscore = base.rfind('_');
                if (underscore != std::string::npos && underscore + 1 < base.size()
                    && std::all_of(base.begin()
                                       + static_cast<std::ptrdiff_t>(underscore + 1),
                                   base.end(),
                                   [](char c) {
                                       return std::isdigit(static_cast<unsigned char>(c));
                                   })) {
                    base = base.substr(0, underscore);
                }
                if (base == "E") {
                    base = "ECC";
                } else if (base == "XDOT") {
                    base = "A1DOT";
                } else if (base == "X2DOT") {
                    base = "A2DOT";
                }
                if (base == "OM" || base == "KOM" || base == "KIN") {
                    ParameterValue& parameter = mutable_parameter(model, name);
                    parameter.value += val * 180.0 / M_PI;
                    parameter.is_set = true;
                    if (err >= 0) {
                        parameter.uncertainty = err * 180.0 / M_PI;
                    }
                } else if (base == "PB" || base == "A1" || base == "ECC" || base == "T0"
                           || base == "SINI" || base == "M2" || base == "GAMMA"
                           || base == "EPS1" || base == "EPS2" || base == "TASC"
                           || base == "EDOT" || base == "PBDOT" || base == "PB2DOT"
                           || base == "A1DOT" || base == "A2DOT" || base == "EPS1DOT"
                           || base == "EPS2DOT" || base == "OMDOT" || base == "SHAPMAX"
                           || base == "H3" || base == "H4" || base == "STIG"
                           || base.rfind("BPJ", 0) == 0) {
                    add_value(model, name, val, err);
                } else {
                    PHAMETRON_THROW(ParFileError,
                                    "T2 update: unsupported fitted parameter '{}'",
                                    name);
                }
                continue;
            }
            PHAMETRON_THROW(ParFileError,
                            "no update support for binary model '{}'",
                            binary_name);
        }

        // --- QIFUNC_p / QIFUNC_c table updates (t2UpdateFunc_ifunc) --------
        if (name == "QIFUNC_p" || name == "QIFUNC_c") {
            QuadIfuncState& qi = model.quad_ifunc_state();
            IfuncState& table = name == "QIFUNC_c" ? qi.cross : qi.plus;
            const std::size_t k = static_cast<std::size_t>(column.element);
            if (k < table.v.size()) {
                table.v[k] -= val;
                if (err >= 0) {
                    table.e[k] = err;
                }
            }
            continue;
        }
        // --- QUAD_OM polar amplitudes (t2UpdateFunc_quad_om): the solved
        // column k updates aplus_r / aplus_i / across_r / across_i [k/4]
        // with a minus sign and stores the error into the _e slot ----------
        if (name == "QUAD_OM") {
            QuadState& quad = model.quad_state();
            const std::size_t quad_j = static_cast<std::size_t>(column.element) / 4;
            const int quad_k = column.element % 4;
            if (quad_j < quad.aplus_r.size() && quad_j < quad.aplus_i.size()
                && quad_j < quad.across_r.size() && quad_j < quad.across_i.size()) {
                switch (quad_k) {
                case 0:
                    quad.aplus_r[quad_j] -= val;
                    quad.aplus_r_e[quad_j] = err;
                    break;
                case 1:
                    quad.aplus_i[quad_j] -= val;
                    quad.aplus_i_e[quad_j] = err;
                    break;
                case 2:
                    quad.across_r[quad_j] -= val;
                    quad.across_r_e[quad_j] = err;
                    break;
                default:
                    quad.across_i[quad_j] -= val;
                    quad.across_i_e[quad_j] = err;
                    break;
                }
            }
            continue;
        }
        // --- IFUNC table updates (t2UpdateFunc_ifunc): V[k] -= val ---------
        if (name == "IFUNC") {
            IfuncState& table = model.ifunc_table();
            const std::size_t k = static_cast<std::size_t>(column.element);
            if (k < table.v.size()) {
                table.v[k] -= val;
                if (err >= 0) {
                    table.e[k] = err;
                }
            }
            continue;
        }
        // --- TNShapeletEvent coefficient update (t2UpdateFunc_nestlike_shape):
        // coef[ishape][icoef] += val; err = err --------------------------------
        if (name == "SHAPEVENT") {
            const std::size_t ishape =
                static_cast<std::size_t>(column.element) / kMaxShapeletCoef;
            const std::size_t icoef =
                static_cast<std::size_t>(column.element) % kMaxShapeletCoef;
            std::vector<ShapeletEvent>& events = model.shapelets();
            if (ishape < events.size() && icoef < kMaxShapeletCoef) {
                events[ishape].coef[icoef] += val;
                if (err >= 0) {
                    events[ishape].err[icoef] = err;
                }
            }
            continue;
        }
        // --- GW amplitude updates (t2UpdateFunc_simpleMinus / _gwsingle) -----
        if (name == "GWM_AMP" || name == "GWM_A1" || name == "GWM_A2") {
            const int element = name == "GWM_A2" ? 1 : 0;
            GwState& gw = model.gw();
            gw.gwm_amp[static_cast<std::size_t>(element)] -= val;
            ParameterValue& parameter = mutable_parameter(model, name);
            parameter.value -= val;
            parameter.is_set = true;
            if (err >= 0) {
                parameter.uncertainty = err;
            }
            continue;
        }
        if (name == "GWCS_A1" || name == "GWCS_A2") {
            const int element = name == "GWCS_A2" ? 1 : 0;
            GwState& gw = model.gw();
            gw.gwcs_amp[static_cast<std::size_t>(element)] -= val;
            ParameterValue& parameter = mutable_parameter(model, name);
            parameter.value -= val;
            parameter.is_set = true;
            if (err >= 0) {
                parameter.uncertainty = err;
            }
            continue;
        }
        if (name == "GW_SINGLE") {
            // t2UpdateFunc_gwsingle: 4 components on the gwsrc state; the
            // reference does not touch the parameter value or errors.
            GwState& gw = model.gw();
            switch (column.element) {
            case 0:
                gw.gwsrc_aplus_r -= val;
                break;
            case 1:
                gw.gwsrc_across_r -= val;
                break;
            case 2:
                gw.gwsrc_aplus_i -= val;
                break;
            case 3:
                gw.gwsrc_across_i -= val;
                break;
            default:
                break;
            }
            continue;
        }
        // --- TELX/TELY/TELZ Maclaurin terms (t2UpdateFunc_simpleMinus) -------
        if ((name.rfind("TELX", 0) == 0 || name.rfind("TELY", 0) == 0
             || name.rfind("TELZ", 0) == 0)
            && name.rfind("TEL_", 0) != 0) {
            ParameterValue& parameter = mutable_parameter(model, name);
            parameter.value -= val;
            parameter.is_set = true;
            if (err >= 0) {
                parameter.uncertainty = err;
            }
            continue;
        }
        // --- TEL_DX/TEL_DY/TEL_DZ table updates (t2UpdateFunc_telPos_delta):
        // table value v[k] -= val, error e[k] = err ---------------------------
        if (name == "TEL_DX" || name == "TEL_DY" || name == "TEL_DZ") {
            TelOffsetsState& tables = model.tel_offsets();
            TelOffsetAxis& axis = name == "TEL_DX"   ? tables.dx
                                  : name == "TEL_DY" ? tables.dy
                                                     : tables.dz;
            const std::size_t k = static_cast<std::size_t>(column.element);
            if (k < axis.v.size()) {
                axis.v[k] -= val;
                if (err >= 0) {
                    axis.e[k] = err;
                }
            }
            continue;
        }
        // --- NE_SW_IFUNC table updates (t2UpdateFunc_ne_sw_ifunc):
        // V[k] += val, E[k] = err --------------------------------------------
        if (name == "NE_SW_IFUNC") {
            IfuncState& table = model.ne_sw_ifunc_table();
            const std::size_t k = static_cast<std::size_t>(column.element);
            if (k < table.v.size()) {
                table.v[k] += val;
                if (err >= 0) {
                    table.e[k] = err;
                }
            }
            continue;
        }
        // --- DMMODEL table updates (t2UpdateFunc_dmmodelDM/CM): DM[k] += val,
        // CM[k] = val, error[k] = err ---------------------------------------
        if (name == "DMMODELDM" || name == "DMMODELCM") {
            DmoffsState& table = model.dmoffs_table();
            const std::size_t k = static_cast<std::size_t>(column.element);
            if (name == "DMMODELDM") {
                if (k < table.dm.size()) {
                    table.dm[k] += val;
                    if (err >= 0) {
                        table.e_dm[k] = err;
                    }
                }
            } else {
                if (k < table.cm.size()) {
                    table.cm[k] = val;
                    if (err >= 0) {
                        table.e_cm[k] = err;
                    }
                }
            }
            continue;
        }

        // --- fitwaves amplitudes (t2UpdateFunc_fitwaves) --------------------
        // Even columns subtract from wave_cos[k/2], odd from wave_sine[k/2]
        // (the reference's amplitudes enter the phase with + signs, so the
        // update is a subtraction; the DM-wave twin mirrors into the _dm
        // arrays when the scale says so).
        if (name == "WAVECOS" || name == "WAVESIN") {
            WaveState& wave = model.wave();
            const std::size_t harmonic = static_cast<std::size_t>(column.element);
            const bool dm_pair = model.wave().scale == 2 && harmonic >= wave.sine.size();
            const std::size_t index = dm_pair ? harmonic - wave.sine.size() : harmonic;
            if (name == "WAVECOS") {
                if (dm_pair) {
                    wave.cosine_dm[index] -= val;
                } else {
                    wave.cosine[index] -= val;
                }
            } else {
                if (dm_pair) {
                    wave.sine_dm[index] -= val;
                } else {
                    wave.sine[index] -= val;
                }
            }
            continue;
        }

        // --- ECORR/TNSECORR jitter parameters (t2UpdateFunc_nestlike_jitter) -
        // The solved delta accumulates the fitted realisation on every TOA
        // of the group: TNWhiteSignal += val, TNWhiteErr += err^2. The
        // reference's postfit sqrt(TNWhiteErr) only feeds the residualtn
        // diagnostic path, never mainline residuals/outpar, so the squared
        // accumulator is kept as-is.
        if (name == "JITTER") {
            NoiseParameters& jitter_noise = model.noise();
            const int group = column.element;
            const std::size_t n = jitter_noise.tn_jitter_group.size();
            jitter_noise.tn_white_signal.resize(n, 0.0);
            jitter_noise.tn_white_err_sq.resize(n, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
                if (jitter_noise.tn_jitter_group[i] == group) {
                    jitter_noise.tn_white_signal[i] += val;
                    jitter_noise.tn_white_err_sq[i] += err * err;
                }
            }
            continue;
        }

        // --- TempoNest Fourier amplitudes (t2UpdateFunc_nestlike_red) ------
        // The reference engine's update function does not store the
        // amplitude; it accumulates the fitted realisation per observation:
        // TNRedSignal += basis(x_i, k) * val (t2fit_nestlike.C:398-401).
        // The basis values are exactly this column's design-matrix entries,
        // so the accumulation walks the column against the fit rows. The
        // realisation feeds subtract_tn_poly (the postfit polynomial
        // projection removed from F0/F1/DM) — the only mainline consumer.
        const bool is_red_fourier = name == "TNREDSIN" || name == "TNREDCOS";
        const bool is_dm_fourier = name == "TNREDDMSIN" || name == "TNREDDMCOS";
        // The band and group families accumulate into the SAME
        // TNRedSignal/TNRedErr accumulators as the red family
        // (t2UpdateFunc_nestlike_band/_group both add into TNRedSignal).
        const bool is_band_fourier = name == "TNBANDSIN" || name == "TNBANDCOS";
        const bool is_group_fourier = name == "TNGROUPSIN" || name == "TNGROUPCOS";
        // The chromatic and solar-wind families keep their own accumulators
        // (TNChromSignal / SWGPSignal; their postfit projections differ).
        const bool is_chrom_fourier = name == "TNCHROMSIN" || name == "TNCHROMCOS";
        const bool is_swgp_fourier = name == "SWGPSIN" || name == "SWGPCOS";
        if (is_red_fourier || is_dm_fourier || is_band_fourier || is_group_fourier
            || is_chrom_fourier || is_swgp_fourier) {
            // -writeres/-debug (writeResiduals&4): the nestlike update
            // functions write their frequency/epoch metadata at k==0 on the
            // SIN column (t2fit_nestlike.C:336-458).
            if (write_diagnostics && column.element == 0) {
                if (name == "TNREDSIN") {
                    write_tnred_meta(model);
                } else if (name == "TNREDDMSIN") {
                    write_tnreddm_meta(model);
                } else if (name == "TNCHROMSIN") {
                    write_tnreddm_meta(model);
                } else if (name == "SWGPSIN") {
                    write_swgp_meta(model);
                }
            }
            NoiseParameters& fit_noise = model.noise();
            std::vector<double>& signal = is_dm_fourier      ? fit_noise.tn_dm_signal
                                          : is_chrom_fourier ? fit_noise.tn_chrom_signal
                                          : is_swgp_fourier  ? fit_noise.swgp_signal
                                                             : fit_noise.tn_red_signal;
            std::vector<double>& err_sq = is_dm_fourier      ? fit_noise.tn_dm_err_sq
                                          : is_chrom_fourier ? fit_noise.tn_chrom_err_sq
                                          : is_swgp_fourier  ? fit_noise.swgp_err_sq
                                                             : fit_noise.tn_red_err_sq;
            signal.resize(design.data_row_count(), 0.0);
            err_sq.resize(design.data_row_count(), 0.0);
            const std::size_t rows = design.data_row_count();
            for (std::size_t row = 0; row < rows; ++row) {
                const std::size_t obs = design.observation_indices[row];
                const double basis = design.columns[column_index].values[row];
                signal[obs] += basis * val;
                err_sq[obs] += (basis * err) * (basis * err);
            }
            continue;
        }

        // --- NE_SW / NE_SW_SIN (t2UpdateFunc_simpleAdd) ----------------------
        // NE_SW lives in the config; the fitted ParameterValue (and its
        // error) is the storage. NE_SW_IFUNC updates arrive with that table.
        if (name == "NE_SW" || name == "NE_SW_SIN") {
            ParameterValue& value = mutable_parameter(model, name);
            value.value += val;
            value.is_set = true;
            if (err >= 0) {
                value.uncertainty = err;
            }
            if (name == "NE_SW") {
                model.config().ne_sw = static_cast<double>(value.value);
            }
            continue;
        }

        PHAMETRON_LOG_WARN("fit",
                           "update for fitted parameter '{}' ignored "
                           "(no update function)",
                           name);
    }

    if (dc_offset_error >= 0 || dc_offset != 0) {
        PHAMETRON_LOG_DEBUG("fit",
                            "DC offset = {} +- {} s",
                            dc_offset,
                            dc_offset_error >= 0 ? dc_offset_error : 0.0);
    }

    // Propagate the fitted source parameters into the linked ones (DSHK PX /
    // SINI KIN / KIN STIG / DMMODEL DM) — the reference's per-use
    // getParameterValue keeps them in sync (tempo2Util.C:426-468).
    resolve_parameter_links(model);
}


namespace {

enum class SubtractTnFamily {
    Red, ///< param_f   (t2FitFunc_stdFreq + constant)
    Dm,  ///< param_dm  (t2FitFunc_stdDm)
    Cm,  ///< param_cm  (t2FitFunc_stdCm)
};

/// One family's postfit projection: refit <fit columns> + [constant] against
/// the accumulated realisation (whitened by the TOA errors), apply the
/// solution to the parameters, and remove the projection from the
/// realisation. Verbatim subtractTNPoly(t2fit.C:605-745) behaviour for one
/// param label; `fitted_names` maps the fitted k's to update-dispatch names
/// (F0/F1/DM/CM...) in k order.
void subtract_tn_poly_family(TimingModel& model,
                             NoiseParameters& noise,
                             const std::vector<ToaInput>& toas,
                             const std::vector<ToaCache>& caches,
                             SubtractTnFamily family,
                             const std::vector<std::pair<int, std::string>>& fitted_names,
                             bool write_diagnostics)
{
    // Fit rows: t2Fit_getFitData's selection (the bounds were written back
    // by build_design_matrix, so they are set here).
    constexpr long_double kStartFinishDelta = 1.0e-11L;
    const auto* start_param = model.find_parameter("START");
    const auto* finish_param = model.find_parameter("FINISH");
    std::vector<std::size_t> rows;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const long_double sat = toas[i].site_arrival_time.days;
        const long_double bat = caches[i].barycentric_arrival_time.days;
        const bool start_sat =
            start_param != nullptr && start_param->is_set && start_param->fit_flag == 1;
        const bool start_bat =
            start_param != nullptr && start_param->is_set && start_param->fit_flag == 2;
        const bool finish_sat = finish_param != nullptr && finish_param->is_set
                                && finish_param->fit_flag == 1;
        const bool finish_bat = finish_param != nullptr && finish_param->is_set
                                && finish_param->fit_flag == 2;
        if (start_sat && sat < start_param->value - kStartFinishDelta) {
            continue;
        }
        if (finish_sat && sat > finish_param->value + kStartFinishDelta) {
            continue;
        }
        if (start_bat && bat < start_param->value - kStartFinishDelta) {
            continue;
        }
        if (finish_bat && bat > finish_param->value + kStartFinishDelta) {
            continue;
        }
        rows.push_back(i);
    }
    if (rows.empty()) {
        return;
    }

    // Design: one column per fitted k (stdFreq/stdDm/stdCm conventions),
    // plus the constant term for the spin family (t2fit.C:658-666).
    DesignMatrix design;
    design.residuals.resize(rows.size());
    design.errors.resize(rows.size());
    design.observation_indices = rows;
    const bool red_family = family == SubtractTnFamily::Red;
    const int family_column_base = static_cast<int>(fitted_names.size());
    const int ncolumns = family_column_base + (red_family ? 1 : 0);
    for (int j = 0; j < ncolumns; ++j) {
        FitColumn column;
        const bool is_constant = red_family && j == family_column_base;
        column.parameter_name = is_constant
                                    ? "TNRED_CONST"
                                    : fitted_names[static_cast<std::size_t>(j)].second;
        column.element =
            is_constant ? 0 : fitted_names[static_cast<std::size_t>(j)].first;
        column.values.resize(rows.size());
        for (std::size_t r = 0; r < rows.size(); ++r) {
            const std::size_t obs = rows[r];
            const double x = static_cast<double>(caches[obs].barycentric_arrival_time.days
                                                 - model.numeric_or("PEPOCH", 0.0L));
            if (is_constant) {
                column.values[r] = 1.0;
            } else if (family == SubtractTnFamily::Red) {
                column.values[r] = fit_column_std_freq(model, x, column.element);
            } else if (family == SubtractTnFamily::Dm) {
                column.values[r] = column.element == 0
                                       ? fit_column_std_dm(caches[obs])
                                       : fit_column_std_dm_k(model,
                                                             toas[obs],
                                                             caches[obs],
                                                             column.element);
            } else {
                column.values[r] =
                    fit_column_std_cm(model, toas[obs], caches[obs], column.element);
            }
        }
        design.columns.push_back(std::move(column));
    }
    // The realisation is the data vector; the TOA errors whiten it.
    for (std::size_t r = 0; r < rows.size(); ++r) {
        const std::size_t obs = rows[r];
        design.residuals[r] =
            family == SubtractTnFamily::Red
                ? noise.tn_red_signal[obs]
                : (family == SubtractTnFamily::Dm ? noise.tn_dm_signal[obs]
                                                  : noise.tn_chrom_signal[obs]);
        design.errors[r] = toas[obs].toa_uncertainty_us * 1.0e-6;
    }

    const FitSolution solution = solve_least_squares_svd(design, false);

    // -writeres/-debug (writeResiduals&4): tnred[_dm|_cm]_subtract.meta
    // records the projected amplitudes/errors for each fitted element
    // (t2fit.C:714-759). The reference opens the file after the solve and
    // before the update loop (an empty fit list still leaves an empty file
    // for the always-run spin family).
    std::FILE* metafile = nullptr;
    const char* meta_label =
        family == SubtractTnFamily::Red
            ? "param_f"
            : (family == SubtractTnFamily::Dm ? "param_dm" : "param_cm");
    if (write_diagnostics) {
        const char* meta_name =
            family == SubtractTnFamily::Red
                ? "tnred_subtract.meta"
                : (family == SubtractTnFamily::Dm ? "tnreddm_subtract.meta"
                                                  : "tnredcm_subtract.meta");
        metafile = std::fopen(meta_name, "w");
    }
    for (std::size_t j = 0; j < fitted_names.size(); ++j) {
        if (metafile != nullptr) {
            // Reference whitening in subtractTNPoly divides both the
            // realisation and the design columns by obsn.toaErr in
            // MICROSECONDS while the realisation stays in seconds, so its
            // covariance (outE) is 1e6 times the seconds-based uncertainty
            // phametron's solver reports (outP is scale-invariant).
            std::fprintf(metafile,
                         "%s %d %lg %lg\n",
                         meta_label,
                         fitted_names[j].first,
                         solution.updates[j],
                         solution.uncertainties[j] * 1.0e6);
        }
    }
    if (metafile != nullptr) {
        std::fclose(metafile);
    }

    // Apply the fitted-parameter updates in k order (the constant term's
    // solution is discarded — t2fit.C's update loop walks param fitFlags).
    DesignMatrix update_design;
    FitSolution update_solution;
    for (std::size_t j = 0; j < fitted_names.size(); ++j) {
        FitColumn column;
        column.parameter_name = fitted_names[j].second;
        update_design.columns.push_back(std::move(column));
        update_solution.updates.push_back(solution.updates[j]);
        // error = -1: the reference engine's updatefunc call passes -1 so
        // the ordinary update functions leave the fit's error bars alone.
        update_solution.uncertainties.push_back(-1.0);
    }
    apply_parameter_updates(model, update_design, update_solution);

    // Remove the projected polynomial from the stored realisation.
    std::vector<double>& signal =
        family == SubtractTnFamily::Red
            ? noise.tn_red_signal
            : (family == SubtractTnFamily::Dm ? noise.tn_dm_signal
                                              : noise.tn_chrom_signal);
    for (std::size_t j = 0; j < fitted_names.size(); ++j) {
        const FitColumn& column = design.columns[static_cast<std::size_t>(j)];
        const double out = solution.updates[j];
        for (std::size_t r = 0; r < rows.size(); ++r) {
            signal[rows[r]] -= column.values[r] * out;
        }
    }
}

} // namespace

/// subtractSWGPMeanSW (t2fit.C:775-823): with NE_SW fitted, project the
/// SWGP realisation onto the spherical solar-wind basis (weights = the
/// inflated toaErr, since the reference whitens by obsn.toaErr here
/// regardless of fitMode) — then add the fitted amplitude to NE_SW and
/// remove the contribution from the realisation. With NE_SW unfitted the
/// reference returns early (the mean stays in the realisation).
void subtract_swgp_mean_sw(TimingModel& model,
                           const std::vector<ToaInput>& toas,
                           const std::vector<ToaCache>& caches)
{
    const ParameterValue* ne_sw = model.find_parameter("NE_SW");
    if (ne_sw == nullptr || !ne_sw->is_fitted) {
        return;
    }
    const NoiseParameters& noise = model.noise();
    if (noise.swgp_signal.size() < toas.size()) {
        return;
    }
    // Weighted one-parameter normal equations: (J^T W J) a = J^T W y with
    // W = diag(1/err^2) — the whitened-array TKleastSquares call reduces to
    // exactly this scalar solve.
    double jt_wj = 0.0;
    double jt_wy = 0.0;
    for (std::size_t i = 0; i < toas.size(); ++i) {
        if (toas[i].is_deleted) {
            continue;
        }
        const double err = toas[i].toa_uncertainty_us * 1.0e-6;
        if (err <= 0) {
            continue;
        }
        const double basis = caches[i].spherical_solar_wind;
        const double w = 1.0 / (err * err);
        jt_wj += w * basis * basis;
        jt_wy += w * basis * noise.swgp_signal[i];
    }
    if (jt_wj == 0.0) {
        return;
    }
    const double amplitude = jt_wy / jt_wj;
    ParameterValue& ne_sw_mutable = *model.find_parameter("NE_SW");
    ne_sw_mutable.value += amplitude;
    model.config().ne_sw = static_cast<double>(ne_sw_mutable.value);
    NoiseParameters& mutable_noise = model.noise();
    for (std::size_t i = 0; i < toas.size(); ++i) {
        mutable_noise.swgp_signal[i] -= caches[i].spherical_solar_wind * amplitude;
    }
}

void subtract_tn_poly(TimingModel& model,
                      const std::vector<ToaInput>& toas,
                      const std::vector<ToaCache>& caches,
                      bool write_diagnostics)
{
    NoiseParameters& noise = model.noise();
    if (noise.tn_red_signal.size() < toas.size()) {
        noise.tn_red_signal.resize(toas.size(), 0.0);
    }
    if (noise.tn_dm_signal.size() < toas.size()) {
        noise.tn_dm_signal.resize(toas.size(), 0.0);
    }
    if (noise.tn_chrom_signal.size() < toas.size()) {
        noise.tn_chrom_signal.resize(toas.size(), 0.0);
    }
    const std::uint64_t postfit_flag = noise.tn_subtract_poly & 1;

    // t2fit_postfit (t2fit.C:585-618): red family, DM family, SWGP mean
    // projection, then the chromatic CM family. Each subtractTNPoly call is
    // gated by TNsubtractPoly&1 internally; param_f always solves (its
    // constant term gives nParams >= 1), DM/CM only when an element is
    // fitted (the reference's `nParams > 0 || param==param_f` guard).
    if (noise.tn_red_amp != 0 && noise.tn_red_gam != 0 && postfit_flag != 0U) {
        std::vector<std::pair<int, std::string>> fitted;
        for (int k = 0; k < kMaxFrequencyDerivatives; ++k) {
            const std::string name = "F" + std::to_string(k);
            const ParameterValue* parameter = model.find_parameter(name);
            if (parameter != nullptr && parameter->is_fitted) {
                fitted.emplace_back(k, name);
            }
        }
        subtract_tn_poly_family(model,
                                noise,
                                toas,
                                caches,
                                SubtractTnFamily::Red,
                                fitted,
                                write_diagnostics);
    }
    if (noise.tn_dm_amp != 0 && noise.tn_dm_gam != 0 && postfit_flag != 0U) {
        std::vector<std::pair<int, std::string>> fitted;
        for (int k = 0; k < 10; ++k) {
            const std::string name = k == 0 ? "DM" : "DM" + std::to_string(k);
            const ParameterValue* parameter = model.find_parameter(name);
            if (parameter != nullptr && parameter->is_fitted) {
                fitted.emplace_back(k, name);
            }
        }
        if (!fitted.empty()) {
            subtract_tn_poly_family(model,
                                    noise,
                                    toas,
                                    caches,
                                    SubtractTnFamily::Dm,
                                    fitted,
                                    write_diagnostics);
        }
    }
    if (noise.swgp_amp != 0 && noise.swgp_gam != 0) {
        subtract_swgp_mean_sw(model, toas, caches);
    }
    if (noise.tn_chrom_amp != 0 && noise.tn_chrom_gam != 0 && noise.tn_chrom_idx != 0
        && postfit_flag != 0U) {
        std::vector<std::pair<int, std::string>> fitted;
        for (int k = 0; k < 10; ++k) {
            const std::string name = k == 0 ? "CM" : "CM" + std::to_string(k);
            const ParameterValue* parameter = model.find_parameter(name);
            if (parameter != nullptr && parameter->is_fitted) {
                fitted.emplace_back(k, name);
            }
        }
        if (!fitted.empty()) {
            subtract_tn_poly_family(model,
                                    noise,
                                    toas,
                                    caches,
                                    SubtractTnFamily::Cm,
                                    fitted,
                                    write_diagnostics);
        }
    }
}

} // namespace phametron
