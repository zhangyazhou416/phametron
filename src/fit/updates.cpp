// Parameter update functions — ports of the TEMPO2 t2UpdateFunc_* family.
// Each converts a solved scaled-variable delta back to physical parameter
// units and applies it to the model.

#include "phametron/fit/fit_columns.hpp"
#include "phametron/fit/fitter.hpp"
#include "phametron/model/glitch.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"

#include <algorithm>
#include <cmath>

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

void apply_parameter_updates(TimingModel& model,
                             const DesignMatrix& design,
                             const FitSolution& solution)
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
        if (name == "DM") {
            // t2UpdateFunc_simpleAdd.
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
            if (binary_name == "DDH" || binary_name == "ELL1H") {
                // updateDDH/updateELL1H: simple additions for all supported
                // parameters (H3/H4/STIG/NHARM included).
                add_value(model, name, val, err);
                continue;
            }
            if (binary_name == "DDGR") {
                // updateDDGR: simple additions (MTOT/M2 drive everything).
                add_value(model, name, val, err);
                continue;
            }
            if (binary_name == "DDK") {
                // updateDDK: simple additions for the Kopeikin set.
                add_value(model, name, val, err);
                continue;
            }
            PHAMETRON_THROW(ParFileError,
                            "no update support for binary model '{}'",
                            binary_name);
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
}

} // namespace phametron
