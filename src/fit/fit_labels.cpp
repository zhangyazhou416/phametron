// Reference matrix_plug.C getLabel() display names — see fit_labels.hpp.

#include "phametron/fit/fit_labels.hpp"

#include "phametron/model/timing_model.hpp"

#include <cstdio>
#include <map>
#include <string>

namespace phametron {

namespace {

std::string format_int(const char* fmt, int value)
{
    char buffer[128];
    std::snprintf(buffer, sizeof(buffer), fmt, value);
    return buffer;
}

} // namespace

/// Reference getLabel() display name for a matrix column (TEMPO2
/// matrix_plug.C): YOFF, JUMP_<n>, _DM_/_CM_<mjd>, or the parameter's
/// shortlabel with the reference's array/fallback conventions.
std::string reference_display_label(const phametron::TimingModel& model,
                                    const std::string& enum_label,
                                    int counter)
{
    if (enum_label == "param_ZERO") {
        return "YOFF";
    }
    if (enum_label == "param_JUMP") {
        return "JUMP_" + std::to_string(counter);
    }
    if (enum_label == "param_FDJUMP") {
        return "FDJUMP_" + std::to_string(counter);
    }
    if (enum_label == "param_dmmodel") {
        const phametron::DmoffsState& table = model.dmoffs_table();
        if (counter >= 0 && static_cast<std::size_t>(counter) < table.dm_mjd.size()) {
            char buffer[64];
            std::snprintf(
                buffer,
                sizeof(buffer),
                "_DM_%.1f",
                static_cast<double>(table.dm_mjd[static_cast<std::size_t>(counter)]));
            return buffer;
        }
        const int cm_index = counter - static_cast<int>(table.dm_mjd.size());
        if (cm_index >= 0 && static_cast<std::size_t>(cm_index) < table.cm_mjd.size()) {
            char buffer[64];
            std::snprintf(
                buffer,
                sizeof(buffer),
                "_CM_%.1f",
                static_cast<double>(table.cm_mjd[static_cast<std::size_t>(cm_index)]));
            return buffer;
        }
        return "DMMODEL";
    }
    const std::string name =
        enum_label.rfind("param_", 0) == 0 ? enum_label.substr(6) : enum_label;
    if (name == "f") {
        return "F" + std::to_string(counter);
    }
    if (name == "fb") {
        return "FB" + std::to_string(counter);
    }
    if (name == "dm") {
        return counter == 0 ? "DM" : "DM" + std::to_string(counter);
    }
    if (name == "cm") {
        return counter == 0 ? "CM" : "CM" + std::to_string(counter);
    }
    if (name == "fd") {
        return "FD" + std::to_string(counter + 1);
    }
    if (name == "dmx") {
        return format_int("DMX_%04d", counter + 1);
    }
    if (name == "chromx") {
        return format_int("CHROMX_%04d", counter + 1);
    }
    if (name == "sx") {
        return format_int("SX_%04d", counter + 1);
    }
    if (name == "dmassplanet") {
        return "DMASSPLANET" + std::to_string(counter + 1);
    }
    if (name == "dphaseplanet") {
        return "DPHASEPLANET" + std::to_string(counter + 1);
    }
    if (name == "bpjep" || name == "bpjph" || name == "bpja1" || name == "bpjec"
        || name == "bpjom" || name == "bpjpb") {
        std::string base;
        if (name == "bpjep")
            base = "BPJEP_";
        else if (name == "bpjph")
            base = "BPJPH_";
        else if (name == "bpja1")
            base = "BPJA1_";
        else if (name == "bpjec")
            base = "BPJEC_";
        else if (name == "bpjom")
            base = "BPJOM_";
        else
            base = "BPJPB_";
        return base + std::to_string(counter + 1);
    }
    {
        const std::map<std::string, std::string> glitch = {
            { "glep", "GLEP_" },   { "glph", "GLPH_" },
            { "glf0", "GLF0_" },   { "glf1", "GLF1_" },
            { "glf2", "GLF2_" },   { "glf0d", "GLF0D_" },
            { "gltd", "GLTD_" },   { "glf0d2", "GLF0D2_" },
            { "gltd2", "GLTD2_" }, { "glf0d3", "GLF0D3_" },
            { "gltd3", "GLTD3_" }, { "stateSwitchT", "SWITCH_" },
        };
        const auto it = glitch.find(name);
        if (it != glitch.end()) {
            return it->second + std::to_string(counter + 1);
        }
        const std::map<std::string, std::string> event = {
            { "expep", "EXPEP_" },
            { "expph", "EXPPH_" },
            { "exptau", "EXPTAU_" },
            { "expindex", "EXPINDEX_" },
            { "gausep", "GAUSEP_" },
            { "gausamp", "GAUSAMP_" },
            { "gaussig", "GAUSSIG_" },
            { "gausindex", "GAUSINDEX_" },
            { "nudot_epoch", "NUDOT_EPOCH_" },
            { "nudot_amp", "NUDOT_AMP_" },
            { "nudot_transition_time", "NUDOT_TIME_" },
        };
        const auto eit = event.find(name);
        if (eit != event.end()) {
            return eit->second + std::to_string(counter + 1);
        }
    }
    if (name == "t0" || name == "pb" || name == "ecc" || name == "om" || name == "a1"
        || name == "a1dot" || name == "a2dot" || name == "pbdot") {
        static const std::map<std::string, std::string> base = {
            { "t0", "T0" },       { "pb", "PB" },       { "ecc", "ECC" },
            { "om", "OM" },       { "a1", "A1" },       { "a1dot", "XDOT" },
            { "a2dot", "X2DOT" }, { "pbdot", "PBDOT" },
        };
        const std::string& b = base.at(name);
        return counter == 0 ? b : b + "_" + std::to_string(counter + 1);
    }
    if (name == "gwm_amp") {
        return counter == 0 ? "GWM_AMP" : (counter == 1 ? "GWM_AMP_2" : "");
    }
    if (name == "gwcs_amp") {
        return counter == 0 ? "GWCS_AMP1" : (counter == 1 ? "GWCS_AMP2" : "");
    }
    if (name == "gwb_amp") {
        return counter == 0 ? "GWB_AMP" : (counter == 1 ? "GWB_AMP_2" : "");
    }
    if (name == "raj" || name == "decj" || name == "tel_dx" || name == "tel_dy"
        || name == "tel_dz" || name == "gwecc") {
        static const std::map<std::string, std::string> base = {
            { "raj", "RAJ" },       { "decj", "DECJ" },     { "tel_dx", "TEL_DX" },
            { "tel_dy", "TEL_DY" }, { "tel_dz", "TEL_DZ" }, { "gwecc", "GWECC_AMP" },
        };
        return counter == 0 ? base.at(name) : "";
    }
    if (name == "telx" || name == "tely" || name == "telz") {
        const std::string base =
            name == "telx" ? "TELX" : (name == "tely" ? "TELY" : "TELZ");
        return counter == 0 ? base : base + std::to_string(counter);
    }
    static const std::map<std::string, std::string> kBase = {
        { "raj", "RAJ" },
        { "decj", "DECJ" },
        { "fddi", "FDDI" },
        { "fddc", "FDDC" },
        { "dm", "DM" },
        { "cm", "CM" },
        { "px", "PX" },
        { "dm_sin1yr", "DM_S1YR" },
        { "dm_cos1yr", "DM_C1YR" },
        { "daop", "IPERHARM" },
        { "pmrv", "PMRV" },
        { "tres", "TRES" },
        { "ephver", "EPHVER" },
        { "pmra", "PMRA" },
        { "pmdec", "PMDEC" },
        { "pmra2", "PMRA2" },
        { "pmdec2", "PMDEC2" },
        { "posepoch", "POSEPOCH" },
        { "waveepoch", "WAVEEPOCH" },
        { "waveepoch_dm", "WAVEEPOCHD" },
        { "gwm_amp", "GWM_AMP" },
        { "gwcs_amp", "GWCS_AMP1" },
        { "gwb_amp", "GWB_AMP" },
        { "gwecc", "GWECC_AMP" },
        { "tel_dx", "TEL_DX" },
        { "tel_dy", "TEL_DY" },
        { "tel_dz", "TEL_DZ" },
        { "tel_vx", "TEL_VX" },
        { "tel_vy", "TEL_VY" },
        { "tel_vz", "TEL_VZ" },
        { "tel_x0", "TEL_X0" },
        { "tel_y0", "TEL_Y0" },
        { "tel_z0", "TEL_Z0" },
        { "ifunc", "IFUNC" },
        { "orbifunc", "ORBIFUNC" },
        { "df1", "DF1" },
        { "clk_offs", "CLK_OFFS" },
        { "quad_ifunc_p", "QIFUNC_p" },
        { "quad_ifunc_c", "QIFUNC_c" },
        { "pepoch", "PEPOCH" },
        { "dmepoch", "DMEPOCH" },
        { "start", "START" },
        { "finish", "FINISH" },
        { "track", "TRACK" },
        { "dshk", "DSHK" },
        { "iperharm", "IPERHARM" },
        { "telx", "TELX" },
        { "tely", "TELY" },
        { "telz", "TELZ" },
        { "telEpoch", "TELEPOCH" },
        { "t0", "T0" },
        { "pb", "PB" },
        { "a1", "A1" },
        { "om", "OM" },
        { "e2dot", "E2DOT" },
        { "edot", "EDOT" },
        { "ecc", "ECC" },
        { "kom", "KOM" },
        { "kin", "KIN" },
        { "shapmax", "SHAPMAX" },
        { "m2", "M2" },
        { "mtot", "MTOT" },
        { "dr", "DR" },
        { "dth", "DTH" },
        { "a0", "A0" },
        { "b0", "B0" },
        { "bp", "BP" },
        { "bpp", "BPP" },
        { "dtheta", "DTHETA" },
        { "sini", "SINI" },
        { "h3", "H3" },
        { "stig", "STIG" },
        { "h4", "H4" },
        { "nharm", "NHARM" },
        { "gamma", "GAMMA" },
        { "pbdot", "PBDOT" },
        { "pb2dot", "PB2DOT" },
        { "xpbdot", "XPBDOT" },
        { "a1dot", "XDOT" },
        { "a2dot", "X2DOT" },
        { "xomdot", "XOMDOT" },
        { "afac", "AFAC" },
        { "omdot", "OMDOT" },
        { "om2dot", "OM2DOT" },
        { "orbpx", "ORBPX" },
        { "tasc", "TASC" },
        { "eps1", "EPS1" },
        { "eps1dot", "EPS1DOT" },
        { "eps2", "EPS2" },
        { "eps2dot", "EPS2DOT" },
        { "tzrmjd", "TZRMJD" },
        { "tzrfrq", "TZRFRQ" },
        { "tspan", "TSPAN" },
        { "brake", "BRAKE" },
        { "ne_sw", "NE_SW" },
        { "ne_sw_sin", "NE_SW_SIN" },
        { "ne_sw_ifunc", "NE_SW_IFUNC" },
        { "wave_om", "WAVE_OM" },
        { "wave_dm", "WAVE_DM" },
        { "quad_om", "QUAD_OM" },
        { "dmmodel", "DMMODEL" },
        { "gwsingle", "GW_OMEGA" },
    };
    const auto it = kBase.find(name);
    if (it != kBase.end()) {
        return counter == 0 ? it->second : it->second + "_" + std::to_string(counter);
    }
    // Parameters whose reference shortlabel is never initialised (noise
    // families, shapevent, etc.): aSize is 1, so counter 0 prints an empty
    // label and counters >= 1 fall back to shortlabel[0]_<counter> ("_1").
    return counter == 0 ? "" : "_" + std::to_string(counter);
}

} // namespace phametron
