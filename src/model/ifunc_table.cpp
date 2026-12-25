// Tabulated-function families — see model/ifunc_table.hpp. Interpolation
// ports of ifunc.C (the masked basis, the sum and sinc helpers), the
// residual/phase injections (formResiduals.C:1592-1637, dm_delays.C:198,
// get_obsCoord.C:243-310) and the table parsers (readParfile.C:1097-1230,
// 1547-1620).

#include "phametron/model/ifunc_table.hpp"

#include "internal/log_macros.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <array>
#include <cmath>
#include <cstdlib>
#include <sstream>

namespace phametron {

namespace {

constexpr long double kPiL = 3.14159265358979323851280895940626L;

} // namespace

// TimingModel accessors (defined in timing_model.cpp).
IfuncState& ifunc_state(TimingModel& model);
const IfuncState& ifunc_state(const TimingModel& model);
DmoffsState& dmoffs_state(TimingModel& model);
const DmoffsState& dmoffs_state(const TimingModel& model);
TelOffsetsState& tel_offsets_state(TimingModel& model);
const TelOffsetsState& tel_offsets_state(const TimingModel& model);

double ifunc_basis(const std::vector<long_double>& mjd,
                   long double t,
                   std::size_t n,
                   std::size_t k)
{
    // Masked variant: yoffs[k] = 1, all others 0 (ifunc.C:22-32).
    std::vector<long double> mask(n, 0.0L);
    if (k < n) {
        mask[k] = 1.0L;
    }
    return ifunc_sum(mjd, mask, t, n);
}

double ifunc_sum(const std::vector<long_double>& mjd,
                 const std::vector<long_double>& v,
                 long double t,
                 std::size_t n)
{
    if (n == 0) {
        return 0.0;
    }
    const auto tmjd = static_cast<double>(t);
    if (tmjd < static_cast<double>(mjd[0])) {
        return static_cast<double>(v[0]); // before the first point
    }
    if (tmjd >= static_cast<double>(mjd[n - 1])) {
        return static_cast<double>(v[n - 1]); // after the last point
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        if (tmjd >= static_cast<double>(mjd[i])
            && tmjd < static_cast<double>(mjd[i + 1])) {
            const double x1 = static_cast<double>(mjd[i]);
            const double x2 = static_cast<double>(mjd[i + 1]);
            const double x = (tmjd - x1) / (x2 - x1);
            const double y1 = static_cast<double>(v[i]);
            const double y2 = static_cast<double>(v[i + 1]);
            return (y2 - y1) * x + y1;
        }
    }
    return 0.0;
}

double sinfunc(const std::vector<long_double>& t, long double bat, std::size_t k)
{
    if (k >= t.size() || t.size() < 2) {
        return 0.0;
    }
    const double dt = static_cast<double>(bat - t[k]);
    const double tt = M_PI / static_cast<double>(t[1] - t[0]) * dt;
    return tt == 0 ? 1.0 : std::sin(tt) / tt;
}

long_double ifunc_component_phase(const TimingModel& model,
                                  const ToaInput& toa,
                                  const ToaCache& cache)
{
    const IfuncState& table = ifunc_state(model);
    if (table.t.size() < 2 || table.v.empty()) {
        return 0.0L;
    }
    const ParameterValue* gate = model.find_parameter("IFUNC");
    if (gate == nullptr || !gate->is_set) {
        return 0.0L;
    }
    const long double f0 = model.numeric_or("F0", 0.0L);
    const int mode = static_cast<int>(gate->value);
    long double t1 = 0.0L;
    const std::size_t n = std::min(table.t.size(), table.v.size());
    if (mode == 1) { // sinc (formResiduals.C:1597-1613)
        const long double speriod = table.t[1] - table.t[0];
        for (std::size_t k = 0; k < n; ++k) {
            const long double dt = cache.barycentric_arrival_time.days - table.t[k];
            const long double tt = kPiL / speriod * dt;
            t1 += table.v[k] * (tt == 0.0L ? 1.0L : std::sin(tt) / tt);
        }
    } else if (mode == 2) { // linear (formResiduals.C:1616-1619; argument sat)
        t1 = ifunc_sum(table.t, table.v, toa.site_arrival_time.days, n);
    } else if (mode == 0) { // step: last V[k] with T[k] <= sat
        for (std::size_t k = 0; k + 1 < n; ++k) {
            if (static_cast<double>(toa.site_arrival_time.days)
                >= static_cast<double>(table.t[k])) {
                t1 = table.v[k];
                break;
            }
        }
    }
    return f0 * t1;
}

long_double IfuncComponent::phase(const TimingContext& ctx) const
{
    return ifunc_component_phase(ctx.model, ctx.input, ctx.cache);
}

long_double ClockOffsComponent::phase(const TimingContext& ctx) const
{
    // formResiduals.C:1584-1595: gated on param_clk_offs.paramSet[0]; the
    // first table interval [T[j], T[j+1]) containing the BAT contributes
    // clk_offsV[j] * F0 (double value * long-double F0).
    const IfuncState& table = ctx.model.clk_offs_table();
    if (table.t.size() < 2) {
        return 0.0L;
    }
    const ParameterValue* gate = ctx.model.find_parameter("CLK_OFFS");
    if (gate == nullptr || !gate->is_set) {
        return 0.0L;
    }
    const long double f0 = ctx.model.numeric_or("F0", 0.0L);
    const long double bbat = ctx.cache.barycentric_arrival_time.days;
    const std::size_t n = std::min(table.t.size(), table.v.size());
    for (std::size_t j = 0; j + 1 < n; ++j) {
        if (bbat >= table.t[j] && bbat < table.t[j + 1]) {
            return static_cast<long double>(table.v[j]) * f0;
        }
    }
    return 0.0L;
}

double dmmodel_offset_value(const TimingModel& model, double sat_days)
{
    const DmoffsState& table = dmoffs_state(model);
    if (table.dm_mjd.empty()) {
        return 0.0;
    }
    return ifunc_sum(table.dm_mjd, table.dm, sat_days, table.dm.size());
}

void tel_offset_values(const TimingModel& model,
                       double sat_days,
                       double& dx,
                       double& dy,
                       double& dz)
{
    const TelOffsetsState& tables = tel_offsets_state(model);
    dx = dy = dz = 0.0;
    // get_obsCoord.C:243-270 (satellite branch): per axis, the bracketing
    // interval gives the linear interpolation m*sat+c for selector 0/1;
    // selector mode 2 takes the LEFT value; any other selector leaves the
    // offset at zero (the reference's `ival = 0.0` fall-through). The values
    // are added raw to observatory_earth (light seconds).
    auto axis_value = [&](const TelOffsetAxis& axis, const ParameterValue* selector) {
        if (axis.t.size() < 2) {
            return 0.0;
        }
        for (std::size_t k = 0; k + 1 < axis.t.size(); ++k) {
            if (sat_days >= static_cast<double>(axis.t[k])
                && sat_days < static_cast<double>(axis.t[k + 1])) {
                const double m = static_cast<double>(axis.v[k] - axis.v[k + 1])
                                 / static_cast<double>(axis.t[k] - axis.t[k + 1]);
                const double c =
                    static_cast<double>(axis.v[k]) - m * static_cast<double>(axis.t[k]);
                const int mode =
                    selector != nullptr ? static_cast<int>(selector->value) : 0;
                if (mode == 2) {
                    return static_cast<double>(axis.v[k]);
                }
                if (mode == 0 || mode == 1) {
                    return m * sat_days + c;
                }
                return 0.0;
            }
        }
        return 0.0;
    };
    dx = axis_value(tables.dx, model.find_parameter("TEL_DX"));
    dy = axis_value(tables.dy, model.find_parameter("TEL_DY"));
    dz = axis_value(tables.dz, model.find_parameter("TEL_DZ"));
}

void tel_offset_earth_ssb(const TimingModel& model,
                          double sat_days,
                          double& dx,
                          double& dy,
                          double& dz)
{
    const TelOffsetsState& tables = tel_offsets_state(model);
    dx = dy = dz = 0.0;
    // readEphemeris.C:402-450: always the linear interpolation m*sat+c
    // (no selector mode check in this copy), raw light seconds.
    auto axis_value = [sat_days](const TelOffsetAxis& axis) {
        if (axis.t.size() < 2) {
            return 0.0;
        }
        for (std::size_t k = 0; k + 1 < axis.t.size(); ++k) {
            if (sat_days >= static_cast<double>(axis.t[k])
                && sat_days < static_cast<double>(axis.t[k + 1])) {
                const double m = static_cast<double>(axis.v[k] - axis.v[k + 1])
                                 / static_cast<double>(axis.t[k] - axis.t[k + 1]);
                const double c =
                    static_cast<double>(axis.v[k]) - m * static_cast<double>(axis.t[k]);
                return m * sat_days + c;
            }
        }
        return 0.0;
    };
    dx = axis_value(tables.dx);
    dy = axis_value(tables.dy);
    dz = axis_value(tables.dz);
}

void register_ifunc_table_descriptors(ParameterRegistry& registry)
{
    ParameterDescriptor d;
    d.name = "DMMODEL";
    d.units = "\"\"";
    d.description = "DM-offset table gate (value = episode count or 'DM' link)";
    d.apply = [](TimingModel& model, const ParsedParLine& line) {
        ParameterValue value;
        value.name = "DMMODEL";
        // The value may be a number or the literal DM link (readParfile.C:
        // 2831-2846: `DMMODEL DM [fit]` links the table mean to DM —
        // resolve_parameter_links copies DM into the gate value).
        if (normalize_param_name(line.value_text) == "DM") {
            value.value = 0;
            value.text = "DM";
        } else {
            try {
                value.value = parse_number_strict(line.value_text, "DMMODEL");
                value.text.clear();
            } catch (const Error&) {
                value.value = 0;
                value.text = line.value_text;
            }
        }
        value.is_set = true;
        value.is_fitted = line.fit_flag == 1;
        value.is_global_fit = line.fit_flag == 2;
        model.set_parameter(std::move(value));
        // readParfile.C:1161-1162: the DMMODEL line resets both tables.
        dmoffs_state(model) = DmoffsState{};
    };
    registry.add(std::move(d));

    // --- TELX/TELY/TELZ telescope-position Taylor parameters ---------------
    // t2FitFunc_telPos: 4 Maclaurin terms per axis; shortlabels TELX, TELX1,
    // TELX2, TELX3 (the bare name is term 0). Values are lt-s / day^order.
    auto add_tel_axis = [&registry](const char* base, const char* description) {
        for (int k = 0; k < 4; ++k) {
            ParameterDescriptor td;
            td.name = std::string(base) + (k == 0 ? "" : std::to_string(k));
            td.units = "lt-s/day^" + std::to_string(k);
            td.description = description;
            td.apply = [](TimingModel& model, const ParsedParLine& line) {
                ParameterValue value;
                value.name = normalize_param_name(line.name);
                value.value = parse_number_strict(line.value_text, value.name + " value");
                value.is_set = true;
                value.is_fitted = line.fit_flag == 1;
                value.is_global_fit = line.fit_flag == 2;
                model.set_parameter(std::move(value));
            };
            registry.add(std::move(td));
        }
    };
    add_tel_axis("TELX", "Telescope X position (lt-s) Taylor term");
    add_tel_axis("TELY", "Telescope Y position (lt-s) Taylor term");
    add_tel_axis("TELZ", "Telescope Z position (lt-s) Taylor term");

    {
        // TELEPOCH: epoch of the TELX/TELY/TELZ Maclaurin expansion.
        ParameterDescriptor td;
        td.name = "TELEPOCH";
        td.units = "MJD";
        td.description = "Epoch of the telescope-position Taylor expansion";
        td.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "TELEPOCH";
            value.value = parse_number_strict(line.value_text, "TELEPOCH value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(td));
    }
    // TEL_DX/TEL_DY/TEL_DZ: interpolation selector for the TEL_DX<n> tables
    // (value 0/1 linear, 2 left-value, -1 the special STL_FBAT basis) and
    // the fit gate of the telescope-offset columns. STEL_DX/DY/DZ are the
    // readParfile aliases (they set the same parameter).
    auto add_tel_selector = [&registry](const char* name, const char* alias) {
        ParameterDescriptor td;
        td.name = name;
        td.aliases = { alias };
        td.units = "";
        td.description = "Telescope offset interpolation selector / fit gate";
        td.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value =
                parse_number_strict(line.value_text, std::string(name) + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(td));
    };
    add_tel_selector("TEL_DX", "STEL_DX");
    add_tel_selector("TEL_DY", "STEL_DY");
    add_tel_selector("TEL_DZ", "STEL_DZ");

    // STEL_CLK_OFFS (readValue into param_clk_offs, readParfile.C:576-577):
    // the gate of the clock-offset table phase term. The reference's outpar
    // echoes it under the param shortlabel "CLK_OFFS" (initialise.C:392),
    // so the descriptor carries that canonical name.
    {
        ParameterDescriptor td;
        td.name = "CLK_OFFS";
        td.aliases = { "STEL_CLK_OFFS" };
        td.units = "";
        td.description = "Satellite clock-offset table gate (STEL_CLK_OFFS)";
        td.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "CLK_OFFS";
            value.value = parse_number_strict(line.value_text, "CLK_OFFS value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(td));
    }
    // TEL_VX/VY/VZ and TEL_X0/Y0/Z0 (readParfile.C:591-607): parsed and
    // stored by the reference with logerr("parameter '%s' not used") — no
    // consumer anywhere in its sources (dead parameters, kept for outpar
    // round-trip only).
    for (const char* name :
         { "TEL_VX", "TEL_VY", "TEL_VZ", "TEL_X0", "TEL_Y0", "TEL_Z0" }) {
        ParameterDescriptor td;
        td.name = name;
        td.units = name[4] == 'V' ? "km/s" : "km";
        td.description = std::string(name)
                         + " (accepted and stored; the reference logs 'not "
                           "used' and never reads it)";
        td.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value =
                parse_number_strict(line.value_text, std::string(name) + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(td));
    }

    // ORBIFUNC: written by SORBIFUNC (readParfile.C:574, readValue into
    // param_orbifunc). TEMPO2 outpar echoes `ORBIFUNC <val>` in the generic
    // parameter loop; reading that line back hits the ORBIFUNC table branch
    // in the reference (strstr), so here it is a plain numeric selector
    // descriptor that reconstructs the SORBIFUNC gate state.
    {
        ParameterDescriptor td;
        td.name = "ORBIFUNC";
        td.units = "";
        td.description = "ELL1 orbital-phase table interpolation selector (SORBIFUNC)";
        td.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "ORBIFUNC";
            value.value = parse_number_strict(line.value_text, "ORBIFUNC value");
            value.is_set = true;
            value.is_fitted = line.fit_flag > 0;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(td));
    }
}

bool apply_table_line(const std::string& upper_name,
                      const std::string& raw_line,
                      TimingModel& model)
{
    std::istringstream stream(raw_line);
    std::string keyword;

    // IFUNC<n> (glued; sscanf str+5): T V E.
    if (upper_name.rfind("IFUNC", 0) == 0 && upper_name.size() > 5
        && upper_name.compare(0, 7, "IFUNC_C") != 0) {
        const int number = std::atoi(upper_name.c_str() + 5);
        if (number < 1) {
            return false;
        }
        IfuncState& table = ifunc_state(model);
        double t = 0, v = 0, e = 0;
        stream >> keyword >> t >> v >> e;
        if (table.t.size() < static_cast<std::size_t>(number)) {
            table.t.resize(static_cast<std::size_t>(number), 0.0L);
            table.v.resize(static_cast<std::size_t>(number), 0.0L);
            table.e.resize(static_cast<std::size_t>(number), 0.0L);
            table.weights.resize(static_cast<std::size_t>(number), 1.0L);
        }
        table.t[static_cast<std::size_t>(number) - 1] = t;
        table.v[static_cast<std::size_t>(number) - 1] = v;
        table.e[static_cast<std::size_t>(number) - 1] = e;
        table.weights[static_cast<std::size_t>(number) - 1] = 1.0L;
        return true;
    }

    // DMOFF: fills both tables (CM = 0); _DM/_CM: one table each.
    if (upper_name == "DMOFF" || upper_name == "_DM" || upper_name == "_CM") {
        DmoffsState& tables = dmoffs_state(model);
        double t = 0, v = 0, e = 0;
        stream >> keyword >> t >> v >> e;
        if (upper_name != "_CM") {
            tables.dm_mjd.push_back(t);
            tables.dm.push_back(v);
            tables.e_dm.push_back(0.0L); // readParfile stores 0 (the file
                                         // err lands in the CM slot)
            tables.dm_weights.push_back(1.0L);
        }
        if (upper_name != "_DM") {
            tables.cm_mjd.push_back(t);
            tables.cm.push_back(upper_name == "DMOFF" ? 0.0L : v);
            tables.e_cm.push_back(upper_name == "DMOFF" ? 0.0L : e);
            tables.cm_weights.push_back(1.0L);
        }
        return true;
    }

    // TEL_DX<n> / TEL_DY<n> / TEL_DZ<n> (glued): T V E.
    const std::pair<const char*, int> axes[] = { { "TEL_DX", 0 },
                                                 { "TEL_DY", 1 },
                                                 { "TEL_DZ", 2 } };
    for (const auto& axis_pair : axes) {
        const std::string prefix = axis_pair.first;
        const int axis_index = axis_pair.second;
        if (upper_name.rfind(prefix, 0) == 0 && upper_name.size() > prefix.size()
            && upper_name.find_first_not_of("0123456789", prefix.size())
                   == std::string::npos) {
            const int number = std::atoi(upper_name.c_str() + prefix.size());
            if (number < 1) {
                return true;
            }
            TelOffsetsState& tables = tel_offsets_state(model);
            TelOffsetAxis& axis = axis_index == 0   ? tables.dx
                                  : axis_index == 1 ? tables.dy
                                                    : tables.dz;
            double t = 0, v = 0, e = 0;
            stream >> keyword >> t >> v >> e;
            if (axis.t.size() < static_cast<std::size_t>(number)) {
                axis.t.resize(static_cast<std::size_t>(number), 0.0L);
                axis.v.resize(static_cast<std::size_t>(number), 0.0L);
                axis.e.resize(static_cast<std::size_t>(number), 0.0L);
            }
            axis.t[static_cast<std::size_t>(number) - 1] = t;
            axis.v[static_cast<std::size_t>(number) - 1] = v;
            axis.e[static_cast<std::size_t>(number) - 1] = e;
            return true;
        }
    }
    return false;
}

bool apply_clk_offs_line(const std::string& upper_name,
                         const std::string& raw_line,
                         TimingModel& model)
{
    // STEL_CLK_OFFS<n> / TEL_CLK_OFFS<n> rows (readParfile.C:1579-1589,
    // strstr match + sscanf(str+12)): T V E into clk_offsT/V/E,
    // clkOffsN = max n. The reference's offset-12 index only works for the
    // 12-character "TEL_CLK_OFFS<n>" spelling — for "STEL_CLK_OFFS<n>" the
    // sscanf lands on the trailing 'S', fails, and writes the row through
    // an UNINITIALIZED index (the reference segfaults on such pars, as
    // observed on this machine). phametron parses both spellings by intent
    // and does not replicate the crash.
    const bool is_stel =
        upper_name.rfind("STEL_CLK_OFFS", 0) == 0 && upper_name != "STEL_CLK_OFFS";
    const bool is_tel =
        upper_name.rfind("TEL_CLK_OFFS", 0) == 0 && upper_name != "TEL_CLK_OFFS";
    if (is_stel || is_tel) {
        const std::size_t index_offset = is_stel ? 13 : 12;
        if (upper_name.size() <= index_offset) {
            return false;
        }
        const int number = std::atoi(upper_name.c_str() + index_offset);
        if (number < 1) {
            return false;
        }
        std::istringstream stream(raw_line);
        std::string keyword;
        double t = 0, v = 0, e = 0;
        stream >> keyword >> t >> v >> e;
        IfuncState& table = model.clk_offs_table();
        if (table.t.size() < static_cast<std::size_t>(number)) {
            table.t.resize(static_cast<std::size_t>(number), 0.0L);
            table.v.resize(static_cast<std::size_t>(number), 0.0L);
            table.e.resize(static_cast<std::size_t>(number), 0.0L);
        }
        table.t[static_cast<std::size_t>(number) - 1] = t;
        table.v[static_cast<std::size_t>(number) - 1] = v;
        table.e[static_cast<std::size_t>(number) - 1] = e;
        return true;
    }
    // TEL_VX<n>/TEL_VY<n>/TEL_VZ<n> velocity rows (readParfile.C:1598-1650):
    // stored into telDX_vel with no consumer anywhere — accept and drop.
    for (const char* prefix : { "TEL_VX", "TEL_VY", "TEL_VZ" }) {
        if (upper_name.rfind(prefix, 0) == 0 && upper_name.size() > 6
            && upper_name.find_first_not_of("0123456789", 6) == std::string::npos) {
            return true;
        }
    }
    return false;
}

} // namespace phametron
