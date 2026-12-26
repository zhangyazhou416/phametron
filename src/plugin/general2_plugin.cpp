// TEMPO2 general2 output plugin, ported to the pure-C plugin ABI.
//
// Reference: plugin/general2_plug.C. Implements the template language
// ({resPre}/{resPost} style tokens, FORMAT/TAB/SUB1/ERRMULT/NULL escapes,
// -s/-file/-outfile arguments) over the extended plugin snapshot. Token
// formatting follows the reference source verbatim (long double fields use
// `format`, double fields use `dformat`).

#include "builtin_plugins.hpp"

#include <cctype>
#include <cmath>
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

namespace phametron::plugin_builtins {

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDmConst = 2.41e-4;

bool iequals(const std::string& a, const char* b)
{
    const std::size_t n = std::strlen(b);
    if (a.size() != n) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::tolower(static_cast<unsigned char>(a[i]))
            != std::tolower(static_cast<unsigned char>(b[i]))) {
            return false;
        }
    }
    return true;
}

std::string upper_copy(const std::string& text)
{
    std::string out = text;
    for (char& c : out) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return out;
}

bool istarts_with(const std::string& text, const char* prefix)
{
    const std::size_t n = std::strlen(prefix);
    if (text.size() < n) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (std::tolower(static_cast<unsigned char>(text[i]))
            != std::tolower(static_cast<unsigned char>(prefix[i]))) {
            return false;
        }
    }
    return true;
}

std::string output_path(const char* output_dir, const char* filename)
{
    if (filename != nullptr && filename[0] == '/') {
        return filename;
    }
    const std::string dir =
        (output_dir != nullptr && output_dir[0] != '\0') ? output_dir : ".";
    std::string result = dir;
    if (result.back() != '/' && result.back() != '\\') {
        result.push_back('/');
    }
    result += filename != nullptr ? filename : "";
    return result;
}

template <typename T>
std::string printf_one(const std::string& format, T value)
{
    char buffer[1024];
    int needed = std::snprintf(buffer, sizeof(buffer), format.c_str(), value);
    if (needed < 0) {
        return std::string();
    }
    if (static_cast<std::size_t>(needed) < sizeof(buffer)) {
        return std::string(buffer, static_cast<std::size_t>(needed));
    }
    std::string large(static_cast<std::size_t>(needed) + 1, '\0');
    std::snprintf(large.data(), large.size(), format.c_str(), value);
    return large.substr(0, static_cast<std::size_t>(needed));
}

class Writer
{
public:
    Writer(std::FILE* file, bool owns) : file_(file), owns_(owns) {}

    void put(char c) { std::fputc(c, file_); }
    void put(const std::string& text)
    {
        if (!text.empty()) {
            std::fwrite(text.data(), 1, text.size(), file_);
        }
    }
    void close()
    {
        if (owns_ && file_ != nullptr) {
            std::fclose(file_);
        }
        file_ = nullptr;
        owns_ = false;
    }

private:
    std::FILE* file_ = nullptr;
    bool owns_ = false;
};

struct TemplateState {
    double err_mult = 1.0;
    std::string null_string = "*";
    std::string format = "%.20Lg";
    std::string dformat = "%.20lg";
    int rad = 0;
};

const pham_toa_extras_v1* extras_of(const pham_dataset_v1* dataset)
{
    if (dataset == nullptr || dataset->struct_size < sizeof(pham_dataset_v1)) {
        return nullptr;
    }
    const pham_toa_extras_v1* extras = dataset->extras;
    if (extras == nullptr
        || extras->struct_size < static_cast<uint32_t>(sizeof(pham_toa_extras_v1))) {
        return nullptr;
    }
    return extras;
}

bool query_parameter(const pham_host_v1* host, const char* name, pham_parameter_v1& out)
{
    out = pham_parameter_v1{};
    if (host == nullptr || host->get_parameter == nullptr) {
        return false;
    }
    return host->get_parameter(host->parameter_user_data, name, &out) != 0;
}

struct Context {
    const pham_host_v1* host = nullptr;
    const pham_dataset_v1* dataset = nullptr;
    const pham_toa_extras_v1* extras = nullptr;
    TemplateState state;
    Writer* writer = nullptr;
    bool failed = false;

    pham_parameter_v1 f0;
    pham_parameter_v1 pepoch;
    pham_parameter_v1 pb;
    pham_parameter_v1 t0;
    pham_parameter_v1 tasc;
    pham_parameter_v1 pbdot;
    pham_parameter_v1 omdot;
    double pulsar_position[3] = { 0.0, 0.0, 0.0 };
    double pulsar_velocity[3] = { 0.0, 0.0, 0.0 };
    bool have_pulsar_state = false;

    double d_at(const double* values, uint32_t i, double fallback = 0.0) const
    {
        return values != nullptr ? values[i] : fallback;
    }
    double vec_at(const double* values, uint32_t i, int component) const
    {
        if (values == nullptr) {
            return 0.0;
        }
        return values[static_cast<std::size_t>(i) * 3
                      + static_cast<std::size_t>(component)];
    }
    long double
    ld_at(const long double* values, uint32_t i, long double fallback = 0.0L) const
    {
        return values != nullptr ? values[i] : fallback;
    }
    uint32_t n() const { return dataset != nullptr ? dataset->n_toas : 0; }
    uint32_t flag_begin(uint32_t i) const
    {
        if (extras == nullptr || extras->flag_offsets == nullptr) {
            return 0;
        }
        return extras->flag_offsets[i];
    }
    uint32_t flag_end(uint32_t i) const
    {
        if (extras == nullptr || extras->flag_offsets == nullptr) {
            return 0;
        }
        return extras->flag_offsets[i + 1];
    }
    uint32_t clock_begin(uint32_t i) const
    {
        if (extras == nullptr || extras->clock_step_offsets == nullptr) {
            return 0;
        }
        return extras->clock_step_offsets[i];
    }
    uint32_t clock_end(uint32_t i) const
    {
        if (extras == nullptr || extras->clock_step_offsets == nullptr) {
            return 0;
        }
        return extras->clock_step_offsets[i + 1];
    }
    double clock_step(uint32_t i, uint32_t step) const
    {
        if (extras == nullptr || extras->clock_step_corrections == nullptr) {
            return 0.0;
        }
        const uint32_t begin = clock_begin(i);
        const uint32_t end = clock_end(i);
        return begin + step < end ? extras->clock_step_corrections[begin + step] : 0.0;
    }
    double clock_total(uint32_t i) const
    {
        if (extras != nullptr && extras->clock_correction_seconds != nullptr) {
            return extras->clock_correction_seconds[i];
        }
        double total = 0.0;
        if (extras != nullptr && extras->clock_step_corrections != nullptr) {
            for (uint32_t k = clock_begin(i); k < clock_end(i); ++k) {
                total += extras->clock_step_corrections[k];
            }
        }
        return total;
    }
    std::string clock_chain(uint32_t i) const
    {
        std::string chain = (dataset != nullptr && dataset->sites != nullptr
                             && dataset->sites[i] != nullptr)
                                ? dataset->sites[i]
                                : "";
        if (extras != nullptr && extras->clock_step_corrects_to != nullptr) {
            for (uint32_t k = clock_begin(i); k < clock_end(i); ++k) {
                const char* to = extras->clock_step_corrects_to[k];
                chain += "->";
                if (to != nullptr) {
                    chain += to;
                }
            }
        }
        return chain;
    }
    void ensure_pulsar_state()
    {
        if (!have_pulsar_state) {
            have_pulsar_state = true;
            if (host != nullptr && host->get_pulsar_state != nullptr) {
                host->get_pulsar_state(host->pulsar_state_user_data,
                                       pulsar_position,
                                       pulsar_velocity);
            }
        }
    }
    long double sat_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->sat_mjd : nullptr,
                     i,
                     static_cast<long double>(d_at(dataset->sat_mjd, i)));
    }
    long double bbat_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->bbat_mjd : nullptr,
                     i,
                     static_cast<long double>(d_at(dataset->bat_mjd, i)));
    }
    long double bat_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->bat_mjd : nullptr, i, bbat_ld(i));
    }
    long double residual_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->residual_seconds : nullptr,
                     i,
                     static_cast<long double>(d_at(dataset->residual_seconds, i)));
    }
    long double prefit_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->prefit_residual_seconds : nullptr,
                     i,
                     0.0L);
    }
    long double residualtn_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->residualtn_seconds : nullptr, i, 0.0L);
    }
    long double torb_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->torb_seconds : nullptr, i, 0.0L);
    }
    long double pet_ld(uint32_t i) const
    {
        if (extras != nullptr && extras->pet_mjd != nullptr) {
            return extras->pet_mjd[i];
        }
        return bbat_ld(i) - torb_ld(i) / static_cast<long double>(86400.0);
    }
    long double tt_tb_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->tt_tb_correction_seconds : nullptr,
                     i,
                     0.0L);
    }
    long double roemer_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->roemer_seconds : nullptr, i, 0.0L);
    }
    double error_us(uint32_t i) const
    {
        if (extras != nullptr && extras->error_us != nullptr) {
            return extras->error_us[i];
        }
        return d_at(dataset->error_seconds, i) * 1.0e6;
    }
    double freq_ssb_raw(uint32_t i) const
    {
        if (extras != nullptr && extras->freq_ssb_hz != nullptr) {
            return extras->freq_ssb_hz[i];
        }
        return d_at(dataset->freq_mhz, i) * 1.0e6;
    }
    long double phase_ld(uint32_t i) const
    {
        return ld_at(extras != nullptr ? extras->phase_cycles : nullptr, i, 0.0L);
    }
    long long pulse_number(uint32_t i) const
    {
        if (extras != nullptr && extras->pulse_number != nullptr) {
            return extras->pulse_number[i];
        }
        return 0;
    }

    void put_disp(const std::string& text, int& pos)
    {
        writer->put(text);
        pos += static_cast<int>(text.size());
    }
    void emit_ld(long double value, int& pos)
    {
        put_disp(printf_one(state.format, value), pos);
    }
    void emit_d(double value, int& pos)
    {
        put_disp(printf_one(state.dformat, value), pos);
    }
    void emit_raw(const std::string& text, int& pos) { put_disp(text, pos); }
};

bool handle_token(Context& ctx,
                  const std::string& var,
                  uint32_t idx,
                  int first,
                  int sub1,
                  int& pos)
{
    const uint32_t n = ctx.n();
    const auto del_at = [&ctx](uint32_t i) {
        return ctx.dataset->deleted != nullptr ? ctx.dataset->deleted[i] : 0;
    };
    const auto first_idx = [first, idx]() -> uint32_t {
        return first >= 0 ? static_cast<uint32_t>(first) : idx;
    };
    auto& w = *ctx.writer;

    if (iequals(var, "bat")) {
        ctx.emit_ld(ctx.bat_ld(idx), pos);
    } else if (iequals(var, "bbat")) {
        ctx.emit_ld(ctx.bbat_ld(idx), pos);
    } else if (iequals(var, "pet")) {
        ctx.emit_ld(ctx.pet_ld(idx), pos);
    } else if (iequals(var, "torb")) {
        ctx.emit_ld(ctx.torb_ld(idx), pos);
    } else if (iequals(var, "clock4")) {
        ctx.emit_d(ctx.clock_step(idx, 4), pos);
    } else if (iequals(var, "clock3")) {
        ctx.emit_d(ctx.clock_step(idx, 3), pos);
    } else if (iequals(var, "clock2")) {
        ctx.emit_d(ctx.clock_step(idx, 2), pos);
    } else if (iequals(var, "clock1")) {
        ctx.emit_d(ctx.clock_step(idx, 1), pos);
    } else if (iequals(var, "clock0")) {
        ctx.emit_d(ctx.clock_step(idx, 0), pos);
    } else if (iequals(var, "ut1")) {
        ctx.emit_d(static_cast<double>(ctx.ld_at(ctx.extras != nullptr
                                                     ? ctx.extras->ut1_correction_seconds
                                                     : nullptr,
                                                 idx,
                                                 0.0L)),
                   pos);
    } else if (iequals(var, "del")) {
        ctx.emit_d(static_cast<double>(del_at(idx) != 0 ? 1 : 0), pos);
    } else if (iequals(var, "einstein")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->einstein_rate : nullptr, idx),
            pos);
    } else if (iequals(var, "file")) {
        const char* archive = (ctx.extras != nullptr && ctx.extras->archive != nullptr
                               && ctx.extras->archive[idx] != nullptr)
                                  ? ctx.extras->archive[idx]
                                  : "";
        ctx.emit_raw(archive, pos);
    } else if (iequals(var, "sat")) {
        ctx.emit_ld(ctx.sat_ld(idx), pos);
    } else if (iequals(var, "solarangle") || iequals(var, "solar-theta")) {
        ctx.ensure_pulsar_state();
        double ppos[3] = { ctx.pulsar_position[0],
                           ctx.pulsar_position[1],
                           ctx.pulsar_position[2] };
        const double pospos =
            std::sqrt(ppos[0] * ppos[0] + ppos[1] * ppos[1] + ppos[2] * ppos[2]);
        if (pospos != 0.0) {
            for (int k = 0; k < 3; ++k) {
                ppos[k] /= pospos;
            }
        }
        // Reference quirk (general2_plug.C): the `solar-theta` branch
        // declares a shadowing `double sign = -1;` inside the if block, so
        // the outer sign stays +1.0 and both tokens print the same angle.
        const double sign = 1.0;
        double rsa[3];
        for (int j = 0; j < 3; ++j) {
            rsa[j] =
                sign
                * (ctx.vec_at(ctx.extras != nullptr ? ctx.extras->sun_ssb : nullptr,
                              idx,
                              j)
                   - ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr,
                                idx,
                                j)
                   - ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth
                                                      : nullptr,
                                idx,
                                j));
        }
        const double r = std::sqrt(rsa[0] * rsa[0] + rsa[1] * rsa[1] + rsa[2] * rsa[2]);
        const double ctheta =
            (ppos[0] * rsa[0] + ppos[1] * rsa[1] + ppos[2] * rsa[2]) / r;
        ctx.emit_d(std::acos(ctheta) * 180.0 / kPi, pos);
    } else if (iequals(var, "spherical_sw")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->spherical_solar_wind : nullptr,
                     idx),
            pos);
    } else if (iequals(var, "spherical_sw_dm")) {
        const double freq = ctx.freq_ssb_raw(idx);
        const double sw =
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->spherical_solar_wind : nullptr,
                     idx);
        ctx.emit_d(sw * freq * freq * kDmConst * 1.0e-12, pos);
    } else if (iequals(var, "shapiro")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->shapiro_sun_seconds : nullptr,
                     idx),
            pos);
    } else if (iequals(var, "shapiroJ") || iequals(var, "shapiroS")
               || iequals(var, "shapiroV") || iequals(var, "shapiroU")
               || iequals(var, "shapiroN")) {
        int component = 1;
        if (iequals(var, "shapiroV")) {
            component = 0;
        } else if (iequals(var, "shapiroJ")) {
            component = 1;
        } else if (iequals(var, "shapiroS")) {
            component = 2;
        } else if (iequals(var, "shapiroU")) {
            component = 3;
        } else if (iequals(var, "shapiroN")) {
            component = 4;
        }
        double value = 0.0;
        if (ctx.extras != nullptr && ctx.extras->shapiro_planet_seconds != nullptr) {
            value =
                ctx.extras->shapiro_planet_seconds[static_cast<std::size_t>(idx) * 5
                                                   + static_cast<std::size_t>(component)];
        }
        ctx.emit_d(value, pos);
    } else if (iequals(var, "roemer")) {
        ctx.emit_ld(ctx.roemer_ld(idx), pos);
    } else if (iequals(var, "flags")) {
        if (ctx.extras != nullptr && ctx.extras->flag_offsets != nullptr
            && ctx.extras->flag_names != nullptr && ctx.extras->flag_values != nullptr) {
            for (uint32_t k = ctx.flag_begin(idx); k < ctx.flag_end(idx); ++k) {
                const char* name = ctx.extras->flag_names[k];
                const char* value = ctx.extras->flag_values[k];
                std::string text;
                if (name != nullptr) {
                    if (name[0] != '-') {
                        text += "-";
                    }
                    text += name;
                }
                text += " ";
                if (value != nullptr) {
                    text += value;
                }
                text += " ";
                ctx.emit_raw(text, pos);
            }
        }
    } else if (iequals(var, "tropo")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->troposphere_seconds : nullptr,
                     idx),
            pos);
    } else if (iequals(var, "tt")) {
        ctx.emit_d(ctx.clock_total(idx), pos);
    } else if (iequals(var, "Ttt")) {
        ctx.emit_ld(ctx.sat_ld(idx)
                        + static_cast<long double>(ctx.clock_total(idx) / 86400.0),
                    pos);
    } else if (iequals(var, "t2tb")) {
        ctx.emit_ld(static_cast<long double>(ctx.clock_total(idx)) + ctx.tt_tb_ld(idx),
                    pos);
    } else if (iequals(var, "tt2tb")) {
        ctx.emit_ld(ctx.tt_tb_ld(idx), pos);
    } else if (iequals(var, "earth_ssb")) {
        const double x =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr, idx, 0);
        const double y =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr, idx, 1);
        const double z =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr, idx, 2);
        ctx.emit_d(std::sqrt(x * x + y * y + z * z), pos);
    } else if (iequals(var, "earth_ssb1") || iequals(var, "earth_ssb2")
               || iequals(var, "earth_ssb3") || iequals(var, "earth_ssb4")
               || iequals(var, "earth_ssb5") || iequals(var, "earth_ssb6")) {
        const int component = var.back() - '1';
        const double value =
            component < 3
                ? ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr,
                             idx,
                             component)
                : ctx.vec_at(ctx.extras != nullptr ? ctx.extras->earth_ssb_velocity
                                                   : nullptr,
                             idx,
                             component - 3);
        ctx.emit_d(value, pos);
    } else if (iequals(var, "sun_ssb1") || iequals(var, "sun_ssb2")
               || iequals(var, "sun_ssb3")) {
        ctx.emit_d(ctx.vec_at(ctx.extras != nullptr ? ctx.extras->sun_ssb : nullptr,
                              idx,
                              var.back() - '1'),
                   pos);
    } else if (iequals(var, "sun_earth1") || iequals(var, "sun_earth2")
               || iequals(var, "sun_earth3")) {
        ctx.emit_d(ctx.vec_at(ctx.extras != nullptr ? ctx.extras->sun_earth : nullptr,
                              idx,
                              var.back() - '1'),
                   pos);
    } else if (istarts_with(var, "d_")) {
        double value = 0.0;
        uint32_t status = 0;
        if (ctx.host != nullptr && ctx.host->get_derivative != nullptr) {
            status = ctx.host->get_derivative(ctx.host->derivative_user_data,
                                              idx,
                                              var.c_str() + 2,
                                              &value)
                         ? 1
                         : 0;
        }
        if (status == 0) {
            const std::string message =
                "general2: parameter '" + var.substr(2) + "' not found";
            if (ctx.host != nullptr && ctx.host->log != nullptr) {
                ctx.host->log(ctx.host->log_user_data,
                              PHAM_PLUGIN_LOG_ERROR,
                              message.c_str());
            }
            ctx.failed = true;
            return false;
        }
        ctx.emit_d(value, pos);
    } else if (iequals(var, "ism")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->tdis1_seconds : nullptr, idx),
            pos);
    } else if (iequals(var, "elev")) {
        ctx.ensure_pulsar_state();
        const double zx =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->zenith : nullptr, idx, 0);
        const double zy =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->zenith : nullptr, idx, 1);
        const double zz =
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->zenith : nullptr, idx, 2);
        const double norm = std::sqrt(zx * zx + zy * zy + zz * zz);
        double elevation = 0.0;
        if (norm != 0.0) {
            const double dot = zx * ctx.pulsar_position[0] + zy * ctx.pulsar_position[1]
                               + zz * ctx.pulsar_position[2];
            double ctheta = dot / norm;
            if (ctheta > 1.0) {
                ctheta = 1.0;
            } else if (ctheta < -1.0) {
                ctheta = -1.0;
            }
            elevation = std::asin(ctheta) * 180.0 / kPi;
        }
        ctx.emit_d(elevation, pos);
    } else if (iequals(var, "posPulsar")) {
        ctx.ensure_pulsar_state();
        char buffer[256];
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%f %f %f",
                      ctx.pulsar_position[0],
                      ctx.pulsar_position[1],
                      ctx.pulsar_position[2]);
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "velPulsar")) {
        ctx.ensure_pulsar_state();
        char buffer[256];
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%f %f %f",
                      ctx.pulsar_velocity[0],
                      ctx.pulsar_velocity[1],
                      ctx.pulsar_velocity[2]);
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "siteVel0") || iequals(var, "siteVel1")
               || iequals(var, "siteVel2")) {
        char buffer[128];
        std::snprintf(
            buffer,
            sizeof(buffer),
            "%f",
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr,
                       idx,
                       var.back() - '0'));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "posTel")) {
        char buffer[256];
        std::snprintf(
            buffer,
            sizeof(buffer),
            "%f %f %f",
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth : nullptr,
                       idx,
                       0),
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth : nullptr,
                       idx,
                       1),
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth : nullptr,
                       idx,
                       2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "dtCOE")) {
        ctx.ensure_pulsar_state();
        const double dot =
            ctx.pulsar_position[0]
                * ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth
                                                   : nullptr,
                             idx,
                             0)
            + ctx.pulsar_position[1]
                  * ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth
                                                     : nullptr,
                               idx,
                               1)
            + ctx.pulsar_position[2]
                  * ctx.vec_at(ctx.extras != nullptr ? ctx.extras->observatory_earth
                                                     : nullptr,
                               idx,
                               2);
        char buffer[128];
        std::snprintf(buffer, sizeof(buffer), "%f", dot);
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "telEpos")) {
        char buffer[384];
        const double* tel =
            ctx.extras != nullptr ? ctx.extras->observatory_earth : nullptr;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%.8f %.8f %.8f",
                      ctx.vec_at(tel, idx, 0),
                      ctx.vec_at(tel, idx, 1),
                      ctx.vec_at(tel, idx, 2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "telEVel")) {
        char buffer[384];
        const double* vel = ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%.8g %.8g %.8g",
                      ctx.vec_at(vel, idx, 0),
                      ctx.vec_at(vel, idx, 1),
                      ctx.vec_at(vel, idx, 2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "telSSB")) {
        char buffer[384];
        const double* tel =
            ctx.extras != nullptr ? ctx.extras->observatory_earth : nullptr;
        const double* earth = ctx.extras != nullptr ? ctx.extras->earth_ssb : nullptr;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%.8f %.8f %.8f",
                      ctx.vec_at(tel, idx, 0) + ctx.vec_at(earth, idx, 0),
                      ctx.vec_at(tel, idx, 1) + ctx.vec_at(earth, idx, 1),
                      ctx.vec_at(tel, idx, 2) + ctx.vec_at(earth, idx, 2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "telVel")) {
        char buffer[384];
        const double* vel = ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr;
        const double* evel =
            ctx.extras != nullptr ? ctx.extras->earth_ssb_velocity : nullptr;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%.8g %.8g %.8g",
                      ctx.vec_at(vel, idx, 0) + ctx.vec_at(evel, idx, 0),
                      ctx.vec_at(vel, idx, 1) + ctx.vec_at(evel, idx, 1),
                      ctx.vec_at(vel, idx, 2) + ctx.vec_at(evel, idx, 2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "zenith")) {
        char buffer[256];
        const double* zenith = ctx.extras != nullptr ? ctx.extras->zenith : nullptr;
        std::snprintf(buffer,
                      sizeof(buffer),
                      "%f %f %f",
                      ctx.vec_at(zenith, idx, 0),
                      ctx.vec_at(zenith, idx, 1),
                      ctx.vec_at(zenith, idx, 2));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "pulseN0")) {
        char buffer[64];
        const long long pn0 = n > 0 ? ctx.pulse_number(0) : 0;
        std::snprintf(buffer, sizeof(buffer), "%lld", ctx.pulse_number(idx) - pn0);
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "pulseN")) {
        char buffer[64];
        std::snprintf(buffer, sizeof(buffer), "%lld", ctx.pulse_number(idx));
        ctx.emit_raw(buffer, pos);
    } else if (iequals(var, "npulse")) {
        ctx.emit_raw(printf_one(std::string("%.0Lf"), ctx.phase_ld(idx)), pos);
    } else if (iequals(var, "clock_corr")) {
        const std::string text = printf_one(ctx.state.dformat, ctx.clock_total(idx));
        w.put(text); // reference quirk: does not update pos for clock_corr
    } else if (iequals(var, "clock")) {
        long double value =
            static_cast<long double>(ctx.clock_total(idx)) + ctx.tt_tb_ld(idx);
        value -= static_cast<long double>(ctx.clock_step(idx, 0));
        value -= static_cast<long double>(ctx.clock_step(idx, 1));
        value -= static_cast<long double>(ctx.clock_step(idx, 2));
        ctx.emit_ld(value, pos);
    } else if (iequals(var, "clk_corr1")) {
        ctx.emit_d(ctx.clock_step(idx, 0), pos);
    } else if (iequals(var, "clk_corr2")) {
        ctx.emit_d(ctx.clock_step(idx, 1), pos);
    } else if (iequals(var, "clk_corrA")) {
        std::string text;
        if (ctx.extras != nullptr && ctx.extras->clock_step_corrections != nullptr) {
            bool first_step = true;
            for (uint32_t k = ctx.clock_begin(idx); k < ctx.clock_end(idx); ++k) {
                if (!first_step) {
                    text += ",";
                }
                first_step = false;
                text +=
                    printf_one(ctx.state.dformat, ctx.extras->clock_step_corrections[k]);
            }
        }
        ctx.emit_raw(text, pos);
    } else if (iequals(var, "clk2")) {
        ctx.emit_d(
            (ctx.clock_step(idx, 0) + ctx.clock_step(idx, 1) + ctx.clock_step(idx, 2))
                / 86400.0,
            pos);
    } else if (iequals(var, "clkchain")) {
        ctx.emit_raw(ctx.clock_chain(idx), pos);
    } else if (iequals(var, "ipm")) {
        ctx.emit_d(
            ctx.d_at(ctx.extras != nullptr ? ctx.extras->tdis2_seconds : nullptr, idx),
            pos);
    } else if (iequals(var, "fmjdu")) {
        const double sum =
            ctx.clock_step(idx, 0) + ctx.clock_step(idx, 1) + ctx.clock_step(idx, 2);
        ctx.emit_ld(ctx.sat_ld(idx) + static_cast<long double>(sum / 86400.0), pos);
    } else if (iequals(var, "x")) {
        ctx.emit_ld(ctx.bat_ld(idx) - ctx.pepoch.value, pos);
    } else if (iequals(var, "freq")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(ctx.dataset->freq_mhz, idx)), pos);
    } else if (iequals(var, "freqSSB")) {
        ctx.emit_ld(static_cast<long double>(ctx.freq_ssb_raw(idx)), pos);
    } else if (iequals(var, "freqCOE")) {
        ctx.ensure_pulsar_state();
        const double vobs[3] = {
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr,
                       idx,
                       0),
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr,
                       idx,
                       1),
            ctx.vec_at(ctx.extras != nullptr ? ctx.extras->site_velocity : nullptr,
                       idx,
                       2)
        };
        const double voverc = ctx.pulsar_position[0] * vobs[0]
                              + ctx.pulsar_position[1] * vobs[1]
                              + ctx.pulsar_position[2] * vobs[2];
        const double ff = ctx.d_at(ctx.dataset->freq_mhz, idx) * (1.0 - voverc);
        ctx.emit_ld(static_cast<long double>(ff), pos);
    } else if (iequals(var, "pre")) {
        const long double base = ctx.prefit_ld(first_idx());
        ctx.emit_ld(ctx.prefit_ld(idx) - sub1 * base, pos);
    } else if (iequals(var, "posttn")) {
        const long double base = ctx.residualtn_ld(first_idx());
        ctx.emit_ld(ctx.residualtn_ld(idx) - sub1 * base, pos);
    } else if (iequals(var, "tndm")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_dm_signal : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "tndmerr")) {
        ctx.emit_ld(
            static_cast<long double>(
                ctx.d_at(ctx.extras != nullptr ? ctx.extras->tn_dm_err : nullptr, idx)),
            pos);
    } else if (iequals(var, "tnswgp")) {
        ctx.emit_ld(
            static_cast<long double>(
                ctx.d_at(ctx.extras != nullptr ? ctx.extras->swgp_signal : nullptr, idx)),
            pos);
    } else if (iequals(var, "tnswgperr")) {
        ctx.emit_ld(
            static_cast<long double>(
                ctx.d_at(ctx.extras != nullptr ? ctx.extras->swgp_err : nullptr, idx)),
            pos);
    } else if (iequals(var, "tnrn")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_red_signal : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "tnrnerr")) {
        ctx.emit_ld(
            static_cast<long double>(
                ctx.d_at(ctx.extras != nullptr ? ctx.extras->tn_red_err : nullptr, idx)),
            pos);
    } else if (iequals(var, "tnwhite")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_white_signal : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "tnwhiteerr")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_white_err : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "tnchrom")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_chrom_signal : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "tnchromerr")) {
        ctx.emit_ld(static_cast<long double>(ctx.d_at(
                        ctx.extras != nullptr ? ctx.extras->tn_chrom_err : nullptr,
                        idx)),
                    pos);
    } else if (iequals(var, "avgres")) {
        const std::string text = printf_one(
            ctx.state.format,
            static_cast<long double>(ctx.d_at(
                ctx.extras != nullptr ? ctx.extras->average_residual_seconds : nullptr,
                idx)));
        w.put(text);
    } else if (iequals(var, "avgerr")) {
        const std::string text = printf_one(
            ctx.state.format,
            static_cast<long double>(ctx.d_at(
                ctx.extras != nullptr ? ctx.extras->average_error_seconds : nullptr,
                idx)));
        w.put(text);
    } else if (iequals(var, "pre_phase")) {
        const long double base = ctx.prefit_ld(first_idx());
        ctx.emit_ld((ctx.prefit_ld(idx) - sub1 * base) * ctx.f0.value, pos);
    } else if (iequals(var, "post_phase")) {
        const long double base = ctx.residual_ld(first_idx());
        ctx.emit_ld((ctx.residual_ld(idx) - sub1 * base) * ctx.f0.value, pos);
    } else if (iequals(var, "post")) {
        const long double base = ctx.residual_ld(first_idx());
        ctx.emit_ld(ctx.residual_ld(idx) - sub1 * base, pos);
    } else if (iequals(var, "err")) {
        ctx.emit_ld(static_cast<long double>(ctx.error_us(idx)), pos);
    } else if (iequals(var, "binphase")) {
        double tpb = 0.0;
        const double bat = static_cast<double>(ctx.bat_ld(idx));
        const double pb = static_cast<double>(ctx.pb.value);
        if (ctx.t0.is_set != 0) {
            tpb = (bat - static_cast<double>(ctx.t0.value)) / pb;
        } else if (ctx.tasc.is_set != 0) {
            tpb = (bat - static_cast<double>(ctx.tasc.value)) / pb;
        } else {
            if (ctx.host != nullptr && ctx.host->log != nullptr) {
                ctx.host->log(ctx.host->log_user_data,
                              PHAM_PLUGIN_LOG_WARN,
                              "general2: neither T0 nor TASC set for binphase");
            }
            tpb = (bat - static_cast<double>(ctx.t0.value)) / pb;
        }
        double pbdot = 0.0;
        if (ctx.pbdot.is_set != 0) {
            pbdot = static_cast<double>(ctx.pbdot.value);
        }
        double omdot = 0.0;
        if (ctx.omdot.is_set != 0) {
            omdot = static_cast<double>(ctx.omdot.value) * kPi / 180.0 * 365.25 / pb;
        }
        double phase = tpb - 0.5 * pbdot * tpb * tpb + 0.5 * omdot * tpb + 1000000.0;
        // TEMPO2 fortranMod: a - (int)(a / p) * p.
        phase = phase - static_cast<int>(phase / 1.0) * 1.0;
        if (phase < 0.0) {
            phase += 1.0;
        }
        ctx.emit_ld(static_cast<long double>(phase), pos);
    }
    return true;
}

bool parse_line(Context& ctx, const std::string& line)
{
    int pos = 0;
    int sub1 = 0;
    // Reference quirk (general2_plug.C): `first` starts at 0 and is updated
    // with `if (first == 0) first = varN;` inside the non-deleted branch.
    // With TOA 0 present this therefore ends at index 1 (the second TOA), and
    // SUB1 subtracts that TOA's value. Kept verbatim for output parity.
    int first = 0;
    const int n = static_cast<int>(ctx.n());
    if (n == 0) {
        return true;
    }
    int varN = -1;
    bool end = false;
    do {
        pos = 0;
        end = false;
        if (varN == n - 2) {
            end = true;
        }
        ++varN;
        if (varN < 0 || varN >= n) {
            continue;
        }
        const uint32_t idx = static_cast<uint32_t>(varN);
        const int deleted =
            ctx.dataset->deleted != nullptr ? ctx.dataset->deleted[idx] : 0;
        if (deleted != 0) {
            continue;
        }
        if (first == 0) {
            first = varN;
        }
        for (std::size_t i = 0; i < line.size(); ++i) {
            const char ch = line[i];
            if (ch == '\\' && i + 1 < line.size()) {
                const char next = line[i + 1];
                if (next == '{' || next == '}') {
                    ctx.writer->put(next);
                    ++pos;
                    ++i;
                    continue;
                }
                if (next == 'n') {
                    ctx.writer->put('\n');
                    ++i;
                    continue;
                }
                if (next == 't') {
                    ctx.writer->put('\t');
                    ++pos;
                    ++i;
                    continue;
                }
            }
            if (ch == '{' && !(i > 0 && line[i - 1] == '\\')) {
                std::size_t close = line.find('}', i + 1);
                if (close == std::string::npos) {
                    close = line.size();
                }
                const std::string var = line.substr(i + 1, close - i - 1);
                i = close;
                const std::string upper = upper_copy(var);
                if (upper.find("FORMAT") != std::string::npos) {
                    ctx.state.format = var.size() > 6 ? var.substr(6) : std::string();
                } else if (upper.find("SUB1") != std::string::npos) {
                    sub1 = 1;
                } else if (upper.find("TAB") != std::string::npos) {
                    int requested = 0;
                    if (var.size() > 4) {
                        std::sscanf(var.c_str() + 4, "%d", &requested);
                    }
                    if (requested > pos) {
                        for (int k = pos; k < requested; ++k) {
                            ctx.writer->put(' ');
                        }
                        pos = requested;
                    }
                } else if (upper.find("NORAD") != std::string::npos) {
                    ctx.state.rad = 0;
                } else if (upper.find("RAD") != std::string::npos) {
                    ctx.state.rad = 1;
                } else if (upper.find("ERRMULT") != std::string::npos) {
                    if (var.size() > 7) {
                        std::sscanf(var.c_str() + 7, "%lf", &ctx.state.err_mult);
                    }
                } else if (upper.find("NULL") != std::string::npos) {
                    if (var.size() > 5) {
                        char null_text[256] = { 0 };
                        if (std::sscanf(var.c_str() + 5, "%255s", null_text) == 1) {
                            ctx.state.null_string = null_text;
                        }
                    }
                }
                if (!handle_token(ctx, var, idx, first, sub1, pos)) {
                    return false;
                }
            } else {
                ctx.writer->put(ch);
                ++pos;
            }
        }
    } while (!end);
    return true;
}

int run_general2(const pham_host_v1* host,
                 const pham_dataset_v1* dataset,
                 const char* output_dir)
{
    if (dataset == nullptr) {
        return 1;
    }
    const pham_toa_extras_v1* extras = extras_of(dataset);

    std::string filename;
    std::string cline;
    std::string filename_out;
    int file_mode = -1;
    int fileout = 0;
    const int argc = host != nullptr ? host->argc : 0;
    for (int i = 0; i < argc && host->argv != nullptr; ++i) {
        const char* arg = host->argv[i];
        if (arg == nullptr) {
            continue;
        }
        if (iequals(arg, "-file")) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                file_mode = 1;
                filename = host->argv[i + 1];
                ++i;
            }
        } else if (iequals(arg, "-s")) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                file_mode = 0;
                cline = host->argv[i + 1];
                ++i;
            }
        } else if (iequals(arg, "-outfile")) {
            if (i + 1 < argc && host->argv[i + 1] != nullptr) {
                fileout = 1;
                filename_out = host->argv[i + 1];
                ++i;
            }
        }
    }
    if (file_mode == -1) {
        if (host != nullptr && host->log != nullptr) {
            host->log(host->log_user_data,
                      PHAM_PLUGIN_LOG_ERROR,
                      "general2: must use -s or -file option");
        }
        return 3;
    }

    std::FILE* output = stdout;
    bool owns_output = false;
    if (fileout == 1) {
        const std::string path = output_path(output_dir, filename_out.c_str());
        output = std::fopen(path.c_str(), "w");
        if (output == nullptr) {
            if (host != nullptr && host->log != nullptr) {
                const std::string message =
                    "general2: unable to open output file '" + filename_out + "'";
                host->log(host->log_user_data, PHAM_PLUGIN_LOG_ERROR, message.c_str());
            }
            return 4;
        }
        owns_output = true;
    }
    Writer writer(output, owns_output);

    Context ctx;
    ctx.host = host;
    ctx.dataset = dataset;
    ctx.extras = extras;
    ctx.writer = &writer;
    query_parameter(host, "F0", ctx.f0);
    query_parameter(host, "PEPOCH", ctx.pepoch);
    query_parameter(host, "PB", ctx.pb);
    query_parameter(host, "T0", ctx.t0);
    query_parameter(host, "TASC", ctx.tasc);
    query_parameter(host, "PBDOT", ctx.pbdot);
    query_parameter(host, "OMDOT", ctx.omdot);

    bool ok = true;
    if (file_mode == 1) {
        std::FILE* fin = std::fopen(filename.c_str(), "r");
        if (fin == nullptr) {
            if (host != nullptr && host->log != nullptr) {
                const std::string message =
                    "general2: unable to open template file '" + filename + "'";
                host->log(host->log_user_data, PHAM_PLUGIN_LOG_ERROR, message.c_str());
            }
            writer.close();
            return 5;
        }
        char line[500];
        while (ok && std::fgets(line, sizeof(line), fin) != nullptr) {
            ok = parse_line(ctx, std::string(line));
        }
        std::fclose(fin);
    } else {
        ok = parse_line(ctx, cline);
    }
    writer.close();
    if (!ok || ctx.failed) {
        return 6;
    }
    return 0;
}

const pham_plugin_v1 kGeneral2Plugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "general2",
    "1.0.0",
    "general2-compatible template output (-s/-file/-outfile)",
    run_general2,
    nullptr,
};

} // namespace

const pham_plugin_v1& general2_descriptor() { return kGeneral2Plugin; }

} // namespace phametron::plugin_builtins
