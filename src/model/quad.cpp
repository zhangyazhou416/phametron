// Quadrupole families — see quad.hpp. Ports of the reference's QUAD polar
// phase term (formResiduals.C:892-980), the QIFUNC_p/c phase terms
// (formResiduals.C:1652-1960), t2FitFunc_quad_om (t2fit_gw.C:238-315) and
// the shared t2FitFunc_ifunc table-column formula (t2fit_ifunc.C:29-48).

#include "phametron/model/quad.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/timing_model.hpp"
#include "phametron/model/toa.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace phametron {

namespace {

constexpr double kSpeedLight = 299792458.0; // units.C SPEED_LIGHT (m/s)

/// The raw GW/quadrupole response matrix of formResiduals.C (QUAD block
/// 892-980 and the QIFUNC blocks 1652-1960), with the reference's exact
/// double/long-double trig mix: the plus terms use pow(sinl/cosl), the cross
/// terms the double sin/cos(2*lambda) expressions, e33p = -powl(cosl(beta),2).
struct QuadResponse {
    long_double resp = 0.0L; ///< n^T e^+ n
    long_double resc = 0.0L; ///< n^T e^x n
    double cosTheta = 0.0;
};

QuadResponse quad_response(double lambda_p, double beta_p, double lambda, double beta)
{
    QuadResponse out;
    const double n1 = cosl(lambda_p) * cosl(beta_p);
    const double n2 = sinl(lambda_p) * cosl(beta_p);
    const double n3 = sinl(beta_p);
    out.cosTheta =
        cosl(beta) * cosl(beta_p) * cosl(lambda - lambda_p) + sinl(beta) * sinl(beta_p);

    const double e11p = pow(sinl(lambda), 2) - pow(cosl(lambda), 2) * pow(sinl(beta), 2);
    const double e21p = -sinl(lambda) * cosl(lambda) * (pow(sinl(beta), 2) + 1);
    const double e31p = cosl(lambda) * sinl(beta) * cosl(beta);
    const double e12p = -sinl(lambda) * cosl(lambda) * (pow(sinl(beta), 2) + 1);
    const double e22p = pow(cosl(lambda), 2) - pow(sinl(lambda), 2) * pow(sinl(beta), 2);
    const double e32p = sinl(lambda) * sinl(beta) * cosl(beta);
    const double e13p = cosl(lambda) * sinl(beta) * cosl(beta);
    const double e23p = sinl(lambda) * sinl(beta) * cosl(beta);
    const double e33p = -powl(cosl(beta), 2);

    out.resp = (n1 * (n1 * e11p + n2 * e12p + n3 * e13p)
                + n2 * (n1 * e21p + n2 * e22p + n3 * e23p)
                + n3 * (n1 * e31p + n2 * e32p + n3 * e33p));

    // Cross terms (double sin/cos as in the reference's QUAD/QIFUNC blocks).
    const double e11c = sin(2 * lambda) * sin(beta);
    const double e21c = -cos(2 * lambda) * sin(beta);
    const double e31c = -sin(lambda) * cos(beta);
    const double e12c = -cos(2 * lambda) * sin(beta);
    const double e22c = -sin(2 * lambda) * sin(beta);
    const double e32c = cos(lambda) * cos(beta);
    const double e13c = -sin(lambda) * cos(beta);
    const double e23c = cos(lambda) * cos(beta);
    const double e33c = 0;

    out.resc = (n1 * (n1 * e11c + n2 * e12c + n3 * e13c)
                + n2 * (n1 * e21c + n2 * e22c + n3 * e23c)
                + n3 * (n1 * e31c + n2 * e32c + n3 * e33c));
    return out;
}

/// The QIFUNC geometric factor for modes 0/1 (plus or cross response
/// divided by 2(1-cosTheta); 0 when 1-cosTheta == 0), formResiduals.C:
/// 1660-1705 (plus) and 1721-1765 (cross).
long_double qifunc_geom_response(const TimingModel& model,
                                 bool cross,
                                 double source_ra,
                                 double source_dec)
{
    const double lambda_p = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double beta_p = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    const QuadResponse response = quad_response(lambda_p, beta_p, source_ra, source_dec);
    const long_double value = cross ? response.resc : response.resp;
    if ((1 - response.cosTheta) == 0.0) {
        return 0.0L;
    }
    return 1.0L / (2.0L * (1.0L - static_cast<long_double>(response.cosTheta))) * value;
}

/// Ryan's geometric fitting function for the plus / cross qifunc (mode 2),
/// formResiduals.C:1775-1867 (plus) and 1869-1960 (cross).  The reference
/// also computes and fprintf(stderr)-prints phi for the plus block; the
/// print is omitted (DEVIATIONS #53).
long_double qifunc_geom_mode2(const TimingModel& model,
                              bool cross,
                              double source_ra,
                              double source_dec)
{
    // lp/bp: the reference uses the simulation coordinates when simflag==1;
    // phametron has no -sim flag, so the RAJ/DECJ values (val[0]) are used.
    const double lp = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double bp = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    const double lg = source_ra;
    const double bg = source_dec;

    const double px = cos(bp) * cos(lp);
    const double py = cos(bp) * sin(lp);
    const double pz = sin(bp);
    const double gx = cos(bg) * cos(lg);
    const double gy = cos(bg) * sin(lg);
    const double gz = sin(bg);
    const double ctheta = px * gx + py * gy + pz * gz;

    const double rhox = px - ctheta * gx;
    const double rhoy = py - ctheta * gy;
    const double rhoz = pz - ctheta * gz;
    const double rho = sqrt(rhox * rhox + rhoy * rhoy + rhoz * rhoz);

    double pol;
    double polx, poly, polz;
    if (!cross) {
        // plus: polarisation along theta
        polx = sin(bg) * cos(lg);
        poly = sin(bg) * sin(lg);
        polz = -cos(bg);
        pol = sqrt(polx * polx + poly * poly + polz * polz);
    } else {
        // cross: polarisation 45 degrees between theta and phi
        const double thetax = sin(bg) * cos(lg);
        const double thetay = sin(bg) * sin(lg);
        const double thetaz = -cos(bg);
        const double phix = -sin(lg);
        const double phiy = cos(lg);
        const double phiz = 0;
        polx = thetax + phix;
        poly = thetay + phiy;
        polz = thetaz + phiz;
        pol = sqrt(polx * polx + poly * poly + polz * polz);
    }
    const double cphi = (rhox * polx + rhoy * poly + rhoz * polz) / rho / pol;
    const double c2phi = 2 * cphi * cphi - 1;
    return static_cast<long_double>(0.5 * (1 - ctheta) * c2phi);
}

bool all_digits(const std::string& text)
{
    return !text.empty() && std::all_of(text.begin(), text.end(), [](char c) {
        return std::isdigit(static_cast<unsigned char>(c)) != 0;
    });
}

std::vector<std::string> split_tokens(const std::string& line)
{
    std::istringstream stream(line);
    std::vector<std::string> tokens;
    std::string token;
    while (stream >> token) {
        tokens.push_back(token);
    }
    return tokens;
}

double token_number(const std::string& text, const std::string& context)
{
    return static_cast<double>(parse_number_strict(text, context));
}

} // namespace

long_double quad_polar_phase(const TimingModel& model, const ToaCache& cache)
{
    const ParameterValue* om = model.find_parameter("QUAD_OM");
    if (om == nullptr || !om->is_set) {
        return 0.0L;
    }
    const QuadState& q = model.quad_state();
    const GwState& gw = model.gw();
    if (q.aplus_r.empty()) {
        return 0.0L;
    }

    // dt is double in the reference (formResiduals.C:903-905):
    // dt = (bbat - quadEpoch)*86400.0.
    const double dt = static_cast<double>(
        (cache.barycentric_arrival_time.days - static_cast<long_double>(q.epoch))
        * 86400.0L);
    const double lambda_p = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double beta_p = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    const QuadResponse response = quad_response(lambda_p, beta_p, q.ra, q.dec);
    const long_double resp = response.resp;
    const long_double resc = response.resc;
    const double cosTheta = response.cosTheta;
    const long_double f0 = model.numeric_or("F0", 0.0L);

    long_double phase = 0.0L;
    const std::size_t nquad = q.aplus_r.size();
    for (std::size_t k = 0; k < nquad; ++k) {
        // omega_g is double: (double)quad_om*(k+1); the harmonic index is
        // k+1 (1-based).
        const double omega_g =
            static_cast<double>(om->value) * static_cast<double>(k + 1);
        long_double res_r =
            (q.aplus_r[k] * resp + q.across_r[k] * resc) * sinl(omega_g * dt);
        long_double res_i =
            (q.aplus_i[k] * resp + q.across_i[k] * resc) * cosl(omega_g * dt);

        if (gw.gwsrc_psrdist > 0) {
            // Pulsar term (GW_PSR_DIST).  The reference prints
            // "Pulsar distance = %g" here; not emitted.
            res_r -= (q.aplus_r[k] * resp + q.across_r[k] * resc)
                     * sinl(omega_g * dt
                            - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * omega_g);
            res_i -= (q.aplus_i[k] * resp + q.across_i[k] * resc)
                     * cosl(omega_g * dt
                            - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * omega_g);
        }
        if ((1 - cosTheta) == 0.0) {
            res_r = 0.0L;
            res_i = 0.0L;
        } else {
            const long_double inv = 1.0L
                                    / (2.0L * static_cast<long_double>(omega_g)
                                       * (1.0L - static_cast<long_double>(cosTheta)));
            res_r = inv * res_r;
            res_i = inv * res_i;
        }
        phase += (res_r + res_i) * f0;
    }
    return phase;
}

long_double quad_ifunc_phase(const TimingModel& model, const ToaInput& toa)
{
    // Reference order of the four blocks (formResiduals.C): plus generic
    // (1652-1710), cross generic (1713-1770), mode-2 plus (1775-1867),
    // mode-2 cross (1869-1960).
    const QuadIfuncState& qi = model.quad_ifunc_state();
    const long_double f0 = model.numeric_or("F0", 0.0L);
    const ParameterValue* gate_p = model.find_parameter("QIFUNC_p");
    const ParameterValue* gate_c = model.find_parameter("QIFUNC_c");
    long_double phase = 0.0L;

    // --- generic plus term -------------------------------------------------
    if (gate_p != nullptr && gate_p->is_set) {
        const long_double mode = gate_p->value;
        if ((qi.geom_plus == 0.0) && (mode == 0 || mode == 1 || mode == 3)) {
            if (mode == 3) {
                qi.geom_plus = 1.0;
            } else {
                qi.geom_plus = static_cast<double>(
                    qifunc_geom_response(model, false, qi.plus_ra, qi.plus_dec));
            }
        }
        const double ival =
            ifunc_sum(qi.plus.t, qi.plus.v, toa.site_arrival_time.days, qi.plus.t.size());
        phase += f0 * ival * qi.geom_plus;
    }

    // --- generic cross term ------------------------------------------------
    if (gate_c != nullptr && gate_c->is_set) {
        const long_double mode = gate_c->value;
        if ((qi.geom_cross == 0.0) && (mode == 0 || mode == 1 || mode == 3)) {
            if (mode == 3) {
                qi.geom_cross = 1.0;
            } else {
                qi.geom_cross = static_cast<double>(
                    qifunc_geom_response(model, true, qi.cross_ra, qi.cross_dec));
            }
        }
        const double ival = ifunc_sum(qi.cross.t,
                                      qi.cross.v,
                                      toa.site_arrival_time.days,
                                      qi.cross.t.size());
        phase += f0 * ival * qi.geom_cross;
    }

    // --- mode-2 plus block (Ryan's geometric function) ---------------------
    if (gate_p != nullptr && gate_p->is_set && gate_p->value == 2) {
        if (qi.geom_plus == 0.0) {
            qi.geom_plus = static_cast<double>(
                qifunc_geom_mode2(model, false, qi.plus_ra, qi.plus_dec));
        }
        const double ival =
            ifunc_sum(qi.plus.t, qi.plus.v, toa.site_arrival_time.days, qi.plus.t.size());
        phase += f0 * ival * qi.geom_plus;
    }

    // --- mode-2 cross block ------------------------------------------------
    if (gate_c != nullptr && gate_c->is_set && gate_c->value == 2) {
        if (qi.geom_cross == 0.0) {
            qi.geom_cross = static_cast<double>(
                qifunc_geom_mode2(model, true, qi.cross_ra, qi.cross_dec));
        }
        const double ival = ifunc_sum(qi.cross.t,
                                      qi.cross.v,
                                      toa.site_arrival_time.days,
                                      qi.cross.t.size());
        phase += f0 * ival * qi.geom_cross;
    }
    return phase;
}

double quad_om_fit_column(const TimingModel& model,
                          const ToaInput& toa,
                          const ToaCache& cache,
                          int k)
{
    (void)toa;
    const ParameterValue* om = model.find_parameter("QUAD_OM");
    if (om == nullptr || !om->is_set) {
        return 0.0;
    }
    const QuadState& q = model.quad_state();
    const GwState& gw = model.gw();

    // time is long_double here (unlike the residual block's double dt).
    const long_double time =
        (cache.barycentric_arrival_time.days - static_cast<long_double>(q.epoch))
        * 86400.0L;
    // Reference quirk (t2fit_gw.C:248-254): the DECJ element-1 check reads
    // RAJ's paramSet[1]; phametron keeps one RAJ/DECJ value (element 0).
    const double lambda_p = static_cast<double>(model.numeric_or("RAJ", 0.0L));
    const double beta_p = static_cast<double>(model.numeric_or("DECJ", 0.0L));
    const QuadResponse response = quad_response(lambda_p, beta_p, q.ra, q.dec);
    const long_double resp = response.resp;
    const long_double resc = response.resc;
    const double cosTheta = response.cosTheta;

    const double omega_g = static_cast<double>(om->value)
                           * static_cast<double>((static_cast<int>(k / 4.0) + 1));

    double afunc = 0.0;
    if ((1.0L - static_cast<long_double>(cosTheta)) == 0.0L) {
        afunc = 0.0;
    } else {
        const long_double denom = 2.0L * static_cast<long_double>(omega_g)
                                  * (1.0L - static_cast<long_double>(cosTheta));
        switch (k % 4) {
        case 0: // aplus_re
            afunc = static_cast<double>(resp * sinl(omega_g * time) / denom);
            break;
        case 1: // aplus_im
            afunc = static_cast<double>(resp * cosl(omega_g * time) / denom);
            break;
        case 2: // across_re
            afunc = static_cast<double>(resc * sinl(omega_g * time) / denom);
            break;
        default: // across_im
            afunc = static_cast<double>(resc * cosl(omega_g * time) / denom);
            break;
        }
        if (gw.gwsrc_psrdist > 0) {
            // Pulsar term: the reference uses sinl/cosl with the shifted
            // phase (double shift expression).
            const long_double shifted =
                omega_g * time
                - (1 - cosTheta) * gw.gwsrc_psrdist / kSpeedLight * omega_g;
            // The compound assignment in the reference promotes the double
            // afunc to long double before subtracting, so the near-cancelled
            // pulsar term keeps long-double precision; preserve that.
            const long_double afunc_ld = static_cast<long_double>(afunc);
            switch (k % 4) {
            case 0:
                afunc = static_cast<double>(afunc_ld - resp * sinl(shifted) / denom);
                break;
            case 1:
                afunc = static_cast<double>(afunc_ld - resp * cosl(shifted) / denom);
                break;
            case 2:
                afunc = static_cast<double>(afunc_ld - resc * sinl(shifted) / denom);
                break;
            default:
                afunc = static_cast<double>(afunc_ld - resc * cosl(shifted) / denom);
                break;
            }
        }
    }
    return afunc;
}

double
quad_ifunc_fit_column(const TimingModel& model, const ToaInput& toa, bool cross, int k)
{
    const ParameterValue* gate = model.find_parameter(cross ? "QIFUNC_c" : "QIFUNC_p");
    if (gate == nullptr || !gate->is_set) {
        return 0.0;
    }
    const QuadIfuncState& qi = model.quad_ifunc_state();
    const IfuncState& table = cross ? qi.cross : qi.plus;
    const std::size_t n = table.t.size();
    if (k < 0 || static_cast<std::size_t>(k) >= n) {
        return 0.0;
    }
    // Reference t2FitFunc_ifunc: double geom * double ifunc(...) -> double.
    const double geom = cross ? qi.geom_cross : qi.geom_plus;
    const double iv =
        ifunc_basis(table.t, toa.site_arrival_time.days, n, static_cast<std::size_t>(k));
    return geom * iv;
}

long_double QuadComponent::phase(const TimingContext& ctx) const
{
    return quad_polar_phase(ctx.model, ctx.cache)
           + quad_ifunc_phase(ctx.model, ctx.input);
}

void register_quad_descriptors(ParameterRegistry& registry)
{
    {
        // QUAD_OM: readValue into param_quad_om (readParfile.C:1150-1151);
        // the gate of the QUAD polar phase term and of its 4*nQuad fit
        // columns.  Outpar echoes `QUAD_OM <val> [1 <err>]`.
        ParameterDescriptor d;
        d.name = "QUAD_OM";
        d.units = "rad/s";
        d.description = "Quadrupole polar-function fundamental frequency";
        d.apply = [](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = "QUAD_OM";
            value.value = parse_number_strict(line.value_text, "QUAD_OM value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
    // SQIFUNC_p / SQIFUNC_c (readParfile.C:610-613): readValue into
    // param_quad_ifunc_p/c, whose shortlabels are "QIFUNC_p"/"QIFUNC_c"
    // (initialise.C:393-396) — the outpar echo uses the QIFUNC spelling.
    for (const char* name : { "QIFUNC_p", "QIFUNC_c" }) {
        ParameterDescriptor d;
        d.name = name;
        d.aliases = { std::string("S") + name };
        d.units = "";
        d.description = std::string(name)
                        + " quadrupole IFUNC selector / fit gate (SQIFUNC spelling)";
        d.apply = [name](TimingModel& model, const ParsedParLine& line) {
            ParameterValue value;
            value.name = name;
            value.value =
                parse_number_strict(line.value_text, std::string(name) + " value");
            value.is_set = true;
            value.is_fitted = line.fit_flag == 1;
            value.is_global_fit = line.fit_flag == 2;
            model.set_parameter(std::move(value));
        };
        registry.add(std::move(d));
    }
}

bool apply_quad_line(const std::string& upper_name,
                     const std::string& raw_line,
                     TimingModel& model)
{
    const std::vector<std::string> tokens = split_tokens(raw_line);
    if (tokens.size() < 2) {
        return false;
    }
    QuadState& q = model.quad_state();
    QuadIfuncState& qi = model.quad_ifunc_state();

    // QUAD_POS <ra> <dec> (readParfile.C:1152-1153): raw doubles.
    if (upper_name == "QUAD_POS") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "QUAD_POS needs '<ra> <dec>'");
        }
        q.ra = token_number(tokens[1], "QUAD_POS ra");
        q.dec = token_number(tokens[2], "QUAD_POS dec");
        return true;
    }
    // QUAD_EPOCH <mjd> (readParfile.C:1154-1155).
    if (upper_name == "QUAD_EPOCH") {
        q.epoch = token_number(tokens[1], "QUAD_EPOCH value");
        return true;
    }
    // QUAD<n> <aplus_r> <aplus_i> <across_r> <across_i> (readParfile.C:
    // 1156-1168): nQuad = max n; slot n-1 overwritten.
    if (upper_name.rfind("QUAD", 0) == 0 && upper_name.size() > 4
        && upper_name != "QUAD_POS" && upper_name != "QUAD_OM"
        && upper_name != "QUAD_EPOCH" && all_digits(upper_name.substr(4))) {
        if (tokens.size() < 5) {
            PHAMETRON_THROW(ParFileError,
                            "{} needs '<aplus_r> <aplus_i> <across_r> "
                            "<across_i>'",
                            tokens[0]);
        }
        const int number = std::stoi(upper_name.substr(4));
        if (number < 1) {
            return true;
        }
        const std::size_t index = static_cast<std::size_t>(number - 1);
        for (std::vector<double>* vec :
             { &q.aplus_r, &q.aplus_i, &q.across_r, &q.across_i }) {
            if (vec->size() <= index) {
                vec->resize(index + 1, 0.0);
            }
        }
        for (std::vector<double>* vec :
             { &q.aplus_r_e, &q.aplus_i_e, &q.across_r_e, &q.across_i_e }) {
            if (vec->size() <= index) {
                vec->resize(index + 1, 0.0);
            }
        }
        q.aplus_r[index] = token_number(tokens[1], "QUAD aplus_r");
        q.aplus_i[index] = token_number(tokens[2], "QUAD aplus_i");
        q.across_r[index] = token_number(tokens[3], "QUAD across_r");
        q.across_i[index] = token_number(tokens[4], "QUAD across_i");
        return true;
    }
    // QIFUNC_POS_p / QIFUNC_POS_c <ra> <dec> (readParfile.C:1661-1664).
    if (upper_name == "QIFUNC_POS_P" || upper_name == "QIFUNC_POS_C") {
        if (tokens.size() < 3) {
            PHAMETRON_THROW(ParFileError, "{} needs '<ra> <dec>'", tokens[0]);
        }
        double& ra = upper_name == "QIFUNC_POS_P" ? qi.plus_ra : qi.cross_ra;
        double& dec = upper_name == "QIFUNC_POS_P" ? qi.plus_dec : qi.cross_dec;
        ra = token_number(tokens[1], tokens[0] + " ra");
        dec = token_number(tokens[2], tokens[0] + " dec");
        return true;
    }
    // QIFUNC_p<n> / QIFUNC_c<n> <T> <V> <E> (readParfile.C:1652-1673).
    for (const bool cross : { false, true }) {
        const std::string prefix = cross ? "QIFUNC_C" : "QIFUNC_P";
        if (upper_name.rfind(prefix, 0) != 0 || upper_name.size() <= prefix.size()
            || !all_digits(upper_name.substr(prefix.size()))) {
            continue;
        }
        if (tokens.size() < 4) {
            PHAMETRON_THROW(ParFileError, "{} needs '<T> <V> <E>'", tokens[0]);
        }
        const int number = std::stoi(upper_name.substr(prefix.size()));
        if (number < 1) {
            return true;
        }
        const std::size_t index = static_cast<std::size_t>(number - 1);
        IfuncState& table = cross ? qi.cross : qi.plus;
        for (std::vector<long_double>* vec : { &table.t, &table.v, &table.e }) {
            if (vec->size() <= index) {
                vec->resize(index + 1, 0.0L);
            }
        }
        table.t[index] = parse_number_strict(tokens[1], "QIFUNC T");
        table.v[index] = parse_number_strict(tokens[2], "QIFUNC V");
        table.e[index] = parse_number_strict(tokens[3], "QIFUNC E");
        return true;
    }
    return false;
}

} // namespace phametron
