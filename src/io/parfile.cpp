// .par reader/writer — registry-driven, ~200 lines where TEMPO2's
// readParfile.C is 3026. Each line: look up the descriptor, apply it.

#include "phametron/io/parfile.hpp"

#include "phametron/clock/clock_chain.hpp"

#include "internal/log_macros.hpp"
#include "phametron/core/error.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/jump.hpp"
#include "phametron/model/wave.hpp"

#include <cctype>
#include <cerrno>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <sstream>

namespace phametron {

namespace {

/// Tokenize one .par line: name, value, optional fit flag, extras.
/// Returns false for blank lines and comments (which are skipped, not errors).
bool tokenize_par_line(const std::string& raw, ParsedParLine& parsed, int line_number)
{
    std::istringstream stream(raw);
    std::string name_token;
    if (!(stream >> name_token)) {
        return false; // blank
    }
    if (name_token[0] == '#') {
        return false; // comment
    }
    parsed.name = name_token;
    parsed.line_number = line_number;
    parsed.extra.clear();

    std::string value_token;
    if (!(stream >> value_token)) {
        // readParfile.C:195-196: NO_SS_SHAPIRO carries no value (the next
        // token starts a new keyword) — a small set of valueless config
        // keywords is accepted bare; anything else still errors.
        const std::string bare = normalize_param_name(name_token);
        if (bare == "NO_SS_SHAPIRO" || bare == "NOTRACK" || bare == "TEMPO1") {
            parsed.value_text.clear();
            return true;
        }
        PHAMETRON_THROW(ParFileError,
                        "parameter '{}' at line {} has no value",
                        name_token,
                        line_number);
    }
    parsed.value_text = value_token;

    // Optional trailing fit flag (TEMPO2 convention: 1 = fit, 0 = don't,
    // 2 = fit globally in a -global session).
    std::string flag_token;
    if (stream >> flag_token) {
        if (flag_token == "0" || flag_token == "1" || flag_token == "2") {
            parsed.fit_flag = flag_token == "0" ? 0 : (flag_token == "1" ? 1 : 2);
        } else {
            // Not a fit flag — it belongs to multi-token parameters (JUMP...).
            parsed.extra.push_back(flag_token);
        }
    }
    std::string rest_token;
    while (stream >> rest_token) {
        parsed.extra.push_back(rest_token);
    }
    return true;
}

} // namespace

/// Apply one parsed .par line to the model — the read_par_file line path,
/// including the JUMP/SIFUNC/ORBIFUNC special cases. Exported so a -global
/// parameter file can be merged into already-built models.
void apply_par_line_to_model(TimingModel& model,
                             const std::string& raw_line,
                             const ParsedParLine& parsed,
                             const std::string& path,
                             int line_number,
                             bool strict_unknown)
{
    const ParameterRegistry& registry = parameter_registry();


    // JUMP/SATJUMP carry the rest-of-line as the condition+value spec —
    // tokenize before the registry lookup (TEMPO2 reads the raw line).
    const std::string upper_name = normalize_param_name(parsed.name);
    if (upper_name == "CLK_CORR_CHAIN") {
        // readParfile.C:275-279: the rest of the line is a list of clock
        // file names handed to defineClockCorrectionSequence.
        std::string rest = raw_line;
        const std::size_t first = rest.find_first_not_of(" \t");
        if (first != std::string::npos) {
            rest = rest.substr(first);
        }
        const std::size_t keyword_end = rest.find_first_of(" \t");
        rest = keyword_end == std::string::npos ? std::string()
                                                : rest.substr(keyword_end + 1);
        try {
            phametron::define_clock_correction_sequence(rest);
        } catch (const Error& error) {
            PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
        }
        return;
    }
    if (upper_name == "TOFFSET") {
        // readParfile.C:495-514: TOFFSET <f1> <f2> <t1> <t2> <site> <offset>
        // [flags...] where the flag substring starts at the first '-' in the
        // raw rest of the line (reference's character scan).
        std::string rest = raw_line;
        const std::size_t first = rest.find_first_not_of(" \t");
        if (first != std::string::npos) {
            rest = rest.substr(first);
        }
        const std::size_t keyword_end = rest.find_first_of(" \t");
        rest = keyword_end == std::string::npos ? std::string()
                                                : rest.substr(keyword_end + 1);
        std::istringstream stream(rest);
        PulsarParConfig::ToffsetSpec spec;
        if (!(stream >> spec.f1 >> spec.f2 >> spec.t1 >> spec.t2 >> spec.site
              >> spec.offset)) {
            PHAMETRON_THROW(ParFileError,
                            "{}:{}: TOFFSET needs '<f1> <f2> <t1> <t2> <site> <offset>'",
                            path,
                            line_number);
        }
        const std::size_t minus = rest.find('-');
        if (minus != std::string::npos) {
            spec.flags = rest.substr(minus);
            while (!spec.flags.empty()
                   && std::isspace(static_cast<unsigned char>(spec.flags.back())) != 0) {
                spec.flags.pop_back();
            }
        }
        model.config().toffsets.push_back(std::move(spec));
        return;
    }
    if (upper_name == "NOTRACK") {
        // readParfile.C:189: NOTRACK clears param_track.paramSet[0].
        if (ParameterValue* track = model.find_parameter("TRACK")) {
            track->is_set = false;
        }
        return;
    }
    // SIFUNC <mode>: table interpolation selector (1 = sinc, 2 = linear)
    // — readParfile.C:573 stores it in param_ifunc.val[0], which the
    // ELL1 ORBIFUNC block reads to choose its interpolation.
    if (phametron::apply_table_line(upper_name, raw_line, model)) {
        return;
    }
    // Quadrupole family raw lines: QUAD_POS / QUAD_EPOCH / QUAD<n> and
    // QIFUNC_POS_{p,c} / QIFUNC_{p,c}<n> (readParfile.C:1146-1168,
    // 1652-1673). QUAD_OM / SQIFUNC_{p,c} reach the registry below.
    if (phametron::apply_quad_line(upper_name, raw_line, model)) {
        return;
    }
    if (upper_name == "CONSTRAINT_EFACTOR") {
        model.config().constraint_efactor = static_cast<double>(
            parse_number_strict(parsed.value_text, "CONSTRAINT_EFACTOR value"));
        return;
    }
    if (upper_name == "CONSTRAIN") {
        std::istringstream stream(raw_line);
        std::string keyword;
        std::string cname;
        stream >> keyword >> cname;
        const std::string upper_cname = normalize_param_name(cname);
        auto& cfg = model.config();
        // Record each explicit classical constraint row's position in par
        // occurrence order (the reference's psr->constraints[] list).
        const auto log_row = [&cfg](ConstraintOrderEntry::Family family,
                                    std::size_t index,
                                    int order = 0) {
            cfg.constraint_order.push_back({ family, index, order });
        };
        const auto push_dmmodel = [&cfg, &log_row](DmmodelConstraintRow row) {
            cfg.dmmodel_constraints.push_back(row);
            log_row(ConstraintOrderEntry::Family::Dmmodel,
                    cfg.dmmodel_constraints.size() - 1);
        };
        const auto push_ifunc = [&cfg, &log_row](IfuncConstraintRow row) {
            cfg.ifunc_constraints.push_back(row);
            log_row(ConstraintOrderEntry::Family::Ifunc,
                    cfg.ifunc_constraints.size() - 1);
        };
        const auto push_qifunc = [&cfg, &log_row](bool cross, IfuncConstraintRow row) {
            auto& rows = cross ? cfg.qifunc_c_constraints : cfg.qifunc_p_constraints;
            rows.push_back(row);
            log_row(cross ? ConstraintOrderEntry::Family::QifuncC
                          : ConstraintOrderEntry::Family::QifuncP,
                    rows.size() - 1);
        };
        if (upper_cname == "AUTO") {
            cfg.constrain_auto = true;
        } else if (upper_cname == "DMMODEL_MEAN") {
            // readParfile.C:1308: mean + cw_0.
            cfg.constrain_dmmodel_mean = true;
            push_dmmodel({ DmmodelConstraintRow::Kind::MeanDm, 0 });
            push_dmmodel({ DmmodelConstraintRow::Kind::Cw, 0 });
        } else if (upper_cname == "DMMODEL_X") {
            // readParfile.C:1321: mean + cw_0 (DM and CM means).
            cfg.constrain_dmmodel_mean = true;
            push_dmmodel({ DmmodelConstraintRow::Kind::MeanDm, 0 });
            push_dmmodel({ DmmodelConstraintRow::Kind::Cw, 0 });
        } else if (upper_cname == "DMMODEL_CMX") {
            push_dmmodel({ DmmodelConstraintRow::Kind::Cw, 0 });
        } else if (upper_cname == "DMMODEL_CUBIC") {
            push_dmmodel({ DmmodelConstraintRow::Kind::Cw, 3 });
        } else if (upper_cname == "DMMODEL_YEAR") {
            for (int order = 0; order < 6; ++order) {
                push_dmmodel({ DmmodelConstraintRow::Kind::Year, order });
            }
        } else if (upper_cname == "DMMODEL_DM1" || upper_cname == "DMMODEL"
                   || upper_cname == "DMMODEL_OLD") {
            // readParfile.C:1333-1351: DMMODEL_DM1 adds dm1, then the
            // DMMODEL/OLD/DM1 block adds mean + cw_0..2, and the
            // DMMODEL/YEAR/DM1 block adds the six annual rows.
            if (upper_cname == "DMMODEL_DM1") {
                push_dmmodel({ DmmodelConstraintRow::Kind::Dm1, 0 });
            }
            push_dmmodel({ DmmodelConstraintRow::Kind::MeanDm, 0 });
            for (int order = 0; order < 3; ++order) {
                push_dmmodel({ DmmodelConstraintRow::Kind::Cw, order });
            }
            for (int order = 0; order < 6; ++order) {
                push_dmmodel({ DmmodelConstraintRow::Kind::Year, order });
            }
        } else if (upper_cname == "DMMODEL_PX") {
            // readParfile.C:1339: constraint_dmmodel_cw_px (annual PX term).
            push_dmmodel({ DmmodelConstraintRow::Kind::CwPx, 6 });
        } else if (upper_cname == "NE_SW_IFUNC_SIN"
                   || upper_cname == "NE_SW_IFUNC_SIGMA") {
            // readParfile.C:1277-1291: the rest of the line is parsed with
            // sscanf("%lg %lg %lg %lg %lg") / sscanf("%lg").
            NeSwIfuncConstraint constraint;
            constraint.is_sin = upper_cname == "NE_SW_IFUNC_SIN";
            if (constraint.is_sin) {
                if (!(stream >> constraint.mean >> constraint.amp >> constraint.t0
                      >> constraint.period >> constraint.err)) {
                    PHAMETRON_THROW(ParFileError,
                                    "{}:{}: CONSTRAIN NE_SW_IFUNC_SIN needs "
                                    "'<mean> <amp> <t0> <period> <err>'",
                                    path,
                                    line_number);
                }
            } else {
                if (!(stream >> constraint.err)) {
                    PHAMETRON_THROW(ParFileError,
                                    "{}:{}: CONSTRAIN NE_SW_IFUNC_SIGMA needs "
                                    "'<err>'",
                                    path,
                                    line_number);
                }
            }
            cfg.ne_sw_ifunc_constraints.push_back(constraint);
            log_row(ConstraintOrderEntry::Family::NeSw,
                    cfg.ne_sw_ifunc_constraints.size() - 1,
                    constraint.is_sin ? 0 : 1);
        } else if (upper_cname == "PARAM") {
            // readParfile.C:1270-1278: the rest of the line is
            // "<name> <value> <error>" (t2fit.C parses it with
            // sscanf("%s %s %lg")).
            std::string pname;
            std::string target;
            std::string err_text;
            if (!(stream >> pname >> target >> err_text)) {
                PHAMETRON_THROW(ParFileError,
                                "{}:{}: CONSTRAIN PARAM needs '<name> <value> "
                                "<error>'",
                                path,
                                line_number);
            }
            double uncertainty = 0.0;
            try {
                uncertainty = static_cast<double>(
                    parse_number_strict(err_text, "CONSTRAIN PARAM error"));
            } catch (const Error& error) {
                PHAMETRON_THROW(ParFileError,
                                "{}:{}: CONSTRAIN PARAM: {}",
                                path,
                                line_number,
                                error.what());
            }
            model.config().parameter_priors.push_back(
                ParameterPrior{ pname, target, uncertainty });
            log_row(ConstraintOrderEntry::Family::Param, cfg.parameter_priors.size() - 1);
        } else if (upper_cname == "IFUNC_COV") {
            // readParfile.C:1294-1303: the rest of the line names the
            // covariance description (plain DCF file or MODEL script —
            // fgets takes the whole remainder, the reference then skips
            // leading whitespace when opening it). One row per IFUNC table
            // point is assembled in fit/design_matrix.
            std::string filename;
            if (!(stream >> filename)) {
                PHAMETRON_THROW(ParFileError,
                                "{}:{}: CONSTRAIN IFUNC_COV needs a "
                                "covariance file path",
                                path,
                                line_number);
            }
            model.config().ifunc_cov_files.push_back(filename);
            log_row(ConstraintOrderEntry::Family::IfuncCov,
                    cfg.ifunc_cov_files.size() - 1);
        } else if (upper_cname == "IFUNC_ONLYF0F1") {
            // readParfile.C:1357-1361: the three polynomial rows
            // (constraint_ifunc_0/1/2 — mean, linear, quadratic in
            // T[k] - PEPOCH).
            push_ifunc({ IfuncConstraintRow::Kind::Poly, 0 });
            push_ifunc({ IfuncConstraintRow::Kind::Poly, 1 });
            push_ifunc({ IfuncConstraintRow::Kind::Poly, 2 });
        } else if (upper_cname == "IFUNC_XZERO") {
            // readParfile.C:1363-1365: constraint_ifunc_x0 — anchor the
            // first table value (column 0) to zero.
            push_ifunc({ IfuncConstraintRow::Kind::X0, 0 });
        } else if (upper_cname == "IFUNC_ONLYPHI0") {
            // readParfile.C:1367-1369: constraint_ifunc_0 only (mean).
            push_ifunc({ IfuncConstraintRow::Kind::Poly, 0 });
        } else if (upper_cname == "IFUNC_NOF0F1") {
            // readParfile.C:1371-1381: mean + the six annual rows.
            push_ifunc({ IfuncConstraintRow::Kind::Poly, 0 });
            for (int order = 0; order < 6; ++order) {
                push_ifunc({ IfuncConstraintRow::Kind::Year, order });
            }
        } else if (upper_cname == "IFUNC") {
            // readParfile.C:1384-1394: mean/linear/quadratic + the six
            // annual rows (the full IFUNC constraint family).
            for (int order = 0; order < 3; ++order) {
                push_ifunc({ IfuncConstraintRow::Kind::Poly, order });
            }
            for (int order = 0; order < 6; ++order) {
                push_ifunc({ IfuncConstraintRow::Kind::Year, order });
            }
        } else if (upper_cname == "QIFUNC_P" || upper_cname == "QIFUNC_P_OFFSET"
                   || upper_cname == "QIFUNC_P_F0F1" || upper_cname == "QIFUNC_P_YEAR") {
            // readParfile.C:1410-1426: three independent ifs — the bare
            // QIFUNC_p spelling adds Poly 0, Poly 1/2 and the six annual
            // rows (9 rows: constraint_quad_ifunc_p_0/1/2 +
            // constraint_qifunc_p_year_sin/cos/xsin/xcos/sin2/cos2).
            if (upper_cname == "QIFUNC_P" || upper_cname == "QIFUNC_P_OFFSET") {
                push_qifunc(false, { IfuncConstraintRow::Kind::Poly, 0 });
            }
            if (upper_cname == "QIFUNC_P" || upper_cname == "QIFUNC_P_F0F1") {
                push_qifunc(false, { IfuncConstraintRow::Kind::Poly, 1 });
                push_qifunc(false, { IfuncConstraintRow::Kind::Poly, 2 });
            }
            if (upper_cname == "QIFUNC_P" || upper_cname == "QIFUNC_P_YEAR") {
                for (int order = 0; order < 6; ++order) {
                    push_qifunc(false, { IfuncConstraintRow::Kind::Year, order });
                }
            }
        } else if (upper_cname == "QIFUNC_C" || upper_cname == "QIFUNC_C_OFFSET"
                   || upper_cname == "QIFUNC_C_F0F1" || upper_cname == "QIFUNC_C_YEAR") {
            // readParfile.C:1427-1440: the cross-table twins.
            if (upper_cname == "QIFUNC_C" || upper_cname == "QIFUNC_C_OFFSET") {
                push_qifunc(true, { IfuncConstraintRow::Kind::Poly, 0 });
            }
            if (upper_cname == "QIFUNC_C" || upper_cname == "QIFUNC_C_F0F1") {
                push_qifunc(true, { IfuncConstraintRow::Kind::Poly, 1 });
                push_qifunc(true, { IfuncConstraintRow::Kind::Poly, 2 });
            }
            if (upper_cname == "QIFUNC_C" || upper_cname == "QIFUNC_C_YEAR") {
                for (int order = 0; order < 6; ++order) {
                    push_qifunc(true, { IfuncConstraintRow::Kind::Year, order });
                }
            }
        } else if (upper_cname == "TEL_DX" || upper_cname == "TEL_DY"
                   || upper_cname == "TEL_DZ") {
            // readParfile.C:1396-1408: each line appends three rows
            // (constraint_tel_d*_0/1/2).
            ConstraintOrderEntry::Family family = ConstraintOrderEntry::Family::TelDx;
            if (upper_cname == "TEL_DX") {
                model.config().constrain_tel_dx = true;
                family = ConstraintOrderEntry::Family::TelDx;
            } else if (upper_cname == "TEL_DY") {
                model.config().constrain_tel_dy = true;
                family = ConstraintOrderEntry::Family::TelDy;
            } else {
                model.config().constrain_tel_dz = true;
                family = ConstraintOrderEntry::Family::TelDz;
            }
            log_row(family, 0, 0);
            log_row(family, 0, 1);
            log_row(family, 0, 2);
        }
        // Other CONSTRAIN variants (QUAD_OM / quad_ifunc families): not
        // consumed by the reference either — parsed and ignored.
        return;
    }
    if (upper_name == "TNSHAPELETEVENT") {
        // readParfile.C:1999-2032:
        //   TNShapeletEvent <N> <pos> <width> <fscale> <c0..cN-1> <fitflag>
        // (fscanf token stream; a missing coefficient stops the read leaving
        // the rest zero; fitflag defaults to 0 when absent).
        std::istringstream stream(raw_line);
        std::string keyword;
        ShapeletEvent event;
        double fscale = 0;
        stream >> keyword >> event.n >> event.pos >> event.width >> fscale;
        event.fscale = fscale;
        if (event.n > kMaxShapeletCoef) {
            PHAMETRON_LOG_WARN("io.parfile",
                               "Max number of Shapelet coefs is {}",
                               kMaxShapeletCoef);
            event.n = kMaxShapeletCoef;
        }
        for (int icoef = 0; icoef < event.n; ++icoef) {
            if (!(stream >> event.coef[static_cast<std::size_t>(icoef)])) {
                PHAMETRON_LOG_WARN("io.parfile",
                                   "Couldn't read Shape coef for shape {} coef={}; "
                                   "setting coefs to zero.",
                                   model.shapelets().size(),
                                   icoef);
                break;
            }
        }
        int fitflag = 0;
        if (stream >> fitflag) {
            event.fitflag = fitflag;
        }
        if (!(event.fscale == 0 || event.fscale == 2)) {
            PHAMETRON_THROW(NotImplemented,
                            "Currently only can handle shapelets with freq scale "
                            "2.0 (DM) or 0.0 (red)");
        }
        model.shapelets().push_back(event);
        return;
    }
    if (upper_name == "NE_SW_IFUNC") {
        // readValue into param_ne_sw_ifunc: the gate parameter carrying the
        // fit flag; the table rows are _NE_SW lines.
        ParameterValue gate;
        gate.name = "NE_SW_IFUNC";
        gate.value = parse_number_strict(parsed.value_text, "NE_SW_IFUNC value");
        gate.is_set = true;
        gate.is_fitted = parsed.fit_flag == 1;
        gate.is_global_fit = parsed.fit_flag == 2;
        model.set_parameter(std::move(gate));
        return;
    }
    if (upper_name == "_NE_SW") {
        // _NE_SW <mjd> <value> <err> rows (readParfile.C:1242-1253).
        std::istringstream stream(raw_line);
        std::string keyword;
        double t = 0, v = 0, e = 0;
        if (!(stream >> keyword >> t >> v >> e)) {
            PHAMETRON_THROW(ParFileError,
                            "{}:{}: _NE_SW needs '<mjd> <value> <err>'",
                            path,
                            line_number);
        }
        IfuncState& table = model.ne_sw_ifunc_table();
        table.t.push_back(t);
        table.v.push_back(v);
        table.e.push_back(e);
        return;
    }
    if (phametron::apply_gw_line(upper_name, raw_line, model)) {
        return;
    }
    // FD family: FDJUMP*/FDJUMP_SCALE/FDJUMPLOG/FD<n>JUMP handled here;
    // FDDC/FDDI/FD1..FD9 fall through to the registry (readParfile.C:342-462
    // order — the FD-prefix branch runs before the JUMP keyword match).
    if (phametron::apply_fd_line(upper_name, raw_line, model)) {
        return;
    }
    // Satellite clock-offset / dead velocity table rows (readParfile.C:
    // 1579-1650) — after the exact-keyword registry branches so the scalar
    // STEL_CLK_OFFS gate still reaches the registry (its alias handles it).
    if (phametron::apply_clk_offs_line(upper_name, raw_line, model)) {
        return;
    }
    if (phametron::apply_wave_line(upper_name, raw_line, model)) {
        return;
    }
    if (upper_name == "SORBIFUNC") {
        // readParfile.C:574: readValue into param_orbifunc (val[0] = the
        // interpolation mode; paramSet[0]=1 gates the ELL1 ORBIFUNC block).
        // SIFUNC's mode is still param_ifunc (default val[0]=0 = step).
        std::istringstream rest_stream(raw_line);
        std::string keyword;
        int mode = 0;
        rest_stream >> keyword >> mode;
        int fit_flag = 0;
        rest_stream >> fit_flag;
        ParameterValue gate;
        gate.name = "ORBIFUNC";
        gate.value = mode;
        gate.is_set = true;
        gate.fit_flag = fit_flag;
        gate.is_fitted = fit_flag == 1;
        gate.is_global_fit = fit_flag == 2;
        model.set_parameter(std::move(gate));
        return;
    }
    if (upper_name == "SIFUNC") {
        // readValue into param_ifunc (readParfile.C:573): val[0] = the
        // interpolation mode, fitFlag[0] = the optional second token — the
        // gate that enables the IFUNC fit columns (fillFitInfo's
        // fitFlag==1 gate). Without the gate parameter neither the column
        // block nor the outpar's SIFUNC echo can fire.
        std::istringstream rest_stream(raw_line);
        std::string keyword;
        int mode = 0;
        rest_stream >> keyword >> mode;
        model.config().ifunc_mode = mode;
        int fit_flag = 0;
        rest_stream >> fit_flag; // absent token keeps fit_flag 0
        ParameterValue gate;
        gate.name = "IFUNC";
        gate.value = mode;
        gate.is_set = true;
        gate.fit_flag = fit_flag;
        gate.is_fitted = fit_flag == 1;
        gate.is_global_fit = fit_flag == 2;
        model.set_parameter(std::move(gate));
        return;
    }
    // ORBIFUNC<n> T V E (readParfile.C:1549): the index is written
    // glued to the keyword ("ORBIFUNC3 ...") — sscanf(str+8) reads it
    // from inside the token; a space before the number is unparseable
    // in TEMPO2 itself (the number lands on stack garbage).
    if (upper_name.rfind("ORBIFUNC", 0) == 0 && upper_name.size() > 8) {
        const std::string index_text = upper_name.substr(8);
        int index = 0;
        try {
            index = std::stoi(index_text);
        } catch (const std::invalid_argument&) {
            index = -1;
        }
        if (index < 1) {
            PHAMETRON_THROW(ParFileError,
                            "{}:{}: ORBIFUNC index must be a positive integer "
                            "glued to the keyword (e.g. 'ORBIFUNC3 ...')",
                            path,
                            line_number);
        }
        // The row carries <T(MJD)> <V(orbits)> [<E>] after the keyword.
        std::istringstream rest_stream(raw_line);
        std::string keyword;
        double time_mjd = 0, value_orbits = 0;
        rest_stream >> keyword >> time_mjd >> value_orbits;
        model.add_orbifunc_entry(index, time_mjd, value_orbits);
        return;
    }
    if (upper_name == "JUMP" || upper_name == "SATJUMP") {
        std::string rest = raw_line;
        const std::size_t first = rest.find_first_not_of(" \t");
        if (first != std::string::npos) {
            rest = rest.substr(first);
        }
        // Strip the keyword itself (first token) and pass the remainder.
        const std::size_t keyword_end = rest.find_first_of(" \t");
        if (keyword_end != std::string::npos) {
            rest = rest.substr(keyword_end + 1);
        } else {
            rest.clear();
        }
        try {
            JumpSpec jump = parse_jump_spec(rest);
            if (upper_name == "SATJUMP") {
                jump.is_sat_jump = true;
            }
            model.add_jump(std::move(jump));
        } catch (const Error& error) {
            PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
        }
        return;
    }
    if (upper_name == "PHASE") {
        // readParfile.C:1681-1688: `PHASE <int dir> <mjd>` (fscanf "%d %s").
        // The tokenizer puts dir in value_text and the MJD in extra[0].
        PhaseJumpSpec jump;
        try {
            jump.dir =
                static_cast<int>(parse_number_strict(parsed.value_text, "PHASE dir"));
            if (parsed.extra.empty()) {
                PHAMETRON_THROW(ParFileError, "PHASE needs '<dir> <mjd>'");
            }
            jump.mjd = parse_number_strict(parsed.extra[0], "PHASE mjd");
        } catch (const Error& error) {
            PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
        }
        model.add_phase_jump(jump);
        return;
    }

    const ParameterDescriptor* descriptor = registry.lookup(parsed.name);
    if (descriptor == nullptr) {
        if (strict_unknown) {
            // --strict-par (docs/DESIGN.md §11): unknown parameters become a
            // hard parse error instead of a warning + verbatim retention.
            PHAMETRON_THROW(ParFileError,
                            "{}:{}: unknown parameter '{}'",
                            path,
                            line_number,
                            parsed.name);
        }
        // Unknown parameters are preserved verbatim and echoed on output —
        // never silently dropped (docs/DESIGN.md §11).
        PHAMETRON_LOG_WARN("io.parfile",
                           "unknown parameter '{}' at {}:{} — kept verbatim",
                           parsed.name,
                           path,
                           line_number);
        model.add_unknown_line(raw_line);
        return;
    }
    try {
        descriptor->apply(model, parsed);
    } catch (const Error& error) {
        // Re-throw with file/line context attached.
        PHAMETRON_THROW(ParFileError, "{}:{}: {}", path, line_number, error.what());
    }
}

std::vector<std::pair<std::string, ParsedParLine>>
tokenize_par_file(const std::string& path)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open par file '{}' (errno {})",
                        path,
                        errno);
    }
    std::vector<std::pair<std::string, ParsedParLine>> lines;
    std::string raw_line;
    int line_number = 0;
    while (std::getline(file, raw_line)) {
        ++line_number;
        ParsedParLine parsed;
        if (tokenize_par_line(raw_line, parsed, line_number)) {
            lines.emplace_back(raw_line, std::move(parsed));
        }
    }
    return lines;
}

TimingModel read_par_file(const std::string& path, bool strict_unknown)
{
    std::ifstream file(path);
    if (!file) {
        PHAMETRON_THROW(FileNotFound,
                        "cannot open par file '{}' (errno {})",
                        path,
                        errno);
    }

    TimingModel model;
    std::string raw_line;
    int line_number = 0;
    while (std::getline(file, raw_line)) {
        ++line_number;
        ParsedParLine parsed;
        if (!tokenize_par_line(raw_line, parsed, line_number)) {
            continue; // blank or comment
        }
        apply_par_line_to_model(model,
                                raw_line,
                                parsed,
                                path,
                                line_number,
                                strict_unknown);
    }
    PHAMETRON_LOG_INFO("io.parfile",
                       "loaded {}: {} parameters, {} unknown lines, name='{}'",
                       path,
                       model.parameters().size(),
                       model.unknown_lines().size(),
                       model.config().pulsar_name);
    // readParfile.C:2479-2492: an unset POSEPOCH/DMEPOCH is materialised as
    // a copy of PEPOCH (copyParam — value, errors and fit flags), which is
    // why the reference's outpar always carries both epoch lines. The
    // dynamic accessors (position_reference_epoch and the DM paths) fall
    // back to PEPOCH as well; the materialised copies exist for the output
    // echo and the DM sinusoid epoch lookups.
    if (const ParameterValue* pepoch = model.find_parameter("PEPOCH");
        pepoch != nullptr && pepoch->is_set) {
        for (const char* epoch_name : { "POSEPOCH", "DMEPOCH" }) {
            if (const ParameterValue* epoch = model.find_parameter(epoch_name);
                epoch == nullptr || !epoch->is_set) {
                ParameterValue copy;
                copy.name = epoch_name;
                copy.value = pepoch->value;
                copy.uncertainty = pepoch->uncertainty;
                copy.prefit_value = pepoch->prefit_value;
                copy.fit_flag = pepoch->fit_flag;
                copy.is_set = true;
                copy.is_fitted = pepoch->is_fitted;
                copy.is_global_fit = pepoch->is_global_fit;
                model.set_parameter(std::move(copy));
            }
        }
    }
    // Parameter links (DSHK PX / SINI KIN / KIN STIG / DMMODEL DM): derive
    // the linked values from their sources right after parsing — the
    // reference materialises them in preProcess.C:148-156 and re-evaluates
    // via getParameterValue per use.
    resolve_parameter_links(model);
    if (model.config().ecl_coord) {
        // TEMPO2 checkAllSet: ELONG/ELAT must appear as a complete pair (the
        // pseudo-frame single-coordinate mode is not ported).
        const ParameterValue* raj = model.find_parameter("RAJ");
        const ParameterValue* decj = model.find_parameter("DECJ");
        const ParameterValue* melong = model.find_parameter("PMELONG");
        const ParameterValue* melat = model.find_parameter("PMELAT");
        const bool position_ok =
            raj != nullptr && raj->is_set && decj != nullptr && decj->is_set;
        const bool pm_ok =
            (melong != nullptr && melong->is_set) == (melat != nullptr && melat->is_set);
        if (!position_ok || !pm_ok) {
            PHAMETRON_THROW(ParFileError,
                            "ecliptic coordinates require ELONG+ELAT (and "
                            "PMELONG+PMELAT when proper motion is given)");
        }
    }
    return model;
}

/// The noise block of the output .par (textOutput.C:1495-1660 layout:
/// T2EFAC, T2EQUAD, TNGlobalEF/EQ when non-zero, TNEF, TNEQ, TNECORR,
/// TNSECORR — ECORR round-trips under its TNECORR alias — then the
/// TempoNest spectral hyperparameters with textOutput's gates).
void write_noise_block(std::ostream& file, const NoiseParameters& noise)
{

    for (const NoiseSpec& efac : noise.t2_efac) {
        file << "T2EFAC " << efac.flag_id << " " << efac.flag_val << " " << efac.value
             << "\n";
    }
    for (const NoiseSpec& equad : noise.t2_equad) {
        file << "T2EQUAD " << equad.flag_id << " " << equad.flag_val << " " << equad.value
             << "\n";
    }
    if (noise.tn_global_ef != 0) {
        file << "TNGlobalEF " << noise.tn_global_ef << "\n";
    }
    if (noise.tn_global_eq != 0) {
        file << "TNGlobalEQ " << noise.tn_global_eq << "\n";
    }
    for (const NoiseSpec& efac : noise.tnef) {
        file << "TNEF " << efac.flag_id << " " << efac.flag_val << " " << efac.value
             << "\n";
    }
    for (const NoiseSpec& equad : noise.tneq) {
        file << "TNEQ " << equad.flag_id << " " << equad.flag_val << " " << equad.value
             << "\n";
    }
    for (const NoiseSpec& ecorr : noise.ecorr) {
        file << "TNECORR " << ecorr.flag_id << " " << ecorr.flag_val << " " << ecorr.value
             << "\n";
    }
    for (const NoiseSpec& nsecorr : noise.nsecorr) {
        file << "TNSECORR " << nsecorr.flag_id << " " << nsecorr.flag_val << " "
             << nsecorr.value << "\n";
    }
    // TempoNest spectral hyperparameters (textOutput.C:1534-1660 gates
    // and %g/%i/%lf formats verbatim).
    if (noise.tn_dm_amp != 0 && noise.tn_dm_gam != 0) {
        file << "TNDMAmp " << noise.tn_dm_amp << "\n";
        file << "TNDMGam " << noise.tn_dm_gam << "\n";
        file << "TNDMC " << noise.tn_dm_c << "\n";
        if (noise.tn_dm_log_freqs > 0) {
            file << "TNDMFLog " << noise.tn_dm_log_freqs << "\n";
            file << "TNDMFLog_factor " << noise.tn_dm_log_factor << "\n";
        }
    }
    if (noise.tn_red_amp != 0 && noise.tn_red_gam != 0) {
        file << "TNRedAmp " << noise.tn_red_amp << "\n";
        file << "TNRedGam " << noise.tn_red_gam << "\n";
        file << "TNRedC " << noise.tn_red_c << "\n";
        if (noise.tn_red_log_freqs > 0) {
            file << "TNRedFLog " << noise.tn_red_log_freqs << "\n";
            file << "TNRedFLog_factor " << noise.tn_red_log_factor << "\n";
        }
        if (noise.tn_red_amp2 != 0 && noise.tn_red_gam2 != 0) {
            file << "TNRedAmp2 " << noise.tn_red_amp2 << "\n";
            file << "TNRedGam2 " << noise.tn_red_gam2 << "\n";
        }
    }
    if (noise.tn_qp_period > 0) {
        file << "TN_QpPeriod " << noise.tn_qp_period << "\n";
        file << "TN_QpRatio " << noise.tn_qp_ratio << "\n";
        file << "TN_QpLam " << noise.tn_qp_lam << "\n";
        file << "TN_QpSig " << noise.tn_qp_sig << "\n";
    }
    if (noise.tn_red_flow != 0) {
        file << "TNRedFLow " << noise.tn_red_flow << "\n";
    }
    if (noise.tn_subtract_white == 1) {
        file << "TNsubtractWhite 1\n";
    }
    // TNGroupNoise/TNBandNoise lines (textOutput.C:1608-1623, between
    // TNRedFLow and the TNsubtract* flags).
    for (const NoiseParameters::GroupNoiseSpec& group : noise.group) {
        file << "TNGroupNoise " << group.flag_id << " " << group.flag_val << " "
             << group.amp << " " << group.gam << " " << group.c << "\n";
    }
    for (const NoiseParameters::BandNoiseSpec& b : noise.band) {
        file << "TNBandNoise " << b.lf << " " << b.hf << " " << b.amp << " " << b.gam
             << " " << b.c << "\n";
    }
    if (noise.tn_subtract_red == 1) {
        file << "TNsubtractRed 1\n";
    }
    if (noise.tn_subtract_dm == 1) {
        file << "TNsubtractDM 1\n";
    }
    // SWGP block + TNsubtractSWGP (textOutput.C:1636-1653) and the chromatic
    // block (textOutput.C:1548-1560; CHROM_INDEX is echoed when only the
    // index is set).
    if (noise.swgp_amp != 0 && noise.swgp_gam != 0) {
        file << "SWGPAmp " << noise.swgp_amp << "\n";
        file << "SWGPGam " << noise.swgp_gam << "\n";
        file << "SWGPC " << noise.swgp_c << "\n";
    }
    if (noise.tn_subtract_swgp == 1) {
        file << "TNsubtractSWGP 1\n";
    }
    if (noise.tn_chrom_amp != 0 && noise.tn_chrom_gam != 0) {
        file << "TNChromAmp " << noise.tn_chrom_amp << "\n";
        file << "TNChromGam " << noise.tn_chrom_gam << "\n";
        file << "TNChromIdx " << noise.tn_chrom_idx << "\n";
        file << "TNChromC " << noise.tn_chrom_c << "\n";
        if (noise.tn_chrom_log_freqs > 0) {
            file << "TNChromFLog " << noise.tn_chrom_log_freqs << "\n";
            file << "TNChromFLog_factor " << noise.tn_chrom_log_factor << "\n";
        }
    } else if (noise.tn_chrom_idx != 0) {
        file << "CHROM_INDEX " << noise.tn_chrom_idx << "\n";
    }
    if (noise.tn_subtract_chrom == 1) {
        file << "TNsubtractChrom 1\n";
    }
}

/// The IFUNC/DMMODEL table block (textOutput.C:1680-1740 gates and
/// formats). `toas` (optional) resolves the PHASE anchors — the reference
/// stores the resolved anchor TOA at preprocess time
/// (preProcessSimple.C:500-512) and echoes its SAT + 1 s
/// (textOutput.C:1697-1699).
void write_table_block(std::ostream& file,
                       const TimingModel& model,
                       const std::vector<ToaInput>* toas)
{
    const ParameterValue* ifunc = model.find_parameter("IFUNC");
    if (ifunc != nullptr && ifunc->is_set) {
        const IfuncState& table = model.ifunc_table();
        char buffer[96];
        // textOutput.C:1688 echoes the raw fitFlag (0/1/2 — flag 2 for a
        // globally-fitted IFUNC).
        const int ifunc_flag =
            ifunc->fit_flag != 0
                ? ifunc->fit_flag
                : (ifunc->is_fitted ? 1 : (ifunc->is_global_fit ? 2 : 0));
        std::snprintf(buffer,
                      sizeof(buffer),
                      "SIFUNC %d %d\n",
                      static_cast<int>(ifunc->value),
                      ifunc_flag);
        file << buffer;
        for (std::size_t i = 0; i < table.t.size(); ++i) {
            std::snprintf(buffer,
                          sizeof(buffer),
                          "IFUNC%zu %.15f %.10f %.10f\n",
                          i + 1,
                          static_cast<double>(table.t[i]),
                          static_cast<double>(table.v[i]),
                          static_cast<double>(table.e[i]));
            file << buffer;
        }
    }
    // _NE_SW rows (textOutput.C:1745-1752): emitted when the gate is set.
    const ParameterValue* ne_sw_ifunc = model.find_parameter("NE_SW_IFUNC");
    if (ne_sw_ifunc != nullptr && ne_sw_ifunc->is_set) {
        const IfuncState& table = model.ne_sw_ifunc_table();
        for (std::size_t i = 0; i < table.t.size(); ++i) {
            char buffer[128];
            std::snprintf(buffer,
                          sizeof(buffer),
                          "_NE_SW \t %.15g %.15g %.15g\n",
                          static_cast<double>(table.t[i]),
                          static_cast<double>(table.v[i]),
                          static_cast<double>(table.e[i]));
            file << buffer;
        }
    }
    // PHASE pulse-numbering offsets (textOutput.C:1695-1700): `PHASE %+d
    // %.14g` with the anchor TOA's SAT + 1 s (the reference's resolved
    // anchor from preProcessSimple.C:500-512).
    for (const PhaseJumpSpec& jump : model.phase_jumps()) {
        if (jump.dir == 0) {
            continue;
        }
        if (toas != nullptr && !toas->empty()) {
            std::size_t anchor = toas->size();
            for (std::size_t k = 1; k < toas->size(); ++k) {
                if (static_cast<double>((*toas)[k].site_arrival_time.days)
                    > static_cast<double>(jump.mjd)) {
                    anchor = k - 1;
                    break;
                }
            }
            if (anchor < toas->size()) {
                const double echo_mjd = static_cast<double>(
                    (*toas)[anchor].site_arrival_time.days + 1.0L / 86400.0L);
                char buffer[64];
                std::snprintf(buffer,
                              sizeof(buffer),
                              "PHASE %+d %.14g\n",
                              jump.dir,
                              echo_mjd);
                file << buffer;
                continue;
            }
            // No anchor: the reference reads obsn[-1] (undefined) — skip.
            continue;
        }
        char buffer[64];
        std::snprintf(buffer,
                      sizeof(buffer),
                      "PHASE %+d %.14g\n",
                      jump.dir,
                      static_cast<double>(jump.mjd));
        file << buffer;
    }
    // DM_SERIES echo (textOutput.C:1703-1717): written when DM2 or a higher
    // derivative is set in the par — POLY for dm_series_poly, TAYLOR
    // otherwise (the default; preProcess.C assumes Taylor when unset).
    {
        bool has_dm_derivative = false;
        for (int k = 2; k <= 9; ++k) {
            const ParameterValue* dmk = model.find_parameter("DM" + std::to_string(k));
            if (dmk != nullptr && dmk->is_set) {
                has_dm_derivative = true;
                break;
            }
        }
        if (has_dm_derivative) {
            file << (model.config().dm_series_poly ? "DM_SERIES POLY\n"
                                                   : "DM_SERIES TAYLOR\n");
        }
    }
    const ParameterValue* dmmodel = model.find_parameter("DMMODEL");
    if (dmmodel != nullptr && dmmodel->is_set) {
        const DmoffsState& table = model.dmoffs_table();
        char buffer[96];
        // textOutput.C:1722-1724 echoes the raw fitFlag (2 for global fits).
        const int dm_flag =
            dmmodel->fit_flag != 0
                ? dmmodel->fit_flag
                : (dmmodel->is_fitted ? 1 : (dmmodel->is_global_fit ? 2 : 0));
        if (normalize_param_name(dmmodel->text) == "DM") {
            std::snprintf(buffer, sizeof(buffer), "DMMODEL DM %d\n", dm_flag);
            file << buffer;
        } else {
            std::snprintf(buffer,
                          sizeof(buffer),
                          "DMMODEL %.14Lg %d\n",
                          dmmodel->value,
                          dm_flag);
            file << buffer;
        }
        const bool use_dmoff =
            table.dm_mjd.size() == table.cm_mjd.size()
            && (table.cm_mjd.empty() || table.dm_mjd[0] == table.cm_mjd[0]);
        if (use_dmoff) {
            for (std::size_t i = 0; i < table.dm_mjd.size(); ++i) {
                std::snprintf(buffer,
                              sizeof(buffer),
                              "DMOFF\t %.15g %.15g %.15g\n",
                              static_cast<double>(table.dm_mjd[i]),
                              static_cast<double>(table.dm[i]),
                              static_cast<double>(table.e_dm[i]));
                file << buffer;
            }
        } else {
            for (std::size_t i = 0; i < table.dm_mjd.size(); ++i) {
                std::snprintf(buffer,
                              sizeof(buffer),
                              "_DM\t %.15g %.15g %.15g\n",
                              static_cast<double>(table.dm_mjd[i]),
                              static_cast<double>(table.dm[i]),
                              static_cast<double>(table.e_dm[i]));
                file << buffer;
            }
            for (std::size_t i = 0; i < table.cm_mjd.size(); ++i) {
                std::snprintf(buffer,
                              sizeof(buffer),
                              "_CM\t %.15g %.15g %.15g\n",
                              static_cast<double>(table.cm_mjd[i]),
                              static_cast<double>(table.cm[i]),
                              static_cast<double>(table.e_cm[i]));
                file << buffer;
            }
        }
    }
}

/// The constraint block written by the reference's outpar (textOutput.C:
/// 1753-1782): CONSTRAINT_EFACTOR when constraints exist, plus the
/// `CONSTRAIN DMMODEL` / `CONSTRAIN PARAM` / `CONSTRAIN NE_SW_IFUNC_*`
/// echoes. Ordered DMMODEL -> PARAM -> NE_SW_IFUNC_SIN -> NE_SW_IFUNC_SIGMA
/// as in the reference loops.
void write_constraints_block(std::ostream& file, const TimingModel& model)
{
    const auto& cfg = model.config();
    if (cfg.constrain_auto) {
        file << "CONSTRAIN AUTO\n";
        file << "CONSTRAINT_EFACTOR " << cfg.constraint_efactor << "\n";
        return;
    }
    bool has_constraints =
        cfg.constrain_dmmodel_mean || !cfg.dmmodel_constraints.empty()
        || !cfg.ifunc_constraints.empty() || !cfg.qifunc_p_constraints.empty()
        || !cfg.qifunc_c_constraints.empty() || !cfg.ne_sw_ifunc_constraints.empty()
        || !cfg.parameter_priors.empty() || !cfg.ifunc_cov_files.empty()
        || cfg.constrain_tel_dx || cfg.constrain_tel_dy || cfg.constrain_tel_dz;
    if (!has_constraints) {
        return;
    }
    // The reference formats with %g (default precision 6).
    char buffer[512];
    std::snprintf(buffer,
                  sizeof(buffer),
                  "CONSTRAINT_EFACTOR %g\n",
                  cfg.constraint_efactor);
    file << buffer;
    bool has_dmmodel_mean = cfg.constrain_dmmodel_mean;
    for (const DmmodelConstraintRow& row : cfg.dmmodel_constraints) {
        if (row.kind == DmmodelConstraintRow::Kind::MeanDm) {
            has_dmmodel_mean = true;
        }
    }
    if (has_dmmodel_mean) {
        file << "CONSTRAIN DMMODEL\n";
    }
    for (const ParameterPrior& prior : cfg.parameter_priors) {
        std::snprintf(buffer,
                      sizeof(buffer),
                      "CONSTRAIN PARAM %s %s %g\n",
                      prior.parameter.c_str(),
                      prior.target.c_str(),
                      prior.uncertainty);
        file << buffer;
    }
    for (const NeSwIfuncConstraint& constraint : cfg.ne_sw_ifunc_constraints) {
        if (constraint.is_sin) {
            std::snprintf(buffer,
                          sizeof(buffer),
                          "CONSTRAIN NE_SW_IFUNC_SIN %g %g %g %g %g\n",
                          constraint.mean,
                          constraint.amp,
                          constraint.t0,
                          constraint.period,
                          constraint.err);
            file << buffer;
        }
    }
    for (const NeSwIfuncConstraint& constraint : cfg.ne_sw_ifunc_constraints) {
        if (!constraint.is_sin) {
            std::snprintf(buffer,
                          sizeof(buffer),
                          "CONSTRAIN NE_SW_IFUNC_SIGMA %g\n",
                          constraint.err);
            file << buffer;
        }
    }
}

/// The fitwaves block (textOutput.C:1663-1677 gates and formats).
void write_wave_block(std::ostream& file, const TimingModel& model)
{
    const ParameterValue* om = model.find_parameter("WAVE_OM");
    if (om == nullptr || !om->is_set) {
        return;
    }
    char buffer[64];
    const ParameterValue* epoch = model.find_parameter("WAVEEPOCH");
    if (epoch != nullptr && epoch->is_set) {
        std::snprintf(buffer, sizeof(buffer), "%.14Lf", epoch->value);
        file << "WAVEEPOCH " << buffer << "\n";
    }
    std::snprintf(buffer, sizeof(buffer), "%.14Lf", om->value);
    file << "WAVE_OM " << buffer << " 0\n";
    if (model.wave().scale != 0) {
        file << "WAVE_SCALE " << model.wave().scale << "\n";
    }
    for (std::size_t i = 0; i < model.wave().sine.size(); ++i) {
        char amp[80];
        std::snprintf(amp,
                      sizeof(amp),
                      "WAVE%zu %.14g %.14g\n",
                      i + 1,
                      static_cast<double>(model.wave().sine[i]),
                      static_cast<double>(model.wave().cosine[i]));
        file << amp;
    }
    const ParameterValue* om_dm = model.find_parameter("WAVDM_OM");
    if (om_dm != nullptr && om_dm->is_set) {
        const ParameterValue* epoch_dm = model.find_parameter("WAVEEPOCH_DM");
        if (epoch_dm != nullptr && epoch_dm->is_set) {
            std::snprintf(buffer, sizeof(buffer), "%.14Lf", epoch_dm->value);
            file << "WAVEEPOCH_DM " << buffer << "\n";
        }
        std::snprintf(buffer, sizeof(buffer), "%.14Lf", om_dm->value);
        file << "WAVDM_DM " << buffer << " 0\n";
        for (std::size_t i = 0; i < model.wave().sine_dm.size(); ++i) {
            char amp[80];
            std::snprintf(amp,
                          sizeof(amp),
                          "WAVDM%zu %.14g %.14g\n",
                          i + 1,
                          static_cast<double>(model.wave().sine_dm[i]),
                          static_cast<double>(model.wave().cosine_dm[i]));
            file << amp;
        }
    }
}

void write_par_file(const TimingModel& model,
                    const std::string& path,
                    const std::map<std::string, double>& uncertainties,
                    const std::vector<ToaInput>* toas)
{
    std::ofstream file(path);
    if (!file) {
        PHAMETRON_THROW(IoError,
                        "cannot open output par file '{}' (errno {})",
                        path,
                        errno);
    }

    if (!model.config().pulsar_name.empty()) {
        file << "PSRJ " << model.config().pulsar_name << "\n";
    }

    // Configuration keywords: only the ones the .par actually set, so pure
    // .par files round-trip without invented defaults.
    if (!model.config().ephem.empty()) {
        if (model.config().eph_file_kw) {
            file << "EPH_FILE " << model.config().ephem << "\n";
        } else {
            file << "EPHEM " << model.config().ephem << "\n";
        }
    }
    if (!model.config().clk.empty())
        file << "CLK " << model.config().clk << "\n";
    if (model.config().weighted_fit)
        file << "MODE 1\n";
    if (!model.config().units.empty())
        file << "UNITS " << model.config().units << "\n";
    if (!model.config().timeeph.empty())
        file << "TIMEEPH " << model.config().timeeph << "\n";
    if (!model.config().t2c.empty())
        file << "T2C " << model.config().t2c << "\n";
    if (!model.config().refphs_text.empty())
        file << "REFPHS " << model.config().refphs_text << "\n";
    // WHITE_NOISE_MODEL echo (textOutput.C:1785-1788).
    if (!model.config().white_noise_model_file.empty())
        file << "WHITE_NOISE_MODEL " << model.config().white_noise_model_file << "\n";

    // Registration order gives a stable, documented output ordering.
    for (const ParameterDescriptor& descriptor : parameter_registry().all()) {
        const ParameterValue* value = model.find_parameter(descriptor.name);
        if (value == nullptr || !value->is_set || descriptor.kind == ParamKind::Config
            || value->hide_from_output
            // DMMODEL is echoed by the table block below (textOutput.C:1719-
            // 1747, %.14Lg + raw fitFlag, or `DMMODEL DM <flag>` when linked).
            || descriptor.name == "DMMODEL") {
            // hide_from_output: raw helper values (e.g. ELONG before its
            // conversion to RAJ/DECJ) — the converted parameter is echoed
            // instead, matching the reference engine's outpar.
            continue;
        }
        file << descriptor.name << " ";
        if (descriptor.kind == ParamKind::Numeric) {
            // %.*Lg round-trips long doubles; TEMPO2 prints par values alike.
            const int buffer_size = 128;
            char buffer[buffer_size];
            std::snprintf(buffer, sizeof(buffer), "%.17Lg", value->value);
            file << buffer;
        } else {
            file << value->text;
        }
        // textOutput writes flag/err only for flag-1 params; a -global
        // (flag-2) parameter echoes its value alone (the flag returns via
        // the next -global run's par).
        if (value->is_fitted) {
            file << " 1";
            const auto it = uncertainties.find(descriptor.name);
            if (it != uncertainties.end()) {
                // TEMPO2 outpar's 4th column: the post-fit uncertainty.
                char err_buffer[64];
                std::snprintf(err_buffer,
                              sizeof(err_buffer),
                              "%.17Lg",
                              static_cast<long double>(it->second));
                file << "  " << err_buffer;
            }
        }
        file << "\n";
        // DM derivative companions DM1..DM9: the registry carries only the
        // DM descriptor (DM1..DM9 are aliases), but the reference's
        // param_dm array echoes the whole set — write the set entries here.
        if (descriptor.name == "DM") {
            for (int k = 1; k <= 9; ++k) {
                const std::string sub = "DM" + std::to_string(k);
                const ParameterValue* dv = model.find_parameter(sub);
                if (dv == nullptr || !dv->is_set) {
                    continue;
                }
                file << sub << " ";
                char buffer[128];
                std::snprintf(buffer, sizeof(buffer), "%.17Lg", dv->value);
                file << buffer;
                if (dv->is_fitted) {
                    file << " 1";
                    const auto it = uncertainties.find(sub);
                    if (it != uncertainties.end()) {
                        char err_buffer[64];
                        std::snprintf(err_buffer,
                                      sizeof(err_buffer),
                                      "%.17Lg",
                                      static_cast<long double>(it->second));
                        file << "  " << err_buffer;
                    }
                }
                file << "\n";
            }
        }
    }

    // CM derivative companions CM1..CM9 (the CM descriptor aliases carry
    // them; the reference echoes each set param_cm slot separately).
    {
        const ParameterValue* cm = model.find_parameter("CM");
        if (cm != nullptr && cm->is_set) {
            for (int k = 1; k <= 9; ++k) {
                const std::string sub = "CM" + std::to_string(k);
                const ParameterValue* cv = model.find_parameter(sub);
                if (cv == nullptr || !cv->is_set) {
                    continue;
                }
                file << sub << " ";
                char buffer[128];
                std::snprintf(buffer, sizeof(buffer), "%.17Lg", cv->value);
                file << buffer;
                if (cv->is_fitted) {
                    file << " 1";
                    const auto it = uncertainties.find(sub);
                    if (it != uncertainties.end()) {
                        char err_buffer[64];
                        std::snprintf(err_buffer,
                                      sizeof(err_buffer),
                                      "%.17Lg",
                                      static_cast<long double>(it->second));
                        file << "  " << err_buffer;
                    }
                }
                file << "\n";
            }
        }
    }

    // JUMP lines (TEMPO2 rewrites the value token inside the condition text:
    // `JUMP <cond-tokens sans value/fit> <updated value> <fit>`).
    for (const JumpSpec& jump : model.jumps()) {
        const std::string key = "JUMP" + std::to_string(model.jumps_index(jump));
        const ParameterValue* value = model.find_parameter(key);
        // Condition tokens without the trailing value/fit pair.
        std::string prefix = jump.condition_text;
        prefix.erase(prefix.find_last_not_of(" \t") + 1);
        // Drop trailing tokens: 2 for range kinds (value, fit), else value+fit
        // are tokens 3-4 (NAME/TEL) or 3-4 (-flag), i.e. also the last 2.
        for (int drop = 0; drop < 2; ++drop) {
            const std::size_t last_space = prefix.find_last_of(" \t");
            if (last_space != std::string::npos) {
                prefix = prefix.substr(0, last_space);
            }
        }
        file << (jump.is_sat_jump ? "SATJUMP " : "JUMP ") << prefix;
        if (value != nullptr) {
            char buffer[128];
            std::snprintf(buffer, sizeof(buffer), " %.17Lg", value->value);
            file << buffer;
        }
        file << (jump.global ? " 2" : (jump.fitted ? " 1" : " 0")) << "\n";
    }

    // FDJUMP lines (textOutput.C:1456-1491): keyword (FDJUMPDM / FDJUMP<n> /
    // FD<n>JUMP per the PINT format flag), the condition tokens as written,
    // the updated value (%.14g) and the fit flag. Unrecognized conditions
    // echo nothing (the reference's if/else chain has no fallback branch).
    {
        const FdJumpState& fd_state = model.fd_jump_state();
        for (std::size_t i = 0; i < fd_state.jumps.size(); ++i) {
            const FdJumpSpec& jump = fd_state.jumps[i];
            if (jump.kind == FdJumpSpec::ConditionKind::Unknown) {
                continue;
            }
            std::string keyword;
            if (jump.index == -2) {
                keyword = "FDJUMPDM";
            } else if (fd_state.pint_format) {
                keyword = "FD" + std::to_string(jump.index) + "JUMP";
            } else {
                keyword = "FDJUMP" + std::to_string(jump.index);
            }
            file << keyword;
            for (const std::string& token : jump.condition_tokens) {
                file << " " << token;
            }
            char buffer[64];
            std::snprintf(buffer,
                          sizeof(buffer),
                          " %.14g %d\n",
                          jump.value,
                          jump.fitted ? 1 : 0);
            file << buffer;
        }
        if (!fd_state.jumps.empty()) {
            // FDJUMPLOG Y/N (PINT format) or FDJUMP_SCALE LOG/LINEAR.
            if (fd_state.pint_format) {
                file << (fd_state.log_scale ? "FDJUMPLOG Y\n" : "FDJUMPLOG N\n");
            } else {
                file << (fd_state.log_scale ? "FDJUMP_SCALE LOG\n"
                                            : "FDJUMP_SCALE LINEAR\n");
            }
        }
    }

    // GW parameters (textOutput lists the param-array entries; only the
    // amplitude/omega parameters are stored there, the positions/epochs are
    // plain psr fields in the reference and are not echo'd).
    {
        const GwState& gw = model.gw();
        auto find_value = [&model](std::initializer_list<const char*> names) {
            for (const char* n : names) {
                const ParameterValue* pv = model.find_parameter(n);
                if (pv != nullptr && pv->is_set) {
                    return pv;
                }
            }
            return static_cast<const ParameterValue*>(nullptr);
        };
        auto write_gw =
            [&file](const char* label, double value, const ParameterValue* pv) {
                if (pv != nullptr && pv->is_fitted) {
                    if (pv->uncertainty > 0) {
                        char buffer[160];
                        std::snprintf(buffer,
                                      sizeof(buffer),
                                      "%s %.17Lg 1 %.17Lg\n",
                                      label,
                                      static_cast<long double>(value),
                                      pv->uncertainty);
                        file << buffer;
                    } else {
                        file << label << " " << value << " 1\n";
                    }
                } else {
                    file << label << " " << value << "\n";
                }
            };
        if (gw.gwm_amp_set[0]) {
            write_gw("GWM_AMP", gw.gwm_amp[0], find_value({ "GWM_AMP", "GWM_A1" }));
        }
        if (gw.gwm_amp_set[1]) {
            write_gw("GWM_AMP_2", gw.gwm_amp[1], find_value({ "GWM_A2" }));
        }
        if (gw.gwcs_amp_set[0]) {
            write_gw("GWCS_AMP1", gw.gwcs_amp[0], find_value({ "GWCS_A1" }));
        }
        if (gw.gwcs_amp_set[1]) {
            write_gw("GWCS_AMP2", gw.gwcs_amp[1], find_value({ "GWCS_A2" }));
        }
        if (gw.gwb_amp_set[0]) {
            write_gw("GWB_AMP", gw.gwb_amp[0], find_value({ "GWB_AMP", "GWB_A1" }));
        }
        if (gw.gwb_amp_set[1]) {
            write_gw("GWB_AMP_2", gw.gwb_amp[1], find_value({ "GWB_A2" }));
        }
        if (gw.gwsingle_set) {
            write_gw("GW_OMEGA", gw.gwsingle, find_value({ "GW_SINGLE" }));
        }
        // GWECC: the reference's outpar only echoes the param_gwecc array
        // entry (GWECC_AMP); the other GWECC_* fields are plain psr struct
        // members and are not written by textOutput.
        if (gw.gwecc_set) {
            write_gw("GWECC_AMP", gw.gwecc_amp, find_value({ "GWECC_AMP" }));
        }
    }
    // TNShapeletEvent lines (textOutput.C:1653-1663).
    for (const ShapeletEvent& event : model.shapelets()) {
        file << "TNShapeletEvent " << event.n << " " << event.pos << " " << event.width
             << " " << event.fscale << " ";
        for (int icoef = 0; icoef < event.n; ++icoef) {
            file << event.coef[static_cast<std::size_t>(icoef)] << " ";
        }
        file << event.fitflag << "\n";
    }
    write_noise_block(file, model.noise());
    write_table_block(file, model, toas);
    write_wave_block(file, model);
    write_constraints_block(file, model);
    for (const std::string& unknown_line : model.unknown_lines()) {
        file << unknown_line << "\n";
    }
    PHAMETRON_LOG_INFO("io.parfile", "wrote {}", path);
}

} // namespace phametron
