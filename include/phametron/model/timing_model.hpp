#pragma once

// TimingModel — the composition container.
//
// TEMPO2's `pulsar` struct packs ~300 flat fields (parameters, TOAs, fit
// state, TempoNest noise state, plugin state) into one god object, and
// `psr[0]` doubles as a global configuration channel. Phametron splits it:
//
//   - TimingModel owns ParameterValues + phase/delay components + the par
//     configuration keywords that describe *this pulsar* (EPHEM, CLK, UNITS);
//   - RuntimeConfig (core/config.hpp, M2) carries process-wide choices;
//   - the TOA sequence is a separate object (io/timfile.hpp + pipeline).
//
// The model is deliberately small in M1: parameters map + one phase component.
// It grows by composition, not by adding fields.

#include "phametron/core/long_double.hpp"
#include "phametron/core/time.hpp"
#include "phametron/model/binary/binary_model.hpp"
#include "phametron/model/component.hpp"
#include "phametron/model/fd.hpp"
#include "phametron/model/gw.hpp"
#include "phametron/model/ifunc_table.hpp"
#include "phametron/model/noise.hpp"
#include "phametron/model/parameter.hpp"
#include "phametron/model/phase_reference.hpp"
#include "phametron/model/quad.hpp"
#include "phametron/model/shapelet.hpp"
#include "phametron/model/toa.hpp"
#include "phametron/model/wave.hpp"

#include "phametron/model/jump.hpp"
#include <array>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace phametron {

/// One parameter instance: current value + fit bookkeeping.
/// (TEMPO2 parallel arrays collapsed into one object; docs/DESIGN.md §7.3.)
struct ParameterValue {
    std::string name;              ///< canonical upper-case name ("F0")
    long_double value = 0;         ///< current value (units: see descriptor)
    long_double uncertainty = 0;   ///< error bar from .par or fit
    long_double prefit_value = 0;  ///< snapshot before fitting
    bool is_fitted = false;        ///< fit flag from .par (1 = fit)
    bool is_global_fit = false;    ///< fit flag 2: fitted GLOBALLY across
                                   ///< pulsars in a -global session (the
                                   ///< value lives in every model, updated
                                   ///< identically)
    int fit_flag = 0;              ///< raw par fit flag. START/FINISH reuse it:
                                   ///< 1 = bound in SAT, 2 = bound in BAT
                                   ///< (TEMPO2 t2Fit.C fitFlag 1/2 semantics)
    bool is_set = false;           ///< appeared in the .par file
    bool hide_from_output = false; ///< raw helper value (e.g. ELONG as
                                   ///  parsed) — never echoed to .par
    std::string text;              ///< raw text for Text/Config kinds
};

/// One `CONSTRAIN PARAM <name> <value> <error>` Gaussian prior line
/// (readParfile.C:1270-1278; the constraint itself is assembled in
/// fit/design_matrix — t2fit.C:1003-1084).
struct ParameterPrior {
    std::string parameter;  ///< shortlabel as written ("F0", "RAJ", ...)
    std::string target;     ///< target value text (numeric or hms/dms)
    double uncertainty = 0; ///< prior sigma in the parameter's units
};

/// One standard DMMODEL constraint row (CONSTRAIN DMMODEL* families —
/// readParfile.C:1305-1365). The rows are appended in the order they appear
/// in the .par (the reference's constraint list order); fit/design_matrix
/// turns each into an augmented row with its own weight shape:
///   MeanDm  : DM columns, weight dmoffsDM_weight[k] (= 1/nDM)
///   Cw      : CM columns, weight dmoffsCM_weight[k] * (T[k]-PEPOCH)^order
///   Dm1     : DM columns, weight dmoffsDM_weight[k] * (T[k]-DMEPOCH)
///   Year    : CM columns, weight dmoffsCM_weight[k] * f_order(x),
///             x = 2 pi (T[k]-PEPOCH)/365.25 (sin/cos/x sin/x cos/sin2/cos2)
struct DmmodelConstraintRow {
    enum class Kind { MeanDm, Cw, Dm1, Year, CwPx };
    Kind kind = Kind::MeanDm;
    int order = 0;
};

/// One standard IFUNC constraint row (CONSTRAIN IFUNC* families —
/// readParfile.C:1357-1394; autoConstraints' IFUNC rows — constraints.C:
/// 577-655). Every row weighs the IFUNC table columns only (the table
/// epochs T[k] are fixed, so the constraints are linear in the fitted
/// table values V[k]) with ifunc_weights[k] = 1/ifuncN
/// (computeConstraintWeights) times CONSTRAINT_EFACTOR:
///   Poly  : ifunc_weights[k] * (T[k] - PEPOCH)^order   (order 0/1/2)
///   Year  : ifunc_weights[k] * f_order(x),
///           x = 2 pi (T[k] - PEPOCH)/365.25
///           (0 sin, 1 cos, 2 x sin, 3 x cos, 4 sin 2x, 5 cos 2x)
///   X0    : 1 on the first table column only (consFunc_ifunc_X0)
/// The par spells the families:
///   CONSTRAIN IFUNC            -> Poly 0, 1, 2 + Year 0..5
///   CONSTRAIN IFUNC_ONLYF0F1   -> Poly 0, 1, 2
///   CONSTRAIN IFUNC_ONLYPHI0   -> Poly 0
///   CONSTRAIN IFUNC_NOF0F1     -> Poly 0 + Year 0..5
///   CONSTRAIN IFUNC_XZERO      -> X0
/// (CONSTRAIN IFUNC_COV is a separate Gaussian-prior block — ifunc_cov_files.)
struct IfuncConstraintRow {
    enum class Kind { Poly, Year, X0 };
    Kind kind = Kind::Poly;
    int order = 0; ///< Poly: 0/1/2; Year: 0..5
};
/// One explicit CONSTRAIN row's position in the par-file occurrence order
/// (the reference's psr->constraints[] list is appended in parse order;
/// classical constraints keep that order in the design-matrix augmented rows,
/// ahead of the nestlike constraints).  `index` is the row index in the
/// family's own list (or the tel order / NE_SW kind / IFUNC_COV file index).
struct ConstraintOrderEntry {
    enum class Family {
        Dmmodel,
        Ifunc,
        QifuncP,
        QifuncC,
        TelDx,
        TelDy,
        TelDz,
        Param,
        NeSw,
        IfuncCov
    };
    Family family = Family::Param;
    std::size_t index = 0;
    int order = 0; ///< Tel axis order 0/1/2; NE_SW: 0 = SIN, 1 = SIGMA
};

/// One CONSTRAIN NE_SW_IFUNC_SIN / _SIGMA line (readParfile.C:1277-1291):
/// SIN: <mean> <amp> <t0> <period> <err>; SIGMA: <err>. One constraint row
/// per table entry (RHS = (mean - amp cos(2 pi (T - t0)/p) - V)/err for SIN,
/// 0 for SIGMA).
struct NeSwIfuncConstraint {
    bool is_sin = false;
    double mean = 0;
    double amp = 0;
    double t0 = 0;
    double period = 0;
    double err = 0;
};

/// Par-file configuration keywords that describe the pulsar/model setup.
/// Process-wide choices (search paths, emulation modes) live in
/// RuntimeConfig instead — a par keyword only lands here if it is per-pulsar.
struct PulsarParConfig {
    std::string pulsar_name;   ///< PSRJ/PSR/NAME
    std::string ephem;         ///< EPHEM  (DE405, DE440, ...)
    bool ephem_direct = false; ///< EPHEM_FILE/EPH_FILE: ephem holds a file path
    bool eph_file_kw = false;  ///< EPH_FILE keyword used (Calceph path)
    std::string clk;           ///< CLK    (terrestrial time realization)
    std::string units;         ///< UNITS  (SI | TDB)
    std::string timeeph;       ///< TIMEEPH (IF99 | FB90)
    std::string t2c;           ///< T2C    (IAU2000B | TEMPO)
    std::string refphs_text;   ///< REFPHS as written ("" = default)
    ReferencePolicy reference_policy = ReferencePolicy::Mean;
    std::string binary_model_name; ///< BINARY as written ("" / "NONE" = none)
    double ne_sw = 4.0;            ///< solar wind density at 1 AU (TEMPO2 NE_SW_DEFAULT)
    /// DM_SERIES (readParfile.C:2368-2388): false = TAYLOR (the default;
    /// DM_k·yrs^k/k! denominators — preProcess.C:167-176 assumes Taylor when
    /// DM2+ is set without DM_SERIES), true = POLY (plain DM_k·yrs^k).
    bool dm_series_poly = false;
    /// IPM (readParfile.C:197-198, initialise.C default 1): 0 disables the
    /// interplanetary (solar wind) delay — dm_delays.C:299 tdis2 = 0 and
    /// spherical_solar_wind = 0.
    int ipm = 1;
    /// SWM (readParfile.C:199-200, default 0): 0 = spherical NE_SW model,
    /// 1 = Xiaopeng You / Coles current-sheet model (sw_delay.C).
    int swm = 0;
    /// ROBUST (readParfile.C:177-187, default 0 = off): 'H' Huber, 'B'
    /// Bisquare, 'W' Welsch (any other non-'0' char warns and uses Huber).
    /// A literal ROBUST 0 stores 0 (disabled).
    char robust = 0;
    /// IBOOT (readParfile.C:219-220): bootstrap count — stored only (no
    /// consumer in the reference core; the bootstrap.C tool reads it).
    int iboot = 0;
    /// AVERAGERES <flag> <width> (readParfile.C:477-481): average residuals
    /// per flag value in time bins of `width` days and write avg.dat
    /// (formResiduals.C:228-400 averageResiduals).
    bool average_residuals = false;
    std::string average_flag;
    float average_epoch_width = 0.0f;
    /// WHITE_NOISE_MODEL <file> (readParfile.C:191-192): white-noise model
    /// file applied to the TOA errors in preProcess (JITTER /
    /// START_TIME_JITTER / TOAERR_ZERO records, preProcess.C:969-1085).
    std::string white_noise_model_file;
    /// TOFFSET rows (readParfile.C:495-514): per-TOA site time offsets
    /// selected by freq/MJD/site/flags, applied in preProcessSimple2.
    struct ToffsetSpec {
        double f1 = 0.0;
        double f2 = 0.0;
        double t1 = 0.0;
        double t2 = 0.0;
        std::string site;
        double offset = 0.0; ///< seconds
        std::string flags;   ///< raw flag tokens (starting at the first '-')
    };
    std::vector<ToffsetSpec> toffsets;
    /// FJUMP <flagID> (readParfile.C:281-283): automatically create a JUMP
    /// and an FDJUMP for every distinct value of this flag (preProcessSimple3).
    std::string f_jump_flag;
    /// NITS (readParfile.C:201-202): fit iteration count (default 1; -set NITS
    /// overrides it).
    int nits = 1;
    /// TNBandDM <amp> <gam> <c> (readParfile.C:1934-1940): TempoNest band
    /// DM noise parameters — parsed and stored only (no consumer in the
    /// reference core; the TempoNest plugin reads them).
    double tn_band_dm_amp = 0.0;
    double tn_band_dm_gam = 0.0;
    int tn_band_dm_c = 0;
    /// TNDMEvent rows (readParfile.C:1972-1986): start, length, amp, gam,
    /// off, lin, quad — parsed and stored only (plugin/API consumer).
    struct TndmEventRow {
        double start = 0;
        double length = 0;
        double amp = 0;
        double gam = 0;
        int off = 0;
        int lin = 0;
        int quad = 0;
    };
    std::vector<TndmEventRow> tndm_events;
    bool dilate_freq = true;     ///< TEMPO2 DILATEFREQ default
    bool planet_shapiro = true;  ///< TEMPO2 PLANET_SHAPIRO default
    bool troposphere = true;     ///< TEMPO2 correctTroposphere default (delay wired M2b)
    bool weighted_fit = false;   ///< TEMPO2 fitMode: 0 = unweighted (default)
    bool global_fit = false;     ///< TEMPO2 -global: fit flag-2 parameters
                                 ///< jointly across the session's pulsars
    bool constrain_auto = false; ///< CONSTRAIN AUTO (autoConstraints)
    bool constrain_dmmodel_mean = false;                   ///< CONSTRAIN DMMODEL_MEAN
    std::vector<DmmodelConstraintRow> dmmodel_constraints; ///< DMMODEL rows
    /// IFUNC constraint rows (CONSTRAIN IFUNC*/ONLYF0F1/XZERO/NOF0F1,
    /// plus the rows CONSTRAIN AUTO derives from the fit flags); in par /
    /// autoConstraints order, which is the order the design matrix appends.
    std::vector<IfuncConstraintRow> ifunc_constraints;
    /// QIFUNC_p / QIFUNC_c constraint rows (CONSTRAIN QIFUNC_p/_c and their
    /// _offset/_F0F1/_YEAR spellings; readParfile.C:1410-1440).  Same row
    /// shape as IFUNC (Poly 0/1/2 + Year 0..5) but WITHOUT the 1/N table
    /// weights (constraints.C consFunc_quad_ifunc_p/c).
    std::vector<IfuncConstraintRow> qifunc_p_constraints;
    std::vector<IfuncConstraintRow> qifunc_c_constraints;
    std::vector<NeSwIfuncConstraint> ne_sw_ifunc_constraints; ///< NE_SW_IFUNC
    /// Explicit classical CONSTRAINT lines in par occurrence order
    /// (psr->constraints[] order). Empty entries fall back to the legacy
    /// per-family order (e.g. tests that edit the family lists directly).
    std::vector<ConstraintOrderEntry> constraint_order;
    /// True for the first pulsar of a -global session (autoConstraints checks
    /// `ipsr==0 && fitFlag==2` for the ifunc/qifunc/tel AUTO gates).
    bool global_first_model = true;
    std::vector<ParameterPrior> parameter_priors; ///< CONSTRAIN PARAM lines
    /// CONSTRAIN IFUNC_COV files (readParfile.C:1294): one Gaussian-prior
    /// block per file over the IFUNC table, the covariance Cholesky factor
    /// as the constraint rows.
    std::vector<std::string> ifunc_cov_files;
    /// CONSTRAINT_EFACTOR (initialise.C default 1e15): multiplies the
    /// standard (ifunc / dmmodel / tel) constraint weights.
    double constraint_efactor = 1.0e15;
    /// NO_SS_SHAPIRO (readParfile.C:195, calcShapiro = -1): the whole
    /// solar-system Shapiro term — Sun AND planets (formBats.C:57-63) — is
    /// dropped from the BAT assembly.
    bool no_ss_shapiro = false;
    bool constrain_tel_dx = false; ///< CONSTRAIN TEL_DX (0/1/2 rows)
    bool constrain_tel_dy = false;
    bool constrain_tel_dz = false;
    bool all_glitch_fit = false; ///< TEMPO2 -allglitch (forceAlwaysFitForGlitches):
                                 ///< fit glitch params even outside the data span
    bool ecl_coord = false;      ///< ecliptic coordinate par (ELONG/ELAT family seen)
    std::string eop_file = "/earth/eopc04_IAU2000.62-now"; ///< EOP series (EOP_FILE)
    int ifunc_mode = 0; ///< table interpolation mode (TEMPO2 param_ifunc.val[0],
                        ///< default 0 when SIFUNC absent): 1 = sinc, 2 = linear
};

class TimingModel
{
public:
    TimingModel();

    // --- parameters -----------------------------------------------------------

    /// Set (overwrite) a parameter instance; keyed by canonical name.
    void set_parameter(ParameterValue value);

    /// Find a parameter by canonical name; nullptr when absent.
    const ParameterValue* find_parameter(const std::string& canonical_name) const;
    ParameterValue* find_parameter(const std::string& canonical_name);

    /// All parameters in registration order (stable output ordering).
    const std::map<std::string, ParameterValue>& parameters() const
    {
        return parameters_;
    }

    /// Numeric convenience: value of a set numeric parameter, else `fallback`.
    long_double numeric_or(const std::string& canonical_name, long_double fallback) const;

    // --- configuration --------------------------------------------------------

    PulsarParConfig& config() { return config_; }
    const PulsarParConfig& config() const { return config_; }

    /// EFAC/EQUAD noise families (T2EFAC/T2EQUAD/TNEF/TNEQ/TNSQ/ECORR, ...)
    /// — consumed by the preProcess error inflation, see model/noise.hpp.
    NoiseParameters& noise() { return noise_; }
    const NoiseParameters& noise() const { return noise_; }

    /// The WAVE (fitwaves) sinusoidal expansion state, see model/wave.hpp.
    WaveState& wave() { return wave_; }
    const WaveState& wave() const { return wave_; }
    GwState& gw() { return gw_; }
    const GwState& gw() const { return gw_; }
    /// The QUAD polar-function and QIFUNC state (model/quad.hpp).
    QuadState& quad_state() { return quad_state_; }
    const QuadState& quad_state() const { return quad_state_; }
    QuadIfuncState& quad_ifunc_state() { return quad_ifunc_state_; }
    const QuadIfuncState& quad_ifunc_state() const { return quad_ifunc_state_; }

    /// The IFUNC/DMMODEL/TEL-table states, see model/ifunc_table.hpp.
    IfuncState& ifunc_table() { return ifunc_table_; }
    const IfuncState& ifunc_table() const { return ifunc_table_; }
    DmoffsState& dmoffs_table() { return dmoffs_table_; }
    const DmoffsState& dmoffs_table() const { return dmoffs_table_; }
    TelOffsetsState& tel_offsets() { return tel_offsets_; }
    const TelOffsetsState& tel_offsets() const { return tel_offsets_; }
    /// The NE_SW_IFUNC solar-wind density interpolation table (_NE_SW rows).
    IfuncState& ne_sw_ifunc_table() { return ne_sw_ifunc_; }
    const IfuncState& ne_sw_ifunc_table() const { return ne_sw_ifunc_; }
    /// The TNShapeletEvent list.
    std::vector<ShapeletEvent>& shapelets() { return shapelets_; }
    const std::vector<ShapeletEvent>& shapelets() const { return shapelets_; }
    /// The FDJUMP family state (readParfile.C's fdjump* arrays).
    FdJumpState& fd_jump_state() { return fd_jumps_; }
    const FdJumpState& fd_jump_state() const { return fd_jumps_; }
    /// PHASE pulse-numbering offsets (readParfile.C:1681-1688).
    std::vector<PhaseJumpSpec>& phase_jumps() { return phase_jumps_; }
    const std::vector<PhaseJumpSpec>& phase_jumps() const { return phase_jumps_; }
    void add_phase_jump(PhaseJumpSpec jump) { phase_jumps_.push_back(jump); }
    /// The STEL_CLK_OFFS satellite clock-offset table (readParfile.C:1580-1589
    /// TEL_CLK_OFFS<n> rows), consumed by the clock-offsets phase term
    /// (formResiduals.C:1584-1595).
    IfuncState& clk_offs_table() { return clk_offs_; }
    const IfuncState& clk_offs_table() const { return clk_offs_; }

    /// Raw lines for parameters the registry does not know. They are warned
    /// about at parse time, kept verbatim, and echoed back on .par output —
    /// never silently dropped (docs/DESIGN.md §11).
    const std::vector<std::string>& unknown_lines() const { return unknown_lines_; }
    void add_unknown_line(std::string line) { unknown_lines_.push_back(std::move(line)); }

    // --- components -----------------------------------------------------------

    /// Accumulated model phase (cycles) at a barycentric arrival time,
    /// sum over phase components. The pipeline calls this after computing
    /// the BAT (including for the synthetic TZR reference observation).
    /// @param jump_matches per-TOA jump pairs (index 0-based, scale) for the
    /// synthetic observation — pass the real TOA's matches when computing its
    /// phase (TEMPO2's phaseJ uses obsn.jump[] which every obsn carries,
    /// TZR included).
    /// @param geometry_cache optional per-TOA cache providing the sky/earth
    /// geometry (psr_position, earth_ssb, observatory_earth) that binary
    /// models such as T2 Kopeikin terms read; nullptr = empty geometry.
    /// @param observation optional real TOA record: its SAT / site / flags
    /// are used inside binary models (ELL1 ORBIFUNC reads sat; GW reads sat)
    /// — the synthetic TZR context carries sat = bat otherwise.
    long_double phase_at_bat(MJD bat,
                             const std::vector<std::pair<int, double>>& jump_matches = {},
                             const ToaCache* geometry_cache = nullptr,
                             const ToaInput* observation = nullptr) const;

    /// Frequency derivatives F0..Fk as a vector, unset ones 0 (order kept for
    /// the spin kernel); callers check set_flags rather than comparing to 0.
    std::vector<long_double> spin_frequencies() const;
    std::vector<bool> spin_frequency_set() const;

    /// Epoch the spin expansion references: PEPOCH when set, else the first
    /// TOA epoch is expected to be supplied by the pipeline (TEMPO2 errors
    /// without PEPOCH for a spin fit — we throw ParFileError here).
    MJD spin_reference_epoch() const;

    /// Epoch the astrometric chain references: POSEPOCH, defaulting to
    /// PEPOCH (TEMPO2 readParfile.C: "Have not set a position epoch. The
    /// period epoch will be used instead.").
    MJD position_reference_epoch() const;

    // --- binary orbit ---------------------------------------------------------

    /// Create the binary model named by the BINARY par keyword (looked up in
    /// the BinaryModelRegistry). "NONE"/"" clears it. Throws ParFileError
    /// for unknown names.
    void set_binary_model(const std::string& name);

    /// The configured binary model, or nullptr when none is active.
    const BinaryModel* binary_model() const { return binary_model_.get(); }

    /// Binary orbit delay (TEMPO2's `torb`) in seconds for the observation
    /// described by the context. Zero when no binary model applies; TEMPO2
    /// gates the whole binary section on PB or FB0 being set
    /// (formResiduals.C). Throws ParFileError when PB/FB0 is set but no
    /// BINARY model is configured.
    long_double binary_delay_seconds(const TimingContext& ctx) const;

    /// Add a JUMP entry (TEMPO2 readParfile.C JUMP handling: nJumps++,
    /// jumpStr/value/fitJump stored) and register its value parameter
    /// ("JUMP<1-based>", seconds).
    void add_jump(JumpSpec jump);

    /// Jump parameters (TEMPO2 jumpVal[k], seconds) — one per JUMP par entry.
    /// The k-th jump (0-based) maps to jumps_[k]; keys "JUMP1", "JUMP2", ...
    /// appear as fitted parameters "JUMP<1-based>".
    /// ORBIFUNC table entries (ELL1 orbital-phase correction), in par order.
    const std::vector<double>& orbifunc_times() const { return orbifunc_times_; }
    const std::vector<double>& orbifunc_values() const { return orbifunc_values_; }
    /// TEMPO2 readParfile ORBIFUNC: entries arrive as `ORBIFUNC <n> <T> <V> <E>`
    /// lines; entry n overwrites slot n-1 (array grows to max n seen).
    void add_orbifunc_entry(int index, double time_mjd, double value_orbits);

    const std::vector<JumpSpec>& jumps() const { return jumps_; }
    /// TEMPO2 -nojump (preProcess.C: psr[p].nJumps=0): remove every JUMP
    /// entry and its JUMP<k> parameter — jumps vanish from phase, delays
    /// and the fit entirely.
    void clear_jumps();
    /// Clear the fitted flag on every parameter (-nofit semantics).
    void clear_fit_flags();
    /// 1-based index of a jump in jumps() (matches the JUMP<n> parameter keys).
    std::size_t jumps_index(const JumpSpec& jump) const
    {
        for (std::size_t i = 0; i < jumps_.size(); ++i) {
            if (&jumps_[i] == &jump) {
                return i + 1;
            }
        }
        return 0;
    }
    std::size_t jump_count() const { return jumps_.size(); }

private:
    std::map<std::string, ParameterValue> parameters_;
    std::vector<std::unique_ptr<PhaseComponent>> phase_components_;
    std::vector<std::unique_ptr<DelayComponent>> delay_components_;
    std::unique_ptr<BinaryModel> binary_model_;
    PulsarParConfig config_;
    std::vector<std::string> unknown_lines_;
    NoiseParameters noise_;
    WaveState wave_;
    GwState gw_;
    QuadState quad_state_;
    QuadIfuncState quad_ifunc_state_;
    IfuncState ifunc_table_;
    DmoffsState dmoffs_table_;
    TelOffsetsState tel_offsets_;
    IfuncState ne_sw_ifunc_;
    std::vector<ShapeletEvent> shapelets_;
    FdJumpState fd_jumps_;
    std::vector<PhaseJumpSpec> phase_jumps_;
    IfuncState clk_offs_;
    std::vector<JumpSpec> jumps_;
    std::vector<double> orbifunc_times_;
    std::vector<double> orbifunc_values_;
};

/// Resolve the par-file parameter links (readParfile.C:2793-2830 +
/// tempo2Util.C getParameterValue): recompute the linked parameter's value
/// from its source:
///   DSHK PX    : DS = 1 / PX (kpc)
///   SINI KIN   : sin(i) = sin(KIN deg · π/180)
///   KIN STIG   : i = asin(2ζ/(1+ζ²)) · 180/π (deg)
///   DMMODEL DM : DMMODEL value = DM value (the table mean)
/// (D_AOP PBDOT is evaluated on demand by the T2 model's t2_daop_value.)
/// Called after parsing and after every fit update, so the derived values
/// track fitted source parameters (the reference's preProcess.C:148-156
/// materialisation + per-use getParameterValue).
void resolve_parameter_links(TimingModel& model);

} // namespace phametron
