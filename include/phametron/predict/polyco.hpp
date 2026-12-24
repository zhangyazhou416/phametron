#pragma once

// TEMPO1-style polyco generation — a faithful port of the reference
// implementation's polyco.C (the `-polyco "MJD1 MJD2 NSPAN NCOEFF MAXHA
// SITE FREQ"` option).
//
// For each day in [mjd_start, mjd_end] (stepped by 1/1.002737909 solar
// days, the reference's `tsid`), fake TOAs are laid out at Chebyshev nodes
// around the pulsar's transit at the site (atimfake), pushed through the
// full residual pipeline, and the model phase is fitted per NSPAN-minute
// set with a Chebyshev transform converted to plain polynomial
// coefficients in minutes since the set's middle TOA (tzFit + chebpc +
// pcshft). The output is the classic polyco.dat format consumed by
// folding tools:
//
//   <name> <date> <utc> <tmid> <dm> <doppler> <log10 rms>
//   <rphase> <F0> <site> <nspan> <ncoeff> <freq> <binary phase>
//   coefficients, three per line
//
// Two files are written: <prefix>polyco_new.dat (the TEMPO1-style file
// above) and <prefix>newpolyco.dat (the reference's long-format variant
// with full-precision values). The reference also writes the fake TOAs to
// <prefix>polyco.tim — a diagnostic artifact Phametron does not produce.
//
// The model runs as configured (typically post-fit); `-polyco` is a
// TEMPO1-emulation feature and the reference warns without `-tempo1`,
// but nothing in the machinery requires it.

#include "phametron/core/long_double.hpp"
#include "phametron/ephemeris/ephemeris.hpp"
#include "phametron/model/timing_model.hpp"

#include <string>

namespace phametron {

/// The parsed `-polyco` argument string.
struct PolycoSpec {
    long_double mjd_start = 0;
    long_double mjd_end = 0;
    int nspan = 0;           ///< minutes per polynomial set
    int ncoeff = 0;          ///< coefficients per set
    long_double maxha = 0;   ///< maximum hour angle (hours)
    std::string site;        ///< observatory code, or '@' for barycentric
    long_double freq = 0;    ///< observing frequency (MHz)
    std::string file_prefix; ///< leading string for the output file names
};

/// Generate the polycos for `model` (typically post-fit). The fake TOAs are
/// processed through the standard pipeline (clock/ephemeris/phase), so the
/// ephemeris is required whenever the site (or the TZR site) is not
/// barycentric. Throws ParFileError when TZRMJD/TZRFRQ are unset (after
/// applying the reference's defaults) and on the reference's span limits.
void write_polyco(TimingModel& model, const Ephemeris* ephemeris, const PolycoSpec& spec);

} // namespace phametron
