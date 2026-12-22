#pragma once

// Observatory table — port of TEMPO2 observatory.C reading of
// `$TEMPO2/observatory/observatories.dat`:
//
//   x y z name code [clock_name]
//
// Columns 1-3 are ITRF geocentric coordinates in metres; when the clock name
// column is absent it defaults to "UTC(<code>)" (TEMPO2's convention).
// TEMPO2's geodetic-format detection and alias tables arrive with M2b real
// sites; the M2a subset (position + clock name) is enough for '@'/'coe'.

#include <string>

namespace phametron {

struct Observatory {
    double      x = 0, y = 0, z = 0;   ///< ITRF geocentric position (metres)
    std::string name;                  ///< long name, e.g. "PARKES"
    std::string code;                  ///< short code, e.g. "PKS" (the .tim site id)
    std::string clock_name;            ///< clock realization, e.g. "UTC(PKS)"
};

/// Look up an observatory by its .tim site code (case-insensitive).
/// Throws phametron::Error when the code is unknown or the table cannot be
/// read ($TEMPO2/observatory/observatories.dat).
const Observatory& lookup_observatory(const std::string& site_code);

} // namespace phametron
