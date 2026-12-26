#pragma once

// Built-in analysis plugins that replicate TEMPO2 output plugins on top of
// the public C ABI (no C++ internals leak into the plugin boundary).

#include "phametron/plugin/plugin_api.h"

namespace phametron::plugin_builtins {

/// TEMPO2 general2-compatible template output (`-s`/`-file`/`-outfile`).
const pham_plugin_v1& general2_descriptor();

/// TEMPO2 exportres-compatible `out.res` writer.
const pham_plugin_v1& exportres_descriptor();

/// TEMPO2 matrix-compatible covariance correlation printer.
const pham_plugin_v1& matrix_descriptor();

/// TEMPO2 add_pulseNumber-compatible withpn.tim writer.
const pham_plugin_v1& add_pulse_number_descriptor();

/// TEMPO2 storeTNDM-compatible tndm_offset.txt / tndm.tim writer.
const pham_plugin_v1& store_tndm_descriptor();

} // namespace phametron::plugin_builtins
