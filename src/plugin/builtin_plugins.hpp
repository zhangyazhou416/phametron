#pragma once

// Built-in analysis plugins that replicate TEMPO2 output plugins on top of
// the public C ABI (no C++ internals leak into the plugin boundary).

#include "phametron/plugin/plugin_api.h"

namespace phametron::plugin_builtins {

/// TEMPO2 general2-compatible template output (`-s`/`-file`/`-outfile`).
const pham_plugin_v1& general2_descriptor();

/// TEMPO2 exportres-compatible `out.res` writer.
const pham_plugin_v1& exportres_descriptor();

} // namespace phametron::plugin_builtins
