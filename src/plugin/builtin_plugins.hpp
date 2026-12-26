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

/// TEMPO2 flagOutliers-compatible outlier flagger.
const pham_plugin_v1& flag_outliers_descriptor();

/// TEMPO2 autoDM-compatible DMMODEL grid writer.
const pham_plugin_v1& auto_dm_descriptor();

/// TEMPO2 averageData-compatible avpts.tim writer (full per-stride port).
const pham_plugin_v1& average_data_descriptor();

/// TEMPO2 angle plugin: pairwise angular separations (angles file).
const pham_plugin_v1& angle_descriptor();

/// TEMPO2 fixData plugin (plot 1 core: EFAC table + fixData.tim).
const pham_plugin_v1& fix_data_descriptor();

/// TEMPO2 stridefit2 plugin (sliding-window parameter fits, stridefit.out).
const pham_plugin_v1& stridefit2_descriptor();

/// TEMPO2 dm plugin (per-stride DM fits writing dmvals.dat).
const pham_plugin_v1& dm_descriptor();

/// TEMPO2 simulDM plugin (simultaneous dual-band DM listing).
const pham_plugin_v1& simul_dm_descriptor();

/// TEMPO2 grTemplate graphical plugin (standard fit already performed by CLI).
const pham_plugin_v1& gr_template_descriptor();

/// TEMPO2 graphical plot plugins (non-interactive PGPLOT subsets).
const pham_plugin_v1& plot_many_descriptor();
const pham_plugin_v1& plk_descriptor();
const pham_plugin_v1& quickplot_descriptor();
const pham_plugin_v1& splk_descriptor();

} // namespace phametron::plugin_builtins
