// TEMPO2 grTemplate plugin — the reference template plugin only loads
// par/tim and runs a two-pass fit + textOutput; the pham CLI already performs
// the standard fit/outputs before analysis plugins, so this built-in exists
// so `-gr grTemplate` / `--plugin grTemplate` are accepted.

#include "builtin_plugins.hpp"

namespace phametron::plugin_builtins {

namespace {

int run_gr_template(const pham_host_v1* host,
                    const pham_dataset_v1* dataset,
                    const char* output_dir)
{
    (void)host;
    (void)dataset;
    (void)output_dir;
    return 0;
}

const pham_plugin_v1 kGrTemplatePlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "grTemplate",
    "1.0.0",
    "TEMPO2 grTemplate graphical plugin stub (standard CLI fit already ran)",
    run_gr_template,
    nullptr,
};

} // namespace

const pham_plugin_v1& gr_template_descriptor() { return kGrTemplatePlugin; }

} // namespace phametron::plugin_builtins
