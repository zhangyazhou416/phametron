// Negative test fixture: advertises an incompatible plugin ABI version.

#include "phametron/plugin/plugin_api.h"

namespace {

int run_analysis(const pham_host_v1*, const pham_dataset_v1*, const char*) { return 0; }

const pham_plugin_v1 kBadPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION + 99u,
    "bad_abi_plugin",
    "0.0.1",
    "intentionally incompatible ABI",
    run_analysis,
    nullptr,
};

} // namespace

extern "C" PHAM_PLUGIN_EXPORT const pham_plugin_v1* pham_plugin_entry_v1(uint32_t)
{
    return &kBadPlugin;
}
