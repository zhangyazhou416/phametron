# Phametron 分析插件指南（C ABI v1）

Phametron 的运行期插件是**自己的 C ABI 分析插件**，不是 TEMPO2 `.t2` 插件。
设计理由与边界见 [DESIGN.md](DESIGN.md) §16；偏差记录见 [DEVIATIONS.md](DEVIATIONS.md) #59。

## 能力范围

- 插件在宿主完成残差/拟合和文件输出后运行，拿到一个只读数据快照
  `pham_dataset_v1`（pulsar 名、每条 TOA 的 SAT/BAT MJD、残差秒、误差秒、
  观测频率 MHz、删除标记、台站码），向 `output_dir`（CLI 当前为 `.`）写文件。
- 内置插件与动态插件使用同一描述符/回调接口：
  - `residuals_csv` → `residuals.csv`
  - `residual_stats` → `residual_stats.json`
- 不提供物理模型（新延迟项/拟合列）插件 ABI；这类扩展走 C++ 编译期注册表
  （L1）或未来值级回调 ABI。

## 写一个插件

最小插件只需包含 `include/phametron/plugin/plugin_api.h` 并导出
`pham_plugin_entry_v1`：

```cpp
#include "phametron/plugin/plugin_api.h"

#include <cstdio>
#include <string>

namespace {
int run_analysis(const pham_host_v1* host,
                 const pham_dataset_v1* ds,
                 const char* output_dir)
{
    if (!ds || !ds->pulsar_name) return 1;
    const std::string path = std::string(output_dir) + "/my_plugin.txt";
    std::FILE* out = std::fopen(path.c_str(), "w");
    if (!out) return 2;
    std::fprintf(out, "%s %u\n", ds->pulsar_name, ds->n_toas);
    std::fclose(out);
    if (host && host->log) {
        host->log(host->log_user_data, PHAM_PLUGIN_LOG_INFO, "my_plugin done");
    }
    return 0;
}

const pham_plugin_v1 kPlugin = {
    static_cast<uint32_t>(sizeof(pham_plugin_v1)),
    PHAM_PLUGIN_ABI_VERSION,
    "my_plugin",
    "0.1.0",
    "example analysis plugin",
    run_analysis,
    nullptr,
};
} // namespace

extern "C" PHAM_PLUGIN_EXPORT const pham_plugin_v1*
pham_plugin_entry_v1(uint32_t host_abi_version)
{
    return host_abi_version == PHAM_PLUGIN_ABI_VERSION ? &kPlugin : nullptr;
}
```

构建为共享库（Linux）：

```bash
c++ -std=c++17 -fPIC -shared -fvisibility=hidden \
    -I/path/to/phametron/include my_plugin.cpp -o my_plugin.so
# 或 CMake：
# add_library(my_plugin MODULE my_plugin.cpp)
# target_include_directories(my_plugin PRIVATE /path/to/phametron/include)
```

## 使用

```bash
# 列出内置 + 搜索路径中可发现的插件
pham --list-plugins
pham --plugin-dir /path/to/plugins --list-plugins

# 运行内置插件（输出到当前目录）
pham -f pulsar.par pulsar.tim --plugin residual_stats --plugin residuals_csv

# 运行动态插件：按发现名称或直接给共享库路径
pham -f pulsar.par pulsar.tim --plugin-dir /path/to/plugins --plugin my_plugin
PHAM_PLUGIN_PATH=/path/to/plugins pham -f pulsar.par pulsar.tim --plugin my_plugin
pham -f pulsar.par pulsar.tim --plugin /path/to/plugins/my_plugin.so
```

搜索路径顺序：`PHAM_PLUGIN_PATH`（Linux `:` / Windows `;` 分隔）、
`$PHAMETRON/plugins`、`--plugin-dir` 追加目录。发现阶段会按文件名排序加载
`.so`/`.dylib`/`.dll`；无入口符号的库静默跳过（debug 日志），ABI 不匹配或名称
冲突告警跳过，显式请求的路径/名称失败则报错退出。`.t2` 文件会明确告警
“legacy TEMPO2 plugin is not supported”。

## ABI 约定

- `PHAM_PLUGIN_ABI_VERSION` 为 1；不兼容变更必须递增版本，插件入口收到宿主
  版本并返回 `nullptr` 表示不接受。
- 宿主和插件都检查 `struct_size`；描述符/数据集结构只允许在尾部追加字段，
  并相应增大 `struct_size`（同 ABI 版本内向后兼容）。
- 回调返回 0 成功、非 0 失败；宿主会把非 0 转为 `InvalidState` 错误。
- 不要在 C 边界抛出 C++ 异常（宿主会捕获 `...` 并报错，但行为不可依赖）；
  不要跨 DSO 传递 `std::string`/`std::vector`/内部 C++ 类，也不要假设
  宿主与插件使用同一份 libstdc++ 布局——只通过头文件中的 C 结构体通信。
- 插件在宿主进程内加载（`RTLD_LOCAL`），没有沙箱隔离；只加载可信插件。
- 动态插件在宿主退出时调用可选 `shutdown()` 后卸载；周期运行期间保持加载。

## 测试

`tests/unit/test_plugin.cpp`（CTEST `plugin_runtime`）用 CMake MODULE 目标
`plugin_test_module.cpp` / `plugin_bad_abi.cpp` 覆盖：内置插件执行、环境变量
发现、显式路径运行、ABI 不匹配拒绝、缺失插件错误。
