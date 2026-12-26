# Phametron 分析插件指南（C ABI v1）

Phametron 的运行期插件是**自己的 C ABI 分析插件**，不是 TEMPO2 `.t2` 插件。
设计理由与边界见 [DESIGN.md](DESIGN.md) §16；偏差记录见
[DEVIATIONS.md](DEVIATIONS.md) #59 / #63。

## 能力范围

- 插件在宿主完成残差/拟合和文件输出后运行，拿到只读数据快照
  `pham_dataset_v1`（pulsar 名、每条 TOA 的 SAT/BAT MJD、残差秒、误差秒、
  观测频率 MHz、删除标记、台站码）及其尾部扩展 `pham_toa_extras_v1`
  （归档名、flags、长双精度 SAT/BAT/BBAT/PET/residual/prefit/residualtn/
  phase/pulseN、时钟链 steps、UT1/TT-TB、行星 Shapiro 分量、地球/太阳/台站
  几何向量、TempoNest 噪声信号与误差等），向 `output_dir`（CLI 当前为 `.`）
  写文件。
- 宿主通过 `pham_host_v1` 提供日志、插件参数（`argc`/`argv`）、模型参数查询
  `get_parameter`、模型级天空状态 `get_pulsar_state`（TEMPO2
  `posPulsar`/`velPulsar`）、设计矩阵导数查询 `get_derivative`（general2 的
  `{d_<param>}`）和 `write_tim_with_flag`（对宿主持有的 TOA 序列按 TOA 编辑
  一个 flag 后写出 `.tim`，供 `add_pulseNumber`/`storeTNDM` 使用）；数据集尾部的
  `fit` 指向 `pham_fit_info_v1`（拟合参数数/数据点数/自由度/全局参数数/chi²/
  协方差矩阵/参考 matrix 显示标签）。这些字段都是 ABI v1 尾部追加，旧插件按
  `struct_size` 忽略。
- 内置插件与动态插件使用同一描述符/回调接口。当前内置：
  - `residuals_csv` → `residuals.csv`
  - `residual_stats` → `residual_stats.json`
  - `general2` → TEMPO2 `general2` 模板输出（`-s`/`-file`/`-outfile`；覆盖全部
    93 个 token 与 `FORMAT`/`TAB`/`SUB1`/`ERRMULT`/`NULL`/转义命令，保留参考
    quirks：`solar-theta` 的 shadowing sign、`SUB1` 的 first-index 行为等）
  - `exportres` → `out.res`（TEMPO2 `exportres` 格式，START/FINISH 过滤）
  - `matrix` → stdout 协方差相关矩阵（`-result 1|2|3`、`-tol`、`-param`；
    使用 `pham_fit_info_v1` 协方差/显示标签；单模型与 `-global` 拟合均支持）
  - `add_pulseNumber` → `withpn.tim`（按 `pulseN - pulseN0` 写入/更新 `-pn`，
    删除 `-pnadd`）
  - `storeTNDM` → `tndm_offset.txt` + `tndm.tim`（`-dmo` flag）
- 不提供物理模型（新延迟项/拟合列）插件 ABI；这类扩展走 C++ 编译期注册表
  （L1）或未来值级回调 ABI。会修改模型/TOA/拟合状态的 TEMPO2 插件
  （`flagOutliers`、`autoDM`、`averageData`、`efacEquad`、`glitch` 等）需要
  额外的宿主能力，尚未移植。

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

# general2 模板输出：传统写法（-output + -s/-file/-outfile）
pham -f pulsar.par pulsar.tim -output general2 -s "{sat} {post} {err}\n"
pham -f pulsar.par pulsar.tim -output general2 -file template.txt -outfile out.txt
# 通用写法：--plugin-arg 把原始参数按顺序交给插件（值以 - 开头时用 =）
pham -f pulsar.par pulsar.tim --plugin general2 --plugin-arg=-s \
     --plugin-arg="{sat} {post}\n" --plugin-arg=-outfile --plugin-arg=out.txt

# exportres：写 out.res
pham -f pulsar.par pulsar.tim --plugin exportres

# matrix（stdout 相关矩阵）与 TempoNest TOA 输出插件
pham -f pulsar.par pulsar.tim -output matrix -result 1
pham -f pulsar.par pulsar.tim --plugin matrix --plugin-arg=-result --plugin-arg=2 --plugin-arg=-tol --plugin-arg=0.5
pham -f pulsar.par pulsar.tim --plugin add_pulseNumber   # 写 withpn.tim
pham -f pulsar.par pulsar.tim --plugin storeTNDM         # 写 tndm_offset.txt + tndm.tim

# flagOutliers：离群检测并写标记 TIM（默认 flagOutliers.tim；-out 指定文件）
pham -f pulsar.par pulsar.tim --plugin flagOutliers --plugin-arg=-sigma \
     --plugin-arg=30 --plugin-arg=-prefitMaxDeleteFrac --plugin-arg=0.5 \
     --plugin-arg=-out --plugin-arg=clean.tim
# autoDM：生成带 DMMODEL/DMOFF 网格的 <PSR>_dm.par
pham -f pulsar.par pulsar.tim --plugin autoDM --plugin-arg=-dt --plugin-arg=20
# averageData（完整逐 stride 移植）：写 avpts.tim + short.tim/strideN(.res)
pham -f pulsar.par pulsar.tim --plugin averageData --plugin-arg=-t --plugin-arg=stride.txt
pham -f pulsar.par pulsar.tim --plugin averageData --plugin-arg=-autoblock
pham -f pulsar.par pulsar.tim --plugin averageData --plugin-arg=-t --plugin-arg=stride.txt --plugin-arg=-fitf0
# angle（多脉冲星角距，写 angles）
pham -gr angle -f p1.par p1.tim -f p2.par p2.tim
# fixData（plot 1 核心：EFAC 表 + fixData.tim）
pham -gr fixData -f pulsar.par pulsar.tim --plugin-arg=-flag --plugin-arg=-f --plugin-arg=-plot --plugin-arg=1 --plugin-arg=-script
# 图形插件：交互模式（设备为 /xs 等 X11 时自动启用；也可用 -interactive/-keys 强制）
pham -gr plk -f pulsar.par pulsar.tim -grdev /xs
pham -gr quickplot -f pulsar.par pulsar.tim -grdev /xs -us
pham -gr splk -f pulsar.par pulsar.tim -g /xs
# 按键脚本/录制回放（无显示测试；记录为 pham 文本格式 key/mouse 行）
pham -gr plk -f pulsar.par pulsar.tim -grdev out.ps/cps -keys "2xE:q" -record strokes.txt
pham -gr plk -f pulsar.par pulsar.tim -grdev out.ps/cps -interactive -replay strokes.txt
pham -gr splk -f pulsar.par pulsar.tim -g out.ps/cps -keys "prxyq"
# 设备可指定 PGPLOT 支持的任意后端：
#   交互窗口：/SDL（SDL2）、/XWINDOW（X11）、/XSERVE（X11 别名）、/WG（Windows GDI）
#   文件输出：/PNG、/PDF、/PS、/CPS、/VPS、/VCPS、/PPM、/GIF、/LATEX、/CGM
# 例：SDL 窗口（Linux/macOS，无需 X11）
pham -gr plk -f pulsar.par pulsar.tim -grdev /SDL -us
#   静态图写入指定文件：设备串使用 "路径/类型"
pham -gr plotMany -f pulsar.par pulsar.tim -g out.png/png
pham --plot out.ps/cps -f pulsar.par pulsar.tim
# 注意：静态 --plot /SDL 默认保持窗口直到关闭/Esc/Q（PGPLOT_SDL_HOLD=0 关闭等待）；
# 交互循环内按 q 退出时会自动关闭 SDL 窗口（未显式设置 PGPLOT_SDL_HOLD 时）。
# 图形插件（脚本/非交互绘制模式；-gr 模式直接接受参考式插件参数）
pham -gr plotMany -f pulsar.par pulsar.tim -g out.ps/cps -plotus
pham -gr plotMany -f a.par a.tim -f b.par b.tim -g out.ps/cps -overlay 1
pham -gr plk -f pulsar.par pulsar.tim -grdev out.ps/cps -us -xplot 7 -yplot 2 -outres out.res
pham -gr quickplot -f pulsar.par pulsar.tim -grdev out.ps/cps -ms -xplot 6 -yplot 1
pham -gr splk -f pulsar.par pulsar.tim -g out.ps/cps -reswrite
# stridefit2：滑动窗口参数拟合（写 stridefit.out；-param 可重复）
pham -gr stridefit2 -f pulsar.par pulsar.tim -start 55264 -end 55291 -dt 10 -width 10 -param F0 -param F1
# dm：逐 stride 拟合 DM（写 dmvals.dat；-fitf0 同时拟合 F0；扩展 -g device 绘图）
pham -gr dm -f pulsar.par pulsar.tim -t stride.txt -fitf0
# simulDM：同时双频（10cm/50cm）DM 列表；可选 -g device 画图
pham -gr simulDM -f pulsar.par pulsar.tim -g out.ps/cps
# 说明：-gr 会在 CLI11 解析前把非 pham 选项转发给插件；--plugin-arg 仍可用
# 轴码：1/2 前/后拟合残差、3 MJD-PEPOCH、4 轨道相位、5 TOA 序号、6 年积日、
# 7 频率、8 TOA 误差、10 年份、11 仰角、12 圆整 MJD
# .res：-outres PATH / -resfile PATH / -reswrite（写 <PSR>.res）
# -gr/-gr2 也支持 autoDM/averageData/angle/fixData/grTemplate；未知/legacy .t2 名显式报错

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
  并相应增大 `struct_size`（同 ABI 版本内向后兼容）。`pham_dataset_v1.extras`
  指向 `pham_toa_extras_v1`，其中每个数组都可能为 `nullptr`（宿主在数据不可用
  时不提供），插件必须容忍空指针并先检查 `struct_size`。
- `pham_toa_extras_v1` 约定：`flag_names`/`flag_values` 为扁平数组，
  `flag_offsets` 有 `n_toas+1` 项且名字带前导 `-`（TEMPO2 flagID 形式）；
  3-vector 数组按 `n_toas * 3` 排列（每个 TOA 连续 3 个分量）；
  `shapiro_planet_seconds` 按 `n_toas * 5` 排列，顺序为
  Venus/Jupiter/Saturn/Uranus/Neptune。
- 参数与导数回调：`get_parameter` 返回 `pham_parameter_v1`
  （`long double value` + `uncertainty` + `is_set` + `fit_flag`）；
  `get_derivative` 返回设计矩阵同一缩放口径的列值，参数不存在时返回 0。
- `pham_fit_info_v1.covariance` 为 `n_params × n_params` 行主序协方差，
  `labels` 为参考 matrix 插件的显示标签（`YOFF`/`F0`/`JUMP_1`/`_DM_<mjd>` 等）。
  `write_tim_with_flag(path, flag_name, flag_values, remove_flag)` 先删除
  `remove_flag`（可空），再按 TOA 替换首个 `flag_name` 或追加；`flag_values[i]`
  为空表示该 TOA 不变。
- 宿主扩展回调（同 ABI v1 尾部追加）：`refit(deleted_override)` 可选覆盖删除状态
  后由宿主重算残差/设计矩阵/拟合并恢复删除并原地刷新快照与 fit 视图；
  `write_par(path)` 写当前模型；`apply_auto_dm(dm_dt, cm_dt, mode, path)` 配置
  DMMODEL 网格并写 par；`batch_index/batch_count` 为多脉冲星批处理位置/总数。
  `write_tim_edited(path, deleted_override, n_toas, edits, n_edits, remove_flags,
  n_remove_flags)`（`pham_tim_flag_edit_v1`）支持一次编辑多个 flag：每个 edit 的
  `values[i]` 为 nullptr 保持不变、空串删除该 flag、其他字符串替换/追加，
  `remove_existing` 先全局清除该 flag，`remove_flags` 全局删除指定 flag；
  `deleted_override` 仅作用于输出 TIM，不改宿主内存 TOA。旧的
  `write_tim_with_flag` 仍保留。
- 交互宿主回调（ABI v1 尾部追加）：`set_parameter_value(name,value)`、
  `set_parameter_fitted(name,fitted)`、`set_weighted_fit(weighted)`、
  `scale_toa_errors(factor)`、`recompute_residuals(deleted_override,n_toas)`、
  `get_source_paths(&par,&tim)`；用于 plk/quickplot/splk 交互菜单的改参数/拟合
  旗标/误差缩放/重算残差/覆盖源文件。
- `average_data_stride(user_data, request, result)`（`pham_average_data_request_v1`
  / `pham_average_data_result_v1`）为 averageData 宿主服务：插件传入窗
  `mjd1/mjd2`、可选步长 par/tim 路径、输出目录、`fit_f0`、请求的 flag ID；
  宿主读文件、写 `short.tim`、重定历元、拟合零偏置(+F0)、迭代伪 TOA SAT、写
  `strideN.res`/`strideN`，返回伪 TOA SAT/频率/误差/台站/nfit 与首 TOA flag 值。
- 回调返回 0 成功、非 0 失败；宿主会把非 0 转为 `InvalidState` 错误。
- `--format json` 下拒绝直接写 stdout 的插件（matrix/flagOutliers，或未提供
  `-outfile` 的 general2），避免污染 JSON 文档（退出码 2）。
- 不要在 C 边界抛出 C++ 异常（宿主会捕获 `...` 并报错，但行为不可依赖）；
  不要跨 DSO 传递 `std::string`/`std::vector`/内部 C++ 类，也不要假设
  宿主与插件使用同一份 libstdc++ 布局——只通过头文件中的 C 结构体通信。
- 插件在宿主进程内加载（`RTLD_LOCAL`），没有沙箱隔离；只加载可信插件。
- 动态插件在宿主退出时调用可选 `shutdown()` 后卸载；周期运行期间保持加载。

## 测试

`tests/unit/test_plugin.cpp`（CTEST `plugin_runtime`）用 CMake MODULE 目标
`plugin_test_module.cpp` / `plugin_bad_abi.cpp` 覆盖：内置插件执行、环境变量
发现、显式路径运行、ABI 不匹配拒绝、缺失插件错误、宿主参数/argv 回调；
`tests/python/test_cli_plugins.py`（CTEST `cli_plugins`，29 用例）对比
`tests/data/golden/g6_plugins/` 中参考 TEMPO2 生成的 general2（minimal / 时钟链 /
TempoNest 噪声 token）、exportres、matrix（result 1/2/3、nofit、global 多脉冲星
逐字节）、add_pulseNumber（withpn.tim）、storeTNDM（tndm_offset.txt/tndm.tim）、
flagOutliers（sigma30/refit 输出 TIM 逐字节）、autoDM（dt20/dt40 mode2 网格行）、
averageData（stride/autoblock/blockInterval/fitf0 的 avpts.tim + short.tim/
stride*.res/stride 诊断，见 #65/#66）、fixData（表与 fixData.tim 逐字节）、
angle（angles 逐字节）、stridefit2（stridefit.out 字段容差）、dm（dmvals.dat 字段一致，含参考 TOA 累加 quirk）、simulDM（stdout 逐字符）输出，并覆盖模板命令、`--plugin-arg`、参考式 `-gr` 参数透传、导数 token、
`-pnadd` 清理、JSON stdout 策略、`-gr` 映射/错误路径与图形插件 PostScript 生成
（plk/quickplot/splk 支持参考式参数透传、常用轴码、overlay、`.res` 输出与完整交互键鼠/录制回放，见 DEVIATIONS #67/#71；`plotMany` 为一次性绘制；未移植高级键见 #71）。
`tests/python/test_python_bindings.py`（12 用例）另覆盖 Python 预处理、GLS、
GlobalSession、polyco/predictor、插件调用/捕获/搜索目录与 `list_plugins`。
