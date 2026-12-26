# Python 绑定（`phametron` 包）

Phametron 提供依赖极简的 Python 绑定：C++ 侧导出稳定的 **C ABI 共享库**
（`bindings/python/phametron_capi.h` / `phametron_capi.cpp`），Python 侧通过标准库
`ctypes` 封装成 `phametron` 包。设计上不依赖 pybind11 或 Python 开发头文件，
构建只需要一个 C++17 编译器和 CMake（与项目的离线优先策略一致；Python 解释器
仅在运行测试/使用时需要）。

设计背景见 [DESIGN.md](DESIGN.md) §16 的 L3 层，偏差与限制见
[DEVIATIONS.md](DEVIATIONS.md) #61。

## 构建与使用

`PHAMETRON_BUILD_PYTHON` 选项默认开启：

```bash
export PHAMETRON=$PWD/config
cmake --preset debug
cmake --build --preset debug -j
# 产物：
#   build/debug/python/phametron/__init__.py
#   build/debug/python/phametron/_phametron.so

export PYTHONPATH=$PWD/build/debug/python
python3 -c 'import phametron; print(phametron.version())'
```

也可以把 `build/<preset>/python/phametron` 复制到自己的 `site-packages`，或通过
`PHAMETRON_PYTHON_LIBRARY=/path/to/_phametron.so` 指向共享库（配合源码树中的
`bindings/python` 使用）。运行时数据树仍由 `$PHAMETRON` 定位；在 Python 进程内
也可以调用：

```python
import phametron
phametron.set_runtime_data("/path/to/config")
```

## 快速上手

```python
import phametron

s = phametron.load_session("pulsar.par", "pulsar.tim")
s.compute_residuals()

r = s.residuals()
print(s.pulsar_name(), len(r.sat_mjd), r.mean_us, r.rms_us)

print(s.parameter("F0"))
s.set_parameter("F1", fit=True)

design = s.build_design_matrix()
print(design.labels, design.rows, design.data_rows)

result = s.fit(method="qr")       # 或 "svd"
print(result.updates, result.uncertainties, result.chi_squared)

# 拟合后 residuals 已按更新后的参数刷新（fit(..., apply=True) 的行为）
print(s.residuals().rms_us)

s.write_par("postfit.par")
s.write_residuals("residuals.dat")
s.write_tim("out.tim")
s.write_side_outputs()            # ifunc.dat/clockOffset.dat/... 写到当前目录

# 预处理（与 CLI 选择/修改操作同库实现，会失效缓存）
s.filter("-f", "L-wide")          # 删除匹配 flag 的 TOA
s.pass_toas("-f", "L-wide")       # 仅保留匹配 flag 的 TOA
s.delete_from_file("del.txt")     # -del
s.modify_file("modify.txt")       # -modify
s.select_file("select.txt")       # -select
s.simulate(1.0)                   # -simulate（振幅）
s.set_start_last(30.0)            # -last
s.set_epoch("centre")             # -epoch
s.clear_jumps()                   # -nojump
s.compute_residuals()

# 运行 C ABI 分析插件并写到指定目录；args 为插件原始参数
plugins = phametron.list_plugins()
s.run_plugin("general2", ["-s", "{SAT} {post}\\n", "-outfile", "g2.txt"],
             output_dir="out")
s.run_plugin("exportres", output_dir="out")
text = s.run_plugin_capture("matrix", plugin_dirs=["/extra/plugins"])
s.set_dm_file("dm.txt")           # -setdm
s.write_side_outputs("out")       # 指定目录

# GLS（-dcf/-chol）
s.fit_gls("covar.dat")

# 多脉冲星全局拟合
with phametron.load_global_session(
    [("psr_a.par", "psr_a.tim"), ("psr_b.par", "psr_b.tim")],
    global_par="global.par",
) as gs:
    gs.compute_residuals()
    result = gs.fit()             # GlobalFitResult(labels, is_global, ...)
    f0_a = gs.parameter(0, "F0")
    gs.write_par(0, "postfit_a.par")
```

`Session` 支持 `with` 上下文管理，关闭后自动释放底层 C++ 会话：

```python
with phametron.load_session("pulsar.par", "pulsar.tim") as s:
    s.compute_residuals()
    ...
```

## API 一览

### 模块函数

| 函数 | 说明 |
|------|------|
| `load_session(par_path, tim_path=None, ephemeris=None, jbo=False)` | 创建 `Session`，依次加载 par/tim，可选打开星历；出错自动释放 |
| `set_runtime_data(path)` | 设置 `PHAMETRON` 运行时数据根目录 |
| `list_plugins(plugin_dirs=None)` | 返回内置与可发现插件的元数据列表（`name/version/description/path/builtin`） |
| `load_global_session(pulsars, global_par=None)` | 创建 `GlobalSession` 并加载多个 `(par, tim)` 对及可选全局 par |
| `version()` | 返回共享库版本字符串 |

### `Session`

| 方法/属性 | 说明 |
|-----------|------|
| `load_par(path)` | 加载 `.par`（重置已有 TOA/残差/设计矩阵/拟合状态） |
| `load_tim(path, jbo=False)` | 先 `load_par` 再调用；合并 `.tim` 指令/噪声、施加 TOFFSET/`-to`、噪声膨胀、生成 FJUMP（CLI 预处理子集） |
| `open_ephemeris(override=None)` | 打开星历（默认用模型 EPHEM/DE405；`override` 可给名称或路径） |
| `compute_residuals()` | 计算残差（未显式打开星历时自动尝试打开；纯 `@` 数据可无星历） |
| `residuals() -> Residuals` | 返回 `sat_mjd/bat_mjd/residual_seconds/error_seconds/freq_mhz/deleted/sites` 以及 `mean_us`/`rms_us` |
| `pulsar_name()` | PSRJ/NAME |
| `parameters() -> dict[str, Parameter]` | 全部参数（`value/uncertainty/fit_flag/is_set/is_fitted`） |
| `parameter(name) -> Parameter` | 查询单个参数（不存在抛 `PhametronError`） |
| `set_parameter(name, value=None, fit=None)` | 设置参数值（同步 prefit 与链接参数）和/或拟合旗标（`True`/`False` 或 0/1/2） |
| `set_weighted_fit(weighted=True)` | 切换加权拟合 |
| `clear_fit_flags()` | 清除全部拟合旗标（`-nofit` 语义） |
| `set_toa_deleted(index, deleted=True)` | 标记/恢复单条 TOA 删除 |
| `build_design_matrix() -> DesignMatrix` | 需要时先算残差；返回 `rows/data_rows/columns/labels/counters/residuals/errors` |
| `fit(method="qr", rescale=True, apply=True) -> FitResult` | 求解（`qr`/`svd`；模型 `ROBUST` 自动生效）；`apply=True` 时更新参数、执行 TempoNest postfit 投影并刷新残差；返回 `labels/counters/updates/uncertainties/chi_squared/covariance` |
| `fit_gls(covariance_file, rescale=True, apply=True) -> FitResult` | GLS（`-dcf/-chol`）：按参考强制加权并 SAT 排序后 Cholesky 白化 + SVD 求解 |
| `write_par(path)` | 写 post-fit `.par`（带拟合误差） |
| `write_residuals(path, classic=True)` | 写 `residuals.dat`（`classic=True`）或 `--resid` 格式 |
| `write_tim(path)` | 写 FORMAT 1 `out.tim` |
| `write_side_outputs(output_dir=None)` | 写 `ifunc.dat`/`clockOffset.dat`/`telescopeXYZ.dat`/`<PSR>.dm/.cm`（默认当前目录） |
| `write_polyco(spec, file_prefix="", output_dir=None)` | `-polyco "MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ"`：写 `<prefix>polyco_new.dat`/`newpolyco.dat` |
| `write_predictor(spec, output_dir=None)` | `-pred "site mjd1 mjd2 freq1 freq2 ntimecoeff nfreqcoeff seg_length(s)"`：写 `t2pred.dat` |
| `filter(*tokens)` / `pass_toas(*tokens)` | 删除/仅保留匹配 `-flag value` 对的 TOA（参数可为字符串或序列，如 `"-f L-wide"` 或 `"-f", "L-wide"`） |
| `set_dm_file(path, trim_only=False)` | `-setdm/-trimonly`：按 MJD/DM 表加 `-dm` flags 或裁剪 TOA |
| `delete_from_file(path)` / `modify_file(path)` / `select_file(path)` | `-del` / `-modify` / `-select` 选择文件 |
| `simulate(amplitude)` | 每条 TOA `SAT += amplitude/86400·sin(0.003·SAT)` 天 |
| `set_start_last(days)` | 设置 `START = 最后 TOA SAT − days`（fitFlag 1） |
| `set_epoch(spec)` | `centre/left/right/MJD` 重新定历元 |
| `clear_jumps()` | 移除全部 JUMP（`-nojump`） |
| `run_plugin(name, args=None, output_dir=".")` | 对当前会话运行内置或动态插件；`output_dir` 为输出目录；`args` 为原始插件 argv |

列表返回值是普通 Python `list`/`float`，需要数值计算时可自行
`numpy.asarray(...)`。

### `GlobalSession`（多脉冲星 `-global`）

| 方法 | 说明 |
|------|------|
| `add_pulsar(par_path, tim_path)` | 添加一个脉冲星（读取 par/tim、预处理、FJUMP；标记 global 模型） |
| `load_global_par(path)` | 把全局 par 合并进每个脉冲星（fit flag 2 → 全局参数） |
| `compute_residuals()` | 计算每个脉冲星的残差 |
| `fit(rescale=True) -> GlobalFitResult` | 联合全局拟合（`labels/is_global/updates/uncertainties/chi_squared/covariance`），并刷新参数/残差 |
| `num_pulsars()` / `pulsar_name(index)` | 脉冲星数量/名称 |
| `parameter(index, name)` / `parameters(index)` | 查询某脉冲星参数（含 `fit_flag` 2 全局标记与误差） |
| `residuals(index) -> Residuals` | 某脉冲星残差/TOA 元数据 |
| `write_par(index, path)` | 写某脉冲星 post-fit par |

## 当前范围与限制

- **全局拟合**：`GlobalSession` 覆盖 `-global` 联合拟合；`-global` 与
  `-dcf/-chol` GLS 同时使用仍不支持（CLI 同样限制）；polyco/predictor 由
  `write_polyco`/`write_predictor` 暴露。
- **预处理**：`load_tim` 复刻 CLI 的 TOFFSET/`-to`/`.tim` 指令/噪声/FJUMP；
  额外的 `filter/pass_toas/delete_from_file/modify_file/select_file/set_dm_file/
  simulate/set_start_last/set_epoch/clear_jumps` 方法直接复用库实现。
- **插件**：`run_plugin` 通过完整值快照运行内置/动态分析插件，支持宿主参数/导数/
  TIM 编辑/写 par/autoDM/averageData/重拟合回调，支持 `plugin_dirs` 与
  `run_plugin_capture`（POSIX stdout 捕获，4 MB 缓冲）；fit 快照存在时提供 matrix
  数据并使用参考显示标签。fixData（plot 1）与图形插件（plotMany/plk/quickplot/
  splk）为非交互子集（DEVIATIONS #66）；直接写 stdout 的插件建议用
  `run_plugin_capture` 或在 CLI 使用。
- **星历**：非 `@` 站点需要可用的 JPL 星历文件；`open_ephemeris` 可显式指定
  名称或路径，缺失时会抛 `PhametronError`（纯 `@` 数据不需要星历）。
- **线程安全**：同一个 `Session` 不支持并发调用；不同线程使用独立 `Session`。
- **错误类型**：库错误统一抛 `phametron.PhametronError`（消息来自 C++ 异常文本）。
- `write_side_outputs(output_dir)` 在内部临时切换工作目录写文件后恢复（进程级
  切换，不适用于并发线程）。

## 开发扩展

1. 在 `bindings/python/phametron_capi.h` 声明 `extern "C"` 函数；
2. 在 `bindings/python/phametron_capi.cpp` 用 `guarded(...)` 包装实现（确保异常
   转成错误码 + 错误缓冲）；
3. 在 `bindings/python/phametron/__init__.py` 注册 ctypes 签名并封装为 Python
   API；
4. 在 `tests/python/test_python_bindings.py` 添加运行时测试（CTest
   `python_bindings`）。
