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
| `write_par(path)` | 写 post-fit `.par`（带拟合误差） |
| `write_residuals(path, classic=True)` | 写 `residuals.dat`（`classic=True`）或 `--resid` 格式 |
| `write_tim(path)` | 写 FORMAT 1 `out.tim` |
| `write_side_outputs()` | 写 `ifunc.dat`/`clockOffset.dat`/`telescopeXYZ.dat`/`<PSR>.dm/.cm` 到当前工作目录 |

列表返回值是普通 Python `list`/`float`，需要数值计算时可自行
`numpy.asarray(...)`。

## 当前范围与限制

- **单脉冲星会话**：尚未暴露 `-global` 多脉冲星联合拟合接口（`Session` 一次一个
  model + 一个 tim）。
- **预处理子集**：`load_tim` 复刻 CLI 的 TOFFSET/`-to`/`.tim` 指令/噪声/FJUMP
  部分；`-filter/-pass/-select/-del/-modify`、`-setdm`、`-simulate`、`-nojump`
  等 CLI 选择/修改操作暂未做成 Python 方法（可在 C++/CLI 使用；后续可按需暴露）。
- **插件**：Python API 尚未执行 C ABI 分析插件（可用 CLI `--plugin` 或直接在
  Python 中实现分析）。
- **星历**：非 `@` 站点需要可用的 JPL 星历文件；`open_ephemeris` 可显式指定
  名称或路径，缺失时会抛 `PhametronError`（纯 `@` 数据不需要星历）。
- **线程安全**：同一个 `Session` 不支持并发调用；不同线程使用独立 `Session`。
- **错误类型**：库错误统一抛 `phametron.PhametronError`（消息来自 C++ 异常文本）。
- `write_side_outputs` 与 C++ `write_parameter_table_outputs` 一致，写到进程当前
  工作目录；需要其他目录时在 Python 中临时 `os.chdir` 或使用 `contextlib.chdir`
  （Python 3.11+）。

## 开发扩展

1. 在 `bindings/python/phametron_capi.h` 声明 `extern "C"` 函数；
2. 在 `bindings/python/phametron_capi.cpp` 用 `guarded(...)` 包装实现（确保异常
   转成错误码 + 错误缓冲）；
3. 在 `bindings/python/phametron/__init__.py` 注册 ctypes 签名并封装为 Python
   API；
4. 在 `tests/python/test_python_bindings.py` 添加运行时测试（CTest
   `python_bindings`）。
