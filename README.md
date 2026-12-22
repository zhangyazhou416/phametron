# Phametron / PHAMETRON

现代 C++17 脉冲星计时引擎——TOA 预测、残差计算与计时模型拟合。
A modern C++17 pulsar timing engine — TOA prediction, residual computation, and timing-model fitting.

- **科学基准学 TEMPO2**：所有物理结果（残差、拟合参数）以 TEMPO2 为 golden 基准逐位对拍。
  Scientific baseline follows TEMPO2: every physical result is regression-tested bit-for-bit against TEMPO2.
- **代码结构学 PINT**：组件化计时模型、自描述参数注册表、单 TOA 全链路追踪（`--trace`），代码即文档。
  Code structure follows PINT: component-based timing models, self-describing parameter
  registries, and per-TOA full-chain tracing (`--trace`) — the code is the documentation.
- **工程约定与 [Phasotron](../phasotron) 同源**：spdlog 模块日志、统一错误类型、CMake presets。
  Engineering conventions shared with [Phasotron](../phasotron): spdlog module logging,
  a unified error type, and CMake presets.

## 现状 / Status

| 里程碑 / Milestone | 内容 / Content | 验收 / Acceptance |
|--------------------|----------------|-------------------|
| M1 ✅ | core（日志/错误/强类型时间）+ par/tim 读取 + 自转模型残差 + `--trace` | G1（'@' TOA）8/8 逐位一致 / 8/8 bit-exact vs TEMPO2 |
| M2 ✅ | 钟链图搜索 + DE440 历表 + IF99 时间历表 TT-TDB + Roemer/Shapiro 迭代 + 太阳风 + 行星 Shapiro | G2（'coe' 站点）8/8 ≤ 6.4 ns / 8/8 within 6.4 ns |
| M3 | 二元模型注册表（BT/DD/ELL1…13 个）Binary-model registry | G4 对拍 vs TEMPO2 |
| M4 | 拟合器（Normal/QR/SVD/Cholesky）+ jump/DMX + 噪声 Fitter + noise | G5/G6 对拍 vs TEMPO2 |
| M5 | 完整 CLI 兼容、PGPLOT 绘图、文档定稿 Full CLI compat, PGPLOT plots | G7/G8 全通过 all green |

## 构建 / Build

依赖 / Requires: CMake ≥ 3.18, C++17 编译器/compiler, `$TEMPO2` 运行时数据目录
（钟文件、历表；与 TEMPO2 共享同一套 T2runtime 数据 / shares TEMPO2's runtime data tree）。

```bash
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug          # 7/7 单元测试 unit tests
```

Presets：`debug` / `release` / `asan`（ASan+UBSan）。
第三方库 vendored：spdlog、CLI11、jpleph（与 TEMPO2 逐字相同）、SOFA（来自
`github.com/handong1979/orbitdynamics`）。Vendored: spdlog, CLI11, jpleph
(verbatim from TEMPO2), SOFA (from github.com/handong1979/orbitdynamics).

## 用法 / Usage

```bash
# TEMPO2 兼容语法 TEMPO2-compatible syntax:
pham -f pulsar.par observations.tim --resid residuals.dat

# 单 TOA 全链路追踪（教学与调试主工具）
# Full single-TOA trace through every pipeline stage (teaching + debugging):
pham -f pulsar.par observations.tim --trace 4

# 日志细粒度调级 fine-grained log levels:
pham -f pulsar.par observations.tim --log-level "clock:debug,fit:info"
```

示例输出 / Example trace (TOA #4, 'coe' geocentric site):

```
TOA #4  site=coe  sat=55276.6105273902  freq=1400.000000 MHz  err=13.750000 us
  clock_corrections    UTC(coe) -> UTC -> TAI -> TT(BIPM2019) = 66.1840273328488 s
  tt_tdb               TT-Teph = 0.0016169382939938 s, TT-TDB = 16.2551238046624 s
  barycentric_time     roemer = -499.035941102488 s, shapiro_sun = 9.27544e-05 s,
                       shapiro_planets = 7.29e-09 s, solar_wind = 1.0085e-05 s
  spin_phase           phase = 11742125.824 cycles (dt = 1089132.97 s since PEPOCH)
  residual_formation   r = fold(P - frac(P0)) - fold(P_tzr - frac(P0)); residual = r/F0
  => residual = -0.00242850081708431 s
```

## 设计文档 / Design documents

- [docs/DESIGN.md](docs/DESIGN.md) — 架构设计：组件化模型、参数注册表、流水线、学习路径 / architecture:
  component model, parameter registry, pipeline, learning path
- [docs/PARITY.md](docs/PARITY.md) — TEMPO2 功能对齐清单与 CLI 兼容矩阵 / TEMPO2 functional
  parity matrix and CLI compatibility
- [docs/DEVIATIONS.md](docs/DEVIATIONS.md) — 与 TEMPO2 的书面偏差记录 / written record of every
  deliberate deviation from TEMPO2
- [tests/golden/README.md](tests/golden/README.md) — golden 对拍复现步骤 / golden regression how-to

## 命名 / Naming

Phametron 是一个逻辑自洽、且在当前脉冲星计时软件生态中未见明显撞名的候选名。
命名逻辑成立：

它由 Phase（相位）与 Metron（希腊语"度量"）拼接而成，语义指向"相位度量"。脉冲星计时
的核心观测量正是脉冲到达相位，拟合的目标也是相位残差，因此这个名字在领域内是讲得通的。
命令行可简写为 pham，长度可接受。

Phametron is a self-consistent candidate name with no known collision in the current
pulsar-timing software ecosystem. It joins Phase with Metron (Greek, "measure"),
pointing at "phase measurement": the observable of pulsar timing is the pulse phase of
arrival, and what we fit is the phase residual. The CLI short form is `pham`.
