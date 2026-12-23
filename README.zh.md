# Phametron

现代 C++17 脉冲星计时引擎——TOA 预测、残差计算与计时模型拟合。

[中文](README.zh.md)

- **科学基准学 TEMPO2**：所有物理结果（残差、拟合参数）以 TEMPO2 为 golden 基准逐位对拍。
- **代码结构学 PINT**：组件化计时模型、自描述参数注册表、单 TOA 全链路追踪（`--trace`），代码即文档。
- **工程约定与 [Phasotron](../phasotron) 同源**：spdlog 模块日志、统一错误类型、CMake presets。

## 现状

| 里程碑 | 内容 | 验收 |
|--------|------|------|
| M1 ✅ | core（日志/错误/强类型时间）+ par/tim 读取 + 自转模型残差 + `--trace` | G1（'@' TOA）8/8 逐位一致 vs TEMPO2 |
| M2 ✅ | 钟链图搜索 + DE440 历表 + IF99 时间历表 TT-TDB + Roemer/Shapiro 迭代 + 太阳风 + 行星 Shapiro | G2（'coe' 站点）8/8 ≤ 6.4 ns |
| M3a ✅ | 二元注册表 + BT/ELL1/DD（BT/ELL1 的 torb 逐位一致） | G4：3/3 ≤ 7.3 ns |
| M3b | DDK/DDS/DDGR/DDH/ELL1H/ELL1k/BTJ/BTX/MSS/T2 | G4b 对拍 |
| M4 | 拟合器（Normal/QR/SVD/Cholesky）+ jump/DMX + 噪声 | G5/G6 对拍 |
| M5 | 完整 CLI 兼容、PGPLOT 绘图、文档定稿 | G7/G8 全通过 |

## 构建

依赖：CMake ≥ 3.18、C++17 编译器、`$TEMPO2` 运行时数据目录（钟文件、历表——与 TEMPO2
共享同一套 T2runtime 数据）。

```bash
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug          # 7/7 单元测试
```

Presets：`debug` / `release` / `asan`（ASan+UBSan）。第三方库 vendored：spdlog、CLI11、
jpleph（与 TEMPO2 逐字相同）、SOFA（来自 `github.com/handong1979/orbitdynamics`）。

## 用法

```bash
# TEMPO2 兼容语法：
pham -f pulsar.par observations.tim --resid residuals.dat

# 单 TOA 全链路追踪（教学与调试主工具）：
pham -f pulsar.par observations.tim --trace 4

# 日志细粒度调级：
pham -f pulsar.par observations.tim --log-level "clock:debug,fit:info"
```

示例 trace（TOA #4，'coe' 地心站）：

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

## 设计文档

- [docs/DESIGN.md](docs/DESIGN.md) — 架构设计：组件化模型、参数注册表、流水线、学习路径
- [docs/PARITY.md](docs/PARITY.md) — TEMPO2 功能对齐清单与 CLI 兼容矩阵
- [docs/DEVIATIONS.md](docs/DEVIATIONS.md) — 与 TEMPO2 的书面偏差记录
- [tests/golden/README.md](tests/golden/README.md) — golden 对拍复现步骤

## 命名

Phametron 是一个逻辑自洽、且在当前脉冲星计时软件生态中未见明显撞名的候选名。
命名逻辑成立：

它由 Phase（相位）与 Metron（希腊语"度量"）拼接而成，语义指向"相位度量"。脉冲星计时
的核心观测量正是脉冲到达相位，拟合的目标也是相位残差，因此这个名字在领域内是讲得通的。
命令行可简写为 pham，长度可接受。
