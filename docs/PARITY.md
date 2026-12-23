# TEMPO2 功能对齐清单（PARITY）

状态：v1（2026-12-22）
配套文档：[DESIGN.md](DESIGN.md)（结构设计）。本文回答一个问题：
**"与 TEMPO2 功能一致"具体指什么**——逐功能域盘点 TEMPO2 的现状，
给出 Phametron 的结构落点与验收方式。对拍标准贯穿全文：
**同输入 → 同残差、同拟合结果（rel diff < 1e-15）**。

分工一句话：**科学基准（数值行为）学 TEMPO2；代码结构学 PINT**——
组件化、参数自描述、延迟/相位分离、单 TOA 可追踪（DESIGN.md §15）。
TEMPO2 乱的部分（上帝对象、全局变量、strcmp 分发、定长数组）一律不搬。

---

## 1. 总原则

1. **功能一致 ≠ 代码照搬**：凡是数值行为（公式、常数、文件格式、输出列）必须与 TEMPO2 一致；
   凡是代码结构（上帝对象、全局变量、strcmp 分发、定长数组）一律不保留，由 [DESIGN.md](DESIGN.md)
   的结构替代。
2. **数据文件直接复用**：TEMPO2 的 T2runtime 数据文件（钟表、观测台表、历表、太阳风模型）
   是社区事实标准，Phametron 直接解析同一批文件、同一格式，不发明新格式。
   这本身就是功能一致的一部分。
3. **CLI 兼容核心集**：脚本里最常见的 TEMPO2 调用方式在 `pham` 下不改一行即可工作
   （对齐矩阵见 §9）；Phametron 特有扩展用长选项，与兼容选项不冲突。
4. **每个功能域有对拍基准组**（§10 golden 数据集），里程碑按基准组验收。

---

## 2. 功能域总览

| 功能域 | TEMPO2 现状 | Phametron 落点 | 对拍验收 |
|--------|-------------|----------------|----------|
| 时间/钟改正 | 88 个时钟文件、leap.sec、ut1.dat，clkcorr.C 870 行散链 | `clock` 模块：`ClockChain` 显式改正链（§3） | 钟改正单元值逐段对拍 |
| 历表 | jpleph.c 自研读取 + calceph 双路径，算两遍 hack | `ephemeris` 模块：`Ephemeris` 接口，DE4xx 直读 | 地球/行星状态向量对拍 |
| 观测台 | obsys.dat，卫星 TOA、地心/大地坐标混在 get_obsCoord | `observatory` 模块：`Observatory` 表 + 坐标变换 | 台站位置/速度对拍 |
| 传播延迟 | DM、太阳风（91 个模型文件）、对流层散落多处 | `model/dispersion` + `media` 组件 | 各延迟项对拍 |
| 计时模型 | ~150 参数、3026 行解析、12 连 strcmp | `ParameterRegistry` + `PhaseComponent` 组合 | 残差逐 TOA 对拍 |
| 二元模型 | 13 个模型，无接口、复制粘贴参数处理 | `BinaryModel` 注册表 | 每模型残差对拍 |
| 拟合 | t2fit.C 2277 行 + stdFitFuncs if-else | `fit` 模块：LinearFitter 接口 + 约束表 | 拟合参数/误差对拍 |
| 噪声 | EFAC/EQUAD/TNEF/TNEQ/ECORR/cholesky 协方差 | `fit/noise_model` 值对象 | 权重与 chisq 对拍 |
| 输出 | 残差/新 par/polyco 等 13 种文件，textOutput.C 2175 行 | `io` 写出器（格式兼容） | 文件逐值对拍 |
| CLI | ~31 选项（tempo2.C 14 + preProcess.C 17）+ 插件入口 | `pham` 兼容核心集 | 脚本无感迁移 |
| 多脉冲星全局拟合 | forceGlobalFit 全局变量 | `Session` 多模型 + GlobalFitContext | 全局拟合对拍 |
| polyco 预测 | tempo2pred.c + polyco.C | `predict` 模块（与 Phasotron 的 predict 同源） | polyco 逐值对拍 |

---

## 3. 时间与钟改正（TEMPO2：clkcorr.C / tai2tt.C / toa2utc.C / utc2tai.C）

TEMPO2 现状：改正链条以 `obsn[i].correctionsTT[]` 数组隐式拼接，"corrects_to" 是字符串标签，
钟文件解析和链搜索混在一起；88 个 `*.clk` 文件 + `leap.sec` + `ut1.dat`。

Phametron 结构：

```
ClockCorrection {                 // 一段改正：区间 + 多项式/插值 + 目标标度
    MJD valid_start, valid_end;
    std::string corrects_to;      // 保留字符串目标（文件格式如此）
    Polynomial interpolant;       // 或分段线性
};
class ClockChain {                // 显式链条：UTC(obs) → UTC(NIST) → TAI → TT → TDB/TEPH
    std::vector<ClockCorrection> segments;
    Seconds evaluate(MJD at_time) const;      // 报错时指出缺哪一段、缺多久
};
```

- 文件格式与 TEMPO2 逐字节兼容（含 `time.dat`、`leap.sec`、`ut1.dat`）。
- 覆盖缺口是**显式错误**（`ClockFileError`，列出缺的区间与涉及的 TOA 数），
  不是 TEMPO2 式的警告后继续。
- 阅历表方向（TT→TDB）：TEMPO2 的 `ifteph.C`（IF99/FB90）与 `TDB.1950.2050` 格式原样支持。

## 4. 历表与太阳系（TEMPO2：jpleph.c / readEphemeris.C / tt2tb.C / eop.C）

- `Ephemeris` 接口：`state_vector(Body, MJD) → position/velocity (光秒, 光秒/天)`。
  实现：`JplEphemeris`（直读 DE200/405/421/430/440 二进制块，替代 jpleph.c 的全局句柄式 API）、
  可选 `CalcephEphemeris`。
- **废除算两遍 hack**：TEMPO2 在 `ephemeris_routines` 里先用未定 TB 再重算一遍；
  Phametron 显式两阶段——`tt_tb_estimate → 历表查询 → tt_tb_refine`，写进 pipeline 注释。
- 地球定向（EOP：极移、UT1-UTC、章动）：`earth` 数据文件原样读取；
  T2C 矩阵两种实现（IAU2000B / TEMPO 仿真模式）作为 `RuntimeConfig` 的显式开关。
- 爱因斯坦延迟（TT-TB）、太阳/行星 Shapiro、行星项：`model/solar_system` 组件，
  每项一个函数一个测试，不做 TEMPO2 式的散落赋值。

## 5. 观测台（TEMPO2：observatory.C / obsys.dat）

- `Observatory` 表：原样读 `obsys.dat`（NIST 编码兼容）；卫星 TOA（`-site` 卫星名）
  与 TEMPO2 相同的查找语义。
- 大地/地心坐标转换、地极极移集中在 `observatory` 模块，单元测试对照 IERS 算例。
- TEMPO2 的 `telID[100]` 定长字符串 → `std::string observatory_id`。

## 6. 传播介质延迟（TEMPO2：dm_delays.C / sw_delay.C / tropo.C）

| 项 | TEMPO2 | Phametron |
|----|--------|-----------|
| 色散 | DM 多阶导数，tdis1/tdis2 混在 formResiduals | `DispersionComponent`：纯函数 `dm_delay(DM, freq, freq_ref)` |
| DMX | param_dmx 512 上限定长数组 | `DmxModel`：`std::vector<DmxInterval>`，无上限 |
| 太阳风 | ISZ/球面模型 + 91 个 SWGP 系数文件 | `SolarWindModel` 接口 + 系数文件加载器（格式复用） |
| 对流层 | tropo.C | `TroposphericDelay`（默认开/关与 TEMPO2 一致） |
| 色散噪声 | TNChrom 系列 | 归入 `NoiseModel`（§8） |

## 7. 计时模型参数（TEMPO2：enum label ~150 项 / readParfile.C 3026 行）

按类归组（全量清单以 `ParameterRegistry` 注册表为唯一权威源，代码即文档）：

| 组 | 参数（TEMPO2 名） | Phametron 组件 |
|----|-------------------|----------------|
| 自转 | F0–F12、PEPOCH、部分 BRK | `SpindownComponent` |
| 天测 | RAJ DECJ PMRA PMDEC PMRA2 PMDEC2 PX；黄道系 ELONG ELAT PMELONG PMELAT；ECLIPED | `AstrometryComponent`（含赤道↔黄道转换） |
| 色散 | DM DM1–DM9 DMEPOCH、DMX DMXR1 DMXR2、CHROMX | `DispersionComponent` |
| 轨道 | PB/T0/A1/ECC/OM 及导数 PBDOT XPBDOT A1DOT A2DOT OMDOT；ELL1 系 EPS1 EPS2 TASC；FB0–FBn | 各 `BinaryModel` 注册 |
| 跳变 | JUMP FDJUMP TOFFSET BPJ 系、PHASEJUMP | `JumpModel`（值/段/旗标） |
| 相位参考 | TZRMJD TZRFRQ TZRSITE、REFPHS mean/TZR、START FINISH TRACK | `PhaseReference`（显式策略枚举） |
| 脉冲星演化 | GLITCH 系 GLEP GLPH GLF0 GLF1 GLF2 GLTD GLF0D（含 2/3 重） | `GlitchComponent` |
| 波形/插值 | WAVE 系、IFUNC、DMMODEL、TEL_DX/DY/DZ、TELX/Y/Z、QUAD_IFUNC | `TabulatedFunctionComponent` 族 |
| 引力波 | GWSINGLE CGW H3 H4 NHARM STIG GWM 系 | `GravitationalWaveComponent` 族 |
| 太阳风 | NE_SW NE_SW_SIN NE_SW_IFUNC SWGP | `SolarWindModel` |
| 视线效应 | SHKLOVSKII(派生) DSHK A0 B0 KOM KIN 等 | 归属各组件 |
| 派生量 | SINI M2 MTOT GAMMA（由其他参数导出或拟合） | `ParameterDescriptor::update_after_fit` 链 |

每个参数的 `apply_to_model / derivative / update_after_fit` 三件套写在组件实现文件里，
注册表在启动时聚合——**TEMPO2 改一处参数要动 5-6 个文件，这里只动组件文件**。

## 8. 拟合与噪声（TEMPO2：t2fit.C / doFit.C / cholesky*.C / TKfit.C）

- 拟合器接口三实现：NormalEquations / QR（`-qrfit`）/ SVD（`-svdfit`），底层 BLAS/LAPACK，
  保留手写路径仅作对拍参照。
- 约束系统：TEMPO2 的 `enum constraint`（ifunc 协方差、DMMODEL 均值、红噪声正弦约束…）
  → `ConstraintDescriptor` 表，与参数注册表同构。
- 噪声：
  - 白噪声：`T2EFAC/T2EQUAD/TNEF/TNEQ/ECORR`（按 flag 匹配）→ `NoiseModel::weight(index)`；
  - 协方差拟合（`-dcf`/cholesky 文件、TNRed/TNDM/TNGroup/TNChrom 谱参数）→
    `NoiseModel::covariance()`，GLS 路径（Cholesky 分解协方差）作为 `LinearFitter` 第四实现；
  - TempoNest 参数（TN*）解析与信号注入语义保持（`TNsubtractRed` 等开关照搬）。
- 全局拟合：`Session` 持多个 `TimingModel`，全局参数（如 GBT 台站钟差）用
  `GlobalFitContext` 连接设计矩阵分块——替代 TEMPO2 的 `forceGlobalFit` 全局变量与
  `fitFlag=2` 魔数。
- 迭代与收敛、`START/FINISH` 区间、`-norescale`、链接参数（linkFrom/linkTo →
  `ParameterLink{source, target}` 显式结构）全部保留语义。

## 9. CLI 兼容矩阵（`pham` 对 TEMPO2 调用）

**核心兼容集**（脚本无感）：

| TEMPO2 用法 | pham 行为 |
|-------------|-----------|
| `tempo2 -f xx.par xx.tim` | `pham -f xx.par xx.tim`（可多对） |
| `-fit param` / `-nofit` / `-set p v` | 同义直通 |
| `-outpar f` / `-newpar` | 同义 |
| `-resid` / `-writeres` / `-writetim` | 同义（输出格式逐值对拍） |
| `-gr plugin` / `-output plugin` | 计算类插件移植后可用；GUI 插件见 §11 |
| `-global g.par` | 支持（全局拟合） |
| `-clock c` / `-clkdir d` / `-ephemeris e` | 同义（+ `PHAMETRON_DATA` 路径） |
| `-tempo1` | 仿真模式开关（TDB 单位制 + TEMPO T2C），与 TEMPO2 语义一致 |
| `-qrfit` / `-svdfit` / `-dcf f` / `-noaccel` | 同义直通 |
| `-epoch centre` / `-nojump` / `-allglitch` / `-norescale` | 同义直通 |
| `-filter/-pass/-select/-del/-modify` | 同义（TOA 选择器进 `Session`，链式组合） |
| `-npsr/-nobs` | 接受并忽略（无定长数组，无需预分配——写入文档说明） |
| `-debug` / `-tcheck` | 映射到 `--log-level debug` / 阶段计时表 |
| `-displayVersion` / `-v` / `-h` | `-v`/`-h` 同义；CVS 版本机制废除（git 记录替代） |

**Phametron 扩展**（长选项）：`--log-level`、`--print-pipeline`、`--strict-par`、
`--trace <toa>`（单 TOA 全链路追踪，学习与调试主工具，见 DESIGN.md §15）、
`--format json|text`（输出）等，不与兼容集冲突。

## 10. golden 对拍基准组（tests/golden/）

| 组 | 内容 | 覆盖 |
|----|------|------|
| G1 spin | 纯自转 + PEPOCH/TZR | M1 |
| G2 astrometry | 赤道/黄道、PM、PX、行星项、EOP | M2 |
| G3 clock | 多观测台、88 钟文件子集、闰秒边界 | M2 |
| G4 binary | 13 个二元模型各一组文献算例 | M3 |
| G5 fit | F0/F1/RAJ/DECJ/PX/DM 联合拟合、jump、DMX | M4 |
| G6 noise | EFAC/EQUAD、-dcf cholesky、TN 参数 | M4 |
| G7 global | 双脉冲星全局拟合、台站全局参数 | M5 |
| G8 output | residuals/new.par/polyco 文件逐值 | 各里程碑 |

生成方式：用系统 TEMPO2 对 `tests/golden/data/` 跑出基准（脚本入库，可重生成）；
比对工具逐值断言 < 1e-15，不一致者进 `docs/DEVIATIONS.md` 书面记录。

## 11. 明确不做 / 延后（范围控制）

| TEMPO2 功能 | Phametron 决策 |
|-------------|----------------|
| PGPLOT 绘图（plk 的残差图等） | **已完成 M5b**：Phasar vendored 的 C11 PGPLOT（`../phasar/third_party/pgplot`，外部引用不拷贝——`cmake/VendoredPGPLOT.cmake`），`plot` 模块渲染残差-时间/残差-频率（`--plot dev --plot-kind time|freq`，PS/PNG/X11 驱动按平台探针）；不做 dlopen 插件壳，plk 式交互 GUI 延后 |
| 68 个一次性分析插件（GW 探测族、simulDM、fake 等） | 计算核心（谱估计、cholesky、模拟）以库 API 提供；壳层不再做插件系统，扩展走库 + Python |
| dlopen 插件 ABI | 不保留——历史包袱（全结构暴露）。Phametron 的扩展点是注册表，编译期即类型安全 |
| CVS `$Id` / displayVersion 机制 | 删除 |
| autotools 构建 | 删除，仅 CMake |
| `-npsr/-nobs` 上限 | 语义废除（动态内存），CLI 兼容接受但忽略 |

## 12. 里程碑 × 功能域

对拍验收与 [DESIGN.md §14](DESIGN.md) 的里程碑一一对应，验收物是 §10 基准组：
M1→G1，M2→G2+G3，M3→G4，M4→G5+G6，M5→G7+G8。
