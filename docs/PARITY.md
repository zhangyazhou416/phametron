# TEMPO2 功能对齐清单（PARITY）

状态：v1（2026-12-22）；v2（2026-12-25，补 M5w–M5y 落地状态与 §13 剩余差距规划）；v3（2026-12-26，M5z 侧输出/插件/CLI 环境变量收尾）；v5（2026-12-26，CLI 扩展补齐）；v6（2026-12-26，插件移植首批 general2/exportres + ABI 扩展）；v7（2026-12-26，插件移植第二批 matrix/add_pulseNumber/storeTNDM + fit/TIM 回调）；v8（2026-12-26，插件第三批 flagOutliers/autoDM/averageData + 宿主重拟合/多 flag/Python 插件与预处理/多脉冲星 matrix/JSON 策略）；v9（2026-12-26，averageData 完整移植 + 图形插件非交互子集 + CLI -gr 映射 + Python GlobalSession/GLS/插件增强）；v10（2026-12-26，-gr 参考式参数透传 + 图形插件轴模式/叠加/.res）；v11（2026-12-26，stridefit2 插件 + 窗口拟合引擎）；v12（2026-12-26，dm 插件 + 逐窗 DM 拟合）；v13（2026-12-26，simulDM 插件）；v14（2026-12-26，plk/quickplot/splk 交互循环 + 宿主交互回调）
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
| 观测台 | obsys.dat，卫星 TOA、地心/大地坐标混在 get_obsCoord | `observatory` 模块：`Observatory` 表 + 坐标变换；**已落地 M5h**（get_obsCoord_IAU2000B 经 SOFA c2t00b + EOP 序列，observatory_earth/siteVel/zenith 接入 tt_tdb/Roemer/Shapiro/太阳风/行星 Shapiro/对流层；GRS80 大地坐标）；**M5v 补 TEMPO T2C 分支与 STL/STL_FBAT 卫星链** | 台站位置/速度对拍：G3 多台站+闰秒边界 **≤ 4.6e-13 s**；STL/STL_FBAT golden 逐位一致 |
| 传播延迟 | DM、太阳风（91 个模型文件）、对流层散落多处 | `model/dispersion` + `media` 组件 | 各延迟项对拍 |
| 计时模型 | ~150 参数、3026 行解析、12 连 strcmp | `ParameterRegistry` + `PhaseComponent` 组合 | 残差逐 TOA 对拍 |
| 二元模型 | 13 个模型，无接口、复制粘贴参数处理 | `BinaryModel` 注册表 | 每模型残差对拍 |
| 拟合 | t2fit.C 2277 行 + stdFitFuncs if-else | `fit` 模块：LinearFitter 接口 + 约束表 | 拟合参数/误差对拍 |
| 噪声 | EFAC/EQUAD/TNEF/TNEQ/ECORR/cholesky 协方差 + WAVE 表格族 | WAVE fitwaves **已落地 M5n**（相位注入 + 2·nWhite 拟合列 + 减法更新 + 输出回写，golden G6-wave 幅度与残差逐位一致）；**IFUNC/DMMODEL 已落地 M5n**（IFUNC 相位插值 [sinc/线性/阶梯] + ifuncN 列、DMMODEL 色散分支 + DM/CM 列 + DMMODEL_MEAN 约束行，golden G6-ifunc 表值逐位一致 / G6-dmmodel F0 逐位一致；IFUNC_F0 简并容差见 #31）；TELX 拟合列 M5r 已落地、IFUNC_COV M5q 已落地。`fit/noise_model` 值对象 + `model/noise` 膨胀（preProcess 移植；**已落地 M5j/M5k/M5o**：EFAC/EQUAD 家族入 toaErr + `-dcf` GLS 白化拟合 + TNRed\*/TNDM\* 傅里叶 GP 约束拟合 + ECORR/TNSECORR 逐 epoch jitter 约束拟合（selector 匹配、30 s 同观测分组、1e6/ecorr 先验行、TNsubtractWhite 读写；par `MODE`/`WEIGHT` 与 .tim `MODE` 的加权拟合开关），均逐位对拍） | 权重与 chisq 对拍（G6n/G6-N ✅） |
| 输出 | 残差/新 par/polyco 等 13 种文件，textOutput.C 2175 行 | `io` 写出器（格式兼容） | 文件逐值对拍 |
| CLI | ~31 选项（tempo2.C 14 + preProcess.C 17）+ 插件入口 | `pham` 兼容核心集 | 脚本无感迁移 |
| 多脉冲星全局拟合 | forceGlobalFit 全局变量 | `Session` 多模型 + GlobalFitContext | 全局拟合对拍 |
| polyco 预测 | tempo2pred.c + polyco.C | `predict` 模块（**已落地 M5l**：TEMPO1 式 `-polyco` 逐式移植——atimfake 假 TOA 布局 + tzFit Chebyshev 拟合 + chebpc/pcshft，`polyco_new.dat`/`newpolyco.dat` 双文件输出；G8 golden：头字段/rphase/F0/DM/doppler 逐位一致，系数至相位求和舍入底；**`-pred` 已落地 M5s**：2D Chebyshev 预测器——ChebyModel/ChebyModelSet 构造/写 t2pred.dat/自检 + Cheby2D 变换、Clenshaw 求值、时间导数块与 T2Predictor 读取求值接口，G8-pred golden RMS/MAV 逐字符一致、系数段尺度相对差 <1e-17） | polyco 逐值对拍（G8 ✅）；pred 逐值对拍（G8-pred ✅） |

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
| 对流层 | tropo.C | `TroposphericDelay`（**已落地 M5h**：`model/troposphere.cpp` NMF 静力/湿映射 + atmosphere/*.sap/*.zwd 表 + COE 跳过 + 无数据回退标准气压 101.325 kPa；对拍逐位一致） |
| 色散噪声 | TNChrom 系列 | 归入 `NoiseModel`（§8） |

## 7. 计时模型参数（TEMPO2：enum label ~150 项 / readParfile.C 3026 行）

按类归组（全量清单以 `ParameterRegistry` 注册表为唯一权威源，代码即文档）：

| 组 | 参数（TEMPO2 名） | Phametron 组件 |
|----|-------------------|----------------|
| 自转 | F0–F12、PEPOCH、部分 BRK | `SpindownComponent` |
| 天测 | RAJ DECJ PMRA PMDEC PMRA2 PMDEC2 PX；黄道系 ELONG ELAT PMELONG PMELAT（**已落地 M5f**：读入时真转换到赤道——几何等价于 tempo2 的直通+equ2ecl 向量旋转，残差一致到底座；混用两系报错；ELONG/ELAT 须成对）| `AstrometryComponent`（含赤道↔黄道转换） |
| 色散 | DM DM1–DM9 DMEPOCH、DMX DMXR1 DMXR2、CHROMX | `DispersionComponent` |
| 轨道 | PB/T0/A1/ECC/OM 及导数 PBDOT XPBDOT A1DOT A2DOT OMDOT；ELL1 系 EPS1 EPS2 TASC；FB0–FBn | 各 `BinaryModel` 注册 |
| 跳变 | JUMP FDJUMP TOFFSET BPJ 系、PHASEJUMP | `JumpModel`（值/段/旗标） |
| 相位参考 | TZRMJD TZRFRQ TZRSITE、REFPHS mean/TZR、START FINISH TRACK | `PhaseReference`（显式策略枚举） |
| 脉冲星演化 | GLITCH 系 GLEP GLPH GLF0 GLF1 GLF2 GLTD GLF0D（含 2/3 重，**已落地 M5d**：`GlitchComponent`，残差/拟合列逐位对拍，`-allglitch` 绕过数据跨度门控）+ NUDOT_EPOCH/AMP/TIME 切换族（**已落地 M5p**：相位项逐式、bare NUDOT_AMP 交替填充、无拟合列同参考；无参考二进制可对拍见 #35） | `GlitchComponent` |
| 波形/插值 | WAVE 系、IFUNC、DMMODEL、TEL_DX/DY/DZ、TELX/Y/Z、QUAD_IFUNC | `TabulatedFunctionComponent` 族 |
| 引力波 | GWSINGLE CGW H3 H4 NHARM STIG GWM 系 | `GwComponent`（**已落地 M5t**：GW_SINGLE/CGW_FREQ 连续波+脉冲星项、GWM 单/双幅、GWCS 宇宙弦、GWB 高斯暴——响应矩阵/归一/守卫逐式移植，G6-gw 9 变体残差逐位一致；GWECC 偏心双星（M5v；PSRTERM 0/1/2，TZR 合成观测的延续状态未建模见 #41(f)）、GW 拟合列 GWM_AMP/GWM_A1/A2、GWCS_A1/A2、GW_SINGLE（M5v，设计矩阵与参考一致，拟合解可因与 F0/F1 共线发散 #41(b)）、TNShapelet（M5v）） | 残差逐位对拍 ✅（G6-gw） |
| 太阳风 | NE_SW NE_SW_SIN NE_SW_IFUNC SWGP | `SolarWindModel` |
| 视线效应 | SHKLOVSKII(派生) DSHK A0 B0 KOM KIN 等 | 归属各组件；**DSHK 已落地 M5e**（`stage_shklovskii` 逐位移植 + stdPosition 列；PX 从 DSHK 链接的扩展随参数链接工作） |
| 派生量 | SINI M2 MTOT GAMMA（由其他参数导出或拟合） | `ParameterDescriptor::update_after_fit` 链 |

每个参数的 `apply_to_model / derivative / update_after_fit` 三件套写在组件实现文件里，
注册表在启动时聚合——**TEMPO2 改一处参数要动 5-6 个文件，这里只动组件文件**。

## 8. 拟合与噪声（TEMPO2：t2fit.C / doFit.C / cholesky*.C / TKfit.C）

- 拟合器接口三实现：NormalEquations / QR（`-qrfit`）/ SVD（`-svdfit`），底层 BLAS/LAPACK，
  保留手写路径仅作对拍参照。
- 约束系统：TEMPO2 的 `enum constraint`（ifunc 协方差、DMMODEL 均值、红噪声正弦约束…）
  → 与参数注册表同构的描述符表。**已落地 M5k**：约束行以增广行形式进入求解器
  （数据行白化、约束行原样附加——TKfit 的 augmented assembly），红噪声/DM 谱的
  高斯先验权重（constraints_nestlike_red/_dm 逐式移植，含 log 频段 df、corner、
  第二幂律、QP 项）驱动 TNRed\*/TNDM\* 傅里叶列；**已落地 M5o**：ECORR/TNSECORR
  逐 epoch jitter 列与先验约束行（selector 匹配、30 s 同观测分组、1e6/ecorr 先验权重、
  重叠 selector 显式报错）；**已落地 M5p**：`CONSTRAIN PARAM <name> <value> <error>`
  高斯先验行（RAJ/DECJ 六十进制解析、PM*/OM/KOM/F_k factor 逐式、RHS 按 QR 分支
  语义应用——参考 SVD 分支丢弃 RHS 见 #34）；**已落地 M5q**：`CONSTRAIN IFUNC_COV`
  （表历元协方差 Cholesky 约束行，L[ii][k] 权重——参考的约束函数读行外元素，意图
  移植见 #36）；**已落地 M5r**：TNBand/TNGroup/TNChrom/SWGP 列与先验、NE_SW 拟合、
  `CONSTRAIN TEL_DX/DY/DZ`（3 行多项式 + CONSTRAINT_EFACTOR）；**已落地 M5u**：
  DMMODEL 约束族（MEAN/X/CMX/CUBIC/YEAR/DM1 行）、NE_SW_IFUNC（表+列+约束行）；
  DMMODEL_PX 已落地（M5v，拟合值 M5y 逐位一致）；IFUNC 多项式阶/QIFUNC 约束与其余缺口见 §13。
- 噪声：
  - 白噪声：`T2EFAC/T2EQUAD/TNEF/TNEQ/ECORR`（按 flag 匹配）→ `NoiseModel::weight(index)`；
  - 协方差拟合（`-dcf`/cholesky 文件、TNRed/TNDM/TNGroup/TNChrom 谱参数）→
    `NoiseModel::covariance()`，GLS 路径（Cholesky 分解协方差）作为 `LinearFitter` 第四实现；
  - TempoNest 参数（TN*）解析与信号注入语义保持（`TNsubtractRed` 等开关照搬）。
- 全局拟合：**已落地 M5m**——`solve_global_fit` 把各模型的增广设计
  （[局部..., 全局...] 列、各自的 error 白化、约束行原样附加）装配为
  [全局, 模型 0 局部, 模型 1 局部, ...] 列序的单一 long-double SVD，
  `model_column_map` 把解缠回每个模型（t2fit.C:356-534 的逆过程）；
  全局参数经普通更新函数应用到每个模型（值共享）。
- 迭代与收敛、`START/FINISH` 区间、`-norescale`、链接参数（linkFrom/linkTo →
  `ParameterLink{source, target}` 显式结构）全部保留语义。

## 9. CLI 兼容矩阵（`pham` 对 TEMPO2 调用）

**核心兼容集**（脚本无感）：

| TEMPO2 用法 | pham 行为 | 状态 |
|-------------|-----------|------|
| `tempo2 -f xx.par xx.tim` | `pham -f xx.par xx.tim`（可多对，逐对独立处理） | ✅ |
| `-fit param`（可重复） | 同义：未设置的参数以值 0 创建并纳入拟合（preProcess.C 语义） | ✅ |
| `-set p v`（可重复） | 同义：覆盖 value/prefit、标记 set；`-set NITS n` 控制迭代数 | ✅ |
| `-nofit` | 同义：所有 fitFlag 清零。tempo2 -nofit 仍内拟合 DC 均值，但该 offset 只进报告、不改残差输出——pham 跳过拟合，输出等价 | ✅ |
| `-outpar f` | 同义（M4 已对拍误差列） | ✅ |
| `-newpar` | 同义：写 new.par | ✅ |
| `-residuals` | 同义：写 residuals.dat（`%.10g %.10g %.10g` = bat−PEPOCH、residual、err×1e−6，含删除行——与 textOutput.C 逐列一致） | ✅ |
| `-writetim` | 同义：写 out.tim（FORMAT 1 + MODE 1，删除行 `C` 前缀，writeTim 布局） | ✅ |
| `-gr plugin` / `-output plugin` | TEMPO2 `.t2` 全结构 ABI 不兼容（见 §11/DESIGN §16）；计算/分析插件走 pham 自有 C ABI v1：`--plugin NAME\|PATH`、`--plugin-dir DIR`、`--list-plugins`（内置 residuals_csv/residual_stats/general2/exportres/matrix/add_pulseNumber/storeTNDM/flagOutliers/autoDM/averageData/angle/fixData/stridefit2/dm/simulDM/grTemplate/plotMany/plk/quickplot/splk；`PHAM_PLUGIN_PATH`/`$PHAMETRON/plugins`；DEVIATIONS #59/#63/#64/#65/#66/#67/#68/#69/#70/#71）；`-s/-file/-outfile` 与 `--plugin-arg` 传插件参数；GUI 插件见 §11 | 部分（自有 C ABI；已移植 general2/exportres/matrix/add_pulseNumber/storeTNDM/flagOutliers/autoDM/averageData（完整）/angle/fixData（plot1）/stridefit2/dm/simulDM/plotMany/plk/quickplot/splk（核心交互完整，高级键见 #71）） |
| `-polyco "args"` / `-polyco_file` | 同义：TEMPO1 式 polyco 生成（polyco.C 逐式移植，M5l） | ✅ |
| `-pred "args"` | 同义：2D Chebyshev 预测器（tempo2.C:425-500 逐式，写 t2pred.dat 后返回，M5s；G8-pred golden） | ✅ |
| `-global g.par` | 同义：全局 par 并入每个脉冲星，fit flag 2 参数联合拟合（t2fit.C:356-534 增广装配逐式移植；M5m；golden G7 F0 逐位一致）。注：参考引擎的 JUMP fit flag 只认 0/1（flag 2 = 不拟合，readParfile.C:295-334），Phametron 同语义 | ✅ |
| `-clock c` | 同义：覆盖 par CLK 目标实现 | ✅ |
| `-clkdir d` | 同义：额外钟表搜索目录（先于 $TEMPO2/clock，badness 0） | ✅ |
| `-ephemeris e` | 同义（名称或显式路径；注：此版本 tempo2 无该选项，pham 作为等义扩展） | ✅ |
| `-tempo1` | 同义 + par `EPHVER 2`/`TEMPO1` 触发同一配置（preProcessSimple.C：TDB 单位制 → TT-TB=Teph + 星历 AU 不乘 IFTE_K、无 Einstein 膨胀/行星 Shapiro/对流层、NE_SW=9.961、FB90/T2C TEMPO 均已实现）。对拍：'@' 数据逐位一致；'coe' 形状底座级（5.8 ns），常量差 1.54 μs 为 #7 DC 约定 | ✅ |
| `-jbo` | 同义：将输入 .tim 作为 JBO 二进制 BAT 记录读取（readJBO_bat 移植，M5z） | ✅ |
| `-qrfit` | 同义：Householder QR（默认求解器；注：参考实现无 LAPACK 时此选项回退 SVD） | ✅ |
| `-svdfit` | 同义：Golub–Reinsch SVD（bidiagonalisation + QR 迭代，long double，T2_SVD_TOL=1e-27 截断，最小范数解）。G5 F0 逐位一致、F1 1.7e-16；病态/奇异系统见 DEVIATIONS #16/#20 | ✅ |
| `-dcf f` / `-chol f` | 同义（参考实现里两者就是同一变量）；广义最小二乘：协方差描述 → C_ij + 误差入对角 → Cholesky 白化 → SVD 求解（M5j 落地；golden G6n：F0 逐位一致，协方差矩阵 576/576 格逐位一致，EFAC/TNEF/TNEQ/TNGlobalEF/EQ 膨胀链一致，乱序 tim 排序后与有序一致，-norescale 与 NITS=2 一致）。**M5q**：MODEL 关键字脚本全量落地（CLEAR/END/PSR 过滤/MJD 9 分支窗口/INCLUDE 递归/DCF/ECM/MODEL T2PowerLaw 族/SqExp/Matern/DM 族/多行 MODEL 1/2；golden G6-covmodel：脚本 DCF ≡ 纯文件逐位一致，PSR 过滤/INCLUDE/T2PowerLaw/Matern 对拍一致）。注：-dcf 下 GLS 恒走 SVD（参考实现 cholesky 路径无 QR 分支） | ✅ |
| `-noaccel` | 未做（T2 加速路径不存在——pham 每次全量重算，无需开关） | N/A |
| `-epoch centre/center/left/right/MJD` | 同义（updateEpoch 逐位移植：F0–F3 平移、RAJ/DECJ 自行传播、POSEPOCH/DMEPOCH 覆盖、(int) 截断） | ✅ |
| `-nojump` | 同义：全部跳变移除（nJumps=0；对拍 F0 1.9e-15） | ✅ |
| `-allglitch` | 同义：绕过 glitch 拟合的 START/FINISH 范围门控（M5d 起落地） | ✅ |
| `-norescale` | 同义：误差不按 √(chisq/ndof) 重标 | ✅ |
| par `MODE n` / `WEIGHT n`、`.tim` `MODE n` | 同义：fitMode 0 无权重（默认）/ 1 按 toaErr 加权（readParfile.C:175 / readTimfile.C:593，.tim 覆盖 par）；outpar 加权时写 `MODE 1` | ✅ |
| `-filter/-pass/-select/-del/-modify` | 同义：flag 过滤/通行、SAT 删除表、PASS/REJECT MJD\|TOAERR\|FREQ 区间与 PASS -flag 列表、flag 重写（`model/toa_selection.cpp`；与参考实现删除行逐行一致）。含 PROCESS SIMUL、PROCESS -flag value 与 LOGIC -flag 子句（M5v） | ✅ |
| `-npsr/-nobs` | 接受并忽略（无定长数组，无需预分配——写入文档说明） | ✅ |
| `-debug` | 同义：全模块 debug 日志 + residuals.dat | ✅ |
| `-tcheck` | 同义：打印 per-stage 计时表（clock_corrections/solar_system/shklovskii/binary_delay/match_jumps/spin_phase/residual_formation + total，毫秒与占比） | ✅ |
| `-reminder` | 同义：追加 `[时间]>> argv...` 到 T2command.input | ✅ |
| `-name n` | 同义：覆盖所有脉冲星 PSRJ/JNAME | ✅ |
| `-allParTim` | 同义：当前目录每个 *.par 配同名 *.tim 成对处理（排序后） | ✅ |
| `-H` | 打印 CLI11 帮助 + 当前环境变量（PHAMETRON/PHAMETRON_LOG_LEVEL/TEMPO2_CLOCK_DIR/TEMPO2_ALIAS/PHAM_PLUGIN_PATH/TEMPO2_PLUG_PATH）+ 插件表并退出 0（参考退出 1；见 DEVIATIONS #60） | ✅（扩展） |
| `-noWarnings` | 抑制全局 Warn 级日志（log::set_warnings_suppressed；参考 noWarnings=2；pham 不做 reference 的按 key 去重，见 #60） | ✅（近似） |
| `-fitfunc NAME` / `-splug NAME` / `-gr NAME` / `-gr2 NAME` | `-fitfunc default` 接受、`-splug` 报错；`-gr/-gr2` 对已移植图形插件名映射为内置插件（angle 自动 nofit），参考式插件参数（如 `-grdev`/`-g`/`-us`/`-xplot`/`-yplot`/`-outres`/`-plot`/`-t`/`-fitf0`）在解析前拆分转发（`--plugin-arg` 仍兼容），未知/legacy `.t2` 名显式报错退出 2（DEVIATIONS #66/#67） | 部分（已支持内置图形插件名与参考式参数） |
| `-output NAME` | 映射到 pham 分析插件（等价 `--plugin NAME`；标准输出仍写出，参考则替换 textOutput；见 #60） | 部分（扩展） |
| `-model` / `-machine NAME` | 接受并忽略（参考 -model 是 deprecated no-op；-machine 仅用于 TEMPO2 GUI `.t2` 插件架构标签） | ✅（兼容接受） |
| `-test` | 要求 `$TEMPO2_TEST` 设置，并把 PHAMETRON 运行时根指向它（参考 `-test` 把 TEMPO2_ENVIRON 切到 TEMPO2_TEST；缺失时显式报错退出 2） | ✅（扩展） |
| env `TEMPO2_CLOCK_DIR` | 无 `--clkdir` 时作为额外钟表目录（`clock_chain::ensure_index_initialized`；`--clkdir` 优先，同参考覆盖语义；额外目录 badness 0） | ✅ |
| env `TEMPO2_ALIAS` | 选择 `$PHAMETRON/observatory/<stem>.aliases`（缺省 `aliases`；缓存按文件路径，见 `resolve_observatory_alias`） | ✅ |
| env `TEMPO2_PLUG_PATH` | 不消费（仅旧 `.t2` 插件路径；pham 运行期插件用 `PHAM_PLUGIN_PATH`；`-H` 打印该环境变量） | 不适用 |
| env `PHAMETRON_LOG_LEVEL` | 日志后端初始化时解析全局级别（`log.cpp`；`--log-level` 优先） | ✅ |
| TEMPO T2C / TIMEEPH FB90 | FB90 已落地（FbTimeEphemeris/TDB.1950.2050，M5u）；T2C TEMPO 已落地（lmst/岁差章动矩阵/ut1red/EOP nutations，M5v；coe golden 逐位一致） | ✅ |
| `-writeres` / `-allInfo` / `-list` | `-writeres` 写 param.labels/design.matrix/constraints.matrix/prefit.res/postfit.res/param.vals/cov.matrix（M5v，格式同 TKfit），M5z 增 adesign.matrix/awhite.res（增广设计/RHS）与 TempoNest tnred.meta/tnreddm.meta/swgp.meta/*_subtract.meta；`-debug` 同参考置 writeResiduals 并写 cvm.matrix（归一化协方差下三角 %+.8f）；`-allInfo` 接受并记录；`-list` 打印 pham 格式参数+观测/延迟表（参考 displayParameters 不含参数值，扩展见 DEVIATIONS #41(d)） | ✅ |
| `-displayVersion` / `-v` / `-h` | `-v`/`-h` 同义；CVS 版本机制废除（git 记录替代） | ✅ |

**Phametron 扩展**（长选项）：`--log-level`、`--trace <toa>`（单 TOA 全链路
追踪，学习与调试主工具，见 DESIGN.md §15）、`--print-pipeline`（打印残差阶段
顺序并退出）、`--strict-par`（未知 `.par` 关键字升级为解析错误，默认仍 warning +
原文保留；全局 par 同样生效）、`--format text|json`（默认 text；json 向 stdout
输出单模型对象 / 多模型数组摘要，日志仍在 stderr；见 DEVIATIONS #62）、
`--plugin NAME|PATH`、`--plugin-dir DIR`、`--list-plugins`、`--plugin-arg ARG`
（以及兼容旗标 `-s/-file/-outfile`；自有 C ABI 分析插件，已内置 general2 /
exportres / matrix / add_pulseNumber / storeTNDM / flagOutliers / autoDM /
averageData / angle / fixData / grTemplate / plotMany / plk / quickplot / splk，见
DESIGN.md §16 / DEVIATIONS #59/#63/#64/#65/#66）、Python 绑定 `import phametron`
（`bindings/python`，C ABI + ctypes；含预处理、`run_plugin`/`run_plugin_capture`/
`list_plugins`、`GlobalSession` 与 GLS，见 docs/PYTHON.md / DEVIATIONS #61/#65/#66）等，
不与兼容集冲突。

## 10. golden 对拍基准组（tests/golden/）

| 组 | 内容 | 覆盖 |
|----|------|------|
| G1 spin | 纯自转 + PEPOCH/TZR | M1 |
| G2 astrometry | 赤道/黄道、PM、PX、行星项、EOP | M2 |
| G3 clock | 多观测台、88 钟文件子集、闰秒边界 | ✅ M5h（g3_clocks/：gbt+pks 跨 MJD 57754 闰秒边界，8/8 差 ≤ 4.6e-13 s（打印 0.0000 μs）） |
| G4 binary | 14 个二元模型（含 T2-PTA）各一组文献算例 | M3；M5w 增 T2 拟合（DD/ELL1H/Kopeikin 设计矩阵 + 拟合参数）+ T2 Kopeikin/BPJ/calcGR/D_AOP 残差 golden；M5x 增 ELL1 ORBIFUNC（门控 + sinc/linear/step）golden；M5y 增 T2-PTA 模型（t2_pta 残差 + t2fit_pta 设计矩阵/拟合 golden） |
| G5 fit | F0/F1/RAJ/DECJ/PX/DM 联合拟合、jump、DMX | M4 |
| G6 noise | EFAC/EQUAD、-dcf cholesky、TN 参数 | ✅ M5j + M5k + M5o（g6_noise/：-dcf GLS + T2/TN EFAC/EQUAD 膨胀 + 乱序排序回归；g6_nestlike/：TNRed\*/TNDM\* 傅里叶 GP 列 + 高斯先验约束行 + subtractTNPoly 后验投影，F0 逐位一致；g6_ecorr/：ECORR/TNSECORR jitter 列 + 先验行 + MODE 1 加权拟合，F0/F1/误差一致；g6_constrain/：CONSTRAIN PARAM 高斯先验（RHS=0 对拍值与误差至舍入底，RHS 应用解析验证）；g6_covmodel/：-dcf MODEL 脚本族 + fitted-IFUNC（SIFUNC 门修复）回归；g6_tnfam/：TNBand/TNGroup/TNChrom/SWGP + NE_SW 拟合 golden；g6_tel/：TEL_DX 列与约束 golden；g6_gw/：GW 模型族 + GWECC 残差 golden；g6_m5u/：PMRV/NE_SW_IFUNC/FB90/DMMODEL_X + DMMODEL_PX 约束矩阵/拟合（M5y 逐位一致）+ TNShapelet + T2C TEMPO golden；g6_tel/：TEL_DX + STL/STL_FBAT 卫星链 golden；M5y：T2-PTA（g4_binary/t2_pta.*、t2fit_pta.*）golden；M5z：FD 族（g6_fd/：FD1/FD2/FDDC 四频率拟合 + FDJUMP1/FDJUMP2/FDJUMPDM，残差 ≤4.6e-13 s、设计矩阵/labels 逐位、FDJUMP1 值 14 位一致、outpar FDJUMP 行文本一致）+ DM 年调制（g6_dmsin/：DM+DM_S1YR+DM_C1YR 联合拟合，残差 ≤7.7e-13 s、设计矩阵/labels 逐位、拟合值 rel ≤7e-14）+ 小模型批（g6_small/：PHASE 双跳/SOLARN0/NO_SS_SHAPIRO/STEL_CLK_OFFS，残差 ≤4.7e-13 s，outpar PHASE 行文本一致）+ 二元拟合（g4_fit/：BTJ/BTX/ELL1k/MSS/DDH/ELL1H/DDGR/DDK 八模型设计矩阵逐格一致、拟合值至舍入底）+ IFUNC 约束（g6_ifunccon/：IFUNC 五族 + AUTO 六变体设计/约束矩阵逐值一致、拟合值 SVD 对拍）+ 参数链接（g6_links/：DSHK PX / SINI KIN / KIN STIG / DMMODEL DM 四链接残差对拍）+ DM 导数（g6_dmderiv/：DM1..DM3 TAYLOR/POLY 残差 ≤4.5e-13 s、DM1/DM2 列设计矩阵逐值一致、拟合 rel ≤2e-11）） ；M5z 第十一批：g6_events（BRAKE/EXPEVENT/GAUSSEVENT/IPERHARM/TRACK/-radd/-padd 残差与 BRAKE+事件设计矩阵 golden，DEVIATIONS #55） ；M5z 第十二批：g6_preproc（TOFFSET/-to/FJUMP/CLK_CORR_CHAIN/EPHEM_FILE/TEMPO1/NITS/RNAMP/RNIDX/TNChromSubPolyOrd/别名残差+拟合 golden，DEVIATIONS #56） ；M5z 第十三批：g6_tim（.tim 指令/INCLUDE/PHASE/JUMP/Parkes/Princeton/ITOA/.tpo/JBO 残差 + out.tim 字节一致，DEVIATIONS #57） |
| G7 global | 双脉冲星全局拟合、台站全局参数 | ✅ M5m（g7_global/：两脉冲星 + 全局 F0，F0 逐位一致、F1 机器精度、误差 10 位一致；CTEST test_global） |
| G8 output | residuals/new.par/polyco/pred 文件逐值 | ✅（residuals/out.tim M5c；polyco M5l：g8_polyco/ 头字段与 rphase 逐位一致，系数至舍入底；pred M5s：g8_pred/ RMS/MAV 一致，系数段尺度 <1e-17；M5z 侧输出 g6_outputs/：ifunc.dat/clockOffset.dat/telescopeXYZ.dat/<PSR>.dm/.cm、global_covar.cvm/aplus_across.cvm、TempoNest meta、adesign/awhite/cvm.matrix，DEVIATIONS #58） |
| Plugin runtime | C ABI v1 动态分析插件、内置插件、ABI 校验、TEMPO2 插件移植、图形插件非交互绘制 | ✅（`phametron::plugin`；CLI `--plugin`/`--plugin-dir`/`--list-plugins`/`--plugin-arg` 与 `-gr` 映射；内置 residuals_csv/residual_stats/general2/exportres/matrix/add_pulseNumber/storeTNDM/flagOutliers/autoDM/averageData/angle/fixData/stridefit2/dm/simulDM/grTemplate/plotMany/plk/quickplot/splk；图形插件支持常见轴码/overlay/.res 输出及 plk/quickplot/splk 交互键鼠/录制回放；扩展快照 `pham_toa_extras_v1`/`pham_fit_info_v1` 与宿主参数/天空/导数/重拟合/写 par/autoDM/averageData stride/多 flag TIM 编辑/批处理回调；`g6_plugins/` 参考 golden + `cli_plugins` 29 用例；DEVIATIONS #59/#63/#64/#65/#66/#67/#68/#69/#70/#71） |
| Python bindings | `phametron` 包：par/tim、残差、设计矩阵、拟合/GLS、GlobalSession 全局拟合、输出、预处理（filter/pass/delete/modify/select/simulate/start_last/epoch/clear_jumps/setdm）、插件调用/捕获与列表、参考 matrix 标签、polyco/predictor 生成；C ABI + ctypes | ✅（`PHAMETRON_BUILD_PYTHON=ON` 默认；`bindings/python`；test_python_bindings.py 12 测试；DEVIATIONS #61/#65/#66） |

生成方式：用系统 TEMPO2 对 `tests/golden/data/` 跑出基准（脚本入库，可重生成）；
比对工具逐值断言 < 1e-15，不一致者进 `docs/DEVIATIONS.md` 书面记录。

## 11. 明确不做 / 延后（范围控制）

| TEMPO2 功能 | Phametron 决策 |
|-------------|----------------|
| PGPLOT 绘图（plk 的残差图等） | **已完成 M5b**：C11 PGPLOT 源码 vendored 入树（`third_party/pgplot`，astronomy-software-hub/pgplot v1.1.1，经其自身 CMake 工程 `add_subdirectory` 离线构建，链接 `pgplot_static`），`plot` 模块渲染残差-时间/残差-频率（`--plot dev --plot-kind time|freq`，PS/PNG/X11 驱动按平台探针）；plk/quickplot/splk 交互键鼠/参数拟合编辑/录制回放已落地（DEVIATIONS #71），高级键与 glitch/fixData 其余模式待后续 |
| 68 个一次性分析插件（GW 探测族、simulDM、fake 等） | 计算核心（谱估计、cholesky、模拟）以库 API 提供；分析/输出类可用自有 C ABI v1 运行期插件或内置插件，扩展走库 + C ABI + Python；已移植 general2/exportres/matrix/add_pulseNumber/storeTNDM/flagOutliers/autoDM/averageData/angle/fixData/stridefit2/dm/simulDM/plotMany/plk/quickplot/splk（DEVIATIONS #63/#64/#65/#66/#67/#68/#69/#70/#71；plk/quickplot/splk 已支持完整核心交互，高级键见 #71），efacEquad/glitch/calcDMe/谱与 GW 族等其余按批次迁移 |
| TEMPO2 dlopen 插件 ABI | 不保留——全结构暴露是历史包袱；提供 pham 自有版本化 C ABI（`pham_plugin_entry_v1`，仅值快照 + 不透明 host，不传 C++ 对象/STL），分析插件见 DESIGN §16 / PLUGINS.md（DEVIATIONS #59） |
| CVS `$Id` / displayVersion 机制 | 删除 |
| autotools 构建 | 删除，仅 CMake |
| `-npsr/-nobs` 上限 | 语义废除（动态内存），CLI 兼容接受但忽略 |

## 12. 里程碑 × 功能域

对拍验收与 [DESIGN.md §14](DESIGN.md) 的里程碑一一对应，验收物是 §10 基准组：
M1→G1，M2→G2+G3，M3→G4，M4→G5+G6，M5→G7+G8。

## 13. 剩余功能差距与后续规划（M6+，2026-12-25 盘点）

对照参考源码（2026.10.1）与安装的 2023.05.1 二进制逐项核对后的缺口清单。
分四类：拟合/导数路径、残差/相位模型（par 关键词当前落为 unknown 原样保留）、
全局拟合、低优先级/死选项。每项给出参考落点与影响，便于排期。

### 13.1 拟合 / 导数路径缺口（残差已对拍，拟合不可用）

| 缺口 | 参考落点 | 现状与影响 |
|------|----------|------------|
| ~~**BTJ / BTX / ELL1k / MSS 导数+更新分支**~~ 【M5z 已落地：`delay_derivative_seconds` + update 全族（BTJ 含 BPJ 跳变偏导、BTX 的 FBk 递归偏导 + 1e7^(k+1) 缩放、ELL1k 的 Csigma/Ceps*/Comdot 块、MSS 的 Wex 世俗项 + SHAPMAX + ORBPX 偏导）；golden g4_fit：8×7/8×6/8×5 设计矩阵与参考 `-writeres` 逐格一致（%lg 精度）、拟合值与参考 outpar 至求解器舍入底（BTX 混沌放大见 #14）；DEVIATIONS #48】 | `BTJmodel.C:134-162` + `updateBTJ`；`BTXmodel.C:136-171` + `updateBTX`；`ELL1kmodel.C:161-177` + `updateELL1k`；`MSSmodel.C:254-258` + `updateMSS` | ~~pham 只实现 delay_seconds~~ 已实现 |
| ~~**DDH / ELL1H / DDGR / DDK 导数分支**~~ 【M5z 已落地：DDH（DD Eq.62 偏导 + FW10 H3/STIG 偏导经 lgf）、ELL1H（四模式 H3/H4/STIG 偏导 + calcDH sel=3/4）、DDGR（完整 GR 质量偏导链 darrdm/darrdm2→cm2/cm）、DDK（Kopeikin 偏导 daopx_di/dO/dx + dmurp_*，IHS 2023）；golden g4_fit 设计矩阵逐格一致、拟合值至舍入底；DEVIATIONS #48】 | `DDHmodel.C:192-248`；`ELL1Hmodel.C:234-303`；`DDGRmodel.C:272-296`；`DDKmodel.C:278-308` | ~~未 override → 拟合列全 0~~ 已实现 |
| ~~**`-pre`（只做 pre-fit 不迭代）**~~ 【M5z 已落地：`-pre` 即参考 onlypre——拟合后跳过 post-fit 残差重算轮，输出用 pre-fit 残差 + 拟合后参数（残差 ≤4.7e-13 s、outpar 拟合值一致）】 | `getInputs.C:199`；`tempo2.C:570,617` | ~~未识别~~ 已实现 |
| ~~**`-last <days>`**~~ 【M5z 已落地：`START = 末 TOA SAT − days`，SAT 界（fitFlag 1），覆盖已有 START（preProcessSimple.C:112-118）；残差 ≤4.7e-13 s】 | `preProcessSimple.C:112-118` | ~~未识别~~ 已实现 |
| ~~**`-setdm` / `-trimonly` / `-simulate <amp>`**~~ 【M5z 已落地：`-setdm <file>`（MJD DM 行，首行起始 MJD；idx=(int)(sat−start+0.5) 越界/≤0 删除，否则非 trimonly 加 `-dm` 旗标 `%g`）+ `-trimonly`（只裁剪不加旗标）+ `-simulate <amp>`（`sat += amp/86400·sin(0.003·sat)` 在筛选前）；随附补齐色散分支对 `-dm`（覆盖）/`-dmo`（相加）旗标的读取（dm_delays.C:213-229）；残差与参考逐值一致（-setdm/-trimonly/-simulate ≤7.9e-13 s）】 | `preProcess.C:87-90,135-138,214-218`；`preProcessSimple.C:390-419` | ~~未识别~~ 已实现 |
| ~~**`-oldfit` / `-newfit` / `-veryfast` / `-noaccel` / `-dcm`**~~ 【M5z 已落地：全部列入 `is_known_long_option` 并作为无操作旗标接受（参考里 -oldfit/-newfit/-dcm 为死变量；-veryfast/-noaccel 控制 T2accel 加速路径，pham 无加速路径）——不再被 getopt 误拆】 | `tempo2.C:113-129`、`getInputs.C:167` | ~~误拆~~ 已实现 |

### 13.2 残差 / 相位模型缺口（par 关键词当前为 unknown，原样保留不生效）

| 关键词 | 参考落点 | 影响 |
|--------|----------|------|
| ~~**`DM_S1YR` / `DM_C1YR`**~~ 【M5z 已落地：残差项（dm_delays.C:254-260，DM/DMX 与 DMMODEL 两分支共享，long-double 乘积逐式）+ 拟合列（t2FitFunc_dmsinusoids，obsn.sat 与 freqSSB）+ simpleAdd 更新；随附 **DMEPOCH 描述符注册与 readParfile.C:2479-2492 的 copyParam 物化**（POSEPOCH/DMEPOCH 未设时复制 PEPOCH——参考 outpar 恒有这两行的根因）；golden g6_dmsin：'coe' 4 频率两年跨度，残差 ≤7.7e-13 s、设计矩阵/labels 逐位、DM/DM_S1YR/DM_C1YR 拟合值 rel ≤7e-14、误差一致】 | `readParfile.C:1067-1070`；`dm_delays.C:254-260`；`t2fit_dmother.C:46-59` | ~~长期 DM 年调制模型~~ 已实现 |
| ~~**`DM1..DM9`（Taylor 导数项）**~~ 【M5z 已落地：残差 dmDot（dm_delays.C:118-136，DM1..DM8，yrs=(sat−DMEPOCH)/365.25 截断 double、arg 长双累加、TAYLOR k! / POLY 无阶乘，DM_SERIES P/T 解析与非法值警告假设 Taylor）+ 拟合列（t2FitFunc_stdDm k≥1，DM1..DM9，双精度公式）+ simpleAdd 更新（DM1..DM9）+ outpar 回写 DM1..DM9（修既有不回写 bug）与 DM_SERIES 行；golden g6_dmderiv：TAYLOR/POLY 残差 ≤4.5e-13 s、DM1/DM2 列设计矩阵逐值一致、拟合值 rel ≤2e-11（F0 逐位）】 | `dm_delays.C:118-136`；`t2fit_stdFitFuncs.C:199-215`；`readParfile.C:2368-2388` | ~~静默少项~~ 已实现 |
| ~~**`FD1..FDn` / `FDDC` + `FDDI`**~~ 【M5z 已落地：FD1..FD9/FDDC 相位项（formResiduals.C:766-779 逐式，freqSSB>1 门与 '@' MHz 值 quirk 保留）+ 拟合列（t2FitFunc_fd/_fddc）+ simpleAdd 更新 + outpar 回写；FD10+ 参考自身写越界 9 槽数组，pham 警告忽略见 #45；golden g6_fd 残差 ≤4.6e-13 s、设计矩阵/labels 逐位、FDJUMP1 拟合值 14 位一致】 | `readParfile.C:342-360`；`formResiduals.C:766-779`；`t2fit_dmother.C:36-44` | ~~真实 par 常见（模板色散修正）~~ 已实现 |
| ~~**`FDJUMP` / `FDXJUMP` / `FDJUMPDM`**~~ 【M5z 已落地：FDJUMP<n>/FD<n>JUMP(PINT)/FDJUMPDM 三种拼写、FDJUMP_SCALE/FDJUMPLOG、MJD/FREQ/NAME/TEL/-flag 条件（TEL 为参考的"不等于"语义）、逐 TOA 匹配 + 相位项 + 拟合列（param_FDJUMP）+ 更新 + outpar 回写；golden g6_fd 残差/设计矩阵逐位】 | `readParfile.C:347-462`；`formResiduals.C:780-799`；`preProcessSimple.C:326-375`；`textOutput.C:1457-1491` | ~~频率相关跳跃~~ 已实现 |
| ~~**`PHASE <dir> <mjd>` 相位跳变**~~ 【M5z 已落地：解析/锚定（preProcessSimple.C:500-512，首个 sat>MJD 的前一 TOA）/残差后处理（formResiduals.C:2349-2356，sat>锚 SAT 的 TOA 加 dir/F0，long double）+ TZR 政策下扣 TZR 自身跳变（参考的 tzrobs 残差减法，2411）+ outpar 回写（textOutput.C:1697，锚 SAT+1 s，需 TOA 列表）；无锚时参考读 obsn[-1] 未定义，pham 警告跳过；golden g6_small/pj 双跳残差 ≤4.7e-13 s、outpar PHASE 行文本一致】 | `readParfile.C:1681`；`formResiduals.C:2349-2369` | ~~脉冲相位计数跳变~~ 已实现（pulseN 编号不跟踪——pham 无该输出） |
| ~~**`SOLARN0` / `NE1AU` 别名**~~ 【M5z 已落地：NE_SW 描述符别名，golden g6_small/sn 残差 ≤3.5e-13 s】 | `readParfile.C:244` | ~~pham 只认 NE_SW~~ 已实现 |
| ~~**`SWM 1` + `solarWindModel/CS*.txt`**~~ 【M5z 已落地：`src/model/sw_delay.cpp` 完整移植 sw_delay.C（mcl2/elsun2/calcRotN/mjd2date/convertEcliptic/findCurrentSheet；读 `$PHAMETRON/solarWindModel/CS<rot>.txt`）+ dm_delays.C:328-332 分支（swm==1 → tdis2 = dm_sun/2.41e-4/1e-12/freqf²、spherical 基 0）；**上游 quirk**：发布运行时树只有 CT*.dat 没有 CS*.txt，参考二进制 SWM 1 自身即 "Unable to open file .../CSxxxx.txt" 退出——pham 抛同名 FileNotFound（test_miscpars 覆盖，DEVIATIONS #52）】 | `dm_delays.C:328-332`；`sw_delay.C`（Xiaopeng You/Coles 太阳风模型表） | ~~第二个太阳风模型；pham 只有 spherical/NE_SW 路径~~ 已实现 |
| ~~**`TEL_VX/TEL_VY/TEL_VZ`、`TEL_X0/Y0/Z0`、`STEL_CLK_OFFS`、`STEL_DX/DY/DZ` 表语义**~~ 【M5z 已落地：TEL_V*/TEL_X0 六参数按参考的"死参数"语义实现（readParfile.C:591-607 logerr "not used"、存储+outpar 回写、TEL_V<n> 行接受后丢弃）；STEL_CLK_OFFS 门（outpar 名 CLK_OFFS）+ TEL_CLK_OFFS<n> 表 + 时钟偏移相位项（formResiduals.C:1584-1595，BAT∈[T[j],T[j+1]) → V[j]·F0），golden g6_small/co 残差 ≤1.5e-13 s。**上游 quirk**：STEL_CLK_OFFS<n> 表行在参考里 sscanf(str+12) 落 'S'、索引未初始化 → 参考自身段错误（实测 exit 139）；pham 按意图解析两拼写、不复刻崩溃（#47）。setTelVel* 旗标在参考只赋值不读，忽略】 | `readParfile.C:576-601,1580,1598` | ~~经典 TEL_VX 等未做~~ 已实现 |
| ~~**`NO_SS_SHAPIRO`**~~ 【M5z 已落地：calcShapiro=-1 语义（formBats.C:57-63，太阳与行星 Shapiro 一起归零，不止太阳）；无值关键字分词支持；golden g6_small/ns 残差 ≤4.1e-13 s（参考侧影响 ~39 μs，非平凡）】 | `readParfile.C:195`；`formBats.C:57` | ~~太阳 Shapiro 恒开~~ 已实现 |
| ~~**`ROBUST <mode>`**~~ 【M5z 已落地：`src/fit/robust.cpp` 完整移植 TKrobust.C（Huber/Bisquare/Welsch；中间迭代恒 Huber 重加权、sigma 由 MAD 迭代至 |Δ|≤1e-5 或 16 次上限、robust_chisq = σ²n²Σφ²/(Σφ')²；单脉冲星、-dcf GLS 与 -global 路径均接入）。**上游 quirk**：参考最终重加权调用把 Ocvm 直接传成调用者的 psr.covar，外层 e 取自**最后一次 Huber 循环迭代**的 cvm（三族误差列几乎相同）、covar 再被覆盖回 cvm_ls——逐一复刻；随附修正 `-norescale` 语义（仅对 fitMode==1 生效，fitMode==0 恒重标，t2fit.C:309）；golden g6_robust：H/B/W 三模式 F0/F1 值与误差同参考至 1e-15/1e-9（DEVIATIONS #52）】 | `readParfile.C:177-187`；`TKrobust.C`（Huber/Bisquare/Hampel/Welsch 迭代重加权） | ~~pham 只有普通 LS/QR/SVD；关键字 unknown~~ 已实现 |
| ~~**`DMASSPLANET<k>`**~~ 【M5z 已落地：readParfile.C:1078-1085 解析/回写（1..9）、readEphemeris.C:207-219 行星反作用（earth_ssb 位置与速度 -= DMASSPLANETk·planet_ssb[k-1]，planet_ssb 缓存于 ToaCache）、t2FitFunc_planet 拟合列（dot(posPulsar, planet_ssb[k-1])，标签 param_dmassplanet）+ simpleAdd 更新；golden g6_planets：残差 ≤1e-11 s、设计矩阵列值 rel <1e-5（参考 %lg 精度）】 | `readParfile.C:1077-1084`；`t2FitFunc_planet` | ~~行星质量拟合列；pham 无~~ 已实现 |
| **`SWITCH_<n>` + `DF1`（双态计时变化）** | `initialise.C:479`；`formResiduals.C:555-575`（`phase2state = ½ DF1·sign·dt1²`） | **参考自身无 par 解析路径**（readParfile.C 无 SWITCH/DF1 分支；实测参考二进制把两行当 unknown、残差 0 变化）——仅 API/插件可达；pham 同样按 unknown 保留（par 行为一致），无动作 |
| ~~**`BRAKE`（制动指数）**~~ 【M5z 已落地：BRAKE 数值参数描述符 + outpar；`formResiduals.C:582-603` 的 phase3 制动项（BRAKE 与 F1 均 set 时生效）接入 SpindownComponent；拟合列 `t2FitFunc_stdFreq` 的 `label==param_brake` 分支（参考硬编码 bindex=0 的 `F1²/F0·t³/6 − F1³/F0²·t⁴/24`）+ simpleMinus 更新；golden g6_events 残差/设计矩阵/标签一致；旧文档“无效应”误判已更正，DEVIATIONS #55】 | `readParfile.C:1675`；`formResiduals.C:582-603`；`t2fit_stdFitFuncs.C:42-61`；`t2fit.C:1567` | ~~low priority~~ 已实现 |
| ~~**`EXPEVENT` / `GAUSSEVENT`**~~ 【M5z 已落地：`src/model/event.cpp`；`EXPEP_n/EXPPH_n/EXPTAU_n/EXPINDEX_n` 与 `GAUSEP_n/GAUSAMP_n/GAUSSIG_n/GAUSINDEX_n`（n=1..40）解析/outpar、phase4 残差项、t2FitFunc_expdip/gausdip 拟合列（指数事件 START/FINISH 门控；高斯 sig 导数 /6 quirk）、simpleMinus 更新；golden g6_events，DEVIATIONS #55】 | `readParfile.C:767-843`；`formResiduals.C:680-737`；`t2fit_glitch.C:118-258` | ~~残差/拟合缺失~~ 已实现 |
| ~~**`IPERHARM`**~~ 【M5z 已落地：formResiduals.C:2135-2155 相位 harmonic 包裹（双精度 phaseTMP + fortran_mod int 截断），phas1 前作用于所有 TOA 与 TZR 合成观测；golden g6_events，DEVIATIONS #55】 | `readParfile.C:1073`；`formResiduals.C:2135-2155` | ~~忽略~~ 已实现 |
| ~~**`TRACK` / `NOTRACK`**~~ 【M5z 已落地：readParfile.C:189-194、formResiduals.C:2225-2347 三种模式（>0 相位跟踪、-1 梯度、-2 脉冲号 -pn/-pnadd）；fitFlag 1 拒绝拟合告警；NOTRACK 清 paramSet；golden g6_events（MEAN 基线/三种模式残差一致），DEVIATIONS #55】 | `readParfile.C:189-194`；`formResiduals.C:2225-2347`；`preProcess.C:287` | ~~忽略~~ 已实现 |
| ~~**`-radd` / `-padd` TOA 相位旗标**~~ 【M5z 已落地：formResiduals.C:2112-2130 在 phase5→phas1 前施加；golden g6_events/radd，DEVIATIONS #55】 | `formResiduals.C:2112-2130` | ~~未实现~~ 已实现 |
| ~~**`TOFFSET` / `-to` TOA 时间偏移**~~ 【M5z 已落地：TOFFSET 行解析（f1/f2/t1/t2/site/offset/flag 子串）、别名/旗标/freq/MJD 匹配与 preProcessSimple2 位置 `sat += offset/SECDAY`；legacy ITOA phaseOffset 字段；`-to <sec>` 旗标；golden g6_preproc，DEVIATIONS #56】 | `readParfile.C:495-514`；`preProcessSimple.C:166-205` | ~~未实现~~ 已实现 |
| ~~**`FJUMP`**~~ 【M5z 已落地：`generate_fjump` 按旗标不同值追加 JUMP+FDJUMP（首值跳过、fit=1）；复刻 `obsn.jumpScale=0` 与 `-nofit` 后仍拟合 FDJUMP 的参考 quirk；golden g6_preproc（残差/outpar 逐位），DEVIATIONS #56】 | `readParfile.C:281-283`；`preProcessSimple.C:420-500` | ~~未实现~~ 已实现 |
| ~~**`CLK_CORR_CHAIN`**~~ 【M5z 已落地：`define_clock_correction_sequence` 自定义有向时钟序列缓存（token 校验/连续性/MJD 交集），`compute_clock_corrections` 优先使用；错序链报错；golden g6_preproc，DEVIATIONS #56】 | `readParfile.C:275-279`；`clkcorr.C:681-720` | ~~未实现~~ 已实现 |
| ~~**`EPHEM_FILE` / `EPH_FILE`、`TEMPO1`、`NITS`、`RNAMP`/`RNIDX`、`TNChromSubPolyOrd` 与别名族**~~ 【M5z 已落地：显式星历路径（ephem_direct / EPH_FILE outpar）、TEMPO1 预设关键字、par NITS 默认迭代、RNAMP/RNIDX（含 D 指数与 TNRedC=100/符号翻转）、TNChromSubPolyOrd bits24-31、P0/P/P1/Pdot/F 自转别名转换、ecliptic PM/PM2 别名与 cos(dec) bug 修复、DTHETA/BP/BPP/TSPAN/NSPAN；golden g6_preproc，DEVIATIONS #56】 | `readParfile.C` 多处 | ~~未实现~~ 已实现 |
| ~~**`TNDMEvent` / `TNBandDM`**~~ 【M5z 已落地：解析并存储（TNBandDM amp/gam/c 与 TNDMEvent 7 字段行列表）；参考核心无消费者（grep 仅 initialise/tempo2.h）——行为一致为存储无效果】 | `readParfile.C:1934-1986` | ~~未覆盖~~ 已解析存储 |
| ~~**`WHITE_NOISE_MODEL <file>`**~~ 【M5z 已落地：解析/回写 + preProcess.C:969-1085 readWhiteNoiseModelFile（JITTER/START_TIME_JITTER/TOAERR_ZERO 误差膨胀，在 apply_noise_inflation 内执行）；与参考误差列一致到打印精度】 | `readParfile.C:191`；`preProcess.C:969-1085`；`textOutput.C:1785-1788` | ~~未实现~~ 已实现 |
| ~~**`AVERAGERES` / `IBOOT` / `IPM`**~~ 【M5z 已落地：AVERAGERES（flag+width，按旗标值/时间 bin 平权平均残差并写 avg.dat——formResiduals.C:228-400 含 TNsubtract*/ECORR/TNSECORR 误差项；与参考 avg.dat 逐值一致）；IPM 0 关太阳风（tdis2=0、spherical_solar_wind=0，dm_delays.C:299；残差 ≤3.1e-13 s 对拍）；IBOOT 解析存储（无核心消费者）】 | `readParfile.C:191,197,219,477`；`formResiduals.C:228-400` | ~~pham unknown~~ 已实现 |
| ~~**`CONSTRAIN IFUNC_ONLYF0F1 / IFUNC_XZERO / IFUNC_ONLYPHI0 / IFUNC_NOF0F1 / IFUNC` 与 `CONSTRAIN AUTO` 的 IFUNC 约束行**~~ 【M5z 已落地：五族显式约束行（Poly 0/1/2 = ifunc_weights·(T−PEPOCH)^order；Year 0..5 = sin/cos/x sin/x cos/sin2x/cos2x，x=2π(T−PEPOCH)/365.25；X0 = 首列锚 1）与 CONSTRAIN AUTO 的 IFUNC 行（autoConstraints 按拟合旗标分组：offset→Poly0、F0→Poly1、F1→Poly2、RAJ\|DECJ→Year0/1、PMRA\|PMDEC→Year2/3、PX→Year4/5；AUTO 会重置约束列表仅保留自动行）；weights=1/ifuncN（computeConstraintWeights，CONSTRAINT_WEIGHTS 未定义）×CONSTRAINT_EFACTOR，RHS=0；**golden g6_ifunccon**：六变体（IFUNC/ONLYF0F1/ONLYPHI0/NOF0F1/XZERO/AUTO）设计矩阵+param.labels+constraints.matrix 与参考 `-writeres` 逐值一致，拟合值（参考走 SVD）良态变体逐位、ONLYF0F1/AUTO 弱方向 1e-5 级（EFACTOR=1e15 病态舍入底，DEVIATIONS #49）】 | `readParfile.C:1357-1394`；`constraints.C:autoConstraints:566-655` | ~~普通 IFUNC 拟合没有自动均值约束行~~ 已实现 |
| ~~**`CONSTRAIN QIFUNC_*` / `QUAD_OM/POS/EPOCH` / `QUAD<N>` / `SQIFUNC_*`**~~ 【M5z 已落地：`src/model/quad.cpp`（QuadState/QuadIfuncState + QuadComponent 相位项）。(a) **QUAD 极向函数**（formResiduals.C:892-980）：QUAD_OM 门控、res_r/res_i 双精度 dt 与响应矩阵（加项 sinl/cosl、叉项 double sin/cos）逐式、GW_PSR_DIST 脉冲星项、QUAD_OM 拟合列 4×nQuad（t2FitFunc_quad_om 逐式，与参考源码函数直调值 rel ≤3.4e-12）与 t2UpdateFunc_quad_om 更新。(b) **QIFUNC_p/c**（1652-1960）：四种几何模式（0/1/3 GW 矩阵 / 2 Ryan 几何）、per-pulsar geom 缓存（double 字段，仅 geom==0 重算，跨 TOA/跨残差轮持久——**参考 quirk**：mode 2 通用块与专用块双重累加，首轮首 TOA 1×、之后 2×；pham 用 mutable 缓存并在 --nofit 路径复刻 tempo2 的双 pass）；拟合列 geom×ifunc_basis + V[k]-=val 更新；QIFUNC_p/c/QUAD_OM outpar 回写 + aplus_t2.dat/across_t2.dat/aplus_across.cvm 输出（textOutput.C:669-703,1202）。(c) **约束**：CONSTRAIN QIFUNC_p/c 及 _OFFSET/_F0F1/_YEAR 拼写 → Poly 0/1/2 + Year 0..5（无 1/N 表权重，×EFACTOR）；CONSTRAIN AUTO 的 ifunc/qifunc/tel 门 `fitFlag==1 || (ipsr==0 && fitFlag==2)` 与行组序（offset→F0→F1→F2→RA/DEC→PM→PX，组内 dmmodel→ifunc→qifunc_p→qifunc_c→tel_dx/dy/dz）；AUTO 重置显式经典约束列表语义修正（#53）。(d) **golden g6_quad**：残差（QUAD 极向、QIFUNC_p/c mode 1/2/3）逐值一致（10 位打印底）；QIFUNC_p+c 显式约束与 AUTO 两种拟合的设计矩阵/约束矩阵/param.labels/outpar/aplus_t2/across_t2 逐位一致；QUAD_OM 列对参考函数直调验证（参考二进制拟合 QUAD_OM 因自身 paramIndex 未填 assert 崩溃，见 #53）；DEVIATIONS #53】 | `readParfile.C:1146-1165,1396-1430`；`constraints.C` quad_ifunc 族 | ~~二次方 ifunc；文档已标注“待后续”，pham 解析后忽略~~ 已实现 |
| ~~**`CM` / `CM1..CM9` + `CHROMX_<n>` / `CHROMXR1_<n>` / `CHROMXR2_<n>`**~~ 【M5z 已落地：色散/频率幂律（TNChromIdx）对应项。(a) 解析：CM/CM1..CM9（aSize=10，别名 CMk）、CHROMX_%04d / CHROMXR1_%04d / CHROMXR2_%04d（aSize=512，输出补零短标签）。(b) 残差（dm_delays.C:140-155,270-290）：TNChromIdx≠0 且 freqf≥1 时 cmval = CM + Σ_{k=1..8} CM_k·yrs^k/series_fac（与 DM 同 TAYLOR/POLY 约定，yrs=(sat−DMEPOCH)/365.25）+ SAT∈(CHROMXR1_k,CHROMXR2_k) 的 CHROMX_k，tdis1 += cmval·(freqSSB/1.4e9)^(−TNChromIdx)（长双击累加后回写 double）。(c) 拟合列（t2FitFunc_stdCm / t2FitFunc_chromx）：CM0..CM9 基 = powl(freqSSB/1.4e9,−TNChromIdx)·yrs^k/series_fac（obsn.freq==0 门）、CHROMX_#### 区间内基 = 1/powl(freqSSB/1.4e9,TNChromIdx)、simpleAdd 更新、param_cm/param_chromx 标签；泛型全局列与约束耦合自动生效。(d) outpar：CM/CM1..CM9 伴生回写、CHROMX_%04d 与界标行回写、CHROM_INDEX 既有回显。golden g6_cm：残差逐值一致（0.0）；拟合设计矩阵按标签映射逐值一致、F0/F1/CM/CM1/CHROMX_0001 值与误差 rel ≤1e-11/1e-9（DEVIATIONS #54）】 | `readParfile.C:975-1019`；`dm_delays.C:140-155,270-290`；`t2fit_stdFitFuncs.C:207-236`；`t2fit_dmother.C:25-36` | ~~色散/频率幂律对应项缺失~~ 已实现 |
| ~~**参数链接**：`DSHK PX`、`SINI KIN`、`KIN STIG`、`D_AOP PBDOT`、`DMMODEL DM`~~ 【M5z 已落地：`resolve_parameter_links`（readParfile.C:2793-2846 + tempo2Util.C getParameterValue）：DSHK PX→1/PX、SINI KIN→sin(KIN°)、KIN STIG→asin(2ζ/(1+ζ²))°、DMMODEL DM→DM；解析后与每次拟合更新后重算（preProcess.C:148-156 物化 + 按用途求值）；随附修正 pipeline 的 DMMODEL meanDM（用 DMMODEL 自身值/链接值，而非恒 DM）；golden g6_links 四链接残差对拍（DSHK PX ≤4.9e-13、KIN STIG ≤5.0e-13、DMMODEL DM ≤4.1e-13、SINI KIN ≤1e-8 即 DD 底座 #9；派生值与数值 SINI 逐位同）】 | `readParfile.C:2793-2846`；`tempo2Util.C:426-468` | ~~4 个未做~~ 已实现 |

| ~~**`.tim` 指令全族、TOA 旗标与 legacy/JBO 格式**~~ 【M5z 已落地：`src/io/timfile.cpp` 重写（EFAC/EQUAD/EFLOOR/EMAX/EMIN/ESET/SIGMA/FMAX/FMIN/INFO/TIME/SKIP/NOSKIP/JUMP/PHASE/INCLUDE/END/PROFILE_DIR/-addsat + I 删除/TRAILING `!` 超集；Parkes/Princeton/ITOA legacy 自动检测、.tpo HEAD/TOAS；JBO `read_jbo_tim_file` + `-jbo`）；`write_tim_file` 复刻 writeTim 的 EFAC/EQUAD 切换、偏置反向扣除与 origErr 重建；golden g6_tim 8 组残差与 out.tim 逐字节对拍，DEVIATIONS #57】 | `readTimfile.C`；`readJBO_bat.C`；`writeTim` | ~~M1 子集/throw NotImplemented~~ 已实现 |
| ~~**侧输出文件与诊断（ifunc.dat/clockOffset.dat/telescopeXYZ.dat/<PSR>.dm/.cm、global_covar.cvm/aplus_across.cvm、TempoNest meta、-writeres/-debug 增广矩阵）**~~ 【M5z 已落地：`fit/output_files` 写表格旁路文件（权重=1/N 约束语义）、`GlobalFitSolution.columns` + 全局协方差/aplus_across 输出（仅 p==0）、nestlike 更新/后验写 tnred/tnreddm/swgp/*_subtract.meta（outE ×1e6 参考微秒白化 quirk；TNChrom CM 投影落地）、诊断增 adesign/awhite/cvm.matrix；golden g6_outputs 与 g7_global 参考对拍，DEVIATIONS #58】 | `textOutput.C:539-640,1155-1228`；`t2fit_nestlike.C:336-458`；`t2fit.C:605-759`；`TKfit.C:208-413` | ~~旁路输出/诊断缺失~~ 已实现 |


### 13.3 多脉冲星全局拟合

- `solve_global_fit` 已落地（M5m，F0 全局 golden 逐位一致）。
- ~~**剩余**：全局模型下 `CONSTRAIN` 约束与全局参数的交互、`-global` 与 IFUNC/DMMODEL 同时使用的路径（未对拍）。~~【M5z 已落地：全局 gate 参数（fitFlag 2 的 IFUNC / DMMODEL / QUAD_OM / QIFUNC_p/c / TEL_DX/DY/DZ）按参考 fillGlobalFitInfo(psr0, flag 2) + 逐脉冲星导数语义生成全局列（is_global，追加于各模型列尾、装配为全局列优先）；AUTO 门 `ipsr==0` 语义（`global_first_model`）；约束行按各模型列序装配、显式/ AUTO 约束与全局列耦合（CONSTRAIN PARAM F0 RHS=0、CONSTRAIN IFUNC/QIFUNC_p、DMMODEL mean）。golden g7_global 扩展：global IFUNC（显式 + AUTO）、global DMMODEL AUTO（多频 TOA）、global QIFUNC_p（CONSTRAINT_EFACTOR=1 良态，逐位一致；默认 EFACTOR 下多族混合增广矩阵条件数 ~1e25，pham 与参考的装配矩阵逐值一致、拟合值落于 SVD 舍入底，见 #53）、global CONSTRAIN PARAM F0（RHS=0；非零 RHS 按 #34 QR 语义）】

### 13.4 既有小项 / 已记录差异（无需重做，仅提醒）

- `GWB_AMP` / `GWECC_AMP` 拟合无导数——参考也没有（DEVIATIONS #44(b)，行为一致）。
- `DMMODEL_PX` / `DMMODEL` 单频病态拟合已按参考 SVD 行为逐位对拍（M5y #44(a)）。
- `IFUNC` 拟合与 F0/F1 简并（#31）；`T2-PTA`/`T2` 极病态 15×9（EDOT 零列）拟合敏感（#44(c)）。
- `-tempo1` coe 的 1.54 μs DC 常量（DEVIATIONS #7/#21）。

### 13.5 建议实施顺序（按真实 par 出现频率与工作量）

1. ~~**FD1../FDDC/FDJUMP 相位项 + 拟合列**~~（✅ M5z 落地，golden g6_fd）；
2. ~~**`DM_S1YR` / `DM_C1YR` 残差 + 列**~~（✅ M5z 落地，golden g6_dmsin；顺带补 DMEPOCH 描述符与 POSEPOCH/DMEPOCH 的 copyParam 物化。新发现缺口：**DM1..DM9 的 dmDot 残差项与拟合列**，见 §13.2 表）；
3. ~~**`PHASE` 跳变** + `TEL_VX/TEL_X0/STEL_*` + `SOLARN0` 别名 + `NO_SS_SHAPIRO`~~（✅ M5z 落地，golden g6_small）；
4. ~~**BTJ/BTX/ELL1k/MSS 与 DDH/ELL1H/DDGR/DDK 导数 + 更新**~~（✅ M5z 落地，golden g4_fit）；
5. ~~**IFUNC 自动约束族（IFUNC/ONLYF0F1/…）与 `CONSTRAIN AUTO` 的 IFUNC 行**~~（✅ M5z 落地，golden g6_ifunccon）；
6. ~~**参数链接** `SINI KIN` / `KIN STIG` / `DSHK PX` / `DMMODEL DM`~~（✅ M5z 落地，golden g6_links）；
7. ~~**`ROBUST` 重加权、`SWM 1` 太阳风模型、`DMASSPLANET<k>`**~~（✅ M5z 落地：golden g6_robust / g6_planets + test_miscpars；同时修正 `-norescale` 仅对 fitMode==1 生效）；~~**`CONSTRAIN QIFUNC` / `QUAD_*`**~~（✅ M5z 落地，golden g6_quad）；
8. ~~**CLI 杂项**：`-pre` / `-last` / `-simulate` / `-setdm` / `-trimonly` / `-dcm` / `-oldfit` / `-newfit` / `-veryfast` / `-noaccel`~~（✅ M5z 落地；死选项接受并忽略）。

**另记（M5z 已修复）**：JUMP/FDJUMP `TEL` 条件语义是"匹配**不在**该台站的 TOA"
（preProcessSimple.C:293-299/359-361：`strcasecmp(selected, obs) != 0 → yes`）——
Phametron 的 JUMP TEL 已改为不等匹配（test_miscpars 覆盖）。
